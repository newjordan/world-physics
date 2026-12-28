//! GROUND WATER: moisture moving below ground, driven by the land's elevations. The link the caves, the lava tubes and the
//! erosion of young lava were missing: the water table was a constant offset from the sea or the base level everywhere;
//! here it is a head, solved from the recharge, the rock's permeability and the ground.
//!
//! Design (written before the code): the original design notes, "GROUND WATER DESIGN".
//! Sources read: source notes: groundwater.md (and its four parts, groundwater-A..D). The LAWS section below says
//! which law is which source; every constant cites a read source or is marked `judgment:`.
//!
//! This module is pure numbers: no realm types, only `libm`. The realm (`realm.rs`) turns each column's stack into
//! `Stratum`s and the epoch's ground into a `Grid`, and keeps the exact book of the water (`Column::ground_mol`).
//!
//! THE NUMERICS (not a law, a method). Steady Dupuit-Forchheimer flow on the map's own 1 km cells:
//!
//!   div( T(h) grad h ) + N = 0   on land,   h = 0 at the sea,   h <= z (the ground) everywhere,   no flow over the map's edge,
//!
//! where `T(h)` is the transmissivity of the water-bearing rock between the water table and the salt water under it
//! (`Profile::transmissivity`), `N` the recharge. Where the head would stand above the ground it is held AT the ground and
//! the surplus leaves there: a spring, the stream's baseflow (the standard treatment of an equilibrium water table, Fan et
//! al. 2007; the active set is the seepage face). The sea is a fixed head (the shore between a land cell and a sea cell
//! sits where the ground crosses the sea level). The nonlinearity (T depends on the head, a thousandfold between a deep
//! table and a shallow one) is solved by Newton-Krylov with the exact Jacobian (BiCGSTAB, an incomplete-Cholesky
//! preconditioner of the links' symmetric part, a line search on the scaled residual), from the ground's own head, the
//! most the rock can carry. The seepage face is not switched: the ground is a drain that takes what stands over it at a
//! stiffness so large that the head over the ground is a thousandth of a metre or under (a smooth stand-in for the
//! complementarity condition, one equation for every land cell); a first version that switched cells in and out of a held
//! set cycled on the arid epochs of seed 22. Picard iteration (with geometric steps, Anderson acceleration, continuation) was tried first
//! and is kept as `solve_picard`: damping cannot walk into the stiff arid cases (the Picard map's steepness is the
//! transmissivity's times the inverse of a Laplacian over the whole map), and the two agree to the cell where both converge
//! (`ground__tests.rs`). Tested against the Dupuit parabola and the Ghyben-Herzberg lens.
//!
//! THE STORM AND THE MANTLE (11-27, after the first realm run: springs on 80 % of the land against Fan's 15 %, the baseflow index 0.10-0.19 against
//! Beck's 0.49-0.77). `Storm` carries the infiltration-excess share as a family (Weibull intensity of a mean and a shape; the exponential `exp(-K / i)`
//! at shape 1, which is the default and the old number to the bit) and `Set::mantle` (on by default since 11-28; off: the old ground water, bit for bit) puts the
//! weathered mantle of a land that carries a soil on top of its beds: saprolite and the fissured layer on crystalline rock, a clay saprolite on a lava
//! old enough to have made a soil, and the least conductive layer of it as the surface's limit against the storm. Design: HANDOFF-FIRST-PRINCIPLES.md
//! "THE WEATHERED MANTLE: SOURCES READ" (M1-M3) and "THE STORM: SOURCES READ"; sources source notes: regolith-k.md, fissured-layer.md and
//! storm-intensity.md.
//!
//! THE HILLSLOPE INSIDE THE CELL (11-28, after the springs test: a 1 km cell "at a spring" is a cell whose streams the map cannot draw). `Set::hillslope` (`Hillslope`,
//! off by default: the old ground water, bit for bit) gives a cell where the surface sheds part of its rain a drain at its own streams' stage under its mean ground,
//! with the conductance of the hillslope's Dupuit parabola (`solve_with`, `Drains`); the water it takes is spring water in the pass's book; the cell's share at the ground
//! is the stretch of its hillslope where the table (Carlston's parabola) stands over the ground (Roering's nonlinear creep profile). Design:
//! HANDOFF-FIRST-PRINCIPLES.md "THE HILLSLOPE INSIDE THE CELL: SOURCES READ AND DESIGN" and the lead's amendment; sources source notes: stream-spacing.md (Carlston 1963,
//! Luijendijk 2022, Perron et al. 2008 and 2009) and hillslope-creep.md (Roering et al. 2007, Grieve et al. 2016, the diffusivity without life); the check of its derivation
//! and the measurements: target/planet-cache/hillslope-report.md.

use super::denude;
use libm::{exp, fabs, lgamma, log, pow, sqrt, tgamma};

/// Seconds in a year (Julian), as `tube::YEAR_S`.
pub const YEAR_S: f64 = 365.25 * 86_400.0;

/// K [m/s] = k [m2] x 9.8e6: rho g / mu of fresh water at 20 C and Earth's gravity (Freeze & Cherry 1979 Table 2.3, as in groundwater.md and
/// regolith-k.md's conventions). The mantle's printed conductivities are measured on Earth; they go to permeability with this factor, and from
/// permeability to the planet's own conductivity with `Set::k_m_yr` (L4), so a world of another gravity carries them scaled by g / 9.8.
pub const K_PER_K_M2_EARTH: f64 = 9.8e6;

// ---------------------------------------------------------------------------
// The profile: how conductive the rock is, from the surface down
// ---------------------------------------------------------------------------

/// One stratum of a column's rock, top down: its thickness, the hydraulic conductivity it has at the reference depth
/// (`Set::z_ref_m`) and above, m/yr, and its porosity (pore volume over bulk volume).
#[derive(Clone, Copy, Debug)]
pub struct Stratum {
    pub th_m: f64,
    pub k_m_yr: f64,
    pub porosity: f64,
}

/// The integral of the conductivity over depth, tabled: `I(d)` = the transmissivity of the rock from the surface to depth `d`
/// (m2/yr), `J(d)` its integral, `W(d)` the pore water over the same depth (m). All three are exact on the table's points and
/// piecewise linear (`I`, `W`) or quadratic (`J`) between them; the points include every stratum's edge.
#[derive(Clone, Debug)]
pub struct Profile {
    depth: Vec<f64>,
    i: Vec<f64>,
    j: Vec<f64>,
    w: Vec<f64>,
}

/// How permeability falls with depth: `f(z)` times the stratum's value at the reference depth. An exponential from the surface to
/// `z_t_m` (finite at the surface, no singularity), the power law of the continental crust below it, joined where they meet:
///   f(z) = exp(-(z - z_ref) / z_e)            z <= z_t
///   f(z) = f(z_t) (z_t / z)^p                 z > z_t.
/// Saar & Manga 2004 (abstract): k = 5e-13 m2 exp(-z / 0.25 km) for z up to 0.8 km, the power law k = 1e-14 m2 (z / 1 km)^-3.2 of
/// Manning & Ingebritsen below, "a smooth transition at z = 0.8 km". The reference depth is Gleeson et al. 2011's "on the order of
/// 100 m", the depth the lithology classes' permeabilities stand for (judgment: the class value is the permeability AT it).
#[derive(Clone, Copy, Debug)]
pub struct DepthLaw {
    pub z_ref_m: f64,
    pub z_e_m: f64,
    pub z_t_m: f64,
    pub p: f64,
}

impl Default for DepthLaw {
    fn default() -> DepthLaw {
        DepthLaw { z_ref_m: 100.0, z_e_m: 250.0, z_t_m: 800.0, p: 3.2 }
    }
}

impl DepthLaw {
    /// A law with no fall (a uniform rock): `f` is 1 everywhere.
    pub fn flat() -> DepthLaw {
        DepthLaw { z_ref_m: 0.0, z_e_m: f64::INFINITY, z_t_m: f64::INFINITY, p: 1.0 }
    }

    pub fn f(&self, z: f64) -> f64 {
        if z <= self.z_t_m {
            exp(-(z - self.z_ref_m) / self.z_e_m)
        } else {
            exp(-(self.z_t_m - self.z_ref_m) / self.z_e_m) * pow(self.z_t_m / z, self.p)
        }
    }

    /// The integral of `f` from depth `a` to `b` (0 <= a <= b), m.
    pub fn integral(&self, a: f64, b: f64) -> f64 {
        if b <= a {
            return 0.0;
        }
        let mut s = 0.0;
        // the exponential part, up to z_t
        let (lo, hi) = (a, b.min(self.z_t_m));
        if hi > lo {
            if self.z_e_m.is_finite() {
                s += self.z_e_m * (exp(-(lo - self.z_ref_m) / self.z_e_m) - exp(-(hi - self.z_ref_m) / self.z_e_m));
            } else {
                s += hi - lo;
            }
        }
        // the power-law part, past z_t
        let (lo, hi) = (a.max(self.z_t_m), b);
        if hi > lo {
            let f_t = if self.z_e_m.is_finite() { exp(-(self.z_t_m - self.z_ref_m) / self.z_e_m) } else { 1.0 };
            let pw = self.p;
            let tail = if pw == 1.0 { self.z_t_m * libm::log(hi / lo) } else { pow(self.z_t_m, pw) * (pow(lo, 1.0 - pw) - pow(hi, 1.0 - pw)) / (pw - 1.0) };
            s += f_t * tail;
        }
        s
    }
}

impl Profile {
    /// The profile of `strata` (top down; below them `below`, a stratum of no thickness given: it runs on to `d_max_m`),
    /// with the conductivity of each stratum following the depth law, the tables running to `d_max_m`.
    pub fn new(strata: &[Stratum], below: Stratum, law: DepthLaw, d_max_m: f64) -> Profile {
        Profile::new_layered(strata, &[], below, law, d_max_m)
    }

    /// `new` with a depth law of each stratum's own (`laws[k]` for `strata[k]`; a stratum past the end of `laws`, and `below`, follow `law`). WATER TABLE v2: a
    /// lava pile keeps its permeability kilometres down while the rocks around it follow the realm's law (`Set::depth_law_of`). Every law is a function of the depth
    /// under the ground, so a stratum's conductivity at depth z is its value at the reference depth times its law's `f(z)`.
    pub fn new_layered(strata: &[Stratum], laws: &[DepthLaw], below: Stratum, law: DepthLaw, d_max_m: f64) -> Profile {
        // the edges: every stratum's, the reference depth, a geometric ladder (12 a decade) from 0.25 m
        let mut edges: Vec<f64> = vec![0.0];
        let mut a = 0.0;
        for s in strata {
            a += s.th_m.max(0.0);
            if a < d_max_m {
                edges.push(a);
            } else {
                break;
            }
        }
        edges.push(d_max_m);
        for l in std::iter::once(&law).chain(laws.iter()) {
            for z in [l.z_ref_m, l.z_t_m] {
                if z > 0.0 && z < d_max_m {
                    edges.push(z);
                }
            }
        }
        let mut d = 0.25;
        while d < d_max_m {
            edges.push(d);
            d *= 1.2115; // 10^(1/12)
        }
        edges.sort_by(|x, y| x.partial_cmp(y).unwrap());
        edges.dedup_by(|x, y| fabs(*x - *y) < 1.0e-9);
        // each stratum's top and bottom
        let mut tops: Vec<(f64, f64, Stratum, DepthLaw)> = Vec::with_capacity(strata.len() + 1);
        let mut a = 0.0;
        for (k, s) in strata.iter().enumerate() {
            let b = a + s.th_m.max(0.0);
            if s.th_m > 0.0 {
                tops.push((a, b, *s, laws.get(k).copied().unwrap_or(law)));
            }
            a = b;
        }
        tops.push((a, f64::INFINITY, below, law));
        let (mut i, mut w) = (Vec::with_capacity(edges.len()), Vec::with_capacity(edges.len()));
        for &d in &edges {
            let (mut ii, mut ww) = (0.0, 0.0);
            for &(top, bot, s, sl) in &tops {
                if top >= d {
                    break;
                }
                let b = bot.min(d);
                ii += s.k_m_yr * sl.integral(top, b);
                ww += s.porosity * (b - top);
            }
            i.push(ii);
            w.push(ww);
        }
        // J: the integral of the piecewise-linear I
        let mut j = vec![0.0; edges.len()];
        for k in 1..edges.len() {
            j[k] = j[k - 1] + 0.5 * (i[k - 1] + i[k]) * (edges[k] - edges[k - 1]);
        }
        Profile { depth: edges, i, j, w }
    }

    /// A profile of one uniform rock: conductivity `k` and porosity `n` to `d_max_m`, no depth law (a test's, the
    /// analytic island's).
    pub fn uniform(k_m_yr: f64, porosity: f64, d_max_m: f64) -> Profile {
        let s = Stratum { th_m: 0.0, k_m_yr, porosity };
        Profile::new(&[], s, DepthLaw::flat(), d_max_m)
    }

    /// The tables (depth, I, J, W), for a record of a pass (`from_tables` rebuilds the profile from them).
    pub fn tables(&self) -> (&[f64], &[f64], &[f64], &[f64]) {
        (&self.depth, &self.i, &self.j, &self.w)
    }

    pub fn from_tables(depth: Vec<f64>, i: Vec<f64>, j: Vec<f64>, w: Vec<f64>) -> Profile {
        Profile { depth, i, j, w }
    }

    pub fn d_max_m(&self) -> f64 {
        *self.depth.last().unwrap()
    }

    fn seg(&self, d: f64) -> usize {
        // the segment [depth[k], depth[k+1]] holding d (d within the table)
        let k = self.depth.partition_point(|&x| x <= d);
        k.saturating_sub(1).min(self.depth.len() - 2)
    }

    /// `I(d)`: the transmissivity from the surface down to depth `d`, m2/yr (constant past the table: the rock is
    /// taken as not conducting below it).
    pub fn cum_t(&self, d: f64) -> f64 {
        if d <= 0.0 {
            return 0.0;
        }
        let dm = self.d_max_m();
        if d >= dm {
            return *self.i.last().unwrap();
        }
        let k = self.seg(d);
        let f = (d - self.depth[k]) / (self.depth[k + 1] - self.depth[k]);
        self.i[k] + f * (self.i[k + 1] - self.i[k])
    }

    /// `J(d)`, the integral of `I`; past the table `I` is constant so `J` grows linearly.
    pub fn cum_j(&self, d: f64) -> f64 {
        if d <= 0.0 {
            return 0.0;
        }
        let dm = self.d_max_m();
        if d >= dm {
            return *self.j.last().unwrap() + *self.i.last().unwrap() * (d - dm);
        }
        let k = self.seg(d);
        let (x0, x1) = (self.depth[k], self.depth[k + 1]);
        let (i0, i1) = (self.i[k], self.i[k + 1]);
        let s = (d - x0).max(0.0);
        self.j[k] + i0 * s + 0.5 * (i1 - i0) / (x1 - x0) * s * s
    }

    /// The pore water between the surface and depth `d`, m (porosity integrated).
    pub fn pore_m(&self, d: f64) -> f64 {
        if d <= 0.0 {
            return 0.0;
        }
        if d >= self.d_max_m() {
            return *self.w.last().unwrap();
        }
        let k = self.seg(d);
        let f = (d - self.depth[k]) / (self.depth[k + 1] - self.depth[k]);
        self.w[k] + f * (self.w[k + 1] - self.w[k])
    }

    /// The conductivity at depth `d`, m/yr (the slope of `I`).
    pub fn k_at(&self, d: f64) -> f64 {
        let dm = self.d_max_m();
        if d >= dm {
            return 0.0;
        }
        let k = self.seg(d.max(0.0));
        (self.i[k + 1] - self.i[k]) / (self.depth[k + 1] - self.depth[k])
    }

    /// The transmissivity of the fresh water under a ground at `z_m` over the sea whose water table stands `h_m` over it, with
    /// salt water at density ratio `delta` (= rho_f / (rho_s - rho_f)): the rock between the table (depth z - h) and the
    /// interface (depth z + delta h, the Ghyben-Herzberg depth under the sea level), m2/yr.
    pub fn transmissivity(&self, z_m: f64, h_m: f64, delta: f64) -> f64 {
        let h = h_m.clamp(0.0, z_m.max(0.0));
        self.cum_t(z_m + delta * h) - self.cum_t(z_m - h)
    }

    /// The Kirchhoff potential: the integral of `transmissivity` over the head from 0 to `h_m` (m3/yr). The flux of a lens to
    /// the sea over a distance s is `potential / s` per metre of shore, exactly where the transmissivity itself goes to zero.
    pub fn potential(&self, z_m: f64, h_m: f64, delta: f64) -> f64 {
        let h = h_m.clamp(0.0, z_m.max(0.0));
        let up = if delta > 1.0e-9 { (self.cum_j(z_m + delta * h) - self.cum_j(z_m)) / delta } else { self.cum_t(z_m) * h };
        up - (self.cum_j(z_m) - self.cum_j(z_m - h))
    }

    /// The pore water of the water-bearing rock under the water table at `h_m` over the sea, down to the interface, m.
    pub fn water_m(&self, z_m: f64, h_m: f64, delta: f64) -> f64 {
        let h = h_m.clamp(0.0, z_m.max(0.0));
        self.pore_m(z_m + delta * h) - self.pore_m(z_m - h)
    }
}

// ---------------------------------------------------------------------------
// The solver
// ---------------------------------------------------------------------------

/// The numerics' settings: not laws; the tolerances and the floors.
#[derive(Clone, Copy, Debug)]
pub struct Numerics {
    /// Picard iterations at most; the head's change under which they stop, m.
    pub max_outer: usize,
    /// Active-set rounds at most for one set of links.
    pub max_active: usize,
    /// The Picard round from which a held cell is not let go.
    pub freeze_after: usize,
    /// Plain Picard from the ground's own head (the most the water-bearing rock can carry), no damping, no acceleration, no cell let go of the
    /// seepage face: the heads rise round after round and never pass the answer (the transmissivity grows with the head), so it ends.
    pub monotone: bool,
    /// Newton-Krylov (the exact Jacobian, BiCGSTAB, an incomplete-Cholesky preconditioner of the Picard matrix, a line search) in place of the Picard
    /// iteration: the Picard map's steepness is the transmissivity's times the inverse of a Laplacian over the whole map, which damping cannot walk
    /// into in the stiff, arid cases (`solve_picard`, kept for the comparison).
    pub newton: bool,
    /// Newton rounds at most, and the scaled residual (m: the head a cell's own conductance would move by to balance it) it stops at.
    pub max_newton: usize,
    pub resid_tol_m: f64,
    /// THE CONTINUATION: the transmissivity's dependence on the head is brought in by stages, T = T_ref^(1 - theta) T(h)^theta from the heads each stage starts at, theta
    /// from `stages[0]` to 1: the Picard map's steepness is theta times the true one's, so the stiff problems (a transmissivity that grows a thousandfold between
    /// a deep table and a shallow one) are walked into rather than jumped. Each stage but the last stops at `stage_tol_m`.
    pub stages: [f64; 4],
    pub stage_tol_m: f64,
    /// The first step length of the plain step, as a share of the answer's distance.
    pub step0: f64,
    /// Anderson acceleration's depth (0: the plain damped Picard step).
    pub anderson: usize,
    pub tol_m: f64,
    /// THE RESCUE: whether `solve` falls back to a continuation in the recharge (first the same rounds on from where they stopped, `rescue_extend` more; then `rescue_ladder`; then the pseudo-transient `ptc_loop`) when its plain Newton rounds end at the cap without a steady state. A pass
    /// that closes in the plain rounds is never touched (bit for bit); off, a pass that does not close ends as it always did. The ladder starts at `rescue_top` times the recharge,
    /// brings it down by stages of at most `rescue_rounds` Newton rounds, each closing to `rescue_stage_tol_m`, in at most `rescue_stages` stages.
    // judgment (numerical): the ladder's own numbers (a continuation's step is no law).
    pub rescue: bool,
    pub rescue_top: f64,
    pub rescue_rounds: usize,
    pub rescue_stage_tol_m: f64,
    pub rescue_stages: usize,
    /// The first fallback: the plain Newton rounds go on from where they stopped, this many more (a pass that is slow, not stalled, closes here; 0: none).
    // judgment (numerical): 350, so that the plain cap and this make 500 rounds (the two recorded passes it closed took 174 and 193 in all; the mantle report's cap of 1000 closed five of seven, in 174-185).
    pub rescue_extend: usize,
    /// The most Newton rounds all the stages of the ladder may use together.
    // judgment (numerical): 5000 (WATER TABLE v2, 12-02; was 600, over the 274 the slowest recorded ladder needed then). The Hawaiian lava law makes thin sheets
    // of young lava (32 m of 4e5 m/yr on a basement ten thousand times tighter) whose table sits at the sheet's base: the present of seed 25 at N = 32
    // (recorded, target/planet-cache/wt2-dump-s25-e23.txt) needs 670 ladder rounds, that of seed 29 with its hillslope drains (target/planet-cache/wt2-dump-s29d-e23.txt) about
    // 2,800; neither closed at 600 by any fallback (the pseudo-transient rounds after the ladder do not close them either). A pass that closes inside the
    // old budget is not touched. (Tried and dropped, 12-02: a per-cell cut of the step at a decade of T, a Newton step taken in T, the drains brought in by
    // stages from the undrained answer: none closed the recorded passes.) The stages at most `rescue_stages` go with it from 80 to 400 (the seed 29 pass was closed
    // at 400; not measured how many it used).
    pub rescue_budget: usize,
    /// THE RESCUE'S LAST FALLBACK (`ptc_loop`, tried where the ladder does not close): the initial pseudo-time regularisation and the rounds at most (0: none).
    // judgment (numerical): mu0 0.05 closed both recorded passes the ladder cannot (167 and 969 rounds; 1.0 ran away on one; Kelley & Keyes 1998 give the rule that moves mu, not its start), 3000 rounds.
    pub ptc_mu0: f64,
    pub ptc_rounds: usize,
    /// Conjugate-gradient iterations at most and the relative residual they stop at.
    pub max_cg: usize,
    pub cg_tol: f64,
    /// The same inside the iterations (the last solve, which the fluxes are read from, uses `cg_tol`).
    pub cg_tol_loop: f64,
    /// The least transmissivity a cell is given, m2/yr (numerical: a cell at the sea's edge with no water has none).
    // judgment (numerical): 1e-3 m2/yr, under a millionth of a rock that conducts at all.
    pub t_min_m2_yr: f64,
    /// The nearest a shore is to a land cell's centre, as a share of the cell (numerical).
    pub shore_min: f64,
}

impl Default for Numerics {
    fn default() -> Numerics {
        Numerics { max_outer: 120, max_active: 60, freeze_after: 25, monotone: false, newton: true, max_newton: 150, resid_tol_m: 1.0e-5, stages: [0.25, 0.5, 0.75, 1.0], stage_tol_m: 1.0, step0: 0.5, anderson: 4, tol_m: 0.05, rescue: true, rescue_top: 32.0, rescue_rounds: 60, rescue_stage_tol_m: 1.0e-2, rescue_stages: 400, rescue_extend: 350, rescue_budget: 5000, ptc_mu0: 0.05, ptc_rounds: 3000, max_cg: 6000, cg_tol: 1.0e-11, cg_tol_loop: 1.0e-6, t_min_m2_yr: 1.0e-3, shore_min: 0.1 }
    }
}

/// The ground of a pass: a map of `w` x `h` square cells `dx_m` a side. `z_m` is the ground over the sea (a cell at or under
/// 0 is sea), `block` the index of the cell's profile, `recharge_m_yr` the water that reaches its water table.
pub struct Grid<'a> {
    pub w: usize,
    pub h: usize,
    pub dx_m: f64,
    pub z_m: &'a [f64],
    pub block: &'a [u32],
    pub recharge_m_yr: &'a [f64],
}

/// What a pass found.
#[derive(Clone, Debug, Default)]
pub struct Solution {
    /// The water table over the sea, m, on land cells (0 on sea cells).
    pub head_m: Vec<f64>,
    /// Land cells where the table stands at the ground: a spring or a stream's seep.
    pub spring: Vec<bool>,
    /// The water each land cell gives to the surface (springs) and to the sea (shore cells), m3/yr.
    pub spring_m3_yr: Vec<f64>,
    pub coast_m3_yr: Vec<f64>,
    /// Totals, m3/yr: recharge on land, the springs', the coast's. The springs' total includes the water the hillslope's drains take (`stream_m3_yr`).
    pub recharge_m3_yr: f64,
    pub springs_m3_yr: f64,
    pub coast_total_m3_yr: f64,
    /// THE HILLSLOPE INSIDE THE CELL (`solve_with`'s drains; all 0 / NaN without them): the water each cell's own streams take, m3/yr, and its total over the land. It is
    /// part of `spring_m3_yr` and `springs_m3_yr` (the pass's book calls it spring water); these say how much of it it is. For a cell with a drain, `spring_m3_yr` is
    /// its streams' water and the ground's drain's together (whatever `spring` says) and `spring` means the WHOLE hillslope is saturated (`hill_sat` is 1).
    pub stream_m3_yr: Vec<f64>,
    pub streams_m3_yr: f64,
    /// For a cell with a drain (NaN elsewhere): the cell's supply over its transmissivity `N / T`, 1/m (the table's parabola); the SHARE OF ITS HILLSLOPE'S LENGTH where the
    /// table stands at or over the ground (0 to 1: the cell's share of land at the ground, `Hillslope::saturated_share`); and the mean depth to water under the
    /// unsaturated part, m. The cell's `head_m` is then the mean of the table clipped at the ground (the ground's mean less the mean depth over the whole hillslope, a
    /// saturated stretch counting 0), and under the stage where the regional flow draws it below its own streams (then `hill_sat` is 0 and no drain acts).
    pub hill_nt: Vec<f64>,
    pub hill_sat: Vec<f64>,
    pub hill_depth_m: Vec<f64>,
    /// Picard and conjugate-gradient iterations used, and whether the pass converged.
    pub outer: usize,
    pub cg: usize,
    pub converged: bool,
    /// Whether the plain Newton rounds ended at their cap and the rescue (`Numerics::rescue`) was run.
    pub rescued: bool,
    /// The largest residual of the steady equation over the free land cells at the answer, as the head it would move a cell by on its own
    /// conductance (m): the honest measure of how steady the answer is.
    pub resid_m: f64,
}

impl Solution {
    /// The balance of the pass: what went in less what came out, as a share of what went in.
    pub fn imbalance(&self) -> f64 {
        if self.recharge_m3_yr > 0.0 { (self.recharge_m3_yr - self.springs_m3_yr - self.coast_total_m3_yr) / self.recharge_m3_yr } else { 0.0 }
    }
}

/// A SPRING as a point (WATER TABLE v2): where the water that flows under drier land comes out at the margin of the ground the table stands at. `x_m`,
/// `y_m` are on the map (the cell `(i, j)`'s centre is at `((i + 0.5) dx, (j + 0.5) dx)`), `cell` the cell it comes out in, `q_m3_yr` the water that crosses
/// into that cell under the ground from its drier neighbours (`spring_points`).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct SpringPoint {
    pub x_m: f64,
    pub y_m: f64,
    pub cell: usize,
    pub q_m3_yr: f64,
}

/// THE SPRINGS AS POINTS of a pass (WATER TABLE v2). A land cell whose table stands at the ground (within `wet_m`) discharges two waters: its own recharge
/// and what reaches it from wetter cells (diffuse seepage of a wet lowland, a stream's baseflow), and the water that flows to it UNDER DRIER LAND, which comes
/// out at the margin where the table meets the ground: that is the spring. For every link from such a cell `i` to a land neighbour `j` whose table is deeper
/// than `wet_m` and higher than `i`'s, the flow `c (h_j - h_i)` (`c` the solver's own link: the harmonic mean of the two cells' transmissivities at their
/// heads) comes out on the line from `j` to `i` where the table of the dry side, carried on at its own slope, meets the ground: from `j`'s centre, the depth
/// at `j` over the rate the ground closes on the table along the line (ground slope less table slope, both read from `j`'s upslope neighbour `k` on the far
/// side, `k = 2j - i`, or from the link itself where `k` is not land), at most the whole link. Each such cell is one point, at the flow-weighted mean of its
/// links' points, carrying their flow. A cell at the ground with no drier neighbour above it (the inside of a wet lowland, the integer steps of its ground)
/// has no spring: its water is seepage. Points need no grid row: they sit where the dry side's table reaches the ground.
pub fn spring_points(g: &Grid, profiles: &[Profile], delta: f64, nu: &Numerics, head_m: &[f64], wet_m: f64) -> Vec<SpringPoint> {
    let (w, hh, dx) = (g.w, g.h, g.dx_m);
    let n = w * hh;
    let land = |i: usize| g.z_m[i] > 0.0;
    let depth = |i: usize| (g.z_m[i] - head_m[i]).max(0.0);
    let t: Vec<f64> = (0..n)
        .map(|i| if land(i) { profiles[g.block[i] as usize].transmissivity(g.z_m[i], head_m[i], delta).max(nu.t_min_m2_yr) } else { 0.0 })
        .collect();
    let mut out = Vec::new();
    for i in 0..n {
        if !land(i) || depth(i) > wet_m {
            continue;
        }
        let (xi, yi) = ((i % w) as i64, (i / w) as i64);
        let (mut q, mut sx, mut sy) = (0.0f64, 0.0f64, 0.0f64);
        for (dxs, dys) in [(1i64, 0i64), (-1, 0), (0, 1), (0, -1)] {
            let (xj, yj) = (xi + dxs, yi + dys);
            if xj < 0 || yj < 0 || xj >= w as i64 || yj >= hh as i64 {
                continue;
            }
            let j = (yj as usize) * w + xj as usize;
            if !land(j) || depth(j) <= wet_m || head_m[j] <= head_m[i] {
                continue;
            }
            let c = 2.0 * t[i] * t[j] / (t[i] + t[j]);
            let qj = c * (head_m[j] - head_m[i]);
            // the slopes along the line from j to i (positive: falling toward i), read on j's far side where it is land
            let (xk, yk) = (xj + dxs, yj + dys);
            let k = if xk >= 0 && yk >= 0 && xk < w as i64 && yk < hh as i64 { Some((yk as usize) * w + xk as usize) } else { None };
            let (gz, gh) = match k {
                Some(k) if land(k) => ((g.z_m[k] - g.z_m[j]) / dx, (head_m[k] - head_m[j]) / dx),
                _ => ((g.z_m[j] - g.z_m[i]) / dx, (head_m[j] - head_m[i]) / dx),
            };
            let s = if gz - gh > 0.0 { (depth(j) / (gz - gh)).min(dx) } else { dx };
            let (px, py) = ((xj as f64 + 0.5) * dx - dxs as f64 * s, (yj as f64 + 0.5) * dx - dys as f64 * s);
            q += qj;
            sx += qj * px;
            sy += qj * py;
        }
        if q > 0.0 {
            out.push(SpringPoint { x_m: sx / q, y_m: sy / q, cell: i, q_m3_yr: q });
        }
    }
    out
}

/// The links of every cell: east and south conductances (0 where there is no link), the shore conductance of each land
/// cell, and its diagonal.
struct Links {
    ce: Vec<f64>,
    cs: Vec<f64>,
    cc: Vec<f64>,
}

// ---------------------------------------------------------------------------
// The Newton-Krylov solver
// ---------------------------------------------------------------------------

/// One evaluation of the nonlinear system at a set of heads: the transmissivities and their slopes, the links and how each depends on the heads at its two
/// ends, the shore, and the residual `F` of every land cell (what it gains from its recharge and its neighbours less what goes to the sea: positive, the
/// head must rise).
struct Eval {
    t: Vec<f64>,
    tp: Vec<f64>,
    sf: Vec<f64>,
    ce: Vec<f64>,
    cs: Vec<f64>,
    dce_i: Vec<f64>,
    dce_j: Vec<f64>,
    dcs_i: Vec<f64>,
    dcs_j: Vec<f64>,
    f: Vec<f64>,
    d: Vec<f64>,
    /// The cell's own conductance scale (links and shore, without the drain): what its residual is measured against, in metres of head.
    sc: Vec<f64>,
    /// The ground's drain: the surface takes whatever stands over it at this many m3/yr per metre (a stiffness, large against the cell's own conductance
    /// and against its recharge), and whether the head is at or over the ground now (the drain is on).
    kappa: Vec<f64>,
    act: Vec<bool>,
    /// THE HILLSLOPE'S DRAIN (`Drains`): what the cell's own streams take at this head, m3/yr, and its slope in the head, m3/yr per m (0 where the cell has no
    /// drain or its head is under the streams' stage).
    hq: Vec<f64>,
    hd: Vec<f64>,
    /// The regularisation of the step (the pseudo-time of a transient continuation): `mu` times each cell's own scale is added to the Jacobian's diagonal,
    /// a Newton step as mu goes to 0 and a small safe step as it grows.
    mu: f64,
}

impl Eval {
    fn new(n: usize) -> Eval {
        Eval { t: vec![0.0; n], tp: vec![0.0; n], sf: vec![0.0; n], ce: vec![0.0; n], cs: vec![0.0; n], dce_i: vec![0.0; n], dce_j: vec![0.0; n], dcs_i: vec![0.0; n], dcs_j: vec![0.0; n], f: vec![0.0; n], d: vec![0.0; n], sc: vec![0.0; n], kappa: vec![0.0; n], act: vec![false; n], hq: vec![0.0; n], hd: vec![0.0; n], mu: 0.0 }
    }
}

fn eval(g: &Grid, profiles: &[Profile], delta: f64, nu: &Numerics, dr: Option<&Drains>, land: &[bool], head: &[f64], src: &[f64], e: &mut Eval) {
    let (w, hh) = (g.w, g.h);
    let n = w * hh;
    for i in 0..n {
        e.ce[i] = 0.0;
        e.cs[i] = 0.0;
        e.dce_i[i] = 0.0;
        e.dce_j[i] = 0.0;
        e.dcs_i[i] = 0.0;
        e.dcs_j[i] = 0.0;
        e.sf[i] = 0.0;
        e.f[i] = 0.0;
        e.d[i] = 0.0;
        e.hq[i] = 0.0;
        e.hd[i] = 0.0;
        if !land[i] {
            continue;
        }
        let p = &profiles[g.block[i] as usize];
        let (z, h) = (g.z_m[i], head[i]);
        let tt = p.transmissivity(z, h, delta);
        if tt > nu.t_min_m2_yr {
            e.t[i] = tt;
            // dT/dh = delta K(z + delta h) + K(z - h): the water-bearing rock's conductivity at the interface and at the table
            let hc = h.clamp(0.0, z.max(0.0));
            e.tp[i] = delta * p.k_at(z + delta * hc) + p.k_at(z - hc);
        } else {
            e.t[i] = nu.t_min_m2_yr;
            e.tp[i] = 0.0;
        }
    }
    // the faces
    for i in 0..n {
        if !land[i] {
            continue;
        }
        let (x, y) = (i % w, i / w);
        let mut sf = 0.0;
        for (j, ok, east) in [(i + 1, x + 1 < w, true), (i + w, y + 1 < hh, false)] {
            if !ok {
                continue;
            }
            if land[j] {
                let (a, b) = (e.t[i], e.t[j]);
                let c = 2.0 * a * b / (a + b);
                let (da, db) = (2.0 * b * b / ((a + b) * (a + b)) * e.tp[i], 2.0 * a * a / ((a + b) * (a + b)) * e.tp[j]);
                if east {
                    e.ce[i] = c;
                    e.dce_i[i] = da;
                    e.dce_j[i] = db;
                } else {
                    e.cs[i] = c;
                    e.dcs_i[i] = da;
                    e.dcs_j[i] = db;
                }
            } else {
                sf += shore_inv(g, nu, i, j);
            }
        }
        if x > 0 && !land[i - 1] {
            sf += shore_inv(g, nu, i, i - 1);
        }
        if y > 0 && !land[i - w] {
            sf += shore_inv(g, nu, i, i - w);
        }
        e.sf[i] = sf;
    }
    // the residual and the scale
    for i in 0..n {
        if !land[i] {
            continue;
        }
        let (x, y) = (i % w, i / w);
        let hi = head[i];
        let mut f = src[i];
        let mut d = 0.0;
        if x + 1 < w && land[i + 1] {
            f += e.ce[i] * (head[i + 1] - hi);
            d += e.ce[i];
        }
        if x > 0 && land[i - 1] {
            f += e.ce[i - 1] * (head[i - 1] - hi);
            d += e.ce[i - 1];
        }
        if y + 1 < hh && land[i + w] {
            f += e.cs[i] * (head[i + w] - hi);
            d += e.cs[i];
        }
        if y > 0 && land[i - w] {
            f += e.cs[i - w] * (head[i - w] - hi);
            d += e.cs[i - w];
        }
        if e.sf[i] > 0.0 {
            let p = &profiles[g.block[i] as usize];
            f -= p.potential(g.z_m[i], hi, delta) * e.sf[i];
            d += e.t[i] * e.sf[i];
        }
        // THE HILLSLOPE'S DRAIN (`Drains`, only where the pass was given them): the cell's own streams, at their stage under the cell's mean ground, take
        // 3 T (h - stage) / L^2 of every square metre of the cell, with T the cell's own transmissivity at its head (cut off at the ground, where T stops
        // growing). A drain takes water and gives none: nothing happens at a head under the stage. The scale `sc` stays the links' and the shore's (the flux
        // the residual is held to is then as tight as it always was: the drain's conductance, a hundred times the links', does not loosen it), except for a
        // cell with no link at all (an island of one cell), where it is a millionth of the drain's.
        let d_links = d;
        if let Some(dr) = dr {
            let s = dr.stage_m[i];
            if s.is_finite() && hi > s {
                let c = 3.0 / (dr.l_m[i] * dr.l_m[i]) * g.dx_m * g.dx_m;
                let tp = if hi < g.z_m[i] { e.tp[i] } else { 0.0 };
                e.hq[i] = c * e.t[i] * (hi - s);
                e.hd[i] = c * (e.t[i] + tp * (hi - s));
                f -= e.hq[i];
                d += e.hd[i];
            }
        }
        // THE SEEPAGE FACE as a drain at the ground (a smooth stand-in for the complementarity condition: the surface takes what stands over it, at a
        // stiffness so large that the head over the ground is a thousandth of a metre or under): one equation for every land cell, no switching
        let kap = 1.0e4 * d + 1.0e3 * src[i] + 1.0;
        e.kappa[i] = kap;
        e.sc[i] = if e.hd[i] > 0.0 { d_links.max(1.0e-6 * e.hd[i]) } else { d.max(1.0e-30) };
        e.act[i] = hi >= g.z_m[i];
        if e.act[i] {
            f -= kap * (hi - g.z_m[i]);
            d += kap;
        }
        e.f[i] = f;
        e.d[i] = d.max(1.0e-30);
    }
}

/// The inverse of the share of a cell that lies between its centre and the shore on the side of sea cell `j` (the shore where the ground crosses the sea).
fn shore_inv(g: &Grid, nu: &Numerics, i: usize, j: usize) -> f64 {
    let (zi, zj) = (g.z_m[i], -g.z_m[j]);
    1.0 / (zi / (zi + zj)).clamp(nu.shore_min, 1.0)
}

/// The product `-J v` for the free cells (v is zero elsewhere): the Jacobian of `F` with the links' own dependence on the heads.
fn minus_jv(g: &Grid, land: &[bool], free: &[bool], e: &Eval, head: &[f64], v: &[f64], out: &mut [f64]) {
    let (w, hh) = (g.w, g.h);
    let n = w * hh;
    for o in out.iter_mut() {
        *o = 0.0;
    }
    for i in 0..n {
        if !land[i] {
            continue;
        }
        let x = i % w;
        let y = i / w;
        if x + 1 < w && land[i + 1] {
            let j = i + 1;
            if free[i] || free[j] {
                let dq = e.ce[i] * (v[j] - v[i]) + (head[j] - head[i]) * (e.dce_i[i] * v[i] + e.dce_j[i] * v[j]);
                if free[i] {
                    out[i] -= dq;
                }
                if free[j] {
                    out[j] += dq;
                }
            }
        }
        if y + 1 < hh && land[i + w] {
            let j = i + w;
            if free[i] || free[j] {
                let dq = e.cs[i] * (v[j] - v[i]) + (head[j] - head[i]) * (e.dcs_i[i] * v[i] + e.dcs_j[i] * v[j]);
                if free[i] {
                    out[i] -= dq;
                }
                if free[j] {
                    out[j] += dq;
                }
            }
        }
        if free[i] {
            // the shore: the flux is the potential over the distance, its slope the transmissivity
            out[i] += e.t[i] * e.sf[i] * v[i];
            // the hillslope's drain, where it is on
            if e.hd[i] != 0.0 {
                out[i] += e.hd[i] * v[i];
            }
            // the drain at the ground, where it is on
            if e.act[i] {
                out[i] += e.kappa[i] * v[i];
            }
            // the regularisation
            out[i] += e.mu * e.d[i] * v[i];
        }
    }
}

/// The incomplete-Cholesky (no fill) factor of the symmetric matrix of the links (the Picard matrix of the free cells).
struct Ic0 {
    dd: Vec<f64>,
}

impl Ic0 {
    fn new(g: &Grid, free: &[bool], e: &Eval) -> Ic0 {
        let (w, n) = (g.w, g.w * g.h);
        let mut dd = vec![0.0f64; n];
        for i in 0..n {
            if !free[i] {
                continue;
            }
            let (cx, cy) = (i % w, i / w);
            let mut d = e.d[i] * (1.0 + e.mu);
            if cx > 0 && free[i - 1] {
                d -= e.ce[i - 1] * e.ce[i - 1] / dd[i - 1];
            }
            if cy > 0 && free[i - w] {
                d -= e.cs[i - w] * e.cs[i - w] / dd[i - w];
            }
            dd[i] = if d > 1.0e-12 * e.d[i] { d } else { e.d[i] * (1.0 + e.mu) };
        }
        Ic0 { dd }
    }

    fn apply(&self, g: &Grid, free: &[bool], e: &Eval, r: &[f64], z: &mut [f64]) {
        let (w, hh) = (g.w, g.h);
        let n = w * hh;
        for i in 0..n {
            if !free[i] {
                z[i] = 0.0;
                continue;
            }
            let (cx, cy) = (i % w, i / w);
            let mut s = r[i];
            if cx > 0 && free[i - 1] {
                s += e.ce[i - 1] * z[i - 1];
            }
            if cy > 0 && free[i - w] {
                s += e.cs[i - w] * z[i - w];
            }
            z[i] = s / self.dd[i];
        }
        for i in (0..n).rev() {
            if !free[i] {
                continue;
            }
            let (cx, cy) = (i % w, i / w);
            let mut s = 0.0;
            if cx + 1 < w && free[i + 1] {
                s += e.ce[i] * z[i + 1];
            }
            if cy + 1 < hh && free[i + w] {
                s += e.cs[i] * z[i + w];
            }
            z[i] += s / self.dd[i];
        }
    }
}

/// Solve `K x = b` for the free cells by right-preconditioned BiCGSTAB (K = -J); returns the iterations used.
fn bicgstab(g: &Grid, land: &[bool], free: &[bool], e: &Eval, head: &[f64], ic: &Ic0, b: &[f64], x: &mut [f64], rtol: f64, max_it: usize) -> usize {
    let n = g.w * g.h;
    let dot = |a: &[f64], c: &[f64]| -> f64 { (0..n).filter(|&i| free[i]).map(|i| a[i] * c[i]).sum() };
    for v in x.iter_mut() {
        *v = 0.0;
    }
    let mut r: Vec<f64> = (0..n).map(|i| if free[i] { b[i] } else { 0.0 }).collect();
    let rhat = r.clone();
    let bn = sqrt(dot(&r, &r)).max(1.0e-300);
    let (mut rho, mut alpha, mut om) = (1.0f64, 1.0f64, 1.0f64);
    let (mut v, mut p) = (vec![0.0f64; n], vec![0.0f64; n]);
    let (mut y, mut s, mut zz, mut t) = (vec![0.0f64; n], vec![0.0f64; n], vec![0.0f64; n], vec![0.0f64; n]);
    let mut it = 0;
    while it < max_it {
        if sqrt(dot(&r, &r)) <= rtol * bn {
            break;
        }
        let rho_new = dot(&rhat, &r);
        if rho_new == 0.0 || !rho_new.is_finite() {
            break;
        }
        let beta = (rho_new / rho) * (alpha / om);
        for i in 0..n {
            if free[i] {
                p[i] = r[i] + beta * (p[i] - om * v[i]);
            }
        }
        ic.apply(g, free, e, &p, &mut y);
        minus_jv(g, land, free, e, head, &y, &mut v);
        let d = dot(&rhat, &v);
        if d == 0.0 || !d.is_finite() {
            break;
        }
        alpha = rho_new / d;
        for i in 0..n {
            if free[i] {
                s[i] = r[i] - alpha * v[i];
            }
        }
        if sqrt(dot(&s, &s)) <= rtol * bn {
            for i in 0..n {
                if free[i] {
                    x[i] += alpha * y[i];
                }
            }
            it += 1;
            break;
        }
        ic.apply(g, free, e, &s, &mut zz);
        minus_jv(g, land, free, e, head, &zz, &mut t);
        let tt = dot(&t, &t);
        if tt == 0.0 || !tt.is_finite() {
            break;
        }
        om = dot(&t, &s) / tt;
        for i in 0..n {
            if free[i] {
                x[i] += alpha * y[i] + om * zz[i];
                r[i] = s[i] - om * t[i];
            }
        }
        rho = rho_new;
        it += 1;
        if om == 0.0 {
            break;
        }
    }
    it
}

/// What a run of Newton rounds did: the rounds used (the last round's number, the one that found the residual under the tolerance counted), the Krylov iterations, the
/// scaled residual it last measured and whether it ended under the tolerance.
struct Rounds {
    used: usize,
    cg: usize,
    resid: f64,
    converged: bool,
}

/// THE NEWTON ROUNDS (the loop of `solve`): from `head`, at most `rounds` rounds on the system with recharge `src`, stopping when the scaled residual is under `tol_m`. The
/// regularisation `mu` (a pseudo-time) is local to the run and starts at 0.
fn newton_loop(g: &Grid, profiles: &[Profile], delta: f64, nu: &Numerics, dr: Option<&Drains>, land: &[bool], src: &[f64], head: &mut [f64], rounds: usize, tol_m: f64) -> Rounds {
    let n = g.w * g.h;
    let mut run = Rounds { used: 0, cg: 0, resid: f64::INFINITY, converged: false };
    let mut e = Eval::new(n);
    let mut e2 = Eval::new(n);
    let (mut delta_h, mut trial) = (vec![0.0f64; n], vec![0.0f64; n]);
    let mut rhs = vec![0.0f64; n];
    let mut mu = 0.0f64;
    for it in 0..rounds {
        run.used = it + 1;
        eval(g, profiles, delta, nu, dr, land, head, src, &mut e);
        let (mut res, mut merit0) = (0.0f64, 0.0f64);
        for i in 0..n {
            if land[i] {
                let r = e.f[i] / e.sc[i];
                res = res.max(fabs(r));
                merit0 += r * r;
            }
        }
        run.resid = res;
        if res < tol_m {
            run.converged = true;
            break;
        }
        // the Newton step, K delta = F, regularised by `mu` (a pseudo-time: a small safe step where Newton's is not a descent of the residual, which
        // is where a thousandfold transmissivity meets a kink of the strata); mu falls as steps are accepted whole and rises where none is
        for i in 0..n {
            rhs[i] = if land[i] { e.f[i] } else { 0.0 };
        }
        let mut accepted = false;
        let mut tau = 1.0f64;
        for _attempt in 0..8 {
            e.mu = mu;
            let ic = Ic0::new(g, land, &e);
            run.cg += bicgstab(g, land, land, &e, head, &ic, &rhs, &mut delta_h, 1.0e-3, 400);
            // the line search on the scaled residual; the heads kept over the sea level
            tau = 1.0;
            accepted = false;
            for _ in 0..8 {
                for i in 0..n {
                    trial[i] = head[i];
                    if land[i] {
                        trial[i] = (head[i] + tau * delta_h[i]).max(0.0);
                    }
                }
                eval(g, profiles, delta, nu, dr, land, &trial, src, &mut e2);
                let mut m = 0.0f64;
                for i in 0..n {
                    if land[i] {
                        let r = e2.f[i] / e2.sc[i];
                        m += r * r;
                    }
                }
                if m.is_finite() && m < merit0 * (1.0 - 1.0e-4 * tau) {
                    accepted = true;
                    break;
                }
                tau *= 0.5;
            }
            if accepted {
                // a whole step: trust Newton more; a short one: keep the regularisation
                mu = if tau >= 0.5 { if mu < 1.0e-3 { 0.0 } else { mu * 0.125 } } else { mu };
                break;
            }
            mu = (mu * 8.0).clamp(0.05, 1.0e4);
        }
        if !accepted {
            // (no descent at any regularisation: the smallest step along the last, so that the iteration may still leave the plateau)
            for i in 0..n {
                if land[i] {
                    trial[i] = (head[i] + tau * delta_h[i]).max(0.0);
                }
            }
        }
        head.copy_from_slice(&trial);
    }
    run
}

/// PSEUDO-TRANSIENT CONTINUATION with switched evolution relaxation (Kelley & Keyes 1998): the Newton step regularised by `mu` times each cell's own scale (the
/// implicit step of a pseudo-time), taken whole, `mu` following the residual (`mu` times the ratio of the new residual to the old), so that the early rounds are the
/// steady state's physical approach from the ground's own head (a stable implicit step) and the late rounds, as the residual falls, are Newton's. No line search: the
/// step is what the dynamics do, whatever the merit. At most `rounds` rounds; returns the rounds, the Krylov iterations and whether the residual went under `tol_m`.
fn ptc_loop(g: &Grid, profiles: &[Profile], delta: f64, nu: &Numerics, dr: Option<&Drains>, land: &[bool], src: &[f64], head: &mut [f64], rounds: usize, tol_m: f64) -> Rounds {
    let n = g.w * g.h;
    let mut run = Rounds { used: 0, cg: 0, resid: f64::INFINITY, converged: false };
    let mut e = Eval::new(n);
    let (mut delta_h, mut rhs) = (vec![0.0f64; n], vec![0.0f64; n]);
    let mut mu = nu.ptc_mu0;
    let mut res_old = f64::INFINITY;
    for it in 0..rounds {
        run.used = it + 1;
        e.mu = mu;
        eval(g, profiles, delta, nu, dr, land, head, src, &mut e);
        let mut res = 0.0f64;
        for i in 0..n {
            if land[i] {
                res = res.max(fabs(e.f[i] / e.sc[i]));
            }
        }
        run.resid = res;
        if res < tol_m {
            run.converged = true;
            break;
        }
        if res_old.is_finite() {
            mu = (mu * res / res_old).clamp(1.0e-9, 1.0e6);
        }
        res_old = res;
        e.mu = mu;
        for i in 0..n {
            rhs[i] = if land[i] { e.f[i] } else { 0.0 };
        }
        let ic = Ic0::new(g, land, &e);
        run.cg += bicgstab(g, land, land, &e, head, &ic, &rhs, &mut delta_h, 1.0e-3, 400);
        for i in 0..n {
            if land[i] {
                head[i] = (head[i] + delta_h[i]).max(0.0);
            }
        }
    }
    run
}

/// THE RESCUE (`Numerics::rescue`): what `solve` falls back to when its plain Newton rounds end at the cap without a steady state. A continuation in the recharge, from
/// the easy wet state to the true one: the recharge is multiplied by `rescue_top` (the table hugs the ground and Newton from the ground's own head is at home), and
/// brought down by stages, each from the heads the stage before it ended at, each to the looser `rescue_stage_tol_m`, the last (the true recharge) to `resid_tol_m`. A stage
/// that does not close in `rescue_rounds` rounds is retried from the last good heads with the square root of the step (the multiplier falls the less); the stages stop at
/// `rescue_budget` rounds in all. The table rises with the recharge, so each stage is a small walk from the one before; but the path can fold (one recorded pass, seed 25 at
/// N = 16, epoch 8, solves at 1.016 times its recharge and not at 1.0 to the tenth part of a percent of it: no step is small enough), and then the ladder gives up and
/// `ptc_loop` is tried. `head` is left the answer's heads when it converged, as the plain rounds left it when it did not; returns the rounds and Krylov iterations it used
/// and whether the true recharge closed.
fn rescue_ladder(g: &Grid, profiles: &[Profile], delta: f64, nu: &Numerics, dr: Option<&Drains>, land: &[bool], src: &[f64], head: &mut [f64]) -> (usize, usize, bool) {
    let n = g.w * g.h;
    let (mut rounds, mut cg) = (0usize, 0usize);
    let mut lam = nu.rescue_top.max(1.0);
    let mut ratio = 2.0f64;
    // (from the ground's own head, as the plain run starts)
    let mut good: Vec<f64> = (0..n).map(|i| if land[i] { g.z_m[i] } else { 0.0 }).collect();
    let mut lam_good = f64::INFINITY;
    for _stage in 0..nu.rescue_stages {
        if rounds >= nu.rescue_budget {
            break;
        }
        let scaled: Vec<f64> = src.iter().map(|&x| x * lam).collect();
        let last = lam <= 1.0;
        let tol = if last { nu.resid_tol_m } else { nu.rescue_stage_tol_m };
        let mut trial = good.clone();
        let run = newton_loop(g, profiles, delta, nu, dr, land, &scaled, &mut trial, nu.rescue_rounds, tol);
        rounds += run.used;
        cg += run.cg;
        if run.converged {
            good = trial;
            lam_good = lam;
            if last {
                head.copy_from_slice(&good);
                return (rounds, cg, true);
            }
            // (an easy stage lets the step grow a little)
            if run.used * 3 < nu.rescue_rounds {
                ratio = (ratio * ratio.sqrt()).min(8.0);
            }
            lam = (lam / ratio).max(1.0);
        } else {
            // retry from the last good heads with a shorter step; give up where the step has shrunk to nothing
            ratio = ratio.sqrt();
            if ratio < 1.0 + 1.0e-3 {
                break;
            }
            lam = if lam_good.is_finite() { (lam_good / ratio).max(1.0) } else { lam * ratio };
        }
    }
    // (not closed: `head` is left as the plain rounds left it)
    (rounds, cg, false)
}

/// THE SOLVER: Newton-Krylov on the nonlinear system, the seepage face a stiff drain at the ground (module doc). Starts from the ground's own head. The plain Newton
/// rounds (`newton_loop`, at most `Numerics::max_newton`) are the solver; a pass that closes in them is the answer, bit for bit as before. A pass whose rounds end at the cap
/// without a steady state (the stiff arid cases of the weathered mantle, `Set::mantle`) is handed to `Numerics::rescue`'s fallbacks, in order: the same rounds on from
/// where they stopped with the regularisation started again (`rescue_extend`), the continuation in the recharge (`rescue_ladder`), the pseudo-transient rounds
/// (`ptc_loop`); `Solution::rescued` says they were run, `Solution::converged` whether any closed it (if none did, the plain rounds' own heads are returned, as before).
pub fn solve(g: &Grid, profiles: &[Profile], delta: f64, nu: &Numerics, warm: Option<&[f64]>) -> Solution {
    solve_with(g, profiles, delta, nu, warm, None)
}

/// `solve` with THE HILLSLOPE INSIDE THE CELL (`Hillslope`, `Drains`): with `drains` a cell that has a drain loses to its own streams, at their stage, what its
/// hillslope would (module doc, HILLSLOPE). With `None` it is `solve`, bit for bit. The rule is in the Newton-Krylov solver only: `solve_picard` (kept for the
/// comparison) does not carry the drain, so a pass given drains is solved by Newton-Krylov even where `Numerics::newton` is off.
///
/// What the answer says of a cell with a drain: the water its streams take (`Solution::stream_m3_yr`) is spring water in the pass's own book, so it is in `spring_m3_yr`
/// of its cell and in `springs_m3_yr` (`imbalance` closes with the formula it always had, and the baseflow, the streams' runoff of a cell and the balance read it with no
/// change); `hill_sat` is the share of its hillslope at the ground, `hill_depth_m` the mean depth to water under the rest, `head_m` the mean table clipped at the ground,
/// and `spring` is true where the WHOLE hillslope is saturated (so `spring` still implies a depth of nil and a head at the ground). A cell without a drain is as before.
pub fn solve_with(g: &Grid, profiles: &[Profile], delta: f64, nu: &Numerics, warm: Option<&[f64]>, drains: Option<&Drains>) -> Solution {
    if !nu.newton && drains.is_none() {
        return solve_picard(g, profiles, delta, nu, warm);
    }
    let dr = drains;
    let (w, hh) = (g.w, g.h);
    let n = w * hh;
    let dx = g.dx_m;
    let land: Vec<bool> = (0..n).map(|i| g.z_m[i] > 0.0).collect();
    let src: Vec<f64> = (0..n).map(|i| if land[i] { g.recharge_m_yr[i] * dx * dx } else { 0.0 }).collect();
    // (from the ground's own head, the most the rock can carry: a warm start from another epoch's heads may be far from this one's answer, and Newton
    // from there can leave its basin)
    let _ = warm;
    let mut head: Vec<f64> = (0..n).map(|i| if land[i] { g.z_m[i] } else { 0.0 }).collect();
    let mut sol = Solution { head_m: vec![0.0; n], spring: vec![false; n], spring_m3_yr: vec![0.0; n], coast_m3_yr: vec![0.0; n], stream_m3_yr: vec![0.0; n], hill_nt: vec![f64::NAN; n], hill_sat: vec![f64::NAN; n], hill_depth_m: vec![f64::NAN; n], ..Solution::default() };
    sol.recharge_m3_yr = src.iter().sum();
    let mut e = Eval::new(n);
    let run = newton_loop(g, profiles, delta, nu, dr, &land, &src, &mut head, nu.max_newton, nu.resid_tol_m);
    sol.outer = run.used;
    sol.cg = run.cg;
    sol.resid_m = run.resid;
    sol.converged = run.converged;
    // (the plain Newton ended at its cap: the continuation of the stiff cases, `rescue_ladder`; a pass that closed above is not touched)
    if !sol.converged && nu.rescue {
        sol.rescued = true;
        // (1) the same rounds, on: a pass whose plain rounds were slow and not stalled closes here (a larger cap, but from the heads the rounds ended at)
        if nu.rescue_extend > 0 {
            let mut more = head.clone();
            let run = newton_loop(g, profiles, delta, nu, dr, &land, &src, &mut more, nu.rescue_extend, nu.resid_tol_m);
            sol.outer += run.used;
            sol.cg += run.cg;
            if run.converged {
                head.copy_from_slice(&more);
                sol.converged = true;
            }
        }
    }
    if !sol.converged && nu.rescue {
        // (2) the ladder, (3) the pseudo-transient rounds
        let (rounds, cg, ok) = rescue_ladder(g, profiles, delta, nu, dr, &land, &src, &mut head);
        sol.outer += rounds;
        sol.cg += cg;
        sol.converged = ok;
        if !ok && nu.ptc_rounds > 0 {
            let mut h2: Vec<f64> = (0..n).map(|i| if land[i] { g.z_m[i] } else { 0.0 }).collect();
            let run = ptc_loop(g, profiles, delta, nu, dr, &land, &src, &mut h2, nu.ptc_rounds, nu.resid_tol_m);
            sol.outer += run.used;
            sol.cg += run.cg;
            if run.converged {
                head.copy_from_slice(&h2);
                sol.converged = true;
            }
        }
    }
    // the answer: the heads (under the ground), the springs (what the drain takes) and the shore
    eval(g, profiles, delta, nu, dr, &land, &head, &src, &mut e);
    let mut res = 0.0f64;
    for i in 0..n {
        if !land[i] {
            continue;
        }
        res = res.max(fabs(e.f[i] / e.sc[i]));
        sol.head_m[i] = head[i].min(g.z_m[i]);
        let drained = if e.act[i] { e.kappa[i] * (head[i] - g.z_m[i]) } else { 0.0 };
        // THE HILLSLOPE'S DRAIN: a cell that has one. The water its own streams take is spring water in the book; its supply (what the drain and the ground's drain
        // took) is its table's parabola, which gives the share of the hillslope at the ground, the depth under the rest, and the mean table clipped at the ground
        if let Some(d) = dr.filter(|d| d.stage_m[i].is_finite()) {
            let (z, hq) = (g.z_m[i], e.hq[i]);
            let supply = hq + drained;
            if supply > 0.0 {
                sol.spring_m3_yr[i] = supply;
                sol.springs_m3_yr += supply;
            }
            sol.spring[i] = false;
            if hq > 0.0 {
                sol.stream_m3_yr[i] = hq;
                sol.streams_m3_yr += hq;
                let nt = supply / (dx * dx) / e.t[i];
                let law = d.law_at(i);
                let f = law.saturated_share(d.e_m_yr[i], nt);
                let depth = law.mean_unsaturated_depth_m(d.e_m_yr[i], nt);
                sol.hill_nt[i] = nt;
                sol.hill_sat[i] = f;
                sol.hill_depth_m[i] = depth;
                sol.head_m[i] = z - (1.0 - f) * depth;
                sol.spring[i] = f >= 1.0;
            } else {
                // (the regional flow holds the table under the cell's own streams: they are dry or losing, nothing is added)
                sol.hill_nt[i] = 0.0;
                sol.hill_sat[i] = 0.0;
                sol.hill_depth_m[i] = (z - sol.head_m[i]).max(0.0);
            }
        } else {
            // a cell is a spring where the surface takes water from it
            sol.spring[i] = drained > 1.0e-9 * (1.0 + src[i]);
            if sol.spring[i] {
                sol.spring_m3_yr[i] = drained;
                sol.springs_m3_yr += drained;
            }
        }
        let c = profiles[g.block[i] as usize].potential(g.z_m[i], head[i].min(g.z_m[i]), delta) * e.sf[i];
        sol.coast_m3_yr[i] = c;
        sol.coast_total_m3_yr += c;
    }
    sol.resid_m = res;
    sol
}

/// Solve the pass. `warm` is a head field to start from (the epoch before's), `delta` the salt water's density ratio.
pub fn solve_picard(g: &Grid, profiles: &[Profile], delta: f64, nu: &Numerics, warm: Option<&[f64]>) -> Solution {
    let (w, hh) = (g.w, g.h);
    let n = w * hh;
    let dx = g.dx_m;
    let land: Vec<bool> = (0..n).map(|i| g.z_m[i] > 0.0).collect();
    let mut head = vec![0.0f64; n];
    for i in 0..n {
        if land[i] {
            let z = g.z_m[i];
            head[i] = match warm {
                Some(wm) if !nu.monotone && wm.len() == n && wm[i] > 0.0 => wm[i].min(z),
                _ => z,
            };
        }
    }
    let mut seep = vec![false; n];
    let src: Vec<f64> = (0..n).map(|i| if land[i] { g.recharge_m_yr[i] * dx * dx } else { 0.0 }).collect();
    let mut sol = Solution { head_m: vec![0.0; n], spring: vec![false; n], spring_m3_yr: vec![0.0; n], coast_m3_yr: vec![0.0; n], stream_m3_yr: vec![0.0; n], hill_nt: vec![f64::NAN; n], hill_sat: vec![f64::NAN; n], hill_depth_m: vec![f64::NAN; n], ..Solution::default() };
    sol.recharge_m3_yr = src.iter().sum();
    let mut omega = 0.5f64;
    let mut last_change = f64::INFINITY;
    let mut last_change2 = f64::INFINITY;
    let mut hist: Vec<(Vec<f64>, Vec<f64>)> = Vec::new();
    let mut step_i = vec![nu.step0; n];
    let mut prev_f = vec![0.0f64; n];
    let mut tmat = vec![0.0f64; n];
    let mut links = Links { ce: vec![0.0; n], cs: vec![0.0; n], cc: vec![0.0; n] };
    let mut x = head.clone();
    let mut t_ref = vec![0.0f64; n];
    let mut href = head.clone();
    'stages: for (stage, &theta) in nu.stages.iter().enumerate() {
    let last_stage = stage + 1 == nu.stages.len();
    // the stage's reference: the heads it starts at
    href.copy_from_slice(&head);
    for i in 0..n {
        if land[i] {
            t_ref[i] = profiles[g.block[i] as usize].transmissivity(g.z_m[i], head[i], delta).max(nu.t_min_m2_yr);
        }
    }
    last_change = f64::INFINITY;
    last_change2 = f64::INFINITY;
    omega = 0.5;
    hist.clear();
    for v in step_i.iter_mut() {
        *v = nu.step0;
    }
    for v in prev_f.iter_mut() {
        *v = 0.0;
    }
    for outer in 0..nu.max_outer {
        sol.outer += 1;
        // the transmissivities at the heads now, the links
        for i in 0..n {
            if land[i] {
                let p = &profiles[g.block[i] as usize];
                let tt = p.transmissivity(g.z_m[i], head[i], delta).max(nu.t_min_m2_yr);
                tmat[i] = if theta < 1.0 { pow(t_ref[i], 1.0 - theta) * pow(tt, theta) } else { tt };
            }
        }
        build_links(g, profiles, delta, nu, &land, &head, &tmat, &mut links, theta, &href);
        // THE SEEPAGE FACE for these links: the cells held at the ground are found by the primal-dual active-set iteration (with
        // fixed links it is a monotone complementarity problem, whose iteration ends in a finite number of steps)
        x.copy_from_slice(&head);
        for i in 0..n {
            if seep[i] {
                x[i] = g.z_m[i];
            }
        }
        // (after `freeze_after` Picard rounds a held cell is no longer let go: a cell at the seepage face's edge flips at every round of a tight rock's
        // iteration, and the held set then only grows, which ends)
        let (cg_used, changed_any) = active_solve(g, &land, &mut seep, &links, &src, &mut x, nu, nu.cg_tol_loop, outer < nu.freeze_after);
        sol.cg += cg_used;
        let mut change = 0.0f64;
        for i in 0..n {
            if land[i] {
                change = change.max(fabs(x[i] - head[i]));
            }
        }
        // (the damping: a change that does not fall is the iteration overshooting a steep transmissivity: shorten the step;
        // lengthen it only when the change has fallen against the two before, so that a two-cycle cannot lengthen it)
        if change > 0.999 * last_change.min(last_change2) && change > nu.tol_m {
            omega = (omega * 0.6).max(0.25);
        } else if change < 0.5 * last_change.min(last_change2) {
            omega = (omega * 1.25).min(1.0);
        }
        last_change2 = last_change;
        last_change = change;
        // THE UPDATE: Anderson acceleration of the Picard map (depth `nu.anderson` of the steps before; the history is dropped when
        // the held cells changed, for the map is another then), the plain damped step where there is no history
        let f_now: Vec<f64> = (0..n).map(|i| if land[i] && !seep[i] { x[i] - head[i] } else { 0.0 }).collect();
        if changed_any {
            hist.clear();
        }
        hist.push((head.clone(), f_now.clone()));
        if hist.len() > nu.anderson + 1 {
            hist.remove(0);
        }
        // (the plain step: each cell has its own step length, lengthened while its answer lies the same way round at every round (a head creeping up to
        // a steep transmissivity) and halved when it flips (an overshoot): Jacobs' delta-bar-delta rule; and geometric where the head and the answer are
        // orders apart, the transmissivity being a steep function of the head)
        for i in 0..n {
            if land[i] && !seep[i] {
                step_i[i] = if f_now[i] * prev_f[i] > 0.0 { (step_i[i] * 1.4).min(4.0) } else if f_now[i] * prev_f[i] < 0.0 { (step_i[i] * 0.5).max(0.05) } else { step_i[i] };
            }
        }
        prev_f.copy_from_slice(&f_now);
        let mut next: Vec<f64> = (0..n)
            .map(|i| {
                let (h0, h1) = (head[i], x[i]);
                if nu.monotone {
                    h1
                } else if land[i] && !seep[i] && h0 > 1.0e-3 && h1 > 1.0e-3 && (h0 > 1.5 * h1 || h1 > 1.5 * h0) {
                    let w = step_i[i].min(1.0);
                    exp((1.0 - w) * libm::log(h0) + w * libm::log(h1))
                } else {
                    h0 + step_i[i] * f_now[i]
                }
            })
            .collect();
        if !nu.monotone && hist.len() >= 2 {
            let m = hist.len() - 1;
            let dx: Vec<Vec<f64>> = (0..m).map(|j| (0..n).map(|i| hist[j + 1].0[i] - hist[j].0[i]).collect()).collect();
            let df: Vec<Vec<f64>> = (0..m).map(|j| (0..n).map(|i| hist[j + 1].1[i] - hist[j].1[i]).collect()).collect();
            let mut a = vec![vec![0.0f64; m]; m];
            let mut b = vec![0.0f64; m];
            for p in 0..m {
                for q in 0..m {
                    a[p][q] = df[p].iter().zip(&df[q]).map(|(u, v)| u * v).sum();
                }
                b[p] = df[p].iter().zip(&f_now).map(|(u, v)| u * v).sum();
            }
            let tr: f64 = (0..m).map(|p| a[p][p]).sum::<f64>() / m as f64;
            for p in 0..m {
                a[p][p] += 1.0e-8 * tr + 1.0e-30;
            }
            if let Some(gam) = small_solve(a, b) {
                // (Anderson's own mixing is 1: the damping `omega` is for the plain step alone)
                let mut cand: Vec<f64> = (0..n).map(|i| head[i] + f_now[i]).collect();
                for j in 0..m {
                    for i in 0..n {
                        cand[i] -= gam[j] * (dx[j][i] + df[j][i]);
                    }
                }
                // (kept only if it does not run away from the plain step)
                let (mut worst, mut plain) = (0.0f64, 0.0f64);
                for i in 0..n {
                    if land[i] && !seep[i] {
                        worst = worst.max(fabs(cand[i] - head[i]));
                        plain = plain.max(fabs(next[i] - head[i]));
                    }
                }
                if worst.is_finite() && worst <= 5.0 * plain.max(nu.tol_m) {
                    next = cand;
                } else {
                    hist.clear();
                }
            }
        }
        for i in 0..n {
            if land[i] {
                head[i] = if seep[i] { g.z_m[i] } else { next[i].clamp(0.0, g.z_m[i]) };
            }
        }
        if change < (if last_stage { nu.tol_m } else { nu.stage_tol_m }) {
            if last_stage {
                sol.converged = true;
            }
            break;
        }
    }
    if last_stage {
        break 'stages;
    }
    }
    // the final field: one solve with the last transmissivities for the fluxes
    for i in 0..n {
        if land[i] {
            let p = &profiles[g.block[i] as usize];
            tmat[i] = p.transmissivity(g.z_m[i], head[i], delta).max(nu.t_min_m2_yr);
        }
    }
    build_links(g, profiles, delta, nu, &land, &head, &tmat, &mut links, 1.0, &head);
    // (one last solve with the links of the heads in hand, undamped: the fluxes below are then those of a field that balances
    // exactly, to the conjugate gradient's tolerance, whatever the Picard iteration stopped at)
    x.copy_from_slice(&head);
    for i in 0..n {
        if seep[i] {
            x[i] = g.z_m[i];
        }
    }
    let (cg_used, _) = active_solve(g, &land, &mut seep, &links, &src, &mut x, nu, nu.cg_tol, true);
    sol.cg += cg_used;
    for i in 0..n {
        if land[i] {
            head[i] = if seep[i] { g.z_m[i] } else { x[i].min(g.z_m[i]) };
        }
    }
    for i in 0..n {
        if !land[i] {
            continue;
        }
        sol.head_m[i] = head[i];
        sol.spring[i] = seep[i];
        if seep[i] {
            let f = net_out(g, &land, &links, &src, &head, i).max(0.0);
            sol.spring_m3_yr[i] = f;
            sol.springs_m3_yr += f;
        }
        let c = links.cc[i] * head[i];
        sol.coast_m3_yr[i] = c;
        sol.coast_total_m3_yr += c;
    }
    // the steady equation's residual at the answer, with the links rebuilt at it
    for i in 0..n {
        if land[i] {
            let p = &profiles[g.block[i] as usize];
            tmat[i] = p.transmissivity(g.z_m[i], head[i], delta).max(nu.t_min_m2_yr);
        }
    }
    build_links(g, profiles, delta, nu, &land, &head, &tmat, &mut links, 1.0, &head);
    for i in 0..n {
        if land[i] && !seep[i] {
            let (cx, cy) = (i % w, i / w);
            let mut d = links.cc[i];
            if cx + 1 < w && land[i + 1] {
                d += links.ce[i];
            }
            if cx > 0 && land[i - 1] {
                d += links.ce[i - 1];
            }
            if cy + 1 < hh && land[i + w] {
                d += links.cs[i];
            }
            if cy > 0 && land[i - w] {
                d += links.cs[i - w];
            }
            let r = fabs(net_out(g, &land, &links, &src, &head, i)) / d.max(1.0e-30);
            sol.resid_m = sol.resid_m.max(r);
        }
    }
    sol
}

/// The links between the land cells (the harmonic mean of the two transmissivities, a square cell's width over its length
/// being 1) and between a land cell and the sea (the Kirchhoff potential over the distance to the shore).
fn build_links(g: &Grid, profiles: &[Profile], delta: f64, nu: &Numerics, land: &[bool], head: &[f64], t: &[f64], l: &mut Links, theta: f64, href: &[f64]) {
    let (w, hh) = (g.w, g.h);
    for i in 0..w * hh {
        l.ce[i] = 0.0;
        l.cs[i] = 0.0;
        l.cc[i] = 0.0;
        if !land[i] {
            continue;
        }
        let (x, y) = (i % w, i / w);
        let shore = |j: usize, cc: &mut f64| {
            // the shore: where the ground crosses the sea level between the two cell centres
            let (zi, zj) = (g.z_m[i], -g.z_m[j]);
            let f = (zi / (zi + zj)).clamp(nu.shore_min, 1.0);
            let hp = head[i].max(1.0e-4);
            let p = &profiles[g.block[i] as usize];
            let c_now = p.potential(g.z_m[i], hp, delta) / hp / f;
            *cc += if theta < 1.0 {
                let hr = href[i].max(1.0e-4);
                let c_ref = p.potential(g.z_m[i], hr, delta) / hr / f;
                pow(c_ref.max(1.0e-30), 1.0 - theta) * pow(c_now.max(1.0e-30), theta)
            } else {
                c_now
            };
        };
        let mut cc = 0.0;
        if x + 1 < w {
            let j = i + 1;
            if land[j] {
                l.ce[i] = 2.0 * t[i] * t[j] / (t[i] + t[j]);
            } else {
                shore(j, &mut cc);
            }
        }
        if y + 1 < hh {
            let j = i + w;
            if land[j] {
                l.cs[i] = 2.0 * t[i] * t[j] / (t[i] + t[j]);
            } else {
                shore(j, &mut cc);
            }
        }
        if x > 0 && !land[i - 1] {
            shore(i - 1, &mut cc);
        }
        if y > 0 && !land[i - w] {
            shore(i - w, &mut cc);
        }
        l.cc[i] = cc;
    }
}

/// Solve the linear system for these links with the seepage face found by the primal-dual active-set iteration: the free cells whose solved head is over the
/// ground join the held set, the held cells that would have to take water in leave it, until neither happens (a finite number of rounds for these
/// links: the problem is a monotone complementarity problem). `x` is the start and the answer; returns the conjugate-gradient iterations and whether the
/// held set changed.
fn active_solve(g: &Grid, land: &[bool], seep: &mut [bool], links: &Links, src: &[f64], x: &mut [f64], nu: &Numerics, tol: f64, release: bool) -> (usize, bool) {
    let n = g.w * g.h;
    let mut cg = 0usize;
    let mut changed_any = false;
    for _round in 0..nu.max_active {
        cg += pcg(g, land, seep, links, src, x, nu, tol);
        let mut flips: Vec<(usize, bool)> = Vec::new();
        for i in 0..n {
            if !land[i] {
                continue;
            }
            if !seep[i] && x[i] > g.z_m[i] {
                flips.push((i, true));
            } else if release && seep[i] && net_out(g, land, links, src, x, i) < -1.0e-9 * (1.0 + src[i]) {
                flips.push((i, false));
            }
        }
        if flips.is_empty() {
            break;
        }
        for (i, to) in flips {
            seep[i] = to;
            x[i] = if to { g.z_m[i] } else { g.z_m[i] - 1.0e-6 };
        }
        changed_any = true;
    }
    (cg, changed_any)
}

/// The water a cell gives to its neighbours and the sea, less what it takes in: recharge + the links' inflow at the heads
/// `x` (m3/yr): positive for a cell that gives water to the surface (a spring) when its head is held.
fn net_out(g: &Grid, land: &[bool], l: &Links, src: &[f64], x: &[f64], i: usize) -> f64 {
    let (w, hh) = (g.w, g.h);
    let (cx, cy) = (i % w, i / w);
    let mut f = src[i];
    if cx + 1 < w && land[i + 1] {
        f += l.ce[i] * (x[i + 1] - x[i]);
    }
    if cx > 0 && land[i - 1] {
        f += l.ce[i - 1] * (x[i - 1] - x[i]);
    }
    if cy + 1 < hh && land[i + w] {
        f += l.cs[i] * (x[i + w] - x[i]);
    }
    if cy > 0 && land[i - w] {
        f += l.cs[i - w] * (x[i - w] - x[i]);
    }
    f - l.cc[i] * x[i]
}

/// Solve the linear system of the free cells by conjugate gradients, incomplete-Cholesky preconditioned (no fill); the held cells' heads (`seep`,
/// at the ground) and the sea's (0) are the boundary. `x` is the start and the answer. Returns the iterations used.
fn pcg(g: &Grid, land: &[bool], seep: &[bool], l: &Links, src: &[f64], x: &mut [f64], nu: &Numerics, tol: f64) -> usize {
    let (w, hh) = (g.w, g.h);
    let n = w * hh;
    let free: Vec<bool> = (0..n).map(|i| land[i] && !seep[i]).collect();
    // diagonal and right-hand side
    let mut diag = vec![0.0f64; n];
    let mut b = vec![0.0f64; n];
    for i in 0..n {
        if !free[i] {
            continue;
        }
        let (cx, cy) = (i % w, i / w);
        let mut d = l.cc[i];
        let mut rhs = src[i];
        let mut link = |c: f64, j: usize| {
            d += c;
            if !free[j] && land[j] {
                rhs += c * x[j];
            }
        };
        if cx + 1 < w && land[i + 1] {
            link(l.ce[i], i + 1);
        }
        if cx > 0 && land[i - 1] {
            link(l.ce[i - 1], i - 1);
        }
        if cy + 1 < hh && land[i + w] {
            link(l.cs[i], i + w);
        }
        if cy > 0 && land[i - w] {
            link(l.cs[i - w], i - w);
        }
        diag[i] = d.max(1.0e-30);
        b[i] = rhs;
    }
    let apply = |v: &[f64], out: &mut [f64]| {
        for i in 0..n {
            if !free[i] {
                out[i] = 0.0;
                continue;
            }
            let (cx, cy) = (i % w, i / w);
            let mut s = diag[i] * v[i];
            if cx + 1 < w && free[i + 1] {
                s -= l.ce[i] * v[i + 1];
            }
            if cx > 0 && free[i - 1] {
                s -= l.ce[i - 1] * v[i - 1];
            }
            if cy + 1 < hh && free[i + w] {
                s -= l.cs[i] * v[i + w];
            }
            if cy > 0 && free[i - w] {
                s -= l.cs[i - w] * v[i - w];
            }
            out[i] = s;
        }
    };
    let mut r = vec![0.0f64; n];
    let mut ax = vec![0.0f64; n];
    apply(x, &mut ax);
    let mut bnorm = 0.0;
    for i in 0..n {
        if free[i] {
            r[i] = b[i] - ax[i];
            bnorm += b[i] * b[i];
        }
    }
    let bnorm = sqrt(bnorm).max(1.0e-30);
    // the incomplete Cholesky factor with no fill (IC(0)) of the free cells: D_i = a_ii - sum over the lower neighbours of c^2 / D_j
    let mut dd = vec![0.0f64; n];
    for i in 0..n {
        if !free[i] {
            continue;
        }
        let (cx, cy) = (i % w, i / w);
        let mut d = diag[i];
        if cx > 0 && free[i - 1] {
            d -= l.ce[i - 1] * l.ce[i - 1] / dd[i - 1];
        }
        if cy > 0 && free[i - w] {
            d -= l.cs[i - w] * l.cs[i - w] / dd[i - w];
        }
        dd[i] = if d > 1.0e-12 * diag[i] { d } else { diag[i] };
    }
    let precond = |r: &[f64], z: &mut [f64]| {
        for i in 0..n {
            if !free[i] {
                z[i] = 0.0;
                continue;
            }
            let (cx, cy) = (i % w, i / w);
            let mut s = r[i];
            if cx > 0 && free[i - 1] {
                s += l.ce[i - 1] * z[i - 1];
            }
            if cy > 0 && free[i - w] {
                s += l.cs[i - w] * z[i - w];
            }
            z[i] = s / dd[i];
        }
        // (z now holds w = (D + L)^-1 r; the backward sweep gives z = w + D^-1 sum_upper c z)
        for i in (0..n).rev() {
            if !free[i] {
                continue;
            }
            let (cx, cy) = (i % w, i / w);
            let mut s = 0.0;
            if cx + 1 < w && free[i + 1] {
                s += l.ce[i] * z[i + 1];
            }
            if cy + 1 < hh && free[i + w] {
                s += l.cs[i] * z[i + w];
            }
            z[i] += s / dd[i];
        }
    };
    let mut z = vec![0.0f64; n];
    let mut p = vec![0.0f64; n];
    precond(&r, &mut z);
    let mut rz = 0.0;
    for i in 0..n {
        if free[i] {
            p[i] = z[i];
            rz += r[i] * z[i];
        }
    }
    let mut ap = vec![0.0f64; n];
    let mut it = 0;
    while it < nu.max_cg {
        let rn: f64 = (0..n).filter(|&i| free[i]).map(|i| r[i] * r[i]).sum();
        if sqrt(rn) <= tol * bnorm {
            break;
        }
        apply(&p, &mut ap);
        let pap: f64 = (0..n).filter(|&i| free[i]).map(|i| p[i] * ap[i]).sum();
        if !(pap > 0.0) {
            break;
        }
        let alpha = rz / pap;
        for i in 0..n {
            if free[i] {
                x[i] += alpha * p[i];
                r[i] -= alpha * ap[i];
            }
        }
        precond(&r, &mut z);
        let mut rz_new = 0.0;
        for i in 0..n {
            if free[i] {
                rz_new += r[i] * z[i];
            }
        }
        let beta = rz_new / rz;
        rz = rz_new;
        for i in 0..n {
            if free[i] {
                p[i] = z[i] + beta * p[i];
            }
        }
        it += 1;
    }
    it
}

/// Solve a small dense system by Gaussian elimination with partial pivoting (`None` if singular).
fn small_solve(mut a: Vec<Vec<f64>>, mut b: Vec<f64>) -> Option<Vec<f64>> {
    let m = b.len();
    for c in 0..m {
        let piv = (c..m).max_by(|&i, &j| fabs(a[i][c]).partial_cmp(&fabs(a[j][c])).unwrap())?;
        if !(fabs(a[piv][c]) > 1.0e-300) {
            return None;
        }
        a.swap(c, piv);
        b.swap(c, piv);
        for r in c + 1..m {
            let f = a[r][c] / a[c][c];
            for k in c..m {
                a[r][k] -= f * a[c][k];
            }
            b[r] -= f * b[c];
        }
    }
    let mut x = vec![0.0; m];
    for r in (0..m).rev() {
        let mut s = b[r];
        for k in r + 1..m {
            s -= a[r][k] * x[k];
        }
        x[r] = s / a[r][r];
    }
    Some(x)
}

// ---------------------------------------------------------------------------
// THE LAWS: rock, age, conductivity, infiltration
// ---------------------------------------------------------------------------

/// What a bed is, for the water: Gleeson et al. 2011's hydrolithologies (Table 1) with the realm's lava split off by age.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Lith {
    /// Lava (flow, pillow, hyaloclastite): `Set::young_k`'s age law.
    Basalt,
    /// Plutonic, basement, metamorphic (any cooked bed).
    Crystalline,
    /// Debris younger than `Set::unconsolidated_myr`: coarse, mixed, fine.
    UnconsolidatedCoarse,
    Unconsolidated,
    UnconsolidatedFine,
    /// Debris older than that: lithified (siliciclastic sedimentary rock): coarse, mixed, fine.
    SiliciclasticCoarse,
    Siliciclastic,
    SiliciclasticFine,
    Carbonate,
    /// Gleeson leaves evaporites "not assigned".
    Evaporite,
    /// THE WEATHERED MANTLE (`Set::mantle`): the saprolite of a crystalline rock, the fissured layer under it, the clay saprolite of a lava. Their
    /// conductivities are `Mantle`'s (the layer's own mean, not a class value at 100 m).
    Saprolite,
    Fissured,
    LavaClay,
}

impl Lith {
    /// Whether the layer is the weathered mantle's (made by `Set::mantle_over`, not a bed of the column's stack).
    pub fn is_mantle(self) -> bool {
        matches!(self, Lith::Saprolite | Lith::Fissured | Lith::LavaClay)
    }
}

/// One bed for the water, top down in `profile_of`: its class, its age (years since it was laid), its thickness (bulk, m) and its porosity.
#[derive(Clone, Copy, Debug)]
pub struct Rock {
    pub lith: Lith,
    pub age_yr: f64,
    pub th_m: f64,
    pub porosity: f64,
}

// ---------------------------------------------------------------------------
// THE STORM: the intensity of the rain while it rains, as a family
// ---------------------------------------------------------------------------

/// The regularised lower incomplete gamma function P(a, x) by its series (x < a + 1).
fn gamma_p_series(a: f64, x: f64) -> f64 {
    let mut term = 1.0 / a;
    let mut sum = term;
    let mut n = 1.0;
    while n < 10_000.0 {
        term *= x / (a + n);
        sum += term;
        if fabs(term) < fabs(sum) * 1.0e-17 {
            break;
        }
        n += 1.0;
    }
    sum * exp(-x + a * log(x) - lgamma(a))
}

/// The regularised upper incomplete gamma function Q(a, x) by its continued fraction (Lentz's method; x >= a + 1).
fn gamma_q_fraction(a: f64, x: f64) -> f64 {
    const TINY: f64 = 1.0e-300;
    let mut b = x + 1.0 - a;
    let mut c = 1.0 / TINY;
    let mut d = 1.0 / b;
    let mut h = d;
    let mut i = 1.0;
    while i < 10_000.0 {
        let an = -i * (i - a);
        b += 2.0;
        d = an * d + b;
        if fabs(d) < TINY {
            d = TINY;
        }
        c = b + an / c;
        if fabs(c) < TINY {
            c = TINY;
        }
        d = 1.0 / d;
        let del = d * c;
        h *= del;
        if fabs(del - 1.0) < 1.0e-16 {
            break;
        }
        i += 1.0;
    }
    h * exp(-x + a * log(x) - lgamma(a))
}

/// The regularised upper incomplete gamma function Q(a, x) = Gamma(a, x) / Gamma(a), a > 0, x >= 0: the series of P for x < a + 1 and the
/// continued fraction of Q beyond it (the standard split; Press et al., Numerical Recipes 6.2). Q(a, 0) = 1; Q(1, x) = exp(-x).
pub fn gamma_q(a: f64, x: f64) -> f64 {
    if !(x > 0.0) {
        return if x.is_nan() { f64::NAN } else { 1.0 };
    }
    if x < a + 1.0 {
        (1.0 - gamma_p_series(a, x)).clamp(0.0, 1.0)
    } else {
        gamma_q_fraction(a, x).clamp(0.0, 1.0)
    }
}

/// THE STORM: the rain's intensity while it rains, a Weibull of mean `mean_mm_h` and `shape` (shape 1 is the exponential).
///
/// The share of the rain's net water that a ground taking up to `K` cannot soak in (infiltration excess, Horton 1933) is, for an intensity P of
/// density f, `E[(P - K)+] / E[P]`. For the exponential it is `exp(-K / i)`, printed in three open texts (storm-intensity.md section 1): Eagleson 1978e
/// (WRR 14:741) as restated in Andreou & Eagleson 1982 (MIT Parsons Lab Report 280, NASA NTRS 19830002202), p. 36, Eq. 3.8, in the limit of no
/// sorptivity, no capillary rise and a wet surface; Johnson, Entekhabi & Eagleson 1991 (Report 334, NTRS 19920004258), Eq. 1.9 and 1.15-1.18,
/// `exp(-kappa K(1) / E[P])`; and the JULES land model (Best et al. 2011, GMD 4:677, Sect. 4.1, p. 689, Eq. 48), `Y / R = exp(-eps K / R)`. In all
/// three `i` is the mean over the WETTED part of the cell and of the time (the grid mean over the wetted fraction), not the grid mean: it is
/// the mean intensity while it rains. The sorptivity term the realm leaves out only lowers the share (a dry soil takes more than K early in a
/// storm), so this is the upper bound the sources' own form gives. The exponential is Hawk & Eagleson 1992 (MIT Report 336) p. 31's.
///
/// A heavier tail is what the finest records show: at 5-minute resolution a Weibull of shape "close to 0.6 in most months" fits better than the
/// exponential (Kaczmarska, Isham & Onof 2014, p. 12; storm-intensity.md section 2). For the Weibull `S(x) = exp(-(x / scale)^shape)`, the mean
/// is `scale Gamma(1 + 1 / shape)`, and the integral of the survival function above K gives (mine; the reader's table of storm-intensity.md
/// section 2 is its check)
///
///   E[(P - K)+] / E[P] = Q(1 / shape, (K / scale)^shape),   scale = mean / Gamma(1 + 1 / shape),
///
/// Q the regularised upper incomplete gamma function (`gamma_q`). At shape 1 it is `exp(-K / mean)`, and the code keeps the old expression on
/// that path (bit for bit).
///
/// The default is the exponential of mean 5 mm/h: the realm's number before the family (judgment). The printed means: wet-hour means 1.43 mm/h
/// (wet tropics, Millaa Millaa, 2290 mm/yr) and 2.12 (arid, Fowlers Gap, 236 mm/yr) (Dunkerley 2019, abstract and pp. 348-349); US storm means,
/// 735 station-months, median 1.18, 10th to 90th percentile 0.48 to 2.61 (Hawk & Eagleson 1992, Table 7-5, with the dry hours inside a storm);
/// the rain cells inside storms 0.3 to 28 mm/h (same, Table 7-3). The mean falls as the averaging window grows (Dunkerley 2019 p. 349) and no law
/// for it in temperature or moisture was found (storm-intensity.md section 5): on a world that is not Earth it stays a judgment.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Storm {
    /// The mean intensity over the wet time and area, mm/h.
    pub mean_mm_h: f64,
    /// The Weibull shape: 1 the exponential, under 1 a heavier tail.
    pub shape: f64,
}

impl Default for Storm {
    fn default() -> Storm {
        // judgment: 5 mm/h, the exponential (what the realm used before the family; Sun et al. 2006 give daily intensities only, light days 3-5 and
        // heavy days 16-25 mm/day, and no hourly figure was found; the printed hourly means are 1.2 to 2.1, see above).
        Storm { mean_mm_h: 5.0, shape: 1.0 }
    }
}

impl Storm {
    /// The share of the net water that runs over a ground that takes `k_mm_h` (0 to 1): `E[(P - K)+] / E[P]`.
    pub fn excess_share(&self, k_mm_h: f64) -> f64 {
        if self.shape == 1.0 {
            // the exponential: Eagleson 1978e / Entekhabi & Eagleson 1989a / JULES (the old expression, kept to the bit)
            return exp(-k_mm_h / self.mean_mm_h).clamp(0.0, 1.0);
        }
        let a = 1.0 / self.shape;
        let scale = self.mean_mm_h / tgamma(1.0 + a);
        gamma_q(a, pow(k_mm_h.max(0.0) / scale, self.shape)).clamp(0.0, 1.0)
    }

    /// THE STORM BY SKY, Earth's (the lead's pick of 11-27 20:45; `Set::storm_by_sky`): the three skies in the order of the realm's `runoff_m_per_yr` (index 0 humid, 1
    /// arid, 2 mild). A Weibull of shape 0.6 in every sky (Kaczmarska, Isham & Onof 2014, p. 12: at 5-minute resolution the shape is "close to 0.6 in most months";
    /// storm-intensity.md section 2) at the mean wet-hour intensity printed for a climate of the sky's kind: 1.43 mm/h at Millaa Millaa, the wet tropics (2290 mm/yr)
    /// and 2.12 at Fowlers Gap, arid (236 mm/yr) (Dunkerley 2019, abstract and pp. 348-349; storm-intensity.md section 3). judgment: the mild sky takes the wet value
    /// (1.43): no mild site's wet-hour mean was read; on a world that is not Earth the storm stays Earth's.
    pub fn earth_by_sky() -> [Storm; 3] {
        [
            Storm { mean_mm_h: EARTH_WET_HOUR_MM_H, shape: EARTH_WEIBULL_SHAPE },
            Storm { mean_mm_h: EARTH_ARID_WET_HOUR_MM_H, shape: EARTH_WEIBULL_SHAPE },
            Storm { mean_mm_h: EARTH_WET_HOUR_MM_H, shape: EARTH_WEIBULL_SHAPE },
        ]
    }
}

/// The Weibull shape of the short-interval storm intensity: Kaczmarska, Isham & Onof 2014, p. 12, "close to 0.6 in most months" (storm-intensity.md section 2).
pub const EARTH_WEIBULL_SHAPE: f64 = 0.6;
/// The mean intensity of the wet hours (>= 0.2 mm) at Millaa Millaa, wet tropical Queensland, 2290 mm/yr: 1.43 mm/h (Dunkerley 2019, abstract and p. 348;
/// storm-intensity.md section 3). The humid sky's, and (judgment: no mild site's wet-hour mean was read) the mild sky's.
pub const EARTH_WET_HOUR_MM_H: f64 = 1.43;
/// The same at arid Fowlers Gap, NSW, 236 mm/yr: 2.12 mm/h (Dunkerley 2019, abstract and p. 349; storm-intensity.md section 3). The arid sky's.
pub const EARTH_ARID_WET_HOUR_MM_H: f64 = 2.12;

// ---------------------------------------------------------------------------
// THE WEATHERED MANTLE: what lies on the rock of a land that carries a soil
// ---------------------------------------------------------------------------

/// The numbers of the weathered mantle (`Set::mantle`). Sources: source notes: regolith-k.md (sections 2 and 3) and fissured-layer.md (A1, B1).
/// Every conductivity is a measured one on Earth, in the unit the source printed it in; `Set::mantle_over` and `Set::profile_of` carry it to this
/// planet's gravity as L4 does (permeability by `K_PER_K_M2_EARTH`, conductivity by the planet's g). None of them is a life effect: saprolite is
/// hydrolysis in place and the fissured layer is the swelling of biotite (regolith-k.md section 5); the pedogenic clay pan, Fan's soil K0 and the
/// topsoil's macropores are NOT here.
#[derive(Clone, Debug)]
pub struct Mantle {
    /// The saprolite of crystalline rock, K (m/s): Lachassagne et al. (IWRA conference paper, section "The new concept of continuous stratiform
    /// aquifer", PDF p. 4) "displays generally a quite low permeability, about 10-6 m/s"; Pickens County gneiss, slug tests 0.6 to 1.5e-6 m/s (USGS WRI
    /// 93-4146, abstract and p. 22); regolith-k.md section 2.
    pub saprolite_k_m_s: f64,
    /// The fissured layer under it: the horizontal K (m/s) of the three pumping tests of Marechal, Wyns, Lachassagne, Subrahmanyam & Touchard 2003 (C. R.
    /// Geoscience, Maheshwaram granite), Table 2, p. 458: 8.5e-7, 8.0e-7, 9.0e-5 (layer means, T / b: fissured-layer.md B1). The layer's K is their
    /// geometric mean (mine; `fissured_k_m_s`).
    pub fissured_k_m_s: [f64; 3],
    /// The fissured layer's thickness, m: "25-50 m" (Marechal et al. 2003, Fig. 1, p. 454; fissured-layer.md A1; the saturated tested thickness 21.8 and
    /// 7.3 m).
    // judgment: the middle of the printed range, 37.5 m.
    pub fissured_th_m: f64,
    /// A lava's clay saprolite, K (cm/h): the saprolite (zone IC, 2.08-3.60 m) of the 1.7 Ma Kuantan Basalt, Malaysia, laboratory constant-head Ks 0.147 cm/hr
    /// (Raj 2021, Warta Geologi 47(2):113, Table 8; regolith-k.md section 3) = 4.08e-7 m/s. The bracket is Oahu's saprolite, "generally less than 1 foot
    /// per day and can be as low as 0.001" (USGS HA 730-N, Hawaii volcanic-rock aquifers; 3.5e-6 to 3.5e-9 m/s), and the same profile's stiff clay
    /// above it (0.007 cm/hr) and saprock below (0.447 cm/hr).
    pub lava_clay_k_cm_h: f64,
    /// The soil a lava must have made before its clay mantle counts, m (denude.rs's soil law, `denude::soil_after_m`).
    // judgment: 1.0 m, a flow's surface relief (a flow unit is 1-5 m, Hon et al. 1994 as `tube::Set::flow_unit_m`). Hawaii's measured switch at about 30 kyr
    // (Perez-Fodich et al. 2024, EPSL 635, pp. 3 and 9: runoff / recharge 0.07 under 30 kyr, 1.14 over) is a CHECK of this number, not its input: Heimsath
    // et al. 2005's production (88 m/Myr, scale 0.59 m) makes 1.0 m in 29.9 kyr under no denudation.
    pub lava_soil_m: f64,
    /// The mantle's saprolite thickness, m: `None` is the realm's weathering zone (`denude::zone_thickness_m`).
    pub zone_m: Option<f64>,
}

impl Default for Mantle {
    fn default() -> Mantle {
        Mantle { saprolite_k_m_s: 1.0e-6, fissured_k_m_s: [8.5e-7, 8.0e-7, 9.0e-5], fissured_th_m: 37.5, lava_clay_k_cm_h: 0.147, lava_soil_m: 1.0, zone_m: None }
    }
}

impl Mantle {
    /// The fissured layer's K, m/s: the geometric mean of the three printed pumping tests.
    pub fn fissured_mean_k_m_s(&self) -> f64 {
        pow(self.fissured_k_m_s[0] * self.fissured_k_m_s[1] * self.fissured_k_m_s[2], 1.0 / 3.0)
    }

    /// The lava's clay saprolite's K, m/s (1 cm/h = 1e-2 m / 3600 s).
    pub fn lava_clay_k_m_s(&self) -> f64 {
        self.lava_clay_k_cm_h * 1.0e-2 / 3600.0
    }
}

// ---------------------------------------------------------------------------
// THE HILLSLOPE INSIDE THE CELL: the streams a 1 km cell cannot draw
// ---------------------------------------------------------------------------

/// THE HILLSLOPE INSIDE THE CELL (`Set::hillslope`, default `None`: then no cell has a drain and every output is as it was, bit for bit). Design:
/// HANDOFF-FIRST-PRINCIPLES.md "THE HILLSLOPE INSIDE THE CELL: SOURCES READ AND DESIGN" and the lead's amendment of 11-28 (the density ratio, Roering's nonlinear
/// law, the saturated share, a diffusivity without life); the checks of its derivation and the measurements are in target/planet-cache/hillslope-report.md. Sources:
/// source notes: stream-spacing.md sections 1.0 (Carlston), 1.2 (Luijendijk), 1.3 (Litwin), 2.4-2.5 (Perron) and hillslope-creep.md sections 1.0-1.8 (the flux
/// laws, the diffusivity without life), 3.1-3.2 (Roering, Perron & Kirchner 2007 eqs. 1-10, the measured S_c), 4.1-4.3 (hillslope length and relief).
///
/// The map's 1 km cells hold no valley narrower than the map's own; the streams that drain the table live inside the cell (Fan et al. 2013 Supplement S3.1: a
/// 1 km cell "is too coarse to resolve the intricate valleys" and "obliterates local drainage"). Inside a cell the land is a set of hillslopes of length `L`
/// (divide to channel, x from the divide), and each is two curves over its channel:
///  * the GROUND at steady state under soil creep, whose flux is `q = K S / (1 - (S/S_c)^2)` (Roering et al. 1999 eq. 8, Roering, Perron & Kirchner 2007 eq. 1; K
///    the soil's diffusivity, m2/yr; S the gradient; S_c the critical gradient) and whose mass balance is `(rho_r/rho_s) E = dq/dx` (Hurst et al. 2013 eq. 2: E the
///    rock's lowering rate, m/yr, and `rho_r/rho_s` the rock's density over the soil's). Its profile is Roering et al. 2007 eq. 7 and its relief eq. 10, with
///    `E* = 2 E (rho_r/rho_s) L / (K S_c)`: `R* = R / (S_c L) = (sqrt(1 + E*^2) - ln((1 + sqrt(1 + E*^2)) / 2) - 1) / E*`, about `E*/4` for small `E*` and never
///    over 1, so that `R <= S_c L`. For small `E*` the creep is linear (`S_c` infinite) and the ground is the parabola `z(x) = ((rho_r/rho_s) E / 2K)(L^2 - x^2)`
///    over the channel, relief `R = (rho_r/rho_s) E L^2 / 2K` (Grieve et al. 2016 eqs. 4 and 7; the design's `E L^2 / 2D` with the density ratio it lacked). The
///    LINEAR form is kept as a sub-case: `critical_gradient` infinite;
///  * the TABLE (Carlston 1963 eq. 2, the Dupuit parabola of Luijendijk 2022 eq. 13 with no head difference): `h(x) = (N / 2T)(L^2 - x^2)`, mound `N L^2 / 2T`
///    (N m/yr, T m2/yr).
/// With the linear ground the two are the same parabola, so the table stays under the ground all along the hillslope if and only if `N/T < (rho_r/rho_s) E / K`,
/// whatever `L` is (Litwin et al. 2022 eq. 43: gamma = b k_s U / (p D) with T = b k_s; runoff first appears at gamma = 1). With the nonlinear ground they are
/// different curves over the same channel, and the criterion is no longer all or nothing: the table is at or over the ground along a stretch of the hillslope that
/// starts at the foot (the saturated valley bottom) and reaches `x_c`: `saturated_share` is `1 - x_c / L`, found numerically (the foot is saturated iff the
/// table's slope at the channel, `N L / T`, is over the ground's, `S(L)`; the whole hillslope is iff the mound over the divide, `N L^2 / 2T`, is over the relief).
/// The mean depth to water under the unsaturated part is the mean of ground less table over it (`mean_unsaturated_depth_m`).
///
/// IN THE SOLVER (`Drains`, `solve_with`) a cell with a drain loses to its own streams, at their stage under the cell's mean ground (the stage is the mean ground
/// less the mean of the ground's profile over the channel, `mean_ground_m`: 2/3 of the relief in the linear limit), `Q = (3 T / L^2)(h - stage)` of every square
/// metre: the conductance that gives the mean head over the stage of the table parabola, `N L^2 / 3T`, whatever the ground's shape. The regional flow between cells is
/// untouched. After the solve a cell's supply (`N` is the recharge and what the links bring, less the shore: what its drains and the ground's drain took) gives its
/// table parabola, hence its saturated share, its depth and the mean table the callers read.
///
/// WHAT IS A JUDGMENT, each marked in `Default`:
///  * `length_m`: a setting, uniform. Measured: 57 +- 15 and 72 +- 18 m (Roering et al. 2007 Table 1, the break of the slope-area plot), 89-123 m (Grieve et al. 2016,
///    hilltop flow routing), 150-200 m (Hurst et al. 2013); Perron et al. 2009's half valley spacing 15-160 m. A lower diffusivity should also shorten `L`
///    (Perron's characteristic length `Lc = (D/K)^(1/(2m+1))`): NOT built.
///  * `diffusivity_m2_yr`: THE WORLD IS LIFELESS. Earth's soil diffusivity is in good part the work of life (Richardson, Perron & Schurr 2019: "the establishment of life in
///    a landscape substantially accelerates soil creep"; the same site's gopher bioturbation 7.4 against dry ravel 0.17 m2/ka, Hurst et al. 2013 Table 1), so the
///    default is inside the range read for LIFELESS ground and the pick is a judgment (below).
///  * `critical_gradient`: abiotic, 0.56 +- 0.02 (a 0.7 mm sand pile shaken in a lab box, Roering et al. 2001 Geology); the vegetated Earth's values are 0.8-1.25.
///  * `density_ratio`: 2.0 (Roering et al. 1999: 2.0 +- 0.2; Roering et al. 2007 Table 1: 2.0 and 1.5).
///  * `min_shed`: the share of its net water a surface must shed for the rule to apply to it.
///  * a cell whose hillslope would stand its streams under the sea level (the cell is lower over the sea than the profile's mean height over its channel) has a SHORTER
///    hillslope (`Drains::l_m`): the length at which that mean is the cell's own height. A cell cannot hold more relief than stands over its outlet.
///  * the valley floor's own share of the cell as a channel and a flood plain is not in the rule beyond the saturated stretch the two curves make.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Hillslope {
    /// The hillslope's length, divide to channel, m.
    pub length_m: f64,
    /// The soil's diffusivity K, m2/yr (a world without life's).
    pub diffusivity_m2_yr: f64,
    /// The critical gradient S_c of the nonlinear creep law; infinite (`f64::INFINITY`) is the linear law.
    pub critical_gradient: f64,
    /// Rock over soil bulk density.
    pub density_ratio: f64,
    /// The rule applies to a cell whose surface sheds at least this share of the net water (`Set::runoff_share_in`): 0 to 1.
    pub min_shed: f64,
}

impl Default for Hillslope {
    fn default() -> Hillslope {
        Hillslope {
            // judgment: 100 m, inside what was measured (57 +- 15 and 72 +- 18 m, Roering et al. 2007 Table 1; 89-123 m, Grieve et al. 2016; 150-200 m, Hurst et al.
            // 2013) and Perron et al. 2009's half valley spacing, 15-160 m; the design's worked example. Which L a cell has is not read.
            length_m: 100.0,
            // judgment: 5e-4 m2/yr, the low end of rain splash on bare ground (4.9e-4 to 7.0e-4, the reader's conversion of Dunne, Malmon & Mudd 2010 section 10: 0.13-0.16
            // kg/m/yr on a 10 degree slope in a 22 cm/yr rain, an assumed bulk density of 1300-1500). This world has no life and a rainy sky (the mild sky nets 0.3 m/yr), and
            // rain splash is the one abiotic process in the notes that needs only rain. It lies inside the lifeless range read: Earth's unvegetated sites 5e-5 to 3.3e-3 (Hurst
            // et al. 2013 Table 1), the Antarctic Dry Valleys 1e-5 to 1e-4 (a hyperarid cold desert), the Moon 5e-6 and Mars 1e-6 to 8e-7; frost creep (0 to 0.14 near 0 C,
            // Andersen et al. 2015, read off a figure) is far higher where it acts and is not in the default. Earth with life: 3e-3 to 3e-2 (Roering et al. 2007 Table 1: 0.003
            // Oregon Coast Range, 0.038 Gabilan Mesa; Hurst et al. 2012: 0.0086).
            diffusivity_m2_yr: 5.0e-4,
            // judgment: 0.56, the abiotic value (Roering et al. 2001 Geology, sand in a lab box: 0.56 +- 0.02; landslides begin at S about 0.48-0.5), against 0.8-1.25 on
            // vegetated Earth (Hurst et al. 2012 and 2013: 0.80; Roering et al. 1999: 1.25 +- 0.10).
            critical_gradient: 0.56,
            // judgment: 2.0, Roering et al. 1999 (2.0 +- 0.2) and Roering et al. 2007 Table 1 (2.0 at Oregon, 1.5 at Gabilan Mesa); the realm's rock is 2.6 g/cm3
            // (`denude::ROCK_G_CM3`) and no lifeless soil density was read.
            density_ratio: 2.0,
            // judgment: 0.01, one part in a hundred of the net water. No law for the discharge that cuts a channel head was read for this; the check printed with it is
            // Jefferson et al. 2010 (no surface drainage on lava 17 ka old, extensive networks by 1 Ma: young-lava-erosion.md), which this puts at about 1 Myr.
            min_shed: 0.01,
        }
    }
}

/// The streams of every cell of a pass under THE HILLSLOPE INSIDE THE CELL (made by `Hillslope::drains`, given to `solve_with`).
#[derive(Clone, Debug)]
pub struct Drains {
    /// The stage of the cell's own streams, m over the sea: the cell's mean ground less the mean of its hillslope's profile over the channel, not under the sea level
    /// (a stream does not run under its outlet); NaN where the cell has no drain.
    pub stage_m: Vec<f64>,
    /// The erosion rate of every cell that has a drain (m/yr; NaN elsewhere): what the saturated share and the depth are read from after the solve.
    pub e_m_yr: Vec<f64>,
    /// The length of each cell's hillslope, m: the law's, except in a cell that stands lower over the sea than its hillslope is high over its channel, where the hillslope
    /// is shortened until its mean height over the channel is the cell's height (a stream does not run under its outlet and the ground is the cell's own mean).
    pub l_m: Vec<f64>,
    /// The law the drains were made under.
    pub law: Hillslope,
}

impl Drains {
    /// The law of cell `i`'s hillslope: the law with the cell's own length.
    pub fn law_at(&self, i: usize) -> Hillslope {
        Hillslope { length_m: self.l_m[i], ..self.law }
    }
}

/// sqrt(1 + u) - 1 without the cancellation.
fn sqrt1p_m1(u: f64) -> f64 {
    u / (sqrt(1.0 + u) + 1.0)
}

/// Simpson's rule of `f` over `[a, b]` in `n` (even) intervals.
fn simpson(f: &dyn Fn(f64) -> f64, a: f64, b: f64, n: usize) -> f64 {
    let h = (b - a) / n as f64;
    let mut s = f(a) + f(b);
    for k in 1..n {
        s += f(a + k as f64 * h) * if k % 2 == 1 { 4.0 } else { 2.0 };
    }
    s * h / 3.0
}

/// Roering, Perron & Kirchner 2007 eq. 10: the dimensionless relief `R* = R / (S_c L)` of a hillslope at the dimensionless erosion rate `E*`.
pub fn relief_star(e_star: f64) -> f64 {
    if !(e_star > 0.0) {
        return 0.0;
    }
    let w = sqrt1p_m1(e_star * e_star);
    (w - libm::log1p(0.5 * w)) / e_star
}

impl Hillslope {
    /// Whether the creep is linear (`critical_gradient` not finite).
    pub fn is_linear(&self) -> bool {
        !self.critical_gradient.is_finite()
    }

    /// The linear law's relief, m: `(rho_r/rho_s) E L^2 / 2K` (Grieve et al. 2016 eq. 7). Nil where `e` is not over 0.
    pub fn linear_relief_m(&self, e_m_yr: f64) -> f64 {
        if !(e_m_yr > 0.0) {
            return 0.0;
        }
        self.density_ratio * e_m_yr * self.length_m * self.length_m / (2.0 * self.diffusivity_m2_yr)
    }

    /// The dimensionless erosion rate `E* = 2 E (rho_r/rho_s) L / (K S_c)` (Roering et al. 2007 eq. 8a): 0 for the linear law.
    pub fn e_star(&self, e_m_yr: f64) -> f64 {
        if self.is_linear() || !(e_m_yr > 0.0) {
            return 0.0;
        }
        2.0 * e_m_yr * self.density_ratio * self.length_m / (self.diffusivity_m2_yr * self.critical_gradient)
    }

    /// The height of the ground over the channel at `x_frac` of the hillslope's length from the divide, m (Roering et al. 2007 eq. 7 less its value at the channel;
    /// the parabola for the linear law).
    pub fn ground_m(&self, e_m_yr: f64, x_frac: f64) -> f64 {
        if !(e_m_yr > 0.0) {
            return 0.0;
        }
        if self.is_linear() {
            return self.linear_relief_m(e_m_yr) * (1.0 - x_frac * x_frac);
        }
        let es = self.e_star(e_m_yr);
        let (v, u) = (es * es, es * es * x_frac * x_frac);
        let (sv, su) = (sqrt1p_m1(v), sqrt1p_m1(u));
        let delta = sv - su;
        self.critical_gradient * self.length_m * (delta + libm::log1p(-delta / (2.0 + sv))) / es
    }

    /// The gradient of the ground (rise over run, positive downhill) at `x_frac` (Roering et al. 2007 eq. 6; `(rho_r/rho_s) E x / K` for the linear law).
    pub fn gradient(&self, e_m_yr: f64, x_frac: f64) -> f64 {
        if !(e_m_yr > 0.0) || !(x_frac > 0.0) {
            return 0.0;
        }
        if self.is_linear() {
            return self.density_ratio * e_m_yr * self.length_m * x_frac / self.diffusivity_m2_yr;
        }
        let es = self.e_star(e_m_yr);
        self.critical_gradient * sqrt1p_m1(es * es * x_frac * x_frac) / (es * x_frac)
    }

    /// The relief of a hillslope eroding at `e_m_yr`, m (the ground at the divide over the channel): `S_c L R*(E*)`, never over `S_c L`; the linear law's where it is
    /// linear.
    pub fn relief_m(&self, e_m_yr: f64) -> f64 {
        self.ground_m(e_m_yr, 0.0)
    }

    /// The mean height of the ground over the channel, m (2/3 of the relief for the parabola, a half of it for a plane): the stage of the streams is this far under the
    /// cell's mean ground.
    pub fn mean_ground_m(&self, e_m_yr: f64) -> f64 {
        if !(e_m_yr > 0.0) {
            return 0.0;
        }
        if self.is_linear() {
            return 2.0 / 3.0 * self.relief_m(e_m_yr);
        }
        simpson(&|x| self.ground_m(e_m_yr, x), 0.0, 1.0, 64)
    }

    /// The mound of the table over the streams at the divide, m: `N L^2 / 2T` (Carlston 1963 eq. 2 with `a = L`).
    pub fn mound_m(&self, n_m_yr: f64, t_m2_yr: f64) -> f64 {
        n_m_yr * self.length_m * self.length_m / (2.0 * t_m2_yr)
    }

    /// The table over the streams at `x_frac`, m, for a supply `n_over_t` = N / T (1/m): `(N/T)(L^2 - x^2) / 2`.
    pub fn table_m(&self, n_over_t: f64, x_frac: f64) -> f64 {
        0.5 * n_over_t * self.length_m * self.length_m * (1.0 - x_frac * x_frac)
    }

    /// THE SHARE OF THE HILLSLOPE'S LENGTH where the table stands at or over the ground, 0 to 1, for a supply `n_over_t` = N / T. The two curves are over the same channel,
    /// so the saturated stretch starts at the foot: all of it (1) where the mound over the divide, `N L^2 / 2T`, reaches the relief; none (0) where the table's slope at the
    /// channel, `N L / T`, does not pass the ground's, `S(L)`; otherwise from the foot to the point `x_c` where the table crosses the ground (found by bisection: the
    /// difference table less ground rises from the divide to the point where the ground's gradient falls to the table's, then falls to 0 at the channel), `1 - x_c / L`.
    /// In the linear limit that is 1 where `N/T >= (rho_r/rho_s) E / K` and 0 under it (the two parabolas are one).
    pub fn saturated_share(&self, e_m_yr: f64, n_over_t: f64) -> f64 {
        let l = self.length_m;
        let r = self.relief_m(e_m_yr);
        if 0.5 * n_over_t * l * l >= r {
            return 1.0;
        }
        if !(n_over_t * l > self.gradient(e_m_yr, 1.0)) {
            return 0.0;
        }
        // the ground's gradient over the table's: positive up to x1, negative after (S(x)/x falls)
        let phi = |x: f64| self.gradient(e_m_yr, x) - n_over_t * l * x;
        let (mut lo, mut hi) = (1.0e-12, 1.0);
        for _ in 0..80 {
            let mid = 0.5 * (lo + hi);
            if phi(mid) > 0.0 {
                lo = mid;
            } else {
                hi = mid;
            }
        }
        let x1 = lo;
        let diff = |x: f64| self.table_m(n_over_t, x) - self.ground_m(e_m_yr, x);
        let (mut a, mut b) = (0.0, x1);
        for _ in 0..80 {
            let mid = 0.5 * (a + b);
            if diff(mid) < 0.0 {
                a = mid;
            } else {
                b = mid;
            }
        }
        1.0 - 0.5 * (a + b)
    }

    /// The mean depth to water under the unsaturated part of the hillslope, m (mean of ground less table from the divide to `x_c`); 0 where all of it is saturated.
    pub fn mean_unsaturated_depth_m(&self, e_m_yr: f64, n_over_t: f64) -> f64 {
        let x_c = 1.0 - self.saturated_share(e_m_yr, n_over_t);
        if !(x_c > 0.0) {
            return 0.0;
        }
        simpson(&|x| self.ground_m(e_m_yr, x) - self.table_m(n_over_t, x), 0.0, x_c, 64) / x_c
    }

    /// The depth to water at `k` points of equal share along the hillslope (the middle of each of `k` equal parts of its length), m, nil where the table is at the ground:
    /// the hillslope's own distribution, which the share of land at the ground and the depth bins are read from.
    pub fn depth_profile_m(&self, e_m_yr: f64, n_over_t: f64, k: usize) -> Vec<f64> {
        (0..k).map(|j| { let x = (j as f64 + 0.5) / k as f64; (self.ground_m(e_m_yr, x) - self.table_m(n_over_t, x)).max(0.0) }).collect()
    }

    /// The same where the cell's mean table stands UNDER its streams' stage (the regional flow draws it down: no drain acts), flat at `head_m`: ground over the sea less
    /// the head, with the stage the stream's, at `k` points.
    pub fn depth_profile_under_stage_m(&self, e_m_yr: f64, stage_m: f64, head_m: f64, k: usize) -> Vec<f64> {
        (0..k).map(|j| { let x = (j as f64 + 0.5) / k as f64; (stage_m + self.ground_m(e_m_yr, x) - head_m).max(0.0) }).collect()
    }

    /// Whether the rule applies to a surface that sheds `shed` of the net water (`Set::runoff_share_in`): the share is at least `min_shed`.
    pub fn applies(&self, shed: f64) -> bool {
        shed >= self.min_shed
    }

    /// The drains of a pass: `z_m` the ground of every map cell (over the sea), `e_m_yr` the erosion rate of every cell where the rule applies to it (NaN, or not over 0,
    /// where it does not: no drain there). A cell whose hillslope would stand its streams under the sea level (its mean ground over the sea is under the profile's mean
    /// over the channel) has a SHORTER hillslope, the length at which the profile's mean over the channel is the cell's height (bisection; the stage is then the sea level):
    /// judgment, the relief a cell can hold is what stands over its outlet.
    pub fn drains(&self, z_m: &[f64], e_m_yr: &[f64]) -> Drains {
        let on = |i: usize| z_m[i] > 0.0 && e_m_yr[i].is_finite() && e_m_yr[i] > 0.0;
        let n = z_m.len();
        let (mut stage_m, mut l_m) = (vec![f64::NAN; n], vec![self.length_m; n]);
        for i in 0..n {
            if !on(i) {
                continue;
            }
            let mean = self.mean_ground_m(e_m_yr[i]);
            if z_m[i] >= mean {
                stage_m[i] = z_m[i] - mean;
                continue;
            }
            let (mut lo, mut hi) = (0.0f64, self.length_m);
            for _ in 0..60 {
                let mid = 0.5 * (lo + hi);
                if (Hillslope { length_m: mid, ..*self }).mean_ground_m(e_m_yr[i]) > z_m[i] {
                    hi = mid;
                } else {
                    lo = mid;
                }
            }
            l_m[i] = lo.max(1.0e-3);
            stage_m[i] = 0.0;
        }
        let e = (0..n).map(|i| if on(i) { e_m_yr[i] } else { f64::NAN }).collect();
        Drains { stage_m, e_m_yr: e, l_m, law: *self }
    }
}

/// What a land column's denudation says about its mantle (`Set::mantle_over`): the denudation the epoch strips it at (its mean over the epoch and at the
/// epoch's end, m/yr), the age of its surface (years since the surface was laid or last resurfaced) and the weathering zone's thickness, m.
#[derive(Clone, Copy, Debug)]
pub struct Land {
    pub e_mean_m_yr: f64,
    pub e_end_m_yr: f64,
    pub surface_age_yr: f64,
    pub zone_m: f64,
}

/// The settings of the laws: every field is a read number or a `judgment:`.
#[derive(Clone, Debug)]
pub struct Set {
    /// Whether the realm runs the ground water. Off: the water table is the old constant offset from the base level, bit for bit.
    // judgment: on (the lead's decision of 11-28: the water is the default; the realm's `one_water` needs it). It was off until then, because of the caves' capture in
    // limestone against the real table (the lead's order of 11-27; see the handoff's GROUND WATER entry for the diagnosis).
    pub on: bool,
    /// log10 k (m2) of the top ~100 m by class: Gleeson et al. 2011 Table 1 (geometric means).
    pub log_k_unconsolidated: [f64; 3],
    pub log_k_siliciclastic: [f64; 3],
    pub log_k_carbonate: f64,
    pub log_k_crystalline: f64,
    /// Evaporite: Gleeson leaves it unassigned.
    // judgment: the siliciclastic mean, -15.2.
    pub log_k_evaporite: f64,
    /// Lava's age law: (age yr, log10 k at 100 m) points, linear in log k against log age, held outside them.
    /// WATER TABLE v2 (12-02; sources source notes: watertable-v2.md sections 1-2): the dike-free shield lava of the Hawaiian islands, measured, in place of
    /// the Cascades / Columbia points (-10.0 at 10 kyr, -13.0 at 2 Myr: 3.8 log units under Oahu's Koolau Basalt at its age; kept as `YOUNG_K_CASCADES`):
    ///  * 10 kyr: Kona's dike-free lavas of Hualalai and Mauna Loa, 7,500 ft/d (Oki 1999, WRIR 99-4073 Table 5, calibrated; field 500-33,900 ft/d); the
    ///    Hualalai Volcanics' oldest exposed flow is "at least 13,000 years old" (p. 9). judgment: 10 kyr for the age.
    ///  * 2.2 Myr: Oahu's Koolau Basalt, "1.8 to 2.6 Ma" (Hunt 1996, PP 1412-B p. B10), dike-free lava "500 to 5,000 ft/d with an average of from 1,500 to
    ///    2,000 ft/d" (p. B50): the geometric mean of 1,500 and 2,000 (mine); the age the middle of the dates.
    ///  * 4.5 Myr: Kauai's flank lava flows of the Waimea Canyon Basalt, 200 ft/d (Izuka & Gingerich 1998, WRIR 98-4031 Table 6, "only as a gross
    ///    approximation"), built "during the early Pliocene" (p. 3). judgment: 4.5 Myr (the printed text gives no number).
    ///  * 10 Myr: -14.1 (judgment, kept: Gleeson's crystalline, the fractured rock an old altered basalt is; no dike-free ocean-island lava older than Kauai's
    ///    was read).
    /// K (ft/d) is carried to permeability by `K_PER_K_M2_EARTH` (`log_k_of_ft_d`). These are DIKE-FREE values: the realm carries no dikes (its intrusives
    /// are beds), so the dike complexes' 0.01-1 ft/d (WRIR 99-4073 p. 13, WRIR 98-4031 Table 6) have no place to go.
    pub young_k: [(f64, f64); 4],
    /// THE LAVA PILE'S DEPTH LAW (WATER TABLE v2): a lava bed no older than `young_k[2]`'s age (the last measured Hawaiian point) keeps its permeability with
    /// depth to `z_t_m` under the ground and falls by the crust's power law under it, instead of `depth`'s exponential from the surface (Saar & Manga's, the
    /// Cascades'). Hunt 1996, PP 1412-B p. B31: Oahu's saltwater "resides in permeable subaerial lavas to depths of 6,000 to 10,000 ft below sea level (the
    /// probable submergence of former subaerial lavas)"; Rotzoll et al. 2008 take Maui's aquifer 1.8 km thick. `None`: every rock under `depth`, as before.
    // judgment: z_t 3,048 m (the deep end of "6,000 to 10,000 ft", counted from the ground as the realm's depth law is), the power 3.2 of the realm's own tail;
    // older lava (no deep measurement read) keeps `depth`.
    pub lava_depth: Option<DepthLaw>,
    /// A bed of debris is unconsolidated while younger than this, Myr.
    // judgment: 2.6 (the Quaternary).
    pub unconsolidated_myr: f64,
    /// The grain (log2 um) from which debris is coarse (sand: 64 um) and under which it is fine (silt's top: 16 um).
    // judgment: Gleeson's coarse / fine split is by lithology; sand and silt are the usual boundaries.
    pub coarse_log2_um: i8,
    pub fine_log2_um: i8,
    /// What lies below a column's stack (the crust the realm does not carry): log10 k and porosity.
    // judgment: crystalline, Gleeson 2011 Table 1 and Gleeson 2014 Table 1 (0.01).
    pub below_porosity: f64,
    /// Water's density (kg/m3) and viscosity (Pa s).
    // judgment: 1000 and 1.0e-3 (20 C): no temperature law was read.
    pub rho_w: f64,
    pub mu_pa_s: f64,
    /// The depth law, and the depth the profile is tabled to, m.
    pub depth: DepthLaw,
    pub d_max_m: f64,
    /// The storm: the rain's intensity while it rains (its mean over the wet time and area, mm/h, and its Weibull shape), for the infiltration-excess
    /// share `Storm::excess_share` (`exp(-K / i)` at shape 1).
    pub storm: Storm,
    /// THE STORM BY SKY: the storm of each of the epoch's three skies, in the order of the realm's `runoff_m_per_yr` (0 humid, 1 arid, 2 mild; `Storm::earth_by_sky`
    /// is Earth's). `None`: the one `storm` in every sky, bit for bit as before. The realm's pass reads the epoch's sky (`Set::storm_in`,
    /// `Set::runoff_share_in`).
    // judgment: `Some(Storm::earth_by_sky())` (the lead's decision of 11-28: the water is the default). `None` is the old pass.
    pub storm_by_sky: Option<[Storm; 3]>,
    /// THE WEATHERED MANTLE (`mantle_over`): a land column that carries a soil (denude.rs's rule) has its saprolite (and the fissured layer under it, on
    /// crystalline rock; the clay saprolite, on a lava old enough to have a soil) on top of its beds, and the surface's limit against the storm is the least
    /// conductive layer of the mantle. Off: the old ground water, bit for bit.
    // judgment: on (the lead's decision of 11-28: the water is the default; the mantle moves the two misses of GROUND WATER BUILT: springs on 80 % of the land, the
    // baseflow index 0.10-0.19).
    pub mantle: bool,
    /// The mantle's numbers.
    pub mantle_laws: Mantle,
    /// THE HILLSLOPE INSIDE THE CELL (`Hillslope`): the streams a 1 km cell cannot draw, as a drain at their stage under the cell's mean ground. `None`: no
    /// cell has one, the ground water as it was before the rule, bit for bit.
    // judgment: ON (the lead's decision of 11-28, HANDOFF-FIRST-PRINCIPLES.md "THE SURVEY WITH THE HILLSLOPE RULE ON BY DEFAULT"). Without it 90 to 99.8 % of the
    // land's cells have the table at the ground at N=8; with it the table's depth is in the range of Fan's map and the baseflow index inside Beck's, no pinned
    // test of the realm moves, and it costs nothing (N=8 physics 5665 CPU-s against 5527). What it does not give is Fan's 15 % at the ground (0.3 to 1.9 % of the
    // land's area): that figure counts 1 km cells and the low depositional land the realm does not build. The length stays 100 m (`Hillslope::length_m`).
    pub hillslope: Option<Hillslope>,
    /// The share of a column's recharge below which the rock is called to give none (numerical).
    pub numerics: Numerics,
}

/// log10 k (m2) of a horizontal conductivity printed in ft/d (USGS Hawaii), on Earth: K (m/s) = ft/d x 0.3048 / 86,400, k = K / `K_PER_K_M2_EARTH`.
pub fn log_k_of_ft_d(ft_d: f64) -> f64 {
    libm::log10(ft_d * 0.3048 / 86_400.0 / K_PER_K_M2_EARTH)
}

/// The lava's age law of WATER TABLE v2 (`Set::young_k`'s doc: Kona 7,500 ft/d at 10 kyr, Koolau sqrt(1,500 x 2,000) ft/d at 2.2 Myr, Waimea Canyon flank
/// flows 200 ft/d at 4.5 Myr, the crystalline -14.1 at 10 Myr).
pub fn young_k_hawaii() -> [(f64, f64); 4] {
    [(1.0e4, log_k_of_ft_d(7_500.0)), (2.2e6, log_k_of_ft_d(libm::sqrt(1_500.0 * 2_000.0))), (4.5e6, log_k_of_ft_d(200.0)), (1.0e7, -14.1)]
}

/// The lava's age law before WATER TABLE v2 (the Cascades / Snake River / Columbia judgments of GROUND WATER DESIGN L3), as four points (the last repeated):
/// the old realm's law, for a comparison.
pub const YOUNG_K_CASCADES: [(f64, f64); 4] = [(1.0e4, -10.0), (2.0e6, -13.0), (1.0e7, -14.1), (1.0e7, -14.1)];

/// The lava pile's depth law (`Set::lava_depth`): no fall to 3,048 m (10,000 ft, PP 1412-B p. B31), the realm's power law (z_t / z)^3.2 under it.
pub const LAVA_PILE_DEPTH: DepthLaw = DepthLaw { z_ref_m: 0.0, z_e_m: f64::INFINITY, z_t_m: 3_048.0, p: 3.2 };

impl Default for Set {
    fn default() -> Set {
        Set {
            on: true,
            log_k_unconsolidated: [-10.9, -13.0, -14.0],
            log_k_siliciclastic: [-12.5, -15.2, -16.5],
            log_k_carbonate: -11.8,
            log_k_crystalline: -14.1,
            log_k_evaporite: -15.2,
            young_k: young_k_hawaii(),
            lava_depth: Some(LAVA_PILE_DEPTH),
            unconsolidated_myr: 2.6,
            coarse_log2_um: 6,
            fine_log2_um: 4,
            below_porosity: 0.01,
            rho_w: 1000.0,
            mu_pa_s: 1.0e-3,
            depth: DepthLaw::default(),
            d_max_m: 10_000.0,
            storm: Storm::default(),
            storm_by_sky: Some(Storm::earth_by_sky()),
            mantle: true,
            mantle_laws: Mantle::default(),
            hillslope: Some(Hillslope::default()),
            numerics: Numerics::default(),
        }
    }
}

impl Set {
    /// log10 k (m2) of the top ~100 m of a lava bed `age_yr` old (`young_k`).
    pub fn basalt_log_k(&self, age_yr: f64) -> f64 {
        let p = &self.young_k;
        let a = age_yr.max(1.0);
        if a <= p[0].0 {
            return p[0].1;
        }
        for i in 0..p.len() - 1 {
            if a <= p[i + 1].0 {
                let f = (libm::log10(a) - libm::log10(p[i].0)) / (libm::log10(p[i + 1].0) - libm::log10(p[i].0));
                return p[i].1 + f * (p[i + 1].1 - p[i].1);
            }
        }
        p[p.len() - 1].1
    }

    /// log10 k (m2) at 100 m of a rock.
    pub fn log_k(&self, r: &Rock) -> f64 {
        match r.lith {
            Lith::Basalt => self.basalt_log_k(r.age_yr),
            Lith::Crystalline => self.log_k_crystalline,
            Lith::UnconsolidatedCoarse => self.log_k_unconsolidated[0],
            Lith::Unconsolidated => self.log_k_unconsolidated[1],
            Lith::UnconsolidatedFine => self.log_k_unconsolidated[2],
            Lith::SiliciclasticCoarse => self.log_k_siliciclastic[0],
            Lith::Siliciclastic => self.log_k_siliciclastic[1],
            Lith::SiliciclasticFine => self.log_k_siliciclastic[2],
            Lith::Carbonate => self.log_k_carbonate,
            Lith::Evaporite => self.log_k_evaporite,
            // the mantle's layers: the printed conductivity (m/s, Earth) as a permeability; `profile_of` takes it as the layer's own mean
            Lith::Saprolite => libm::log10(self.mantle_laws.saprolite_k_m_s / K_PER_K_M2_EARTH),
            Lith::Fissured => libm::log10(self.mantle_laws.fissured_mean_k_m_s() / K_PER_K_M2_EARTH),
            Lith::LavaClay => libm::log10(self.mantle_laws.lava_clay_k_m_s() / K_PER_K_M2_EARTH),
        }
    }

    /// The class of a bed of debris of this grain (log2 um) and age.
    pub fn debris(&self, grain_log2_um: i8, age_yr: f64) -> Lith {
        let young = age_yr < self.unconsolidated_myr * 1.0e6;
        let size = if grain_log2_um >= self.coarse_log2_um {
            0
        } else if grain_log2_um <= self.fine_log2_um {
            2
        } else {
            1
        };
        match (young, size) {
            (true, 0) => Lith::UnconsolidatedCoarse,
            (true, 1) => Lith::Unconsolidated,
            (true, _) => Lith::UnconsolidatedFine,
            (false, 0) => Lith::SiliciclasticCoarse,
            (false, 1) => Lith::Siliciclastic,
            (false, _) => Lith::SiliciclasticFine,
        }
    }

    /// Hydraulic conductivity from permeability, m/yr: K = k rho g / mu, `g` the planet's gravity (m/s2).
    pub fn k_m_yr(&self, log_k_m2: f64, g_m_s2: f64) -> f64 {
        pow(10.0, log_k_m2) * self.rho_w * g_m_s2 / self.mu_pa_s * YEAR_S
    }

    /// A rock as a stratum of the profile (its conductivity at the reference depth).
    pub fn stratum(&self, r: &Rock, g_m_s2: f64) -> Stratum {
        Stratum { th_m: r.th_m, k_m_yr: self.k_m_yr(self.log_k(r), g_m_s2), porosity: r.porosity }
    }

    /// The profile of a column: its beds top down, the crust below them. A mantle layer (`Lith::is_mantle`) carries its printed conductivity as its own mean
    /// over its thickness: its transmissivity is that K times its thickness (Marechal et al. 2003's T = K b), so the stratum's value at the reference depth is
    /// scaled by the thickness over the depth law's integral across the layer.
    pub fn profile_of(&self, rocks_top_down: &[Rock], g_m_s2: f64) -> Profile {
        let mut top_m = 0.0;
        let strata: Vec<Stratum> = rocks_top_down
            .iter()
            .map(|r| {
                let mut s = self.stratum(r, g_m_s2);
                if r.lith.is_mantle() && r.th_m > 0.0 {
                    let w = self.depth.integral(top_m, top_m + r.th_m);
                    if w > 0.0 {
                        s.k_m_yr *= r.th_m / w;
                    }
                }
                top_m += r.th_m.max(0.0);
                s
            })
            .collect();
        let below = Stratum { th_m: 0.0, k_m_yr: self.k_m_yr(self.log_k_crystalline, g_m_s2), porosity: self.below_porosity };
        let laws: Vec<DepthLaw> = rocks_top_down.iter().map(|r| self.depth_law_of(r)).collect();
        Profile::new_layered(&strata, &laws, below, self.depth, self.d_max_m)
    }

    /// The depth law a rock's permeability follows: `lava_depth` for a lava bed no older than the last measured point of the age law (`young_k[2]`), `depth`
    /// for every other rock (WATER TABLE v2).
    pub fn depth_law_of(&self, r: &Rock) -> DepthLaw {
        match (r.lith, self.lava_depth) {
            (Lith::Basalt, Some(l)) if r.age_yr <= self.young_k[2].0 => l,
            _ => self.depth,
        }
    }

    /// The conductivity of a column's surface, m/yr (the top stratum at depth 0): what the rain meets.
    pub fn surface_k_m_yr(&self, top: &Rock, g_m_s2: f64) -> f64 {
        self.k_m_yr(self.log_k(top), g_m_s2) * self.depth_law_of(top).f(0.0)
    }

    /// What the storm meets over a column whose beds (the mantle's layers first, if it has them) are `rocks_top_down`, m/yr (`None`: no beds). Without a
    /// mantle it is the top bed's surface conductivity (`surface_k_m_yr`). With one it is the LEAST conductive layer of the mantle: the water the storm
    /// brings ponds on it and runs off sideways (Raj 2021 p. 1: the clay of the Kuantan profile "will lead to surface runoff and ponding"; Lohse &
    /// Dietrich 2005's clay horizons of the old Hawaiian soil, "water moved ... laterally along the subsurface clay horizon contact": regolith-k.md
    /// section 3), not the top bed's.
    pub fn surface_k_of(&self, rocks_top_down: &[Rock], g_m_s2: f64) -> Option<f64> {
        let first = rocks_top_down.first()?;
        if !first.lith.is_mantle() {
            return Some(self.surface_k_m_yr(first, g_m_s2));
        }
        let mut k = f64::INFINITY;
        for r in rocks_top_down.iter().take_while(|r| r.lith.is_mantle()) {
            k = k.min(self.k_m_yr(self.log_k(r), g_m_s2));
        }
        Some(k)
    }

    /// The weathered mantle of a land column whose top bed is `top` (`Set::mantle` on; none otherwise), top down, to be laid over its beds. The rule is
    /// denude.rs's own (its soil law, Heimsath et al. 2005): a land stripped as fast as soil forms or faster (`E >= SOIL_P0_M_YR`, 88 m/Myr) is bare and
    /// keeps its rock, as the realm counts a bare column (`EpochRow::bare_cols`: the mean E at or over it, or no soil at the epoch's end); a land with no
    /// weathering zone (`land.zone_m` 0: no relief) has none. Then
    ///  * a crystalline top gets its saprolite over the zone's thickness and under it the fissured layer (`Mantle`);
    ///  * a lava top gets its clay saprolite over the zone's thickness once the soil law has had time to make `Mantle::lava_soil_m` of soil on it from
    ///    bare rock under its denudation at the epoch's end, in the age of its surface;
    ///  * every other class is unchanged (no source was read for them).
    /// The layers keep the top bed's porosity (judgment: the weathered rock is the same rock; the porosity is read only for the book's pore water).
    pub fn mantle_over(&self, top: &Rock, land: &Land) -> Vec<Rock> {
        if !self.mantle || !(land.zone_m > 0.0) {
            return Vec::new();
        }
        if land.e_mean_m_yr >= denude::SOIL_P0_M_YR || !(denude::steady_soil_m(land.e_end_m_yr) > 0.0) {
            return Vec::new();
        }
        let m = &self.mantle_laws;
        let layer = |lith: Lith, th_m: f64| Rock { lith, age_yr: top.age_yr, th_m, porosity: top.porosity };
        match top.lith {
            Lith::Crystalline => vec![layer(Lith::Saprolite, land.zone_m), layer(Lith::Fissured, m.fissured_th_m)],
            Lith::Basalt if denude::soil_after_m(0.0, land.e_end_m_yr, land.surface_age_yr.max(0.0)) >= m.lava_soil_m => vec![layer(Lith::LavaClay, land.zone_m)],
            _ => Vec::new(),
        }
    }

    /// The share of the rain's net water that cannot soak in (infiltration excess, Horton): `Storm::excess_share` of a ground that takes `k_inf_m_yr`
    /// (module doc, L7): the exponential `exp(-K / i)` of mean `storm.mean_mm_h` at shape 1.
    pub fn runoff_share(&self, k_inf_m_yr: f64) -> f64 {
        let k_mm_h = k_inf_m_yr * 1000.0 / (YEAR_S / 3600.0);
        self.storm.excess_share(k_mm_h)
    }

    /// The storm of the epoch's sky (`sky`: 0 humid, 1 arid, 2 mild, the order of the realm's `runoff_m_per_yr`): `storm_by_sky`'s entry, or the one `storm`.
    pub fn storm_in(&self, sky: usize) -> Storm {
        match self.storm_by_sky {
            Some(s) => s[sky.min(2)],
            None => self.storm,
        }
    }

    /// `runoff_share` in the epoch's sky: the same arithmetic with `storm_in(sky)` (with no `storm_by_sky` it is `runoff_share`, to the bit).
    pub fn runoff_share_in(&self, sky: usize, k_inf_m_yr: f64) -> f64 {
        let k_mm_h = k_inf_m_yr * 1000.0 / (YEAR_S / 3600.0);
        self.storm_in(sky).excess_share(k_mm_h)
    }
}

/// The density ratio rho_f / (rho_s - rho_f) of the Ghyben-Herzberg interface (40 for 1000 and 1025 kg/m3).
pub fn delta_of(rho_fresh: f64, rho_salt: f64) -> f64 {
    rho_fresh / (rho_salt - rho_fresh).max(1.0e-9)
}

/// The water table of a strip island of half-width `half_m` under recharge `n_m_yr` on a rock of conductivity `k_m_yr` (Dupuit-Ghyben-Herzberg):
/// `h(x)^2 = N (L^2 - x^2) / (K (1 + delta))`, `x` from the middle, m over the sea. The interface is `delta h` under the sea.
pub fn lens_head_m(x_m: f64, half_m: f64, n_m_yr: f64, k_m_yr: f64, delta: f64) -> f64 {
    sqrt((n_m_yr * (half_m * half_m - x_m * x_m) / (k_m_yr * (1.0 + delta))).max(0.0))
}

/// Haitjema & Mitchell-Bruker's water-table ratio WTR = R L^2 / (m K H d) (topography-controlled where above 1, recharge-controlled
/// where below), `m` 8 for one dimension, 16 for radial flow; R and K in the same units, L, H and d in m.
pub fn wtr(r: f64, l_m: f64, k: f64, h_m: f64, d_m: f64, m: f64) -> f64 {
    r * l_m * l_m / (m * k * h_m * d_m).max(1.0e-300)
}

// ---------------------------------------------------------------------------
// What a pass says: per column, per epoch, and the benchmarks' bins
// ---------------------------------------------------------------------------

/// The water of one column at the end of an epoch (`Realm::water`): the table under the column's own cell, the water the rain gave it and what ran off.
#[derive(Clone, Copy, Debug, Default)]
pub struct ColWater {
    /// The ground the column stands on and the water table, m over the sea; the depth to the table; whether the table stands at the ground (a spring or a
    /// stream's seep).
    pub z_m: f64,
    pub head_m: f64,
    pub depth_m: f64,
    pub spring: bool,
    /// The climate's net water (P - E, `Realm::runoff_of`), m/yr, the share of it that soaked in (the recharge) and the rest, which ran over the ground
    /// (the rivers' runoff), and the conductivity of the surface the rain met, m/yr.
    pub net_m_yr: f64,
    pub recharge_m_yr: f64,
    pub runoff_m_yr: f64,
    pub k_inf_m_yr: f64,
    /// Haitjema & Mitchell-Bruker's water-table ratio of the column (NaN where it is undefined: sea, no relief).
    pub wtr: f64,
}

/// Fan, Li & Miguez-Macho 2013 Table S3's depth bins: 0 (the table at the ground), (0, 0.25], (0.25, 1], (1, 2], (2, 3], (3, 5], (5, 10], (10, 20],
/// (20, 40], (40, 100], over 100 m.
pub const FAN_EDGES_M: [f64; 10] = [0.0, 0.25, 1.0, 2.0, 3.0, 5.0, 10.0, 20.0, 40.0, 100.0];

/// The share of the depths (m) in each of Fan's 11 bins, percent.
pub fn fan_bins(depths_m: &[f64]) -> [f64; 11] {
    let mut c = [0.0f64; 11];
    for &d in depths_m {
        let k = if d <= 1.0e-6 { 0 } else { 1 + FAN_EDGES_M[1..].iter().take_while(|&&e| d > e).count() };
        c[k] += 1.0;
    }
    let n = depths_m.len().max(1) as f64;
    for x in c.iter_mut() {
        *x *= 100.0 / n;
    }
    c
}

/// The quantile `q` (0..1) of a sorted list.
pub fn quantile(sorted: &[f64], q: f64) -> f64 {
    if sorted.is_empty() {
        return f64::NAN;
    }
    sorted[((sorted.len() - 1) as f64 * q.clamp(0.0, 1.0)) as usize]
}

/// An epoch's ground water, counted over the map's land cells (`EpochRow::water`).
#[derive(Clone, Debug, Default)]
pub struct WaterRow {
    /// Whether the pass ran, the land cells of the map and how many stand at a spring.
    pub on: bool,
    pub land_cells: u32,
    pub spring_cells: u32,
    /// The depth to the table over the land cells: mean, 10th, 50th, 90th percentile, m; and the share of the land in Fan's 11 bins, percent.
    pub depth_mean_m: f64,
    pub depth_p10_m: f64,
    pub depth_p50_m: f64,
    pub depth_p90_m: f64,
    pub fan_bins: [f64; 11],
    /// The net water, the recharge and the overland runoff, mean over the land, m/yr.
    pub net_mean_m_yr: f64,
    pub recharge_mean_m_yr: f64,
    pub runoff_mean_m_yr: f64,
    /// The flows of the steady state, m3/yr: the recharge, the springs (the streams' baseflow), the water that reaches the sea underground, the share
    /// the balance leaves out (it is 1e-9 or under), and the baseflow's share of the streams' water, springs over (springs + overland runoff).
    pub recharge_m3_yr: f64,
    pub springs_m3_yr: f64,
    pub coast_m3_yr: f64,
    pub imbalance: f64,
    pub bfi: f64,
    /// Haitjema & Mitchell-Bruker: the share of the land columns with the ratio over 1 (topography-controlled), and the median depth to the table of
    /// those over and under 1, m.
    pub wtr_gt1_share: f64,
    pub wtr_depth_p50_gt1_m: f64,
    pub wtr_depth_p50_lt1_m: f64,
    /// The pores' water at the end of the epoch, whole moles of H2O in all the columns, and what the epoch changed it by (paid by the open ocean).
    pub stock_mol: i128,
    pub stock_change_mol: i128,
    /// The solver: Picard iterations, conjugate-gradient iterations, whether it converged (its seconds are `Realm::water_secs`: a row is the same text
    /// in two plays of one realm).
    pub outer: u32,
    pub cg: u32,
    pub converged: bool,
}

#[cfg(test)]
#[path = "../../../tests/world/chem/ground__tests.rs"]
mod tests;

/// A check of the Jacobian: the relative error of `-J v` against the finite difference `(F(h + eps v) - F(h)) / eps` (negated) over the land cells, for a
/// deterministic pseudo-random `v` of at most `scale` metres, at the heads `head`. The error is small away from the kinks of the transmissivity (the
/// strata's edges), which the finite difference steps over.
pub fn jacobian_check(g: &Grid, profiles: &[Profile], delta: f64, nu: &Numerics, head: &[f64], scale: f64, eps: f64) -> f64 {
    jacobian_check_with(g, profiles, delta, nu, None, head, scale, eps)
}

/// `jacobian_check` with the hillslope's drains in the system (`solve_with`).
pub fn jacobian_check_with(g: &Grid, profiles: &[Profile], delta: f64, nu: &Numerics, drains: Option<&Drains>, head: &[f64], scale: f64, eps: f64) -> f64 {
    let n = g.w * g.h;
    let land: Vec<bool> = (0..n).map(|i| g.z_m[i] > 0.0).collect();
    let src: Vec<f64> = (0..n).map(|i| if land[i] { g.recharge_m_yr[i] * g.dx_m * g.dx_m } else { 0.0 }).collect();
    let mut seed = 12345u64;
    let mut v = vec![0.0f64; n];
    for i in 0..n {
        if land[i] {
            seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            v[i] = scale * (((seed >> 33) as f64) / (1u64 << 31) as f64 - 0.5);
        }
    }
    let (mut e0, mut e1) = (Eval::new(n), Eval::new(n));
    eval(g, profiles, delta, nu, drains, &land, head, &src, &mut e0);
    let h1: Vec<f64> = (0..n).map(|i| head[i] + eps * v[i]).collect();
    eval(g, profiles, delta, nu, drains, &land, &h1, &src, &mut e1);
    let mut out = vec![0.0f64; n];
    minus_jv(g, &land, &land, &e0, head, &v, &mut out);
    let (mut num, mut den) = (0.0f64, 0.0f64);
    for i in 0..n {
        if land[i] {
            let fd = (e1.f[i] - e0.f[i]) / eps;
            num += (fd + out[i]) * (fd + out[i]);
            den += out[i] * out[i];
        }
    }
    sqrt(num / den.max(1.0e-300))
}
