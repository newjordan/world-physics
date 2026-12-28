//! CAVES v4: the dry caves the geology makes besides karst: sea caves at cliffed coasts, talus caves under cliffs, crevice
//! (gravitational / tectonic) caves behind scarps, and lava tubes in lava-topped land. Opt-in: nothing calls `other_caves` unless asked;
//! its networks go to `Voxels::with_caves` and then, like the karst's, to the mechanics' rules (`super::rules`, with `soluble_host`
//! off: none of these is dissolved). Sources: `source notes: caves-v4-other.md` (quoted there), `coast-waves.md`, `lava-tubes.md`.
//!
//! WHAT IS READ. The ground the caller's voxels stand on (`Voxels::ground_m`: the fine ground's when it is on, else the cells' heights
//! laid bilinear), sampled every `SAMPLE_M` (16 m, the fine ground's node); the rock in it (`Voxels::column_raw`, `mat_in`) and its
//! strength (the `Maturity`'s compositions and mechanics: intact UCS, Hoek-Brown rock mass at the maturity's GSI); the settings' sea,
//! wind and gravity; the makeup's beds (lava tops) and ground water (`Makeup::table_in`).
//!
//! 1. CLIFFS. A node of the ground is cliff where its slope (central differences over 16 m) is at least `cliff_deg(16 m)` = 48.4 deg:
//!    Loye, Jaboyedoff & Pedrazzini 2009 (NHESS 9:1643), the angle where the "rock cliffs" population of a DEM's slope distribution
//!    becomes dominant over the "steep slopes", which falls with the DEM's cell size as `55.27 - 0.43 x` (their Fig. 15, 1-25 m cells;
//!    judgment: one Alpine site's fit, used for every rock). In each 1 km cell the connected cliff nodes are faces; the face of the
//!    greatest relief (the top of its ring of nodes over its foot) is the cell's face (judgment: one face, and so at most one cave of
//!    each kind, per cell).
//! 2. SEA CAVES (Furlani et al. 2023, Gozo; NPS): "Sea caves are very common landforms in areas where there is a steep sea cliff. Wave
//!    action weakens the rock masses along joints and faults". A face whose foot is at or under today's sea, beside the sea, makes one
//!    where (a) the waves of the world's own wind reach it (they travel toward the face: `Air::from`; their height from the fetch upwind
//!    by the geology's and the erosion lane's SPM law, `erosion::coast::fetch_waves`, broken onto the face by `coast::breaker`, and no
//!    higher than 0.78 of the water's depth at the toe, CEM's breaker index), and (b) those waves can erode the weakest rock in the band
//!    they work, from the breaker depth `H_f / 0.78` under the sea to `H_f` over it: Sunamura 2015 eq. [7]'s threshold `rho g H_f / S_c
//!    >= 0.0015` (breaking waves), `S_c` the rock mass's compressive strength (judgment: the mass's, not the intact rock's: a sea cave is
//!    cut where the rock is broken). It runs straight into the face from where the land rises over its crown, floor at the band's foot,
//!    at Gozo's medians: 65 m long, 13 m high, 13.5 m wide (Table 1, DERIVED medians). Sea water stands in it to today's sea
//!    (`Seg::table` = 0; judgment: no tide).
//! 3. TALUS CAVES (NPS "Talus Caves": "within rubble shed from steep sided or sheer exposures of bedrock", of "competent rock types").
//!    A face of competent rock (judgment: intact UCS >= 25 MPa, Hoek-Brown grade R3 "medium strong" or stronger) with at least
//!    `TALUS_RELIEF_M` of relief and its foot on dry land makes one along its foot, at most 100 m long (NPS: "upwards of a 100 meters").
//!    judgments: 1.5 m wide, 1 m high (NPS: "short, tight, and small"), under 2 m of blocks. The world lays no talus apron (its ground
//!    is rock or regolith to the foot): the passage is cut in what is there (a named shortfall).
//! 4. CREVICE CAVES (Lenart & Panek 2013: crevice-type caves "formed during the evolution of slope failures by the disintegration of rock
//!    blocks", "regularly narrow-shaped ... with high walls", "tens or hundreds of meters" long; Table 3's largest are 16-60 m deep).
//!    A face of competent rock with at least 16 m of relief makes a crack parallel to its top edge, set back by half its relief (at most
//!    50 m), as long as the face runs in the cell, as deep as the relief (at most 60 m), 1 m wide, under 2 m of wedged blocks, its way in
//!    a shaft at one end (judgments: the width, the setback, the roof, the shaft). FAULTS: the settings hold no fault plane, only a
//!    shear magnitude per cell (`Settings::under().shear`); no cave is laid from it; the tally counts the caves in sheared cells.
//! 5. LAVA TUBES (`chem::tube`, `lava-tubes.md`): a tube needs lava at the top of land, a makeup column whose top bed is a `Kind::Flow`
//!    and is not under the sea. The realm's tube pass alone knows whether that lava made tubes (pahoehoe or aa, drained or filled, covered
//!    or unroofed), how many (an expectation per column), how big and how wet; the bake keeps the piles, not the tube families. So no
//!    tube is laid here: the lava-topped land columns are counted in the tally. Measured 12-02 (the realm with its defaults, N = 32):
//!    seed 22 no lava bed at all (and its N = 8 bake: 437 land columns, 0 lava-topped); seed 25 one lava-topped land column (112, 80),
//!    46.9 m of basalt flow at 1156 m, holding 0.06 tubes (expectation) of one family, 10 km long, 1.6 x 1.1 m (under the realm's
//!    1.5 m walkable), partly flooded (2.3 km dry); seed 29 one, (112, 112), 61.6 m of basalt flow at 183 m, 0.06 tubes of one family,
//!    7.0 km, 1.5 x 1.1 m, partly flooded (2.9 km dry). Under one expected tube nothing would be laid anyway (judgment: a fraction of a
//!    tube is no tube).
//!
//! Every piece is drawn at its physical size; the roofs are the rules' (`super::rules`). Each piece's `table` is the solved table where
//! the makeup has one (as `Rules::table_at`), the sea's 0 in a sea cave, else -infinity (dry).

use std::collections::BTreeMap;

use crate::world::cave_mature::Maturity;
use crate::world::chem::realm::Kind;
use crate::world::erosion::coast;
use crate::world::fluids::Cave;
use crate::world::geology::{Water, H, W};
use crate::world::makeup::wet_of_column;
use crate::world::voxel::{self, Column, Passages, Seg, Voxels, CELL_M};

/// The ground's sampling, m (the fine ground's node, `fine::DX_M`).
pub const SAMPLE_M: f64 = 16.0;
/// Loye et al. 2009 Fig. 15: the cliffs' threshold angle (deg) against the DEM's cell size x (m): `55.27 - 0.43 x`, fitted on 1-25 m.
pub const LOYE_A: f64 = 55.27;
pub const LOYE_B: f64 = -0.43;
/// judgment: a face is at least two cliff nodes (32 m of cliff).
pub const FACE_MIN_NODES: usize = 2;
/// judgment: a cell whose 3 x 3 cells' heights span less than this cannot hold a face of the least relief any cave here needs on the
/// bilinear ground (a cost cut: the cell is not sampled; never applied on the fine ground).
pub const SKIP_RELIEF_M: f64 = 10.0;
/// judgment: a competent rock is Hoek-Brown grade R3 ("medium strong", 25-50 MPa) or stronger (Premaillon et al. 2018 Table 1).
pub const COMPETENT_UCS_PA: f64 = 25.0e6;
/// Sunamura 2015 eq. [7]: the threshold of `rho g H_f / S_c` for breaking waves (laboratory fit, Fig. 6).
pub const SUNAMURA_EPS: f64 = 0.0015;
/// judgment: sea water's density, kg/m3 (the value `coast-waves.md`'s own arithmetic uses).
pub const RHO_SEA: f64 = 1025.0;
/// Gozo's sea caves (Furlani et al. 2023 Table 1, DERIVED medians): length 65 m (n = 6), entrance height 13 m (n = 10), width 13.5 m (n = 11).
pub const SEA_L_M: f64 = 65.0;
pub const SEA_H_M: f64 = 13.0;
pub const SEA_W_M: f64 = 13.5;
/// judgment: a talus cave needs a face of 10 m (a rockfall of blocks bigger than its passage).
pub const TALUS_RELIEF_M: f64 = 10.0;
/// NPS: talus passages wind "for upwards of a 100 meters".
pub const TALUS_L_MAX_M: f64 = 100.0;
/// judgments: a talus passage 1.5 m wide and 1 m high, under 2 m of blocks.
pub const TALUS_W_M: f64 = 1.5;
pub const TALUS_H_M: f64 = 1.0;
pub const BLOCK_ROOF_M: f64 = 2.0;
/// Lenart & Panek 2013 Table 3: the largest crevice-type caves are 16-60 m deep (judgment: the range taken as the crack's bounds).
pub const CREVICE_MIN_M: f64 = 16.0;
pub const CREVICE_MAX_M: f64 = 60.0;
/// judgments: a crevice 1 m wide, set back from the edge by half the relief, at most 50 m.
pub const CREVICE_W_M: f64 = 1.0;
pub const CREVICE_SETBACK_MAX_M: f64 = 50.0;
/// judgment: a piece of passage is at most 12 m (the generator's and the maturing's station).
pub const PIECE_M: f64 = 12.0;

/// The kinds, in the tally's names.
pub const SEA: &str = "sea cave";
pub const TALUS: &str = "talus cave";
pub const CREVICE: &str = "crevice cave";
pub const TUBE: &str = "lava tube";

/// What `other_caves` laid, by kind: (networks, metres of passage), and what it found and why not more.
#[derive(Clone, Debug, Default)]
pub struct OtherTally {
    pub kinds: std::collections::BTreeMap<&'static str, (u64, f64)>,
    pub notes: Vec<String>,
}

/// The cliffs' threshold angle at a sampling of `x` metres (Loye et al. 2009 Fig. 15; None past their 25 m).
pub fn cliff_deg(x: f64) -> Option<f64> {
    (x <= 25.0).then_some(LOYE_A + LOYE_B * x)
}

/// One cell's steepest face.
#[derive(Clone, Copy, Debug)]
pub struct Face {
    pub cell: (i32, i32),
    /// Its top and its foot (map metres, ground m), its middle, its downslope unit vector, its run along the strike (m), its nodes.
    pub top: (f64, f64, f64),
    pub foot: (f64, f64, f64),
    pub mid: (f64, f64),
    pub n: (f64, f64),
    pub run: f64,
    pub nodes: usize,
}

impl Face {
    pub fn relief(&self) -> f64 {
        self.top.2 - self.foot.2
    }
}

/// The cell's faces' best (greatest relief), if any (section 1).
pub fn face_of(v: &Voxels, cell: (i32, i32), thr_deg: f64) -> Option<Face> {
    // 64 x 64 nodes from half a node outside the cell's corner: nodes 1..63 are the cell's own (centres 8 m to 1000 m in)
    const N: usize = 64;
    let (x0, y0) = (f64::from(cell.0) * CELL_M - SAMPLE_M / 2.0, f64::from(cell.1) * CELL_M - SAMPLE_M / 2.0);
    let pos = |i: usize| -> f64 { i as f64 * SAMPLE_M };
    let mut z = vec![0.0; N * N];
    for j in 0..N {
        for i in 0..N {
            z[j * N + i] = v.ground_m(x0 + pos(i), y0 + pos(j));
        }
    }
    let tan_thr = thr_deg.to_radians().tan();
    let mut grad = vec![(0.0, 0.0); N * N];
    let mut cliff = vec![false; N * N];
    for j in 1..N - 1 {
        for i in 1..N - 1 {
            let sx = (z[j * N + i + 1] - z[j * N + i - 1]) / (2.0 * SAMPLE_M);
            let sy = (z[(j + 1) * N + i] - z[(j - 1) * N + i]) / (2.0 * SAMPLE_M);
            grad[j * N + i] = (sx, sy);
            cliff[j * N + i] = (sx * sx + sy * sy).sqrt() >= tan_thr;
        }
    }
    let mut seen = vec![false; N * N];
    let mut best: Option<Face> = None;
    for start in 0..N * N {
        if !cliff[start] || seen[start] {
            continue;
        }
        let mut comp = vec![start];
        seen[start] = true;
        let mut k = 0;
        while k < comp.len() {
            let c = comp[k];
            k += 1;
            let (i, j) = (c % N, c / N);
            for (di, dj) in [(1i64, 0i64), (-1, 0), (0, 1), (0, -1)] {
                let (a, b) = (i as i64 + di, j as i64 + dj);
                if a < 1 || b < 1 || a >= N as i64 - 1 || b >= N as i64 - 1 {
                    continue;
                }
                let q = b as usize * N + a as usize;
                if cliff[q] && !seen[q] {
                    seen[q] = true;
                    comp.push(q);
                }
            }
        }
        if comp.len() < FACE_MIN_NODES {
            continue;
        }
        let (mut sx, mut sy, mut gx, mut gy) = (0.0, 0.0, 0.0, 0.0);
        for &c in &comp {
            sx += x0 + pos(c % N);
            sy += y0 + pos(c / N);
            let (a, b) = grad[c];
            let l = (a * a + b * b).sqrt().max(1e-12);
            gx -= a / l;
            gy -= b / l;
        }
        let m = comp.len() as f64;
        let mid = (sx / m, sy / m);
        // the face's middle must lie in the cell (a face across a border is its middle's cell's)
        if (mid.0 / CELL_M).floor() as i32 != cell.0 || (mid.1 / CELL_M).floor() as i32 != cell.1 {
            continue;
        }
        let gl = (gx * gx + gy * gy).sqrt();
        if gl < 1e-9 {
            continue;
        }
        let n = (gx / gl, gy / gl);
        let t = (-n.1, n.0);
        let (mut top, mut foot) = ((0.0, 0.0, f64::NEG_INFINITY), (0.0, 0.0, f64::INFINITY));
        let (mut lo, mut hi) = (f64::INFINITY, f64::NEG_INFINITY);
        let inc: std::collections::HashSet<usize> = comp.iter().copied().collect();
        for &c in &comp {
            let (i, j) = (c % N, c / N);
            let p = (x0 + pos(i), y0 + pos(j));
            let s = p.0 * t.0 + p.1 * t.1;
            lo = lo.min(s);
            hi = hi.max(s);
            for dj in -1i64..=1 {
                for di in -1i64..=1 {
                    let (a, b) = (i as i64 + di, j as i64 + dj);
                    if a < 0 || b < 0 || a >= N as i64 || b >= N as i64 {
                        continue;
                    }
                    let q = b as usize * N + a as usize;
                    if inc.contains(&q) {
                        continue;
                    }
                    let (qx, qy, qz) = (x0 + pos(a as usize), y0 + pos(b as usize), z[q]);
                    if qz > top.2 {
                        top = (qx, qy, qz);
                    }
                    if qz < foot.2 {
                        foot = (qx, qy, qz);
                    }
                }
            }
        }
        let f = Face { cell, top, foot, mid, n, run: hi - lo + SAMPLE_M, nodes: comp.len() };
        if best.is_none_or(|b| f.relief() > b.relief()) {
            best = Some(f);
        }
    }
    best
}

/// The rock at a point and height: (intact UCS, rock-mass compressive strength), Pa; None where it is not solid rock (loose ground,
/// water, air, a void).
pub fn strength(v: &Voxels, m: &Maturity, col: &Column, mx: f64, my: f64, zz: f64) -> Option<(f64, f64)> {
    if zz >= col.ground {
        return None;
    }
    let mat = v.mat_in(col, zz);
    if !voxel::is_solid(mat) || mat == voxel::REGOLITH || mat == voxel::SAND {
        return None;
    }
    let comp = m.mk.comp_in(mat, mx, my, zz, col.ground - zz, wet_of_column(col));
    let p = m.mech.props(comp);
    if p.loose.is_some() || p.ucs <= 0.0 {
        return None;
    }
    Some((p.ucs, p.rock_mass(m.params.gsi, 0.0).sigma_cm))
}

/// The solved water table at a point (as `Rules::table_at`): open water's top, else the makeup's table, else `fallback`.
fn table_at(m: &Maturity, col: &Column, mx: f64, my: f64, fallback: f64) -> f64 {
    if col.water_top > col.ground {
        return f64::INFINITY;
    }
    let mk = &m.mk;
    match mk.column_of(mx, my).and_then(|ci| mk.table_in(ci, mx, my, Some(col.ground))) {
        Some(t) => col.ground - t.depth_m,
        None => fallback,
    }
}

/// A straight passage from `a` to `b` (map metres) cut in pieces of at most `PIECE_M`, each piece level at its middle's height
/// (`zc_of`), with its water table (`table_of`).
fn line(a: (f64, f64), b: (f64, f64), w: f64, h: f64, zc_of: &dyn Fn(f64, f64) -> f64, table_of: &dyn Fn(f64, f64, f64) -> f64) -> Vec<Seg> {
    let len = ((b.0 - a.0).powi(2) + (b.1 - a.1).powi(2)).sqrt();
    let k = (len / PIECE_M).ceil().max(1.0) as usize;
    let at = |u: f64| (a.0 + (b.0 - a.0) * u, a.1 + (b.1 - a.1) * u);
    (0..k)
        .map(|i| {
            let (p, q) = (at(i as f64 / k as f64), at((i + 1) as f64 / k as f64));
            let mid = ((p.0 + q.0) / 2.0, (p.1 + q.1) / 2.0);
            let zc = zc_of(mid.0, mid.1);
            Seg { a: [p.0, p.1, zc], b: [q.0, q.1, zc], w, h, canyon: 0.0, arch: 0.0, table: table_of(mid.0, mid.1, zc) }
        })
        .collect()
}

/// A line through `c` along the unit vector `t`, `len` long, clipped to the cell (map metres): its two ends (None if under 1 m).
fn clip_to_cell(cell: (i32, i32), c: (f64, f64), t: (f64, f64), len: f64) -> Option<((f64, f64), (f64, f64))> {
    let (x0, y0, x1, y1) = (f64::from(cell.0) * CELL_M, f64::from(cell.1) * CELL_M, f64::from(cell.0 + 1) * CELL_M, f64::from(cell.1 + 1) * CELL_M);
    if c.0 < x0 || c.0 >= x1 || c.1 < y0 || c.1 >= y1 {
        return None;
    }
    let reach = |sgn: f64| -> f64 {
        let mut s = len / 2.0;
        for (p, d, lo, hi) in [(c.0, t.0 * sgn, x0, x1), (c.1, t.1 * sgn, y0, y1)] {
            if d > 1e-12 {
                s = s.min((hi - 1e-6 - p) / d);
            } else if d < -1e-12 {
                s = s.min((lo - p) / d);
            }
        }
        s.max(0.0)
    };
    let (sa, sb) = (reach(-1.0), reach(1.0));
    (sa + sb > 1.0).then_some(((c.0 - t.0 * sa, c.1 - t.1 * sa), (c.0 + t.0 * sb, c.1 + t.1 * sb)))
}

/// One network of pieces in one cell, with its way in (`mouth`: a shaft there) if it has a vertical one.
fn network(v: &Voxels, cell: (i32, i32), segs: Vec<Seg>, mouth: Option<(f64, f64)>) -> Option<Passages> {
    let g = *segs.get(segs.len() / 2)?;
    let (mx, my) = ((g.a[0] + g.b[0]) / 2.0, (g.a[1] + g.b[1]) / 2.0);
    let (floor, crown) = g.floor_crown();
    let ground = v.ground_m(mx, my);
    let void_m3: f64 = segs.iter().map(|s| s.len_m() * std::f64::consts::FRAC_PI_4 * s.w * s.h).sum();
    let cave = Cave {
        at: cell,
        bed: 0,
        rock: v.rock_at(mx, my, (floor + crown) / 2.0),
        depth: (ground - crown).max(0.0).round() as i32,
        thick: (crown - floor).round() as i32,
        open: 1000,
        flooded: false,
        sour: false,
        mouth: mouth.is_some(),
    };
    Some(Passages { cave, top_m: crown, bot_m: floor, runs: Vec::new(), width: g.w, height: g.h, segs, standing_from: usize::MAX, void_m3, table_m: g.table, mouth_xy: mouth })
}

/// The world's waves: gravity, the wind's speed (m/s) and the way the waves travel (unit vector, map x east y south).
#[derive(Clone, Copy, Debug)]
pub struct Waves {
    pub g: f64,
    pub u10: f64,
    pub dir: (f64, f64),
}

impl Waves {
    pub fn of(v: &Voxels) -> Waves {
        let s = &v.s;
        // `Geology::wind`: the quarter it blows FROM: 0 west, 1 east, 2 north, 3 south (y south); the waves travel downwind
        let dir = match s.air.from {
            0 => (1.0, 0.0),
            1 => (-1.0, 0.0),
            2 => (0.0, 1.0),
            _ => (0.0, -1.0),
        };
        Waves { g: crate::world::mechanics::world_gravity(s), u10: f64::from(s.air.wind) / 10.0, dir }
    }

    /// The fetch upwind of a cell, m, as `Geology::surf` runs it: the sea's run (Some(0): land upwind), None where the sea is open
    /// past the map's edge (its waves fully grown).
    pub fn fetch(&self, v: &Voxels, cell: (i32, i32)) -> Option<f64> {
        let (dx, dy) = (-self.dir.0.round() as i32, -self.dir.1.round() as i32);
        let mut run = 0.0;
        let (mut x, mut y) = (cell.0 + dx, cell.1 + dy);
        loop {
            if x < 0 || y < 0 || x >= W || y >= H {
                return None;
            }
            if v.s.cell(x, y).water != Water::Sea {
                return Some(run);
            }
            run += CELL_M;
            x += dx;
            y += dy;
        }
    }

    /// The breaking height of the waves on a face whose downslope (seaward) normal is `n`, m (0: they do not reach it).
    pub fn on_face(&self, v: &Voxels, cell: (i32, i32), n: (f64, f64)) -> f64 {
        let cos_in = -(self.dir.0 * n.0 + self.dir.1 * n.1);
        if cos_in <= 0.0 {
            return 0.0;
        }
        let fetch = self.fetch(v, cell);
        if fetch == Some(0.0) {
            return 0.0;
        }
        let (hs, tp) = coast::fetch_waves(self.u10, fetch, self.g);
        coast::breaker(hs, tp, cos_in.clamp(-1.0, 1.0).acos(), self.g).0
    }
}

/// A sea cliff's shore (section 2): the shoreline down the face's line from its top, the water's depth 32 m out from it, and the
/// weakest rock mass (Pa; 0 for loose ground or a void) 8 m into the land in the band waves of breaking height `hf` work, from `hf / 0.78`
/// under the sea to `hf` over it.
pub fn shore_band(v: &Voxels, m: &Maturity, f: &Face, hf: f64) -> Result<((f64, f64), f64, f64), &'static str> {
    let mut s0 = None;
    for k in 0..400 {
        let p = (f.top.0 + f.n.0 * 4.0 * f64::from(k), f.top.1 + f.n.1 * 4.0 * f64::from(k));
        if v.ground_m(p.0, p.1) <= 0.0 {
            s0 = Some(p);
            break;
        }
    }
    let s0 = s0.ok_or("no shoreline down the face")?;
    let toe = -v.ground_m(s0.0 + f.n.0 * 2.0 * SAMPLE_M, s0.1 + f.n.1 * 2.0 * SAMPLE_M);
    let (z0, z1) = (-hf / coast::GAMMA_B, hf);
    let pin = (s0.0 - f.n.0 * 8.0, s0.1 - f.n.1 * 8.0);
    let col = v.column_raw(pin.0, pin.1, true);
    let mut sc = f64::INFINITY;
    for i in 0..=8 {
        let zz = z0 + (z1 - z0) * f64::from(i) / 8.0;
        if zz >= col.ground {
            continue;
        }
        // loose ground or a void in the band has no strength: the waves take it
        sc = sc.min(strength(v, m, &col, pin.0, pin.1, zz).map_or(0.0, |x| x.1));
    }
    if !sc.is_finite() {
        return Err("no ground in the wave band");
    }
    Ok((s0, toe, sc))
}

/// A sea cliff's cave (section 2): the cave, the waves at the face and the band's weakest rock mass (Pa); or why not.
pub fn sea_cave(v: &Voxels, m: &Maturity, f: &Face, w: &Waves) -> Result<(Passages, f64, f64), &'static str> {
    let hb = w.on_face(v, f.cell, f.n);
    if hb <= 0.0 {
        return Err("sheltered from the waves (lee of the wind, or land upwind)");
    }
    let (_, toe, _) = shore_band(v, m, f, hb)?;
    let hf = hb.min(coast::GAMMA_B * toe.max(0.0));
    if hf <= 0.0 {
        return Err("no water at the toe");
    }
    let (s0, _, sc) = shore_band(v, m, f, hf)?;
    if RHO_SEA * w.g * hf < SUNAMURA_EPS * sc {
        return Err("waves under Sunamura's threshold for the band's rock mass");
    }
    let z0 = -hf / coast::GAMMA_B;
    // into the face from where the land stands over the cave's crown
    let (floor, crown) = (z0, z0 + SEA_H_M);
    let mut a = None;
    for i in 0..200 {
        let p = (s0.0 - f.n.0 * 2.0 * f64::from(i), s0.1 - f.n.1 * 2.0 * f64::from(i));
        if v.ground_m(p.0, p.1) > crown {
            a = Some(p);
            break;
        }
    }
    let a = a.ok_or("the land never stands over the cave's crown")?;
    let b = (a.0 - f.n.0 * SEA_L_M, a.1 - f.n.1 * SEA_L_M);
    let segs = line(a, b, SEA_W_M, SEA_H_M, &|_, _| floor + SEA_H_M / 2.0, &|_, _, _| 0.0);
    network(v, f.cell, segs, None).map(|p| (p, hf, sc)).ok_or("no piece")
}

type Why = (&'static str, &'static str);

/// What one cell gives: its networks by kind, and why a kind was not laid at its face.
fn cell_caves(v: &Voxels, m: &Maturity, cell: (i32, i32), thr: f64, waves: &Waves) -> (Vec<(&'static str, Passages)>, Vec<Why>) {
    let s = &v.s;
    let (mut out, mut why) = (Vec::new(), Vec::new());
    if v.fine.is_none() {
        let (mut lo, mut hi) = (f64::INFINITY, f64::NEG_INFINITY);
        for dy in -1..=1 {
            for dx in -1..=1 {
                let h = f64::from(s.cell(cell.0 + dx, cell.1 + dy).height);
                lo = lo.min(h);
                hi = hi.max(h);
            }
        }
        if hi - lo < SKIP_RELIEF_M {
            return (out, why);
        }
    }
    let Some(f) = face_of(v, cell, thr) else { return (out, why) };
    if f.top.2 <= 0.0 {
        // a scarp under the sea: no cliff the waves or the air work
        return (out, why);
    }
    let relief = f.relief();
    let t = (-f.n.1, f.n.0);
    let near_sea = [(0, 0), (1, 0), (-1, 0), (0, 1), (0, -1)].iter().any(|(dx, dy)| s.cell(cell.0 + dx, cell.1 + dy).water == Water::Sea);
    if f.foot.2 <= 0.0 && near_sea {
        match sea_cave(v, m, &f, waves) {
            Ok((p, _, _)) => out.push((SEA, p)),
            Err(e) => why.push((SEA, e)),
        }
        return (out, why);
    }
    if f.foot.2 <= 0.0 {
        why.push((TALUS, "foot under today's sea level away from the sea"));
        return (out, why);
    }
    // the face's rock, 5 m into it at its middle height
    let probe = (f.mid.0 - f.n.0 * 5.0, f.mid.1 - f.n.1 * 5.0);
    let pcol = v.column_raw(probe.0, probe.1, true);
    let zmid = ((f.top.2 + f.foot.2) / 2.0).min(pcol.ground - 5.0);
    if !strength(v, m, &pcol, probe.0, probe.1, zmid).is_some_and(|x| x.0 >= COMPETENT_UCS_PA) {
        why.push((TALUS, "face not competent rock"));
        why.push((CREVICE, "face not competent rock"));
        return (out, why);
    }
    let tbl = |x: f64, y: f64, _z: f64| -> f64 {
        let col = v.column_raw(x, y, false);
        table_at(m, &col, x, y, f64::NEG_INFINITY)
    };
    // the talus cave along the foot, half a node out from it
    if relief >= TALUS_RELIEF_M {
        let c = (f.foot.0 + f.n.0 * SAMPLE_M / 2.0, f.foot.1 + f.n.1 * SAMPLE_M / 2.0);
        match clip_to_cell(cell, c, t, f.run.min(TALUS_L_MAX_M)) {
            Some((a, b)) => {
                let zc = |x: f64, y: f64| v.ground_m(x, y) - BLOCK_ROOF_M - TALUS_H_M / 2.0;
                if let Some(p) = network(v, cell, line(a, b, TALUS_W_M, TALUS_H_M, &zc, &tbl), None) {
                    out.push((TALUS, p));
                }
            }
            None => why.push((TALUS, "foot outside the cell")),
        }
    } else {
        why.push((TALUS, "relief under 10 m"));
    }
    // the crevice behind the top edge
    if relief >= CREVICE_MIN_M {
        let back = (relief / 2.0).min(CREVICE_SETBACK_MAX_M);
        let c = (f.top.0 - f.n.0 * back, f.top.1 - f.n.1 * back);
        let depth = relief.min(CREVICE_MAX_M) - BLOCK_ROOF_M;
        match clip_to_cell(cell, c, t, f.run.min(CELL_M)) {
            Some((a, b)) => {
                let zc = |x: f64, y: f64| v.ground_m(x, y) - BLOCK_ROOF_M - depth / 2.0;
                if let Some(p) = network(v, cell, line(a, b, CREVICE_W_M, depth, &zc, &tbl), Some(a)) {
                    out.push((CREVICE, p));
                }
            }
            None => why.push((CREVICE, "edge outside the cell")),
        }
    } else {
        why.push((CREVICE, "relief under 16 m"));
    }
    (out, why)
}

/// The lava tubes (section 5): the makeup's lava-topped land columns, counted; no tube is laid from the bake (it keeps no tube family).
fn lava_tubes(_v: &Voxels, m: &Maturity, tally: &mut OtherTally) -> Vec<Passages> {
    let mk = &m.mk;
    let set = crate::world::chem::tube::Set::default();
    let (mut land_cols, mut lava_top, mut thick) = (0u32, 0u32, 0u32);
    for (i, c) in mk.strata.cols.iter().enumerate() {
        let Some(ch) = mk.chem.cols.get(i) else { continue };
        if ch.submerged {
            continue;
        }
        land_cols += 1;
        let Some(top) = c.beds.last().filter(|b| b.kind == Kind::Flow) else { continue };
        lava_top += 1;
        if top.thick_m >= set.roof_m + set.walkable_m {
            thick += 1;
        }
    }
    tally.notes.push(format!(
        "lava tubes: makeup land columns {land_cols}, lava-topped {lava_top} (top flow thick enough for a walkable tube under the realm's roof: {thick}); \
         none laid: the bake keeps no tube family (the realm's own count, size and water are `Realm::cols[..].tubes`)"
    ));
    Vec::new()
}

/// The other dry caves of the realm (`v`'s ground and the makeup's rock), as networks for `Voxels::with_caves`.
pub fn other_caves(v: &Voxels, m: &Maturity, threads: usize) -> (Vec<Passages>, OtherTally) {
    let mut tally = OtherTally::default();
    for k in [SEA, TALUS, CREVICE, TUBE] {
        tally.kinds.insert(k, (0, 0.0));
    }
    let thr = cliff_deg(SAMPLE_M).expect("16 m is inside Loye's fit");
    let waves = Waves::of(v);
    let rows: Vec<i32> = (0..H).collect();
    let threads = threads.max(1);
    // land cells and the sea cells beside them, row by row, each row's cells in order: the same on any number of threads
    let per_row: Vec<Vec<(Vec<(&'static str, Passages)>, Vec<Why>)>> = std::thread::scope(|sc| {
        let hs: Vec<_> = rows
            .chunks(rows.len().div_ceil(threads))
            .map(|ch| {
                let waves = &waves;
                sc.spawn(move || {
                    ch.iter()
                        .map(|&y| {
                            (0..W)
                                .filter(|&x| {
                                    v.s.cell(x, y).water == Water::Land
                                        || [(1, 0), (-1, 0), (0, 1), (0, -1)].iter().any(|(dx, dy)| v.s.cell(x + dx, y + dy).water == Water::Land)
                                })
                                .map(|x| cell_caves(v, m, (x, y), thr, waves))
                                .collect::<Vec<_>>()
                        })
                        .collect::<Vec<_>>()
                })
            })
            .collect();
        hs.into_iter().flat_map(|h| h.join().unwrap()).collect()
    });
    let mut out = Vec::new();
    let mut whys: BTreeMap<Why, u64> = BTreeMap::new();
    let mut sheared: BTreeMap<&'static str, u64> = BTreeMap::new();
    for (got, why) in per_row.into_iter().flatten() {
        for (k, p) in got {
            let e = tally.kinds.entry(k).or_insert((0, 0.0));
            e.0 += 1;
            e.1 += p.segs.iter().map(|g| g.len_m()).sum::<f64>();
            if v.s.under(p.cave.at.0, p.cave.at.1).shear > 0 {
                *sheared.entry(k).or_insert(0) += 1;
            }
            out.push(p);
        }
        for w in why {
            *whys.entry(w).or_insert(0) += 1;
        }
    }
    tally.notes.push(format!(
        "cliff threshold {thr:.1} deg at {SAMPLE_M} m ({} ground); waves: wind {} m/s toward ({}, {}), g {:.2}",
        if v.fine.is_some() { "fine" } else { "bilinear" },
        waves.u10,
        waves.dir.0,
        waves.dir.1,
        waves.g
    ));
    for ((k, w), n) in &whys {
        tally.notes.push(format!("{k}: not laid at {n} faces: {w}"));
    }
    for (k, n) in &sheared {
        tally.notes.push(format!("{k}: {n} of them in sheared (fault-zone) cells"));
    }
    let tubes = lava_tubes(v, m, &mut tally);
    let e = tally.kinds.entry(TUBE).or_insert((0, 0.0));
    e.0 += tubes.len() as u64;
    e.1 += tubes.iter().flat_map(|p| p.segs.iter()).map(|g| g.len_m()).sum::<f64>();
    out.extend(tubes);
    (out, tally)
}
