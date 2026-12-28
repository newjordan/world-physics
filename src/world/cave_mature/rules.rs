//! THE GENERATOR'S RULES (CAVES GEN, 12-02): the realm's cave pieces put to the mechanics of their roofs and to the solved water
//! table, rock by rock from the makeup's compositions (`Voxels::with_cave_rules(&Rules, threads)`; opt-in, the generated world is
//! unchanged without it).
//!
//! `Maturity::audit` measured what the generator draws against the physics (WORLD-MECHANICS.md section 10: 83.5 % of the dry pieces
//! stand as drawn, 5.6 % stope to a dome, 11.0 % stope to the ground). These rules draw each piece the way it can stand, so maturing
//! has little left to do:
//!
//! 1. **Squeezing** (Hoek 2000, "the onset of severe instability" where `sigma_cm / p0 < 0.2`; `Params::squeeze_ratio`): no passage.
//! 2. **The widest flat roof** the crown's rock mass carries, `L_max = 2 sigma_t / (rho g)` (the engine's beam, `collapse::roof_check`:
//!    a slab of thickness `t = min(cover, L)` over a span `L` stands while `0.5 rho g L^2 / t <= sigma_t`, so with `t = L` it needs
//!    `L <= L_max`, and with the cover under the span `cover >= L^2 / L_max`): a piece is no wider than `L_max`.
//! 3. **The flat roof stands** (the beam above, at the piece's real cover): the piece is drawn as generated (narrowed by 2).
//! 4. **Else the natural arch** (Protodyakonov, after Szechy 1970, in Garrard 1981 ch. 7; `Params::arch_min_cover_spans`): where the
//!    cover over the arch's crown is at least 2.5 spans, the roof is drawn as the arch the rock stands on, a parabola of rise
//!    `h = b / f` over the half-span `b` (`f = sigma_k (kgf/cm2) / 100`, clamped to table 7.1's 0.3-20), over the tube's ellipse.
//!    That is what a stope to the arch would have left; the rock it took is not laid as rubble here (the passage formed under water,
//!    which takes its breakdown away in solution; judgment, named: a dry stope's rubble is `cave_mature`'s).
//! 5. **Else the passage is narrowed** to the widest width at which (3) or (4) holds under its cover; if that is under
//!    `Opts::min_width_m` the roof cannot stand at any walkable width under that little rock (the audit's "stope to the ground"):
//!    no passage is drawn there (its line is a collapse trench, which the 1 km ground does not show).
//!
//! The rule the lead wrote, cover `>= max(2.5 spans, w^2 / L_max)`, is (3) and (4) taken together as both needed; the engine's own
//! beam says (3) alone stands a roof (`w <= L_max` and cover `>= w^2 / L_max`), and Protodyakonov's 2.5 spans is the condition for
//! the arch, which is only needed where the beam fails (Garrard: arching "does not occur" under 2.5 spans, a statement about the arch).
//!
//! **The water table** (`Opts::table`): each piece takes the solved table at its middle (`Makeup::table_in`, the realm's 1 km map
//! carried to the voxels' ground); under the sea, a lake or a river the table is the water's top (flooded). The void under the table
//! is water, over it air (`voxel::Seg::table`); a piece wholly under it is a phreatic tube (no canyon), a piece over it keeps the
//! vadose canyon the generator cuts in dry caves (its stream cut down to the table at most: the canyon stops at the table).
//!
//! **The soluble host** (`Opts::soluble_host`, the karst question): a karst passage is dissolved out of its rock, so the rock at the
//! passage's level must be soluble: carbonate (calcite, aragonite, dolomite) or evaporite (gypsum, anhydrite, halite, sylvite and
//! the basins' salts) at least `Opts::soluble_min` of its solids by mass (judgment: 0.5, `chem::caves::Set::calcite_share_min`'s
//! number). The geology's caves lie where the geology says limestone; the chemistry (`makeup`) has metabasite, gabbro, volcanic
//! sandstone or pillow lava there for most of their length: those pieces are not karst, and with the switch on they are not made.

use super::*;
use crate::world::chem::phase::Phase;
use crate::world::makeup::{Comp, Mineral};
use crate::world::voxel::{CaveRules, Passages, Seg, Verdict, CANYON_M};

/// A width at a limit is drawn this share inside it (numerical: the audit reads the same roof through the column's voids, whose
/// heights differ from the piece's own arithmetic in the last bits).
const MARGIN: f64 = 1.0e-6;

/// The switches of the generator's rules.
#[derive(Clone, Debug)]
pub struct Opts {
    /// The roofs' mechanics (squeeze, `L_max`, flat roof, arch, narrowing).
    pub mechanics: bool,
    /// The solved water table (wet under it, dry over it).
    pub table: bool,
    /// Karst only in a soluble host.
    pub soluble_host: bool,
    /// The soluble share of a host's solids (by mass) that makes it karst rock.
    // judgment: 0.5 (the realm's `caves::Set::calcite_share_min`).
    pub soluble_min: f64,
    /// The narrowest passage drawn, m.
    // judgment: 1 m (a person passes a metre; narrower is a crawl or a fissure the lattice does not resolve).
    pub min_width_m: f64,
    /// CAVES v4: the junctions: where another piece's tube reaches a piece's middle, the roof there spans both (judged with the same
    /// rules over the widened span). Part of the mechanics (off with them).
    pub junctions: bool,
    /// CAVES v4: keep the piece's own vadose canyon (the speleogenesis' entrenchment, `genesis`), cut down to the table at most, in
    /// place of the generator's fixed `CANYON_M`.
    pub keep_canyon: bool,
    /// CAVES v4: a piece that carries its network's water (`Seg::table`, finite: `genesis` sets it to the network's outlet's base level
    /// today) has its table there at most: the conduits drain the rock round them to their outlet (Dreybrodt 2005 p. 21, scenario A:
    /// "The increasing permeability causes the water table to drop until it reaches base level"). Off: the solved table alone.
    pub conduit_table: bool,
}

impl Default for Opts {
    fn default() -> Opts {
        Opts { mechanics: true, table: true, soluble_host: true, soluble_min: 0.5, min_width_m: 1.0, junctions: true, keep_canyon: false, conduit_table: false }
    }
}

/// The realm's rules: its compositions and mechanics (a `Maturity`'s), and the switches.
pub struct Rules {
    pub m: Arc<Maturity>,
    pub opts: Opts,
}

/// The share of a composition's solids (by mass, water and gas out) that is soluble rock: carbonates and evaporites.
pub fn soluble_share(c: &Comp) -> f64 {
    let solid: f64 = c.minerals.iter().filter(|(m, _)| !matches!(m, Mineral::Water | Mineral::Gas)).map(|x| x.1).sum();
    let sol: f64 = c
        .minerals
        .iter()
        .filter(|(m, _)| matches!(m, Mineral::Phase(Phase::Calcite | Phase::Aragonite | Phase::Dolomite | Phase::Gypsum | Phase::Anhydrite | Phase::Halite | Phase::Sylvite) | Mineral::Salt(_)))
        .map(|x| x.1)
        .sum();
    if solid > 0.0 { sol / solid } else { 0.0 }
}

/// The roof's numbers at a piece (`Rules::roof`).
#[derive(Clone, Copy, Debug)]
pub struct RoofRock {
    pub rho: f64,
    pub sigma_t: f64,
    pub sigma_cm: f64,
    pub ucs: f64,
    /// Protodyakonov's coefficient of firmness, clamped.
    pub f: f64,
    /// Rock over the tube's crown to the ground, m, and the weight of the ground at the piece's middle, Pa.
    pub cover: f64,
    pub p0: f64,
}

impl RoofRock {
    /// The widest flat roof this rock mass carries, m.
    pub fn l_max(&self, g: f64) -> f64 {
        2.0 * self.sigma_t / (self.rho * g)
    }
}

impl Rules {
    pub fn new(m: Arc<Maturity>, opts: Opts) -> Rules {
        Rules { m, opts }
    }

    /// The water table at a point of the map, m against today's sea: under open water its top; else the makeup's table under the
    /// column's ground; where the makeup has none, the geology's flag (`fallback`).
    pub fn table_at(&self, col: &Column, mx: f64, my: f64, fallback: f64) -> f64 {
        if col.water_top > col.ground {
            return f64::INFINITY;
        }
        let mk = &self.m.mk;
        match mk.column_of(mx, my).and_then(|ci| mk.table_in(ci, mx, my, Some(col.ground))) {
            Some(t) => col.ground - t.depth_m,
            None => fallback,
        }
    }

    /// The rock over a tube whose crown is at `crown`: None where it is not rock (loose ground, or nothing: the crown is in another
    /// void or over the ground).
    pub fn roof(&self, v: &Voxels, col: &Column, mx: f64, my: f64, crown: f64, zc: f64) -> Result<RoofRock, &'static str> {
        let m = &self.m;
        let zr = crown + 0.5;
        if zr >= col.ground {
            return Err("no rock over it (at the ground)");
        }
        let mat = v.mat_in(col, zr);
        if mat == REGOLITH || mat == SAND {
            return Err("roof in loose ground");
        }
        if !voxel::is_solid(mat) {
            return Err("roof is another void");
        }
        let comp = m.mk.comp_in(mat, mx, my, zr, col.ground - zr, wet_of_column(col));
        let p = m.mech.props(comp);
        if p.loose.is_some() || p.ucs <= 0.0 {
            return Err("roof in loose ground");
        }
        let rm = p.rock_mass(m.params.gsi, 0.0);
        let f = (p.ucs / (KGF_CM2_PA * 100.0)).clamp(m.params.f_min, m.params.f_max);
        // the slab over the crown ends at the ground or at the floor of the next void over it (another level of passage: the rock
        // between two levels is the lower one's roof, the engine's own reading of a stack)
        let next = col.voids.iter().filter(|x| x.0 > crown + 1.0e-3).map(|x| x.0).fold(col.ground, f64::min);
        Ok(RoofRock { rho: p.density, sigma_t: rm.sigma_t, sigma_cm: rm.sigma_cm, ucs: p.ucs, f, cover: (next - crown).max(0.0), p0: m.overburden(v, col, mx, my, zc) })
    }

    /// The flat roof of width `w` under `cover` stands (the engine's beam, as `Maturity::audit` reads it).
    fn flat(&self, r: &RoofRock, w: f64, cover: f64) -> bool {
        collapse::roof_check(r.rho, self.m.g, cover, w, 1.0e3, 2, 2, 1.0, r.sigma_t).factor() >= 1.0 + MARGIN
    }

    /// The arch of a piece of width `w` under `cover` (over the tube's crown): its rise, if the cover over the arch is 2.5 spans.
    fn arch(&self, r: &RoofRock, w: f64, cover: f64) -> Option<f64> {
        let rise = (w / 2.0) / r.f;
        (cover - rise >= self.m.params.arch_min_cover_spans * w * (1.0 + MARGIN)).then_some(rise)
    }

    /// The roof a width can have under a cover: Some(arch rise, 0 for a flat roof) where it stands.
    fn stands(&self, r: &RoofRock, w: f64, cover: f64) -> Option<f64> {
        if self.flat(r, w, cover) { Some(0.0) } else { self.arch(r, w, cover) }
    }
}

impl CaveRules for Rules {
    fn shaft_table(&self, v: &Voxels, p: &Passages) -> f64 {
        if !self.opts.table {
            return p.table_m;
        }
        let (cx, cy) = ((f64::from(p.cave.at.0) + 0.5) * CELL_M, (f64::from(p.cave.at.1) + 0.5) * CELL_M);
        let col = v.column_raw(cx, cy, false);
        let t = self.table_at(&col, cx, cy, p.table_m);
        if self.opts.conduit_table && p.table_m.is_finite() && t.is_finite() { t.min(p.table_m) } else { t }
    }

    fn piece(&self, v: &Voxels, p: &Passages, g: &Seg) -> Verdict {
        let (mx, my, zc) = ((g.a[0] + g.b[0]) / 2.0, (g.a[1] + g.b[1]) / 2.0, (g.a[2] + g.b[2]) / 2.0);
        let col = v.column_raw(mx, my, true);
        let m = &self.m;
        let mut k = *g;
        let mut why = "as generated";
        // the host: the rock at the passage's level (as if it were not dug)
        if self.opts.soluble_host {
            let rock = v.rock_at(mx, my, zc);
            let mat = voxel::rock_mat(rock);
            let comp = m.mk.comp_in(mat, mx, my, zc, col.ground - zc, wet_of_column(&col));
            if soluble_share(m.mk.comp(comp)) < self.opts.soluble_min {
                return Verdict::Drop("not karst: insoluble host");
            }
        }
        if self.opts.mechanics {
            let crown = zc + g.h / 2.0;
            if crown >= col.ground {
                return Verdict::Drop("above the ground");
            }
            let r = match self.roof(v, &col, mx, my, crown, zc) {
                Ok(r) => r,
                Err("roof is another void") => {
                    // stacked under another passage: its roof is that passage's floor; the upper piece's own rules hold it (a junction's
                    // span is judged first: the void over the crown may be a joining tube's)
                    if self.opts.junctions {
                        match self.junction(v, &col, mx, my, g, k) {
                            Ok(Some(j)) => return self.water(v, p, &col, mx, my, j, "junction: span judged"),
                            Ok(None) => {}
                            Err(e) => return Verdict::Drop(e),
                        }
                    }
                    return self.water(v, p, &col, mx, my, k, "under another passage");
                }
                Err(e) => return Verdict::Drop(e),
            };
            if r.p0 > 0.0 && r.sigma_cm / r.p0 < m.params.squeeze_ratio {
                return Verdict::Drop("squeezes");
            }
            // (a width at a limit is drawn a millionth inside it, so that the audit's own arithmetic, which reads the cover off the
            // column's voids, finds it standing too: numerical)
            let l_max = r.l_max(m.g) * (1.0 - MARGIN);
            if k.w > l_max {
                if l_max < self.opts.min_width_m {
                    return Verdict::Drop("roof rock too weak: L_max under the narrowest passage");
                }
                k.w = l_max;
                why = "narrowed to L_max";
            }
            match self.stands(&r, k.w, r.cover) {
                Some(rise) if rise <= 0.0 => {}
                Some(rise) => {
                    k.arch = rise;
                    why = if why == "as generated" { "arched" } else { "narrowed to L_max, arched" };
                }
                None => {
                    // the widest width that stands under this cover (both conditions fall with the width: bisection)
                    let (mut lo, mut hi) = (0.0, k.w);
                    for _ in 0..40 {
                        let mid = 0.5 * (lo + hi);
                        if self.stands(&r, mid, r.cover).is_some() {
                            lo = mid;
                        } else {
                            hi = mid;
                        }
                    }
                    if lo < self.opts.min_width_m {
                        return Verdict::Drop("thin cover: no roof stands (collapses to the ground)");
                    }
                    k.w = lo * (1.0 - MARGIN);
                    k.arch = self.stands(&r, k.w, r.cover).unwrap_or(0.0);
                    why = if k.arch > 0.0 { "narrowed under thin cover, arched" } else { "narrowed under thin cover" };
                }
            }
        }
        self.water(v, p, &col, mx, my, k, why)
    }
}

impl Rules {
    /// A junction at a piece's middle: the other pieces whose tube reaches it (their axis within half their width of it, their tube
    /// over its level; a bend of the same passage, sharing an end within 60 degrees, is not a junction: judgment). The roof there
    /// spans the crossing: judgment: its widest clear span is the diagonal of the two widths (exact for tubes crossing square), under
    /// the cover over the highest crown there. The same rules as a piece alone: a flat roof if the beam carries the span, else
    /// Protodyakonov's arch under 2.5 spans of cover, drawn over this piece as high as the junction's (`Seg::arch`); else the piece is
    /// narrowed until the span stands (its partners narrow by the same rule when they are judged). None: no junction, or it already
    /// stands as the piece stands.
    fn junction(&self, v: &Voxels, col: &Column, mx: f64, my: f64, g: &Seg, mut k: Seg) -> Result<Option<Seg>, &'static str> {
        let zc = (g.a[2] + g.b[2]) / 2.0;
        let dir = |s: &Seg| {
            let (dx, dy) = (s.b[0] - s.a[0], s.b[1] - s.a[1]);
            let l = (dx * dx + dy * dy).sqrt().max(1e-9);
            (dx / l, dy / l)
        };
        let gd = dir(g);
        let (mut w_o, mut crown_o) = (0.0f64, f64::NEG_INFINITY);
        for &(ci, gi) in v.pieces_near(mx, my) {
            let o = &v.caves[ci as usize].segs[gi as usize];
            if std::ptr::eq(o, g) {
                continue;
            }
            let shares = o.a == g.b || o.b == g.a || o.a == g.a || o.b == g.b;
            let od = dir(o);
            if shares && (gd.0 * od.0 + gd.1 * od.1).abs() >= 0.5 {
                continue;
            }
            // the other's axis in plan: the distance of this piece's middle from it
            let (ax, ay, bx, by) = (o.a[0], o.a[1], o.b[0], o.b[1]);
            let l2 = ((bx - ax).powi(2) + (by - ay).powi(2)).max(1e-12);
            let t = (((mx - ax) * (bx - ax) + (my - ay) * (by - ay)) / l2).clamp(0.0, 1.0);
            let (px, py) = (ax + t * (bx - ax), ay + t * (by - ay));
            if ((mx - px).powi(2) + (my - py).powi(2)).sqrt() >= o.w / 2.0 {
                continue;
            }
            let zo = o.a[2] + t * (o.b[2] - o.a[2]);
            if (zo - zc).abs() >= (o.h + g.h) / 2.0 {
                continue;
            }
            w_o = w_o.max(o.w);
            crown_o = crown_o.max(zo + o.h / 2.0 + o.arch);
        }
        if w_o <= 0.0 {
            return Ok(None);
        }
        let own_crown = zc + g.h / 2.0;
        let crown = crown_o.max(own_crown + k.arch);
        let r = match self.roof(v, col, mx, my, crown, zc) {
            Ok(r) => r,
            // the junction's crown is in a third void or at the ground: the piece's own judgment stands
            Err("roof is another void") => return Ok(None),
            Err(e) => return Err(e),
        };
        let span = |w: f64| (w * w + w_o * w_o).sqrt();
        // a flat crossing stands: the piece is as it was judged (its own crown under the junction's roof)
        if self.flat(&r, span(k.w), r.cover) {
            return Ok(None);
        }
        // judgment: a junction keeps a flat roof where a narrower piece (not under the narrowest passage) makes the crossing stand
        // flat; only where none does is it arched (the arch drawn over the piece reaches the crossing's): the lattice engine reads a
        // flat roof as dug, and an arched junction is a taller void over the whole piece
        {
            let (mut lo, mut hi) = (0.0, k.w);
            for _ in 0..40 {
                let mid = 0.5 * (lo + hi);
                if self.flat(&r, span(mid), r.cover) {
                    lo = mid;
                } else {
                    hi = mid;
                }
            }
            let kw = lo * (1.0 - MARGIN);
            if kw >= self.opts.min_width_m && self.flat(&r, span(kw), r.cover) {
                k.w = kw;
                return Ok(Some(k));
            }
        }
        let mut kw = k.w;
        let rise = match self.stands(&r, span(kw), r.cover) {
            Some(rise) => rise,
            None => {
                // narrow this piece until the crossing stands (its own width the only one it may change)
                let (mut lo, mut hi) = (0.0, kw);
                for _ in 0..40 {
                    let mid = 0.5 * (lo + hi);
                    if self.stands(&r, span(mid), r.cover).is_some() {
                        lo = mid;
                    } else {
                        hi = mid;
                    }
                }
                if lo < self.opts.min_width_m || self.stands(&r, span(lo), r.cover).is_none() {
                    return Err("junction: the crossing's span does not stand");
                }
                kw = lo * (1.0 - MARGIN);
                self.stands(&r, span(kw), r.cover).unwrap_or(0.0)
            }
        };
        let arch = (crown + rise - own_crown).max(k.arch);
        if kw == k.w && arch <= k.arch + 1e-9 {
            return Ok(None);
        }
        k.w = kw;
        k.arch = arch;
        Ok(Some(k))
    }

    /// The piece's water: the table at its middle, the canyon only over it.
    #[allow(clippy::too_many_arguments)]
    fn water(&self, _v: &Voxels, p: &Passages, col: &Column, mx: f64, my: f64, mut k: Seg, why: &'static str) -> Verdict {
        if !self.opts.table {
            return Verdict::Keep(k, why);
        }
        let t = self.table_at(col, mx, my, k.table);
        k.table = if self.opts.conduit_table && k.table.is_finite() && t.is_finite() { t.min(k.table) } else { t };
        let zc = (k.a[2] + k.b[2]) / 2.0;
        let tube_floor = zc - k.h / 2.0;
        // the vadose canyon: what the generator cuts in a dry network (trunks the full depth, tributaries half), only over the table
        let c0 = if self.opts.keep_canyon {
            k.canyon
        } else {
            let full = CANYON_M.min(((p.top_m + p.bot_m) / 2.0 - p.height / 2.0 - p.bot_m).max(0.0));
            if g_is_trib(&k, p) { 0.5 * full } else { full }
        };
        k.canyon = if k.table < tube_floor { c0.min(tube_floor - k.table) } else { 0.0 };
        Verdict::Keep(k, why)
    }
}

/// A tributary: the generator's half-width pieces (their height is the half-width's, under the trunk's).
fn g_is_trib(k: &Seg, p: &Passages) -> bool {
    k.h < 0.75 * p.height
}
