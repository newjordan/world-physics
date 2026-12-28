//! The tree: roots at one level covering the domain, each a node that is a leaf (one thing, or a coarse mixture) or
//! splits into eight children of half the edge. Nodes live in one arena, 12 bytes each; the eight children of a split
//! are eight consecutive nodes, so a split holds one index.
//!
//! GENERATED AND EDITED. A leaf is `Gen` (what the world makes of that cell: `Grain::gen`, the world's function at the
//! cell's own resolution) or `Edit` (what a player's edit put there). Only edits need keeping: a generated leaf can
//! always be made again. The mass of a cell is the sum of the leaves under it, exactly.
//!
//! WHAT A GENERATED CELL HOLDS. At or under the base voxel (4 m) a cell is one sample of the world at its middle (so at
//! the base level it IS `Voxels::chunk`'s voxel). Over the base voxel a cell is a stratified sample, `n^3` points with
//! `n = min(edge / 4 m, Cfg::probe)`: all alike -> one thing, else a mixture whose parts' volumes are the samples'
//! shares. Up to 16 m that is every base voxel in the cell (exact); over it an estimate. Expanding a leaf makes its
//! eight children from the world again (finer detail, a revised estimate); a cell whose children all come out the same
//! stays a leaf, marked `PROBED` (looked at one level down and found uniform).

use std::collections::HashMap;
use std::sync::atomic::{AtomicUsize, Ordering};

use super::super::makeup::{CompId, Makeup};
use super::super::voxel::{Mat, AIR};
use super::cell::*;
use super::content::*;
use super::ground::Ground;

pub(super) const SOLID: u8 = 0;
pub(super) const MIXED: u8 = 1;
pub(super) const SPLIT: u8 = 2;
pub(super) const KIND: u8 = 3;
/// The leaf is a player's edit, not the world's.
pub(super) const EDIT: u8 = 4;
/// The leaf's children were made and came out uniform: it is not split again for want of detail.
pub(super) const PROBED: u8 = 8;
pub(super) const NIL: u32 = u32::MAX;

#[derive(Clone, Copy, Debug)]
pub(super) struct Node {
    pub tag: u8,
    pub mat: u8,
    pub comp: u16,
    /// A split: its first child (the eight are consecutive). A mixed leaf: its mixture's index.
    pub a: u32,
    /// A split: its cached mixture (`Grain::summarise`), or `NIL`.
    pub agg: u32,
}

pub(super) const DUMMY: Node = Node { tag: SOLID, mat: AIR, comp: VOID, a: NIL, agg: NIL };

/// How the store is laid out.
#[derive(Clone, Debug)]
pub struct Cfg {
    /// The roots' level (from `Ground::top_level`).
    pub top: i8,
    /// Probes per axis for a coarse cell's mixture (`n = min(cells across in base voxels, probe)`). judgment: 4 (16
    /// columns a cell): the error against a fine sum is measured in the tests. judgment: 4 (16
    /// columns a cell; 64 at most pieces): the error against a fine sum is measured in the tests.
    pub probe: usize,
    /// Threads for generating many cells at once.
    pub threads: usize,
    /// The level of a saved region. judgment: 10 (1 km, the settings' cell). judgment: 10 (1 km, the settings' cell).
    pub region_l: i8,
    /// Cells of at least this level try the world's `uniform_hint` before sampling. judgment: 6 (64 m). judgment: 6 (64 m).
    pub hint_l: i8,
}

impl Cfg {
    pub fn for_ground<G: Ground>(g: &G) -> Cfg {
        Cfg {
            top: g.top_level(),
            probe: 4,
            threads: std::thread::available_parallelism().map(|n| n.get()).unwrap_or(4).min(32),
            region_l: 10,
            hint_l: 6,
        }
    }
}

/// Where a cell's answer came from.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Src {
    /// Made from the world for this question; nothing stored.
    Generated,
    /// A stored cell (or the sum of stored cells).
    Stored,
    /// Inside a player's edit.
    Edited,
    /// Outside the domain: no matter.
    Outside,
}

/// A cell and what it holds, seen from outside.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct CellView {
    pub cell: Cell,
    /// The material and composition that fill the most of it.
    pub mat: Mat,
    pub comp: CompId,
    /// Whether it is that one thing only.
    pub pure: bool,
    /// Its mass, mass units (`MASS_PER_KG` to the kg).
    pub mass: u128,
    pub src: Src,
}

/// Counts for the store's cost.
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct Stats {
    /// Nodes in use, and the arena's slots (in use or free).
    pub nodes: usize,
    pub slots: usize,
    pub leaves: usize,
    pub splits: usize,
    pub mixed: usize,
    pub edit_leaves: usize,
    /// Leaves by level, `(level, count)`.
    pub by_level: Vec<(i8, usize)>,
    /// Bytes the store holds: nodes, mixtures, caches, the roots' table.
    pub bytes: usize,
}

pub struct Grain<G: Ground> {
    pub g: G,
    pub cfg: Cfg,
    pub(super) dom: Domain,
    pub(super) rho: Vec<u64>,
    pub(super) air: CompId,
    pub(super) nodes: Vec<Node>,
    pub(super) free_blocks: Vec<u32>,
    pub(super) mixes: Vec<Vec<Part>>,
    pub(super) free_mixes: Vec<u32>,
    pub(super) aggs: Vec<Vec<Part>>,
    /// Whether the split nodes' cached mixtures (`aggs`) are current: every change makes them stale.
    pub(super) agg_valid: bool,
    pub(super) roots: HashMap<(i32, i32, i32), u32>,
    /// The running total of every revision of an estimate (a leaf split into its children from the world), mass units.
    pub(super) revision: i128,
}

/// Run `f(0..n)` on several threads, results in order.
pub(super) fn par_map<T: Send>(threads: usize, n: usize, f: &(dyn Fn(usize) -> T + Sync)) -> Vec<T> {
    let nt = threads.max(1).min(n.div_ceil(2));
    if nt <= 1 {
        return (0..n).map(f).collect();
    }
    let next = AtomicUsize::new(0);
    let mut parts: Vec<Vec<(usize, T)>> = Vec::new();
    std::thread::scope(|s| {
        let hs: Vec<_> = (0..nt)
            .map(|_| {
                s.spawn(|| {
                    let mut v = Vec::new();
                    loop {
                        let i0 = next.fetch_add(2, Ordering::Relaxed);
                        if i0 >= n {
                            break;
                        }
                        for i in i0..(i0 + 2).min(n) {
                            v.push((i, f(i)));
                        }
                    }
                    v
                })
            })
            .collect();
        for h in hs {
            parts.push(h.join().expect("a worker"));
        }
    });
    let mut out: Vec<Option<T>> = (0..n).map(|_| None).collect();
    for p in parts {
        for (i, t) in p {
            out[i] = Some(t);
        }
    }
    out.into_iter().map(|o| o.expect("every index made")).collect()
}

impl<G: Ground> Grain<G> {
    pub fn new(g: G, cfg: Cfg) -> Grain<G> {
        let rho = g.makeup().comps.iter().map(|c| (c.density * 1.0e6).round() as u64).collect();
        let air = g.makeup().fixed(AIR);
        let dom = g.domain();
        Grain { g, cfg, dom, rho, air, nodes: Vec::new(), free_blocks: Vec::new(), mixes: Vec::new(), free_mixes: Vec::new(), aggs: Vec::new(), agg_valid: false, roots: HashMap::new(), revision: 0 }
    }

    pub fn with_ground(g: G) -> Grain<G> {
        let cfg = Cfg::for_ground(&g);
        Grain::new(g, cfg)
    }

    pub fn makeup(&self) -> &Makeup {
        self.g.makeup()
    }

    pub fn domain(&self) -> Domain {
        self.dom
    }

    pub fn air(&self) -> (Mat, CompId) {
        (AIR, self.air)
    }

    /// A composition's density, mg/m3 (rounded): the integer the mass accounting uses.
    /// A composition made in play (`Makeup::register_made`, past the bake's: `rho` caches only those) is read from the makeup.
    pub fn rho(&self, comp: CompId) -> u64 {
        if comp == VOID {
            return 0;
        }
        match self.rho.get(comp as usize) {
            Some(&r) => r,
            None => self.g.makeup().get(comp).map_or(0, |c| (c.density * 1.0e6).round() as u64),
        }
    }

    /// The mass of a mixture, mass units.
    pub fn mass_of(&self, parts: &[Part]) -> u128 {
        parts.iter().map(|&(k, v)| v * u128::from(self.rho(unkey(k).1))).sum()
    }

    pub(super) fn cell_lo_m(&self, c: Cell) -> [f64; 3] {
        match self.dom.clip(c) {
            Some((lo, _)) => lo.map(|v| v as f64 / UNITS_PER_M),
            None => c.min_m(),
        }
    }

    pub(super) fn cell_hi_m(&self, c: Cell) -> [f64; 3] {
        match self.dom.clip(c) {
            Some((_, hi)) => hi.map(|v| v as f64 / UNITS_PER_M),
            None => c.max_m(),
        }
    }

    /// A cell's volume inside the domain, volume units.
    pub fn vol(&self, c: Cell) -> u128 {
        self.dom.vol(c)
    }

    /// Nodes in use.
    pub fn live(&self) -> usize {
        self.nodes.len() - 8 * self.free_blocks.len()
    }

    /// Mark every cached mixture stale (called by everything that changes the tree).
    pub(super) fn touch(&mut self) {
        self.agg_valid = false;
    }

    // ───────────────────────── the arena ─────────────────────────

    fn alloc_one(&mut self) -> u32 {
        self.nodes.push(DUMMY);
        (self.nodes.len() - 1) as u32
    }

    pub(super) fn alloc_block(&mut self) -> u32 {
        if let Some(b) = self.free_blocks.pop() {
            for o in 0..8 {
                self.nodes[b as usize + o] = DUMMY;
            }
            b
        } else {
            let b = self.nodes.len();
            self.nodes.extend([DUMMY; 8]);
            b as u32
        }
    }

    fn new_mix(&mut self, parts: Vec<Part>) -> u32 {
        if let Some(i) = self.free_mixes.pop() {
            self.mixes[i as usize] = parts;
            i
        } else {
            self.mixes.push(parts);
            (self.mixes.len() - 1) as u32
        }
    }

    /// Free what node `n` owns (its children, its mixture) and make it an empty leaf.
    pub(super) fn release(&mut self, n: u32) {
        let nd = self.nodes[n as usize];
        match nd.tag & KIND {
            MIXED => {
                self.mixes[nd.a as usize] = Vec::new();
                self.free_mixes.push(nd.a);
            }
            SPLIT => {
                for o in 0..8 {
                    self.release(nd.a + o);
                }
                self.free_blocks.push(nd.a);
            }
            _ => {}
        }
        self.nodes[n as usize] = DUMMY;
    }

    /// Write a leaf into node `n` (which must own nothing).
    pub(super) fn set_leaf(&mut self, n: u32, c: &Content, flags: u8) {
        self.nodes[n as usize] = match c {
            Content::Solid(m, k) => Node { tag: SOLID | flags, mat: *m, comp: *k, a: NIL, agg: NIL },
            Content::Mixed(p) => {
                let i = self.new_mix(p.clone());
                Node { tag: MIXED | flags, mat: 0, comp: 0, a: i, agg: NIL }
            }
        };
    }

    pub(super) fn leaf_content(&self, n: u32) -> Content {
        let nd = self.nodes[n as usize];
        match nd.tag & KIND {
            SOLID => Content::Solid(nd.mat, nd.comp),
            MIXED => Content::Mixed(self.mixes[nd.a as usize].clone()),
            _ => unreachable!("a leaf"),
        }
    }

    pub(super) fn is_split(&self, n: u32) -> bool {
        self.nodes[n as usize].tag & KIND == SPLIT
    }

    // ───────────────────────── the world, at a cell's own resolution ─────────────────────────

    /// What the world makes of a cell: one sample at its middle (at or under the base voxel), or a stratified
    /// sample (over it). Outside the domain: nothing.
    pub fn generate(&self, c: Cell) -> Content {
        match self.dom.clip(c) {
            None => Content::Solid(AIR, VOID),
            Some((lo, hi)) => self.gen_box(c.l, lo, hi),
        }
    }

    fn gen_box(&self, l: i8, lo: [i64; 3], hi: [i64; 3]) -> Content {
        let m = |v: i64| v as f64 / UNITS_PER_M;
        if l >= self.cfg.hint_l
            && let Some((mat, comp)) = self.g.uniform_hint([m(lo[0]), m(lo[1]), m(lo[2])], [m(hi[0]), m(hi[1]), m(hi[2])])
        {
            return Content::Solid(mat, comp);
        }
        let n = if l <= LEVEL_BASE { 1 } else { (1usize << (l - LEVEL_BASE).min(20) as u32).min(self.cfg.probe.max(1)) };
        let mut parts: Vec<Part> = Vec::new();
        if n == 1 {
            let mid = |k: usize| (lo[k] + hi[k]) as f64 / (2.0 * UNITS_PER_M);
            let mut out = Vec::with_capacity(1);
            self.g.sample_column(mid(0), mid(1), &[mid(2)], &mut out);
            let (mat, comp) = out[0];
            return Content::Solid(mat, comp);
        }
        // n x n probe columns, each cut at the heights the world changes along it and sampled at the middle of each piece
        let mut bx: [Vec<i64>; 2] = [Vec::new(), Vec::new()];
        for k in 0..2 {
            bx[k] = (0..=n as i64).map(|i| lo[k] + (hi[k] - lo[k]) * i / n as i64).collect();
        }
        let mut pieces: Vec<(f64, f64, Mat, CompId)> = Vec::new();
        for jy in 0..n {
            let ey = (bx[1][jy + 1] - bx[1][jy]) as u128;
            if ey == 0 {
                continue;
            }
            let yc = (bx[1][jy] + bx[1][jy + 1]) as f64 / (2.0 * UNITS_PER_M);
            for jx in 0..n {
                let ex = (bx[0][jx + 1] - bx[0][jx]) as u128;
                if ex == 0 {
                    continue;
                }
                let xc = (bx[0][jx] + bx[0][jx + 1]) as f64 / (2.0 * UNITS_PER_M);
                pieces.clear();
                self.g.column_pieces(xc, yc, m(lo[2]), m(hi[2]), n, &mut pieces);
                // the pieces' ends in finest units, snapped; the column's own ends are the cell's
                let mut at = lo[2];
                let last = pieces.len().saturating_sub(1);
                for (i, &(_, z1, mat, comp)) in pieces.iter().enumerate() {
                    let u = if i == last { hi[2] } else { ((z1 * UNITS_PER_M).round() as i64).clamp(at, hi[2]) };
                    if u > at {
                        add_part(&mut parts, key(mat, comp), ex * ey * (u - at) as u128);
                        at = u;
                    }
                }
            }
        }
        match parts.len() {
            0 => Content::Solid(AIR, VOID),
            1 => {
                let (mat, comp) = unkey(parts[0].0);
                Content::Solid(mat, comp)
            }
            _ => Content::Mixed(parts),
        }
    }

    /// The eight children of a cell, made from the world (the pairs in a column share it).
    pub fn gen_children(&self, c: Cell) -> [Content; 8] {
        let mut out: [Content; 8] = std::array::from_fn(|_| Content::Solid(AIR, VOID));
        if c.l - 1 > LEVEL_BASE {
            for (o, slot) in out.iter_mut().enumerate() {
                *slot = self.generate(c.child(o));
            }
            return out;
        }
        let mut res: Vec<(Mat, CompId)> = Vec::with_capacity(2);
        for dy in 0..2 {
            for dx in 0..2 {
                let (o0, o1) = (dx | (dy << 1), dx | (dy << 1) | 4);
                let (k0, k1) = (self.dom.clip(c.child(o0)), self.dom.clip(c.child(o1)));
                let Some((lo, hi)) = k0.or(k1) else { continue };
                let (xc, yc) = ((lo[0] + hi[0]) as f64 / (2.0 * UNITS_PER_M), (lo[1] + hi[1]) as f64 / (2.0 * UNITS_PER_M));
                let mut zs = Vec::with_capacity(2);
                let mut which = Vec::with_capacity(2);
                for (o, k) in [(o0, k0), (o1, k1)] {
                    if let Some((l2, h2)) = k {
                        zs.push((l2[2] + h2[2]) as f64 / (2.0 * UNITS_PER_M));
                        which.push(o);
                    }
                }
                res.clear();
                self.g.sample_column(xc, yc, &zs, &mut res);
                for (i, &o) in which.iter().enumerate() {
                    out[o] = Content::Solid(res[i].0, res[i].1);
                }
            }
        }
        out
    }

    /// The children of many cells at once, on the store's threads.
    pub(super) fn gen_children_many(&self, cells: &[Cell]) -> Vec<[Content; 8]> {
        par_map(self.cfg.threads, cells.len(), &|i| self.gen_children(cells[i]))
    }

    // ───────────────────────── roots and finding a cell ─────────────────────────

    /// The root for a cell of the top level, made from the world when first asked for; `None` outside the domain.
    pub(super) fn ensure_root(&mut self, rc: Cell) -> Option<u32> {
        if let Some(&n) = self.roots.get(&(rc.x, rc.y, rc.z)) {
            return Some(n);
        }
        if self.dom.vol(rc) == 0 {
            return None;
        }
        let c = self.generate(rc);
        let n = self.alloc_one();
        self.set_leaf(n, &c, 0);
        self.roots.insert((rc.x, rc.y, rc.z), n);
        Some(n)
    }

    /// The root cells (top level) that overlap a box of metres inside the domain.
    pub(super) fn root_cells(&self, lo: [f64; 3], hi: [f64; 3]) -> Vec<Cell> {
        let (dlo, dhi) = (self.dom.lo_m(), self.dom.hi_m());
        let e = edge_m(self.cfg.top);
        let mut r = [(0i32, 0i32); 3];
        for k in 0..3 {
            let (a, b) = (lo[k].max(dlo[k]), hi[k].min(dhi[k]));
            if a >= b {
                return Vec::new();
            }
            r[k] = ((a / e).floor() as i32, ((b / e).ceil() as i32) - 1);
        }
        let mut out = Vec::new();
        for z in r[2].0..=r[2].1 {
            for y in r[1].0..=r[1].1 {
                for x in r[0].0..=r[0].1 {
                    let c = Cell::new(self.cfg.top, x, y, z);
                    if self.dom.vol(c) > 0 {
                        out.push(c);
                    }
                }
            }
        }
        out
    }

    /// Make every root.
    pub fn ensure_all_roots(&mut self) {
        for rc in self.root_cells(self.dom.lo_m(), self.dom.hi_m()) {
            self.ensure_root(rc);
        }
    }

    /// The deepest stored node that holds a cell: the cell's own node, or the leaf that covers it.
    pub(super) fn locate(&self, cell: Cell) -> Option<(u32, Cell)> {
        if cell.l > self.cfg.top {
            return None;
        }
        let rc = cell.ancestor(self.cfg.top);
        let mut n = *self.roots.get(&(rc.x, rc.y, rc.z))?;
        let mut c = rc;
        while c.l > cell.l && self.nodes[n as usize].tag & KIND == SPLIT {
            let child = cell.ancestor(c.l - 1);
            n = self.nodes[n as usize].a + child.octant() as u32;
            c = child;
        }
        Some((n, c))
    }

    // ───────────────────────── mixtures ─────────────────────────

    /// Add the mixture of node `n` (a cell `c`) into `acc`.
    pub(super) fn accumulate(&self, n: u32, c: Cell, acc: &mut Vec<Part>) {
        let nd = self.nodes[n as usize];
        match nd.tag & KIND {
            SOLID => add_part(acc, key(nd.mat, nd.comp), self.dom.vol(c)),
            MIXED => add_parts(acc, &self.mixes[nd.a as usize]),
            _ => {
                if self.agg_valid && nd.agg != NIL {
                    add_parts(acc, &self.aggs[nd.agg as usize]);
                    return;
                }
                for o in 0..8 {
                    let cc = c.child(o);
                    if self.dom.vol(cc) > 0 {
                        self.accumulate(nd.a + o as u32, cc, acc);
                    }
                }
            }
        }
    }

    /// A node's mixture.
    pub(super) fn parts_of(&self, n: u32, c: Cell) -> Vec<Part> {
        let mut acc = Vec::new();
        self.accumulate(n, c, &mut acc);
        acc
    }

    /// The mixture of any cell, and where it came from: the stored node's sum, a player's edit it lies inside, or
    /// the world made for it now.
    pub(super) fn cell_parts(&self, cell: Cell) -> (Vec<Part>, Src) {
        let v = self.dom.vol(cell);
        if v == 0 {
            return (Vec::new(), Src::Outside);
        }
        if let Some((n, nc)) = self.locate(cell) {
            let nd = self.nodes[n as usize];
            if nc.l == cell.l {
                let src = if nd.tag & EDIT != 0 { Src::Edited } else { Src::Stored };
                return (self.parts_of(n, nc), src);
            }
            if nd.tag & EDIT != 0 {
                return (vec![(key(nd.mat, nd.comp), v)], Src::Edited);
            }
        }
        match self.generate(cell) {
            Content::Solid(m, k) => (vec![(key(m, k), v)], Src::Generated),
            Content::Mixed(p) => (p, Src::Generated),
        }
    }

    pub(super) fn mix_of_parts(&self, parts: &[Part]) -> Mix {
        let mut mix = Mix { vol: 0, mass: 0, parts: Vec::with_capacity(parts.len()) };
        for &(k, v) in parts {
            let (mat, comp) = unkey(k);
            let mass = v * u128::from(self.rho(comp));
            mix.vol += v;
            mix.mass += mass;
            mix.parts.push(MixPart { mat, comp, vol: v, mass });
        }
        mix
    }

    /// What a cell holds, as a mixture: its parts, volume and mass. Exact where the tree is stored to the cell's
    /// children; an estimate (`gen`) where it is not.
    pub fn mix(&self, cell: Cell) -> Mix {
        let (p, _) = self.cell_parts(cell);
        self.mix_of_parts(&p)
    }

    /// The cell holding a point at a level, seen from outside.
    pub fn sample(&self, p: [f64; 3], l: i8) -> CellView {
        self.view(Cell::of_point(p, l))
    }

    pub fn view(&self, cell: Cell) -> CellView {
        let (parts, src) = self.cell_parts(cell);
        let mix = self.mix_of_parts(&parts);
        let (mat, comp) = mix.dominant().unwrap_or((AIR, VOID));
        CellView { cell, mat, comp, pure: mix.is_pure(), mass: mix.mass, src }
    }

    /// The mass of a cell, kg.
    pub fn kg(&self, cell: Cell) -> f64 {
        self.mix(cell).kg()
    }

    // ───────────────────────── growing and shrinking the tree ─────────────────────────

    /// Replace leaf `n` (a cell `c`) with its eight children from the world, given. Unless `force`, a cell whose
    /// children all come out the same stays a leaf (marked `PROBED`, taking the children's one content). Returns
    /// whether it split.
    pub(super) fn expand_with(&mut self, n: u32, c: Cell, kids: [Content; 8], force: bool) -> bool {
        // the revision: what the children hold over what the leaf held
        let old = self.mass_of(&self.parts_of(n, c));
        let mut new = 0u128;
        for (o, k) in kids.iter().enumerate() {
            let v = self.dom.vol(c.child(o));
            new += match k {
                Content::Solid(_, cp) => v * u128::from(self.rho(*cp)),
                Content::Mixed(p) => self.mass_of(p),
            };
        }
        self.revision += new as i128 - old as i128;
        if !force {
            let mut same: Option<(Mat, CompId)> = None;
            let mut uniform = true;
            for (o, k) in kids.iter().enumerate() {
                if self.dom.vol(c.child(o)) == 0 {
                    continue;
                }
                match k {
                    Content::Solid(m, cp) => match same {
                        None => same = Some((*m, *cp)),
                        Some(s) if s == (*m, *cp) => {}
                        _ => {
                            uniform = false;
                            break;
                        }
                    },
                    Content::Mixed(_) => {
                        uniform = false;
                        break;
                    }
                }
            }
            if uniform && same.is_some() && self.g.hidden_detail(self.cell_lo_m(c), self.cell_hi_m(c)) {
                uniform = false;
            }
            if uniform && let Some((m, cp)) = same {
                let nd = self.nodes[n as usize];
                if nd.tag & KIND == MIXED {
                    // the leaf's own mixture was made down exact columns: the finer look agrees it is nothing finer than that
                    self.nodes[n as usize].tag |= PROBED;
                } else {
                    self.release(n);
                    self.nodes[n as usize] = Node { tag: SOLID | PROBED, mat: m, comp: cp, a: NIL, agg: NIL };
                }
                return false;
            }
        }
        self.release(n);
        let b = self.alloc_block();
        for (o, k) in kids.iter().enumerate() {
            self.set_leaf(b + o as u32, k, 0);
        }
        self.nodes[n as usize] = Node { tag: SPLIT, mat: 0, comp: 0, a: b, agg: NIL };
        true
    }

    pub(super) fn expand(&mut self, n: u32, c: Cell, force: bool) -> bool {
        let kids = self.gen_children(c);
        self.expand_with(n, c, kids, force)
    }

    /// Make a leaf a split for an edit: a generated leaf from the world, a player's leaf by passing its content down.
    pub(super) fn split_for_edit(&mut self, n: u32, c: Cell) {
        let nd = self.nodes[n as usize];
        match nd.tag & KIND {
            SPLIT => {}
            _ if nd.tag & EDIT != 0 => {
                let b = self.alloc_block();
                for o in 0..8 {
                    let cc = c.child(o);
                    // a child that is what the world makes there anyway is not an edit
                    let edit = self.dom.vol(cc) > 0 && self.generate(cc) != Content::Solid(nd.mat, nd.comp);
                    self.nodes[b as usize + o] = Node { tag: SOLID | if edit { EDIT } else { 0 }, mat: nd.mat, comp: nd.comp, a: NIL, agg: NIL };
                }
                self.nodes[n as usize] = Node { tag: SPLIT, mat: 0, comp: 0, a: b, agg: NIL };
            }
            _ => {
                self.expand(n, c, true);
            }
        }
    }

    /// If a split's children are all leaves of one content, make it that leaf. Edits that end up the world's own
    /// content stop being edits.
    pub(super) fn try_merge(&mut self, n: u32, c: Cell) -> bool {
        let nd = self.nodes[n as usize];
        if nd.tag & KIND != SPLIT {
            return false;
        }
        let b = nd.a;
        let mut same: Option<(Mat, CompId)> = None;
        let mut any_edit = false;
        for o in 0..8 {
            if self.dom.vol(c.child(o)) == 0 {
                continue;
            }
            let k = self.nodes[b as usize + o];
            if k.tag & KIND != SOLID {
                return false;
            }
            match same {
                None => same = Some((k.mat, k.comp)),
                Some(s) if s == (k.mat, k.comp) => {}
                _ => return false,
            }
            any_edit |= k.tag & EDIT != 0;
        }
        let Some((m, cp)) = same else { return false };
        self.release(n);
        // (not marked looked-at: whether the world has detail in it is asked again, with its hidden detail, when wanted)
        let mut tag = SOLID;
        if any_edit {
            tag |= EDIT;
        }
        self.nodes[n as usize] = Node { tag, mat: m, comp: cp, a: NIL, agg: NIL };
        if any_edit && self.generate(c) == Content::Solid(m, cp) {
            self.nodes[n as usize].tag &= !EDIT;
        }
        true
    }

    /// Merge every split whose children are one thing, bottom-up, everywhere: the canonical shape of the tree.
    pub fn compact(&mut self) {
        self.touch();
        let mut roots: Vec<((i32, i32, i32), u32)> = self.roots.iter().map(|(k, v)| (*k, *v)).collect();
        roots.sort();
        for (k, n) in roots {
            self.compact_node(n, Cell::new(self.cfg.top, k.0, k.1, k.2));
        }
    }

    fn compact_node(&mut self, n: u32, c: Cell) {
        if !self.is_split(n) {
            return;
        }
        let b = self.nodes[n as usize].a;
        for o in 0..8 {
            let cc = c.child(o);
            if self.dom.vol(cc) > 0 {
                self.compact_node(b + o as u32, cc);
            }
        }
        self.try_merge(n, c);
    }

    /// Copy the live tree into a fresh arena, giving back what compaction, merging and letting go freed (the arena only
    /// grows otherwise), and drop the cached mixtures. The tree is the same, node for node.
    pub fn repack(&mut self) {
        let old = std::mem::take(&mut self.nodes);
        let old_mixes = std::mem::take(&mut self.mixes);
        self.free_blocks.clear();
        self.free_mixes.clear();
        self.aggs.clear();
        self.agg_valid = false;
        let mut roots: Vec<((i32, i32, i32), u32)> = self.roots.iter().map(|(k, v)| (*k, *v)).collect();
        roots.sort();
        let mut fresh: HashMap<(i32, i32, i32), u32> = HashMap::new();
        for (k, n) in roots {
            let to = self.alloc_one();
            self.copy_node(&old, &old_mixes, n, to);
            fresh.insert(k, to);
        }
        self.roots = fresh;
        self.nodes.shrink_to_fit();
        self.mixes.shrink_to_fit();
    }

    fn copy_node(&mut self, old: &[Node], old_mixes: &[Vec<Part>], from: u32, to: u32) {
        let nd = old[from as usize];
        match nd.tag & KIND {
            SPLIT => {
                let b = self.alloc_block();
                for o in 0..8 {
                    self.copy_node(old, old_mixes, nd.a + o, b + o);
                }
                self.nodes[to as usize] = Node { a: b, agg: NIL, ..nd };
            }
            MIXED => {
                let i = self.new_mix(old_mixes[nd.a as usize].clone());
                self.nodes[to as usize] = Node { a: i, agg: NIL, ..nd };
            }
            _ => self.nodes[to as usize] = Node { agg: NIL, ..nd },
        }
    }

    // ───────────────────────── counts ─────────────────────────

    pub fn stats(&self) -> Stats {
        let mut st = Stats { nodes: self.live(), slots: self.nodes.len(), ..Stats::default() };
        let mut by: std::collections::BTreeMap<i8, usize> = std::collections::BTreeMap::new();
        let mut roots: Vec<_> = self.roots.iter().collect();
        roots.sort();
        for (k, &n) in roots {
            self.count(n, Cell::new(self.cfg.top, k.0, k.1, k.2), &mut st, &mut by);
        }
        st.by_level = by.into_iter().collect();
        st.bytes = self.nodes.capacity() * std::mem::size_of::<Node>()
            + self.mixes.iter().map(|m| m.capacity() * std::mem::size_of::<Part>() + 24).sum::<usize>()
            + self.aggs.iter().map(|m| m.capacity() * std::mem::size_of::<Part>() + 24).sum::<usize>()
            + self.roots.len() * 24
            + self.free_blocks.capacity() * 4;
        st
    }

    fn count(&self, n: u32, c: Cell, st: &mut Stats, by: &mut std::collections::BTreeMap<i8, usize>) {
        let nd = self.nodes[n as usize];
        match nd.tag & KIND {
            SPLIT => {
                st.splits += 1;
                for o in 0..8 {
                    let cc = c.child(o);
                    if self.dom.vol(cc) > 0 {
                        self.count(nd.a + o as u32, cc, st, by);
                    }
                }
            }
            kind => {
                st.leaves += 1;
                *by.entry(c.l).or_default() += 1;
                if kind == MIXED {
                    st.mixed += 1;
                }
                if nd.tag & EDIT != 0 {
                    st.edit_leaves += 1;
                }
            }
        }
    }

    /// Every leaf under a box (metres) of the stored tree, with whether it is a player's edit. Roots not yet made
    /// are made from the world for the walk, not kept.
    pub fn for_each_leaf(&self, lo: [f64; 3], hi: [f64; 3], f: &mut dyn FnMut(Cell, &Content, bool)) {
        for rc in self.root_cells(lo, hi) {
            match self.roots.get(&(rc.x, rc.y, rc.z)) {
                Some(&n) => self.walk_leaves(n, rc, lo, hi, f),
                None => f(rc, &self.generate(rc), false),
            }
        }
    }

    fn walk_leaves(&self, n: u32, c: Cell, lo: [f64; 3], hi: [f64; 3], f: &mut dyn FnMut(Cell, &Content, bool)) {
        let Some((clo, chi)) = self.dom.clip(c) else { return };
        let (cl, ch) = (clo.map(|v| v as f64 / UNITS_PER_M), chi.map(|v| v as f64 / UNITS_PER_M));
        if (0..3).any(|k| ch[k] <= lo[k] || cl[k] >= hi[k]) {
            return;
        }
        let nd = self.nodes[n as usize];
        if nd.tag & KIND == SPLIT {
            for o in 0..8 {
                self.walk_leaves(nd.a + o as u32, c.child(o), lo, hi, f);
            }
        } else {
            f(c, &self.leaf_content(n), nd.tag & EDIT != 0);
        }
    }

    /// Every player's edit (a leaf), in a fixed order: by root, then depth-first.
    pub fn edit_leaves(&self) -> Vec<(Cell, Mat, CompId)> {
        let mut out = Vec::new();
        let mut roots: Vec<_> = self.roots.iter().collect();
        roots.sort();
        for (k, &n) in roots {
            self.collect_edits(n, Cell::new(self.cfg.top, k.0, k.1, k.2), &mut out);
        }
        out
    }

    fn collect_edits(&self, n: u32, c: Cell, out: &mut Vec<(Cell, Mat, CompId)>) {
        let nd = self.nodes[n as usize];
        match nd.tag & KIND {
            SPLIT => {
                for o in 0..8 {
                    let cc = c.child(o);
                    if self.dom.vol(cc) > 0 {
                        self.collect_edits(nd.a + o as u32, cc, out);
                    }
                }
            }
            _ => {
                if nd.tag & EDIT != 0 {
                    out.push((c, nd.mat, nd.comp));
                }
            }
        }
    }
}
