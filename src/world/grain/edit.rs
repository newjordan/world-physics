//! Mining and building: cut a box or a sphere out of the world at a chosen resolution, or put a material back, with
//! every kilogram accounted for.
//!
//! HOW AN EDIT RUNS. (1) The detail the cut touches is made from the world (`bfs`, on all threads): every generated
//! cell that meets the shape is split down to the edit's resolution where the world has detail there, and along the
//! shape's own boundary whatever the detail, so the cut falls on cells of the edit's size. A uniform interior stays one
//! coarse cell. (2) Cells whose middle lies in the shape (a cell wholly inside is taken whole, at its own size) are
//! replaced: their content is the yield, exactly, and what goes in their place is a player's edit. (3) Siblings that
//! came out alike merge, and an edit that is what the world would make anyway stops being an edit.
//!
//! MASS. Everything is integer (see `cell`): `removed` is exactly the sum of the replaced leaves; `placed_mass` is
//! exactly the new content's density times the volume. Making the detail in step (1) revises the estimate of coarse
//! cells (`revised`, mass units: a cell's children are the world at a finer grain than the cell was). So, over any
//! region that holds the edit,
//!
//! `mass after = mass before + revised - removed.mass + placed_mass`, exactly.

use super::super::makeup::{CompId, Haul};
use super::super::matter::N_EL;
use super::super::voxel::{Mat, AIR, FRESH, SEA};
use super::cell::*;
use super::content::*;
use super::ground::Ground;
use super::lod::Plan;
use super::tree::*;

/// What an edit does to the cells it takes.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Op {
    /// Take the matter out and leave air.
    Remove,
    /// Replace whatever is there with a material and composition.
    Replace(Mat, CompId),
    /// Put a material where there is only air or water (leaves solid ground alone).
    Fill(Mat, CompId),
}

/// A leaf an edit replaced, as it was: enough to put it back.
#[derive(Clone, Debug, PartialEq)]
pub struct ScoopCell {
    pub cell: Cell,
    pub content: Content,
    /// It was a player's edit (else the world's).
    pub edited: bool,
}

/// What an edit took out, cell by cell.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Scoop {
    pub cells: Vec<ScoopCell>,
}

/// The books of one edit.
#[derive(Clone, Debug)]
pub struct Edited {
    /// Everything that was in the cells taken: its volume, mass and parts.
    pub removed: Mix,
    /// Its kilograms of each mineral and of each element (all of it, air and water included: see `Grain::haul_of`).
    pub haul: Haul,
    /// Leaf cells replaced.
    pub cells: usize,
    /// What went in: its volume and mass (for a mine, the air that fills the hole).
    pub placed_vol: u128,
    pub placed_mass: u128,
    /// The revision of coarse cells' estimates made in getting to the resolution (mass units; may be negative).
    pub revised: i128,
    /// The replaced leaves, to put back (`Grain::restore`).
    pub scoop: Scoop,
}

impl Edited {
    /// The world's mass change from the edit itself, kg (what went in less what came out).
    pub fn net_kg(&self) -> f64 {
        (self.placed_mass as f64 - self.removed.mass as f64) / MASS_PER_KG
    }
}

struct Ctx {
    shape: Shape,
    res: i8,
    op: Op,
    acc: Vec<Part>,
    scoop: Vec<ScoopCell>,
    cells: usize,
    placed_vol: u128,
}

fn fillable(m: Mat) -> bool {
    m == AIR || m == SEA || m == FRESH
}

impl<G: Ground> Grain<G> {
    /// Take a shape out of the world at resolution `res` (a level: cells of `2^res` m). What comes out is in the result.
    pub fn mine(&mut self, shape: Shape, res: i8) -> Edited {
        self.edit(shape, res, Op::Remove)
    }

    /// Put a material and composition into a shape at resolution `res`: over everything there, or (`fill_only`) only
    /// where there is air or water.
    pub fn place(&mut self, shape: Shape, res: i8, mat: Mat, comp: CompId, fill_only: bool) -> Edited {
        self.edit(shape, res, if fill_only { Op::Fill(mat, comp) } else { Op::Replace(mat, comp) })
    }

    pub fn edit(&mut self, shape: Shape, res: i8, op: Op) -> Edited {
        let res = res.max(LEVEL_MIN);
        self.touch();
        let (blo, bhi) = shape.bounds();
        let rev0 = self.revision;
        // (1) the detail the cut touches, made on all threads
        let dom = self.dom;
        let decide = |c: Cell| -> Plan {
            let Some((lo, hi)) = dom.clip(c) else { return Plan::Skip };
            let (lo, hi) = (lo.map(|v| v as f64 / UNITS_PER_M), hi.map(|v| v as f64 / UNITS_PER_M));
            match shape.classify(lo, hi) {
                Cls::Outside => Plan::Skip,
                _ if c.l <= res => Plan::Keep,
                Cls::Cut => Plan::Force,
                Cls::Inside => Plan::Probe,
            }
        };
        self.bfs(blo, bhi, &decide);
        // (2) the cells taken
        let mut cx = Ctx { shape, res, op, acc: Vec::new(), scoop: Vec::new(), cells: 0, placed_vol: 0 };
        for rc in self.root_cells(blo, bhi) {
            if let Some(n) = self.ensure_root(rc) {
                self.apply(&mut cx, n, rc);
            }
        }
        let removed = self.mix_of_parts(&cx.acc);
        let new_rho = match op {
            Op::Remove => self.rho(self.air),
            Op::Replace(_, k) | Op::Fill(_, k) => self.rho(k),
        };
        let haul = self.haul_of(&removed);
        Edited {
            removed,
            haul,
            cells: cx.cells,
            placed_vol: cx.placed_vol,
            placed_mass: cx.placed_vol * u128::from(new_rho),
            revised: self.revision - rev0,
            scoop: Scoop { cells: cx.scoop },
        }
    }

    fn apply(&mut self, cx: &mut Ctx, n: u32, c: Cell) {
        let Some((lo, hi)) = self.dom.clip(c) else { return };
        let (lo, hi) = (lo.map(|v| v as f64 / UNITS_PER_M), hi.map(|v| v as f64 / UNITS_PER_M));
        let cls = cx.shape.classify(lo, hi);
        if cls == Cls::Outside {
            return;
        }
        let mid = [(lo[0] + hi[0]) / 2.0, (lo[1] + hi[1]) / 2.0, (lo[2] + hi[2]) / 2.0];
        let whole = cls == Cls::Inside || (c.l <= cx.res && cx.shape.contains(mid));
        if whole {
            match cx.op {
                Op::Fill(m, k) => self.fill_walk(cx, n, c, (m, k)),
                Op::Replace(m, k) => self.take(cx, n, c, (m, k)),
                Op::Remove => {
                    let a = (AIR, self.air);
                    self.take(cx, n, c, a)
                }
            }
            return;
        }
        if c.l <= cx.res {
            return;
        }
        self.split_for_edit(n, c);
        let b = self.nodes[n as usize].a;
        for o in 0..8 {
            self.apply(cx, b + o as u32, c.child(o));
        }
        self.try_merge(n, c);
    }

    /// Replace everything under node `n` with `new`, as an edit; its content goes to the books and the scoop.
    fn take(&mut self, cx: &mut Ctx, n: u32, c: Cell, new: (Mat, CompId)) {
        let parts = self.parts_of(n, c);
        let mut any_edit = false;
        self.scoop_leaves(n, c, &mut cx.scoop, &mut cx.cells, &mut any_edit);
        add_parts(&mut cx.acc, &parts);
        cx.placed_vol += self.dom.vol(c);
        self.release(n);
        let unchanged = !any_edit && parts.len() == 1 && parts[0].0 == key(new.0, new.1);
        if unchanged {
            // the world already had it here, whole: leave it the world's
            self.nodes[n as usize] = Node { tag: SOLID, mat: new.0, comp: new.1, a: NIL, agg: NIL };
            return;
        }
        self.nodes[n as usize] = Node { tag: SOLID | EDIT, mat: new.0, comp: new.1, a: NIL, agg: NIL };
        if self.generate(c) == Content::Solid(new.0, new.1) {
            self.nodes[n as usize].tag &= !EDIT;
        }
    }

    /// `Op::Fill`: replace the parts of the node that are only air or water, leaving the rest.
    fn fill_walk(&mut self, cx: &mut Ctx, n: u32, c: Cell, new: (Mat, CompId)) {
        if self.dom.vol(c) == 0 {
            return;
        }
        let parts = self.parts_of(n, c);
        if parts.iter().all(|&(k, _)| fillable(unkey(k).0)) {
            self.take(cx, n, c, new);
            return;
        }
        if self.is_split(n) {
            let b = self.nodes[n as usize].a;
            for o in 0..8 {
                self.fill_walk(cx, b + o as u32, c.child(o), new);
            }
            self.try_merge(n, c);
        }
    }

    /// The leaves under a node, as they are, for the scoop.
    fn scoop_leaves(&self, n: u32, c: Cell, out: &mut Vec<ScoopCell>, cells: &mut usize, any_edit: &mut bool) {
        let nd = self.nodes[n as usize];
        if nd.tag & KIND == SPLIT {
            for o in 0..8 {
                let cc = c.child(o);
                if self.dom.vol(cc) > 0 {
                    self.scoop_leaves(nd.a + o as u32, cc, out, cells, any_edit);
                }
            }
        } else {
            let edited = nd.tag & EDIT != 0;
            *any_edit |= edited;
            *cells += 1;
            out.push(ScoopCell { cell: c, content: self.leaf_content(n), edited });
        }
    }

    /// Put a scoop back, leaf by leaf, as it was.
    pub fn restore(&mut self, scoop: &Scoop) -> usize {
        let items: Vec<(Cell, Content, bool)> = scoop.cells.iter().map(|s| (s.cell, s.content.clone(), s.edited && matches!(s.content, Content::Solid(..)))).collect();
        self.set_cells(&items)
    }

    /// Make one cell hold `content`, as a player's edit (`edit`) or as the world's (not). Splits what is above it as
    /// needed and merges what comes out alike.
    pub fn set_cell(&mut self, cell: Cell, content: Content, edit: bool) -> bool {
        self.set_cells(&[(cell, content, edit)]) == 1
    }

    /// Make many cells hold what they are given (`edit`: a player's, else the world's), then merge what comes out
    /// alike, bottom-up, once: the order they are given in does not matter. Returns the cells set.
    pub fn set_cells(&mut self, items: &[(Cell, Content, bool)]) -> usize {
        self.touch();
        let mut touched: std::collections::BTreeSet<Cell> = std::collections::BTreeSet::new();
        let mut done = 0;
        for (cell, content, edit) in items {
            if self.dom.vol(*cell) == 0 || cell.l > self.cfg.top {
                continue;
            }
            let rc = cell.ancestor(self.cfg.top);
            let Some(mut n) = self.ensure_root(rc) else { continue };
            let mut c = rc;
            while c.l > cell.l {
                self.split_for_edit(n, c);
                touched.insert(c);
                let child = cell.ancestor(c.l - 1);
                n = self.nodes[n as usize].a + child.octant() as u32;
                c = child;
            }
            self.release(n);
            self.set_leaf(n, content, if *edit { EDIT } else { 0 });
            if *edit && self.generate(*cell) == *content {
                self.nodes[n as usize].tag &= !EDIT;
            }
            done += 1;
        }
        // the finest parents first
        let mut by_level: Vec<Cell> = touched.into_iter().collect();
        by_level.sort_by_key(|c| (c.l, *c));
        for c in by_level {
            if let Some((n, nc)) = self.locate(c)
                && nc == c
            {
                self.try_merge(n, c);
            }
        }
        done
    }

    /// The kilograms of each mineral and element in a mixture (all of it).
    pub fn haul_of(&self, mix: &Mix) -> Haul {
        self.haul_where(mix, |_| true)
    }

    /// The same for the parts whose material passes `keep` (say, everything but air and water).
    pub fn haul_where(&self, mix: &Mix, keep: impl Fn(Mat) -> bool) -> Haul {
        let mut h = Haul { minerals: Vec::new(), elements: [0.0; N_EL] };
        for p in &mix.parts {
            if p.comp == VOID || p.mass == 0 || !keep(p.mat) {
                continue;
            }
            let t = self.makeup().comp(p.comp).take(p.mass as f64 / MASS_PER_KG);
            for (m, v) in t.minerals {
                match h.minerals.iter_mut().find(|x| x.0 == m) {
                    Some(x) => x.1 += v,
                    None => h.minerals.push((m, v)),
                }
            }
            for i in 0..N_EL {
                h.elements[i] += t.elements[i];
            }
        }
        h.minerals.sort_by(|a, b| b.1.total_cmp(&a.1));
        h
    }
}
