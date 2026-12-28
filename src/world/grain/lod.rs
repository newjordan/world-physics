//! Growing the detail where it is wanted and letting it go where it is not: refinement to a wanted level, the
//! focus (cells near the player fine, the far world coarse, under a memory cap), the realm-wide pyramid, and the
//! cached mixtures of the coarse cells.
//!
//! Detail is made level by level on all threads (`bfs`): each round makes the children of every cell that should split,
//! then looks at the new cells. A generated cell whose children all come out the same does not split (it is marked
//! looked-at, `PROBED`): the world is only refined where it has something to show at that grain (judgment: one level
//! down is the look; a feature thinner than half a cell that no sample of the next level catches is not found).

use std::cmp::Reverse;
use std::collections::BinaryHeap;

use super::cell::*;
use super::content::*;
use super::ground::Ground;
use super::tree::*;

/// What a round of detail does with a cell.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Plan {
    /// Not part of this: do not look inside it.
    Skip,
    /// Leave it as it is (look at its children, if any).
    Keep,
    /// Split it if the world has detail in it.
    Probe,
    /// Split it whatever the world has.
    Force,
}

/// The cells near a point finest, the far world coarse, under a cap on the tree's size. A cell at distance `d` from
/// `at` (nearest point of it) is wanted at the level `fine_l + floor(log2(d / near_m))` (so its edge is its
/// distance over `near_m / 2^fine_l`: the same angle from the focus at every range), and `fine_l` within `near_m`.
#[derive(Clone, Copy, Debug)]
pub struct Focus {
    pub at: [f64; 3],
    pub near_m: f64,
    pub fine_l: i8,
    /// The most nodes the tree may hold.
    pub max_nodes: usize,
}

impl Focus {
    /// The level a cell at distance `d` is wanted at.
    pub fn want_l(&self, d: f64) -> i8 {
        let k = (d / self.near_m).max(1.0).log2().floor() as i32;
        (i32::from(self.fine_l) + k).clamp(i32::from(LEVEL_MIN), 100) as i8
    }
}

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct FocusReport {
    /// Cells split.
    pub expanded: usize,
    /// Splits merged back into one coarse cell (all their children generated, none edited): mass is kept exactly.
    pub collapsed: usize,
    /// Of those, the ones let go to get under the cap.
    pub evicted: usize,
    /// Nodes in use after.
    pub nodes: usize,
    /// The cap stopped refinement short of what the focus wants.
    pub capped: bool,
}

impl<G: Ground> Grain<G> {
    /// Whether a cell overlaps a box of metres (inside the domain).
    fn in_box(&self, c: Cell, lo: [f64; 3], hi: [f64; 3]) -> bool {
        match self.dom.clip(c) {
            None => false,
            Some((a, b)) => (0..3).all(|k| (b[k] as f64 / UNITS_PER_M) > lo[k] && (a[k] as f64 / UNITS_PER_M) < hi[k]),
        }
    }

    /// Distance from a point to the nearest point of a cell (inside the domain).
    pub fn dist_to(&self, at: [f64; 3], c: Cell) -> f64 {
        match self.dom.clip(c) {
            None => f64::INFINITY,
            Some((a, b)) => dist2_to_box(at, a.map(|v| v as f64 / UNITS_PER_M), b.map(|v| v as f64 / UNITS_PER_M)).sqrt(),
        }
    }

    /// One pass of detail over the generated cells that meet a box: each round decides every leaf with `decide`
    /// and makes the children of those to split, all at once on the store's threads. Returns the cells split.
    pub(super) fn bfs(&mut self, lo: [f64; 3], hi: [f64; 3], decide: &(dyn Fn(Cell) -> Plan + Sync)) -> usize {
        self.touch();
        let mut frontier: Vec<(u32, Cell)> = Vec::new();
        for rc in self.root_cells(lo, hi) {
            if let Some(n) = self.ensure_root(rc) {
                frontier.push((n, rc));
            }
        }
        let mut expanded = 0;
        while !frontier.is_empty() {
            let mut todo: Vec<(u32, Cell, bool)> = Vec::new();
            let mut next: Vec<(u32, Cell)> = Vec::new();
            for (n, c) in frontier {
                let plan = decide(c);
                if plan == Plan::Skip {
                    continue;
                }
                let nd = self.nodes[n as usize];
                if nd.tag & KIND == SPLIT {
                    for o in 0..8 {
                        let cc = c.child(o);
                        if self.in_box(cc, lo, hi) {
                            next.push((nd.a + o as u32, cc));
                        }
                    }
                    continue;
                }
                if nd.tag & EDIT != 0 {
                    continue;
                }
                match plan {
                    Plan::Probe => {
                        if nd.tag & PROBED == 0 {
                            todo.push((n, c, false));
                        }
                    }
                    Plan::Force => todo.push((n, c, true)),
                    _ => {}
                }
            }
            let cells: Vec<Cell> = todo.iter().map(|t| t.1).collect();
            let kids = self.gen_children_many(&cells);
            for ((n, c, force), k) in todo.into_iter().zip(kids) {
                expanded += 1;
                if self.expand_with(n, c, k, force) {
                    let b = self.nodes[n as usize].a;
                    for o in 0..8 {
                        let cc = c.child(o);
                        if self.in_box(cc, lo, hi) {
                            next.push((b + o as u32, cc));
                        }
                    }
                }
            }
            frontier = next;
        }
        expanded
    }

    /// Make the detail over a box (metres): every generated cell with detail in it is split until it is at the
    /// finest level `want` gives for it. With `dense: Some(l)`, every cell is also split down to level `l`, the world
    /// having detail there or not (the dense layout: a grid at that level everywhere in the box). Returns the cells
    /// split.
    pub fn refine(&mut self, lo: [f64; 3], hi: [f64; 3], want: &(dyn Fn(Cell) -> i8 + Sync), dense: Option<i8>) -> usize {
        let decide = |c: Cell| {
            if dense.is_some_and(|d| c.l > d) {
                Plan::Force
            } else if c.l > want(c) {
                Plan::Probe
            } else {
                Plan::Keep
            }
        };
        self.bfs(lo, hi, &decide)
    }

    /// The pyramid: every cell of the domain with detail in it split down to level `floor_l`, so the whole world is
    /// held as coarse as it may be and as fine as `floor_l` where it has anything to show.
    pub fn pyramid(&mut self, floor_l: i8) -> usize {
        let (lo, hi) = (self.dom.lo_m(), self.dom.hi_m());
        self.refine(lo, hi, &|_| floor_l, None)
    }

    // ───────────────────────── cached mixtures ─────────────────────────

    /// Cache the mixture of every split of level `min_l` or more, so far-away coarse cells answer without walking the
    /// detail under them. Any change to the tree makes the caches stale (they are then ignored, not wrong): call it
    /// again. Returns the cells cached.
    pub fn summarise(&mut self, min_l: i8) -> usize {
        for nd in self.nodes.iter_mut() {
            nd.agg = NIL;
        }
        self.aggs.clear();
        self.agg_valid = true;
        let mut roots: Vec<((i32, i32, i32), u32)> = self.roots.iter().map(|(k, v)| (*k, *v)).collect();
        roots.sort();
        for (k, n) in roots {
            self.summ(n, Cell::new(self.cfg.top, k.0, k.1, k.2), min_l);
        }
        self.aggs.len()
    }

    fn summ(&mut self, n: u32, c: Cell, min_l: i8) {
        if !self.is_split(n) {
            return;
        }
        let b = self.nodes[n as usize].a;
        let mut acc: Vec<Part> = Vec::new();
        for o in 0..8 {
            let cc = c.child(o);
            if self.dom.vol(cc) == 0 {
                continue;
            }
            self.summ(b + o as u32, cc, min_l);
            self.accumulate(b + o as u32, cc, &mut acc);
        }
        if c.l >= min_l {
            self.aggs.push(acc);
            self.nodes[n as usize].agg = (self.aggs.len() - 1) as u32;
        }
    }

    // ───────────────────────── the focus ─────────────────────────

    /// Merge a split into one coarse leaf holding the mixture of what it held: mass is exactly kept (the cell is as
    /// honest, and coarser). The children must be generated, not edits.
    pub(super) fn collapse(&mut self, n: u32, c: Cell) {
        let mut acc: Vec<Part> = Vec::new();
        self.accumulate(n, c, &mut acc);
        self.release(n);
        if acc.len() == 1 {
            let (m, k) = unkey(acc[0].0);
            self.nodes[n as usize] = Node { tag: SOLID, mat: m, comp: k, a: NIL, agg: NIL };
        } else {
            self.set_leaf(n, &Content::Mixed(acc), 0);
        }
    }

    /// Bring the tree to the focus: split the cells that are too coarse for their distance (nearest first, in
    /// batches on all threads, until the cap), merge the ones far finer than wanted, and let the farthest detail go if
    /// the tree is over the cap. Edits are never merged or let go.
    pub fn focus(&mut self, f: &Focus) -> FocusReport {
        self.touch();
        self.ensure_all_roots();
        let mut rep = FocusReport::default();
        // merge what is far finer than it needs to be, then let the farthest go if over the cap
        for (rc, n) in self.sorted_roots() {
            self.focus_walk(f, n, rc, &mut rep);
        }
        self.trim(f, &mut rep);
        // then the leaves that are too coarse, nearest first
        let mut heap: BinaryHeap<(Reverse<u64>, u32, Cell)> = BinaryHeap::new();
        for (rc, n) in self.sorted_roots() {
            self.focus_collect(f, n, rc, &mut heap);
        }
        loop {
            if heap.is_empty() {
                break;
            }
            let room = f.max_nodes.saturating_sub(self.live()) / 8;
            if room == 0 {
                rep.capped = true;
                break;
            }
            let take = room.min(2048).min(heap.len());
            let mut batch: Vec<(u32, Cell)> = Vec::with_capacity(take);
            while batch.len() < take {
                match heap.pop() {
                    Some((_, n, c)) => batch.push((n, c)),
                    None => break,
                }
            }
            let cells: Vec<Cell> = batch.iter().map(|b| b.1).collect();
            let kids = self.gen_children_many(&cells);
            for ((n, c), k) in batch.into_iter().zip(kids) {
                rep.expanded += 1;
                if self.expand_with(n, c, k, false) {
                    let b = self.nodes[n as usize].a;
                    for o in 0..8 {
                        let cc = c.child(o);
                        if self.dom.vol(cc) == 0 {
                            continue;
                        }
                        let nd = self.nodes[b as usize + o];
                        if self.needs_split(f, nd.tag, cc) {
                            heap.push((Reverse(self.dist_to(f.at, cc).to_bits()), b + o as u32, cc));
                        }
                    }
                }
            }
        }
        rep.nodes = self.live();
        rep
    }

    fn sorted_roots(&self) -> Vec<(Cell, u32)> {
        let mut roots: Vec<(Cell, u32)> = self.roots.iter().map(|(k, &n)| (Cell::new(self.cfg.top, k.0, k.1, k.2), n)).collect();
        roots.sort();
        roots
    }

    fn needs_split(&self, f: &Focus, tag: u8, c: Cell) -> bool {
        if tag & EDIT != 0 || tag & PROBED != 0 || tag & KIND == SPLIT {
            return false;
        }
        c.l > f.want_l(self.dist_to(f.at, c))
    }

    /// The first pass: merge what is finer than its distance wants by a level (children not needed). Returns whether
    /// any edit lies under.
    fn focus_walk(&mut self, f: &Focus, n: u32, c: Cell, rep: &mut FocusReport) -> bool {
        let nd = self.nodes[n as usize];
        if nd.tag & KIND == SPLIT {
            let mut edit = false;
            let mut all_leaves = true;
            for o in 0..8 {
                let cc = c.child(o);
                if self.dom.vol(cc) == 0 {
                    continue;
                }
                edit |= self.focus_walk(f, nd.a + o as u32, cc, rep);
                all_leaves &= !self.is_split(nd.a + o as u32);
            }
            if !edit && all_leaves && i32::from(c.l) < i32::from(f.want_l(self.dist_to(f.at, c))) {
                self.collapse(n, c);
                rep.collapsed += 1;
            }
            return edit;
        }
        nd.tag & EDIT != 0
    }

    /// The leaves too coarse for their distance, queued nearest first.
    fn focus_collect(&self, f: &Focus, n: u32, c: Cell, heap: &mut BinaryHeap<(Reverse<u64>, u32, Cell)>) {
        let nd = self.nodes[n as usize];
        if nd.tag & KIND == SPLIT {
            for o in 0..8 {
                let cc = c.child(o);
                if self.dom.vol(cc) > 0 {
                    self.focus_collect(f, nd.a + o as u32, cc, heap);
                }
            }
        } else if self.needs_split(f, nd.tag, c) {
            heap.push((Reverse(self.dist_to(f.at, c).to_bits()), n, c));
        }
    }

    /// Let the farthest detail go until the tree is under the cap.
    fn trim(&mut self, f: &Focus, rep: &mut FocusReport) {
        for _ in 0..64 {
            if self.live() <= f.max_nodes {
                return;
            }
            let mut v: Vec<(u64, u32, Cell)> = Vec::new();
            for (rc, n) in self.sorted_roots() {
                self.collapsible(f.at, n, rc, &mut v);
            }
            if v.is_empty() {
                return;
            }
            v.sort_by(|a, b| b.0.cmp(&a.0).then(a.2.cmp(&b.2)));
            for (_, n, c) in v {
                if self.live() <= f.max_nodes {
                    return;
                }
                self.collapse(n, c);
                rep.evicted += 1;
            }
        }
    }

    /// Splits whose children are all generated leaves.
    fn collapsible(&self, at: [f64; 3], n: u32, c: Cell, out: &mut Vec<(u64, u32, Cell)>) {
        let nd = self.nodes[n as usize];
        if nd.tag & KIND != SPLIT {
            return;
        }
        let mut ok = true;
        for o in 0..8 {
            let cc = c.child(o);
            if self.dom.vol(cc) == 0 {
                continue;
            }
            let k = self.nodes[nd.a as usize + o];
            if k.tag & KIND == SPLIT {
                ok = false;
                self.collapsible(at, nd.a + o as u32, cc, out);
            } else if k.tag & EDIT != 0 {
                ok = false;
            }
        }
        if ok {
            out.push((self.dist_to(at, c).to_bits(), n, c));
        }
    }
}
