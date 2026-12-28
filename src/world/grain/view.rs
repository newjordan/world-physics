//! The store read out for meshing and physics: a dense block of cells at one level.
//!
//! What fills a cell at the asked level, wherever the tree is finer, coarser or absent: finer (the tree holds detail
//! under it): the material and composition that fill most of it; coarser and a player's edit: the edit's; coarser and
//! the world's, or not stored at all: the world made for that cell now, so a block at 1/4 m shows the world's own 1/4 m
//! detail wherever nobody has refined, and a block at the base level is `Voxels::chunk` itself (tested).

use super::super::makeup::CompId;
use super::super::voxel::{Mat, AIR};
use super::cell::*;
use super::content::*;
use super::ground::Ground;
use super::tree::*;

/// A block of cells of one level: `n` of them from index `lo`, x fastest then y then z (like `Voxels::chunk`).
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Grid {
    pub level: i8,
    pub lo: [i32; 3],
    pub n: [usize; 3],
    pub mat: Vec<Mat>,
    pub comp: Vec<CompId>,
}

impl Grid {
    /// Position in the arrays of the cell at local `(x, y, z)`.
    pub fn index(&self, x: usize, y: usize, z: usize) -> usize {
        (z * self.n[1] + y) * self.n[0] + x
    }

    /// The cell at local `(x, y, z)`.
    pub fn cell(&self, x: usize, y: usize, z: usize) -> Cell {
        Cell::new(self.level, self.lo[0] + x as i32, self.lo[1] + y as i32, self.lo[2] + z as i32)
    }

    /// The material and composition of the cell with global index `(x, y, z)`, if the block holds it.
    pub fn at(&self, x: i32, y: i32, z: i32) -> Option<(Mat, CompId)> {
        let (lx, ly, lz) = (x - self.lo[0], y - self.lo[1], z - self.lo[2]);
        if lx < 0 || ly < 0 || lz < 0 || lx as usize >= self.n[0] || ly as usize >= self.n[1] || lz as usize >= self.n[2] {
            return None;
        }
        let i = self.index(lx as usize, ly as usize, lz as usize);
        Some((self.mat[i], self.comp[i]))
    }

    pub fn len(&self) -> usize {
        self.mat.len()
    }

    pub fn is_empty(&self) -> bool {
        self.mat.is_empty()
    }
}

fn dominant_of(parts: &[Part]) -> (Mat, CompId) {
    parts.iter().max_by(|a, b| a.1.cmp(&b.1).then(b.0.cmp(&a.0))).map(|p| unkey(p.0)).unwrap_or((AIR, VOID))
}

impl<G: Ground> Grain<G> {
    /// A block of `n` cells of level `level` from cell index `lo`.
    pub fn grid(&self, level: i8, lo: [i32; 3], n: [usize; 3]) -> Grid {
        assert!(level <= self.cfg.top, "a block's level is under the roots'");
        let total = n[0] * n[1] * n[2];
        let mut g = Grid { level, lo, n, mat: vec![AIR; total], comp: vec![VOID; total] };
        let e = edge_m(level);
        let blo = [f64::from(lo[0]) * e, f64::from(lo[1]) * e, f64::from(lo[2]) * e];
        let bhi = [(f64::from(lo[0]) + n[0] as f64) * e, (f64::from(lo[1]) + n[1] as f64) * e, (f64::from(lo[2]) + n[2] as f64) * e];
        for rc in self.root_cells(blo, bhi) {
            match self.roots.get(&(rc.x, rc.y, rc.z)) {
                Some(&nd) => self.fill(&mut g, nd, rc),
                None => {
                    if let Some((a, b)) = self.range_in_grid(&g, rc) {
                        self.fill_gen(&mut g, a, b);
                    }
                }
            }
        }
        g
    }

    /// A chunk of 32^3 cells of a level, in the frame's own chunk coordinates (cell index = chunk x 32 + local, `z` being
    /// metres against the sea over the cell's edge). The realm's `Voxels::chunk(cx, cy, cz)` counts `z` from its floor:
    /// it is `chunk(2, cx, cy, cz - floor / 128)` here (floor -6000 m = 47 chunks and a bit: use `grid` with the offset).
    pub fn chunk(&self, level: i8, cx: i32, cy: i32, cz: i32) -> Grid {
        self.grid(level, [cx * 32, cy * 32, cz * 32], [32, 32, 32])
    }

    /// The cells of the grid's level inside cell `c` and the block, `[lo, hi)` global indices; `None` if none.
    fn range_in_grid(&self, g: &Grid, c: Cell) -> Option<([i32; 3], [i32; 3])> {
        let s = u32::from((c.l - g.level).max(0) as u8);
        let mut lo = [0i32; 3];
        let mut hi = [0i32; 3];
        for (k, v) in [c.x, c.y, c.z].into_iter().enumerate() {
            let (a, b) = (i64::from(v) << s, (i64::from(v) + 1) << s);
            let (a, b) = (a.max(i64::from(g.lo[k])), b.min(i64::from(g.lo[k]) + g.n[k] as i64));
            if a >= b {
                return None;
            }
            lo[k] = a as i32;
            hi[k] = b as i32;
        }
        Some((lo, hi))
    }

    fn put(&self, g: &mut Grid, x: i32, y: i32, z: i32, mc: (Mat, CompId)) {
        let i = g.index((x - g.lo[0]) as usize, (y - g.lo[1]) as usize, (z - g.lo[2]) as usize);
        g.mat[i] = mc.0;
        g.comp[i] = mc.1;
    }

    fn fill(&self, g: &mut Grid, n: u32, c: Cell) {
        let Some((lo, hi)) = self.range_in_grid(g, c) else { return };
        let nd = self.nodes[n as usize];
        if c.l == g.level {
            let mc = dominant_of(&self.parts_of(n, c));
            self.put(g, lo[0], lo[1], lo[2], mc);
            return;
        }
        if nd.tag & KIND == SPLIT {
            for o in 0..8 {
                let cc = c.child(o);
                if self.dom.vol(cc) > 0 {
                    self.fill(g, nd.a + o as u32, cc);
                }
            }
        } else if nd.tag & EDIT != 0 {
            for z in lo[2]..hi[2] {
                for y in lo[1]..hi[1] {
                    for x in lo[0]..hi[0] {
                        let cell = Cell::new(g.level, x, y, z);
                        let mc = if self.dom.vol(cell) > 0 { (nd.mat, nd.comp) } else { (AIR, VOID) };
                        self.put(g, x, y, z, mc);
                    }
                }
            }
        } else {
            self.fill_gen(g, lo, hi);
        }
    }

    /// The cells `[lo, hi)` of the grid's level, made from the world.
    fn fill_gen(&self, g: &mut Grid, lo: [i32; 3], hi: [i32; 3]) {
        let l = g.level;
        let e = edge_m(l);
        if l > LEVEL_BASE {
            for z in lo[2]..hi[2] {
                for y in lo[1]..hi[1] {
                    for x in lo[0]..hi[0] {
                        let mc = match self.generate(Cell::new(l, x, y, z)) {
                            Content::Solid(m, k) => (m, k),
                            Content::Mixed(p) => dominant_of(&p),
                        };
                        self.put(g, x, y, z, mc);
                    }
                }
            }
            return;
        }
        let mut zs: Vec<f64> = Vec::new();
        let mut res: Vec<(Mat, CompId)> = Vec::new();
        for y in lo[1]..hi[1] {
            for x in lo[0]..hi[0] {
                // a column of cells; those the domain clips are sampled one at a time
                zs.clear();
                let mut whole = true;
                for z in lo[2]..hi[2] {
                    let cell = Cell::new(l, x, y, z);
                    whole &= self.dom.vol(cell) == vol_units(l);
                }
                if whole {
                    for z in lo[2]..hi[2] {
                        zs.push((f64::from(z) + 0.5) * e);
                    }
                    res.clear();
                    self.g.sample_column((f64::from(x) + 0.5) * e, (f64::from(y) + 0.5) * e, &zs, &mut res);
                    for (i, z) in (lo[2]..hi[2]).enumerate() {
                        self.put(g, x, y, z, res[i]);
                    }
                } else {
                    for z in lo[2]..hi[2] {
                        let mc = match self.generate(Cell::new(l, x, y, z)) {
                            Content::Solid(m, k) => (m, k),
                            Content::Mixed(p) => dominant_of(&p),
                        };
                        self.put(g, x, y, z, mc);
                    }
                }
            }
        }
    }
}
