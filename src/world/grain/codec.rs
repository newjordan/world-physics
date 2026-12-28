//! Saving the edits compactly, a region at a time, and replaying them over the generated world.
//!
//! Only the player's edits are saved (a generated cell can always be made again): the leaves that differ from what the
//! world makes. A region is a cell of `Cfg::region_l` (1 km at the default level 10); an edit leaf coarser than that is
//! saved on its own, as a region of its own size. A record:
//!
//! ```text
//! "GRN2" | world id (8 bytes, LE) | region: level (1) x y z (zigzag varints)
//! | compositions used: count, then per composition: the id it had when saved (varint), its key (`CompKey::write`; one 0
//!   byte for `VOID`); a composition made in play (`CompKey::Made`, REACT v2) is followed by the composition itself
//!   (`makeup::write_comp`), which a load registers again (`Makeup::register_made`)
//! | entries: count, then per leaf in Morton order (z-order of its corner in the region):
//!   header byte (cell level under the region's, 0..63; bit 6: same material and composition as the entry before),
//!   the Morton step from the entry before (varint), [material (1), composition (varint: the saved id)]
//! ```
//!
//! Replaying is idempotent and order-free (leaves are disjoint cells). A saved edit names a composition by its stable key
//! (`Makeup::key`: the column's map cell, the bed's place and name, the rock; nothing of the bake's numbering), and on load the
//! key is looked up in the makeup the world has now (`Makeup::id_of`): a re-bake that renumbers compositions, adds a column or
//! changes a composition's numbers still puts the same rock back; one that no longer holds the composition refuses the record
//! (`CompGone`) rather than put another rock in its place. A record is applied whole or not at all.

use std::collections::{BTreeMap, HashMap};

use super::super::makeup::{read_comp, write_comp, CompId, CompKey};
use super::super::voxel::Mat;
use super::cell::*;
use super::content::*;
use super::ground::Ground;
use super::tree::*;

const MAGIC: &[u8; 4] = b"GRN2";

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum GrainError {
    Truncated,
    BadMagic,
    /// The record was saved over another world.
    WrongWorld,
    /// A composition the record names (by its key) is not in this makeup any more: its column or bed is not in the bake.
    CompGone(CompKey),
    BadCell,
}

impl std::fmt::Display for GrainError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(f, "{self:?}")
    }
}

impl std::error::Error for GrainError {}

fn put_var(out: &mut Vec<u8>, mut v: u128) {
    loop {
        let b = (v & 0x7f) as u8;
        v >>= 7;
        if v == 0 {
            out.push(b);
            return;
        }
        out.push(b | 0x80);
    }
}

fn zig(v: i64) -> u128 {
    u128::from(((v << 1) ^ (v >> 63)) as u64)
}

fn unzig(v: u128) -> i64 {
    let v = v as u64;
    ((v >> 1) as i64) ^ -((v & 1) as i64)
}

struct Rd<'a> {
    b: &'a [u8],
    i: usize,
}

impl Rd<'_> {
    fn byte(&mut self) -> Result<u8, GrainError> {
        let v = *self.b.get(self.i).ok_or(GrainError::Truncated)?;
        self.i += 1;
        Ok(v)
    }

    fn var(&mut self) -> Result<u128, GrainError> {
        let (mut v, mut s) = (0u128, 0u32);
        loop {
            let b = self.byte()?;
            if s >= 128 {
                return Err(GrainError::BadCell);
            }
            v |= u128::from(b & 0x7f) << s;
            if b & 0x80 == 0 {
                return Ok(v);
            }
            s += 7;
        }
    }

    fn raw8(&mut self) -> Result<u64, GrainError> {
        let mut v = 0u64;
        for k in 0..8 {
            v |= u64::from(self.byte()?) << (8 * k);
        }
        Ok(v)
    }
}

fn morton(rel: [u64; 3], bits: u32) -> u128 {
    let mut m = 0u128;
    for i in 0..bits {
        for (k, r) in rel.iter().enumerate() {
            m |= u128::from((r >> i) & 1) << (3 * i + k as u32);
        }
    }
    m
}

fn unmorton(m: u128, bits: u32) -> [u64; 3] {
    let mut r = [0u64; 3];
    for i in 0..bits {
        for (k, slot) in r.iter_mut().enumerate() {
            *slot |= (((m >> (3 * i + k as u32)) & 1) as u64) << i;
        }
    }
    r
}

impl<G: Ground> Grain<G> {
    /// The region a leaf belongs to.
    pub fn region_of(&self, c: Cell) -> Cell {
        if c.l <= self.cfg.region_l { c.ancestor(self.cfg.region_l) } else { c }
    }

    fn group_edits(&self) -> BTreeMap<Cell, Vec<(Cell, Mat, CompId)>> {
        let mut m: BTreeMap<Cell, Vec<(Cell, Mat, CompId)>> = BTreeMap::new();
        for e in self.edit_leaves() {
            m.entry(self.region_of(e.0)).or_default().push(e);
        }
        m
    }

    /// The regions that hold edits.
    pub fn regions(&self) -> Vec<Cell> {
        self.group_edits().into_keys().collect()
    }

    /// One region's edits as bytes (a record with no entries if it has none).
    pub fn save_region(&self, region: Cell) -> Vec<u8> {
        let es = self.group_edits().remove(&region).unwrap_or_default();
        self.encode(region, es)
    }

    /// Every region that holds edits, as `(region, bytes)`.
    pub fn save_all(&self) -> Vec<(Cell, Vec<u8>)> {
        self.group_edits().into_iter().map(|(r, es)| (r, self.encode(r, es))).collect()
    }

    fn encode(&self, region: Cell, mut es: Vec<(Cell, Mat, CompId)>) -> Vec<u8> {
        let bits = (i32::from(region.l) - i32::from(LEVEL_MIN)) as u32;
        let rlo = region.fine_lo();
        let mut keyed: Vec<(u128, Cell, Mat, CompId)> = es
            .drain(..)
            .map(|(c, m, k)| {
                let lo = c.fine_lo();
                (morton([(lo[0] - rlo[0]) as u64, (lo[1] - rlo[1]) as u64, (lo[2] - rlo[2]) as u64], bits), c, m, k)
            })
            .collect();
        keyed.sort_by_key(|e| e.0);
        let mut out = Vec::with_capacity(32 + keyed.len() * 3);
        out.extend_from_slice(MAGIC);
        out.extend_from_slice(&self.g.world_id().to_le_bytes());
        out.push(region.l as u8);
        for v in [region.x, region.y, region.z] {
            put_var(&mut out, zig(i64::from(v)));
        }
        let mut comps: Vec<CompId> = keyed.iter().map(|e| e.3).collect();
        comps.sort_unstable();
        comps.dedup();
        put_var(&mut out, comps.len() as u128);
        for &k in &comps {
            put_var(&mut out, u128::from(k));
            if k == VOID {
                out.push(0);
            } else {
                let key = self.makeup().key(k);
                key.write(&mut out);
                // a composition made in play is in no bake: the record carries it whole
                if matches!(key, CompKey::Made { .. }) {
                    write_comp(self.makeup().comp(k), &mut out);
                }
            }
        }
        put_var(&mut out, keyed.len() as u128);
        let (mut prev_m, mut prev_c): (u128, Option<(Mat, CompId)>) = (0, None);
        for (i, &(m, c, mat, comp)) in keyed.iter().enumerate() {
            let rel = (region.l - c.l) as u8;
            debug_assert!(rel < 64);
            let same = prev_c == Some((mat, comp));
            out.push(rel | if same { 0x40 } else { 0 });
            put_var(&mut out, if i == 0 { m } else { m - prev_m });
            if !same {
                out.push(mat);
                put_var(&mut out, u128::from(comp));
            }
            prev_m = m;
            prev_c = Some((mat, comp));
        }
        out
    }

    /// Replay a saved region over the world: every leaf in it is set as a player's edit (and merged with what lies
    /// beside it). Returns the leaves applied.
    pub fn load_region(&mut self, bytes: &[u8]) -> Result<usize, GrainError> {
        let mut r = Rd { b: bytes, i: 0 };
        for &m in MAGIC {
            if r.byte()? != m {
                return Err(GrainError::BadMagic);
            }
        }
        if r.raw8()? != self.g.world_id() {
            return Err(GrainError::WrongWorld);
        }
        let l = r.byte()? as i8;
        let mut xyz = [0i32; 3];
        for v in xyz.iter_mut() {
            *v = i32::try_from(unzig(r.var()?)).map_err(|_| GrainError::BadCell)?;
        }
        let region = Cell::new(l, xyz[0], xyz[1], xyz[2]);
        if l < LEVEL_MIN || l > self.cfg.top {
            return Err(GrainError::BadCell);
        }
        // the compositions the record names: each saved id is the composition its key finds in this makeup
        let ncomp = r.var()? as usize;
        let mut remap: HashMap<CompId, CompId> = HashMap::with_capacity(ncomp.min(1 << 16));
        for _ in 0..ncomp {
            let id = u16::try_from(r.var()?).map_err(|_| GrainError::BadCell)?;
            let now = if r.b.get(r.i) == Some(&0) {
                r.i += 1;
                if id != VOID {
                    return Err(GrainError::BadCell);
                }
                VOID
            } else {
                let (key, n) = CompKey::read(&r.b[r.i..]).ok_or(GrainError::BadCell)?;
                r.i += n;
                if matches!(key, CompKey::Made { .. }) {
                    // made in play: registered again from the record (the same key is the same composition)
                    let (c, n) = read_comp(&r.b[r.i..]).ok_or(GrainError::BadCell)?;
                    r.i += n;
                    self.makeup().register_made(key, c).ok_or(GrainError::CompGone(key))?
                } else {
                    self.makeup().id_of(key).ok_or(GrainError::CompGone(key))?
                }
            };
            remap.insert(id, now);
        }
        let n = r.var()? as usize;
        let bits = (i32::from(l) - i32::from(LEVEL_MIN)) as u32;
        let rlo = region.fine_lo();
        let mut leaves: Vec<(Cell, Mat, CompId)> = Vec::with_capacity(n.min(1 << 20));
        let (mut m, mut prev): (u128, Option<(Mat, CompId)>) = (0, None);
        for i in 0..n {
            let hdr = r.byte()?;
            let rel = i32::from(hdr & 0x3f);
            let step = r.var()?;
            m = if i == 0 { step } else { m + step };
            let (mat, comp) = if hdr & 0x40 != 0 {
                prev.ok_or(GrainError::BadCell)?
            } else {
                let mat = r.byte()?;
                let comp = u16::try_from(r.var()?).map_err(|_| GrainError::BadCell)?;
                (mat, comp)
            };
            prev = Some((mat, comp));
            let cl = i32::from(l) - rel;
            if cl < i32::from(LEVEL_MIN) {
                return Err(GrainError::BadCell);
            }
            let rel_xyz = unmorton(m, bits);
            let s = (cl - i32::from(LEVEL_MIN)) as u32;
            let lo = [rlo[0] + rel_xyz[0] as i64, rlo[1] + rel_xyz[1] as i64, rlo[2] + rel_xyz[2] as i64];
            let cell = Cell::new(cl as i8, (lo[0] >> s) as i32, (lo[1] >> s) as i32, (lo[2] >> s) as i32);
            let comp = *remap.get(&comp).ok_or(GrainError::BadCell)?;
            leaves.push((cell, mat, comp));
        }
        let items: Vec<(Cell, Content, bool)> = leaves.into_iter().map(|(c, mat, comp)| (c, Content::Solid(mat, comp), true)).collect();
        Ok(self.set_cells(&items))
    }
}
