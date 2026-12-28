//! What a cell holds: one material and composition, or the mixture of several (a coarse cell over detail).

use super::super::makeup::CompId;
use super::super::voxel::Mat;

/// A material and a composition packed: `mat << 16 | comp`.
pub type Key = u32;

pub fn key(mat: Mat, comp: CompId) -> Key {
    (u32::from(mat) << 16) | u32::from(comp)
}

pub fn unkey(k: Key) -> (Mat, CompId) {
    ((k >> 16) as Mat, (k & 0xffff) as CompId)
}

/// The composition of nothing: space beyond the atmosphere, or a cell outside the domain. Density 0.
pub const VOID: CompId = CompId::MAX;

/// One kind of matter in a mixture and the volume it fills, volume units.
pub type Part = (Key, u128);

/// What a leaf cell holds.
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum Content {
    /// The whole cell is one thing.
    Solid(Mat, CompId),
    /// A coarse cell that is mixed: its parts by key (ascending), their volumes summing to the cell's own.
    Mixed(Vec<Part>),
}

/// Add `vol` of `k` to a sorted mixture.
pub fn add_part(v: &mut Vec<Part>, k: Key, vol: u128) {
    if vol == 0 {
        return;
    }
    match v.binary_search_by_key(&k, |p| p.0) {
        Ok(i) => v[i].1 += vol,
        Err(i) => v.insert(i, (k, vol)),
    }
}

/// Add a sorted mixture into another.
pub fn add_parts(v: &mut Vec<Part>, o: &[Part]) {
    if v.is_empty() {
        v.extend_from_slice(o);
        return;
    }
    for &(k, vol) in o {
        add_part(v, k, vol);
    }
}

/// A mixture seen from outside: every kind of matter in a cell, its volume and its mass.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Mix {
    /// Volume units (`2^-12 m3`) and mass units (`MASS_PER_KG` to the kg).
    pub vol: u128,
    pub mass: u128,
    pub parts: Vec<MixPart>,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct MixPart {
    pub mat: Mat,
    pub comp: CompId,
    pub vol: u128,
    pub mass: u128,
}

impl Mix {
    /// The part that fills the most volume (ties to the lower key).
    pub fn dominant(&self) -> Option<(Mat, CompId)> {
        self.parts.iter().max_by(|a, b| a.vol.cmp(&b.vol).then(key(b.mat, b.comp).cmp(&key(a.mat, a.comp)))).map(|p| (p.mat, p.comp))
    }

    pub fn kg(&self) -> f64 {
        self.mass as f64 / super::cell::MASS_PER_KG
    }

    pub fn volume_m3(&self) -> f64 {
        self.vol as f64 / 4096.0
    }

    /// The share of the volume that is material `m`.
    pub fn share_of_mat(&self, m: Mat) -> f64 {
        if self.vol == 0 {
            return 0.0;
        }
        self.parts.iter().filter(|p| p.mat == m).map(|p| p.vol).sum::<u128>() as f64 / self.vol as f64
    }

    /// Whether it is one thing only.
    pub fn is_pure(&self) -> bool {
        self.parts.len() <= 1
    }
}
