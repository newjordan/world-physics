//! Compositions made at run time.
//!
//! The overlay keeps the exact books of the compositions the reactions make: an append-only registry that takes one through
//! `&self` (slots of `OnceLock`, a mutex only round the key maps), so it is shared in an `Arc` as the makeup is.
//!
//! REACT v2: an overlay made `over` a makeup (`Overlay::over(Arc<Makeup>)`) registers each composition in that makeup as well
//! (`Makeup::register_made`, key `CompKey::Made`: a hash of the source's key bytes and the book's hash), so its ids ARE the
//! makeup's: `Makeup::comp`, `key`, `mat_of`, the grain store (`Grain::place`, its density, its haul, its saves) and every
//! other reader of the makeup take them. A standalone overlay (`Overlay::new`) numbers its own from `OVERLAY_BASE` (v1), and
//! only `Comps` answers for them.
//!
//! A made composition's key is the world composition it came from (`CompKey`) and a hash of its exact book (`MadeKey`):
//! the same reaction of the same rock to the same moles is the same composition, found again in any bake that still holds
//! the rock. Its bytes are the `CompKey`'s with a tag in front; `Overlay::to_bytes` keeps the books themselves (a key alone
//! cannot rebuild a composition), and `from_bytes` registers them again over another makeup, refusing a book whose source
//! composition that makeup does not hold.

use std::collections::HashMap;
use std::sync::atomic::{AtomicUsize, Ordering};
use std::sync::{Mutex, OnceLock};

use super::book::RockBook;
use crate::world::chem::layer::{Glass, Layer, Origin};
use crate::world::chem::phase::PHASES;
use crate::world::makeup::{fnv64, Comp, CompId, CompKey, Makeup};
use crate::world::matter::N_EL;
use crate::world::voxel::Mat;

/// The first overlay id. judgment: half the `CompId` range, for a makeup of up to 32,768 compositions and as many made.
pub const OVERLAY_BASE: CompId = 0x8000;
const SLOTS: usize = 0x8000;

/// A made composition's name: the world composition it was made from and a hash of its exact book.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub struct MadeKey {
    pub from: AnyKey0,
    pub book: u64,
}

/// What a made composition came from (a world composition, lava set in play, a crust laid out of a water).
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum AnyKey0 {
    World(CompKey),
    /// Lava set in play (the melt's book is in the record).
    Lava,
    /// Salts laid out of a water on a floor of no rock of its own.
    Crust,
}

/// Any composition's key: a world composition, or one the reactions made, or the two sources of a made one.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum AnyKey {
    World(CompKey),
    Made(MadeKey),
    Lava,
    Crust,
}

impl AnyKey {
    fn root(self) -> AnyKey0 {
        match self {
            AnyKey::World(k) => AnyKey0::World(k),
            AnyKey::Made(m) => m.from,
            AnyKey::Lava => AnyKey0::Lava,
            AnyKey::Crust => AnyKey0::Crust,
        }
    }

    /// The key as bytes: the world's keys as `CompKey::write` makes them; a made key as tag 0xA0, its root (0: a world key
    /// follows, 1: lava, 2: crust) and the book's hash.
    pub fn write(&self, out: &mut Vec<u8>) {
        match self {
            AnyKey::World(k) => k.write(out),
            AnyKey::Made(m) => {
                out.push(0xA0);
                match m.from {
                    AnyKey0::World(k) => {
                        out.push(0);
                        k.write(out);
                    }
                    AnyKey0::Lava => out.push(1),
                    AnyKey0::Crust => out.push(2),
                }
                out.extend_from_slice(&m.book.to_le_bytes());
            }
            AnyKey::Lava => out.extend_from_slice(&[0xA1]),
            AnyKey::Crust => out.extend_from_slice(&[0xA2]),
        }
    }

    pub fn read(b: &[u8]) -> Option<(AnyKey, usize)> {
        match *b.first()? {
            0xA0 => {
                let (from, n) = match *b.get(1)? {
                    0 => {
                        let (k, n) = CompKey::read(&b[2..])?;
                        (AnyKey0::World(k), 2 + n)
                    }
                    1 => (AnyKey0::Lava, 2),
                    2 => (AnyKey0::Crust, 2),
                    _ => return None,
                };
                let h = u64::from_le_bytes(b.get(n..n + 8)?.try_into().ok()?);
                Some((AnyKey::Made(MadeKey { from, book: h }), n + 8))
            }
            0xA1 => Some((AnyKey::Lava, 1)),
            0xA2 => Some((AnyKey::Crust, 1)),
            _ => CompKey::read(b).map(|(k, n)| (AnyKey::World(k), n)),
        }
    }
}

/// FNV-1a, 64 bits, over a book's integers: its identity.
pub fn book_hash(b: &RockBook) -> u64 {
    let mut h = 0xcbf2_9ce4_8422_2325u64;
    let mut eat = |v: i64| {
        for x in v.to_le_bytes() {
            h ^= u64::from(x);
            h = h.wrapping_mul(0x0000_0100_0000_01b3);
        }
    };
    for &(p, n) in &b.layer.phases {
        eat(p as i64);
        eat(n);
    }
    eat(-1);
    if let Some(g) = &b.layer.glass {
        for &n in &g.el {
            eat(n);
        }
        eat(g.fe3);
    }
    eat(-2);
    eat(b.layer.pore_water);
    for &n in &b.layer.solutes {
        eat(n);
    }
    for &n in &b.inert {
        eat(n);
    }
    h
}

/// One made composition: its key, the composition, and the exact book it is.
#[derive(Clone, Debug)]
pub struct Made {
    pub key: MadeKey,
    pub comp: Comp,
    pub book: RockBook,
    pub volume_m3: f64,
}

/// The registry of made compositions.
pub struct Overlay {
    slots: Box<[OnceLock<Box<Made>>]>,
    next: AtomicUsize,
    by_key: Mutex<HashMap<MadeKey, CompId>>,
    /// The makeup its compositions are registered in (their ids are the makeup's), and each id's slot.
    mk: Option<std::sync::Arc<Makeup>>,
    slot_of: Mutex<HashMap<CompId, usize>>,
}

impl MadeKey {
    /// The key the makeup holds a made composition under: a hash of its source's key bytes, and the book's hash.
    pub fn world_key(&self) -> CompKey {
        let mut b = Vec::new();
        match self.from {
            AnyKey0::World(k) => {
                b.push(0);
                k.write(&mut b);
            }
            AnyKey0::Lava => b.push(1),
            AnyKey0::Crust => b.push(2),
        }
        CompKey::Made { from: fnv64(&b), book: self.book }
    }
}

impl Default for Overlay {
    fn default() -> Overlay {
        Overlay::new()
    }
}

impl Overlay {
    /// A standalone overlay: its ids from `OVERLAY_BASE`, known only to `Comps`.
    pub fn new() -> Overlay {
        Overlay { slots: (0..SLOTS).map(|_| OnceLock::new()).collect(), next: AtomicUsize::new(0), by_key: Mutex::new(HashMap::new()), mk: None, slot_of: Mutex::new(HashMap::new()) }
    }

    /// An overlay over a makeup: every composition it registers is the makeup's too (`Makeup::register_made`), under the
    /// makeup's id.
    pub fn over(mk: std::sync::Arc<Makeup>) -> Overlay {
        Overlay { mk: Some(mk), ..Overlay::new() }
    }

    /// The makeup it registers in, if any.
    pub fn makeup(&self) -> Option<&std::sync::Arc<Makeup>> {
        self.mk.as_ref()
    }

    pub fn len(&self) -> usize {
        self.next.load(Ordering::Acquire)
    }

    pub fn is_empty(&self) -> bool {
        self.len() == 0
    }

    /// Register the composition a book is (in a cell of `volume_m3`), or find the one already registered for the same
    /// source and the same book. `None` when the registry is full.
    pub fn register_book(&self, book: &RockBook, from: AnyKey, mat: Mat, name: &str, volume_m3: f64, porosity: f64) -> Option<CompId> {
        let key = MadeKey { from: from.root(), book: book_hash(book) };
        let mut map = self.by_key.lock().expect("the overlay's key map");
        if let Some(&id) = map.get(&key) {
            return Some(id);
        }
        let i = self.next.load(Ordering::Acquire);
        if i >= SLOTS {
            return None;
        }
        let comp = book.to_comp(&format!("{name} (reacted)"), mat, volume_m3, porosity);
        let id = match &self.mk {
            Some(mk) => mk.register_made(key.world_key(), comp.clone())?,
            None => OVERLAY_BASE + i as CompId,
        };
        let _ = self.slots[i].set(Box::new(Made { key, comp, book: book.clone(), volume_m3 }));
        self.next.store(i + 1, Ordering::Release);
        self.slot_of.lock().expect("the overlay's slots").insert(id, i);
        map.insert(key, id);
        Some(id)
    }

    pub fn made(&self, id: CompId) -> Option<&Made> {
        let i = match self.mk {
            Some(_) => *self.slot_of.lock().expect("the overlay's slots").get(&id)?,
            None => usize::from(id.checked_sub(OVERLAY_BASE)?),
        };
        self.slots.get(i)?.get().map(|b| &**b)
    }

    pub fn id_of(&self, key: MadeKey) -> Option<CompId> {
        self.by_key.lock().expect("the overlay's key map").get(&key).copied()
    }

    /// Every made composition as bytes: count, then per entry its key (`AnyKey::write`), its volume, its mat, and its book
    /// (the layer's phases, glass, pore water, solutes and inert moles), integers little-endian.
    pub fn to_bytes(&self) -> Vec<u8> {
        let mut o = Vec::new();
        let n = self.len();
        o.extend_from_slice(&(n as u32).to_le_bytes());
        for i in 0..n {
            let m = self.slots[i].get().expect("a registered slot");
            AnyKey::Made(m.key).write(&mut o);
            o.extend_from_slice(&m.volume_m3.to_le_bytes());
            o.push(m.comp.mat);
            o.extend_from_slice(&m.comp.porosity.to_le_bytes());
            let nm = m.comp.name.as_bytes();
            o.extend_from_slice(&(nm.len() as u16).to_le_bytes());
            o.extend_from_slice(nm);
            let l = &m.book.layer;
            o.extend_from_slice(&(l.phases.len() as u16).to_le_bytes());
            for &(p, n) in &l.phases {
                o.extend_from_slice(&(p as u16).to_le_bytes());
                o.extend_from_slice(&n.to_le_bytes());
            }
            match &l.glass {
                Some(g) => {
                    o.push(1);
                    for &x in &g.el {
                        o.extend_from_slice(&x.to_le_bytes());
                    }
                    o.extend_from_slice(&g.fe3.to_le_bytes());
                }
                None => o.push(0),
            }
            o.extend_from_slice(&l.pore_water.to_le_bytes());
            o.push(ORIGINS.iter().position(|x| *x == l.origin).expect("an origin") as u8);
            o.extend_from_slice(&l.porosity_pm.to_le_bytes());
            o.push(l.grain_log2_um as u8);
            o.extend_from_slice(&l.age_ka.to_le_bytes());
            for &x in l.solutes.iter().chain(m.book.inert.iter()) {
                o.extend_from_slice(&x.to_le_bytes());
            }
        }
        o
    }

    /// Register again what `to_bytes` wrote, over a makeup: each entry made from a world composition must find it there
    /// (`Makeup::id_of`), else the whole record is refused (`Err(key)`), as the grain store refuses a vanished composition.
    /// Returns the id each entry has now, in the record's order.
    pub fn load(&self, mk: &Makeup, b: &[u8]) -> Result<Vec<CompId>, Option<CompKey>> {
        struct Rd<'a> {
            b: &'a [u8],
            i: usize,
        }
        impl<'a> Rd<'a> {
            fn take(&mut self, n: usize) -> Result<&'a [u8], Option<CompKey>> {
                let s = self.b.get(self.i..self.i + n).ok_or(None)?;
                self.i += n;
                Ok(s)
            }
            fn i64(&mut self) -> Result<i64, Option<CompKey>> {
                Ok(i64::from_le_bytes(self.take(8)?.try_into().unwrap()))
            }
            fn f64(&mut self) -> Result<f64, Option<CompKey>> {
                Ok(f64::from_le_bytes(self.take(8)?.try_into().unwrap()))
            }
            fn u16(&mut self) -> Result<usize, Option<CompKey>> {
                Ok(u16::from_le_bytes(self.take(2)?.try_into().unwrap()) as usize)
            }
        }
        let mut r = Rd { b, i: 0 };
        let n = u32::from_le_bytes(r.take(4)?.try_into().unwrap()) as usize;
        let mut entries = Vec::with_capacity(n);
        for _ in 0..n {
            let (key, used) = AnyKey::read(&r.b[r.i..]).ok_or(None)?;
            r.take(used)?;
            let AnyKey::Made(mkey) = key else { return Err(None) };
            if let AnyKey0::World(k) = mkey.from
                && mk.id_of(k).is_none()
            {
                return Err(Some(k));
            }
            let vol = r.f64()?;
            let mat = r.take(1)?[0];
            let por = r.f64()?;
            let nl = r.u16()?;
            let name = String::from_utf8_lossy(r.take(nl)?).into_owned();
            let np = r.u16()?;
            let mut layer = Layer::new(Origin::Altered, 0);
            for _ in 0..np {
                let p = *PHASES.get(r.u16()?).ok_or(None)?;
                let mol = r.i64()?;
                layer.add(p, mol).map_err(|_| None)?;
            }
            if r.take(1)?[0] == 1 {
                let mut g = Glass::default();
                for x in g.el.iter_mut() {
                    *x = r.i64()?;
                }
                g.fe3 = r.i64()?;
                layer.add_glass(&g).map_err(|_| None)?;
            }
            layer.pore_water = r.i64()?;
            layer.origin = *ORIGINS.get(usize::from(r.take(1)?[0])).ok_or(None)?;
            layer.porosity_pm = r.u16()? as u16;
            layer.grain_log2_um = r.take(1)?[0] as i8;
            layer.age_ka = u32::from_le_bytes(r.take(4)?.try_into().unwrap());
            for x in layer.solutes.iter_mut() {
                *x = r.i64()?;
            }
            let mut inert = [0i64; N_EL];
            for x in inert.iter_mut() {
                *x = r.i64()?;
            }
            let book = RockBook { layer, inert };
            if book_hash(&book) != mkey.book {
                return Err(None);
            }
            entries.push((mkey, book, mat, name, vol, por));
        }
        let mut ids = Vec::with_capacity(n);
        for (mkey, book, mat, name, vol, por) in entries {
            let from = match mkey.from {
                AnyKey0::World(k) => AnyKey::World(k),
                AnyKey0::Lava => AnyKey::Lava,
                AnyKey0::Crust => AnyKey::Crust,
            };
            let base = name.strip_suffix(" (reacted)").unwrap_or(&name).to_string();
            ids.push(self.register_book(&book, from, mat, &base, vol, por).ok_or(None)?);
        }
        Ok(ids)
    }
}

/// The layer origins in a fixed order (the record's byte).
const ORIGINS: [Origin; 10] = [
    Origin::Erupted,
    Origin::Quenched,
    Origin::Intruded,
    Origin::Clastic,
    Origin::Precipitated,
    Origin::Evaporated,
    Origin::Biogenic,
    Origin::Altered,
    Origin::Metamorphosed,
    Origin::Residual,
];

/// Any composition by its id: the makeup's below `OVERLAY_BASE`, the overlay's from it.
pub struct Comps<'a> {
    pub mk: &'a Makeup,
    pub ov: &'a Overlay,
}

impl Comps<'_> {
    pub fn comp(&self, id: CompId) -> &Comp {
        match self.ov.made(id) {
            Some(m) => &m.comp,
            None => self.mk.comp(id),
        }
    }

    pub fn key(&self, id: CompId) -> AnyKey {
        match self.ov.made(id) {
            Some(m) => AnyKey::Made(m.key),
            None => AnyKey::World(self.mk.key(id)),
        }
    }

    pub fn id_of(&self, key: AnyKey) -> Option<CompId> {
        match key {
            AnyKey::World(k) => self.mk.id_of(k),
            AnyKey::Made(m) => self.ov.id_of(m),
            AnyKey::Lava | AnyKey::Crust => None,
        }
    }
}
