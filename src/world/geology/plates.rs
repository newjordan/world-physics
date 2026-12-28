//! The plates: seven pieces of crust (one under the Keep, so the realm's
//! middle is steady ground, and six round it), how each drifts in the world's two
//! ages, and what that does along every seam between two of them.
//!
//! A seam where the plates close is a range (or, where one of them is sea
//! floor, a trench with volcanoes behind it); one where they part is a
//! rift; one where they slide is a fault. How hard is the plates' own
//! closing speed across the seam. From that comes each cell's **heave**: how
//! far its basement rises or sinks in an epoch, and how much it is
//! squeezed, stretched or sheared.

use super::{at, fbm, isqrt, vnoise, xy, H, N, TURN, W};
use crate::world::cosmos::Given;
use crate::hash;

/// The middle of the Keep, the heart plate's own middle.
pub const HEART: (i32, i32) = (133, 81);

/// Twelve points of the compass, in thousandths.
const ROUND: [(i32, i32); 12] = [
    (1000, 0),
    (866, 500),
    (500, 866),
    (0, 1000),
    (-500, 866),
    (-866, 500),
    (-1000, 0),
    (-866, -500),
    (-500, -866),
    (0, -1000),
    (500, -866),
    (866, -500),
];

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum Crust {
    /// The oldest crust: thick, cold and still. A shield.
    Craton,
    /// Younger land.
    Terrane,
    /// Sea floor: thin, heavy, and the one that goes under.
    Ocean,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum Regime {
    Quiet,
    Converge,
    Diverge,
    Slide,
}

#[derive(Clone, Debug)]
pub struct Plate {
    pub at: (i32, i32),
    pub crust: Crust,
    /// Its drift in the first age and the second.
    pub drift: [(i32, i32); 2],
}

#[derive(Clone, Debug)]
pub struct Seam {
    pub a: u8,
    pub b: u8,
    pub regime: [Regime; 2],
    pub force: [i32; 2],
    /// The plate that goes under, where one does.
    pub under: [Option<u8>; 2],
    pub cells: u32,
    /// Each cell's distance from the seam, in fifths of a tile.
    pub far: Vec<u16>,
}

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct Heave {
    pub rise: i32,
    pub squeeze: i32,
    pub stretch: i32,
    pub shear: i32,
}

/// A slow round sinking of old crust, the kind that fills with limestone,
/// salt and coal.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Sag {
    pub at: (i32, i32),
    pub reach: i32,
}

pub struct Tectonics {
    pub plates: Vec<Plate>,
    pub plate: Vec<u8>,
    pub seams: Vec<Seam>,
    pub sags: Vec<Sag>,
    pub heave: [Vec<Heave>; 2],
}

impl Tectonics {
    pub fn raise(seed: u32, given: &Given) -> Tectonics {
        // The heart: one plate under the Keep, so the realm's middle is
        // steady ground; and six round it. How many of the seven are
        // shields (first crust gone cold) and how many of the six are sea
        // floor is the world's own: an old cool world has more shield, a
        // wet one more sea.
        let heart_shield = given.shields >= 1 && hash(1, 2, seed ^ 0x0cea) % 3 == 0;
        let ring_shields = given.shields.saturating_sub(usize::from(heart_shield)).min(3);
        let oceans = given.oceans.clamp(1, 2);
        let mut rest = [Crust::Terrane; 6];
        for (k, slot) in rest.iter_mut().enumerate() {
            *slot = if k < oceans {
                Crust::Ocean
            } else if k < oceans + ring_shields {
                Crust::Craton
            } else {
                Crust::Terrane
            };
        }
        for k in (1..rest.len()).rev() {
            let j = (hash(k as i32, 7, seed ^ 0xc2a7) % (k as u32 + 1)) as usize;
            rest.swap(k, j);
        }
        let heart = (
            HEART.0 + (hash(0, 1, seed ^ 0x9a7e) % 17) as i32 - 8,
            HEART.1 + (hash(0, 2, seed ^ 0x9a7e) % 13) as i32 - 6,
        );
        let mut plates = vec![Plate { at: heart, crust: if heart_shield { Crust::Craton } else { Crust::Terrane }, drift: [(0, 0); 2] }];
        let turn = (hash(0, 3, seed ^ 0x9a7e) % 2) as usize;
        for (k, crust) in rest.into_iter().enumerate() {
            let (cx, cy) = ROUND[(2 * k + turn) % 12];
            let far = 880 + (hash(k as i32 + 1, 1, seed ^ 0x9a7e) % 240) as i32;
            let x = heart.0 + cx * 96 / 1000 * far / 1000 + (hash(k as i32 + 1, 2, seed ^ 0x9a7e) % 15) as i32 - 7;
            let y = heart.1 + cy * 68 / 1000 * far / 1000 + (hash(k as i32 + 1, 3, seed ^ 0x9a7e) % 11) as i32 - 5;
            plates.push(Plate { at: (x.clamp(10, W - 11), y.clamp(10, H - 11)), crust, drift: [(0, 0); 2] });
        }
        let mut plate = vec![0u8; N];
        for (i, slot) in plate.iter_mut().enumerate() {
            let (x, y) = xy(i);
            let wx = x + (fbm(x, y, seed ^ 0x77a1) - 128) * 18 / 128;
            let wy = y + (fbm(x, y, seed ^ 0x77a2) - 128) * 18 / 128;
            let far = |k: usize| (wx - plates[k].at.0).pow(2) + (wy - plates[k].at.1).pow(2);
            let ring = (1..plates.len()).min_by_key(|&k| far(k)).unwrap_or(1);
            // The heart reaches five parts in eight of the way to its neighbours.
            *slot = if far(0) * 9 < far(ring) * 25 { 0 } else { ring as u8 };
        }

        let mut seams: Vec<Seam> = Vec::new();
        for i in 0..N {
            let (x, y) = xy(i);
            for (dx, dy) in [(1, 0), (0, 1)] {
                if x + dx >= W || y + dy >= H {
                    continue;
                }
                let j = at(x + dx, y + dy);
                let (a, b) = (plate[i].min(plate[j]), plate[i].max(plate[j]));
                if a == b {
                    continue;
                }
                let k = match seams.iter().position(|s| s.a == a && s.b == b) {
                    Some(k) => k,
                    None => {
                        seams.push(Seam {
                            a,
                            b,
                            regime: [Regime::Quiet; 2],
                            force: [0; 2],
                            under: [None; 2],
                            cells: 0,
                            far: vec![u16::MAX; N],
                        });
                        seams.len() - 1
                    }
                };
                for c in [i, j] {
                    if seams[k].far[c] != 0 {
                        seams[k].far[c] = 0;
                        seams[k].cells += 1;
                    }
                }
            }
        }
        for s in &mut seams {
            spread(&mut s.far);
        }

        // The drifts: rolled until each age has a range rising and the
        // second has a rift opening, so every world has both.
        for salt in 0..32u32 {
            for (k, p) in plates.iter_mut().enumerate() {
                for age in 0..2 {
                    let s = seed ^ salt.wrapping_mul(0x9e37_79b9) ^ 0xd21f;
                    let dx = (hash(k as i32, age, s) % 7) as i32 - 3;
                    let dy = (hash(k as i32, age + 2, s) % 7) as i32 - 3;
                    p.drift[age as usize] = if (dx, dy) == (0, 0) { (2, -1) } else { (dx, dy) };
                }
            }
            for s in &mut seams {
                for age in 0..2 {
                    let (pa, pb) = (&plates[usize::from(s.a)], &plates[usize::from(s.b)]);
                    let (nx, ny) = (pb.at.0 - pa.at.0, pb.at.1 - pa.at.1);
                    let len = isqrt((nx * nx + ny * ny) as u32).max(1);
                    let (rx, ry) = (pa.drift[age].0 - pb.drift[age].0, pa.drift[age].1 - pb.drift[age].1);
                    // The heat in the world's deep is what drives them: a
                    // hotter world's plates close, part and slide harder.
                    let close = (rx * nx + ry * ny) * 16 / len * given.vigor / 1000;
                    let slide = ((rx * ny - ry * nx) * 16 / len).abs() * given.vigor / 1000;
                    (s.regime[age], s.force[age]) = if close >= 28 {
                        (Regime::Converge, close.min(120))
                    } else if close <= -28 {
                        (Regime::Diverge, (-close).min(120))
                    } else if slide >= 28 {
                        (Regime::Slide, slide.min(120))
                    } else {
                        (Regime::Quiet, 0)
                    };
                    s.under[age] = match (s.regime[age], pa.crust, pb.crust) {
                        (Regime::Converge, Crust::Ocean, _) => Some(s.a),
                        (Regime::Converge, _, Crust::Ocean) => Some(s.b),
                        _ => None,
                    };
                }
            }
            let long = |age: usize, r: Regime| seams.iter().filter(|s| s.regime[age] == r).map(|s| s.cells).sum::<u32>();
            if long(1, Regime::Converge) >= 60 && long(1, Regime::Diverge) >= 40 && long(0, Regime::Converge) >= 40 {
                break;
            }
        }

        let mut sags = Vec::new();
        for k in 0..2 {
            for salt in 0..8 {
                let s = seed ^ 0x5a66 ^ (salt * 977 + k * 31) as u32;
                let x = 30 + (hash(k, 1, s) % (W - 60) as u32) as i32;
                let y = 26 + (hash(k, 2, s) % (H - 52) as u32) as i32;
                if plates[usize::from(plate[at(x, y)])].crust != Crust::Ocean {
                    sags.push(Sag { at: (x, y), reach: 20 + (hash(k, 3, s) % 7) as i32 });
                    break;
                }
            }
        }

        let mut t = Tectonics { plates, plate, seams, sags, heave: [Vec::new(), Vec::new()] };
        for age in 0..2 {
            t.heave[age] = (0..N).map(|i| t.heave_of(age, i, seed)).collect();
        }
        t
    }

    pub fn age_of(t: usize) -> usize {
        usize::from(t >= TURN)
    }

    /// On a shield or within a dozen tiles of one: where the first seas'
    /// iron settled.
    pub fn by_shield(&self, i: usize) -> bool {
        if self.plates[usize::from(self.plate[i])].crust == Crust::Craton {
            return true;
        }
        self.seams.iter().any(|s| {
            s.far[i] < 60
                && (self.plates[usize::from(s.a)].crust == Crust::Craton || self.plates[usize::from(s.b)].crust == Crust::Craton)
        })
    }

    /// How far a cell is from the nearest seam, in tiles.
    pub fn inland(&self, i: usize) -> i32 {
        self.seams.iter().map(|s| i32::from(s.far[i]) / 5).min().unwrap_or(99)
    }

    fn heave_of(&self, age: usize, i: usize, seed: u32) -> Heave {
        let mine = self.plate[i];
        let (x, y) = xy(i);
        let mut h = Heave::default();
        for s in &self.seams {
            let d = i32::from(s.far[i]) / 5;
            let f = s.force[age];
            match s.regime[age] {
                Regime::Converge => match s.under[age] {
                    // Two lands meeting: a wide range on both sides, and a
                    // basin bent down in front of it by its weight.
                    None => {
                        let r = 14 + f / 6;
                        if d < r {
                            let up = f * 2 * (r - d) / r;
                            h.rise += up;
                            h.squeeze += up;
                        } else if d < r + 12 {
                            let e = d - r;
                            h.rise -= f * e.min(12 - e) / 8;
                        }
                        if d < 5 {
                            h.shear += f / 3;
                        }
                    }
                    // The sea floor going under: a trench on its side.
                    Some(u) if u == mine => {
                        if d < 7 {
                            h.rise -= f * 2 * (7 - d) / 7;
                        }
                    }
                    // And over it a narrower range with a basin behind.
                    Some(_) => {
                        let r = 12 + f / 8;
                        if d < r {
                            let up = f * 3 * (r - d) / (r * 2);
                            h.rise += up;
                            h.squeeze += up * 2 / 3;
                        } else if d < r + 10 {
                            let e = d - r;
                            h.rise -= f * e.min(10 - e) / 10;
                        }
                        if d < 5 {
                            h.shear += f / 3;
                        }
                    }
                },
                // A rift: the floor drops, the shoulders lift.
                Regime::Diverge => {
                    if d < 4 {
                        h.rise -= f * (4 - d) / 2;
                    } else if d < 11 {
                        h.rise += f * (d - 4).min(11 - d) / 8;
                    }
                    if d < 11 {
                        h.stretch += f * (11 - d) / 11;
                    }
                }
                Regime::Slide => {
                    if d < 7 {
                        h.shear += f * (7 - d) / 7;
                    }
                }
                Regime::Quiet => {}
            }
            // A rift that has stopped opening goes on sinking as it cools.
            if age == 1 && s.regime[0] == Regime::Diverge && s.regime[1] != Regime::Diverge && d < 14 {
                h.rise -= 28 * (14 - d) / 14;
            }
        }
        if h.rise > 0 {
            h.rise = h.rise * (140 + vnoise(x, y, 9, seed ^ 0x51d6)) / 256;
        }
        // Away from the seams the land still warps, slowly: broad basins
        // that fill and broad arches that wear, a different set each age.
        if self.plates[usize::from(mine)].crust != Crust::Ocean {
            h.rise += (vnoise(x, y, 44, seed ^ 0xe9e1 ^ age as u32) - 128) * 50 / 128 - 8;
        }
        for s in &self.sags {
            let d2 = (x - s.at.0).pow(2) + (y - s.at.1).pow(2);
            if d2 < s.reach * s.reach {
                h.rise -= 34 * (s.reach * s.reach - d2) / (s.reach * s.reach);
            }
        }
        // The heart is one thick, stiff block. Its neighbours neither bend
        // it down nor crumple it up: within twenty-two tiles of the Keep it
        // moves only in its own slow way (`Geology::heave`), and the seams'
        // push and pull come on over the next eighteen.
        // (Its edge wanders: no block of crust is a drawn circle.)
        let far = isqrt(((x - HEART.0).pow(2) + (y - HEART.1).pow(2)) as u32) * (128 + fbm(x, y, seed ^ 0xb10c)) / 256;
        let give = ((far - 22) * 256 / 18).clamp(0, 256);
        h.rise = h.rise * give / 256;
        h.squeeze = h.squeeze * give / 256;
        h
    }
}

/// Two-pass distance: every cell's way to the nearest zero, five to a step
/// and seven to a diagonal one.
fn spread(far: &mut [u16]) {
    let step = |far: &mut [u16], i: usize, x: i32, y: i32, dx: i32, dy: i32, cost: u16| {
        let (nx, ny) = (x + dx, y + dy);
        if nx >= 0 && ny >= 0 && nx < W && ny < H {
            let n = far[at(nx, ny)];
            if n != u16::MAX && n + cost < far[i] {
                far[i] = n + cost;
            }
        }
    };
    for y in 0..H {
        for x in 0..W {
            let i = at(x, y);
            step(far, i, x, y, -1, 0, 5);
            step(far, i, x, y, 0, -1, 5);
            step(far, i, x, y, -1, -1, 7);
            step(far, i, x, y, 1, -1, 7);
        }
    }
    for y in (0..H).rev() {
        for x in (0..W).rev() {
            let i = at(x, y);
            step(far, i, x, y, 1, 0, 5);
            step(far, i, x, y, 0, 1, 5);
            step(far, i, x, y, 1, 1, 7);
            step(far, i, x, y, -1, 1, 7);
        }
    }
}
