//! The sky and the water on the land of one epoch: where the rain falls,
//! which way every cell drains, what stands under water, and how much
//! water passes each cell. Pure readings of a height map; nothing here
//! moves any rock.

use super::{at, vnoise, xy, Sky, AROUND, ARID, H, N, NONE, W};
use std::cmp::Reverse;
use std::collections::BinaryHeap;

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum Water {
    Land,
    Sea,
    /// Fresh water standing in a hollow, spilling at its lip.
    Lake,
    /// A hollow in dry country: what runs in dries there and leaves its salt.
    Playa,
}

/// A box blur, `r` cells each way.
pub fn blur(v: &[i32], r: i32) -> Vec<i32> {
    let mut mid = vec![0i32; N];
    for y in 0..H {
        for x in 0..W {
            let (lo, hi) = ((x - r).max(0), (x + r).min(W - 1));
            let sum: i32 = (lo..=hi).map(|k| v[at(k, y)]).sum();
            mid[at(x, y)] = sum / (hi - lo + 1);
        }
    }
    let mut out = vec![0i32; N];
    for y in 0..H {
        let (lo, hi) = ((y - r).max(0), (y + r).min(H - 1));
        for x in 0..W {
            let sum: i32 = (lo..=hi).map(|k| mid[at(x, k)]).sum();
            out[at(x, y)] = sum / (hi - lo + 1);
        }
    }
    out
}

/// Rain. The wind crosses the map in straight lines from its quarter,
/// carrying water: it fills over the sea, and drops most where the ground
/// climbs under it, so the far side of a range is dry.
pub fn rain(height: &[i32], sea: i32, sky: Sky, wind: u8, seed: u32) -> Vec<u8> {
    let mut out = vec![0i32; N];
    let (lines, len) = if wind < 2 { (H, W) } else { (W, H) };
    for l in 0..lines {
        let mut carried = 700i32;
        let mut last: Option<i32> = None;
        for s in 0..len {
            let k = if wind % 2 == 0 { s } else { len - 1 - s };
            let (x, y) = if wind < 2 { (k, l) } else { (l, k) };
            let i = at(x, y);
            let ground = height[i].max(sea);
            let climb = last.map_or(0, |p| ground - p);
            last = Some(ground);
            if height[i] < sea {
                carried = (carried + 60).min(1000);
                out[i] = carried * 40 / 1000;
                continue;
            }
            let lift = if climb > 0 { 40 + climb.min(400) / 2 } else { (40 + climb.max(-300) / 10).max(10) };
            let fell = carried * lift / 1000;
            out[i] = fell;
            carried = (carried - fell / 5 + 2).clamp(40, 1000);
        }
    }
    let out = blur(&blur(&out, 2), 2);
    out.iter()
        .enumerate()
        .map(|(i, &r)| {
            let (x, y) = xy(i);
            let r = r * (208 + vnoise(x, y, 14, seed ^ 0x4a17) / 3) / 256;
            let r = match sky {
                Sky::Humid => r * 3 / 2,
                Sky::Arid => r * 2 / 5,
                Sky::Mild => r,
            };
            r.clamp(1, 255) as u8
        })
        .collect()
}

pub struct Drain {
    /// The water's surface where a cell is under water, else its ground.
    pub level: Vec<i32>,
    /// The cell each cell drains to (`NONE` off the map's edge).
    pub down: Vec<u32>,
    /// Every cell, lowest water first: a cell always comes after the one
    /// it drains to.
    pub order: Vec<u32>,
}

/// Flood the map from its edges upward, lowest first. Every hollow fills
/// to its lip, so every cell has a way down and out; dry cells then take
/// the steepest way.
pub fn drain(height: &[i32], sea: i32, seed: u32) -> Drain {
    let mut level = vec![i32::MIN; N];
    let mut down = vec![NONE; N];
    let mut order = Vec::with_capacity(N);
    let mut seen = vec![false; N];
    let mut heap = BinaryHeap::new();
    // Across dead-flat ground the water has no reason to prefer one way,
    // so cells of one level are taken in a shuffled order: rivers wander
    // over a plain instead of ruling straight lines on it.
    let mut seq = 0u32;
    let mut shuffled = |i: usize| {
        seq += 1;
        let (x, y) = xy(i);
        (crate::hash(x, y, seed ^ 0x7f1a) << 8) ^ (seq & 255)
    };
    for y in 0..H {
        for x in 0..W {
            if x == 0 || y == 0 || x == W - 1 || y == H - 1 {
                let i = at(x, y);
                level[i] = height[i].max(sea);
                seen[i] = true;
                heap.push(Reverse((level[i], shuffled(i), i as u32)));
            }
        }
    }
    while let Some(Reverse((l, _, i))) = heap.pop() {
        order.push(i);
        let (x, y) = xy(i as usize);
        for (dx, dy) in AROUND {
            let (nx, ny) = (x + dx, y + dy);
            if nx < 0 || ny < 0 || nx >= W || ny >= H {
                continue;
            }
            let n = at(nx, ny);
            if seen[n] {
                continue;
            }
            seen[n] = true;
            level[n] = height[n].max(l);
            down[n] = i;
            heap.push(Reverse((level[n], shuffled(n), n as u32)));
        }
    }
    for i in 0..N {
        if level[i] != height[i] || down[i] == NONE {
            continue;
        }
        let (x, y) = xy(i);
        let mut best = (0, NONE);
        for (dx, dy) in AROUND {
            let (nx, ny) = (x + dx, y + dy);
            if nx < 0 || ny < 0 || nx >= W || ny >= H {
                continue;
            }
            let n = at(nx, ny);
            let fall = level[i] - level[n];
            if fall <= 0 {
                continue;
            }
            // Each way down is judged a fifth more or less steep than it
            // is, by lot: on an even slope water then wanders from cell to
            // cell as it does on real ground, instead of holding one of
            // eight compass lines for a hundred kilometres.
            let lot = 205 + (crate::hash(i as i32, n as i32, seed ^ 0x4e08) % 103) as i32;
            let steep = if dx != 0 && dy != 0 { fall * 5 } else { fall * 7 } * lot / 256;
            if steep > best.0 {
                best = (steep, n as u32);
            }
        }
        if best.1 != NONE {
            down[i] = best.1;
        }
    }
    Drain { level, down, order }
}

/// What stands under water. A hollow's water is a lake where the rain on it
/// is enough to keep it, and a dry pan where it is not.
pub fn waters(height: &[i32], d: &Drain, sea: i32, rain: &[u8]) -> Vec<Water> {
    // Less than a few metres of standing water is marsh, not a lake.
    let mut out: Vec<Water> = (0..N)
        .map(|i| {
            let deep = d.level[i] - height[i];
            if deep <= 0 {
                Water::Land
            } else if d.level[i] == sea {
                Water::Sea
            } else if deep >= 5 {
                Water::Lake
            } else {
                Water::Land
            }
        })
        .collect();
    let mut seen = vec![false; N];
    let mut stack = Vec::new();
    let mut body = Vec::new();
    for start in 0..N {
        if out[start] != Water::Lake || seen[start] {
            continue;
        }
        body.clear();
        stack.push(start);
        seen[start] = true;
        let mut wet = 0u32;
        while let Some(i) = stack.pop() {
            body.push(i);
            wet += u32::from(rain[i]);
            let (x, y) = xy(i);
            for (dx, dy) in AROUND {
                let (nx, ny) = (x + dx, y + dy);
                if nx < 0 || ny < 0 || nx >= W || ny >= H {
                    continue;
                }
                let n = at(nx, ny);
                if out[n] == Water::Lake && !seen[n] {
                    seen[n] = true;
                    stack.push(n);
                }
            }
        }
        if body.len() < 4 {
            // A hollow of a cell or two is a pond in a marsh, not a lake:
            // nothing settles in it and no shore is drawn round it.
            for &i in &body {
                out[i] = Water::Land;
            }
        } else if wet < u32::from(ARID) * body.len() as u32 {
            for &i in &body {
                out[i] = Water::Playa;
            }
        }
    }
    out
}

/// The water passing each cell: its own rain and all that drains to it.
/// What runs into a dry pan stays there.
pub fn flow(d: &Drain, water: &[Water], rain: &[u8]) -> Vec<u32> {
    let mut f: Vec<u32> = rain.iter().map(|r| u32::from(*r) + 1).collect();
    for &i in d.order.iter().rev() {
        let i = i as usize;
        let r = d.down[i];
        if r == NONE {
            continue;
        }
        let r = r as usize;
        if water[i] == Water::Playa && water[r] != Water::Playa {
            continue;
        }
        f[r] += f[i];
    }
    f
}
