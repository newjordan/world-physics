//! Where the rare things are, and what country each part of the realm is.
//!
//! Nothing is scattered. Each of the five critical ores and each of the
//! five gems has a way it is made, and it is put where the world's history
//! made that happen:
//!
//! - **starmetal**: iron that fell from the sky, at the falls that came
//!   down on what is now land;
//! - **adamant**: brought up from the deepest crust in pipes blown through
//!   the heart of a shield, far from any seam;
//! - **sunstone**: in the roof of a granite body, where the last of the
//!   melt set in coarse crystals, at the ones the land has worn nearest to;
//! - **mithril**: in the roots of a range where the rock was sheared and
//!   hot water ran through the breaks;
//! - **deepglass**: melt chilled to glass under a rift.
//!
//! The gems: garnet in the cooked core of a range, amber in the coal
//! swamps' beds, emerald where granite met schist or slate, sapphire washed
//! out of basalt and old crust into the river gravels below them, amethyst
//! in the hollows of the rifts' lava.
//!
//! The provinces are read off the columns: a cell is karst because
//! limestone lies near its surface, coal measures because coal does.

use super::{at, fbm, isqrt, xy, Crater, Crust, Geology, Rock, Water, H, N, NONE, W};
use crate::hash;
use crate::strata::{Critical, Province, PROVINCES};

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Lode {
    pub what: Critical,
    pub tile: (i32, i32),
    /// How it came to be there, in a line.
    pub how: &'static str,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub enum Gem {
    Garnet,
    Amber,
    Emerald,
    Sapphire,
    Amethyst,
}

pub const GEMS: [Gem; 5] = [Gem::Garnet, Gem::Amber, Gem::Emerald, Gem::Sapphire, Gem::Amethyst];

impl Gem {
    pub fn name(self) -> &'static str {
        match self {
            Gem::Garnet => "garnet",
            Gem::Amber => "amber",
            Gem::Emerald => "emerald",
            Gem::Sapphire => "sapphire",
            Gem::Amethyst => "amethyst",
        }
    }

    pub fn made(self) -> &'static str {
        match self {
            Gem::Garnet => "grown in the cooked core of a range",
            Gem::Amber => "resin of the coal swamps' trees",
            Gem::Emerald => "where granite's last water met schist or slate",
            Gem::Sapphire => "washed out of basalt and old crust into river gravel",
            Gem::Amethyst => "crystal lining the hollows of rift lava",
        }
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct GemSite {
    pub gem: Gem,
    pub tile: (i32, i32),
}

/// How many lodes of each critical a world holds.
pub fn lodes_wanted(what: Critical) -> usize {
    match what {
        Critical::Starmetal | Critical::Sunstone => 3,
        _ => 2,
    }
}

/// The falls from the sky, each at its own epoch. How many is the sky's
/// own: a system with a belt of rubble in it throws more. Where and when
/// is chance, not geology.
pub fn falls(seed: u32, count: usize) -> Vec<Crater> {
    let mut out: Vec<Crater> = Vec::new();
    for k in 0..count as i32 {
        for salt in 0..12 {
            let s = seed ^ 0xfa11 ^ (salt * 7919 + k * 101) as u32;
            let at = (14 + (hash(k, 1, s) % (W - 28) as u32) as i32, 14 + (hash(k, 2, s) % (H - 28) as u32) as i32);
            if out.iter().all(|c| (c.at.0 - at.0).abs().max((c.at.1 - at.1).abs()) >= 26) {
                out.push(Crater { at, reach: 4 + (hash(k, 3, s) % 3) as i32, epoch: 2 + (hash(k, 4, s) % 20) as u8 });
                break;
            }
        }
    }
    out
}

pub fn pipes_epoch(seed: u32) -> usize {
    6 + (hash(5, 5, seed ^ 0x919e) % 10) as usize
}

/// One pipe through each shield, at its heart: the cell farthest from
/// every seam, where the crust is thickest and coldest.
pub fn pipes(g: &Geology) -> Vec<(i32, i32)> {
    let mut out = Vec::new();
    for (k, p) in g.tect.plates.iter().enumerate() {
        if p.crust != Crust::Craton {
            continue;
        }
        // (The shield runs on past the map's edge; of the part the realm
        // holds, the middle.)
        let best = (0..N)
            .filter(|&i| {
                let (x, y) = xy(i);
                usize::from(g.tect.plate[i]) == k && x >= 16 && y >= 16 && x < W - 16 && y < H - 16
            })
            .max_by_key(|&i| {
                let (x, y) = xy(i);
                let rim = x.min(y).min(W - 1 - x).min(H - 1 - y);
                (g.tect.inland(i).min(rim * 3 / 2), hash(x, y, g.roll ^ 0x919e) & 255)
            });
        if let Some(i) = best {
            out.push(xy(i));
        }
    }
    out
}

const OUT: i64 = i64::MIN;

/// The `n` best cells by a score, no two within `apart` tiles, land before
/// sea, none within ten tiles of the map's edge.
fn pick(g: &Geology, n: usize, apart: i32, score: impl Fn(usize) -> i64) -> Vec<(i32, i32)> {
    let mut out: Vec<(i32, i32)> = Vec::new();
    for _ in 0..n {
        let mut best: Option<(i64, usize)> = None;
        for i in 0..N {
            let (x, y) = xy(i);
            if x < 10 || y < 10 || x >= W - 10 || y >= H - 10 {
                continue;
            }
            if out.iter().any(|&(ox, oy)| (ox - x).abs().max((oy - y).abs()) < apart) {
                continue;
            }
            let s = score(i);
            if s == OUT {
                continue;
            }
            let land = if g.water[i] == Water::Land { 1i64 << 40 } else { 0 };
            let s = (s + land) * 1024 + i64::from(hash(x, y, g.roll ^ 0x9105) & 1023);
            if best.is_none_or(|(b, _)| s > b) {
                best = Some((s, i));
            }
        }
        match best {
            Some((_, i)) => out.push(xy(i)),
            None => break,
        }
    }
    out
}

fn inset((x, y): (i32, i32)) -> (i32, i32) {
    (x.clamp(10, W - 11), y.clamp(10, H - 11))
}

pub fn lodes(g: &Geology) -> Vec<Lode> {
    let mut out = Vec::new();

    let mut falls = g.craters.clone();
    falls.sort_by_key(|c| (g.water[at(c.at.0, c.at.1)] != Water::Land, std::cmp::Reverse(c.epoch)));
    for c in falls.iter().take(lodes_wanted(Critical::Starmetal)) {
        out.push(Lode { what: Critical::Starmetal, tile: inset(c.at), how: "iron that fell from the sky" });
    }

    for &p in g.pipes.iter().take(lodes_wanted(Critical::Adamant)) {
        out.push(Lode { what: Critical::Adamant, tile: inset(p), how: "a pipe blown up through the heart of a shield" });
    }
    if g.pipes.len() < lodes_wanted(Critical::Adamant) {
        let taken: Vec<(i32, i32)> = g.pipes.clone();
        // A world with one shield has two pipes through it; one with none
        // has them through its oldest, stillest ground.
        let shield = (0..N).any(|i| g.crust(i) == Crust::Craton);
        let more = pick(g, lodes_wanted(Critical::Adamant) - g.pipes.len(), 24, |i| {
            let (x, y) = xy(i);
            if taken.iter().any(|&(px, py)| (px - x).abs().max((py - y).abs()) < 24) || (shield && g.crust(i) != Crust::Craton) {
                return OUT;
            }
            i64::from(g.tect.inland(i))
        });
        out.extend(more.into_iter().map(|tile| Lode { what: Critical::Adamant, tile, how: "a pipe blown up through old crust" }));
    }

    // Granite roofs, the ones the land has worn nearest without breaking.
    let mut roofs: Vec<(i32, bool, (i32, i32))> = g
        .plutons
        .iter()
        .map(|p| {
            let i = at(p.at.0, p.at.1);
            let deep = g.granite_top(i).map_or(9999, |r| g.height(i) - r);
            ((deep - 150).abs(), g.water[i] != Water::Land, p.at)
        })
        .collect();
    roofs.sort_by_key(|&(off, wet, at)| (wet, off, at));
    let mut sun: Vec<(i32, i32)> = Vec::new();
    for (_, _, at) in roofs {
        if sun.len() < lodes_wanted(Critical::Sunstone) && sun.iter().all(|&(x, y)| (x - at.0).abs().max((y - at.1).abs()) >= 20) {
            sun.push(inset(at));
        }
    }
    if sun.len() < lodes_wanted(Critical::Sunstone) {
        let have = sun.clone();
        sun.extend(pick(g, lodes_wanted(Critical::Sunstone) - have.len(), 20, |i| {
            let (x, y) = xy(i);
            if have.iter().any(|&(px, py)| (px - x).abs().max((py - y).abs()) < 20) {
                return OUT;
            }
            i64::from(g.squeeze[i])
        }));
    }
    out.extend(sun.into_iter().map(|tile| Lode { what: Critical::Sunstone, tile, how: "coarse crystal in the roof of a granite body" }));

    let veins = pick(g, lodes_wanted(Critical::Mithril), 30, |i| {
        let hot = i64::from(g.squeeze[i].min(4000));
        if g.grade(i) >= 1 { i64::from(g.shear[i]) * 40 + hot / 4 } else { hot / 40 }
    });
    out.extend(veins.into_iter().map(|tile| Lode { what: Critical::Mithril, tile, how: "veins in the sheared root of a range" }));

    let glass = pick(g, lodes_wanted(Critical::Deepglass), 30, |i| {
        i64::from(g.stretch[i]) * 8 + i64::from(g.thick_of(i, &[Rock::Basalt], i32::MAX))
    });
    out.extend(glass.into_iter().map(|tile| Lode { what: Critical::Deepglass, tile, how: "melt chilled to glass under a rift" }));

    out
}

pub fn gems(g: &Geology) -> Vec<GemSite> {
    let mut out = Vec::new();
    let mut put = |gem: Gem, tiles: Vec<(i32, i32)>| out.extend(tiles.into_iter().map(|tile| GemSite { gem, tile }));

    put(Gem::Garnet, pick(g, 3, 24, |i| i64::from(g.grade(i)) * 10_000 + i64::from(g.squeeze[i] + g.stripped[i])));

    put(Gem::Amber, pick(g, 3, 24, |i| i64::from(g.thick_of(i, &[Rock::Coal, Rock::Peat], 3000)) * 10));

    put(
        Gem::Emerald,
        pick(g, 3, 24, |i| {
            let Some(roof) = g.granite_top(i) else { return OUT };
            let deep = g.height(i) - roof;
            let host = g.basement(i) == Rock::Schist || g.thick_of(i, &[Rock::Slate, Rock::Shale], i32::MAX) > 0;
            4000 - i64::from((deep - 300).abs().min(4000)) + if host { 2000 } else { 0 }
        }),
    );

    // Sapphire: count the basalt and old-crust cells upstream of every
    // cell, and look where a real stream slows below a good share of them.
    let mut wash: Vec<u32> = (0..N)
        .map(|i| u32::from(matches!(g.top(i), Rock::Basalt | Rock::Seafloor) || g.grade(i) >= 2))
        .collect();
    for &i in g.order.iter().rev() {
        let r = g.down[i as usize];
        if r != NONE {
            wash[r as usize] += wash[i as usize];
        }
    }
    put(
        Gem::Sapphire,
        pick(g, 3, 24, |i| {
            let r = g.down[i];
            if g.water[i] != Water::Land || r == NONE || g.flow[i] < 1500 || g.level[i] - g.level[r as usize] > 8 {
                return OUT;
            }
            i64::from(wash[i]) * 64 / i64::from(isqrt(g.flow[i]).max(1))
        }),
    );

    put(
        Gem::Amethyst,
        pick(g, 3, 24, |i| i64::from(g.thick_of(i, &[Rock::Basalt], 400)) * 4 + i64::from(g.stretch[i])),
    );

    out
}

fn slot(p: Province) -> usize {
    PROVINCES.iter().position(|q| *q == p).unwrap_or(0)
}

/// What marks each province, cell by cell: the first number is what the
/// rock within reach of a pick shows, the second what lies there at any
/// depth (used only to place a province a world would otherwise lack).
fn marks(g: &Geology, i: usize) -> ([i32; 7], [i32; 7]) {
    const CARB: [Rock; 3] = [Rock::Limestone, Rock::Chalk, Rock::Marble];
    const BLACK: [Rock; 2] = [Rock::Coal, Rock::Peat];
    let crust = g.tect.plates[usize::from(g.tect.plate[i])].crust;
    let grade = i32::from(g.grade(i));
    let core = g.stripped[i] + g.squeeze[i] / 4;
    let mut near = [0i32; 7];
    let mut deep = [0i32; 7];
    near[slot(Province::Karst)] = g.thick_of(i, &CARB, 600);
    deep[slot(Province::Karst)] = g.thick_of(i, &CARB, i32::MAX);
    near[slot(Province::Ironroot)] = g.thick_of(i, &[Rock::Ironstone], 1500) * 4;
    deep[slot(Province::Ironroot)] = g.thick_of(i, &[Rock::Ironstone], i32::MAX) * 4 + i32::from(g.tect.by_shield(i));
    near[slot(Province::CoalMeasures)] = g.thick_of(i, &BLACK, 1500) * 6;
    deep[slot(Province::CoalMeasures)] = g.thick_of(i, &BLACK, i32::MAX) * 6 + i32::from(g.rain[i]) / 16;
    near[slot(Province::Rift)] = g.stretch[i] * 2 + g.thick_of(i, &[Rock::Basalt], 3000) / 2;
    deep[slot(Province::Rift)] = near[slot(Province::Rift)] + g.shear[i];
    near[slot(Province::SaltBasin)] = g.thick_of(i, &[Rock::Salt], 1500) * 6;
    deep[slot(Province::SaltBasin)] = g.thick_of(i, &[Rock::Salt], i32::MAX) * 6 + (255 - i32::from(g.rain[i])) / 32;
    near[slot(Province::CrystalMassif)] = match grade {
        0 => 0,
        1 => core / 4,
        _ => core,
    };
    deep[slot(Province::CrystalMassif)] = g.squeeze[i] + g.stripped[i];
    near[slot(Province::Granite)] = if g.top(i) == Rock::Granite {
        3000
    } else if crust == Crust::Craton {
        700 - g.cover[i].min(700)
    } else {
        0
    };
    deep[slot(Province::Granite)] = near[slot(Province::Granite)] + if crust == Crust::Craton { g.tect.inland(i) } else { 0 };
    (near, deep)
}

pub fn provinces(g: &Geology) -> Vec<Province> {
    let both: Vec<([i32; 7], [i32; 7])> = (0..N).map(|i| marks(g, i)).collect();
    // Each mark is measured against its own strong showing (the cell that
    // only one in fifty beats), so thick limestone and thin salt are each
    // judged by what is good for them.
    let mut top = [1i32; 7];
    for (k, slot) in top.iter_mut().enumerate() {
        let mut v: Vec<i32> = both.iter().map(|(n, _)| n[k]).filter(|v| *v > 0).collect();
        if v.is_empty() {
            continue;
        }
        v.sort_unstable();
        *slot = v[v.len() * 49 / 50].max(1);
    }
    let mut out: Vec<Province> = (0..N)
        .map(|i| {
            let crust = g.tect.plates[usize::from(g.tect.plate[i])].crust;
            let mut s = [0i32; 7];
            for k in 0..7 {
                s[k] = (i64::from(both[i].0[k]) * 1000 / i64::from(top[k])).min(1200) as i32;
            }
            // Plain country with no strong mark is what its floor is.
            let clastic = g.thick_of(i, &[Rock::Sandstone, Rock::Shale, Rock::Slate, Rock::Quartzite], 600);
            s[slot(Province::CoalMeasures)] += (clastic / 3).min(200);
            match crust {
                Crust::Craton => s[slot(Province::Granite)] += 150,
                Crust::Terrane if g.cover[i] < 300 => s[slot(Province::Ironroot)] += 250,
                Crust::Terrane => s[slot(Province::Ironroot)] += 120,
                Crust::Ocean => s[slot(Province::Rift)] += 300,
            }
            let best = (0..7).max_by_key(|&k| (s[k], std::cmp::Reverse(k))).unwrap_or(0);
            PROVINCES[best]
        })
        .collect();

    // Country comes in pieces, not speckles: each cell takes the kind most
    // of its neighbours are, three times looking one cell about it and
    // twice looking two.
    for reach in [1, 1, 1, 2, 2] {
        let was = out.clone();
        for y in 0..H {
            for x in 0..W {
                let mut count = [0u8; 7];
                for dy in -reach..=reach {
                    for dx in -reach..=reach {
                        let (nx, ny) = ((x + dx).clamp(0, W - 1), (y + dy).clamp(0, H - 1));
                        count[slot(was[at(nx, ny)])] += 1;
                    }
                }
                let mine = slot(was[at(x, y)]);
                let best = (0..7).max_by_key(|&k| (count[k], k == mine)).unwrap_or(mine);
                out[at(x, y)] = PROVINCES[best];
            }
        }
    }

    // A world must hold every province (every good is somewhere). One it
    // would lack gets the ground with the best showing of its mark at any
    // depth.
    let mut held = vec![false; N];
    for (k, &p) in PROVINCES.iter().enumerate() {
        if out.iter().filter(|q| **q == p).count() >= 400 {
            continue;
        }
        let best = (0..N)
            .filter(|&i| {
                let (x, y) = xy(i);
                !held[i] && x >= 14 && y >= 14 && x < W - 14 && y < H - 14
            })
            .max_by_key(|&i| {
                let (x, y) = xy(i);
                (g.water[i] == Water::Land, both[i].1[k], hash(x, y, g.roll ^ 0x9e0f) & 255)
            });
        let Some(c) = best else { continue };
        let (cx, cy) = xy(c);
        // A patch about eleven tiles across, its edge wandering.
        for y in cy - 15..=cy + 15 {
            for x in cx - 15..=cx + 15 {
                if x < 0 || y < 0 || x >= W || y >= H {
                    continue;
                }
                let d2 = (x - cx).pow(2) + (y - cy).pow(2);
                if d2 * 256 / (160 + fbm(x, y, g.roll ^ 0x9e10) * 3 / 4) <= 121 {
                    out[at(x, y)] = p;
                    held[at(x, y)] = true;
                }
            }
        }
    }
    out
}
