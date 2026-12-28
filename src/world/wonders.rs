//! Wonders: the places in a realm worth walking a long way to see.
//!
//! Nothing here is placed. Each kind of wonder is a thing the world's own
//! making leaves behind, found by what made it:
//!
//! - **An ice-cut valley**: where the ice ages ground a deep trough through
//!   hard rock, its walls standing hundreds of metres over a green floor.
//!   The best have waterfalls dropping in from the valleys the ice left
//!   hanging.
//! - **A waterfall**: a river that runs year round falling a long way at
//!   once.
//! - **A canyon**: a big river cut deep through the beds, in country dry
//!   enough that the walls stay bare.
//! - **Mesa country**: in dry country, high flat-topped ground in bedded
//!   rock standing clear over the land round it.
//! - **Hot springs**: water at the surface beside melt that has not long
//!   stopped rising.
//!
//! Each is scored, and only the best in a neighbourhood is kept.

use super::ecology::{Cover, Ecology, STREAM};
use super::geology::{at, inside, xy, Geology, Rock, Water, N};

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub enum Kind {
    Valley,
    Falls,
    Canyon,
    Mesas,
    Springs,
    RedRock,
}

pub const KINDS: [Kind; 6] = [Kind::Valley, Kind::Falls, Kind::Canyon, Kind::Mesas, Kind::Springs, Kind::RedRock];

impl Kind {
    pub fn name(self) -> &'static str {
        match self {
            Kind::Valley => "ice-cut valley",
            Kind::Falls => "waterfall",
            Kind::Canyon => "canyon",
            Kind::Mesas => "mesa country",
            Kind::Springs => "hot springs",
            Kind::RedRock => "red-rock country",
        }
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Wonder {
    pub kind: Kind,
    pub at: (i32, i32),
    pub score: i32,
    /// The wall over it (metres), what the ice took (metres), the biggest
    /// fall in or near it (metres), and the river through it (cubic metres
    /// a second).
    pub relief: i32,
    pub ice: i32,
    pub fall: i32,
    pub flow: i32,
}

fn hard(rock: Rock) -> bool {
    matches!(rock, Rock::Granite | Rock::Gneiss | Rock::Quartzite | Rock::Schist | Rock::Marble | Rock::Basalt)
}

fn bedded(rock: Rock) -> bool {
    matches!(rock, Rock::Sandstone | Rock::Limestone | Rock::Chalk | Rock::Shale | Rock::Quartzite)
}

/// Every wonder in a realm, best first.
pub fn wonders(g: &Geology, e: &Ecology) -> Vec<Wonder> {
    let h = |i: usize| g.height(i) - g.sea;
    let land = |i: usize| g.water[i] == Water::Land;
    let near = |i: usize, r: i32| {
        let (x, y) = xy(i);
        (-r..=r).flat_map(move |dy| (-r..=r).map(move |dx| (x + dx, y + dy))).filter(|&(a, b)| inside(a, b)).map(|(a, b)| at(a, b))
    };
    // The wall over a cell: how far the highest ground within two cells
    // stands above it, and which cell that is.
    let wall = |i: usize| near(i, 2).map(|n| (h(n) - h(i), n)).max().unwrap_or((0, i));
    let cumecs = |i: usize| (e.river[i] * 1000 / 31_557_600) as i32;
    // The fall from a cell to the next one down its river.
    let fall = |i: usize| {
        let d = g.down[i];
        if d == super::geology::NONE { 0 } else { (h(i) - h(d as usize).max(0)).max(0) }
    };
    let mut found = Vec::new();
    for i in (0..N).filter(|&i| land(i)) {
        let (relief, top) = wall(i);
        let rock_up = g.rock_under(xy(top).0, xy(top).1, relief / 3);
        // Waterfalls: a stream running all year falling far at once.
        let drop = fall(i);
        if e.river[i] >= STREAM && drop >= 200 {
            found.push(Wonder { kind: Kind::Falls, at: xy(i), score: drop + cumecs(i) * 10, relief, ice: g.ice[i], fall: drop, flow: cumecs(i) });
        }
        // Ice-cut valleys.
        let green = e.growth[i] >= 250 && !matches!(e.cover[i], Cover::Tundra | Cover::Ice | Cover::BareRock);
        if g.ice[i] >= 200 && relief >= 600 && hard(rock_up) && green {
            let falls_in = near(i, 3).filter(|&n| land(n) && e.river[n] >= STREAM / 3).map(fall).max().unwrap_or(0);
            let score = relief + g.ice[i] / 2 + e.growth[i] + falls_in + if rock_up == Rock::Granite { 400 } else { 0 };
            found.push(Wonder { kind: Kind::Valley, at: xy(i), score, relief, ice: g.ice[i], fall: falls_in, flow: cumecs(i) });
        }
        // Canyons: a big river deep in bedded rock, in dry country.
        if e.river[i] >= 3 * STREAM && relief >= 450 && bedded(rock_up) && e.rain[i] <= 800 {
            found.push(Wonder { kind: Kind::Canyon, at: xy(i), score: relief * 2 + cumecs(i) * 4 - e.rain[i] / 4, relief, ice: g.ice[i], fall: drop, flow: cumecs(i) });
        }
        // Mesas: high flat-topped bedded ground standing clear, in dry
        // country.
        let dry_warm = matches!(e.cover[i], Cover::Desert | Cover::Steppe | Cover::Scrub | Cover::BareRock | Cover::Savanna) && e.warm[i] >= 50;
        if e.rain[i] <= 450 && dry_warm && bedded(g.top(i)) {
            let (x, y) = xy(i);
            let flat = [(1, 0), (-1, 0), (0, 1), (0, -1)].iter().filter(|(dx, dy)| inside(x + dx, y + dy)).all(|(dx, dy)| (h(at(x + dx, y + dy)) - h(i)).abs() <= 80);
            let below = near(i, 3).map(|n| h(i) - h(n)).max().unwrap_or(0);
            if flat && below >= 250 && near(i, 3).all(|n| h(n) <= h(i) + 40) {
                found.push(Wonder { kind: Kind::Mesas, at: xy(i), score: below * 2 - e.rain[i] / 2, relief: below, ice: 0, fall: 0, flow: 0 });
            }
        }
    }
    // Hot springs: water at the surface on ground beside young melt (the
    // living ground's own mark, `Ecology::melt`), the hotter the rock warms
    // going down the better.
    for i in (0..N).filter(|&i| land(i) && e.melt[i] && (e.river[i] >= STREAM / 3 || e.table[i] <= 2)) {
        found.push(Wonder { kind: Kind::Springs, at: xy(i), score: 300 + e.hot[i] / 2, relief: wall(i).0, ice: g.ice[i], fall: 0, flow: cumecs(i) });
    }
    // Red-rock country: dry, warm ground cut deep into thick sandstone,
    // where the beds stand out as cliffs, benches and buttes.
    // (The relief is measured only among dry cells bedded as deep: canyon
    // country is cut down through its own beds, not stood beside some
    // other mountain.)
    let in_beds = |i: usize| {
        let (x, y) = xy(i);
        land(i) && e.rain[i] <= 450 && e.warm[i] >= 50 && (0..30).filter(|k| bedded(g.rock_under(x, y, k * 10))).count() >= 20
    };
    let beds_ok: Vec<bool> = (0..N).map(in_beds).collect();
    for i in (0..N).filter(|&i| beds_ok[i]) {
        let (x, y) = xy(i);
        let sand = (0..30).filter(|k| g.rock_under(x, y, k * 10) == Rock::Sandstone).count() as i32 * 10;
        let mut hi = i32::MIN;
        let mut lo = i32::MAX;
        for n in near(i, 2).filter(|&n| beds_ok[n]) {
            hi = hi.max(h(n));
            lo = lo.min(h(n));
        }
        let relief = hi - lo;
        if sand >= 60 && relief >= 400 {
            found.push(Wonder { kind: Kind::RedRock, at: (x, y), score: relief + sand * 2 - e.rain[i], relief, ice: g.ice[i], fall: fall(i), flow: cumecs(i) });
        }
    }
    // Keep the best in each neighbourhood (eight cells), best first.
    found.sort_by_key(|w| (std::cmp::Reverse(w.score), w.at));
    let mut kept: Vec<Wonder> = Vec::new();
    for w in found {
        if kept.iter().all(|k| (k.at.0 - w.at.0).abs().max((k.at.1 - w.at.1).abs()) > 8) {
            kept.push(w);
        }
    }
    kept
}

#[cfg(test)]
#[path = "../../tests/world/wonders__tests.rs"]
mod tests;
