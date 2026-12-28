use super::*;
use crate::world::geology::Geology;
use std::collections::{BTreeMap, BTreeSet};

const SEEDS: [u32; 3] = [4242, 7, 19];

#[test]
fn all_the_rain_is_accounted_for() {
    for seed in SEEDS {
        let g = Geology::of(seed);
        let e = Ecology::of(&g);
        let w = e.water;
        // Every thousand cubic metres that falls on the land is drunk,
        // dried off a lake or a pan, run to the sea or run off the map.
        assert_eq!(w.accounted(), w.rain, "seed {seed}: {w:?}");
        assert!(w.rain > 0 && w.drunk > 0, "seed {seed}: {w:?}");
        assert!([w.drunk, w.lakes, w.pans, w.to_sea, w.off_map].iter().all(|v| *v >= 0), "seed {seed}: {w:?}");
        // The air drinks a fair part and the rivers carry a fair part.
        let ran = w.to_sea + w.off_map;
        assert!(w.drunk * 10 > w.rain && ran * 20 > w.rain, "seed {seed}: {w:?}");
        for i in 0..N {
            assert!(e.river[i] >= 0, "seed {seed} cell {i}: a river runs backwards");
            if g.water[i] == Water::Land {
                // The ground drinks no more than the air's thirst, and no
                // more than its own rain unless a stream runs through it
                // (what came in is what went out, less the rain, plus
                // what was drunk).
                assert!(e.drunk[i] <= e.thirst[i], "seed {seed} cell {i}: drank {} with a thirst of {}", e.drunk[i], e.thirst[i]);
                let came_in = e.river[i] + i64::from(e.drunk[i]) - i64::from(e.rain[i]);
                assert!(e.drunk[i] <= e.rain[i] || came_in >= STREAM, "seed {seed} cell {i}: drank {} of {} with {came_in} coming in", e.drunk[i], e.rain[i]);
            }
        }
        // A realm's great river is a river: more than ten cubic metres a
        // second somewhere.
        assert!(e.river.iter().copied().max().unwrap_or(0) > 10 * STREAM, "seed {seed}: no river");
    }
}

#[test]
fn all_that_grows_is_accounted_for_and_is_a_small_part_of_the_light() {
    for seed in SEEDS {
        let g = Geology::of(seed);
        let e = Ecology::of(&g);
        let b = e.book;
        assert_eq!(b.accounted(), b.grown, "seed {seed}: {b:?}");
        assert_eq!(b.grown, e.growth.iter().map(|v| i64::from(*v) * GROWTH_MJ).sum::<i64>(), "seed {seed}");
        assert_eq!(b.under, e.seep.iter().sum::<i64>(), "seed {seed}");
        assert!([b.eaten, b.washed, b.buried, b.under].iter().all(|v| *v >= 0), "seed {seed}: {b:?}");
        // Growth catches between a two-thousandth and a hundredth of the
        // star's light: ours catches about a thousandth.
        assert!(b.grown * 100 < b.light && b.grown * 2000 > b.light, "seed {seed}: grown {} of light {}", b.grown, b.light);
        // Most of it is eaten where it grew.
        assert!(b.eaten * 10 > b.grown * 9, "seed {seed}: {b:?}");
        let light_on_a_cell = SUN_MJ * g.sky.home.flux / 1000;
        for i in 0..N {
            assert!(i64::from(e.growth[i]) * GROWTH_MJ * 100 <= light_on_a_cell, "seed {seed} cell {i}: grows {} g", e.growth[i]);
            assert!((0..=100).contains(&e.rich[i]) && (0..=2000).contains(&e.earth[i]), "seed {seed} cell {i}");
            if e.cover[i] == Cover::Ice {
                assert_eq!(e.growth[i], 0, "seed {seed} cell {i}: growth on ice");
            }
        }
        // What goes under is laid layer by layer until none is left: the
        // layers of a cell add up to what it sent down (less only the
        // rounding of a thousand layers).
        for i in (0..N).step_by(97) {
            let u = e.under(&g, i);
            let sum: i64 = (0..=1000u16).map(|layer| laid(&u, layer)).sum();
            let sent = u.seep * 1000;
            assert!(sum <= sent && sent - sum <= sent / 50 + 2000, "seed {seed} cell {i}: sent {sent}, laid {sum}");
        }
    }
}

#[test]
fn it_is_colder_higher_and_drier_country_grows_less() {
    let mut seen = BTreeSet::new();
    for seed in SEEDS {
        let g = Geology::of(seed);
        let e = Ecology::of(&g);
        let a = e.air;
        for i in 0..N {
            let up = g.height(i) - g.sea;
            seen.insert(e.cover[i]);
            if g.water[i] != Water::Land {
                assert!(!e.cover[i].is_land() || e.cover[i] == Cover::SaltPan, "seed {seed} cell {i}: {:?} on water", e.cover[i]);
                continue;
            }
            assert!(e.cover[i].is_land(), "seed {seed} cell {i}: {:?} on land", e.cover[i]);
            // Colder by the world's own lapse, give or take the will's
            // thirtieth.
            let cooled = a.warm - e.warm[i];
            let lawful = a.lapse * up.max(0) / 1000;
            assert!((cooled - lawful).abs() <= lawful / 30 + 1, "seed {seed} cell {i}: {up} m up is {cooled} tenths colder, the law says {lawful}");
            // Nothing but ice above the snows, and no ice in a warm
            // lowland.
            if up >= a.snow {
                assert_eq!(e.cover[i], Cover::Ice, "seed {seed} cell {i}");
            }
            if e.cover[i] == Cover::Ice {
                assert!(up >= a.snow || e.warm[i] + e.swing[i] <= 0, "seed {seed} cell {i}: ice at {up} m and {} tenths", e.warm[i]);
            }
            // The soil is the rock's: sand on sandstone, unless a river,
            // a volcano, the frost or the will has laid something else.
            if e.soil[i] == Soil::Lime {
                assert!(matches!(g.top(i), Rock::Limestone | Rock::Chalk | Rock::Marble), "seed {seed} cell {i}: lime earth on {:?}", g.top(i));
            }
        }
        // By the rule alone (the will's hand held still) each cover is
        // wetter than the one below it on the ladder, taken over the
        // whole realm.
        let lawful = Ecology::read(&g, crate::world::will::Chaos::still(g.roll));
        let mut wetness: BTreeMap<Cover, (i64, i64)> = BTreeMap::new();
        for i in (0..N).filter(|&i| g.water[i] == Water::Land) {
            let w = wetness.entry(lawful.cover[i]).or_default();
            w.0 += i64::from(lawful.rain[i].max(lawful.drunk[i]));
            w.1 += i64::from(lawful.thirst[i].max(1));
        }
        let wet = |c: Cover| wetness.get(&c).map(|(rain, thirst)| rain * 100 / thirst);
        for pair in [(Cover::Desert, Cover::Steppe), (Cover::Steppe, Cover::Woodland), (Cover::Woodland, Cover::Forest), (Cover::Desert, Cover::Savanna), (Cover::Savanna, Cover::Jungle), (Cover::Scrub, Cover::DryForest)] {
            if let (Some(dry), Some(wetter)) = (wet(pair.0), wet(pair.1)) {
                assert!(dry < wetter, "seed {seed}: {:?} at {dry} is not drier than {:?} at {wetter}", pair.0, pair.1);
            }
        }
        // Where more grows the cover stands in more storeys.
        let mean = |min: u8, max: u8| {
            let cells: Vec<i64> = (0..N).filter(|&i| g.water[i] == Water::Land && (min..=max).contains(&e.cover[i].storeys())).map(|i| i64::from(e.growth[i])).collect();
            (!cells.is_empty()).then(|| cells.iter().sum::<i64>() / cells.len() as i64)
        };
        if let (Some(low), Some(high)) = (mean(0, 2), mean(4, 5)) {
            assert!(low < high, "seed {seed}: low cover grows {low}, forest {high}");
        }
    }
    // Three worlds between them show a fair part of what can cover land.
    assert!(seen.len() >= 10, "only {seen:?}");
}

#[test]
fn a_rock_feeds_by_what_it_is_made_of() {
    assert_eq!(feeds(Rock::Quartzite), 0);
    assert!(feeds(Rock::Sandstone) < feeds(Rock::Granite));
    assert!(feeds(Rock::Granite) < feeds(Rock::Schist));
    assert!(feeds(Rock::Schist) < feeds(Rock::Basalt));
    assert!(feeds(Rock::Tuff) > feeds(Rock::Granite), "ash is good ground");
    for rock in crate::world::geology::ROCKS {
        assert!((0..=100).contains(&feeds(rock)), "{rock:?} feeds {}", feeds(rock));
    }
}

#[test]
fn the_layers_under_the_ground_warm_close_and_starve_going_down() {
    let mut zones = BTreeSet::new();
    let (mut deepest_living, mut shallowest_dead) = (0u16, 1000u16);
    for seed in SEEDS {
        let g = Geology::of(seed);
        let e = Ecology::of(&g);
        for i in (0..N).step_by(31) {
            let (x, y) = xy(i);
            let u = e.under(&g, i);
            let mut last: Option<Deep> = None;
            let mut dead_from = None;
            for layer in (0..=1000u16).step_by(7) {
                let d = e.deep(&g, x, y, layer);
                zones.insert(d.zone);
                assert_eq!(d.rock, g.rock_of_layer(x, y, layer));
                assert!((0..=100).contains(&d.open) && d.food >= 0, "seed {seed} cell {i} layer {layer}: {d:?}");
                // Under water there is nothing to breathe, and out of it
                // there is something.
                assert_eq!(d.air == Breath::None, matches!(d.wet, Wet::Flooded | Wet::Brine | Wet::Steam), "seed {seed} cell {i} layer {layer}: {d:?}");
                // Dry above the water's level and not below.
                assert_eq!(d.wet == Wet::Dry, i32::from(layer) * LAYER_M < u.table && d.warm < 3740, "seed {seed} cell {i} layer {layer}: {d:?} table {}", u.table);
                if d.zone == Zone::Roots {
                    assert!(i32::from(layer) * LAYER_M <= u.roots, "seed {seed} cell {i} layer {layer}: roots at {} m", u.roots);
                }
                // Nothing lives past the heat, and the heat only grows.
                assert_eq!(d.zone == Zone::Dead, d.warm >= TOO_HOT, "seed {seed} cell {i} layer {layer}: {d:?}");
                if d.zone == Zone::Dead && dead_from.is_none() {
                    dead_from = Some(layer);
                }
                if let Some(p) = last {
                    assert!(d.warm >= p.warm, "seed {seed} cell {i} layer {layer}: cooler below");
                    assert!(laid(&u, layer) <= laid(&u, layer - 7), "seed {seed} cell {i} layer {layer}: more food laid deeper");
                }
                last = Some(d);
            }
            // The first hundred metres are never too hot to live in; and
            // the rock is too hot at the bottom wherever the world's fire
            // warms it fast enough on the way (a world gone cold within
            // can be lived in all the way down).
            assert!(dead_from.is_none_or(|l| l > 10), "seed {seed} cell {i}: dead from {dead_from:?}, warming {} tenths a km from {}", u.hot, u.warm);
            assert_eq!(dead_from.is_some(), u.warm + u.hot * 9940 / 1000 >= TOO_HOT, "seed {seed} cell {i}: warming {} tenths a km from {}", u.hot, u.warm);
            deepest_living = deepest_living.max(dead_from.unwrap_or(1000));
            shallowest_dead = shallowest_dead.min(dead_from.unwrap_or(1000));
        }
    }
    // Somewhere the heat stops life well short of the bottom.
    assert!(shallowest_dead < 700 && deepest_living > shallowest_dead, "life stops between layer {shallowest_dead} and {deepest_living}");
    // Between them three worlds have every kind of place under them.
    for zone in ZONES {
        assert!(zones.contains(&zone), "no layer anywhere is {zone:?}: only {zones:?}");
    }
}

#[test]
fn the_will_sways_the_living_world_and_the_books_still_close() {
    // The same ground read with the will's hand still and not: what grows
    // differs, by a little, and both books close either way.
    let seed = 4242;
    let swayed = Geology::of(seed);
    let mut still = Geology::make(seed);
    still.will = crate::world::will::Chaos::still(still.roll);
    let (a, b) = (Ecology::of(&swayed), Ecology::of(&still));
    assert_eq!(b.water.accounted(), b.water.rain);
    assert_eq!(b.book.accounted(), b.book.grown);
    assert_ne!(a.growth, b.growth, "the will changed nothing that grows");
    let (ga, gb) = (a.book.grown, b.book.grown);
    assert!((ga - gb).abs() * 30 < gb, "the will moved the whole realm's growth from {gb} to {ga}: more than its thirtieth");
    // With the will's hand still no rule of cover or soil is broken:
    // every lime earth lies on lime rock, as the rule says.
    for i in 0..N {
        if b.soil[i] == Soil::Sand {
            assert!(matches!(still.top(i), Rock::Sandstone | Rock::Quartzite), "cell {i}: sand on {:?} with the will still", still.top(i));
        }
    }
}

#[test]
fn a_young_lava_island_keeps_its_fresh_water_a_few_metres_over_the_sea() {
    // Ghyben-Herzberg and Dupuit: in lava open as gravel the water drains to
    // the sea and floats on it, standing over it no more than d sqrt(W / 41
    // K) (Hawaii's basal water: 1-15 m), and never under it.
    use crate::world::geology::{at, inside};
    let mut seen = 0;
    for seed in [40u32, 16, 4242] {
        let g = Geology::of(seed);
        let e = Ecology::of(&g);
        for p in g.plumes.iter().filter(|p| p.ocean && !p.chain.is_empty()) {
            let ((cx, cy), _, _) = p.chain[0];
            for dy in -12..=12 {
                for dx in -12..=12 {
                    let (x, y) = (cx + dx, cy + dy);
                    if !inside(x, y) {
                        continue;
                    }
                    let i = at(x, y);
                    if g.water[i] != Water::Land || g.born[i] < 0 || g.top(i) != Rock::Basalt {
                        continue;
                    }
                    // Within three cells of the sea.
                    let near = (-3..=3).any(|a: i32| (-3..=3).any(|b: i32| inside(x + a, y + b) && g.water[at(x + a, y + b)] == Water::Sea));
                    if !near {
                        continue;
                    }
                    seen += 1;
                    let stands = g.height(i) - e.table[i] - g.sea;
                    assert!((0..=40).contains(&stands), "seed {seed}: the water at {x},{y} stands {stands} m over the sea");
                }
            }
        }
    }
    assert!(seen >= 10, "only {seen} young island cells by the sea");
}

#[test]
fn a_closed_basin_dries_what_reaches_it_over_its_lakes_face_or_spills_the_rest() {
    // Seed 41's last pan takes some 12 m3/s; no pan of a kilometre dries
    // that. Its lake floods the hollow until its face dries the inflow or
    // it reaches the rim and spills: no cell dries more than its air can
    // take, the books close, and the world's settings hold it.
    let g = Geology::of(41);
    let e = Ecology::of(&g);
    assert_eq!(e.water.accounted(), e.water.rain);
    for i in 0..N {
        if e.waters[i] != Water::Sea && e.waters[i] != Water::Land {
            assert!(e.drunk[i] <= e.thirst[i], "cell {i}: a water drinks {} of a thirst of {}", e.drunk[i], e.thirst[i]);
        }
    }
    let flooded = (0..N).filter(|&i| g.water[i] == Water::Land && e.waters[i] == Water::Lake).count();
    assert!(flooded > 0, "seed 41's basin floods no ground");
    crate::world::settings::Settings::of(41);
}

#[test]
fn a_live_volcanos_face_is_bare_scrub_and_forest_by_the_age_of_its_flows_and_its_rain() {
    // A cell of a live volcano's lava draws its last flow's age from
    // Kilauea's measured spread (e^(-t / 450 y), Holcomb 1987): bare until
    // 4/150 of the years to a closed canopy at its rain (the first plants
    // at 4 years of a wet flank's 150), scrub on
    // ash until the canopy closes, then the climate's own cover. Over the
    // face the shares follow that spread, cell by cell's own rain.
    let g = Geology::of(40);
    let e = Ecology::of(&g);
    let live: Vec<_> = g.vents.iter().filter(|v| usize::from(v.epoch) + 1 == EPOCHS).collect();
    assert!(!live.is_empty(), "seed 40 has no live volcano");
    let paved = |t: f64| if t >= 2384.0 { 1.0 } else { 1.0 - (-t / 450.0).exp() };
    let canopy = |r: i32| 150.0 * (3000.0 / f64::from(r.max(200))).powf(10f64.ln() / 3f64.ln());
    let (mut n, mut bare, mut scrub, mut want_bare, mut want_scrub) = (0, 0, 0, 0.0, 0.0);
    for i in 0..N {
        let (x, y) = xy(i);
        let young = g.cols[i].last().is_some_and(|u| usize::from(u.age) + 1 >= EPOCHS);
        if e.waters[i] != Water::Land || !young || !live.iter().any(|v| (v.at.0 - x).pow(2) + (v.at.1 - y).pow(2) <= 900) {
            continue;
        }
        if e.cover[i] == Cover::Ice {
            continue;
        }
        let t = canopy(e.rain[i]) * slower_by_cold(e.warm[i]);
        n += 1;
        // (Over the spread of ages - flow_years' thousand lots - the share
        // bare is what young_cover leaves of each age under the canopy.)
        let (mut b, mut sc) = (0.0, 0.0);
        for lot in 0..1000 {
            let years = flow_years(lot);
            if f64::from(years) >= t {
                continue;
            }
            let c = young_cover(years, t as i32);
            b += 1.0 - c;
            sc += c;
        }
        want_bare += b / 1000.0;
        want_scrub += sc / 1000.0;
        match e.cover[i] {
            Cover::BareRock => bare += 1,
            Cover::Scrub => {
                scrub += 1;
                assert_eq!(e.soil[i], Soil::Ash, "cell {i}: scrub on young lava grows on ash");
            }
            _ => {}
        }
        // The oldest flow here, the wettest rain: some 28 cm of weathering.
        assert!(e.earth[i] <= 2384 * e.rain[i].max(0) / 250_000 + 1, "cell {i}: {} cm of soil on young lava", e.earth[i]);
    }
    assert!(n > 300, "seed 40's live face has only {n} cells");
    // Within four standard deviations of the spread's counts (steep and
    // frozen cells are bare whatever their age, a few more).
    let sd = |p: f64| (p * (1.0 - p / f64::from(n))).sqrt();
    assert!((f64::from(bare) - want_bare).abs() < 4.0 * sd(want_bare) + 0.03 * f64::from(n), "bare {bare} of {n}, the spread gives {want_bare:.0}");
    // (Those steep and frozen cells come out of the scrub: its count takes
    // the same allowance.)
    assert!((f64::from(scrub) - want_scrub).abs() < 4.0 * sd(want_scrub) + 0.03 * f64::from(n), "scrub {scrub} of {n}, the spread gives {want_scrub:.0}");
}
