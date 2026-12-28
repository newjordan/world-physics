use super::*;
use crate::world::matter::ELS;

const SEEDS: [u32; 6] = [4242, 7, 19, 31, 101, 2026];

#[test]
fn a_seed_makes_the_same_sky_twice() {
    assert_eq!(Cosmos::make(4242).fingerprint(), Cosmos::make(4242).fingerprint());
    assert_ne!(Cosmos::make(4242).fingerprint(), Cosmos::make(7).fingerprint());
}

#[test]
fn nothing_is_made_and_nothing_is_lost() {
    let mut skies: Vec<Cosmos> = (1..=64u32).map(Cosmos::make).collect();
    skies.push(Cosmos::ours(1));
    for c in &skies {
        let seed = c.seed;
        // Every place matter can be, added up, is the cloud: element by
        // element, to the last pico-Earth.
        let all = c.accounted();
        for (k, el) in ELS.iter().enumerate() {
            assert_eq!(all[k], c.first[k], "seed {seed}: {} is off by {}", el.name(), all[k] - c.first[k]);
        }
        assert_eq!(weight(&c.first), SUN / 1000 * c.cloud.mass, "seed {seed}: the cloud is not its weight");
        // No heap anywhere holds less than nothing.
        let heaps = c.bodies.iter().flat_map(|b| [b.rock, b.ice, b.gas]).chain(c.rubble).chain([c.star_stuff, c.dark.shed, c.dark.blown, c.dark.thrown, c.dark.leaked]);
        for heap in heaps {
            assert!(heap.iter().all(|v| *v >= 0), "seed {seed}: a heap holds less than nothing: {heap:?}");
        }
        // The star's matter is the weight it settled at, less what it has
        // since turned to light.
        assert!(c.lit > 0 && c.burnt > c.lit, "seed {seed}");
        let star = weight(&c.star_stuff) + c.lit;
        assert!((star - SUN / 1000 * c.star.mass).abs() < SUN / 1000, "seed {seed}: the star's matter {star} is not its weight {}", c.star.mass);
    }
}

#[test]
fn the_cloud_falls_inward_heats_and_lights() {
    for seed in SEEDS {
        let c = Cosmos::make(seed);
        assert_eq!(c.fall.len(), FALL_STEPS);
        assert!(c.fall.windows(2).all(|w| w[1].reach <= w[0].reach), "seed {seed}: the cloud grew");
        assert!(c.fall.windows(2).all(|w| w[1].heat >= w[0].heat), "seed {seed}: the heart cooled");
        assert!(c.fall.windows(2).all(|w| w[1].flat >= w[0].flat), "seed {seed}: the disc unflattened");
        assert!(!c.fall[0].lit && c.fall[FALL_STEPS - 1].lit, "seed {seed}: {:?}", c.fall[FALL_STEPS - 1]);
        // The star is no more than the cloud it fell from.
        assert!(c.star.mass < c.cloud.mass, "seed {seed}");
        assert!(c.star.age < c.star.life, "seed {seed}: the star has burnt out");
        assert!(c.star.light > c.star.young, "seed {seed}: a star brightens as it ages");
    }
}

#[test]
fn giants_grow_only_where_water_froze() {
    let mut with = 0;
    for seed in 1..=64u32 {
        let c = Cosmos::make(seed);
        for b in c.bodies.iter().filter(|b| b.kind() == Kind::Giant) {
            // (A giant drifts inward by at most a fifth while the gas lasts.)
            assert!(b.at * 10 >= c.snow * 7, "seed {seed}: a giant at {} inside the snow line at {}", b.at, c.snow);
            // And it is mostly the two lightest gases.
            let light = b.gas[El::H as usize] + b.gas[El::He as usize];
            assert!(light * 2 > b.mass(), "seed {seed}: a giant at {} is {} in 100 hydrogen and helium", b.at, light * 100 / b.mass());
        }
        with += usize::from(c.giants() > 0);
        assert!(c.bodies.windows(2).all(|w| w[0].at < w[1].at), "seed {seed}: bodies out of order");
    }
    assert!((8..=60).contains(&with), "{with} of 64 skies have a giant");
}

#[test]
fn each_body_is_made_of_what_its_ring_froze() {
    for seed in 1..=64u32 {
        let c = Cosmos::make(seed);
        for b in &c.bodies {
            if b.kind() == Kind::Rock {
                let iron = b.rock[El::Fe as usize] * 100 / b.mass();
                assert!((15..=45).contains(&iron), "seed {seed}: a rock at {} is {iron} in 100 iron", b.at);
                assert!(b.rock[El::O as usize] > 0 && b.rock[El::Si as usize] > 0 && b.rock[El::Mg as usize] > 0, "seed {seed}");
            }
            if b.kind() == Kind::Sea {
                assert!(b.ice[El::O as usize] > 0 && b.ice[El::H as usize] > 0, "seed {seed}: a drowned world without water");
            }
            // What it is made of, how wide it is and how hard it pulls hang
            // together.
            assert!(b.core() >= 0 && b.core() <= weight(&b.rock), "seed {seed}");
            assert!((300..25_000).contains(&b.density()), "seed {seed}: a body at {} of {} kg a cubic metre", b.at, b.density());
            assert!(b.water >= 0 && b.water <= weight(&b.ice) + 2, "seed {seed}: more water than ice");
        }
    }
}

#[test]
fn the_realms_world_is_one_a_realm_could_stand_on() {
    for seed in 1..=64u32 {
        let c = Cosmos::make(seed);
        let h = &c.home;
        let b = &c.bodies[h.index];
        assert!(c.tried < 200, "seed {seed}: no cloud made a world");
        assert_eq!(b.kind(), Kind::Rock, "seed {seed}");
        assert!((300..=3500).contains(&h.mass), "seed {seed}: weighs {}", h.mass);
        assert!((700..=1400).contains(&h.flux), "seed {seed}: lit {}", h.flux);
        assert!((200..=12_000).contains(&h.seas), "seed {seed}: seas {} m", h.seas);
        assert!(b.at < c.snow, "seed {seed}: the world lies past the snow line");
        assert!((1..=3).contains(&h.shields) && (3..=8).contains(&h.falls), "seed {seed}: {h:?}");
        assert!(h.fire.all() > 0 && h.heat > 0, "seed {seed}: no fire in its deep");
        let g = c.given();
        assert!((750..=1300).contains(&g.vigor) && (1..=2).contains(&g.oceans), "seed {seed}: {g:?}");
    }
}

#[test]
fn a_cloud_like_ours_makes_a_world_like_ours() {
    let c = Cosmos::ours(1);
    let h = &c.home;
    let b = &c.bodies[h.index];
    let rock = weight(&b.rock);
    let of = |el: El| b.rock[el as usize] * 100 / rock;
    // Our world: iron 32, oxygen 30, silicon 15, magnesium 14 in a hundred.
    assert!((26..=36).contains(&of(El::Fe)), "iron {}", of(El::Fe));
    assert!((27..=36).contains(&of(El::O)), "oxygen {}", of(El::O));
    assert!((12..=19).contains(&of(El::Si)), "silicon {}", of(El::Si));
    assert!((12..=19).contains(&of(El::Mg)), "magnesium {}", of(El::Mg));
    // Its core is about a third of it (ours: 325 in a thousand).
    assert!((250..=400).contains(&h.core), "core {}", h.core);
    // Its fire, weight for weight, is within a factor of two of ours.
    let fire = h.fire.all() * 1000 / h.mass;
    assert!((OUR_FIRE / 2..=OUR_FIRE * 2).contains(&fire), "fire {fire} for a world of our weight");
    // The star is some seven tenths hydrogen and has burnt a few parts in
    // a hundred of itself.
    let star = weight(&c.star_stuff);
    assert!((66..=72).contains(&(c.star_stuff[El::H as usize] / (star / 100))));
    assert!((1..=8).contains(&(c.burnt / (star / 100))), "burnt {} in 100", c.burnt / (star / 100));
}

#[test]
fn skies_differ() {
    let all: Vec<Cosmos> = (1..=64u32).map(Cosmos::make).collect();
    let classes: std::collections::BTreeSet<&str> = all.iter().map(|c| c.star.class.name()).collect();
    assert!(classes.len() >= 2, "{classes:?}");
    assert!(all.iter().any(|c| c.home.moon > 0) && all.iter().any(|c| c.home.moon == 0), "every world or none has a moon");
    let seas: Vec<i64> = all.iter().map(|c| c.home.seas).collect();
    assert!(seas.iter().max().unwrap() > &(seas.iter().min().unwrap() * 2), "every world has the same seas");
}

// ── The Sossi 2022 disc (opt-in): the same book, the same checks ──────────

/// Every check of the element book that the default sky is held to above,
/// run on one sky: nothing made or lost, no heap below nothing, the star's
/// matter, what each body is made of, and a world a realm could stand on.
fn the_book_holds(c: &Cosmos) {
    let seed = c.seed;
    let all = c.accounted();
    for (k, el) in ELS.iter().enumerate() {
        assert_eq!(all[k], c.first[k], "seed {seed}: {} is off by {}", el.name(), all[k] - c.first[k]);
    }
    assert_eq!(weight(&c.first), SUN / 1000 * c.cloud.mass, "seed {seed}: the cloud is not its weight");
    let heaps = c.bodies.iter().flat_map(|b| [b.rock, b.ice, b.gas]).chain(c.rubble).chain([c.star_stuff, c.dark.shed, c.dark.blown, c.dark.thrown, c.dark.leaked]);
    for heap in heaps {
        assert!(heap.iter().all(|v| *v >= 0), "seed {seed}: a heap holds less than nothing: {heap:?}");
    }
    assert!(c.lit > 0 && c.burnt > c.lit, "seed {seed}");
    let star = weight(&c.star_stuff) + c.lit;
    assert!((star - SUN / 1000 * c.star.mass).abs() < SUN / 1000, "seed {seed}: the star's matter {star} is not its weight {}", c.star.mass);
    assert!(c.fall.windows(2).all(|w| w[1].heat >= w[0].heat) && c.star.age < c.star.life && c.star.light > c.star.young, "seed {seed}");
    assert!(c.bodies.windows(2).all(|w| w[0].at < w[1].at), "seed {seed}: bodies out of order");
    for b in &c.bodies {
        assert!(b.disc == c.disc, "seed {seed}");
        if b.kind() == Kind::Giant {
            assert!(b.at * 10 >= c.snow * 7, "seed {seed}: a giant at {} inside the snow line at {}", b.at, c.snow);
            let light = b.gas[El::H as usize] + b.gas[El::He as usize];
            assert!(light * 2 > b.mass(), "seed {seed}: a giant at {} is {} in 100 hydrogen and helium", b.at, light * 100 / b.mass());
        }
        if b.kind() == Kind::Rock {
            let iron = b.rock[El::Fe as usize] * 100 / b.mass();
            assert!(b.rock[El::O as usize] > 0 && iron <= 45, "seed {seed}: a rock at {} is {iron} in 100 iron", b.at);
            // On the default disc every rock is 15 to 45 in 100 iron, with
            // silicon and magnesium in it. On this one a ring hotter than
            // iron's and the stone's freezing heats freezes only the
            // refractory metals: the innermost body (and it alone, and a
            // small one) can be a ceramic of alumina and lime. The realm's
            // world never is.
            if iron < 15 || b.rock[El::Si as usize] == 0 || b.rock[El::Mg as usize] == 0 {
                assert!(b.weight() < 100 && c.bodies[0].at == b.at && c.home.index != 0, "seed {seed}: a ceramic rock of {} at {} that is not the innermost and small", b.weight(), b.at);
            }
        }
        if b.kind() == Kind::Sea {
            assert!(b.ice[El::O as usize] > 0 && b.ice[El::H as usize] > 0, "seed {seed}: a drowned world without water");
        }
        // Its core is part of its rock, element by element.
        let (core, rock) = (b.core_parts(), b.rock);
        assert!((0..matter::N_EL).all(|k| core[k] >= 0 && core[k] <= rock[k]), "seed {seed}: a core holds more than the rock");
        assert!(b.core() >= 0 && b.core() <= weight(&b.rock), "seed {seed}");
        assert!((300..25_000).contains(&b.density()), "seed {seed}: a body at {} of {} kg a cubic metre", b.at, b.density());
        assert!(b.water >= 0 && b.water <= weight(&b.ice) + 2, "seed {seed}: more water than ice");
    }
    let h = &c.home;
    let b = &c.bodies[h.index];
    assert_eq!(b.kind(), Kind::Rock, "seed {seed}");
    let iron = b.rock[El::Fe as usize] * 100 / b.mass();
    assert!((15..=45).contains(&iron), "seed {seed}: the realm's world is {iron} in 100 iron");
    assert!(b.rock[El::O as usize] > 0 && b.rock[El::Si as usize] > 0 && b.rock[El::Mg as usize] > 0, "seed {seed}");
    assert!((300..=3500).contains(&h.mass), "seed {seed}: weighs {}", h.mass);
    assert!((700..=1400).contains(&h.flux), "seed {seed}: lit {}", h.flux);
    assert!((200..=12_000).contains(&h.seas), "seed {seed}: seas {} m", h.seas);
    assert!(b.at < c.snow, "seed {seed}: the world lies past the snow line");
    assert!((1..=3).contains(&h.shields) && (3..=8).contains(&h.falls), "seed {seed}: {h:?}");
    assert!(h.fire.all() > 0 && h.heat > 0, "seed {seed}: no fire in its deep");
    let g = c.given();
    assert!((750..=1300).contains(&g.vigor) && (1..=2).contains(&g.oceans), "seed {seed}: {g:?}");
}

#[test]
fn the_book_holds_on_the_sossi_disc_for_256_skies() {
    for seed in 1..=256u32 {
        let c = Cosmos::of_with(seed, Disc::Sossi2022);
        assert_eq!(c.disc, Disc::Sossi2022);
        assert!(c.tried < 200, "seed {seed}: no cloud made a world");
        the_book_holds(&c);
    }
    // A cloud like ours, on that disc, is held to the same measure as above.
    let c = Cosmos::ours_with(1, Disc::Sossi2022);
    the_book_holds(&c);
    let b = &c.bodies[c.home.index];
    let rock = weight(&b.rock);
    let of = |el: El| b.rock[el as usize] * 100 / rock;
    assert!((26..=36).contains(&of(El::Fe)), "iron {}", of(El::Fe));
    assert!((27..=36).contains(&of(El::O)), "oxygen {}", of(El::O));
    assert!((12..=19).contains(&of(El::Si)), "silicon {}", of(El::Si));
    assert!((12..=19).contains(&of(El::Mg)), "magnesium {}", of(El::Mg));
    assert!((250..=400).contains(&c.home.core), "core {}", c.home.core);
    let fire = c.home.fire.all() * 1000 / c.home.mass;
    assert!((OUR_FIRE / 2..=OUR_FIRE * 2).contains(&fire), "fire {fire} for a world of our weight");
}

#[test]
fn a_sossi_sky_is_made_twice_the_same_and_the_default_is_untouched() {
    for seed in [4242u32, 7, 19, 22] {
        assert_eq!(Cosmos::make_with(seed, Disc::Sossi2022).fingerprint(), Cosmos::make_with(seed, Disc::Sossi2022).fingerprint());
        // `of` and `make` are the rule disc, exactly.
        assert_eq!(Cosmos::of(seed).fingerprint(), Cosmos::of_with(seed, Disc::Rule).fingerprint());
        assert_eq!(Cosmos::make(seed).fingerprint(), Cosmos::make_with(seed, Disc::Rule).fingerprint());
        assert_eq!(Cosmos::of(seed).disc, Disc::Rule);
    }
    // The two discs make different skies (the kept sky is told apart by its disc).
    let differ = (1..=64u32).filter(|&s| Cosmos::of_with(s, Disc::Sossi2022).fingerprint() != Cosmos::of(s).fingerprint()).count();
    assert!(differ > 48, "only {differ} of 64 skies differ");
    // The default core is still the rule it was: 85 in 100 of a warm body's
    // iron (20 of a cold one's), 95 of its nickel and half its sulphur.
    for seed in 1..=64u32 {
        for b in &Cosmos::of(seed).bodies {
            let iron = b.rock[El::Fe as usize] * if b.cold { 20 } else { 85 } / 100;
            assert_eq!(b.core(), iron + b.rock[El::Ni as usize] * 95 / 100 + b.rock[El::S as usize] / 2, "seed {seed}");
        }
    }
}

#[test]
fn the_midplane_heat_is_the_sources() {
    // Sossi et al. 2022: the best-fit rate gives "Tmidplane = 1410+-60 K at
    // 0.7 AU" (source notes: volatility-core.md section 5b), for the Sun.
    let t = midplane(700, 1000);
    println!("midplane at 0.7 AU round the Sun: {t:.0} K (source: 1410 +- 60)");
    assert!((1350.0..=1470.0).contains(&t), "{t} K at 0.7 AU");
    // Eq. 2 with Sigma going as d^-3/4 gives T going as d^(-15/16).
    let (a, b) = (midplane(1000, 1000), midplane(2000, 1000));
    assert!((a / b - libm::pow(2.0, 15.0 / 16.0)).abs() < 1e-9, "{a} {b}");
    // The disc cools outward and a heavier star warms it.
    let mut last = f64::MAX;
    for at in [250, 500, 1000, 2000, 4000, 8000] {
        let t = midplane(at, 1000);
        assert!(t < last, "{at}: {t}");
        last = t;
        assert!(midplane(at, 1500) > t);
    }
}

// ── Carbon on the sourced disc: the soot line, and the core ───────────────

/// Every body's place, make and core, folded into one number (FNV-1a).
fn bodies_hash(c: &Cosmos) -> u64 {
    let mut h = 0xcbf2_9ce4_8422_2325u64;
    let mut eat = |v: i64| {
        h ^= v as u64;
        h = h.wrapping_mul(0x0000_0100_0000_01b3);
    };
    for b in &c.bodies {
        for v in [b.at, b.water, i64::from(b.hits), i64::from(b.cold)] {
            eat(v);
        }
        // (The original twenty-three elements: `matter::ELS_SEALED`, as `fingerprint`.)
        for heap in [b.rock, b.ice, b.gas, b.core_parts()] {
            for el in matter::ELS_SEALED {
                eat(heap[*el as usize]);
            }
        }
    }
    h
}

#[test]
fn the_default_disc_is_byte_for_byte_what_it_was_before_the_sourced_carbon() {
    // (seed, fingerprint, bodies_hash), taken from the default disc before
    // the sourced disc's carbon was changed; a dump of every field of every
    // sky of seeds 1 to 64 was also equal to the byte (56 MB).
    const KEPT: [(u32, u64, u64); 12] = [
        (1, 0x1571503cdfc85599, 0x294d2b63b2bdd020),
        (2, 0xead96a5f563dbf79, 0x2be523eab47145d0),
        (7, 0xab52d87bf901d761, 0xee414f8bcdecb957),
        (19, 0x7d0ed900a80e0be1, 0x2b327e5b99abc8b2),
        (22, 0x7b1cf9011b1199f5, 0x49b1f48c9dc4b503),
        (31, 0x917c4ed425fa8890, 0x2472d12cd1f47f58),
        (33, 0x52bc68d88fd7299f, 0xa7fc3b2eb7cecb53),
        (47, 0x19c87df5f3cdb593, 0x6486d354a9051647),
        (64, 0xdef47f8671f781d2, 0x2dbcd61a0e213310),
        (3, 0xadc16d84b51e980a, 0x8a70dbae29689dd4),
        (5, 0xba8dd133fa63f9d3, 0xa100111977a1bfff),
        (11, 0x301d1ad9f253619f, 0x638f8d83dc8504ed),
    ];
    for (seed, fingerprint, bodies) in KEPT {
        let c = Cosmos::of(seed);
        assert_eq!(c.disc, Disc::Rule);
        assert_eq!(c.fingerprint(), fingerprint, "seed {seed}");
        assert_eq!(bodies_hash(&c), bodies, "seed {seed}");
    }
    // No core of the default disc holds any carbon.
    for seed in 1..=64u32 {
        assert!(Cosmos::of(seed).bodies.iter().all(|b| b.core_parts()[El::C as usize] == 0), "seed {seed}");
    }
}

#[test]
fn with_the_soot_line_on_a_core_takes_carbon_by_its_metal_silicate_ratio() {
    let c = El::C as usize;
    for seed in 1..=64u32 {
        for b in &Cosmos::make_soot(seed, Disc::Sossi2022, true).bodies {
            let core = b.core_parts_with(true);
            let metal = weight(&core) - core[c];
            let rock = weight(&b.rock);
            let heavy = CORE_D_C * metal;
            assert_eq!(core[c], muldiv(b.rock[c], heavy, heavy + (rock - metal).max(1)), "seed {seed}");
            assert!(core[c] >= 0 && core[c] <= b.rock[c], "seed {seed}");
            // Carbon is siderophile here (D_C above one): the core holds a
            // bigger share of the carbon than of the rock.
            if metal > 0 && b.rock[c] > 1_000_000 {
                assert!(i128::from(core[c]) * i128::from(rock) > i128::from(b.rock[c]) * i128::from(metal), "seed {seed}: the core is not richer in carbon than the rock");
            }
        }
    }
    // A body whose core is 0.32 of its rock (Earth's, Li et al. 2021) and a
    // D_C of ten: D f / (D f + 1 - f) = 32 / 38.8 of its carbon, 82 in 100.
    let mut rock = NOTHING;
    rock[El::Fe as usize] = 4_000_000;
    rock[El::Si as usize] = 5_990_000;
    rock[c] = 10_000;
    let body = Body { at: 1000, rock, ice: NOTHING, gas: NOTHING, water: 0, hits: 0, last: (0, 0, 0), cold: false, disc: Disc::Sossi2022, ring: 0, feeds: (0, 0) };
    assert_eq!(weight(&body.core_parts_with(true)) - body.core_parts_with(true)[c], 3_200_000);
    assert_eq!(body.core_parts_with(true)[c], 8247);
    // Off, and on the default disc, the core has none.
    assert_eq!(body.core_parts_with(false)[c], 0);
    assert_eq!(Body { disc: Disc::Rule, ..body }.core_parts_with(true)[c], 0);
}

#[test]
fn the_earth_analogues_carbon_with_the_soot_line_on_is_printed_beside_marty_and_the_bse() {
    // Marty 2012 Table 1: bulk Earth 526 +- 206 ppm C. The bulk silicate
    // Earth: 140 +- 40 ppm (Hirschmann 2018, as quoted by Li et al. 2021 and
    // Blanchard et al. 2022). source notes: carbon-deficit.md.
    let c = El::C as usize;
    for (name, sky) in [("our cloud's world (planet.rs's reference)", Cosmos::ours_soot(1, Disc::Sossi2022, true)), ("seed 22", Cosmos::make_soot(22, Disc::Sossi2022, true))] {
        let b = &sky.bodies[sky.home.index];
        let core = b.core_parts_with(true);
        let ppm = |x: i64, of: i64| x as f64 / of as f64 * 1e6;
        let (bulk, bse) = (ppm(b.rock[c], weight(&b.rock)), ppm(b.rock[c] - core[c], b.mantle()));
        let mid = midplane(b.at, sky.star.mass);
        println!(
            "{name}: ring {} thousandths of an AU, midplane {mid:.0} K; bulk C {bulk:.0} ppm (Marty 526 +- 206: {}), silicate C {bse:.0} ppm = {:.3} wt% (BSE 140 +- 40: {}); core holds {:.0} in 100 of it",
            b.at,
            if (320.0..=732.0).contains(&bulk) { "inside" } else { "OUTSIDE" },
            bse / 1e4,
            if (100.0..=180.0).contains(&bse) { "inside" } else { "OUTSIDE" },
            core[c] as f64 * 100.0 / b.rock[c].max(1) as f64
        );
        // What is asserted is the book's own: the core is where the carbon goes,
        // and the stone is poorer than the rock.
        assert!(core[c] * 2 > b.rock[c] && bse < bulk, "{name}");
    }
}

#[test]
fn with_the_soot_line_off_the_sourced_disc_is_what_it_was() {
    // `SOOT_CARBON` is off: the sourced disc's sky is the one the switch off
    // makes, its cores hold no carbon, and the soot line makes a different sky.
    if SOOT_CARBON {
        return;
    }
    for seed in [1u32, 7, 22, 4242] {
        let sky = Cosmos::of_with(seed, Disc::Sossi2022);
        assert_eq!(sky.fingerprint(), Cosmos::make_soot(seed, Disc::Sossi2022, false).fingerprint(), "seed {seed}");
        assert!(sky.bodies.iter().all(|b| b.core_parts()[El::C as usize] == 0), "seed {seed}");
        assert_ne!(sky.fingerprint(), Cosmos::make_soot(seed, Disc::Sossi2022, true).fingerprint(), "seed {seed}");
    }
}

// ── The twelve traces (Li Be B F Co Cu Zn Zr Ag Sn Au Pb) ───────────────

/// Every quantity of seeds 1 to 64 on a disc that the book held before the twelve
/// traces joined it (the original twenty-three elements only, every
/// heap cut to them), folded into one number (FNV-1a): the bodies of every
/// scene of the disc's history and of the end, the cloud, the star, the rubble,
/// the dark, the world's own figures, and each body's core, stone and widths.
fn the_original_book_digest(disc: Disc) -> u64 {
    const N: usize = 23;
    let mut h = 0xcbf2_9ce4_8422_2325u64;
    let mut eat = |v: i64| {
        h ^= v as u64;
        h = h.wrapping_mul(0x0000_0100_0000_01b3);
    };
    let heap = |eat: &mut dyn FnMut(i64), s: &[i64]| {
        for v in &s[..N] {
            eat(*v);
        }
    };
    for seed in 1..=64u32 {
        let c = Cosmos::of_with(seed, disc);
        eat(i64::from(seed));
        eat(i64::from(c.tried));
        for v in [c.cloud.mass, c.cloud.spin, c.cloud.metal, c.cloud.spark, c.star.mass, c.star.young, c.star.light, c.star.life, c.star.age, c.star.class as i64, c.burnt, c.lit, c.disc_share, c.disc_reach, c.snow, c.cleared as i64] {
            eat(v);
        }
        for f in &c.fall {
            for v in [f.reach, f.core, f.heat, f.flat, i64::from(f.lit)] {
                eat(v);
            }
        }
        for s in [&c.first, &c.star_stuff, &c.rubble[0], &c.rubble[1], &c.rubble[2], &c.dark.shed, &c.dark.blown, &c.dark.thrown, &c.dark.leaked] {
            heap(&mut eat, s);
        }
        if let Some((a, b, w)) = c.belt {
            for v in [a, b, w] {
                eat(v);
            }
        }
        let body = |eat: &mut dyn FnMut(i64), b: &Body| {
            for v in [b.at, b.water, i64::from(b.hits), b.last.0, b.last.1, i64::from(b.last.2), i64::from(b.cold), b.born_in() as i64] {
                eat(v);
            }
            let (core, stone) = (b.core_parts(), (0..N).map(|k| b.rock[k] - b.core_parts()[k]).collect::<Vec<i64>>());
            for s in [&b.rock[..], &b.ice[..], &b.gas[..], &core[..]] {
                heap(eat, s);
            }
            for v in stone {
                eat(v);
            }
            for v in [b.mass(), b.weight(), b.core(), b.mantle(), b.kind() as i64, b.radius(), b.gravity(), b.density(), b.escape(), b.across()] {
                eat(v);
            }
        };
        for sc in &c.scenes {
            eat(sc.gas);
            eat(i64::from(sc.striking));
            for b in &sc.bodies {
                body(&mut eat, b);
            }
        }
        for b in &c.bodies {
            body(&mut eat, b);
        }
        for byte in format!("{:?}{:?}", c.home, c.given()).bytes() {
            eat(i64::from(byte));
        }
        // What the sums of weights say, which the traces must not move.
        eat(c.bodies.iter().map(|b| b.mass()).sum());
        eat(weight(&c.first));
    }
    h
}

#[test]
fn the_original_twenty_three_elements_are_byte_for_byte_what_they_were_before_the_traces() {
    // Taken from the code before the traces were added (the same function,
    // run on it): seeds 1 to 64 on each disc, every scene of every history.
    // (A dump of every field of every sky of seeds 1 to 64 on both discs, cut
    // to the original twenty-three elements, was also equal to the byte
    // before and after: 243 MB, target/planet-cache/el-ref.)
    assert_eq!(the_original_book_digest(Disc::Rule), 0x0a96_6a9c_9cdc_cb79, "the default disc moved");
    // 11-26: the sourced disc's volatility width went from 57 K (Vesta's precursor step, a misread) to
    // Sossi 2022's planetary 226 K (eq. 1, Earth's fit); its digest is re-taken (was 0x5c30_a2d1_2399_e5bf).
    // The default disc's digest above is unchanged.
    assert_eq!(the_original_book_digest(Disc::Sossi2022), 0xe166_2c89_51ce_a70e, "the sourced disc moved");
}

#[test]
fn the_traces_are_in_every_sky_and_the_book_still_adds_up_to_the_cloud_for_each() {
    use crate::world::matter::{trace_weight, N_MAJOR};
    for disc in [Disc::Rule, Disc::Sossi2022] {
        for seed in 1..=64u32 {
            let c = Cosmos::of_with(seed, disc);
            let all = c.accounted();
            for el in &ELS[N_MAJOR..] {
                let k = *el as usize;
                assert!(c.first[k] > 0, "{disc:?} seed {seed}: no {} in the cloud", el.name());
                assert_eq!(all[k], c.first[k], "{disc:?} seed {seed}: {} is off by {}", el.name(), all[k] - c.first[k]);
                // Every heap holds at least nothing of each.
                assert!(c.bodies.iter().all(|b| b.rock[k] >= 0 && b.ice[k] >= 0 && b.gas[k] >= 0), "{disc:?} seed {seed}: {}", el.name());
                // Ice and gas hold none of them: they freeze as metal and stone, or stay in the gas
                // (except what a world gathers from gas, which is not ice).
                assert!(c.bodies.iter().all(|b| b.ice[k] == 0), "{disc:?} seed {seed}: ice of {}", el.name());
            }
            // The traces are not in a weight: the cloud is its weight of the twenty-three.
            assert_eq!(weight(&c.first), SUN / 1000 * c.cloud.mass, "{disc:?} seed {seed}");
            let per_million = trace_weight(&c.first) as f64 / weight(&c.first) as f64 * 1e6;
            assert!((per_million - 7.8 * c.cloud.metal as f64 / 149.0).abs() < 0.2, "{disc:?} seed {seed}: {per_million} per million");
            // The realm's world holds some of every one of them in its rock.
            let b = &c.bodies[c.home.index];
            for el in &ELS[N_MAJOR..] {
                if disc == Disc::Rule || el.freezes_at_sossi().is_some_and(|t| t > 1300) {
                    assert!(b.rock[*el as usize] > 0, "{disc:?} seed {seed}: no {} in the world", el.name());
                }
            }
        }
    }
}

#[test]
fn a_core_takes_earths_share_of_each_siderophile_trace_on_both_discs_and_none_of_the_lithophile() {
    use crate::world::matter::N_MAJOR;
    for disc in [Disc::Rule, Disc::Sossi2022] {
        for seed in 1..=64u32 {
            let c = Cosmos::of_with(seed, disc);
            for b in &c.bodies {
                let core = b.core_parts();
                for (el, share) in EARTH_CORE.iter().filter(|(el, _)| el.is_trace()) {
                    assert_eq!(core[*el as usize], b.rock[*el as usize] * share / 100, "{disc:?} seed {seed}: {}", el.name());
                }
                for el in [El::Li, El::Be, El::B, El::F, El::Zr] {
                    assert_eq!(core[el as usize], 0, "{disc:?} seed {seed}: {} is lithophile", el.name());
                }
                // The core's weight is its twenty-three's: the traces in it are beside it.
                assert_eq!(b.core(), weight(&core), "{disc:?} seed {seed}");
                assert!(core[N_MAJOR..].iter().all(|v| *v >= 0));
            }
        }
    }
    // Fischer & McDonough Table 7 (volatility-core.md 3f): Co 90, Cu 70, Zn 55, Ag 95, Sn 70, Pb 80, Au 99 (HSEs).
    let share = |el: El| EARTH_CORE.iter().find(|(e, _)| *e == el).map(|(_, s)| *s);
    assert_eq!([share(El::Co), share(El::Cu), share(El::Zn), share(El::Ag), share(El::Sn), share(El::Pb), share(El::Au)], [Some(90), Some(70), Some(55), Some(95), Some(70), Some(80), Some(99)]);
    // Their Table 4 gives the same by mass balance: BE x (Earth's core is 32.5 per cent of it) vs the core's ppm.
    // Co 900 BE / 2550 core, Cu 98 / 240, Zn 80 / 135, Ag 0.15 / 0.45, Sn 0.41 / 1.0, Pb 0.62 / 1.60, Au 0.198 / 0.607.
    for (el, be, core) in [(El::Co, 900.0, 2550.0), (El::Cu, 98.0, 240.0), (El::Zn, 80.0, 135.0), (El::Ag, 0.15, 0.45), (El::Sn, 0.41, 1.0), (El::Pb, 0.62, 1.60), (El::Au, 0.198, 0.607)] {
        let by_balance = core * 0.325 / be * 100.0;
        let table = share(el).unwrap() as f64;
        assert!((by_balance - table).abs() < 12.0, "{}: Table 4 gives {by_balance:.0} in 100 in the core, Table 7 {table}", el.name());
    }
}

#[test]
fn on_the_sourced_disc_the_lithophile_traces_are_depleted_in_the_order_of_their_condensation_heats() {
    use crate::world::chem::mantle::silicate_stock;
    // Sossi et al. 2022 eq. 1 makes each element's depletion a step in its
    // Tc50 (Li 1142, Be 1452, B 908, F 734, Zr 1741 K): in every world's silicate, CI- and
    // Al-normalised, the hotter is the richer.
    let order = [El::Zr, El::Be, El::Li, El::B, El::F];
    let mut printed = false;
    for seed in 1..=64u32 {
        let c = Cosmos::of_with(seed, Disc::Sossi2022);
        let s = silicate_stock(&c.bodies[c.home.index]);
        let model = |el: El| (s[el as usize] as f64 / s[El::Al as usize] as f64) / (c.first[el as usize] as f64 / c.first[El::Al as usize] as f64);
        let m: Vec<f64> = order.iter().map(|e| model(*e)).collect();
        assert!(m.windows(2).all(|w| w[0] + 0.005 >= w[1]), "seed {seed}: {m:?}");
        if !printed && seed == 22 {
            printed = true;
            println!("seed 22 on the Sossi disc, silicate CI- and Al-normalised: {}", order.iter().zip(&m).map(|(e, v)| format!("{} {v:.3}", e.sign())).collect::<Vec<_>>().join(", "));
        }
    }
}
