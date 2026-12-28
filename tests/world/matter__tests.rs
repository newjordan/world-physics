use super::*;
use crate::world::geology::ROCKS;

#[test]
fn every_rock_is_made_of_a_thousand_parts() {
    for rock in ROCKS {
        assert_eq!(made_of(rock).iter().map(|(_, parts)| parts).sum::<i64>(), 1000, "{rock:?}");
        let mut seen = std::collections::BTreeSet::new();
        assert!(made_of(rock).iter().all(|(el, parts)| *parts > 0 && seen.insert(*el)), "{rock:?} names an element twice or for nothing");
    }
}

#[test]
fn a_cloud_is_exactly_its_weight_and_ours_is_what_the_suns_was() {
    for (whole, dust, spark) in [(SUN, OUR_DUST, 50), (SUN / 2, 80, 0), (2 * SUN, 259, 100), (1234 * EARTH, 149, 7)] {
        let c = cloud(whole, dust, spark);
        assert_eq!(weight(&c), whole);
        assert!(c.iter().all(|v| *v >= 0), "{c:?}");
    }
    let ours = cloud(SUN, OUR_DUST, 50);
    let part = |el: El| ours[el as usize] as f64 / SUN as f64;
    assert!((0.705..0.716).contains(&part(El::H)), "hydrogen {}", part(El::H));
    assert!((0.268..0.280).contains(&part(El::He)), "helium {}", part(El::He));
    let heavy: f64 = ELS.iter().filter(|e| !matches!(e, El::H | El::He)).map(|e| part(*e)).sum();
    assert!((0.0145..0.0153).contains(&heavy), "the rest {heavy}");
    // A richer cloud has more of everything heavy, and more helium too.
    let rich = cloud(SUN, 2 * OUR_DUST, 50);
    assert!(rich[El::Fe as usize] > ours[El::Fe as usize] * 19 / 10 && rich[El::He as usize] > ours[El::He as usize]);
    // A nearer dying star seeds more thorium and uranium, and nothing else.
    let near = cloud(SUN, OUR_DUST, 100);
    assert!(near[El::U as usize] > ours[El::U as usize] && near[El::Fe as usize] == ours[El::Fe as usize]);
}

#[test]
fn a_ring_freezes_by_its_heat_and_never_more_than_it_holds() {
    let ring = cloud(1000 * EARTH, OUR_DUST, 50);
    let mut last = (0, 0);
    for heat in [2000, 1700, 1400, 1250, 1000, 754, 600, 357, 200, 150, 100, 60, 20] {
        let (rock, ice, water) = split(&ring, heat);
        for k in 0..N_EL {
            assert!(rock[k] >= 0 && ice[k] >= 0 && rock[k] + ice[k] <= ring[k], "{heat} K: {:?} frozen {} + {} of {}", ELS[k], rock[k], ice[k], ring[k]);
        }
        assert!(water <= weight(&ice));
        // The colder, the more has frozen.
        assert!(weight(&rock) >= last.0 && weight(&ice) >= last.1, "{heat} K froze less than a hotter ring");
        last = (weight(&rock), weight(&ice));
    }
    assert_eq!(weight(&split(&ring, 2000).0), 0, "nothing freezes at 2000 degrees");
    // Half of a thing has frozen at its own freezing heat, all of it a
    // sixth colder, none a sixth hotter.
    assert_eq!((frozen(El::Fe, 1334), frozen(El::Fe, 1100), frozen(El::Fe, 1560)), (500, 1000, 0));
    assert_eq!(frozen(El::H, 5), 0);
    // Where our own world formed (the disc there at some 750 degrees):
    // stone and metal, about half a part in a hundred of the disc, hardly
    // any sulphur, and no ice.
    let (rock, ice, _) = split(&ring, 754);
    assert_eq!(weight(&ice), 0);
    let share = weight(&rock) as f64 / weight(&ring) as f64;
    assert!((0.004..0.006).contains(&share), "rock is {share} of the ring");
    let of = |el: El| rock[el as usize] as f64 / weight(&rock) as f64;
    assert!((0.26..0.36).contains(&of(El::Fe)) && (0.28..0.36).contains(&of(El::O)), "iron {} oxygen {}", of(El::Fe), of(El::O));
    assert!((0.13..0.19).contains(&of(El::Si)) && (0.13..0.19).contains(&of(El::Mg)), "silicon {} magnesium {}", of(El::Si), of(El::Mg));
    assert!(of(El::S) < 0.01 && of(El::K) > 0.0005 && of(El::C) > 0.002, "sulphur {} potassium {} carbon {}", of(El::S), of(El::K), of(El::C));
    // Past the snow line there is about as much ice as stone again, nearly
    // all of it water: twice the stuff to build with.
    let (rock, ice, water) = split(&ring, 100);
    assert!(weight(&ice) * 10 > weight(&rock) * 7 && weight(&ice) * 10 < weight(&rock) * 15, "rock {} ice {}", weight(&rock), weight(&ice));
    assert!(water * 10 > weight(&ice) * 8, "ice {} of which water {water}", weight(&ice));
    // The hottest rings have no sulphur and none of the salts' metals, and
    // more of the stubborn metals (lime's, alumina's, thorium, uranium)
    // for their iron than a cooler ring has.
    let hot = split(&ring, 1250).0;
    assert!(hot[El::S as usize] == 0 && hot[El::Na as usize] == 0 && hot[El::K as usize] == 0 && hot[El::Fe as usize] > 0);
    let lime_to_iron = |s: &Stuff| s[El::Ca as usize] as f64 / s[El::Fe as usize] as f64;
    assert!(lime_to_iron(&hot) > lime_to_iron(&split(&ring, 754).0));
}

#[test]
fn taking_from_a_heap_makes_nothing_and_loses_nothing() {
    let mut heap = cloud(777 * EARTH, 200, 33);
    let whole = heap;
    let mut out = NOTHING;
    for (parts, of) in [(1, 3), (499, 1999), (15, 1000), (1, 2000), (7, 7)] {
        put(&mut out, &take(&mut heap, parts, of));
    }
    put(&mut out, &empty(&mut heap));
    assert_eq!(out, whole);
    assert_eq!(heap, NOTHING);
}

#[test]
fn the_realms_ground_is_counted_and_is_a_small_part_of_its_world() {
    use crate::world::geology::{Geology, H, W};
    for seed in [4242u32, 7, 19] {
        let g = Geology::of(seed);
        let ground = Ground::of(&g, 10_000);
        // Ten kilometres down under every square kilometre, at between two
        // and three and a half tonnes to the cubic metre.
        let cube = i64::from(W * H) * 10_000;
        assert!(ground.whole > cube * 2 && ground.whole < cube * 7 / 2, "seed {seed}: {} million tonnes", ground.whole);
        assert_eq!(ground.rocks.iter().map(|(_, mt)| mt).sum::<i64>(), ground.whole, "seed {seed}");
        // The elements add up to the rock, less only the rounding of each
        // rock's thousand parts.
        let elements: i64 = ground.of.iter().sum();
        assert!(elements <= ground.whole && ground.whole - elements < ground.whole / 10_000, "seed {seed}: {elements} of {}", ground.whole);
        // Oxygen and silicon are most of any ground.
        assert!(ground.of[El::O as usize] * 10 > ground.whole * 4 && ground.of[El::Si as usize] * 10 > ground.whole * 2, "seed {seed}");
        // Nothing lies in the realm that its world does not hold: of every
        // element the realm has less than a thousandth of the world's.
        let world = g.sky.bodies[g.sky.home.index].stuff();
        for el in ELS {
            let here = ground.of[el as usize];
            let there = i128::from(world[el as usize]) * i128::from(MT);
            assert!(i128::from(here) * 1000 <= there, "seed {seed}: the realm holds {here} million tonnes of {} and its whole world {there}", el.name());
        }
        // A shallower count holds less of everything.
        let shallow = Ground::of(&g, 1000);
        assert!(shallow.whole * 9 < ground.whole && shallow.of.iter().zip(&ground.of).all(|(a, b)| a <= b), "seed {seed}");
    }
}

#[test]
fn a_stone_maker_freezes_as_a_near_step_at_the_papers_freezing_heats() {
    // Sossi et al. 2022 eq. 1: half at Tc50, the step 57 K wide (their Vesta).
    let step = 57.0;
    for el in ELS {
        let Some(at) = el.freezes_at_sossi() else {
            assert_eq!(frozen_step(el, 100.0, step), 0, "{el:?}");
            continue;
        };
        let at = at as f64;
        assert_eq!(frozen_step(el, at, step), 500, "{el:?}");
        assert_eq!((frozen_step(el, at - 200.0, step), frozen_step(el, at + 200.0, step)), (1000, 0), "{el:?}");
        let mut last = 1000;
        for k in 0..=80 {
            let part = frozen_step(el, at - 400.0 + 10.0 * f64::from(k), step);
            assert!((0..=last).contains(&part), "{el:?}: the colder froze less");
            last = part;
        }
    }
    // The paper's Tc50 (Supplementary Table 2, refs 22,76) where the book's
    // differ, and the book's where they agree or the table has none.
    let tc = |el: El| el.freezes_at_sossi().unwrap();
    assert_eq!([tc(El::Si), tc(El::K), tc(El::Na), tc(El::Cl)], [1265, 915, 960, 400]);
    assert_eq!([tc(El::Th), tc(El::Al), tc(El::U), tc(El::Ca), tc(El::Mg), tc(El::Mn)], [1659, 1653, 1610, 1517, 1336, 1158]);
    for el in [El::Ti, El::Fe, El::Ni, El::Cr, El::P, El::S] {
        assert_eq!(el.freezes_at_sossi(), el.freezes_at(), "{el:?}");
    }
    // Sharper than the ramp it replaces: 100 K above sodium's own heat the
    // ramp has frozen 180 parts in a thousand, the step a good deal fewer.
    assert!(frozen_step(El::Na, 1060.0, step) < frozen(El::Na, 1060));
}

#[test]
fn a_ring_split_by_the_papers_step_never_freezes_more_than_it_holds() {
    let ring = cloud(1000 * EARTH, OUR_DUST, 50);
    let mut last = 0;
    for stone in [2000.0, 1700.0, 1400.0, 1250.0, 1100.0, 1000.0, 800.0, 600.0, 300.0] {
        let (rock, ice, water) = split_sossi(&ring, 754, stone, 57.0);
        for k in 0..N_EL {
            assert!(rock[k] >= 0 && ice[k] >= 0 && rock[k] + ice[k] <= ring[k], "{stone} K: {:?}", ELS[k]);
        }
        assert!(water <= weight(&ice));
        assert!(weight(&rock) >= last, "{stone} K froze less than a hotter ring");
        last = weight(&rock);
    }
    assert_eq!(weight(&split_sossi(&ring, 754, 2000.0, 57.0).0), 0, "nothing freezes at 2000 degrees");
    // Sodium, potassium and sulphur are gone from a ring at 1250 K, the
    // heat of the Earth's own precursors, and iron and silicon are half
    // there or more.
    let hot = split_sossi(&ring, 754, 1250.0, 57.0).0;
    assert!(hot[El::Na as usize] == 0 && hot[El::K as usize] == 0 && hot[El::S as usize] == 0);
    assert!(hot[El::Fe as usize] > ring[El::Fe as usize] / 2 && hot[El::Si as usize] > ring[El::Si as usize] / 2);
    // The ices are the rule's, whatever heat the stone has: in a ring the
    // rule puts at 100 degrees (and the stone as cold, far under every
    // freezing heat) the two splits are one.
    assert_eq!(split_sossi(&ring, 100, 100.0, 57.0), split(&ring, 100));
}

/// `split` as it was before the sourced disc's carbon was made its own: the
/// rule's hundredth of the carbon in the metal and tenth as tar, whatever
/// the disc. Copied unchanged; the default disc must stay this, byte for byte.
fn split_as_it_was(ring: &Stuff, heat: i64) -> (Stuff, Stuff, i64) {
    let mut rock = NOTHING;
    let mut ice = NOTHING;
    let of = |el: El| ring[el as usize];
    for el in ELS {
        rock[el as usize] = of(el) * frozen(el, heat) / 1000;
    }
    const BOUND: [(El, i64); 9] =
        [(El::Mg, 658), (El::Si, 1139), (El::Al, 889), (El::Ca, 399), (El::Ti, 668), (El::Na, 348), (El::K, 205), (El::P, 1291), (El::Fe, 43)];
    let stone = |frozen: &Stuff| BOUND.iter().map(|(el, per)| frozen[*el as usize] * per / 1000).sum::<i64>();
    rock[El::O as usize] = stone(&rock).min(of(El::O));
    let metal = frozen(El::Fe, heat);
    rock[El::C as usize] = of(El::C) / 100 * metal / 1000;
    rock[El::N as usize] = of(El::N) / 20_000 * metal / 1000;
    if heat < 230 {
        rock[El::C as usize] += of(El::C) / 10;
        rock[El::N as usize] += of(El::N) / 50;
    }
    let free_carbon = of(El::C) - of(El::C) / 10 - of(El::C) / 100;
    let with_carbon = (free_carbon / 2 * 16 / 12).min(of(El::O));
    let mut water = 0;
    if heat < 170 {
        let o = (of(El::O) - stone(ring).min(of(El::O)) - with_carbon).max(0);
        let h = (o * 2 / 16).min(of(El::H));
        ice[El::O as usize] += o;
        ice[El::H as usize] += h;
        water = o + h;
    }
    if heat < 123 {
        let n = (of(El::N) - rock[El::N as usize]) * 15 / 100;
        let h = (n * 3 / 14).min(of(El::H) - ice[El::H as usize]);
        ice[El::N as usize] += n;
        ice[El::H as usize] += h;
    }
    if heat < 40 {
        let c = of(El::C) - rock[El::C as usize];
        let o = with_carbon.min(of(El::O) - rock[El::O as usize] - ice[El::O as usize]);
        let h = (c / 2 * 4 / 12).min(of(El::H) - ice[El::H as usize]);
        ice[El::C as usize] += c;
        ice[El::O as usize] += o;
        ice[El::H as usize] += h;
    }
    (rock, ice, water)
}

#[test]
fn the_default_split_is_what_it_was_before_the_sourced_carbon() {
    for (whole, dust, spark) in [(SUN, OUR_DUST, 50), (SUN / 2, 80, 0), (2 * SUN, 259, 100), (1234 * EARTH, 149, 7)] {
        let ring = cloud(whole, dust, spark);
        for heat in (1..=1400).step_by(7).chain([39, 40, 41, 122, 123, 169, 170, 229, 230, 1250]) {
            assert_eq!(split(&ring, heat), split_as_it_was(&ring, heat), "heat {heat}, dust {dust}");
        }
    }
}

#[test]
fn the_soot_line_destroys_the_dust_carbon_carrier_by_carrier() {
    // Li et al. 2021 Table S5: half the cosmic carbon is dust, and (here)
    // 0.45 of it is carried by organics that go at 394-500 K, 0.05 by
    // amorphous carbon that goes at 1100 K.
    let kept = |t: f64| soot_kept(t, 57.0);
    assert!((kept(100.0) - 450_000_000).abs() < 100_000, "{}", kept(100.0));
    // Past the aliphatics (394 K), the aromatics (425 K) and the refractory
    // organics (500 K): "falls precipitously by more than one order of
    // magnitude when the nebular temperature reaches ~500 K" (Li, Fig. 1).
    let (cool, hot) = (kept(300.0), kept(700.0));
    assert!(hot < cool / 8 && hot > 49_000_000 && hot < 53_000_000, "{cool} -> {hot}");
    // Half the amorphous carbon is gone at its own 1100 K, none is left far above.
    assert!((kept(1100.0) - 25_000_000).abs() < 100_000, "{}", kept(1100.0));
    assert_eq!(kept(2000.0), 0);
    let mut last = i64::MAX;
    for t in (0..=1600).step_by(10) {
        let k = kept(f64::from(t));
        assert!((0..=last).contains(&k), "{t} K kept more than a cooler ring");
        last = k;
    }
}

#[test]
fn a_ring_with_the_soot_line_on_keeps_its_carbon_and_the_rules_nitrogen() {
    let ring = cloud(1000 * EARTH, OUR_DUST, 50);
    for stone in [30.0, 300.0, 450.0, 600.0, 900.0, 1100.0, 1250.0, 1500.0] {
        let (rock, ice, _) = split_sossi_with(&ring, 754, stone, 57.0, true);
        assert_eq!(rock[El::C as usize], muldiv(ring[El::C as usize], soot_kept(stone, 57.0), 1_000_000_000), "{stone} K");
        // The nitrogen is as the rule has it, whatever the carbon does.
        let (rule, ..) = split_by(&ring, 754, &|el| frozen_step(el, stone, 57.0), None);
        assert_eq!(rock[El::N as usize], rule[El::N as usize], "{stone} K");
        assert_eq!(ice[El::C as usize], 0, "no carbon ice at 754 degrees");
    }
    // A cold-born ring's carbon is the dust's, and the rest (all of it that is
    // not in the dust) freezes as ice under 40 degrees, as before.
    let (rock, ice, _) = split_sossi_with(&ring, 30, 30.0, 57.0, true);
    assert!(rock[El::C as usize] > ring[El::C as usize] * 44 / 100 && rock[El::C as usize] < ring[El::C as usize] * 46 / 100);
    assert_eq!(rock[El::C as usize] + ice[El::C as usize], ring[El::C as usize]);
    // Hotter than the soot line the dust holds a tenth of what a cool one does.
    let (hot, ..) = split_sossi_with(&ring, 754, 800.0, 57.0, true);
    let (cool, ..) = split_sossi_with(&ring, 754, 300.0, 57.0, true);
    assert!(hot[El::C as usize] * 8 < cool[El::C as usize]);
}

#[test]
fn with_the_soot_line_off_the_sourced_disc_has_the_rules_carbon() {
    // Not adopted: `SOOT_CARBON` is off, and `split_sossi` is the rule's
    // carbon (the hundredth in the metal, the tenth as tar) with the paper's
    // stone steps, as it was before the soot line was built.
    if SOOT_CARBON {
        return;
    }
    let ring = cloud(1000 * EARTH, OUR_DUST, 50);
    for (heat, stone) in [(30, 30.0), (100, 100.0), (754, 300.0), (754, 1000.0), (754, 1187.0), (754, 1500.0)] {
        let step = |el: El| frozen_step(el, stone, 57.0);
        assert_eq!(split_sossi(&ring, heat, stone, 57.0), split_by(&ring, heat, &step, None), "{heat} {stone}");
        assert_eq!(split_sossi(&ring, heat, stone, 57.0), split_sossi_with(&ring, heat, stone, 57.0, false), "{heat} {stone}");
    }
}

// ── The twelve traces: Li Be B F Co Cu Zn Zr Ag Sn Au Pb ─────────────────

#[test]
fn the_traces_come_after_the_original_twenty_three_and_nothing_moved() {
    assert_eq!((N_MAJOR, N_EL, ELS.len()), (23, 35, 35));
    for (k, el) in ELS.iter().enumerate() {
        assert_eq!(*el as usize, k, "{el:?} is out of place in ELS");
        assert_eq!(el.is_trace(), k >= N_MAJOR, "{el:?}");
    }
    // The original discriminants are what they were (hydrogen 0 ... uranium 22).
    assert_eq!([El::H as usize, El::He as usize, El::C as usize, El::O as usize, El::Fe as usize, El::Th as usize, El::U as usize], [0, 1, 2, 4, 19, 21, 22]);
    assert_eq!([El::Li as usize, El::Be as usize, El::B as usize, El::F as usize, El::Co as usize, El::Cu as usize], [23, 24, 25, 26, 27, 28]);
    assert_eq!([El::Zn as usize, El::Zr as usize, El::Ag as usize, El::Sn as usize, El::Au as usize, El::Pb as usize], [29, 30, 31, 32, 33, 34]);
    // Every element has its own name and sign.
    let names: std::collections::BTreeSet<_> = ELS.iter().map(|e| e.name()).collect();
    let signs: std::collections::BTreeSet<_> = ELS.iter().map(|e| e.sign()).collect();
    assert_eq!((names.len(), signs.len()), (N_EL, N_EL));
}

#[test]
fn the_traces_abundances_are_lodders_2003_through_the_books_own_conversion() {
    // Lodders 2003 (ApJ 591:1220) Table 2, N(El)0 atoms per 10^6 Si, and the
    // CIAAW 2024 abridged atomic weights (source notes: ore-metals.md
    // sections 1 and 4); w = N A / (N(H)0 A(H) / X0), N(H)0 = 2.431e10 and X0
    // = 0.7110, the same table's.
    const TABLE: [(El, f64, f64); 12] = [
        (El::Li, 55.47, 6.94),
        (El::Be, 0.7374, 9.0122),
        (El::B, 17.32, 10.81),
        (El::F, 841.1, 18.998),
        (El::Co, 2323.0, 58.933),
        (El::Cu, 527.0, 63.546),
        (El::Zn, 1226.0, 65.38),
        (El::Zr, 11.33, 91.222),
        (El::Ag, 0.4913, 107.87),
        (El::Sn, 3.733, 118.71),
        (El::Au, 0.1955, 196.97),
        (El::Pb, 3.258, 207.2),
    ];
    let all = 2.431e10 * 1.0080 / 0.7110;
    let mut total = 0;
    for (el, n, a) in TABLE {
        let w = n * a / all * 1e12;
        let got = el.in_ours() as f64;
        assert!((got / w - 1.0).abs() < 0.002, "{}: the book holds {got}, Lodders gives {w:.1}", el.sign());
        total += el.in_ours();
    }
    // Together 7.8 parts in a million of the cloud, on top of the original
    // elements' 1.49 in a hundred (whose sum is not changed).
    assert!((7_700_000..7_900_000).contains(&total), "{total}");
    assert_eq!(ELS[..N_MAJOR].iter().map(|e| e.in_ours()).sum::<i64>(), 14_927_500_410, "the original twenty-three's abundances are unchanged");
    // Ordered as the sun is: cobalt before zinc before copper, gold the rarest.
    assert!(El::Co.in_ours() > El::Zn.in_ours() && El::Zn.in_ours() > El::Cu.in_ours() && El::Cu.in_ours() > El::Zr.in_ours());
    assert!(ELS[N_MAJOR..].iter().all(|e| e.in_ours() >= El::Be.in_ours()));
}

#[test]
fn the_traces_freeze_at_lodders_50_per_cent_condensation_heats() {
    // Lodders 2003 Table 8, "50% TC (K)" at 1e-4 bar.
    let tc = |el: El| el.freezes_at().unwrap();
    assert_eq!([tc(El::Zr), tc(El::Be), tc(El::Co), tc(El::Li), tc(El::Au), tc(El::Cu)], [1741, 1452, 1352, 1142, 1060, 1037]);
    assert_eq!([tc(El::Ag), tc(El::B), tc(El::F), tc(El::Pb), tc(El::Zn), tc(El::Sn)], [996, 908, 734, 727, 726, 704]);
    // On the paper's disc (Sossi et al. 2022 Supplementary Table 2, refs 22,76):
    // the same heats, bar zinc's 650; it lists no Co, Cu, Ag or Au (siderophile).
    for el in ELS[N_MAJOR..].iter().filter(|e| **e != El::Zn) {
        assert_eq!(el.freezes_at_sossi(), el.freezes_at(), "{el:?}");
    }
    assert_eq!(El::Zn.freezes_at_sossi(), Some(650));
    // The original elements keep both their heats.
    assert_eq!((El::Si.freezes_at(), El::Si.freezes_at_sossi(), El::Mg.freezes_at(), El::Cl.freezes_at_sossi()), (Some(1310), Some(1265), Some(1336), Some(400)));
}

#[test]
fn a_weight_counts_the_original_twenty_three_and_the_traces_ride_beside_it() {
    for (whole, dust, spark) in [(SUN, OUR_DUST, 50), (SUN / 2, 80, 0), (2 * SUN, 259, 100), (1234 * EARTH, 149, 7)] {
        let c = cloud(whole, dust, spark);
        // The cloud is its weight of the twenty-three; the traces are on top.
        assert_eq!(weight(&c), whole);
        assert_eq!(weight(&c) + trace_weight(&c), c.iter().sum::<i64>());
        assert!(ELS[N_MAJOR..].iter().all(|e| c[*e as usize] > 0), "a trace is missing from a cloud: {c:?}");
        // 7.8 parts in a million of a cloud like ours, and more of them in a richer one.
        let per_million = trace_weight(&c) as f64 / whole as f64 * 1e6;
        assert!((per_million - 7.8 * dust as f64 / 149.0).abs() < 0.1, "{per_million} per million");
    }
    // The twenty-three, the helium and the hydrogen are what they were: the
    // traces are not in the helium's count of the heavy elements.
    let ours = cloud(SUN, OUR_DUST, 50);
    assert_eq!(ours[El::He as usize], muldiv(SUN, 248_500_000_000 + 14_927_500_410 * 17 / 10, 1_000_000_000_000));
    // A heap's weight leaves them out; its trace weight is theirs.
    let mut heap = NOTHING;
    heap[El::Fe as usize] = 7;
    heap[El::Au as usize] = 5;
    assert_eq!((weight(&heap), trace_weight(&heap)), (7, 5));
}

#[test]
fn the_traces_are_taken_shared_and_put_without_loss() {
    let mut heap = cloud(777 * EARTH, 200, 33);
    let whole = heap;
    let mut out = NOTHING;
    for (parts, of) in [(1, 3), (499, 1999), (15, 1000), (1, 2000)] {
        put(&mut out, &take(&mut heap, parts, of));
    }
    put(&mut out, &empty(&mut heap));
    for el in &ELS[N_MAJOR..] {
        assert_eq!(out[*el as usize], whole[*el as usize], "{el:?}");
    }
    assert_eq!(out, whole);
}

#[test]
fn a_ring_freezes_its_traces_by_their_heats_and_the_original_rock_is_untouched() {
    let ring = cloud(1000 * EARTH, OUR_DUST, 50);
    // On the book's ramp (whole a sixth below its heat, none a sixth above):
    // at 1250 K (the hottest ring) zirconium is whole and beryllium nine parts
    // in ten, zinc, lead, tin and fluorine nothing; at 500 K all are whole.
    let (hot, _, _) = split(&ring, 1250);
    let part = |rock: &Stuff, el: El| rock[el as usize] as f64 / ring[el as usize] as f64;
    assert!(part(&hot, El::Zr) > 0.999 && (0.9..0.93).contains(&part(&hot, El::Be)), "{} {}", part(&hot, El::Zr), part(&hot, El::Be));
    assert!(part(&hot, El::Zn) == 0.0 && part(&hot, El::Pb) == 0.0 && part(&hot, El::Sn) == 0.0 && part(&hot, El::F) == 0.0);
    let (cold, _, _) = split(&ring, 500);
    for el in &ELS[N_MAJOR..] {
        assert!(part(&cold, *el) > 0.999, "{el:?} {}", part(&cold, *el));
    }
    // On the paper's step (57 K wide) at 850 K: the elements whose heats are
    // 140 K or more above it are whole, boron (908 K) most of the way, and
    // fluorine, lead, tin and zinc (734, 727, 704, and the paper's 650) hardly any.
    let (stone, _, _) = split_sossi(&ring, 754, 850.0, 57.0);
    for el in [El::Zr, El::Be, El::Co, El::Li, El::Au, El::Cu, El::Ag] {
        assert!(part(&stone, el) > 0.99, "{el:?} {}", part(&stone, el));
    }
    assert!((0.7..0.95).contains(&part(&stone, El::B)), "boron {}", part(&stone, El::B));
    for el in [El::F, El::Pb, El::Sn, El::Zn] {
        assert!(part(&stone, el) < 0.1, "{el:?} {}", part(&stone, el));
    }
    // The traces' oxides' oxygen is not in the rock's (it would move every
    // world's); it is two parts in a hundred thousand of it.
    let (rock, _, _) = split(&ring, 754);
    let o = trace_oxygen(&rock);
    println!("a ring's rock at 754 K: oxygen {} pico-Earths, the traces' oxides would add {o} ({:.2e} of it)", rock[El::O as usize], o as f64 / rock[El::O as usize] as f64);
    assert!(o > 0 && (o as f64) < rock[El::O as usize] as f64 * 1e-4);
}
