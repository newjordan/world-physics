use super::*;

#[test]
fn at_the_making_all_the_will_is_the_makers() {
    let l = Ledger::at_the_making();
    assert_eq!(l.share(Holder::Maker), WHOLE);
    assert_eq!(l.holders().collect::<Vec<_>>(), vec![(Holder::Maker, WHOLE)]);
    assert!(l.can_change(Holder::Maker));
    assert!(!l.can_change(Holder::Other(1)), "no other hand can change the world");
}

#[test]
fn will_only_changes_hands_and_none_is_made_or_lost() {
    let mut l = Ledger::at_the_making();
    assert_eq!(l.grant(Holder::Other(1), Holder::Other(2), 5), Err("THAT MUCH WILL IS NOT YOURS TO GIVE"));
    assert_eq!(l.grant(Holder::Maker, Holder::Other(1), 250_000), Ok(()));
    assert_eq!((l.share(Holder::Maker), l.share(Holder::Other(1))), (750_000, 250_000));
    assert!(l.can_change(Holder::Other(1)));
    assert_eq!(l.grant(Holder::Other(1), Holder::Other(2), 250_001), Err("THAT MUCH WILL IS NOT YOURS TO GIVE"));
    assert_eq!(l.grant(Holder::Other(1), Holder::Maker, 250_000), Ok(()));
    assert_eq!(l, Ledger::at_the_making(), "given back, the world is as it was made");
    assert_eq!(l.whole(), WHOLE);
}

#[test]
fn a_will_is_a_cubic_kilometre_of_rock_lifted_a_kilometre() {
    assert_eq!(to_lift(Rock::Gneiss, 1_000_000_000, 1000, 1000), WILL);
    // Heavier rock, a heavier world or a higher lift costs more, in step.
    assert_eq!(to_lift(Rock::Gneiss, 1_000_000_000, 2000, 1000), 2 * WILL);
    assert_eq!(to_lift(Rock::Gneiss, 1_000_000_000, 1000, 1500), WILL * 3 / 2);
    assert!(to_lift(Rock::Ironstone, 1_000_000_000, 1000, 1000) > WILL);
    assert!(to_lift(Rock::Coal, 1_000_000_000, 1000, 1000) < WILL / 2);
    // A block of freestone a metre a side, set ten metres up a wall, is
    // far too little to count in thousandths of a will.
    assert_eq!(to_lift(Rock::Limestone, 1, 10, 1000), 0);
    // A kilometre-high range holds half a will under each cell.
    assert_eq!(in_height(1000, 1000), WILL / 2);
    assert_eq!(in_height(-50, 1000), 0);
}

#[test]
fn a_worlds_will_is_counted() {
    let g = Geology::of(4242);
    let s = Stores::of(&g);
    assert!(s.height > 0 && s.buried > 0 && s.lifted > 0 && s.worn > 0, "{s:?}");
    // The land's height today is what the deep put in less what the rain
    // took out (and what it stood at before the realm's epochs began).
    assert!(s.lifted > s.worn / 4 && s.worn > s.lifted / 20, "{s:?}");
    // The star gives the land far more in a year than the deep does.
    assert!(s.sun_year > s.deep_year * 100, "{s:?}");
    // Starmetal holds the most will of the rare things: it fell from the sky.
    assert!(rise_of(Critical::Starmetal) > rise_of(Critical::Adamant));
}

#[test]
fn the_skys_will_is_counted_from_the_same_book() {
    use crate::world::cosmos::Cosmos;
    let c = Cosmos::ours(1);
    let sky = Heavens::of(&c);
    // A star like ours: some 8.6 million million million million wills let
    // go in its falling together, and far more made by its burning since.
    assert!((4e24..2e25).contains(&(sky.fall as f64)), "fall {}", sky.fall);
    assert!(sky.burnt > sky.fall * 50 && sky.to_burn > 0, "burnt {} to burn {}", sky.burnt, sky.to_burn);
    assert_eq!(sky.bodies.len(), c.bodies.len());
    let home = sky.bodies[c.home.index];
    // A world like ours catches some two hundred million wills of light a
    // year, and its deep gives up tens of thousands.
    assert!((5e7..8e8).contains(&(home.light_year as f64)), "light {}", home.light_year);
    assert!((5e3..2e5).contains(&(home.deep_year as f64)), "deep {}", home.deep_year);
    assert!(home.going > home.making, "a world's going round holds more than its making let go");
}
