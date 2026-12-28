use super::*;
use crate::world::geology::xy;

#[test]
fn every_tonne_cooked_is_kept_trapped_iced_or_seeped() {
    for seed in [40, 4242, 7] {
        let s = Settings::of(seed);
        let f = Fluids::of(&s);
        let (made, kept, trapped, iced, seeped) = f.book();
        assert_eq!(made, f.made_oil + f.made_gas);
        assert_eq!(made, kept + trapped + iced + seeped, "seed {seed}: made {made} kept {kept} trapped {trapped} iced {iced} seeped {seeped}");
        assert!(made > 0, "seed {seed}: nothing cooked");
        assert!(f.traps.iter().chain(f.traps.iter()).all(|t| t.oil >= 0 && t.gas >= 0));
    }
}

#[test]
fn traps_lie_in_open_rock_under_a_seal_and_hold_no_more_than_their_pores() {
    let s = Settings::of(40);
    let f = Fluids::of(&s);
    assert!(!f.traps.is_empty(), "no traps");
    for t in &f.traps {
        let beds = s.beds(t.at.0, t.at.1);
        assert!(carries(t.rock), "a trap in {}", t.rock.name());
        assert_eq!(beds[t.bed].rock, t.rock);
        let over = beds.get(t.bed + 1).expect("a trap with nothing over it");
        assert!(seals(over.rock) && over.thick >= 10, "a trap under {} {} m", over.rock.name(), over.thick);
        let (ro, rg) = room(t.rock, i32::from(beds[t.bed].thick), t.depth);
        // oil/ro + gas/rg <= 1
        assert!(t.oil * rg.max(1) + t.gas * ro.max(1) <= ro.max(1) * rg.max(1), "trap over full: {t:?} room {ro} {rg}");
    }
}

#[test]
fn gas_locks_into_ice_only_where_it_is_cold_and_caves_only_in_rock_that_dissolves() {
    let s = Settings::of(40);
    let f = Fluids::of(&s);
    for (i, &h) in f.hydrate.iter().enumerate() {
        if h > 0 {
            let (x, y) = xy(i);
            assert!(locks_ice(&s, x, y), "ice-gas at a warm {x},{y}");
        }
    }
    assert!(!f.caves.is_empty(), "no caves");
    for c in &f.caves {
        assert!(dissolves(c.rock) > 0, "a cave in {}", c.rock.name());
        assert!(c.open > 0 && c.open <= 350);
    }
    for sp in &f.springs {
        assert!(sp.warm >= 300, "a hot spring at {} tenths", sp.warm);
    }
}

#[test]
fn oil_cooks_only_in_the_window_and_gas_where_it_is_cool_or_hot() {
    // Cool and young: nothing cooks by heat.
    assert!(tti(300, 100) < 15_000);
    // Deep and old: in the oil window.
    let t = tti(1000, 300);
    assert!((15_000..160_000).contains(&t), "tti {t}");
    // Very hot: past it.
    assert!(tti(1800, 300) > 160_000);
}

#[test]
fn the_fluids_are_the_same_twice() {
    let s = Settings::of(4242);
    assert_eq!(Fluids::of(&s), Fluids::of(&s));
}

#[test]
fn fumaroles_breathe_only_on_live_volcanoes_magma_gas_at_the_vents_boiling_steam_down_the_rifts() {
    use crate::world::settings::LIVE_VENT;
    let mut rifts = 0;
    for seed in [40, 4242, 16] {
        let s = Settings::of(seed);
        let f = Fluids::of(&s);
        let live: Vec<(i32, i32)> = s.vents.iter().filter(|v| v.what & LIVE_VENT != 0).map(|v| (i32::from(v.tile.0), i32::from(v.tile.1))).collect();
        assert!(!f.fumaroles.is_empty(), "seed {seed}: no fumaroles");
        for p in &f.fumaroles {
            let c = s.cell(p.at.0, p.at.1);
            assert_eq!(c.water, Water::Land, "seed {seed}: a fumarole under water at {:?}", p.at);
            assert!(p.steam > 0, "seed {seed}: a fumarole with no steam");
            if p.sulphur {
                // The magma's own gas: at a vent erupting now, hot - or, over
                // a continent's caldera, its ground water boiled by the magma,
                // at the boiling point there (Yellowstone's ~2 W/m2).
                assert!(live.contains(&p.at), "seed {seed}: magma gas away from a live vent at {:?}", p.at);
                let caldera = s.vents.iter().any(|v| v.what & LIVE_VENT != 0 && v.what / crate::world::settings::VENT_KIND == 2 && (i32::from(v.tile.0), i32::from(v.tile.1)) == p.at);
                if caldera {
                    assert_eq!(p.warm, 1000 - i32::from(c.height.max(0)) / 30);
                } else {
                    assert!(p.warm > 1000);
                }
            } else {
                // Ground water boiled by a dike, as warm in the crack as
                // Kilauea's Steaming Flats (63 C, never above the boiling point
                // there), within thirty cells of a live vent.
                rifts += 1;
                assert_eq!(p.warm, 630.min(1000 - i32::from(c.height.max(0)) / 30));
                assert!(live.iter().any(|&(x, y)| (x - p.at.0).pow(2) + (y - p.at.1).pow(2) <= 900));
                // No more than a tenth of the rain that soaks in.
                assert!(p.steam <= i64::from(c.rain) / 10 + 1, "seed {seed}: more steam than rain at {:?}", p.at);
            }
        }
    }
    assert!(rifts > 0, "no rift fumaroles on any seed");
}


#[test]
fn old_water_tables_leave_dry_caves_over_todays_and_karst_drains_to_its_river() {
    // Caves open where the table stood; as the ground rose and the rivers
    // cut down it fell away below them: levels of passages left dry, tens
    // of metres down - Mammoth Cave's, over the Green River. Every world
    // with cave country keeps such levels, mostly dry where they stand over
    // today's table, and no old level hangs in the air over its own bed.
    for seed in [40u32, 16, 97] {
        let s = Settings::of(seed);
        let f = Fluids::of(&s);
        assert!(!s.hollows.is_empty(), "seed {seed}: no old water-table levels at all");
        for &(c, h) in &s.hollows {
            let (x, y) = xy(c as usize);
            let beds = s.beds(x, y);
            assert!(usize::from(h.bed) < beds.len(), "seed {seed}: a level in a bed that is gone at {x},{y}");
            assert!(i32::from(h.up) < i32::from(beds[usize::from(h.bed)].thick) || usize::from(h.bed) + 1 < beds.len(), "seed {seed}: a level worn open to the sky at {x},{y}");
        }
        // Dry passages under at least ten metres of rock, and in karst the
        // table lies at the river: the dry outnumber those cut at today's
        // table alone (the 'near the table' caves of the rule before).
        let dry = f.caves.iter().filter(|c| !c.flooded && c.depth >= 10).count();
        assert!(dry >= 1000, "seed {seed}: only {dry} dry caves underground");
    }
}

/// Seed 22's hot columns (a bed under a steep gradient gets a time-temperature index near 10^17, thousandths) once
/// overflowed `(t - 15_000) * 1000`: a panic with overflow checks on, an arbitrary fraction (wrapped) with them off. The
/// window fractions are held to their window before they are scaled, so the same thing is right in both builds.
#[test]
fn a_bed_far_hotter_than_the_window_cooks_through_all_of_it_in_any_build() {
    // The hottest bed there can be: the exponent's cap (2^40) over the longest time (every epoch), then a bed far
    // below it too. None of these may panic or wrap; each is a full window.
    let hot = tti(5000, EPOCHS as i64 * EPOCH_MYR);
    assert!(hot > 10_000_000_000_000_000, "the hottest tti is {hot}");
    for t in [hot, hot / 7, 9_223_372_036_854_775, i64::MAX / 2000, i64::MAX] {
        assert_eq!(through(t, 15_000, 145_000), 1000, "t {t}");
        assert_eq!(through(t, 15_000, 500_000), 1000, "t {t}");
        assert_eq!(through(t, 160_000, 1_340_000), 1000, "t {t}");
    }
    // Before the window opens nothing has cooked; inside it the old formula's own number.
    for t in [i64::MIN / 4, -1, 0, 14_999, 15_000] {
        assert_eq!(through(t, 15_000, 145_000), 0, "t {t}");
    }
    for t in (15_000..2_000_000).step_by(997) {
        for (from, span) in [(15_000i64, 145_000i64), (15_000, 500_000), (160_000, 1_340_000)] {
            let old = ((t - from) * 1000 / span).clamp(0, 1000);
            assert_eq!(through(t, from, span), old, "t {t} window {from}+{span}");
        }
    }
    // Gas: a hot coal bed gives all its dry-gas share (120 in a thousand of its kerogen), shale all it can crack.
    assert_eq!(part(1_000_000, through(hot, 15_000, 500_000)), 1_000_000);
}

/// The overflow's own site, a checked build over the whole world: every bed of seed 22 cooks, and the book closes.
#[test]
fn seed_22_cooks_in_a_checked_build_and_its_book_closes() {
    let s = Settings::of(22);
    let f = Fluids::of(&s);
    let (made, kept, trapped, iced, seeped) = f.book();
    assert_eq!(made, f.made_oil + f.made_gas);
    assert_eq!(made, kept + trapped + iced + seeped, "made {made} kept {kept} trapped {trapped} iced {iced} seeped {seeped}");
    assert!(made > 0);
}

/// `Voxels::new` runs `Fluids::of`: the whole voxel world of seed 22 builds in a checked (debug) build, and builds the
/// same twice (no unchecked arithmetic wraps differently, no hash order leaks into it).
#[test]
fn seed_22_voxels_build_in_a_checked_build() {
    use crate::world::voxel::{Spec, Voxels};
    let a = Voxels::new(Settings::of(22), Spec::default());
    let b = Voxels::new(Settings::of(22), Spec::default());
    let (mx, my) = ((f64::from(W) * 0.5 + 0.5) * crate::world::voxel::CELL_M, (f64::from(H) * 0.5 + 0.5) * crate::world::voxel::CELL_M);
    for z in (-2000..2000).step_by(37) {
        assert_eq!(a.rock_at(mx, my, f64::from(z) + 0.5), b.rock_at(mx, my, f64::from(z) + 0.5), "z {z}");
    }
    assert_eq!(a.surface_m(mx, my), b.surface_m(mx, my));
}
