use super::*;

const G: f64 = 13.19;

/// Moles in `1e9` kg of sea water like Earth's (the Reference Composition of Millero et al. 2008, mol/kg of solution).
fn earth_sea() -> [i64; N_EL] {
    let mut el = [0i64; N_EL];
    for (e, m) in [(El::Na, 0.4689674), (El::K, 0.0102077), (El::Mg, 0.0528171), (El::Ca, 0.0102821), (El::Cl, 0.5458696), (El::S, 0.0282352), (El::C, 0.0019663), (El::H, 107.1189)] {
        el[e as usize] = (m * 1.0e9) as i64;
    }
    el
}

/// A cliffed shore: the sea west of `x = SHORE`, land rising east of it, all of it limestone, in one cell.
const SHORE: f64 = 10_500.0;

fn slope(x: f64, _y: f64) -> f64 {
    ((x - SHORE) * 0.4).clamp(-60.0, 80.0)
}

fn cut(soluble: &dyn Fn(f64, f64, f64) -> bool, levels: &[(f64, f64)]) -> (Vec<Passages>, Vec<Room>, Report) {
    let strength = |_: f64, _: f64, _: f64| 16.0e6;
    let rock = |_: f64, _: f64, _: f64| Rock::Limestone;
    let rain = |_: (i32, i32)| 0.5;
    let shore = Shore { ground: &slope, soluble, strength_pa: &strength, rock: &rock, recharge_m: &rain };
    let stands: Vec<Stand> = levels.iter().map(|&(level_m, years)| Stand { cell: (10, 10), level_m, years }).collect();
    open(Vec::new(), &shore, &stands, 0.05, G)
}

#[test]
fn rain_through_soil_air_meets_the_sea_and_eats_calcite_but_a_bare_world_may_not() {
    for p in [2.49e-4, 1.0e-3, 3.0e-3, 1.0e-2, 3.0e-2] {
        eprintln!("pCO2 {p:.2e}: {:?}", mixing(&earth_sea(), p));
    }
    let soil = mixing(&earth_sea(), 1.0e-2);
    assert!(soil.fresh_ca > 1.0 && soil.sea_si > 0.0, "{soil:?}");
    assert!(soil.capacity > 0.0 && soil.capacity < soil.fresh_ca, "{soil:?}");
    assert!(mixing(&earth_sea(), 2.49e-4).capacity <= soil.capacity);
}

#[test]
fn chambers_sit_at_their_seas_level_with_rock_over_them_and_are_wide_and_low() {
    let (caves, rooms, report) = cut(&|_, _, _| true, &[(0.0, 100_000.0), (25.0, 100_000.0)]);
    assert!(report.rooms > 0 && report.dry > 0 && report.wading > 0, "{report:?}");
    for r in &rooms {
        let level = if r.floor[2] > 5.0 { 25.0 } else { 0.0 };
        assert!(r.floor[2] <= level && r.floor[2] + r.height >= level, "{r:?}");
        assert!(r.span >= 4.0 * r.height && r.span <= SPAN_M.1, "{r:?}");
        let roof = r.floor[2] + r.height;
        assert!(slope(r.floor[0] - r.span / 2.0, r.floor[1]) - roof >= COVER_MIN_M, "{r:?}");
        assert!(caves[r.cave].segs.iter().all(|g| g.table == 0.0));
    }
    assert!(report.opened_m3 <= 2.0 * report.budget_m3, "{report:?}");
    assert!(caves.iter().all(|p| p.standing_from == 0));
}

#[test]
fn no_limestone_no_chambers_and_a_short_stand_eats_less() {
    let (_, rooms, report) = cut(&|_, _, _| false, &[(0.0, 100_000.0)]);
    assert!(rooms.is_empty() && report.soluble == 0);
    let long = cut(&|_, _, _| true, &[(0.0, 100_000.0)]).2;
    let short = cut(&|_, _, _| true, &[(0.0, 5_000.0)]).2;
    assert!(short.opened_m3 < long.opened_m3, "{short:?} {long:?}");
}

#[test]
fn the_shape_drawn_holds_what_it_is_sized_for() {
    let ground = |_: f64, _: f64| 100.0;
    let soluble = |_: f64, _: f64, _: f64| true;
    let strength = |_: f64, _: f64, _: f64| 16.0e6;
    let rock = |_: f64, _: f64, _: f64| Rock::Limestone;
    let rain = |_: (i32, i32)| 0.5;
    let shore = Shore { ground: &ground, soluble: &soluble, strength_pa: &strength, rock: &rock, recharge_m: &rain };
    for span in [14.0, 40.0, 80.0] {
        let tall = tall_of(span);
        let share = void_m3(&carve(&shore, 100.0, 100.0, -3.0, span, tall)) / (span * span * tall);
        assert!(share > 0.8 * FILL && share < 1.4 * FILL, "span {span}: {share}");
    }
}

#[test]
fn the_geology_records_todays_stand_and_the_low_one() {
    let s = Settings::of(22);
    let st = sea_stands(&s);
    assert!(st.iter().any(|t| t.level_m == 0.0));
    assert!(st.iter().all(|t| t.years >= 0.0));
    eprintln!(
        "stands: today {}, low {}, raised {}",
        st.iter().filter(|t| t.level_m == 0.0).count(),
        st.iter().filter(|t| t.level_m < 0.0).count(),
        st.iter().filter(|t| t.level_m > 0.0).count()
    );
}

/// The seed's own sea against its own air, when its chemistry has been baked.
#[test]
fn the_realms_own_mix() {
    use crate::world::makeup::{bake_path_og, Bake, Makeup};
    let Some(bake) = std::fs::read(bake_path_og(22, 8)).ok().and_then(|b| Bake::from_bytes(&b)) else { return };
    let mk = Makeup::of_bake(bake);
    if let Some(sea) = mk.chem.sea.as_ref() {
        let m = mixing(&sea.el, 252.0e-6 / 1.01325);
        eprintln!("realm: {m:?}; Ca {} DIC {} mmol/kg", sea.ca_mmol, sea.dic_mmol);
        assert!(m.capacity >= 0.0 && m.capacity < m.fresh_ca, "{m:?}");
    }
}
