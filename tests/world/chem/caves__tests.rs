use super::*;

// Where the numbers come from (source notes: karst-realm.md, karst-palmer-dreybrodt.md, speleothems.md): the laws are
// karst.rs's; the realm-scale rules are this module's judgments, each at its field in `Set`. Tests assert what a source
// states (a direction, an identity of the mass balance, a range a source prints) or what the book must hold; a benchmark that
// misses prints the miss and asserts nothing about it.
//
// Run: cd target/planet-cache/geolab && CARGO_TARGET_DIR=target/planet-cache/geolab-target-karst cargo test --offline --release --lib chem::caves
//      -- --nocapture

const T10: f64 = 283.15;
const AREA: f64 = 1.0e6;

fn set() -> Set {
    Set::default()
}

/// The cave's air has the free air's CO2 (`P_AIR`), the soil `p_soil`.
const P_AIR: f64 = 4.0e-4;

fn climate(set: &Set, t_k: f64, p_soil: f64, runoff: f64) -> Climate {
    Climate::new(set, t_k, p_soil, P_AIR, runoff)
}

fn tpl(set: &Set, cl: &Climate, head_m: f64, flow_m: f64, cin: f64) -> Option<Arc<Template>> {
    Cache::new().get(set, &key_of(cl.t_k, cl.p_soil_atm, cl.runoff_m_yr, head_m, flow_m, AREA, cin))
}

fn host(th: f64, y0: f64, y1: f64) -> HostEp {
    HostEp { id: (0, 0), z_bot1_m: 100.0, surf1_m: 100.0 + th, y0_m: y0, y1_m: y1, th1_m: th, flow_m: 1000.0, depth_cap_m: None, avail_mol: i64::MAX / 4 }
}

fn site(head: f64) -> Site {
    Site { head_m: head, area_m2: AREA, c_in_frac: 0.0, recharge_m_yr: None }
}

fn epoch(years: f64, t0: f64, index: usize) -> Epoch {
    Epoch { years, t0_yr: t0, index }
}

// ---------------------------------------------------------------------------
// The template: a sheet to capture, then the column's water through it
// ---------------------------------------------------------------------------

#[test]
fn a_sheet_runs_to_capture_and_its_water_is_the_columns() {
    let s = set();
    let cl = climate(&s, T10, 1.0e-2, 0.3);
    let tp = tpl(&s, &cl, 100.0, 1000.0, 0.0).expect("the sheet captures");
    assert!(tp.t_cap_yr > 0.0 && tp.t_cap_yr.is_finite());
    // Q_rec is the column's rain: runoff x area
    let q = 0.3 * AREA * 1.0e6 / YEAR_S;
    assert!((tp.q_rec - q).abs() < 1e-6 * q);
    // after capture the dissolved moles go as the mass balance Q ceq (u_in - u_exit) says, once the rate has settled
    let (_, m1) = tp.post(1.0e6);
    let (_, m2) = tp.post(2.0e6);
    let per_yr = (m2 - m1) / 1.0e6;
    let bal = tp.q_rec * tp.ceq * ((1.0 - tp.c_in / tp.ceq) - tp.u_exit) * YEAR_S;
    println!("[caves] sheet 10 C, soil 0.01 atm, runoff 0.3, head 100 m, L 1 km: ceq {:.3e} mol/cm3, capture after {:.3e} yr (aperture {:.1} cm, {:.2e} mol by then), {:.3e} mol/yr after (balance {:.3e}), spring {:.3} of saturation", tp.ceq, tp.t_cap_yr, tp.a_cap_cm, tp.m_pre_mol, per_yr, bal, exit_saturation(&tp));
    assert!((per_yr - bal).abs() < 0.02 * bal, "the template's moles are the water's gain: {per_yr:e} against {bal:e}");
    let mut last = (0.0, 0.0);
    for t in [1.0e2, 1.0e3, 1.0e4, 1.0e5, 1.0e6, 1.0e7] {
        let (a, m) = tp.post(t);
        assert!(a >= last.0 && m >= last.1, "the aperture and the dissolved moles only grow");
        last = (a, m);
    }
}

#[test]
fn capture_comes_sooner_with_head_and_co2_and_later_with_length_and_saturated_water() {
    // Palmer 1991 (abstract; karst-palmer-dreybrodt.md 2.1): the time "varies directly with flow distance and temperature and
    // inversely with initial fracture width, discharge, gradient, and PCO2"; the book (section 3.1.3): a higher c0 lengthens it.
    // Directions only.
    let s = set();
    let cl = climate(&s, T10, 1.0e-2, 0.3);
    let base = tpl(&s, &cl, 100.0, 1000.0, 0.0).expect("base").t_cap_yr;
    let steeper = tpl(&s, &cl, 200.0, 1000.0, 0.0).expect("head").t_cap_yr;
    let longer = tpl(&s, &cl, 100.0, 2000.0, 0.0).expect("length").t_cap_yr;
    let saturated = tpl(&s, &cl, 100.0, 1000.0, 0.5).expect("saturated").t_cap_yr;
    let richer = tpl(&s, &climate(&s, T10, 5.0e-2, 0.3), 100.0, 1000.0, 0.0).expect("co2").t_cap_yr;
    println!("[caves] capture: base {base:.3e}; head x2 {steeper:.3e}; L x2 {longer:.3e} (exponent {:.2}); c_in 0.5 ceq {saturated:.3e}; soil 0.05 atm {richer:.3e}", (longer / base).log2());
    assert!(steeper < base && longer > base && saturated > base && richer < base);
}

#[test]
fn a_frozen_or_flat_column_has_no_level() {
    let s = set();
    let cl = climate(&s, T10, 1.0e-2, 0.3);
    // a column with no relief has no head: no level (head under MIN_HEAD_M in `advance`)
    let mut cache = Cache::new();
    let mut levels = Vec::new();
    let out = advance(&s, &mut cache, &cl, &site(0.1), &[host(100.0, 15.0, 15.0)], &mut levels, &epoch(2.0e7, 0.0, 0));
    assert!(levels.is_empty() && out.new_levels == 0);
    // groundwater frozen
    let cold = climate(&s, 268.0, 1.0e-2, 0.3);
    let out = advance(&s, &mut cache, &cold, &site(100.0), &[host(100.0, 15.0, 15.0)], &mut levels, &epoch(2.0e7, 0.0, 0));
    assert!(levels.is_empty() && out.new_levels == 0);
}

// ---------------------------------------------------------------------------
// The levels
// ---------------------------------------------------------------------------

#[test]
fn a_water_table_that_stands_makes_one_level_that_drains_the_columns_water() {
    let s = set();
    let cl = climate(&s, T10, 1.0e-2, 0.3);
    let mut cache = Cache::new();
    let mut levels: Vec<Level> = Vec::new();
    let tp = tpl(&s, &cl, 100.0, 1000.0, 0.0).expect("template");
    let t = 2.0e7;
    let out = advance(&s, &mut cache, &cl, &site(100.0), &[host(100.0, 15.0, 15.0)], &mut levels, &epoch(t, 0.0, 0));
    assert_eq!(out.new_levels, 1, "one stand, one level");
    let l = &levels[0];
    assert!((l.y_floor_m - 10.0).abs() < 1e-9, "the floor is `phreatic_m` under the table");
    // the table stands in the passage's room: it stands over the floor and the passage has widened to meet it
    assert!(matches!(l.state, Hydro::WaterTable | Hydro::Flooded), "the passage widened until its roof met the table");
    assert!((l.aperture_cm - 500.0).abs() < 1e-9, "aperture {} cm: the table's 5 m over the floor", l.aperture_cm);
    // it dissolved what the template says of a drain for the years after capture, plus the run to capture
    let want = tp.m_pre_mol + tp.post(t - tp.t_cap_yr).1;
    println!("[caves] one stand: dissolved {} mol; template {:.4e}; drain {:.3e} yr of {t:.1e}", l.dissolved_mol, want, out.drain_years);
    assert!((l.dissolved_mol as f64 - want).abs() < 1e-6 * want + 2.0);
    assert!((out.drain_years - (t - tp.t_cap_yr)).abs() < 1.0);
    assert_eq!(i128::from(out.dissolved[0]), l.dissolved_mol);
    assert_eq!(l.dry_years, 0.0);
    assert!(l.dry_since_yr.is_none());
}

#[test]
fn a_falling_table_leaves_a_staircase_of_dry_levels_that_decorate_and_date_the_fall() {
    let s = set();
    let cl = climate(&s, T10, 1.0e-2, 0.3);
    let mut cache = Cache::new();
    let mut levels: Vec<Level> = Vec::new();
    // 100 m of fall in 20 Myr: 5 m/Myr
    let out = advance(&s, &mut cache, &cl, &site(100.0), &[host(100.0, 105.0, 5.0)], &mut levels, &epoch(2.0e7, 0.0, 0));
    println!("[caves] 100 m of fall in 20 Myr: {} levels, {} failed stands, deposited {:?} mol, dissolved {:?} mol", levels.len(), out.failed_stands, out.deposited, out.dissolved);
    assert_eq!(levels.len(), 10, "stand_m = 10 m: ten treads");
    // every level but the last stand ended before the epoch did: dry, with a date; the youngest drying is the lowest
    let dry: Vec<&Level> = levels.iter().filter(|l| l.state == Hydro::Dry).collect();
    assert_eq!(dry.len(), 9);
    let mut by_floor: Vec<&Level> = levels.iter().collect();
    by_floor.sort_by(|a, b| b.y_floor_m.partial_cmp(&a.y_floor_m).expect("floors are numbers"));
    for w in by_floor.windows(2) {
        if let (Some(a), Some(b)) = (w[0].dry_since_yr, w[1].dry_since_yr) {
            assert!(b > a, "the cave levels decrease in age downward (Palmer 2002 p. 50-51)");
        }
        assert!(w[0].y_floor_m > w[1].y_floor_m);
    }
    assert!(dry.iter().all(|l| l.dry_years > 0.0 && l.first_dry_yr.is_some()));
    // the dry levels decorate, the flooded one does not
    assert!(dry.iter().all(|l| l.deposited_mol > 0), "a dry passage lays speleothem");
    assert_eq!(i128::from(out.deposited.iter().sum::<i64>()), levels.iter().map(|l| l.deposited_mol).sum::<i128>());
    // the lowest level is the one the table stands at
    let wet = levels.iter().find(|l| l.state != Hydro::Dry).expect("the last stand is wet");
    assert!(levels.iter().all(|l| l.y_floor_m >= wet.y_floor_m));
}

#[test]
fn a_table_that_falls_faster_than_a_capture_leaves_no_water_table_cave() {
    // the dwell rule: stand_m / v must exceed the capture time
    let s = set();
    let cl = climate(&s, T10, 1.0e-2, 0.3);
    let tc = tpl(&s, &cl, 100.0, 1000.0, 0.0).expect("template").t_cap_yr;
    let v_crit = s.stand_m / tc * 1.0e6;
    println!("[caves] the critical fall: stand {} m over a capture of {tc:.3e} yr = {v_crit:.1} m/Myr", s.stand_m);
    for (v, forms) in [(0.5 * v_crit, true), (2.0 * v_crit, false)] {
        let mut cache = Cache::new();
        let mut levels: Vec<Level> = Vec::new();
        let t = 2.0e7;
        let fall = v * 1.0e-6 * t;
        let out = advance(&s, &mut cache, &cl, &site(100.0), &[host(5000.0, fall + 5.0, 5.0)], &mut levels, &epoch(t, 0.0, 0));
        println!("[caves]   {v:.1} m/Myr: {} levels, {} failed", levels.len(), out.failed_stands);
        assert_eq!(!levels.is_empty(), forms, "at {v} m/Myr");
        if !forms {
            assert!(out.failed_stands > 0);
        }
    }
}

#[test]
fn a_table_that_rises_floods_a_dry_level_again() {
    let s = set();
    let cl = climate(&s, T10, 1.0e-2, 0.3);
    let mut cache = Cache::new();
    let mut levels: Vec<Level> = Vec::new();
    advance(&s, &mut cache, &cl, &site(100.0), &[host(100.0, 15.0, 15.0)], &mut levels, &epoch(2.0e7, 0.0, 0));
    // the table falls under it in 20 kyr, less than a capture takes: no new level, the old one dries
    advance(&s, &mut cache, &cl, &site(100.0), &[host(100.0, 15.0, 2.0)], &mut levels, &epoch(2.0e4, 2.0e7, 1));
    assert_eq!(levels.len(), 1);
    let l = levels[0].clone();
    assert_eq!(l.state, Hydro::Dry);
    let dry_at = l.dry_since_yr.expect("it dried");
    assert!(dry_at > 2.0e7 && dry_at < 2.0e7 + 2.0e4);
    // and rises over its roof
    let before = l.dissolved_mol;
    advance(&s, &mut cache, &cl, &site(100.0), &[host(100.0, 2.0, 60.0)], &mut levels, &epoch(2.0e7, 2.0e7 + 2.0e4, 2));
    assert_eq!(levels.len(), 1);
    let l2 = &levels[0];
    println!("[caves] re-flooded: {:?}, aperture {:.0} cm, dissolved {} -> {}", l2.state, l2.aperture_cm, before, l2.dissolved_mol);
    assert_eq!(l2.state, Hydro::Flooded);
    assert_eq!(l2.reflooded, 1);
    assert!(l2.dissolved_mol > before, "a flooded passage is the drain again");
    assert!(l2.dry_since_yr.is_none());
}

#[test]
fn the_host_caps_what_its_passages_dissolve_and_lay() {
    let s = set();
    let cl = climate(&s, T10, 1.0e-2, 0.3);
    let mut cache = Cache::new();
    let mut levels: Vec<Level> = Vec::new();
    let mut h = host(100.0, 105.0, 5.0);
    h.avail_mol = 1_000_000;
    let out = advance(&s, &mut cache, &cl, &site(100.0), &[h], &mut levels, &epoch(2.0e7, 0.0, 0));
    let total = out.dissolved[0] + out.deposited[0];
    println!("[caves] host with 1e6 mol: dissolved {} laid {}", out.dissolved[0], out.deposited[0]);
    assert!(total <= 1_000_000 && out.dissolved[0] > 0);
}

#[test]
fn stripping_to_a_passages_roof_unroofs_it_and_a_missing_host_takes_its_levels() {
    let s = set();
    let cl = climate(&s, T10, 1.0e-2, 0.3);
    let mut cache = Cache::new();
    let mut levels: Vec<Level> = Vec::new();
    advance(&s, &mut cache, &cl, &site(100.0), &[host(100.0, 15.0, 15.0)], &mut levels, &epoch(2.0e7, 0.0, 0));
    assert_eq!(levels.len(), 1);
    let roof = levels[0].y_floor_m + levels[0].aperture_cm / 100.0;
    // the host is stripped below the roof
    // (the table under the host's reach, so that no new level takes its place)
    let out = advance(&s, &mut cache, &cl, &site(100.0), &[host(roof - 1.0, 0.2, 0.2)], &mut levels, &epoch(2.0e7, 2.0e7, 1));
    assert_eq!(out.destroyed, 1);
    assert!(levels.is_empty());
    // a host that is gone
    advance(&s, &mut cache, &cl, &site(100.0), &[host(100.0, 15.0, 15.0)], &mut levels, &epoch(2.0e7, 4.0e7, 2));
    assert_eq!(levels.len(), 1);
    let mut other = host(100.0, 15.0, 15.0);
    other.id = (3, 0);
    let out = advance(&s, &mut cache, &cl, &site(100.0), &[other], &mut levels, &epoch(2.0e7, 6.0e7, 3));
    assert!(out.destroyed == 1 && levels.iter().all(|l| l.host == (3, 0)));
}

#[test]
fn marble_caves_stay_within_fifty_metres_of_the_surface() {
    // Faulkner 2006 p. 11, 2007 p. 195-196: every passage within 50 m of the overlying surface
    let s = set();
    let cl = climate(&s, T10, 1.0e-2, 0.3);
    let mut cache = Cache::new();
    let mut deep: Vec<Level> = Vec::new();
    let mut m = host(300.0, 295.0, 205.0);
    m.depth_cap_m = Some(50.0);
    advance(&s, &mut cache, &cl, &site(100.0), &[m], &mut deep, &epoch(2.0e7, 0.0, 0));
    println!("[caves] marble: {} levels, floors over the sea {:?}", deep.len(), deep.iter().map(|l| l.z_floor_m.round()).collect::<Vec<_>>());
    assert!(!deep.is_empty() && deep.iter().all(|l| m.surf1_m - l.z_floor_m <= 50.0 + 1e-9));
    let mut open = Vec::new();
    m.depth_cap_m = None;
    advance(&s, &mut cache, &cl, &site(100.0), &[m], &mut open, &epoch(2.0e7, 0.0, 0));
    assert!(open.len() > deep.len());
}

// ---------------------------------------------------------------------------
// Benchmarks
// ---------------------------------------------------------------------------

#[test]
fn benchmark_karst_denudation_against_runoff_and_the_saturation() {
    // The mass balance of the water that leaves the sheet: D = runoff x c_out x V_m (Klimchouk 2002 p. 89: "the amount of rock
    // dissolved per unit area of a basin per unit time"; the soil's share, runoff x c_in x V_m, is what the realm's soil weathering
    // takes, the sheet's what the passages add), against the sources' figures: limestone karsts "1 - 100 mm/Ka" (Klimchouk 2002
    // p. 89; mm/ka = m/Myr), and Cucchi et al. 1996's 0.015 +- 0.01 mm/yr at Trieste, 1350 mm/yr rain, which Dreybrodt & Kaufmann
    // 2007 p. 366 say needs c = 0.5 ceq. Palmer's 0.75-0.95 (2002 p. 48-49) is the saturation of the water ARRIVING at a cave
    // through soil: the c_in column.
    let s = set();
    println!("[bench] karst denudation, a sheet at 10 C: soil pCO2, ceq, runoff, c_in (arriving), the spring's saturation, the sheet's D, the total soil + sheet D (m/Myr)");
    let (mut inside, mut n) = (0, 0);
    for p in [4.0e-4, 1.0e-2, 5.0e-2] {
        for runoff in [0.05, 0.3, 1.612] {
            for cin in [0.0, 0.5, 0.85] {
                let cl = climate(&s, T10, p, runoff);
                let tp = tpl(&s, &cl, 100.0, 1000.0, cin).expect("template");
                let d = denudation_m_myr(&tp, AREA);
                let sat = exit_saturation(&tp);
                // m/Myr: mol/cm3 -> mol/m3 (1e6), x V_m (cm3/mol -> m3/mol 1e-6), x runoff (m/yr), x 1e6 yr/Myr
                let per = |frac: f64| runoff * frac * tp.ceq * 1.0e6 * karst::V_CALCITE * 1.0e-6 * 1.0e6;
                let total = per(sat);
                assert!((d + per(cin) - total).abs() < 1.0e-6 * total + 1.0e-12, "the sheet's and the soil's shares are the water's: {d} + {} against {total}", per(cin));
                let ok = (1.0..=100.0).contains(&total);
                println!(
                    "[bench]   {p:.0e} atm, ceq {:.3} mmol/L, runoff {runoff:5.3}, c_in {cin:.2}: spring {sat:.3}, sheet {d:8.3}, total {total:8.3} m/Myr {}",
                    tp.ceq * 1.0e6,
                    if ok { "inside 1-100" } else { "OUTSIDE 1-100" }
                );
                n += 1;
                inside += usize::from(ok);
            }
        }
    }
    println!("[bench] {inside} of {n} totals inside Klimchouk's 1-100 m/Myr (the lifeless air's 4e-4 atm sits at the low end: a living soil has 0.01-0.05)");
    // Trieste: the bare-rock number
    let ceq20 = karst::ceq_open(293.15, 3.5e-4);
    let d_trieste = 1.35 * 0.5 * ceq20 * 1.0e6 * karst::V_CALCITE * 1.0e-6 * 1.0e6;
    println!("[bench] Trieste: 1.35 m/yr x 0.5 ceq ({:.3} mmol/L open, 20 C, 350 ppm): {d_trieste:.1} m/Myr against 15 +- 10 measured", ceq20 * 1.0e6);
}

#[test]
fn benchmark_cave_levels_against_mammoth_cave() {
    // Granger, Fabel & Palmer 2001 (abstract), Palmer 2018 (abstract), Palmer 2002 p. 55 (karst-realm.md 1): the Green River's water
    // table: a static period ~1.6 Ma that made passages "at or near 168 m", an abrupt 15 m drop at ~1.3 Ma, passages at ~153 m
    // since; Pleistocene incision ~30 m/Myr; "the development of each passage level required at least 10^5 years" and the major
    // passages have diameters "about 5-10 m". (The length of the ~1.6 Ma stand is not stated: 1.6 -> 1.3 Ma, the longest it can
    // be, is run.) The run is the table's own history, in the rock's frame, with Palmer's own
    // conditions (p. 47-48: 10 C, 1 km, soil pCO2 0.01-0.05 atm, gradient 0.02: head 20 m); the runoff is the realm's Mild sky's
    // 0.3 m/yr (judgment).
    let s = set();
    for p_soil in [1.0e-2, 5.0e-2] {
        let cl = climate(&s, T10, p_soil, 0.3);
        let mut cache = Cache::new();
        let mut levels: Vec<Level> = Vec::new();
        let tp = tpl(&s, &cl, 20.0, 1000.0, 0.0).expect("template");
        // 1.6 -> 1.3 Ma: the table stands at 168 m (the host's frame: its bottom at 100 m)
        let mut h = host(200.0, 73.0, 73.0);
        advance(&s, &mut cache, &cl, &site(20.0), &[h], &mut levels, &epoch(0.3e6, 0.0, 0));
        // 1.3 Ma: the abrupt 15 m drop (a thousand years of it)
        h.y0_m = 73.0;
        h.y1_m = 58.0;
        advance(&s, &mut cache, &cl, &site(20.0), &[h], &mut levels, &epoch(1.0e3, 0.3e6, 1));
        // 1.3 Ma -> now: the table stands at 153 m
        h.y0_m = 58.0;
        h.y1_m = 58.0;
        advance(&s, &mut cache, &cl, &site(20.0), &[h], &mut levels, &epoch(1.3e6, 0.3e6 + 1.0e3, 2));
        println!("[bench] Mammoth, soil {p_soil:.0e} atm, head 20 m: capture {:.3e} yr, critical fall {:.1} m/Myr (stand {} m / capture) against the Pleistocene ~30 m/Myr", tp.t_cap_yr, s.stand_m / tp.t_cap_yr * 1.0e6, s.stand_m);
        println!("[bench]   levels formed {} (observed: two, at ~168 and ~153 m)", levels.len());
        for l in &levels {
            let elev = 100.0 + l.y_floor_m;
            println!(
                "[bench]   level floor {:.0} m (its stand's table {:.0} m), {:?}, aperture {:.1} m (observed 5-10 m), drain {:.2e} yr (observed: development >= 1e5), dry since {:?} Ma",
                elev,
                elev + s.phreatic_m,
                l.state,
                l.aperture_cm / 100.0,
                l.active_years,
                l.dry_since_yr.map(|y| 1.6 - y * 1.0e-6)
            );
        }
        // the spacing is the input's; what the model decides is whether a level forms at each stand, and its pace
        if levels.len() == 2 {
            let (a, b) = (&levels[0], &levels[1]);
            assert!(a.state == Hydro::Dry && b.state != Hydro::Dry);
            assert!(a.y_floor_m > b.y_floor_m, "the older level is the higher");
            println!("[bench]   spacing {:.1} m (observed 15 m)", a.y_floor_m - b.y_floor_m);
        } else {
            println!("[bench]   MISS: {} levels, observed two", levels.len());
        }
        // time to a 5 m aperture after capture, against "at least 1e5 yr"
        let mut t5 = f64::NAN;
        for k in 0..400 {
            let t = 100.0 * 1.05f64.powi(k);
            if tp.post(t).0 >= 500.0 {
                t5 = t;
                break;
            }
        }
        println!("[bench]   capture + {t5:.2e} yr to a 5 m aperture = {:.2e} yr (observed development of a level: >= 1e5 yr)", tp.t_cap_yr + t5);
    }
}


// ---------------------------------------------------------------------------
// THE PRESENT'S CLOCK (`clock.rs`): the last epoch's water table in two pieces
// ---------------------------------------------------------------------------

#[test]
fn the_present_window_resolves_the_last_stands_of_a_long_fall() {
    // Granger et al. 2001 (abstract, karst-realm.md 1.2): Pleistocene incision of ~30 m/Myr at Mammoth Cave. In one 20 Myr piece a 600 m fall
    // is cut into at most 12 stands of 1.7 Myr, so the youngest dry level is at least that old at the end; the last window of 1 Myr is its own
    // piece and has stands of its own.
    let s = set();
    let cl = climate(&s, T10, 5.0e-2, 0.3);
    let t = 2.0e7;
    let tbl = |f: f64| 605.0 - 600.0 * f;
    let run = |pieces: &[(f64, f64)]| {
        let mut cache = Cache::new();
        let mut levels: Vec<Level> = Vec::new();
        let (mut new, mut failed) = (0u32, 0u32);
        for &(fa, fb) in pieces {
            let h = HostEp { y0_m: tbl(fa), y1_m: tbl(fb), ..host(5000.0, 0.0, 0.0) };
            let out = advance(&s, &mut cache, &cl, &site(100.0), &[h], &mut levels, &epoch(t * (fb - fa), t * fa, 0));
            new += out.new_levels;
            failed += out.failed_stands;
        }
        (levels, new, failed)
    };
    let age_of_youngest_dry = |levels: &[Level]| levels.iter().filter(|l| l.state == Hydro::Dry).filter_map(|l| l.dry_since_yr).map(|y| (t - y) * 1.0e-6).fold(f64::INFINITY, f64::min);
    let (one, n1, f1) = run(&[(0.0, 1.0)]);
    let (two, n2, f2) = run(&[(0.0, 0.95), (0.95, 1.0)]);
    let (a1, a2) = (age_of_youngest_dry(&one), age_of_youngest_dry(&two));
    println!("[clock] 600 m in 20 Myr: one piece {} levels ({n1} made, {f1} stands too short), youngest dry {a1:.2} Myr; two pieces {} levels ({n2}, {f2}), youngest dry {a2:.2} Myr", one.len(), two.len());
    assert!(one.len() > 0 && two.len() > 0, "a 30 m/Myr fall leaves levels");
    assert!(a1 >= 20.0 / 12.0 - 1.0e-6, "one piece: no stand shorter than T / 12");
    assert!(a2 < a1 && a2 <= 1.0 + 1.0e-6, "two pieces: the youngest dry level left the table within the last window ({a2} against {a1} Myr)");
    // the treads are the table's: the levels stand under one another in the order of their drying, as ever
    let mut by_floor: Vec<&Level> = two.iter().collect();
    by_floor.sort_by(|a, b| b.y_floor_m.partial_cmp(&a.y_floor_m).expect("floors are numbers"));
    for w in by_floor.windows(2) {
        if let (Some(a), Some(b)) = (w[0].dry_since_yr, w[1].dry_since_yr) {
            assert!(b >= a, "the levels decrease in age downward");
        }
    }
    // the passages carry the year their stand began
    assert!(two.iter().all(|l| l.born_yr >= 0.0 && l.born_yr <= t));
}

#[test]
fn one_piece_over_the_whole_epoch_is_the_old_arithmetic_and_two_pieces_hold_what_one_does() {
    // a piece (0, 1) is the epoch: the same levels and moles as before the clock; two pieces of the same straight path move about the
    // same calcite (the template's years are the same years)
    let s = set();
    let cl = climate(&s, T10, 1.0e-2, 0.3);
    let t = 2.0e7;
    let tbl = |f: f64| 105.0 - 100.0 * f;
    let run = |pieces: &[(f64, f64)]| {
        let mut cache = Cache::new();
        let mut levels: Vec<Level> = Vec::new();
        let mut diss = 0i64;
        for &(fa, fb) in pieces {
            let h = HostEp { y0_m: tbl(fa), y1_m: tbl(fb), ..host(100.0, 0.0, 0.0) };
            let out = advance(&s, &mut cache, &cl, &site(100.0), &[h], &mut levels, &epoch(t * (fb - fa), t * fa, 0));
            diss += out.dissolved.iter().sum::<i64>();
        }
        (levels, diss)
    };
    let (whole, d0) = run(&[(0.0, 1.0)]);
    let mut cache = Cache::new();
    let mut levels: Vec<Level> = Vec::new();
    let out = advance(&s, &mut cache, &cl, &site(100.0), &[host(100.0, 105.0, 5.0)], &mut levels, &epoch(t, 0.0, 0));
    assert_eq!(levels, whole, "a single piece over the whole epoch is the epoch");
    assert_eq!(out.dissolved.iter().sum::<i64>(), d0);
    let (cut, d1) = run(&[(0.0, 0.95), (0.95, 1.0)]);
    println!("[clock] 100 m in 20 Myr: whole {} levels, {:.3e} mol dissolved; cut {} levels, {:.3e} mol", whole.len(), d0 as f64, cut.len(), d1 as f64);
    assert!((whole.len() as i64 - cut.len() as i64).abs() <= 2);
    assert!(d1 as f64 > 0.5 * d0 as f64 && (d1 as f64) < 1.5 * d0 as f64, "the same water through the same passages: {d1} against {d0}");
}
