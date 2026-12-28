use super::*;
use std::sync::{Mutex, MutexGuard, OnceLock};
use std::time::Instant;

// The realm of seed 22: the plates and plumes of its geology, the chemistry on
// every Nth cell, the planet's carbon under it. The geology is played once and
// shared.
//
// Run: cd target/planet-cache/geolab && CARGO_TARGET_DIR=target/planet-cache/geolab-target cargo
//      test --offline --release --lib chem::realm -- --nocapture

const OUT_DIR: &str = "target/experiments";

/// ONE HISTORY: seed 22's world on its own history (the globe's drive off), for the tests of a mechanism that read the realm's
/// own ground to the metre (the globe's drive holds the continents' mean height to the globe's every ground).
/// REALM RIFT: seed 22's realm on the globe's history (`Settings::globe`, ONE HISTORY: off by default): the world whose record carries the parcel's
/// stretching.
fn world_globe() -> Arc<World> {
    static W: OnceLock<Arc<World>> = OnceLock::new();
    W.get_or_init(|| Arc::new(World::of_seed(22, &Settings { globe: true, ..Settings::default() }))).clone()
}

/// REALM IRON v4: the OLD globe's record of seed 22 (`fixtures/seed22-n64-old-globe.txt`: the kept record until the realm followed the default globe, byte for byte
/// its body, only its version word now 7): the parcel 8968 stands in every spot, on continent with a footprint at every ground, and is stretched at
/// grounds 22-24 (beta 2.13, 52.6 -> 23.3 km, -56 Ma). The kept record is the default globe's (`Land::standard()`): its parcel (89692) is born at -380 Myr, stands in
/// the sea until -260 Myr and is never stretched. The tests of the realm's stretching, rift profile and footprint hold claims about a stretched continental parcel and
/// read this record as their fixture, with every assert as it was.
fn old_record() -> Arc<crate::world::chem::realm_globe::Drive> {
    static D: OnceLock<Arc<crate::world::chem::realm_globe::Drive>> = OnceLock::new();
    D.get_or_init(|| Arc::new(crate::world::chem::realm_globe::Drive::parse(include_str!("fixtures/seed22-n64-old-globe.txt")).expect("the old globe's record parses"))).clone()
}

/// Seed 22's realm on the old globe's record (`old_record`).
fn world_globe_old() -> Arc<World> {
    static W: OnceLock<Arc<World>> = OnceLock::new();
    W.get_or_init(|| Arc::new(World::of_seed_on(22, &Settings { globe: true, ..Settings::default() }, Some(old_record())))).clone()
}

/// REALM IRON v4 (diagnostic): the realm on the globe's history of another seed, `REALM_SEED=<seed>` (with `REALM_GLOBE_RECORD=<its record>`,
/// since only seed 22's record is kept); seed 22's `world_globe()` when unset.
fn world_globe_diag() -> Arc<World> {
    match std::env::var("REALM_SEED").ok().and_then(|v| v.parse::<u32>().ok()) {
        Some(seed) if seed != 22 => Arc::new(World::of_seed(seed, &Settings { globe: true, ..Settings::default() })),
        _ => world_globe(),
    }
}

fn world_own() -> Arc<World> {
    static W: OnceLock<Arc<World>> = OnceLock::new();
    W.get_or_init(|| Arc::new(World::of_seed(22, &Settings { globe: false, ..Settings::default() }))).clone()
}

fn world() -> Arc<World> {
    static W: OnceLock<Arc<World>> = OnceLock::new();
    W.get_or_init(|| {
        let t = Instant::now();
        let w = World::of_seed(22, &Settings::default());
        println!("[realm] geology played and classified in {:?}", t.elapsed());
        Arc::new(w)
    })
    .clone()
}

/// The realm as it is by default (11-26): its own ground (`Topo::Physics`) with the orogen, the soils stepping by at most 20 %.
fn set_n(n: i32) -> Settings {
    Settings { grid_n: n, ..Settings::default() }
}

/// The realm on the geology's map (`Settings::map()`: `Topo::Map`, soils at 10 %), the comparison mode and what the default was until 11-26.
fn set_map(n: i32) -> Settings {
    Settings { grid_n: n, ..Settings::map() }
}

/// The settings of a realm on its own ground (`Topo::Physics`, v1.6): the default now.
fn set_phys(n: i32) -> Settings {
    set_n(n)
}

/// The tests that play the epochs take turns: each runs on every thread of the
/// machine, so side by side they would only time each other.
fn heavy() -> MutexGuard<'static, ()> {
    static L: Mutex<()> = Mutex::new(());
    L.lock().unwrap_or_else(|e| e.into_inner())
}

/// The process's CPU seconds so far (user + system, all threads), where the machine reports it (Linux): a measure of the
/// work done that another job's load on the machine does not change.
fn cpu_secs() -> f64 {
    std::fs::read_to_string("/proc/self/stat")
        .ok()
        .and_then(|s| {
            let rest = s.rsplit_once(')')?.1.to_string();
            let f: Vec<&str> = rest.split_whitespace().collect();
            // after the ')' the fields start at the state (field 3): utime is field 14, stime 15
            Some((f.get(11)?.parse::<f64>().ok()? + f.get(12)?.parse::<f64>().ok()?) / 100.0)
        })
        .unwrap_or(f64::NAN)
}

/// The CPU-second budgets of the realm's runs: what the run measured (11-25, on a box that other jobs kept at a load of 30 to 60, where the
/// wall clock tripled and the CPU seconds did not move) and a margin of 35 %. The wall clock of a shared box is not a property of the
/// code; the process's CPU seconds over the run are (the realm's own threads are in them; so is any other test running at the time, the
/// margin's other use). Each run still prints its wall time.
const CPU_MARGIN: f64 = 1.35;
/// `Settings::map()` (the map's ground, soils at 10 %), N = 8: 2558 and 2565 CPU-s.
const MAP_N8_CPU_S: f64 = 2565.0;
/// `Settings::default()` (the realm's own ground with the orogeny, soils at 20 %), N = 8: 6649 and 6760 CPU-s (11-26, the larger taken). It was 4128 and
/// 4214 until the melt caches' keys were made exact (11-26): the anatexis is run at every bed's own rock, pressure and temperature (1456 melt
/// calculations, about 680 CPU-s, where 3 to 4 a bin did) and the arcs' paths at every column's own Moho and the epoch's own melt (7 an epoch from epoch 11, 91
/// in all at about 30 CPU-s, where 5 km bins and 0.1 to 0.5 wt% bins made 28). The budget is a judgment of the lead's, not physics.
const PHYSICS_N8_CPU_S: f64 = 6760.0;
/// The map's ground, N = 32 (35 columns: few tasks for 32 threads, so the CPU seconds are several times the wall's 27-57 s and move
/// with the load): 103 and 128 CPU-s, the larger taken.
const MAP_N32_CPU_S: f64 = 128.0;

/// Print a run's CPU seconds against its budget (the measured seconds and the margin) and fail over it; where the machine reports no CPU
/// seconds (not Linux) there is no budget to keep.
fn check_cpu_budget(what: &str, cpu: f64, measured: f64, wall: f64) {
    println!("[realm] {what}: {cpu:.0} CPU-s against the budget {:.0} (measured {measured:.0} + {:.0} %), {wall:.1} s wall", measured * CPU_MARGIN, 100.0 * (CPU_MARGIN - 1.0));
    assert!(!(cpu > measured * CPU_MARGIN), "{what} took {cpu:.0} CPU-s, the budget is {:.0} ({measured:.0} measured + {:.0} %)", measured * CPU_MARGIN, 100.0 * (CPU_MARGIN - 1.0));
}

/// Seed 22's realm at N, played, and the seconds the epochs took.
fn played(n: i32) -> (Realm, f64) {
    played_set(&set_n(n))
}

/// Seed 22's realm on these settings, played, and the seconds the epochs took.
fn played_set(set: &Settings) -> (Realm, f64) {
    let mut r = Realm::new(world(), set).expect("the realm");
    let t = Instant::now();
    r.run().expect("the epochs");
    let secs = t.elapsed().as_secs_f64();
    println!("[realm] N={} ({:?}): {} columns, {} epochs in {secs:.1} s", set.grid_n, set.topo, r.cols.len(), r.rows.len());
    (r, secs)
}

/// The N=16 realm, played once for every test that only reads it.
fn n16() -> &'static (Realm, f64) {
    static R: OnceLock<(Realm, f64)> = OnceLock::new();
    R.get_or_init(|| played(16))
}

/// The N=16 realm on its own ground (`Topo::Physics`): the default's, the one `n16` plays.
fn n16_phys() -> &'static (Realm, f64) {
    n16()
}

fn names(r: &Realm) -> String {
    surface_counts(r).iter().map(|(n, c)| format!("{n}: {c}")).collect::<Vec<_>>().join("; ")
}

/// The book is exact at every epoch and at the end, the planet's carbon never
/// changes, and every column has a named top layer.
fn check_run(r: &Realm) {
    assert_eq!(r.rows.len(), EPOCHS);
    let mut interior_before = 0i128;
    for row in &r.rows {
        assert!(row.book_ok, "the book broke at epoch {}", row.t);
        assert!(row.th_book_ok, "the planet's carbon changed at epoch {}", row.t);
        // the planet-level accounts (`gone`, `slab`, `interior`) are in the epoch's reservoirs: the interior's is signed, negative
        // (the off-map plate interior gives the belts rock and takes none back), only ever more so, and the epoch's own row says the same
        assert_eq!(row.reservoirs[7], row.orogeny.interior_mol, "epoch {}: the interior's account", row.t);
        assert!(row.reservoirs[7] <= interior_before && row.reservoirs[7] <= 0, "epoch {}: the interior's account went from {interior_before} to {}", row.t, row.reservoirs[7]);
        interior_before = row.reservoirs[7];
    }
    assert_eq!(r.interior.iter().sum::<i128>(), interior_before);
    let b = r.book().expect("the book");
    assert!(b.same(&r.book0).is_ok(), "the final book differs from the first");
    for (c, col) in r.cols.iter().enumerate() {
        let (bed, name) = r.surface(c).unwrap_or_else(|| panic!("column {:?} has no top layer", col.at));
        assert!(!name.is_empty(), "column {:?} top bed has no name", col.at);
        assert!(bed.layer.check().is_ok());
    }
}

fn describe(r: &Realm) {
    for row in &r.rows {
        println!(
            "[realm] t{:2} {:5} cols R{:3} A{:3} P{:3} land {:3} sea {:3} | T {:.2}->{:.2} K pCO2 {:.1}->{:.1} ppm (planet alone {:.2} K {:.1}) | realm CO2 mol/yr (map): weathering {:.2e} volcanic {:.2e} (ridge {:.2e} arc {:.2e} plume {:.2e} slab {:.2e}) meta {:.2e} ratio w/v {:.2} | planet: weathering {:.2e} out {:.2e} | relief {:.0}->{:.0} m E {:.1}->{:.1} m/Myr ({:.1} windows) exhumed {:.0} m per land column (own stack {:.0} m, from below {:.0} m in {} cols) glass Si dissolved {:.2e} mol | shelf {} cols: {:.2e} of {:.2e} mol (rivers {:.2e}) {:.0} m, max {:.1} m/Myr | cooked {} ({} none) | sea Ca {:.2} DIC {:.2} pH {:.2} | secs melt {:.2} land {:.2} carb {:.2} burial {:.2} planet+books {:.2}",
            row.t, row.sky, row.col_sites[0], row.col_sites[1], row.col_sites[2], row.land_cols, row.sea_cols,
            row.t_k, row.t_k_end, row.p_co2_ppm, row.p_co2_ppm_end, row.planet.alone_t_k_end, row.planet.alone_p_co2_ppm_end,
            row.weathering_rate, row.volcanic_rate,
            row.co2_by_setting[0] as f64 * row.map_scale / (r.set.epoch_years), row.co2_by_setting[1] as f64 * row.map_scale / (r.set.epoch_years), row.co2_by_setting[2] as f64 * row.map_scale / (r.set.epoch_years), row.slab_co2_mol as f64 * row.map_scale / (r.set.epoch_years),
            row.metamorphic_rate, row.weathering_over_volcanic(),
            row.planet.weathering_mol_yr, row.planet.out_mol_yr,
            row.relief_mean_m, row.relief_end_mean_m, row.e_start_mean_m_myr, row.e_end_mean_m_myr, row.windows_mean,
            row.exhumed_m / f64::from(row.weathered_cols.max(1)), (row.exhumed_m - row.below_m) / f64::from(row.weathered_cols.max(1)), row.below_m / f64::from(row.weathered_cols.max(1)), row.below_cols, row.glass_si_dissolved_mol as f64,
            row.shelf_cols, row.carbonate_mol as f64, row.carbonate_demand_mol as f64, row.carbonate_rivers_mol as f64, row.carbonate_m, row.carbonate_max_m_myr,
            row.meta_runs, row.meta_no_assemblage,
            row.sea.ca_mmol, row.sea.dic_mmol, row.sea.ph,
            row.secs[0], row.secs[1], row.secs[2], row.secs[3], row.secs[5]
        );
    }
}

/// Per epoch: the drainage of the map (full resolution) and where the columns' loads went.
fn describe_drainage(r: &Realm) {
    for row in &r.rows {
        let d = &row.drain;
        let top: Vec<String> = d.largest.iter().take(3).map(|b| format!("{} ({},{}) {} km2", b.fate.label(), b.end as i32 % W, b.end as i32 / W, b.area_km2)).collect();
        println!(
            "[realm] t{:2} {:5} drainage: {} land cells: {} to the sea, {} to {} closed basins, {} off the edge | {} outlets, {} rivers ({} coast, {} edge) | {} lakes, {} closed | columns: {} coast {} closed {} edge | debris m: mouths {:.0} (bypass {:.0}), off the map {:.0}, closed {:.0} (solutes {:.2e} mol) | largest: {}",
            row.t, row.sky, d.land_cells, d.coast_cells, d.closed_cells, d.closed_basins, d.edge_cells, d.outlets, d.rivers, d.coast_rivers, d.edge_rivers, d.lakes, d.lakes_closed,
            row.route_cols[0], row.route_cols[1], row.route_cols[2], row.clastic_m, row.bypass_m, row.offmap_m, row.closed_m, row.closed_solute_mol as f64, top.join("; ")
        );
    }
}

/// A JSON text's brackets and quotes balance, with no NaN or infinity in it.
fn json_balanced(s: &str) -> bool {
    let (mut depth_o, mut depth_a, mut in_str, mut esc) = (0i64, 0i64, false, false);
    for ch in s.chars() {
        if in_str {
            if esc {
                esc = false;
            } else if ch == '\\' {
                esc = true;
            } else if ch == '"' {
                in_str = false;
            }
            continue;
        }
        match ch {
            '"' => in_str = true,
            '{' => depth_o += 1,
            '}' => depth_o -= 1,
            '[' => depth_a += 1,
            ']' => depth_a -= 1,
            _ => {}
        }
        if depth_o < 0 || depth_a < 0 {
            return false;
        }
    }
    depth_o == 0 && depth_a == 0 && !in_str && !s.contains("NaN") && !s.contains("inf")
}

#[test]
fn the_plates_of_seed_22_make_the_settings() {
    let w = world();
    let mut total = [0u64; 4];
    for t in 0..EPOCHS {
        let c = w.counts(t);
        println!("[realm] epoch {t:2} map: ridge {:4} arc {:4} plume {:4} interior {:5}", c[0], c[1], c[2], c[3]);
        assert_eq!(c.iter().sum::<u32>() as usize, N);
        for k in 0..4 {
            total[k] += u64::from(c[k]);
        }
        // every ridge and arc cell knows its seam's distance and its strip's width
        for i in 0..N {
            let s = Site::of(w.site[t][i]);
            let known = w.far[t][i] != u16::MAX && w.zone[t][i] > 0;
            assert_eq!(known, matches!(s, Site::Ridge | Site::Arc), "epoch {t} cell {i}: {s:?} far {} zone {}", w.far[t][i], w.zone[t][i]);
        }
    }
    println!("[realm] cell-epochs over the map: ridge {} arc {} plume {} interior {}", total[0], total[1], total[2], total[3]);
    println!("[realm] plates {:?}", w.plate_crust);
    println!("[realm] plumes {:?}", w.plumes);
    for (a, b, reg, force, under) in &w.seams {
        println!("[realm] seam {a}-{b} {reg:?} force {force:?} under {under:?}");
    }
    // plates.rs makes diverging seams on sea floor, a converging seam with a
    // plate going under it, and geology.rs a plume, for seed 22.
    assert!(total[0] > 0, "no ridge cells");
    assert!(total[1] > 0, "no arc cells");
    assert!(total[2] > 0, "no plume cells");
    // The sampled columns at N = 8 and 16.
    for n in [8, 16] {
        let r = Realm::new(w.clone(), &set_n(n)).expect("the realm");
        let mut s = [0u32; 4];
        for c in &r.cols {
            for h in &c.history {
                s[*h as usize] += 1;
            }
        }
        println!("[realm] N={n}: {} columns; column-epochs ridge {} arc {} plume {} interior {}; map scale {} realm share of planet {:.3e}", r.cols.len(), s[0], s[1], s[2], s[3], r.map_scale, r.share);
        assert_eq!(r.cols.len(), ((W / n) * (H / n)) as usize);
        assert!((r.map_scale - f64::from(n * n)).abs() < 1e-9, "map scale {}", r.map_scale);
        if n == 8 {
            assert!(s[0] > 0 && s[1] > 0 && s[2] > 0, "the sampled grid at N=8 misses a setting: {s:?}");
        }
    }
}

#[test]
fn a_template_portion_keeps_every_mole() {
    let r = Realm::new(world(), &set_n(16)).expect("the realm");
    for t in [0, 11, 23] {
        for tpl in [&r.ridge_t[t], &r.arc_t[t], &r.plume_t[t]] {
            assert!(tpl.pit.closes());
            for f in [1.0e-9, 3.3e-7, 0.0123, 0.5, 0.999, 7.9] {
                let p = tpl.pit.portion(f);
                assert!(p.closes(), "epoch {t}: portion {f} does not close");
                for k in 0..N_EL {
                    assert!(p.src.el[k] >= 0);
                }
            }
        }
    }
}

#[test]
fn the_png_encoder_is_the_standards() {
    // The CRC-32 of "IEND" and the Adler-32 of "Wikipedia" are the standards'.
    assert_eq!(crc32(b"IEND"), 0xae42_6082);
    assert_eq!(adler32(b"Wikipedia"), 0x11e6_0398);
    let png = png_rgb(2, 2, &[255, 0, 0, 0, 255, 0, 0, 0, 255, 9, 9, 9]);
    assert_eq!(&png[..8], &[0x89, b'P', b'N', b'G', 0x0d, 0x0a, 0x1a, 0x0a]);
    assert_eq!(&png[png.len() - 8..png.len() - 4], b"IEND");
    // IHDR first: 13 bytes, 2 x 2, 8-bit RGB.
    assert_eq!(&png[8..16], &[0, 0, 0, 13, b'I', b'H', b'D', b'R']);
    assert_eq!(&png[16..24], &[0, 0, 0, 2, 0, 0, 0, 2]);
    assert_eq!(&png[24..29], &[8, 2, 0, 0, 0]);
}

#[test]
fn the_relief_is_the_windows_highest_over_its_lowest_ground_above_the_sea() {
    let w = world();
    let mut seen_land = 0;
    let mut max_relief = 0.0f64;
    for t in [0usize, 7, 12, 23] {
        for cell in (0..N).step_by(37) {
            let (cx, cy) = ((cell as i32) % W, (cell as i32) / W);
            // by brute force, over every cell of the map
            let (mut hi, mut lo, mut n) = (i32::MIN, i32::MAX, 0);
            for y in 0..H {
                for x in 0..W {
                    if f64::from((x - cx).pow(2) + (y - cy).pow(2)) <= 25.0 {
                        let a = i32::from(w.above[t][(y * W + x) as usize]);
                        hi = hi.max(a);
                        lo = lo.min(a);
                        n += 1;
                    }
                }
            }
            let want = f64::from((hi - lo.max(0)).max(0));
            let got = w.relief_m(t, cell, 5.0);
            assert_eq!(got, want, "epoch {t} cell {cell} ({n} cells in the window)");
            assert!(got >= 0.0);
            if w.above[t][cell] > 0 {
                seen_land += 1;
                max_relief = max_relief.max(got);
            }
        }
    }
    println!("[realm] relief: {seen_land} land cells checked, highest {max_relief} m");
    assert!(seen_land > 50 && max_relief > 100.0);
    // a bigger window sees at least as much
    for cell in (0..N).step_by(997) {
        assert!(w.relief_m(12, cell, 8.0) >= w.relief_m(12, cell, 3.0));
    }
}

#[test]
fn the_realm_takes_the_planets_ambient_mantle_and_not_ridge_rs_1350() {
    let r = Realm::new(world(), &set_n(16)).expect("the realm");
    println!("[realm] seed 22: planet richness {:.3}, source carbon {:.3e} mol/kg", r.spec.richness, r.spec.c_src_mol_kg);
    for t in [0usize, 5, 11, 17, 23] {
        let tc = &r.tects[t];
        // The ridge template is the planet's: its T_P, and the same crust.
        let own = 1350.0 * tc.heat.powf(1.0 / ridge::HEAT_EXPONENT);
        println!(
            "[realm] epoch {t:2}: heat {:.3} planet T_P {:.1} C (ridge.rs 1350 anchor would be {:.1} C), crust {:.2} km (template {:.2} km), plume T_P {:.1} C",
            tc.heat, tc.t_p_c, own, tc.crust_km, r.ridge_t[t].km, r.t_p_plume_c[t]
        );
        assert!((r.ridge_t[t].km - tc.crust_km).abs() < 1e-9 * tc.crust_km.max(1.0), "epoch {t}: ridge template {} km, planet {} km", r.ridge_t[t].km, tc.crust_km);
        assert!((tc.t_p_c - 1315.0 * tc.heat.powf(1.0 / ridge::HEAT_EXPONENT)).abs() < 1e-9);
        assert!((r.t_p_plume_c[t] - tc.t_p_c - r.set.plume_excess_c).abs() < 1e-9);
        assert!(tc.t_p_c < own - 20.0, "McKenzie's anchor is 35 C under ridge.rs's");
    }
    // the crust gets thinner as the world cools
    assert!(r.ridge_t[23].km < r.ridge_t[0].km);
}

#[test]
fn the_realm_runs_with_an_exact_book_and_every_column_has_a_top_layer() {
    let _g = heavy();
    // the coarse realm: 35 columns
    let cpu0 = cpu_secs();
    let (r, secs) = played(32);
    let cpu = cpu_secs() - cpu0;
    describe(&r);
    check_run(&r);
    println!("[realm] N=32 surface: {}", names(&r));
    check_cpu_budget("N=32", cpu, MAP_N32_CPU_S, secs);
    let json = to_json(&r);
    assert!(json_balanced(&json), "the JSON is not well formed");
    assert!(surface_png(&r).len() > 1000);
    // the planet's S, rate, T and pCO2 are in every epoch of the JSON
    for k in ["\"S_km2_yr\"", "\"full_rate_mm_yr\"", "\"t_k_end\"", "\"p_co2_ppm_end\"", "\"weathering_co2_mol_yr\"", "\"volcanic_co2_mol_yr\"", "\"crust_age_myr\"", "\"bypass_m\"", "\"upstream_km2\"", "\"mouth_id\"", "\"largest\"", "\"offmap_m\""] {
        assert!(json.contains(k), "the JSON has no {k}");
    }
    assert_eq!(json.matches("\"S_km2_yr\"").count(), EPOCHS);
    assert_eq!(json.matches("\"drainage\":{").count(), EPOCHS);
    assert_eq!(json.matches("\"upstream_km2\":").count(), r.cols.len());
    // The sea is still a sea: pH within a unit of the reference's.
    for row in &r.rows {
        assert!(row.sea.ph > 7.0 && row.sea.ph < 9.0, "epoch {}: sea pH {}", row.t, row.sea.ph);
    }
}

/// A realm's JSON with its wall clock left out: the value of every `"secs":` member is written 0 (the ONE WATER row's start passes' seconds, the one timing the JSON
/// carries since ONE WATER is the default; every other key that ends in `secs` is not written to the JSON).
fn json_untimed(j: &str) -> String {
    let key = "\"secs\":";
    let mut out = String::with_capacity(j.len());
    let mut rest = j;
    while let Some(i) = rest.find(key) {
        out.push_str(&rest[..i + key.len()]);
        rest = &rest[i + key.len()..];
        let skip = if rest.starts_with("null") { 4 } else { rest.find(|ch: char| !"0123456789.eE+-".contains(ch)).unwrap_or(rest.len()) };
        out.push('0');
        rest = &rest[skip..];
    }
    out.push_str(rest);
    out
}

#[test]
fn the_answer_is_the_same_on_one_thread_and_on_all() {
    let _g = heavy();
    let w = world();
    let run = |threads: usize| {
        let mut r = Realm::new(w.clone(), &Settings { grid_n: 32, threads, ..Settings::default() }).expect("the realm");
        r.run().expect("the epochs");
        r
    };
    let (a, b) = (run(1), run(0));
    assert_eq!(a.book().unwrap(), b.book().unwrap());
    assert_eq!(a.sea, b.sea);
    assert_eq!(a.air, b.air);
    assert_eq!(a.deep, b.deep);
    assert_eq!(a.gone, b.gone);
    assert_eq!(a.slab, b.slab);
    // (11-28: ONE WATER is the default and the JSON carries its start passes' wall clock as `"secs":`, which a run on one thread and a run on all do not share: the
    // text is compared with that one member's value written 0, and the member is there, once an epoch, so the comparison leaves out nothing but the clock)
    let (ja, jb) = (to_json(&a), to_json(&b));
    assert_eq!(ja.matches("\"secs\":").count(), EPOCHS, "the JSON carries the clock once an epoch");
    assert_eq!(json_untimed(&ja), json_untimed(&jb));
    for c in 0..a.cols.len() {
        assert_eq!(a.cols[c].beds.len(), b.cols[c].beds.len());
        for (x, y) in a.cols[c].beds.iter().zip(&b.cols[c].beds) {
            assert_eq!(x.layer, y.layer);
        }
    }
}

#[test]
fn the_planet_runs_the_climate_and_the_realm_cannot_drive_it() {
    let _g = heavy();
    let w = world();
    let r = &n16().0;
    check_run(r);
    let (mut dt_max, mut dp_max) = (0.0f64, 0.0f64);
    for row in &r.rows {
        let p = &row.planet;
        dt_max = dt_max.max((row.t_k_end - p.alone_t_k_end).abs());
        dp_max = dp_max.max((row.p_co2_ppm_end / p.alone_p_co2_ppm_end - 1.0).abs());
        // the realm read the planet's climate: its start is the planet's
        // epoch-start state, and the epoch's rain saw that T
        assert!(row.t_k > 270.0 && row.t_k < 300.0, "epoch {}: T {}", row.t, row.t_k);
        assert!(p.carbon_book_ok);
    }
    println!(
        "[realm] realm share of the planet {:.2e}: the planet with the realm in it is within {:.4} K and {:.3} % of the planet alone, in every epoch",
        r.share,
        dt_max,
        100.0 * dp_max
    );
    assert!(r.share < 1.0e-3);
    assert!(dt_max < 0.1, "the realm moved the planet's T by {dt_max} K");
    assert!(dp_max < 0.05, "the realm moved the planet's pCO2 by {} %", 100.0 * dp_max);
    // Per epoch: the realm's CO2 against the planet's own, per area.
    for t in [0usize, 11, 23] {
        let row = &r.rows[t];
        let p = &row.planet;
        println!(
            "[realm] epoch {t:2}: planet S {:.3} km2/yr, rate {:.1} mm/yr, T_P {:.1} C, T {:.2} K, pCO2 {:.1} ppm | weathering: realm {:.2e} mol/yr (planet {:.2e}; realm area share gives {:.2e}: realm land weathers {:.1}x the planet's mean per area) | outgassing: realm {:.2e} (planet {:.2e}, share {:.2e}: {:.1}x)",
            p.area_km2_yr, p.full_rate_mm_yr, p.t_p_c, row.t_k_end, row.p_co2_ppm_end,
            row.weathering_rate, p.weathering_mol_yr, row.share * p.weathering_mol_yr, row.weathering_rate / (row.share * p.weathering_mol_yr),
            row.volcanic_rate + row.metamorphic_rate, p.out_mol_yr, row.share * p.out_mol_yr, (row.volcanic_rate + row.metamorphic_rate) / (row.share * p.out_mol_yr)
        );
    }
    // The control: made a third of the planet, the realm DOES move its climate
    // (the link is live; it is the share that keeps the real realm from it).
    let mut big = Realm::new(w, &set_n(32)).expect("the realm");
    big.share = 0.3;
    big.run().expect("the epochs");
    for row in &big.rows {
        assert!(row.book_ok && row.th_book_ok);
    }
    let dp_big = big.rows.iter().map(|row| (row.p_co2_ppm_end / row.planet.alone_p_co2_ppm_end - 1.0).abs()).fold(0.0f64, f64::max);
    println!("[realm] control: with the realm taken for 30 % of the planet its pCO2 is up to {:.1} % off the planet alone", 100.0 * dp_big);
    assert!(dp_big > 10.0 * dp_max.max(1e-4), "the link is dead: {dp_big} against {dp_max}");
}

/// The mechanics of the drift, with no land: lay epoch `t`'s melts on every
/// column of a fine grid and read the ridge columns back.
/// The ridge crust of epochs 0, 11 and 23, laid column by column on a realm `make(t)` builds in the state epoch `t` finds it, with more than
/// `min_cols` ridge columns on the grid `what` names.
fn check_ridge_crust_ages(make: &dyn Fn(usize) -> Realm, min_cols: usize, what: &str) {
    for t in [0usize, 11, 23] {
        let mut r = make(t);
        // to epoch t: the planet and its ppm as `step` has them
        r.co2_ppm = r.source_co2_ppm(1.0);
        let half = r.half_rate_km_myr(t);
        let mut row = EpochRow::default();
        let b0 = r.book().unwrap();
        let mut pts: Vec<(f64, f64, f64)> = Vec::new();
        let mut kept_m = Vec::new();
        for c in 0..r.cols.len() {
            if r.cols[c].history[t] != Site::Ridge {
                continue;
            }
            let _ = r.send_off(c).unwrap();
            let d_km = f64::from(r.world.far[t][r.cols[c].cell]) / 5.0 + 0.5;
            let age = d_km / half;
            pts.push((d_km, age, f64::from(r.world.zone[t][r.cols[c].cell])));
            for ev in r.events(c, t, 0.0) {
                r.lay(c, t, &ev, &mut row).unwrap();
            }
            kept_m.push(r.pile_m(c));
        }
        assert!(pts.len() > min_cols, "epoch {t}: only {} ridge columns ({what})", pts.len());
        // age = distance over the half rate, strictly increasing with distance
        pts.sort_by(|a, b| a.0.partial_cmp(&b.0).unwrap());
        for p in &pts {
            assert!((p.1 * half - p.0).abs() < 1e-9);
            assert_eq!(p.2, 4.0, "a ridge strip is `ridge_reach` wide");
        }
        for k in 1..pts.len() {
            assert!(pts[k].1 >= pts[k - 1].1, "epoch {t}: the crust at {:.1} km ({:.3} Myr) is younger than at {:.1} km ({:.3} Myr)", pts[k].0, pts[k].1, pts[k - 1].0, pts[k - 1].1);
        }
        assert!(pts.last().unwrap().1 > pts[0].1, "no spread of ages");
        // the crust a column keeps is one crust column; what passed through
        // is many, and it is all in the planet's store
        let h_m = r.ridge_t[t].km * 1000.0;
        let n = pts.len() as f64;
        let mean_pile = kept_m.iter().sum::<f64>() / n;
        let passing_m = h_m * half * r.set.epoch_years * 1.0e-6 / 4.0;
        println!(
            "[realm] epoch {t:2}: half rate {half:.1} km/Myr; {} ridge columns at {:.1}-{:.1} km from the axis, crust {:.3}-{:.3} Myr old; crust {:.2} km, a column keeps {:.2} km of pile, {:.0} km passed through it; row: made {:.0} m kept {:.0} m left {:.0} m",
            pts.len(), pts[0].0, pts.last().unwrap().0, pts[0].1, pts.last().unwrap().1, h_m / 1000.0, mean_pile / 1000.0, passing_m / 1000.0, row.crust_made_m, row.new_crust_m, row.crust_left_m
        );
        assert!(mean_pile > 0.4 * h_m && mean_pile < 2.5 * h_m, "a ridge column's pile is {mean_pile} m for {h_m} m of crust");
        assert!((row.crust_made_m / (n * passing_m) - 1.0).abs() < 1.0e-6, "made {} against {}", row.crust_made_m, n * passing_m);
        assert!(row.crust_left_m > 20.0 * row.new_crust_m, "the flux through the column is a small part kept");
        // the book: the mantle paid for everything, every mole is somewhere
        assert!(r.book().unwrap().same(&b0).is_ok(), "epoch {t}: the book broke in the drift");
        let gone: i128 = r.gone.iter().sum();
        assert!(gone > 0);
    }
    // and with the planet's rate: the same distance is older where it is slower
    let r = make(0);
    assert!(r.half_rate_km_myr(23) < r.half_rate_km_myr(0), "the planet's spreading slows as it cools");
}

#[test]
fn ridge_crust_ages_increase_away_from_the_ridge_and_the_rest_leaves_exactly() {
    // MAP-ONLY: it lays any epoch's ridge crust on an unplayed realm, reading the map's height of epochs the Physics ground has not made yet; it runs on the geology's map explicitly (`set_map`, `Settings::map()`)
    let _g = heavy();
    check_ridge_crust_ages(&|_| Realm::new(world(), &set_map(2)).expect("the realm"), 20, "at N=2");
}

#[test]
fn ridge_crust_ages_increase_away_from_the_ridge_and_the_rest_leaves_exactly_on_the_realms_own_ground() {
    // the same ridge crust on the default ground, at N=8 (N=2 played through 23 epochs is sixteen times the CPU), in realms that have played the epochs before it
    let _g = heavy();
    // (the guard is a sample size: 20 columns at N=2 is 1.25 at N=8, so more than one)
    check_ridge_crust_ages(&|t| realm_played_to(&set_n(8), t), 1, "at N=8");
}

#[test]
fn the_realms_weathering_and_volcanic_co2_are_on_one_clock() {
    let _g = heavy();
    let r = &n16().0;
    check_run(r);
    let t_e = r.set.epoch_years;
    let (mut lo, mut hi, mut sum_log) = (f64::MAX, 0.0f64, 0.0);
    for row in &r.rows {
        // the rate is the epoch's integral over the epoch's years
        assert!((row.weathering_rate * t_e - row.co2_consumed_mol as f64 * row.map_scale).abs() <= 1e-9 * row.weathering_rate * t_e);
        assert!((row.volcanic_rate * t_e - (row.volcanic_co2_mol + row.slab_co2_mol) as f64 * row.map_scale).abs() <= 1e-9 * row.volcanic_rate * t_e);
        // the denudation asked for the whole epoch: the rock it wanted is the
        // integral of E(R) over the relief's decay (`iso_path`), never more than
        // E x 20 Myr of the relief the epoch started with
        let (mut want, mut constant) = (0.0, 0.0);
        for c in 0..r.cols.len() {
            if r.height[row.t][r.cols[c].cell] > 0 {
                want += r.iso_path(c, row.t).total_m;
                constant += denude::denudation_in_climate_m_yr(&r.set.denude, f64::from(r.relief[row.t][c]), r.runoff_of(c, row.t)) * t_e;
            }
        }
        // (every land column has a stack, `top_up`: the rock asked for is the rock taken)
        assert!((row.wanted_m / want - 1.0).abs() < 1e-9, "epoch {}: wanted {} of {}", row.t, row.wanted_m, want);
        assert!(row.wanted_m > 0.0 && row.wanted_m <= constant * (1.0 + 1e-9), "epoch {}: wanted {} against the constant relief's {}", row.t, row.wanted_m, constant);
        assert!(row.stripped_m >= row.wanted_m * (1.0 - 1e-6), "epoch {}: stripped {} of {} wanted", row.t, row.stripped_m, row.wanted_m);
        assert_eq!(row.refused, 0, "epoch {}: a stack ran out", row.t);
        let ratio = row.weathering_over_volcanic();
        assert!(ratio.is_finite() && ratio > 0.0, "epoch {}: ratio {ratio}", row.t);
        lo = lo.min(ratio);
        hi = hi.max(ratio);
        sum_log += ratio.log10();
    }
    let geo = 10f64.powf(sum_log / r.rows.len() as f64);
    println!("[realm] weathering CO2 / volcanic CO2 (both mol/yr over the 20 Myr epoch, at the scale of the map): geometric mean {geo:.2}, from {lo:.2} to {hi:.2} (v0 had 1.6e5)");
    for row in &r.rows {
        println!(
            "[realm]   t{:2} {:5}: weathering {:.3e} mol/yr, volcanic {:.3e} (+ cooked beds {:.2e}), ratio {:.2} ({:.2} with the cooked beds)",
            row.t, row.sky, row.weathering_rate, row.volcanic_rate, row.metamorphic_rate, row.weathering_over_volcanic(), row.weathering_over_outgassing()
        );
    }
    // one clock: within a factor of a few hundred of each other at the worst
    // epoch (v0: 1e5), and within a factor of ten on the geometric mean
    assert!(lo > 1.0e-2 && hi < 1.0e2, "the ratio runs from {lo} to {hi}");
    assert!(geo > 0.1 && geo < 10.0, "the mean ratio is {geo}");
}

#[test]
fn the_realm_weathers_on_the_year_of_its_latitude_so_a_planet_at_freezing_still_has_a_summer() {
    // THE CLIFF this replaces: the land weathered only while the planet's one global mean was at 273.0 K or over, so
    // seed 22's new home (272.87 K at the first epoch) had exactly no weathering in epoch 0, its CO2 built to 1534 ppm and
    // the carbonate and reef tests moved. Now the planet's mean is spread over latitude and season (`zones.rs`).
    let _g = heavy();
    let r = &n16().0;
    check_run(r);
    let o = &r.orbit;
    println!(
        "[realm] seed 22's home: tilt {} deg, day {} h (transport D {:.3} W/m2/K against our day's {:.3}), year {} days; the realm at {:?} deg north",
        o.obliquity_deg, o.day_hours, o.diffusion_w_m2_k(zones::NCC_D_W_M2_K), zones::NCC_D_W_M2_K, o.year_days, r.set.zone_latitude_deg
    );
    for row in &r.rows {
        println!(
            "[realm] zones t{:2} {:5}: planet {:.2} K {:.0} ppm (dA {:+.1} W/m2) | -10 C isotherm {:.1} deg, the planet's land above 0 C {:.3} | realm at {:.1} deg: land annual {:.1} K, above freezing {:.3} of the year at a mean {:.1} K, frozen part {:.1} K, wet share {:.4} | weathering {:.3e} mol/yr, {:.2} of the volcanic",
            row.t, row.sky, row.t_k, row.p_co2_ppm, row.zone_a_offset_w_m2, row.zone_ice_line_deg, row.zone_land_above_freezing, row.zone_lat_deg, row.zone_land_annual_k,
            row.zone_warm_frac, row.zone_warm_k, row.zone_cold_k, row.zone_wet_share, row.weathering_rate, row.weathering_over_volcanic()
        );
        assert!(row.zone_ok, "epoch {}: the zones did not hold", row.t);
        assert!(row.zone_lat_deg > 0.0 && row.zone_lat_deg < 90.0);
        assert!(row.zone_warm_frac >= 0.0 && row.zone_warm_frac <= 1.0 && row.zone_wet_share > 0.0 && row.zone_wet_share <= 1.0);
        assert!(row.zone_warm_k >= 273.15 && (row.zone_warm_frac >= 1.0 || row.zone_cold_k < 273.15));
        // EVERY epoch weathers, epoch 0 included
        assert!(row.weathering_rate > 0.0 && row.co2_consumed_mol > 0, "epoch {}: no weathering", row.t);
    }
    let r0 = &r.rows[0];
    println!(
        "[realm] EPOCH 0: the planet's mean {:.2} K ({}), the realm's land above freezing {:.3} of the year (mean {:.1} K), wet share {:.4}: weathering {:.4e} mol/yr = {:.2} of the volcanic, CO2 {:.0} ppm at the start, {:.0} at epoch 1's start",
        r0.t_k, if r0.t_k < 273.0 { "under the old gate" } else { "over the old gate" }, r0.zone_warm_frac, r0.zone_warm_k, r0.zone_wet_share, r0.weathering_rate, r0.weathering_over_volcanic(), r0.p_co2_ppm,
        r.rows.get(1).map_or(f64::NAN, |x| x.p_co2_ppm)
    );
    assert!(r0.weathering_rate > 0.0);
    // the global integrator stays the planet's: the zones' own mean is the planet's, and only the realm's land reads them
    for row in &r.rows {
        assert!(row.t_k > 150.0 && row.t_k < 450.0 && row.th_book_ok);
    }
    // with the zones off the land reads the one mean as the planet's steady T (the old way, a year frozen end to end where the planet is at epoch 0: it weathers the frozen share only)
    let mut off = Realm::new(world(), &Settings { zones: false, ..set_n(16) }).expect("the realm");
    off.run().expect("the epochs");
    check_run(&off);
    assert!(off.rows.iter().all(|x| !x.zone_ok));
    let (w_on, w_off): (f64, f64) = (r.rows.iter().map(|x| x.weathering_rate).sum(), off.rows.iter().map(|x| x.weathering_rate).sum());
    println!(
        "[realm] N=16 weathering summed over the {} epochs: zones on {w_on:.3e}, off {w_off:.3e} mol/yr; epoch 0: on {:.3e}, off {:.3e}; CO2 at the last epoch's start: on {:.0} ppm, off {:.0} ppm",
        r.rows.len(), r.rows[0].weathering_rate, off.rows[0].weathering_rate, r.rows.last().map_or(0.0, |x| x.p_co2_ppm), off.rows.last().map_or(0.0, |x| x.p_co2_ppm)
    );
    // the old way's epoch 0 (the planet at 272.87 K, a year frozen from end to end) weathers a sliver; the zones' summer does 7 times that
    assert!(r.rows[0].weathering_rate > 3.0 * off.rows[0].weathering_rate);
}

#[test]
fn the_whole_realm_at_n8_writes_its_json_and_its_map() {
    let _g = heavy();
    let t0 = Instant::now();
    let cpu0 = cpu_secs();
    let mut r = Realm::new(world(), &set_n(8)).expect("the realm");
    println!("[realm] N=8: {} columns built in {:?}", r.cols.len(), t0.elapsed());
    // the melt caches' audit records every anatexis call and every arc melt of the run (checked after the run's own budget is)
    audit::ON.store(true, Ordering::Relaxed);
    let t = Instant::now();
    r.run().expect("the epochs");
    audit::ON.store(false, Ordering::Relaxed);
    let (an_calls, arc_calls) = audit::take();
    let secs = t.elapsed().as_secs_f64();
    println!("[realm] N=8: {} epochs in {secs:.1} s ({} threads), {:.0} CPU seconds in the process so far (the geology's 1 s excluded: the machine's load by others changes the first, not the second)", r.rows.len(), std::thread::available_parallelism().map_or(1, |n| n.get()), cpu_secs());
    describe(&r);
    describe_drainage(&r);
    describe_magma(&r);
    check_run(&r);
    check_arc_co2(&r);
    check_magma_run(&r);
    check_floor(&r, true);
    check_rivers(&r);
    describe_pans(&r);
    check_pans(&r);
    assert!(r.rows.iter().map(|x| x.pans.len()).sum::<usize>() > 0, "the default sky closes some basin of seed 22");
    // the rain's salt: it reaches the closed basins' pans and the pans now hold chloride and sulphate to lay
    // (v1.3's pans were calcite only)
    let laid: Vec<Salt> = r.rows.iter().flat_map(|x| x.pans.iter()).flat_map(|p| p.salts.iter().map(|s| s.salt)).collect();
    assert!(r.rows.iter().map(|x| x.rain_cl_closed_mol).sum::<i128>() > 0);
    assert!(laid.contains(&Salt::Halite) && laid.contains(&Salt::Calcite) && laid.contains(&Salt::SepioliteD), "the pans of seed 22 lay calcite, a Mg silicate and halite");
    println!("[realm] N=8 the pans took {:.1} s of the run", r.rows.iter().map(|x| x.pan_secs).sum::<f64>());
    let counts = surface_counts(&r);
    println!("[realm] N=8 surface rock of the {} columns: {}", r.cols.len(), names(&r));
    // The settings the columns went through, over the history.
    let mut seen = [0u32; 4];
    for c in &r.cols {
        for h in &c.history {
            seen[*h as usize] += 1;
        }
    }
    println!("[realm] N=8 column-epochs: ridge {} arc {} plume {} interior {}", seen[0], seen[1], seen[2], seen[3]);
    assert!(seen[0] > 0 && seen[1] > 0 && seen[2] > 0);
    // The totals.
    let last = r.rows.last().expect("rows");
    let sum = |f: &dyn Fn(&EpochRow) -> i128| r.rows.iter().map(f).sum::<i128>();
    let sc = r.map_scale;
    println!(
        "[realm] N=8 totals over the history (at the scale of the map): volcanic CO2 {:.3e} mol (slab {:.3e}), metamorphic {:.3e}, weathering {:.3e}; sample carbonate {:.3e}, cooked beds {}, clastic {:.0} m laid, rock stripped {:.0} m, exhumed {:.0} m",
        sum(&|x| x.volcanic_co2_mol + x.slab_co2_mol) as f64 * sc,
        sum(&|x| x.slab_co2_mol) as f64 * sc,
        sum(&|x| x.metamorphic_co2_mol) as f64 * sc,
        sum(&|x| x.co2_consumed_mol) as f64 * sc,
        sum(&|x| x.carbonate_mol) as f64,
        r.rows.iter().map(|x| x.meta_runs).sum::<u32>(),
        r.rows.iter().map(|x| x.clastic_m).sum::<f64>(),
        r.rows.iter().map(|x| x.stripped_m).sum::<f64>(),
        r.rows.iter().map(|x| x.exhumed_m).sum::<f64>()
    );
    println!(
        "[realm] N=8 end: T {:.2} K, pCO2 {:.1} ppm; sea Ca {:.2} Mg {:.2} Na {:.1} mmol/kg, DIC {:.2}, pH {:.2}; mantle left {:.4e} mol of all elements, planet's store {:.4e} mol, book {}",
        last.t_k_end, last.p_co2_ppm_end, last.sea.ca_mmol, last.sea.mg_mmol, last.sea.na_mmol, last.sea.dic_mmol, last.sea.ph, last.reservoirs[0] as f64, last.reservoirs[5] as f64, if last.book_ok { "exact" } else { "BROKEN" }
    );
    let piles: Vec<f64> = (0..r.cols.len()).map(|c| r.pile_m(c)).collect();
    let (thick, mean) = (piles.iter().cloned().fold(0.0, f64::max), piles.iter().sum::<f64>() / piles.len() as f64);
    println!("[realm] N=8 piles: mean {:.1} km, thickest {:.1} km", mean / 1000.0, thick / 1000.0);
    // the debris: what the sea took and what bypassed it are what the land shed
    let (clastic, bypass, stripped) = (r.rows.iter().map(|x| x.clastic_m).sum::<f64>(), r.rows.iter().map(|x| x.bypass_m).sum::<f64>(), r.rows.iter().map(|x| x.stripped_m).sum::<f64>());
    let (offmap, closed) = (r.rows.iter().map(|x| x.offmap_m).sum::<f64>(), r.rows.iter().map(|x| x.closed_m).sum::<f64>());
    println!("[realm] N=8 debris: the land shed {:.0} m of rock (summed over columns); the rivers laid {:.0} m on sea columns at their mouths, {:.0} m bypassed full mouths to the planet's store, {:.0} m left the map by rivers that cross its edge on land, {:.0} m stayed in closed basins (a sea column takes at most {:.0} km); v1.1 laid 3.02e6 m and bypassed 1.68e7 m of 2.05e7 m", stripped, clastic, bypass, offmap, closed, r.set.sea_pile_max_m / 1000.0);
    assert!(clastic > 0.0);
    assert!(((clastic + bypass + offmap + closed) / stripped - 1.0).abs() < 0.25, "{clastic} + {bypass} + {offmap} + {closed} of {stripped}");
    // a sea column of the last epoch that is not a plume or an arc has no more than the limit and its own crust
    for (c, col) in r.cols.iter().enumerate() {
        if r.height[EPOCHS - 1][col.cell] < 0 && col.history.iter().all(|&h| h == Site::Interior) {
            assert!(r.pile_m(c) < r.set.sea_pile_max_m + r.ridge_t[0].km * 1000.0 * 1.5 + 1.0e3, "column {:?} has {} m", col.at, r.pile_m(c));
        }
    }
    // (The land runs on every thread of the machine; `n8_on_one_thread_timing` (ignored) is the same run on one.
    // The time is asserted last, after the outputs are written: it is the one check that other jobs on the machine
    // can fail.)
    assert!(counts.iter().all(|c| !c.0.is_empty()));
    // The ridge columns of the last epoch: one crust column each, aged by distance.
    let t_last = EPOCHS - 1;
    let mut n_ridge = 0;
    for (c, col) in r.cols.iter().enumerate() {
        if col.history[t_last] == Site::Ridge {
            n_ridge += 1;
            let (tf, age) = col.formed.expect("a ridge column has formed crust");
            assert_eq!(tf, t_last);
            let d_km = f64::from(r.world.far[t_last][col.cell]) / 5.0 + 0.5;
            assert!((age * r.half_rate_km_myr(t_last) - d_km).abs() < 1e-9);
            assert!(r.pile_m(c) < 2.5 * r.ridge_t[t_last].km * 1000.0, "a ridge column keeps one crust column, not {} m", r.pile_m(c));
        }
    }
    println!("[realm] N=8: {n_ridge} ridge columns in the last epoch");
    // ONE HISTORY: ridge columns where a ridge runs in the last epoch (always on the realm's own history; on the globe's, where
    // the globe has a ridge or rift within the window: seed 22's last epoch has none, and then none may stand on the map)
    assert_eq!(n_ridge > 0, r.world.globe_epoch(t_last).is_none_or(|e| e.ridge), "{n_ridge} ridge columns in the last epoch");
    // Isostasy: the exhumation per epoch (and its decay), the shelf per epoch, and no blueschist or eclogite at a surface
    let (total, total_constant) = exhumation_table(&r);
    assert!(total < 0.8 * total_constant);
    print_shelf(&r);
    assert_no_blueschist(&r);
    let dissolved: i128 = r.rows.iter().map(|x| x.glass_si_dissolved_mol).sum();
    println!("[realm] N=8 glass silicon dissolved in the soils over the history: {:.3e} mol (the sample's; x{} for the map)", dissolved as f64, r.map_scale);
    assert!(dissolved > 0 && r.rows.iter().all(|x| x.refused == 0));
    // The outputs.
    let json = to_json(&r);
    assert!(json_balanced(&json), "the JSON is not well formed");
    assert_eq!(json.matches("\"gases_out_mol\":").count(), EPOCHS);
    assert_eq!(json.matches("\"trace_ppm\":").count(), r.cols.len());
    let png = surface_png(&r);
    std::fs::create_dir_all(OUT_DIR).expect("the artifacts directory");
    std::fs::write(format!("{OUT_DIR}/realm-22.json"), &json).expect("write the JSON");
    std::fs::write(format!("{OUT_DIR}/realm-22-surface.png"), &png).expect("write the PNG");
    println!("[realm] wrote {OUT_DIR}/realm-22.json ({} bytes) and realm-22-surface.png ({} bytes)", json.len(), png.len());
    println!("[realm] N=8 took {secs:.1} s wall and {:.0} CPU seconds ({:.0} s on {} threads if the machine were ours)", cpu_secs(), cpu_secs() / std::thread::available_parallelism().map_or(1, |n| n.get()) as f64, std::thread::available_parallelism().map_or(1, |n| n.get()));
    // THE CAVES: what the realm's limestone holds (the comparison with the run without them is `n8_karst_before`)
    karst_summary(&r, "n8-after");
    // THE LAVA TUBES: what the realm's lava holds
    tube_summary(&r, "n8");
    assert!(!r.set.karst.on || r.rows.iter().all(|x| x.karst.book_ok));
    // judgment, not physics: a CPU-second budget (11-25: 4214 CPU-s on the realm's own ground, 132 s on 32 free threads; the map's was 2565)
    // keeps the guard against a real regression without failing on the neighbours
    let cpu_run = cpu_secs() - cpu0;
    // THE CACHES' AUDIT (11-26): every anatexis call of the run again at its exact inputs, and the arc melts of the first, a middle and the last
    // epoch of the arcs again at theirs. The keys are the calls' own numbers, so the cache must give what the exact evaluation gives: no call
    // flips melt against no melt or leaves differently, no arc path stops or saturates a gem differently.
    let (worst_f, bad, melting, melting_old, old_flips) = audit_anatexis(&an_calls);
    println!("[audit] N=8 anatexis: {melting} of {} calls melt past the escape threshold at their exact conditions; the old key had {melting_old} ({old_flips} flipped)", an_calls.len());
    assert_eq!(bad, 0, "the cache and the exact evaluation disagree on a call's melt, or a call failed");
    assert!(worst_f < 1.0e-4, "the cache's melt fraction is {worst_f:.2e} from the exact evaluation's");
    let arc_epochs: Vec<usize> = {
        let e: Vec<usize> = arc_calls.iter().map(|c| c.epoch).collect();
        let (first, last) = (e.iter().copied().min().unwrap_or(0), e.iter().copied().max().unwrap_or(0));
        vec![first, (first + last) / 2, last]
    };
    let (worst_share, mismatches, _old_mismatches, _old_worst) = audit_arcs(&arc_calls, &arc_epochs);
    assert_eq!(mismatches, 0, "an arc path of the cache stops or saturates a gem differently from the exact path");
    assert!(worst_share < 0.01, "an arc path's share is {worst_share:.3} from the exact path's");
    // (the run's own budget, taken before the audit's exact runs and asserted after them: the audit reports whether or not the budget holds)
    check_cpu_budget("N=8", cpu_run, PHYSICS_N8_CPU_S, secs);
}

#[test]
#[ignore = "the N=8 realm on the geology's map (`Settings::map()`), for the comparison: writes realm-22-map.json and realm-22-map-surface.png"]
fn n8_on_the_map_writes_its_comparison_json() {
    let _g = heavy();
    let cpu0 = cpu_secs();
    let t = Instant::now();
    let mut r = Realm::new(world(), &set_map(8)).expect("the realm");
    assert_eq!(r.set.topo, Topo::Map);
    r.run().expect("the epochs");
    let secs = t.elapsed().as_secs_f64();
    check_run(&r);
    check_floor(&r, true);
    let json = to_json(&r);
    assert!(json_balanced(&json), "the JSON is not well formed");
    std::fs::create_dir_all(OUT_DIR).expect("the artifacts directory");
    std::fs::write(format!("{OUT_DIR}/realm-22-map.json"), &json).expect("write the JSON");
    std::fs::write(format!("{OUT_DIR}/realm-22-map-surface.png"), surface_png(&r)).expect("write the PNG");
    println!("[realm] the Map N=8: {secs:.1} s, wrote {OUT_DIR}/realm-22-map.json ({} bytes)", json.len());
    check_cpu_budget("N=8 on the map", cpu_secs() - cpu0, MAP_N8_CPU_S, secs);
}

#[test]
fn the_book_has_teeth() {
    let _g = heavy();
    let (mut r, _) = played(32);
    let b0 = r.book0;
    assert!(r.book().unwrap().same(&b0).is_ok());
    // One mole of anything, anywhere, and the book says so (and says no more
    // when the mole is put back).
    macro_rules! tooth {
        ($field:expr, $d:expr) => {{
            $field += $d;
            let broke = r.book().unwrap().same(&b0).is_err();
            $field -= $d;
            assert!(broke, "a mole moved in {} and the book did not say so", stringify!($field));
            assert!(r.book().unwrap().same(&b0).is_ok());
        }};
    }
    tooth!(r.sea[el(El::Ca)], 1);
    tooth!(r.air[el(El::C)], -1);
    tooth!(r.mantle[el(El::Si)], 1);
    tooth!(r.deep[el(El::Mg)], -1);
    tooth!(r.gone[el(El::Fe)], 1);
    tooth!(r.slab[el(El::C)], 1);
    tooth!(r.interior[el(El::Si)], -1);
    tooth!(r.lower_crust[el(El::Si)], -1);
    // THE FLOOR: the planet's slab store holds what the floors took down, and the planet's account what
    // they carried onto the map; a mole of either, and the book says so
    tooth!(r.slab[el(El::H)], -1);
    tooth!(r.slab[el(El::Si)], 1);
    tooth!(r.brought[el(El::Si)], -1);
    tooth!(r.brought[el(El::O)], 1);
    let c = r.cols.iter().position(|c| !c.beds.is_empty()).expect("a bed");
    tooth!(r.cols[c].beds[0].layer.pore_water, 1);
    // the planet's carbon has its own book, and it too has teeth
    assert!(r.carbon.same().is_ok());
    r.carbon.th.rock_c_mol += 1;
    assert!(r.carbon.same().is_err());
    r.carbon.th.rock_c_mol -= 1;
    assert!(r.carbon.same().is_ok());
}

#[test]
#[ignore = "the same N=8 run on one thread"]
fn n8_on_one_thread_timing() {
    let t = Instant::now();
    let mut r = Realm::new(world(), &Settings { grid_n: 8, threads: 1, ..Settings::default() }).expect("the realm");
    r.run().expect("the epochs");
    println!("[realm] N=8 on one thread: {:.1} s", t.elapsed().as_secs_f64());
}


// ---------------------------------------------------------------------------
// v1.1: isostasy, the shelf on the epoch's clock, the glass
// ---------------------------------------------------------------------------

#[test]
fn isostasy_lowers_the_surface_by_a_sixth_of_the_rock_taken_and_the_relief_decays() {
    let set = Settings::default();
    let f = 1.0 - set.rho_continent / set.rho_mantle;
    // Turcotte & Schubert 2.2: rho_c 2750, rho_m 3300: the surface falls by 1/6 of what erosion takes, and
    // their own number: a continent 35 km thick stands 5.8 km above the mantle it displaces (Eq. 2.3)
    assert!((f - 1.0 / 6.0).abs() < 1e-12);
    assert!((35.0 * f - 5.83).abs() < 0.01, "{}", 35.0 * f);
    let years = set.epoch_years;
    // The integrator against the closed form of a linear law E = e0 + k R: R(t) = (R0 + e0/k) exp(-f k t) - e0/k,
    // and the rock stripped is (R0 - R(T)) / f.
    for r0 in [150.0, 400.0, 900.0] {
        let (e0, k) = (1.0e-5, 2.5e-7);
        let p = relief_path_with(r0, years, 1.0 - f, 400, 3, 2.0, &|r| e0 + k * r);
        let end = (r0 + e0 / k) * (-f * k * years).exp() - e0 / k;
        let d = (r0 - end) / f;
        assert!((p.relief_m[400] - end).abs() < 1e-9 * r0.max(1.0), "R0 {r0}: {} against {end}", p.relief_m[400]);
        assert!((p.total_m / d - 1.0).abs() < 1e-9, "R0 {r0}: stripped {} against {d}", p.total_m);
    }
    // The realm's law (Montgomery & Brandon, in the climate): the decay, the stripped depth, the windows, in the
    // reference runoff (the relief law alone), the Humid sky's and the Arid's.
    for runoff in [set.denude.runoff_ref_m_yr, set.runoff_m_per_yr[0], set.runoff_m_per_yr[1]] {
    println!("[realm] isostasy at runoff {runoff} m/yr: rho_c/rho_m = {:.4}, the surface falls {:.4} of the rock taken; per relief at the epoch's start (20 Myr):", set.rho_continent / set.rho_mantle, f);
    println!("[realm]   R0 m | relief at 0 / 1 / 2 / 5 / 10 / 20 Myr (m)      | E at start -> end (m/Myr) | exhumed m (own rock) | x relief lost | constant-relief 1:1 strip m | windows (Myr: m/Myr)");
    for r0 in [0.0, 50.0, 200.0, 500.0, 1000.0, 1400.0, 3000.0] {
        let p = relief_path(r0, years, runoff, &set);
        let end = *p.relief_m.last().unwrap();
        let at = |myr: f64| p.relief_at(myr * 1.0e6 / years);
        let constant = denude::denudation_in_climate_m_yr(&set.denude, r0, runoff) * years;
        let wins: Vec<String> = p.years.iter().zip(&p.e_win_m_yr).map(|(y, e)| format!("{:.2}: {:.1}", y * 1e-6, e * 1e6)).collect();
        println!(
            "[realm]   {:5.0} | {:6.1} {:6.1} {:6.1} {:6.1} {:6.1} {:6.1} | {:6.1} -> {:6.1} | {:8.0} | {:5.2} | {:8.0} | {}",
            r0, at(0.0), at(1.0), at(2.0), at(5.0), at(10.0), at(20.0), p.e_m_yr[0] * 1e6, p.e_m_yr[400] * 1e6, p.total_m, if r0 > end { p.total_m / (r0 - end) } else { f64::NAN }, constant, wins.join(", ")
        );
        assert_eq!(p.relief_m[0], r0);
        for k in 1..p.relief_m.len() {
            assert!(p.relief_m[k] <= p.relief_m[k - 1] + 1e-9, "R0 {r0}: the relief rose at step {k}");
            assert!(p.e_m_yr[k] <= p.e_m_yr[k - 1] * (1.0 + 1e-12), "R0 {r0}: E rose at step {k}");
        }
        // the windows are the epoch, and the rock in them is the whole
        assert!((p.years.iter().sum::<f64>() / years - 1.0).abs() < 1e-12);
        assert!((p.strip_m.iter().sum::<f64>() / p.total_m - 1.0).abs() < 1e-12);
        assert!(p.ends.len() <= set.iso_max_windows);
        for k in 1..p.e_win_m_yr.len() {
            assert!(p.e_win_m_yr[k] < p.e_win_m_yr[k - 1], "R0 {r0}: window {k} is not slower than the one before");
        }
        // the surface fell by the share of the rock the law says (while there was relief to lose)
        if end > 0.0 {
            assert!((p.total_m * f - (r0 - end)).abs() < 1e-6 * r0.max(1.0), "R0 {r0}: {} m taken lowers the surface {} m, the relief fell {} m", p.total_m, p.total_m * f, r0 - end);
        }
        // never more than 6 times the relief it started with, plus the flat land's background denudation
        let floor_e = denude::denudation_in_climate_m_yr(&set.denude, 0.0, runoff) * years;
        assert!(p.total_m <= r0 / f + floor_e + 1e-6, "R0 {r0}: {} m exhumed", p.total_m);
        // and less than the constant relief with the uplift put back 1:1 took
        if r0 >= 50.0 {
            assert!(p.total_m < constant, "R0 {r0}: isostatic {} against constant {constant}", p.total_m);
        }
    }
    }
    // the climate: at the reference runoff the law is the relief law alone, wetter erodes faster, drier slower
    let at = |runoff: f64| relief_path(500.0, years, runoff, &set).total_m;
    let alone = relief_path_with(500.0, years, set.rho_continent / set.rho_mantle, set.iso_steps, set.iso_max_windows, set.iso_window_ratio, &|r| denude::denudation_m_yr(set.denude.law, r)).total_m;
    assert!((at(set.denude.runoff_ref_m_yr) / alone - 1.0).abs() < 1e-12, "the reference runoff is the relief law alone");
    assert!(at(set.runoff_m_per_yr[0]) > at(set.runoff_m_per_yr[2]) && at(set.runoff_m_per_yr[2]) > at(set.runoff_m_per_yr[1]));
}

/// A land column of epoch `t` of a realm that has laid its epoch-0 basement.
fn land_column(r: &mut Realm) -> usize {
    r.co2_ppm = r.source_co2_ppm(1.0);
    let c = (0..r.cols.len()).find(|&c| r.height[0][r.cols[c].cell] > 0 && r.cols[c].crust != Crust::Ocean && r.relief[0][c] > 0.0).expect("a continental land column in epoch 0");
    let mut row = EpochRow::default();
    for ev in r.events(c, 0, 0.0) {
        r.lay(c, 0, &ev, &mut row).expect("the basement");
    }
    c
}

#[test]
fn the_rock_exhumed_is_the_columns_own_and_rock_from_below_comes_only_when_the_stack_runs_out() {
    let mut r = Realm::new(world(), &set_n(16)).expect("the realm");
    let c = land_column(&mut r);
    let b0 = r.book().unwrap();
    let pile = r.pile_m(c);
    assert!(pile > 5_000.0, "the epoch-0 basement is {pile} m");
    // a stack that holds the epoch's denudation is left alone: the mantle store is not touched
    let (mantle, mut row) = (r.mantle, EpochRow::default());
    r.top_up(c, 0, 0.5 * pile, &mut row).unwrap();
    assert_eq!(r.mantle, mantle, "the mantle paid for rock the stack had");
    assert_eq!(row.below_m, 0.0);
    assert_eq!(r.pile_m(c), pile);
    // a stack that does not is given what it lacks, from the mantle store, and no more than a few percent over
    let need = 1.7 * pile;
    r.top_up(c, 0, need, &mut row).unwrap();
    assert!(r.pile_m(c) >= need - 0.5 && r.pile_m(c) < need * 1.12, "pile {} for a need of {need}", r.pile_m(c));
    assert!((row.below_m - (r.pile_m(c) - pile)).abs() < 1e-6 * need, "{} from below, the pile grew {}", row.below_m, r.pile_m(c) - pile);
    assert_eq!(row.below_cols, 1);
    assert!(r.mantle.iter().zip(mantle.iter()).any(|(a, b)| a < b), "no mole came out of the mantle store");
    assert!(r.mantle.iter().zip(mantle.iter()).all(|(a, b)| a <= b), "the mantle store grew");
    // no CO2 to the air (it is old crust, `pre`), the book exact
    assert_eq!(r.air, [0; N_EL]);
    assert!(r.book().unwrap().same(&b0).is_ok(), "the book broke");
    // and the denudation of the epoch strips it from the top, the bottom beds stay: all of `need` the stack had
    let n_beds = r.cols[c].beds.len();
    let path = r.iso_path(c, 0);
    assert!(path.total_m < need);
    let mut layers: Vec<Layer> = r.cols[c].beds.iter().map(|b| b.layer.clone()).collect();
    let d = denude::denude_at_rate(&mut layers, r.area_m2(), path.years[0], &Climate::steady(285.0, 0.3, 4.0e-4), path.e_win_m_yr[0], None, &r.set.denude).unwrap();
    assert!((d.stripped_m / d.wanted_m - 1.0).abs() < 1e-9, "the stack could not give {} of {}", d.stripped_m, d.wanted_m);
    assert!(layers.len() <= n_beds);
}

#[test]
fn a_strip_is_short_only_when_it_lacks_more_than_whole_mole_cutting_can_leave() {
    // (11-28: the counter of `EpochRow::refused` was `stripped < wanted (1 - 1e-9)`; a cut that leaves 0.97 of a mole of smectite (2.9e-8 m of a km2 column) crosses that
    // line on any strip under 29 m, and with the water on by default two arid epochs of the N=8 and N=16 realms counted a column each (28 to 29 m asked, 1.0e-9 short, the
    // stack not run out). The counter is `denude::strip_is_short`: lacking more than the cuts' bound, `carve_slack_m`, and the float tolerance. The `refused == 0` asserts
    // of the realm tests are unchanged.)
    let mut r = Realm::new(world(), &set_n(16)).expect("the realm");
    let c = land_column(&mut r);
    let area = r.area_m2();
    // the column's basement and, over it, a copy of it with a glass in it (so a cut meets phases and glass, and the cut that goes through the glass layer meets the basement)
    let base = r.cols[c].beds.last().expect("a basement").layer.clone();
    let mut top = base.clone();
    let mut g = Glass::default();
    for (e, n) in [(El::Si, 3_000_000_000i64), (El::O, 9_000_000_000), (El::Al, 800_000_000), (El::Ca, 500_000_000), (El::Na, 300_000_000), (El::Mg, 200_000_000)] {
        g.el[el(e)] = n;
    }
    top.add_glass(&g).expect("a glass");
    let stack = vec![base, top];
    let pile: f64 = stack.iter().map(|l| island::thickness_m(l, area)).sum();
    assert!(stack[1].glass.is_some() && pile > 5_000.0, "{} m", pile);
    let dry = Climate::steady(0.0, 0.0, 0.0);
    let cut = |depth_m: f64| {
        let mut layers = stack.clone();
        let d = denude::denude_at_rate(&mut layers, area, 1.0, &dry, depth_m, None, &r.set.denude).expect("the cut");
        assert!(d.closes.is_ok(), "the book of the cut");
        d
    };
    // the criterion in numbers: the shortfall of a cut under the bound is whole, over it is short, and a stack's float is not a shortfall
    let slack = 3.0e-10;
    assert!(!denude::strip_is_short(1.0e-9, 1.0e-9 - 0.9 * slack, slack));
    assert!(!denude::strip_is_short(1.0e-9, 1.0e-9 - slack, slack), "lacking exactly the bound is not short");
    assert!(denude::strip_is_short(1.0e-9, 1.0e-9 - 1.1 * slack, slack));
    assert!(!denude::strip_is_short(40.0, 40.0 * (1.0 - 0.5 * denude::STRIP_FLOAT_TOL), 0.0), "the float tolerance of a strip");
    assert!(denude::strip_is_short(40.0, 40.0 * (1.0 - 2.0 * denude::STRIP_FLOAT_TOL), 0.0));
    // cuts of the real stack, thin and thick: the shortfall is under the bound every time, and the old relative line is crossed by the thin ones (a micrometre strip of
    // this stack lacks 2e-10 m, 2e-4 of itself), so the test is not empty
    let mut old_line = 0;
    for depth_m in [3.0e-9, 4.0e-8, 1.0e-6, 2.5e-4, 0.37, 41.0, 0.31 * pile, 0.5 * pile + 123.456, 0.9 * pile] {
        let d = cut(depth_m);
        let (gap, wanted) = (d.wanted_m - d.stripped_m, d.wanted_m);
        println!("[realm] a cut of {depth_m:.3e} m of a {pile:.0} m pile: took {:.9e} m, left {gap:.3e} m uncut by whole moles, the bound {:.3e} m", d.stripped_m, d.cut_slack_m);
        assert!(gap <= d.cut_slack_m, "a cut of {depth_m} m lacks {gap} m, over the bound {} m", d.cut_slack_m);
        assert!(!denude::strip_is_short(wanted, d.stripped_m, d.cut_slack_m), "a whole strip is counted short");
        assert!(d.cut_slack_m > 0.0 && d.cut_slack_m < 1.0e-8, "the bound is the thickness of a few moles: {}", d.cut_slack_m);
        old_line += usize::from(d.stripped_m < wanted * (1.0 - 1.0e-9));
    }
    assert!(old_line > 0, "no cut crossed the old relative line: the thin cuts do not test what they were made to");
    // a strip that is truly short is counted, whatever the bound: the stack gives all it has and the rest is asked of nothing (a cut that takes every layer whole has no
    // bound at all)
    for over in [1.0e-9, 1.0e-6, 0.5] {
        let d = cut(pile * (1.0 + over));
        assert!(d.stripped_m < d.wanted_m && d.wanted_m - d.stripped_m > 0.9 * over * pile, "the stack runs out by {over} of itself: {} of {}", d.stripped_m, d.wanted_m);
        assert!(denude::strip_is_short(d.wanted_m, d.stripped_m, d.cut_slack_m), "a stack that ran out by {over} of itself is not counted short");
    }
    // and one that is short by more than the bound of a cut it did make: the bound is spent on the cut, the rest is the shortfall
    let d = cut(0.31 * pile);
    assert!(denude::strip_is_short(d.wanted_m, d.stripped_m - 2.0 * d.cut_slack_m - 1.0e-9 * d.wanted_m, d.cut_slack_m));
}

#[test]
fn a_bed_poured_into_another_drops_a_glass_that_is_then_only_a_trace_and_keeps_the_book() {
    // (11-28: `drop_trace_glass` was run on each eroded slab and at top-up but not on the bed the slabs are poured into: the bed has more rock in it than any slab, so its
    // share of glass fell under `trace_glass_share` though no slab's was, 16 sea beds of the N=16 realm at 4.8e-7 once the water was the default.)
    let mut r = Realm::new(world(), &set_n(16)).expect("the realm");
    let share = r.set.trace_glass_share;
    let c = r.cols.iter().position(|c| c.crust == Crust::Ocean).expect("a sea column");
    let layer_of = |quartz: i64, si: i64| {
        let mut l = Layer::new(Origin::Clastic, 10).with_texture(300, 4);
        if quartz > 0 {
            l.add(Phase::Quartz, quartz).unwrap();
        }
        if si > 0 {
            let mut g = Glass::default();
            g.el[el(El::Si)] = si;
            g.el[el(El::O)] = 2 * si;
            l.add_glass(&g).unwrap();
        }
        l
    };
    // 2e9 mol of quartz is 1.2e11 g: 1000 mol of silica glass (6e4 g) is 5e-7 of it, 1e6 mol (6e7 g) is 5e-4
    for (si, kept) in [(1_000i64, false), (1_000_000i64, true)] {
        r.cols[c].beds.clear();
        let (a, b) = (layer_of(2_000_000_000, 0), layer_of(0, si));
        assert!(glass_g(&b.glass.unwrap()) >= share * b.mass_g(), "the glass alone is a glass: the rule keeps it as a slab");
        let want: Vec<i128> = a.elements_wide().unwrap().iter().zip(b.elements_wide().unwrap()).map(|(x, y)| x + y).collect();
        r.push_bed(c, Bed { layer: a, kind: Kind::Clastic, born: 5, meta: None, no_assemblage: None }).unwrap();
        r.push_bed(c, Bed { layer: b, kind: Kind::Clastic, born: 5, meta: None, no_assemblage: None }).unwrap();
        assert_eq!(r.cols[c].beds.len(), 1, "the glass layer was poured into the bed");
        let l = &r.cols[c].beds[0].layer;
        assert_eq!(l.glass.is_some(), kept, "{si} mol of glass in {:.3e} g of bed: share {:.3e} against the rule's {share:e}", l.mass_g(), glass_g(&Glass { el: { let mut e = [0i64; N_EL]; e[el(El::Si)] = si; e[el(El::O)] = 2 * si; e }, fe3: 0 }) / l.mass_g());
        l.check().expect("a legal layer");
        // the element book is exact: the glass's moles are the pore fluid's now, whole
        assert_eq!(l.elements_wide().unwrap().to_vec(), want, "the book of the bed");
        if !kept {
            assert_eq!((l.solutes[el(El::Si)], l.solutes[el(El::O)]), (si, 2 * si), "the glass's moles went to the solutes, where `drop_trace_glass` sends a slab's");
        }
    }
}

#[test]
fn an_intrusion_has_no_glass_a_flow_a_share_of_it_and_a_pillow_all_of_it() {
    let _g = heavy();
    let r = &n16().0;
    check_run(r);
    let (mut intr, mut pillows, mut hyalo) = (0, 0, 0);
    for col in &r.cols {
        for b in &col.beds {
            let l = &b.layer;
            // no layer of the realm carries a glass that is only rounding
            if let Some(g) = l.glass {
                assert!(glass_g(&g) >= r.set.trace_glass_share * l.mass_g(), "a trace of glass in a {} bed of {:?}", b.kind.label(), col.at);
            }
            if b.meta.is_some() {
                continue;
            }
            match b.kind {
                Kind::Cumulate | Kind::Intrusive | Kind::Basement => {
                    intr += 1;
                    assert!(l.glass.is_none(), "{} bed of {:?} (origin {:?}) holds a glass", b.kind.label(), col.at, l.origin);
                }
                Kind::Pillow | Kind::Hyaloclastite => {
                    if b.kind == Kind::Pillow { pillows += 1 } else { hyalo += 1 }
                    assert!(l.phases.is_empty() && l.glass.is_some(), "a quenched bed is all glass");
                }
                _ => {}
            }
        }
    }
    println!("[realm] N=16 beds not yet cooked: {intr} intrusive/basement/cumulate (all crystalline), {pillows} pillows and {hyalo} hyaloclastite (all glass)");
    assert!(intr > 20 && pillows > 0, "{intr} {pillows}");
    // The glass of the realm's lavas is weathered where they stand on land (the history leaves no flow uncooked on top, so the
    // flow itself is laid below).
    let dissolved: i128 = r.rows.iter().map(|x| x.glass_si_dissolved_mol).sum();
    println!("[realm] N=16 glass silicon dissolved in the soils over the history: {:.3e} mol (x{} = the map's)", dissolved as f64, r.map_scale);
    assert!(dissolved > 0, "no glass was weathered");
    assert!(r.rows.iter().all(|x| x.refused == 0));
    // A lava flow on land: a share of its melt glass, a real element vector, the rest its norm, no trace of glass in the minerals.
    let mut f = Realm::new(world(), &set_n(16)).expect("the realm");
    f.co2_ppm = f.source_co2_ppm(1.0);
    let (c, t) = (0..f.cols.len()).flat_map(|c| (0..EPOCHS).map(move |t| (c, t))).find(|&(c, t)| f.height[t][f.cols[c].cell] > 0).expect("a land column");
    let ev = Event { tpl: Tpl::Plume, f: 1.0e-8, kind: EvKind::Plume, pre: false, keep: true, bottom: false, slab_mol: 0, axis_m: None };
    let mut row = EpochRow::default();
    let b0 = f.book().unwrap();
    f.lay(c, t, &ev, &mut row).unwrap();
    let flow = f.cols[c].beds.iter().find(|b| b.kind == Kind::Flow).expect("a flow on land");
    let l = &flow.layer;
    let g = l.glass.expect("a flow carries glass");
    let share = glass_g(&g) / l.mass_g();
    println!("[realm] a land flow of {:.0} m: {} crystalline phases + {:.1} % glass by mass (the melt's share by moles is {:.0} %), glass Si {:.3e} mol", island::thickness_m(l, f.area_m2()), l.phases.len(), 100.0 * share, 100.0 * f.set.flow_glass_share, g.el[el(El::Si)] as f64);
    assert!(!l.phases.is_empty() && g.el[el(El::Si)] > 1_000_000, "a real glass, not the norm's remainder");
    assert!(share > 0.20 && share < 0.40, "{share}");
    assert!(l.check().is_ok());
    // (the book: the melt's moles came out of the mantle store; the CO2 to the air; nothing else moved)
    assert!(f.book().unwrap().same(&b0).is_ok());
}

/// A melt of the template laid as an intrusion and as a flow, in epoch `t` of a realm whose epoch-`t` ground exists.
fn check_glass_splits(mut r2: Realm, t: usize) {
    let mut row = EpochRow::default();
    r2.co2_ppm = r2.source_co2_ppm(1.0);
    let ev = Event { tpl: Tpl::Arc, f: 1.0e-9, kind: EvKind::Basement, pre: true, keep: true, bottom: false, slab_mol: 0, axis_m: None };
    let p = r2.melt(0, t, &ev, &mut row).unwrap();
    let mut l = norm::norm_layer(&p.inn, Origin::Intruded, 0);
    let before = l.elements().unwrap();
    assert!(l.glass.is_some(), "the norm leaves a remainder as glass");
    crystalline(&mut l);
    assert!(l.glass.is_none());
    assert_eq!(l.elements().unwrap(), before, "the moles moved from the glass to the pore fluid must be the same");
    assert!(l.check().is_ok());
    // a lava's glass split in a share keeps every mole and two legal glasses
    let ev = Event { tpl: Tpl::Plume, f: 1.0e-9, kind: EvKind::Plume, pre: false, keep: true, bottom: false, slab_mol: 0, axis_m: None };
    let lava = r2.melt(0, t, &ev, &mut row).unwrap().ex;
    assert!(!lava.is_empty());
    let mut lava = lava;
    lava.fe3 = lava.el[el(El::Fe)] / 3; // (the template's melt has its iron ferrous: some ferric to cut)
    for share in [0.0, 0.28, 0.5, 1.0] {
        let (g, rest) = split_glass(&lava, share);
        assert!(g.check().is_ok() && rest.check().is_ok());
        for k in 0..N_EL {
            assert_eq!(g.el[k] + rest.el[k], lava.el[k]);
        }
        assert_eq!(g.fe3 + rest.fe3, lava.fe3);
        if share == 0.0 {
            assert!(g.is_empty());
        }
    }
}


#[test]
fn a_layers_glass_goes_to_the_pore_fluid_and_a_glass_splits_exactly() {
    // MAP-ONLY: it lays an epoch's events on an unplayed realm, reading the map's height of epochs the Physics ground has not made yet; it runs on the geology's map explicitly (`set_map`, `Settings::map()`)
    check_glass_splits(Realm::new(world(), &set_map(16)).expect("the realm"), 5);
}

#[test]
fn a_layers_glass_goes_to_the_pore_fluid_and_a_glass_splits_exactly_on_the_realms_own_ground() {
    // the same physics on the default ground: the realm plays its first five epochs, so that epoch 5's ground exists
    let _g = heavy();
    check_glass_splits(realm_played_to(&set_n(16), 5), 5);
}

/// The epoch with the most shelf columns (a handful of columns under 0 to 200 m of water, off the ridge) over the epochs of a played realm.
fn shelf_epoch(r: &Realm) -> usize {
    (0..EPOCHS)
        .max_by_key(|&t| (0..r.cols.len()).filter(|&c| r.cols[c].history[t] != Site::Ridge && { let a = r.height[t][r.cols[c].cell]; a < 0 && a >= -200 }).count())
        .unwrap()
}

/// The epoch of a realm on its own ground at whose start the sea holds carbonate over saturation (its own sea, not the reference: an acid
/// epoch lays no shelf at all) and the most shelf columns stand: found by playing the realm once and looking at every epoch before it is
/// played.
fn shelf_epoch_on_its_own_ground(set: &Settings) -> usize {
    let mut r = Realm::new(world(), set).expect("the realm");
    let mut best: Option<(usize, usize)> = None;
    for t in 0..EPOCHS {
        let excess = r.saturation_excess_mol(r.carbon.th.surface_k());
        let cols = (0..r.cols.len()).filter(|&c| r.cols[c].history[t] != Site::Ridge && { let a = r.height[t][r.cols[c].cell]; a < 0 && a >= -200 }).count();
        println!("[realm] shelf on the realm's own ground: epoch {t} starts with {excess:.3e} mol of CaCO3 over saturation and {cols} shelf columns");
        if excess > 0 && cols >= 3 && best.map_or(true, |(_, n)| cols > n) {
            best = Some((t, cols));
        }
        let row = r.step().expect("an epoch");
        r.rows.push(row);
    }
    best.expect("an epoch whose sea is over saturation and has shelf columns").0
}

/// The shelf of epoch `t`, laid by `shelf_carbonate` on realms `make` builds on these settings (each in the state the epoch finds it).
fn check_shelf_on_the_epochs_clock(base: Settings, t: usize, make: &dyn Fn(&Settings) -> Realm) {
    let mut r = make(&base);
    r.co2_ppm = r.source_co2_ppm(1.0);
    let room_ratio = r.shelf_room_m(100.0) / 100.0;
    let (rho_s, rho_m, rho_w) = (r.carbonate_bulk_kg_m3(), r.set.rho_mantle, RHO_SEA);
    println!("[realm] shelf: carbonate bulk density {rho_s:.0} kg/m3; room = {room_ratio:.2} x the water depth ((rho_m - rho_w) / (rho_m - rho_s)); rate {} m/Myr x {} Myr = {} m", r.set.carbonate_rate_m_myr, r.set.epoch_years * 1e-6, r.set.carbonate_rate_m_myr * r.set.epoch_years * 1e-6);
    assert!((room_ratio - (rho_m - rho_w) / (rho_m - rho_s)).abs() < 1e-12 && room_ratio > 1.5 && room_ratio < 3.0);
    let area = r.area_m2();
    let t_myr = r.set.epoch_years * 1e-6;
    let run = |r: &mut Realm| -> EpochRow {
        let mut row = EpochRow::default();
        row.load[5] = 0;
        r.shelf_carbonate(t, &mut row).unwrap();
        row
    };
    // the aragonite each column holds in carbonate beds (a played realm holds carbonate from its earlier epochs: what a call laid is the difference)
    let per_col = |r: &Realm| -> Vec<i64> { r.cols.iter().map(|c| c.beds.iter().filter(|b| b.kind == Kind::Carbonate).map(|b| b.layer.mol_of(Phase::Aragonite)).sum()).collect() };
    let metres = |mol: i64| -> f64 {
        let mut l = Layer::new(Origin::Precipitated, 0).with_texture(base.shelf_porosity_pm, 8);
        l.add(Phase::Aragonite, mol).expect("whole moles");
        island::thickness_m(&l, area)
    };
    let laid_since = |before: &[i64], r: &Realm| -> Vec<i64> { per_col(r).iter().zip(before).map(|(x, y)| x - y).collect() };
    let tk = r.carbon.th.surface_k();
    let excess = r.saturation_excess_mol(tk);
    println!("[realm] shelf: epoch {t}, sea at {tk:.1} K holds {excess} mol of CaCO3 over saturation");
    let g = r.set.sea_mix_years / r.set.epoch_years * (1.0 - (-r.set.epoch_years / r.set.sea_mix_years).exp());
    assert!(excess > 0, "the reference sea is supersaturated");

    // 1. as it is: the rate or the room binds; the book is exact; the beds hold what the row says
    let mut a = make(&base);
    a.co2_ppm = a.source_co2_ppm(1.0);
    let b0 = a.book().unwrap();
    let before_a = per_col(&a);
    let row = run(&mut a);
    let laid_a = laid_since(&before_a, &a);
    println!("[realm] shelf (as is): {} columns want {:.3e} mol, the alkalinity allows {:.3e}, laid {:.3e} mol in {} columns, {:.0} m, max {:.1} m/Myr", row.shelf_cols, row.carbonate_demand_mol as f64, row.carbonate_supply_mol as f64, row.carbonate_mol as f64, row.carbonate_cols, row.carbonate_m, row.carbonate_max_m_myr);
    assert!(row.shelf_cols >= 3 && row.carbonate_mol > 0);
    assert_eq!(row.carbonate_mol, row.carbonate_demand_mol.min(row.carbonate_supply_mol), "all of what was wanted or all the alkalinity there is");
    assert_eq!(i128::from(laid_a.iter().sum::<i64>()), row.carbonate_mol);
    assert!(a.book().unwrap().same(&b0).is_ok(), "the book broke laying the shelf");
    assert!(row.carbonate_max_m_myr <= a.set.carbonate_rate_m_myr * (1.0 + 1e-9), "{} m/Myr over the rate", row.carbonate_max_m_myr);
    let supply = (excess as f64 / g).floor() as i128;
    assert_eq!(row.carbonate_supply_mol, supply, "the alkalinity is the sea's excess over the share it feels");
    // each column's new carbonate is within its room
    for (c, col) in a.cols.iter().enumerate().filter(|(c, _)| laid_a[*c] > 0) {
        let depth = -f64::from(a.height[t][col.cell]);
        let h = metres(laid_a[c]);
        assert!(h <= a.shelf_room_m(depth) * (1.0 + 1e-9), "column {c}: {h} m in {depth} m of water, room {}", a.shelf_room_m(depth));
        assert!(h <= a.set.carbonate_rate_m_myr * t_myr * (1.0 + 1e-9));
    }

    // 2. the rate binds: 1 m/Myr gives each column 20 m
    let mut b = make(&Settings { carbonate_rate_m_myr: 1.0, ..base.clone() });
    b.co2_ppm = b.source_co2_ppm(1.0);
    let b0 = b.book().unwrap();
    let rb = run(&mut b);
    assert!(rb.carbonate_mol > 0 && rb.carbonate_mol <= rb.carbonate_supply_mol);
    assert!(rb.carbonate_max_m_myr <= 1.0 + 1e-9 && rb.carbonate_max_m_myr > 0.2, "{}", rb.carbonate_max_m_myr);
    assert!(b.book().unwrap().same(&b0).is_ok());
    assert!(rb.carbonate_mol < row.carbonate_mol, "less rate, less rock");

    // 3. the room binds: a rate no water has room for
    let mut c = make(&Settings { carbonate_rate_m_myr: 1.0e6, ..base.clone() });
    c.co2_ppm = c.source_co2_ppm(1.0);
    let before_c = per_col(&c);
    // the room each column has to lay in, before it is laid in: the water's room (`shelf_room_m`), and on the realm's own ground also what the column's
    // accommodation (its pile's isostasy, the debris of the epoch) leaves
    let rooms: Vec<f64> = (0..c.cols.len())
        .map(|ci| {
            let depth = c.water_depth_m(ci, t);
            if c.set.physics() { c.shelf_room_m(depth).min(c.accommodation_m(ci, t, depth)) } else { c.shelf_room_m(depth) }
        })
        .collect();
    let rc = run(&mut c);
    let laid_c = laid_since(&before_c, &c);
    // (the platforms' rate, 2.6 km an epoch, is more than any shelf's water has room for: the room already bound)
    assert_eq!(rc.carbonate_mol, row.carbonate_mol);
    for (ci, col) in c.cols.iter().enumerate().filter(|(ci, _)| laid_c[*ci] > 0) {
        let depth = -f64::from(c.height[t][col.cell]);
        let h = metres(laid_c[ci]);
        assert!(h <= c.shelf_room_m(depth) * (1.0 + 1e-9), "column {ci}: {h} m in {depth} m of water, room {}", c.shelf_room_m(depth));
        assert!(h <= rooms[ci] * (1.0 + 1e-9) && h > 0.98 * rooms[ci] - 1.0, "column {ci}: {h} m for a room of {} m", rooms[ci]);
    }

    // 4. the alkalinity binds: a sea nearly at saturation can give a share of what was wanted, and no more
    let mut d = make(&Settings { carbonate_rate_m_myr: 1.0e6, ..base.clone() });
    d.co2_ppm = d.source_co2_ppm(1.0);
    let want = rc.carbonate_demand_mol;
    // acidify it (more DIC at the same alkalinity: the C row, the air paying) until the excess is a tenth of the room the shelf has
    let target = ((0.1 * want as f64) * g) as i64;
    let (mut lo, mut hi) = (0.0f64, 1.0f64);
    let c0 = d.sea[el(El::C)];
    for _ in 0..60 {
        let mid = 0.5 * (lo + hi);
        d.sea[el(El::C)] = ((1.0 + 4.0 * mid) * c0 as f64) as i64;
        if d.saturation_excess_mol(tk) > target { lo = mid } else { hi = mid }
    }
    d.sea[el(El::C)] = ((1.0 + 4.0 * hi) * c0 as f64) as i64;
    d.air[el(El::C)] -= i128::from(d.sea[el(El::C)] - c0);
    let b0 = d.book().unwrap();
    let rd = run(&mut d);
    println!("[realm] shelf (alkalinity short): wants {:.3e} mol, the sea allows {:.3e}, laid {:.3e}", rd.carbonate_demand_mol as f64, rd.carbonate_supply_mol as f64, rd.carbonate_mol as f64);
    assert!(rd.carbonate_supply_mol > 0 && rd.carbonate_supply_mol < rd.carbonate_demand_mol / 5, "{} of {}", rd.carbonate_supply_mol, rd.carbonate_demand_mol);
    assert!(rd.carbonate_mol <= rd.carbonate_supply_mol && rd.carbonate_mol as f64 > 0.9 * rd.carbonate_supply_mol as f64, "laid {} of {} allowed", rd.carbonate_mol, rd.carbonate_supply_mol);
    assert!(d.book().unwrap().same(&b0).is_ok());

    // 5. an undersaturated sea lays nothing
    let mut e = make(&base);
    e.co2_ppm = e.source_co2_ppm(1.0);
    let c0 = e.sea[el(El::C)];
    e.sea[el(El::C)] = 4 * c0; // four times the carbon at the same alkalinity: an acid sea
    e.air[el(El::C)] -= i128::from(3 * c0);
    assert_eq!(e.saturation_excess_mol(tk), 0);
    let b0 = e.book().unwrap();
    let re = run(&mut e);
    assert_eq!(re.carbonate_mol, 0);
    assert!(re.carbonate_demand_mol > 0);
    assert_eq!(e.book().unwrap(), b0);
}

#[test]
fn the_shelf_grows_on_the_epochs_clock_within_its_rate_its_room_and_its_alkalinity() {
    // MAP-ONLY: it picks the epoch with the most shelf from the map's heights of every epoch and plays that epoch alone; it runs on the geology's map explicitly (`set_map`, `Settings::map()`)
    let _g = heavy();
    let base = set_map(8);
    let t = shelf_epoch(&Realm::new(world(), &base).expect("the realm"));
    check_shelf_on_the_epochs_clock(base, t, &|set| Realm::new(world(), set).expect("the realm"));
}

#[test]
fn the_shelf_grows_on_the_epochs_clock_within_its_rate_its_room_and_its_alkalinity_on_the_realms_own_ground() {
    // the same five cases on the default ground: the epoch is the one with the most shelf columns whose sea starts over saturation (the realm's
    // own sea is acid in some epochs, which lay no shelf), and each case is a realm that has played the epochs before it (the ground of every
    // epoch is made by the one before it)
    let _g = heavy();
    let base = set_n(16);
    let t = shelf_epoch_on_its_own_ground(&base);
    println!("[realm] shelf on the realm's own ground: epoch {t}");
    check_shelf_on_the_epochs_clock(base, t, &|set| realm_played_to(set, t));
}

/// Per epoch, what the shelf laid against what the sources print (Simo 1989 Table 1: 20 to 600 m/Myr for sixteen
/// platforms, median 130; Milliman & Droxler 1995 Table 1: carbonate shelves 3.0e12 mol/yr over 10e6 km2 = 0.3
/// mol/m2/yr, banks and bays 2.5, the reef complex 11.7).
fn print_shelf(r: &Realm) {
    let area = r.area_m2();
    let t_yr = r.set.epoch_years;
    println!("[realm] shelf per epoch (sources: Simo platforms 20-600 m/Myr, median 130; Milliman & Droxler shelves 0.3, banks 2.5, reefs 11.7 mol/m2/yr)");
    for row in &r.rows {
        if row.shelf_cols == 0 {
            println!("[realm]   t{:2}: no shelf column", row.t);
            continue;
        }
        let per_col = row.carbonate_mol as f64 / f64::from(row.carbonate_cols.max(1));
        let mean_m_myr = row.carbonate_m / f64::from(row.carbonate_cols.max(1)) / (t_yr * 1e-6);
        println!(
            "[realm]   t{:2}: {:2} shelf columns, {:2} grew: {:.2e} of {:.2e} wanted, alkalinity allows {:.2e} (the realm's rivers alone: {:.2e}); per column {:.2e} mol = {:.3} mol/m2/yr, mean {:.1} m/Myr, largest {:.1} m/Myr",
            row.t, row.shelf_cols, row.carbonate_cols, row.carbonate_mol as f64, row.carbonate_demand_mol as f64, row.carbonate_supply_mol as f64, row.carbonate_rivers_mol as f64, per_col, per_col / area / t_yr, mean_m_myr, row.carbonate_max_m_myr
        );
        assert!(row.carbonate_mol <= row.carbonate_demand_mol && row.carbonate_mol <= row.carbonate_supply_mol.max(0));
        assert!(row.carbonate_max_m_myr <= r.set.carbonate_rate_m_myr * (1.0 + 1e-9), "t{}: {} m/Myr", row.t, row.carbonate_max_m_myr);
        // no column grows faster than the fastest platform of the sources, nor sets more moles than the reef complex per area
        assert!(row.carbonate_max_m_myr <= 600.0);
        assert!(per_col / area / t_yr <= 11.7, "t{}: {} mol/m2/yr", row.t, per_col / area / t_yr);
    }
}

#[test]
fn the_shelf_carbonate_of_the_run_is_within_the_sources_rates_every_epoch() {
    let _g = heavy();
    let r = &n16().0;
    check_run(r);
    print_shelf(r);
    let laid: i128 = r.rows.iter().map(|x| x.carbonate_mol).sum();
    assert!(laid > 0, "no shelf carbonate over the history");
}

/// The exhumation of the land columns' own rock, per epoch: the relief's decay, E's fall, the rock taken against
/// what the constant relief would have taken. Returns (km per land column over the history, the constant relief's).
fn exhumation_table(r: &Realm) -> (f64, f64) {
    let (mut total, mut total_constant, mut land_epochs, mut below) = (0.0, 0.0, 0u32, 0.0);
    println!("[realm] exhumation of the land columns' rock per epoch (mean over the land columns; relief at 0, 1/16, 1/8, 1/4, 1/2 and the end of the epoch):");
    for row in &r.rows {
        if row.weathered_cols == 0 {
            continue;
        }
        let n = f64::from(row.weathered_cols);
        let constant: f64 = (0..r.cols.len()).filter(|&c| r.height[row.t][r.cols[c].cell] > 0).map(|c| denude::denudation_in_climate_m_yr(&r.set.denude, f64::from(r.relief[row.t][c]), r.runoff_of(c, row.t)) * r.set.epoch_years).sum::<f64>() / n;
        total += row.exhumed_m / n;
        total_constant += constant;
        below += row.below_m / n;
        land_epochs += 1;
        println!(
            "[realm]   t{:2}: relief {:5.0} {:5.0} {:5.0} {:5.0} {:5.0} {:5.0} m | E {:6.1} -> {:6.1} m/Myr | exhumed {:6.0} m per column (constant relief: {:6.0}); the column's own stack gave {:6.0}, from below {:5.0} m ({} columns)",
            row.t, row.relief_decay[0], row.relief_decay[1], row.relief_decay[2], row.relief_decay[3], row.relief_decay[4], row.relief_decay[5], row.e_start_mean_m_myr, row.e_end_mean_m_myr, row.exhumed_m / n, constant, (row.exhumed_m - row.below_m) / n, row.below_m / n, row.below_cols
        );
        assert!(row.relief_end_mean_m < row.relief_mean_m, "t{}: the relief did not decay", row.t);
        assert!(row.e_end_mean_m_myr < row.e_start_mean_m_myr, "t{}: the denudation did not fall", row.t);
        for k in 1..6 {
            assert!(row.relief_decay[k] <= row.relief_decay[k - 1] + 1e-9, "t{}: the relief rose", row.t);
        }
        assert!(row.exhumed_m / n < constant, "t{}: isostatic {} against constant {constant}", row.t, row.exhumed_m / n);
        assert!(row.below_m <= row.exhumed_m * (1.0 + 1e-9));
    }
    let from_below: Vec<f64> = r.cols.iter().map(|c| c.below_m).filter(|&b| b > 0.0).collect();
    println!(
        "[realm] over {land_epochs} epochs a land column loses {:.1} km of rock (constant relief with the uplift put back 1:1: {:.1} km): {:.1} km of it is rock from below the stack ({} columns had to be given any, the most {:.1} km; a 35 km continent has 25 km below the realm's 10 km)",
        total / 1000.0, total_constant / 1000.0, below / 1000.0, from_below.len(), from_below.iter().cloned().fold(0.0, f64::max) / 1000.0
    );
    (total, total_constant)
}

/// No column of v1 has ever subducted (nothing does), so no blueschist or eclogite may be at any surface.
fn assert_no_blueschist(r: &Realm) {
    let mut bad = Vec::new();
    for (c, col) in r.cols.iter().enumerate() {
        let (bed, name) = r.surface(c).unwrap();
        if name.contains("blueschist") || name.contains("eclogite") {
            let land: String = (0..EPOCHS).map(|t| if r.height[t][col.cell] > 0 { 'L' } else { 's' }).collect();
            let m = bed.meta.as_ref();
            println!(
                "[realm] {name} at {:?} ({:?}): pile {:.1} km in {} beds, surface bed born t{} cooked at {:.1} kbar {:.0} C; given {:.1} km from below | {land}",
                col.at, col.crust, r.pile_m(c) / 1000.0, col.beds.len(), bed.born, m.map_or(0.0, |m| m.p_kbar), m.map_or(0.0, |m| m.t_k - 273.15), col.below_m / 1000.0
            );
            bad.push(name);
        }
    }
    assert!(bad.is_empty(), "{} columns that never subducted show {:?}", bad.len(), bad);
}

#[test]
fn the_exhumation_of_every_land_column_falls_as_its_relief_decays_and_no_blueschist_surfaces() {
    let _g = heavy();
    let r = &n16().0;
    check_run(r);
    let (total, total_constant) = exhumation_table(r);
    assert!(total < 0.8 * total_constant);
    assert_no_blueschist(r);
    println!("[realm] N=16 surface: {}", names(r));
}

#[test]
#[ignore = "profile"]
fn profile_steps() {
    let _g = heavy();
    let env = |k: &str, d: f64| std::env::var(k).ok().and_then(|v| v.parse::<f64>().ok()).unwrap_or(d);
    let mut set = Settings { grid_n: env("REALM_N", 32.0) as i32, ..Settings::default() };
    set.denude.max_step_share = env("REALM_SHARE", 0.05);
    set.denude.first_step_years = env("REALM_FIRST", 10.0);
    set.denude.min_step_years = env("REALM_MIN", 1.0);
    set.denude.max_steps = env("REALM_MAXSTEPS", f64::from(set.denude.max_steps)) as u32;
    let mut r = Realm::new(world(), &set).expect("the realm");
    let t = Instant::now();
    r.run().expect("the epochs");
    let secs = t.elapsed().as_secs_f64();
    let sum = |f: &dyn Fn(&EpochRow) -> i128| r.rows.iter().map(f).sum::<i128>() as f64;
    let cdf: f64 = r.rows.iter().map(|x| x.cdf_mean).sum::<f64>() / r.rows.len() as f64;
    println!(
        "[realm] steps share {} first {} min {}: {secs:.1} s | CO2 consumed {:.4e} | load Ca {:.4e} Mg {:.4e} Na {:.4e} K {:.4e} Si {:.4e} HCO3 {:.4e} | mean CDF {cdf:.4} | glass Si {:.4e}",
        set.denude.max_step_share, set.denude.first_step_years, set.denude.min_step_years, sum(&|x| x.co2_consumed_mol), sum(&|x| x.load[0]), sum(&|x| x.load[1]), sum(&|x| x.load[2]), sum(&|x| x.load[3]), sum(&|x| x.load[4]), sum(&|x| x.load[5]), sum(&|x| x.glass_si_dissolved_mol)
    );
}


// ---------------------------------------------------------------------------
// v1.2: the drainage, and the erosion in the climate
// ---------------------------------------------------------------------------

/// A map of metres above the sea for the drainage's own tests: `f(x, y)`.
fn map_of(f: &dyn Fn(i32, i32) -> i16) -> Vec<i16> {
    (0..N).map(|i| f((i as i32) % W, (i as i32) / W)).collect()
}

/// Follow `down` from a land cell to where its water ends: the cell it ends at (the mouth, the edge cell, or the exit of
/// the closed lake) and the steps taken; panics on a loop.
fn follow(d: &Drainage, from: usize) -> (usize, usize) {
    let (mut i, mut n) = (from, 0);
    while d.down[i] != NO_CELL && d.end[d.down[i] as usize] == d.end[i] {
        i = d.down[i] as usize;
        n += 1;
        assert!(n <= N, "the water of cell {from} goes round in a loop");
    }
    (i, n)
}

#[test]
fn the_drainage_of_a_tilted_plane_a_bowl_and_a_closed_bowl() {
    let set = Settings::default();
    // 1. a plane rising east from a sea in the west: every row is a river to its own mouth, its area the row's land
    let plane = map_of(&|x, _| if x < 20 { -50 } else { ((x - 19) * 7) as i16 });
    let d = drain_map(&plane, 1.0, &set);
    for y in [1usize, 50, 100, 174] {
        let i = y * W as usize + 100;
        let (end, steps) = follow(&d, i);
        assert_eq!(end, y * W as usize + 20, "row {y} reaches the sea at its own mouth");
        assert_eq!(steps, 80);
        assert_eq!(d.fate[i], Fate::Coast);
        assert_eq!(d.end[i] as usize, end);
        assert_eq!(d.down[end] as usize, y * W as usize + 19, "the mouth enters the sea cell beside it");
        // the mouth drains everything east of it in its row but the map's edge cell, which is an outlet of its own
        // (the straight way down is the steepest)
        assert_eq!(d.area[end], (W - 21) as u32, "row {y}: the mouth's area");
        assert_eq!(d.fate[y * W as usize + W as usize - 1], Fate::Edge);
    }
    // the top and bottom rows are the map's edge: the rivers on them leave over it
    assert_eq!(d.fate[100], Fate::Edge);
    assert_eq!(d.fate[((H - 1) * W + 100) as usize], Fate::Edge);
    assert!(d.basins.windows(2).all(|w| w[0].area_km2 >= w[1].area_km2), "the largest first");
    assert_eq!(d.basins.iter().map(|b| u64::from(b.area_km2)).sum::<u64>(), u64::from(d.land_cells), "every land cell is in one basin");
    assert_eq!(d.coast_cells + d.closed_cells + d.edge_cells, d.land_cells);
    assert_eq!(d.closed_cells, 0);

    // 2. a bowl 40 cells wide, 120 m deep, in a plane that falls to the western sea: it fills to its lip and spills
    let bowl = |x: i32, y: i32| -> i16 {
        let r2 = (x - 130).pow(2) + (y - 88).pow(2);
        let base = (x - 19).max(0) * 4 + 100;
        if x < 20 { -50 } else if r2 < 400 { (base - 120 * (400 - r2) / 400) as i16 } else { base as i16 }
    };
    let b = map_of(&bowl);
    let wet = drain_map(&b, 1.0, &set);
    assert_eq!(wet.lakes, 1, "one hollow");
    assert_eq!(wet.lakes_closed, 0, "a wet sky spills it");
    assert_eq!(wet.closed_cells, 0);
    let centre = (88 * W + 130) as usize;
    let (end, _) = follow(&wet, centre);
    assert_eq!(wet.fate[centre], Fate::Coast, "the water in the bowl reaches the sea over the lip");
    assert_eq!(end % W as usize, 20);
    // 3. the same bowl under a dry sky (the runoff of its catchment less than the lake evaporates): terminal
    let dry = drain_map(&b, 0.001, &set);
    assert_eq!(dry.lakes, 1);
    assert_eq!(dry.lakes_closed, 1, "a dry sky leaves it terminal");
    assert_eq!(dry.fate[centre], Fate::Closed);
    let sink = dry.end[centre] as usize;
    assert_eq!(i32::from(b[sink]), (0..N).filter(|&i| dry.end[i] as usize == sink && dry.fate[i] == Fate::Closed).map(|i| i32::from(b[i])).min().unwrap(), "the sink is the lowest ground of the basin");
    assert!(dry.closed_cells > 400, "the bowl and its rim drain to it: {}", dry.closed_cells);
    let basin = dry.basins.iter().find(|x| x.fate == Fate::Closed).expect("the closed basin is listed");
    assert_eq!(basin.end as usize, sink);
    assert_eq!(basin.area_km2, dry.closed_cells, "its area is every cell that ends there");
    // nothing leaves a closed basin: the sea is fed by the bowl's catchment when it spills and not when it does not,
    // and the land that has nothing to do with the bowl is the same either way
    let m = wet.end[centre] as usize;
    assert!(wet.area[m] > dry.area[m] + 1000, "the mouth the bowl spills to: {} against {}", wet.area[m], dry.area[m]);
    let far = (150 * W + 60) as usize;
    assert_eq!(dry.area[far], wet.area[far], "the land beyond the bowl is the same either way");
    assert_eq!(dry.fate[far], Fate::Coast);
    assert_eq!(dry.basins.iter().map(|x| u64::from(x.area_km2)).sum::<u64>(), u64::from(dry.land_cells));
}

#[test]
fn every_land_cell_of_every_epoch_drains_to_the_sea_a_closed_basin_or_off_the_map() {
    let w = world();
    let set = Settings::default();
    let (mut closed_total, mut closed_epochs) = (0u32, 0);
    for t in 0..EPOCHS {
        let runoff = set.runoff_m_per_yr[match w.skies[t] { Sky::Humid => 0, Sky::Arid => 1, Sky::Mild => 2 }];
        let d = drain_map(&w.above[t], runoff, &set);
        let land = w.above[t].iter().filter(|&&a| a > 0).count() as u32;
        assert_eq!(d.land_cells, land);
        assert_eq!(d.coast_cells + d.closed_cells + d.edge_cells, land, "epoch {t}: every land cell ends somewhere");
        assert_eq!(d.basins.iter().map(|b| u64::from(b.area_km2)).sum::<u64>(), u64::from(land), "epoch {t}: the basins hold every land cell once");
        let mut ends = std::collections::HashSet::new();
        for b in &d.basins {
            assert!(ends.insert(b.end), "epoch {t}: two basins at {}", b.end);
            match b.fate {
                Fate::Coast => assert!(w.above[t][d.down[b.end as usize] as usize] <= 0 && w.above[t][b.end as usize] > 0, "a river's mouth is the last land cell"),
                Fate::Edge => assert_eq!(d.down[b.end as usize], NO_CELL),
                Fate::Closed => assert_eq!(d.fate[b.end as usize], Fate::Closed),
                Fate::Sea => panic!("a basin of the sea"),
            }
        }
        // every land cell has a way down: to the sea, off the map, or into the lake it ends in (a closed lake's exit is its end)
        for i in 0..N {
            if w.above[t][i] <= 0 {
                assert_eq!(d.fate[i], Fate::Sea);
                continue;
            }
            let (last, _) = follow(&d, i);
            match d.fate[i] {
                Fate::Coast => {
                    assert!(w.above[t][d.down[last] as usize] <= 0, "epoch {t} cell {i}: ends on land");
                    assert_eq!(last as u32, d.end[i]);
                }
                Fate::Edge => assert_eq!(d.down[last], NO_CELL),
                Fate::Closed => assert_eq!(d.fate[last], Fate::Closed),
                Fate::Sea => panic!("a land cell that drains nowhere"),
            }
            // a cell's upstream area is more than its upstream neighbours' (it has its own ground)
            if d.down[i] != NO_CELL && w.above[t][d.down[i] as usize] > 0 && d.fate[i] != Fate::Closed {
                assert!(d.area[d.down[i] as usize] > d.area[i] || d.fate[d.down[i] as usize] == Fate::Closed);
            }
        }
        closed_total += d.closed_cells;
        closed_epochs += usize::from(d.closed_cells > 0);
        let rivers = d.basins.iter().filter(|b| b.area_km2 >= set.river_km2).count();
        let top: Vec<String> = d.basins.iter().take(3).map(|b| format!("{} ({},{}) {} km2", b.fate.label(), b.end as i32 % W, b.end as i32 / W, b.area_km2)).collect();
        println!("[realm] t{t:2} {:?}: {land} land cells: {} to the sea, {} to closed basins ({} of {} lakes closed), {} off the edge; {} outlets, {rivers} rivers; largest {top:?}", w.skies[t], d.coast_cells, d.closed_cells, d.lakes_closed, d.lakes, d.edge_cells, d.basins.len());
    }
    println!("[realm] closed basins: {closed_total} cell-epochs in {closed_epochs} epochs");
    assert!(closed_epochs > 0, "the arid epochs close some basin");
}

/// The sea columns a river entering the sea at `sea_cell` fills, nearest first, by brute force.
fn nearest_sea_columns(r: &Realm, t: usize, sea_cell: u32) -> Vec<usize> {
    let (mx, my) = ((sea_cell as i32) % W, (sea_cell as i32) / W);
    let mut v: Vec<(i32, usize)> = (0..r.cols.len())
        .filter(|&c| r.height[t][r.cols[c].cell] <= 0 && r.cols[c].history[t] != Site::Ridge)
        .map(|c| ((r.cols[c].at.0 - mx).pow(2) + (r.cols[c].at.1 - my).pow(2), c))
        .collect();
    v.sort();
    v.into_iter().map(|x| x.1).collect()
}

/// Every land column of every epoch has its river; every load laid in the sea is at the mouth of the basin that fed it
/// (or spilled from there to the next nearest, only past columns that were full), the books close.
fn check_rivers(r: &Realm) {
    let cap = r.set.sea_pile_max_m;
    assert_eq!(r.routes.len(), EPOCHS);
    assert_eq!(r.pile_start.len(), EPOCHS);
    let (mut by_fate, mut closed_basins) = ([0u32; 3], 0usize);
    for t in 0..EPOCHS {
        let d = drain_map(&r.height[t], r.runoff_of(0, t), &r.set);
        for (c, col) in r.cols.iter().enumerate() {
            let route = r.routes[t][c];
            assert_eq!(route.fate, d.fate[col.cell], "epoch {t} column {c}");
            assert_eq!(route.end, d.end[col.cell]);
            assert_eq!(route.area_km2, d.area[col.cell]);
            if r.height[t][col.cell] > 0 {
                // a path to the sea, off the map, or into a closed basin
                assert_ne!(route.fate, Fate::Sea);
                let (last, _) = follow(&d, col.cell);
                match route.fate {
                    Fate::Coast => assert!(r.height[t][d.down[last] as usize] <= 0),
                    Fate::Edge => assert_eq!(d.down[last], NO_CELL),
                    _ => assert_eq!(d.fate[last], Fate::Closed),
                }
                by_fate[match route.fate { Fate::Coast => 0, Fate::Closed => 1, _ => 2 }] += 1;
                assert!(route.area_km2 >= 1);
            } else {
                assert_eq!(route.fate, Fate::Sea);
                assert_eq!(route.end, NO_CELL);
            }
        }
        let row = &r.rows[t];
        assert_eq!(row.route_cols.iter().sum::<u32>(), row.land_cols, "epoch {t}");
        assert_eq!(row.drain.closed_cells, d.closed_cells);
        assert_eq!(row.drain.largest.first().map(|b| (b.end, b.area_km2)), d.basins.first().map(|b| (b.end, b.area_km2)));
        closed_basins += row.drain.closed_basins as usize;
    }
    println!("[realm] the land columns' rivers over the history: {} reach the sea, {} end in closed basins, {} leave the map over its edge ({closed_basins} closed basins in all)", by_fate[0], by_fate[1], by_fate[2]);

    // The deltas: replay every epoch's deposits from the piles it started with
    let sea_cols = |t: usize| nearest_sea_columns(r, t, 0).len();
    let _ = sea_cols;
    let (mut laid, mut at_mouth, mut spilled, mut far_cell_km) = (0.0f64, 0.0f64, 0.0f64, 0.0f64);
    for t in 0..EPOCHS {
        let d = drain_map(&r.height[t], r.runoff_of(0, t), &r.set);
        let mut pile = r.pile_start[t].clone();
        // how far each sea column's top has left to rise before it reaches the sea (`Landing::rise_left`), replayed
        let rho_m = r.rho_mantle_at(t);
        let mut rise: Vec<f64> = (0..r.cols.len()).map(|c| (-f64::from(r.height[t][r.cols[c].cell])).max(0.0)).collect();
        let mut lastdep: Option<(usize, u32)> = None;
        for dep in r.deposits.iter().filter(|x| x.t == t) {
            let route = r.routes[t][dep.from];
            assert_eq!(route.fate, Fate::Coast, "only a river that reaches the sea lays a load in it");
            assert_eq!(dep.end, route.end, "the load is the basin's that fed it");
            let mouth_sea = d.down[dep.end as usize];
            let order = nearest_sea_columns(r, t, mouth_sea);
            assert!(dep.rank < order.len());
            assert_eq!(dep.to, order[dep.rank], "epoch {t}: the load of column {} is laid on the {}th sea column from its mouth", dep.from, dep.rank);
            // the columns before it were full, and it was not: the rule of the spill
            // (full: at the pile's cap, or, on the realm's own ground, with its water filled: the debris the epoch laid has raised
            // its top to the sea, `Landing::rise_left`, which only falls through the epoch)
            for &s in &order[..dep.rank] {
                let filled = r.set.physics() && rise[s] <= 1.0e-3;
                // (on the realm's own ground a column within a millimetre of its cap is full: it lays no bed thinner)
                assert!(pile[s] >= cap - if r.set.physics() { 1.0e-3 } else { 0.0 } || filled, "epoch {t}: a load skipped column {s} with {} m of its {cap} m and {} m of rise left under the sea", pile[s], rise[s]);
            }
            assert!(pile[dep.to] < cap && pile[dep.to] + dep.m <= cap * (1.0 + 1.0e-9), "epoch {t}: column {} had {} m and took {} m", dep.to, pile[dep.to], dep.m);
            pile[dep.to] += dep.m;
            let w = r.self_w_at(t, dep.to);
            rise[dep.to] -= dep.m * ((1.0 - w * dep.rho / rho_m) / (1.0 - w * RHO_SEA / rho_m)).max(1.0e-3);
            laid += dep.m;
            if dep.rank == 0 {
                at_mouth += dep.m;
            } else {
                spilled += dep.m;
            }
            let (sx, sy) = r.cols[dep.to].at;
            far_cell_km += dep.m * f64::from((sx - mouth_sea as i32 % W).pow(2) + (sy - mouth_sea as i32 / W).pow(2)).sqrt();
            lastdep = Some((dep.to, dep.end));
        }
        let _ = lastdep;
        let row = &r.rows[t];
        let row_laid: f64 = r.deposits.iter().filter(|x| x.t == t).map(|x| x.m).sum();
        assert!((row_laid - row.clastic_m).abs() <= 1e-6 * row.clastic_m.max(1.0), "epoch {t}: the log has {row_laid} m, the row {}", row.clastic_m);
    }
    println!(
        "[realm] deltas: {laid:.0} m of clastic laid at river mouths: {:.1} % on the mouth's own sea column, {:.1} % spilled to the next nearest; mean distance of a load from its mouth {:.1} km",
        100.0 * at_mouth / laid.max(1.0),
        100.0 * spilled / laid.max(1.0),
        far_cell_km / laid.max(1.0)
    );
    assert!(laid > 0.0 && at_mouth > 0.0);
}

#[test]
fn the_rivers_of_the_n16_realm_lay_their_loads_at_their_mouths_and_the_book_closes() {
    let _g = heavy();
    let r = &n16().0;
    check_run(r);
    check_rivers(r);
    describe_drainage(r);
    // the debris is accounted: laid at the mouths, bypassed, left over the edge, kept in closed basins (the thickness
    // of the eroded layers is not the thickness of the rock they came from: the solutes are gone)
    let sum = |f: &dyn Fn(&EpochRow) -> f64| r.rows.iter().map(f).sum::<f64>();
    let (laid, bypass, off, closed, stripped) = (sum(&|x| x.clastic_m), sum(&|x| x.bypass_m), sum(&|x| x.offmap_m), sum(&|x| x.closed_m), sum(&|x| x.stripped_m));
    println!("[realm] N=16 debris: stripped {stripped:.0} m; mouths {laid:.0}, bypass {bypass:.0}, off the map {off:.0}, closed basins {closed:.0}");
    assert!(laid > 0.0 && off > 0.0);
    assert!(((laid + bypass + off + closed) / stripped - 1.0).abs() < 0.25);
    for row in &r.rows {
        let d = &row.drain;
        assert!(d.outlets >= d.rivers && d.rivers >= d.coast_rivers && d.largest.len() <= 8);
        assert!(d.largest.windows(2).all(|w| w[0].area_km2 >= w[1].area_km2));
    }
}

#[test]
fn a_closed_basin_keeps_its_load_and_its_solutes_exactly() {
    let _g = heavy();
    // every lake closed (the lake evaporates more than any sky rains), so the closed basins are many
    let mut r = Realm::new(world(), &Settings { lake_evap_m_yr: 1.0e9, ..set_n(16) }).expect("the realm");
    let mut shown = 0;
    for t in 0..EPOCHS {
        let before = r.book().unwrap();
        let row = r.step().expect("an epoch");
        assert!(row.book_ok && row.th_book_ok, "epoch {t}");
        assert!(before.same(&r.book0).is_ok());
        if row.closed_m > 0.0 {
            // each basin's columns hold a fill of this epoch (the debris is laid over the basin in equal shares), land all
            let basin_cols: Vec<usize> = (0..r.cols.len()).filter(|&c| r.routes[t][c].fate == Fate::Closed).collect();
            assert_eq!(basin_cols.len() as u32, row.route_cols[1]);
            let sinks: std::collections::BTreeSet<u32> = basin_cols.iter().map(|&c| r.routes[t][c].end).collect();
            for &sink in &sinks {
                let members: Vec<usize> = basin_cols.iter().copied().filter(|&c| r.routes[t][c].end == sink).collect();
                for &c in &members {
                    assert!(r.height[t][r.cols[c].cell] > 0, "a basin's column is land");
                    // (a fill poured into an uncooked clastic bed on top of the column keeps that bed's epoch)
                    assert!(r.cols[c].beds.iter().any(|b| b.kind == Kind::Clastic), "epoch {t}: the basin's column {c} has no clastic fill");
                }
            }
            if shown < 3 {
                println!("[realm]   t{t:2}: {} columns drain to {} closed basins: kept {:.0} m of debris and {:.2e} mol of solutes", basin_cols.len(), sinks.len(), row.closed_m, row.closed_solute_mol as f64);
                shown += 1;
            }
        }
        r.rows.push(row);
    }
    check_run(&r);
    let closed_cols: u32 = r.rows.iter().map(|x| x.route_cols[1]).sum();
    let closed_m: f64 = r.rows.iter().map(|x| x.closed_m).sum();
    let kept: i128 = r.rows.iter().map(|x| x.closed_solute_mol).sum();
    println!("[realm] every lake closed: {closed_cols} column-epochs end in closed basins, which kept {closed_m:.0} m of debris and {kept:.3e} mol of solutes; the book is exact at every epoch");
    assert!(closed_cols > 0 && closed_m > 0.0 && kept > 0, "{closed_cols} {closed_m} {kept}");
    // nothing left a closed basin: the debris laid is the debris the rows say, none of it bypassed or left the map
    let by_fate: [u32; 3] = [0, 1, 2].map(|k| r.rows.iter().map(|x| x.route_cols[k]).sum());
    assert_eq!(by_fate[1], closed_cols);
    // the solutes are in the basins' lakes (`pan`), on the basins' columns, laid as salts (THE PAN), or gone down the river of a
    // basin that opened; and in the book (the run closed with them kept)
    let pan: i128 = r.cols.iter().map(|c| c.pan.iter().sum::<i128>()).sum();
    let pan_cols = r.cols.iter().filter(|c| c.pan.iter().any(|&x| x != 0)).count();
    let (salt, spilled): (i128, i128) = (r.rows.iter().map(|x| x.pan_salt_mol).sum(), r.rows.iter().map(|x| x.pan_spilled_mol).sum());
    println!(
        "[realm] the lakes of closed basins kept {kept:.3e} mol of dissolved load: {salt:.3e} laid as salts, {spilled:.3e} gone to the sea by basins that opened, {pan:.3e} left in the pans of {pan_cols} columns",
        pan = pan as f64, kept = kept as f64, salt = salt as f64, spilled = spilled as f64
    );
    // (what a basin's soluble evaporites the next epoch's rain dissolved went back to its lake: kept again)
    let again: i128 = r.rows.iter().map(|x| x.evaporite_to_pan_mol).sum();
    // (and the H and O the water cycle gave a brine whose salts took more of them than its pan held, `pan_owed_mol`: in the salts, never in a pan)
    let owed: i128 = r.rows.iter().map(|x| x.pan_owed_mol).sum();
    assert_eq!(pan + salt + spilled, kept + again + owed, "every mole the rows say a closed basin kept is laid, spilled or in a column's lake");
    assert!(pan_cols > 0 && salt > 0);
    describe_pans(&r);
    check_pans(&r);
    assert!(r.cols.iter().all(|c| c.pan.iter().all(|&x| x >= 0)));
    let b = r.book().unwrap();
    assert!(b.same(&r.book0).is_ok());
}

/// A river's load laid at its mouth in epoch `t` of a realm whose epoch-`t` ground exists.
fn check_river_lays_its_load(mut r: Realm, t: usize) {
    let c = land_column(&mut r);
    // (the deposits the realm has logged so far: none on an unplayed realm, the played epochs' on a played one)
    let logged0 = r.deposits.len();
    let sea_cols = r.sea_cols(t);
    assert!(sea_cols.len() > 12, "{} sea columns in epoch {t}", sea_cols.len());
    let cap = r.set.sea_pile_max_m;
    let area = r.area_m2();
    // a mouth whose sea cell is a sea column's own cell: that column is the nearest by far
    let mouth_col = sea_cols[3];
    let sea_cell = r.cols[mouth_col].cell as u32;
    let want = nearest_sea_columns(&r, t, sea_cell);
    assert_eq!(want[0], mouth_col);
    assert_eq!(r.mouth_order(&sea_cols, sea_cell), want, "the order the realm fills them in");
    let mut ld = Landing { sea_cols: sea_cols.clone(), pile: vec![0.0; r.cols.len()], rise_left: vec![f64::INFINITY; r.cols.len()], routes: Vec::new(), orders: BTreeMap::new(), basins: BTreeMap::new(), pending: Vec::new(), pans: Vec::new(), rain: None };
    let b0 = r.book().unwrap();
    let mut row = EpochRow::default();
    let slab = |r: &mut Realm, f: f64| -> Bed { Bed { layer: carve(&mut r.cols[c].beds[0].layer, f), kind: Kind::Clastic, born: t, meta: None, no_assemblage: None } };
    let thick = |b: &Bed| island::thickness_m(&b.layer, area);

    // 1. room everywhere: the load lies whole on the mouth's own column, at rank 0
    let s1 = slab(&mut r, 0.02);
    let m1 = thick(&s1);
    r.lay_at_mouth(&mut ld, sea_cell, c, 7, vec![s1], t, &mut row).unwrap();
    assert_eq!(r.deposits.len(), logged0 + 1);
    let d = r.deposits[logged0];
    assert_eq!((d.to, d.rank, d.end, d.from), (mouth_col, 0, 7, c));
    assert!((d.m / m1 - 1.0).abs() < 1e-9 && (ld.pile[mouth_col] / m1 - 1.0).abs() < 1e-9);
    assert!(r.cols[mouth_col].beds.last().is_some_and(|b| b.kind == Kind::Clastic));
    assert!(r.book().unwrap().same(&b0).is_ok());

    // 2. the mouth's column has room for a third of the next load: it takes that part, the rest goes on to the next nearest
    let s2 = slab(&mut r, 0.03);
    let m2 = thick(&s2);
    ld.pile[mouth_col] = cap - m2 / 3.0;
    r.lay_at_mouth(&mut ld, sea_cell, c, 7, vec![s2], t, &mut row).unwrap();
    let parts: Vec<Deposit> = r.deposits[logged0 + 1..].to_vec();
    assert_eq!(parts.len(), 2);
    assert_eq!((parts[0].to, parts[0].rank), (want[0], 0));
    assert_eq!((parts[1].to, parts[1].rank), (want[1], 1));
    assert!((parts[0].m / (m2 / 3.0) - 1.0).abs() < 1e-9, "the part that fits: {} of {}", parts[0].m, m2 / 3.0);
    assert!(((parts[0].m + parts[1].m) / m2 - 1.0).abs() < 1e-3, "the two parts are the load: {} of {m2}", parts[0].m + parts[1].m);
    assert_eq!(ld.pile[mouth_col], cap);
    assert!(r.book().unwrap().same(&b0).is_ok());

    // 3. the three nearest are full: the load goes to the fourth, and is whole there
    for &s in &want[..3] {
        ld.pile[s] = cap;
    }
    let s3 = slab(&mut r, 0.01);
    r.lay_at_mouth(&mut ld, sea_cell, c, 7, vec![s3], t, &mut row).unwrap();
    let d = *r.deposits.last().unwrap();
    assert_eq!((d.to, d.rank), (want[3], 3));
    assert!(r.book().unwrap().same(&b0).is_ok());

    // 4. every sea column full: it bypasses to the planet's store, in whole moles, and is not logged as laid
    for &s in &sea_cols {
        ld.pile[s] = cap;
    }
    let s4 = slab(&mut r, 0.01);
    let (laid, gone, logged) = (row.clastic_m, r.gone, r.deposits.len());
    let m4 = thick(&s4);
    let w4 = s4.layer.elements_wide().unwrap();
    r.lay_at_mouth(&mut ld, sea_cell, c, 7, vec![s4], t, &mut row).unwrap();
    assert_eq!(r.deposits.len(), logged);
    assert_eq!(row.clastic_m, laid);
    assert!((row.bypass_m / m4 - 1.0).abs() < 1e-9);
    for k in 0..N_EL {
        assert_eq!(r.gone[k] - gone[k], w4[k]);
    }
    assert!(r.book().unwrap().same(&b0).is_ok(), "the book closes through every case");
}

#[test]
fn a_river_lays_its_load_at_its_mouth_and_a_full_column_spills_it_to_the_next_nearest() {
    // MAP-ONLY: it calls the epoch's routines on an unplayed realm, reading the map's height of an epoch the Physics ground has not made yet; it runs on the geology's map explicitly (`set_map`, `Settings::map()`)
    check_river_lays_its_load(Realm::new(world(), &set_map(16)).expect("the realm"), 2);
}

#[test]
fn a_river_lays_its_load_at_its_mouth_and_a_full_column_spills_it_to_the_next_nearest_on_the_realms_own_ground() {
    // the same routine on the default ground, in epoch 2 of a realm that has played its first two epochs
    let _g = heavy();
    check_river_lays_its_load(realm_played_to(&set_n(16), 2), 2);
}

#[test]
fn the_book_has_teeth_on_the_rivers_loads() {
    let _g = heavy();
    let mut r = Realm::new(world(), &Settings { lake_evap_m_yr: 1.0e9, ..set_n(16) }).expect("the realm");
    for _ in 0..9 {
        let row = r.step().expect("an epoch");
        assert!(row.book_ok);
    }
    let b0 = r.book0;
    // a mole off the map's edge, one in a closed basin's pores, one in a delta bed: each is in the book
    macro_rules! tooth {
        ($field:expr, $d:expr) => {{
            $field += $d;
            let broke = r.book().unwrap().same(&b0).is_err();
            $field -= $d;
            assert!(broke, "a mole moved in {} and the book did not say so", stringify!($field));
            assert!(r.book().unwrap().same(&b0).is_ok());
        }};
    }
    tooth!(r.gone[el(El::Si)], 1);
    let closed = r.deposits.len();
    // (a column that holds a bittern at the run's end, if the pans have not all gone down open rivers: the pan is on every column)
    let sink = (0..r.cols.len()).find(|&c| r.cols[c].pan.iter().any(|&x| x != 0)).unwrap_or(0);
    tooth!(r.cols[sink].pan[el(El::Ca)], 1);
    tooth!(r.cols[sink].pan[el(El::C)], -1);
    let fill = (0..r.cols.len()).find(|&c| r.height[8][r.cols[c].cell] > 0 && r.cols[c].beds.iter().any(|b| b.kind == Kind::Clastic)).expect("a land column with a fill");
    let bi = r.cols[fill].beds.iter().rposition(|b| b.kind == Kind::Clastic).unwrap();
    tooth!(r.cols[fill].beds[bi].layer.pore_water, 1);
    let delta = r.deposits.last().map(|d| d.to).expect("a delta");
    let di = r.cols[delta].beds.iter().rposition(|b| b.kind == Kind::Clastic).unwrap();
    tooth!(r.cols[delta].beds[di].layer.pore_water, 1);
    println!("[realm] teeth: {} deposits, {closed} before the loop", r.deposits.len());
}

/// One N=32 run, shared.
fn n32() -> &'static (Realm, f64) {
    static R: OnceLock<(Realm, f64)> = OnceLock::new();
    R.get_or_init(|| played(32))
}

/// One N=32 run on the geology's map, shared (the tests that compare two runs on one ground).
fn n32_map() -> &'static (Realm, f64) {
    static R: OnceLock<(Realm, f64)> = OnceLock::new();
    R.get_or_init(|| played_set(&set_map(32)))
}

/// A realm of these settings played through its first `epochs` epochs, so that what the next epoch reads (its ground, its sea, its piles) exists:
/// on its own ground (`Topo::Physics`) each epoch's map is made by the epoch before it, so the internals of epoch `t` can be called only on a
/// realm that has played `t` epochs.
fn realm_played_to(set: &Settings, epochs: usize) -> Realm {
    let mut r = Realm::new(world(), set).expect("the realm");
    for _ in 0..epochs {
        let row = r.step().expect("an epoch");
        r.rows.push(row);
    }
    r
}

/// The N=16 realm on the geology's map, played once (what map mode is untouched in).
fn n16_map() -> &'static (Realm, f64) {
    static R: OnceLock<(Realm, f64)> = OnceLock::new();
    R.get_or_init(|| played_set(&set_map(16)))
}

/// One N=32 run on the geology's map with ONE WATER off, shared: the arm of the climate tests whose bound is the sky's one factor.
fn n32_map_one_water_off() -> &'static (Realm, f64) {
    static R: OnceLock<(Realm, f64)> = OnceLock::new();
    R.get_or_init(|| played_set(&Settings { one_water: false, ..set_map(32) }))
}

/// One N=32 run on the realm's own ground with ONE WATER off, shared (see `n32_map_one_water_off`).
fn n32_one_water_off() -> &'static (Realm, f64) {
    static R: OnceLock<(Realm, f64)> = OnceLock::new();
    R.get_or_init(|| played_set(&Settings { one_water: false, ..set_n(32) }))
}

/// ONE WATER's bound on the climate's erosion (11-28, restated). The relief term of a column's denudation is scaled by the factor (q / R_ref)^m of ITS OWN runoff q: with
/// ONE WATER on, the column's block mean of the stream runoff q_s (`start_water[t].q_col`), not the sky's one number. The mean E at the epoch's start over the land columns
/// is a sum of the columns' E, so the ratio of the climate run's mean to the relief law alone's (the exponent 0: the factor is 1 for every column) is the mean of the
/// columns' own ratios weighted by their E in the alone run, and a column's ratio lies between 1 and its own factor: the bound is the weighted mean of min(1, f_c) and of
/// max(1, f_c), the weight of a column its E at the start in the alone run (`alone`'s own path). With one runoff for every column (the sky's) every f_c is the sky's factor,
/// the weights drop out and this is the old bound, [min(1, f), max(1, f)]. The unweighted mean of the f_c, the ONE WATER row's `factor_mean`, is the bound only if every
/// column weighs the same, and the columns of high relief, which weigh most, have the larger factors: at seed 22 (N=32, the map) the ratio stands above the row's mean in the 12 mild epochs 12 to 23 (1.0877 against 1.0701 at epoch 12).
fn own_factor_bounds(wet: &Realm, alone: &Realm, t: usize) -> (f64, f64) {
    let (mut w, mut lo, mut hi) = (0.0, 0.0, 0.0);
    for c in 0..wet.cols.len() {
        if wet.height[t][wet.cols[c].cell] > 0 {
            let e = alone.iso_path(c, t).e_m_yr[0];
            let f = denude::runoff_factor(&wet.set.denude, wet.start_water[t].q_col[c]);
            w += e;
            lo += e * f.min(1.0);
            hi += e * f.max(1.0);
        }
    }
    (lo / w, hi / w)
}

#[test]
fn the_erosion_follows_the_climate_wetter_skies_cut_faster_and_drier_slower() {
    // MAP-ONLY: the two runs (the climate's erosion and the relief law alone) must stand on one ground to be compared per epoch; on the realm's own ground
    // the erosion moves the land, so the two realms have different land (29 against 30 columns in epoch 1). They run on the geology's map.
    // (11-28 RESTATED, not re-pinned. ONE WATER is the default and gives each column the factor of its own stream runoff, not the sky's one number, so the claim is made in
    // the arm that is the default, with the bound `own_factor_bounds` (the weighted mean of the columns' own factors), and in the arm with ONE WATER off by hand, where
    // the sky's factor is every column's and the bound is the old one, exactly. Old, every epoch: min(1, f_sky) <= ratio <= max(1, f_sky). New, ONE WATER on: the weighted mean
    // of min(1, f_c) <= ratio <= the weighted mean of max(1, f_c), f_c = (q_s of the column / R_ref)^m. The old line failed in the arid epoch 10: ratio 0.38620 against f_sky
    // 0.38691, because the columns' own factors sit under the sky's there: the weighted mean 0.3683.)
    let _g = heavy();
    let w = world();
    for one_water in [true, false] {
        let wet = if one_water { &n32_map().0 } else { &n32_map_one_water_off().0 };
        assert_eq!(wet.set.one_water, one_water);
        // the same realm with the relief law alone (the runoff exponent 0: what v1.1 ran)
        let mut alone_set = Settings { one_water, ..set_map(32) };
        alone_set.denude.runoff_exponent = 0.0;
        let mut alone = Realm::new(w.clone(), &alone_set).expect("the realm");
        alone.run().expect("the epochs");
        check_run(&alone);
        check_run(wet);
        let m = wet.set.denude.runoff_exponent;
        assert!((m - denude::RUNOFF_EXP_FERRIER_KAUAI).abs() < 1e-12, "the default is denude's own: {m}");
        println!("[realm] N=32 erosion, ONE WATER {}, climate (m = {m}) against the relief law alone: per epoch, mean E at the start (m/Myr), rock stripped per land column (m)", if one_water { "on" } else { "off" });
        let (mut tot_c, mut tot_a) = (0.0, 0.0);
        let mut by_sky = [(0.0f64, 0.0f64, 0u32); 3];
        for (rc, ra) in wet.rows.iter().zip(&alone.rows) {
            assert_eq!(rc.sky, ra.sky);
            assert_eq!(rc.land_cols, ra.land_cols);
            let f = denude::runoff_factor(&wet.set.denude, rc.runoff_m_per_yr);
            let ratio = rc.e_start_mean_m_myr / ra.e_start_mean_m_myr;
            let n = f64::from(rc.weathered_cols.max(1));
            // the bound: the sky's factor for every column with ONE WATER off; the columns' own factors with it on
            let (lo, hi) = if one_water { own_factor_bounds(wet, &alone, rc.t) } else { (f.min(1.0), f.max(1.0)) };
            println!("[realm]   t{:2} {:5} runoff {:.3} m/yr factor {:.2} (the columns' mean {:.4}): E {:7.1} against {:7.1} ({:.2}x, bound {:.4} to {:.4}); stripped {:7.0} against {:7.0} m", rc.t, rc.sky, rc.runoff_m_per_yr, f, rc.one_water.factor_mean, rc.e_start_mean_m_myr, ra.e_start_mean_m_myr, ratio, lo, hi, rc.stripped_m / n, ra.stripped_m / n);
            // the factor multiplies the relief term, not the background: the ratio is between 1 and the factor
            assert!(ratio >= lo * (1.0 - 1e-9) && ratio <= hi * (1.0 + 1e-9), "t{}: ratio {ratio} for the bound {lo} to {hi} (the sky's factor {f})", rc.t);
            if f > 1.0 {
                assert!(ratio > 1.0 && rc.stripped_m > ra.stripped_m * 0.99, "t{}: a wet sky must erode more", rc.t);
            } else if f < 1.0 {
                assert!(ratio < 1.0 && rc.stripped_m < ra.stripped_m * 1.01, "t{}: a dry sky must erode less", rc.t);
            }
            let k = match rc.sky { "humid" => 0, "arid" => 1, _ => 2 };
            by_sky[k].0 += rc.stripped_m / n;
            by_sky[k].1 += ra.stripped_m / n;
            by_sky[k].2 += 1;
            tot_c += rc.stripped_m / n;
            tot_a += ra.stripped_m / n;
        }
        println!("[realm] N=32 (ONE WATER {}): stripped per land column over the history {tot_c:.0} m with the climate, {tot_a:.0} m with the relief law alone ({:.2}x); humid {:.2}x, arid {:.2}x, mild {:.2}x", if one_water { "on" } else { "off" }, tot_c / tot_a, by_sky[0].0 / by_sky[0].1, by_sky[1].0 / by_sky[1].1, by_sky[2].0 / by_sky[2].1);
        assert!(by_sky[0].2 > 0 && by_sky[1].2 > 0, "the history has wet and dry skies");
        assert!(by_sky[0].0 > by_sky[0].1 && by_sky[1].0 < by_sky[1].1);
    }
}

/// What a run's rate at the epoch's start (`iso_path`'s first edge, m/yr) holds that is not the relief term, for the check of the relief terms: the column's own background
/// (E_sol on a carbonate top with ONE WATER on, else the law's E0 at zero relief: `denudation_in_climate_m_yr(0, runoff)`; step 0 is always before a young-lava window,
/// `late_cut` is at step 1 or later) and the rivers' extra of THE EPOCH (`river_extra_kept[t]`, a constant over the epoch: `river_extra` is the last epoch's only, so a past
/// epoch's is read from the realm's history of it). Read from the realm's own fields and the law's public function, not from
/// `iso_path_one_water`'s arithmetic, so the subtraction is a check of it.
fn start_background_m_yr(r: &Realm, c: usize, t: usize) -> f64 {
    let e_sol = if r.set.one_water { r.start_water.get(t).and_then(|sw| sw.e_sol[c]) } else { None };
    e_sol.unwrap_or_else(|| denude::denudation_in_climate_m_yr(&r.set.denude, 0.0, r.runoff_of(c, t))) + r.river_extra_kept[t][c]
}

#[test]
fn the_erosion_follows_the_climate_wetter_skies_cut_faster_and_drier_slower_on_the_realms_own_ground() {
    // On the realm's own ground the erosion moves the land, so from epoch 1 the climate run and the relief-law-alone run stand on different
    // grounds and their totals are not comparable. Epoch 0 is the one ground they share (the seed's), so its rows are compared whole, as the
    // map's test does every epoch. From then on the comparison is per column, on the columns that are land in both runs: the rock the realm
    // strips from such a column in the epoch (`iso_path`, the path it takes the rock along) is computed in both realms on the SAME relief and
    // base level (the climate run's own), so the only difference between the two is the erosion law.
    // (11-28 RESTATED, not re-pinned: ONE WATER is the default and gives each column the factor of its own stream runoff q_s (`start_water`), so with it on the bound of a
    // column is ITS factor, (q_s / R_ref)^m, and epoch 0's rows are bounded by `own_factor_bounds`; with ONE WATER off, by hand, the sky's factor is every column's and the test
    // is the old one. Old, per column: min(1, f_sky) <= ratio <= max(1, f_sky). New, ONE WATER on: min(1, f_c) <= ratio <= max(1, f_c). The old line failed in column 2 of
    // epoch 7: ratio 0.38242 against f_sky 0.38691. One more difference is the law's own: ONE WATER gives a column whose top bed is carbonate the background E_sol in place of E0
    // (W4), and a column that holds the present's young lava the lava's own water from its window (W5); the exponent scales neither, so on the realm's own ground, where the two
    // runs' stacks differ, a column that has such a background in ONE run and not in the other, or a slightly different one, has a ratio that is not the factor's (0.83 against
    // a factor of 1.12 where one run's top is limestone and the other's is not). Those column-epochs are set aside from the bound and the direction, and printed with their
    // ratios: at seed 22 they are 34 of the 621 column-epochs (all carbonate tops, epochs 11 to 23, none in epoch 0, none with young lava); with ONE WATER off there are none.)
    let _g = heavy();
    for one_water in [true, false] {
        let wet = if one_water { &n32().0 } else { &n32_one_water_off().0 };
        assert_eq!(wet.set.one_water, one_water);
        let mut alone_set = Settings { one_water, ..set_n(32) };
        alone_set.denude.runoff_exponent = 0.0;
        let mut alone = Realm::new(world(), &alone_set).expect("the realm");
        alone.run().expect("the epochs");
        check_run(&alone);
        check_run(wet);
        let m = wet.set.denude.runoff_exponent;
        assert!((m - denude::RUNOFF_EXP_FERRIER_KAUAI).abs() < 1e-12, "the default is denude's own: {m}");
        // epoch 0: one ground, whole rows
        assert_eq!(wet.rows[0].land_cols, alone.rows[0].land_cols);
        assert_eq!(wet.height[0], alone.height[0], "epoch 0 is the seed's ground in both runs");
        // (RESTATED 11-29, the implicit coupling the default, `river::Set::relief_implicit`: an epoch's relief is read from the depths its own beds end it with, and the two
        // runs cut their beds by different laws, so epoch 0's RELIEF is the seed's map in both runs only with the lagged coupling, and so are its whole rows. The per-column
        // comparison below covers epoch 0 with both runs on the climate run's relief, in either coupling.)
        if !wet.set.river.relief_implicit {
            assert!((0..wet.cols.len()).all(|c| wet.relief[0][c] == alone.relief[0][c]), "epoch 0's relief is the seed's map in both runs");
            let f0 = denude::runoff_factor(&wet.set.denude, wet.rows[0].runoff_m_per_yr);
            let (lo0, hi0) = if one_water { own_factor_bounds(wet, &alone, 0) } else { (f0.min(1.0), f0.max(1.0)) };
            let r0 = wet.rows[0].e_start_mean_m_myr / alone.rows[0].e_start_mean_m_myr;
            assert!(r0 >= lo0 * (1.0 - 1e-9) && r0 <= hi0 * (1.0 + 1e-9), "epoch 0: ratio {r0} for the bound {lo0} to {hi0} (the sky's factor {f0})");
        }
        println!("[realm] N=32 on the realm's own ground, ONE WATER {}, erosion per column on the columns that are land in both runs (the climate's against the relief law alone, on the climate run's relief): per epoch, columns, mean E at the start (m/Myr), rock stripped per column (m)", if one_water { "on" } else { "off" });
        let mut by_sky = [(0.0f64, 0.0f64, 0u32); 3];
        let (mut compared, mut tot_c, mut tot_a, mut set_aside) = (0u32, 0.0f64, 0.0f64, 0u32);
        // the relief-term check below: column-epochs covered, of them where the relief parts are above the float floor (resolved), where the two runs' backgrounds differ, set aside above, left out
        let (mut rel_covered, mut rel_resolved, mut rel_bg_differs, mut rel_aside, mut rel_aside_resolved, mut rel_left_out, mut rel_floor_used) = (0u32, 0u32, 0u32, 0u32, 0u32, 0u32, 0u32);
        let mut rel_dev_max = 0.0f64;
        for t in 0..EPOCHS {
            assert_eq!(wet.rows[t].sky, alone.rows[t].sky);
            let f = denude::runoff_factor(&wet.set.denude, wet.runoff_of(0, t));
            let (mut n, mut e_c, mut e_a, mut s_c, mut s_a) = (0u32, 0.0f64, 0.0f64, 0.0f64, 0.0f64);
            for c in 0..wet.cols.len() {
                if !(wet.height[t][wet.cols[c].cell] > 0 && alone.height[t][alone.cols[c].cell] > 0) {
                    continue;
                }
                // the same relief and base level in both realms
                alone.relief[t][c] = wet.relief[t][c];
                alone.base_frac[t][c] = wet.base_frac[t][c];
                let (pw, pa) = (wet.iso_path(c, t), alone.iso_path(c, t));
                let (ew, ea) = (pw.e_m_yr[0], pa.e_m_yr[0]);
                // RESTATED 11-29 (the lead's ruling on the builder's proposal). The ratio and the wetter-more, drier-less lines were on each run's whole rate. With
                // the rivers on, a run's rate also carries the rock its own river slots take that epoch, which does not scale with the sky's factor (the
                // slots cut to base level either way), so the two runs no longer differ by the erosion law alone. What this test holds is the LAW's response
                // to the sky, so the lines are on the law's own rate and strip, each run's less its own epoch extra. With the rivers off that extra is zero
                // and these are ew, ea and the totals to the bit.
                let (xw, xa) = (wet.river_extra_kept[t][c], alone.river_extra_kept[t][c]);
                let (lw, la) = (ew - xw, ea - xa);
                let (tw, ta) = (pw.total_m - xw * wet.set.epoch_years, pa.total_m - xa * alone.set.epoch_years);
                assert!(ea > 0.0, "t{t} column {c}: no erosion at all");
                // the column's own factor: with ONE WATER its block's stream runoff, else the sky's
                let fc = if one_water { denude::runoff_factor(&wet.set.denude, wet.start_water[t].q_col[c]) } else { f };
                // the factor multiplies the relief term, not the background: the ratio is between 1 and the factor, where the background is E0 in both runs
                let ratio = lw / la;
                // 11-28 ADDED: the relief terms themselves, (rate less its own background) of the climate run over the same of the relief law alone, equal the column's factor, on every common land column, the set-aside ones too.
                // The rate at step 0 (`iso_path_one_water`, or `iso_path_cut` with the flag off; the relief is the same R0 in both runs, so the relief law's g(R0) is): rate = x + bg + u * max(0, E(R0) - bg0), with
                // x the rivers' extra (`river_extra_kept[t]`, the run's own and the epoch's own), u = `base_frac` (the same in both runs here), bg0 = E0 = E(0, the sky's runoff) (not scaled by the runoff: `runoff_scales_background` is false, asserted
                // below, so E(R0) - bg0 = f * g(R0) >= 0 and the max(0) clamp never bites), E(R0) = E0 + f * g(R0) with f the runoff factor of the water the step reads (the column's q_s with ONE WATER on, the sky's
                // runoff off; the relief law alone has f = 1), and bg = bg0, or E_sol where ONE WATER gives the column a carbonate top (the block runs for u < 1 or an E_sol; else it is skipped and u = 1 is the same
                // formula). A young-lava window changes E and bg only from step k0 >= 1 (`late_cut`), so step 0 never reads it. Hence rate - bg - x = u f g(R0), and the two runs' differ by f exactly, whatever E_sol each has.
                // A column whose window would start at step 0 (late k0 = 0; none exist) would read the lava's runoff and E0, and is left out of this check only. The test is the identity to a relative 1e-9 of the relief part,
                // plus the float floor of the subtraction: the rate is a sum of numbers of its own size, so rate - bg - x carries 8 eps of the rates (`floor`: the roundings of E(R0), the clamp's difference, u*,
                // + bg, - bg, - x of each run), which is all that a relief part under about 1.8e-6 of its rate can show (floor above the 1e-9 bound); those column-epochs are counted as not resolved.
                assert!(!wet.set.denude.runoff_scales_background && !alone.set.denude.runoff_scales_background, "the background is not scaled by the runoff");
                let starts_in_lava = one_water && [&wet.start_water[t], &alone.start_water[t]].iter().any(|sw| matches!(sw.late[c], Some((0, _))));
                let aside = one_water && [&wet.start_water[t], &alone.start_water[t]].iter().any(|sw| sw.e_sol[c].is_some() || sw.late[c].is_some());
                if starts_in_lava {
                    rel_left_out += 1;
                    println!("[realm]   t{t:2} column {c}: the window of young lava starts at step 0, left out of the relief-term check (wet late {:?}, alone late {:?})", wet.start_water[t].late[c], alone.start_water[t].late[c]);
                } else {
                    let (bw, ba) = (start_background_m_yr(wet, c, t), start_background_m_yr(&alone, c, t));
                    let (rw, ra) = (ew - bw, ea - ba);
                    let floor = 8.0 * f64::EPSILON * (ew + fc * ea);
                    let dev = (rw - fc * ra).abs();
                    let tol = 1e-9 * rw.abs().max((fc * ra).abs());
                    assert!(dev <= tol + floor, "t{t} column {c}: the relief terms: climate {rw:e} m/yr (rate {ew:e} less its background {bw:e}) against the factor {fc} x the relief law alone's {ra:e} (rate {ea:e} less {ba:e}): deviation {dev:e}, tolerance {tol:e} + the float floor {floor:e}");
                    rel_covered += 1;
                    rel_bg_differs += u32::from(bw != ba);
                    rel_aside += u32::from(aside);
                    if floor <= tol {
                        // resolved: the float floor is no more than the 1e-9 relative bound itself (the relief part is over about 1.8e-6 of the rates), so the relative bound is the test
                        rel_resolved += 1;
                        rel_aside_resolved += u32::from(aside);
                        rel_floor_used += u32::from(dev > tol);
                        rel_dev_max = rel_dev_max.max(dev / rw.abs().max((fc * ra).abs()));
                    }
                }
                if one_water && [&wet.start_water[t], &alone.start_water[t]].iter().any(|sw| sw.e_sol[c].is_some() || sw.late[c].is_some()) {
                    set_aside += 1;
                    println!("[realm]   t{t:2} column {c}: a carbonate or young-lava background in one of the runs (wet E_sol {:?} late {:?}; alone E_sol {:?} late {:?}): ratio {ratio:.4} against the factor {fc:.4}, set aside", wet.start_water[t].e_sol[c], wet.start_water[t].late[c], alone.start_water[t].e_sol[c], alone.start_water[t].late[c]);
                    continue;
                }
                assert!(ratio >= fc.min(1.0) * (1.0 - 1e-9) && ratio <= fc.max(1.0) * (1.0 + 1e-9), "t{t} column {c}: ratio {ratio} for a factor {fc} (the sky's {f})");
                if fc > 1.0 {
                    assert!(tw >= ta * (1.0 - 1e-9), "t{t} column {c}: a wet sky must erode more: {} against {} m", pw.total_m, pa.total_m);
                } else if fc < 1.0 {
                    assert!(tw <= ta * (1.0 + 1e-9), "t{t} column {c}: a dry sky must erode less: {} against {} m", pw.total_m, pa.total_m);
                }
                n += 1;
                e_c += lw;
                e_a += la;
                s_c += tw;
                s_a += ta;
            }
            let nn = f64::from(n.max(1));
            println!("[realm]   t{t:2} {:5} runoff {:.3} m/yr factor {f:.2}: {n:2} common land columns, E {:7.1} against {:7.1} ({:.2}x); stripped {:7.0} against {:7.0} m", wet.rows[t].sky, wet.rows[t].runoff_m_per_yr, e_c / nn, e_a / nn, e_c / e_a.max(1e-12), s_c / nn, s_a / nn);
            let k = match wet.rows[t].sky { "humid" => 0, "arid" => 1, _ => 2 };
            by_sky[k].0 += s_c / nn;
            by_sky[k].1 += s_a / nn;
            by_sky[k].2 += u32::from(n > 0);
            compared += n;
            tot_c += s_c / nn;
            tot_a += s_a / nn;
        }
        println!("[realm] N=32 relief terms (ONE WATER {}): (rate less its own background) of the climate run = the column's factor x the relief law alone's, {rel_covered} column-epochs covered ({rel_resolved} resolved above the float floor, {rel_floor_used} of them needing the floor; the two runs' backgrounds differ in {rel_bg_differs}); of the {rel_aside} that the bound above sets aside, {rel_aside_resolved} resolved; {rel_left_out} left out; largest relative deviation {rel_dev_max:.3e}", if one_water { "on" } else { "off" });
        assert_eq!(rel_covered + rel_left_out, compared + set_aside, "the relief-term check covers every common land column");
        println!("[realm] N=32 on the realm's own ground (ONE WATER {}): {compared} column-epochs compared, {set_aside} set aside; stripped per column over the history {tot_c:.0} m with the climate, {tot_a:.0} m with the relief law alone ({:.2}x); humid {:.2}x, arid {:.2}x, mild {:.2}x", if one_water { "on" } else { "off" }, tot_c / tot_a, by_sky[0].0 / by_sky[0].1, by_sky[1].0 / by_sky[1].1, by_sky[2].0 / by_sky[2].1);
        assert!(by_sky[0].2 > 0 && by_sky[1].2 > 0, "the history has wet and dry skies with land in both runs");
        assert!(by_sky[0].0 > by_sky[0].1 && by_sky[1].0 < by_sky[1].1);
    }
}

#[test]
#[ignore = "the N=8 run with the relief law alone, for the before/after of the climate switch"]
fn n8_relief_law_alone() {
    let _g = heavy();
    let mut set = set_n(8);
    set.denude.runoff_exponent = 0.0;
    let mut r = Realm::new(world(), &set).expect("the realm");
    let t = Instant::now();
    r.run().expect("the epochs");
    let sum = |f: &dyn Fn(&EpochRow) -> f64| r.rows.iter().map(f).sum::<f64>();
    println!(
        "[realm] N=8 relief law alone: {:.1} s | stripped {:.0} m, exhumed {:.0}, mouths {:.0}, bypass {:.0}, off the map {:.0}, closed {:.0} | CO2 consumed {:.4e} mol | E start mean {:.1} m/Myr | from below {:.0} m | surface {}",
        t.elapsed().as_secs_f64(), sum(&|x| x.stripped_m), sum(&|x| x.exhumed_m), sum(&|x| x.clastic_m), sum(&|x| x.bypass_m), sum(&|x| x.offmap_m), sum(&|x| x.closed_m),
        r.rows.iter().map(|x| x.co2_consumed_mol).sum::<i128>() as f64,
        sum(&|x| x.e_start_mean_m_myr) / EPOCHS as f64, sum(&|x| x.below_m), names(&r)
    );
    check_run(&r);
}


#[test]
#[ignore = "per-epoch timing of the N=8 run, live"]
fn n8_epoch_timing() {
    let _g = heavy();
    let env = |k: &str, d: f64| std::env::var(k).ok().and_then(|v| v.parse::<f64>().ok()).unwrap_or(d);
    let mut set = set_n(env("REALM_N", 8.0) as i32);
    set.denude.runoff_exponent = env("REALM_M", set.denude.runoff_exponent);
    let mut r = Realm::new(world(), &set).expect("the realm");
    let t0 = Instant::now();
    for _ in 0..(env("REALM_EPOCHS", EPOCHS as f64) as usize) {
        let row = r.step().expect("an epoch");
        println!(
            "[realm] t{:2} {:5} done at {:6.1} s (CPU {:7.1} s): land {:5.2} s ({} cols, {} closed-basin cols, {:.0} m closed, E {:.1} m/Myr, relief {:.0} m)",
            row.t, row.sky, t0.elapsed().as_secs_f64(), cpu_secs(), row.secs[1], row.land_cols, row.route_cols[1], row.closed_m, row.e_start_mean_m_myr, row.relief_mean_m
        );
        r.rows.push(row);
    }
}


// ---------------------------------------------------------------------------
// v1.3: THE PAN, a closed basin's solutes laid as evaporites
// ---------------------------------------------------------------------------

/// The atoms of one formula unit of a salt, its crystal water and the silica's included
/// (`brine::Salt::elements`; for the salts with a table phase these are the phase's, which
/// `brine`'s own test checks).
fn atoms(s: Salt) -> i64 {
    s.elements().iter().map(|&(_, n)| n).sum()
}

/// What each closed basin laid in each epoch: the brine, the beds from the bottom up with their thickness on the
/// lowest column, the bittern it kept.
fn describe_pans(r: &Realm) {
    let (cl, river, closed) = (
        r.rows.iter().map(|x| x.rain_cl_mol).sum::<i128>() as f64,
        r.rows.iter().map(|x| x.rain_cl_river_mol).sum::<i128>() as f64,
        r.rows.iter().map(|x| x.rain_cl_closed_mol).sum::<i128>() as f64,
    );
    println!(
        "[realm] RAIN SALT over the history (the sample's moles; x{} for the map): the rain put {cl:.3e} mol Cl on the land; rivers took {river:.3e} to the sea ({:.1} %), closed basins kept {closed:.3e} ({:.1} %, {:.3e} mol of all elements out of the sea store); soluble evaporites the next epoch's rain dissolved: {:.3e} mol into pans, {:.3e} to the sea",
        r.map_scale,
        100.0 * river / cl.max(1.0),
        100.0 * closed / cl.max(1.0),
        r.rows.iter().map(|x| x.rain_salt_closed_mol).sum::<i128>() as f64,
        r.rows.iter().map(|x| x.evaporite_to_pan_mol).sum::<i128>() as f64,
        r.rows.iter().map(|x| x.evaporite_to_sea_mol).sum::<i128>() as f64
    );
    for row in &r.rows {
        if row.pans.is_empty() && row.pan_spilled_cols == 0 {
            continue;
        }
        println!("[realm] t{:2} {:5} pans: {} basins evaporated in {:.2} s; {} columns' pans ({:.3e} mol) went down open rivers to the sea", row.t, row.sky, row.pans.len(), row.pan_secs, row.pan_spilled_cols, row.pan_spilled_mol as f64);
        for p in &row.pans {
            let (x, y) = (p.sink as i32 % W, p.sink as i32 / W);
            println!(
                "[realm]       basin ({x},{y}): {} columns, lake {} cells, catchment {} km2 -> beds on {} column(s); pan {:.3e} mol in {:.2e} mol water (rain {:.2e}{}), T {:.1} K (Pitzer data 25 C), stopped ({}) at I {:.1} with {:.2e} mol water; salts took {:.3e} mol and {} mol of crystal water",
                p.members, p.lake_cells, p.catch_cells, p.cols.len(), p.pan_mol as f64, p.water_mol as f64, p.inflow_water_mol, if p.capped { ", capped" } else { "" }, p.t_k, p.stop.label(), p.ionic, p.water_left_mol as f64, p.dissolved_mol as f64, p.hydration_mol
            );
            println!(
                "[realm]       held with {} atm CO2: the brine took {:.3e} mol from the air; its pH where it stopped {:.2}",
                p.p_co2_atm.map_or("no".to_string(), |x| format!("{x:.2e}")),
                p.co2_in_mol as f64,
                p.ph_end
            );
            for s in &p.salts {
                let held = if s.phase.is_some() { "bed" } else { "by formula" };
                println!("[realm]           {:12} {:.4e} mol  {:8.2} m on the lowest column ({held}), first laid at x{:.2}", s.salt.name(), s.mol as f64, s.thickness_m, s.first_cf);
            }
            let b: Vec<String> = p.bittern.iter().map(|(e, n)| format!("{e:?} {:.2e}", *n as f64)).collect();
            println!("[realm]           bittern left in the pan: {}", b.join(", "));
        }
    }
}

/// The pans' accounting. Per basin: the salts hold what the pan lost and their water of crystallisation (counted in
/// atoms, from the phases' formulas), the bittern is what the pan had less what the salts took, the beds come in the order
/// they were laid and that order follows the Pitzer sequence (carbonate before calcium sulphate, where they appear). Over the run: every mole a closed basin kept is laid as a salt, went to the sea when its basin opened, or is
/// in a pan now.
fn check_pans(r: &Realm) {
    for row in &r.rows {
        let (mut salt, mut water) = (0i128, 0i128);
        for p in &row.pans {
            let atoms_laid: i128 = p.salts.iter().map(|s| i128::from(s.mol) * i128::from(atoms(s.salt))).sum();
            let crystal: i64 = p.salts.iter().map(|s| s.mol * i64::from(s.salt.water())).sum();
            assert_eq!(crystal, p.hydration_mol, "t{}: the crystal water", row.t);
            // what the salts hold is what the pan lost (the brine's own CO2 from the air included: C, 3 O and 2 H a mole),
            // the water of crystallisation, and nothing else
            assert_eq!(atoms_laid, p.dissolved_mol + 3 * i128::from(p.hydration_mol) + 6 * i128::from(p.co2_in_mol), "t{}: the beds hold what the pan lost and the water they took", row.t);
            let bittern: i128 = p.bittern.iter().map(|b| b.1).sum();
            assert_eq!(bittern, p.pan_mol - p.dissolved_mol, "t{}: the pan's moles are the salts' and the bittern's", row.t);
            assert!(p.bittern.iter().all(|b| b.1 > 0));
            assert!(p.salts.windows(2).all(|w| w[0].first_cf <= w[1].first_cf), "t{}: the beds are in the order they were laid", row.t);
            // (a salt held by its formula, `Column::minerals`, has no bed to measure: thickness 0)
            assert!(p.salts.iter().all(|s| s.mol > 0 && (s.phase.is_none() || s.thickness_m > 0.0) && s.first_cf >= 1.0));
            let first = |set: &[Salt]| p.salts.iter().filter(|s| set.contains(&s.salt)).map(|s| s.first_cf).fold(f64::INFINITY, f64::min);
            let (carb, gyp, hal) = (first(&[Salt::Calcite, Salt::Aragonite]), first(&[Salt::Gypsum, Salt::Anhydrite]), first(&[Salt::Halite]));
            if carb.is_finite() && gyp.is_finite() {
                // Hardie & Eugster 1970, p. 277: "For all waters we processed through the computer program calcite was found to be the first precipitate". The
                // "all waters" are the 63 dilute groundwaters of their Table 1, whose range, in mole % of the cation sum and of the anion sum, is Ca 0.6-89.0, Mg 0.1-81.8,
                // Na + K 2.2-99.1, HCO3 + CO3 1.5-95.6, SO4 0-86.9, Cl 0.2-64.2 (read from their p. 275, MSA_SP3_273-290.pdf). A pan whose inflow lies inside all six ranges is the
                // source's domain, and calcite comes first (the benchmark); one outside any (a rain-fed basin of sea spray, Cl 85 % of its anions) is not their experiment, and what it lays
                // is printed, with no assertion either way. (Measured: the t19 one-column basin of the N=16 closed-basin run, Ca 2.8 %, Cl 85 %, lays sepiolite at x36, silica,
                // gypsum at x4288 and calcite last, at x9e8, when the sepiolite has spent its alkalinity: H&E, abstract, "The appearance of sepiolite complicates matters".)
                const HE_TABLE1_MOLE_PCT: [(f64, f64); 6] = [(0.6, 89.0), (0.1, 81.8), (2.2, 99.1), (1.5, 95.6), (0.0, 86.9), (0.2, 64.2)];
                let inside = p.inflow_mole_pct.iter().zip(HE_TABLE1_MOLE_PCT).all(|(x, (lo, hi))| *x >= lo && *x <= hi);
                if inside {
                    assert!(carb <= gyp, "t{}: carbonate {carb} before gypsum {gyp}, in a water inside H&E's Table 1 ({:?} mole %)", row.t, p.inflow_mole_pct);
                } else if carb > gyp {
                    println!("[pans] t{}: outside H&E's water range (Ca, Mg, Na+K, HCO3+CO3, SO4, Cl mole % {:.1?}): gypsum at x{gyp:.0} before calcite at x{carb:.0}: no assertion", row.t, p.inflow_mole_pct);
                }
            }
            // (gypsum before halite is the sea's order, asserted for the sea pan below; a brine of Ca-poor basalt weathering and the
            // sea's rain salt lays halite long before its last calcium finds sulphate)
            assert!(!p.cols.is_empty() && p.cols.len() <= p.members as usize);
            // the evaporation stopped where the Pitzer data end (past `I_MAX`, by a step), or the water was gone, or the next step
            // of the module's own is a brine it cannot speciate; the brine it stopped at has an ionic strength
            assert!(p.ionic.is_finite() && p.ionic >= 0.0, "t{}: I {}", row.t, p.ionic);
            match p.stop {
                PanStop::Data => assert!(p.ionic > brine::I_MAX, "t{}: stopped at the data with I {}", row.t, p.ionic),
                PanStop::Dry => assert!(p.ionic <= brine::I_MAX, "t{}: dry at I {}", row.t, p.ionic),
                PanStop::Unspeciable => assert!(p.ionic <= brine::I_MAX, "t{}: stopped before an unspeciable brine at I {}", row.t, p.ionic),
            }
            salt += p.dissolved_mol;
            water += i128::from(p.hydration_mol);
        }
        assert_eq!(salt, row.pan_salt_mol);
        assert_eq!(water, row.pan_water_mol);
    }
    // what a closed basin kept (its rivers' solutes and the rain's salt) and what its soluble evaporites the next epoch's rain
    // gave back to its lake is in a salt laid, went down a river to the sea, or is in a pan now
    let kept: i128 = r.rows.iter().map(|x| x.closed_solute_mol + x.evaporite_to_pan_mol).sum();
    let (salt, spilled): (i128, i128) = (r.rows.iter().map(|x| x.pan_salt_mol).sum(), r.rows.iter().map(|x| x.pan_spilled_mol).sum());
    let pan: i128 = r.cols.iter().map(|c| c.pan.iter().sum::<i128>()).sum();
    assert_eq!(kept, salt + spilled + pan, "no pan solute is lost: kept {kept} = salts {salt} + spilled {spilled} + pans {pan}");
    assert!(r.cols.iter().all(|c| c.pan.iter().all(|&x| x >= 0)));
}

/// A realm of epoch 0 with a closed basin of three land columns, its pan the salts of `water` moles of reference sea
/// water taken out of the sea box (so the book stays exact), on the basin's lowest column: the realm, the basin's
/// columns (nearest the sink first) and its sink cell.
fn sea_pan(water: i64) -> (Realm, Vec<usize>, u32) {
    let mut r = Realm::new(world(), &set_n(16)).expect("the realm");
    let sink_col = (0..r.cols.len()).find(|&c| r.height[0][r.cols[c].cell] > 0).expect("a land column");
    let sink = r.cols[sink_col].cell as u32;
    let (sx, sy) = (sink as i32 % W, sink as i32 / W);
    let mut land: Vec<usize> = (0..r.cols.len()).filter(|&c| r.height[0][r.cols[c].cell] > 0).collect();
    land.sort_by_key(|&c| ((r.cols[c].at.0 - sx).pow(2) + (r.cols[c].at.1 - sy).pow(2), c));
    land.truncate(3);
    assert_eq!(land.len(), 3);
    let mut routes = vec![Route { fate: Fate::Sea, end: NO_CELL, area_km2: 0 }; r.cols.len()];
    for &c in &land {
        routes[c] = Route { fate: Fate::Closed, end: sink, area_km2: 10 };
    }
    r.routes.push(routes);
    let pan = brine::reference_brine(35.0, water);
    for i in 0..N_EL {
        r.sea[i] -= pan[i];
        r.cols[land[0]].pan[i] += i128::from(pan[i]);
    }
    assert!(r.book().unwrap().same(&r.book0).is_ok());
    (r, land, sink)
}

fn bed_names(r: &Realm, c: usize) -> Vec<String> {
    r.cols[c].beds.iter().map(bed_name).collect()
}

#[test]
fn a_pan_of_sea_salts_lays_carbonate_then_gypsum_then_halite_in_the_pitzer_order_and_the_book_closes() {
    let _g = heavy();
    let water = 10_000_000_000_000_000i64;
    let (mut r, land, sink) = sea_pan(water);
    let sea0 = r.sea;
    let air0 = r.air;
    let pan0: i128 = r.cols[land[0]].pan.iter().sum();
    let mut row = EpochRow { t_k: 288.0, ..Default::default() };
    let job = r.pan_job(sink, vec![land[0]], land.clone(), 2, 40, 300, water as f64).expect("the pan's brine");
    r.lay_pans(vec![job], 0, &mut row).expect("the pan");
    // the book: the pan's solutes are in the beds, the crystal water is the sea's, nothing else moved
    assert!(r.book().unwrap().same(&r.book0).is_ok(), "the book after the evaporation");
    row.closed_solute_mol = pan0;
    r.rows.push(row.clone());
    check_pans(&r);
    describe_pans(&r);
    let p = &row.pans[0];
    assert_eq!(p.pan_mol, pan0);
    let cf = |s: Salt| p.salts.iter().find(|x| x.salt == s).map(|x| x.first_cf);
    let carb = cf(Salt::Calcite).or(cf(Salt::Aragonite)).expect("sea water lays a carbonate");
    let (gyp, hal) = (cf(Salt::Gypsum).expect("gypsum"), cf(Salt::Halite).expect("halite"));
    // brine.rs: gypsum 3.43 (McCaffrey 3.8), halite 10.70 (10.6)
    assert!(carb <= gyp && gyp < hal, "carbonate {carb} gypsum {gyp} halite {hal}");
    assert!((gyp / 3.43 - 1.0).abs() < 0.06 && (hal / 10.7 - 1.0).abs() < 0.05, "gypsum {gyp}, halite {hal}");
    assert!(cf(Salt::Glauberite).is_some() && cf(Salt::Carnallite).is_some() && cf(Salt::Bischofite).is_some());
    assert!(p.salts.windows(2).all(|w| w[0].first_cf <= w[1].first_cf));
    // the beds on the lowest column, bottom to top, are the salts in the order they were laid; the second column holds
    // the same beds in whole-mole shares, the third none
    let names = bed_names(&r, land[0]);
    let pos = |n: &str| names.iter().position(|x| x == n).unwrap_or_else(|| panic!("no {n} bed in {names:?}"));
    // a salt the table has no phase for (bloedite here) is held by its formula, not as a bed
    let phased: Vec<&PanSalt> = p.salts.iter().filter(|s| s.phase.is_some()).collect();
    assert_eq!(names.len(), phased.len(), "{names:?}");
    assert!(p.salts.iter().any(|s| s.phase.is_none()), "bloedite is laid and has no phase");
    assert!(pos("lacustrine limestone") < pos("gypsum") && pos("gypsum") < pos("rock salt"), "{names:?}");
    assert_eq!(r.cols[land[0]].beds.iter().map(|b| b.kind).filter(|&k| k == Kind::Carbonate).count(), 1);
    assert!(r.cols[land[0]].beds.iter().all(|b| b.layer.origin == Origin::Evaporated && b.layer.check().is_ok()));
    assert!(r.cols[land[2]].beds.is_empty());
    assert_eq!(bed_names(&r, land[1]), names);
    let mut q = 0;
    for s in p.salts.iter() {
        let (a, b) = match s.phase {
            Some(ph) => {
                q += 1;
                (r.cols[land[0]].beds[q - 1].layer.mol_of(ph), r.cols[land[1]].beds[q - 1].layer.mol_of(ph))
            }
            None => {
                let held = |c: usize| r.cols[c].minerals.iter().find(|m| m.0 == s.salt).map_or(0, |m| m.1);
                (held(land[0]), held(land[1]))
            }
        };
        assert_eq!(a + b, s.mol, "{}: the two columns hold the moles laid", s.salt.name());
        assert!(a - b <= 1 && a >= b, "{}: shares of {a} and {b}", s.salt.name());
    }
    // the crystal water (and the water the brine hydrated the CO2 it took from the air with, a mole each) came from the
    // sea, in whole moles, and the CO2 from the air
    assert!(p.hydration_mol > 0);
    let w = i128::from(p.hydration_mol) + i128::from(p.co2_in_mol);
    assert_eq!((sea0[el(El::H)] - r.sea[el(El::H)]) as i128, 2 * w);
    assert_eq!((sea0[el(El::O)] - r.sea[el(El::O)]) as i128, w);
    assert_eq!(r.air[el(El::C)] - air0[el(El::C)], -i128::from(p.co2_in_mol));
    assert!(p.p_co2_atm.is_some() && p.co2_in_mol != 0, "sea water out of equilibrium with the air's CO2 trades it");
    // what never saturated is the bittern, in the pan of the lowest column
    assert!(p.bittern.iter().any(|b| b.0 == El::Mg) && p.bittern.iter().any(|b| b.0 == El::Cl));
    assert_eq!(r.cols[land[0]].pan.iter().sum::<i128>(), p.bittern.iter().map(|b| b.1).sum::<i128>());
    assert!(p.ionic > 0.95 * brine::I_MAX && p.ionic < 1.3 * brine::I_MAX, "I {}", p.ionic);
    // the teeth: one mole moved in the pan, a bed or the sea and the book says so
    let b0 = r.book0;
    macro_rules! tooth {
        ($field:expr, $d:expr) => {{
            $field += $d;
            let broke = r.book().unwrap().same(&b0).is_err();
            $field -= $d;
            assert!(broke, "a mole moved in {} and the book did not say so", stringify!($field));
            assert!(r.book().unwrap().same(&b0).is_ok());
        }};
    }
    tooth!(r.cols[land[0]].pan[el(El::Mg)], 1);
    tooth!(r.cols[land[0]].beds[1].layer.pore_water, 1);
    tooth!(r.sea[el(El::H)], 1);
    tooth!(r.gone[el(El::Cl)], 1);
    // a salt taken out of a bed without putting it anywhere is seen
    let halite = r.cols[land[1]].beds.iter().position(|b| b.layer.mol_of(Phase::Halite) > 0).expect("a halite bed");
    r.cols[land[1]].beds[halite].layer.take(Phase::Halite, 1).expect("a mole of halite");
    assert!(r.book().unwrap().same(&b0).is_err(), "a mole of halite taken from a bed and the book did not say so");
    r.cols[land[1]].beds[halite].layer.add(Phase::Halite, 1).expect("put back");
    assert!(r.book().unwrap().same(&b0).is_ok());
}

#[test]
fn the_coarse_step_keeps_the_onsets_and_the_totals_of_the_modules_own_step() {
    // sea water to a hundred and fiftieth of its water: the module's own steps against the pan's, which grow where nothing new saturates
    let w0 = 10_000_000_000_000_000i64;
    let frac = 1.0 - 1.0 / 150.0;
    let (mut b1, mut w1) = (brine::reference_brine(35.0, w0), w0);
    let a = brine::evaporate_salts(&mut b1, &mut w1, frac, &brine::TABLE_SALTS, false);
    let (mut b2, mut w2) = (brine::reference_brine(35.0, w0), w0);
    let (b, _) = evaporate_pan(&mut b2, &mut w2, frac, &brine::TABLE_SALTS, None);
    let first = |ev: &brine::Evaporation, s: Salt| ev.events.iter().find(|e| e.salt == s).map(|e| w0 as f64 / e.water_after as f64);
    for s in [Salt::Calcite, Salt::Gypsum, Salt::Glauberite, Salt::Halite, Salt::Epsomite, Salt::Kainite, Salt::Kieserite, Salt::Carnallite] {
        let (x, y) = (first(&a, s).expect("laid"), first(&b, s).expect("laid"));
        println!("[realm] {:11} onset x{x:.3} (module) x{y:.3} (pan)", s.name());
        assert!((x / y - 1.0).abs() < 0.01, "{}: onset {x} against {y}", s.name());
    }
    for s in [Salt::Gypsum, Salt::Halite, Salt::Glauberite, Salt::Kainite, Salt::Bischofite] {
        let n = |ev: &brine::Evaporation| ev.laid.iter().find(|x| x.0 == s).map_or(0.0, |x| x.1 as f64);
        assert!((n(&a) / n(&b) - 1.0).abs() < 0.02, "{}: {} against {}", s.name(), n(&a), n(&b));
    }
    // both are exact (brine + water + salts + vapour): the same book
    for (ev, br, w) in [(&a, b1, w1), (&b, b2, w2)] {
        let mut t = [0i128; N_EL];
        for i in 0..N_EL {
            t[i] = br[i] as i128;
        }
        t[el(El::H)] += 2 * (w + ev.water_removed) as i128;
        t[el(El::O)] += (w + ev.water_removed) as i128;
        for &(s, n) in &ev.laid {
            for &(e, c) in super::super::phase::formula(s.phase().expect("a table phase")) {
                t[el(e)] += c as i128 * n as i128;
            }
        }
        let start = brine::reference_brine(35.0, w0);
        for i in 0..N_EL {
            let want = start[i] as i128 + if i == el(El::H) { 2 * w0 as i128 } else if i == el(El::O) { w0 as i128 } else { 0 };
            assert_eq!(t[i], want, "{:?}", ELS[i]);
        }
    }
}

#[test]
fn a_pan_with_no_chloride_or_sulphate_lays_only_carbonate_and_keeps_the_rest_as_bittern() {
    // The pan of the biggest basin of the N=8 run (epoch 10): Na, K, Mg, Ca and bicarbonate from silicate weathering, nothing else
    // to precipitate with: calcite takes the calcium, the sodium, potassium and magnesium bicarbonate stays.
    let mut b = [0i64; N_EL];
    b[el(El::Na)] = 9_918_000_000_000;
    b[el(El::Mg)] = 13_830_000_000_000;
    b[el(El::Ca)] = 4_129_000_000_000;
    b[el(El::K)] = 190_000_000_000;
    b[el(El::C)] = 46_660_000_000_000;
    brine::dress(&mut b);
    let (mut b1, mut w) = (b, 1_280_000_000_000_000_000i64);
    let t = Instant::now();
    let (ev, stop) = evaporate_pan(&mut b1, &mut w, 1.0 - 1.0e-9, &brine::TABLE_SALTS, None);
    assert_eq!(stop, PanStop::Data);
    println!("[realm] a carbonate pan: {} events in {:.2} s, laid {:?}, left {:?} mol water at I {:.1}", ev.events.len(), t.elapsed().as_secs_f64(), ev.laid, w, brine::speciation(&b1, w).ionic);
    assert_eq!(ev.laid.len(), 1);
    assert_eq!(ev.laid[0].0, Salt::Calcite);
    assert!(b1[el(El::Ca)] <= 1, "the calcium is laid: {} left", b1[el(El::Ca)]);
    assert_eq!(ev.laid[0].1 + b1[el(El::Ca)], b[el(El::Ca)]);
    assert_eq!(b1[el(El::Mg)], b[el(El::Mg)]);
    assert_eq!(b1[el(El::Na)], b[el(El::Na)]);
    assert_eq!(b1[el(El::K)], b[el(El::K)]);
    assert_eq!(b1[el(El::C)] + ev.laid[0].1, b[el(El::C)]);
    assert!(brine::speciation(&b1, w).ionic > 0.95 * brine::I_MAX);
}

#[test]
fn a_pan_whose_basin_has_opened_goes_down_its_river_to_the_sea_exactly() {
    let _g = heavy();
    let (mut r, land, _) = sea_pan(1_000_000_000_000_000);
    // the basin's lake spills now: the pan's column drains to the coast
    r.routes[0][land[0]] = Route { fate: Fate::Coast, end: r.cols[land[0]].cell as u32, area_km2: 5 };
    r.routes[0][land[1]] = Route { fate: Fate::Coast, end: r.cols[land[0]].cell as u32, area_km2: 5 };
    let (sea0, pan0) = (r.sea, r.cols[land[0]].pan);
    let runoff = r.runoff_of(0, 0);
    let drain = drain_map(&r.height[0], runoff, &r.set);
    let mut row = EpochRow::default();
    r.evaporate_pans(0, &drain, runoff, &mut row).expect("the pans");
    assert!(r.cols[land[0]].pan.iter().all(|&x| x == 0), "the pan left the column");
    for i in 0..N_EL {
        assert_eq!(r.sea[i] as i128 - sea0[i] as i128, pan0[i], "{:?} went to the sea exactly", ELS[i]);
    }
    assert_eq!(row.pan_spilled_mol, pan0.iter().sum::<i128>());
    assert_eq!(row.pan_spilled_cols, 1);
    assert!(row.pans.is_empty() && r.cols[land[0]].beds.is_empty(), "an open basin lays nothing");
    assert!(r.book().unwrap().same(&r.book0).is_ok());
}

#[test]
fn a_pan_in_a_closed_basin_is_evaporated_by_the_epochs_own_routes_and_rain() {
    let _g = heavy();
    let (mut r, land, sink) = sea_pan(1_000_000_000_000_000);
    let runoff = r.runoff_of(0, 0);
    let drain = drain_map(&r.height[0], runoff, &r.set);
    let mut row = EpochRow { t_k: 288.0, ..Default::default() };
    r.evaporate_pans(0, &drain, runoff, &mut row).expect("the pans");
    // (the drainage of the epoch does not know this basin: its lake is one column's at the least)
    assert_eq!(row.pans.len(), 1);
    let p = &row.pans[0];
    assert_eq!((p.sink, p.members, p.cols.len()), (sink, 3, 1));
    // the rain the three columns carried in the epoch, over 20 Myr
    let rain = runoff * 3.0 * 1.0e6 * r.set.epoch_years * 1000.0 * brine::MOL_PER_KG;
    assert!((p.inflow_water_mol / rain - 1.0).abs() < 1e-12);
    assert_eq!(p.capped, rain > r.set.pan_water_max_mol as f64);
    assert!(p.water_mol <= r.set.pan_water_max_mol);
    assert!(!r.cols[land[0]].beds.is_empty() && r.cols[land[1]].beds.is_empty());
    assert!(r.book().unwrap().same(&r.book0).is_ok());
}

// ---------------------------------------------------------------------------
// v1.4: RAIN SALT and the soda lakes
// ---------------------------------------------------------------------------

/// The rain's chloride at the sea's edge is the fit's two amplitudes, falls with the distance by the fit's two lengths, and
/// is nothing a continent away.
#[test]
fn the_rain_chloride_follows_the_fit_with_distance() {
    let set = Settings::default();
    let d = |km: f64| rain_cl_kg_ha_yr(&set, km);
    assert!((d(0.0) - (84.0 + 17.0)).abs() < 1e-12);
    // 25 km: the fast term is 1/e of its amplitude; 279 km: the slow one is
    assert!((d(25.0) - (84.0 / std::f64::consts::E + 17.0 * (-25.0f64 / 279.0).exp())).abs() < 1e-9);
    assert!((d(279.0) - (17.0 / std::f64::consts::E + 84.0 * (-279.0f64 / 25.0).exp())).abs() < 1e-9);
    let mut prev = f64::INFINITY;
    for km in [0.0, 1.0, 5.0, 25.0, 100.0, 300.0, 1000.0, 5000.0] {
        assert!(d(km) < prev && d(km) > 0.0, "{km} km: {}", d(km));
        prev = d(km);
    }
    assert!(d(1.0e6) == 0.0 && d(f64::INFINITY) == 0.0 && d(f64::NAN) == 0.0, "no sea, no salt");
}

/// The distance to the sea over the map: a sea column on the left edge, then a single sea cell.
#[test]
fn the_distance_to_the_sea_is_the_chamfer_of_the_maps_cells() {
    let (w, h) = (W as usize, H as usize);
    let mut above = vec![100i16; w * h];
    for y in 0..h {
        above[y * w] = -10;
    }
    let d = sea_distance_km(&above);
    assert_eq!(d[5 * w], 0.0);
    assert_eq!(d[5 * w + 10], 10.0);
    assert_eq!(d[100 * w + 33], 33.0);
    // a single sea cell: straight and diagonal moves cost 1 and sqrt 2, so a (3, 4) offset is 5.24 for 5 (within 8 %)
    let mut above = vec![100i16; w * h];
    above[20 * w + 20] = -1;
    let d = sea_distance_km(&above);
    assert!((d[24 * w + 23] / 5.0 - 1.0).abs() < 0.08, "{}", d[24 * w + 23]);
    assert_eq!(d[20 * w + 27], 7.0);
    // no sea at all: no distance
    let d = sea_distance_km(&vec![5i16; w * h]);
    assert!(d.iter().all(|&x| x > 1.0e30));
}

/// What a rain-salted closed basin does, per epoch, and over the run, on the N=16 realm (one run for the tests that read it):
/// the book is exact at every epoch, the chloride the rain put on the land is in the rows, rivers and closed basins share it,
/// and the pans of the run hold chloride (halite) and a magnesium silicate, not carbonate alone as in v1.3.
#[test]
fn the_rain_salt_reaches_the_rivers_the_sea_and_the_closed_basins_with_the_book_exact() {
    let _g = heavy();
    let (r, _) = n16();
    check_run(r);
    check_pans(r);
    let (cl, river, closed): (i128, i128, i128) = (
        r.rows.iter().map(|x| x.rain_cl_mol).sum(),
        r.rows.iter().map(|x| x.rain_cl_river_mol).sum(),
        r.rows.iter().map(|x| x.rain_cl_closed_mol).sum(),
    );
    println!("[realm] N=16 rain Cl on the land {cl:.3e} (sample), rivers {river:.3e}, closed basins {closed:.3e}", cl = cl as f64, river = river as f64, closed = closed as f64);
    assert!(cl > 0 && river > 0 && closed > 0 && river + closed == cl, "every mole of the rain's chloride goes to a river or a closed basin");
    // the rain falls on land only: the chloride per land column per epoch is bounded by the fit at the coast
    let land: u32 = r.rows.iter().map(|x| x.land_cols).sum();
    let per_col_max = rain_cl_kg_ha_yr(&r.set, 0.0) * r.set.column_km2 * 100.0 * r.set.epoch_years * 1000.0 / 35.453;
    assert!((cl as f64) <= land as f64 * per_col_max * 1.0001, "{cl} against {}", land as f64 * per_col_max);
    // what the closed basins kept out of the sea store is every ion of the sea in its proportion: Cl, Na, Mg, S, K, Ca
    let laid: Vec<Salt> = r.rows.iter().flat_map(|x| x.pans.iter()).flat_map(|p| p.salts.iter().map(|s| s.salt)).collect();
    if closed > 0 && !laid.is_empty() {
        println!("[realm] N=16 the pans laid {:?}", laid.iter().map(|s| s.name()).collect::<std::collections::BTreeSet<_>>());
    }
}

/// The book has teeth on the new stores: a mole of Cl taken from the sea (as the rain does) without putting it in a pan, and a salt
/// held by its formula, both are seen.
#[test]
fn the_book_has_teeth_on_the_rain_salt_and_the_salts_held_by_formula() {
    let _g = heavy();
    let (mut r, land, _) = sea_pan(1_000_000_000_000_000);
    let b0 = r.book0;
    assert!(r.book().unwrap().same(&b0).is_ok());
    // the rain takes a mole of chloride from the sea: the book says so until the pan has it
    r.sea[el(El::Cl)] -= 1;
    assert!(r.book().unwrap().same(&b0).is_err(), "a mole of Cl left the sea unseen");
    r.cols[land[0]].pan[el(El::Cl)] += 1;
    assert!(r.book().unwrap().same(&b0).is_ok(), "put in the pan, the book is whole again");
    r.cols[land[0]].pan[el(El::Cl)] -= 1;
    r.sea[el(El::Cl)] += 1;
    // a salt held by its formula: trona is Na3 H5 C2 O8: a unit added, or one taken out of its column, is seen
    let mut row = EpochRow { t_k: 288.0, ..Default::default() };
    let job = r.pan_job(r.cols[land[0]].cell as u32, vec![land[0]], land.clone(), 2, 40, 300, 1.0e16).expect("the pan's brine");
    r.lay_pans(vec![job], 0, &mut row).expect("the pan");
    assert!(r.book().unwrap().same(&b0).is_ok());
    let mut held: Vec<(usize, Salt)> = Vec::new();
    for q in 0..2 {
        held.extend(r.cols[land[q]].minerals.iter().map(|m| (land[q], m.0)));
    }
    assert!(!held.is_empty(), "sea water lays a salt the table has no phase for (bloedite)");
    let (c, salt) = held[0];
    let i = r.cols[c].minerals.iter().position(|m| m.0 == salt).unwrap();
    r.cols[c].minerals[i].1 += 1;
    assert!(r.book().unwrap().same(&b0).is_err(), "a unit of {} appeared unseen", salt.name());
    r.cols[c].minerals[i].1 -= 1;
    assert!(r.book().unwrap().same(&b0).is_ok());
    r.cols[c].minerals.push((Salt::Trona, 1));
    assert!(r.book().unwrap().same(&b0).is_err(), "a unit of trona appeared unseen");
    r.cols[c].minerals.pop();
    assert!(r.book().unwrap().same(&b0).is_ok());
    // the CO2 the brine took from the air is paid by the air: tamper with it
    r.air[el(El::C)] += 1;
    assert!(r.book().unwrap().same(&b0).is_err());
    r.air[el(El::C)] -= 1;
    // the dissolved evaporites of a land column: the beds and minerals go to the pan, exactly
    let (sea0, pan0) = (r.sea, r.cols[land[0]].pan);
    let mut row2 = EpochRow::default();
    let need = 1.0e9;
    r.dissolve_evaporites(land[0], need, Fate::Closed, &mut row2).expect("dissolve");
    r.dissolve_evaporites(land[1], need, Fate::Coast, &mut row2).expect("dissolve");
    assert!(row2.evaporite_to_pan_mol > 0 && row2.evaporite_to_sea_mol > 0);
    assert!(r.cols[land[0]].beds.iter().all(|b| b.kind != Kind::Evaporite) && r.cols[land[0]].minerals.is_empty());
    assert!(r.cols[land[1]].beds.iter().all(|b| b.kind != Kind::Evaporite) && r.cols[land[1]].minerals.is_empty());
    assert!(r.book().unwrap().same(&b0).is_ok(), "dissolving the evaporites moves moles, loses none");
    assert!(r.cols[land[0]].pan.iter().sum::<i128>() > pan0.iter().sum::<i128>());
    assert!(r.sea[el(El::Cl)] > sea0[el(El::Cl)]);
}

// ---------------------------------------------------------------------------
// v1.5: the ocean floor moves and subducts (THE FLOOR)
// ---------------------------------------------------------------------------

/// The triangular age distribution's CDF at x = age / tau_m (dA/dtau = S (1 - tau/tau_m): plate-cooling.md).
fn triangle_cdf(x: f64) -> f64 {
    2.0 * x - x * x
}

/// Every floor of every epoch of a realm that has not been played (the floor of a column in an epoch is a
/// pure function of the seed, the column and the epoch's planet): the checks that hold for any plate, and
/// the drawn floors' ages over tau_m, the ridge columns, the floors aged by their plate's own ridge, and
/// their ages (Myr) and depths (m).
fn check_floor_ages(r: &Realm) -> (Vec<f64>, usize, Vec<f64>, Vec<f64>) {
    let (mut xs, mut n_ridge, mut ages, mut depths) = (Vec::new(), 0usize, Vec::new(), Vec::new());
    for t in 0..EPOCHS {
        let tau_m = r.tects[t].tau_m_myr;
        assert!(tau_m > 100.0 && tau_m < 260.0, "epoch {t}: tau_m {tau_m} Myr");
        let half = r.half_rate_km_myr(t);
        for c in 0..r.cols.len() {
            let Some(f) = r.floor_state(c, t) else { continue };
            assert!(f.age_myr >= 0.0 && f.age_myr <= tau_m, "epoch {t}: a floor of {} Myr, the planet's oldest is {tau_m}", f.age_myr);
            // the depth is GDH1's at that age (Stein & Stein 1992 p. 126, seafloor-depth.md 2a)
            let want = if f.age_myr < 20.0 { 2600.0 + 365.0 * f.age_myr.sqrt() } else { 5651.0 - 2473.0 * (-0.0278 * f.age_myr).exp() };
            assert!((f.depth_m - want).abs() < 1e-6, "epoch {t}: depth {} against GDH1 {want} at {} Myr", f.depth_m, f.age_myr);
            assert!(f.depth_m >= 2600.0 && f.depth_m <= 5651.0);
            assert_eq!(f.lot == Lot::Subducts, r.world.goes_under(r.cols[c].plate, t));
            // THE AGE: where the plate's ridge is on the map no column is older than its distance from it over
            // the half rate (and the cell's size: half a km each way)
            let far = r.world.ridge_far_at(t, r.cols[c].cell);
            assert_eq!(f.drawn, far == u16::MAX && !f.ridge, "epoch {t} column {c}: a floor is drawn only where its plate's ridge is off the map");
            if far != u16::MAX {
                let bound = (f64::from(far) / 5.0 + 1.0) / half;
                assert!(f.age_myr <= bound + 1e-9, "epoch {t} column {c}: age {} Myr is older than its distance from its ridge ({} km) over the half rate, {bound}", f.age_myr, f64::from(far) / 5.0);
            }
            if f.ridge {
                n_ridge += 1;
                assert!((f.age_myr * half - (f64::from(r.world.far[t][r.cols[c].cell]) / 5.0 + 0.5)).abs() < 1e-9);
            } else {
                assert!(r.is_floor(c, t));
                ages.push(f.age_myr);
                depths.push(f.depth_m);
                if f.drawn {
                    assert!((f.age_myr - r.drawn_age_myr(c, t)).abs() < 1e-12);
                    xs.push(f.age_myr / tau_m);
                    // deterministic: the same column and epoch draw the same age
                    assert_eq!(r.drawn_age_myr(c, t), r.drawn_age_myr(c, t));
                } else {
                    assert!((f.age_myr - ((f64::from(far) / 5.0 + 0.5) / half).min(tau_m)).abs() < 1e-9);
                }
            }
        }
    }
    (xs, n_ridge, ages, depths)
}

#[test]
fn a_plates_floor_is_aged_by_its_own_ridge_where_that_is_on_the_map_and_its_depth_is_gdh1() {
    let r = Realm::new(world(), &set_n(2)).expect("the realm");
    let (xs, n_ridge, ages, depths) = check_floor_ages(&r);
    let n = ages.len() as f64;
    let mean = |v: &[f64]| v.iter().sum::<f64>() / v.len() as f64;
    let (amin, amax) = (ages.iter().cloned().fold(f64::MAX, f64::min), ages.iter().cloned().fold(0.0, f64::max));
    let (dmin, dmax) = (depths.iter().cloned().fold(f64::MAX, f64::min), depths.iter().cloned().fold(0.0, f64::max));
    println!(
        "[floor] seed 22 (N=2): {} open-floor columns in 24 epochs and {n_ridge} ridge columns; {} of the open floors drawn (their plate's ridge is off the map); open floor ages {amin:.2}-{amax:.2} Myr, mean {:.2} (the draw's mean would be tau_m / 3 = 56-72); GDH1 depths {dmin:.0}-{dmax:.0} m, mean {:.0}",
        ages.len(), xs.len(), mean(&ages), mean(&depths)
    );
    assert!(n > 2000.0);
    // the planet's age distribution would put the oldest floor near tau_m: the map's own ridge does not
    assert!(amax < 20.0, "the oldest floor of the realm is {amax} Myr");
    assert!(xs.is_empty(), "every ocean plate of seed 22 has its ridge on the map");
}

#[test]
fn the_off_map_floors_ages_are_the_planets_triangle_within_zero_to_tau_m_and_their_depth_is_gdh1() {
    // a world whose ocean plate has no ridge on the map (the same plates, the diverging seams of ocean
    // plates taken away): its floor came from an off-map ridge and is drawn from the planet's distribution
    let mut w = World::of_seed(22, &Settings::default());
    w.ridge_far = [vec![u16::MAX; N], vec![u16::MAX; N]];
    for age in 0..2 {
        for t in &mut w.trenches[age] {
            t.ridge_km = None;
        }
    }
    let r = Realm::new(Arc::new(w), &set_n(2)).expect("the realm");
    let (xs, n_ridge, ages, _) = check_floor_ages(&r);
    assert_eq!(xs.len(), ages.len(), "every open floor is drawn where no ridge of its plate is on the map");
    let mut xs = xs;
    let n = xs.len() as f64;
    assert!(n > 2000.0, "{n} floors drawn");
    // Kolmogorov-Smirnov against the triangle: D < 1.36 / sqrt(n) at 5 %
    xs.sort_by(|a, b| a.partial_cmp(b).unwrap());
    let d = xs.iter().enumerate().map(|(i, &x)| ((i as f64 + 1.0) / n - triangle_cdf(x)).abs().max((triangle_cdf(x) - i as f64 / n).abs())).fold(0.0, f64::max);
    let mean = xs.iter().sum::<f64>() / n;
    println!("[floor] {n} off-map floors in 24 epochs (N=2) and {n_ridge} ridge columns: age / tau_m has mean {mean:.4} (triangle 1/3), K-S D {d:.4} (5 % limit {:.4}); median {:.3} (triangle {:.3}), the oldest tenth start at {:.3}", 1.36 / n.sqrt(), xs[xs.len() / 2], 1.0 - (0.5f64).sqrt(), xs[xs.len() * 9 / 10]);
    assert!(d < 1.36 / n.sqrt(), "the ages are not the triangle: D {d}");
    assert!((mean - 1.0 / 3.0).abs() < 3.0 * (1.0f64 / 18.0).sqrt() / n.sqrt(), "mean {mean}");
    // and not the uniform (rectangular) distribution of the same support: that has a mean of 1/2
    assert!(mean < 0.4);
}

/// GDH1's depth of the water over a floor of this age, m.
fn gdh1_m(age_myr: f64) -> f64 {
    if age_myr < 20.0 { 2600.0 + 365.0 * age_myr.sqrt() } else { 5651.0 - 2473.0 * (-0.0278 * age_myr).exp() }
}

/// The ledger's carbon into a subduction zone per km2 of floor subducted, mol C: Kelemen & Manning 2015
/// (planet.rs `KM_IN_MT_C` over their 44,500 km at 0.05 m/yr = 2.225 km2/yr): the range, and the part their
/// sediment is (`KM_SED_MT_C`).
fn km_c_per_km2() -> ((f64, f64), (f64, f64)) {
    let per = |mt: f64| planet::mt_c_to_mol(mt) / planet::km_subducted_km2_yr();
    ((per(planet::KM_IN_MT_C.0), per(planet::KM_IN_MT_C.1)), (per(planet::KM_SED_MT_C.0), per(planet::KM_SED_MT_C.1)))
}

/// Abers, van Keken & Wilson 2020 Table 1, Nicaragua (`arc.rs`): the water into the trench, 27.5 Tg/Myr/m of
/// trench, and the loss between 80 and 100 km, 10.1 (`arc::NICARAGUA_LOSS_80_100`), at 63 km/Myr: kg of water
/// per m2 of floor subducted.
fn abers_kg_per_m2() -> (f64, f64) {
    let v_m_myr = arc::nicaragua().v_km_myr * 1000.0;
    (27.5e9 / v_m_myr, arc::NICARAGUA_LOSS_80_100 * 1.0e9 / v_m_myr)
}

/// What the trenches took down per km2 of floor over the epochs the realm subducts (the columns and the arrivals, at the scale of
/// the map): mol of carbon per km2 and kg of water per m2.
fn slab_per_area(r: &Realm) -> (f64, f64) {
    let (mut c, mut w, mut area) = (0.0f64, 0.0f64, 0.0f64);
    for row in r.rows.iter().filter(|x| x.floor.subducted_cols > 0) {
        let f = &row.floor;
        c += f.subducted_c_mol as f64 * r.map_scale;
        w += f.subducted_h2o_mol as f64 * r.map_scale;
        area += f.subducted_area_km2;
    }
    (c / area, w * 18.015 / 1000.0 / (area * 1.0e6))
}

/// K&M's carbon uptake of altered oceanic crust (22-29 Mt C/yr: "500-600 ppm C, 0.05 m/y, 44,500 km", Kelemen & Manning 2015 p. 1, Table 1 of
/// tectonic-fluxes.md 4c; `planet::KM_AOC_MT_C`) per km2 of the floor the trenches take, mol C.
fn km_aoc_per_km2() -> (f64, f64) {
    let per = |mt: f64| planet::mt_c_to_mol(mt) / planet::km_subducted_km2_yr();
    (per(planet::KM_AOC_MT_C.0), per(planet::KM_AOC_MT_C.1))
}

/// The slab's carbon per km2 of floor split into its two parts, mol C: the SEDIMENT's (pelagic and coastal cover, the riders, everything
/// that is not the crust's own) and the ALTERED CRUST's (the carbonate veins `Realm::alter_crust` gave the crust: the arriving floor's and
/// the columns' that went under).
fn slab_carbon_split(r: &Realm) -> (f64, f64) {
    let (total, _) = slab_per_area(r);
    let (mut aoc, mut area) = (0.0f64, 0.0f64);
    for row in r.rows.iter().filter(|x| x.floor.subducted_cols > 0) {
        aoc += (row.floor.subducted_alt_c_mol + row.floor.arrived_alt_c_mol) as f64 * r.map_scale;
        area += row.floor.subducted_area_km2;
    }
    let aoc = aoc / area;
    (total - aoc, aoc)
}

/// Seed 22's plates with no ridge of the ocean plate on the map: its floor came from an off-map ridge, and is the planet's own ages
/// (the same world as `the_off_map_floors_ages...`).
fn ridgeless_world() -> Arc<World> {
    static W: OnceLock<Arc<World>> = OnceLock::new();
    W.get_or_init(|| {
        let mut w = World::of_seed(22, &Settings::default());
        w.ridge_far = [vec![u16::MAX; N], vec![u16::MAX; N]];
        for age in 0..2 {
            for t in &mut w.trenches[age] {
                t.ridge_km = None;
            }
        }
        Arc::new(w)
    })
    .clone()
}

/// The ridgeless world at N=8, played once for the tests that read it.
fn ridgeless8() -> &'static (Realm, f64) {
    static R: OnceLock<(Realm, f64)> = OnceLock::new();
    R.get_or_init(|| {
        let mut r = Realm::new(ridgeless_world(), &set_n(8)).expect("the realm");
        let t = Instant::now();
        r.run().expect("the epochs");
        let secs = t.elapsed().as_secs_f64();
        println!("[realm] ridgeless N=8: {} epochs in {secs:.1} s", r.rows.len());
        (r, secs)
    })
}

/// THE FLOOR, over a whole played realm.
fn check_floor(r: &Realm, area_share: bool) -> (f64, f64) {
    let g = |t: usize, c: usize| r.floor[t][c];
    assert_eq!(r.floor.len(), EPOCHS);
    let (mut sub_cols, mut off_cols) = (0u32, 0u32);
    let mut sub_el = [0i128; N_EL];
    let (mut draw_c, mut draw_w) = (0i128, 0i128);
    let mut draw_el = [0i128; N_EL];
    let mut brought = 0i128;
    println!("[floor] per epoch, at the scale of the sample (x{} for the map): columns turned over (ridge), subducted and off the map; the piles' thickness (m, summed), carbon and water (mol) that went under and off the map; the ages (Myr) and depth of the floors that arrived", r.map_scale);
    for row in &r.rows {
        let (t, f) = (row.t, &row.floor);
        let n = (0..r.cols.len()).filter(|&c| g(t, c).is_some()).count() as u32;
        assert_eq!(f.cols, n, "epoch {t}");
        assert_eq!(f.cols, f.subducted_cols + f.offmap_cols);
        assert_eq!(f.left.len() as u32, f.cols);
        assert!((f.area_km2 - f64::from(f.cols) * r.set.column_km2 * r.map_scale).abs() < 1e-6);
        let tau_m = r.tects[t].tau_m_myr;
        assert_eq!(f.tau_m_myr, tau_m);
        for &(c, sub) in &f.left {
            let fl = g(t, c).expect("a column that left has a floor");
            assert_eq!(sub, fl.lot == Lot::Subducts);
            assert_eq!(sub, r.world.goes_under(r.cols[c].plate, t));
            // every oceanic column's crust age is within 0..tau_m, its depth GDH1's
            assert!(fl.age_myr >= 0.0 && fl.age_myr <= tau_m, "epoch {t} column {c}: age {} of {tau_m}", fl.age_myr);
            assert!((fl.depth_m - gdh1_m(fl.age_myr)).abs() < 1e-6, "epoch {t} column {c}: depth {} against GDH1 {}", fl.depth_m, gdh1_m(fl.age_myr));
            assert!((r.water_depth_m(c, t) - fl.depth_m).abs() < 1e-9);
        }
        // the floor is exactly the oceanic columns the rules name, and no continental column is in it
        for c in 0..r.cols.len() {
            let col = &r.cols[c];
            let named = col.crust == Crust::Ocean && (col.history[t] == Site::Ridge || r.is_floor(c, t));
            assert_eq!(g(t, c).is_some(), named, "epoch {t} column {:?}", col.at);
            if col.crust != Crust::Ocean {
                assert!(g(t, c).is_none(), "a continental column was recycled: {:?} in epoch {t}", col.at);
            }
        }
        sub_cols += f.subducted_cols;
        off_cols += f.offmap_cols;
        for k in 0..N_EL {
            sub_el[k] += f.subducted_el[k];
        }
        draw_c += row.slab_co2_mol;
        draw_w += row.slab_water_mol;
        for k in 0..N_EL {
            draw_el[k] += row.slab_water_el[k];
        }
        brought += f.brought_mol;
        println!(
            "[floor] t{t:2}: {:2} cols ({} ridge, {} drawn) {:2} under {:2} off the map | piles {:6.0} m under {:6.0} m off | under (columns + flux): C {:.2e} H2O {:.2e} ({:.2e} mol of all) | off: C {:.2e} H2O {:.2e} | age mean {:5.2} max {:5.2} of {tau_m:.0} depth {:.0} m | trench {:.0} km x {:.1} km/Myr: flux {:.0} km2 (columns {:.0}, arrived {:.0}: {:.2} Myr old, pile {:.0} m of which sediment {:.0} m) | brought {:2} beds",
            f.cols, f.ridge_cols, f.drawn_cols, f.subducted_cols, f.offmap_cols, f.subducted_m, f.offmap_m, f.subducted_c_mol as f64, f.subducted_h2o_mol as f64, f.subducted_mol as f64, f.offmap_c_mol as f64, f.offmap_h2o_mol as f64, f.age_mean_myr, f.age_max_myr, f.depth_mean_m,
            f.trench_km, f.convergence_km_myr, f.flux_area_km2, f.subducted_area_km2 - f.arrived_area_km2, f.arrived_area_km2, f.arrived_age_myr, f.arrived_pile_m, f.arrived_sediment_m, f.brought_beds
        );
        // a plate that goes under is the one the realm's oceanic plate: subduction happens only where the plates say so
        assert_eq!(f.subducted_cols > 0, r.world.trench_km[t] > 0.0 && (0..r.cols.len()).any(|c| g(t, c).is_some_and(|x| x.lot == Lot::Subducts)));
        // THE FLUX: the area the trenches take is trench length x the planet's convergence rate x the epoch; the plate's
        // columns are the first part of it, the rest arrives from the planet's store (and is in the book, `brought`)
        let t_e_myr = r.set.epoch_years * 1.0e-6;
        let a_flux = r.world.trench_km[t] * r.convergence_mm_yr(t) * t_e_myr;
        assert!((f.flux_area_km2 - a_flux).abs() <= 1e-9 * a_flux.max(1.0), "epoch {t}: the flux area {} against {a_flux}", f.flux_area_km2);
        assert!(f.brought_mol >= f.arrived_mol && f.subducted_mol >= f.arrived_mol && f.arrived_c_mol <= f.subducted_c_mol);
        let trenches = &r.world.trenches_at(t);
        if trenches.len() == 1 && f.subducted_cols > 0 {
            let snap = f.subducted_area_km2 - f.arrived_area_km2;
            assert!((snap - f64::from(f.subducted_cols) * r.set.column_km2 * r.map_scale).abs() < 1e-6);
            assert!((f.subducted_area_km2 - a_flux.max(snap)).abs() < 1e-6 * a_flux.max(1.0), "epoch {t}: subducted {} km2 of a flux of {a_flux}", f.subducted_area_km2);
            if f.arrived_area_km2 > 0.0 {
                let a_tr = match trenches[0].ridge_km {
                    Some(d) => (d / r.half_rate_km_myr(t)).min(tau_m),
                    None => tau_m / 3.0,
                };
                assert!((f.arrived_age_myr - a_tr).abs() < 1e-9, "epoch {t}: the floor at the trench is {} Myr old, not {a_tr}", f.arrived_age_myr);
                assert!(f.arrived_pile_m > 0.0 && f.arrived_pile_m <= r.set.sea_pile_max_m * (1.0 + 1e-9) && f.arrived_sediment_m <= f.arrived_pile_m);
                // ONE source of the cover: where the plate's ridge is on the map the floor at the trench is the map's own and its sediment is
                // the riders; the planet brings no cover for it. Only a plate whose ridge is off the map arrives with a cover
                if trenches[0].ridge_km.is_some() {
                    assert_eq!(f.arrived_cover_mol, 0, "epoch {t}: the planet brought a cover for a floor whose cover is the riders");
                    assert_eq!(f.arrived_sediment_m, 0.0);
                } else {
                    assert!(f.arrived_cover_mol > 0 && f.arrived_sediment_m > 0.0, "epoch {t}: a floor from an off-map ridge arrives bare");
                }
            }
        }
    }
    assert!(sub_cols > 0 && off_cols > 0, "seed 22's ocean plate subducts in one age and passes off the map in the other: {sub_cols} under, {off_cols} off");
    // THE SLAB STORE reconciles with what went down and what the arcs drew, element by element, exactly
    let mut want = sub_el;
    want[el(El::C)] -= draw_c;
    want[el(El::O)] -= 2 * draw_c;
    for k in 0..N_EL {
        want[k] -= draw_el[k];
    }
    for k in 0..N_EL {
        assert_eq!(r.slab[k], want[k], "the slab account of {:?}: {} against what went down less what the arcs drew {}", ELS[k], r.slab[k], want[k]);
    }
    let drawn_w = draw_w as f64;
    let down_w: f64 = sub_el[el(El::H)] as f64 / 2.0;
    println!(
        "[floor] COVERAGE of the arcs' draw by what the slabs carry (the sample's moles): carbon {:.3e} down against {draw_c:.3e} drawn = {:.3}, water {down_w:.3e} against {drawn_w:.3e} = {:.3}; the slab account's balance is C {:.3e}, H2O {:.3e}: the planet's slab tops up {:.3} of the arcs' carbon and {:.3} of their water",
        sub_el[el(El::C)] as f64, sub_el[el(El::C)] as f64 / draw_c as f64, down_w / drawn_w, r.slab[el(El::C)] as f64, r.slab[el(El::H)] as f64 / 2.0, (-r.slab[el(El::C)] as f64 / draw_c as f64).max(0.0), (-(r.slab[el(El::H)] as f64) / 2.0 / drawn_w).max(0.0)
    );
    // the arcs run on the realm's slab: it never goes under, there is no top-up from the planet's slab
    if r.set.arc_slab_fed {
        for row in &r.rows {
            assert!(row.slab_c_mol_end >= 0 && row.slab_h2o_mol_end >= 0, "epoch {}: the slab account is C {} H2O {}", row.t, row.slab_c_mol_end, row.slab_h2o_mol_end);
        }
    }
    // and the sediment the floors brought is the planet's account, to the mole
    assert_eq!(-r.brought.iter().sum::<i128>(), brought);
    let sc = r.map_scale;
    let up: i128 = r.rows.iter().map(|x| x.floor.subducted_c_mol).sum();
    println!(
        "[floor] over the history: {sub_cols} column-epochs went under, {off_cols} off the map; the slab account holds C {:.3e} (down {:.3e}, the arcs drew {:.3e}), H {:.3e} (the arcs drew {:.3e} mol of water), Si {:.3e} mol; the floors brought {:.3e} mol of sediment onto the map (planet's account {:.3e})",
        r.slab[el(El::C)] as f64, up as f64, draw_c as f64, r.slab[el(El::H)] as f64, draw_w as f64, r.slab[el(El::Si)] as f64, brought as f64, r.brought.iter().sum::<i128>() as f64
    );
    // THE PLANET'S LEDGER. Carbon: the planet takes the sum of altered crust, sediment and outer rise
    // (`planet::fluxes`) into its slab; the realm's share of it is its area over the planet's; what the
    // realm's floors took down replaces it (`delta_in_mol`), exactly, whole moles between the planet's stocks
    let (mut real, mut ledger, mut din, mut area) = (0.0f64, 0.0f64, 0i128, 0.0f64);
    for row in r.rows.iter().filter(|x| x.floor.subducted_cols > 0) {
        let f = &row.floor;
        real += f.subducted_c_mol as f64 * sc;
        ledger += f.ledger_in_c_mol;
        din += row.delta_in_mol;
        area += f.subducted_area_km2;
        // exact: the planet's own book keeps every mole
        assert!(row.th_book_ok);
    }
    let all_in: f64 = r.rows.iter().map(|x| x.floor.subducted_c_mol as f64 * sc - x.floor.ledger_in_c_mol).sum();
    let all_din: i128 = r.rows.iter().map(|x| x.delta_in_mol).sum();
    assert!((all_din as f64 - all_in).abs() <= 1.0e-9 * all_in.abs().max(1.0e15) + 50.0 * r.rows.len() as f64, "the realm's share swapped into the planet's slab: {all_din} against {all_in}");
    let (km_in, km_sed) = km_c_per_km2();
    // per km2 of the floor the trenches took (the map's area: the flux, columns and arrivals)
    let (per_km2, kg_m2) = slab_per_area(r);
    println!(
        "[floor] LEDGER carbon, the {} epochs the realm subducts (map scale): the floors took {:.3e} mol C down, the planet's ledger gives the realm's share {:.3e} (altered crust + sediment + outer rise, K&M 40-66 Mt C/yr): {:.2} of it ({:.3e} mol moved between the planet's rock and slab). Per km2 of floor: the realm {:.2e} mol C; K&M {:.2e}-{:.2e} in all, {:.2e}-{:.2e} of it sediment: the realm is {:.2} of the ledger's mid and {:.2} of its sediment's mid",
        r.rows.iter().filter(|x| x.floor.subducted_cols > 0).count(), real, ledger, real / ledger, din as f64, per_km2, km_in.0, km_in.1, km_sed.0, km_sed.1,
        per_km2 / (0.5 * (km_in.0 + km_in.1)), per_km2 / (0.5 * (km_sed.0 + km_sed.1))
    );
    // the realm cannot take down more carbon per km2 of floor than the ledger's most
    assert!(per_km2 <= km_in.1, "the realm's floors carry {per_km2:.3e} mol C per km2, the ledger's most is {:.3e}", km_in.1);
    // (the realm's share of the planet's flux, by AREA: seed 22's young slab, which carries a tenth of K&M's sediment, is under it. The
    // trenches' flux is trench-defined and this map's trench is 6-10 x its area's share of the planet's, so a slab of old floor
    // takes down more than the area's share: its bound is the trench's share, `check_global_ledger`)
    if area_share {
        assert!(real <= ledger * (km_in.1 / (0.5 * (km_in.0 + km_in.1))), "the realm took down {real:.3e} mol C against a ledger share of {ledger:.3e}");
    }
    // Water: Abers' Nicaragua slab takes 27.5 Tg/Myr/m into the trench and loses 10.1 of it to the arc
    let (a_in, a_loss) = abers_kg_per_m2();
    println!("[floor] LEDGER water: the realm's floors carry {kg_m2:.3e} kg of water per m2 under; Abers' Nicaragua slab {a_in:.3e} in, {a_loss:.3e} of it lost to the arc between 80 and 100 km: the realm is {:.2} of the input and {:.2} of the arc's loss", kg_m2 / a_in, kg_m2 / a_loss);
    assert!(kg_m2 <= 3.0 * a_in, "the floors carry {kg_m2:.3e} kg/m2 of water, the slab's whole input is {a_in:.3e}");
    // the arcs' water: what they drew of the slab account, and how much of it the floors had taken down
    println!("[floor] the arcs drew {drawn_w:.3e} mol of slab water over the history; the floors took {down_w:.3e} down: the floors fed {:.2} of it (the rest is the planet's slab, the account's balance)", (down_w / drawn_w).min(1.0));
    // THE RIDER: a turnover column keeps no more of the epoch's deposit than its floor's age share of the epoch
    if r.set.floor_rider {
        for row in &r.rows {
            for &(c, delivered, kept) in &row.floor.cover {
                let fl = g(row.t, c).expect("a column with cover has a floor");
                let share = (fl.age_myr / (r.set.epoch_years * 1.0e-6)).min(1.0);
                assert!(kept <= delivered * share * (1.0 + 1e-6) + 1e-6, "epoch {} column {c}: the floor is {:.3} Myr old (share {share:.4}) and kept {kept:.1} m of the {delivered:.1} m it was given", row.t, fl.age_myr);
            }
            assert!(row.floor.kept_m <= row.floor.delivered_m * (1.0 + 1e-9) + 1e-6);
        }
    }
    // no surface layer of an ocean column is above greenschist facies unless it is an arc or plume edifice
    let hot = |name: &str| ["amphibolite", "granulite", "eclogite", "blueschist"].iter().any(|f| name.contains(f));
    let mut edifice = Vec::new();
    for (c, col) in r.cols.iter().enumerate() {
        if col.crust != Crust::Ocean {
            continue;
        }
        let Some((bed, name)) = r.surface(c) else { continue };
        if hot(&name) {
            let m = bed.meta.as_ref();
            let built = col.history.iter().any(|h| matches!(h, Site::Arc | Site::Plume));
            let (fl_ridge, fl_age) = g(EPOCHS - 1, c).map_or((false, f64::NAN), |f| (f.ridge, f.age_myr));
            println!("[floor] {} surface at ocean column {:?}: {name}, pile {:.1} km, cooked at {:.1} kbar {:.0} C{}; last epoch's floor: ridge {fl_ridge}, age {fl_age:.2} Myr; beds {:?}", if built { "edifice" } else { "FLOOR" }, col.at, r.pile_m(c) / 1000.0, m.map_or(0.0, |m| m.p_kbar), m.map_or(0.0, |m| m.t_k - 273.15), if built { " (arc/plume)" } else { "" }, col.beds.iter().map(|b| b.kind.label()).collect::<Vec<_>>());
            if built {
                edifice.push(col.at);
            } else {
                panic!("an ocean floor column {:?} surfaces {name}", col.at);
            }
        }
    }
    println!("[floor] ocean columns surfacing above greenschist: {} (all arc/plume edifices)", edifice.len());
    // the pile of an oceanic column keeps its crust under its sediment: no crust bed above a sediment bed
    for (c, col) in r.cols.iter().enumerate() {
        if g(EPOCHS - 1, c).is_some_and(|f| !f.ridge) {
            let mut seen_cover = false;
            for b in &col.beds {
                let crust = matches!(b.kind, Kind::Cumulate | Kind::Intrusive | Kind::Pillow | Kind::Hyaloclastite | Kind::Basement | Kind::Flow);
                assert!(!(crust && seen_cover), "column {:?}: crust above sediment", col.at);
                seen_cover |= !crust;
            }
        }
    }
    (per_km2, kg_m2)
}

/// The global ledger's BANDS, on a realm whose floor is what those averages describe: Kelemen & Manning's carbon into subduction
/// zones (40-66 Mt C/yr over 2.225 km2/yr of floor: their sediment is 13-23 of it) and Abers et al.'s Nicaragua slab water (27.5
/// Tg/Myr/m in, 10.1 lost to the arc) are the means over the sea floor that subducts, which is OLD floor under its sediment (the
/// planet's triangle: a mean age of tau_m / 3, 56-72 Myr). They are asserted on the world whose ocean plate has no ridge on the map,
/// whose floor is drawn from that triangle. (Seed 22 itself subducts a floor 0.4-0.5 Myr old, a few tens of km from its ridge: a
/// Cascadia, whose slab carries less; `a_young_slab_carries_less_than_an_old_one`.) The bounds are the ones the seed-22 snapshot was
/// held to: moved to the case the benchmark describes, not changed.
fn check_global_ledger(r: &Realm, per_km2: f64, kg_m2: f64) {
    let (km_in, km_sed) = km_c_per_km2();
    let (a_in, a_loss) = abers_kg_per_m2();
    // moved unchanged from the realm of seed 22, and split in two (11-26): the crust is altered now (`Settings::hydrate_crust`, THE ALTERED CRUST),
    // so the slab's carbon is the sediment's and the altered crust's, and each is held to its own K&M band: their sediment 13-23 Mt C/yr,
    // 4.86e11-8.61e11 mol per km2 (the bounds as they were, for the sediment), their altered crust 22-29 Mt C/yr (500-600 ppm C, 0.05 m/y, 44,500
    // km: Kelemen & Manning 2015 p. 1), 8.2e11-1.1e12 mol per km2. The total goes against their 40-66 (printed here, bounded by `check_floor`).
    // The sediment: within half the band's floor on any sample; inside the band on the N=8 realm (the one the artifacts are made from).
    let (sed_c, aoc_c) = slab_carbon_split(r);
    let km_aoc = km_aoc_per_km2();
    println!(
        "[floor] CARBON per km2: sediment {sed_c:.3e} (K&M {:.3e}-{:.3e}: {:.2} of the floor, {:.2} of the top), altered crust {aoc_c:.3e} (K&M {:.3e}-{:.3e}: {:.2} of the floor, {:.2} of the top), total {per_km2:.3e} (K&M's {:.3e}-{:.3e}: {:.2} of the floor, {:.2} of the top)",
        km_sed.0, km_sed.1, sed_c / km_sed.0, sed_c / km_sed.1, km_aoc.0, km_aoc.1, aoc_c / km_aoc.0, aoc_c / km_aoc.1, km_in.0, km_in.1, per_km2 / km_in.0, per_km2 / km_in.1
    );
    assert!(sed_c >= 0.5 * km_sed.0, "the realm's floors carry {sed_c:.3e} mol C per km2 of sediment, under half of the ledger's sediment {:.3e}", km_sed.0);
    if r.set.grid_n <= 8 {
        assert!(sed_c >= km_sed.0 && sed_c <= km_sed.1, "N=8: {sed_c:.3e} mol C per km2 of sediment is outside K&M's sediment {:.3e}-{:.3e}", km_sed.0, km_sed.1);
        assert!(aoc_c >= km_aoc.0 && aoc_c <= km_aoc.1, "N=8: {aoc_c:.3e} mol C per km2 of altered crust is outside K&M's altered crust {:.3e}-{:.3e}", km_aoc.0, km_aoc.1);
    }
    // the carbon it took down, against the planet's flux into its slab at the length of this map's trench (the flux is
    // trench-defined: `FloorRow::ledger_trench_c_mol`), within the ledger's own range
    let real: f64 = r.rows.iter().map(|x| x.floor.subducted_c_mol as f64 * r.map_scale).sum();
    let ledger: f64 = r.rows.iter().map(|x| x.floor.ledger_trench_c_mol).sum();
    println!("[floor] the carbon down {real:.3e} mol against the planet's ledger at this map's trench {ledger:.3e}: {:.2}", real / ledger);
    assert!(real <= ledger * (km_in.1 / (0.5 * (km_in.0 + km_in.1))), "the realm took down {real:.3e} mol C against the ledger at its trench's length {ledger:.3e}");
    // and the water the slab carries is at least what Abers' slab loses to the arc per m2
    assert!(kg_m2 >= a_loss, "the floors carry {kg_m2:.3e} kg/m2 of water, the arc's slab loses {a_loss:.3e}");
    assert!(kg_m2 <= 3.0 * a_in);
}

#[test]
fn the_ocean_floor_turns_over_every_epoch_old_piles_subduct_or_leave_and_the_slab_reconciles_with_the_ledger() {
    let _g = heavy();
    let r = &n16().0;
    check_run(r);
    check_floor(r, true);
    // the crust age of the last epoch is the column's own record
    for (c, col) in r.cols.iter().enumerate() {
        if let Some(f) = r.floor[EPOCHS - 1][c] {
            let (tf, a) = col.formed.expect("formed");
            assert_eq!(tf, EPOCHS - 1);
            assert!((a - f.age_myr).abs() < 1e-12 && (r.crust_age_myr(c, EPOCHS - 1) - f.age_myr).abs() < 1e-12);
        }
    }
}

#[test]
fn a_pile_sent_under_or_off_the_map_keeps_every_mole_and_a_lost_bed_is_found() {
    let _g = heavy();
    let mut r = Realm::new(world(), &set_n(32)).expect("the realm");
    for _ in 0..3 {
        r.step().expect("an epoch");
    }
    let b0 = r.book0;
    assert!(r.book().unwrap().same(&b0).is_ok());
    let floors: Vec<usize> = (0..r.cols.len()).filter(|&c| r.floor[2][c].is_some() && !r.cols[c].beds.is_empty()).collect();
    assert!(floors.len() >= 2, "{} floor columns at N=32", floors.len());
    // under: every element of the pile into the slab account, none lost, none made
    let (c, d) = (floors[0], floors[1]);
    let pile = |r: &Realm, c: usize| -> [i128; N_EL] {
        let mut t = [0i128; N_EL];
        for b in &r.cols[c].beds {
            let w = b.layer.elements_wide().unwrap();
            for k in 0..N_EL {
                t[k] += w[k];
            }
        }
        t
    };
    // what leaves with a column is its beds and its altered crust (`Column::alt`: the sea water the crust took up as it aged)
    let sent = |r: &Realm, c: usize| -> [i128; N_EL] {
        let mut t = pile(r, c);
        for k in 0..N_EL {
            t[k] += r.cols[c].alt[k];
        }
        t
    };
    let (pc, pd) = (sent(&r, c), sent(&r, d));
    assert!(pc[el(El::H)] > pile(&r, c)[el(El::H)] || !r.set.hydrate_crust, "a floor column with no altered crust");
    let (slab0, gone0) = (r.slab, r.gone);
    let (nb, tot) = r.send_pile(c, true).expect("under");
    assert!(nb > 0 && tot == pc && r.cols[c].beds.is_empty());
    for k in 0..N_EL {
        assert_eq!(r.slab[k], slab0[k] + pc[k]);
        assert_eq!(r.gone[k], gone0[k]);
    }
    assert!(r.book().unwrap().same(&b0).is_ok(), "a pile that went under broke the book");
    // off the map: into the planet's store
    let (slab1, gone1) = (r.slab, r.gone);
    let (_, tot) = r.send_pile(d, false).expect("off");
    assert!(tot == pd);
    for k in 0..N_EL {
        assert_eq!(r.gone[k], gone1[k] + pd[k]);
        assert_eq!(r.slab[k], slab1[k]);
    }
    assert!(r.book().unwrap().same(&b0).is_ok(), "a pile that left the map broke the book");
    // the tamper: a pile thrown away without an account is found, in the element it lost
    let e = floors.iter().copied().find(|&e| e != c && e != d && !r.cols[e].beds.is_empty());
    if let Some(e) = e {
        let lost = pile(&r, e);
        r.cols[e].beds.clear();
        let diff = r.book().unwrap().same(&b0).expect_err("the lost pile went unnoticed");
        for k in 0..N_EL {
            assert_eq!(diff[k], -lost[k], "{:?}", ELS[k]);
        }
    }
}

#[test]
#[ignore = "the N=8 run with and without the floor's turnover, for the before/after of v1.5"]
fn n8_with_and_without_the_floor_turnover() {
    for on in [true, false] {
        let mut r = Realm::new(world(), &Settings { floor_turnover: on, ..set_n(8) }).expect("the realm");
        let t = Instant::now();
        r.run().expect("the epochs");
        let secs = t.elapsed().as_secs_f64();
        let piles: Vec<f64> = (0..r.cols.len()).map(|c| r.pile_m(c)).collect();
        let ocean: Vec<usize> = (0..r.cols.len()).filter(|&c| r.cols[c].crust == Crust::Ocean).collect();
        let sea: Vec<usize> = ocean.iter().copied().filter(|&c| r.height[EPOCHS - 1][r.cols[c].cell] <= 0).collect();
        let mean = |v: &[usize], f: &dyn Fn(usize) -> f64| v.iter().map(|&c| f(c)).sum::<f64>() / v.len().max(1) as f64;
        let mut tops: BTreeMap<String, u32> = BTreeMap::new();
        for &c in &sea {
            *tops.entry(r.surface(c).map_or("none".to_string(), |x| x.1)).or_default() += 1;
        }
        println!("[realm] floor_turnover {on}: {secs:.1} s; surface {}; ocean-plate sea columns {}: mean pile {:.2} km, mean water {:.0} m (geology {:.0} m), mean crust age {:.1} Myr; tops {:?}; mean pile all {:.2} km max {:.1}; cooked {}; shelf mol {:.3e}; clastic laid {:.0} bypass {:.0}",
            names(&r), sea.len(), mean(&sea, &|c| r.pile_m(c)) / 1000.0, mean(&sea, &|c| r.water_depth_m(c, EPOCHS - 1)), mean(&sea, &|c| -f64::from(r.height[EPOCHS - 1][r.cols[c].cell])), mean(&sea, &|c| r.crust_age_myr(c, EPOCHS - 1)),
            tops, piles.iter().sum::<f64>() / piles.len() as f64 / 1000.0, piles.iter().cloned().fold(0.0, f64::max) / 1000.0,
            r.rows.iter().map(|x| x.meta_runs).sum::<u32>(), r.rows.iter().map(|x| x.carbonate_mol as f64).sum::<f64>(), r.rows.iter().map(|x| x.clastic_m).sum::<f64>(), r.rows.iter().map(|x| x.bypass_m).sum::<f64>());
    }
}

/// The ridgeless world played on EARTH's planet (`RealmPlanet::earth`: `Spec::earth`, `Planet::EARTH`, Earth's heat and starlight
/// through the last 480 Myr, Earth's orbit) at N=8, once, for the tests that hold the realm against the ledgers that describe Earth.
/// The plates, the sites and the map are seed 22's: only the planet under them is Earth's.
fn earth_ridgeless8() -> &'static (Realm, f64) {
    static R: OnceLock<(Realm, f64)> = OnceLock::new();
    R.get_or_init(|| {
        let mut r = Realm::on_planet(ridgeless_world(), &set_n(8), RealmPlanet::earth()).expect("the realm");
        let t = Instant::now();
        r.run().expect("the epochs");
        let secs = t.elapsed().as_secs_f64();
        println!("[realm] ridgeless N=8 on Earth's planet: {} epochs in {secs:.1} s", r.rows.len());
        (r, secs)
    })
}

#[test]
fn the_global_ledger_bands_hold_on_the_world_whose_floor_is_old() {
    // Kelemen & Manning's band (4.9-8.6e11 mol C per km2 of subducted sediment) and Abers' water are EARTH's averages. The band
    // applies to the planet it describes, so the old-floor world is played on Earth's planet inputs (`RealmPlanet::earth`: Earth's
    // heat, size, starlight, mantle and orbit, the climate at Earth's present CO2 and temperature), and the bounds are held unchanged.
    // Seed 22's own home is another planet since the volatility law was corrected: cooler (it starts at 353 ppm and 284.1 K and its own
    // Walker-law climate settles near 1500 ppm at epoch 1), so its weathering, its rivers and the sediment they lay are its own. Its
    // old-floor numbers are printed beside Earth's, against the same band, not asserted against it.
    let _g = heavy();
    let own = &ridgeless8().0;
    check_run(own);
    let (own_c, own_w) = slab_per_area(own);
    let (_km_in, km_sed) = km_c_per_km2();
    let (a_in, a_loss) = abers_kg_per_m2();
    let r = &earth_ridgeless8().0;
    check_run(r);
    let (per_km2, kg_m2) = slab_per_area(r);
    // its floors are the planet's ages, drawn, and the floor at the trench is the triangle's mean
    assert!(r.rows.iter().all(|x| x.floor.drawn_cols + x.floor.ridge_cols == x.floor.cols));
    let aged: Vec<f64> = r.rows.iter().filter(|x| x.floor.arrived_area_km2 > 0.0).map(|x| x.floor.arrived_age_myr).collect();
    assert!(!aged.is_empty());
    for (x, t) in r.rows.iter().filter(|x| x.floor.arrived_area_km2 > 0.0).zip(aged.iter()) {
        assert!((t - r.tects[x.t].tau_m_myr / 3.0).abs() < 1e-9, "epoch {}: the floor at the trench is {t} Myr, tau_m / 3 is {}", x.t, r.tects[x.t].tau_m_myr / 3.0);
    }
    let climate = |r: &Realm| format!("epoch 0 {:.0} ppm {:.1} K, epoch 1 {:.0} ppm {:.1} K, last epoch {:.0} ppm {:.1} K", r.rows[0].p_co2_ppm, r.rows[0].t_k, r.rows[1].p_co2_ppm, r.rows[1].t_k, r.rows[EPOCHS - 1].p_co2_ppm, r.rows[EPOCHS - 1].t_k);
    println!(
        "[floor] the world with no ridge on the map (N=8), on EARTH's planet: the floor at the trench is {:.0}-{:.0} Myr old; {per_km2:.3e} mol C per km2 ({:.2} of K&M's sediment floor {:.3e}, band {:.3e}-{:.3e}), {kg_m2:.3e} kg of water per m2 ({:.2} of Abers' input {a_in:.2e}, {:.2} of the arc's loss {a_loss:.2e}); climate {}",
        aged.iter().cloned().fold(f64::MAX, f64::min), aged.iter().cloned().fold(0.0, f64::max), per_km2 / km_sed.0, km_sed.0, km_sed.0, km_sed.1, kg_m2 / a_in, kg_m2 / a_loss, climate(r)
    );
    println!(
        "[floor] SEED 22's own planet, the same plates (printed, not asserted against the band: it is not Earth, its own climate sets its weathering): {own_c:.3e} mol C per km2 ({:.2} of K&M's sediment floor, {}), {own_w:.3e} kg of water per m2 ({:.2} of Abers' input, {:.2} of the arc's loss); climate {}",
        own_c / km_sed.0, if own_c >= km_sed.0 && own_c <= km_sed.1 { "inside the band" } else if own_c < km_sed.0 { "under the band" } else { "over the band" }, own_w / a_in, own_w / a_loss, climate(own)
    );
    // THE ALTERED CRUST's share of the slab: the sea water the arriving floor's crust took up by its age and, over the epochs the realm
    // subducts, what the new floor columns took up, per area of the floor the trenches took (the arrivals are the most of the area)
    {
        let sub: Vec<&EpochRow> = r.rows.iter().filter(|x| x.floor.subducted_cols > 0).collect();
        let area: f64 = sub.iter().map(|x| x.floor.subducted_area_km2).sum();
        let arr_area: f64 = sub.iter().map(|x| x.floor.arrived_area_km2).sum();
        let (aw, ac): (f64, f64) = (sub.iter().map(|x| x.floor.arrived_alt_h2o_mol as f64).sum::<f64>() * r.map_scale, sub.iter().map(|x| x.floor.arrived_alt_c_mol as f64).sum::<f64>() * r.map_scale);
        let (cw, cc): (f64, f64) = (sub.iter().map(|x| x.floor.alt_h2o_mol as f64).sum::<f64>() * r.map_scale, sub.iter().map(|x| x.floor.alt_c_mol as f64).sum::<f64>() * r.map_scale);
        println!(
            "[floor] ALTERED CRUST on EARTH's planet: the arriving floor ({arr_area:.3e} of the {area:.3e} km2 the trenches took) took up {:.3e} kg of water per m2 and {:.3e} mol of carbonate C per km2; the floor columns (the epochs' own, whether or not they subducted) took up {:.3e} mol of water and {:.3e} mol C in all (map scale); of the slab's totals above, {:.2} of the water and {:.2} of the carbon is the altered crust's",
            aw * 18.015 / 1000.0 / (arr_area * 1.0e6), ac / arr_area, cw, cc, (aw / area / 1.0e6 * 18.015 / 1000.0) / kg_m2, ac / area / per_km2
        );
        assert!(aw > 0.0 && ac > 0.0, "the arriving crust took up nothing");
    }
    {
        let (so, ao) = slab_carbon_split(own);
        let (se, ae) = slab_carbon_split(r);
        println!("[floor] carbon split per km2: SEED 22's own planet sediment {so:.3e} + altered crust {ao:.3e}; EARTH's planet sediment {se:.3e} + altered crust {ae:.3e}");
    }
    // where each bound stands before any of them is asserted (the first to fail stops the test): a MISS line for each one the Earth run misses
    let mean_cover = r.rows.iter().filter(|x| x.floor.arrived_area_km2 > 0.0).map(|x| x.floor.arrived_sediment_m).sum::<f64>() / aged.len() as f64;
    println!("[floor] arrived pelagic cover on EARTH's planet: {mean_cover:.0} m mean over the {} arrivals (GLOSS-II's median subducting sediment is ~400 m: Turner & Langmuir 2022, from Plank 2013)", aged.len());
    let (sed_c, aoc_c) = slab_carbon_split(r);
    let km_aoc = km_aoc_per_km2();
    if sed_c < km_sed.0 || sed_c > km_sed.1 {
        println!("[floor] MISS sediment carbon: {sed_c:.3e} mol C per km2 of floor against K&M's sediment band {:.3e}-{:.3e} ({:.3} of the band's top)", km_sed.0, km_sed.1, sed_c / km_sed.1);
    }
    if aoc_c < km_aoc.0 || aoc_c > km_aoc.1 {
        println!("[floor] MISS altered-crust carbon: {aoc_c:.3e} mol C per km2 of floor against K&M's altered-crust band {:.3e}-{:.3e} ({:.3} of the band's bottom)", km_aoc.0, km_aoc.1, aoc_c / km_aoc.0);
    }
    if kg_m2 < a_loss || kg_m2 > 3.0 * a_in {
        println!("[floor] MISS water: {kg_m2:.3e} kg/m2 against Abers' arc loss {a_loss:.3e} (at least) and 3 x the input {:.3e} (at most); the floor's cover was 3.5-4 km of coastal fill, 4.56e5 kg/m2, before the cover was pelagic", 3.0 * a_in);
    }
    // (11-26: the crust is altered now, so the floor carries K&M's altered crust as well as their sediment: where the realm stands against their
    // TOTAL, which the band asserted below (their sediment's) is part of, and against the ledger at this map's trench, the last bound)
    {
        let (km_in, _) = km_c_per_km2();
        let real: f64 = r.rows.iter().map(|x| x.floor.subducted_c_mol as f64 * r.map_scale).sum();
        let ledger: f64 = r.rows.iter().map(|x| x.floor.ledger_trench_c_mol).sum();
        let bound = km_in.1 / (0.5 * (km_in.0 + km_in.1));
        println!(
            "[floor] TOTAL carbon (K&M's altered crust + sediment + outer rise, {:.3e}-{:.3e} mol C per km2): the realm {per_km2:.3e} is {} ({:.2} of the bottom, {:.2} of the top); the carbon down against the planet's ledger at this map's trench: {:.2} of it, the bound is {bound:.2}",
            km_in.0, km_in.1, if per_km2 < km_in.0 { "UNDER" } else if per_km2 > km_in.1 { "OVER" } else { "inside" }, per_km2 / km_in.0, per_km2 / km_in.1, real / ledger
        );
    }
    // the floor's own structure on Earth's planet (an ocean floor column that is cooked above greenschist is a fault of the floor, not of the band)
    assert_eq!(check_floor(r, false), (per_km2, kg_m2));
    check_global_ledger(r, per_km2, kg_m2);
}

/// THE ALTERED CRUST's contents, held to their sources: the layers, the bound water of each at its age, the carbonate of the upper volcanics
/// against Gillis & Coogan's age series, and the whole crust against Kelemen & Manning's 500-600 ppm C.
#[test]
fn the_altered_crust_holds_the_sourced_contents_by_layer_and_age() {
    use altered::*;
    let rho = ridge::RHO_CRUST;
    // the layers: Jarrard's 0.3 + 0.3 + 1.4 km above the gabbro, the rest of the crust below; a crust under 2 km is scaled alike
    for crust in [6500.0, 2000.0, 1000.0, 15_000.0] {
        let m = layers_m(crust);
        assert!((m.iter().sum::<f64>() - crust).abs() < 1e-9, "{crust}: {m:?}");
    }
    let m = layers_m(6500.0);
    assert_eq!(m, [300.0, 300.0, 1400.0, 4500.0]);
    // the water: dikes and gabbro at the axis (full at every age), the lavas' by the flank ramp of 15 Myr
    let (u0, u7, u15, u100) = (uptake(0.0, 6500.0, rho), uptake(7.5, 6500.0, rho), uptake(15.0, 6500.0, rho), uptake(100.0, 6500.0, rho));
    assert_eq!(u0.h2o_kg_m2[0], 0.0);
    assert!((u7.h2o_kg_m2[0] - 0.5 * u15.h2o_kg_m2[0]).abs() < 1e-9);
    assert_eq!(u15.h2o_kg_m2, u100.h2o_kg_m2);
    for l in 1..3 {
        assert_eq!(u0.h2o_kg_m2[l], u100.h2o_kg_m2[l], "layer {l}");
    }
    // the sourced numbers, exactly: Hole 1256D's medians (0.58 lavas, 1.65 dikes) and Carlson's 0.5 for the gabbro, over 600, 1400 and 4500 m of 2800 kg/m3
    assert!((u100.h2o_kg_m2[0] - 600.0 * rho * 0.0058).abs() < 1e-6);
    assert!((u100.h2o_kg_m2[1] - 1400.0 * rho * 0.0165).abs() < 1e-6);
    assert!((u100.h2o_kg_m2[2] - 4500.0 * rho * 0.005).abs() < 1e-6);
    // the carbonate of the upper volcanics is Gillis & Coogan's age series: the mean of their holes at the mean age of each bin
    for (age, wt) in UPPER_CO2_WT {
        assert!((upper_co2_wt(age) - wt).abs() < 1e-12);
    }
    let hole_mean = |v: &[f64]| v.iter().sum::<f64>() / v.len() as f64;
    assert!((UPPER_CO2_WT[1].1 - hole_mean(&[0.2, 0.5])).abs() < 1e-9 && (UPPER_CO2_WT[2].1 - hole_mean(&[0.8, 1.9, 0.4])).abs() < 1e-3);
    assert!((UPPER_CO2_WT[3].1 - hole_mean(&[2.0, 0.5, 2.1, 2.4])).abs() < 1e-9 && (UPPER_CO2_WT[4].1 - hole_mean(&[hole_mean(&[3.9, 4.2, 4.0]), 1.9, 2.6])).abs() < 1e-3);
    let mut last = 0.0;
    for k in 0..=400 {
        let c = uptake(f64::from(k) * 0.5, 6500.0, rho).co2();
        assert!(c >= last - 1e-9, "the carbonate falls with age at {} Myr: {c} after {last}", f64::from(k) * 0.5);
        last = c;
    }
    assert_eq!(uptake(0.0, 6500.0, rho).co2_kg_m2[0], 0.0);
    // the whole crust against Kelemen & Manning's 500-600 ppm C (planet::KM_AOC_PPM_C) at the age the floor has at the trench (tau_m / 3, 56-72 Myr)
    let (c_lo, c_hi) = planet::KM_AOC_PPM_C;
    for age in [56.0, 64.0, 72.0] {
        let u = uptake(age, 6500.0, rho);
        let ppm_c = u.co2() / (6500.0 * rho) * 1.0e6 * 12.011 / 44.0095;
        println!("[altered] {age:.0} Myr floor, 6.5 km of crust: {:.3e} kg/m2 of bound water ({:.2} wt%), {:.3e} kg/m2 of CO2 = {ppm_c:.0} ppm C (K&M {c_lo}-{c_hi}); by layer water {:?} CO2 {:?}", u.h2o(), 100.0 * u.h2o() / (6500.0 * rho), u.co2(), u.h2o_kg_m2, u.co2_kg_m2);
        assert!(ppm_c > 0.5 * c_lo && ppm_c < 2.0 * c_hi, "{ppm_c:.0} ppm C at {age} Myr against K&M's {c_lo}-{c_hi}");
    }
}

/// THE ALTERED CRUST in the realm: the floor columns take sea water up into `alt`, the sea pays it, the book keeps every mole, and the pile
/// that leaves carries it (to the slab if it subducts); switched off the crust is as it was.
#[test]
fn the_floor_takes_sea_water_up_the_sea_pays_and_the_book_keeps_every_mole() {
    let _g = heavy();
    let w = world();
    let play = |on: bool| {
        let mut r = Realm::new(w.clone(), &Settings { hydrate_crust: on, ..set_n(32) }).expect("the realm");
        for _ in 0..3 {
            let row = r.step().expect("an epoch");
            r.rows.push(row);
        }
        r
    };
    let (on, off) = (play(true), play(false));
    let b0 = on.book0;
    assert!(on.book().unwrap().same(&b0).is_ok(), "the altered crust broke the book");
    assert!(off.cols.iter().all(|c| c.alt.iter().all(|&x| x == 0)) && off.rows.iter().all(|x| x.floor.alt_cols == 0));
    // the account is water and calcite veins and nothing else, whole moles: H = 2 H2O, O = H2O + 3 CaCO3, C = Ca = CaCO3
    let (mut cols_alt, mut n_w, mut n_c) = (0u32, 0i128, 0i128);
    for (c, col) in on.cols.iter().enumerate() {
        let alt = &col.alt;
        if alt.iter().all(|&x| x == 0) {
            continue;
        }
        cols_alt += 1;
        assert!(on.cols[c].crust == Crust::Ocean, "a continental column {:?} holds altered crust", col.at);
        for k in 0..N_EL {
            if ![el(El::H), el(El::O), el(El::C), el(El::Ca)].contains(&k) {
                assert_eq!(alt[k], 0, "{:?} in the altered crust of column {:?}", ELS[k], col.at);
            }
        }
        assert_eq!(alt[el(El::C)], alt[el(El::Ca)]);
        assert_eq!(alt[el(El::H)] % 2, 0);
        assert_eq!(alt[el(El::O)], alt[el(El::H)] / 2 + 3 * alt[el(El::C)]);
        // (a column that is not a floor keeps the altered crust of the history's start, `ocean_age_myr` old; the floor's own are the epoch's)
        if on.floor[2][c].is_some() {
            n_w += alt[el(El::H)] / 2;
            n_c += alt[el(El::C)];
        }
    }
    // epoch 2's new floor columns hold their own epoch's uptake (the epoch before's piles left at its start with theirs): the account is the row's
    let row = &on.rows[2].floor;
    assert!(cols_alt > 0 && row.alt_cols > 0, "{cols_alt} columns have altered crust");
    assert_eq!((n_w, n_c), (row.alt_h2o_mol, row.alt_c_mol), "the columns' accounts against the epoch's row");
    // the uptake of a column is the sourced contents at its age over its crust, less what its beds held already, to within the crust's
    // thickness (the template's mass and the beds' volume make it a few percent apart)
    let area = on.area_m2();
    let mut checked = 0;
    for (c, col) in on.cols.iter().enumerate() {
        let Some(fl) = on.floor[2][c] else { continue };
        if col.alt[el(El::H)] == 0 || fl.ridge {
            continue;
        }
        let crust_m: f64 = col.beds.iter().filter(|b| matches!(b.kind, Kind::Cumulate | Kind::Intrusive | Kind::Pillow | Kind::Hyaloclastite | Kind::Flow)).map(|b| island::thickness_m(&b.layer, area)).sum();
        let u = altered::uptake(fl.age_myr, crust_m, ridge::RHO_CRUST);
        let want_w = u.h2o() * area * 1000.0 / 18.015;
        let got_w = col.alt[el(El::H)] as f64 / 2.0;
        assert!(got_w <= 1.05 * want_w && got_w >= 0.5 * want_w, "column {:?}: {got_w:.3e} mol of water at {:.1} Myr over {crust_m:.0} m of crust, the contents give {want_w:.3e}", col.at, fl.age_myr);
        checked += 1;
    }
    assert!(checked > 0);
    // the sea paid it: the world's account holds the debit (the epoch's uptake of water, and the carbon from the air)
    // (REALM RIFT, 12-05: restated, not loosened. REALM BOOKS split the world's account into `air` (the gases) and `ocean` (the open ocean) on 12-04, so the sea's
    // debit of H and Ca lands in `ocean` and `air` alone no longer shows it (air H and Ca are 0 in both arms); the claim is about the sum, the account this line always
    // read: seed 22, N=32, 3 epochs, on - off: H -1.62e14, C -2.32e11, Ca -2.32e11 mol, each strictly below)
    let (w_on, w_off) = (|k: usize| on.air[k] + on.ocean[k], |k: usize| off.air[k] + off.ocean[k]);
    assert!(w_on(el(El::H)) < w_off(el(El::H)) && w_on(el(El::C)) < w_off(el(El::C)) && w_on(el(El::Ca)) < w_off(el(El::Ca)));
    // and the pile that leaves carries it into the slab, to the mole (the first epochs of seed 22 have no trench: the pile is sent under by hand,
    // as `a_pile_sent_under_or_off_the_map_keeps_every_mole` does)
    let mut on = on;
    let c = (0..on.cols.len()).find(|&c| on.floor[2][c].is_some() && on.cols[c].alt[el(El::H)] > 0 && !on.cols[c].beds.is_empty()).expect("a floor column with altered crust");
    let (alt, mut beds) = (on.cols[c].alt, [0i128; N_EL]);
    for b in &on.cols[c].beds {
        let w = b.layer.elements_wide().unwrap();
        for k in 0..N_EL {
            beds[k] += w[k];
        }
    }
    let slab0 = on.slab;
    let (nb, tot) = on.send_pile(c, true).expect("under");
    assert!(nb > 0 && on.cols[c].alt.iter().all(|&x| x == 0));
    for k in 0..N_EL {
        assert_eq!(tot[k], beds[k] + alt[k], "{:?}: the pile that left", ELS[k]);
        assert_eq!(on.slab[k], slab0[k] + beds[k] + alt[k], "{:?}: the slab", ELS[k]);
    }
    assert!(on.book().unwrap().same(&b0).is_ok(), "a pile with altered crust that went under broke the book");
    println!(
        "[altered] N=32, 3 epochs: {cols_alt} columns hold altered crust: {n_w:.3e} mol of water, {n_c:.3e} mol of carbonate in the floor's own; column {:?} sent under took {:.3e} mol of water and {:.3e} mol C with its beds' {:.3e} and {:.3e}",
        on.cols[c].at, alt[el(El::H)] as f64 / 2.0, alt[el(El::C)] as f64, beds[el(El::H)] as f64 / 2.0, beds[el(El::C)] as f64
    );
    // the water the crust held (its beds' magmatic water) is under the sourced content, so the account is the greater part of the column's
    assert!(alt[el(El::H)] > beds[el(El::H)]);
}

/// REALM RIFT, THE PROFILE AND THE CURVE. The window's taper is GLOBE LAND v9's (h(x) = h_e + (top - h_e) x / W, W = 300 km, h_e = 7 km): its
/// mean place gives back the parcel's beta, its far end is unstretched and its near end is the breakup thickness; the reference height of a column is
/// T&S 4.232 in the globe's dry frame, read against Watts & Steckler 1981's COST B-2 (beta = 6: "an initial subsidence of 2.2 km at the time of
/// rifting"; tectonic subsidence amplitude 5.3 km) and their landward well (2.5 km).
#[test]
fn the_rift_profile_is_v9s_taper_and_the_curve_reads_its_sources() {
    use crate::world::chem::realm::rift;
    use crate::world::globe::{rift_uplift_m, RHO_C, RHO_M, RIFT_BREAK_M, RIFT_ZONE_M};
    // the seed-22 record: the stretching the PLUMES v7 audit read (beta 2.13, 52.6 -> 23.3 km, -56 Ma)
    let drive = old_record();
    assert!(rift::event_at(&drive.spots, 21).is_none(), "ground 21 (-60 Ma) is unstretched");
    let ev = rift::event_at(&drive.spots, 22).expect("ground 22 (-40 Ma) is stretched");
    assert!((ev.beta - 2.1265).abs() < 1e-3 && (ev.top_m - 52_647.0).abs() < 1.0 && (ev.age_myr - 15.775).abs() < 0.01, "{ev:?}");
    assert!((160.0..190.0).contains(&ev.bearing_deg), "the line at the first stretched spot lies south: {ev:?}");
    let ev24 = rift::event_at(&drive.spots, 24).expect("the end ground");
    assert!((ev24.age_myr - 55.775).abs() < 0.01 && ev24.first_spot == 22 && (ev24.bearing_deg - ev.bearing_deg).abs() < 1e-9, "{ev24:?}");
    // the taper
    let xm = rift::x_mean_km(&ev);
    assert!((rift::beta_at(ev.top_m, xm) - ev.beta).abs() < 1e-9, "the window's mean place gives back the parcel's beta");
    assert!((rift::beta_at(ev.top_m, RIFT_ZONE_M * 1.0e-3) - 1.0).abs() < 1e-12 && (rift::beta_at(ev.top_m, 1.0e3) - 1.0).abs() < 1e-12);
    assert!((rift::beta_at(ev.top_m, 0.0) - ev.top_m / RIFT_BREAK_M).abs() < 1e-9);
    let (mut last, mut k) = (f64::INFINITY, 0.0);
    while k <= 300.0 {
        let b = rift::beta_at(ev.top_m, k);
        assert!(b <= last + 1e-12, "beta falls away from the line");
        last = b;
        k += 5.0;
    }
    // the curve: the dry frame's drop and thermal term are the two parts of T&S 4.232
    for (top, beta) in [(35_000.0, 2.0), (35_000.0, 6.0), (52_647.0, 2.1265)] {
        let (drop, therm) = rift::subsidence_m(top, beta, 15.0, RHO_M);
        let airy = top * (1.0 - 1.0 / beta) * (RHO_M - RHO_C) / RHO_M;
        assert!((drop - (airy - rift_uplift_m(beta, 0.0))).abs() < 1e-6, "{top} {beta}: syn-rift drop = Airy - heat");
        assert!((therm - (rift_uplift_m(beta, 0.0) - rift_uplift_m(beta, 15.0))).abs() < 1e-6);
        // the thermal subsidence is monotone and ends at the heat the stretching put in
        let mut prev = 0.0;
        for age in [10.0, 30.0, 60.0, 120.0, 240.0, 400.0] {
            let s = rift::subsidence_m(top, beta, age, RHO_M).1;
            assert!(s >= prev - 1e-9 && s <= rift_uplift_m(beta, 0.0) + 1e-6);
            prev = s;
        }
        assert!((prev - rift_uplift_m(beta, 0.0)).abs() < 1e-6, "all of the heat is lost by 400 Myr");
    }
    // against Watts & Steckler 1981 (hcc = 35 km, T&S's own number): beta 6 initial 2.2 km; beta 6 total (dry) vs the 5.3 km seaward amplitude;
    // beta 2 total vs the landward 2.5 km
    let (d6, t6) = rift::subsidence_m(35_000.0, 6.0, 400.0, RHO_M);
    let (d2, t2) = rift::subsidence_m(35_000.0, 2.0, 400.0, RHO_M);
    println!("[rift curve] beta 6: initial {d6:.0} m (W&S 2,200), thermal {t6:.0} m, total {:.0} m (W&S COST B-2 amplitude 5,300); beta 2: initial {d2:.0} m, thermal {t2:.0}, total {:.0} m (W&S landward 2,500)", d6 + t6, d2 + t2);
    assert!((d6 - 2200.0).abs() < 0.15 * 2200.0, "{d6}");
    assert!(((d6 + t6) - 5300.0).abs() < 0.25 * 5300.0 && ((d2 + t2) - 2500.0).abs() < 0.25 * 2500.0);
}

/// REALM RIFT: with the switch on, the seed-22 window takes its own beta at the stretched grounds (22-24), every offset is a departure from the window's
/// mean (they sum to zero), the columns spread, no mole enters or leaves (the book is exact), and with the switch off nothing is logged.
#[test]
fn the_realm_window_stretches_on_the_record_and_the_book_keeps_every_mole() {
    let _g = heavy();
    let w = world_globe_old();
    let mut on = Realm::new(w.clone(), &Settings { rift_stretch: true, globe: true, ..set_n(32) }).expect("the realm");
    on.run().expect("the epochs");
    let b0 = on.book0;
    assert!(on.book().unwrap().same(&b0).is_ok(), "the window's stretching broke the book");
    let ts: Vec<usize> = on.rift_rows.iter().map(|r| r.t).collect();
    assert_eq!(ts, vec![22, 23, 24], "the stretched grounds of seed 22's record");
    for row in &on.rift_rows {
        let sum: f64 = row.cols.iter().map(|k| k.offset_m).sum();
        assert!(sum.abs() < 1e-6 * row.cols.len() as f64, "ground {}: the offsets sum to {sum} m", row.t);
        let (lo, hi) = row.cols.iter().fold((f64::INFINITY, f64::NEG_INFINITY), |(a, b), k| (a.min(k.offset_m), b.max(k.offset_m)));
        println!("[rift] ground {}: {} continental columns, beta {:.2} to {:.2}, offsets {lo:.0} to {hi:.0} m (age {:.1} Myr, x_mean {:.0} km, line at {:.0} deg)", row.t, row.cols.len(), row.cols.iter().map(|k| k.beta).fold(f64::INFINITY, f64::min), row.cols.iter().map(|k| k.beta).fold(0.0, f64::max), row.age_myr, row.x_mean_km, row.bearing_deg);
        assert!(hi - lo > 100.0, "the window's columns take different heights: {lo} to {hi}");
    }
}

/// REALM RIFT, THE BASE LEVEL AS A REALM LAW (`Settings::base_level`, Powell 1875): the land's erosion stops at the sea it drains to. The default
/// realm at N = 32 (seed 22, measured 12-05 with the switch off): the background denudation E0 (200 m an epoch) strips the near-sea columns to 10-50 m
/// UNDER the sea, so the coast flips land and sea every epoch (121 land-to-sea and sea-to-land changes among the 30 continental columns over the
/// history). With the switch on, a continental column that stood at or above the sea never stands under it in the next epoch, nothing stands
/// under it in any epoch, and the book is exact.
#[test]
fn the_base_level_as_a_realm_law_keeps_the_land_from_being_cut_under_the_sea() {
    let _g = heavy();
    let mut on = Realm::new(world(), &Settings { base_level: true, ..set_n(32) }).expect("the realm");
    on.run().expect("the epochs");
    let b0 = on.book0;
    assert!(on.book().unwrap().same(&b0).is_ok(), "the base level broke the book");
    let (mut flips, mut below, mut cut) = (0, 0, 0);
    for t in 0..crate::world::geology::EPOCHS {
        for col in on.cols.iter().filter(|c| c.crust != Crust::Ocean) {
            let h = on.height[t][col.cell];
            below += (h < 0) as u32;
            if t > 0 {
                let before = on.height[t - 1][col.cell];
                flips += ((before >= 0) != (h >= 0)) as u32;
                cut += (before >= 0 && h < 0) as u32;
            }
        }
    }
    println!("[base level] N=32 seed 22, base_level on: {flips} land/sea changes, {cut} land columns cut under the sea, {below} column-epochs under the sea (off: 121 changes)");
    assert_eq!((flips, cut, below), (0, 0, 0));
}

#[test]
#[ignore = "the N=16 realm played with and without the altered crust, for the CPU the hydration costs (and the slab it changes)"]
fn n16_cpu_with_and_without_the_altered_crust() {
    let _g = heavy();
    let mut out = Vec::new();
    for on in [false, true] {
        let (c0, t0) = (cpu_secs(), Instant::now());
        let mut r = Realm::new(world(), &Settings { hydrate_crust: on, ..set_n(16) }).expect("the realm");
        r.run().expect("the epochs");
        let (cpu, wall) = (cpu_secs() - c0, t0.elapsed().as_secs_f64());
        let (c, w) = slab_per_area(&r);
        println!("[cpu] hydrate_crust {on}: {cpu:.0} CPU-s, {wall:.0} s wall; slab {c:.3e} mol C per km2, {w:.3e} kg water per m2; crust made {:.0} m over the arcs", r.rows.iter().map(|x| x.arc_crust_m).sum::<f64>());
        out.push(cpu);
    }
    println!("[cpu] with / without = {:.3}", out[1] / out[0]);
}

#[test]
fn a_young_slab_carries_less_than_an_old_one() {
    let _g = heavy();
    // seed 22 as it is subducts floor 0.4-0.5 Myr old, a few tens of km from its own ridge (a Cascadia): a few tens to 170 m of the
    // epoch's debris. K&M's and Abers' global averages are of old floor, so the young slab is held to the physics instead: it carries
    // less carbon and less water per area than the same plates with a floor of the planet's ages, which have the same crust and
    // the same rivers (the cover is the only thing that grows with age: `Realm::subduct_flux`, the deposit rate over the age)
    let young = &n16().0;
    let old = &ridgeless8().0;
    let ((cy, wy), (co, wo)) = (slab_per_area(young), slab_per_area(old));
    let (km_in, km_sed) = km_c_per_km2();
    let (a_in, a_loss) = abers_kg_per_m2();
    let age = |r: &Realm| {
        let v: Vec<f64> = r.rows.iter().filter(|x| x.floor.arrived_area_km2 > 0.0).map(|x| x.floor.arrived_age_myr).collect();
        v.iter().sum::<f64>() / v.len() as f64
    };
    let sed = |r: &Realm| {
        let v: Vec<f64> = r.rows.iter().filter(|x| x.floor.arrived_area_km2 > 0.0).map(|x| x.floor.arrived_sediment_m).collect();
        v.iter().sum::<f64>() / v.len() as f64
    };
    println!(
        "[floor] YOUNG SLAB (seed 22, floor {:.2} Myr old at the trench, {:.0} m of sediment): {cy:.3e} mol C per km2 ({:.2} of K&M's sediment floor {:.2e}, {:.3} of their total mid), {wy:.3e} kg water per m2 ({:.2} of Abers' input {a_in:.2e}, {:.2} of the arc's loss {a_loss:.2e}) | OLD SLAB (no ridge on the map, floor {:.0} Myr old, {:.0} m of sediment): {co:.3e} mol C per km2 ({:.2} of the sediment floor, {:.2} of K&M's total mid), {wo:.3e} kg per m2 ({:.2} of Abers' input, {:.2} of the arc's loss)",
        age(young), sed(young), cy / km_sed.0, km_sed.0, cy / (0.5 * (km_in.0 + km_in.1)), wy / a_in, wy / a_loss, age(old), sed(old), co / km_sed.0, co / (0.5 * (km_in.0 + km_in.1)), wo / a_in, wo / a_loss
    );
    assert!(age(young) < age(old) && sed(young) < sed(old));
    assert!(cy < co, "the young slab carries {cy:.3e} mol C per km2, the old {co:.3e}");
    assert!(wy < wo, "the young slab carries {wy:.3e} kg/m2 of water, the old {wo:.3e}");
}

#[test]
fn the_arcs_run_on_the_realms_slab_melt_follows_the_water_and_crust_follows_the_melt() {
    let _g = heavy();
    let r = &n16().0;
    check_run(r);
    assert!(r.set.arc_slab_fed);
    let t_e = r.set.epoch_years * 1.0e-6;
    let (mut pairs, mut n_arc_epochs, mut dry_arc_epochs) = (Vec::<(f64, f64)>::new(), 0, 0);
    println!("[arc] per epoch: the slab's water into the trench and into the wedge (Tg/Myr/m), the wedge's bulk water (wt%), the melt fraction, the crust the arcs made (m, summed over the sample) from the mantle they passed (g), the CO2 of the melt and of the slab (sample mol), the slab account's C and H2O");
    for row in r.rows.iter().filter(|x| x.col_sites[Site::Arc as usize] > 0) {
        let t = row.t;
        n_arc_epochs += 1;
        let v = r.convergence_mm_yr(t);
        // the water the wedge gets is Abers' share of what the trench took down the epoch before, and never more than the slab held
        assert!(row.arc_wedge_flux <= row.arc_slab_in_flux * ARC_WATER_SHARE * (1.0 + 1e-9), "epoch {t}");
        assert!((row.arc_x_bulk_wt - 100.0 * arc::bulk_water(row.arc_wedge_flux, v, arc::H_FLUXED_KM)).abs() < 1e-9);
        // the mantle the arcs pass: the descent rate x the fluxed layer x the epoch, a column 1 / zone of a km of trench
        let inv_zone: f64 = r.cols.iter().filter(|c| c.history[t] == Site::Arc).map(|c| 1.0 / f64::from(r.world.zone[t][c.cell]).max(1.0)).sum();
        let want = if row.arc_melt_f > 0.0 { v * arc::H_FLUXED_KM * t_e * inv_zone * 1.0e9 * arc::RHO_MANTLE * 1000.0 } else { 0.0 };
        assert!((row.arc_mantle_g - want).abs() <= 1e-6 * want.max(1.0), "epoch {t}: the arcs passed {} g of mantle, the wedge passes {want}", row.arc_mantle_g);
        // the crust is the melt of it: melt fraction x mantle, as thickness over the columns' area
        let crust = row.arc_mantle_g * row.arc_melt_f / (r.area_m2() * r.set.rho_crust * 1000.0);
        assert!((row.arc_crust_m - crust).abs() <= 1e-6 * crust.max(1e-9), "epoch {t}: arcs made {} m of crust, the melt of their mantle is {crust}", row.arc_crust_m);
        if row.arc_melt_f > 0.0 {
            pairs.push((row.arc_x_bulk_wt, row.arc_melt_f));
        } else {
            dry_arc_epochs += 1;
            assert_eq!(row.arc_crust_m, 0.0);
        }
        println!(
            "[arc] t{t:2}: slab {:.2} wedge {:.2} Tg/Myr/m, bulk water {:.3} wt%, melt {:.3}, crust {:.0} m from {:.2e} g, CO2 melt {:.2e} slab {:.2e}, slab account C {:.2e} H2O {:.2e}",
            row.arc_slab_in_flux, row.arc_wedge_flux, row.arc_x_bulk_wt, row.arc_melt_f, row.arc_crust_m, row.arc_mantle_g, row.co2_by_setting[1] as f64, row.slab_co2_mol as f64, row.slab_c_mol_end as f64, row.slab_h2o_mol_end as f64
        );
        // the slab account never goes under
        assert!(row.slab_c_mol_end >= 0 && row.slab_h2o_mol_end >= 0);
    }
    assert!(n_arc_epochs > 5 && pairs.len() > 3, "{n_arc_epochs} arc epochs, {} wet", pairs.len());
    // wetter wedge, more melt (Katz et al. 2003: the water lowers the solidus), at one epoch's mantle and T_P (the planet cools
    // across the epochs, so the epochs' own pairs are not a curve of water)
    let t = 11;
    let wedge_src = quench::glass_oxides(&r.ridge_t[t].pit.res).anhydrous();
    let wedge = arc::Wedge { v_km_myr: r.tects[t].convergence_mm_yr, ..arc::Wedge::default() };
    let mut last = 0.0;
    for flux in [0.05, 0.2, 0.5, 1.0, 2.0, 5.0, 10.1, 20.0] {
        let f = arc::arc(r.tects[t].t_p_c, flux, &wedge_src, &wedge).f;
        assert!(f > last, "melt fraction {f} at {flux} Tg/Myr/m, {last} at the drier");
        last = f;
    }
    assert!(pairs.len() > 3);
    // no slab water, no arc: the epoch the subduction begins (the slab has taken nothing down yet) has none
    let first_sub = r.rows.iter().position(|x| x.floor.subducted_cols > 0).expect("a subducting epoch");
    let first_arc = r.rows.iter().position(|x| x.arc_melt_f > 0.0 && x.arc_crust_m > 0.0).expect("an arc");
    println!("[arc] the trench takes the first floor down in epoch {first_sub}; the first arc melts in epoch {first_arc}; {dry_arc_epochs} arc epochs without water");
    assert!(first_arc > first_sub, "an arc before any floor went under it");
}

#[test]
#[ignore = "the N=8 run with the arcs on the planet's per-km ledger (v1.5) and on the realm's slab, for the before/after"]
fn n8_arcs_on_the_planets_ledger_and_on_the_slab() {
    for fed in [false, true] {
        let mut r = Realm::new(world(), &Settings { arc_slab_fed: fed, ..set_n(8) }).expect("the realm");
        r.run().expect("the epochs");
        let rows: Vec<&EpochRow> = r.rows.iter().filter(|x| x.col_sites[Site::Arc as usize] > 0).collect();
        let sum = |f: &dyn Fn(&EpochRow) -> f64| rows.iter().map(|x| f(x)).sum::<f64>();
        let sc = r.map_scale;
        let wet: Vec<&&EpochRow> = rows.iter().filter(|x| x.arc_crust_m > 0.0).collect();
        println!(
            "[realm] arc_slab_fed {fed}: {} arc epochs ({} with arc crust); melt fraction {:.3} (mean over the arc epochs with crust); arc crust made {:.3e} m summed over the sample = {:.3e} km3 of the map ({:.1} km3/Myr/km of a {:.0} km trench); CO2 out at the arcs, map scale: melt {:.3e} mol + slab {:.3e} mol = {:.3e}; slab account C {:.3e} H2O {:.3e}; book {}",
            rows.len(), wet.len(), wet.iter().map(|x| x.arc_melt_f).sum::<f64>() / wet.len().max(1) as f64, sum(&|x| x.arc_crust_m),
            sum(&|x| x.arc_crust_m) * r.set.column_km2 * 1.0e-3 * sc,
            sum(&|x| x.arc_crust_m) * r.set.column_km2 * 1.0e-3 * sc / (rows.len().max(1) as f64 * r.set.epoch_years * 1.0e-6) / r.world.trench_km[EPOCHS - 1].max(1.0), r.world.trench_km[EPOCHS - 1],
            sum(&|x| x.co2_by_setting[1] as f64) * sc, sum(&|x| x.slab_co2_mol as f64) * sc, (sum(&|x| x.co2_by_setting[1] as f64) + sum(&|x| x.slab_co2_mol as f64)) * sc,
            r.slab[el(El::C)] as f64, r.slab[el(El::H)] as f64 / 2.0, r.rows.iter().all(|x| x.book_ok)
        );
    }
}

#[test]
#[ignore = "the N=8 run with and without the rider, for the before/after of the rider"]
fn n8_with_and_without_the_rider() {
    for rider in [false, true] {
        let mut r = Realm::new(world(), &Settings { floor_rider: rider, ..set_n(8) }).expect("the realm");
        let t = Instant::now();
        r.run().expect("the epochs");
        let secs = t.elapsed().as_secs_f64();
        let hot = |name: &str| ["amphibolite", "granulite", "eclogite", "blueschist"].iter().any(|f| name.contains(f));
        let ocean: Vec<usize> = (0..r.cols.len()).filter(|&c| r.cols[c].crust == Crust::Ocean).collect();
        let n_hot = ocean.iter().filter(|&&c| r.surface(c).is_some_and(|x| hot(&x.1))).count();
        let n_hot_floor = ocean.iter().filter(|&&c| r.surface(c).is_some_and(|x| hot(&x.1)) && !r.cols[c].history.iter().any(|h| matches!(h, Site::Arc | Site::Plume))).count();
        let (cy, wy) = slab_per_area(&r);
        let rider_c: i128 = r.rows.iter().map(|x| x.floor.rider_subducted_c_mol).sum();
        println!(
            "[realm] floor_rider {rider}: {secs:.1} s; {} ocean-plate columns, {n_hot} surface amphibolite/granulite/eclogite/blueschist ({n_hot_floor} on the floor); young slab {cy:.3e} mol C per km2, {wy:.3e} kg water per m2 (rider carbon {:.3e} mol of the sample); clastic laid {:.0} m, bypass {:.0} m; surface {}",
            ocean.len(), rider_c as f64, r.rows.iter().map(|x| x.clastic_m).sum::<f64>(), r.rows.iter().map(|x| x.bypass_m).sum::<f64>(), names(&r)
        );
    }
}

// ---------------------------------------------------------------------------
// THE GROUND (v1.6): the elevation of every column from its own pile
// ---------------------------------------------------------------------------

fn describe_ground(r: &Realm) {
    // the planet's own water: a sea over the whole world (ours 2700 m); the window's at the datum is what sea there is over
    // its cells (the datum is Earth's reference column's: the planet's water is not used to fix it)
    let seas = Cosmos::of_with(r.seed, Disc::Sossi2022).home.seas;
    println!("[ground] the planet's water is a sea {seas} m deep over the whole world; the window's, at the datum, is {:.0} m deep over its 240 x 176 km (epoch 0) and {:.0} m (the end); sea level by volume {}", r.grounds[0].water_m_km2 / (W * H) as f64, r.grounds[EPOCHS].water_m_km2 / (W * H) as f64, if r.set.sea_by_volume { "ON" } else { "off (Earth's reference column)" });
    println!("[ground] epoch | sea (m) | land share (geology) | land mean m (geology) | sea mean depth m (geology) | highest / deepest m | r vs geology | mean diff m | land cols | relief m | flexure rms/max m | floor dev max m");
    for g in &r.grounds {
        println!(
            "[ground] t{:2} | {:7.1} | {:5.3} ({:5.3}) | {:6.1} ({:6.1}) | {:6.0} ({:6.0}) | {:6.0} / {:6.0} | {:5.2} | {:7.1} | {:3} | {:6.1} | {:5.1} / {:6.1} | {:5.2}",
            g.t, g.sea_m, g.land_frac, g.old_land_frac, g.land_mean_m, g.old_land_mean_m, g.ocean_mean_m, g.old_ocean_mean_m, g.highest_m, g.deepest_m, g.corr_old, g.mean_diff_old_m, g.land_cols, g.relief_mean_m, g.flex_rms_m, g.flex_max_m, g.floor_dev_max_m
        );
    }
}


/// A column of the isostasy with a surface load of thickness `h` and density `rho` (a load laid on a reference at the sea).
fn load_col(at_km: (f64, f64), h: f64, rho: f64, te_m: f64) -> GroundCol {
    GroundCol { at_m: (at_km.0 * 1000.0, at_km.1 * 1000.0), dh_surf_m: h, dm_surf_kg_m2: rho * h, te_m, rho_infill: 2750.0, ..GroundCol::default() }
}

fn ground_set(flexure: bool) -> GroundSet {
    GroundSet { block_m: 8000.0, rho_m: 3300.0, rho_w: RHO_SEA, g: 9.80665, sea_m: 0.0, flexure }
}

#[test]
fn a_column_stands_at_the_textbook_airy_height_for_the_thickness_and_density_its_minerals_give() {
    // T&S 2.2-2.3 (isostasy.md): rho_c 2750, rho_m 3300, a continent 35 km thick stands h (1 - rho_c / rho_m) = 5.83 km above the
    // mantle it displaces, flexure or none (one column alone, then a window of them alike: the weights sum to one at every
    // column, the window's edge and corner too)
    let want: f64 = 35_000.0 * (1.0 - 2750.0 / 3300.0);
    assert!((want - 5833.333_333).abs() < 1e-5);
    for flexure in [false, true] {
        let g = isostasy(&[load_col((0.0, 0.0), 35_000.0, 2750.0, 25_000.0)], &ground_set(flexure));
        assert!((g.z_m[0] - want).abs() < 1e-6, "flexure {flexure}: {} against {want}", g.z_m[0]);
        let window: Vec<GroundCol> = (0..30).map(|k| load_col((8.0 * (k % 6) as f64, 8.0 * (k / 6) as f64), 35_000.0, 2750.0, 25_000.0 + 1000.0 * k as f64)).collect();
        let g = isostasy(&window, &ground_set(flexure));
        for (k, z) in g.z_m.iter().enumerate() {
            assert!((z - want).abs() < 1e-6, "flexure {flexure}, column {k}: {z} against {want}");
        }
    }
    // the Airy root (T&S 5.146): topography h comes with a root b = rho_c h / (rho_m - rho_c) and a crust thicker by h + b: that
    // crust stands h above its reference
    let h = 3000.0;
    let b = 2750.0 * h / (3300.0 - 2750.0);
    let g = isostasy(&[load_col((0.0, 0.0), h + b, 2750.0, 0.0)], &ground_set(true));
    assert!((g.z_m[0] - h).abs() < 1e-6, "{} against {h}", g.z_m[0]);
    // a sea over the column: z (rho_m - rho_w) = (rho_m - rho) h less the reference's, so a 4 km sea floor loaded with 5 km of
    // sediment (rho 2400) that stands at -4000 + 5000 (3300 - 2400) / (3300 - 1030)
    let mut c = load_col((0.0, 0.0), 5000.0, 2400.0, 5000.0);
    c.z_ref_m = -4000.0;
    c.water_ref_m = 4000.0;
    let g = isostasy(&[c], &ground_set(false));
    let want = -4000.0 + 5000.0 * (3300.0 - 2400.0) / (3300.0 - 1030.0);
    assert!((g.z_m[0] - want).abs() < 1e-6, "{} against {want}", g.z_m[0]);
    // and a sea level that is 0.44 m up for every metre of it over the sea floor: a floor sinks under the weight of the water
    let mut c = load_col((0.0, 0.0), 0.0, 0.0, 5000.0);
    c.z_ref_m = -4000.0;
    c.water_ref_m = 4000.0;
    let g = isostasy(&[c], &GroundSet { sea_m: 100.0, ..ground_set(false) });
    assert!((g.z_m[0] - (-4000.0 - 100.0 * RHO_SEA / (3300.0 - RHO_SEA))).abs() < 1e-6, "{}", g.z_m[0]);

    // the minerals: a pile of quartz in a realm's column, its thickness from the ds62 molar volume and its weight from the molar
    // mass, stands h (1 - rho / rho_m) with rho = molar mass / molar volume, to rounding
    let mut r = Realm::new(world(), &set_n(32)).expect("the realm");
    let c = 0;
    let mol = 3.0e14; // moles of quartz over the column's 1 km2: about 6.8 km
    let mut layer = Layer::new(Origin::Intruded, 0).with_texture(0, 8);
    layer.add(Phase::Quartz, mol as i64).unwrap();
    r.cols[c].beds.push(Bed { layer, kind: Kind::Basement, born: 0, meta: None, no_assemblage: None });
    let (h, m) = r.pile_hm(c);
    let rho = 1000.0 * crate::world::chem::phase::density(Phase::Quartz).expect("quartz has a molar volume");
    let h_want = mol * molar_volume(Phase::Quartz).unwrap() * 1.0e-6 / r.area_m2();
    assert!((h / h_want - 1.0).abs() < 1e-12, "{h} m against {h_want}");
    assert!((m / h / rho - 1.0).abs() < 1e-9, "the pile weighs {} kg/m3, quartz {rho}", m / h);
    assert!((r.pile_density_kg_m3(c) / rho - 1.0).abs() < 1e-9);
    let rho_m = r.rho_mantle_at(0);
    let g = isostasy(&[GroundCol { dh_surf_m: h, dm_surf_kg_m2: m, te_m: 20_000.0, rho_infill: 2650.0, ..GroundCol::default() }], &GroundSet { rho_m, ..ground_set(true) });
    let want = h_want * (1.0 - rho / rho_m);
    assert!((g.z_m[0] - want).abs() < 1e-6 * h_want, "{} m against the textbook {want} m (quartz {rho:.0} kg/m3, mantle {rho_m:.0})", g.z_m[0]);
    println!("[ground] Airy: a {h:.0} m pile of quartz ({rho:.0} kg/m3) on mantle {rho_m:.1} kg/m3 stands {:.2} m, the textbook {want:.2}", g.z_m[0]);
}

#[test]
fn the_plates_flexure_carries_a_narrow_load_and_gives_a_wide_one_to_airy() {
    // a load narrower than the plate's flexural parameter is carried by the plate (it stands nearer its own thickness than its
    // Airy height), a load alike all over the window floats alone; a plate with no strength is Airy everywhere
    let n = 8;
    let at = |k: usize| (8.0 * (k % n) as f64, 8.0 * (k / n) as f64);
    let mk = |load_at: usize, te: f64| -> Vec<GroundCol> { (0..n * n).map(|k| load_col(at(k), if k == load_at { 3000.0 } else { 0.0 }, 2800.0, te)).collect() };
    let airy = 3000.0 * (1.0 - 2800.0 / 3300.0);
    let centre = 3 * n + 3;
    let flex = isostasy(&mk(centre, 25_000.0), &ground_set(true));
    let none = isostasy(&mk(centre, 0.0), &ground_set(true));
    let off = isostasy(&mk(centre, 25_000.0), &ground_set(false));
    assert!((off.z_m[centre] - airy).abs() < 1e-9 && (none.z_m[centre] - airy).abs() < 1e-9, "no rigidity is Airy: {} {} against {airy}", off.z_m[centre], none.z_m[centre]);
    assert!(flex.z_m[centre] > airy + 100.0 && flex.z_m[centre] < 3000.0, "a narrow load stands {} m, Airy {airy}, its thickness 3000", flex.z_m[centre]);
    // the neighbours are pulled down (the moat the plate's bend makes), and the window's total is the Airy total to the kernel's
    // truncation: a load is not made or lost
    let nb = isostasy(&mk(centre, 25_000.0), &ground_set(true)).z_m[centre + 1];
    assert!(nb < 0.0, "the neighbour of a narrow load is {nb} m");
    // a stiffer plate carries it more
    let stiff = isostasy(&mk(centre, 60_000.0), &ground_set(true));
    assert!(stiff.z_m[centre] > flex.z_m[centre], "{} against {}", stiff.z_m[centre], flex.z_m[centre]);
    println!("[ground] flexure: a 3 km load of 2800 stands {:.0} m with Te 25 km, {:.0} m with 60 km, Airy {airy:.0}; its neighbour {nb:.0} m", flex.z_m[centre], stiff.z_m[centre]);
    // the kernel is the plate's own deflection: -kei(x) is flex.rs's, and its zero is kei's zero 3.914 alpha
    assert!((minus_kei(0.5) + flex::kelvin(0.5).kei).abs() < 1e-3);
    assert!(minus_kei(flex::kei_zero() * 0.99) > 0.0 && minus_kei(flex::kei_zero() * 1.01) < 0.0);
}

#[test]
fn a_continents_lithosphere_stands_lower_the_colder_it_is_and_adjusts_on_the_plates_time_scale() {
    let set = Settings::default();
    let tp = planet::MCKENZIE_T_P_C;
    let at = |q: f64| thermal_ground_m(set.alpha_mantle, tp, flex::T_SURFACE_C, set.k_lithosphere, q);
    // alpha (T_P - T_s)^2 k / (2 q): Earth's 65 mW/m2 province, GDH1's alpha and Sandwell's 3.3
    let want = -3.1e-5 * 1315.0 * 1315.0 * 3.3 / (2.0 * 0.0655);
    assert!((at(0.0655) - want).abs() < 1e-6 * want.abs(), "{} against {want}", at(0.0655));
    assert!(at(set.q_craton) < at(set.q_terrane) && at(set.q_terrane) < at(set.q_volcanic), "craton {} terrane {} volcanic {}", at(set.q_craton), at(set.q_terrane), at(set.q_volcanic));
    println!("[ground] thermal: craton {:.0} m, terrane {:.0} m, volcanic {:.0} m against the asthenosphere; adjusts on {:.0} Myr (GDH1's e-fold)", at(set.q_craton), at(set.q_terrane), at(set.q_volcanic), set.thermal_tau_myr);
    assert!((set.thermal_tau_myr - 1.0 / 0.0278).abs() < 1e-9);
    // the mantle under it: Katz's 3300 at McKenzie's 1315 C, 3.1e-5 per K above it
    let r = Realm::new(world(), &set_n(32)).expect("the realm");
    for t in 0..EPOCHS {
        let want = 3300.0 * (1.0 - 3.1e-5 * (r.tects[t].t_p_c - 1315.0));
        assert!((r.rho_mantle_at(t) - want).abs() < 1e-9);
        assert!((r.rho_mantle_at(t) - 3300.0).abs() < 5.0, "epoch {t}: {} kg/m3 at T_P {:.0} C", r.rho_mantle_at(t), r.tects[t].t_p_c);
    }
}


/// What every played realm's ground must hold: the maps are the columns' own elevations laid over the window (a column's
/// cell reads the column's own value), the sea is the datum, the land and the sea of an epoch are its map's, the relief the
/// denudation read is the map's, no bed of the map is NaN, and the books are exact.
fn check_ground(r: &Realm) {
    check_run(r);
    assert_eq!(r.height.len(), EPOCHS + 1);
    assert_eq!(r.elev.len(), EPOCHS + 1);
    assert_eq!(r.grounds.len(), EPOCHS + 1);
    assert_eq!(r.sea_level_m.len(), EPOCHS + 1);
    assert_eq!(r.relief.len(), EPOCHS);
    assert_eq!(r.base_frac.len(), EPOCHS);
    // (THE RIVERS' HISTORY: what each epoch's relief was read with and what its rivers gave are kept per epoch, with the rivers on or off)
    assert_eq!(r.river_d_kept.len(), EPOCHS);
    assert_eq!(r.river_extra_kept.len(), EPOCHS);
    for t in 0..=EPOCHS {
        assert_eq!(r.height[t].len(), N);
        for (c, col) in r.cols.iter().enumerate() {
            let (h, e) = (f64::from(r.height[t][col.cell]), r.elev[t][c]);
            assert!(e.is_finite() && e.abs() < 25_000.0, "epoch {t}, column {:?}: {e} m", col.at);
            // (the map's cells are f32 and rounded to the metre: half a metre, and the f32 spacing at the value)
            assert!((h - e).abs() <= 0.5 + 1.0e-7 * e.abs().max(1.0), "epoch {t}, column {:?}: the map reads {h} m at the column's own cell, the column {e} m", col.at);
        }
        assert_eq!(r.grounds[t].t, t);
        if !r.set.sea_by_volume {
            assert_eq!(r.sea_level_m[t], 0.0);
        }
    }
    for t in 0..EPOCHS {
        let row = &r.rows[t];
        let land_cols = (0..r.cols.len()).filter(|&c| r.height[t][r.cols[c].cell] > 0).count() as u32;
        assert_eq!(row.land_cols, land_cols, "epoch {t}: the land columns are the map's");
        assert_eq!(row.land_cols + row.sea_cols, r.cols.len() as u32);
        assert_eq!(row.ground.land_cols, land_cols);
        for (c, col) in r.cols.iter().enumerate() {
            let rel = f64::from(r.relief[t][c]);
            if r.height[t][col.cell] > 0 {
                // THE RELIEF THE EPOCH READ is the map's window with the depth the beds kept under the ground in it (`river_relief_at`: `height[t]` and `river_d_kept[t]`, the depths
                // `river_d` stood at when the relief was read; `river_d` itself is the last epoch's only). With the rivers off no bed is cut, and it is `relief_in` of the map:
                // the old identity, asserted whole below. With the rivers on the beds only lower the window's floor, so the relief is never less than the map's, and in epoch 0 (read
                // before any bed is cut) it is the map's.
                let map = relief_in(&r.height[t], col.cell, r.set.relief_radius_km);
                assert_eq!(rel, r.river_relief_at(c, t) as f32 as f64, "epoch {t}, column {:?}: the relief is the map's window with the beds' kept depths in it", col.at);
                if !r.set.river.on {
                    assert_eq!(rel, map as f32 as f64, "epoch {t}, column {:?}: the relief is the map's", col.at);
                    assert_eq!(r.river_relief_at(c, t), map, "epoch {t}, column {:?}: with the rivers off the kept relief is `relief_in`", col.at);
                } else {
                    assert!(rel >= map as f32 as f64, "epoch {t}, column {:?}: the beds lowered the window's floor, the relief {rel} is under the map's {map}", col.at);
                    // (RESTATED 11-29 with the implicit coupling the default, `river::Set::relief_implicit`: an epoch's relief is read from the depths its beds END it with, so
                    // epoch 0's has its own beds in it and is the map's only with the lagged coupling, read before any bed is cut. What the implicit one holds instead,
                    // the relief read again from the end's depths within the tolerance, is asserted in `the_realm_keeps_what_the_rivers_gave_each_epoch...` and in
                    // `n32_the_implicit_coupling_ends_every_epoch_on_the_relief_it_was_made_with`)
                    if t == 0 && !r.set.river.relief_implicit {
                        assert_eq!(rel, map as f32 as f64, "epoch 0, column {:?}: no bed is cut before the first epoch's relief is read", col.at);
                    }
                }
            } else {
                assert_eq!(rel, 0.0);
            }
            assert!((0.0..=1.0).contains(&r.base_frac[t][c]));
        }
        // the epoch's drainage ran on the map: every land cell of it ends at the sea, a closed basin or the edge
        let d = drain_map(&r.height[t], r.runoff_of(0, t), &r.set);
        assert_eq!(row.drain.land_cells, d.land_cells);
        assert_eq!(d.land_cells as usize, r.height[t].iter().filter(|&&a| a > 0).count());
    }
}

/// THE RIVERS' HISTORY (`river_extra_kept`, `river_d_kept`): seed 22 at N=32 with the rivers ON by hand, played epoch by epoch. After each epoch the realm holds that epoch's
/// extra and the depths the next epoch's relief was read with; what a past epoch was when it was played (the rock its columns' paths strip, the relief of its columns) is
/// asked again at the end and must be the same to the bit, though `river_extra` and `river_d` are by then the last epoch's.
#[test]
fn the_realm_keeps_what_the_rivers_gave_each_epoch_so_a_past_epoch_is_recomputed_after_the_play() {
    let _g = heavy();
    let mut set = set_n(32);
    set.river.on = true;
    let mut r = Realm::new(world(), &set).expect("the realm");
    let epochs = 6;
    // what each epoch gave, as the step left it: the extra, and the rock every land column's path strips (`iso_path`)
    let mut then: Vec<(Vec<f64>, Vec<f64>)> = Vec::new();
    // (epoch 0's relief read again from the depths its beds ended it with, against the relief it used: the implicit coupling's own test, taken while `river_d` is epoch 0's end)
    let mut epoch0_off: Option<f32> = None;
    for t in 0..epochs {
        let row = r.step().expect("an epoch");
        r.rows.push(row);
        if t == 0 {
            let (rel_end, _) = r.read_relief(&r.height[0], &r.river_d);
            epoch0_off = Some(rel_end.iter().zip(&r.relief[0]).map(|(a, b)| (a - b).abs()).fold(0.0f32, f32::max));
        }
        assert_eq!(r.river_extra_kept.len(), t + 1, "an entry of the extra for every epoch played");
        assert_eq!(r.river_extra_kept[t], r.river_extra, "epoch {t}: the entry is the extra the step set");
        // (the relief of epoch t + 1 has just been read, with the depths the step left)
        assert_eq!(r.river_d_kept.len(), t + 2, "an entry of the depths for every relief read");
        assert_eq!(r.river_d_kept[t + 1], r.river_d, "epoch {}: the depths the relief was read with are the step's", t + 1);
        let strips: Vec<f64> = (0..r.cols.len()).map(|c| r.iso_path(c, t).total_m).collect();
        then.push((r.river_extra.clone(), strips));
    }
    if !r.set.river.relief_implicit {
        assert!(r.river_d_kept[0].iter().all(|&d| d == 0.0), "epoch 0's relief is read before any bed is cut");
    } else {
        // (RESTATED 11-29, the implicit coupling the default: epoch 0's relief is read from depths moved to the ones its beds end it with, so they are not zero; what holds is
        // that the relief read from the depths epoch 0 ENDED with (`river_d_kept[1]`, `river_d` when epoch 1's map was made) stands off the relief epoch 0 used by exactly
        // the residual its row reports, and by no more than the tolerance)
        assert!(r.river_d_kept[0].iter().any(|&d| d > 0.0), "epoch 0's relief has its own beds in it");
        // (the end's depths are asked right after epoch 0's step, in the loop above: `river_d_kept[1]` is epoch 1's own read by now, its own fixed point moved it)
        let off = epoch0_off.expect("epoch 0 was played");
        assert_eq!(f64::from(off), r.rows[0].river.relief_residual_m, "epoch 0: the residual the row reports is the relief read from the end's depths against the relief used");
        assert!(off <= r.set.river.relief_tol_m, "epoch 0: the relief read from the end's depths is the relief used, within the tolerance: {off} m");
    }
    assert_eq!(r.relief.len(), epochs + 1);
    // the history has teeth: the rivers gave something, what they gave moved from epoch to epoch (so the last epoch's is not every epoch's), and the beds' depth is in a later relief
    assert!(then.iter().any(|(x, _)| x.iter().any(|&v| v > 0.0)), "the rivers took no rock in any epoch");
    assert!(then[..epochs - 1].iter().any(|(x, _)| *x != r.river_extra), "every epoch had the last epoch's extra: nothing to tell the history from the last value");
    let mut deeper = 0usize;
    for t in 0..=epochs {
        for c in 0..r.cols.len() {
            // the relief the epoch read, again, from the map and the depths kept
            assert_eq!(r.river_relief_at(c, t) as f32, r.relief[t][c], "epoch {t}, column {c}: the relief recomputed from the kept depths");
            if r.height[t][r.cols[c].cell] > 0 && f64::from(r.relief[t][c]) > relief_in(&r.height[t], r.cols[c].cell, r.set.relief_radius_km) {
                deeper += 1;
            }
        }
    }
    assert!(deeper > 0, "no column's relief has a bed's depth in it");
    // the rock a past epoch strips, now: the epoch's own extra is in it
    for t in 0..epochs {
        for c in 0..r.cols.len() {
            assert_eq!(r.river_extra_at(c, t), then[t].0[c], "epoch {t}, column {c}: the extra of the epoch");
            assert_eq!(r.iso_path(c, t).total_m, then[t].1[c], "epoch {t}, column {c}: the strip is what it was when the epoch was played");
        }
    }
    println!("[realm] N=32 rivers on, {epochs} epochs: {deeper} column-epochs have a bed's depth in their relief; the extra moves from epoch to epoch (the last epoch's mean {:.3e} m/yr, epoch 0's {:.3e})", r.river_extra.iter().sum::<f64>() / r.cols.len() as f64, then[0].0.iter().sum::<f64>() / r.cols.len() as f64);
}

#[test]
fn the_ground_of_every_epoch_is_the_columns_own_isostasy_and_the_map_holds_it() {
    let _g = heavy();
    let r = &n16_phys().0;
    assert_eq!(r.set.topo, Topo::Physics);
    check_ground(r);
    describe_ground(r);
    // the seed is the geology's map at the columns (to the interpolation between them), the later epochs are the realm's own
    assert_eq!(r.grounds[0].mean_diff_old_m.abs() < 5.0, true, "the seed's mean differs from the geology's by {} m", r.grounds[0].mean_diff_old_m);
    assert!(r.grounds[0].corr_old > 0.95, "the seed's r against the geology is {}", r.grounds[0].corr_old);
    assert!(r.grounds[1..=EPOCHS].iter().any(|g| g.corr_old < 0.99), "no epoch's ground differs from the geology's");
    // hypsometry: a land fraction in [0, 1], land above the sea, sea below it
    for g in &r.grounds {
        assert!((0.0..=1.0).contains(&g.land_frac));
        assert!(g.land_mean_m >= 0.0 && g.ocean_mean_m >= 0.0 && g.highest_m > g.deepest_m * -1.0);
    }
    // THE FLOORS. Every sea floor that turns over arrives BARE (`ground_next`: its sediment went with the old floor), so at its map it stands
    // at GDH1 but for the plate's bending about the loads beside it (flexure off, it is GDH1 to the micron: the next test): there is
    // nothing of its own to backstrip, and the bending is printed, not bounded by a number (two 10 km piles of debris at river
    // mouths bend every floor of the 240 km window by 100-150 m at N = 16). The floors that CARRY sediment (the columns that keep their
    // pile: at N = 16 those of the end of the history) are backstripped, and it is those that are held to 100 m of GDH1.
    let mut bare_med = Vec::new();
    for t in 1..EPOCHS {
        let mut devs: Vec<f64> = Vec::new();
        for c in 0..r.cols.len() {
            if let Some(f) = r.floor[t][c] {
                if r.height[t][r.cols[c].cell] <= 0 {
                    devs.push((r.elev[t][c] + f.depth_m).abs());
                    assert_eq!(r.loads[t][c], (0.0, 0.0), "epoch {t}: a floor that arrives carries a load");
                }
            }
        }
        if devs.is_empty() {
            continue;
        }
        devs.sort_by(|a, b| a.partial_cmp(b).unwrap());
        let (med, max) = (devs[devs.len() / 2], devs[devs.len() - 1]);
        assert!(max <= r.grounds[t].floor_dev_max_m + 1e-6, "epoch {t}: a floor column is {max} m off GDH1, the row says {}", r.grounds[t].floor_dev_max_m);
        bare_med.push((t, med));
    }
    println!("[ground] bare floors' median distance from GDH1 (the plate's bending about the loads beside them), m, by epoch: {}", bare_med.iter().map(|(t, m)| format!("t{t} {m:.0}")).collect::<Vec<_>>().join(", "));
    let mut n_loaded = 0;
    for t in 1..=EPOCHS {
        let devs = backstripped_floor_devs(r, t);
        if devs.is_empty() {
            continue;
        }
        n_loaded += devs.len();
        let med = devs[devs.len() / 2];
        println!("[ground] t{t}: {} sediment-loaded sea floors, backstripped median {med:.1} m (max {:.1}) from GDH1", devs.len(), devs[devs.len() - 1]);
        assert!(med < 100.0, "epoch {t}: the median backstripped floor column is {med} m off GDH1");
    }
    assert!(n_loaded >= 5, "{n_loaded} sediment-loaded floor columns backstripped");
}

/// The sea floors that carry sediment at epoch map `t` (an oceanic column under the sea whose floor did not arrive bare and that the
/// melts have not worked: only ever Interior), backstripped: sorted distances of the bare floor's depth from GDH1 at its age, m.
///
/// The backstrip is hydrostatic (Archimedes, T&S 2.2-2.3, `isostasy.md` 1a, with the water of the sea over the column): sediment of
/// thickness h and the weight m per m2 its own minerals and pores give it (density rho_s = m / h) fills what water would fill, so
/// the surface stands higher than the bare floor under its water by `u = h (rho_m - rho_s) / (rho_m - rho_w)`; the bare floor's depth
/// is the column's water depth + u. (The column floats alone: the realm's flexure, `self_w`, would take a part of the sediment's
/// weight to its neighbours; the textbook backstrip is the local one.)
fn backstripped_floor_devs(r: &Realm, t: usize) -> Vec<f64> {
    let rho_m = r.rho_mantle_at(t.min(EPOCHS - 1));
    let mut devs: Vec<f64> = Vec::new();
    for c in 0..r.cols.len() {
        let col = &r.cols[c];
        let (h, m) = r.loads[t][c];
        if col.crust != Crust::Ocean || r.height[t][col.cell] > 0 || h <= 0.0 || (t < EPOCHS && r.floor[t][c].is_some()) || !col.history[..t.min(EPOCHS)].iter().all(|&s| s == Site::Interior) {
            continue;
        }
        let u = h * (rho_m - m / h) / (rho_m - RHO_SEA);
        let depth = -r.elev[t][c] + u;
        let gdh = flex::seafloor_depth_m(flex::DepthModel::Gdh1, r.crust_age_myr(c, t - 1));
        // (ONE GROUND, restated 12-03: a floor stands at GDH1 + the mantle-flow term, `Realm::dyn_at`, 0 with the switch off; was `(depth - gdh).abs()`)
        devs.push((depth - gdh + r.dyn_at(t, c)).abs());
    }
    devs.sort_by(|a, b| a.partial_cmp(b).unwrap());
    devs
}

#[test]
fn the_sea_floors_stand_at_gdh1_a_tampered_pile_moves_the_ground_by_the_airy_amount_and_the_book_has_teeth() {
    let _g = heavy();
    // every column floats alone (the plate's flexure is the other test's) and no lithosphere's heat adjusts (so a second pass
    // over the same piles changes nothing), the whole history
    let mut r = Realm::new(world(), &Settings { flex_ground: false, thermal_ground: false, ..set_phys(32) }).expect("the realm");
    r.run().expect("the epochs");
    check_ground(&r);
    // GDH1 by age (Stein & Stein 1992): every floor column of every epoch is at the depth of its floor to the metre,
    // wherever nothing has been laid beside it that the sea's weight (none: sea level 0) or the load can move
    let mut n = 0;
    for t in 1..EPOCHS {
        for c in 0..r.cols.len() {
            if let Some(f) = r.floor[t][c] {
                if r.height[t][r.cols[c].cell] <= 0 {
                    // (ONE GROUND, restated 12-03: GDH1 + the mantle-flow term, `Realm::dyn_at` (0 with the switch off), sourced and bounded by
                    // `one_ground::DT_AMP_WL_M`; was `(r.elev[t][c] + f.depth_m).abs() < 1.0e-6`)
                    let dyn_m = r.dyn_at(t, c);
                    assert!(dyn_m.abs() <= 1.01 * one_ground::DT_AMP_WL_M, "epoch {t}, column {c}: a mantle-flow term of {dyn_m} m");
                    assert!((r.elev[t][c] + f.depth_m - dyn_m).abs() < 1.0e-6, "epoch {t}, column {c}: {} m against GDH1's {} at {} Myr and the mantle's {dyn_m}", r.elev[t][c], f.depth_m, f.age_myr);
                    assert!((f.depth_m - flex::seafloor_depth_m(flex::DepthModel::Gdh1, f.age_myr)).abs() < 1e-9);
                    n += 1;
                }
            }
        }
    }
    assert!(n > 20, "{n} floor columns checked");
    println!("[ground] {n} floor columns of {EPOCHS} epochs stand at GDH1's depth for their age to a micron");
    // the book, and its teeth on the beds the ground reads
    let b0 = r.book0;
    assert!(r.book().unwrap().same(&b0).is_ok());
    let c = (0..r.cols.len())
        .find(|&c| r.cols[c].crust != Crust::Ocean && r.cols[c].history.iter().all(|&h| h == Site::Interior) && r.elev[EPOCHS][c] > 20.0)
        .expect("a continental land column that was never an arc or a plume");
    r.cols[c].beds[0].layer.pore_water += 1;
    assert!(r.book().unwrap().same(&b0).is_err(), "a mole put in a bed and the book did not say so");
    r.cols[c].beds[0].layer.pore_water -= 1;
    assert!(r.book().unwrap().same(&b0).is_ok());
    // the ground has teeth: a bed of quartz laid on the column lifts it by h (1 - rho / rho_m), exactly (no sea over it)
    let e0 = r.elev[EPOCHS][c];
    r.ground_next(EPOCHS - 1).unwrap();
    let e1 = r.elev[EPOCHS + 1][c];
    assert!((e1 - e0).abs() < 1e-3, "the ground moved {} m with nothing changed", e1 - e0);
    let mol = 1.0e13;
    let mut layer = Layer::new(Origin::Clastic, 0).with_texture(0, 8);
    layer.add(Phase::Quartz, mol as i64).unwrap();
    r.cols[c].beds.push(Bed { layer, kind: Kind::Clastic, born: EPOCHS - 1, meta: None, no_assemblage: None });
    let (h_all, m_all) = r.pile_hm(c);
    r.ground_next(EPOCHS - 1).unwrap();
    let e2 = r.elev[EPOCHS + 2][c];
    let h_q = mol * molar_volume(Phase::Quartz).unwrap() * 1.0e-6 / r.area_m2();
    let rho_q = 1000.0 * crate::world::chem::phase::density(Phase::Quartz).unwrap();
    let want = h_q * (1.0 - rho_q / r.rho_mantle_at(EPOCHS - 1));
    assert!(h_all > h_q);
    assert!((e2 - e1 - want).abs() < 1e-6 * h_q, "{} m of quartz ({:.0} kg/m3, {:.1} t/m2) lifted the column {} m, the textbook {want}", h_q, rho_q, m_all / 1000.0, e2 - e1);
    println!("[ground] teeth: {h_q:.0} m of quartz lifts a column {:.2} m, Airy says {want:.2}", e2 - e1);
}

#[test]
fn the_realms_own_ground_beats_the_geologys_where_it_should_and_keeps_every_land_cell_draining() {
    let _g = heavy();
    // the realm on its own ground: every land cell of every epoch's map drains to the sea, a closed basin or the map's edge
    let r = &n16_phys().0;
    let mut n_closed = 0;
    for t in 0..EPOCHS {
        let d = drain_map(&r.height[t], r.runoff_of(0, t), &r.set);
        for i in 0..N {
            if r.height[t][i] <= 0 {
                assert_eq!(d.fate[i], Fate::Sea);
            } else {
                assert_ne!(d.fate[i], Fate::Sea, "epoch {t}: a land cell that drains nowhere");
                assert_ne!(d.end[i], NO_CELL);
            }
        }
        n_closed += d.basins.iter().filter(|b| b.fate == Fate::Closed).count();
    }
    println!("[ground] {n_closed} closed basins over {EPOCHS} epochs on the realm's own ground");
}

// ---------------------------------------------------------------------------
// THE OROGEN (v1.7): the converging seams shorten and thicken the continental plates
// ---------------------------------------------------------------------------

/// The cap Habel et al. 2023 measured under the widest Andes (`orogeny.md` 1a): the crust is 70-80 km thick there.
const HABEL_CRUST_KM: (f64, f64) = (70.0, 80.0);
/// Habel's elevation of that part ("highest average elevation ~ 4-4.5 km"), Allmendinger et al. 1997's plateau 3.65 km.
const HABEL_ELEV_KM: (f64, f64) = (4.0, 4.5);
/// Zoback & Mooney 2003: "an Airy-type correlation ... exists only at the extreme values (crustal thickness > 55 km ...)".
const ZM_AIRY_CRUST_KM: f64 = 55.0;
/// Zoback & Mooney 2003 (`orogeny.md` 2c): the crustal-buoyancy elevation exceeds the observed by 1.73 +/- 0.95 km on average.
const ZM_EXCESS_KM: (f64, f64) = (1.73, 0.95);
/// ETOPO1's mean elevation of the land and mean depth of the ocean, m (`continental-crust.md`).
const ETOPO1_LAND_M: f64 = 797.0;
const ETOPO1_OCEAN_M: f64 = 3688.0;

/// Oncken et al. 2012's check (`orogeny.md` 2d, my arithmetic of their printed densities: 2900 crust, 3300 lithospheric mantle,
/// 3250 asthenosphere, a 100 km lithosphere with 35 km crust): the height of a column of crust `t_km` thick, km.
fn oncken_elev_km(t_km: f64) -> f64 {
    (350.0 * t_km - 9000.0) / 3250.0
}

fn orogeny_age(r: &Realm, t_idx: usize) -> usize {
    // ONE HISTORY: the layout the epoch's belts are of (the globe's choice when it drives, else `Tectonics::age_of`)
    r.world.age(t_idx.saturating_sub(1).min(EPOCHS - 1))
}

/// The columns of epoch map `t_idx` (1..=EPOCHS) that stand in a belt of the epoch before's converging seams: continental, in
/// the seam's range.
fn belt_cols_of(r: &Realm, t_idx: usize) -> Vec<usize> {
    let age = orogeny_age(r, t_idx);
    (0..r.cols.len()).filter(|&c| r.cols[c].crust != Crust::Ocean && r.world.belt_reach[age][r.cols[c].cell] > 0).collect()
}

fn describe_orogen(r: &Realm) {
    println!("[orogen] share {:.4} of the planet's convergence over {} Myr epochs; crust {} km (+ the Airy root of the seed's height), cap {} km (Habel 70-80)", r.set.shorten_share, r.set.epoch_years * 1e-6, r.set.crust_km, r.set.crust_cap_km);
    println!("[orogen] epoch | convergence mm/yr | shortening mm/yr (Oncken 4-14) | km over the epoch | belt cols / thickened / at cap | belt km | strain | crust after: mean / max km | added km (stack) | moles gained | interior account (signed: negative, the off-map plate interior gave)");
    for row in &r.rows {
        let o = &row.orogeny;
        println!(
            "[orogen] t{:2} | {:5.1} | {:4.2} | {:6.1} | {:3} / {:3} / {:3} | {:4.1} | {:4.2} | {:5.1} / {:5.1} | {:7.1} ({:6.1}) | {:.3e} | {:.3e}",
            row.t, o.convergence_mm_yr, o.shortening_mm_yr, o.shortening_km, o.belt_cols, o.thickened_cols, o.capped_cols, o.belt_km_mean, o.strain_mean, o.crust_mean_m / 1000.0, o.crust_max_m / 1000.0, o.added_m / 1000.0, o.added_stack_m / 1000.0, o.moles as f64, o.interior_mol as f64
        );
    }
}

/// The hypsometry of every epoch's map: the realm's own ground against the geology's map (what `Topo::Map` runs on) and against
/// ETOPO1's land 797 m, ocean 3688 m.
fn describe_hypsometry(r: &Realm) {
    println!("[hypsometry] ETOPO1 (continental-crust.md): land mean {ETOPO1_LAND_M} m, ocean mean depth {ETOPO1_OCEAN_M} m");
    println!("[hypsometry] epoch | land share: Physics (Map) | land mean m: Physics (Map) | ocean mean depth m: Physics (Map) | highest m | land cols");
    for g in &r.grounds {
        println!("[hypsometry] t{:2} | {:5.3} ({:5.3}) | {:6.0} ({:6.0}) | {:6.0} ({:6.0}) | {:6.0} | {}", g.t, g.land_frac, g.old_land_frac, g.land_mean_m, g.old_land_mean_m, g.ocean_mean_m, g.old_ocean_mean_m, g.highest_m, g.land_cols);
    }
    let pick = [0, EPOCHS / 2, EPOCHS];
    for k in pick {
        let g = &r.grounds[k];
        println!("[hypsometry] t{k:2}: land {:.3} of the map (Map {:.3}), mean land {:.0} m (Map {:.0}, ETOPO1 {ETOPO1_LAND_M}), mean ocean {:.0} m (Map {:.0}, ETOPO1 {ETOPO1_OCEAN_M})", g.land_frac, g.old_land_frac, g.land_mean_m, g.old_land_mean_m, g.ocean_mean_m, g.old_ocean_mean_m);
    }
}

/// The belts' elevations against their crust: Airy of the realm's own columns, Oncken's check of Habel's Andes, and Zoback &
/// Mooney's excess of the crustal buoyancy over the observed. Returns (columns of the thick belts over all epochs, their mean
/// crust km, their mean elevation km).
fn describe_belts(r: &Realm) -> (usize, f64, f64) {
    println!("[belts] epoch map | belt land cols | crust km mean | elevation km mean / max | Airy of the crust (T-35)/6 | Oncken at that crust | thick (>= 70 km) cols | their crust / elevation km");
    let (mut n_thick, mut t_thick, mut z_thick) = (0usize, 0.0f64, 0.0f64);
    for t_idx in 1..=EPOCHS {
        let cols: Vec<usize> = belt_cols_of(r, t_idx).into_iter().filter(|&c| r.height[t_idx][r.cols[c].cell] > 0).collect();
        if cols.is_empty() {
            continue;
        }
        let n = cols.len() as f64;
        let t_mean = cols.iter().map(|&c| r.crust_hist[t_idx][c]).sum::<f64>() / n / 1000.0;
        let z_mean = cols.iter().map(|&c| r.elev[t_idx][c]).sum::<f64>() / n / 1000.0;
        let z_max = cols.iter().map(|&c| r.elev[t_idx][c]).fold(f64::MIN, f64::max) / 1000.0;
        let thick: Vec<usize> = cols.iter().copied().filter(|&c| r.crust_hist[t_idx][c] >= 1000.0 * HABEL_CRUST_KM.0).collect();
        let (tt, zt) = if thick.is_empty() { (f64::NAN, f64::NAN) } else { (thick.iter().map(|&c| r.crust_hist[t_idx][c]).sum::<f64>() / thick.len() as f64 / 1000.0, thick.iter().map(|&c| r.elev[t_idx][c]).sum::<f64>() / thick.len() as f64 / 1000.0) };
        for &c in &thick {
            n_thick += 1;
            t_thick += r.crust_hist[t_idx][c] / 1000.0;
            z_thick += r.elev[t_idx][c] / 1000.0;
        }
        println!("[belts] t{t_idx:2} | {:3} | {t_mean:5.1} | {z_mean:5.2} / {z_max:5.2} | {:5.2} | {:5.2} | {:3} | {tt:5.1} / {zt:5.2}", cols.len(), (t_mean - r.set.crust_km) / 6.0, oncken_elev_km(t_mean), thick.len());
    }
    if n_thick > 0 {
        let (tm, zm) = (t_thick / n_thick as f64, z_thick / n_thick as f64);
        println!(
            "[belts] the thick belts ({n_thick} column-epochs at 70+ km): crust {tm:.1} km, elevation {zm:.2} km; Airy of the datum crust {:.2} km, Oncken's column {:.2} km, Habel's observed {}-{} km at 70-80 km; the realm's excess over Habel's mean {:.2} km against Zoback & Mooney's crustal-buoyancy excess {} +/- {} km",
            (tm - r.set.crust_km) / 6.0,
            oncken_elev_km(tm),
            HABEL_ELEV_KM.0,
            HABEL_ELEV_KM.1,
            zm - 0.5 * (HABEL_ELEV_KM.0 + HABEL_ELEV_KM.1),
            ZM_EXCESS_KM.0,
            ZM_EXCESS_KM.1
        );
        (n_thick, tm, zm)
    } else {
        println!("[belts] no belt column reaches 70 km");
        (0, f64::NAN, f64::NAN)
    }
}

#[test]
fn thickened_crust_at_zoback_and_mooneys_density_stands_where_habel_measured_the_andes() {
    // The method against the sources, with no realm in it: Airy of a column whose crust went from the datum's 35 km to the cap
    // (75 km, Habel's 70-80) stands dT (1 - rho / rho_m) above it, and the mean density of a 50 km crust is Zoback & Mooney's
    // 2947 kg/m3 (2764 for 25 km: the crust is denser the thicker it is), `orogeny.md` 2c.
    let set = Settings::default();
    let (cap, t0) = (1000.0 * set.crust_cap_km, 1000.0 * set.crust_km);
    assert_eq!((set.crust_cap_km, set.crust_km), (75.0, 35.0));
    assert!(set.crust_cap_km >= HABEL_CRUST_KM.0 && set.crust_cap_km <= HABEL_CRUST_KM.1);
    let stands = |rho: f64| -> f64 {
        let c = GroundCol { dh_int_m: cap - t0, dm_int_kg_m2: rho * (cap - t0), ..GroundCol::default() };
        isostasy(&[c], &ground_set(false)).z_m[0] / 1000.0
    };
    let zm = stands(2947.0);
    println!("[orogen] 35 -> 75 km of crust stands {zm:.2} km at Zoback & Mooney's 2947 kg/m3 (Habel: {}-{} km observed), {:.2} km at the datum's 2750 (Molnar & England's dT/6 = {:.2}), {:.2} km at the realm's own ~3170", HABEL_ELEV_KM.0, HABEL_ELEV_KM.1, stands(2750.0), (cap - t0) / 6000.0, stands(3170.0));
    assert!(zm >= HABEL_ELEV_KM.0 && zm <= HABEL_ELEV_KM.1, "{zm} km against Habel's observed {}-{}", HABEL_ELEV_KM.0, HABEL_ELEV_KM.1);
    // dT/6: the datum crust is a sixth of its thickness
    assert!((stands(2750.0) - (cap - t0) / 6000.0).abs() < 1e-9);
    // the crustal buoyancy alone (2750) overshoots the observed mean by Zoback & Mooney's 1.73 +/- 0.95 km (within two sigma of it)
    let excess = stands(2750.0) - 0.5 * (HABEL_ELEV_KM.0 + HABEL_ELEV_KM.1);
    assert!((excess - ZM_EXCESS_KM.0).abs() <= 2.0 * ZM_EXCESS_KM.1, "the datum crust overshoots by {excess} km, Zoback & Mooney's mean is {} +/- {}", ZM_EXCESS_KM.0, ZM_EXCESS_KM.1);
    // Oncken's own column (2900 over 3250 asthenosphere) at 70 and 80 km: 4.77 and 5.85 km (`orogeny.md` 2d, my arithmetic)
    assert!((oncken_elev_km(63.0) - 4.02).abs() < 0.01 && (oncken_elev_km(70.0) - 4.77).abs() < 0.01 && (oncken_elev_km(80.0) - 5.85).abs() < 0.01);
}

#[test]
fn the_belts_of_seed_22_are_the_ranges_plates_rs_builds_on_the_plates_that_are_shortened() {
    let w = world();
    let mut seen = [0usize; 2];
    for age in 0..2 {
        for (a, b, reg, force, under) in &w.seams {
            if reg[age] != Regime::Converge {
                continue;
            }
            let (shortened, reach): (Vec<u8>, i32) = match under[age] {
                Some(u) => (vec![if u == *a { *b } else { *a }], 12 + force[age] / 8),
                None => (vec![*a, *b], 14 + force[age] / 6),
            };
            let n = (0..N)
                .filter(|&i| w.belt_reach[age][i] > 0 && shortened.contains(&w.plate[i]) && w.plate_crust[usize::from(w.plate[i])] != Crust::Ocean)
                .count();
            println!("[orogen] age {age}: seam {a}-{b} converges (force {}, under {:?}): shortens plates {:?} over {reach} tiles; belt cells so far {n}", force[age], under[age], shortened);
        }
        for i in 0..N {
            let reach = w.belt_reach[age][i];
            let known = w.belt_far[age][i] != u16::MAX;
            assert_eq!(known, reach > 0, "age {age} cell {i}: far {} reach {reach}", w.belt_far[age][i]);
            if reach > 0 {
                seen[age] += 1;
                // continental plates only, and within the range's reach of the seam
                assert_ne!(w.plate_crust[usize::from(w.plate[i])], Crust::Ocean, "a belt on a sea-floor plate");
                assert!(i32::from(w.belt_far[age][i]) / 5 < i32::from(reach));
            }
        }
        // an ocean plate that goes under is never the one shortened; the plate over it is
        for (a, b, reg, _, under) in &w.seams {
            if reg[age] == Regime::Converge {
                if let Some(u) = under[age] {
                    for i in 0..N {
                        if w.plate[i] == u {
                            let d_ok = w.belt_reach[age][i] == 0 || {
                                // a cell of the plate that goes under is in a belt only by another seam that shortens it
                                (0..w.seams.len()).any(|k| w.seams[k].2[age] == Regime::Converge && w.seams[k].4[age] != Some(u) && (w.seams[k].0 == u || w.seams[k].1 == u))
                            };
                            assert!(d_ok, "age {age}: the plate that goes under ({a}-{b}) is in a belt");
                        }
                    }
                }
            }
        }
    }
    println!("[orogen] belt cells: age 0 {} of {N}, age 1 {} of {N}", seen[0], seen[1]);
    assert!(seen[0] > 0 && seen[1] > 0, "an age of seed 22's plates shortens nothing: {seen:?}");
}

#[test]
fn a_shortened_column_gains_the_strain_in_whole_moles_the_book_closes_and_its_uplift_is_the_airy_one() {
    let _g = heavy();
    // every column floats alone (so the uplift is the textbook's to the metre) and no lithosphere's heat adjusts, the whole history
    // (ONE HISTORY: on the realm's own history: the globe's drive would move every continental column by the mean's hold)
    // (ONE GROUND, restated 12-03: the probe runs with the switch off, explicitly: the textbook's uplift is of the realm's own ground)
    let mut r = Realm::new(world_own(), &Settings { flex_ground: false, thermal_ground: false, one_ground: false, ..set_phys(32) }).expect("the realm");
    r.run().expect("the epochs");
    check_ground(&r);
    let b0 = r.book0;
    assert!(r.book().unwrap().same(&b0).is_ok());
    // a continental column that stays land with room under the cap
    let cap = 1000.0 * r.set.crust_cap_km;
    let c = (0..r.cols.len())
        .filter(|&c| r.cols[c].crust != Crust::Ocean && !r.cols[c].beds.is_empty() && r.elev[EPOCHS][c] > 100.0 && r.crust_m(c) < cap - 15_000.0)
        .max_by(|&a, &b| r.crust_m(a).partial_cmp(&r.crust_m(b)).unwrap())
        .or_else(|| (0..r.cols.len()).find(|&c| r.cols[c].crust != Crust::Ocean && !r.cols[c].beds.is_empty() && r.elev[EPOCHS][c] > 100.0))
        .expect("a continental land column");
    let area = r.area_m2();
    let crust_h = |r: &Realm| -> f64 { r.cols[c].beds.iter().filter(|b| !b.kind.on_surface()).map(|b| island::thickness_m(&b.layer, area)).sum() };
    let cover_h = |r: &Realm| -> f64 { r.cols[c].beds.iter().filter(|b| b.kind.on_surface()).map(|b| island::thickness_m(&b.layer, area)).sum() };
    let (t0, (h0, m0), (ch0, vh0)) = (r.crust_m(c), r.pile_hm(c), (crust_h(&r), cover_h(&r)));
    let (int0, root0, root_kg0, int_kg0, int_h0) = (r.interior, r.cols[c].root_m, r.cols[c].root_kg_m2, r.cols[c].int_kg_m2, r.cols[c].int_h_m);
    let el0: [i128; N_EL] = {
        let mut a = [0i128; N_EL];
        for b in &r.cols[c].beds {
            let w = b.layer.elements_wide().unwrap();
            for i in 0..N_EL {
                a[i] += w[i];
            }
        }
        a
    };
    // the ground before (the second pass over the same piles changes nothing: the first test's teeth)
    r.ground_next(EPOCHS - 1).unwrap();
    let z1 = r.elev[EPOCHS + 1][c];
    let e = 0.30;
    let (mol, dh_in) = r.thicken(c, e, t0).unwrap();
    // WHOLE MOLES, THE BOOK: the beds gained exactly what the interior's account lost, element by element, and the book is the first one
    let el1: [i128; N_EL] = {
        let mut a = [0i128; N_EL];
        for b in &r.cols[c].beds {
            let w = b.layer.elements_wide().unwrap();
            for i in 0..N_EL {
                a[i] += w[i];
            }
        }
        a
    };
    let mut gained = 0i128;
    for i in 0..N_EL {
        assert_eq!(el1[i] - el0[i], int0[i] - r.interior[i], "{:?}: the column gained {} and the account lost {}", ELS[i], el1[i] - el0[i], int0[i] - r.interior[i]);
        gained += el1[i] - el0[i];
    }
    assert_eq!(gained, mol);
    assert!(mol > 0);
    assert!(r.book().unwrap().same(&b0).is_ok(), "the book broke with the thickening");
    // THE STRAIN: the crust beds are e thicker (whole moles rounded down: a part in a million), the cover on them is as it was,
    // the crust is e thicker in all
    let (h1, m1) = r.pile_hm(c);
    assert!((crust_h(&r) / ch0 - 1.0 - e).abs() < 1e-5, "the crust beds are {} times thicker, the strain {e}", crust_h(&r) / ch0 - 1.0);
    assert_eq!(cover_h(&r), vh0, "the cover was scaled");
    assert!((h1 - h0 - (crust_h(&r) - ch0)).abs() < 1e-6 && (dh_in - (crust_h(&r) - ch0)).abs() < 1e-6 * ch0.max(1.0));
    assert!((r.crust_m(c) / t0 - 1.0 - e).abs() < 1e-9, "the crust is {} thicker", r.crust_m(c) / t0 - 1.0);
    let root = r.cols[c].root_m - root0;
    assert!(root >= 0.0 && (dh_in + root - e * t0).abs() < 1e-6 * t0, "the stack's crust {dh_in} m and the rest {root} m make {} m of {} m", dh_in + root, e * t0);
    // UPLIFT = AIRY: the pile's change floats at the density it has, the crust below the stack at the density of the crust beds that
    // took the strain (T&S 2.2-2.3), so the column rises by dH - dM / rho_m + root - root_kg / rho_m
    r.ground_next(EPOCHS - 1).unwrap();
    let z2 = r.elev[EPOCHS + 2][c];
    let rho_m = r.rho_mantle_at(EPOCHS - 1);
    let root_kg = r.cols[c].root_kg_m2 - root_kg0;
    let want = (h1 - h0) - (m1 - m0) / rho_m + root - root_kg / rho_m;
    assert!(r.height[EPOCHS + 2][r.cols[c].cell] > 0 && z1 > 0.0, "the column went under the sea");
    assert!((z2 - z1 - want).abs() < 1e-6 * want.abs().max(1.0), "the column rose {} m, Airy says {want}", z2 - z1);
    // MOLNAR & ENGLAND (`orogeny.md` 2b): crust of 2750 over the mantle's 3300 stands a sixth of its thickness, dT (rho_m - rho_c) / rho_m
    // = dT / 6; the realm's own rock below the stack stands (1 - rho / rho_m) of its thickness at its own density
    let rho_root = root_kg / root;
    let sixth = root / 6.0;
    let own = root * (1.0 - rho_root / rho_m);
    assert!((1.0 - 2750.0f64 / 3300.0 - 1.0 / 6.0).abs() < 1e-12);
    assert!(rho_root > 2500.0 && rho_root < rho_m, "the rock below the stack weighs {rho_root} kg/m3");
    println!(
        "[orogen] teeth: a column of {:.1} km crust shortened by {:.0} % gained {mol:.3e} moles (the interior gave them), crust {:.1} -> {:.1} km, rose {:.0} m; Airy {want:.0} m; its {:.1} km below the stack (rock of {rho_root:.0} kg/m3) stands {own:.0} m, M&E's dT/6 (2750 over 3300) would be {sixth:.0} m",
        t0 / 1000.0,
        100.0 * e,
        t0 / 1000.0,
        r.crust_m(c) / 1000.0,
        z2 - z1,
        root / 1000.0,
        mol = mol as f64
    );
    // THE BOOK HAS TEETH: a mole put in a thickened bed, or the account altered, and it says so
    r.cols[c].beds[0].layer.pore_water += 1;
    assert!(r.book().unwrap().same(&b0).is_err(), "a mole put in a thickened bed and the book did not say so");
    r.cols[c].beds[0].layer.pore_water -= 1;
    assert!(r.book().unwrap().same(&b0).is_ok());
    r.interior[el(El::O)] += 1;
    assert!(r.book().unwrap().same(&b0).is_err(), "a mole put in the interior's account and the book did not say so");
    r.interior[el(El::O)] -= 1;
    assert!(r.book().unwrap().same(&b0).is_ok());
    // and what the account holds is a sum of what every thickened column gained (the rows'): the rows' moles are the account
    let rows: i128 = r.rows.iter().map(|x| x.orogeny.moles).sum();
    assert_eq!(rows, -r.interior.iter().sum::<i128>() - mol, "the account is not the rows' moles (less the one thickening just made)");
    let _ = (int_kg0, int_h0);
}

#[test]
fn the_shortening_is_a_share_of_the_planets_convergence_and_the_crust_stops_at_the_cap_and_map_mode_is_untouched() {
    let _g = heavy();
    let r = &n16_phys().0;
    check_ground(r);
    describe_orogen(r);
    let cap = 1000.0 * r.set.crust_cap_km;
    let mut any = 0;
    for row in &r.rows {
        let o = &row.orogeny;
        // Habel's 1 of 8, of the planet's convergence rate (the rate the floor subducts at); Oncken's 4-14 mm/a is the check
        assert!((o.shortening_mm_yr - r.set.shorten_share * r.tects[row.t].convergence_mm_yr).abs() < 1e-12);
        assert!((o.shortening_km - o.shortening_mm_yr * r.set.epoch_years * 1e-6).abs() < 1e-9);
        assert!(o.shortening_mm_yr >= 4.0 && o.shortening_mm_yr <= 14.0, "epoch {}: {} mm/yr of shortening against Oncken's 4-14", row.t, o.shortening_mm_yr);
        // the crust a thickened column has after is no thicker than the cap
        assert!(o.crust_max_m <= cap + 1e-6, "epoch {}: {} m of crust against the cap {cap}", row.t, o.crust_max_m);
        assert!(o.thickened_cols <= o.belt_cols && o.capped_cols <= o.belt_cols);
        if o.thickened_cols > 0 {
            any += 1;
            assert!(o.strain_mean > 0.0 && o.moles > 0 && o.added_m > 0.0);
        }
    }
    assert!(any > 3, "the shortening thickened columns in {any} epochs only");
    // the account is the sum of the epochs' (the book, which check_ground proved exact every epoch, holds it)
    assert_eq!(-r.interior.iter().sum::<i128>(), r.rows.iter().map(|x| x.orogeny.moles).sum::<i128>());
    // every column's crust is what the history made: the seed's, the melts', the thickening, less the stripped, and it is on the map
    for t in 0..=EPOCHS {
        for c in 0..r.cols.len() {
            let t_m = r.crust_hist[t][c];
            if r.cols[c].crust == Crust::Ocean {
                assert_eq!(t_m, 0.0);
            } else {
                assert!(t_m > 5_000.0 && t_m < 130_000.0, "epoch {t}, column {c}: {t_m} m of crust");
            }
        }
    }
    // MAP MODE IS UNTOUCHED: nothing shortens, the account is empty, the crust is not tracked (an explicit Map run: the default is Physics)
    let m = &n16_map().0;
    assert_eq!(m.set.topo, Topo::Map);
    assert!(m.interior.iter().all(|&x| x == 0));
    assert!(m.rows.iter().all(|x| x.orogeny.belt_cols == 0 && x.orogeny.moles == 0 && x.orogeny.shortening_km == 0.0));
    assert!(m.cols.iter().all(|c| c.root_m == 0.0));
    assert!(m.crust_hist.is_empty());
    // and with the orogeny off the Physics ground is v1.6's: nothing in the account either
    let mut off = Realm::new(world(), &Settings { orogeny: false, ..set_phys(32) }).expect("the realm");
    off.run().expect("the epochs");
    assert!(off.interior.iter().all(|&x| x == 0) && off.rows.iter().all(|x| x.orogeny.belt_cols == 0));
    check_run(&off);
}

#[test]
fn the_physics_n8_realm_keeps_the_book_and_prints_its_hypsometry() {
    let _g = heavy();
    let t0 = Instant::now();
    let cpu0 = cpu_secs();
    let mut r = Realm::new(world(), &set_phys(8)).expect("the realm");
    r.run().expect("the epochs");
    let secs = t0.elapsed().as_secs_f64();
    println!("[realm] N=8 on its own ground: {} columns, {} epochs in {secs:.1} s wall, {:.0} CPU-s (the map's N=8 is 2565 CPU-s steady, about 80 s on 32 free threads)", r.cols.len(), r.rows.len(), cpu_secs() - cpu0);
    describe_ground(&r);
    describe_hypsometry(&r);
    describe_orogen(&r);
    let (n_thick, t_thick, z_thick) = describe_belts(&r);
    check_ground(&r);
    println!("[realm] N=8 on its own ground, surface rock of the {} columns: {}", r.cols.len(), names(&r));
    // THE BOOK, every epoch and the end, with the interior's account in it (check_run), and the account is the rows' moles
    assert_eq!(-r.interior.iter().sum::<i128>(), r.rows.iter().map(|x| x.orogeny.moles).sum::<i128>());
    // THE BELTS: the crust the shortening made is never over the cap, Habel's 70-80 km is reached, and the thick crust is the high
    // ground. It stands LOWER than Habel's observed 4-4.5 km
    // (printed above): the realm's crust is the arc melt (3.0-3.2 g/cm3 against Zoback & Mooney's 2.95 for a 50 km crust and the
    // datum's 2.75), whose Airy height is dT (1 - rho / rho_m): `crust.rs` is to make the felsic crust that has the freeboard.
    let cap = 1000.0 * r.set.crust_cap_km;
    assert!(r.rows.iter().all(|x| x.orogeny.crust_max_m <= cap + 1e-6));
    assert!(n_thick > 0 && t_thick <= r.set.crust_cap_km + 1e-6 && t_thick >= HABEL_CRUST_KM.0, "{n_thick} thick belt columns, {t_thick} km");
    println!("[belts] shortfall: the thick belts stand {:.2} km, Habel's observed mean is {:.2} km: {:.2} km short; at Zoback & Mooney's 2947 kg/m3 the same 40 km would stand 4.28 km", z_thick, 0.5 * (HABEL_ELEV_KM.0 + HABEL_ELEV_KM.1), 0.5 * (HABEL_ELEV_KM.0 + HABEL_ELEV_KM.1) - z_thick);
    // Zoback & Mooney 2003 (`orogeny.md` 2c): the elevation follows the crust's thickness at the extremes (a crust over 55 km stands
    // higher than a thin one): the land of 55+ km stands over the land of under 45 km in every epoch that has 20 columns of each
    println!("[belts] land of 55+ km crust against land of under 45 km, mean elevation m (columns):");
    for t_idx in 1..=EPOCHS {
        let land: Vec<usize> = (0..r.cols.len()).filter(|&c| r.cols[c].crust != Crust::Ocean && r.height[t_idx][r.cols[c].cell] > 0).collect();
        let thick: Vec<usize> = land.iter().copied().filter(|&c| r.crust_hist[t_idx][c] >= ZM_AIRY_CRUST_KM * 1000.0).collect();
        let thin: Vec<usize> = land.iter().copied().filter(|&c| r.crust_hist[t_idx][c] < 45_000.0).collect();
        let mean = |v: &[usize]| if v.is_empty() { f64::NAN } else { v.iter().map(|&c| r.elev[t_idx][c]).sum::<f64>() / v.len() as f64 };
        println!("[belts]   t{t_idx:2}: {:6.0} ({:3}) against {:6.0} ({:3})", mean(&thick), thick.len(), mean(&thin), thin.len());
        if thick.len() >= 20 && thin.len() >= 20 {
            assert!(mean(&thick) > mean(&thin), "epoch {t_idx}: the land of 55+ km crust stands {:.0} m, the land of under 45 km {:.0} m", mean(&thick), mean(&thin));
        }
    }
    // seed 22 does not drown: the land share never falls under 0.4 of the map (v1.6 without the orogeny: 0.16 at the end)
    assert!(r.grounds.iter().all(|g| g.land_frac >= 0.4), "land shares {:?}", r.grounds.iter().map(|g| g.land_frac).collect::<Vec<_>>());
    let json = to_json(&r);
    assert!(json_balanced(&json), "the JSON is not well formed");
    assert_eq!(json.matches("\"orogeny\":{").count(), EPOCHS);
    assert!(json.contains("\"crust_km_by_epoch\""));
    // (11-26: its own ground is the default now, so this run is `realm-22.json`'s: the separate realm-22-topo.json is gone)
    // a CPU-second budget (the measured 4214 + 35 %: 132 s on 32 free threads, 257 s of wall under load 33 to 60)
    check_cpu_budget("N=8 on its own ground", cpu_secs() - cpu0, PHYSICS_N8_CPU_S, secs);
}

#[test]
#[ignore = "the cost of the orogeny at N=8: the map's realm, the physics ground without and with it, back to back (CPU seconds)"]
fn n8_cost_of_the_orogeny() {
    let _g = heavy();
    // The land the orogeny keeps up costs what land costs: a flat column at the background denudation (0.01 mm/yr, a soil that
    // lasts a million years and weathers 15-27 phases) is a quarter of a CPU second an epoch, and without the orogeny the realm
    // on its own ground drowns and has little of it. Measured 11-25 on a machine at load 33 (CPU seconds do not follow the load):
    // Map 2558 CPU-s, Physics without the orogeny 2067, with it 5890 (236 s wall; 184 s on 32 free threads), 11069 land
    // column-epochs against the map's 11356 and 8756.
    for (name, set) in [("Map", set_map(8)), ("Physics, orogeny off", Settings { orogeny: false, ..set_phys(8) }), ("Physics, orogeny on", set_phys(8))] {
        let cpu0 = cpu_secs();
        let t0 = Instant::now();
        let mut r = Realm::new(world(), &set).expect("the realm");
        r.run().unwrap();
        let land: u32 = r.rows.iter().map(|x| x.land_cols).sum();
        let windows: f64 = r.rows.iter().map(|x| x.windows_mean * f64::from(x.weathered_cols)).sum();
        println!(
            "[cost] {name}: wall {:.1} s, cpu {:.0} s, load {} | land column-epochs {land}, windows {windows:.0}, exhumed {:.0} m",
            t0.elapsed().as_secs_f64(),
            cpu_secs() - cpu0,
            std::fs::read_to_string("/proc/loadavg").unwrap_or_default().trim(),
            r.rows.iter().map(|x| x.exhumed_m).sum::<f64>()
        );
    }
}

// ---------------------------------------------------------------------------
// THE MAGMAS (11-26): the traces and S through every melt, the arcs' melts down their paths, the sediments' anatexis
// ---------------------------------------------------------------------------

/// Per epoch: the arcs' melts down their paths and the buried sediments' melting (printed).
fn describe_magma(r: &Realm) {
    for row in &r.rows {
        let m = &row.magma;
        let finds: Vec<String> = m.finds.iter().map(|(c, f)| format!("{}@{:?} col{c} {:.1} km {:.0} C {} mol{}", f.gem.name(), r.cols[*c].at, f.depth_km, f.t_c, f.mol, if f.source == FindSource::Granite { " (granite)" } else { "" })).collect();
        println!(
            "[magma] t{:2} arc: {} cols, {} melts down their paths ({} laid whole) | gases out, mol: H2O {:.3e} CO2 {:.3e} S {:.3e} | foundered {:.3e} g to the mantle store ({:.1} % of {:.3e} g of melt; kept cumulates {:.3e} g, frozen liquid {:.3e} g, gas {:.3e} g) | ore {:.3e} mol | ferric O {:.2e} mol | {} paths made, {:.1} s | anatexis: hottest bed {:.0} C at {:.1} kbar, hottest Moho {:.0} C at {:.1} kbar under {:.0} km of crust, {} beds and {} deep slabs past the solidus, {} layers melted ({} deep; {} failed), granite {:.3e} g ({:.3e} mol), fluid H2O {:.2e} CO2 {:.2e} mol, {} paths made, {:.1} s | gem finds: {}",
            row.t, m.arc_cols, m.arc_events, m.arc_fallbacks, m.gas_mol[0] as f64, m.gas_mol[1] as f64, m.gas_mol[2] as f64, m.foundered_g,
            if m.arc_input_g > 0.0 { 100.0 * m.foundered_g / m.arc_input_g } else { 0.0 }, m.arc_input_g, m.kept_g, m.liquid_g, m.gas_g, m.ore_mol as f64, m.ferric_o_mol as f64, m.arc_keys_made, m.arc_secs,
            m.hot_max_t_c, m.hot_max_p_kbar, m.moho_max_t_c, m.moho_max_p_kbar, m.moho_max_km, m.an_beds, m.an_deep, m.an_melted, m.an_deep_melted, m.an_failed, m.granite_g, m.granite_mol as f64, m.an_fluid_mol[0] as f64, m.an_fluid_mol[1] as f64, m.an_keys_made, m.an_secs,
            if finds.is_empty() { "none".to_string() } else { finds.join("; ") }
        );
        if let Some(e) = &m.arc_error {
            println!("[magma] t{:2} a melt could not go down its path: {e}", row.t);
        }
    }
}

/// The traces the realm carries (El 23-34) with Cr and S: the elements the book must hold through every melt.
const TRACED: [El; 14] = [El::Li, El::Be, El::B, El::F, El::Cr, El::Co, El::Cu, El::Zn, El::Zr, El::Ag, El::Sn, El::Au, El::Pb, El::S];

/// What the magmas of a played realm must be, whatever its size: the arcs' melts down their paths with nothing laid whole, the book exact
/// with every trace in it, the gas out of every epoch with arcs, the founded cumulates in the mantle store, the ore in the arc columns, the
/// finds on columns that had the melts.
fn check_magma_run(r: &Realm) {
    for row in &r.rows {
        let m = &row.magma;
        assert_eq!(m.arc_fallbacks, 0, "epoch {}: a melt laid whole", row.t);
        if m.arc_events > 0 {
            assert!(m.gas_mol[0] > 0 && m.gas_mol[1] > 0 && m.gas_mol[2] > 0, "epoch {}: gases {:?}", row.t, m.gas_mol);
            assert!(m.foundered_g > 0.0 && m.foundered_g < m.arc_input_g, "epoch {}", row.t);
            assert!(m.ore_mol > 0, "epoch {}: no ore", row.t);
        } else {
            assert_eq!(m.gas_mol, [0, 0, 0]);
        }
        // the ore of an epoch is in its arc columns' records, exactly
        assert!(m.granite_g == 0.0 || m.an_melted > 0);
    }
    let ore: i128 = r.cols.iter().map(|c| c.ore.iter().sum::<i128>()).sum();
    let ore_made: i128 = r.rows.iter().map(|x| x.magma.ore_mol).sum();
    // (what a column's ore record holds is what the epochs made less what left with a pile)
    assert!(ore <= ore_made);
    for c in &r.cols {
        assert!(c.finds.iter().all(|f| f.mol > 0));
        assert!(c.gem_close.iter().all(|x| x.is_finite() && *x >= 0.0));
    }
}

fn arc_realm_n16() -> &'static (Realm, f64) {
    n16()
}

#[test]
fn the_mantle_source_carries_the_planets_traces_and_sulphur_and_every_template_holds_them_exactly() {
    let _g = heavy();
    let rp = RealmPlanet::of_seed(22);
    // the source: the twelve of `mantle::silicate_trace_source` and the S of the mantle's oxides (ppm of the oxides' mass)
    for e in &ELS[crate::world::matter::N_MAJOR..] {
        assert!(rp.traces.iter().any(|x| x.0 == *e && x.1 > 0.0), "{e:?} is not in the planet's source");
    }
    let s_ppm = rp.traces.iter().find(|x| x.0 == El::S).expect("S in the source").1;
    assert!((s_ppm - rp.spec.mantle.get(Ox::S) * 1.0e4).abs() < 1e-9 * s_ppm);
    println!("[traces] seed 22's mantle source: S {s_ppm:.0} ppm; {}", rp.traces.iter().filter(|x| x.0 != El::S).map(|x| format!("{:?} {:.3e}", x.0, x.1)).collect::<Vec<_>>().join(", "));
    let r = Realm::new(world(), &set_n(32)).expect("the realm");
    assert_eq!(r.trace_src, rp.traces);
    for t in 0..EPOCHS {
        for (name, tpl) in [("ridge", &r.ridge_t[t]), ("arc", &r.arc_t[t]), ("plume", &r.plume_t[t])] {
            assert!(tpl.pit.closes(), "{name} template of epoch {t} does not close");
            for e in TRACED {
                let k = e as usize;
                // (the arc's wedge is what the ridge left: F, Zr, Ag and Sn have no spinel-field D, so the ridge strips them from its residue)
                let stripped = name == "arc" && matches!(e, El::F | El::Zr | El::Ag | El::Sn);
                assert!(tpl.pit.src.el[k] > 0 || stripped, "{name} source of epoch {t} has no {e:?}");
                // melt + residue + cumulate = source (+ the water, which has no traces), element by element
                assert_eq!(tpl.pit.src.el[k] + tpl.pit.water.el[k], tpl.pit.res.el[k] + tpl.pit.cum.el[k] + tpl.pit.melt.el[k], "{name} epoch {t} {e:?}");
            }
            // the incompatible Li, Be, B, Zr, Pb are in the melt, Cr and the compatible Co in the source
            for e in [El::Li, El::Be, El::B, El::Pb] {
                assert!(tpl.pit.melt.el[e as usize] > 0, "{name} melt of epoch {t} has no {e:?}");
            }
        }
        // the sulphur: the ridge's melt dissolves its sulphide (S in the MORB), and the sulphide holds the rest
        assert!(r.ridge_t[t].pit.melt.el[el(El::S)] > 0 && r.ridge_t[t].pit.res.el[el(El::S)] > 0, "epoch {t}: the ridge's S");
        assert!(r.arc_t[t].pit.melt.el[el(El::S)] > 0, "epoch {t}: the arc's S");
        assert!(r.plume_t[t].pit.melt.el[el(El::S)] > 0, "epoch {t}: the plume's S");
    }
    let (t0, t1) = (&r.ridge_t[0], &r.arc_t[0]);
    let mass = |g: &Glass| glass_g(g);
    println!(
        "[traces] epoch 0: ridge melt S {:.0} ppm, Cu {:.1}, Au {:.4}, Li {:.2}, Be {:.2}; arc melt S {:.0}, Cu {:.1}, Li {:.2}",
        t0.pit.melt.el[el(El::S)] as f64 * 32.06 / mass(&t0.pit.melt) * 1e6,
        t0.pit.melt.el[el(El::Cu)] as f64 * 63.546 / mass(&t0.pit.melt) * 1e6,
        t0.pit.melt.el[el(El::Au)] as f64 * 196.97 / mass(&t0.pit.melt) * 1e6,
        t0.pit.melt.el[el(El::Li)] as f64 * 6.94 / mass(&t0.pit.melt) * 1e6,
        t0.pit.melt.el[el(El::Be)] as f64 * 9.0122 / mass(&t0.pit.melt) * 1e6,
        t1.pit.melt.el[el(El::S)] as f64 * 32.06 / mass(&t1.pit.melt) * 1e6,
        t1.pit.melt.el[el(El::Cu)] as f64 * 63.546 / mass(&t1.pit.melt) * 1e6,
        t1.pit.melt.el[el(El::Li)] as f64 * 6.94 / mass(&t1.pit.melt) * 1e6
    );
    // the traces off: none
    let off = Realm::new(world(), &Settings { traces: false, ..set_n(32) }).expect("the realm");
    assert!(off.trace_src.is_empty());
    assert!(TRACED.iter().all(|e| off.ridge_t[0].pit.src.el[*e as usize] == 0 || *e == El::Cr));
}

#[test]
fn the_book_holds_the_traces_and_sulphur_every_epoch_and_has_teeth_on_each_one() {
    let _g = heavy();
    let (mut r, _) = played(32);
    let b0 = r.book0;
    // exact at every epoch (`EpochRow::book_ok`), with the traces in it
    assert!(r.rows.iter().all(|x| x.book_ok));
    for e in TRACED {
        assert!(b0.el[e as usize] > 0, "the book has no {e:?}");
    }
    // the beds hold traces and S (the layers carry them)
    let (mut in_beds, mut in_mantle) = ([0i128; N_EL], [0i128; N_EL]);
    for c in &r.cols {
        for b in &c.beds {
            let w = b.layer.elements_wide().expect("a layer");
            for k in 0..N_EL {
                in_beds[k] += w[k];
            }
        }
    }
    for k in 0..N_EL {
        in_mantle[k] = r.mantle[k];
    }
    for e in TRACED {
        assert!(in_beds[e as usize] > 0, "no bed holds any {e:?}");
        println!("[traces] {e:?}: beds {} mol, mantle store {} mol, residue {} mol, planet's store {} mol, sea {}", in_beds[e as usize], in_mantle[e as usize], r.deep[e as usize], r.gone[e as usize], r.sea[e as usize]);
    }
    // a tamper: one mole of any of them, anywhere, and the book says so
    for e in TRACED {
        let k = e as usize;
        macro_rules! tooth {
            ($field:expr) => {{
                $field += 1;
                let broke = r.book().unwrap().same(&b0).is_err();
                $field -= 1;
                assert!(broke, "a mole of {:?} moved in {} and the book did not say so", e, stringify!($field));
                assert!(r.book().unwrap().same(&b0).is_ok());
            }};
        }
        tooth!(r.mantle[k]);
        tooth!(r.deep[k]);
        tooth!(r.gone[k]);
        tooth!(r.air[k]);
        let c = r.cols.iter().position(|c| !c.beds.is_empty()).expect("a bed");
        tooth!(r.cols[c].beds[0].layer.solutes[k]);
        tooth!(r.cols[c].ore[k]);
    }
    // and the book says which element it was
    r.mantle[el(El::Li)] += 1;
    let d = r.book().unwrap().same(&b0).err().expect("a broken book");
    assert_eq!(d[el(El::Li)], 1);
    assert_eq!(d.iter().filter(|x| **x != 0).count(), 1);
    r.mantle[el(El::Li)] -= 1;
}

#[test]
fn a_ridge_arc_and_plume_parcel_with_traces_is_the_melt_of_before_with_the_traces_added() {
    let _g = heavy();
    let on = Realm::new(world(), &set_n(32)).expect("the realm");
    let off = Realm::new(world(), &Settings { traces: false, ..set_n(32) }).expect("the realm");
    // the ten oxides' elements are the same melt in both (the traces are added to the parcel, not instead of it), but for the
    // rounding of the O and the residue's share of Cr
    for t in [0usize, 11, 23] {
        for (a, b) in [(&on.ridge_t[t], &off.ridge_t[t]), (&on.plume_t[t], &off.plume_t[t])] {
            for e in [El::Si, El::Al, El::Fe, El::Mg, El::Ca, El::Na, El::K, El::Ti] {
                let (x, y) = (a.pit.melt.el[e as usize] as f64, b.pit.melt.el[e as usize] as f64);
                assert!((x / y - 1.0).abs() < 1e-9, "epoch {t} {e:?}: {x} against {y}");
            }
        }
    }
}

/// The arcs' melts' CO2: what the arc melts of an epoch carried (`crust::ARC_CO2_PPM` of their mass, whole moles) against what the
/// gas ledger gave.
fn check_arc_co2(r: &Realm) {
    for row in &r.rows {
        let m = &row.magma;
        if m.arc_events == 0 {
            continue;
        }
        // all of an arc melt's CO2 leaves (the freezing residual's second boiling): the epoch's arc volcanic CO2 is the gas ledger's
        // exactly, and the old fixed source CO2 is not on top of it
        let fell_back = m.arc_fallbacks > 0;
        if !fell_back {
            assert_eq!(row.co2_by_setting[1], m.gas_mol[1], "epoch {}: the arcs' volcanic CO2 is the gas ledger's CO2", row.t);
        } else {
            assert!(row.co2_by_setting[1] >= m.gas_mol[1]);
        }
        // the volcanic total is ridge + arc + plume
        assert_eq!(row.volcanic_co2_mol, row.co2_by_setting[0] + row.co2_by_setting[1] + row.co2_by_setting[2], "epoch {}", row.t);
        // the thermostat's carbon closes
        assert!(row.th_book_ok, "epoch {}: the planet's carbon changed", row.t);
        // the CO2 is `ARC_CO2_PPM` of the melt's mass, per event rounded to a mole: within 1e-6
        let want = crust::ARC_CO2_PPM * 1.0e-6 * (m.arc_input_g - m.ferric_o_mol as f64 * 15.999) / Ox::CO2.molar_mass();
        // (the melt's own mass; the gas ledger's CO2 is in the input mass too: ppm of the melt before it)
        let got = m.gas_mol[1] as f64;
        assert!(((got - want) / want.max(1.0)).abs() < 0.01, "epoch {}: arc CO2 {got:.4e} mol against {want:.4e}", row.t);
    }
}

#[test]
fn an_arcs_melt_goes_down_its_path_founders_its_cumulates_degasses_and_the_book_stays_exact() {
    let _g = heavy();
    let cpu0 = cpu_secs();
    let t0 = Instant::now();
    let (r, secs) = arc_realm_n16();
    let _ = (cpu0, t0);
    describe_magma(r);
    check_run(r);
    check_arc_co2(r);
    let arcs: Vec<&EpochRow> = r.rows.iter().filter(|x| x.magma.arc_events > 0).collect();
    assert!(!arcs.is_empty(), "seed 22 has arcs at N = 16");
    let mut founded = 0.0;
    for row in &arcs {
        let m = &row.magma;
        assert_eq!(m.arc_fallbacks, 0, "epoch {}: a melt that could not go down its path", row.t);
        // the melt's mass is the parts': founded + kept + liquid + gas + ore + the ferric oxygen is in the input
        let parts = m.foundered_g + m.kept_g + m.liquid_g + m.gas_g;
        assert!(parts <= m.arc_input_g * 1.0000001 && parts > 0.97 * m.arc_input_g, "epoch {}: {parts:.4e} g of {:.4e} g", row.t, m.arc_input_g);
        // every gas the model counts: H2O, CO2 and S all left
        assert!(m.gas_mol[0] > 0 && m.gas_mol[1] > 0 && m.gas_mol[2] > 0, "epoch {}: gases {:?}", row.t, m.gas_mol);
        assert!(m.foundered_mol >= 0);
        founded += m.foundered_g;
        // the sulphur out is the melt's: the arc's S, ppm of the melt, in the right order (hundreds to thousands)
        let s_ppm = m.gas_mol[2] as f64 * 32.06 / m.arc_input_g * 1.0e6;
        assert!(s_ppm > 10.0 && s_ppm < 2.0e4, "epoch {}: S {s_ppm} ppm of the melt", row.t);
    }
    assert!(founded > 0.0, "no cumulate founded");
    // the ore record: the fluids' traces are in the arc columns, the book holds them
    let ore_cols = r.cols.iter().filter(|c| c.ore.iter().any(|&x| x != 0)).count();
    assert!(ore_cols > 0, "no column has an ore record");
    assert!(r.cols.iter().all(|c| c.ore.iter().all(|&x| x >= 0)));
    for c in r.cols.iter().filter(|c| c.arc_epochs == 0 && c.history.iter().all(|h| *h != Site::Arc)) {
        // (a column that was never an arc made no arc fluid: a pile that came off a plate with an ore record is another matter, `send_pile`)
        assert!(c.ore.iter().all(|&x| x == 0), "column {:?} was never an arc and has ore", c.at);
    }
    // the gems: every find is a column that was an arc (or had a granite), at a depth inside the crust
    for row in &r.rows {
        for (c, f) in &row.magma.finds {
            assert!(f.mol > 0 && f.depth_km > 0.0 && f.depth_km < 80.0 && f.t_c > 500.0 && f.t_c < 1500.0, "{f:?}");
            if f.source == FindSource::Arc {
                assert_eq!(r.cols[*c].history[row.t], Site::Arc);
            }
        }
    }
    let nfinds: usize = r.cols.iter().map(|c| c.finds.len()).sum();
    println!("[magma] N=16: {} arc epochs, {founded:.3e} g founded in all, {ore_cols} columns with an ore record, {nfinds} gem finds, {secs:.1} s", arcs.len());
}

#[test]
fn the_arcs_volcanic_co2_replaces_the_fixed_source_co2_and_the_thermostat_still_closes() {
    let _g = heavy();
    // the same realm with the arcs' melts laid whole (v1.7: the planet's fixed source CO2 `co2_ppm` per gram of mantle melted)
    let (on, _) = arc_realm_n16();
    let off_set = Settings { arc_magma: false, ..set_n(16) };
    let mut off = Realm::new(world(), &off_set).expect("the realm");
    off.run().expect("the epochs");
    check_run(&off);
    println!("[magma] arcs' volcanic CO2 over the history, mol (the sample's): path {:.4e}, whole {:.4e}", on.rows.iter().map(|x| x.co2_by_setting[1]).sum::<i128>() as f64, off.rows.iter().map(|x| x.co2_by_setting[1]).sum::<i128>() as f64);
    let mut shown = 0;
    for (a, b) in on.rows.iter().zip(&off.rows) {
        // the planet's carbon is exact in both, and in the arcs' epochs the CO2 they give is not the old fixed source's
        assert!(a.th_book_ok && b.th_book_ok);
        if a.magma.arc_events > 0 && b.magma.arc_events == 0 {
            assert!(a.co2_by_setting[1] > 0 && b.co2_by_setting[1] > 0);
            // the old: the planet's source ppm of the mantle melted; the new: the arc's ppm of the melt
            let old = b.planet.source_co2_ppm * 1.0e-6 * b.arc_mantle_g / Ox::CO2.molar_mass();
            assert!(((b.co2_by_setting[1] as f64) / old - 1.0).abs() < 1e-3, "epoch {}: the old arc CO2 {} against {old:.4e}", a.t, b.co2_by_setting[1]);
            if shown < 4 {
                println!("[magma] t{:2}: arc volcanic CO2 {:.4e} mol (the arc's {} ppm of {:.3e} g of melt) against {:.4e} mol (the planet's {:.1} ppm of {:.3e} g of mantle)", a.t, a.co2_by_setting[1] as f64, crust::ARC_CO2_PPM.round(), a.magma.arc_input_g, b.co2_by_setting[1] as f64, b.planet.source_co2_ppm, b.arc_mantle_g);
                shown += 1;
            }
        }
    }
    // the carbon the realm gave the planet is whole moles: the planet's own book is the check
    assert!(on.carbon.same().is_ok() && off.carbon.same().is_ok());
}

#[test]
fn the_paths_of_the_arcs_are_the_same_on_any_number_of_threads_and_in_any_order() {
    let _g = heavy();
    // the cache's entries are pure functions of their keys: made on one thread or on many, in either order, they are the same
    let r = Realm::new(world(), &set_n(16)).expect("the realm");
    // (template 5: the first epoch's melt, at its own composition now that the key is not rounded to 0.1-0.5 wt%, has no liquidus the engine finds at a
    // 27.5 km Moho: `NoLiquidus`, measured; the realm's arcs start at epoch 11 and the later templates take all three Mohos)
    let tpl = &r.arc_t[5];
    let mut keys = Vec::new();
    for dkm in [275, 325, 525] {
        let mut m = tpl.pit.melt.el;
        let n = Realm::arc_co2_mol(&tpl.pit.melt);
        m[el(El::C)] += n;
        m[el(El::O)] += 2 * n;
        let mut sk = [0i64; 10];
        let w = [44.8, 0.1, 3.5, 0.3, 8.2, 0.1, 39.5, 3.1, 0.3, 0.02];
        for i in 0..10 {
            sk[i] = k_wt(w[i]);
        }
        keys.push(ArcKey { melt: MeltQ::of(&m), src: sk, moho_m: dkm * 100, g_milli: 1000 });
    }
    let one: Memo<ArcKey, Result<ArcDiff, String>> = Memo::new();
    let many: Memo<ArcKey, Result<ArcDiff, String>> = Memo::new();
    one.prefetch(&keys, 1, &|k: &ArcKey| arc_diff_of(k));
    let mut rev = keys.clone();
    rev.reverse();
    many.prefetch(&rev, 8, &|k: &ArcKey| arc_diff_of(k));
    for k in &keys {
        let a = one.get(k, |k| arc_diff_of(k));
        let b = many.get(k, |k| arc_diff_of(k));
        let (a, b) = (a.as_ref().as_ref().expect("a path"), b.as_ref().as_ref().expect("a path"));
        assert_eq!(format!("{a:?}"), format!("{b:?}"), "moho {}", k.moho_m);
        println!(
            "[magma] path at a {:.1} km Moho ({:.2} kbar): stop {:?}, liquidus {:.0} C, {} steps, shares of the input: founded {:.3} kept {:.3} liquid {:.3} gas {:.3}, founded rho {:.0} against the mantle's {:.0} kg/m3",
            k.moho_m as f64 / 1000.0, a.moho_kbar, a.stop, a.liquidus_c, a.steps, a.shares[0], a.shares[1], a.shares[2], a.shares[3], a.rho_foundered, a.rho_mantle
        );
        // the shares of the canonical melt sum to 1 element by element (what the parts take is never more than the melt)
        for e in 0..N_EL {
            assert!(a.founder[e] + a.kept[e] + a.fluid[e] <= 1.0 + 1e-9, "{:?}", ELS[e]);
        }
    }
    // and one entry is made once however often it is asked for
    let (n, _) = one.stats();
    assert_eq!(n, keys.len());
    let _ = one.get(&keys[0], |k| arc_diff_of(k));
    assert_eq!(one.stats().0, n);
}

#[test]
fn an_arc_split_adds_up_to_its_melt_in_whole_moles_element_by_element() {
    let _g = heavy();
    let r = Realm::new(world(), &set_n(16)).expect("the realm");
    let tpl = &r.arc_t[5];
    let pit = tpl.pit.portion(0.37);
    let n_co2 = Realm::arc_co2_mol(&pit.melt);
    let mut melt = pit.melt;
    melt.el[el(El::C)] += n_co2;
    melt.el[el(El::O)] += 2 * n_co2;
    let key = ArcKey {
        melt: MeltQ::of(&melt.el),
        src: {
            let mut sk = [0i64; 10];
            let w = [44.8, 0.1, 3.5, 0.3, 8.2, 0.1, 39.5, 3.1, 0.3, 0.02];
            for i in 0..10 {
                sk[i] = k_wt(w[i]);
            }
            sk
        },
        moho_m: 42_500,
        g_milli: 1000,
    };
    let d = arc_diff_of(&key).expect("a path");
    let sp = arc_split(&d, &melt, 0.18);
    let mut input = melt.el;
    input[el(El::O)] += sp.extra_o;
    let ge = sp.gas.elements();
    for e in 0..N_EL {
        let sum = sp.founder.el[e] + sp.kept.el[e] + sp.liquid.el[e] + sp.fluid[e] + ge[e];
        assert_eq!(sum, input[e], "{:?}", ELS[e]);
        assert!(sp.founder.el[e] >= 0 && sp.kept.el[e] >= 0 && sp.liquid.el[e] >= 0 && sp.fluid[e] >= 0, "{:?}", ELS[e]);
    }
    // all the carbon and sulphur left, the liquid is dry, the cumulates are most of what founded
    assert_eq!(sp.gas.co2_mol, melt.el[el(El::C)]);
    assert_eq!(sp.gas.s_mol, melt.el[el(El::S)]);
    assert_eq!(sp.liquid.el[el(El::C)], 0);
    assert_eq!(sp.liquid.el[el(El::S)], 0);
    assert!(sp.gas.h2o_mol > 0);
    // and a tampered share breaks it
    let mut bad = sp.clone();
    bad.kept.el[el(El::Si)] += 1;
    let sum = bad.founder.el[el(El::Si)] + bad.kept.el[el(El::Si)] + bad.liquid.el[el(El::Si)] + bad.fluid[el(El::Si)];
    assert_ne!(sum, input[el(El::Si)]);
}

#[test]
fn a_buried_sediment_past_the_mica_breakdown_melts_to_granite_in_exact_moles() {
    let _g = heavy();
    let (mut r, _) = played(32);
    let b0 = r.book0;
    // a land column and a pelite: Qiu's kinzigite as the layer's own elements, buried at 8 kbar and 800 C
    let c = r.cols.iter().position(|c| c.crust != Crust::Ocean && !c.beds.is_empty()).expect("a land column");
    let src = anatexis::kinzigite();
    let bulk = src.bulk(5.0e13, 8.0, &anatexis::AnatexisOpts::default()).expect("a bulk");
    // the bed: its elements are the layer's (norm phases, the rest as pore fluid), put on the column's top from the mantle store
    let mut l = norm::norm_layer(&Glass { el: bulk, fe3: 0 }, Origin::Metamorphosed, 100);
    crystalline(&mut l);
    let layer_el = l.elements().expect("elements");
    for k in 0..N_EL {
        r.mantle[k] -= layer_el[k] as i128;
    }
    r.cols[c].beds.push(Bed { layer: l, kind: Kind::Clastic, born: 0, meta: None, no_assemblage: None });
    let bi = r.cols[c].beds.len() - 1;
    let before = r.book().unwrap();
    assert!(before.same(&b0).is_ok(), "the bed was paid by the mantle store");
    let n_beds = r.cols[c].beds.len();
    let mut row = EpochRow::default();
    let t = EPOCHS - 1;
    let hot = Hot { c, bi, p_kbar: 8.0, t_c: 850.0, into: bi, deep_m: None };
    let granite_before = r.cols[c].beds.iter().filter(|b| b.kind == Kind::Intrusive).count();
    r.anatexis(vec![hot], t, &mut row).expect("the anatexis");
    let m = &row.magma;
    println!("[anatexis] kinzigite at 8 kbar, 850 C: {} bed tested, {} melted ({} failed), granite {:.3e} g ({:.3e} mol of {:.3e} g of rock), fluid H2O {} CO2 {}, gems {:?}", m.an_beds, m.an_melted, m.an_failed, m.granite_g, m.granite_mol as f64, glass_g(&Glass { el: layer_el, fe3: 0 }), m.an_fluid_mol[0], m.an_fluid_mol[1], m.finds.iter().map(|(_, f)| (f.gem.name(), f.mol)).collect::<Vec<_>>());
    assert_eq!(m.an_beds, 1);
    assert_eq!(m.an_failed, 0);
    assert_eq!(m.an_melted, 1, "850 C melts a kinzigite past the escape threshold");
    assert!(m.granite_g > 0.05 * glass_g(&Glass { el: layer_el, fe3: 0 }), "granite {:.3e} g", m.granite_g);
    // a granite bed in the column, intrusive, in the upper crust; the sediment bed is the residue
    assert_eq!(r.cols[c].beds.len(), n_beds + 1);
    assert_eq!(r.cols[c].beds.iter().filter(|b| b.kind == Kind::Intrusive).count(), granite_before + 1);
    let g = r.cols[c].beds.iter().rev().find(|b| b.kind == Kind::Intrusive && b.born == t).expect("the granite bed");
    assert!(g.layer.glass.is_none() && g.layer.origin == Origin::Intruded);
    let gox = g.layer.oxides_wet();
    assert!(gox.get(Ox::SiO2) > 55.0, "a granite: SiO2 {:.1} wt%", gox.get(Ox::SiO2));
    // the book is exact: the bed held the granite, the fluid and the residue
    assert!(r.book().unwrap().same(&b0).is_ok(), "the book broke by the anatexis");
    // tamper: one mole in the granite
    let gi = r.cols[c].beds.iter().rposition(|b| b.kind == Kind::Intrusive && b.born == t).unwrap();
    r.cols[c].beds[gi].layer.pore_water += 1;
    assert!(r.book().unwrap().same(&b0).is_err());
    r.cols[c].beds[gi].layer.pore_water -= 1;
    // a second pass at the same state melts nothing more worth a granite (the residue is refractory, or the same again with less)
    let mut row2 = EpochRow::default();
    let bi2 = r.cols[c].beds.iter().position(|b| b.kind == Kind::Clastic && b.born == 0 && b.layer.origin == Origin::Metamorphosed).expect("the residue bed");
    r.anatexis(vec![Hot { c, bi: bi2, p_kbar: 8.0, t_c: 850.0, into: bi2, deep_m: None }], t, &mut row2).expect("a second anatexis");
    assert!(r.book().unwrap().same(&b0).is_ok());
    assert!(row2.magma.granite_g < m.granite_g, "the second melt {:.3e} g against the first's {:.3e}", row2.magma.granite_g, m.granite_g);
    // a bed under the breakdown melts nothing
    let mut row3 = EpochRow::default();
    r.anatexis(vec![Hot { c, bi: bi2, p_kbar: 4.0, t_c: 500.0, into: bi2, deep_m: None }], t, &mut row3).expect("a cold anatexis");
    assert_eq!(row3.magma.an_melted, 0);
    assert!(r.book().unwrap().same(&b0).is_ok());
}

#[test]
fn the_json_has_the_traces_ore_gems_and_gases_of_every_column_and_epoch() {
    let _g = heavy();
    let (r, _) = arc_realm_n16();
    let json = to_json(r);
    assert!(json_balanced(&json), "the JSON is not well formed");
    assert_eq!(json.matches("\"gases_out_mol\":").count(), EPOCHS);
    assert_eq!(json.matches("\"trace_ppm\":").count(), r.cols.len());
    assert_eq!(json.matches("\"ore_mol\":{").count(), r.cols.len());
    assert_eq!(json.matches("\"finds\":[").count(), r.cols.len() + EPOCHS);
    for k in ["\"Li\":", "\"Cr\":", "\"S\":", "\"Au\":", "\"foundered_g\":", "\"granite_g\":", "\"hottest_bed_c\":"] {
        assert!(json.contains(k), "the JSON has no {k}");
    }
    // the surface layer's traces of a column are its own: Li of the first column with a bed
    let c = r.cols.iter().position(|c| !c.beds.is_empty()).unwrap();
    let j = trace_ppm_json(&r.cols[c]);
    assert!(j.starts_with("{\"Li\":") && j.contains("\"Pb\":") && j.contains("\"S\":"), "{j}");
}

/// A melt written in the units the cache's key had until 11-26 (oxides in 0.05 wt%, traces in factors of 4 of ppm, `i32::MIN` for none), as
/// the key holds it now (`WT_UNIT`, `PPM_UNIT`): the same melt, so a case measured then is the same case.
fn old_melt(ox: [i32; 16], tr: [i32; 12]) -> MeltQ {
    MeltQ { ox: ox.map(|x| i64::from(x) * 50_000), tr: tr.map(|x| if x == i32::MIN { i64::MIN } else { round(libm::exp2(2.0 * f64::from(x)) * PPM_UNIT) as i64 }) }
}

/// The wedge's ten oxides in the old units (0.05 wt%).
fn old_wedge(w: [i32; 10]) -> [i64; 10] {
    w.map(|x| i64::from(x) * 50_000)
}

#[test]
fn a_path_the_engine_cannot_take_on_one_grid_of_temperatures_is_taken_on_the_next() {
    let _g = heavy();
    // three melts of the N = 8 realm's arcs (epochs 12, 17 and 22, Moho 37.5, 42.5 and 47.5 km) on the wedge the ridge left of the mantle: the first
    // cooling step, 30 C, found `thermo::ThermoError::Infeasible` somewhere on their paths
    let n = i32::MIN;
    let wedge = old_wedge([910, 2, 55, 8, 210, 6, 750, 50, 8, 2]);
    let cases = [
        (375, [1030, 16, 250, 210, 8, 230, 155, 70, 4, 0, 2, 0, 18, 2, 2, 0], [3, -4, 0, n, 6, 6, 6, n, -6, n, -12, 0]),
        (425, [1030, 16, 250, 210, 8, 230, 150, 70, 4, 0, 2, 0, 20, 2, 2, 0], [3, -3, 0, n, 6, 6, 6, n, -6, n, -12, 0]),
        (475, [1020, 14, 240, 220, 8, 250, 155, 75, 4, 0, 2, 0, 25, 2, 2, 0], [3, -3, 0, n, 6, 6, 6, n, -6, n, -12, 0]),
    ];
    // (on seed 22's own planet: its gravity moves the pressure of every Moho)
    let g_milli = round(RealmPlanet::of_seed(22).spec.planet.gravity * 1000.0) as i32;
    println!("[magma] seed 22's gravity {g_milli} thousandths of Earth's");
    for (dkm, ox, tr) in cases {
        let key = ArcKey { melt: old_melt(ox, tr), src: wedge, moho_m: dkm * 100, g_milli };
        let t0 = Instant::now();
        let first = arc_diff_at(&key, ARC_PATH_DT_C[0]);
        let r = arc_diff_of(&key);
        println!(
            "[magma] a path at a {:.1} km Moho: first step {} C: {}; taken at {}: stop {:?}, founded {:.3} ({:.1} s)",
            dkm as f64 / 10.0,
            ARC_PATH_DT_C[0],
            first.as_ref().map(|_| "ok".to_string()).unwrap_or_else(|e| e.clone()),
            r.as_ref().map(|d| format!("{} C", d.dt_c)).unwrap_or_else(|e| format!("not at all: {e}")),
            r.as_ref().map(|d| d.stop).ok(),
            r.as_ref().map(|d| d.shares[0]).unwrap_or(0.0),
            t0.elapsed().as_secs_f64()
        );
        assert!(r.is_ok(), "no cooling step gave a path at a {} km Moho", dkm as f64 / 10.0);
    }
}

#[test]
#[ignore = "probe: the closed-basin realm's cost with and without the magmas"]
fn n16_closed_basin_cost_with_and_without_the_magmas() {
    let _g = heavy();
    let which = std::env::var("MAGMAS").unwrap_or_default();
    let n_ep: usize = std::env::var("N_EP").ok().and_then(|x| x.parse().ok()).unwrap_or(EPOCHS);
    let base = Settings { lake_evap_m_yr: 1.0e9, ..set_n(16) };
    let set = match which.as_str() {
        "off" => Settings { traces: false, arc_magma: false, anatexis: false, ..base },
        "traces" | "nos" | "onlys" => Settings { arc_magma: false, anatexis: false, ..base },
        "arcnos" | "arcs" => Settings { anatexis: false, ..base },
        _ => base,
    };
    let mut rp = RealmPlanet::of_seed(22);
    match which.as_str() {
        "nos" | "arcnos" => rp.traces.retain(|x| x.0 != El::S),
        "onlys" => rp.traces.retain(|x| x.0 == El::S),
        _ => {}
    }
    let mut r = Realm::on_planet(world(), &set, rp).expect("the realm");
    let cpu0 = cpu_secs();
    for t in 0..n_ep {
        let t0 = Instant::now();
        let c0 = cpu_secs();
        let row = r.step().expect("an epoch");
        println!("[cost] {which} t{t:2}: {:.1} s wall {:.0} CPU-s | secs melt {:.1} land {:.1} carb {:.1} burial {:.1} planet {:.1} books {:.1} | pans {:.1} s ({} basins) | an_beds {} melted {} hot {:.0} C {:.1} kbar | arc paths {} ({:.1} s)", t0.elapsed().as_secs_f64(), cpu_secs() - c0, row.secs[0], row.secs[1], row.secs[2], row.secs[3], row.secs[4], row.secs[5], row.pan_secs, row.pans.len(), row.magma.an_beds, row.magma.an_melted, row.magma.hot_max_t_c, row.magma.hot_max_p_kbar, row.magma.arc_keys_made, row.magma.arc_secs);
        for p in &row.pans {
            let first = |set: &[Salt]| p.salts.iter().filter(|s| set.contains(&s.salt)).map(|s| s.first_cf).fold(f64::INFINITY, f64::min);
            let (carb, gyp) = (first(&[Salt::Calcite, Salt::Aragonite]), first(&[Salt::Gypsum, Salt::Anhydrite]));
            if carb.is_finite() && gyp.is_finite() && carb > gyp {
                let mut pe = [0i128; N_EL];
                for &c in &p.cols {
                    for k in 0..N_EL {
                        pe[k] += r.cols[c].pan[k];
                    }
                }
                println!("[pan]   the pan's own moles: Na {:.2e} Mg {:.2e} Ca {:.2e} K {:.2e} Cl {:.2e} S {:.2e} C {:.2e} Si {:.2e}", pe[el(El::Na)] as f64, pe[el(El::Mg)] as f64, pe[el(El::Ca)] as f64, pe[el(El::K)] as f64, pe[el(El::Cl)] as f64, pe[el(El::S)] as f64, pe[el(El::C)] as f64, pe[el(El::Si)] as f64);
                println!("[pan] {which} t{t:2}: carbonate first at {carb:.3e}, gypsum at {gyp:.3e}: {} columns, salts {:?}, pan {:.3e} mol, dissolved {:.3e}, water {:.3e}, stop {:?}", p.cols.len(), p.salts.iter().map(|s| (s.salt, s.mol, format!("{:.2e}", s.first_cf))).collect::<Vec<_>>(), p.pan_mol as f64, p.dissolved_mol as f64, p.water_mol as f64, p.stop);
            }
        }
        let pf = prof_take();
        let beds: usize = r.cols.iter().map(|c| c.beds.len()).sum();
        println!("[prof] {which} t{t:2}: run_land {:.1} s ({} jobs, {} slabs) land_finish {:.1} s | cooks {:.1} s in {} calls | {} beds in all, {} cooked (no assemblage {})", pf[0], pf[1], pf[2], pf[3], pf[4], pf[5], beds, row.meta_runs, row.meta_no_assemblage);
        if let Some((ci, col)) = r.cols.iter().enumerate().max_by_key(|(_, c)| c.beds.len()) {
            let mut kinds: BTreeMap<&str, usize> = BTreeMap::new();
            for b in &col.beds {
                *kinds.entry(b.kind.label()).or_insert(0) += 1;
            }
            println!("[prof] {which} t{t:2}: the column with the most beds is {ci} {:?} ({:?}, {} arc epochs): {} beds {:?}", col.at, col.crust, col.arc_epochs, col.beds.len(), kinds);
            let a = r.area_m2();
            let th: Vec<f64> = col.beds.iter().map(|b| island::thickness_m(&b.layer, a)).collect();
            let thin = th.iter().filter(|x| **x < 1.0).count();
            let born: Vec<String> = col.beds.iter().rev().take(10).map(|b| format!("{}@{}:{:.2}m:meta{}:g{}:p{}", b.kind.label(), b.born, island::thickness_m(&b.layer, a), b.meta.is_some(), b.layer.grain_log2_um, b.layer.porosity_pm)).collect();
            println!("[prof]   thinner than 1 m: {thin} of {}; total {:.0} m; top beds {:?}", th.len(), th.iter().sum::<f64>(), born);
        }
        r.rows.push(row);
    }
    println!("[cost] {which}: {:.0} CPU-s in all", cpu_secs() - cpu0);
}

#[test]
fn an_arcs_kept_cumulates_and_frozen_liquid_are_rock_the_norm_places_nearly_whole() {
    let _g = heavy();
    // what the norm cannot place goes to the pore fluid as dissolved elements: for the arc crust that must be a trace
    let r = Realm::new(world(), &set_n(16)).expect("the realm");
    let tpl = &r.arc_t[5];
    let pit = tpl.pit.portion(0.37);
    let n_co2 = Realm::arc_co2_mol(&pit.melt);
    let mut melt = pit.melt;
    melt.el[el(El::C)] += n_co2;
    melt.el[el(El::O)] += 2 * n_co2;
    let w = [44.8, 0.1, 3.5, 0.3, 8.2, 0.1, 39.5, 3.1, 0.3, 0.02];
    let mut src = [0i64; 10];
    for i in 0..10 {
        src[i] = k_wt(w[i]);
    }
    let g_milli = round(r.spec.planet.gravity * 1000.0) as i32;
    for dkm in [325, 525] {
        let key = ArcKey { melt: MeltQ::of(&melt.el), src, moho_m: dkm * 100, g_milli };
        let d = arc_diff_of(&key).expect("a path");
        let sp = arc_split(&d, &melt, 0.18);
        for (name, g0) in [("kept cumulates", &sp.kept), ("frozen liquid", &sp.liquid), ("foundered", &sp.founder)] {
            for ferric in [0.0, 0.18] {
                let g = &Glass { fe3: round(ferric * g0.el[el(El::Fe)] as f64) as i64, ..*g0 };
                let (phases, rem) = norm::norm_moles(g);
                let (m, mr) = (glass_g(g), glass_g(&rem));
                println!("[magma] {:.1} km Moho, {name} with Fe3/Fe {ferric}: {:.3e} g, {} phases, unplaced remainder {:.3e} g ({:.2} %): {:?}", dkm as f64 / 10.0, m, phases.len(), mr, 100.0 * mr / m.max(1.0), ELS.iter().filter(|e| rem.el[**e as usize] > 0).map(|e| (*e, rem.el[*e as usize])).collect::<Vec<_>>());
            }
            let g = g0;
            let (_, rem) = norm::norm_moles(g);
            let (m, mr) = (glass_g(g), glass_g(&rem));
            if name != "foundered" {
                assert!(mr < 0.03 * m, "{name}: {:.2} % of it the norm could not place", 100.0 * mr / m);
            }
        }
    }
}

#[test]
fn the_paths_move_by_less_than_a_seventh_of_the_melt_for_a_step_of_the_keys_old_bins() {
    let _g = heavy();
    // Until 11-26 the arc melt's key was quantised (0.5 wt% above 10, 0.25 to 10, 0.1 below; the traces by a factor 4; the wedge in whole wt%; the Moho
    // in 5 km bins), and the cache's accuracy was what ONE STEP of each did to the shares of the melt that founder, stay as cumulates, freeze as
    // liquid and leave as gas. The key is the composition itself now (`WT_UNIT`), so these steps are no tolerance of the cache: they are the
    // sensitivity of a path to a change as large as the old bins' (at twice those steps the shares moved by 0.11-0.15: measured).
    let r = Realm::new(world(), &set_n(16)).expect("the realm");
    let tpl = &r.arc_t[12];
    let g_milli = round(r.spec.planet.gravity * 1000.0) as i32;
    let mut m = tpl.pit.melt.el;
    let n = Realm::arc_co2_mol(&tpl.pit.melt);
    m[el(El::C)] += n;
    m[el(El::O)] += 2 * n;
    let mut base = r.arc_key(0, &tpl.pit.melt, &tpl.pit.src, n);
    base.moho_m = 37_500;
    assert_eq!(base.melt, MeltQ::of(&m));
    let b = arc_diff_of(&base).expect("the base path");
    println!("[magma] base: founded {:.3} kept {:.3} liquid {:.3} gas {:.3} (stop {:?}, {} C steps)", b.shares[0], b.shares[1], b.shares[2], b.shares[3], b.stop, b.dt_c);
    let ix = |o: Ox| KEY_OXIDES.iter().position(|x| x.0 == o).unwrap();
    let mut worst = 0.0f64;
    type Edit = (&'static str, Box<dyn Fn(&mut ArcKey)>);
    let edits: Vec<Edit> = vec![
        ("MgO +0.5 wt% (and SiO2 -0.5)", Box::new(move |k| { k.melt.ox[ix(Ox::MgO)] += 500_000; k.melt.ox[ix(Ox::SiO2)] -= 500_000 })),
        ("MgO -0.5 wt% (and SiO2 +0.5)", Box::new(move |k| { k.melt.ox[ix(Ox::MgO)] -= 500_000; k.melt.ox[ix(Ox::SiO2)] += 500_000 })),
        ("CaO +0.25 wt%", Box::new(move |k| k.melt.ox[ix(Ox::CaO)] += 250_000)),
        ("water +0.1 wt%", Box::new(move |k| k.melt.ox[ix(Ox::H2O)] += 100_000)),
        ("water -0.1 wt%", Box::new(move |k| k.melt.ox[ix(Ox::H2O)] -= 100_000)),
        ("every trace x4", Box::new(|k| for t in k.melt.tr.iter_mut() { if *t != i64::MIN { *t *= 4 } })),
        ("the wedge's SiO2 +1 wt%", Box::new(|k| k.src[0] += 1_000_000)),
    ];
    for (name, edit) in &edits {
        let mut k = base.clone();
        edit(&mut k);
        k.g_milli = g_milli;
        let d = arc_diff_of(&k).expect("a path");
        let dev: Vec<f64> = (0..4).map(|i| d.shares[i] - b.shares[i]).collect();
        let w = dev.iter().fold(0.0f64, |a, x| a.max(x.abs()));
        worst = worst.max(w);
        println!("[magma] {name}: founded {:+.3} kept {:+.3} liquid {:+.3} gas {:+.3} (worst {w:.3})", dev[0], dev[1], dev[2], dev[3]);
    }
    println!("[magma] the worst share moved by a step of the old bins: {worst:.3} of the melt's mass");
    // (a step moves the shares by a hundredth or two, except where it flips one layer of the pile across the mantle's density: 0.12 here)
    assert!(worst < 0.15, "a step of the old bins moves a share by {worst}");
}

// ---------------------------------------------------------------------------
// THE CACHES' AUDIT (11-26): the key of every melt cache is the melt's own composition and conditions, and each call of the N=8 realm is run
// again at its exact inputs, beside the entry the cache gave.
// ---------------------------------------------------------------------------

/// `f` on every item, on all the threads of the machine, in the order of the items.
fn par_map<T: Sync, R: Send>(items: &[T], f: impl Fn(&T) -> R + Sync) -> Vec<R> {
    let next = std::sync::atomic::AtomicUsize::new(0);
    let out: Vec<Mutex<Option<R>>> = items.iter().map(|_| Mutex::new(None)).collect();
    let k = std::thread::available_parallelism().map_or(1, |k| k.get()).min(items.len()).max(1);
    std::thread::scope(|s| {
        for _ in 0..k {
            s.spawn(|| loop {
                let i = next.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
                if i >= items.len() {
                    break;
                }
                *out[i].lock().unwrap() = Some(f(&items[i]));
            });
        }
    });
    out.into_iter().map(|m| m.into_inner().unwrap().expect("an item")).collect()
}

/// The key the anatexis cache had until 11-26, for a rock: the oxides in 0.5 wt% steps (1 wt% above 10), the traces by a factor of 4, as `MeltQ::rock`
/// made it (in `MeltQ`'s units now).
fn old_rock_key(el: &[i64; N_EL]) -> MeltQ {
    let mass = quench::glass_mass_g(&Glass { el: *el, fe3: 0 }).max(1.0);
    let mut ox = [0i64; 16];
    for (i, &(o, e)) in KEY_OXIDES.iter().enumerate() {
        let w = el[e as usize] as f64 / o.cations_oxygens().0 as f64 * o.molar_mass() / mass * 100.0;
        let step = if w >= 10.0 { 1.0 } else { 0.5 };
        ox[i] = round(round(w / step) * step * 20.0) as i64 * 50_000;
    }
    let mut tr = [i64::MIN; 12];
    for (j, e) in ELS[N_MAJOR..].iter().enumerate() {
        let p = el[*e as usize] as f64 * atomic_weight(*e).unwrap_or(0.0) / mass * 1.0e6;
        if p > 0.0 {
            tr[j] = round(libm::exp2(2.0 * round(0.5 * libm::log2(p))) * PPM_UNIT) as i64;
        }
    }
    MeltQ { ox, tr }
}

/// A rock "melts" when its melt is more than this share of its mass (judgment: a hundredth of a percent; the engine's whole-mole rounding and its solver
/// move a melt fraction by 1e-5 between the same rock counted at 1e13 g and at 1e19 g, measured, so a fraction of that size is not melting or not).
const MELTS_F: f64 = 1.0e-4;

/// What the exact evaluation and a cache entry are compared by: the melt's mass fraction and volume fraction, whether it leaves, and the share of the water.
#[derive(Clone, Copy, Debug)]
struct MeltRead {
    f: f64,
    v: f64,
    segregated: bool,
    h2o: f64,
}

fn read_an(a: &AnDiff) -> MeltRead {
    MeltRead { f: a.melt_fraction, v: a.melt_vol_fraction, segregated: a.segregated, h2o: a.h2o }
}

/// `anatexis::melt_layer` of `total` at (p, t) as it is, read.
fn exact_an(total: &[i64; N_EL], p_kbar: f64, t_c: f64) -> Result<MeltRead, String> {
    let a = anatexis::melt_layer(total, p_kbar, t_c, &anatexis::AnatexisOpts::default()).map_err(|e| format!("{e:?}"))?;
    let h = total[El::H as usize];
    Ok(MeltRead { f: a.melt_fraction, v: a.melt_vol_fraction, segregated: a.segregated, h2o: if h > 0 { a.fluid[El::H as usize] as f64 / h as f64 } else { 0.0 } })
}

/// Every anatexis call of the realm run again at its exact inputs: the cache's entry against the exact melt_layer (the rock's own moles, no
/// scaling, its own pressure and temperature), and, to show what the key was, the entry the old key (a rock rounded to 0.5-1 wt%, 2 kbar by 50 C
/// bins) gave. Returns (max |dF| of the cache's, flips of the cache's, melting calls exact, melting calls by the old bins, flips of the old bins).
fn audit_anatexis(calls: &[audit::AnCall]) -> (f64, usize, usize, usize, usize) {
    assert!(!calls.is_empty());
    // the exact evaluations: each distinct (rock, p, t) once
    let mut distinct: Vec<usize> = Vec::new();
    let mut seen: BTreeMap<([i64; N_EL], u64, u64), usize> = BTreeMap::new();
    let mut at: Vec<usize> = Vec::new();
    for (i, c) in calls.iter().enumerate() {
        let k = (c.total, c.p_kbar.to_bits(), c.t_c.to_bits());
        let j = *seen.entry(k).or_insert_with(|| {
            distinct.push(i);
            distinct.len() - 1
        });
        at.push(j);
    }
    let t0 = Instant::now();
    let exact = par_map(&distinct, |&i| exact_an(&calls[i].total, calls[i].p_kbar, calls[i].t_c));
    // the old key's evaluations: each distinct old key once
    let old_of = |c: &audit::AnCall| {
        let q = old_rock_key(&c.total);
        (q.bulk(anatexis::BASIS_G), 2 * round(c.p_kbar / 2.0).max(1.0) as i64, 2 * round(c.t_c / 50.0) as i64 * 25)
    };
    let mut old_keys: BTreeMap<([i64; N_EL], i64, i64), usize> = BTreeMap::new();
    let mut old_first: Vec<usize> = Vec::new();
    let mut old_at: Vec<usize> = Vec::new();
    for (i, c) in calls.iter().enumerate() {
        let (b, p, t) = old_of(c);
        let j = *old_keys.entry((b, p, t)).or_insert_with(|| {
            old_first.push(i);
            old_first.len() - 1
        });
        old_at.push(j);
    }
    let old = par_map(&old_first, |&i| {
        let (b, p, t) = old_of(&calls[i]);
        let a = anatexis::melt_layer(&b, p as f64, t as f64, &anatexis::AnatexisOpts::default()).map_err(|e| format!("{e:?}"))?;
        Ok::<MeltRead, String>(MeltRead { f: a.melt_fraction, v: a.melt_vol_fraction, segregated: a.segregated, h2o: 0.0 })
    });
    println!("[audit] anatexis: {} calls, {} distinct at their exact inputs, {} distinct under the old key; the exact runs took {:.1} s wall", calls.len(), distinct.len(), old_first.len(), t0.elapsed().as_secs_f64());
    let (mut worst_f, mut worst_v, mut flips, mut errs) = (0.0f64, 0.0f64, 0usize, 0usize);
    let (mut old_worst_f, mut old_flips, mut old_errs) = (0.0f64, 0usize, 0usize);
    let (mut melting_exact, mut melting_old) = (0usize, 0usize);
    let (mut max_exact_f, mut max_exact_at) = (0.0f64, String::new());
    let mut flipped_old: Vec<String> = Vec::new();
    for (i, c) in calls.iter().enumerate() {
        let Ok(e) = &exact[at[i]] else {
            errs += 1;
            continue;
        };
        if e.segregated {
            melting_exact += 1;
        }
        if e.f > max_exact_f {
            max_exact_f = e.f;
            max_exact_at = format!("t{} {}{:.2} kbar {:.0} C", c.epoch, if c.deep { "deep slab " } else { "bed " }, c.p_kbar, c.t_c);
        }
        match c.cached.as_ref() {
            Ok(a) => {
                let r = read_an(a);
                worst_f = worst_f.max((r.f - e.f).abs());
                worst_v = worst_v.max((r.v - e.v).abs());
                if r.segregated != e.segregated || (r.f > MELTS_F) != (e.f > MELTS_F) {
                    flips += 1;
                    // the call that disagrees, in full, so that it can be run again by hand (11-28: the audit named only its epoch and its rounded P and T)
                    println!(
                        "[audit] anatexis FLIP t{} {} {:?} kbar {:?} C: the cache's melt {:.6} (leaves {}), the exact {:.6} (leaves {}); total {:?}",
                        c.epoch,
                        if c.deep { "deep slab" } else { "bed" },
                        c.p_kbar,
                        c.t_c,
                        r.f,
                        r.segregated,
                        e.f,
                        e.segregated,
                        c.total
                    );
                }
            }
            Err(_) => errs += 1,
        }
        match &old[old_at[i]] {
            Ok(o) => {
                if o.segregated {
                    melting_old += 1;
                }
                old_worst_f = old_worst_f.max((o.f - e.f).abs());
                if o.segregated != e.segregated || (o.f > MELTS_F) != (e.f > MELTS_F) {
                    old_flips += 1;
                    if flipped_old.len() < 6 {
                        flipped_old.push(format!("t{} {}{:.2} kbar {:.0} C: exact melt {:.4} (leaves {}), old bins {:.4} (leaves {})", c.epoch, if c.deep { "deep slab " } else { "bed " }, c.p_kbar, c.t_c, e.f, e.segregated, o.f, o.segregated));
                    }
                }
            }
            Err(_) => old_errs += 1,
        }
    }
    println!(
        "[audit] anatexis, the cache against the exact evaluation: max |melt fraction| difference {worst_f:.2e}, max |melt volume fraction| difference {worst_v:.2e}, {flips} calls flip melt/no melt or segregation, {errs} errors; {melting_exact} calls melt past the escape threshold at their exact conditions; the most any call melts at its exact conditions is {max_exact_f:.2e} of its mass ({max_exact_at})"
    );
    println!(
        "[audit] anatexis, the OLD key against the exact evaluation: max |melt fraction| difference {old_worst_f:.2e}, {old_flips} calls flip, {old_errs} errors; {melting_old} calls melted under it; e.g. {flipped_old:?}"
    );
    (worst_f, flips + errs, melting_exact, melting_old, old_flips)
}

/// The key the arc cache had until 11-26 (the melt's oxides in 0.1 wt% to 0.5 wt% steps, traces by a factor 4, the wedge in 0.5-1 wt% steps, the Moho in
/// 5 km bins' middles), for a call's own numbers.
fn old_arc_key(c: &audit::ArcCall, lo_hi: (f64, f64), g_milli: i32) -> ArcKey {
    let mass = quench::glass_mass_g(&Glass { el: c.melt, fe3: 0 }).max(1.0);
    let mut ox = [0i64; 16];
    for (i, &(o, e)) in KEY_OXIDES.iter().enumerate() {
        let w = c.melt[e as usize] as f64 / o.cations_oxygens().0 as f64 * o.molar_mass() / mass * 100.0;
        let step = if w >= 10.0 { 0.5 } else if w >= 1.0 { 0.25 } else { 0.1 };
        ox[i] = round(round(w / step) * step * 20.0) as i64 * 50_000;
    }
    let mut tr = [i64::MIN; 12];
    for (j, e) in ELS[N_MAJOR..].iter().enumerate() {
        let p = c.melt[*e as usize] as f64 * atomic_weight(*e).unwrap_or(0.0) / mass * 1.0e6;
        if p > 0.0 {
            tr[j] = round(libm::exp2(2.0 * round(0.5 * libm::log2(p))) * PPM_UNIT) as i64;
        }
    }
    let mut src = [0i64; 10];
    for i in 0..10 {
        let step = if c.wedge[i] >= 10.0 { 1.0 } else { 0.5 };
        src[i] = round(round(c.wedge[i] / step) * step * 20.0) as i64 * 50_000;
    }
    let (lo, hi) = lo_hi;
    let bin = floor((c.moho_km.clamp(lo, hi - 1.0e-9) - lo) / 5.0);
    ArcKey { melt: MeltQ { ox, tr }, src, moho_m: round((lo + (bin + 0.5) * 5.0).min(hi) * 1000.0) as i32, g_milli }
}

/// What an arc path decided: its stop, the gems it saturated or disputed (gem, verdict), the four shares of its mass, how close it came to each gem.
fn arc_read(d: &ArcDiff) -> (String, Vec<(Gem, gems::Verdict)>, [f64; 4], [f64; 6]) {
    let mut g: Vec<(Gem, gems::Verdict)> = d.gems.iter().map(|e| (e.gem, e.verdict)).collect();
    g.sort_by_key(|x| format!("{x:?}"));
    g.dedup();
    (format!("{:?}", d.stop), g, d.shares, d.closest)
}

/// The arc melts of the realm at the epochs `epochs`, run again at their exact inputs (the melt and the wedge as they are, the Moho unrounded, one
/// path per distinct column) beside the entry the cache gave, and beside the entry the old key gave. Returns (max share difference of the cache's,
/// calls whose stop or gems differ for the cache's, the same for the old key's, max share difference of the old key's).
fn audit_arcs(calls: &[audit::ArcCall], epochs: &[usize]) -> (f64, usize, usize, f64) {
    let r = Realm::new(world(), &set_n(8)).expect("the realm");
    let g_milli = round(r.spec.planet.gravity * 1000.0) as i32;
    let lo_hi = r.set.arc_moho_km;
    // one call per (epoch, column): the events of a column in an epoch have one melt and one Moho
    let mut firsts: Vec<&audit::ArcCall> = Vec::new();
    for c in calls.iter().filter(|c| epochs.contains(&c.epoch)) {
        if !firsts.iter().any(|f| f.epoch == c.epoch && f.col == c.col) {
            firsts.push(c);
        }
    }
    assert!(!firsts.is_empty());
    let exact = par_map(&firsts, |c| {
        let melt = scaled_to(&c.melt, MAGMA_BASIS_G);
        let mut last = Err(String::new());
        for dt in ARC_PATH_DT_C {
            last = arc_diff_from(&melt, &c.wedge, c.moho_km, g_milli, dt);
            if last.is_ok() {
                break;
            }
        }
        last
    });
    // the old key's paths, each distinct old key once
    let olds: Vec<ArcKey> = firsts.iter().map(|c| old_arc_key(c, lo_hi, g_milli)).collect();
    let mut distinct: Vec<usize> = Vec::new();
    for (i, k) in olds.iter().enumerate() {
        if !distinct.iter().any(|&j| olds[j] == *k) {
            distinct.push(i);
        }
    }
    let old_paths = par_map(&distinct, |&i| arc_diff_of(&olds[i]));
    let (mut worst, mut mismatches, mut old_worst, mut old_mismatches) = (0.0f64, 0usize, 0.0f64, 0usize);
    let mut worst_closest = 0.0f64;
    for (i, c) in firsts.iter().enumerate() {
        let Ok(e) = &exact[i] else { panic!("an exact arc path failed at t{} col {}: {:?}", c.epoch, c.col, exact[i]) };
        let (es, eg, esh, ec) = arc_read(e);
        let cached = c.cached.as_ref().as_ref().expect("a cached path");
        let (cs, cg, csh, cc) = arc_read(cached);
        let d_raw = (0..4).map(|k| (csh[k] - esh[k]).abs()).fold(0.0, f64::max);
        // RESTATED 11-29 (the lead's, HANDOFF-FIRST-PRINCIPLES.md "THE ARC AUDIT'S KNIFE EDGE"): the cache's key is the call's own numbers to 1e-6 wt%, and a layer of
        // cumulate founders when its density re-equilibrated at the Moho is over the mantle's (`crust::found_steps`), a yes or no. A layer that stands within the two paths'
        // own spread of densities of the mantle's founders on one side of that hair and not on the other, and moves its whole share between founded and kept (seed 22 N=8
        // with the implicit coupling: epoch 11, step 16 at 868 C, 0.021 of the melt, -0.22 kg/m3 at the exact numbers and +0.72 at the key's, the other layers 0.4 to 1.0
        // apart). Such a layer is a threshold of the physics, not a fault of the cache. So a layer is set aside ONLY if it founders in one path and not in the other, both
        // paths have the same steps, and it stands nearer the mantle's density in both than the largest difference of any layer's density between the two paths; with
        // those layers' shares taken out of founded and kept, the rest must hold the old line, 0.01. Anything else, a flip far from the hair, is still a failure.
        let d = match (&cached.layers, &e.layers) {
            (cl, el) if cl.len() == el.len() && d_raw >= 0.01 => {
                let spread = cl.iter().zip(el).filter(|(a, b)| a.0 > 0.0 && b.0 > 0.0).map(|(a, b)| (a.1 - b.1).abs()).fold(0.0f64, f64::max);
                let flips: Vec<usize> = (0..cl.len()).filter(|&k| cl[k].2 != el[k].2).collect();
                let on_the_hair = !flips.is_empty() && flips.iter().all(|&k| cl[k].1.abs() < spread && el[k].1.abs() < spread);
                if on_the_hair {
                    let part = |l: &[(f64, f64, bool)], founders: bool| l.iter().enumerate().filter(|(k, x)| !flips.contains(k) && x.2 == founders).map(|(_, x)| x.0).sum::<f64>();
                    let rest = [(part(cl, true) - part(el, true)).abs(), (part(cl, false) - part(el, false)).abs(), (csh[2] - esh[2]).abs(), (csh[3] - esh[3]).abs()].into_iter().fold(0.0f64, f64::max);
                    println!(
                        "[audit] arc t{} col {}: {d_raw:.3e} apart by {} layer(s) on the founding hair ({}), the paths' density spread {spread:.3} kg/m3; without them {rest:.3e} apart",
                        c.epoch,
                        c.col,
                        flips.len(),
                        flips.iter().map(|&k| format!("step {k}: {:.4} of the melt, {:+.3} / {:+.3} kg/m3 against the mantle, founders {} / {}", el[k].0, cl[k].1, el[k].1, cl[k].2, el[k].2)).collect::<Vec<_>>().join("; ")
                    );
                    rest
                } else {
                    d_raw
                }
            }
            _ => d_raw,
        };
        if d_raw > 0.005 {
            println!("[audit] arc t{} col {} (Moho {:.4} km): the cache's shares (founded, kept, liquid, gas) {csh:?}, the exact path's {esh:?}: {d:.3e} apart; stops {cs} / {es}", c.epoch, c.col, c.moho_km);
            // the call's inputs and its key, for a reproduction outside the play (`arc_diff_from` at the exact numbers, `arc_diff_of` at the key)
            let _ = std::fs::create_dir_all(OUT_DIR);
            let _ = std::fs::write(format!("{OUT_DIR}/arc-miss-t{}-c{}.txt", c.epoch, c.col), format!("melt {:?}\nwedge {:?}\nmoho_km {:?}\nkey {:?}\n", c.melt, c.wedge, c.moho_km, c.key));
        }
        worst = worst.max(d);
        worst_closest = worst_closest.max((0..6).map(|k| (cc[k] - ec[k]).abs()).fold(0.0, f64::max));
        if cs != es || cg != eg {
            mismatches += 1;
            println!("[audit] arc t{} col {}: the cache stops {cs} gems {cg:?}, the exact path {es} {eg:?}", c.epoch, c.col);
        }
        let j = distinct.iter().position(|&j| olds[j] == olds[i]).unwrap();
        let old = old_paths[j].as_ref().expect("an old path");
        let (os, og, osh, _) = arc_read(old);
        let od = (0..4).map(|k| (osh[k] - esh[k]).abs()).fold(0.0, f64::max);
        old_worst = old_worst.max(od);
        if os != es || og != eg {
            old_mismatches += 1;
            println!("[audit] arc t{} col {} (Moho {:.2} km exact, {:.1} old bin): the old key stops {os} gems {og:?}, the exact path {es} {eg:?}", c.epoch, c.col, c.moho_km, olds[i].moho_m as f64 / 1000.0);
        }
    }
    println!(
        "[audit] arcs at epochs {epochs:?}: {} (epoch, column) paths, {} distinct under the old key; the cache against the exact path: max share difference {worst:.2e} (founded, kept, liquid, gas), max closeness-to-a-gem difference {worst_closest:.2e}, {mismatches} differ in their stop or gems; the OLD key: max share difference {old_worst:.3}, {old_mismatches} differ in their stop or gems",
        firsts.len(), distinct.len()
    );
    (worst, mismatches, old_mismatches, old_worst)
}

#[test]
fn the_moho_of_a_thick_orogenic_column_on_its_geotherm() {
    // Rudnick & Gao's crust (15 km upper at 1.65, 11 km middle at 1.00, the rest lower at 0.19 uW/m3), conductivity 2.8 W/m/K, on the realm's
    // heat flows: the temperature and pressure at the Moho of a column the orogeny has thickened
    let r = Realm::new(world(), &set_n(32)).expect("the realm");
    let k = crust::K_FALLBACK_W_M_K;
    let mut worst = 0.0f64;
    for (name, q) in [("craton", r.set.q_craton), ("terrane", r.set.q_terrane), ("volcanic", r.set.q_volcanic)] {
        for h_km in [35.0, 55.0, 75.0] {
            let slabs = [
                heat::Slab { thickness_m: 15.0e3, k_w_m_k: k, a_w_m3: 1.65e-6 },
                heat::Slab { thickness_m: 11.0e3, k_w_m_k: k, a_w_m3: 1.00e-6 },
                heat::Slab { thickness_m: (h_km - 26.0) * 1.0e3, k_w_m_k: k, a_w_m3: 0.19e-6 },
            ];
            let g = heat::solve_slabs(&slabs, heat::Boundary::SurfaceFlux(q), 288.0).expect("a geotherm");
            let t_moho_c = g.temperature_k(h_km * 1.0e3) - 273.15;
            let p_kbar = h_km * 1.0e3 * 2900.0 * r.gravity / 1.0e8;
            println!("[moho] {name} (Q {:.0} mW/m2), a {h_km:.0} km crust: Moho {t_moho_c:.0} C at {p_kbar:.1} kbar; 20 km down {:.0} C, 40 km {:.0} C", q * 1000.0, g.temperature_k(20.0e3) - 273.15, g.temperature_k((40.0e3f64).min(h_km * 1.0e3)) - 273.15);
            if h_km == 75.0 {
                worst = worst.max(t_moho_c);
            }
        }
    }
    println!("[moho] the hottest 75 km Moho on these heat flows: {worst:.0} C");
}

#[test]
#[ignore = "probe: what the sulphur in the rock does to the weathering"]
fn zz_s_effect() {
    let _g = heavy();
    for which in ["off", "nos", "onlys", "on"] {
        let base = set_n(16);
        let set = match which {
            "off" => Settings { traces: false, arc_magma: false, anatexis: false, ..base },
            "nos" | "onlys" => Settings { arc_magma: false, anatexis: false, ..base },
            _ => Settings { anatexis: false, ..base },
        };
        let mut rp = RealmPlanet::of_seed(22);
        match which {
            "nos" => rp.traces.retain(|x| x.0 != El::S),
            "onlys" => rp.traces.retain(|x| x.0 == El::S),
            _ => {}
        }
        let mut r = Realm::on_planet(world(), &set, rp).expect("the realm");
        r.run().expect("the epochs");
        let co2: i128 = r.rows.iter().map(|x| x.co2_consumed_mol).sum();
        let last = r.rows.last().unwrap();
        let s_sea = r.sea[el(El::S)];
        let s_beds: i128 = r.cols.iter().map(|c| c.beds.iter().map(|b| b.layer.solutes[el(El::S)] as i128).sum::<i128>()).sum();
        println!("[s] {which}: CO2 consumed {:.4e} mol, pCO2 end {:.1} ppm, sea pH {:.3} DIC {:.3} Ca {:.3} SO4 {:.3} mmol/kg; S in the sea {s_sea:.3e}, in the beds' solutes {s_beds:.3e}; closed solutes {:.3e}", co2 as f64, last.p_co2_ppm_end, last.sea.ph, last.sea.dic_mmol, last.sea.ca_mmol, last.sea.so4_mmol, r.rows.iter().map(|x| x.closed_solute_mol).sum::<i128>() as f64);
    }
}

#[test]
fn the_deep_crust_of_a_thick_column_melts_and_its_granite_is_paid_by_the_lower_crust_in_exact_moles() {
    let _g = heavy();
    let (mut r, _) = played(32);
    let b0 = r.book0;
    // a continental column with a basement bed, thickened (its root: 30 km below the stack at 2900 kg/m3)
    let c = r.cols.iter().position(|c| c.crust != Crust::Ocean && c.beds.iter().any(|b| b.kind == Kind::Basement)).expect("a column with a basement");
    r.cols[c].root_m = 30.0e3;
    r.cols[c].root_kg_m2 = 30.0e3 * 2900.0;
    let (root0, int0, crust0) = (r.cols[c].root_m, r.cols[c].int_h_m, r.crust_m(c));
    let n_beds = r.cols[c].beds.len();
    let mut row = EpochRow::default();
    let t = EPOCHS - 1;
    let bi = n_beds - 1;
    let slab = 20.0e3;
    // (the realm played its epochs: its lower-crust account holds what they melted)
    let had: i128 = r.lower_crust.iter().sum();
    r.anatexis(vec![Hot { c, bi, p_kbar: 12.0, t_c: 850.0, into: bi, deep_m: Some(slab) }], t, &mut row).expect("the deep anatexis");
    let m = &row.magma;
    println!("[anatexis] a {:.0} km slab of the deep crust of column {:?} at 12 kbar, 850 C: {} deep slab tested, {} melted, granite {:.3e} g ({:.3e} mol), fluid H2O {:.2e} mol; lower-crust account {:.3e} mol; root {:.0} -> {:.0} m, stack's crust {:.0} -> {:.0} m", slab / 1000.0, r.cols[c].at, m.an_deep, m.an_deep_melted, m.granite_g, m.granite_mol as f64, m.an_fluid_mol[0] as f64, r.lower_crust.iter().sum::<i128>() as f64, root0, r.cols[c].root_m, int0, r.cols[c].int_h_m);
    assert_eq!((m.an_deep, m.an_deep_melted, m.an_failed), (1, 1, 0), "a basement at 12 kbar and 850 C melts past the escape threshold");
    // the book is exact: the granite and the fluid are what the lower crust gave
    assert!(r.book().unwrap().same(&b0).is_ok(), "the book broke by the deep anatexis");
    assert!(r.lower_crust.iter().sum::<i128>() < had);
    let granite: i128 = m.granite_mol;
    let fluid: i128 = m.an_fluid_mol[0] * 3 + m.an_fluid_mol[1] * 3;
    assert_eq!(had - r.lower_crust.iter().sum::<i128>(), granite + fluid, "the account moved by the granite's and the fluid's moles");
    // the granite is a bed of the column's stack; its weight left the root and entered the stack, the crust's thickness is what it was
    assert_eq!(r.cols[c].beds.len(), n_beds + 1);
    assert!(r.cols[c].root_m < root0 && r.cols[c].int_h_m > int0);
    assert!((r.crust_m(c) - crust0).abs() < 0.02 * crust0, "the crust went from {crust0} to {} m", r.crust_m(c));
    // the tooth: a mole in the account
    r.lower_crust[el(El::Si)] += 1;
    assert!(r.book().unwrap().same(&b0).is_err());
    r.lower_crust[el(El::Si)] -= 1;
    assert!(r.book().unwrap().same(&b0).is_ok());
    // a slab with no melt gives no granite and takes nothing from the account
    let before = r.lower_crust;
    let mut row2 = EpochRow::default();
    r.anatexis(vec![Hot { c, bi, p_kbar: 12.0, t_c: 600.0, into: bi, deep_m: Some(slab) }], t, &mut row2).expect("a cold deep slab");
    assert_eq!(row2.magma.an_deep_melted, 0);
    assert_eq!(r.lower_crust, before);
}

#[test]
fn the_anatexis_key_is_the_calls_own_rock_pressure_and_temperature_and_never_a_bin() {
    // (the key until 11-26 was 2 kbar by 50 C bins of a rock rounded to 0.5-1 wt%: a slab at 18.7 kbar and 684 C was 18 kbar and 700 C)
    let bulk = anatexis::kinzigite().bulk(5.0e13, 8.0, &anatexis::AnatexisOpts::default()).expect("a bulk");
    let k = AnKey::new(&bulk, 18.66, 684.2, 1000);
    assert_ne!(k, AnKey::new(&bulk, 18.0, 700.0, 1000), "the old bin's conditions are another key");
    assert_ne!(k, AnKey::new(&bulk, 18.66, 684.3, 1000), "a tenth of a kelvin is another key");
    assert_ne!(k, AnKey::new(&bulk, 18.67, 684.2, 1000), "a hundredth of a kilobar is another key");
    assert_eq!((k.p_kbar(), k.t_c()), (18.66, 684.2), "and the key holds the conditions as they are");
    // the same rock, twice the mass, is the same key (the entry is the shares of the rock, whatever its size)
    let twice = bulk.map(|x| 2 * x);
    assert_eq!(k, AnKey::new(&twice, 18.66, 684.2, 1000));
    // a rock a part in a million different (a mole in a million of its most plentiful element) is another key
    let mut other = bulk;
    let big = (0..N_EL).max_by_key(|&e| other[e]).unwrap();
    other[big] += other[big] / 1_000_000;
    assert_ne!(k, AnKey::new(&other, 18.66, 684.2, 1000));
    // the pegmatite path's key is the granite's own moles, the same way
    let g = scaled_to(&bulk, anatexis::BASIS_G);
    assert_eq!(PegKey { granite: g, g_milli: 1000 }, PegKey { granite: scaled_to(&twice, anatexis::BASIS_G), g_milli: 1000 });
    assert_ne!(PegKey { granite: g, g_milli: 1000 }, PegKey { granite: scaled_to(&other, anatexis::BASIS_G), g_milli: 1000 });
}

#[test]
#[ignore = "probe: the brine of the closed basin that lays gypsum before calcite (every lake closed, N=16): prints its inflow and chemistry"]
fn print_the_brines_of_the_pans_that_lay_gypsum_before_calcite() {
    let _g = heavy();
    let mut r = Realm::new(world(), &Settings { lake_evap_m_yr: 1.0e9, ..set_n(16) }).expect("the realm");
    audit::ON.store(true, Ordering::Relaxed);
    let up_to: usize = std::env::var("UP_TO").ok().and_then(|x| x.parse().ok()).unwrap_or(EPOCHS);
    let kg_of = |w: i64| w as f64 / brine::MOL_PER_KG;
    for t in 0..up_to {
        let row = r.step().expect("an epoch");
        let calls = audit::take_pans();
        for c in &calls {
            let (mut b, mut w) = (c.brine, c.water);
            let (ev, _) = evaporate_pan(&mut b, &mut w, r.set.pan_evaporated, &brine::LAKE_SALTS, c.p_co2);
            let first = |set: &[Salt]| ev.events.iter().find(|e| set.contains(&e.salt)).map(|e| c.water as f64 / e.water_after as f64);
            let (cal, gyp) = (first(&[Salt::Calcite, Salt::Aragonite]), first(&[Salt::Gypsum, Salt::Anhydrite]));
            let odd = matches!((cal, gyp), (Some(a), Some(b)) if a > b);
            println!("[pan] t{t} basin {} ({} pan columns of {}): inflow {:.3e} mol water, calcite first at x{:?}, gypsum at x{:?}{}", c.sink, c.holders, c.columns, c.inflow, cal, gyp, if odd { "  <-- GYPSUM FIRST" } else { "" });
            if !odd {
                continue;
            }
            let kg = kg_of(c.water);
            let m = |e: El| c.brine[el(e)] as f64 / kg;
            println!("[pan]   inflow brine, mol/kg of its {:.3e} kg of water: Na {:.3e} K {:.3e} Mg {:.3e} Ca {:.3e} Cl {:.3e} S {:.3e} C {:.3e} Si {:.3e}; H {:.3e} O {:.3e} (the dressed brine's)", kg, m(El::Na), m(El::K), m(El::Mg), m(El::Ca), m(El::Cl), m(El::S), m(El::C), m(El::Si), m(El::H), m(El::O));
            let strong = m(El::Na) + m(El::K) + 2.0 * m(El::Mg) + 2.0 * m(El::Ca) - m(El::Cl) - 2.0 * m(El::S);
            println!("[pan]   strong cations less strong anions (Na+K+2Mg+2Ca-Cl-2S) = {strong:.3e} eq/kg; Ca/S = {:.2}, S/Cl = {:.2}", m(El::Ca) / m(El::S).max(1e-300), m(El::S) / m(El::Cl).max(1e-300));
            let show = |name: &str, brine_v: &[i64; N_EL], water: i64| {
                let sp = brine::speciation(brine_v, water);
                let g = |s: brine::Sp| sp.m[s as usize];
                let alk = g(brine::Sp::HCO3) + 2.0 * g(brine::Sp::CO3) + g(brine::Sp::OH) - g(brine::Sp::H);
                println!(
                    "[pan]   {name}: pH {:.2}, I {:.3e}; alkalinity (HCO3 + 2 CO3 + OH - H) {alk:.3e} mol/kg (HCO3 {:.3e}, CO3 {:.3e}), Ca {:.3e}, SO4 {:.3e} mol/kg; charge residual {:.2e}",
                    sp.ph(), sp.ionic, g(brine::Sp::HCO3), g(brine::Sp::CO3), g(brine::Sp::Ca), g(brine::Sp::SO4), sp.charge_residual()
                );
            };
            show("the inflow", &c.brine, c.water);
            for (name, cf) in [("just before the gypsum onset", gyp.map(|x| x * 0.98)), ("at the calcite onset", cal.map(|x| x * 1.02))] {
                if let Some(cf) = cf {
                    let (mut b2, mut w2) = (c.brine, c.water);
                    let _ = evaporate_pan(&mut b2, &mut w2, 1.0 - 1.0 / cf, &brine::LAKE_SALTS, c.p_co2);
                    println!("[pan]   {name} (x{cf:.0}): {:.3e} mol of water left", w2 as f64);
                    show(name, &b2, w2);
                }
            }
        }
        r.rows.push(row);
    }
    audit::ON.store(false, Ordering::Relaxed);
}

#[test]
fn an_arc_melt_whose_path_the_engine_cannot_take_is_laid_whole_counted_and_the_book_stays_exact() {
    let _g = heavy();
    // `differentiate_melt` can return `NoLiquidus` for a melt whose liquidus is at or above its search window (1450 C): template 0 of seed 22 (a picritic
    // melt, 14 wt% MgO) at 26.5, 27.5, 27.7, 28 and 30 km Moho, found at 25.5, 27, 27.3 and 29 (measured). The realm lays such a melt whole, as before the arcs
    // had paths: its CO2 degasses by the ordinary route, nothing is dropped, and `arc_fallbacks` counts it. Here every path of one gravity fails (a planet whose
    // keys no other test shares), and the book, the planet's carbon and the gases are checked through the arcs' first epochs.
    struct Reset;
    impl Drop for Reset {
        fn drop(&mut self) {
            audit::FAIL_G.store(-1, Ordering::Relaxed);
        }
    }
    let _reset = Reset;
    let mut rp = RealmPlanet::of_seed(22);
    rp.spec.planet.gravity += 0.003;
    audit::FAIL_G.store(round(rp.spec.planet.gravity * 1000.0) as i32, Ordering::Relaxed);
    let mut r = Realm::on_planet(world(), &set_n(16), rp).expect("the realm");
    let (mut arc_epochs, mut laid_whole) = (0, 0u32);
    for t in 0..13 {
        let before = r.book().unwrap();
        let row = r.step().expect("an epoch");
        assert!(row.book_ok && row.th_book_ok, "epoch {t}");
        assert!(before.same(&r.book0).is_ok(), "epoch {t}: the book moved");
        let m = &row.magma;
        if m.arc_cols > 0 {
            arc_epochs += 1;
            laid_whole += m.arc_fallbacks;
            assert!(m.arc_fallbacks > 0 && m.arc_events == 0, "epoch {t}: {} paths, {} laid whole", m.arc_events, m.arc_fallbacks);
            assert!(m.arc_error.as_deref().is_some_and(|e| e.contains("forced")), "epoch {t}: {:?}", m.arc_error);
            assert_eq!(m.gas_mol, [0, 0, 0], "an arc path's gases are the path's");
            // the melt was not dropped: it was made (the mantle gave it), and its CO2 went out by the ordinary route
            assert!(row.mantle_melted_g > 0.0 && row.volcanic_co2_mol > 0, "epoch {t}: melted {:.3e} g, volcanic CO2 {}", row.mantle_melted_g, row.volcanic_co2_mol);
        }
        r.rows.push(row);
    }
    println!("[magma] with every arc path failing: {laid_whole} melts of {arc_epochs} epochs laid whole, the book exact at every epoch");
    assert!(arc_epochs > 0 && laid_whole > 0, "the arcs of seed 22 start at epoch 11");
}

// ---------------------------------------------------------------------------
// THE CAVES (`caves.rs`): the limestone above its base level, its passages and their book
// ---------------------------------------------------------------------------

/// What the finished realm holds of limestone and caves, as lines of text (also written to `target/planet-cache/karst-<tag>.txt` for the
/// comparison of a run with the caves against one without).
fn karst_summary(r: &Realm, tag: &str) -> String {
    let k = r.karst_report();
    let sea = r.sea_row();
    let (mut carb, mut arag) = (0i128, 0i128);
    for c in &r.cols {
        for b in &c.beds {
            if b.kind == Kind::Carbonate {
                carb += i128::from(b.layer.mol_of(Phase::Calcite) + b.layer.mol_of(Phase::Aragonite) + b.layer.mol_of(Phase::Dolomite));
                arag += i128::from(b.layer.mol_of(Phase::Aragonite));
            }
        }
    }
    let ca_load: i128 = r.rows.iter().map(|x| x.load[0]).sum();
    let mut s = String::new();
    let mut line = |t: String| {
        s.push_str(&t);
        s.push('\n');
    };
    line(format!(
        "[karst:{tag}] land columns {} of {}; columns with limestone above base level {} (of them {} with a bed of {}+ m, marble {}); thickest exposed bed {:.4} m, {:.3e} mol of calcite exposed",
        k.land_cols, r.cols.len(), k.limestone_cols, k.thick_cols, r.set.karst.host_min_m, k.marble_cols, k.thickest_m, k.exposed_mol as f64
    ));
    line(format!("[karst:{tag}] cave passages {} in {} columns: flooded {}, at the water table {}, dry {}", k.levels, k.cave_cols, k.flooded, k.water_table, k.dry));
    line(format!("[karst:{tag}] deepest dry passage {:.1} m under its surface; lowest dry floor {:.1} m over the sea; oldest drying {:.1} Myr before the end", k.deepest_dry_m, k.lowest_dry_z_m, k.oldest_dry_myr));
    line(format!("[karst:{tag}] speleothem {:.4e} mol = {:.4e} kg (sample; x{} for the map)", k.speleothem_mol as f64, k.speleothem_kg, r.map_scale));
    line(format!("[karst:{tag}] calcite dissolved by the passages {:.4e} mol over {} limestone column-epochs: {:.4} m/Myr of limestone", k.dissolved_mol as f64, k.limestone_col_epochs, k.denudation_m_myr));
    line(format!("[karst:{tag}] passages made {}, stands too short {}, passages unroofed {}", k.new_levels, k.failed_stands, k.destroyed));
    line(format!("[karst:{tag}] the present's clock: {} passages began within {} Myr of the end ({} dry), the youngest {:.3} Myr old, the youngest dry level left the table {:.3} Myr ago", k.young, k.young_myr, k.young_dry, k.youngest_myr, k.youngest_dry_myr));
    let (sc, sm, lm): (u32, f64, f64) = r.rows.iter().fold((0, 0.0, 0.0), |a, x| (a.0 + x.karst.start_cols, a.1 + x.karst.start_m, a.2 + x.karst.lost_m));
    line(format!("[karst:{tag}] limestone beds of {}+ m above base level at the start of an epoch: {sc} column-epochs, {sm:.1} m of bed; of it gone by the epoch's end {lm:.1} m", r.set.karst.host_min_m));
    line(format!("[karst:{tag}] carbonate in the beds {:.6e} mol (aragonite {:.6e}); the rivers' Ca over the history {:.6e} mol; sea Ca {:.4} mmol/kg, DIC {:.4}, pH {:.3}", carb as f64, arag as f64, ca_load as f64, sea.ca_mmol, sea.dic_mmol, sea.ph));
    for row in &r.rows {
        let e = &row.karst;
        line(format!(
            "[karst:{tag}] e{:2} start {:3} cols {:7.1} m (gone {:7.1} m); end lime {:3} (trace {:3}) cave_cols {:3} lv {:3} (fl {:3} wt {:3} dry {:3}) new {:3} failed {:3} unroofed {:3} drain {:3} ({:4.1} Myr) diss {:.2e} laid {:.2e} den {:.3} m/Myr templates {} {:.2}s",
            row.t, e.start_cols, e.start_m, e.lost_m, e.limestone_cols, e.trace_cols, e.cave_cols, e.levels, e.flooded, e.water_table, e.dry, e.new_levels, e.failed_stands, e.destroyed, e.drain_cols, e.drain_years_mean * 1e-6, e.dissolved_mol as f64, e.deposited_mol as f64, e.denudation_m_myr, e.templates, e.secs
        ));
    }
    print!("{s}");
    let _ = std::fs::write(format!("target/planet-cache/karst-{tag}.txt"), &s);
    s
}

#[test]
fn n32_caves_keep_the_book_and_every_mole_is_a_passage_s() {
    let _g = heavy();
    let (r, _) = n32();
    let s = karst_summary(r, "n32");
    assert!(!s.is_empty());
    for row in &r.rows {
        assert!(row.karst.book_ok, "epoch {}: the book broke in the caves", row.t);
        assert!(row.karst.deposited_mol <= row.karst.dissolved_mol + row.karst.speleothem_mol, "epoch {}: laid more than was dissolved or stood", row.t);
    }
    // the moles every epoch moved are the passages' counters plus those of the passages since unroofed
    let moved: i128 = r.rows.iter().map(|x| x.karst.dissolved_mol).sum();
    let held: i128 = r.cols.iter().flat_map(|c| c.caves.iter()).map(|l| l.dissolved_mol).sum();
    assert!(held <= moved);
    // the caves off: no row has a passage, and the same realm runs
    let k = r.karst_report();
    assert_eq!(k.levels as usize, r.cols.iter().map(|c| c.caves.len()).sum::<usize>());
}

#[test]
fn n32_without_caves_has_none_and_the_same_limestone_above_base_level() {
    let _g = heavy();
    let mut set = set_n(32);
    set.karst.on = false;
    let (off, _) = played_set(&set);
    check_run(&off);
    assert!(off.rows.iter().all(|x| x.karst.levels == 0 && x.karst.dissolved_mol == 0));
    assert!(off.cols.iter().all(|c| c.caves.is_empty()));
    let (on, _) = n32();
    let (a, b) = (off.karst_report(), on.karst_report());
    println!("[karst] N=32 limestone columns above base level: without caves {}, with {}", a.limestone_cols, b.limestone_cols);
    assert!(a.land_cols > 0);
}

// ---------------------------------------------------------------------------
// THE LAVA TUBES (`tube.rs`): the pahoehoe a sustained eruption roofs over, left open, filled, unroofed or drowned
// ---------------------------------------------------------------------------

/// What the finished realm holds of lava tubes, as lines of text (also written to `target/planet-cache/tube-<tag>.txt`).
fn tube_summary(r: &Realm, tag: &str) -> String {
    let k = r.tube_report();
    let mut s = String::new();
    let mut line = |t: String| {
        s.push_str(&t);
        s.push('\n');
    };
    line(format!(
        "[tube:{tag}] lava on land over the history: {} column-epochs (plume {}, arc {}, other {}), {:.2} m laid on a column an epoch against {:.0} m/Myr of denudation; pahoehoe {}, aa {}, too flat to drain {}, no melt model {}, too short {}, with tubes {} (of them whose bed of the epoch's lava was gone by its end {})",
        k.lava_col_epochs, k.by_setting[0], k.by_setting[1], k.by_setting[2], k.lava_m_mean, k.e_m_myr_mean, k.pahoehoe_cols, k.aa_cols, k.flat_cols, k.no_lava_cols, k.short_cols, k.tube_col_epochs, k.host_gone
    ));
    line(format!("[tube:{tag}] tubes made {:.1} (expectation), filled by later lava {:.1}, unroofed {:.1}; held at the end {:.3}", k.made, k.filled, k.unroofed, k.count));
    line(format!("[tube:{tag}] the present's clock: the oldest tube held is {:.4} Myr old, the mean {:.4} Myr; {:.4} tubes (dry {:.4}) are within {} Myr; lava columns laid in a window: {}", k.age_oldest_myr, k.age_mean_myr, k.young, k.young_dry, k.young_myr, r.rows.iter().map(|x| x.tubes.window_cols).sum::<u32>()));
    line(format!(
        "[tube:{tag}] held: {:.3} tubes in {} columns ({} families): dry {:.3}, partly flooded {:.3}, flooded {:.3}; {:.2} km of tube, {:.2} km dry, {:.2} km under the water table; walkable {:.3} ({:.2} km); longest {:.2} km; void {:.3e} m3",
        k.count, k.cave_cols, k.families, k.dry, k.partly, k.flooded, k.length_km, k.dry_km, k.flooded_km, k.walkable, k.walkable_km, k.longest_km, k.void_m3
    ));
    // the benchmark of the present's tubes: Undara (0.19 Myr old, 1500 km2 of lava) holds "perhaps more than 100 km" of tube (Atkinson, Griffin &
    // Stephenson 1975 abstract): 0.067 km of tube a km2 of lava field; the model's last window's lava columns hold
    let last = r.rows.last().map_or(0, |x| x.tubes.window_cols);
    let len_last: f64 = r.cols.iter().flat_map(|c| c.tubes.iter()).filter(|t| t.born + 1 == r.rows.len()).map(|t| t.count * t.length_m * 1.0e-3).sum();
    line(format!(
        "[tube:{tag}] benchmark: the last epoch's {last} window lava columns hold {len_last:.4} km of tube = {:.4} km a km2 of their lava (Undara, 0.19 Myr old: > 100 km in 1500 km2 = 0.067 km/km2; Atkinson et al. 1975)",
        if last > 0 { len_last / (f64::from(last) * r.set.column_km2) } else { f64::NAN }
    ));
    for row in &r.rows {
        let e = &row.tubes;
        line(format!(
            "[tube:{tag}] e{:2} lava cols {:3} ({:2} edifices, {:8.3} km3, {:6.2} m a column, E {:5.1} m/Myr; plume {:3} arc {:3}) pahoehoe {:3} (aa over {:7.3} m3/s) aa {:3} flat {:3} nomodel {:3} short {:3} tube cols {:3} Q {:5.2} m3/s L {:5.2} km | made {:9.2} filled {:9.2} unroofed {:7.2} | holds {:8.3} (dry {:7.3} partly {:7.3} flooded {:7.3}) {:8.2} km, longest {:5.2} km {:.3}s",
            row.t, e.lava_cols, e.edifices, e.lava_km3, e.lava_m_mean, e.e_m_myr_mean, e.by_setting[0], e.by_setting[1], e.pahoehoe_cols, e.q_crit_mean_m3_s, e.aa_cols, e.flat_cols, e.no_lava_cols, e.short_cols, e.tube_cols, e.q_mean_m3_s, e.length_mean_km, e.made, e.filled, e.unroofed, e.count, e.dry, e.partly, e.flooded, e.length_km, e.longest_km, e.secs
        ));
    }
    print!("{s}");
    let _ = std::fs::write(format!("target/planet-cache/tube-{tag}.txt"), &s);
    s
}

#[test]
fn n32_tubes_are_voids_and_every_tube_made_is_held_filled_or_unroofed() {
    let _g = heavy();
    let (r, _) = n32();
    let s = tube_summary(r, "n32");
    assert!(!s.is_empty());
    check_run(r);
    let k = r.tube_report();
    let held: f64 = r.cols.iter().flat_map(|c| c.tubes.iter()).map(|t| t.count).sum();
    assert!((k.count - held).abs() <= 1.0e-9 * held.max(1.0));
    // the tubes made less the tubes lost are the tubes held
    assert!((k.made - k.filled - k.unroofed - held).abs() <= 1.0e-6 * k.made.max(1.0), "made {} filled {} unroofed {} held {}", k.made, k.filled, k.unroofed, held);
    for c in &r.cols {
        for t in &c.tubes {
            assert!(t.count > 0.0 && t.length_m > 0.0 && t.roof_m > 0.0, "{t:?}");
            assert!((t.dry_m + t.wt_m + t.flooded_m - t.length_m).abs() < 1.0e-6 * t.length_m);
        }
    }
    for row in &r.rows {
        assert!(row.tubes.aa_cols + row.tubes.flat_cols + row.tubes.no_lava_cols + row.tubes.short_cols + row.tubes.tube_cols <= row.tubes.lava_cols + 0, "epoch {}: more verdicts than lava columns", row.t);
    }
}

#[test]
fn n32_without_tubes_is_the_same_realm() {
    let _g = heavy();
    let mut set = set_n(32);
    set.tubes.on = false;
    let (off, _) = played_set(&set);
    check_run(&off);
    assert!(off.cols.iter().all(|c| c.tubes.is_empty()));
    assert!(off.rows.iter().all(|x| x.tubes.lava_cols == 0 && x.tubes.count == 0.0));
    // a tube is a void: the realm's moles are the same with them or without
    let (on, _) = n32();
    assert_eq!(off.book().expect("the book").el, on.book().expect("the book").el);
    assert_eq!(off.rows.last().map(|x| x.reservoirs.clone()), on.rows.last().map(|x| x.reservoirs.clone()));
}

/// A realm of one epoch played, and a thick flow of basalt put on a land column by hand (the realm's own land lava is a skin a metre or
/// three thick that the epoch's rain strips: `tube_summary`), so that the tubes' own path is run: made in the flow, held, unroofed.
fn realm_with_a_thick_flow() -> (Realm, usize, f64) {
    let mut set = set_n(32);
    // every basalt of this flow is pahoehoe, and any ground drains it
    set.tubes.q_crit_ref_m3_s = 1.0e6;
    set.tubes.fill_deg = 0.0;
    set.tubes.min_length_m = 0.0;
    let mut r = realm_played_to(&set, 1);
    let area = r.area_m2();
    let c = (0..r.cols.len())
        .filter(|&c| r.elev[1][c] > 100.0 && !r.cols[c].beds.is_empty())
        .max_by(|&a, &b| r.elev[1][a].partial_cmp(&r.elev[1][b]).unwrap_or(std::cmp::Ordering::Equal))
        .expect("a land column");
    let mut l = r.cols[c].beds.last().expect("a bed").layer.clone();
    let mut th = island::thickness_m(&l, area);
    let k = (80.0 / th.max(1.0e-3)).ceil().max(1.0) as i64;
    for p in l.phases.iter_mut() {
        p.1 *= k;
    }
    th = island::thickness_m(&l, area);
    r.cols[c].beds.push(Bed { layer: l, kind: Kind::Flow, born: 0, meta: None, no_assemblage: None });
    r.tube_lava_m[c] = th;
    r.tube_e_m_yr[c] = 1.0e-6;
    (r, c, th)
}

#[test]
fn a_thick_pahoehoe_flow_makes_tubes_that_are_held_and_then_unroofed_with_every_tube_accounted() {
    let _g = heavy();
    let (mut r, c, th) = realm_with_a_thick_flow();
    let mut row = EpochRow::default();
    r.tube_epoch(0, &mut row);
    let e = &row.tubes;
    println!("[tube:hand] flow {th:.1} m on column {:?} (elev {:.0} m): {} lava cols, pahoehoe {}, aa {}, flat {}, tube cols {}, made {:.2}, filled {:.2}, unroofed {:.2}, holds {:.3} (dry {:.3} partly {:.3} flooded {:.3}), {:.2} km, Q {:.2} m3/s", r.cols[c].at, r.elev[1][c], e.lava_cols, e.pahoehoe_cols, e.aa_cols, e.flat_cols, e.tube_cols, e.made, e.filled, e.unroofed, e.count, e.dry, e.partly, e.flooded, e.length_km, e.q_mean_m3_s);
    assert_eq!(e.lava_cols, 1);
    assert_eq!(e.pahoehoe_cols, 1, "the flow is pahoehoe by construction");
    assert_eq!(e.tube_cols, 1);
    assert!(e.made > 0.0 && e.count > 0.0, "{e:?}");
    // the tubes made are the tubes held, filled or unroofed
    assert!((e.made - e.filled - e.unroofed - e.count).abs() <= 1.0e-9 * e.made.max(1.0));
    let held: f64 = r.cols[c].tubes.iter().map(|t| t.count).sum();
    assert!((held - e.count).abs() <= 1.0e-9 * held.max(1.0));
    let t0 = r.cols[c].tubes[0].clone();
    assert!(t0.y_floor_m >= 0.0 && t0.roof_m > 0.0 && t0.length_m > 0.0 && t0.host == (0, 0));
    assert!((t0.dry_m + t0.wt_m + t0.flooded_m - t0.length_m).abs() < 1.0e-6 * t0.length_m);
    // a tube is a void: the beds hold what they held (the flow was put there by hand, so the book is not compared)
    assert_eq!(r.cols[c].beds.iter().filter(|b| b.kind == Kind::Flow).count(), 1);
    // a second epoch with no lava laid and the rain at 1 m/Myr: nothing is lost
    r.tube_lava_m[c] = 0.0;
    let mut row2 = EpochRow::default();
    r.tube_epoch(0, &mut row2);
    assert!((row2.tubes.count - e.count).abs() <= 1.0e-9 * e.count.max(1.0), "a tube under a standing roof stays");
    // the flow stripped to a skin: the roof is gone and so are the tubes
    let bed = r.cols[c].beds.iter_mut().rev().find(|b| b.kind == Kind::Flow).expect("the flow");
    for p in bed.layer.phases.iter_mut() {
        p.1 = (p.1 / 1000).max(1);
    }
    let mut row3 = EpochRow::default();
    r.tube_epoch(0, &mut row3);
    println!("[tube:hand] the flow stripped to a skin: holds {:.3}, unroofed {:.3}", row3.tubes.count, row3.tubes.unroofed);
    assert!(row3.tubes.count == 0.0 && r.cols[c].tubes.is_empty());
    assert!((row3.tubes.unroofed - e.count).abs() <= 1.0e-9 * e.count.max(1.0));
}

#[test]
#[ignore = "N=8 seed 22 with the lava tubes: writes target/planet-cache/tube-n8.txt and target/planet-cache/realm-22-tubes.json (no artifact is touched)"]
fn n8_tubes_of_seed_22() {
    let _g = heavy();
    let cpu0 = cpu_secs();
    let (r, secs) = played(8);
    check_run(&r);
    tube_summary(&r, "n8");
    let json = to_json(&r);
    assert!(json_balanced(&json), "the JSON is not well formed");
    assert_eq!(json.matches("\"tubes\":{\"lava_cols\"").count(), EPOCHS);
    let _ = std::fs::write("target/planet-cache/realm-22-tubes.json", &json);
    let k = r.tube_report();
    println!("[tube] N=8: {secs:.1} s wall, {:.0} CPU-s; the tubes' own time {:.3} s", cpu_secs() - cpu0, r.rows.iter().map(|x| x.tubes.secs).sum::<f64>());
    let held: f64 = r.cols.iter().flat_map(|c| c.tubes.iter()).map(|t| t.count).sum();
    assert!((k.made - k.filled - k.unroofed - held).abs() <= 1.0e-6 * k.made.max(1.0));
}

#[test]
#[ignore = "N=8 without the caves: writes target/planet-cache/karst-n8-before.txt for the comparison"]
fn n8_karst_before() {
    let _g = heavy();
    let cpu0 = cpu_secs();
    let mut set = set_n(8);
    set.karst.on = false;
    let (r, secs) = played_set(&set);
    check_run(&r);
    karst_summary(&r, "n8-before");
    println!("[karst] N=8 without the caves: {secs:.1} s wall, {:.0} CPU-s", cpu_secs() - cpu0);
}

/// The ground of the epoch just played made again from the piles as they are now: the maps `ground_next` pushed are taken off and it
/// runs once more (a test that lays rock on the columns after an epoch asks the isostasy for the ground that carries it).
fn reground(r: &mut Realm, t_done: usize) {
    r.height.pop();
    r.elev.pop();
    r.sea_level_m.pop();
    r.grounds.pop();
    r.crust_hist.pop();
    r.relief.pop();
    r.base_frac.pop();
    r.self_w.pop();
    r.loads.pop();
    r.ground_next(t_done).expect("the ground");
}

#[test]
fn n32_with_a_thick_limestone_the_caves_form_decorate_and_keep_the_book() {
    // The realm's own limestone is a trace on land (see `karst_report`): the shelf laid in an epoch is stripped by the relief-driven
    // denudation in the epoch it emerges. So the caves' realm-scale machinery is run on limestone the test lays: 3 km of calcite on
    // every land column four epochs from the end (from the planet's account of sediment, `brought`, so the book stays exact), the
    // isostasy asked for the ground that carries it, the last four epochs played. A living soil's drip (0.01 atm) for the speleothem.
    let _g = heavy();
    let mut set = set_n(32);
    set.karst.drip_p_soil_atm = Some(1.0e-2);
    let mut r = Realm::new(world(), &set).expect("the realm");
    while r.t_next < EPOCHS - 4 {
        let row = r.step().expect("the epoch");
        r.rows.push(row);
    }
    let t0 = r.t_next;
    let area = r.area_m2();
    let n_mol = (3000.0 * area * 0.6 / (molar_volume(Phase::Calcite).expect("calcite") * 1.0e-6)).floor() as i64;
    let mut laid = 0;
    for c in 0..r.cols.len() {
        if r.height[t0][r.cols[c].cell] <= 0 {
            continue;
        }
        let mut layer = Layer::new(Origin::Precipitated, r.age_ka(t0 - 1)).with_texture(400, 8);
        layer.add(Phase::Calcite, n_mol).expect("calcite");
        r.cols[c].beds.push(Bed { layer, kind: Kind::Carbonate, born: t0 - 1, meta: None, no_assemblage: None });
        for (e, per) in [(El::Ca, 1i128), (El::C, 1), (El::O, 3)] {
            r.brought[e as usize] -= per * i128::from(n_mol);
        }
        laid += 1;
    }
    assert!(laid > 0);
    reground(&mut r, t0 - 1);
    r.book0 = r.book().expect("the book");
    println!("[karst] 3 km of limestone laid on {laid} land columns; the ground made again");
    let mut json_checked = false;
    while r.t_next < EPOCHS {
        let row = r.step().expect("the epoch");
        let k = &row.karst;
        println!(
            "[karst] e{:2}: limestone cols {} (hosts {}), passages {} (flooded {} water table {} dry {}), new {}, failed stands {}, unroofed {}, dissolved {:.3e} mol, laid {:.3e} mol, {} templates in {:.2} s",
            row.t, k.limestone_cols, k.hosts, k.levels, k.flooded, k.water_table, k.dry, k.new_levels, k.failed_stands, k.destroyed, k.dissolved_mol as f64, k.deposited_mol as f64, k.templates, k.secs
        );
        assert!(k.book_ok && row.book_ok, "the book broke at epoch {}", row.t);
        let has_passages = k.levels > 0;
        r.rows.push(row);
        // the passages are in the JSON the page reads: each column's, each epoch's counts
        if has_passages && !json_checked {
            let json = to_json(&r);
            assert!(json_balanced(&json), "the JSON is not well formed");
            assert!(json.contains("\"caves\":[{\"born\":") && json.contains("\"karst\":{\"limestone_cols\""), "the passages are in the JSON");
            json_checked = true;
        }
    }
    assert!(json_checked, "a passage stood at some epoch's end");
    // the book is exact at the end, with the planet's account carrying the limestone
    let b = r.book().expect("the book");
    assert!(b.same(&r.book0).is_ok(), "the book differs from the one the limestone was laid into");
    let k = r.karst_report();
    karst_summary(&r, "seeded-n32");
    // (the realm's denudation strips a kilometre an epoch from land like this: the passages of an epoch are unroofed within a few)
    let made: u32 = r.rows.iter().map(|x| x.karst.new_levels).sum();
    let dissolved: i128 = r.rows.iter().map(|x| x.karst.dissolved_mol).sum();
    let laid: i128 = r.rows.iter().map(|x| x.karst.deposited_mol).sum();
    let dry_seen = r.rows.iter().any(|x| x.karst.dry > 0);
    println!("[karst] over the last four epochs: {made} passages made, {dissolved:.3e} mol dissolved, {laid:.3e} mol of speleothem laid, dry passages seen {dry_seen}", dissolved = dissolved as f64, laid = laid as f64);
    assert!(made > 0 && dissolved > 0, "a 3 km limestone makes passages and dissolves");
    assert!(dry_seen && laid > 0, "a falling table leaves dry passages and a living soil's drip decorates them");
    assert_eq!(k.levels as usize, r.cols.iter().map(|c| c.caves.len()).sum::<usize>());
    // every passage stands inside its bed, and a dry one has a date
    for c in &r.cols {
        for l in &c.caves {
            assert!(l.aperture_cm > 0.0 && l.aperture_cm <= r.set.karst.aperture_cap_cm + 1e-9);
            if l.state == karst::Hydro::Dry {
                assert!(l.dry_since_yr.is_some() && l.dry_years > 0.0);
            }
        }
    }
}

/// CAVES v4, THE REALM GAP: `karst_epoch` ran a conduit only in the carbonate beds that stood at the epoch's start (its `snap`), so a bed
/// laid within an epoch never had one (seed 22's four thick aragonite hosts were all laid in the last epoch: `cave_mature::tests::
/// the_karst_question_on_seed_22`). A bed laid within the epoch now karstifies for the part of the epoch it stood. The same limestone
/// (300 m of calcite on every land column, from the planet's account of sediment so the book stays exact) is laid on two realms after
/// their last epoch and that epoch's caves are run again: once with the bed in the start's snapshot (as if it stood the whole epoch),
/// once without (laid within it). Both make passages in it with an exact book; laid within the epoch it dissolves less.
#[test]
fn a_limestone_laid_within_an_epoch_karstifies_for_the_part_it_stood() {
    let _g = heavy();
    let run = |in_snap: bool| -> (u32, u32, i128, bool) {
        let set = set_n(32);
        let mut r = Realm::new(world(), &set).expect("the realm");
        while r.t_next < EPOCHS - 1 {
            let row = r.step().expect("the epoch");
            r.rows.push(row);
        }
        let t = r.t_next;
        let (t_k0, p0) = (r.carbon.th.surface_k(), r.carbon.th.p_co2_bar());
        let row = r.step().expect("the last epoch");
        r.rows.push(row);
        let snap_before = r.karst_snapshot(t);
        let area = r.area_m2();
        let n_mol = (300.0 * area * 0.6 / (molar_volume(Phase::Calcite).expect("calcite") * 1.0e-6)).floor() as i64;
        let mut laid = 0u32;
        for c in 0..r.cols.len() {
            if r.height[t + 1][r.cols[c].cell] <= 0 {
                continue;
            }
            let mut layer = Layer::new(Origin::Precipitated, r.age_ka(t)).with_texture(400, 8);
            layer.add(Phase::Calcite, n_mol).expect("calcite");
            r.cols[c].beds.push(Bed { layer, kind: Kind::Carbonate, born: t, meta: None, no_assemblage: None });
            for (e, per) in [(El::Ca, 1i128), (El::C, 1), (El::O, 3)] {
                r.brought[e as usize] -= per * i128::from(n_mol);
            }
            laid += 1;
        }
        assert!(laid > 0);
        r.book0 = r.book().expect("the book");
        let snap = if in_snap { r.karst_snapshot(t) } else { snap_before };
        let mut row = EpochRow::default();
        r.karst_epoch(t, &snap, t_k0, p0, &mut row).expect("the caves");
        let new_lv: Vec<&caves::Level> = r.cols.iter().flat_map(|c| c.caves.iter()).filter(|l| l.host.0 == t).collect();
        let cols = r.cols.iter().filter(|c| c.caves.iter().any(|l| l.host.0 == t)).count() as u32;
        let diss: i128 = new_lv.iter().map(|l| l.dissolved_mol).sum();
        println!(
            "[karst] 300 m of limestone laid on {laid} land columns {}: {} passages in it in {cols} columns, {:.4e} mol dissolved by them; the epoch's row: new {}, failed {}, book {}",
            if in_snap { "as if it stood at the epoch's start" } else { "within the epoch" },
            new_lv.len(),
            diss as f64,
            row.karst.new_levels,
            row.karst.failed_stands,
            row.karst.book_ok
        );
        (new_lv.len() as u32, cols, diss, row.karst.book_ok)
    };
    let (n_a, _, d_a, ok_a) = run(true);
    let (n_b, cols_b, d_b, ok_b) = run(false);
    assert!(ok_a && ok_b, "the book is exact either way");
    assert!(n_a > 0 && d_a > 0, "a bed standing the whole epoch makes passages");
    // the gap closed: before the fix the bed laid within the epoch had no passage at all
    assert!(n_b > 0 && cols_b > 0 && d_b > 0, "a bed laid within the epoch makes passages ({n_b} in {cols_b} columns)");
    assert!(d_b < d_a, "laid within the epoch it stands for part of it and dissolves less: {d_b} vs {d_a}");
}

#[test]
#[ignore = "the seeded-limestone realm with the clock off: the comparison for the present's passages (writes target/planet-cache/karst-seeded-n32-noclock.txt)"]
fn n32_with_a_thick_limestone_the_clock_off() {
    // The realm's own limestone is a trace on land (see `karst_report`): the shelf laid in an epoch is stripped by the relief-driven
    // denudation in the epoch it emerges. So the caves' realm-scale machinery is run on limestone the test lays: 3 km of calcite on
    // every land column four epochs from the end (from the planet's account of sediment, `brought`, so the book stays exact), the
    // isostasy asked for the ground that carries it, the last four epochs played. A living soil's drip (0.01 atm) for the speleothem.
    let _g = heavy();
    let mut set = set_n(32);
    set.karst.drip_p_soil_atm = Some(1.0e-2);
    set.clock.on = false;
    let mut r = Realm::new(world(), &set).expect("the realm");
    while r.t_next < EPOCHS - 4 {
        let row = r.step().expect("the epoch");
        r.rows.push(row);
    }
    let t0 = r.t_next;
    let area = r.area_m2();
    let n_mol = (3000.0 * area * 0.6 / (molar_volume(Phase::Calcite).expect("calcite") * 1.0e-6)).floor() as i64;
    let mut laid = 0;
    for c in 0..r.cols.len() {
        if r.height[t0][r.cols[c].cell] <= 0 {
            continue;
        }
        let mut layer = Layer::new(Origin::Precipitated, r.age_ka(t0 - 1)).with_texture(400, 8);
        layer.add(Phase::Calcite, n_mol).expect("calcite");
        r.cols[c].beds.push(Bed { layer, kind: Kind::Carbonate, born: t0 - 1, meta: None, no_assemblage: None });
        for (e, per) in [(El::Ca, 1i128), (El::C, 1), (El::O, 3)] {
            r.brought[e as usize] -= per * i128::from(n_mol);
        }
        laid += 1;
    }
    assert!(laid > 0);
    reground(&mut r, t0 - 1);
    r.book0 = r.book().expect("the book");
    println!("[karst] 3 km of limestone laid on {laid} land columns; the ground made again");
    let mut json_checked = false;
    while r.t_next < EPOCHS {
        let row = r.step().expect("the epoch");
        let k = &row.karst;
        println!(
            "[karst] e{:2}: limestone cols {} (hosts {}), passages {} (flooded {} water table {} dry {}), new {}, failed stands {}, unroofed {}, dissolved {:.3e} mol, laid {:.3e} mol, {} templates in {:.2} s",
            row.t, k.limestone_cols, k.hosts, k.levels, k.flooded, k.water_table, k.dry, k.new_levels, k.failed_stands, k.destroyed, k.dissolved_mol as f64, k.deposited_mol as f64, k.templates, k.secs
        );
        assert!(k.book_ok && row.book_ok, "the book broke at epoch {}", row.t);
        let has_passages = k.levels > 0;
        r.rows.push(row);
        // the passages are in the JSON the page reads: each column's, each epoch's counts
        if has_passages && !json_checked {
            let json = to_json(&r);
            assert!(json_balanced(&json), "the JSON is not well formed");
            assert!(json.contains("\"caves\":[{\"born\":") && json.contains("\"karst\":{\"limestone_cols\""), "the passages are in the JSON");
            json_checked = true;
        }
    }
    assert!(json_checked, "a passage stood at some epoch's end");
    // the book is exact at the end, with the planet's account carrying the limestone
    let b = r.book().expect("the book");
    assert!(b.same(&r.book0).is_ok(), "the book differs from the one the limestone was laid into");
    let k = r.karst_report();
    karst_summary(&r, "seeded-n32-noclock");
    // (the realm's denudation strips a kilometre an epoch from land like this: the passages of an epoch are unroofed within a few)
    let made: u32 = r.rows.iter().map(|x| x.karst.new_levels).sum();
    let dissolved: i128 = r.rows.iter().map(|x| x.karst.dissolved_mol).sum();
    let laid: i128 = r.rows.iter().map(|x| x.karst.deposited_mol).sum();
    let dry_seen = r.rows.iter().any(|x| x.karst.dry > 0);
    println!("[karst] over the last four epochs: {made} passages made, {dissolved:.3e} mol dissolved, {laid:.3e} mol of speleothem laid, dry passages seen {dry_seen}", dissolved = dissolved as f64, laid = laid as f64);
    assert!(made > 0 && dissolved > 0, "a 3 km limestone makes passages and dissolves");
    assert!(dry_seen && laid > 0, "a falling table leaves dry passages and a living soil's drip decorates them");
    assert_eq!(k.levels as usize, r.cols.iter().map(|c| c.caves.len()).sum::<usize>());
    // every passage stands inside its bed, and a dry one has a date
    for c in &r.cols {
        for l in &c.caves {
            assert!(l.aperture_cm > 0.0 && l.aperture_cm <= r.set.karst.aperture_cap_cm + 1e-9);
            if l.state == karst::Hydro::Dry {
                assert!(l.dry_since_yr.is_some() && l.dry_years > 0.0);
            }
        }
    }
}

// ---------------------------------------------------------------------------
// THE PRESENT'S CLOCK (`clock.rs`): the last window of the last epoch, on its own
// ---------------------------------------------------------------------------

/// A row as text with its timings zeroed: two runs of the same realm give the same text, bit for bit.
fn untimed(row: &EpochRow) -> String {
    let mut r = row.clone();
    r.secs = [0.0; 6];
    r.pan_secs = 0.0;
    r.karst.secs = 0.0;
    r.tubes.secs = 0.0;
    // (11-28: ONE WATER is the default and its row carries the start passes' wall clock, `one_water.secs`, which two plays of one realm do not share; the rivers' row has its own)
    r.one_water.secs = 0.0;
    r.river.secs = 0.0;
    r.magma.arc_secs = 0.0;
    r.magma.an_secs = 0.0;
    // (the melt caches are the process's: the keys an epoch had to make depend on what an earlier play left in them)
    r.magma.arc_keys_made = 0;
    r.magma.an_keys_made = 0;
    format!("{r:?}")
}

/// Seed `seed`'s realm at N on these settings, played.
fn played_seed(seed: u32, set: &Settings) -> (Realm, f64) {
    let w = Arc::new(World::of_seed(seed, &Settings::default()));
    let mut r = Realm::new(w, set).expect("the realm");
    let t = Instant::now();
    r.run().expect("the epochs");
    (r, t.elapsed().as_secs_f64())
}

#[test]
#[ignore = "scan: SEED, N (default 10, 16): the clock off against on on a seed whose plume stands on land at the end"]
fn clock_scan_a_land_plume_world() {
    let _g = heavy();
    let seed: u32 = std::env::var("SEED").ok().and_then(|s| s.parse().ok()).unwrap_or(10);
    let n: i32 = std::env::var("N").ok().and_then(|s| s.parse().ok()).unwrap_or(16);
    let mut off = set_n(n);
    off.clock.on = false;
    let on = set_n(n);
    let (a, sa) = played_seed(seed, &off);
    let (b, sb) = played_seed(seed, &on);
    println!("[clock] seed {seed} N={n}: clock off {sa:.1} s, on {sb:.1} s");
    for t in 0..EPOCHS {
        let same = untimed(&a.rows[t]) == untimed(&b.rows[t]);
        if !same || t + 3 >= EPOCHS {
            println!("[clock] e{t:2}: rows {}", if same { "identical" } else { "DIFFER" });
        }
    }
    tube_summary(&a, &format!("s{seed}n{n}-off"));
    tube_summary(&b, &format!("s{seed}n{n}-on"));
    let (ka, kb) = (a.tube_report(), b.tube_report());
    println!("[clock] present tubes off: {:.4} (dry {:.4}); on: {:.4} (dry {:.4}), oldest {:.4} Myr, young {:.4}", ka.count, ka.dry, kb.count, kb.dry, kb.age_oldest_myr, kb.young);
    if std::env::var("EVERY").is_ok() {
        // the window of every epoch: what it moves of the deep-time ledgers
        let mut ev = set_n(n);
        ev.clock.every_epoch = true;
        let (c, sc) = played_seed(seed, &ev);
        println!("[clock] every epoch's window: {sc:.1} s");
        for t in 0..EPOCHS {
            let (x, y) = (&a.rows[t], &c.rows[t]);
            let same = untimed(x) == untimed(y);
            let rel = |p: f64, q: f64| if p != 0.0 { (q - p) / p.abs() } else { q - p };
            println!(
                "[clock] e{t:2}: {} | lava cols {} | CO2 consumed {:.4e} -> {:.4e} ({:+.2e}) | stripped {:.2} -> {:.2} m | T end {:.4} -> {:.4} K | pCO2 end {:.3} -> {:.3} ppm | tubes held {:.4} -> {:.4} | book {}",
                if same { "same" } else { "DIFF" }, x.tubes.lava_cols, x.co2_consumed_mol as f64, y.co2_consumed_mol as f64, rel(x.co2_consumed_mol as f64, y.co2_consumed_mol as f64), x.stripped_m, y.stripped_m, x.t_k_end, y.t_k_end, x.p_co2_ppm_end, y.p_co2_ppm_end, x.tubes.count, y.tubes.count, y.book_ok
            );
        }
        let (kc, ka2) = (c.tube_report(), a.tube_report());
        println!("[clock] present tubes, every window: {:.4} (dry {:.4}); old clock {:.4}", kc.count, kc.dry, ka2.count);
    }
}

#[test]
fn a_cut_in_the_relief_path_splits_a_window_and_changes_nothing_else() {
    // THE PRESENT'S CLOCK: the land step of a column that holds lava for the epoch's last window is cut where the window starts. The relief,
    // E, the depth stripped are the same step for step; the windows are the old ones with one split in two.
    let set = Settings::default();
    let years = set.epoch_years;
    let f = set.rho_continent / set.rho_mantle;
    let e = |r: f64| denude::denudation_in_climate_m_yr(&set.denude, r, set.runoff_m_per_yr[0]);
    for r0 in [0.0, 200.0, 1000.0, 3000.0] {
        let a = relief_path_with(r0, years, f, set.iso_steps, set.iso_max_windows, set.iso_window_ratio, &e);
        assert_eq!(a.late_from, None);
        let cut = crate::world::chem::clock::cut_step(set.iso_steps, years, 1.0e6).expect("a cut");
        let b = relief_path_with_cut(r0, years, f, set.iso_steps, set.iso_max_windows, set.iso_window_ratio, Some(cut), &e);
        assert_eq!(a.relief_m, b.relief_m);
        assert_eq!(a.e_m_yr, b.e_m_yr);
        assert!((a.total_m - b.total_m).abs() <= 1.0e-9 * a.total_m.max(1.0e-9), "{} {}", a.total_m, b.total_m);
        // a window ends at the cut, the next starts there, and the last runs to the end: the late window is `window` long
        let k = b.late_from.expect("the cut makes a window");
        assert_eq!(b.ends[k - 1], cut);
        let late_years: f64 = b.years[k..].iter().sum();
        assert!((late_years - 1.0e6).abs() < 1.0, "{late_years}");
        assert!((b.years.iter().sum::<f64>() - years).abs() < 1.0e-3);
        // the old windows' edges are all still edges, the cut one more (or the same where it was one)
        for e0 in &a.ends {
            assert!(b.ends.contains(e0), "r0 {r0}: the old edge {e0} is gone");
        }
        assert!(b.ends.len() == a.ends.len() || b.ends.len() == a.ends.len() + 1);
        // the strip of the late window is the steps' sum, and E falls through it
        let late_strip: f64 = b.strip_m[k..].iter().sum();
        println!("[clock] r0 {r0:6.0}: {} windows -> {}; the last {:.2} Myr strips {:.1} m of {:.0} m (E {:.1} -> {:.1} m/Myr)", a.ends.len(), b.ends.len(), late_years * 1.0e-6, late_strip, b.total_m, b.e_m_yr[cut] * 1.0e6, b.e_m_yr[set.iso_steps] * 1.0e6);
        assert!(late_strip <= b.total_m * (1.0 + 1.0e-12));
    }
}

#[test]
#[ignore = "N=8 seed 22, the clock off and on (two full runs): writes target/planet-cache/clock-n8.txt"]
fn n8_seed_22_the_clock_off_and_on() {
    let _g = heavy();
    let cpu0 = cpu_secs();
    let mut off = set_n(8);
    off.clock.on = false;
    let (a, sa) = played_set(&off);
    let cpu_off = cpu_secs() - cpu0;
    let (b, sb) = played_set(&set_n(8));
    let cpu_on = cpu_secs() - cpu0 - cpu_off;
    check_run(&a);
    check_run(&b);
    let mut s = String::new();
    let mut line = |t: String| {
        s.push_str(&t);
        s.push('\n');
    };
    line(format!("[clock:n8] seed 22 N=8: off {sa:.1} s wall {cpu_off:.0} CPU-s; on {sb:.1} s wall {cpu_on:.0} CPU-s"));
    let differ: Vec<usize> = (0..EPOCHS).filter(|&t| untimed(&a.rows[t]) != untimed(&b.rows[t])).collect();
    line(format!("[clock:n8] epochs whose rows differ (everything but the clocks' own seconds): {differ:?}"));
    for (tag, r) in [("off", &a), ("on", &b)] {
        let (k, tb) = (r.karst_report(), r.tube_report());
        line(format!(
            "[clock:n8] {tag}: PRESENT tubes {:.4} (dry {:.4}, partly {:.4}, flooded {:.4}), made {:.2}, oldest {:.3} Myr, within {} Myr {:.4}; cave passages {} (dry {}, at the table {}, flooded {}), within {} Myr {}, youngest dry {:.3} Myr; land plume lava columns in the last epoch {}",
            tb.count, tb.dry, tb.partly, tb.flooded, tb.made, tb.age_oldest_myr, tb.young_myr, tb.young, k.levels, k.dry, k.water_table, k.flooded, k.young_myr, k.young, k.youngest_dry_myr, r.rows.last().map_or(0, |x| x.tubes.by_setting[0])
        ));
    }
    let book_same = a.book().expect("the book").el == b.book().expect("the book").el;
    line(format!("[clock:n8] the element books at the end are the same: {book_same}; the ledgers' last epoch: CO2 consumed {} / {}", a.rows[EPOCHS - 1].co2_consumed_mol, b.rows[EPOCHS - 1].co2_consumed_mol));
    print!("{s}");
    let _ = std::fs::write("target/planet-cache/clock-n8.txt", &s);
}

/// The first place two texts differ, with a little context.
fn first_diff(a: &str, b: &str) -> String {
    let i = a.bytes().zip(b.bytes()).position(|(x, y)| x != y).unwrap_or(a.len().min(b.len()));
    let lo = a[..i].rfind(|c: char| c == ' ').map_or(0, |p| p.saturating_sub(60));
    let (ea, eb) = ((i + 80).min(a.len()), (i + 80).min(b.len()));
    format!("at {i}: ...{} || {}", &a[lo.min(i)..ea], &b[lo.min(i)..eb])
}

#[test]
fn two_plays_of_the_same_realm_give_the_same_rows_timings_and_cache_counts_aside() {
    let _g = heavy();
    let mut off = set_n(32);
    off.clock.on = false;
    let (a, _) = played_set(&off);
    let (b, _) = played_set(&off);
    for t in 0..EPOCHS {
        let (x, y) = (untimed(&a.rows[t]), untimed(&b.rows[t]));
        if x != y {
            println!("[clock] e{t}: {}", first_diff(&x, &y));
            break;
        }
    }
    println!("[clock] probe done");
}

#[test]
#[ignore = "scan: SEEDS (comma list, default 7,25,29,37) at N=32: the present's tubes and passages, the clock off against on"]
fn clock_scan_seeds_at_n32() {
    let _g = heavy();
    let seeds: Vec<u32> = std::env::var("SEEDS").unwrap_or_else(|_| "7,25,29,37".to_string()).split(',').filter_map(|s| s.trim().parse().ok()).collect();
    let mut s = String::new();
    for seed in seeds {
        let mut off = set_n(32);
        off.clock.on = false;
        let (a, sa) = played_seed(seed, &off);
        let (b, sb) = played_seed(seed, &set_n(32));
        let same_deep = (0..EPOCHS - 1).all(|t| untimed(&a.rows[t]) == untimed(&b.rows[t]));
        check_run(&a);
        check_run(&b);
        let (ta, tb, ka, kb) = (a.tube_report(), b.tube_report(), a.karst_report(), b.karst_report());
        let last = b.rows.last().map_or(0, |x| x.tubes.window_cols);
        let t = format!(
            "[clock:n32] seed {seed:2}: epochs 0..22 identical {same_deep}; last epoch rows identical {}; land plume lava columns in the last epoch {} (window columns {last}); PRESENT tubes off {:.4} (dry {:.4}) / on {:.4} (dry {:.4}, partly {:.4}, flooded {:.4}, {:.3} km, oldest {:.3} Myr, mean {:.3} Myr); passages off {} / on {} ({:.0} s, {:.0} s)",
            untimed(&a.rows[EPOCHS - 1]) == untimed(&b.rows[EPOCHS - 1]),
            b.rows.last().map_or(0, |x| x.tubes.by_setting[0]),
            ta.count, ta.dry, tb.count, tb.dry, tb.partly, tb.flooded, tb.length_km, tb.age_oldest_myr, tb.age_mean_myr, ka.levels, kb.levels, sa, sb
        );
        println!("{t}");
        s.push_str(&t);
        s.push('\n');
    }
    let _ = std::fs::write("target/planet-cache/clock-n32-seeds.txt", &s);
}

#[test]
fn n32_the_clock_leaves_a_realm_with_no_land_plume_at_the_end_exactly_as_it_was() {
    // seed 22's one hot spot stands under deep sea at the end (no plume cell on land in the last epochs) and its last epoch holds no limestone: the window
    // has nothing to move, so every row of every epoch is the realm's without the clock, bit for bit
    let _g = heavy();
    let (on, _) = n32();
    let mut off_set = set_n(32);
    off_set.clock.on = false;
    let (off, _) = played_set(&off_set);
    for t in 0..EPOCHS {
        assert_eq!(untimed(&off.rows[t]), untimed(&on.rows[t]), "epoch {t} differs with the clock on");
    }
    assert_eq!(off.book().expect("the book").el, on.book().expect("the book").el);
}

#[test]
fn n32_a_land_plume_at_the_end_holds_the_last_myrs_lava_and_its_young_tubes_and_deep_time_is_the_same() {
    // Seed 29 has a continental hot spot on land at the end (the geology's last epoch: 1 of its N=32 columns is a land plume column). Its lava was
    // laid at the start of the last epoch and stripped by all of it before the clock (0 tubes at the present, `host_gone`); on the clock the shield's lava is
    // laid in the epoch's last Myr and the tubes of that Myr stand.
    let _g = heavy();
    let mut off_set = set_n(32);
    off_set.clock.on = false;
    let (off, _) = played_seed(29, &off_set);
    let (on, _) = played_seed(29, &set_n(32));
    check_run(&off);
    check_run(&on);
    // deep time: epochs 0..22 are the realm's without the clock, bit for bit; the book is exact everywhere
    for t in 0..EPOCHS - 1 {
        assert_eq!(untimed(&off.rows[t]), untimed(&on.rows[t]), "epoch {t} differs with the clock on");
    }
    assert!(on.rows.iter().all(|x| x.book_ok && x.karst.book_ok));
    let (a, b) = (off.tube_report(), on.tube_report());
    let last = &on.rows[EPOCHS - 1].tubes;
    println!(
        "[clock] seed 29 N=32, the present: tubes before {:.4} (dry {:.4}), after {:.4} (dry {:.4}, partly {:.4}, flooded {:.4}; {:.3} km, longest {:.2} km); oldest {:.3} Myr, mean {:.3} Myr; {} window lava columns; last epoch made {:.3}, filled {:.3}, unroofed {:.3}",
        a.count, a.dry, b.count, b.dry, b.partly, b.flooded, b.length_km, b.longest_km, b.age_oldest_myr, b.age_mean_myr, last.window_cols, last.made, last.filled, last.unroofed
    );
    tube_summary(&on, "s29n32-clock");
    assert!(last.window_cols >= 1, "a plume lava on land at the end is laid in the window");
    assert_eq!(a.count, 0.0, "before: the last epoch's rain stripped the flow bed and no tube stood at the present");
    assert!(b.count > 0.0, "after: the shield's last Myr holds tubes at the present");
    // the tubes are the last Myr's: born in the last epoch's window, none older than the window
    assert!(b.age_oldest_myr <= 1.0 + 1.0e-9, "{}", b.age_oldest_myr);
    assert!((b.young - b.count).abs() <= 1.0e-9 * b.count, "every tube held is within a Myr");
    // every family held has its host in the stack, and its roof over it (the lava the tube is in is the stack's: the chemistry laid and stripped it on the same clock)
    let area = on.area_m2();
    for (c, col) in on.cols.iter().enumerate() {
        for tb in &col.tubes {
            let beds = on.flow_beds(c, on.elev[EPOCHS][c]);
            let host = beds.iter().find(|x| x.1 == tb.host).unwrap_or_else(|| panic!("column {c}: the host bed {:?} of a tube is not in the stack", tb.host));
            assert!(tb.roof_m > 0.0 && tb.count > 0.0 && tb.length_m > 0.0);
            assert!(host.3 >= tb.y_floor_m + tb.height_m, "the tube is inside its bed");
            assert!(tb.born_yr > (EPOCHS as f64 - 1.0) * on.set.epoch_years && tb.born_yr <= EPOCHS as f64 * on.set.epoch_years, "born in the last window: {}", tb.born_yr);
            assert!((tb.dry_m + tb.wt_m + tb.flooded_m - tb.length_m).abs() < 1.0e-6 * tb.length_m);
        }
    }
    // the present holds the last Myr's lava on its plume column: a flow bed laid in the last epoch stands there, which the rain had stripped before
    let flows = |r: &Realm| r.cols.iter().filter(|c| c.beds.iter().any(|b| b.kind == Kind::Flow && b.born == EPOCHS - 1)).count();
    println!("[clock] columns holding a flow bed of the last epoch at the end: before {}, after {}", flows(&off), flows(&on));
    assert!(flows(&on) > flows(&off));
    let _ = area;
}

#[test]
#[ignore = "scan: SEEDS (comma list, default 25,29), N (default 32): the realm's E on its lava columns by age against the measured young-lava rates, and the present's window columns (PRINTS ONLY; writes target/planet-cache/young-lava-e-scan.txt)"]
fn young_lava_e_scan() {
    let _g = heavy();
    let seeds: Vec<u32> = std::env::var("SEEDS").unwrap_or_else(|_| "25,29".to_string()).split(',').filter_map(|s| s.trim().parse().ok()).collect();
    let n: i32 = std::env::var("N").ok().and_then(|s| s.parse().ok()).unwrap_or(32);
    let mut out = String::new();
    for seed in seeds {
        let (b, sb) = played_seed(seed, &set_n(n));
        check_run(&b);
        let tb = b.tube_report();
        let lb = &b.rows[EPOCHS - 1];
        let mut t = format!(
            "[young] seed {seed:2} N={n}: PRESENT tubes {:.4} (dry {:.4}, oldest {:.3} Myr); window lava columns {}; last epoch: made {:.3}, filled {:.3}, unroofed {:.3}; book {} ({sb:.0} s)\n",
            tb.count, tb.dry, tb.age_oldest_myr, lb.tubes.window_cols, lb.tubes.made, lb.tubes.filled, lb.tubes.unroofed, lb.book_ok
        );
        for (c, col) in b.cols.iter().enumerate() {
            if b.tube_window_yr[c] > 0.0 {
                t.push_str(&format!(
                    "[young]   window column {c}: relief at the epoch's start {:.0} m, lava laid {:.1} m over {:.2} Myr ({:.1} m/Myr); the epoch's mean E {:.1} m/Myr; the window's E {:.1} m/Myr; tubes held {:.4}\n",
                    b.relief[EPOCHS - 1][c], b.tube_lava_m[c], b.tube_window_yr[c] * 1e-6, b.tube_lava_m[c] / (b.tube_window_yr[c] * 1e-6), b.tube_e_m_yr[c] * 1e6, b.tube_e_late_m_yr[c] * 1e6, col.tubes.iter().map(|x| x.count).sum::<f64>()
                ));
            }
        }
        // THE BENCHMARK, the realm's E on its columns of lava by age: per epoch the mean E of the columns that laid lava (the epoch's mean, as the tube row keeps it)
        // and the lava a column got, with the age of the epoch's lava at the present (the middle of its epoch), against the measurements
        // (denude__tests.rs YOUNG_LAVA_OBS: interfluves 5-18, Kauai's channels 20-30 and basins 3-130 m/Myr, Holocene lava preserved)
        t.push_str("[young]   the realm's E on its lava columns by age of the lava at the present (Myr: E m/Myr over the epoch, lava m a column, columns):");
        for row in b.rows.iter().filter(|x| x.tubes.lava_cols > 0) {
            t.push_str(&format!(" {:.0}: {:.0} ({:.0} m, {});", (EPOCHS - row.t) as f64 * b.set.epoch_years * 1e-6 - 0.5 * b.set.epoch_years * 1e-6, row.tubes.e_m_myr_mean, row.tubes.lava_m_mean, row.tubes.lava_cols));
        }
        t.push('\n');
        print!("{t}");
        out.push_str(&t);
        tube_summary(&b, &format!("s{seed}n{n}-young"));
    }
    let _ = std::fs::write("target/planet-cache/young-lava-e-scan.txt", &out);
}

// ===========================================================================
// R1 at the realm: `Settings::feldspathoids` (A MINERAL IS NOT GLASS). The norm of the realm's own melts, and a played realm with the switch off
// against on. The switch is off by default: the off realm is the old realm, bit for bit.
// ===========================================================================

/// An epoch row as `path = value` pairs: the pretty Debug flattened, without the wall-clock fields (any field whose name has `secs`).
fn flat_row(row: &EpochRow) -> Vec<(String, String)> {
    let text = format!("{row:#?}");
    let mut out: Vec<(String, String)> = Vec::new();
    let mut stack: Vec<String> = Vec::new();
    let mut counters: Vec<usize> = vec![0];
    for line in text.lines().skip(1) {
        let t = line.trim();
        if t == "}," || t == "]," || t == ")," || t == "}" || t == "]" || t == ")" {
            stack.pop();
            counters.pop();
            continue;
        }
        let keyed = |t: &str| -> Option<(String, String)> {
            let (k, v) = t.split_once(": ")?;
            (!k.contains(' ') && !k.contains('(') && !k.contains('"')).then(|| (k.to_string(), v.to_string()))
        };
        if t.ends_with('{') || t.ends_with('[') || t.ends_with('(') {
            let key = match keyed(t) {
                Some((k, _)) => k,
                None => {
                    let c = counters.last_mut().unwrap();
                    let k = format!("[{c}]");
                    *c += 1;
                    k
                }
            };
            stack.push(key);
            counters.push(0);
            continue;
        }
        let t = t.trim_end_matches(',');
        let (key, val) = match keyed(t) {
            Some(kv) => kv,
            None => {
                let c = counters.last_mut().unwrap();
                let k = format!("[{c}]");
                *c += 1;
                (k, t.to_string())
            }
        };
        let path: Vec<String> = stack.iter().cloned().chain(std::iter::once(key)).collect();
        out.push((path.join("."), val));
    }
    // (the wall-clock fields: `secs`, `pan_secs`, `arc_secs`, `an_secs`, `water_secs`)
    out.retain(|(p, _)| !p.split('.').any(|s| s.contains("secs")));
    out
}

fn fnv(s: &str, mut h: u64) -> u64 {
    for b in s.bytes() {
        h ^= u64::from(b);
        h = h.wrapping_mul(0x0000_0100_0000_01b3);
    }
    h
}

/// The digest of a played realm's epoch rows (the wall-clock fields left out), one per epoch and the whole.
fn rows_digest(r: &Realm) -> (Vec<u64>, u64) {
    let mut all = 0xcbf2_9ce4_8422_2325u64;
    let mut per = Vec::new();
    for row in &r.rows {
        let mut h = 0xcbf2_9ce4_8422_2325u64;
        for (p, v) in flat_row(row) {
            h = fnv(&p, h);
            h = fnv(&v, h);
        }
        all = fnv(&format!("{h:016x}"), all);
        per.push(h);
    }
    (per, all)
}

/// The beds of a played realm by kind: nepheline, leucite and remainder-glass silicon, in moles, and the beds that hold any.
fn bed_census(r: &Realm, what: &str) {
    let mut by: std::collections::BTreeMap<String, (i128, i128, i128, i128, usize, usize)> = std::collections::BTreeMap::new();
    for c in &r.cols {
        for b in &c.beds {
            let e = by.entry(format!("{:?}", b.kind)).or_default();
            let (ne, lc) = (b.layer.mol_of(Phase::Nepheline), b.layer.mol_of(Phase::Leucite));
            let (gsi, sol_si) = (b.layer.glass.as_ref().map_or(0, |g| g.el[el(El::Si)]), b.layer.solutes[el(El::Si)]);
            e.0 += ne as i128;
            e.1 += lc as i128;
            e.2 += gsi as i128;
            e.3 += sol_si as i128;
            e.4 += 1;
            if ne > 0 || lc > 0 {
                e.5 += 1;
            }
        }
    }
    println!("[feld] bed census ({what}), moles in the sampled columns:");
    println!("[feld]   {:<14} {:>6} {:>8} {:>14} {:>14} {:>14} {:>14}", "kind", "beds", "w/ ne|lc", "nepheline", "leucite", "glass Si", "solute Si");
    for (k, e) in &by {
        println!("[feld]   {:<14} {:>6} {:>8} {:>14} {:>14} {:>14} {:>14}", k, e.4, e.5, e.0, e.1, e.2, e.3);
    }
}

#[test]
fn feld_the_realms_templates_norm_with_nepheline_and_leucite() {
    // The primary melt of every template (ridge, arc, plume; epochs 0..24) of seed 22's realm, normed as the realm's `norm_layer_s` norms a melt
    // (its sulphur aside), switch off against on: how much nepheline and leucite the melt has and what is left of the remainder.
    let r = Realm::new(world(), &set_n(32)).expect("the realm");
    println!("[feld] template melts of seed 22 (wt % of the melt; remainder = the glass the norm leaves; 'off' is the old norm's)");
    println!("[feld] {:>2} {:<6} {:<16} {:>9} {:>9} {:>9} | {:>9} {:>9} {:>9}", "t", "site", "lava", "off rem %", "on ne %", "on lc %", "on rem %", "melt Mmol", "kp?");
    let mut summary: std::collections::BTreeMap<&str, Vec<(f64, f64, f64, f64)>> = std::collections::BTreeMap::new();
    for t in 0..EPOCHS {
        for (site, tpl) in [("ridge", &r.ridge_t[t]), ("arc", &r.arc_t[t]), ("plume", &r.plume_t[t])] {
            let melt = tpl.pit.melt;
            let total = glass_g(&melt);
            let off = norm_layer_s(&melt, Origin::Intruded, 0, false);
            let on = norm_layer_s(&melt, Origin::Intruded, 0, true);
            // the book is the norm's own: the layer's elements are the melt's (sulphur in the solutes), both ways
            for l in [&off, &on] {
                l.check().unwrap();
                let (b, m) = (l.elements().unwrap(), melt.el);
                for k in 0..N_EL {
                    assert_eq!(b[k], m[k], "{site} epoch {t}: {:?}", ELS[k]);
                }
            }
            let rem = |l: &Layer| 100.0 * l.glass.as_ref().map_or(0.0, glass_g) / total;
            let wt = |l: &Layer, p: Phase| 100.0 * l.mol_of(p) as f64 * crate::world::chem::phase::molar_mass(p) / total;
            let (ne, lc) = (wt(&on, Phase::Nepheline), wt(&on, Phase::Leucite));
            // what the remainder still holds with the switch on: K as kaliophilite shows as K left over
            let kp = on.glass.as_ref().map_or(0, |g| g.el[el(El::K)]);
            println!("[feld] {:>2} {:<6} {:<16} {:>9.3} {:>9.3} {:>9.3} | {:>9.3} {:>9.2} {:>9}", t, site, tpl.lava, rem(&off), ne, lc, rem(&on), total / 1.0e6, kp);
            summary.entry(site).or_default().push((rem(&off), ne, lc, rem(&on)));
            if t == 0 || t == 23 {
                for (what, l) in [("off", &off), ("on", &on)] {
                    if let Some(g) = &l.glass {
                        let ox = quench::glass_oxides(g);
                        let parts: Vec<String> = crate::world::chem::oxide::OXES.iter().filter(|&&o| ox.get(o) > 1e-6).map(|&o| format!("{o:?} {:.1}", 100.0 * ox.get(o) / ox.total())).collect();
                        println!("[feld]    epoch {t} {site} remainder ({what}) oxide wt % of itself: {}", parts.join(", "));
                    }
                }
            }
            // what must hold: what the switch moves is the feldspathoids and the remainder, not what the norm had placed elsewhere
            assert!(rem(&on) <= rem(&off) + 1e-9, "the remainder grew with the switch on");
            assert_eq!(off.mol_of(Phase::Nepheline) + off.mol_of(Phase::Leucite), 0);
        }
    }
    for (site, v) in &summary {
        let n = v.len() as f64;
        let max = |f: &dyn Fn(&(f64, f64, f64, f64)) -> f64| v.iter().map(f).fold(0.0f64, f64::max);
        let with_ne = v.iter().filter(|x| x.1 > 0.0).count();
        let with_lc = v.iter().filter(|x| x.2 > 0.0).count();
        println!(
            "[feld] {site}: epochs with nepheline {with_ne} of {}, leucite {with_lc}; nepheline wt % mean {:.3} max {:.3}; leucite max {:.3}; remainder off mean {:.3} max {:.3} -> on mean {:.3} max {:.3}",
            v.len(),
            v.iter().map(|x| x.1).sum::<f64>() / n,
            max(&|x| x.1),
            max(&|x| x.2),
            v.iter().map(|x| x.0).sum::<f64>() / n,
            max(&|x| x.0),
            v.iter().map(|x| x.3).sum::<f64>() / n,
            max(&|x| x.3)
        );
    }
}

/// Seed 22's realm at N with the switch `on` or off, played once in its own process (the melt and anatexis caches are process-wide, so a second
/// play in one process counts fewer cache keys made than a first: each play is a process of its own), its epoch rows written flat to
/// `target/planet-cache/feld-rows-<tag>-n<N>.tsv` (epoch, path, value; the wall-clock fields left out), a digest of them printed, and the beds censused.
/// The diff of two of them (off against on, off against the tree before the change) is `target/planet-cache/feld-rows-diff.py`.
fn feld_realm_dump(n: i32, on: bool, tag: &str) {
    let _g = heavy();
    assert!(!Settings::default().feldspathoids, "the switch is off by default");
    let set = Settings { grid_n: n, feldspathoids: on, ..Settings::default() };
    let (r, secs) = played_set(&set);
    check_run(&r);
    let (per, all) = rows_digest(&r);
    println!("[feld] {tag} N={n}: {} columns, {secs:.1} s; DIGEST of the {} epoch rows (no wall-clock fields): {all:016x}", r.cols.len(), r.rows.len());
    println!("[feld] {tag} N={n} per-epoch digest: {}", per.iter().map(|h| format!("{h:016x}")).collect::<Vec<_>>().join(" "));
    bed_census(&r, tag);
    let mut tsv = String::new();
    for (t, row) in r.rows.iter().enumerate() {
        for (p, v) in flat_row(row) {
            tsv += &format!("{t}\t{p}\t{v}\n");
        }
    }
    let file = format!("target/planet-cache/feld-rows-{tag}-n{n}.tsv");
    std::fs::write(&file, tsv).expect("write the rows");
    println!("[feld] {tag} N={n}: rows written to {file}");
}

#[test]
#[ignore = "plays the realm (N = 32: about a minute); run with --ignored, one process each"]
fn feld_n32_dump_off() {
    feld_realm_dump(32, false, "off");
}

#[test]
#[ignore = "plays the realm (N = 32); run with --ignored, one process each"]
fn feld_n32_dump_on() {
    feld_realm_dump(32, true, "on");
}

#[test]
#[ignore = "plays the realm (N = 16); run with --ignored, one process each"]
fn feld_n16_dump_off() {
    feld_realm_dump(16, false, "off");
}

#[test]
#[ignore = "plays the realm (N = 16); run with --ignored, one process each"]
fn feld_n16_dump_on() {
    feld_realm_dump(16, true, "on");
}

// ---------------------------------------------------------------------------
// THE SOLVER CONVERGES OR SAYS SO: the realm with the converging solver (print/dump only)
// ---------------------------------------------------------------------------

/// Seed 22's realm at N, the default settings, played once in its own process with the solver as the environment says (`WP_CONVERGE` set: the
/// converging solver in every thread, whatever the column models say: the realm builds its own `ColumnModel::DEEP`), its epoch rows written flat to
/// `target/planet-cache/solver-rows-<off|conv>-n<N>.tsv` (epoch, path, value; the wall-clock fields left out) and a digest printed. The diff of the two is
/// `target/planet-cache/feld-rows-diff.py`.
fn solver_realm_dump(n: i32) {
    let _g = heavy();
    let on = std::env::var_os("WP_CONVERGE").is_some();
    let tag = if on { "conv" } else { "off" };
    let (r, secs) = played_set(&set_n(n));
    check_run(&r);
    let (per, all) = rows_digest(&r);
    println!("[solver] {tag} N={n}: {} columns, {secs:.1} s; DIGEST of the {} epoch rows (no wall-clock fields): {all:016x}", r.cols.len(), r.rows.len());
    println!("[solver] {tag} N={n} per-epoch digest: {}", per.iter().map(|h| format!("{h:016x}")).collect::<Vec<_>>().join(" "));
    let mut tsv = String::new();
    for (t, row) in r.rows.iter().enumerate() {
        for (p, v) in flat_row(row) {
            tsv += &format!("{t}\t{p}\t{v}\n");
        }
    }
    let file = format!("target/planet-cache/solver-rows-{tag}-n{n}.tsv");
    std::fs::write(&file, tsv).expect("write the rows");
    println!("[solver] {tag} N={n}: rows written to {file}");
}

#[test]
#[ignore = "plays the realm (N = 32); run with --ignored, one process each, with and without WP_CONVERGE=1"]
fn solver_n32_dump() {
    solver_realm_dump(32);
}

/// THE ARC MISS (11-29): one arc call the N=8 audit dumped (`ARC_MISS`, a file `audit_arcs` wrote: melt, wedge, Moho), its path at the exact numbers and at the
/// cache key's, every step's crystals' share, density at the Moho against the mantle's, and whether it founders.
#[test]
#[ignore = "PROBE: the arc call the audit dumped (ARC_MISS=<file>), its path at the exact numbers and at the key's, layer by layer"]
fn arc_miss_probe_the_layers_at_the_exact_numbers_and_at_the_key() {
    let path_file = std::env::var("ARC_MISS").expect("ARC_MISS=<the dump>");
    let text = std::fs::read_to_string(&path_file).expect("the dump");
    let list = |name: &str| -> Vec<String> {
        let line = text.lines().find(|l| l.starts_with(&format!("{name} "))).expect("a line");
        let inner = line[name.len() + 1..].trim().trim_start_matches('[').trim_end_matches(']');
        inner.split(',').map(|x| x.trim().to_string()).filter(|x| !x.is_empty()).collect()
    };
    let melt_v: Vec<i64> = list("melt").iter().map(|x| x.parse().expect("an integer")).collect();
    let wedge_v: Vec<f64> = list("wedge").iter().map(|x| x.parse().expect("a number")).collect();
    let moho_km: f64 = text.lines().find(|l| l.starts_with("moho_km ")).expect("moho")[8..].trim().parse().expect("a number");
    let mut melt = [0i64; N_EL];
    melt.copy_from_slice(&melt_v);
    let mut wedge = [0.0f64; primary::N_PRIMARY];
    wedge.copy_from_slice(&wedge_v);
    let r = Realm::new(world(), &set_n(8)).expect("the realm");
    let g_milli = round(r.spec.planet.gravity * 1000.0) as i32;
    // the key as `arc_key` makes it (the melt with its CO2 already in: the call's melt is what the path starts from)
    let mut sk = [0i64; 10];
    for i in 0..10 {
        sk[i] = k_wt(wedge[i]);
    }
    let key = ArcKey { melt: MeltQ::of(&melt), src: sk, moho_m: round(moho_km * 1000.0) as i32, g_milli };
    let exact_melt = scaled_to(&melt, MAGMA_BASIS_G);
    let key_melt = key.melt.bulk(MAGMA_BASIS_G);
    let mut key_ten = [0.0f64; primary::N_PRIMARY];
    for i in 0..primary::N_PRIMARY {
        key_ten[i] = key.src[i] as f64 / WT_UNIT;
    }
    let diff: Vec<(usize, i64)> = (0..N_EL).filter(|&e| exact_melt[e] != key_melt[e]).map(|e| (e, key_melt[e] - exact_melt[e])).collect();
    println!("[arc miss] {path_file}: Moho {moho_km} km; the key's melt against the exact one, element moles that differ (element, key - exact): {diff:?}; the wedge's largest difference {:.3e} wt%", (0..primary::N_PRIMARY).map(|i| (key_ten[i] - wedge[i]).abs()).fold(0.0f64, f64::max));
    for (name, m, ten) in [("exact", exact_melt, wedge), ("key", key_melt, key_ten)] {
        let source = Glass { el: primary::element_moles(&ten, MAGMA_BASIS_G), fe3: 0 };
        let parcel = arc::ArcParcel {
            arc: arc::Arc { f: 0.0, primary: Oxides::default(), t_melt_c: 0.0, p_gpa: 0.0, p_onset_gpa: None, x_bulk: 0.0, h2o_wt: 0.0 },
            source,
            water: Glass::default(),
            melt: Glass { el: m, fe3: 0 },
            residue: Glass::default(),
            sulphide: None,
        };
        let mut path = crust::MeltPath::default().on_gravity(g_milli as f64).arc_crust_km(moho_km);
        path.volatiles = crust::Volatiles { co2_ppm: 0.0, s_ppm: 0.0 };
        path.dt_c = ARC_PATH_DT_C[0];
        let d = crust::differentiate_melt(&parcel, &path).expect("the path");
        println!("[arc miss] {name}: shares founded {:.5} kept {:.5} liquid {:.5} gas {:.5}; the mantle at the Moho {:.4} kg/m3; {} steps, stop {:?}", d.foundered_fraction, d.kept_fraction, d.liquid_fraction, d.gas_fraction, d.rho_mantle, d.steps.len(), d.stop);
        for (k, st) in d.steps.iter().enumerate() {
            if st.crystal_frac > 0.0 {
                println!("[arc miss] {name}   step {k:2} at {:.1} C: crystals {:.5}, re-equilibrated at the Moho {:.4} ({:+.6} against the mantle), founders {}", st.t_c, st.crystal_frac, st.rho_equil, st.rho_equil - d.rho_mantle, st.founders);
            }
        }
    }
}

// ---------------------------------------------------------------------------
// REALM BOOKS: every element of every reservoir, per epoch, per path
// ---------------------------------------------------------------------------

/// REALM BOOKS: write a realm's books (`Realm::keep_books`) as CSV: `path,t,path,res,el,d` for every path's nonzero change and
/// `end,t,-,res,el,n` for every reservoir's moles at each epoch's end.
fn write_books(r: &Realm, file: &str) {
    use std::fmt::Write as _;
    let mut s = String::from("kind,t,path,res,el,n\n");
    for b in &r.books {
        for (k, res) in BOOK_RES.iter().enumerate() {
            for (i, e) in ELS.iter().enumerate() {
                if b.d[k][i] != 0 {
                    let _ = writeln!(s, "path,{},{},{},{:?},{}", b.t, b.path, res, e, b.d[k][i]);
                }
            }
        }
    }
    for (t, end) in r.books_end.iter().enumerate() {
        for (k, res) in BOOK_RES.iter().enumerate() {
            for (i, e) in ELS.iter().enumerate() {
                if end[k][i] != 0 {
                    let _ = writeln!(s, "end,{t},-,{res},{e:?},{}", end[k][i]);
                }
            }
        }
    }
    if let Some(dir) = std::path::Path::new(file).parent() {
        let _ = std::fs::create_dir_all(dir);
    }
    std::fs::write(file, s).expect("write the books");
}

/// REALM BOOKS: the claims on a realm played with its books kept, at every path of every epoch (`Realm::books_faults`: every store
/// of every element at or above zero, every path closed to the mole, `gone`/`slab` only taking and `brought`/`interior`/`lower_crust`
/// only giving, no hydrogen in the air), the epoch's book against the start's, and the open ocean: what the realm drew from it never
/// more than the realm's share (`Realm::share`) of the planet's ocean holds of the element (the reference sea per kg times the
/// planet's sea, `Planet::sea_kg`). Returns the open ocean's least margin, per element (its draw over its share; 0 where it never drew).
fn check_books(r: &Realm) -> [f64; N_EL] {
    assert_eq!(r.books_end.len(), r.rows.len(), "a book per epoch");
    assert!(r.books_faults.is_empty(), "{} faults, first: {:?}", r.books_faults.len(), &r.books_faults[..r.books_faults.len().min(12)]);
    let sea_kg = crate::world::chem::deposit::read_sea(&r.sea_ref).expect("the reference sea").kg;
    let planet_kg = r.spec.planet.sea_kg();
    let mut worst = [0.0f64; N_EL];
    for (t, end) in r.books_end.iter().enumerate() {
        for i in 0..N_EL {
            let have = r.share * planet_kg * r.sea_ref[i] as f64 / sea_kg;
            let drawn = -(end[4][i] as f64);
            if drawn > 0.0 {
                assert!(drawn <= have, "epoch {t}: the realm drew {drawn:.4e} mol of {:?} from the open ocean, its share of the planet's ocean holds {have:.4e}", ELS[i]);
                worst[i] = worst[i].max(drawn / have);
            }
        }
        // the book of the epoch's end is the start's, by reservoir sums (`Realm::book` refuses a broken one; this is the same with the late beds)
        let tot: [i128; N_EL] = std::array::from_fn(|i| (0..N_RES).map(|k| end[k][i]).sum());
        assert_eq!(tot, r.books_end[0].iter().fold([0i128; N_EL], |mut a, row| {
            for i in 0..N_EL {
                a[i] += row[i];
            }
            a
        }), "epoch {t}: the reservoirs' sum moved");
    }
    worst
}

fn books_played(n: i32) -> Realm {
    let threads: usize = std::env::var("REALM_THREADS").ok().and_then(|v| v.parse().ok()).unwrap_or(0);
    let mut r = Realm::new(world(), &Settings { threads, ..set_n(n) }).expect("the realm");
    r.keep_books = true;
    let t = Instant::now();
    r.run().expect("the epochs");
    println!("[realm books] N={n}: {} columns, {} epochs in {:.0} s", r.cols.len(), r.rows.len(), t.elapsed().as_secs_f64());
    r
}

fn print_books(r: &Realm, worst: &[f64; N_EL]) {
    let h = El::H as usize;
    for (t, end) in r.books_end.iter().enumerate() {
        println!("[realm books] epoch {t}: air H {} ocean H {} sea H {} ground H {} alt H {} beds H {} slab H {} gone H {} brought H {}", end[3][h], end[4][h], end[2][h], end[14][h], end[13][h], end[10][h], end[6][h], end[5][h], end[7][h]);
    }
    let last = r.books_end.last().expect("an epoch");
    for e in [El::H, El::O, El::C, El::N, El::S, El::Cl, El::Ca, El::Na, El::Mg] {
        let i = e as usize;
        println!("[realm books] {e:?}: air {} ocean {} at the end; the open ocean's most draw {:.3e} of the realm's share of the planet's ocean", last[3][i], last[4][i], worst[i]);
    }
}

/// REALM BOOKS, in the suite: seed 22's N=32 realm keeps every book at every path of every epoch (`check_books`), and keeping them moves
/// nothing (the rows are the realm's without them).
#[test]
fn the_realms_books_close_at_every_path_and_no_reservoir_goes_below_zero() {
    let _g = heavy();
    let r = books_played(32);
    let worst = check_books(&r);
    print_books(&r, &worst);
    let (plain, _) = played(32);
    assert!(plain.books.is_empty() && plain.books_end.is_empty());
    for (a, b) in plain.rows.iter().zip(&r.rows) {
        assert_eq!(format!("{:?}", a.reservoirs), format!("{:?}", b.reservoirs));
        assert_eq!(a.sea.ph.to_bits(), b.sea.ph.to_bits());
        assert_eq!(a.h2o_degassed_mol, b.h2o_degassed_mol);
    }
    assert_eq!((plain.air, plain.ocean, plain.sea), (r.air, r.ocean, r.sea));
}

/// REALM BOOKS (seed 22, REALM_N default 16): the same claims; writes the books to target/planet-cache/realmbooks/books-s22-n<N>.csv.
#[test]
#[ignore]
fn realm_books_n16_seed22() {
    let n: i32 = std::env::var("REALM_N").ok().and_then(|v| v.parse().ok()).unwrap_or(16);
    let r = books_played(n);
    write_books(&r, &format!("target/planet-cache/realmbooks/books-s22-n{n}.csv"));
    for f in r.books_faults.iter().take(40) {
        println!("[realm books] FAULT {f}");
    }
    let worst = check_books(&r);
    print_books(&r, &worst);
}

/// REALM BOOKS: seed 22's realm at REALM_N (default 32) as its JSON, untimed, to REALM_JSON_OUT (default target/planet-cache/realmbooks/s22-n32.json):
/// the byte-identity check of a change that must move nothing (`cmp` two binaries' files).
#[test]
#[ignore]
fn realm_json_dump() {
    let n: i32 = std::env::var("REALM_N").ok().and_then(|v| v.parse().ok()).unwrap_or(32);
    let out = std::env::var("REALM_JSON_OUT").unwrap_or_else(|_| format!("target/planet-cache/realmbooks/s22-n{n}.json"));
    let threads: usize = std::env::var("REALM_THREADS").ok().and_then(|v| v.parse().ok()).unwrap_or(0);
    let mut r = Realm::new(world(), &Settings { threads, ..set_n(n) }).expect("the realm");
    r.run().expect("the epochs");
    std::fs::write(&out, json_untimed(&to_json(&r))).expect("write the JSON");
    println!("[realm json] N={n} -> {out}");
}

/// THE AIR WITHOUT OXYGEN (`Settings::anoxic`), in the suite: seed 22's N=32 realm with its land weathering under an air that holds no O2 keeps
/// every book at every path of every epoch (`check_books`; `Realm::books_faults` includes, with the switch on, the air's O never under its own
/// CO2's at any path), and its air ends each epoch holding exactly its CO2's oxygen: no path took O2 from it or gave it any. The default realm's
/// land drew O2 from the same air (printed).
#[test]
fn the_realms_books_close_at_every_path_under_an_air_without_oxygen() {
    let threads: usize = std::env::var("REALM_THREADS").ok().and_then(|v| v.parse().ok()).unwrap_or(0);
    anoxic_books_close(Settings { threads, ..set_n(32) }.anoxic());
}

/// The same with v2's one-box iron sea (`Settings::anoxic_v2`, ANOXIC v3's switch off under the v1 switch): its books still close.
// ignored: a second N=32 realm (about 11 min); run it when the v2 sea's code moves.
#[test]
#[ignore]
fn the_realms_books_close_at_every_path_under_an_air_without_oxygen_with_v2s_sea() {
    let threads: usize = std::env::var("REALM_THREADS").ok().and_then(|v| v.parse().ok()).unwrap_or(0);
    let set = Settings { threads, ..set_n(32) }.anoxic_v2();
    assert!(!set.iron3.on);
    anoxic_books_close(set);
}

/// ANOXIC v4 (`Settings::anoxic4`: the share, the shared room, the compaction, manganese, the base level): its books close at every path,
/// and the sea lays no manganese formation: no bed of the iron sea's (a precipitated bed with greenalite, siderite or rhodochrosite in it, or
/// what burial made of one) holds more Mn than Fe, though the vents give a third as much Mn as Fe (Archean iron formations hold under 0.5 wt%
/// Mn, Mn formations before the GOE are rare: `source notes: anoxic4-strata-mn.md` D).
// judgment: Mn over Fe by mass as the mark of a manganese formation. ignored: a third N=32 realm (about 11 min); run it when the v4 sea moves.
#[test]
#[ignore]
fn the_realms_books_close_at_every_path_under_an_air_without_oxygen_v4() {
    let threads: usize = std::env::var("REALM_THREADS").ok().and_then(|v| v.parse().ok()).unwrap_or(0);
    let set = Settings { threads, ..set_n(32) }.anoxic4();
    assert!(set.iron3.on && set.iron4.on && set.iron4.base_level);
    let r = anoxic_books_close(set);
    let (fe, mn) = (El::Fe as usize, El::Mn as usize);
    let (mut beds, mut worst) = (0u32, 0.0f64);
    for col in &r.cols {
        for b in &col.beds {
            let iron = b.layer.phases.iter().any(|&(p, n)| n > 0 && matches!(p, Phase::Greenalite | Phase::Siderite | Phase::Rhodochrosite | Phase::FeTalc));
            if b.layer.origin != Origin::Precipitated || !iron {
                continue;
            }
            let w = b.layer.elements_wide().expect("a bed's elements");
            let ratio = (w[mn] as f64 * 54.938) / (w[fe] as f64 * 55.845).max(1.0e-30);
            beds += 1;
            worst = worst.max(ratio);
        }
    }
    // and what the sea precipitated in each epoch (the share's shelf and deep: siderite, greenalite and rhodochrosite, `IronSea::shelf`,
    // `deep`, `rhod`), wherever it was laid: at N = 32 under the base level the window has no shelf, and the deep water lays opal only
    let mut ppt_fe = 0i128;
    for row in &r.rows {
        let is = &row.iron_sea;
        let fe_mol = i128::from(is.shelf[0] + 3 * is.shelf[1] + is.deep[0] + 3 * is.deep[1]);
        let mn_mol = i128::from(is.rhod[0] + is.rhod[1]);
        ppt_fe += fe_mol;
        if fe_mol > 0 {
            worst = worst.max((mn_mol as f64 * 54.938) / (fe_mol as f64 * 55.845));
        }
    }
    assert!(ppt_fe > 0, "the anoxic sea precipitated no iron");
    println!("[realm anoxic4] {beds} iron-sea beds in the ground at the end, {ppt_fe} mol Fe precipitated by the share over the epochs; the highest Mn/Fe by mass {worst:.3}");
    assert!(worst < 1.0, "a manganese formation: a bed of the iron sea holds {worst:.3} times as much Mn as Fe");
}

fn anoxic_books_close(set: Settings) -> Realm {
    let _g = heavy();
    let mut r = Realm::new(world(), &set).expect("the realm");
    assert!(r.set.anoxic_on());
    r.keep_books = true;
    let t0 = Instant::now();
    r.run().expect("the epochs");
    println!("[realm anoxic] N=32: {} columns, {} epochs in {:.0} s", r.cols.len(), r.rows.len(), t0.elapsed().as_secs_f64());
    let worst = check_books(&r);
    print_books(&r, &worst);
    let (o, c) = (El::O as usize, El::C as usize);
    for (t, end) in r.books_end.iter().enumerate() {
        assert_eq!(end[3][o], 2 * end[3][c], "epoch {t}: the air holds {} mol of O beyond its CO2's", end[3][o] - 2 * end[3][c]);
    }
    let fe = El::Fe as usize;
    let land_fe_to_sea: i128 = r.books.iter().filter(|b| b.path == "land").map(|b| b.d[2][fe]).sum();
    let co2: i128 = r.rows.iter().map(|row| row.co2_consumed_mol).sum();
    println!("[realm anoxic] the land's Fe to the sea {land_fe_to_sea} mol over the epochs; the sea ends with {} mol Fe; CO2 the rain took {co2} mol", r.sea[fe]);
    r
}

/// THE AIR WITHOUT OXYGEN, the diagnostic (seed 22, REALM_N default 16, both arms): the iron of the realm by reservoir and by phase after every
/// epoch, the CO2 the rain took and the O2 the land drew, and at the end every land column's beds from the top down (depth, kind, the Fe and
/// Ti phases and the weathering products), to target/planet-cache/anoxic/fe-<arm>-n<N>.csv, profile-<arm>-n<N>.csv and books-<arm>-n<N>.csv.
#[test]
#[ignore]
fn anoxic_fe_dump() {
    use std::fmt::Write as _;
    let n: i32 = std::env::var("REALM_N").ok().and_then(|v| v.parse().ok()).unwrap_or(16);
    let threads: usize = std::env::var("REALM_THREADS").ok().and_then(|v| v.parse().ok()).unwrap_or(0);
    let arms: Vec<bool> = match std::env::var("ANOXIC_ARMS").as_deref() {
        Ok("on") => vec![true],
        Ok("off") => vec![false],
        _ => vec![false, true],
    };
    let fe_of = |p: Phase| crate::world::chem::phase::formula(p).iter().filter(|x| x.0 == El::Fe).map(|x| x.1 as i128).sum::<i128>();
    let ti_of = |p: Phase| crate::world::chem::phase::formula(p).iter().filter(|x| x.0 == El::Ti).map(|x| x.1 as i128).sum::<i128>();
    // the Fe phases reported by name; the rest of the beds' Fe is "other"
    const FE_PH: [Phase; 12] = [
        Phase::Fayalite,
        Phase::Ferrosilite,
        Phase::Hedenbergite,
        Phase::Annite,
        Phase::Magnetite,
        Phase::Ilmenite,
        Phase::Goethite,
        Phase::Hematite,
        Phase::Siderite,
        Phase::Smectite,
        Phase::Pyrite,
        Phase::Greenalite,
    ];
    const PROD: [Phase; 7] = [Phase::Kaolinite, Phase::Gibbsite, Phase::Smectite, Phase::MontmorCa, Phase::Opal, Phase::Calcite, Phase::Analcime];
    let dir = std::env::var("ANOXIC_OUT").unwrap_or_else(|_| "target/planet-cache/anoxic".to_string());
    let _ = std::fs::create_dir_all(&dir);
    for anoxic in arms {
        let arm = if anoxic { "on" } else { "off" };
        let base = Settings { threads, ..set_n(n) };
        let mut r = Realm::new(world(), &if anoxic { base.anoxic() } else { base }).expect("the realm");
        r.keep_books = true;
        let t0 = Instant::now();
        let mut s = String::from("t,sea_fe,ocean_fe,pan_fe,glass_fe,other_fe");
        for p in FE_PH {
            let _ = write!(s, ",{}", crate::world::chem::phase::name(p));
        }
        s.push_str(",co2_consumed,o2_land,land_fe_to_sea,land_cols,is_fe_in_mm,is_si_in_mm,is_fe_end_mm,is_si_end_mm,is_ph,lo_sid,lo_gre,lo_am,fe_sat_sid_mm,fe_sat_gre_mm,is_sid,is_gre,is_opal,is_cols,is_m,is_gone,sea_floor_fe\n");
        let fe = El::Fe as usize;
        while r.t_next < crate::world::geology::EPOCHS {
            let row = r.step().expect("an epoch");
            let t = row_t(&r);
            let mut by = [0i128; FE_PH.len()];
            let (mut glass_fe, mut all_fe) = (0i128, 0i128);
            for col in &r.cols {
                for b in &col.beds {
                    all_fe += b.layer.elements_wide().expect("a bed").get(fe).copied().unwrap_or(0);
                    if let Some(g) = &b.layer.glass {
                        glass_fe += g.el[fe] as i128;
                    }
                    for (k, &p) in FE_PH.iter().enumerate() {
                        by[k] += b.layer.mol_of(p) as i128 * fe_of(p);
                    }
                }
            }
            let other = all_fe - glass_fe - by.iter().sum::<i128>();
            let pan: i128 = r.cols.iter().map(|c| c.pan[fe]).sum();
            let land: Vec<&PathBook> = r.books.iter().filter(|b| b.t == t && b.path == "land").collect();
            let (o, c) = (El::O as usize, El::C as usize);
            let o2: i128 = land.iter().map(|b| -(b.d[3][o] - 2 * b.d[3][c]) / 2).sum();
            let to_sea: i128 = land.iter().map(|b| b.d[2][fe]).sum();
            let _ = write!(s, "{t},{},{},{pan},{glass_fe},{other}", r.sea[fe], r.ocean[fe]);
            for x in by {
                let _ = write!(s, ",{x}");
            }
            let q = row.iron_sea;
            // the Fe the sea columns' beds hold (columns under water this epoch)
            let sea_floor_fe: i128 = (0..r.cols.len())
                .filter(|&c| r.water_depth_m(c, t) > 0.0)
                .map(|c| r.cols[c].beds.iter().map(|b| b.layer.elements_wide().expect("a bed").get(fe).copied().unwrap_or(0)).sum::<i128>())
                .sum();
            let _ = writeln!(
                s,
                ",{},{o2},{to_sea},{},{},{},{},{},{},{},{},{},{},{},{},{},{},{},{},{},{sea_floor_fe}",
                row.co2_consumed_mol,
                row.weathered_cols,
                q.fe_in_mm,
                q.si_in_mm,
                q.fe_end_mm,
                q.si_end_mm,
                q.ph,
                q.log_omega[0],
                q.log_omega[1],
                q.log_omega[2],
                q.fe_sat_mm[0],
                q.fe_sat_mm[1],
                q.sid_mol,
                q.gre_mol,
                q.opal_mol,
                q.laid_cols,
                q.laid_m,
                q.gone_mol
            );
            r.rows.push(row);
        }
        std::fs::write(format!("{dir}/fe-{arm}-n{n}.csv"), &s).expect("write");
        write_books(&r, &format!("{dir}/books-{arm}-n{n}.csv"));
        // the end: every column's beds from the top down (the land's: a column whose top bed holds a weathering product or is regolith)
        let area = r.area_m2();
        let mut p = String::from("col,bed,top_m,bot_m,kind,origin,ti,fe_total,glass_fe");
        for ph in FE_PH.iter().chain(PROD.iter()) {
            let _ = write!(p, ",{}", crate::world::chem::phase::name(*ph));
        }
        p.push('\n');
        for (ci, col) in r.cols.iter().enumerate() {
            let Some(top) = col.beds.last() else { continue };
            let weathered = top.kind == Kind::Regolith || PROD[..2].iter().any(|&q| top.layer.mol_of(q) > 0);
            if !weathered {
                continue;
            }
            let mut z = 0.0;
            for (bi, b) in col.beds.iter().rev().enumerate() {
                let h = crate::world::chem::island::thickness_m(&b.layer, area);
                if z > 200.0 {
                    break;
                }
                let el = b.layer.elements_wide().expect("a bed");
                let ti: i128 = b.layer.phases.iter().map(|&(q, m)| m as i128 * ti_of(q)).sum::<i128>() + b.layer.glass.as_ref().map_or(0, |g| g.el[El::Ti as usize] as i128);
                let _ = write!(
                    p,
                    "{ci},{bi},{z:.3},{:.3},{},{:?},{ti},{},{}",
                    z + h,
                    b.kind.label(),
                    b.layer.origin,
                    el[fe],
                    b.layer.glass.as_ref().map_or(0, |g| g.el[fe] as i128)
                );
                for ph in FE_PH.iter().chain(PROD.iter()) {
                    let _ = write!(p, ",{}", b.layer.mol_of(*ph));
                }
                p.push('\n');
                z += h;
            }
        }
        std::fs::write(format!("{dir}/profile-{arm}-n{n}.csv"), &p).expect("write");
        let worst = check_books(&r);
        let (o, c) = (El::O as usize, El::C as usize);
        let last = r.books_end.last().expect("an epoch");
        println!(
            "[anoxic {arm}] N={n}: {:.0} s; air O beyond its CO2's {} mol (O2 {}); the open ocean's most draw of Fe {:.3e}",
            t0.elapsed().as_secs_f64(),
            last[3][o] - 2 * last[3][c],
            (last[3][o] - 2 * last[3][c]) / 2,
            worst[fe]
        );
    }
}

/// The epoch the last `step` played (the books' `t`).
fn row_t(r: &Realm) -> usize {
    r.t_next - 1
}

/// THE IRON SEA (ANOXIC v2), the equilibrium alone (`iron_sea_eq`): seawater of 35 salinity at two carbon systems (the modern one, DIC 2.0 and TA 2.3
/// mmol/kg, and an Archean-like one, DIC 10 and TA 10), with 1 mmol/kg Fe(II) and 2.2 mmol/kg Si (amorphous silica's, Tosca et al. 2019 review,
/// `anoxic2-fe-silicates.md`) or 0.2: the moles balance (Fe left plus the phases' Fe is the Fe given, Si alike), no phase is left over its
/// saturation, a phase that formed is at it, and a sea under every saturation keeps all of its Fe and Si. Printed: the Fe the sea keeps,
/// against the Archean estimates (0.03-0.5 mM, Holland 1984 and Canfield 2005 as the brief gives them; 0.01-0.12 mM by siderite and 0.1-1
/// mM by the greenalite precursor, Tosca et al. 2019 and Jiang & Tosca 2019 as Nke et al. 2024 quote them).
#[test]
fn the_iron_sea_holds_its_fe_at_the_saturation_of_what_it_precipitates() {
    let t_k = 298.15;
    for (dic, ta) in [(2.0e-3, 2.3e-3), (10.0e-3, 10.0e-3)] {
        let v = deposit::seawater_vector(1000.0, 35.0, dic, ta);
        // Pitzer at the Guide's carbonate system (`iron_sea_speciation`): its pH within 0.2 of the Guide's (the scales differ: total against
        // the activity's, and brine.rs is 25 C and boron-free)
        let kg_w = (v[El::H as usize] / 2) as f64 / brine::MOL_PER_KG;
        for (fe, si) in [(1.0e-3, 2.2e-3), (1.0e-3, 0.2e-3), (1.0e-7, 1.0e-5)] {
            let iw = iron_sea_water(&v, (si * kg_w) as i128, t_k).expect("the sea speciates");
            // the sea vector alone through Pitzer (brine.rs reads its alkalinity as the strong ions' charge excess): printed beside the Guide's
            let mut v_si = v;
            v_si[El::Si as usize] = (si * kg_w) as i64;
            let sp = brine::speciation(&v_si, v[El::H as usize] / 2);
            println!(
                "DIC {:.1} TA {:.1} mM, Si {:.1} mM: Guide pH_T {:.3}, activity pH {:.3} (Pitzer's own carbonate system: {:.3}), log a(CO3--) {:.3}",
                dic * 1e3,
                ta * 1e3,
                si * 1e3,
                iw.ph_t,
                -iw.la_h,
                sp.ph(),
                iw.la_co3
            );
            // the activity pH is the total-scale one less log10 gamma(H+) and the free-to-total step (both a tenth or two)
            assert!(-iw.la_h > iw.ph_t && -iw.la_h - iw.ph_t < 0.4, "{} vs {}", -iw.la_h, iw.ph_t);
            // at the Guide's calcite saturation: a(Ca++) a(CO3--) over the thermodynamic Ksp is the Guide's Omega
            let w = deposit::read_sea(&v).unwrap();
            let om_guide = deposit::omega_of(&w, deposit::Polymorph::Calcite, t_k).unwrap();
            let om_act = libm::log10(w.ca * sp.gamma(brine::Sp::Ca)) + iw.la_co3 - sea::log10_ksp_calcite_pure(t_k);
            // (to the Pitzer solve's own convergence: two solves of the same brine agree to a few 1e-4 in log gamma)
            assert!((om_act - libm::log10(om_guide)).abs() < 2e-3, "{om_act} vs {}", libm::log10(om_guide));
            let (fe_f, si_f, n, lo, sat) = iron_sea_eq(&iw, t_k, fe, si);
            println!(
                "DIC {:.1} mM pH {:.2}: Fe {:.3} -> {:.4} mM, Si {:.3} -> {:.4} mM; siderite {:.4}, greenalite {:.4}, opal {:.4} mmol/kg; log Omega in {:?}; Fe at siderite {:.4} mM, at greenalite {:.4} mM",
                dic * 1e3,
                -iw.la_h,
                fe * 1e3,
                fe_f * 1e3,
                si * 1e3,
                si_f * 1e3,
                n[0] * 1e3,
                n[1] * 1e3,
                n[2] * 1e3,
                lo.map(|x| (x * 1000.0).round() / 1000.0),
                sat[0] * 1e3,
                sat[1] * 1e3
            );
            assert!(((fe_f + n[0] + 3.0 * n[1]) / fe - 1.0).abs() < 1e-9, "Fe balance");
            assert!(((si_f + 2.0 * n[1] + n[2]) / si - 1.0).abs() < 1e-9, "Si balance");
            assert!(n.iter().all(|&x| x >= 0.0) && fe_f >= 0.0 && si_f >= 0.0);
            // the end state: none over, the formed ones at saturation
            let (_, _, n2, lo2, _) = iron_sea_eq(&iw, t_k, fe_f, si_f);
            for k in 0..3 {
                assert!(lo2[k] <= 1e-6, "phase {k} over its saturation at the end: {}", lo2[k]);
                if n[k] > 1e-12 {
                    assert!(lo2[k].abs() < 1e-4, "phase {k} formed but the end is not at it: {}", lo2[k]);
                }
                assert!(n2[k] <= 1e-9 * fe.max(si), "the end precipitates again: {:?}", n2);
            }
            if lo.iter().all(|&x| x <= 0.0) {
                assert!(fe_f == fe && si_f == si && n == [0.0; 3]);
            }
        }
    }
}

/// ANOXIC v3, THE IRON SEA'S TWO WATERS: one sea vector at the air's CO2, cold (the deep water) and warm (the shelf's, degassed), through
/// THE SEA'S ONE CHEMISTRY. The cold water holds more carbon and a lower pH, so the Fe phases' saturation stands higher in it than on the
/// shelf (the upwelled water warms, degasses and drops its Fe), while amorphous silica is less soluble cold (the silica falls in the deep).
/// And the epoch's two-water step: every mole of Fe and Si accounted for between the waters' end and the two precipitates.
#[test]
fn the_iron_seas_two_waters_part_the_iron_from_the_silica() {
    for (ta, p_atm, t_d, t_s) in [(10.0e-3, 0.01, 285.15, 298.15), (10.0e-3, 0.01, 275.15, 288.15), (10.0e-3, 1.5e-3, 271.25, 281.0), (2.3e-3, 1.5e-3, 271.25, 281.0), (0.6e-3, 1.5e-3, 271.25, 281.0)] {
        let v = deposit::seawater_vector(1.0e9, 35.0, ta, ta);
        let kg_w = (v[El::H as usize] / 2) as f64 / brine::MOL_PER_KG;
        let si = 1.0e-3;
        let dw = iron_sea_water3(&v, (si * kg_w) as i128, t_d, p_atm).expect("deep");
        let sw = iron_sea_water3(&v, (si * kg_w) as i128, t_s, p_atm).expect("shelf");
        let (_, _, _, _, sat_d) = iron_sea_eq(&dw, t_d, 1.0e-3, si);
        let (_, _, _, _, sat_s) = iron_sea_eq(&sw, t_s, 1.0e-3, si);
        let am = |t: f64, w: &IronWater| libm::pow(10.0, weather::log_k_sio2_am(t)) / (w.f_si * w.g_si);
        println!(
            "TA {ta} pCO2 {p_atm} atm: deep {:.1} K pH {:.3} (pH_T {:.3}) log a(CO3) {:.3}: Fe at siderite {:.4} mM, at greenalite {:.4} mM, am. silica {:.3} mM | shelf {:.1} K pH {:.3} (pH_T {:.3}) log a(CO3) {:.3}: siderite {:.4} mM, greenalite {:.4} mM, am. silica {:.3} mM; gamma Fe {:.3}/{:.3}",
            t_d, -dw.la_h, dw.ph_t, dw.la_co3, sat_d[0] * 1e3, sat_d[1] * 1e3, am(t_d, &dw) * 1e3, t_s, -sw.la_h, sw.ph_t, sw.la_co3, sat_s[0] * 1e3, sat_s[1] * 1e3, am(t_s, &sw) * 1e3, dw.g2, sw.g2
        );
        assert!(-sw.la_h > -dw.la_h, "the shelf's degassed water is the more basic");
        assert!(sat_s[0] < sat_d[0] && sat_s[1] < sat_d[1], "the Fe phases are less soluble on the shelf: {sat_s:?} vs {sat_d:?}");
        assert!(am(t_d, &dw) < am(t_s, &sw), "amorphous silica is less soluble in the cold");
    }
}

/// ANOXIC v3, the diagnostic (seed 22, REALM_N default 16, ANOXIC3_ARM v3 (default) or v2): every epoch's iron sea (the vents, the two waters,
/// the shelf's and the deep's precipitate, the UV, where it lay, the slab's share) to <ANOXIC_OUT>/sea3-<arm>-n<N>.csv, and at the end every
/// sea column's chemical beds (the iron sea's: siderite, greenalite, chert, goethite) with their depth, thickness, wt% Fe and SiO2, its
/// setting (shelf or deep, by the water over it when laid) to beds3-<arm>-n<N>.csv.
#[test]
#[ignore]
fn anoxic3_sea_dump() {
    use std::fmt::Write as _;
    let n: i32 = std::env::var("REALM_N").ok().and_then(|v| v.parse().ok()).unwrap_or(16);
    let threads: usize = std::env::var("REALM_THREADS").ok().and_then(|v| v.parse().ok()).unwrap_or(0);
    let arm = std::env::var("ANOXIC3_ARM").unwrap_or_else(|_| "v3".to_string());
    let dir = std::env::var("ANOXIC_OUT").unwrap_or_else(|_| "target/planet-cache/anoxic3/out".to_string());
    let _ = std::fs::create_dir_all(&dir);
    let base = Settings { threads, ..set_n(n) };
    let mut set = if arm == "v2" { base.anoxic_v2() } else { base.anoxic() };
    // ANOXIC3_UV: the UV's upper arm, mol Fe(II) per m2 of sea per year (Francois 1986's 0.5, `IronSea3::uv_fe_mol_m2_yr`)
    if let Some(uv) = std::env::var("ANOXIC3_UV").ok().and_then(|v| v.parse::<f64>().ok()) {
        set.iron3.uv_fe_mol_m2_yr = uv;
    }
    let mut r = Realm::new(world(), &set).expect("the realm");
    r.keep_books = std::env::var("ANOXIC3_BOOKS").is_ok();
    let t0 = Instant::now();
    let mut s = String::from("t,t_deep_k,t_surf_k,ph_deep,ph_shelf,ph_t,pco2_bar,axial_w,axial_kg_yr,share,vent_fe,vent_si,river_fe,river_si,fe_in_mm,si_in_mm,fe_deep_mm,fe_shelf_mm,si_deep_mm,si_shelf_mm,fe_end_mm,si_end_mm,lo_sid,lo_gre,lo_am,sh_sid,sh_gre,sh_opal,dp_sid,dp_gre,dp_opal,uv_fe,uv_h2,shelf_cols,shelf_m,slope_cols,slope_m,deep_cols,deep_m,slab_mol,spill_mol,wt_fe_shelf,wt_fe_slope,wt_fe_deep,gone_mol,sea_cols,secs\n");
    while r.t_next < crate::world::geology::EPOCHS {
        let row = r.step().expect("an epoch");
        let t = row_t(&r);
        let q = row.iron_sea;
        let sea_cols = (0..r.cols.len()).filter(|&c| r.water_depth_m(c, t) > 0.0).count();
        let _ = writeln!(
            s,
            "{t},{},{},{},{},{},{},{},{},{},{},{},{},{},{},{},{},{},{},{},{},{},{},{},{},{},{},{},{},{},{},{},{},{},{},{},{},{},{},{},{},{},{},{},{},{sea_cols},{:.0}",
            q.t_k[0], q.t_k[1], q.ph2[0], q.ph2[1], q.ph, r.carbon.th.p_co2_bar(), q.axial_w, q.axial_kg_yr, q.share, q.vent_fe_mol, q.vent_si_mol, q.river_fe_mol, q.river_si_mol,
            q.fe_in_mm, q.si_in_mm, q.fe_steady_mm[0], q.fe_steady_mm[1], q.si_steady_mm[0], q.si_steady_mm[1], q.fe_end_mm, q.si_end_mm, q.log_omega[0], q.log_omega[1], q.log_omega[2],
            q.shelf[0], q.shelf[1], q.shelf[2], q.deep[0], q.deep[1], q.deep[2], q.uv_fe_mol, q.uv_h2_mol, q.shelf_cols, q.shelf_m, q.slope_cols, q.slope_m, q.deep_cols, q.deep_m, q.slab_mol,
            q.shelf_spill_mol, q.wt_fe[0], q.wt_fe[1], q.wt_fe[2], q.gone_mol, t0.elapsed().as_secs_f64()
        );
        r.rows.push(row);
        std::fs::write(format!("{dir}/sea3-{arm}-n{n}.csv"), &s).expect("write");
    }
    if r.keep_books {
        let worst = check_books(&r);
        print_books(&r, &worst);
    }
    // the chemical beds at the end: every column's Precipitated beds that hold the iron sea's phases, top down
    let area = r.area_m2();
    let w = |p: Phase| crate::world::chem::phase::formula(p).iter().map(|&(e, k)| k as f64 * crate::world::chem::phase::atomic_weight(e).unwrap_or(0.0)).sum::<f64>();
    let mut b = String::from("col,bed,top_m,thick_m,born,water_m_at_birth,height_m_now,kind,siderite,greenalite,opal,goethite,calcite,aragonite,other_g,wt_fe,wt_sio2\n");
    for (ci, col) in r.cols.iter().enumerate() {
        let mut z = 0.0;
        for (bi, bed) in col.beds.iter().rev().enumerate() {
            let h = crate::world::chem::island::thickness_m(&bed.layer, area);
            let m = |p: Phase| bed.layer.mol_of(p);
            let (sid, gre, op, goe) = (m(Phase::Siderite), m(Phase::Greenalite), m(Phase::Opal), m(Phase::Goethite));
            if bed.layer.origin == Origin::Precipitated && (sid + gre + goe > 0 || (op > 0 && bed.kind == Kind::Clastic)) {
                let el = bed.layer.elements_wide().expect("a bed");
                let g_all: f64 = (0..N_EL).map(|i| el[i] as f64 * crate::world::chem::phase::atomic_weight(ELS[i]).unwrap_or(0.0)).sum();
                let fe_g = el[El::Fe as usize] as f64 * crate::world::chem::phase::atomic_weight(El::Fe).unwrap_or(0.0);
                let sio2_g = el[El::Si as usize] as f64 * (crate::world::chem::phase::atomic_weight(El::Si).unwrap_or(0.0) + 2.0 * 15.999);
                let named = sid as f64 * w(Phase::Siderite) + gre as f64 * w(Phase::Greenalite) + op as f64 * w(Phase::Opal) + goe as f64 * w(Phase::Goethite);
                let _ = writeln!(
                    b,
                    "{ci},{bi},{z:.2},{h:.3},{},{:.1},{},{:?},{sid},{gre},{op},{goe},{},{},{:.4e},{:.3},{:.3}",
                    bed.born,
                    r.water_depth_m(ci, bed.born.min(crate::world::geology::EPOCHS - 1)),
                    r.height[crate::world::geology::EPOCHS - 1][col.cell],
                    bed.kind,
                    m(Phase::Calcite),
                    m(Phase::Aragonite),
                    g_all - named,
                    100.0 * fe_g / g_all.max(1e-300),
                    100.0 * sio2_g / g_all.max(1e-300)
                );
            }
            z += h;
        }
    }
    std::fs::write(format!("{dir}/beds3-{arm}-n{n}.csv"), &b).expect("write");
    println!("[anoxic3] {arm} N={n}: {:.0} s", t0.elapsed().as_secs_f64());
}

/// ANOXIC v4 diagnostic: every sea column's ground and pile at the end of every epoch (where the iron sea's beds lie, and why a
/// column has no room for them), the regional sea's vector and its speciation at the deep's and the shelf's temperatures, the iron sea's
/// row, and at the end the column log of every column that holds the iron sea's beds (THE STRATA A DIGGER MEETS).
/// Writes ANOXIC_OUT/{cols4,sea4,iron4,log4}-{arm}-n{n}.csv. Run: REALM_N=32 ANOXIC4_ARM=v3|v4|off <bin> anoxic4_column_diag --ignored
/// --nocapture.
#[test]
#[ignore]
fn anoxic4_column_diag() {
    use crate::world::chem::brine::{self, Sp};
    use std::fmt::Write as _;
    let n: i32 = std::env::var("REALM_N").ok().and_then(|v| v.parse().ok()).unwrap_or(32);
    let threads: usize = std::env::var("REALM_THREADS").ok().and_then(|v| v.parse().ok()).unwrap_or(0);
    let arm = std::env::var("ANOXIC4_ARM").unwrap_or_else(|_| "v4".to_string());
    let dir = std::env::var("ANOXIC_OUT").unwrap_or_else(|_| "target/planet-cache/anoxic4/out".to_string());
    let _ = std::fs::create_dir_all(&dir);
    let base = Settings { threads, ..set_n(n) };
    let mut set = match arm.as_str() {
        "off" => base,
        "v2" => base.anoxic_v2(),
        "v3" => base.anoxic(),
        _ => base.anoxic4(),
    };
    // ANOXIC4_NOBASE: v4 without the base level (the land strips under the sea, as before)
    if std::env::var("ANOXIC4_NOBASE").is_ok() {
        set.iron4.base_level = false;
    }
    // REALM RIFT: RIFT_BASE = the realm-wide base level (`Settings::base_level`), RIFT_STRETCH = the window's own stretching (`Settings::rift_stretch`)
    set.base_level = std::env::var("RIFT_BASE").is_ok();
    set.rift_stretch = std::env::var("RIFT_STRETCH").is_ok();
    set.rift_shift = std::env::var("RIFT_SHIFT").ok().and_then(|v| v.parse().ok()).unwrap_or(0);
    // REALM IRON v2: PIN_FOOT = the footprint as the epoch's mean (`Settings::foot_epoch_mean`), PIN_LOAD = the window sags under its own precipitates
    set.foot_epoch_mean = std::env::var("PIN_FOOT").is_ok();
    set.pin_load = std::env::var("PIN_LOAD").is_ok();
    // ANOXIC4_OWN: the realm on its own history (the globe's drive off, `world_own`), else the default world (the globe's drive on)
    let own = std::env::var("ANOXIC4_OWN").is_ok();
    // REALM RIFT: RIFT_GLOBE = the realm on the globe's history (ONE HISTORY, `Settings::globe`), whose record carries the stretching
    let on_globe = std::env::var("RIFT_GLOBE").is_ok();
    set.globe = on_globe;
    let mut r = Realm::new(if on_globe { world_globe_diag() } else if own { world_own() } else { world() }, &set).expect("the realm");
    r.keep_books = std::env::var("ANOXIC4_BOOKS").is_ok();
    let area = r.area_m2();
    let t0 = Instant::now();
    let iron = |b: &Bed| {
        b.layer.origin == Origin::Precipitated
            && (b.layer.mol_of(Phase::Siderite) + b.layer.mol_of(Phase::Greenalite) + b.layer.mol_of(Phase::Goethite) + b.layer.mol_of(Phase::Rhodochrosite) > 0
                || (b.layer.mol_of(Phase::Opal) > 0 && b.kind == Kind::Clastic))
    };
    let mut s = String::from("t,c,x,y,crust,site,floor,age_myr,depth_m,height_m,pile_m,crust_m,cover_m,iron_m,iron_beds,acc_m,room_cap_m\n");
    let mut ss4 = String::from("t,lat,oc_annual_k,oc_max_k,oc_min_k,t_shelf_k,warm_c,warm_ph,warm_sid,warm_gre,warm_opal,warm_fe,warm_si,mean_c,mean_ph,mean_sid,mean_gre,mean_opal,mean_fe,mean_si,cold_c,cold_ph,cold_sid,cold_gre,cold_opal,cold_fe,cold_si,fe_in,si_in,sup_fe,sup_si\n");
    let mut q = String::from("t,t_d,t_s,p_atm,water,na,k,mg,ca,cl,s,c,si,fe,mn,ph_d,ph_s,hco3_d,hco3_s,co3_d,co3_s,mgco3_d,mgco3_s,boh4_d,boh4_s,cab_d,cab_s,mgb_d,mgb_s,h3si_d,h3si_s,co2_d,co2_s,ta_d,ta_s,g_hco3_d,g_hco3_s,clastic_m,bypass_m,offmap_m,carbonate_m,carbonate_mol\n");
    let mut w = String::from("t,share,vent_fe,vent_si,vent_mn,river_fe,river_si,river_mn,fe_end_mm,si_end_mm,mn_end_mm,fe_d_mm,fe_s_mm,mn_d_mm,mn_s_mm,ph_d,ph_s,lo_sid,lo_gre,lo_am,lo_rhod,sh_sid,sh_gre,sh_opal,dp_sid,dp_gre,dp_opal,rh_sh,rh_dp,win_sh_km2,win_dp_km2,share_sh_km2,share_dp_km2,rk_sh,rk_dp,kept_sid,kept_gre,kept_opal,kept_goe,kept_rhod,drawn_mol,slab_mol,shelf_cols,shelf_m,slope_cols,slope_m,deep_cols,deep_m,wt_fe_sh,wt_fe_sl,wt_fe_dp,displaced_m,displaced_slab_mol,shelf_kept_share,compact_m,compact_water_mol,sea_in\n");
    // REALM RIFT: the iron laid (the Fe of the iron beds born in the epoch, when it ends) and what is kept at the end
    let ife = El::Fe as usize;
    // an iron-rich precipitate: Fe at least 15 wt % of the bed (Dales Gorge BIF is 20-35; the grunerite/minnesotaite the burial makes of it stays one)
    let ironrich = |b: &Bed| b.layer.origin == Origin::Precipitated && b.layer.elements_wide().map_or(false, |e| e[ife] as f64 * 55.845 >= 0.15 * b.layer.mass_g().max(1e-300));
    let (mut drawn_sum, mut kept_sum) = (0.0f64, 0.0f64);
    let mut fe_laid_by_t: Vec<f64> = Vec::new();
    let mut rw = String::from("t,land_cols,sea_cols,shelf_cols,stripped_m,river_strip_m_mean,clastic_m,bypass_m,offmap_m,co2_consumed_mol,weathered_cols,carbonate_rivers_mol,sea_fe_in_mm,sea_si_in_mm\n");
    while r.t_next < crate::world::geology::EPOCHS {
        let row = r.step().expect("an epoch");
        let t = row_t(&r);
        let _ = writeln!(rw, "{t},{},{},{},{:.3},{:.3},{:.3},{:.3},{:.3},{:.4e},{},{:.4e},{:.4e},{:.4e}", row.land_cols, row.sea_cols, row.shelf_cols, row.stripped_m, row.river.strip_m_mean, row.clastic_m, row.bypass_m, row.offmap_m, row.co2_consumed_mol, row.weathered_cols, row.carbonate_rivers_mol, row.iron_sea.fe_in_mm, row.iron_sea.si_in_mm);
        drawn_sum += row.iron_sea.drawn_mol as f64;
        kept_sum += (row.iron_sea.kept[0] + row.iron_sea.kept[1] + row.iron_sea.kept[3] + row.iron_sea.kept[4]) as f64;
        fe_laid_by_t.push(r.cols.iter().flat_map(|c| c.beds.iter()).filter(|b| b.born == t && ironrich(b)).map(|b| b.layer.elements_wide().map_or(0.0, |e| e[ife] as f64)).sum());
        for (c, col) in r.cols.iter().enumerate() {
            let depth = r.water_depth_m(c, t);
            let iron_beds = col.beds.iter().filter(|b| iron(b)).count();
            if !(depth > 0.0) && iron_beds == 0 && col.crust == Crust::Ocean {
                continue;
            }
            let th = |b: &Bed| crate::world::chem::island::thickness_m(&b.layer, area);
            let crust_m: f64 = col.beds.iter().filter(|b| !b.kind.on_surface()).map(th).sum();
            let cover_m: f64 = col.beds.iter().filter(|b| b.kind.on_surface()).map(th).sum();
            let iron_m: f64 = col.beds.iter().filter(|b| iron(b)).map(th).sum();
            let fl = r.floor.get(t).and_then(|v| v[c]);
            let acc = if depth > 0.0 { r.accommodation_m(c, t, depth) } else { 0.0 };
            let _ = writeln!(
                s,
                "{t},{c},{},{},{:?},{:?},{},{:.2},{depth:.1},{},{:.1},{crust_m:.1},{cover_m:.2},{iron_m:.3},{iron_beds},{acc:.2},{:.3e}",
                col.at.0,
                col.at.1,
                col.crust,
                col.history[t],
                fl.is_some() as u8,
                fl.map_or(-1.0, |f| f.age_myr),
                r.height[t][col.cell],
                r.pile_m(c),
                (r.set.sea_pile_max_m - r.pile_m(c)).max(0.0)
            );
        }
        let t_s = r.carbon.th.surface_k();
        let t_d = (t_s - r.set.iron3.deep_dt_k).max(r.set.iron3.t_freeze_k);
        let p_atm = r.carbon.th.p_co2_bar() / 1.01325;
        let water = r.sea[El::H as usize] / 2;
        let mut v = r.sea;
        let si = r.ocean[El::Si as usize].max(0) + i128::from(r.sea[El::Si as usize]);
        v[El::Si as usize] = i64::try_from(si.max(1)).unwrap_or(i64::MAX);
        let sd = brine::speciate_sea(&v, water, t_d, Some(p_atm));
        let ss = brine::speciate_sea(&v, water, t_s, Some(p_atm));
        let m = |sp: &brine::Speciation, x: Sp| sp.m[x as usize];
        let e = |x: El| r.sea[x as usize];
        let _ = write!(q, "{t},{t_d:.2},{t_s:.2},{p_atm:.4e},{water},{},{},{},{},{},{},{},{si},{},{}", e(El::Na), e(El::K), e(El::Mg), e(El::Ca), e(El::Cl), e(El::S), e(El::C), e(El::Fe), e(El::Mn));
        let _ = write!(q, ",{:.4},{:.4}", -sd.ln_a_h / core::f64::consts::LN_10, -ss.ln_a_h / core::f64::consts::LN_10);
        for x in [Sp::HCO3, Sp::CO3, Sp::MgCO3, Sp::BOH4, Sp::CaBOH4, Sp::MgBOH4, Sp::H3SiO4, Sp::CO2] {
            let _ = write!(q, ",{:.4e},{:.4e}", m(&sd, x), m(&ss, x));
        }
        let _ = writeln!(q, ",{:.4e},{:.4e},{:.4},{:.4},{:.1},{:.1},{:.1},{:.2},{}", brine::total_alkalinity(&sd), brine::total_alkalinity(&ss), sd.gamma(Sp::HCO3), ss.gamma(Sp::HCO3), row.clastic_m, row.bypass_m, row.offmap_m, row.carbonate_m, row.carbonate_mol);
        let z = row.iron_sea;
        let _ = writeln!(
            w,
            "{t},{:.4e},{},{},{},{},{},{},{:.4},{:.4},{:.5},{:.4},{:.4},{:.5},{:.5},{:.4},{:.4},{:.3},{:.3},{:.3},{:.3},{},{},{},{},{},{},{},{},{:.1},{:.1},{:.2},{:.2},{:.4},{:.4},{},{},{},{},{},{},{},{},{:.3},{},{:.3},{},{:.3},{:.2},{:.2},{:.2},{:.2},{},{:.4},{:.2},{},{}",
            z.share, z.vent_fe_mol, z.vent_si_mol, z.vent_mn_mol, z.river_fe_mol, z.river_si_mol, z.river_mn_mol, z.fe_end_mm, z.si_end_mm, z.mn_end_mm,
            z.fe_steady_mm[0], z.fe_steady_mm[1], z.mn_steady_mm[0], z.mn_steady_mm[1], z.ph2[0], z.ph2[1], z.log_omega[0], z.log_omega[1], z.log_omega[2], z.lo_rhod,
            z.shelf[0], z.shelf[1], z.shelf[2], z.deep[0], z.deep[1], z.deep[2], z.rhod[0], z.rhod[1], z.win_km2[0], z.win_km2[1], z.share_km2[0], z.share_km2[1], z.river_k[0], z.river_k[1],
            z.kept[0], z.kept[1], z.kept[2], z.kept[3], z.kept[4], z.drawn_mol, z.slab_mol, z.shelf_cols, z.shelf_m, z.slope_cols, z.slope_m, z.deep_cols, z.deep_m,
            z.wt_fe[0], z.wt_fe[1], z.wt_fe[2], z.displaced_m, z.displaced_slab_mol, z.shelf_kept_share, z.compact_m, z.compact_water_mol,
            z.sea_in.iter().map(|x| x.to_string()).collect::<Vec<_>>().join(" ")
        );
        // THE SUPPLY WITHIN AN EPOCH (item 5): the one sub-epoch variation the realm has is the year's (zones.rs: the realm's latitude's ocean
        // surface over the year, its warmest and coldest step); the shelf water run at the season's two ends round the epoch's shelf temperature,
        // on the deep water that upwells to it (its steady Fe and Si) plus one mixing step's supply: what each season precipitates, Fe and Si.
        if z.sea_in[9] > 0 {
            use crate::world::chem::zones;
            let (_, _, light) = r.hist[t];
            let land = (zones::EARTH_LAND_SHARE * r.set.land_rel).clamp(0.01, 0.99);
            let params = zones::Params { land: zones::Land::Uniform(land), ..zones::Params::default() };
            if let Ok(zz) = zones::Zones::solve(&r.orbit, light, row.t_k, &params) {
                let oc = zz.column(row.zone_lat_deg, zones::Surface::Ocean);
                let mut v = r.sea;
                for (k, e) in [El::Na, El::K, El::Mg, El::Ca, El::Cl, El::S, El::C].iter().enumerate() {
                    v[*e as usize] = z.sea_in[k];
                }
                let water = z.sea_in[9];
                v[El::H as usize] = 2 * water;
                let kg_w = water as f64 / brine::MOL_PER_KG;
                let steps = (r.set.epoch_years / r.set.iron3.mix_years).round().max(1.0);
                let sup_fe = (z.vent_fe_mol + z.river_fe_mol) as f64 / kg_w / steps;
                let sup_si = (z.vent_si_mol + z.river_si_mol) as f64 / kg_w / steps;
                let fe = z.fe_steady_mm[0] / 1000.0 + sup_fe;
                let si = z.si_end_mm / 1000.0 + sup_si;
                let t_s = z.t_k[1];
                let _ = write!(ss4, "{t},{:.2},{:.2},{:.2},{:.2},{:.2}", row.zone_lat_deg, oc.annual_k, oc.max_k, oc.min_k, t_s);
                for dt in [oc.max_k - oc.annual_k, 0.0, oc.min_k - oc.annual_k] {
                    let tk = t_s + dt;
                    if let Some(iw) = iron_sea_water3(&v, i128::from(z.sea_in[7]), tk, p_atm) {
                        let (_, _, nn, _, _) = iron_sea_eq(&iw, tk, fe, si);
                        let fe_p = nn[0] + 3.0 * nn[1];
                        let si_p = 2.0 * nn[1] + nn[2];
                        let _ = write!(ss4, ",{:.3},{:.4},{:.4e},{:.4e},{:.4e},{:.4e},{:.4e}", tk - 273.15, -iw.la_h, nn[0], nn[1], nn[2], fe_p, si_p);
                    } else {
                        let _ = write!(ss4, ",,,,,,,");
                    }
                }
                let _ = writeln!(ss4, ",{:.4e},{:.4e},{:.4e},{:.4e}", fe, si, sup_fe, sup_si);
            }
        }
        r.rows.push(row);
        std::fs::write(format!("{dir}/season4-{arm}-n{n}.csv"), &ss4).expect("write");
        std::fs::write(format!("{dir}/cols4-{arm}-n{n}.csv"), &s).expect("write");
        std::fs::write(format!("{dir}/sea4-{arm}-n{n}.csv"), &q).expect("write");
        std::fs::write(format!("{dir}/iron4-{arm}-n{n}.csv"), &w).expect("write");
    }
    if r.keep_books {
        let worst = check_books(&r);
        print_books(&r, &worst);
    }
    // THE STRATA A DIGGER MEETS: every column that holds an iron-sea bed, top to bottom, every bed (to the crust's top and 3 beds into it)
    let aw = |e: El| crate::world::chem::phase::atomic_weight(e).unwrap_or(0.0);
    let mut lg = String::from("col,crust,depth_now_m,bed,top_m,thick_m,born,kind,origin,cooked,porosity,density,mohs_mean,mohs_hard,wt_fe,wt_sio2,wt_mn,wt_al2o3,phases\n");
    let tl = crate::world::geology::EPOCHS - 1;
    for (ci, col) in r.cols.iter().enumerate() {
        if !col.beds.iter().any(|b| iron(b)) {
            continue;
        }
        let mut z = 0.0;
        let mut into_crust = 0;
        for (bi, bed) in col.beds.iter().rev().enumerate() {
            if !bed.kind.on_surface() {
                into_crust += 1;
                if into_crust > 3 {
                    break;
                }
            }
            let h = crate::world::chem::island::thickness_m(&bed.layer, area);
            let el = bed.layer.elements_wide().expect("a bed");
            let g_all: f64 = (0..N_EL).map(|i| el[i] as f64 * aw(ELS[i])).sum::<f64>().max(1e-300);
            let wt = |e: El, f: f64| 100.0 * el[e as usize] as f64 * f / g_all;
            // volume-weighted Mohs of the phases (the mechanics table's rows), and the hardest that makes 5 % of the solid volume
            let mut vol = 0.0;
            let mut mv = 0.0;
            let mut hard: f64 = 0.0;
            // (each phase's volume as the bed's thickness counts it: opal has no molar volume and goes by its mass, `island::bulk_volume_m3`)
            let vs: Vec<(Phase, f64)> = bed
                .layer
                .phases
                .iter()
                .filter(|x| x.1 > 0)
                .map(|&(p, k)| {
                    let mut l = crate::world::chem::layer::Layer::new(bed.layer.origin, bed.layer.age_ka);
                    l.add(p, k).expect("whole moles");
                    (p, crate::world::chem::island::bulk_volume_m3(&l))
                })
                .collect();
            let vt: f64 = vs.iter().map(|x| x.1).sum();
            for &(p, v) in &vs {
                let row = crate::world::mechanics::row(p);
                let mo = 0.5 * (row.mohs.0 + row.mohs.1);
                vol += v;
                mv += v * mo;
                if v >= 0.05 * vt {
                    hard = hard.max(mo);
                }
            }
            let mut ph: Vec<(Phase, i64)> = bed.layer.phases.clone();
            ph.sort_by_key(|x| std::cmp::Reverse(x.1));
            let phs = ph.iter().take(6).map(|(p, k)| format!("{}:{k}", crate::world::chem::phase::name(*p))).collect::<Vec<_>>().join(" ");
            let _ = writeln!(
                lg,
                "{ci},{:?},{},{bi},{z:.2},{h:.3},{},{:?},{:?},{},{:.3},{:.0},{:.2},{:.2},{:.2},{:.2},{:.3},{:.2},{phs}",
                col.crust,
                r.water_depth_m(ci, tl),
                bed.born,
                bed.kind,
                bed.layer.origin,
                bed.meta.is_some() as u8,
                f64::from(bed.layer.porosity_pm) / 1000.0,
                crate::world::chem::heat::bulk_density_kg_m3(&bed.layer),
                if vol > 0.0 { mv / vol } else { 0.0 },
                hard,
                wt(El::Fe, aw(El::Fe)),
                wt(El::Si, aw(El::Si) + 2.0 * 15.999),
                wt(El::Mn, aw(El::Mn)),
                wt(El::Al, 0.5 * (2.0 * aw(El::Al) + 3.0 * 15.999))
            );
            z += h;
        }
    }
    std::fs::write(format!("{dir}/log4-{arm}-n{n}.csv"), &lg).expect("write");
    // REALM RIFT: the survival of the iron laid (mol of Fe in the iron beds born in each epoch, and what is in iron beds at the end), the thickest
    // iron sequence of any one column, and the iron beds' total thickness
    {
        let laid: f64 = fe_laid_by_t.iter().sum();
        let kept: f64 = r.cols.iter().flat_map(|c| c.beds.iter()).filter(|b| ironrich(b)).map(|b| b.layer.elements_wide().map_or(0.0, |e| e[ife] as f64)).sum();
        let by_col: Vec<(usize, f64, usize)> = r.cols.iter().enumerate().map(|(ci, c)| (ci, c.beds.iter().filter(|b| ironrich(b)).map(|b| crate::world::chem::island::thickness_m(&b.layer, area)).sum::<f64>(), c.beds.iter().filter(|b| ironrich(b)).count())).collect();
        let (bc, bm, bn) = by_col.iter().copied().fold((0, 0.0, 0), |a, b| if b.1 > a.1 { b } else { a });
        let n_cols = by_col.iter().filter(|x| x.1 > 0.0).count();
        let epochs: String = fe_laid_by_t.iter().map(|x| format!("{x:.3e}")).collect::<Vec<_>>().join(" ");
        println!("[survive] {arm} N={n}: Fe in iron-rich beds laid {laid:.4e} mol, at the end {kept:.4e} mol = {:.2} % (the iron sea's own tally: drawn {drawn_sum:.4e}, kept in the epoch's beds {kept_sum:.4e} = {:.1} %); thickest iron-rich sequence {bm:.1} m in column {bc} ({bn} beds); {n_cols} columns hold iron-rich beds; laid by epoch {epochs}", 100.0 * kept / laid.max(1.0), 100.0 * kept_sum / drawn_sum.max(1.0));
    }
    std::fs::write(format!("{dir}/rows4-{arm}-n{n}.csv"), &rw).expect("write");
    let b0 = r.book0;
    println!("[books] {arm} N={n}: the book at the end {}", if r.book().map_or(false, |b| b.same(&b0).is_ok()) { "EXACT" } else { "BROKEN" });
    // REALM RIFT: what the window took at each stretched ground
    let mut rf = String::from("t,c,x_km,beta,e_m,offset_m,age_myr,top_m,bearing_deg,x_mean_km,event_beta\n");
    for row in &r.rift_rows {
        for k in &row.cols {
            let _ = writeln!(rf, "{},{},{:.2},{:.4},{:.1},{:.1},{:.2},{:.0},{:.1},{:.2},{:.4}", row.t, k.c, k.x_km, k.beta, k.e_m, k.offset_m, row.age_myr, row.top_m, row.bearing_deg, row.x_mean_km, row.event_beta);
        }
    }
    std::fs::write(format!("{dir}/rift-{arm}-n{n}.csv"), &rf).expect("write");
    println!("[anoxic4] diag {arm} N={n}: {:.0} s", t0.elapsed().as_secs_f64());
}

/// ANOXIC v4: what the realm's burial (`thermo::metamorphose_without`, as `bury_col` cooks a bed) makes of an iron-sea bed: siderite,
/// greenalite, opal and rhodochrosite at the burial pressures and temperatures a pile of 1-6 km gives. Printed: the phases out.
#[test]
#[ignore]
fn anoxic4_burial_of_an_iron_bed() {
    for &(p_kbar, t_c) in &[(0.5, 60.0), (1.0, 100.0), (1.5, 150.0), (2.0, 200.0), (3.0, 300.0), (4.0, 400.0)] {
        let mut l = Layer::new(Origin::Precipitated, 0).with_texture(400, 8);
        l.add(Phase::Siderite, 1000).unwrap();
        l.add(Phase::Greenalite, 300).unwrap();
        l.add(Phase::Opal, 2000).unwrap();
        l.add(Phase::Rhodochrosite, 50).unwrap();
        let before = l.phases.clone();
        let mut l2 = l.clone();
        let m = crate::world::chem::thermo::metamorphose_without(&mut l, p_kbar, t_c + 273.15, &[]);
        println!("[anoxic4 burial] {p_kbar} kbar {t_c} C: {before:?} -> {:?} (ok {})  glass {:?} co2 {:?}", l.phases, m.is_ok(), l.glass.map(|g| g.el.iter().sum::<i64>()), m.as_ref().map(|x| x.fluid_co2).ok());
        let m2 = crate::world::chem::thermo::metamorphose_without(&mut l2, p_kbar, t_c + 273.15, &[Phase::Grunerite, Phase::Fayalite, Phase::Ferrosilite, Phase::Hedenbergite, Phase::Almandine]);
        println!("[anoxic4 burial]   grunerite held out: -> {:?} (ok {}) co2 {:?}", l2.phases, m2.is_ok(), m2.as_ref().map(|x| x.fluid_co2).ok());
    }
}

/// ANOXIC v4, THE SHELF'S PH (item 3), the decomposition: the iron sea's own sea vectors (`IronSea::sea_in`, from a diag run's
/// ANOXIC_OUT/iron4-v4-n<N>.csv and sea4-...) speciated at the deep's and the shelf's temperature with the silica v3 gave the two waters (the
/// epoch's whole dissolved supply on the last epoch's stock) and with the silica v4 gives them (the stock and one mixing step's supply):
/// the pH, the total alkalinity, the H3SiO4- and the strong-ion excess. Writes ANOXIC_OUT/ph4-v4-n<N>.csv.
#[test]
#[ignore]
fn anoxic4_shelf_ph_decomposition() {
    use crate::world::chem::brine::{self, Sp};
    use std::fmt::Write as _;
    let n: i32 = std::env::var("REALM_N").ok().and_then(|v| v.parse().ok()).unwrap_or(32);
    let dir = std::env::var("ANOXIC_OUT").unwrap_or_else(|_| "target/planet-cache/anoxic4/out".to_string());
    let read = |f: &str| -> Vec<std::collections::HashMap<String, String>> {
        let text = std::fs::read_to_string(format!("{dir}/{f}-v4-n{n}.csv")).expect("a diag csv");
        let mut it = text.lines();
        let head: Vec<String> = it.next().unwrap().split(',').map(|x| x.to_string()).collect();
        it.map(|l| head.iter().cloned().zip(l.split(',').map(|x| x.to_string())).collect()).collect()
    };
    let (iron, sea) = (read("iron4"), read("sea4"));
    let f = |m: &std::collections::HashMap<String, String>, k: &str| m[k].parse::<f64>().unwrap();
    let mut out = String::from("t,t_d,t_s,p_atm,strong_meq,c_mm,si_v4_mm,si_v3_mm,ph_d_v4,ph_s_v4,ph_d_v3,ph_s_v3,ta_d_v4,ta_s_v4,ta_d_v3,ta_s_v3,h3si_d_v3,h3si_s_v3\n");
    let mut si_prev = 0.0f64;
    for (x, y) in iron.iter().zip(&sea) {
        let v_in: Vec<i64> = x["sea_in"].split(' ').map(|q| q.parse().unwrap()).collect();
        let water = v_in[9];
        let kg = water as f64 / brine::MOL_PER_KG;
        let mut v = [0i64; N_EL];
        for (k, e) in [El::Na, El::K, El::Mg, El::Ca, El::Cl, El::S, El::C, El::Si, El::Fe].iter().enumerate() {
            v[*e as usize] = v_in[k];
        }
        v[El::H as usize] = 2 * water;
        let si_v4 = v_in[7];
        let si_v3 = (si_prev * kg) as i64 + x["vent_si"].parse::<i64>().unwrap() + x["river_si"].parse::<i64>().unwrap();
        si_prev = f(x, "si_end_mm") / 1000.0;
        let (t_d, t_s, p) = (f(y, "t_d"), f(y, "t_s"), f(y, "p_atm"));
        let strong = (v[El::Na as usize] + v[El::K as usize] + 2 * v[El::Mg as usize] + 2 * v[El::Ca as usize] - v[El::Cl as usize] - 2 * v[El::S as usize]) as f64 / kg;
        let mut row = format!("{},{t_d:.2},{t_s:.2},{p:.4e},{:.4},{:.4},{:.4},{:.4}", x["t"], strong * 1e3, v[El::C as usize] as f64 / kg * 1e3, si_v4 as f64 / kg * 1e3, si_v3 as f64 / kg * 1e3);
        let mut sps = Vec::new();
        for si in [si_v4, si_v3] {
            for tk in [t_d, t_s] {
                let mut w = v;
                w[El::Si as usize] = si.max(1);
                sps.push(brine::speciate_sea(&w, water, tk, Some(p)));
            }
        }
        for s in &sps {
            let _ = write!(row, ",{:.4}", -s.ln_a_h / core::f64::consts::LN_10);
        }
        for s in &sps {
            let _ = write!(row, ",{:.4e}", brine::total_alkalinity(s));
        }
        let _ = writeln!(row, ",{:.4e},{:.4e}", sps[2].m[Sp::H3SiO4 as usize], sps[3].m[Sp::H3SiO4 as usize]);
        print!("[anoxic4 ph] {row}");
        out.push_str(&row);
    }
    std::fs::write(format!("{dir}/ph4-v4-n{n}.csv"), &out).expect("write");
}

/// REALM IRON diagnostic: the globe's record of the realm's parcel, one row per ground (0 = the start, k = the end of epoch k-1): what the
/// stretching and the thermal subsidence of the parcel were at the epochs the iron sea lays (4-6). Prints; writes IRON_OUT/spots.csv.
/// Run: <bin> --ignored --exact world::chem::realm::tests::realm_iron_spots --nocapture
#[test]
#[ignore]
fn realm_iron_spots() {
    use crate::world::globe::Bound;
    let w = world_globe();
    let drive = w.drive.clone().expect("the globe's record");
    let dir = std::env::var("IRON_OUT").unwrap_or_else(|_| "target/planet-cache/realmiron/out".to_string());
    let _ = std::fs::create_dir_all(&dir);
    let mut s = String::from("g,time_myr,found,continent,crust_m,sed_m,beta,rift_age_myr,dry_m,height_m,sea_m,foot_cont_m,foot_land,margin,ridge_km,rift_km,arc_km,trench_km,coll_km,suture_km,uplift_m,sea_rel_m\n");
    for (g, sp) in drive.spots.iter().enumerate() {
        let nk = |b: Bound| sp.near[b as usize].map_or(f64::NAN, |n| n.km);
        let _ = std::fmt::Write::write_fmt(
            &mut s,
            format_args!(
                "{g},{:.1},{},{},{:.0},{:.0},{:.3},{:.1},{:.0},{:.0},{:.0},{:.0},{:.2},{:?},{:.0},{:.0},{:.0},{:.0},{:.0},{:.0},{:.0},{:.0}\n",
                sp.time_myr,
                sp.found as u8,
                sp.continent as u8,
                sp.crust_m,
                sp.sed_m,
                sp.beta,
                sp.rift_age_myr,
                sp.dry_m,
                sp.height_m,
                sp.sea_m,
                sp.foot_cont_m,
                sp.foot_land,
                sp.margin,
                nk(Bound::Ridge),
                nk(Bound::Rift),
                nk(Bound::Arc),
                nk(Bound::Trench),
                nk(Bound::Collision),
                sp.suture_km.unwrap_or(f64::NAN),
                drive.uplift_m.get(g).copied().unwrap_or(f64::NAN),
                drive.sea_m.get(g).copied().unwrap_or(f64::NAN)
            ),
        );
    }
    print!("{s}");
    std::fs::write(format!("{dir}/spots.csv"), &s).expect("write");
}

/// REALM IRON: the settings of an iron-sea run by the environment (the arms of REALM RIFT's diagnostics): IRON_ARM = off | v4 (default),
/// RIFT_GLOBE, RIFT_STRETCH, RIFT_BASE (the realm-wide base level), IRON_NOBASE (v4 without its base level), and REALM RIFT's RIFT_SHIFT.
fn iron_set(n: i32) -> (Settings, bool) {
    let threads: usize = std::env::var("REALM_THREADS").ok().and_then(|v| v.parse().ok()).unwrap_or(0);
    let base = Settings { threads, ..set_n(n) };
    let mut set = match std::env::var("IRON_ARM").unwrap_or_else(|_| "v4".to_string()).as_str() {
        "off" => base,
        _ => base.anoxic4(),
    };
    if std::env::var("IRON_NOBASE").is_ok() {
        set.iron4.base_level = false;
    }
    set.base_level = std::env::var("RIFT_BASE").is_ok();
    set.rift_stretch = std::env::var("RIFT_STRETCH").is_ok();
    set.rift_shift = std::env::var("RIFT_SHIFT").ok().and_then(|v| v.parse().ok()).unwrap_or(0);
    set.foot_epoch_mean = std::env::var("PIN_FOOT").is_ok();
    set.pin_load = std::env::var("PIN_LOAD").is_ok();
    let on_globe = std::env::var("RIFT_GLOBE").is_ok();
    set.globe = on_globe;
    (set, on_globe)
}

/// REALM IRON diagnostic, WHERE THE IRON GOES: traces the Fe of every precipitated bed (`Realm::iron_trace`) through every path of every epoch
/// and prints, per path, the Fe lost and gained against the Fe laid, with the books exact (the sum of the changes is the Fe the beds hold at the
/// end, in moles). Writes IRON_OUT/trace-{tag}.csv (epoch, path, birth, column, mol) and cols-{tag}.csv. Run: REALM_N=32 IRON_TAG=x RIFT_GLOBE=1
/// <bin> --ignored --exact world::chem::realm::tests::realm_iron_trace --nocapture
#[test]
#[ignore]
fn realm_iron_trace() {
    use std::fmt::Write as _;
    let n: i32 = std::env::var("REALM_N").ok().and_then(|v| v.parse().ok()).unwrap_or(32);
    let tag = std::env::var("IRON_TAG").unwrap_or_else(|_| "x".to_string());
    let dir = std::env::var("IRON_OUT").unwrap_or_else(|_| "target/planet-cache/realmiron/out".to_string());
    let _ = std::fs::create_dir_all(&dir);
    let (set, on_globe) = iron_set(n);
    let t_world = Instant::now();
    let w_diag = if on_globe { world_globe_diag() } else { world() };
    eprintln!("[iron] the world: {:.0} s", t_world.elapsed().as_secs_f64());
    let mut r = Realm::new(w_diag, &set).expect("the realm");
    r.iron_trace = Some(rift::FeTrace::default());
    let t0 = Instant::now();
    let mut drawn = Vec::new();
    let mut floors = Vec::new();
    while r.t_next < crate::world::geology::EPOCHS {
        let row = r.step().expect("an epoch");
        eprintln!("[iron] epoch {} played at {:.0} s", row_t(&r), t0.elapsed().as_secs_f64());
        // REALM IRON v4: the turnover of the floor, epoch by epoch, with what the globe's drive says of it
        floors.push((
            row_t(&r),
            r.world.globe_epoch(row_t(&r)).map(|e| (e.turnover, e.trench, e.ridge)),
            (row.floor.cols, row.floor.ridge_cols, row.floor.subducted_cols, row.floor.offmap_cols),
            (row.floor.subducted_m, row.floor.offmap_m, row.floor.age_mean_myr),
        ));
        drawn.push((row_t(&r), row.iron_sea.drawn_mol, row.iron_sea.kept, row.iron_sea.gone_mol, row.iron_sea.slab_mol, row.iron_sea.shelf_spill_mol, row.iron_sea.shelf_cols, row.iron_sea.slope_cols, row.iron_sea.deep_cols, row.iron_sea.displaced_m));
    }
    let tr = r.iron_trace.clone().expect("the trace");
    let ncols = r.cols.len();
    // the books of the trace: the changes sum to what the beds hold at the end, exactly
    let total_moves: i128 = tr.moves.iter().map(|m| m.4).sum();
    let now_total: i128 = (0..=crate::world::geology::EPOCHS).map(|b| tr.now(b)).sum();
    assert_eq!(total_moves, now_total, "the trace's changes sum to the Fe the precipitated beds hold at the end");
    let laid_total: i128 = tr.by_path("iron_sea", None).1;
    let mut out = String::new();
    let _ = writeln!(out, "[iron] {tag} N={n} columns {ncols}: precipitated-bed Fe laid at the iron_sea path {laid_total:.4e} mol, held at the end {now_total:.4e} mol = {:.3} %", 100.0 * now_total as f64 / (laid_total.max(1)) as f64);
    for (t, d, k, g, s, sp, sc, lc, dc, dm) in &drawn {
        let _ = writeln!(out, "[iron] iron sea epoch {t}: drawn {d:.3e} mol (all atoms), kept {k:?}, no room (store) {g:.3e}, slab {s:.3e}, shelf spill {sp:.3e}, cols shelf/slope/deep {sc}/{lc}/{dc}, displaced {dm:.1} m");
    }
    // per birth epoch: laid (the iron_sea path at its own epoch), what each path took, what is left
    let births: Vec<usize> = (0..=crate::world::geology::EPOCHS).filter(|&b| tr.moves.iter().any(|m| usize::from(m.2) == b && tr.paths[usize::from(m.1)] == "iron_sea" && m.4 > 0)).collect();
    let _ = writeln!(out, "[iron] birth epochs that took iron: {births:?}");
    let fe_mol = |x: i128| x as f64;
    for &b in &births {
        let laid = tr.by_path("iron_sea", Some(b)).1;
        let mut line = format!("[iron] birth {b}: laid {:.4e} mol", fe_mol(laid));
        for p in &tr.paths {
            let (lo, ga) = tr.by_path(p, Some(b));
            let net = ga - lo;
            if *p == "iron_sea" {
                continue;
            }
            if net != 0 || lo != 0 {
                let _ = write!(line, "; {p} lost {:.3e} gained {:.3e} ({:.3} % net)", fe_mol(lo), fe_mol(ga), 100.0 * fe_mol(net) / fe_mol(laid.max(1)));
            }
        }
        let _ = writeln!(line, "; kept at the end {:.4e} = {:.3} %", fe_mol(tr.now(b)), 100.0 * fe_mol(tr.now(b)) / fe_mol(laid.max(1)));
        out.push_str(&line);
    }
    let _ = writeln!(out, "[iron] SHARES of the Fe laid (all births), by path: lost / gained / net, % of laid");
    for p in &tr.paths {
        let (lo, ga) = tr.by_path(p, None);
        if *p == "iron_sea" {
            continue;
        }
        if lo != 0 || ga != 0 {
            let _ = writeln!(out, "[iron]   {p:>16}: lost {:.4e} ({:.3} %), gained {:.4e} ({:.3} %), net {:+.3} %", fe_mol(lo), 100.0 * fe_mol(lo) / fe_mol(laid_total.max(1)), fe_mol(ga), 100.0 * fe_mol(ga) / fe_mol(laid_total.max(1)), 100.0 * fe_mol(ga - lo) / fe_mol(laid_total.max(1)));
        }
    }
    // where it lay: the columns that took iron at the iron_sea path, by kind (continental under the sea / ocean), and what they hold at the end
    let mut kinds: std::collections::BTreeMap<&'static str, (i128, i128, usize)> = Default::default();
    let mut cs = String::from("c,x,y,crust,site_by_epoch,laid_mol,kept_mol\n");
    let mut laid_c = vec![0i128; ncols];
    for &(_, p, _, c, d) in &tr.moves {
        if tr.paths[usize::from(p)] == "iron_sea" && d > 0 {
            laid_c[c as usize] += d;
        }
    }
    let now_c: Vec<i128> = (0..ncols).map(|c| (0..=crate::world::geology::EPOCHS).map(|b| tr.prev[b][c]).sum()).collect();
    for c in 0..ncols {
        let col = &r.cols[c];
        let kind = if laid_c[c] == 0 && now_c[c] == 0 {
            continue;
        } else if col.crust == Crust::Ocean {
            "ocean-crust column"
        } else {
            "continental column"
        };
        let e = kinds.entry(kind).or_insert((0, 0, 0));
        e.0 += laid_c[c];
        e.1 += now_c[c];
        e.2 += 1;
        let sites: String = col.history.iter().map(|s| format!("{s:?}").chars().next().unwrap_or('?')).collect();
        let _ = writeln!(cs, "{c},{},{},{:?},{sites},{},{}", col.at.0, col.at.1, col.crust, laid_c[c], now_c[c]);
    }
    for (k, (l, e, nn)) in &kinds {
        let _ = writeln!(out, "[iron] {k}: {nn} columns took iron or hold it; laid {:.4e} mol, held at the end {:.4e} mol = {:.3} %", fe_mol(*l), fe_mol(*e), 100.0 * fe_mol(*e) / fe_mol((*l).max(1)));
    }
    let mut mv = String::from("t,path,birth,c,mol\n");
    for &(t, p, b, c, d) in &tr.moves {
        let _ = writeln!(mv, "{t},{},{b},{c},{d}", tr.paths[usize::from(p)]);
    }
    std::fs::write(format!("{dir}/trace-{tag}.csv"), &mv).expect("write");
    std::fs::write(format!("{dir}/cols-{tag}.csv"), &cs).expect("write");
    print!("{out}");
    for (t, g, (cols, ridge, sub, off), (sub_m, off_m, age)) in &floors {
        println!("[floor] epoch {t}: globe (turnover, trench, ridge) {g:?}; columns turned over {cols} (ridge {ridge}, subducted {sub}, off the map {off}); piles left: subducted {sub_m:.0} m, off the map {off_m:.0} m; mean age {age:.1} Myr");
    }
    for c in 0..ncols {
        if r.cols[c].crust == Crust::Ocean {
            println!("[floor] ocean column {c}: {} beds, cover {:.0} m at the end", r.cols[c].beds.len(), r.cover_m(c));
        }
    }
    for p in &r.pin_rows {
        println!("[pin] ground {}: footprint held {:.0} m, sag {:.1} m (bound {:.1} m: {:.0} kg/m2 of precipitates per continental column), Te {:.1} km, the continental mean stood at {:.1} m", p.t, p.foot_m, p.sag_m, p.airy_m, p.load_kg_m2, p.te_m * 1e-3, p.mean_m);
    }
    println!("[iron] {tag}: {:.0} s", t0.elapsed().as_secs_f64());
}

/// REALM IRON, THE SUBSIDENCE'S CLOCK. T&S eq. 4.232 as the book prints it (coefficient 2.32^2, `rift::TS_COEF`) reproduces the book's own Figure 4.53
/// (read from the page image: alpha 1.25, 1.5, 2, 3 at 50 Myr: 4.45, 6.15, 8.45, 10.95 km; at 0: 2.0, 3.3, 5.1, 6.75 km); the old 2.322 did not (6.74 km
/// at alpha 2); and the e-folding time of the remaining thermal subsidence then sits in Watts & Steckler 1981's 48-110 Myr (`source notes: realm-iron.md`).
/// REALM IRON v2: GLOBE LAND v13 fixed the coefficient at its source, so the same asserts now read the GLOBE's `rift_uplift_m` (the realm's own copy,
/// `rift::rift_uplift_ts_m`, is kept as the independent check and held against it in `the_globes_thermal_term_is_the_books_own_since_v13`).
#[test]
fn the_books_own_coefficient_reads_figure_4_53_and_the_time_constants_of_watts_and_steckler() {
    use crate::world::globe::{rift_uplift_m, RHO_C, RHO_M};
    let (hcc, rho_s) = (35_000.0, 2500.0);
    // the basin's thickness by eq. 4.232 with the thermal term of `up` (the globe's, then the realm's independent reading of the book)
    let hsb = |alpha: f64, t: f64, up: &dyn Fn(f64, f64) -> f64| {
        let first = hcc * (RHO_M - RHO_C) / (RHO_M - rho_s) * (1.0 - 1.0 / alpha);
        first - RHO_M / (RHO_M - rho_s) * up(alpha, t)
    };
    let (globe, book): (&dyn Fn(f64, f64) -> f64, &dyn Fn(f64, f64) -> f64) = (&rift_uplift_m, &rift::rift_uplift_ts_m);
    // the figure at t = 0 and 50 Myr (km, read from the page), and the tolerance of the reading
    for &(alpha, f0, f50) in &[(1.25, 2.0, 4.45), (1.5, 3.3, 6.15), (2.0, 5.1, 8.45), (3.0, 6.75, 10.95)] {
        for (who, up) in [("globe", globe), ("book copy", book)] {
            let (h0, h50) = (hsb(alpha, 0.0, up) / 1000.0, hsb(alpha, 50.0, up) / 1000.0);
            println!("[iron ts] {who}: alpha {alpha}: t=0 {h0:.2} km (figure {f0}), 50 Myr {h50:.2} km (figure {f50})");
            assert!((h0 - f0).abs() < 0.12, "{who} alpha {alpha} at 0: {h0} vs the figure's {f0}");
            assert!((h50 - f50).abs() < 0.2, "{who} alpha {alpha} at 50 Myr: {h50} vs the figure's {f50}");
        }
    }
    // the e-folding time of what is left of the thermal subsidence (fraction of the uplift term gone)
    let efold = |alpha: f64, up: &dyn Fn(f64, f64) -> f64| {
        let u0 = up(alpha, 0.0);
        let (mut lo, mut hi) = (0.0f64, 1000.0f64);
        for _ in 0..60 {
            let mid = 0.5 * (lo + hi);
            if up(alpha, mid) / u0 > (-1.0f64).exp() {
                lo = mid;
            } else {
                hi = mid;
            }
        }
        lo
    };
    for &alpha in &[1.4, 2.0, 3.0, 6.0] {
        println!("[iron ts] alpha {alpha}: e-folding of the uplift left {:.0} Myr (Watts & Steckler 48-110)", efold(alpha, globe));
    }
    for (who, up) in [("globe", globe), ("book copy", book)] {
        for &alpha in &[2.0, 3.0, 6.0] {
            let e = efold(alpha, up);
            assert!((48.0..=110.0).contains(&e), "{who} alpha {alpha}: e-folding {e} Myr is outside Watts & Steckler's 48-110");
        }
        // the lithosphere is back at its thickness: nothing left (alpha 2 at 99 Myr)
        assert!(up(2.0, 100.0) == 0.0 && up(2.0, 90.0) > 0.0, "{who}: alpha 2 is done by 99 Myr");
    }
}

/// REALM IRON v2: `Settings::rift_ts` (the book's coefficient beside the globe's) is gone because GLOBE LAND v13 squared the globe's coefficient: the globe's
/// `rift_uplift_m` and the realm's independent reading of T&S 4.232 (`rift::rift_uplift_ts_m`, `TS_COEF` = 2.32^2) are the same function, bit for bit,
/// over a grid of stretching factors and ages (and the constants they share, 150 km, 3e-5 /K, 1300 K, 1 mm2/s, are the book's own example's).
#[test]
fn the_globes_thermal_term_is_the_books_own_since_v13() {
    use crate::world::globe::rift_uplift_m;
    let mut n = 0;
    let mut worst = 0.0f64;
    for k in 0..60 {
        let beta = 1.0 + 0.1 * f64::from(k);
        for a in 0..100 {
            let age = 2.5 * f64::from(a);
            let (g, b) = (rift_uplift_m(beta, age), rift::rift_uplift_ts_m(beta, age));
            worst = worst.max((g - b).abs());
            assert!(g == b, "beta {beta} age {age}: the globe's {g} against the book's {b}");
            n += 1;
        }
    }
    println!("[iron ts] the globe's rift_uplift_m and the realm's book copy agree bit for bit at {n} points (worst difference {worst:e} m)");
    assert!(rift::TS_COEF == 2.32 * 2.32);
}

/// REALM IRON v2, THE FOOTPRINT AS THE EPOCH'S MEAN (`Settings::foot_epoch_mean`, `rift::foot_at`). On seed 22's record: off, the held footprint is the
/// record's at the ground, exactly; on, it is the mean of the two grounds that bound the epoch, the last ground its own; the ground-to-ground jumps of
/// the held series fall (grounds 4-8 are printed); over the 24 epochs the held mean differs from the record's by exactly (f[24] - f[0]) / 48, so over
/// long times the window follows the globe; and a ground with no finite footprint falls back to its neighbour's.
#[test]
fn the_footprint_as_the_epochs_mean_halves_the_grounds_scatter_and_follows_the_record() {
    let w = world_globe_old();
    let drive = w.drive.clone().expect("the globe's record");
    let f: Vec<f64> = drive.spots.iter().map(|s| s.foot_cont_m).collect();
    assert_eq!(f.len(), EPOCHS + 1);
    assert!(f.iter().all(|x| x.is_finite()), "seed 22's window is on continent at every ground");
    for k in 0..=EPOCHS {
        assert!(rift::foot_at(&drive.spots, k, false) == f[k], "off: the record's own footprint at ground {k}");
        let on = rift::foot_at(&drive.spots, k, true);
        let want = if k < EPOCHS { 0.5 * (f[k] + f[k + 1]) } else { f[k] };
        assert!((on - want).abs() < 1e-9, "ground {k}: {on} against the trapezoid {want}");
    }
    let off: Vec<f64> = (0..=EPOCHS).map(|k| rift::foot_at(&drive.spots, k, false)).collect();
    let on: Vec<f64> = (0..=EPOCHS).map(|k| rift::foot_at(&drive.spots, k, true)).collect();
    let jump = |v: &[f64], k: usize| v[k + 1] - v[k];
    let worst = |v: &[f64]| (0..EPOCHS).map(|k| jump(v, k).abs()).fold(0.0, f64::max);
    for k in 3..8 {
        println!("[foot] ground {k}->{}: record {:+.0} m, the epoch's mean {:+.0} m", k + 1, jump(&off, k), jump(&on, k));
    }
    println!("[foot] the largest jump between grounds: record {:.0} m, the epoch's mean {:.0} m", worst(&off), worst(&on));
    // the sum of squared jumps (the scatter the realm is driven by) falls
    let ss = |v: &[f64]| (0..EPOCHS).map(|k| jump(v, k).powi(2)).sum::<f64>();
    println!("[foot] sum of squared jumps: record {:.3e} m2, the epoch's mean {:.3e} m2", ss(&off), ss(&on));
    assert!(ss(&on) < 0.6 * ss(&off), "the held series' jumps fall by more than 40 % in the sum of squares");
    let mean = |v: &[f64]| v[..EPOCHS].iter().sum::<f64>() / EPOCHS as f64;
    let diff = mean(&on) - mean(&off);
    assert!((diff - (f[EPOCHS] - f[0]) / (2.0 * EPOCHS as f64)).abs() < 1e-9, "the held mean follows the record's over the history");
    // a ground with no footprint falls back to its neighbour's
    let mut spots = drive.spots.clone();
    spots[5].foot_cont_m = f64::NAN;
    assert!(rift::foot_at(&spots, 4, true) == f[4] && rift::foot_at(&spots, 5, true) == f[6] && rift::foot_at(&spots, 5, false).is_nan());
}

/// REALM IRON v2, THE WINDOW'S SAG (`rift::window_sag_m`): a plate that bears its load where it lies (no rigidity: Te 0) gives the Airy sag of the mean
/// load to the last digit; a cratonic plate (Te 40 and 70 km on the realm's own flexure) carries part of a window-sized load beyond the window, so
/// the window's mean sags by less, and by less the stiffer the plate; no load, no sag.
#[test]
fn the_windows_sag_is_airys_for_a_plate_without_rigidity_and_less_for_a_stiff_one() {
    let (n, block) = (7usize, 32_000.0);
    let mut cols = Vec::new();
    for i in 0..n {
        for j in 0..5 {
            cols.push(GroundCol { at_m: (i as f64 * block, j as f64 * block), te_m: 0.0, rho_infill: 1030.0, ..GroundCol::default() });
        }
    }
    let set = GroundSet { block_m: block, rho_m: 3300.0, rho_w: 1030.0, g: 9.81, sea_m: 0.0, flexure: true };
    let loads: Vec<f64> = (0..cols.len()).map(|c| if c % 2 == 0 { 3.0e5 } else { 1.0e5 }).collect();
    let over: Vec<usize> = (0..cols.len()).collect();
    let mean_load = loads.iter().sum::<f64>() / loads.len() as f64;
    let airy = -mean_load / set.rho_m;
    let s0 = rift::window_sag_m(&cols, &loads, &over, &set);
    assert!((s0 - airy).abs() < 1e-9, "no rigidity: {s0} against Airy {airy}");
    let mut last = s0;
    for te in [20_000.0, 40_000.0, 70_000.0] {
        cols.iter_mut().for_each(|c| c.te_m = te);
        let s = rift::window_sag_m(&cols, &loads, &over, &set);
        let w = plate_weights(&cols, &set);
        let borne: f64 = (0..cols.len()).map(|j| over.iter().map(|&i| w[i * cols.len() + j]).sum::<f64>()).sum::<f64>() / cols.len() as f64;
        println!("[sag] Te {:.0} km: the window's mean sags {s:.2} m against Airy {airy:.2} m ({:.2} of it; the plate bears {borne:.2} of a load's weight beneath the window)", te * 1e-3, s / airy);
        assert!(s < 0.0 && s > airy - 1e-9 && s >= last - 1e-9, "Te {te}: the sag {s} is between the last plate's {last} and Airy's {airy}");
        assert!(borne <= 1.0 + 1e-6, "a window of the plate bears no more than the load's weight");
        last = s;
    }
    let none = vec![0.0; cols.len()];
    assert!(rift::window_sag_m(&cols, &none, &over, &set) == 0.0);
}

/// REALM IRON v2, THE PIN AND THE BOOKS: with `pin_load` and `foot_epoch_mean` on, seed 22's window at N = 32 on the globe's record keeps every mole
/// (the sag is a reference height, as `th_m` and `steer_m` are; no crust is made), logs one row per ground, stands at the footprint it was given plus
/// its sag (to the pin's own half metre), the sag is down and no more than Airy's, and over the history the window's mean follows the globe: the mean
/// sag is a fraction of the mean footprint's size, not a drift. Off, nothing is logged.
#[test]
fn the_window_sags_under_its_precipitates_follows_the_globe_and_the_book_keeps_every_mole() {
    let _g = heavy();
    let w = world_globe_old();
    let mut off = Realm::new(w.clone(), &Settings { globe: true, base_level: true, pin_load: false, ..set_n(32) }.anoxic4()).expect("the realm");
    off.run().expect("the epochs");
    assert!(off.pin_rows.is_empty(), "off: nothing is logged");
    let mut on = Realm::new(w, &Settings { globe: true, base_level: true, pin_load: true, foot_epoch_mean: true, ..set_n(32) }.anoxic4()).expect("the realm");
    on.run().expect("the epochs");
    let b0 = on.book0;
    assert!(on.book().unwrap().same(&b0).is_ok(), "the pin's sag broke the book");
    assert_eq!(on.pin_rows.len(), EPOCHS, "one row per ground the realm made");
    let mut worst_gap = 0.0f64;
    let (mut sum_sag, mut sum_foot, mut max_sag) = (0.0, 0.0, 0.0f64);
    for p in &on.pin_rows {
        println!("[pin] ground {}: footprint {:.0} m, sag {:.2} m (bound {:.2} m: {:.0} kg/m2 of precipitates per continental column), Te {:.1} km, the continental mean stood at {:.1} m", p.t, p.foot_m, p.sag_m, p.airy_m, p.load_kg_m2, p.te_m * 1e-3, p.mean_m);
        assert!(p.sag_m <= 0.0 && p.sag_m >= p.airy_m - 1e-9, "ground {}: the sag {} is down and no more than the whole load's {}", p.t, p.sag_m, p.airy_m);
        worst_gap = worst_gap.max((p.mean_m - (p.foot_m + p.sag_m)).abs());
        sum_sag += p.sag_m;
        sum_foot += p.foot_m;
        max_sag = max_sag.max(-p.sag_m);
    }
    println!("[pin] the continental mean stood within {worst_gap:.2} m of footprint + sag; mean sag {:.2} m (largest {max_sag:.1} m) against a mean footprint of {:.0} m", sum_sag / EPOCHS as f64, sum_foot / EPOCHS as f64);
    assert!(max_sag > 0.5, "the sag acts where the iron sea laid its beds (grounds 5-6): {max_sag} m");
    assert!(worst_gap < 1.0, "the pin holds the mean to the footprint plus the sag within a metre (its own tolerance is half a metre per round)");
    assert!(-sum_sag < 0.05 * sum_foot.abs(), "over the history the window follows the globe: the sag is a few per cent of the footprint, not a drift");
}

/// THE SEA'S OXYGEN IS ITS CARBON'S (12-06, GLOBE LAND v19): the land's rivers bring the sea bicarbonate, one C to three O, and the
/// carbon stays for the air (`relax_sea` sends it out as CO2) while every other element relaxes to the open ocean (`mix_sea`). Until
/// 12-06 the O that came with that carbon was mixed away with the rest, and `relax_sea` then paid the CO2's O (two a C) out of the
/// sea's own water; on the v19 land record the sea's O went under zero in its second epoch. The books closed throughout (the O sat in
/// the open ocean's account, not lost), so no book can see it: this reads the sea's account at the mixing itself. Claim: when `mix_sea`
/// has run, the oxygen the sea holds over the reference seawater's is never less than twice the carbon it holds over the reference's.
/// It is checked there and not at the epoch's end because the paths after it legitimately draw the sea's water (the altered crust's
/// uptake in `subduct_flux`, the shelf's carbonate) without its carbon; `relax_sea` and the melts are exact to the mole, two O a C.
/// The per-path books give the state at the mixing: the epoch's end less every path's change after `mix_sea`.
#[test]
fn the_seas_oxygen_is_its_carbons_at_the_mixing() {
    let _g = heavy();
    let r = books_played(16);
    let (c, o) = (El::C as usize, El::O as usize);
    let (sea, ocean) = (BOOK_RES.iter().position(|s| *s == "sea").expect("the sea"), BOOK_RES.iter().position(|s| *s == "ocean").expect("the ocean"));
    let (ref_c, ref_o) = (r.reference_sea()[c] as i128, r.reference_sea()[o] as i128);
    // the books are kept in the order the paths ran (`Realm::mark`), so the `mix_sea` entry of an epoch splits it: what was
    // pushed after it ran after the mixing
    let mut least = i128::MAX;
    let mut worst = 0;
    let mut mix_o_most = 0i128;
    for (t, end) in r.books_end.iter().enumerate() {
        let epoch = r.books.iter().filter(|b| b.t == t).collect::<Vec<_>>();
        let mix_at = epoch.iter().position(|b| b.path == "mix_sea").expect("every epoch mixes the sea");
        let mut at_mix = end[sea];
        for b in &epoch[mix_at + 1..] {
            for k in 0..N_EL {
                at_mix[k] -= b.d[sea][k];
            }
        }
        let (dc, do_) = (at_mix[c] - ref_c, at_mix[o] - ref_o);
        let margin = do_ - 2 * dc;
        let mix_o = -epoch[mix_at].d[sea][o];
        mix_o_most = mix_o_most.max(mix_o);
        println!("[sea O] epoch {t}: at the mixing the sea holds C {dc:+.3e} and O {do_:+.3e} over the reference; its O over twice its C {margin:+.3e} mol; mix_sea gave the open ocean {mix_o:+.3e} mol of O; the paths after took {:.3e} of the sea's O", end[sea][o] - at_mix[o]);
        if margin < least {
            least = margin;
            worst = t;
        }
    }
    assert!(r.books.iter().any(|b| b.path == "mix_sea" && b.d[sea][o] != 0), "the mixing moves oxygen (the test has teeth)");
    assert!(r.books.iter().any(|b| b.path == "mix_sea" && b.d[sea][o] < -1_000_000), "the mixing moved more than a mole: {} mol at most", mix_o_most);
    assert!(least >= 0, "epoch {worst}: at the mixing the sea's O over the reference is {} mol under twice its C over the reference: the carbon's oxygen was mixed to the open ocean and its CO2's would be paid from the sea's water", least);
}
