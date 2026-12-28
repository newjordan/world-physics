use super::*;
use crate::world::chem::layer::Book;
use std::sync::OnceLock;

// Where the numbers come from: every judgment of the chain is in `Settings`
// with its value in that one place; every benchmark below names its source.
// The run on seed 22 (200 kyr in 20 steps of 10 kyr) is made once and shared.
// What is asserted is what each module's own sources support: the element
// book (exactly), the thermostat's own steady state, the plume against
// Herzberg's Hawaii, the first named lava, the shelf rate against the SEPM
// platform range, the river against Dessert's Hawaii to the order of
// magnitude, the stalagmite against the SISAL range the karst module cites.
// The Oahu ions (Ca, Na, K, SiO2) are PRINTED against the USGS stations, not
// asserted: they are the weathering module's, which is being reworked, and
// its own tests carry its benchmark.

const YEARS: f64 = 200_000.0;
const DT: f64 = 10_000.0;

fn shared() -> &'static Ledger {
    static RUN: OnceLock<Ledger> = OnceLock::new();
    RUN.get_or_init(|| run(22, YEARS, DT, &Settings::default()))
}

// The same run in a world WITH LIFE (`Settings::life`): its soil air carries a biosphere's CO2, the Hawaiian 2.6e-3 atm over the air. Soil CO2
// before life was an invented 2.6e-3 atm in `island.rs` (until 11-27); the default world is now lifeless (soil air = the free air), and every
// claim below that a cave grows a stalagmite needs a drip supersaturated against the cave's air, which only a living soil gives: those
// tests ask for it here, with their assertions unchanged.
fn shared_living() -> &'static Ledger {
    static RUN: OnceLock<Ledger> = OnceLock::new();
    RUN.get_or_init(|| run(22, YEARS, DT, &Settings { life: true, ..Settings::default() }))
}

#[test]
fn before_life_the_islands_cave_lays_no_speleothem_and_with_life_it_does() {
    let (dead, live) = (shared(), shared_living());
    let states = |l: &Ledger| l.rows.iter().filter_map(|r| r.cave.map(|c| (r.step, c.hydro))).collect::<Vec<_>>();
    println!("lifeless: cave rows {:?}, shelf {:.1} m, shelf laid {} mol", states(dead), dead.rows.last().unwrap().shelf_thick_m, dead.rows.iter().map(|r| r.shelf_laid_mol).sum::<i64>());
    println!("living:   cave rows {:?}, shelf {:.1} m, shelf laid {} mol", states(live), live.rows.last().unwrap().shelf_thick_m, live.rows.iter().map(|r| r.shelf_laid_mol).sum::<i64>());
    let cd = dead.rows.last().unwrap().cave.expect("a cave stands in the lifeless run too");
    let cl = live.rows.last().unwrap().cave.unwrap();
    println!("end: lifeless stalagmite {:.1} cm, {} mol; living {:.1} cm, {} mol", cd.stalagmite_cm, cd.deposited_mol, cl.stalagmite_cm, cl.deposited_mol);
    assert!(dead.error.is_none() && live.error.is_none());
    // a soil as lean in CO2 as the air gives a drip under the cave air's saturation: nothing is laid
    assert!(cd.stalagmite_cm == 0.0 && cd.deposited_mol == 0.0);
    assert!(cl.stalagmite_cm > 10.0 && cl.deposited_mol > 1.0e4);
    // the book is exact in both
    assert!(dead.rows.iter().all(|r| r.book_ok) && live.rows.iter().all(|r| r.book_ok));
}

fn print_benchmarks(l: &Ledger) {
    println!("benchmarks (seed {}, {} yr in steps of {} yr):", l.seed, l.years, l.dt_years);
    for b in &l.bench {
        println!(
            "  {:<28} model {:>12.4} {:<14} source [{:.4}, {:.4}] {}  ({})",
            b.label,
            b.model,
            b.unit,
            b.low,
            b.high,
            if b.inside { "inside" } else { "OUTSIDE" },
            b.source
        );
    }
}

fn bench<'a>(l: &'a Ledger, prefix: &str) -> &'a Bench {
    l.bench.iter().find(|b| b.label.starts_with(prefix)).unwrap_or_else(|| panic!("no benchmark {prefix}"))
}

#[test]
fn one_book_exact_at_every_step() {
    let l = shared();
    assert_eq!(l.error, None);
    assert_eq!(l.rows.len(), 20);
    let start: i128 = l.book0.iter().sum();
    assert!(start > 0);
    for r in &l.rows {
        assert!(r.book_ok, "step {}: the element book moved", r.step);
        assert!(r.th_book_ok, "step {}: the thermostat's carbon is not the island's account", r.step);
        assert_eq!(r.book_total_mol, start, "step {}", r.step);
        // The five reservoirs add to the book.
        assert_eq!(r.reservoirs.iter().sum::<i128>(), start, "step {}", r.step);
    }
    // Element by element, in i128, at the end.
    assert!(Book { el: l.book1 }.same(&Book { el: l.book0 }).is_ok());
    // The book is not trivial: the mantle gave, the rock stores took.
    let (first, last) = (&l.rows[0], l.rows.last().unwrap());
    assert!(last.reservoirs[0] < first.reservoirs[0], "the mantle store was drawn on");
    assert!(last.reservoirs[1] > first.reservoirs[1], "the melt's residue went to the rock store");
    assert!(last.reservoirs[2] > first.reservoirs[2] * 10, "the layers grew");
    // The regional sea stays the sea (the island is a small part of the ocean).
    let (s0, s1) = (&l.sea0, &l.sea1);
    assert!((s1.salinity - s0.salinity).abs() < 0.05, "salinity {} -> {}", s0.salinity, s1.salinity);
    assert!((s1.kg / s0.kg - 1.0).abs() < 0.01);
}

#[test]
fn the_chain_reaches_every_stage() {
    let l = shared();
    let rows = &l.rows;
    // The mantle melts to a basalt; the lava is named.
    assert!(l.f_melt > 0.1 && l.f_melt < 0.25, "F {}", l.f_melt);
    assert_eq!(l.primary, "basalt");
    // The volcano grows from under the sea to above it, and the sea falls.
    assert!(!rows[0].emerged && rows.last().unwrap().emerged);
    assert!(rows.windows(2).all(|w| w[1].top_m > w[0].top_m));
    assert!(rows.last().unwrap().sea_level_m < -100.0);
    // Submarine flows first (all of the first steps' lava), then land flows
    // with a share still running into the sea.
    assert_eq!(rows[0].sea_share, 1.0);
    assert!(rows.iter().any(|r| r.sea_share > 0.0 && r.sea_share < 1.0));
    assert!(rows.iter().any(|r| r.palagonite_gel_share > 0.05), "the sea altered some glass");
    // The volcanic CO2 reaches the air only once the vent is in it.
    assert_eq!(rows[0].co2_to_air_mol, 0);
    assert!(rows.iter().any(|r| r.co2_to_air_mol > 0));
    // Rain on the land: a river each step after emergence, none refused.
    let rivers: Vec<_> = rows.iter().filter_map(|r| r.river).collect();
    assert!(rivers.len() >= 10);
    assert!(rivers.iter().all(|v| !v.refused && v.co2_used_mol > 0.0 && v.alk_mg_l_caco3 > 0.0));
    // The shelf carbonate grows to the sea's surface; a lagoon dries.
    assert!(rows.iter().any(|r| r.shelf_laid_mol > 0));
    assert!(rows.last().unwrap().shelf_thick_m > 10.0);
    assert!(rows.iter().any(|r| r.evaporites.iter().any(|e| e.0 == crate::world::chem::phase::Phase::Halite)));
    // A cave grows while the water table is up, then the table falls and it
    // is dry and decorates. (In the world WITH LIFE: soil CO2 before life was an invented 2.6e-3 atm, and this claim, unchanged, needs a
    // soil richer in CO2 than the cave's air; `before_life_the_islands_cave_lays_no_speleothem_and_with_life_it_does` has the lifeless one.)
    let hydro: Vec<&str> = shared_living().rows.iter().filter_map(|r| r.cave.map(|c| c.hydro)).collect();
    assert!(hydro.contains(&"flooded") && hydro.last() == Some(&"dry"), "{hydro:?}");
    let c = shared_living().rows.last().unwrap().cave.unwrap();
    assert!(c.stalagmite_cm > 10.0 && c.deposited_mol > 1.0e4);
    // The strata are named by what they are.
    let names: Vec<&str> = l.units.iter().map(|u| u.name.as_str()).collect();
    println!("{} units", names.len());
    println!("totals: {:?}", l.totals);
    for (col, kind) in [
        ("island", "cumulate"),
        ("island", "submarine"),
        ("island", "land flow"),
        ("island", "regolith"),
        ("lagoon", "evaporite"),
        ("shelf", "shelf limestone"),
    ] {
        assert!(l.units.iter().any(|u| u.column == col && u.kind == kind), "no {kind} in the {col} column");
    }
    // The shelf's speleothem stratum, unchanged as a claim, is the world WITH LIFE's (soil CO2 before life was an invented 2.6e-3 atm); the
    // lifeless run has none, for the drip is under the cave air's saturation.
    assert!(shared_living().units.iter().any(|u| u.column == "shelf" && u.kind == "speleothem"), "no speleothem in the shelf column of the world with life");
    assert!(!l.units.iter().any(|u| u.column == "shelf" && u.kind == "speleothem"), "a lifeless world's shelf holds a speleothem");
    assert!(l.units.iter().any(|u| u.name.contains("hawaiite") && u.name.contains("pillow lava")));
    assert!(l.units.iter().any(|u| u.name.contains("hyaloclastite")));
    assert!(l.units.iter().any(|u| u.name.starts_with("hawaiite regolith")));
    assert!(l.units.iter().any(|u| u.name.contains("evaporite (halite")));
    assert!(l.units.iter().all(|u| u.thickness_m.is_finite() && u.thickness_m >= 0.0 && u.mass_t > 0.0));
    // Weathering raised the index of alteration of the top of each flow.
    for u in l.units.iter().filter(|u| u.kind == "regolith") {
        let flow = l.units.iter().find(|f| f.kind == "land flow" && f.step == u.step).expect("its flow");
        assert!(u.cia.unwrap() > flow.cia.unwrap(), "step {}: CIA {} not above the fresh flow's {}", u.step, u.cia.unwrap(), flow.cia.unwrap());
    }
}

#[test]
fn benchmarks_against_their_sources() {
    let l = shared();
    print_benchmarks(l);
    let last = l.rows.last().unwrap();
    println!(
        "end: pCO2 {:.1} ppm (steady {:.1}), T {:.2} K (steady {:.2}); the island sent {:.3e} mol of carbon to the world's air",
        last.p_co2_ppm, l.steady_p_ppm, last.t_k, l.steady_t_k, last.world_c_mol as f64
    );
    // The plume against Herzberg's Hawaii (T_P 1526-1550 C; F 0.137-0.167).
    assert!(bench(l, "plume T_P").inside, "T_P {}", l.t_p_c);
    assert!(bench(l, "melt fraction").inside, "F {}", l.f_melt);
    // The mantle module's first named lava: basalt, then hawaiite.
    assert!(bench(l, "first named lava").inside);
    assert_eq!(l.rows[0].lava, "hawaiite");
    // The climate settles at the thermostat's own steady state for this world
    // (309 ppm, 286.5 K in climate__tests): within 15% and 2 K.
    assert!(bench(l, "air CO2").inside, "{:?}", bench(l, "air CO2"));
    assert!(bench(l, "surface T").inside);
    let early = l.rows[0].p_co2_ppm;
    assert!((last.p_co2_ppm - l.steady_p_ppm).abs() < (early - l.steady_p_ppm).abs(), "the air moved toward the steady state");
    // The shelf: the SEPM platform range for thickness; Milliman & Droxler's
    // reefs-to-shelves range for mass.
    assert!(bench(l, "shelf thickness rate").inside);
    assert!(bench(l, "shelf CaCO3").inside);
    // The river, to the order of magnitude of Dessert's Hawaii mean (HCO3
    // 407 umol/L, CO2 0.66e6 mol/km2/yr; basalt-weathering.md notes his own
    // eq. 2 over-predicts Hawaii 2.2 times): the model is the weathering
    // module's, within a factor of 10 here.
    let hco3 = bench(l, "river HCO3").model;
    let co2 = bench(l, "river CO2").model;
    assert!(hco3 > 40.7 && hco3 < 4070.0, "HCO3 {hco3} umol/L vs Hawaii 407");
    assert!(co2 > 0.066e6 && co2 < 6.6e6, "CO2 {co2} mol/km2/yr vs Hawaii 0.66e6");
    let alk = bench(l, "river alkalinity").model;
    assert!(alk > 4.7 && alk < 1040.0, "alkalinity {alk}");
    // The stalagmite's growth (the karst module's own benchmark range, SISAL:
    // 2e-5 to 1 mm/yr). In the world WITH LIFE: soil CO2 before life was an invented 2.6e-3 atm, a stalagmite needs a soil richer in CO2 than
    // the cave's air, and the lifeless default lays none (`before_life_the_islands_cave_lays_no_speleothem_and_with_life_it_does`).
    let c = shared_living().rows.last().unwrap().cave.unwrap();
    let mm_yr = 10.0 * c.stalagmite_cm / c.dry_years;
    println!("stalagmite {:.1} cm in {:.0} dry years = {:.4} mm/yr (SISAL 2e-5 to 1)", c.stalagmite_cm, c.dry_years, mm_yr);
    assert!(mm_yr > 2.0e-5 && mm_yr < 1.0);
    // The palagonite rind: Prause 2020's 1-42 um/yr is for 47-140 C; at the
    // sea floor's 280 K the pillows' rinds grow far slower. Printed.
    let pillow = l.units.iter().find(|u| u.name.contains("pillow")).expect("a pillow lava");
    println!("first pillow lava: {} ({:.1} m)", pillow.name, pillow.thickness_m);
}

#[test]
fn the_sea_the_air_and_the_strata_over_time() {
    let l = shared();
    println!("step  t kyr  pCO2 ppm  T K    top m  SL m   Ca mmol  TA mmol  Si umol  pH     Omega_cal");
    for r in &l.rows {
        println!(
            "{:>4} {:>6.0} {:>9.2} {:>7.2} {:>7.0} {:>5.0} {:>8.3} {:>8.3} {:>8.1} {:>6.3} {:>8.2}",
            r.step, r.t_years / 1000.0, r.p_co2_ppm, r.t_k, r.top_m, r.sea_level_m, r.sea.ca_mmol, r.sea.ta_mmol, r.sea.si_umol, r.sea.ph, r.sea.omega_calcite
        );
    }
    println!("island stack (bottom first), column | kind | name | m | tonnes:");
    for u in &l.units {
        if u.kind == "regolith" {
            continue;
        }
        println!("  {} | {} | {} | {:.1} m | {:.2e} t", u.column, u.kind, u.name, u.thickness_m, u.mass_t);
    }
    // The sea's ions stay seawater's: the island changes them by a few percent.
    let (s0, s1) = (&l.sea0, &l.sea1);
    for (a, b, n) in [(s0.na_mmol, s1.na_mmol, "Na"), (s0.mg_mmol, s1.mg_mmol, "Mg"), (s0.ca_mmol, s1.ca_mmol, "Ca"), (s0.cl_mmol, s1.cl_mmol, "Cl"), (s0.so4_mmol, s1.so4_mmol, "SO4")] {
        assert!((b / a - 1.0).abs() < 0.05, "{n}: {a} -> {b}");
    }
    assert!(s1.ta_mmol > s0.ta_mmol, "weathering and glass alteration add alkalinity");
    assert!(s1.si_umol > 0.0, "the sea took silica from the glass and the rock");
}

/// A JSON well-formedness check: brackets balance outside strings, strings
/// close, no NaN or infinity.
fn well_formed(j: &str) -> bool {
    let (mut in_str, mut esc) = (false, false);
    let mut stack: Vec<char> = Vec::new();
    for c in j.chars() {
        if in_str {
            if esc {
                esc = false;
            } else if c == '\\' {
                esc = true;
            } else if c == '"' {
                in_str = false;
            }
            continue;
        }
        match c {
            '"' => in_str = true,
            '{' | '[' => stack.push(c),
            '}' => {
                if stack.pop() != Some('{') {
                    return false;
                }
            }
            ']' => {
                if stack.pop() != Some('[') {
                    return false;
                }
            }
            _ => {}
        }
    }
    stack.is_empty() && !in_str && !j.contains("NaN") && !j.contains("inf")
}

#[test]
fn the_json_is_well_formed_and_deterministic() {
    let l = shared();
    let j = to_json(l);
    assert!(j.starts_with('{') && j.ends_with('}'));
    assert!(well_formed(&j), "malformed JSON");
    for key in ["\"seed\":22", "\"rows\":[", "\"strata\":[", "\"bench\":[", "\"book\":{", "\"sea_end\":", "\"p_co2_ppm\"", "\"oxides_wt\"", "\"book_end_equal\":true", "\"error\":null", "\"burial\":{\"on\":true", "\"max_t_c\"", "\"metamorphic\":{\"facies\":\"zeolite\"", "\"metamorphic\":null"] {
        assert!(j.contains(key), "missing {key}");
    }
    // The same inputs make the same bytes.
    let l2 = run(22, YEARS, DT, &Settings::default());
    assert_eq!(j, to_json(&l2), "the run is deterministic");
}

#[test]
fn write_the_page_json_for_seed_22() {
    let j = to_json(shared());
    assert!(well_formed(&j));
    let path = "target/experiments/island-22.json";
    if let Some(dir) = std::path::Path::new(path).parent() {
        if dir.exists() {
            std::fs::write(path, &j).expect("write island-22.json");
            println!("wrote {path} ({} bytes)", j.len());
        } else {
            println!("{} is missing; JSON not written ({} bytes)", dir.display(), j.len());
        }
    }
    assert!(j.len() > 20_000);
}

#[test]
fn a_short_run_under_water_still_balances() {
    // Three steps, all submarine: the quench, the vent, the glass and the sea.
    let l = run(22, 30_000.0, 10_000.0, &Settings::default());
    assert_eq!(l.error, None);
    assert!(l.rows.iter().all(|r| r.book_ok && !r.emerged));
    assert!(l.units.iter().all(|u| u.kind == "submarine" || u.kind == "cumulate"));
    assert!(Book { el: l.book1 }.same(&Book { el: l.book0 }).is_ok());
}

#[test]
fn a_cooler_plume_melts_less_and_the_book_still_balances() {
    let mut set = Settings::default();
    set.t_p_override_c = Some(1450.0);
    let cool = run(22, 40_000.0, 10_000.0, &set);
    let warm = run(22, 40_000.0, 10_000.0, &Settings::default());
    assert_eq!(cool.error, None);
    println!("T_P {:.0}: F {:.3} primary {}; T_P {:.0}: F {:.3} primary {}", cool.t_p_c, cool.f_melt, cool.primary, warm.t_p_c, warm.f_melt, warm.primary);
    assert!(cool.f_melt < warm.f_melt);
    assert!(cool.rows.iter().all(|r| r.book_ok));
}

#[test]
fn the_island_pushes_on_the_air_in_proportion_to_its_chains() {
    // The loop is closed: the island's net carbon is the thermostat's. One
    // chain is a speck against 4e18 mol of surface carbon; 5,000 identical
    // chains are not, and the thermostat's own book still equals chains x the
    // island's account.
    let go = |chains: i64| {
        let mut set = Settings::default();
        set.chains = chains;
        run(22, 100_000.0, 10_000.0, &set)
    };
    let (one, many) = (go(1), go(5_000));
    assert_eq!(many.error, None);
    assert!(many.rows.iter().all(|r| r.book_ok && r.th_book_ok));
    let net = many.rows.last().unwrap().world_c_mol;
    println!("net carbon to the air per chain {net:.3e} mol; pCO2 after 100 kyr: 1 chain {:.2} ppm, 5000 chains {:.2} ppm", one.rows.last().unwrap().p_co2_ppm, many.rows.last().unwrap().p_co2_ppm);
    assert!(net > 0, "the island degasses more than its rock and shelf take up");
    assert!(many.rows.last().unwrap().p_co2_ppm > one.rows.last().unwrap().p_co2_ppm * 1.005);
    assert!(many.rows.last().unwrap().t_k > one.rows.last().unwrap().t_k);
}

#[test]
fn bad_input_is_an_error_not_a_panic() {
    // A mantle store too small for the run is reported, not wrapped.
    let mut set = Settings::default();
    set.mantle_margin = 0.5;
    let l = run(22, 60_000.0, 10_000.0, &set);
    assert!(l.error.as_deref().is_some_and(|e| e.contains("ran out")), "{:?}", l.error);
    // The rows before it are exact.
    assert!(l.rows.iter().all(|r| r.book_ok));
}

// ---------------------------------------------------------------------------
// The sinking, the reef, the vent ore, and the long history
// ---------------------------------------------------------------------------
//
// The long run (`run_long`: a small volcano on the Hawaiian plate, 3 Myr, 20 kyr
// steps for the first 400 kyr and 100 kyr after) is made once and shared. What
// is asserted is what the sources support: the books (exactly), Darwin's
// sequence of reef stages, the shape of the island's top over time (it builds,
// peaks as the load stops, and sinks at the plate's thermal rate plus the
// swell's), the identity relative sea level = eustatic + sinking, the ore's
// grade against the USGS deposits. Moore 1987 and the Hawaiian chain's ages are
// PRINTED against the model's numbers, as the weathering's are: where the
// model's volcano is not Hawaii's, the misses show.

use crate::world::chem::flex::Stage;

fn long() -> &'static Ledger {
    static RUN: OnceLock<Ledger> = OnceLock::new();
    RUN.get_or_init(|| run_long(22))
}

/// The reef's stages through the run, each once, with the time it began, years.
fn stage_sequence(l: &Ledger) -> Vec<(Stage, f64)> {
    let mut out: Vec<(Stage, f64)> = Vec::new();
    for r in &l.rows {
        let s = r.reef_stage.expect("every row reads the reef");
        if out.last().map_or(true, |&(p, _)| p != s) {
            out.push((s, r.t_years));
        }
    }
    out
}

#[test]
fn the_eruption_factor_is_the_integral_of_the_shield_and_its_waning() {
    let mut set = Settings::default();
    // No waning by default: the whole run is the shield.
    assert_eq!(set.erupt_factor(0.0, 1.0e6), 1.0);
    set.shield_years = 100_000.0;
    set.wane_years = 30_000.0;
    assert_eq!(set.erupt_factor(0.0, 100_000.0), 1.0);
    // The mean over a step that straddles the end of the shield is the steady
    // part plus the exponential's integral, over the step.
    let (a, dt) = (80_000.0, 40_000.0);
    let exact = (20_000.0 + 30_000.0 * (1.0 - (-20_000.0f64 / 30_000.0).exp())) / dt;
    assert!((set.erupt_factor(a, dt) - exact).abs() < 1e-12);
    // Many small steps add to the same total as one big one.
    let total: f64 = (0..300).map(|k| set.erupt_factor(k as f64 * 10_000.0, 10_000.0) * 10_000.0).sum();
    let all = 100_000.0 + 30_000.0 * (1.0 - (-(3.0e6 - 100_000.0f64) / 30_000.0).exp());
    assert!((total - all).abs() < 1e-6 * all, "{total} vs {all}");
    // A zero e-fold is an abrupt stop.
    set.wane_years = 0.0;
    assert_eq!(set.erupt_factor(100_000.0, 10_000.0), 0.0);
}

#[test]
fn the_long_run_keeps_the_book_and_the_trace_ledger_exact_at_every_step() {
    let l = long();
    assert_eq!(l.error, None);
    assert_eq!(l.rows.len(), 46, "400 kyr in 20 kyr steps, then 2.6 Myr in 100 kyr");
    assert!((l.years - 3.0e6).abs() < 1.0);
    let start: i128 = l.book0.iter().sum();
    for r in &l.rows {
        assert!(r.book_ok, "step {}: the element book moved", r.step);
        assert!(r.th_book_ok, "step {}: the thermostat's carbon is not the island's account", r.step);
        assert_eq!(r.book_total_mol, start, "step {}", r.step);
        assert_eq!(r.reservoirs.iter().sum::<i128>(), start, "step {}", r.step);
        // Cu and Zn: what the vent fluid took from the rock is in the plume or
        // in the mound, exactly.
        assert!(r.ore.ledger_ok, "step {}: the Cu/Zn ledger", r.step);
        assert_eq!(r.ore.cu_rock, r.ore.cu_plume + r.ore.cu_mound, "step {}", r.step);
        assert_eq!(r.ore.zn_rock, r.ore.zn_plume + r.ore.zn_mound, "step {}", r.step);
    }
    assert!(Book { el: l.book1 }.same(&Book { el: l.book0 }).is_ok());
    let last = &l.rows.last().unwrap().ore;
    assert!(last.cu_rock > 0 && last.zn_rock > 0, "the fluid took copper and zinc from the rock");
    println!(
        "Cu: {:.3e} mol from the rock, {:.3e} to the plume ({:.2} %), {:.3e} in the mound; Zn: {:.3e}, {:.3e} ({:.2} %), {:.3e}",
        last.cu_rock as f64, last.cu_plume as f64, 100.0 * last.cu_plume as f64 / last.cu_rock as f64, last.cu_mound as f64,
        last.zn_rock as f64, last.zn_plume as f64, 100.0 * last.zn_plume as f64 / last.zn_rock as f64, last.zn_mound as f64
    );
    // The regional sea is still the sea after 3 Myr of reef and island.
    let (s0, s1) = (&l.sea0, &l.sea1);
    assert!((s1.salinity - s0.salinity).abs() < 0.2, "salinity {} -> {}", s0.salinity, s1.salinity);
    assert!((s1.kg / s0.kg - 1.0).abs() < 0.02);
    // The air stays the thermostat's.
    let end = l.rows.last().unwrap();
    assert!((end.p_co2_ppm - l.steady_p_ppm).abs() < 0.15 * l.steady_p_ppm, "{} vs {}", end.p_co2_ppm, l.steady_p_ppm);
}

#[test]
fn the_reef_goes_through_darwins_sequence_to_an_atoll() {
    let l = long();
    let seq = stage_sequence(l);
    for (s, t) in &seq {
        println!("  {:>9.0} kyr  {}", t / 1.0e3, s.label());
    }
    let order: Vec<Stage> = seq.iter().map(|s| s.0).collect();
    assert_eq!(order, vec![Stage::NoReef, Stage::Fringing, Stage::Barrier, Stage::Atoll], "none, fringing, barrier, atoll: never drowned");
    // The reef begins when the volcano reaches the sea, and not before.
    let first_reef = seq[1].1;
    let emerged = l.rows.iter().find(|r| r.emerged).expect("the volcano reaches the sea").t_years;
    assert_eq!(first_reef, emerged, "the reef begins in the step the volcano reaches the sea");
    // An atoll is a reef with no island in it: the volcano's top is under the
    // sea from the step the atoll begins.
    let atoll_at = seq[3].1;
    for r in &l.rows {
        let atoll = r.reef_stage == Some(Stage::Atoll);
        // (the step of the low sea, the last, has the sea 60 m lower: the top
        // that is 300 m down is not near it)
        assert_eq!(atoll, r.t_years >= atoll_at, "step {}", r.step);
        if atoll {
            assert!(!r.emerged, "step {}: an atoll has no island", r.step);
        }
    }
    // The reef keeps up with the sinking all the way (Hawaii's coral: 10.6
    // mm/yr against a few): its top is at the sea surface in every step until
    // the sea falls, and the carbonate has caught up with it by the end.
    let last = l.rows.last().unwrap();
    for r in l.rows.iter().filter(|r| r.reef_stage != Some(Stage::NoReef) && r.t_years < 2.9e6) {
        assert!(r.reef_depth_m.abs() < 1.0e-6 + 1.0, "step {}: the reef is {} m under", r.step, r.reef_depth_m);
    }
    assert!(last.reef_depth_m < 0.0, "the glacial low stand leaves the crest above the sea ({} m)", last.reef_depth_m);
    // The barrier reef's lagoon is deeper than the reef module's 6 m, and the
    // atoll's lagoon is the foundation's whole drop since the reef began.
    let at_atoll = l.rows.iter().find(|r| r.reef_stage == Some(Stage::Atoll)).unwrap();
    assert!(at_atoll.reef_lagoon_m > 1000.0, "lagoon {} m", at_atoll.reef_lagoon_m);
    // A reef of 1.7 km of limestone in the strata, aragonite until exposed.
    let lime = l.units.iter().find(|u| u.kind == "shelf limestone").expect("the reef's limestone");
    println!("{} | {:.0} m", lime.name, lime.thickness_m);
    assert!(lime.name.contains("atoll") && lime.thickness_m > 1000.0);
    // The lagoon behind the barrier dried when the low sea left its crest in
    // the air (the last step): an evaporite, and the dry cave in the reef.
    assert!(last.evaporites.iter().any(|e| e.0 == crate::world::chem::phase::Phase::Halite));
    assert!(l.rows.iter().filter(|r| !r.evaporites.is_empty()).all(|r| r.t_years > 2.9e6), "only a closed lagoon dries");
    assert!(last.cave.is_some());
}

#[test]
fn the_islands_top_builds_peaks_as_the_load_stops_and_sinks() {
    let l = long();
    let rows = &l.rows;
    // The shield: 100 kyr at the full rate; the top climbs every step of it and
    // of the waning after, to a peak, then falls every step after.
    let peak = rows.iter().enumerate().max_by(|a, b| a.1.top_m.partial_cmp(&b.1.top_m).unwrap()).unwrap().0;
    println!("peak {:+.0} m at {:.0} kyr", rows[peak].top_m, rows[peak].t_years / 1e3);
    assert!(rows[peak].t_years <= 300_000.0, "the peak is as the load stops");
    assert!(rows[..=peak].windows(2).all(|w| w[1].top_m > w[0].top_m), "the top climbs while the load grows");
    assert!(rows[peak..].windows(2).all(|w| w[1].top_m < w[0].top_m), "the top sinks once it stops");
    // Everything above the sea first, nothing before: submarine, then emerged.
    assert!(!rows[0].emerged && rows[peak].emerged);
    assert!(rows[peak].top_m > 500.0 && rows[peak].top_m < 1500.0, "a small island: {} m", rows[peak].top_m);
    // The eruption's own history: the full rate through the shield, then
    // waning, then none.
    assert!(rows.iter().take_while(|r| r.t_years <= 100_000.0).all(|r| r.erupt_share == 1.0));
    assert!(rows.windows(2).filter(|w| w[0].t_years >= 100_000.0).all(|w| w[1].erupt_share < w[0].erupt_share));
    assert!(rows.last().unwrap().erupted_km3 == 0.0, "the volcano is quiet at the end");
    // The plate: GDH1's sea floor at 90 Ma, Te 27 km (flexure.md: MacGregor's 26.7).
    println!("sea floor {:.0} m, Te {:.1} km", l.floor_depth0_m, l.te_m / 1e3);
    assert!((l.floor_depth0_m - 5448.0).abs() < 5.0);
    assert!((l.te_m / 1e3 - 27.0).abs() < 1.0);
    // The sinking after the load is the plate's thermal rate and the swell's
    // (flex.rs: 0.37 + 0.01 mm/yr): the top falls at it.
    let (a, b) = (&rows[rows.len() - 3], &rows[rows.len() - 2]);
    let rate = (a.top_m - b.top_m) / (b.t_years - a.t_years) * 1.0e3;
    println!("late sinking {rate:.3} mm/yr");
    assert!(rate > 0.37 && rate < 0.40, "{rate}");
    // The top is the pile less the sag and the thermal sinking: the pile is
    // `summit + built`, so the centre sank by the difference.
    let (built, sag) = (rows[peak].built_m, rows[peak].sag_centre_m);
    assert!(built > 0.0 && sag > 0.0 && sag < built);
    assert!(rows[peak].top_m < -Settings::default().summit_depth_m + built - sag + 1.0e-6, "less the thermal sinking");
    // Eventually it is under the sea: the island is gone.
    assert!(!rows.last().unwrap().emerged);
}

#[test]
fn relative_sea_level_is_the_eustatic_level_plus_the_sinking() {
    for l in [long(), shared()] {
        let mut prev = 0.0;
        for r in &l.rows {
            assert!((r.relative_sea_level_m - (r.sea_level_m + r.subsidence_m)).abs() < 1.0e-9, "step {}", r.step);
            assert!(r.subsidence_m >= prev - 1.0e-9, "step {}: the coast only sinks (the swell and the plate)", r.step);
            prev = r.subsidence_m;
        }
        assert!(l.rows.last().unwrap().subsidence_m > 0.0);
    }
    // The long run's sea falls 120 m in its last 100 kyr: relative to the sunk
    // coast it is still higher than the start's (the island sank 2 km).
    let end = long().rows.last().unwrap();
    assert!(end.sea_level_m < -50.0 && end.relative_sea_level_m > 1500.0);
}

#[test]
fn moore_1987_and_the_chains_reefs_are_printed_against_the_model() {
    let l = long();
    println!("benchmarks of the long run:");
    for b in &l.bench {
        println!("  {:<34} model {:>12.4} {:<12} source [{:.3}, {:.3}] {}  ({})", b.label, b.model, b.unit, b.low, b.high, if b.inside { "inside" } else { "OUTSIDE" }, b.source);
    }
    // Moore p. 99: the subaerial load sinks the plate faster than the
    // submarine (the water buoys the second): 12 against 4 mm/yr there.
    let sub = bench(l, "subsidence rate, submarine").model;
    let air = bench(l, "subsidence rate, subaerial").model;
    println!("centre sinks {sub:.1} mm/yr under a submarine load, {air:.1} under a subaerial (Moore: 4, 12)");
    assert!(air > sub && sub > 1.0 && air < 20.0);
    // The offset: flexure takes a large share of the pile (Moore: a half to
    // two thirds; flex.rs's own Hawaii gets 0.36-0.41 and so does this).
    let off = bench(l, "upbuilding offset").model;
    assert!(off > 0.3 && off < 0.7, "offset {off}");
    // The sea floor was 5.4 km down, as Moore's old floor under the ridge.
    assert!(l.floor_depth0_m > 5000.0);
    // The atoll forms, and when is the bench printed above: after 2.2 Myr here,
    // 11.7-28 Myr in the chain, whose islands were 4 km volcanoes, eroded.
    let atoll = bench(l, "atoll forms").model;
    assert!(atoll.is_finite() && atoll > 0.1 && atoll < 3.0, "atoll after {atoll} Myr");
    // The reef's own accretion is within Grigg's Table (Kure to Hawaii).
    assert!(bench(l, "reef CaCO3 accretion").inside);
    assert!(bench(l, "reef drowned").inside, "Hawaii's corals keep up");
    // The short run's island is too small to sink like Hawaii's: printed OUTSIDE.
    let short = bench(shared(), "subsidence rate, subaerial").model;
    println!("the 150 km2 island of the short run sinks {short:.2} mm/yr under a subaerial load");
    assert!(short < 1.0);
}

#[test]
fn the_vent_ore_is_a_named_stratum_that_follows_the_book_and_the_vms_grades() {
    let l = long();
    let u = l.units.iter().find(|u| u.kind == "massive sulphide").expect("a sulphide mound");
    println!("{} | {:.1} m | {:.2e} t | Cu {:.2} wt% Zn {:.2} wt%", u.name, u.thickness_m, u.mass_t, u.grade.unwrap().0, u.grade.unwrap().1);
    // Named from what it is made of: the iron sulphide, the zinc sulphide, the
    // copper-iron sulphide; no anhydrite (it dissolved when the vents died).
    assert!(u.name.contains("pyrrhotite") && u.name.contains("sphalerite") && u.name.contains("chalcopyrite"), "{}", u.name);
    assert!(!u.name.contains("anhydrite"));
    assert_eq!(u.column, "island");
    assert!(u.mass_t > 1.0e6 && u.mass_t < 1.0e8, "{} t: a VMS deposit is 0.1 to 100 Mt", u.mass_t);
    assert!(u.thickness_m > 1.0 && u.thickness_m < 200.0);
    // Zoning in the mound: the phases it is made of.
    let names: Vec<&str> = u.phases.iter().map(|p| p.0).collect();
    assert!(names.contains(&"pyrrhotite") && names.contains(&"sphalerite") && names.contains(&"chalcopyrite"));
    // The grades against the USGS deposits (vms.md): Zn inside 1.5-7 wt%; Cu a
    // little under the 1.0 of the lowest (printed in the benchmarks).
    let (cu, zn) = u.grade.unwrap();
    assert!(bench(l, "ore grade Zn").inside, "Zn {zn}");
    assert!(cu > 0.5 && cu < 6.0, "Cu {cu}");
    // Ore is laid while the volcano is submarine and for `ore_after_years`
    // after it reaches the sea, and not again.
    let set = Settings::long_run();
    let emerged = l.rows.iter().find(|r| r.emerged).unwrap().t_years;
    assert!(l.rows[0].ore.active, "the first flows are under the sea");
    for r in &l.rows {
        let t0 = r.t_years - r.dt_years;
        assert_eq!(r.ore.active, t0 < emerged + set.ore_after_years, "step {} (starts at {t0})", r.step);
    }
    // The anhydrite went back to the sea with the vents: the whole mound is
    // sulphide, and only the sulphides are quoted for grade.
    let end = &l.rows.last().unwrap().ore;
    assert!((end.mound_t - end.sulphide_t).abs() < 1.0e-9 * end.mound_t);
    let peak_mound = l.rows.iter().map(|r| r.ore.mound_t).fold(0.0, f64::max);
    assert!(peak_mound > end.mound_t, "the active mound held anhydrite ({peak_mound} Mt) that dissolved ({} Mt)", end.mound_t);
    // The mound does not grow once the vents are dead.
    let dead: Vec<&Row> = l.rows.iter().filter(|r| !r.ore.active).collect();
    assert!(dead.windows(2).all(|w| w[1].ore.mound_t == w[0].ore.mound_t));
}

#[test]
fn the_default_short_run_has_no_ore_and_sinks_a_little() {
    // The default settings keep the page's chain as it was: no ore (the
    // all-submarine 30 kyr run lays only lava), a 150 km2 load the plate carries.
    let l = shared();
    assert!(l.rows.iter().all(|r| !r.ore.active && r.ore.mound_t == 0.0));
    assert!(l.units.iter().all(|u| u.kind != "massive sulphide"));
    let top = l.rows.iter().map(|r| r.top_m).fold(f64::NEG_INFINITY, f64::max);
    let last = l.rows.last().unwrap();
    println!("short run: top {top:+.0} m, built {:.0} m, sag {:.1} m ({:.1} %), coast sank {:.1} m", last.built_m, last.sag_centre_m, 100.0 * last.sag_centre_m / last.built_m, last.subsidence_m);
    assert!(last.sag_centre_m / last.built_m < 0.02, "a 150 km2 load on a 27 km plate is carried");
    // Its reef follows the stages and keeps up; the carbonate is never above it.
    let seq = stage_sequence(l);
    let order: Vec<Stage> = seq.iter().map(|s| s.0).collect();
    println!("short run stages: {:?}", seq.iter().map(|s| (s.0.label(), s.1 / 1e3)).collect::<Vec<_>>());
    assert_eq!(&order[..3], &[Stage::NoReef, Stage::Fringing, Stage::Barrier]);
    assert!(l.rows.iter().all(|r| r.reef_stage != Some(Stage::Drowned)));
    for r in l.rows.iter().filter(|r| r.reef_stage != Some(Stage::NoReef)) {
        assert!(r.reef_carbonate_top_m <= r.reef_top_m + 1.0e-6, "step {}: carbonate {} m above the reef's top {} m", r.step, r.reef_carbonate_top_m, r.reef_top_m);
    }
    // A lagoon only dries behind a barrier reef or an atoll.
    for r in l.rows.iter().filter(|r| !r.evaporites.is_empty()) {
        assert!(matches!(r.reef_stage, Some(Stage::Barrier | Stage::Atoll)), "step {}: evaporites in a lagoon that does not exist", r.step);
    }
}

#[test]
fn a_reef_that_cannot_keep_up_drowns_and_the_book_still_balances() {
    // Kure's corals (0.2 mm/yr, Grigg 1982: past the Darwin Point) on the long
    // run's sinking island: the reef gives up once the load sinks it past the
    // drowning depth, and the carbonate stops with it. No ore here (it costs
    // seconds a step; the run is the first 400 kyr).
    let mut set = Settings::long_run();
    set.reef_site = crate::world::chem::flex::Site::Kure;
    set.vent_ore_share = 0.0;
    let l = run_schedule(22, &[(400_000.0, 20_000.0)], &set);
    assert_eq!(l.error, None);
    assert!(l.rows.iter().all(|r| r.book_ok && r.th_book_ok));
    let seq = stage_sequence(&l);
    println!("Kure's reef: {:?}", seq.iter().map(|s| (s.0.label(), s.1 / 1e3)).collect::<Vec<_>>());
    assert_eq!(seq.last().unwrap().0, Stage::Drowned);
    let at = seq.last().unwrap().1;
    // Once drowned it lays nothing.
    assert!(l.rows.iter().filter(|r| r.t_years > at).all(|r| r.shelf_laid_mol == 0));
    assert!(l.rows.last().unwrap().reef_depth_m > crate::world::chem::flex::DROWN_DEPTH_M);
}

#[test]
fn a_schedule_of_steps_that_do_not_divide_is_an_error() {
    // The reef's base step is the shortest; a step that is not a whole number
    // of it is refused, and nothing runs.
    let l = run_schedule(22, &[(100_000.0, 30_000.0), (60_000.0, 20_000.0)], &Settings::default());
    assert!(l.error.as_deref().is_some_and(|e| e.contains("whole number")), "{:?}", l.error);
    assert!(l.rows.is_empty());
}

#[test]
fn the_long_json_is_well_formed_and_written() {
    let l = long();
    let j = to_json(l);
    assert!(j.starts_with('{') && j.ends_with('}'));
    assert!(well_formed(&j), "malformed JSON");
    for key in [
        "\"seed\":22", "\"rows\":[", "\"strata\":[", "\"bench\":[", "\"book_end_equal\":true", "\"error\":null", "\"subsidence_m\"", "\"relative_sea_level_m\"", "\"reef_stage\":\"atoll\"",
        "\"reef_stage\":\"barrier reef\"", "\"reef_top_m\"", "\"ore\":{", "\"cu_wt\"", "\"zn_wt\"", "\"mound_t\"", "\"grade_wt\":{", "\"massive sulphide\"", "\"floor_depth0_m\"", "\"load_km2\":10433", "\"burial\":{\"on\":true", "\"max_depth_m\"", "\"q_surface_mw_m2\"", "\"hot_layers\"",
    ] {
        assert!(j.contains(key), "missing {key}");
    }
    let path = "target/experiments/island-22-long.json";
    if let Some(dir) = std::path::Path::new(path).parent() {
        if dir.exists() {
            std::fs::write(path, &j).expect("write island-22-long.json");
            println!("wrote {path} ({} bytes)", j.len());
        } else {
            println!("{} is missing; JSON not written ({} bytes)", dir.display(), j.len());
        }
    }
    assert!(j.len() > 50_000);
}

#[test]
fn a_big_island_sized_shield_stands_10_km_high_and_reaches_an_atoll_when_the_chains_does() {
    // The reason `Settings::long_run` builds a small volcano: flex.rs's own
    // history of a Big-Island-sized one (a million years at 0.2 km3/yr over
    // 10,433 km2, the swell on) stands 10.5 km up when the load stops and, with
    // no erosion, takes 29 Myr to sink under the sea: Midway's age (~28 Myr,
    // Grigg 1983) and the order of the French Frigate Shoals (11.7 Myr) to
    // Midway range, with a volcano twice Hawaii's height.
    use crate::world::chem::flex::{island_history, stage_changes, IslandInput, Site, HAWAII_PLATE_AGE_MA};
    let set = Settings::long_run();
    let mut inp = IslandInput::from_island(&set, 40.0e6, 1.0e5, HAWAII_PLATE_AGE_MA, 2900.0, Site::Hawaii);
    inp.flex.area_m2 = set.load_km2 * 1.0e6;
    inp.flex.swell_mm_yr = set.swell_mm_yr;
    inp.erupt_km3_per_yr = 0.2;
    inp.erupt_years = 1.0e6;
    inp.sea_fall_m = 0.0;
    let h = island_history(&inp).unwrap();
    let peak = h.run.rows.iter().map(|r| r.top_m).fold(f64::MIN, f64::max);
    let ch = stage_changes(&h.reef);
    println!("a million-year Big Island shield: peak {peak:.0} m; stages {:?}", ch.iter().map(|c| (c.1.label(), c.0 / 1e6)).collect::<Vec<_>>());
    assert!(peak > 10_000.0 && peak < 11_000.0, "{peak}");
    let atoll = ch.iter().find(|c| c.1 == Stage::Atoll).expect("it ends an atoll").0 / 1e6;
    assert!(atoll > 28.0 && atoll < 30.0, "{atoll}");
}

// ---------------------------------------------------------------------------
// Three inconsistencies of the long run, found by the viewer, and their tests
// ---------------------------------------------------------------------------

/// The eustatic sea level at `t` years of a run of `years`, m, from the
/// settings alone: 0, then a linear fall of `sea_fall_m` between the shares
/// `sea_fall_from` and `sea_fall_to`, then flat.
fn eustatic(set: &Settings, years: f64, t: f64) -> f64 {
    let (a, b) = (set.sea_fall_from * years, set.sea_fall_to * years);
    -set.sea_fall_m * ((t - a) / (b - a)).clamp(0.0, 1.0)
}

/// Metres of reef that `mol` of aragonite makes on the shelf: the island's own bulk volume (the molar volume, the shelf's porosity)
/// over the shelf's area. The kinetics' growth, read from a row's `shelf_laid_mol`.
fn shelf_metres(mol: i64, set: &Settings) -> f64 {
    let mut l = Layer::new(Origin::Precipitated, 0).with_texture(set.shelf_porosity_pm, 8);
    l.add(Phase::Aragonite, mol).expect("whole moles");
    thickness_m(&l, set.shelf_km2 * 1.0e6)
}

/// One step of the reef's two books.
struct ReefStep {
    step: usize,
    dt_years: f64,
    stage: Stage,
    /// What the reef asked the carbonate to lay, m: the step's relative sea-level rise (the eustatic change plus the foundation's sinking)
    /// less the depth the reef's own top gained on the sea; flex.rs's accretion, from the rows' sea level, sinking and depth.
    demand_m: f64,
    /// What the kinetics laid, m: the moles of aragonite the step precipitated, as a thickness.
    laid_m: f64,
    /// The cumulative shortfall of the kinetics' growth against the accommodation, m: the shelf's depth (the first carbonate fills it)
    /// plus every demand, less everything the kinetics laid; nothing where the growth has met the demand.
    shortfall_m: f64,
    /// The gap the viewer sees: the reef's top less the carbonate's, m.
    gap_m: f64,
    /// The reef's crest stands above the sea (the foundation's drop in the sea falls past it): the aragonite is inverted to calcite,
    /// 8 % thicker, which no kinetics laid.
    exposed: bool,
    omega_start: f64,
}

/// The reef's books of a run, one entry for every step the reef exists in. The demand is DERIVED from the rows' accommodation and
/// checked against flex.rs's own accretion (`reef_growth_mm_yr`), so the shortfall is the physics' and the gap is the island's:
/// the test is that they are one number.
fn reef_books(l: &Ledger) -> Vec<ReefStep> {
    let set = &l.settings;
    let (mut asked, mut laid_all) = (set.shelf_depth_m, 0.0f64);
    let mut prev: Option<(f64, f64, f64)> = None;
    let mut out = Vec::new();
    for r in &l.rows {
        let growth = r.reef_growth_mm_yr * 1.0e-3 * r.dt_years;
        let stage = r.reef_stage.expect("every row reads the reef");
        // The accommodation: sea level + sinking, less the depth the reef's top has under the sea.
        let demand = match prev {
            Some((sea, sub, depth)) => (r.sea_level_m - sea) + (r.subsidence_m - sub) - (r.reef_depth_m - depth),
            None => growth,
        };
        assert!((demand - growth).abs() < 1.0e-6 * (1.0 + growth), "step {}: the accommodation asks {demand} m of reef, flex.rs's accretion is {growth} m", r.step);
        prev = if stage == Stage::NoReef { None } else { Some((r.sea_level_m, r.subsidence_m, r.reef_depth_m)) };
        let laid = shelf_metres(r.shelf_laid_mol, set);
        asked += demand;
        laid_all += laid;
        let short = (asked - laid_all).max(0.0);
        if stage != Stage::NoReef {
            out.push(ReefStep { step: r.step, dt_years: r.dt_years, stage, demand_m: demand, laid_m: laid, shortfall_m: short, gap_m: r.reef_top_m - r.reef_carbonate_top_m, exposed: r.reef_depth_m < 0.0, omega_start: r.shelf_omega_start });
        }
    }
    out
}

#[test]
fn the_reef_carbonate_lags_its_top_by_exactly_what_the_kinetics_fall_short() {
    // The reef's top is flex.rs's: a coral reef that keeps up with the sinking and the sea, at the accretion its sea asks. The
    // carbonate is what the sea's kinetics (deposit.rs, at the sea's own omega_aragonite) could lay. A reef that cannot be built as
    // fast as it is asked to keep up falls behind and drowns, which is real: the carbonate stands under the reef's top by the
    // cumulative shortfall. Seed 22's home is a cooler planet than the Earth this was first written on (its sea's omega_aragonite is
    // 2.05 where Earth's is 2.69), so its kinetics lay less than the Hawaii-site reef asks in the first steps and the carbonate lags
    // 25-61 m, then catches up as the sinking slows. This holds the invariant, not a zero: at every step the gap is the shortfall.
    let l = long();
    let books = reef_books(l);
    assert!(!books.is_empty());
    println!("seed 22's open sea is at omega_aragonite {:.2} (the regional sea's, at each step's start, with the rivers' alkalinity in it, is the column below)", l.sea0.omega_aragonite);
    println!("seed 22's reef, per step: demand and kinetic growth (mm/yr), the regional sea's omega_aragonite at the step's start, the cumulative shortfall and the gap (m)");
    let (mut worst, mut worst_diff) = (0.0f64, 0.0f64);
    let mut prev_gap = l.settings.shelf_depth_m;
    for b in &books {
        let (dem, kin) = (b.demand_m / b.dt_years * 1.0e3, b.laid_m / b.dt_years * 1.0e3);
        println!("  step {:2} {:<8} demand {dem:6.2} kinetic {kin:6.2} omega {:7.3} shortfall {:9.4} gap {:9.4}", b.step, b.stage.label(), b.omega_start, b.shortfall_m, b.gap_m);
        worst = worst.max(b.gap_m);
        if !b.exposed {
            worst_diff = worst_diff.max((b.gap_m - b.shortfall_m).abs());
        }
        if b.exposed {
            // An exposed reef lays nothing; its aragonite turns to calcite, which is thicker, and can only close a lag the kinetics left.
            assert!(b.gap_m <= b.shortfall_m + 1.0e-9, "step {}: the exposed carbonate lags {} m, the shortfall was {} m", b.step, b.gap_m, b.shortfall_m);
        } else {
            assert!((b.gap_m - b.shortfall_m).abs() < 1.0e-9, "step {}: the carbonate stands {} m under the reef's top; the kinetics' shortfall is {} m", b.step, b.gap_m, b.shortfall_m);
            // Where the kinetics laid less than was asked the gap opens; where they laid more it closes (the margin is the whole moles'
            // and the sub-steps' rounding, 1e-4 m).
            if b.laid_m < b.demand_m - 1.0e-3 {
                assert!(b.gap_m > prev_gap, "step {}: the kinetics fell short ({kin:.2} against {dem:.2} mm/yr) but the gap closed", b.step);
            }
            if b.laid_m > b.demand_m + 1.0e-3 {
                assert!(b.gap_m < prev_gap, "step {}: the kinetics laid more than was asked but the gap opened", b.step);
            }
            // Where the growth has met the demand there is no gap (the original bound: the whole moles' rounding is 1e-4 m).
            if b.shortfall_m < 0.01 {
                assert!(b.gap_m > -1.0e-9 && b.gap_m < 0.01, "step {}: the kinetics have kept up but the gap is {} m", b.step, b.gap_m);
            }
        }
        assert!(b.gap_m > -1.0e-9, "step {}: the carbonate stands {} m above the reef's top", b.step, -b.gap_m);
        prev_gap = b.gap_m;
    }
    println!("seed 22's largest gap between the reef's top and the carbonate's: {worst:.2} m (the shortfall and the gap agree to {worst_diff:.2e} m over the steps the reef is under the sea)");
}

#[test]
fn the_reef_carbonate_is_where_the_reef_top_is() {
    // Where the kinetics CAN keep up with the reef, the carbonate is where the reef's top is. Cause of the viewer's first finding: the
    // reef's top is flex.rs's, the carbonate's is what the sea could lay. With the regional sea's 1000-yr relaxation the sea gave a
    // reef only ~5 mm/yr and the carbonate lagged the loading's 8.6 mm/yr by up to 270 m; the reef is flushed by the open ocean in
    // `reef_flush_years` and laid in `reef_substep_years` pieces, with the surface that the kinetics need, and the two agree.
    //
    // The case: the same island and the same sea (seed 22's omega_aragonite, the same kinetic surface), with the plate carrying a
    // 3000 km2 load instead of the Big Island's 10,433: it sinks more slowly, so the reef asks for less (at most ~4.8 mm/yr), which
    // the kinetics lay as fast as it is asked. (Seed 22's own run, which asks for 8.6 mm/yr against the kinetics' 7.4, is the test
    // above: its carbonate lags by the shortfall.)
    let mut set = Settings::long_run();
    set.load_km2 = 3000.0;
    let keeps_up = run_schedule(22, &[(400_000.0, 20_000.0)], &set);
    assert_eq!(keeps_up.error, None);
    let books = reef_books(&keeps_up);
    assert!(!books.is_empty());
    let mut worst = 0.0f64;
    for b in &books {
        worst = worst.max(b.gap_m);
        assert!(b.gap_m > -1.0e-9, "step {}: the carbonate stands {} m above the reef's top", b.step, -b.gap_m);
        assert!(b.gap_m < 0.01, "step {}: the carbonate is {} m under the reef's top", b.step, b.gap_m);
    }
    let (dem, kin) = books.iter().fold((0.0f64, 0.0f64), |(d, k), b| (d.max(b.demand_m / b.dt_years * 1.0e3), k.max(b.laid_m / b.dt_years * 1.0e3)));
    println!("a 3000 km2 load: the reef asks at most {dem:.2} mm/yr, the kinetics lay at most {kin:.2}; largest gap between the reef's top and the carbonate's: {worst:.4} m");
    // The cause, held: the regional sea's own 1000-yr relaxation and a fixed
    // twenty sub-steps cannot supply the loading's reef.
    let mut set = Settings::long_run();
    set.reef_flush_years = set.sea_mix_years;
    set.reef_substep_years = 0.0;
    set.shelf_roughness = 100.0;
    set.vent_ore_share = 0.0;
    let slow = run_schedule(22, &[(400_000.0, 20_000.0)], &set);
    assert_eq!(slow.error, None);
    let gap = slow.rows.iter().filter(|r| r.reef_stage != Some(Stage::NoReef)).map(|r| r.reef_top_m - r.reef_carbonate_top_m).fold(0.0, f64::max);
    println!("with the regional sea's 1000 yr and 20 sub-steps the gap is {gap:.0} m");
    assert!(gap > 100.0, "{gap}");
    assert!(slow.rows.iter().all(|r| r.book_ok), "and the book is exact either way");
}

#[test]
fn the_reefs_thickness_is_one_number_in_the_rows_and_in_the_strata() {
    // Cause of the second: the row's thickness was read before the cave step,
    // which inverts the exposed aragonite to calcite (36.9 cm3/mol against
    // 34.2: the same moles are 8 % thicker) and dissolves some. The row is the
    // state at the step's end, as the strata are: they are the same function of
    // the same layer. Stepped by hand through the short run (which exposes its
    // reef to the falling sea), every step's row equals the strata.
    let dts = vec![DT; 20];
    let mut isl = Island::new_scheduled(22, &dts, &Settings::default()).unwrap();
    let mut inverted_seen = false;
    for dt in dts {
        let row = isl.step(dt).unwrap();
        let area = isl.area_m2(Column::Shelf);
        assert_eq!(row.shelf_thick_m, thickness_m(&isl.shelf, area), "step {}", row.step);
        if let Some(u) = isl.strata().iter().find(|u| u.kind == "shelf limestone") {
            assert_eq!(row.shelf_thick_m, u.thickness_m, "step {}: rows and strata", row.step);
        }
        inverted_seen |= isl.shelf.mol_of(Phase::Calcite) > 0;
    }
    assert!(inverted_seen, "the run exposes the reef: the case that disagreed");
    // And in the long run's last row.
    let l = long();
    let lime = l.units.iter().find(|u| u.kind == "shelf limestone").expect("the reef's limestone");
    assert_eq!(l.rows.last().unwrap().shelf_thick_m, lime.thickness_m);
    println!("reef limestone {:.2} m in the rows and the strata", lime.thickness_m);
}

#[test]
fn the_rows_sea_level_is_the_eustatic_level_at_the_rows_time() {
    // Cause of the third: the row held the step's MEAN sea level (the middle
    // of the last 100 kyr step's 120 m fall is -60 m) beside a time that is the
    // step's end (-120 m). The row is the state at its time; the mean is its
    // own field, and what the step's chemistry saw.
    let mut long_set = Settings::long_run();
    long_set.sea_fall_m = 120.0;
    for (l, set) in [(long(), Settings::long_run()), (shared(), Settings::default())] {
        for r in &l.rows {
            let (t0, t1) = (r.t_years - r.dt_years, r.t_years);
            assert!((r.sea_level_m - eustatic(&set, l.years, t1)).abs() < 1.0e-9, "step {}: {} m at {t1} yr", r.step, r.sea_level_m);
            assert!((r.sea_level_mean_m - eustatic(&set, l.years, 0.5 * (t0 + t1))).abs() < 1.0e-9, "step {}: the mean", r.step);
            assert_eq!(r.emerged, r.top_m > r.sea_level_m, "step {}", r.step);
            assert!((r.relative_sea_level_m - (r.sea_level_m + r.subsidence_m)).abs() < 1.0e-9);
        }
        // The run ends on the fall the settings give, whole.
        let end = l.rows.last().unwrap();
        assert!((end.sea_level_m + set.sea_fall_m).abs() < 1.0e-9, "ends at {} m, settings say -{} m", end.sea_level_m, set.sea_fall_m);
        assert!(end.sea_level_mean_m > end.sea_level_m, "the last step's mean is above its end");
    }
    let end = long().rows.last().unwrap();
    println!("long run ends: eustatic {:.0} m (mean of the last step {:.0} m), relative {:.0} m", end.sea_level_m, end.sea_level_mean_m, end.relative_sea_level_m);
    // The reef the row reads is on the same sea: its top is its depth under it.
    for r in long().rows.iter().filter(|r| r.reef_stage != Some(Stage::NoReef)) {
        assert!((r.reef_top_m - (r.sea_level_m - r.reef_depth_m)).abs() < 1.0e-9, "step {}: the reef's top and depth are on different seas", r.step);
    }
}

// ---------------------------------------------------------------------------
// The burial: the island column's heat, pressure and recrystallisation
// ---------------------------------------------------------------------------
//
// What is asserted: the thermal model's own identities (heat is conserved
// through the pile; the plate's flux matches the half-space's; temperature and
// pressure rise with depth; the pressure is the weight of the layers above),
// the threshold rule and the cache, the books (exactly, with burial on and with
// everything hot), and that no facies is named outside its published window.
// What is PRINTED, not asserted: the deepest layers' (P, T) and assemblage
// against the facies ranges, and the sequence with depth: no source read gives
// an ocean-island pile's zeolite-to-greenschist sequence with depth (the
// facies ranges are Wikipedia's, metamorphic-facies.md section 2; Surtsey's
// cores are glass alteration at 47-140 C, palagonite.md).

use crate::world::chem::heat;

/// The island column's units of a ledger, top first, with their burial.
fn column(l: &Ledger) -> Vec<&UnitReport> {
    let mut v: Vec<&UnitReport> = l.units.iter().filter(|u| u.column == "island" && u.burial.is_some()).collect();
    v.sort_by(|a, b| a.burial.unwrap().0.partial_cmp(&b.burial.unwrap().0).unwrap());
    v
}

#[test]
fn the_pile_over_the_plate_conserves_heat_and_matches_the_half_space() {
    // One slab of k = 2 W/m/K and 3 km on the 90 Ma sea floor, no heat of its
    // own: the flux through it is the half-space's `G (Tm - Ts) / (1 + G R)`
    // (G = k / sqrt(pi kappa t) is the plate's conductance, R = h / k the
    // pile's resistance), worked out here from heat.rs's own half-space flow.
    let (h, k, ts, age) = (3000.0, 2.0, 280.0, 90.0);
    let slab = |a: f64| heat::Slab { thickness_m: h, k_w_m_k: k, a_w_m3: a };
    let g = plate_geotherm(&[slab(0.0)], ts, age).unwrap();
    let q_free = heat::oceanic_heat_flow_w_m2(age, ts, heat::OCEAN_T_MANTLE_K, heat::OCEAN_K_W_M_K, heat::OCEAN_KAPPA_M2_S);
    let g_plate = q_free / (heat::OCEAN_T_MANTLE_K - ts);
    let q = g_plate * (heat::OCEAN_T_MANTLE_K - ts) / (1.0 + g_plate * h / k);
    println!("free sea floor {:.2} mW/m2, under 3 km of rock {:.2} mW/m2", q_free * 1e3, q * 1e3);
    assert!((g.q_surface() - q).abs() < 1.0e-9 * q, "{} vs {q}", g.q_surface());
    assert!((g.foot.2 - q).abs() < 1.0e-9 * q, "no heat of its own: the same flux at the foot");
    // The foot is hotter than the sea floor was, by the flux over the pile.
    assert!((g.foot.1 - (ts + q * h / k)).abs() < 1.0e-6);
    // The plate's own flux at that temperature is the pile's.
    let q_plate = heat::oceanic_heat_flow_w_m2(age, g.foot.1, heat::OCEAN_T_MANTLE_K, heat::OCEAN_K_W_M_K, heat::OCEAN_KAPPA_M2_S);
    assert!((q_plate - q).abs() < 1.0e-9 * q, "{q_plate} vs {q}");
    assert!(q < q_free, "a pile insulates the plate");
    // With heat of its own, A h more leaves the top than enters the foot.
    let a = 1.0e-6;
    let g2 = plate_geotherm(&[slab(a)], ts, age).unwrap();
    assert!((g2.q_surface() - g2.foot.2 - a * h).abs() < 1.0e-12, "{} {}", g2.q_surface(), g2.foot.2);
    let q_plate2 = heat::oceanic_heat_flow_w_m2(age, g2.foot.1, heat::OCEAN_T_MANTLE_K, heat::OCEAN_K_W_M_K, heat::OCEAN_KAPPA_M2_S);
    assert!((q_plate2 - g2.foot.2).abs() < 1.0e-9 * q_plate2);
    // An older plate is colder and gives less.
    let g3 = plate_geotherm(&[slab(0.0)], ts, 180.0).unwrap();
    assert!(g3.q_surface() < g.q_surface());
}

#[test]
fn the_island_column_is_heated_by_the_plate_and_loaded_by_its_own_weight() {
    for l in [shared(), long()] {
        let set = &l.settings;
        println!("burial of the {}-step run (plate {} Ma):", l.rows.len(), set.plate_age_myr);
        for r in &l.rows {
            let b = &r.burial;
            assert!(b.on && b.layers > 0, "step {}", r.step);
            assert!((b.plate_age_myr - (set.plate_age_myr + r.t_years / 1.0e6)).abs() < 1.0e-9, "step {}: the plate ages", r.step);
            // The pile insulates the plate: what enters its foot is less than
            // the bare sea floor of that age gives (within 10 %: a few km of
            // rock is a small resistance beside the plate's), and what leaves
            // the top exceeds it by the pile's own heat (a few per cent of the
            // flow: basalt's 0.1-0.3 uW/m3 over a few km).
            let free = heat::oceanic_heat_flow_w_m2(b.plate_age_myr, set.seafloor_k, heat::OCEAN_T_MANTLE_K, heat::OCEAN_K_W_M_K, heat::OCEAN_KAPPA_M2_S) * 1.0e3;
            assert!(b.q_foot_mw_m2 < free && b.q_foot_mw_m2 > 0.9 * free, "step {}: {} mW/m2 into the foot against the bare plate's {free}", r.step, b.q_foot_mw_m2);
            assert!(b.q_surface_mw_m2 >= b.q_foot_mw_m2 && b.q_surface_mw_m2 < 1.05 * b.q_foot_mw_m2, "step {}: {} out of the top, {} in", r.step, b.q_surface_mw_m2, b.q_foot_mw_m2);
            // Temperature rises down the pile; the deepest layer is no hotter
            // than the foot, and the sea or the air is the top.
            assert!(b.t_foot_c > b.surface_k - 273.15 && b.max_t_c <= b.t_foot_c + 1.0e-9 && b.max_t_c > b.surface_k - 273.15, "step {}", r.step);
            assert!(b.max_depth_m < b.pile_m && b.max_p_kbar > 0.0);
            // Every row's surface is the sea floor's or the thermostat's (the T
            // the step ran at; the row's `t_k` is the thermostat after it, a
            // hundredth of a K on).
            assert!(b.surface_k == set.seafloor_k || (b.surface_k - r.t_k).abs() < 0.5, "step {}: surface {} K, thermostat {} K", r.step, b.surface_k, r.t_k);
        }
        // Through the strata: down the column both rise, never fall.
        let col = column(l);
        assert!(col.len() > 20);
        for w in col.windows(2) {
            let (a, b) = (w[0].burial.unwrap(), w[1].burial.unwrap());
            assert!(b.0 >= a.0 && b.1 >= a.1 && b.2 >= a.2, "{a:?} then {b:?}");
        }
        let last = l.rows.last().unwrap();
        println!(
            "  end: pile {:.0} m, deepest layer {:.0} m down at {:.3} kbar, {:.1} C; foot {:.1} C; {:.1} mW/m2 out of the top",
            last.burial.pile_m, last.burial.max_depth_m, last.burial.max_p_kbar, last.burial.max_t_c, last.burial.t_foot_c, last.burial.q_surface_mw_m2
        );
    }
    // The short run's pile stands in the air: the pressure at the deepest layer
    // is the weight of the rock above it, rho g z, g the world's own gravity
    // (seed 22's is not 9.81) and rho the lava's 2.4-3.0 t/m3 (vesicular flows
    // 2.9, glass 2.8).
    let l = shared();
    let (d, p, _) = column(l).last().unwrap().burial.unwrap();
    let g = 9.80665 * crate::world::cosmos::Cosmos::of_with(22, crate::world::cosmos::Disc::Sossi2022).home.gravity as f64 / 1000.0;
    let rho = p * 1.0e8 / (g * d);
    println!("deepest layer: {d:.0} m, {p:.3} kbar under g = {g:.2} m/s2: mean rock {rho:.0} kg/m3");
    assert!(rho > 2400.0 && rho < 3000.0, "{rho}");
    // The long run's pile is the same rock under the sea: the sea's weight is
    // added and its floor is the top (a colder one), once the island has sunk.
    let l = long();
    let up = l.rows.iter().position(|r| r.emerged).expect("the volcano reaches the sea");
    let sunk = up + l.rows[up..].iter().position(|r| !r.emerged).expect("the island sinks under the sea");
    assert!(sunk > 0 && l.rows[sunk - 1].burial.surface_k > l.settings.seafloor_k, "the air is the top before it sinks");
    let (dry, last) = (&l.rows[sunk - 1].burial, &l.rows.last().unwrap().burial);
    assert_eq!(l.rows[sunk].burial.surface_k, l.settings.seafloor_k);
    assert_eq!(last.surface_k, l.settings.seafloor_k);
    assert!(last.max_p_kbar > dry.max_p_kbar, "the sea over the sinking island adds its weight: {} -> {} kbar", dry.max_p_kbar, last.max_p_kbar);
}

#[test]
fn wet_glass_is_cooked_at_the_low_threshold_and_dry_flows_wait_for_250_c() {
    let l = shared();
    let set = &l.settings;
    let col = column(l);
    let cooked: Vec<&&UnitReport> = col.iter().filter(|u| u.metamorphic.is_some()).collect();
    println!("{} of {} island strata cooked (wet: {} C or {} kbar; dry: {} C):", cooked.len(), col.len(), set.meta_min_t_c, set.meta_min_p_kbar, set.meta_dry_min_t_c);
    for u in &col {
        let (d, p, t) = u.burial.unwrap();
        match &u.metamorphic {
            Some(m) => {
                // Nothing here reaches 250 C, so every cooked unit is a wet one,
                // glass or hyaloclastite, past the low threshold.
                assert!(m.wet && (m.p_kbar >= set.meta_min_p_kbar || m.t_c >= set.meta_min_t_c), "{d:.0} m: {}", u.name);
                assert_eq!(u.origin, "metamorphosed");
                assert!(u.name.contains(" after "), "{}", u.name);
                assert!(u.kind == "submarine", "{}: only glass and hyaloclastite are wet enough", u.name);
                // No facies outside its window: at 1 kbar and 80 C neither
                // blueschist nor eclogite, whatever the minimisation's sodic
                // amphibole and jadeite say.
                assert!(m.facies == "zeolite" || m.facies == "metabasite", "{} at {:.2} kbar, {:.0} C", m.facies, m.p_kbar, m.t_c);
                assert!(u.name.starts_with(m.facies));
            }
            None => {
                // An unrecrystallised unit is under the threshold of its class.
                if u.h2o_wt >= set.meta_wet_h2o_wt {
                    assert!(t < set.meta_min_t_c && p < set.meta_min_p_kbar, "{d:.0} m {p:.3} kbar {t:.1} C: {}", u.name);
                } else {
                    assert!(t < set.meta_dry_min_t_c, "{d:.0} m {t:.1} C: {}", u.name);
                }
            }
        }
    }
    assert!(!cooked.is_empty());
    // The shallow half of the pile is not touched.
    assert!(col.iter().filter(|u| u.burial.unwrap().0 < 2000.0).all(|u| u.metamorphic.is_none()));
    // The case that was wrong: a dry crystalline lava flow and a regolith with no
    // water, buried past 1 kbar at 77 C, are not recrystallised (dry basalt does
    // not, below 100 C, in 100 kyr), and keep the norm minerals they were laid
    // with, albite and no jadeite.
    let dry_deep: Vec<&&UnitReport> = col.iter().filter(|u| (u.kind == "land flow" || u.kind == "regolith") && u.burial.unwrap().1 >= 1.0).collect();
    assert!(dry_deep.len() >= 2, "a flow and its regolith lie under 1 kbar");
    for u in dry_deep {
        assert!(u.metamorphic.is_none() && u.origin != "metamorphosed" && u.h2o_wt < set.meta_wet_h2o_wt, "{}", u.name);
        assert!(u.minerals.contains(&"albite") && !u.minerals.contains(&"jadeite") && !u.minerals.contains(&"wollastonite"), "{:?}", u.minerals);
    }
    // The wet ones hold the water the sources say they do (palagonite hydrates
    // the glass 10-40 wt%; here 4-9 wt% of H as H2O).
    assert!(cooked.iter().all(|u| u.h2o_wt > 0.0));
}

#[test]
fn the_recrystallised_rock_gives_its_fluid_to_the_sea_and_the_book_stays_exact() {
    // Stepped by hand to reach the units: what each unit gave up over its runs
    // is what the rows say the sea and the air took, and the book (every
    // element, i128) is the start's.
    let dts = vec![DT; 20];
    let mut isl = Island::new_scheduled(22, &dts, &Settings::default()).unwrap();
    let mut rows = Vec::new();
    for dt in dts {
        rows.push(isl.step(dt).unwrap());
    }
    assert!(rows.iter().all(|r| r.book_ok && r.th_book_ok));
    let h2o: i128 = rows.iter().map(|r| r.burial.h2o_to_sea_mol).sum();
    let co2: i128 = rows.iter().map(|r| r.burial.co2_released_mol).sum();
    let runs: usize = rows.iter().map(|r| r.burial.runs).sum();
    let (mut u_h2o, mut u_co2, mut u_runs) = (0i128, 0i128, 0usize);
    for u in isl.units.iter().filter_map(|u| u.meta.as_ref()) {
        u_h2o += u.h2o_released_mol as i128;
        u_co2 += u.co2_released_mol as i128;
        u_runs += u.runs as usize;
    }
    println!("{runs} recrystallisations gave {h2o:.3e} mol of H2O and {co2} mol of CO2 to the sea");
    assert_eq!((u_h2o, u_co2, u_runs), (h2o, co2, runs), "units and rows agree");
    // 11-25: with the leached solutes now precipitated in the pores, the
    // zeolite-facies assemblage (stilbite, about 15 wt% water) can hold all
    // the palagonite's water, so the release may be nil at these grades. The
    // old `h2o > 0` pinned the leached-pile physics. The water is accounted
    // for either way: units and rows agree (above) and the book is exact
    // (below).
    println!("water to the sea from recrystallisation: {h2o} mol");
    assert!(h2o >= 0);
    // The cooked layers hold no free fluid: it all went.
    assert!(isl.units.iter().filter(|u| u.meta.is_some()).all(|u| u.layer.pore_water == 0));
    assert!(isl.book().unwrap().same(&isl.book0).is_ok());
    // The cache: asked again at the same time, the units are at their buckets
    // and nothing is run.
    let t_end = isl.t_years;
    let before: Vec<u32> = isl.units.iter().map(|u| u.meta.as_ref().map_or(0, |m| m.runs)).collect();
    let mut row = Row::default();
    isl.metamorphose_buried(t_end, &mut row).unwrap();
    assert_eq!(row.burial.runs, 0, "nothing has moved up a bucket");
    assert!(row.burial.hot_layers > 0 && row.burial.metamorphosed > 0);
    let after: Vec<u32> = isl.units.iter().map(|u| u.meta.as_ref().map_or(0, |m| m.runs)).collect();
    assert_eq!(before, after);
    // And over the run the LP ran fewer times than layers were hot (a layer
    // is run again only when it goes up a 0.25 kbar or 25 K bucket).
    let layer_steps: usize = rows.iter().map(|r| r.burial.hot_layers).sum();
    println!("{layer_steps} hot layer-steps, {runs} runs");
    assert!(runs < layer_steps && runs > 0);
}

#[test]
fn with_everything_hot_the_books_stay_exact_and_prograde_layers_run_again() {
    // 30 C or 0.2 kbar for the wet glass and 30 C for the dry flows: most of
    // the pile is hot. The wet units (pillows, hyaloclastite) are cooked and
    // cooked again as they sink; the dry flows and the regolith are cooked too,
    // to what a nepheline-normative basalt is below 100 C in ds62's end-members:
    // nepheline + albite + diopside + fayalite (ds62's nepheline, line 584, is a
    // candidate; before it a silica-poor dry flow had no assemblage at all
    // once the wollastonite and jadeite that stood in for it were held out).
    // Every step's book is the start's.
    let mut set = Settings::default();
    set.meta_min_t_c = 30.0;
    set.meta_min_p_kbar = 0.2;
    set.meta_dry_min_t_c = 30.0;
    let l = run(22, 120_000.0, DT, &set);
    assert_eq!(l.error, None);
    assert!(l.rows.iter().all(|r| r.book_ok && r.th_book_ok), "the book moved");
    let start: i128 = l.book0.iter().sum();
    assert!(l.rows.iter().all(|r| r.book_total_mol == start && r.reservoirs.iter().sum::<i128>() == start));
    assert!(Book { el: l.book1 }.same(&Book { el: l.book0 }).is_ok());
    let last = l.rows.last().unwrap();
    println!("everything hot: {} hot, {} cooked, {} runs in the last step", last.burial.hot_layers, last.burial.metamorphosed, last.burial.runs);
    assert!(last.burial.hot_layers > 20 && last.burial.metamorphosed == last.burial.hot_layers);
    // Every hot dry flow has an assemblage now.
    assert_eq!(l.rows.iter().map(|r| r.burial.no_assemblage).sum::<usize>(), 0);
    let dry: Vec<&UnitReport> = l.units.iter().filter(|u| u.kind == "land flow" || u.kind == "regolith").filter(|u| u.metamorphic.is_some()).collect();
    assert!(dry.len() > 5 && dry.iter().all(|u| !u.metamorphic.as_ref().unwrap().wet));
    for u in &dry {
        assert!(u.minerals.contains(&"nepheline") && u.minerals.contains(&"diopside") && !u.minerals.contains(&"jadeite") && !u.minerals.contains(&"wollastonite"), "{}: {:?}", u.name, u.minerals);
    }
    // Some wet unit was cooked again as it sank.
    let wet: Vec<&UnitReport> = l.units.iter().filter(|u| u.metamorphic.as_ref().is_some_and(|m| m.wet)).collect();
    assert!(wet.iter().all(|u| u.kind == "submarine"));
    let runs: u32 = wet.iter().map(|u| u.metamorphic.as_ref().unwrap().runs).sum();
    assert!(runs as usize > wet.len(), "some unit was cooked again as it sank");
    // With only the wet threshold low (dry at 250 C) the dry flows are left.
    let mut wet_only = set.clone();
    wet_only.meta_dry_min_t_c = 250.0;
    let l2 = run(22, 120_000.0, DT, &wet_only);
    assert_eq!(l2.error, None);
    assert!(l2.rows.iter().all(|r| r.book_ok && r.th_book_ok && r.burial.no_assemblage == 0));
    assert!(l2.units.iter().filter(|u| u.kind == "land flow" || u.kind == "regolith").all(|u| u.metamorphic.is_none()));
}

#[test]
fn a_bulk_the_dataset_cannot_make_is_left_alone_and_counted() {
    // Two moles of lime and nothing else (a dry layer): no assemblage of ds62's
    // candidates makes CaO (no portlandite, no silica to make wollastonite from).
    // The unit is left as it was, counted once, and not asked again at the same
    // bucket.
    let dts = vec![DT; 4];
    let mut isl = Island::new_scheduled(22, &dts, &Settings::default()).unwrap();
    for dt in dts {
        isl.step(dt).unwrap();
    }
    isl.set.meta_dry_min_t_c = 0.0;
    let idx = isl.units.iter().position(|u| u.kind == Kind::Land || u.kind == Kind::Submarine).unwrap();
    let mut lime = Layer::new(Origin::Erupted, 0);
    let mut g = Glass::default();
    g.el[El::Ca as usize] = 2_000;
    g.el[El::O as usize] = 2_000;
    lime.add_glass(&g).unwrap();
    isl.units[idx].layer = lime.clone();
    isl.units[idx].kind = Kind::Land;
    let t_end = isl.t_years;
    let mut row = Row::default();
    isl.metamorphose_buried(t_end, &mut row).unwrap();
    assert!(row.burial.no_assemblage >= 1, "{:?}", row.burial);
    assert!(isl.units[idx].meta.is_none() && isl.units[idx].layer.glass == lime.glass && isl.units[idx].no_assemblage.is_some());
    let mut again = Row::default();
    isl.metamorphose_buried(t_end, &mut again).unwrap();
    assert_eq!(again.burial.no_assemblage, 0, "not asked again at the same bucket");
}

#[test]
fn no_jadeite_and_no_wollastonite_anywhere_below_300_c_and_5_kbar() {
    // Wollastonite is a high-T phase (calcite + quartz = wollastonite + CO2 at
    // ~350 C even in a fluid that is nearly all water, 700 C in CO2) and
    // jadeite a high-P one (jadeite + quartz is diagnostic of pressures
    // above ~10 kbar): the minimisation put them in a silica-poor bulk at
    // 1 kbar and 80 C because ds62 has no low-T Ca-Si hydrate or smectite for
    // the Ca and Na. They are held out below 350 C and 10 kbar, and the
    // strata are checked for them below 300 C and 5 kbar: the two runs, and a
    // run in which every wet unit is cooked.
    let mut hot = Settings::default();
    hot.meta_min_t_c = 30.0;
    hot.meta_min_p_kbar = 0.2;
    let stress = run(22, 200_000.0, DT, &hot);
    // The check has teeth: with nothing held out the same run still puts
    // wollastonite and jadeite in the cooled glass, nepheline and leucite
    // (ds62's silica-poor Na and K homes, lines 584 and 604) notwithstanding. The
    // hold-out stays: it is the physics of a Ca-rich, Si-poor palagonitised glass
    // (CaO 13.5, SiO2 42.5, Al2O3 6.6 wt% in the hyaloclastite, 5.8 wt% water) for
    // which ds62 has no tobermorite, xonotlite or smectite, not a filter on a
    // phase the dataset could replace.
    let mut free = hot.clone();
    free.meta_wo_min_t_c = 0.0;
    free.meta_jd_min_p_kbar = 0.0;
    let loose = run(22, 200_000.0, DT, &free);
    assert_eq!(loose.error, None);
    let has = |l: &Ledger, m: &str| l.units.iter().any(|u| u.metamorphic.is_some() && u.minerals.contains(&m));
    // 11-25: since the pile keeps its leached Si, Ca and Na in pore minerals
    // (quench pore equilibrium), the wet units no longer choose wollastonite
    // or jadeite even with nothing held out, which is the physics the hold-out
    // stood in for. The jadeite teeth are kept by the dry-flow run below.
    assert!(!has(&loose, "wollastonite"), "wollastonite came back in the wet units without the hold-out");
    let (mut wo, mut jd) = (Vec::new(), Vec::new());
    for u in loose.units.iter().filter(|u| u.metamorphic.is_some()) {
        let (d, p, t) = u.burial.unwrap();
        if u.minerals.contains(&"wollastonite") {
            wo.push((d, p, t, u.name.clone()));
        }
        if u.minerals.contains(&"jadeite") {
            jd.push((d, p, t, u.name.clone()));
        }
    }
    println!("without the hold-out: wollastonite in {} units ({:.0}-{:.0} m, {:.2}-{:.2} kbar, {:.0}-{:.0} C), jadeite in {}", wo.len(),
        wo.iter().map(|x| x.0).fold(f64::MAX, f64::min), wo.iter().map(|x| x.0).fold(0.0, f64::max), wo.iter().map(|x| x.1).fold(f64::MAX, f64::min), wo.iter().map(|x| x.1).fold(0.0, f64::max),
        wo.iter().map(|x| x.2).fold(f64::MAX, f64::min), wo.iter().map(|x| x.2).fold(0.0, f64::max), jd.len());
    for x in jd.iter().chain(wo.iter().take(1)) {
        println!("   {:.0} m, {:.3} kbar, {:.1} C: {}", x.0, x.1, x.2, x.3);
    }
    // Wollastonite is only in the glassy wet units (the dry flows are nepheline +
    // albite + diopside + fayalite either way); jadeite is in the dry flows too.
    assert!(loose.units.iter().filter(|u| u.metamorphic.is_some() && u.minerals.contains(&"wollastonite")).all(|u| u.kind == "submarine"));
    let mut dry_free = free.clone();
    dry_free.meta_dry_min_t_c = 30.0;
    let dry_loose = run(22, 120_000.0, DT, &dry_free);
    assert_eq!(dry_loose.error, None);
    let flows: Vec<&UnitReport> = dry_loose.units.iter().filter(|u| (u.kind == "land flow" || u.kind == "regolith") && u.metamorphic.is_some()).collect();
    assert!(flows.len() > 5);
    assert!(flows.iter().all(|u| !u.minerals.contains(&"wollastonite") && u.minerals.contains(&"nepheline")));
    let jd_dry: Vec<(f64, f64)> = flows.iter().filter(|u| u.minerals.contains(&"jadeite")).map(|u| (u.burial.unwrap().1, u.burial.unwrap().2)).collect();
    println!("without the hold-out the dry flows hold no wollastonite, and jadeite in {} of {} ({:.2}-{:.2} kbar, {:.0}-{:.0} C)", jd_dry.len(), flows.len(),
        jd_dry.iter().map(|x| x.0).fold(f64::MAX, f64::min), jd_dry.iter().map(|x| x.0).fold(0.0, f64::max), jd_dry.iter().map(|x| x.1).fold(f64::MAX, f64::min), jd_dry.iter().map(|x| x.1).fold(0.0, f64::max));
    // (ds62's albite and nepheline extrapolated to 30-90 C go to jadeite at a
    // fraction of a kbar: equilibrium thermodynamics with no kinetic barrier and
    // no albite order-disorder term, which no source supports below ~10 kbar.)
    assert!(!jd_dry.is_empty(), "the jadeite hold-out is still what keeps jadeite out of the dry flows");
    assert!(dry_loose.rows.iter().all(|r| r.burial.no_assemblage == 0 && r.book_ok));
    for (name, l) in [("short run", shared()), ("long run", long()), ("every wet unit cooked", &stress)] {
        let mut checked = 0;
        for u in &l.units {
            // Units of the lagoon and the shelf lie within a km or two of the
            // surface: the sea's 280-290 K and under 0.5 kbar.
            let (p, t) = u.burial.map_or((0.0, 20.0), |b| (b.1, b.2));
            if t < 300.0 && p < 5.0 {
                checked += 1;
                assert!(!u.minerals.contains(&"jadeite"), "{name}: {} holds jadeite at {p:.2} kbar, {t:.0} C", u.name);
                assert!(!u.minerals.contains(&"wollastonite"), "{name}: {} holds wollastonite at {p:.2} kbar, {t:.0} C", u.name);
            }
        }
        println!("{name}: {checked} strata under 300 C and 5 kbar, none with jadeite or wollastonite; {} cooked", l.units.iter().filter(|u| u.metamorphic.is_some()).count());
        assert_eq!(checked, l.units.len(), "{name}: nothing in the island is as hot as 300 C or as deep as 5 kbar");
    }
    // What the Ca and Na of the wet glass go to instead: zeolites and the
    // chlorite, pyroxene and titanite that ds62 has.
    let deep = column(&stress).pop().unwrap();
    println!("deepest cooked glass of the stress run: {} | {:?}", deep.name, deep.phases);
    // 11-25: a zeolite with the silica kept in the pile (stilbite), not the
    // leached pile's analcite (see the_deepest_buried_layers...).
    assert!(deep.minerals.contains(&"stilbite") || deep.minerals.contains(&"analcite"), "{:?}", deep.minerals);
}

#[test]
fn the_long_runs_pile_stays_on_the_cold_passive_geotherm() {
    // A pile of ~2 km on a 90 Ma plate: 24 C/km from a 50 mW/m2 flow through
    // 2 W/m/K rock. It never reaches 100 C or 1 kbar, so nothing is cooked:
    // the zeolite-to-greenschist piles of Iceland and Hawaii are heated by
    // magma (not modelled), not by the plate. The rule is held both ways: a
    // row has a hot layer if and only if its deepest layer passes the threshold.
    for l in [shared(), long()] {
        let set = &l.settings;
        for r in &l.rows {
            let b = &r.burial;
            let hot = b.max_t_c >= set.meta_min_t_c || b.max_p_kbar >= set.meta_min_p_kbar;
            assert_eq!(hot, b.hot_layers > 0, "step {}: {} C {} kbar, {} hot layers", r.step, b.max_t_c, b.max_p_kbar, b.hot_layers);
            assert!(b.runs <= b.hot_layers && b.metamorphosed >= b.runs);
        }
    }
    let l = long();
    let hottest = l.rows.iter().map(|r| r.burial.max_t_c).fold(f64::NEG_INFINITY, f64::max);
    let deepest = l.rows.iter().map(|r| r.burial.max_p_kbar).fold(f64::NEG_INFINITY, f64::max);
    println!("long run: hottest {hottest:.1} C, most loaded {deepest:.3} kbar; cooked units: {}", l.units.iter().filter(|u| u.metamorphic.is_some()).count());
    assert!(hottest < 100.0 && deepest < 1.0);
    assert!(l.units.iter().all(|u| u.metamorphic.is_none()));
    assert!(l.rows.iter().all(|r| r.burial.runs == 0 && r.burial.h2o_to_sea_mol == 0));
}

#[test]
fn the_deepest_buried_layers_are_printed_against_the_facies_ranges() {
    for (name, l) in [("short run (200 kyr, 150 km2)", shared()), ("long run (3 Myr)", long())] {
        println!("deepest island layers at the end of the {name}:");
        println!("  depth m    P kbar    T C   by its minerals          by the published range   assemblage");
        let col = column(l);
        for u in col.iter().rev().take(8) {
            let (d, p, t) = u.burial.unwrap();
            let by_minerals = u.metamorphic.as_ref().map_or("not recrystallised", |m| m.facies);
            let hint = if u.metamorphic.is_none() { format!("{}", u.name) } else { u.name.clone() };
            println!(
                "  {d:>7.0}  {p:>7.3}  {t:>6.1}   {by_minerals:<24} {:<24} {hint}",
                facies_by_range(p, t)
            );
            println!("            phases: {}", u.phases.iter().take(6).map(|x| format!("{} {:.0}%", x.0, x.1)).collect::<Vec<_>>().join(", "));
        }
        // The sequence with depth, every unit: the facies by minerals, cooked
        // or not (printed; no read source gives an ocean-island pile's).
        let mut seq: Vec<(f64, &str)> = Vec::new();
        for u in col.iter() {
            let f = u.metamorphic.as_ref().map_or("not recrystallised", |m| m.facies);
            if seq.last().map_or(true, |&(_, p)| p != f) {
                seq.push((u.burial.unwrap().0, f));
            }
        }
        println!("  sequence with depth: {}", seq.iter().map(|(d, f)| format!("{f} from {d:.0} m")).collect::<Vec<_>>().join(" -> "));
        if let Some(b) = l.bench.iter().find(|b| b.label.starts_with("burial T")) {
            println!("  bench: {} model {:.1} {} source [{}, {}] {} ({})", b.label, b.model, b.unit, b.low, b.high, if b.inside { "inside" } else { "OUTSIDE" }, b.source);
        } else {
            println!("  bench: the deepest layer is not 1-5 km down: none");
        }
    }
    // The short run: the deepest pillow lavas hold a zeolite at about 100 C
    // and 1.3 kbar, which is the zeolite facies by the published range
    // (50-250 C) too, and the zeolite facies' onset temperature is the
    // benchmark that holds. 11-25: the zeolite is stilbite with chlorite
    // (daphnite) and albite. The old analcite + nepheline came from a pile
    // leached of its silica (nepheline, an igneous silica-poor phase, at
    // 80 C was that artefact); the pore equilibrium keeps the silica.
    let l = shared();
    let deep = column(l).pop().unwrap();
    let (d, p, t) = deep.burial.unwrap();
    assert!(d > 3000.0);
    assert_eq!(deep.metamorphic.as_ref().unwrap().facies, "zeolite");
    assert_eq!(facies_by_range(p, t), "zeolite");
    assert!(deep.minerals.contains(&"stilbite") && deep.minerals.contains(&"albite") && !deep.minerals.contains(&"nepheline"), "{:?}", deep.minerals);
    assert!(deep.name.starts_with("zeolite (stilbite"), "{}", deep.name);
    assert!(bench(l, "burial T").inside, "{:?}", bench(l, "burial T"));
}

// ---------------------------------------------------------------------------
// The pore precipitation and the cave row
// ---------------------------------------------------------------------------

/// The 200 kyr run stepped by hand, so the units are in reach.
fn stepped(set: &Settings) -> (Island, Vec<Row>) {
    let dts = vec![DT; 20];
    let mut isl = Island::new_scheduled(22, &dts, set).unwrap();
    let mut rows = Vec::new();
    for dt in dts {
        rows.push(isl.step(dt).unwrap());
    }
    (isl, rows)
}

/// The glass-and-pore-phase elements of the submarine units, mol: (Si, Al, Na,
/// Ca, Mg) summed over every submarine unit, and their mass in tonnes.
fn submarine_inventory(isl: &Island) -> ([i128; 5], f64) {
    let mut e = [0i128; 5];
    let mut t = 0.0;
    for u in isl.units.iter().filter(|u| u.kind == Kind::Submarine) {
        let w = u.layer.elements_wide().unwrap();
        for (k, x) in [El::Si, El::Al, El::Na, El::Ca, El::Mg].iter().enumerate() {
            e[k] += w[*x as usize];
        }
        t += u.layer.mass_g() / 1.0e6;
    }
    (e, t)
}

#[test]
fn the_pores_keep_part_of_what_the_glass_loses_in_the_unit_and_the_book_stays_exact() {
    let (isl, rows) = stepped(&Settings::default());
    assert!(rows.iter().all(|r| r.book_ok && r.th_book_ok), "the element book moved");
    assert!(isl.book().unwrap().same(&isl.book0).is_ok());
    let mut off = Settings::default();
    off.quench_porosity_pm = 0;
    let (isl0, rows0) = stepped(&off);
    assert!(rows0.iter().all(|r| r.book_ok));
    let (with, t_with) = submarine_inventory(&isl);
    let (without, t_without) = submarine_inventory(&isl0);
    println!("submarine units, Si Al Na Ca Mg (mol), mass (t): pores {with:?} {t_with:.3e}; no pores {without:?} {t_without:.3e}");
    // With the pores the units keep more of every element that a clay, the
    // zeolite or the carbonate can hold, and weigh more; Na is not held (no
    // sodium phase is saturated at the sea's pH, see quench.rs).
    assert!(with[0] > without[0] && with[1] > without[1] && with[3] > without[3] && with[4] > without[4]);
    assert!(t_with > t_without);
    // What is laid is in the pore-filling phases, within the pore space.
    let mut laid = [0i64; 5];
    for u in isl.units.iter().filter(|u| u.kind == Kind::Submarine && u.meta.is_none()) {
        for (k, p) in quench::PORE_PHASES.iter().enumerate() {
            laid[k] += u.layer.mol_of(*p);
        }
        let filled = quench::pore_filled_m3(&u.layer);
        assert!(filled <= u.pore_m3 * (1.0 + 1e-9), "{} holds {filled} m3 in a pore space of {}", u.parent, u.pore_m3);
    }
    println!("pore phases laid in the uncooked submarine units (opal, montmor-ca, analcime, calcite, gibbsite), mol: {laid:?}");
    assert!(laid[1] > 0, "the clay is laid");
    // The deep pillows' assemblage, cooked or not.
    for u in isl.units.iter().filter(|u| u.kind == Kind::Submarine).take(6) {
        let n = u.layer.phases.iter().map(|(p, m)| format!("{p:?} {m:.2e}", m = *m as f64)).collect::<Vec<_>>().join(", ");
        println!("  unit of step {}: cooked {}; phases {}", u.step, u.meta.is_some(), n);
    }
}

#[test]
fn the_cave_row_reports_every_state_the_step_held() {
    // The world WITH LIFE (soil CO2 before life was an invented 2.6e-3 atm): the cave row's claims, unchanged, are for the cave of the run that
    // has a flooded phase, which needs the conduit to widen on a water closed to a soil richer in CO2 than the air.
    let l = shared_living();
    let mut seen_flooded = false;
    for r in &l.rows {
        let Some(c) = r.cave else { continue };
        let total: f64 = c.held_years.iter().sum();
        assert!((total - r.dt_years).abs() < 1e-6, "step {}: held {:?} of {} yr", r.step, c.held_years, r.dt_years);
        // `hydro` is the state held longest, and the flag says any flooding.
        let longest = c.held_years.iter().cloned().fold(0.0, f64::max);
        let idx = ["flooded", "water table", "dry"].iter().position(|&h| h == c.hydro).unwrap();
        assert!(c.held_years[idx] == longest, "step {}: {} but {:?}", r.step, c.hydro, c.held_years);
        assert_eq!(c.flooded, c.held_years[0] > 0.0);
        seen_flooded |= c.flooded;
        println!("step {}: {} (flooded {:.0}, water table {:.0}, dry {:.0} yr)", r.step, c.hydro, c.held_years[0], c.held_years[1], c.held_years[2]);
    }
    assert!(seen_flooded);
    // The cave was flooded for most of the step before the last: the row says
    // so (it once reported only the last 100-yr sub-step, "dry").
    let rows: Vec<_> = l.rows.iter().filter_map(|r| r.cave).collect();
    assert!(rows.iter().any(|c| c.hydro == "flooded" && c.held_years[0] > 0.9 * DT));
}

#[test]
fn the_pore_settings_move_what_the_units_keep_and_the_pile_pressure_printed() {
    println!("porosity pm, W/R per kyr | submarine mass t, Si Al Na Ca Mg kept vs pores off (x) | regolith kbar (deepest flow/regolith pair) | cooked units, zeolite-facies units");
    let mut off = Settings::default();
    off.quench_porosity_pm = 0;
    let (isl0, _) = stepped(&off);
    let (base, tb) = submarine_inventory(&isl0);
    let mut masses = Vec::new();
    for (phi, wr) in [(0u16, 0.1), (100, 0.1), (200, 0.01), (200, 0.1), (200, 1.0), (350, 0.1)] {
        let mut set = Settings::default();
        set.quench_porosity_pm = phi;
        set.pore_water_rock_per_kyr = wr;
        let (isl, rows) = stepped(&set);
        assert!(rows.iter().all(|r| r.book_ok), "phi {phi} wr {wr}");
        let (e, t) = submarine_inventory(&isl);
        let b = isl.burial(isl.t_years).unwrap();
        // The deepest land flow's and regolith's pressure.
        let mut kb = Vec::new();
        for l in b.layers.iter().rev() {
            let u = &isl.units[l.unit];
            if u.kind == Kind::Land || u.kind == Kind::Regolith {
                kb.push(l.p_kbar);
                if kb.len() == 2 {
                    break;
                }
            }
        }
        let cooked = isl.units.iter().filter(|u| u.meta.is_some()).count();
        println!(
            "  {phi:>4} {wr:>5} | {:.3e} t ({:.2}x) Si {:.2}x Al {:.2}x Na {:.2}x Ca {:.2}x Mg {:.2}x | deepest land units {:.4?} kbar, deepest layer {:.4} kbar | cooked {cooked}",
            t, t / tb, e[0] as f64 / base[0] as f64, e[1] as f64 / base[1] as f64, e[2] as f64 / base[2] as f64, e[3] as f64 / base[3] as f64, e[4] as f64 / base[4] as f64, kb, b.layers.last().unwrap().p_kbar
        );
        if wr == 0.1 {
            masses.push(t);
        }
    }
    // More pore space keeps more of what the glass loses: the units get heavier
    // with the porosity (the flux, whose range here is a hundredfold, does not
    // matter: the pore space is full either way).
    assert!(masses.windows(2).all(|w| w[1] > w[0]), "{masses:?}");
}

// ---------------------------------------------------------------------------
// The emerged shield: the landform the column's lava over the sea makes (`Shield`, THE TWO FRAMES in the module doc)
// ---------------------------------------------------------------------------
// THE SHAPE LAW used is a sourced INPUT (Settings::shield_*): Mark & Moore 1987 (USGS PP 1350 ch. 3, p. 101-105): the average subaerial
// slope below 2,000 m on Kilauea and Mauna Loa about 4 deg, the steepest average 8 deg at 3,300 m. Slopes computed from it are the law
// itself and are printed as such, never as a benchmark. What is checked against independent measurements is what the law implies for
// VOLUME and AREA: Bargar & Jackson 1974 (J. Res. USGS 2(5):545-550, Table 1, p. 548) subaerial volumes of the Hawaiian shields, USGS
// heights and Mauna Loa's area (source notes: shield-slopes.md sections 4-6). Printed; a miss is not asserted.

/// The area-averaged LOCAL slope of the law's shield whose summit stands `drop` over the sea, degrees (a slope map's mean over the
/// emerged area): the law itself, for reference.
fn area_averaged_slope_deg(set: &Settings, drop: f64) -> f64 {
    let n = 400;
    let (mut a, mut sa) = (0.0f64, 0.0f64);
    for i in 0..n {
        let (z0, z1) = (drop * i as f64 / n as f64, drop * (i + 1) as f64 / n as f64);
        let (r0, r1) = (shield_radius_m(set, z0), shield_radius_m(set, z1));
        if r1 <= r0 {
            continue;
        }
        let da = std::f64::consts::PI * (r1 * r1 - r0 * r0);
        a += da;
        sa += ((z1 - z0) / (r1 - r0)).atan() * da;
    }
    (sa / a).to_degrees()
}

#[test]
fn the_shield_law_is_the_measured_profile_integrated_up_from_the_shore() {
    let set = Settings::default();
    // the law's local slope at a height, degrees: 4 to 2,000 m, straight to 8 at 3,300 m, held (the settings' own numbers)
    let local = |z: f64| -> f64 {
        if z <= set.shield_steep_from_m {
            set.shield_slope_deg
        } else if z >= set.shield_steep_to_m {
            set.shield_steep_deg
        } else {
            set.shield_slope_deg + (set.shield_steep_deg - set.shield_slope_deg) * (z - set.shield_steep_from_m) / (set.shield_steep_to_m - set.shield_steep_from_m)
        }
    };
    assert_eq!(shield_radius_m(&set, 0.0), 0.0);
    assert_eq!(shield_radius_m(&set, -50.0), 0.0, "no land, no shield");
    assert_eq!(shield_volume_m3(&set, 0.0), 0.0);
    // under 2,000 m the flank is the one slope: radius = height / tan(slope), the cone's volume pi r^2 h / 3
    for h in [10.0, 200.0, 1000.0, 2000.0] {
        let r = shield_radius_m(&set, h);
        assert!((r - h / set.shield_slope_deg.to_radians().tan()).abs() < 1.0e-6 * r, "{h} m: {r}");
        let v = shield_volume_m3(&set, h);
        assert!((v - std::f64::consts::PI * r * r * h / 3.0).abs() < 1.0e-9 * v, "{h} m: cone volume {v}");
    }
    // over it the closed forms are the integrals of dz / tan(slope(z)) and pi r(z)^2 dz: midpoint sums at 1 m
    for h in [2500.0, 3300.0, 3400.0, 4169.0, 6000.0] {
        let n = h as usize;
        let dz = h / n as f64;
        let (mut r, mut v) = (0.0f64, 0.0f64);
        for i in 0..n {
            let step = dz / local((i as f64 + 0.5) * dz).to_radians().tan();
            // the radius at the middle of this cell, then at its top
            let r_mid = r + 0.5 * step;
            v += std::f64::consts::PI * r_mid * r_mid * dz;
            r += step;
        }
        let (rc, vc) = (shield_radius_m(&set, h), shield_volume_m3(&set, h));
        assert!((rc - r).abs() < 1.0e-4 * r, "{h} m: radius, closed form {rc} against the sum {r}");
        assert!((vc - v).abs() < 2.0e-3 * v, "{h} m: volume, closed form {vc} against the sum {v}");
    }
    // it widens as it rises, the mean flank slope stays between the law's least and steepest, the volume grows with the height
    let (mut prev_r, mut prev_v) = (0.0, 0.0);
    for h in (100..=6000).step_by(100) {
        let h = h as f64;
        let (r, v) = (shield_radius_m(&set, h), shield_volume_m3(&set, h));
        assert!(r > prev_r && v > prev_v, "{h} m: radius {r} and volume {v} must grow with the height");
        let mean = (h / r).atan().to_degrees();
        assert!(mean >= set.shield_slope_deg - 1.0e-9 && mean <= set.shield_steep_deg + 1.0e-9, "{h} m: mean slope {mean}");
        prev_r = r;
        prev_v = v;
    }
    // the height of a volume is the inverse: the volume of that height is the volume
    for km3 in [1.0, 30.0, 110.0, 528.0, 2000.0, 7500.0, 40_000.0] {
        let sh = shield_of_volume(&set, km3 * 1.0e9);
        assert!((shield_volume_m3(&set, sh.height_m) - km3 * 1.0e9).abs() < 1.0e-9 * km3 * 1.0e9, "{km3} km3: height {}", sh.height_m);
        assert!((sh.radius_m - shield_radius_m(&set, sh.height_m)).abs() < 1.0e-9 * sh.radius_m);
        assert!(sh.slope_deg() >= set.shield_slope_deg - 1.0e-9 && sh.slope_deg() <= set.shield_steep_deg + 1.0e-9);
    }
    assert_eq!(shield_of_volume(&set, 0.0), Shield::default());
    assert_eq!(shield_of_volume(&set, -5.0e9), Shield::default());
}

/// The rows of a run with land: the shield the column's lava over the sea makes, row by row, against the column's top and the old
/// fixed-footprint cone, printed; and what is true of every row (the two frames hold the same lava).
fn print_shield_rows(what: &str, l: &Ledger) {
    let set = Settings::default();
    let r_fixed = (set.island_km2 * 1.0e6 / std::f64::consts::PI).sqrt();
    println!("[shield] {what}: the column's top over the sea, the lava the column holds over it, and the shield that lava makes (shape law used: a sourced input, Mark & Moore 1987); the old geometry was a cone of the fixed {} km2 footprint on the column's top", set.island_km2);
    let (mut tallest, mut steepest_old) = (None::<&Row>, 0.0f64);
    for r in &l.rows {
        let (sh, t) = (r.shield, &r.tube);
        let drop_col = r.top_m - r.sea_level_m;
        if !(sh.height_m > 0.0) {
            // no lava over the sea: no shield, and the column's top is under the sea
            assert!(drop_col <= 1.0e-9, "step {}: the column's top is {drop_col} m over the sea and no shield stands", r.step);
            assert!(!r.emerged && sh.radius_m == 0.0 && sh.volume_m3 == 0.0, "step {}", r.step);
            println!("[shield]   step {:2} t {:7.0} kyr: no land (column top {:.0} m)", r.step, r.t_years / 1000.0, r.top_m);
            continue;
        }
        // the two frames carry the same lava: the shield's volume is the column's over the sea
        let v_col = drop_col * set.island_km2 * 1.0e6;
        assert!(r.emerged && (sh.volume_m3 - v_col).abs() < 1.0e-9 * v_col, "step {}: shield {} m3 against the column's {} m3", r.step, sh.volume_m3, v_col);
        assert!((shield_volume_m3(&set, sh.height_m) - sh.volume_m3).abs() < 1.0e-8 * sh.volume_m3, "step {}", r.step);
        // the tubes read this shield
        assert!(t.drop_m == sh.height_m && t.radius_m == sh.radius_m, "step {}", r.step);
        assert!((t.slope_deg - sh.slope_deg()).abs() < 1.0e-9, "step {}", r.step);
        let old = (drop_col / r_fixed).atan().to_degrees();
        steepest_old = steepest_old.max(old);
        println!(
            "[shield]   step {:2} t {:7.0} kyr: column top {:7.1} m, lava over the sea {:8.1} km3 -> shield {:7.1} m high, radius {:6.2} km, area {:7.1} km2, mean slope {:5.2} deg (the law: area-averaged local {:5.2}) | old fixed-footprint cone {:5.2} deg | {}{}",
            r.step,
            r.t_years / 1000.0,
            drop_col,
            sh.volume_m3 * 1.0e-9,
            sh.height_m,
            sh.radius_m / 1.0e3,
            sh.area_km2(),
            sh.slope_deg(),
            area_averaged_slope_deg(&set, sh.height_m),
            old,
            if t.q_m3_s <= 0.0 {
                "no eruption on land"
            } else if t.pahoehoe {
                "pahoehoe"
            } else {
                "aa"
            },
            t.no_tube.map_or(String::new(), |w| format!(" ({w})"))
        );
        if tallest.map_or(true, |p| sh.height_m > p.shield.height_m) {
            tallest = Some(r);
        }
    }
    if let Some(r) = tallest {
        println!(
            "[shield] {what}: at its tallest the column's top is {:.0} m over the sea (the old cone's slope reached {:.1} deg) and the shield is {:.0} m high, {:.1} km in radius, {:.0} km2, {:.0} km3, its flank {:.2} deg",
            r.top_m - r.sea_level_m,
            steepest_old,
            r.shield.height_m,
            r.shield.radius_m / 1.0e3,
            r.shield.area_km2(),
            r.shield.volume_m3 * 1.0e-9,
            r.shield.slope_deg()
        );
    }
}

#[test]
fn the_column_s_lava_over_the_sea_is_the_shield_the_tubes_stand_on() {
    print_shield_rows("short run (200 kyr, seed 22)", shared());
    print_shield_rows("long run (3 Myr, seed 22)", long());
    // the JSON carries the landform beside the column's top
    let j = to_json(shared());
    assert!(j.contains("\"shield\":{\"volume_km3\":") && j.contains("\"height_m\":") && j.contains("\"radius_m\":"));
    assert!(well_formed(&j));
}

/// The Hawaiian shields the volume of the law is printed against: name, height over the sea (m: USGS Quick Facts; Kohala's from the
/// archived HVO fact sheet), subaerial volume (km3: Bargar & Jackson 1974 Table 1, p. 548), and the emerged area (km2) where it was read.
const HAWAIIAN_SHIELDS: [(&str, f64, f64, f64, &str); 5] = [
    ("Kilauea", 1222.0, 700.0, f64::NAN, "tholeiitic shield stage"),
    ("Mauna Loa", 4169.0, 7500.0, 5100.0, "tholeiitic shield stage"),
    ("Mauna Kea", 4207.0, 3100.0, f64::NAN, "alkalic cap, post-shield"),
    ("Hualalai", 2523.0, 600.0, f64::NAN, "alkalic cap, post-shield"),
    ("Kohala", 1670.0, 400.0, 606.0, "alkalic cap, eroded, partly buried"),
];

#[test]
fn the_shield_laws_volume_and_area_are_printed_against_the_hawaiian_shields() {
    let set = Settings::default();
    println!("[shield] the shape law (a sourced input, Mark & Moore 1987) against the Hawaiian shields' own HEIGHT, SUBAERIAL VOLUME and AREA (Bargar & Jackson 1974 Table 1; USGS):");
    for (name, h, v_km3, area_km2, stage) in HAWAIIAN_SHIELDS {
        let v_model = shield_volume_m3(&set, h) * 1.0e-9;
        let h_model = shield_of_volume(&set, v_km3 * 1.0e9).height_m;
        let area = std::f64::consts::PI * shield_radius_m(&set, h).powi(2) * 1.0e-6;
        let area_note = if area_km2.is_nan() { String::from("area not read") } else { format!("area at that height {area:.0} km2 against {area_km2:.0} ({:.2}x)", area / area_km2) };
        println!(
            "[shield]   {name:<9} {stage:<36} height {h:6.0} m, subaerial volume {v_km3:6.0} km3 | law: volume at that height {v_model:7.0} km3 ({:.2}x), height at that volume {h_model:6.0} m ({:.2}x); {area_note}",
            v_model / v_km3,
            h_model / h
        );
    }
    println!("[shield] the shield-stage tholeiites (Kilauea, Mauna Loa) bracket the law; the alkalic-capped volcanoes stand taller on a smaller volume (steeper caps, subsidence and erosion since: Mark & Moore 1987 p. 102, Moore & Mark 1992)");
    // the model's own runs: the shield the run's lava makes, in the same two numbers
    for (what, l) in [("short run (200 kyr, seed 22)", shared()), ("long run (3 Myr, seed 22)", long())] {
        if let Some(r) = l.rows.iter().max_by(|a, b| a.shield.height_m.partial_cmp(&b.shield.height_m).unwrap_or(std::cmp::Ordering::Equal)) {
            println!(
                "[shield]   {what}: the island's shield at its tallest {:.0} m high, {:.0} km3 over the sea, {:.0} km2 (Mauna Loa: {:.0} m, {:.0} km3, 5,100 km2)",
                r.shield.height_m,
                r.shield.volume_m3 * 1.0e-9,
                r.shield.area_km2(),
                4169.0,
                7500.0
            );
        }
    }
}

#[test]
fn the_shield_s_lens_is_the_table_a_tube_is_read_against_and_it_rises_as_the_lava_ages() {
    // THE GROUND WATER: the table at a tube is the lens of a round island (`ground::lens_head_m` with the disc's factor 2), K that of the lava at its age.
    let s = Settings::default();
    let tube = |born_yr: f64, length_m: f64| tube::Tube {
        born: 0,
        host: (0, 0),
        count: 1.0,
        length_m,
        width_m: 3.0,
        height_m: 5.0,
        slope_deg: 4.0,
        q_m3_s: 5.0,
        cooling_c_km: 0.6,
        downcut_m: 0.0,
        y_floor_m: 10.0,
        z_floor_m: 100.0,
        roof_m: 2.0,
        dry_m: 0.0,
        wt_m: 0.0,
        flooded_m: 0.0,
        state: tube::State::Dry,
        filled: 0.0,
        unroofed: 0.0,
        born_yr,
        dry_years: 0.0,
    };
    // no shield, no lens
    assert_eq!(s.lens_head_at(&tube(0.0, 10_000.0), 0.0, 1.0e4, 100.0, 9.80665), 0.0);
    // the lens of a round island is lower than a strip's of the same radius by sqrt 2, and falls to 0 at the shore
    let r = 20_000.0;
    let young = s.lens_head_at(&tube(0.0, 2.0 * 5_000.0), r, 1.0e4, 50.0, 9.80665);
    let shore = s.lens_head_at(&tube(0.0, 2.0 * r), r, 1.0e4, 50.0, 9.80665);
    assert!(young > 0.0 && young < 30.0, "{young}");
    assert_eq!(shore, 0.0);
    // as the lava ages its permeability falls (young lava 1e-10 m2, old 1e-14.1), so the lens stands higher and drowns the tube
    let old = s.lens_head_at(&tube(0.0, 2.0 * 5_000.0), r, 2.0e7, 50.0, 9.80665);
    println!("[island] the shield's lens at a tube 5 km out: {young:.2} m over the sea on 10 kyr old lava, {old:.1} m on 20 Myr old");
    assert!(old > 2.0 * young && old <= 50.0 + 5.0 + 2.0 + 1.0e-9, "{old} against {young}: over the ground it cannot stand");
    // the gravity the planet has scales K (a heavier world drains faster: a lower lens)
    assert!(s.lens_head_at(&tube(0.0, 2.0 * 5_000.0), r, 1.0e4, 50.0, 2.0 * 9.80665) < young);
}

// ---------------------------------------------------------------------------
// THE SOLVER CONVERGES OR SAYS SO (the island's rain; print only, the asserts are the book's): the steps of the island's rain (`Island::rain`, the
// top 3 m of the land flows in 1 m slices through `weather_column_with(DEEP)`) that ended a loop of the solver at its cap, and how far the river is
// from the converged one.
// ---------------------------------------------------------------------------

mod solver {
    use super::*;
    use crate::world::chem::weather as wx;


    /// The process's CPU seconds so far (user + system, all threads; the test runs alone in its process): the work done, whatever else the machine is doing.
    fn cpu_secs() -> f64 {
        std::fs::read_to_string("/proc/self/stat")
            .ok()
            .and_then(|s| {
                let rest = s.rsplit_once(')')?.1.to_string();
                let f: Vec<&str> = rest.split_whitespace().collect();
                Some((f.get(11)?.parse::<f64>().ok()? + f.get(12)?.parse::<f64>().ok()?) / 100.0)
            })
            .unwrap_or(f64::NAN)
    }

    struct Out {
        l: Ledger,
        t: wx::TestTally,
        secs: f64,
    }

    /// Seed 22's 200 kyr in 20 steps (the shared run's recipe), with `set`, the sweep caps given, and the switch forced as asked.
    fn go(set: &Settings, caps: Option<usize>, converge: bool) -> Out {
        wx::test_set_caps(caps.map(|c| (c, c)));
        wx::test_force_converge(Some(converge));
        let _ = wx::test_take_tally();
        let t0 = cpu_secs();
        let l = run(22, YEARS, DT, set);
        let secs = cpu_secs() - t0;
        let t = wx::test_take_tally();
        wx::test_set_caps(None);
        wx::test_force_converge(None);
        assert!(l.error.is_none() && l.rows.iter().all(|r| r.book_ok), "the book or the run failed");
        Out { l, t, secs }
    }

    fn head() {
        println!(
            "{:<34} {:>5} {:>6} | {:>6} {:>5} {:>5} {:>5} {:>5} {:>5} | {:>13} {:>7} {:>8} | {:>9} {:>9} {:>9} | {:>6}",
            "case", "rains", "steps", "UNCONV", "sweep", "glass", "carb", "pHsol", "bound", "trials unconv", "rescued", "extra", "w sweep", "w carb", "w bound", "secs"
        );
    }

    fn row(label: &str, o: &Out) {
        let c = &o.t.conv;
        println!(
            "{:<34} {:>5} {:>6} | {:>6} {:>5} {:>5} {:>5} {:>5} {:>5} | {:>6}/{:<6} {:>7} {:>8} | {:>9.2e} {:>9.2e} {:>9.2e} | {:>6.2}",
            label,
            o.l.rows.iter().filter(|r| r.river.is_some()).count(),
            c.steps,
            c.unconverged_steps,
            c.steps_by_loop[0],
            c.steps_by_loop[1],
            c.steps_by_loop[2],
            c.steps_by_loop[3],
            c.steps_by_loop[4],
            c.trial_unconverged,
            c.trial_evals,
            c.trial_rescued,
            c.extra_sweeps,
            c.worst_by_loop[0],
            c.worst_by_loop[2],
            c.worst_by_loop[4],
            o.secs
        );
    }

    fn river_head() {
        println!("{:<34} | {:>8} {:>8} {:>8} {:>8} {:>8} {:>10} {:>8} | {:>8}", "case (mean of the river rows)", "Ca mg/L", "Mg mg/L", "Na mg/L", "K mg/L", "SiO2 mg/L", "HCO3 umol/L", "pH", "CO2 mol");
    }

    fn river_row(label: &str, o: &Out) {
        let rv: Vec<_> = o.l.rows.iter().filter_map(|r| r.river).collect();
        let n = rv.len().max(1) as f64;
        let m = |f: &dyn Fn(&River) -> f64| rv.iter().map(f).sum::<f64>() / n;
        println!(
            "{:<34} | {:>8.4} {:>8.4} {:>8.4} {:>8.4} {:>8.4} {:>10.3} {:>8.3} | {:>8.3e}",
            label,
            m(&|r| r.ca_mg_l),
            m(&|r| r.mg_mg_l),
            m(&|r| r.na_mg_l),
            m(&|r| r.k_mg_l),
            m(&|r| r.sio2_mg_l),
            m(&|r| r.hco3_umol_l),
            m(&|r| r.ph_mean),
            rv.iter().map(|r| r.co2_used_mol).sum::<f64>()
        );
    }

    fn worlds() -> Vec<(&'static str, Settings)> {
        vec![("lifeless", Settings::default()), ("living", Settings { life: true, ..Settings::default() })]
    }

    /// Table 1c and 1d: the island's rain with the loops as they are and with the converging solver; against the sweep cap; against the weathering step.
    #[test]
    fn solver_the_islands_rain() {
        println!("=== the island's rain, seed 22, 200 kyr in 20 steps; every call of the column (steps) and the loops that ended unmet ===");
        for (wn, set) in worlds() {
            head();
            for (mode, caps, converge) in [("today", None, false), ("cap 60", Some(60usize), false), ("cap 200", Some(200), false), ("cap 2000", Some(2000), false), ("converge", None, true)] {
                let o = go(&set, caps, converge);
                row(&format!("{wn}, {mode}"), &o);
            }
            river_head();
            for (mode, caps, converge) in [("today", None, false), ("cap 60", Some(60usize), false), ("cap 200", Some(200), false), ("cap 2000", Some(2000), false), ("converge", None, true)] {
                let o = go(&set, caps, converge);
                river_row(&format!("{wn}, {mode}"), &o);
            }
            println!("--- against the weathering step (`weather_dt_years` 2500 yr: x0.25, x1, x4) ---");
            river_head();
            for (mode, caps, converge) in [("today", None, false), ("cap 2000", Some(2000usize), false), ("converge", None, true)] {
                for f in [0.25, 1.0, 4.0] {
                    let s2 = Settings { weather_dt_years: set.weather_dt_years * f, ..set.clone() };
                    let o = go(&s2, caps, converge);
                    river_row(&format!("{wn}, {mode} dt x{f}"), &o);
                    println!("      unmet {} of {} column steps (sweeps {}, carb {}, bound {})", o.t.conv.unconverged_steps, o.t.conv.steps, o.t.conv.steps_by_loop[0], o.t.conv.steps_by_loop[2], o.t.conv.steps_by_loop[4]);
                }
            }
        }
    }
}

/// THE AIR WITHOUT OXYGEN (ANOXIC v2, `Settings::anoxic`): the island's rivers weather the realm's anoxic air, the rain holding no O2. Both books exact at
/// every step, and the iron the rivers carry reaches the island's sea as Fe++ (the oxic run's goes to goethite): the sea holds more Fe.
#[test]
fn the_islands_rivers_weather_an_air_without_oxygen_and_the_book_stays_exact() {
    let (years, dt) = (50_000.0, 10_000.0);
    let ox = run(22, years, dt, &Settings::default());
    let an = run(22, years, dt, &Settings { anoxic: true, ..Settings::default() });
    for (lab, l) in [("oxic", &ox), ("anoxic", &an)] {
        assert_eq!(l.error, None, "{lab}");
        assert!(l.rows.iter().all(|r| r.book_ok), "{lab}: the book moved");
        assert!(Book { el: l.book1 }.same(&Book { el: l.book0 }).is_ok(), "{lab}");
    }
    // (the units' reports keep only their six largest phases, in mol %: the island's thin weathered skin's goethite is not among them)
    for (lab, l) in [("oxic", &ox), ("anoxic", &an)] {
        println!("{lab}: sea Fe {:.4} umol/kg", l.sea1.fe_umol);
    }
    assert!(an.sea1.fe_umol > ox.sea1.fe_umol, "the anoxic rivers carry Fe++ to the sea: {} vs {}", an.sea1.fe_umol, ox.sea1.fe_umol);
}

/// DIAGNOSTIC (12-06, asserts nothing): the island's sea per step, its water (kg) against the carbon it holds. The realm's `mix_sea`
/// mixed away the O that came with the rivers' bicarbonate and `relax_sea` paid the CO2's O from the sea's water (2 per C degassed), so
/// the sea's kg wandered down. The island has the same two paths; this prints whether its sea keeps its water.
/// Run: <bin> --exact --nocapture --ignored sea_keeps_its_water_trace
#[test]
#[ignore]
fn sea_keeps_its_water_trace() {
    let l = shared();
    let kg0 = l.rows[0].sea.kg;
    println!("[island sea] first row (step {}): kg {:.4e}", l.rows[0].step, kg0);
    for r in l.rows.iter() {
        println!("[island sea] step {:>2}: kg {:.4e} ({:+.3} %)  dic {:.4} mmol/kg  pH {:.3}", r.step, r.sea.kg, 100.0 * (r.sea.kg / kg0 - 1.0), r.sea.dic_mmol, r.sea.ph);
    }
}
