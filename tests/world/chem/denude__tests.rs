use super::*;
use crate::world::chem::layer::Glass;
use crate::world::chem::phase::molar_mass;
use crate::world::chem::weather::{feed, Setting};
use libm::{log, pow};
use std::time::Instant;

// Where the numbers come from, per test: the values the sources print
// (source notes: denudation.md, basalt-weathering.md, maher.md,
// hawaii-tholeiite.md), or arithmetic from those that a test writes out.
// Benchmark tests print the comparison, and assert only what the sources'
// own scatter supports, and say so beside each bound; where the model does
// not reproduce a source the test prints "NOT REPRODUCED" and the numbers,
// and asserts only the bound that holds.
//
// Run: cd target/planet-cache/geolab && CARGO_TARGET_DIR=target/planet-cache/geolab-target cargo
//      test --offline --release --lib chem::denude -- --nocapture

const AREA: f64 = 1e6;
const KM2: f64 = AREA / 1e6;
/// The soil air's CO2, atm: Maher 2010's own soil value, 10^-2 atm (maher.md;
/// weather.rs `LOG_P_SOIL_1PCT`).
const SOIL_AIR: f64 = 1e-2;
const EPOCH_YEARS: f64 = 2.0e6;

// ---------------------------------------------------------------------------
// The rocks
// ---------------------------------------------------------------------------

/// A layer of `unit(1e6)`'s composition scaled to `thick_m` of bulk over `area`.
fn scaled(unit: &dyn Fn(f64) -> Layer, thick_m: f64, area: f64) -> Layer {
    let k = 1e6 * thick_m * area / bulk_volume_m3(&unit(1e6));
    unit(k)
}

/// The Kilauea norm, as weather__tests.rs `norm_phases` (Murata & Richter 1966
/// Table 3 column 7, hawaii-tholeiite.md A2): wt% of quartz, K-feldspar,
/// albite, anorthite, diopside, hedenbergite, enstatite, ferrosilite,
/// magnetite, ilmenite and apatite. 1 mm grains, 10 % porosity (the realm's
/// lava, `realm::Settings`).
fn basalt(thick_m: f64, area: f64) -> Layer {
    glassy_basalt(0.0, thick_m, area)
}

/// The Kilauea norm's mole counts per 100 g (`basalt`'s assemblage).
fn norm_w() -> Vec<(Phase, f64)> {
    let mgsio3 = 24.305 + 28.085 + 3.0 * 15.999;
    let fesio3 = 55.845 + 28.085 + 3.0 * 15.999;
    vec![
        (Phase::Quartz, 1.20 / molar_mass(Phase::Quartz)),
        (Phase::KFeldspar, 3.34 / molar_mass(Phase::KFeldspar)),
        (Phase::Albite, 18.86 / molar_mass(Phase::Albite)),
        (Phase::Anorthite, 25.85 / molar_mass(Phase::Anorthite)),
        (Phase::Diopside, 7.10 / mgsio3),
        (Phase::Hedenbergite, 4.49 / fesio3),
        (Phase::Enstatite, 11.20 / mgsio3 / 2.0),
        (Phase::Ferrosilite, 7.26 / fesio3 / 2.0),
        (Phase::Magnetite, 2.78 / molar_mass(Phase::Magnetite)),
        (Phase::Ilmenite, 5.17 / molar_mass(Phase::Ilmenite)),
        (Phase::Apatite, 0.67 / molar_mass(Phase::Apatite)),
    ]
}

/// The Kilauea bulk with a mass fraction `f` of it as basaltic glass (the
/// norm's own elements melted whole, `Glass::of_phase` of each norm phase
/// summed, ferric iron from the magnetite) and the rest the crystalline norm
/// assemblage: `basalt` at `f` = 0. The glass is a judgment of the benchmark,
/// not a sourced fraction: Gislason et al. 1996 give the age of each Iceland
/// catchment's rock and say glassy basalt dissolves about ten times faster
/// than crystalline, and no source gives how much of a flow is glass.
fn glassy_basalt(f: f64, thick_m: f64, area: f64) -> Layer {
    glassy_basalt_grain(f, 10, thick_m, area)
}

/// `glassy_basalt` with grains of `2^log2_um` micrometres (10 is `basalt`'s
/// 1.024 mm).
fn glassy_basalt_grain(f: f64, log2_um: i8, thick_m: f64, area: f64) -> Layer {
    let w = norm_w();
    scaled(
        &|k| {
            let mut l = Layer::new(Origin::Intruded, 0).with_texture(100, log2_um);
            for &(p, n) in &w {
                l.add(p, (n * k * (1.0 - f)).round() as i64).unwrap();
                if f > 0.0 {
                    l.add_glass(&Glass::of_phase(p, (n * k * f).round() as i64).unwrap()).unwrap();
                }
            }
            l
        },
        thick_m,
        area,
    )
}

/// Maher 2010 Section 2.2's granodiorite (maher.md): 64 % plagioclase, 23 %
/// K-feldspar, 13 % quartz (wt%), the plagioclase An20 (Maher & Chamberlain
/// 2014 SI, maher.md); 1 mm grains, 10 % porosity (judgments, as the basalt).
fn granodiorite(thick_m: f64, area: f64) -> Layer {
    let m_pl = 0.8 * molar_mass(Phase::Albite) + 0.2 * molar_mass(Phase::Anorthite);
    let w: Vec<(Phase, f64)> = vec![
        (Phase::Albite, 0.8 * 64.0 / m_pl),
        (Phase::Anorthite, 0.2 * 64.0 / m_pl),
        (Phase::KFeldspar, 23.0 / molar_mass(Phase::KFeldspar)),
        (Phase::Quartz, 13.0 / molar_mass(Phase::Quartz)),
    ];
    scaled(
        &|k| {
            let mut l = Layer::new(Origin::Intruded, 0).with_texture(100, 10);
            for &(p, n) in &w {
                l.add(p, (n * k).round() as i64).unwrap();
            }
            l
        },
        thick_m,
        area,
    )
}

#[derive(Clone, Copy, PartialEq)]
enum Rock {
    Basalt,
    /// Basalt with this many percent of its mass as glass.
    Glassy(u8),
    /// The same with grains of 2^this micrometres.
    GlassyGrain(u8, i8),
    Granodiorite,
}

fn slab(r: Rock, thick_m: f64, area: f64) -> Layer {
    match r {
        Rock::Basalt => basalt(thick_m, area),
        Rock::Glassy(pc) => glassy_basalt(pc as f64 / 100.0, thick_m, area),
        Rock::GlassyGrain(pc, g) => glassy_basalt_grain(pc as f64 / 100.0, g, thick_m, area),
        Rock::Granodiorite => granodiorite(thick_m, area),
    }
}

fn climate(t_c: f64, runoff_m: f64) -> Climate {
    Climate::steady(273.15 + t_c, runoff_m, SOIL_AIR)
}

/// A year of mean annual temperature `mean_c` and half-range `amp_c`, a
/// sinusoid: T = mean + amp cos(phase). It is above 0 C for the phase within
/// `acos(-mean / amp)` of 0, so the share of the year above freezing is that over
/// pi, the warm part's mean is `mean + amp sin(th) / th` and the frozen part's
/// `mean - amp sin(th) / (pi - th)`.
fn sine_year(mean_c: f64, amp_c: f64, runoff_m: f64) -> Climate {
    let (m, a) = (mean_c, amp_c);
    if m >= a {
        return Climate::steady(273.15 + m, runoff_m, SOIL_AIR);
    }
    if m <= -a {
        return Climate::steady(273.15 + m, runoff_m, SOIL_AIR);
    }
    let th = (-m / a).acos();
    let pi = std::f64::consts::PI;
    Climate::seasonal(th / pi, 273.15 + m + a * th.sin() / th, 273.15 + m - a * th.sin() / (pi - th), runoff_m, SOIL_AIR)
}

/// Every element of the book, checked independently of `Denuded::closes`:
/// before + drawn = after + solutes + residue, and the residue is the book of
/// what `eroded` holds.
fn assert_book(before: &Book, stack: &[Layer], d: &Denuded) {
    let after = Book::of(stack).unwrap();
    for i in 0..N_EL {
        assert_eq!(
            before.el[i] + d.drawn_moles[i],
            after.el[i] + d.solute_moles[i] + d.residue_moles[i],
            "{:?}: before {} drawn {} after {} solutes {} residue {}",
            ELS[i],
            before.el[i],
            d.drawn_moles[i],
            after.el[i],
            d.solute_moles[i],
            d.residue_moles[i]
        );
    }
    assert_eq!(d.closes, Ok(()));
    assert_eq!(Book::of(&d.eroded).unwrap().el, d.residue_moles);
}

/// One run of a rock's land at a denudation, per km2 and year.
struct Run {
    d: Denuded,
    /// Total denudation, t/km2/yr.
    eps: f64,
    /// Silicate cation denudation (Ca + Mg + Na + K as ions), t/km2/yr.
    scdr: f64,
    /// The rock's dissolved mass as oxides (Dixon's W), t/km2/yr.
    w: f64,
    /// CO2 consumed, 1e6 mol/km2/yr.
    co2: f64,
}

fn run_at(r: Rock, e_m_yr: f64, years: f64, clim: &Climate, set: &Settings) -> Run {
    let mut st = vec![slab(r, e_m_yr * years * 1.2 + 1.0, AREA)];
    let before = Book::of(&st).unwrap();
    let d = denude_at_rate(&mut st, AREA, years, clim, e_m_yr, None, set).unwrap();
    assert_book(&before, &st, &d);
    assert!((d.stripped_m - d.wanted_m).abs() <= 1e-6 * d.wanted_m + 1e-9, "{} of {}", d.stripped_m, d.wanted_m);
    Run {
        eps: d.denudation_t_km2_yr(),
        scdr: d.cation_mass_t() / KM2 / years,
        w: d.dissolved_rock_t() / KM2 / years,
        co2: d.co2_consumed_mol as f64 / KM2 / years / 1e6,
        d,
    }
}

/// `run_at` for a denudation in m/Myr over the standard 2 Myr.
fn run(r: Rock, e_myr: f64, clim: &Climate, set: &Settings) -> Run {
    run_at(r, e_myr * 1e-6, EPOCH_YEARS, clim, set)
}

/// The settings of the soil alone: the defaults without the weathering zone
/// (every benchmark of the soil, which the zone came after, runs these).
fn soil() -> Settings {
    Settings::default()
}

fn zone(m: f64) -> Settings {
    Settings { zone_min_m: m, ..soil() }
}

// ---------------------------------------------------------------------------
// The soil
// ---------------------------------------------------------------------------

#[test]
fn soil_production_reproduces_heimsath_furbish_and_dietrich_2005() {
    // Eq. (2), p. 950: P = 88 +/- 6 m/Myr x exp(-0.017 +/- 0.001 per cm), the
    // Point Reyes fit (denudation.md 1.1).
    assert!((soil_production_m_yr(0.0) - 88.0e-6).abs() < 1e-15);
    for h_cm in [5.0, 20.0, 35.0, 60.0, 115.0, 200.0] {
        let k = log(soil_production_m_yr(0.0) / soil_production_m_yr(h_cm / 100.0)) / h_cm;
        assert!((k - 0.017).abs() <= 0.001, "{h_cm} cm: exponent {k} per cm");
    }
    // The depth that halves it and the depth that takes it to a tenth, from
    // the fit alone (the source's own arithmetic: 40.8 and 135 cm; its text's
    // 35 and 115 cm are for the three sites together, not Eq. 2).
    let half = SOIL_H0_M * std::f64::consts::LN_2 * 100.0;
    let tenth = SOIL_H0_M * std::f64::consts::LN_10 * 100.0;
    println!(
        "Heimsath 2005 Eq. 2: P0 88 m/Myr, h0 {:.1} cm; halved at {half:.1} cm (source 40.8), a tenth at {tenth:.0} cm (source 135)",
        SOIL_H0_M * 100.0
    );
    assert!((half - 40.8).abs() < 0.1 && (tenth - 135.0).abs() < 0.5);
    // Norton et al. 2014 p. 511 (denudation.md 1.2): across Heimsath's sites
    // SPRmax is 5e-5 to 3.7e-4 m/yr and alpha 1.7 to 4 per metre.
    assert!((5e-5..=3.7e-4).contains(&SOIL_P0_M_YR) && (1.7..=4.0).contains(&(1.0 / SOIL_H0_M)));
    // Dixon & von Blanckenburg 2012 Table 1: soil production, 288 samples,
    // median 71, 95th percentile 450, maximum 1300 t/km2/yr; P0 at 2.6 g/cm3.
    let p0_t = SOIL_P0_M_YR * ROCK_G_CM3 * 1e6;
    println!("P0 = {p0_t:.0} t/km2/yr (Dixon: median 71, P95 450, max 1300)");
    assert!((71.0..=450.0).contains(&p0_t));
    // The steady soil: production equals the denudation; at and above the
    // production under no cover there is no soil.
    for e_myr in [1.0, 10.0, 30.0, 62.0, 87.0] {
        let e = e_myr * 1e-6;
        let h = steady_soil_m(e);
        assert!((soil_production_m_yr(h) - e).abs() < 1e-12 * e, "{e_myr}: P(h) {}", soil_production_m_yr(h));
    }
    println!("Point Reyes basin-averaged denudation 62 m/Myr (Heimsath 2005 p. 950): steady soil {:.1} cm", 100.0 * steady_soil_m(62e-6));
    assert_eq!(steady_soil_m(88e-6), 0.0);
    assert_eq!(steady_soil_m(500e-6), 0.0);
    // The exact solution of dh/dt = P(h) - E against a fourth-order integration.
    for (h0, e_myr) in [(0.0, 30.0), (3.0, 30.0), (1.0, 5.0), (0.3, 120.0)] {
        let e = e_myr * 1e-6;
        let f = |h: f64| soil_production_m_yr(h.max(0.0)) - e;
        let (mut h, mut t) = (h0, 0.0);
        let dt = 200.0;
        while t < 3.0e5 {
            let k1 = f(h);
            let k2 = f(h + 0.5 * dt * k1);
            let k3 = f(h + 0.5 * dt * k2);
            let k4 = f(h + dt * k3);
            h = (h + dt / 6.0 * (k1 + 2.0 * k2 + 2.0 * k3 + k4)).max(0.0);
            t += dt;
            if (t as u64) % 100_000 == 0 {
                let exact = soil_after_m(h0, e, t);
                assert!((exact - h).abs() < 2e-4, "h0 {h0} E {e_myr}: t {t} exact {exact} rk4 {h}");
            }
        }
    }
    // Under a denudation above the production the soil is gone in finite time
    // and stays gone (Dixon p. 598).
    assert_eq!(soil_after_m(0.5, 120e-6, 1e6), 0.0);
    // Under no denudation it thickens without bound, ever more slowly.
    assert!(soil_after_m(0.0, 0.0, 1e6) > soil_after_m(0.0, 0.0, 1e5));
    // Relaxation to the steady soil at the soil's own time h0 / E.
    let ss = steady_soil_m(20e-6);
    let near = soil_after_m(0.0, 20e-6, 10.0 * SOIL_H0_M / 20e-6);
    assert!((near - ss).abs() < 1e-3 * ss.max(1.0), "{near} vs {ss}");
}

#[test]
fn the_relief_laws_reproduce_montgomery_and_brandon_and_ahnert() {
    // Montgomery & Brandon 2002 Eq. (2): the source's own check values (mine,
    // denudation.md 3.1): 0.15 / 0.46 / 1.3 / 2.7 mm/yr at 500 / 1000 / 1300 /
    // 1400 m; E0 = 0.01 mm/yr at no relief.
    for (r, want) in [(500.0, 0.15), (1000.0, 0.46), (1300.0, 1.3), (1400.0, 2.7)] {
        let got = montgomery_brandon_mm_yr(r);
        println!("M&B Eq. 2 at {r} m: {got:.3} mm/yr (source {want})");
        assert!((got / want - 1.0).abs() < 0.015, "{r} m: {got} vs {want}");
    }
    assert_eq!(montgomery_brandon_mm_yr(0.0), 0.01);
    // Past the cap it stays at the last value the source lists (no divergence).
    assert_eq!(montgomery_brandon_mm_yr(1500.0), montgomery_brandon_mm_yr(1400.0));
    assert!(montgomery_brandon_mm_yr(5000.0).is_finite());
    // Ahnert 1970 Table 1, 20 basins (denudation.md 3.2): mean relief m and
    // denudation mm/1000 yr.
    let tab: [(f64, f64); 20] = [
        (89.0, 28.0),
        (102.0, 16.0),
        (159.0, 16.0),
        (299.0, 42.0),
        (353.0, 52.0),
        (392.0, 31.0),
        (490.0, 41.0),
        (644.0, 82.0),
        (842.0, 135.0),
        (912.0, 177.0),
        (1004.0, 109.0),
        (1040.0, 124.0),
        (1091.0, 115.0),
        (1273.0, 195.0),
        (1395.0, 210.0),
        (1994.0, 321.0),
        (2046.0, 287.0),
        (2320.0, 300.0),
        (2428.0, 430.0),
        (2869.0, 418.0),
    ];
    let n = tab.len() as f64;
    let (mx, my) = (tab.iter().map(|r| r.0).sum::<f64>() / n, tab.iter().map(|r| r.1).sum::<f64>() / n);
    let sxy: f64 = tab.iter().map(|r| (r.0 - mx) * (r.1 - my)).sum();
    let sxx: f64 = tab.iter().map(|r| (r.0 - mx).powi(2)).sum();
    let syy: f64 = tab.iter().map(|r| (r.1 - my).powi(2)).sum();
    let (slope, r_corr) = (sxy / sxx, sxy / (sxx * syy).sqrt());
    println!("Ahnert Table 1 refit: {slope:.4} mm/kyr per m (printed 0.1535), r {r_corr:.3} (printed 0.98)");
    // The law is the printed regression; the table gives it back (the source's
    // own refit: 0.1533, r 0.976).
    assert!((slope / (AHNERT_MM_YR_PER_M * 1000.0) - 1.0).abs() < 0.01);
    assert!(r_corr >= 0.97);
    let mut rms = 0.0;
    for &(h, d) in &tab {
        let model = ahnert_mm_yr(h) * 1000.0;
        rms += (model - d) * (model - d);
        println!("  Ahnert {h:6.0} m: table {d:5.0}  law {model:6.1}  M&B Eq. 2 {:6.1} mm/kyr", montgomery_brandon_mm_yr(h) * 1000.0);
    }
    // The line crosses zero at 70.88 m (the source's arithmetic).
    assert_eq!(ahnert_mm_yr(70.0), 0.0);
    assert!(ahnert_mm_yr(71.0) > 0.0);
    println!("  rms residual of the law on the 20 rows: {:.1} mm/kyr", (rms / n).sqrt());
    // M&B p. 485: Ahnert "provides only a lower limit for erosion rates in
    // tectonically active landscapes": Eq. 2 is never under it.
    for r in (100..=1400).step_by(100) {
        assert!(montgomery_brandon_mm_yr(r as f64) >= ahnert_mm_yr(r as f64), "{r} m");
    }
    // The relief gives the denudation m/yr.
    assert_eq!(denudation_m_yr(ReliefLaw::MontgomeryBrandon, 500.0), 1e-3 * montgomery_brandon_mm_yr(500.0));
    assert_eq!(denudation_m_yr(ReliefLaw::Ahnert, 500.0), 1e-3 * ahnert_mm_yr(500.0));
}

// ---------------------------------------------------------------------------
// The book
// ---------------------------------------------------------------------------

/// A column: a carbonate bed, 2 km of basalt, 40 m of basalt with glass, pore
/// water and a pore solute on top.
fn mixed_stack(area: f64) -> Vec<Layer> {
    let mut lime = Layer::new(Origin::Precipitated, 0).with_texture(150, 8);
    lime.add(Phase::Calcite, (3.0e9 * area / AREA) as i64).unwrap();
    let mut top = basalt(40.0, area);
    let mut g = Glass::default();
    g.el[El::Si as usize] = (5.0e9 * area / AREA) as i64;
    g.el[El::O as usize] = (1.0e10 * area / AREA) as i64;
    g.el[El::Fe as usize] = (1.0e8 * area / AREA) as i64;
    g.fe3 = 1000;
    top.glass = Some(g);
    top.pore_water = 12345;
    top.solutes[El::Na as usize] = 777;
    vec![lime, basalt(2000.0, area), top]
}

#[test]
fn the_book_closes_exactly_for_every_layer_kind_and_for_many_soils() {
    // before + drawn = after + solutes + residue, per element, in whole moles:
    // across a glass-bearing top, a plain basalt under it, a carbonate under
    // that; at 1 km2 (one soil) and at 100 km2 (the slab's water does not fit
    // the ledger in one soil, so it is run as K identical ones).
    let clim = climate(16.0, 1.612);
    for area in [1e6, 1e8] {
        let mut st = mixed_stack(area);
        let before = Book::of(&st).unwrap();
        let t = Instant::now();
        // 70 m from the top: the 40 m glass bed, and 30 m of the 2 km under it.
        let d = denude_at_rate(&mut st, area, 3.5e6, &clim, 20e-6, None, &soil()).unwrap();
        println!(
            "area {:.0e} m2: stripped {:.1}/{:.1} m, {} soils, {} steps, {} eroded layers, {:?}",
            area,
            d.stripped_m,
            d.wanted_m,
            d.soils,
            d.steps,
            d.eroded.len(),
            t.elapsed()
        );
        assert_book(&before, &st, &d);
        assert!((d.stripped_m - 70.0).abs() < 1e-6);
        assert_eq!(d.eroded.len(), 2, "the glass bed, then the cut of the basalt under it");
        // The ledger keeps Al, Ti, Fe and P in the solids, and the carbonate
        // under the stripped part is not touched.
        for e in [El::Al, El::Ti, El::Fe, El::P] {
            assert_eq!(d.solute_moles[e as usize], 0, "{e:?} dissolved");
        }
        assert!(d.solute_moles.iter().all(|&n| n >= 0), "a negative solute");
        assert_eq!(st.len(), 2);
        assert_eq!(st[0].mol_of(Phase::Calcite), (3.0e9 * area / AREA) as i64);
        // The glass was not weathered, and went to the residue as it was.
        let glass_out: i64 = d.eroded.iter().filter_map(|l| l.glass.map(|g| g.el[El::Si as usize])).sum();
        assert_eq!(glass_out, (5.0e9 * area / AREA) as i64);
        assert!(d.co2_consumed_mol > 0 && d.hco3_mol > 0 && d.water_mol > 0);
        // Charge: the solutes are Na+ K+ Mg++ Ca++ H4SiO4 HCO3-, so alkalinity
        // equals the cation charge (no carbonate is in the stripped part).
        let cat_eq = d.solute_moles[El::Na as usize]
            + d.solute_moles[El::K as usize]
            + 2 * (d.solute_moles[El::Mg as usize] + d.solute_moles[El::Ca as usize]);
        println!("  cation charge {cat_eq}, HCO3- {}, CO2 taken {}", d.hco3_mol, d.co2_consumed_mol);
        assert_eq!(cat_eq, d.hco3_mol, "a silicate land's alkalinity is its cations' charge");
        // The check catches a one-mole tamper.
        let after = Book::of(&st).unwrap();
        let mut bad = d.solute_moles;
        bad[El::Si as usize] += 1;
        let diff: i128 = (0..N_EL).map(|i| (before.el[i] + d.drawn_moles[i] - after.el[i] - bad[i] - d.residue_moles[i]).abs()).sum();
        assert_eq!(diff, 1);
    }
    // A stack thinner than the denudation asks for is stripped bare, and its
    // book still closes; so is a land that is dry (no water, nothing
    // dissolved), and a land with no denudation (nothing at all). A land
    // frozen all year is NOT one of them any more (it had been the cliff, a gate at
    // 273 K): it weathers the sliver the unfrozen water carries, which
    // `a_frozen_year_weathers_a_sliver...` measures; here only that its book closes.
    let mut st = vec![basalt(5.0, AREA)];
    let before = Book::of(&st).unwrap();
    let d = denude_at_rate(&mut st, AREA, 2e6, &clim, 20e-6, None, &soil()).unwrap();
    assert_book(&before, &st, &d);
    assert!(st.is_empty(), "{} layers left", st.len());
    assert!((d.stripped_m - 5.0).abs() < 1e-3 && (d.wanted_m - 40.0).abs() < 1e-9, "{} of {}", d.stripped_m, d.wanted_m);
    for c in [climate(15.0, 0.0), Climate::steady(0.0, 0.0, 0.0)] {
        let mut st = vec![basalt(50.0, AREA)];
        let before = Book::of(&st).unwrap();
        let d = denude_at_rate(&mut st, AREA, 1e6, &c, 20e-6, None, &soil()).unwrap();
        assert_book(&before, &st, &d);
        assert!(d.solute_moles.iter().all(|&n| n == 0) && d.soils == 0 && d.stripped_m > 19.9);
    }
    {
        let mut st = vec![basalt(50.0, AREA)];
        let before = Book::of(&st).unwrap();
        let d = denude_at_rate(&mut st, AREA, 1e6, &climate(-10.0, 1.0), 20e-6, None, &soil()).unwrap();
        assert_book(&before, &st, &d);
        assert!(d.soils > 0 && d.co2_consumed_mol > 0 && d.stripped_m > 19.9);
    }
    let mut st = vec![basalt(50.0, AREA)];
    let before = Book::of(&st).unwrap();
    let d = denude_at_rate(&mut st, AREA, 1e6, &clim, 0.0, None, &soil()).unwrap();
    assert_book(&before, &st, &d);
    assert!(d.eroded.is_empty() && d.stripped_m == 0.0 && st.len() == 1);
    // Bad inputs are refused with nothing changed.
    let mut st = vec![basalt(50.0, AREA)];
    assert!(denude_at_rate(&mut st, 0.0, 1e6, &clim, 20e-6, None, &soil()).is_err());
    assert!(denude_at_rate(&mut st, AREA, -1.0, &clim, 20e-6, None, &soil()).is_err());
    assert!(denude_at_rate(&mut st, AREA, 1e6, &clim, -1.0, None, &soil()).is_err());
    assert_eq!(st.len(), 1);
}

#[test]
fn a_slab_is_one_soil_whatever_its_footprint_and_the_steps_converge() {
    // The soil of a steady land is stationary, so a slab is run as ONE soil
    // over the footprint that gives it the soil's thickness: per unit rock
    // the result must not depend on how much rock the slab is, or how its
    // moles are cut into identical soils. 20 m/Myr, basalt, 16 C, 1.6 m/yr.
    let clim = climate(16.0, 1.612);
    let e = 20.0e-6;
    let mut cdf = Vec::new();
    for (years, area) in [(1.0e6, 1e6), (4.0e6, 1e6), (1.0e6, 4e6), (1.0e6, 4e8)] {
        let mut st = vec![basalt(e * years * 1.2, area)];
        let d = denude_at_rate(&mut st, area, years, &clim, e, None, &soil()).unwrap();
        let flux = d.cation_mass_t() / (area / 1e6) / years;
        println!("{years:.0e} yr over {area:.0e} m2: cdf {:.4} cations {flux:.3} t/km2/yr, {} soils", d.cdf(), d.soils);
        cdf.push((d.cdf(), flux));
    }
    for c in &cdf[1..] {
        assert!((c.0 / cdf[0].0 - 1.0).abs() < 2e-3 && (c.1 / cdf[0].1 - 1.0).abs() < 2e-3, "{c:?} vs {:?}", cdf[0]);
    }
    // Steps: the share of a phase a step may consume, 5 % against 1 %, and a
    // first step ten times shorter.
    for e_myr in [3.0, 30.0] {
        let tight = Settings { max_step_share: 0.01, first_step_years: 1.0, ..soil() };
        let (a, b) = (run(Rock::Basalt, e_myr, &clim, &soil()), run(Rock::Basalt, e_myr, &clim, &tight));
        println!(
            "E {e_myr} m/Myr: 5 %: cdf {:.4} cations {:.3} CO2 {:.3} ({} steps) | 1 %: cdf {:.4} cations {:.3} CO2 {:.3} ({} steps)",
            a.d.cdf(),
            a.scdr,
            a.co2,
            a.d.steps,
            b.d.cdf(),
            b.scdr,
            b.co2,
            b.d.steps
        );
        assert!((a.d.cdf() / b.d.cdf() - 1.0).abs() < 0.03, "cdf {} vs {}", a.d.cdf(), b.d.cdf());
        assert!((a.scdr / b.scdr - 1.0).abs() < 0.03 && (a.co2 / b.co2 - 1.0).abs() < 0.03);
    }
}

#[test]
fn the_soil_evolves_in_windows_toward_the_steady_soil() {
    // Bare ground at the start: the first window's soil is thin (little
    // weathered), the last is the steady soil, the soil at the end is the exact
    // solution's, and the book closes.
    let clim = climate(16.0, 1.612);
    let e = 30e-6;
    let years = 1.0e6;
    let mut st = vec![basalt(e * years * 1.2, AREA)];
    let before = Book::of(&st).unwrap();
    let d = denude_at_rate(&mut st, AREA, years, &clim, e, Some(0.0), &soil()).unwrap();
    assert_book(&before, &st, &d);
    let t_r = SOIL_H0_M / e;
    println!(
        "soil from bare ground: relaxation time h0/E = {t_r:.0} yr; end soil {:.3} m (steady {:.3}); residence {:.0} to {:.0} yr; {} soils",
        d.soil_end_m,
        steady_soil_m(e),
        d.residence_years.0,
        d.residence_years.1,
        d.soils
    );
    assert!((d.soil_end_m - soil_after_m(0.0, e, years)).abs() < 1e-12);
    assert!((d.soil_end_m - steady_soil_m(e)).abs() < 1e-3);
    assert!(d.soils >= 3 && d.residence_years.1 < 0.5 * d.residence_years.0);
    // The same land that started at its steady soil weathers more (the windows
    // of thin soil weather less).
    let mut st2 = vec![basalt(e * years * 1.2, AREA)];
    let d2 = denude_at_rate(&mut st2, AREA, years, &clim, e, None, &soil()).unwrap();
    assert!(d2.soils == 1 && d2.cdf() > d.cdf(), "{} vs {}", d2.cdf(), d.cdf());
    // From the relief: the law's own denudation (the relief law alone: no
    // runoff exponent; `soil()` has Kauai's, so under it the
    // denudation is the law's with its relief term scaled by the runoff).
    let flat = Settings { runoff_exponent: 0.0, ..soil() };
    let mut st3 = vec![basalt(60.0, AREA)];
    let d3 = denude(&mut st3, AREA, 1.0e6, &clim, 150.0, None, &flat).unwrap();
    assert_eq!(d3.e_m_yr, denudation_m_yr(ReliefLaw::MontgomeryBrandon, 150.0));
    let d4 = denude(&mut vec![basalt(60.0, AREA)], AREA, 1.0e6, &clim, 150.0, None, &Settings { law: ReliefLaw::Ahnert, ..flat }).unwrap();
    assert_eq!(d4.e_m_yr, denudation_m_yr(ReliefLaw::Ahnert, 150.0));
    let d5 = denude(&mut vec![basalt(60.0, AREA)], AREA, 1.0e6, &clim, 150.0, None, &soil()).unwrap();
    assert_eq!(d5.e_m_yr, denudation_in_climate_m_yr(&soil(), 150.0, 1.612));
    assert!(d5.e_m_yr > d3.e_m_yr);
}

// ---------------------------------------------------------------------------
// Supply limit, kinetic limit, the transition
// ---------------------------------------------------------------------------

/// West, Galy & Bickle 2005 Table 4 (C = 0 fit) 1 sigma on K and alpha
/// (denudation.md 2.1).
const WEST_SIGMA_K: f64 = 0.39;
const WEST_SIGMA_ALPHA: f64 = 0.09;

/// The kinetic law, Eq. (7), at the reference runoff and temperature, with K
/// and alpha moved by `n_k` and `n_a` sigma.
fn west_kinetic_ref(eps: f64, n_k: f64, n_a: f64) -> f64 {
    (WEST_K + n_k * WEST_SIGMA_K) * pow(eps / WEST_EPS0, WEST_ALPHA + n_a * WEST_SIGMA_ALPHA)
}

#[test]
fn the_supply_limit_the_kinetic_limit_and_the_transition_between_them() {
    // Granodiorite at West's reference climate (11.1 C, 1506 mm/yr) over the
    // denudation from 0.3 m/Myr (a craton) to 400 m/Myr (a mountain).
    let clim = climate(WEST_T0_C, WEST_GAMMA0 / 1000.0);
    let es = [0.3, 0.6, 1.0, 2.0, 4.0, 8.0, 12.0, 16.0, 24.0, 32.0, 44.0, 60.0, 80.0, 120.0, 400.0];
    println!("\ngranodiorite, 11.1 C, 1506 mm/yr, no weathering-zone floor:");
    println!(
        "{:>7} {:>7} {:>6} {:>10} {:>7} {:>7} {:>6} {:>7} | {:>7} {:>7}",
        "E m/Myr", "eps", "h m", "tau yr", "SCDR", "/eps", "CDF", "b", "A eps", "W kin"
    );
    let rows: Vec<Run> = es.iter().map(|&e| run(Rock::Granodiorite, e, &clim, &soil())).collect();
    let mut b_of = vec![f64::NAN; es.len()];
    for i in 1..es.len() {
        if rows[i].d.cdf() > 0.0 && rows[i - 1].d.cdf() > 0.0 {
            b_of[i] = log(rows[i].d.cdf() / rows[i - 1].d.cdf()) / log(es[i] / es[i - 1]);
        }
    }
    for (i, r) in rows.iter().enumerate() {
        println!(
            "{:7.1} {:7.1} {:6.3} {:10.0} {:7.3} {:7.4} {:6.3} {:7.2} | {:7.3} {:7.3}",
            es[i],
            r.eps,
            r.d.soil_end_m,
            r.d.residence_years.0,
            r.scdr,
            r.scdr / r.eps,
            r.d.cdf(),
            b_of[i],
            WEST_A * r.eps,
            west_kinetic_t_km2_yr(r.eps, WEST_GAMMA0, WEST_T0_C)
        );
    }
    // (1) The supply limit. Where the soil is old (E <= 4 m/Myr: the soil sits
    // a million years) every weatherable mole has gone: SCDR = A x eps with A
    // = 0.08 +/- 0.02 (West Eq. 2, so within +/- 2 sigma 0.04 to 0.12), the
    // log-log slope 0.96 +/- 0.09 (2 sigma: 0.78 to 1.14).
    for i in 0..5 {
        let a = rows[i].scdr / rows[i].eps;
        assert!((0.04..=0.12).contains(&a), "E {}: A {a}", es[i]);
    }
    let slope = log(rows[4].scdr / rows[0].scdr) / log(rows[4].eps / rows[0].eps);
    println!("supply limit: A = {:.3} (West 0.08 +/- 0.02), log-log slope {slope:.3} (West 0.96 +/- 0.09)", rows[2].scdr / rows[2].eps);
    assert!((0.78..=1.14).contains(&slope), "slope {slope}");
    // (2) Ferrier et al. 2016's exponent b of CDF = a S^b: observed -0.590 +/-
    // 0.247 to 0.134 +/- 0.101 (mean +/- SE, Table 1): the envelope -0.84 to
    // 0.24; b = 0 is the supply limit. Over the same range the model's b:
    let b_low = log(rows[4].d.cdf() / rows[0].d.cdf()) / log(es[4] / es[0]);
    println!("Ferrier b over 0.3 to 4 m/Myr: {b_low:.3} (observed -0.84 to 0.24; supply limit 0, kinetic limit -1)");
    assert!((-0.84..=0.24).contains(&b_low), "b {b_low}");
    // (3) The transition: the cation flux rises with E, peaks where the soil's
    // residence time has fallen to the minerals' dissolution time (E 8 to 44
    // m/Myr), and falls with the soil.
    let (ip, peak) = rows.iter().enumerate().fold((0, 0.0), |m, (i, r)| if r.scdr > m.1 { (i, r.scdr) } else { m });
    println!("SCDR peaks at E = {} m/Myr, {peak:.2} t/km2/yr = {:.3} of the denudation (supply limit {WEST_A})", es[ip], peak / rows[ip].eps);
    assert!((8.0..=44.0).contains(&es[ip]));
    assert!(rows[ip].scdr / rows[ip].eps < 0.7 * rows[2].scdr / rows[2].eps, "the peak is kinetic-limited");
    for i in ip..es.len() - 1 {
        assert!(rows[i + 1].scdr <= rows[i].scdr * 1.001, "SCDR rises after its peak: {} -> {}", es[i], es[i + 1]);
    }
    for i in 0..ip {
        assert!(rows[i + 1].scdr >= rows[i].scdr, "SCDR falls before its peak at {}", es[i]);
    }
    // (4) West's kinetic law, Eq. (7) with Table 4's fit, at the reference
    // climate: where both apply (the soil is at least 0.5 m thick, Gabet &
    // Mudd 2009's regolith for the greatest solute flux: E 8 to 32 m/Myr, eps
    // 21 to 83 t/km2/yr) the model is inside the law's own 2 sigma (K +/- 0.78,
    // alpha +/- 0.18). Where the soil has thinned below that (E 44 m/Myr and
    // up) the model's flux falls while the law's keeps rising, and it leaves
    // the law's 2 sigma.
    for (i, &e) in es.iter().enumerate() {
        if (8.0..=44.0).contains(&e) {
            let eps = rows[i].eps;
            let (lo, hi) = (west_kinetic_ref(eps, -2.0, 2.0), west_kinetic_ref(eps, 2.0, -2.0));
            let inside = (lo..=hi).contains(&rows[i].scdr);
            println!(
                "E {e:5.1} (soil {:.2} m): model {:.3} against West's kinetic law {:.3} .. {:.3} (central {:.3}){}",
                rows[i].d.soil_end_m,
                rows[i].scdr,
                lo,
                hi,
                west_kinetic_ref(eps, 0.0, 0.0),
                if inside { "" } else { "   NOT REPRODUCED (soil thinner than 0.5 m)" }
            );
            if rows[i].d.soil_end_m >= 0.5 {
                assert!(inside, "E {e}: {} not in {lo}..{hi}", rows[i].scdr);
            } else {
                assert!(rows[i].scdr < lo, "the thin soil's flux is under the law");
            }
        }
    }
    // (5) West's law's own limbs and join (the paper prints no combined
    // equation): they cross near 8 t/km2/yr, the source's own arithmetic.
    let cross = west_crossing_t_km2_yr();
    println!("West's limbs cross at {cross:.2} t/km2/yr (source: about 8)");
    assert!((cross - 8.0).abs() < 0.5);
    assert!((west_kinetic_t_km2_yr(WEST_EPS0, WEST_GAMMA0, WEST_T0_C) - WEST_K).abs() < 1e-12, "Eq. 7 returns K at the reference point");
    // the Arrhenius factor 25 C against 11.1 C is 3.47 at Ea = 63 (the source's)
    let arr = west_kinetic_t_km2_yr(WEST_EPS0, WEST_GAMMA0, 25.0) / WEST_K;
    assert!((arr - 3.47).abs() < 0.02, "{arr}");
    let (v_low, kin_low) = west_scdr_t_km2_yr(3.0, 1506.0, 11.1);
    let (v_high, kin_high) = west_scdr_t_km2_yr(100.0, 1506.0, 11.1);
    assert!(!kin_low && kin_high && (v_low - 0.08 * 3.0).abs() < 1e-12);
    assert!((v_high - west_kinetic_ref(100.0, 0.0, 0.0)).abs() < 1e-9);
    assert_eq!(ferrier_cdf(0.5, 4.0, 0.0), 0.5);
    assert_eq!(ferrier_cdf(0.5, 4.0, -1.0), 0.125);
    // (6) No soil, no weathering: at the production under no cover and above
    // it the rock is stripped bare (Dixon p. 598). Between half of it and it,
    // the model's flux falls slower than Ferrier & Kirchner's "approach zero
    // when denudation exceeds roughly half of the maximum soil production
    // rate" (Dixon p. 606, second hand): printed, not asserted.
    assert_eq!(rows[13].scdr, 0.0);
    assert_eq!(rows[13].d.soils, 0);
    println!("flux at half the maximum soil production (44 m/Myr) is {:.2} of the peak (Ferrier & Kirchner: approaching zero)", rows[10].scdr / peak);
    // (7) The weathering-zone floor (West 2012: the zone varies little with
    // denudation; Gabet & Mudd 2009: about 0.5 m gives the greatest solute
    // flux): with the soil held at least 0.5 m thick the flux SATURATES at the
    // kinetic limit instead of falling, and Ferrier's b goes to -1 (W
    // independent of S).
    let z = zone(0.5);
    let hi_es = [60.0, 80.0, 120.0, 200.0, 400.0];
    let sat: Vec<Run> = hi_es.iter().map(|&e| run(Rock::Granodiorite, e, &clim, &z)).collect();
    println!("\nwith a 0.5 m weathering-zone floor:");
    for (i, r) in sat.iter().enumerate() {
        println!("E {:6.1}: SCDR {:.3} W {:.2} CDF {:.4} tau {:.0} yr", hi_es[i], r.scdr, r.w, r.d.cdf(), r.d.residence_years.0);
    }
    for r in &sat {
        assert!((r.scdr / sat[0].scdr - 1.0).abs() < 0.1, "plateau {} vs {}", r.scdr, sat[0].scdr);
    }
    let b_kin = log(sat[4].d.cdf() / sat[0].d.cdf()) / log(hi_es[4] / hi_es[0]);
    println!("Ferrier b in the kinetic limit: {b_kin:.3} (kinetic limit -1; sites' SE 0.013 to 0.247, median 0.073)");
    assert!((b_kin + 1.0).abs() <= 2.0 * 0.073, "b {b_kin}");
}

// ---------------------------------------------------------------------------
// West, Galy & Bickle 2005 Table 2
// ---------------------------------------------------------------------------

/// Table 2 (denudation.md 2.1): region, SCDR and its +/-, TDR t/km2/yr,
/// runoff mm/yr, temperature C.
const WEST_TABLE_2: [(&str, f64, f64, f64, f64, f64); 20] = [
    ("Slave, Canada", 0.25, 0.05, 3.2, 100.0, -4.0),
    ("Siberia", 0.77, 0.27, 15.0, 270.0, 2.0),
    ("Africa", 0.80, 0.25, 10.0, 250.0, 24.1),
    ("Grenville, Canada", 1.14, 0.23, 13.0, 580.0, 4.5),
    ("Guyana", 2.40, 0.64, 35.0, 1680.0, 25.0),
    ("Appalachians", 1.26, 0.27, 73.0, 850.0, 8.9),
    ("Idaho Batholith", 2.46, 0.53, 177.0, 390.0, 4.5),
    ("British Columbia", 2.49, 0.62, 43.0, 3670.0, 9.9),
    ("Sabah Malaysia", 3.35, 1.16, 48.0, 1960.0, 25.7),
    ("Cote d'Ivoire", 4.54, 1.14, 168.0, 470.0, 26.0),
    ("East Southern Alps", 5.09, 1.15, 989.0, 1690.0, 13.0),
    ("Lesser Himalaya", 9.69, 1.99, 2080.0, 1290.0, 14.5),
    ("Puerto Rico long term", 15.97, 3.99, 159.0, 3680.0, 22.0),
    ("Puerto Rico modern day", 15.97, 3.99, 1000.0, 3680.0, 22.0),
    ("Colorado Rockies", 0.65, 0.15, 343.0, 580.0, 5.8),
    ("Sierra Nevada", 0.91, 0.32, 167.0, 1410.0, 6.0),
    ("Svalbard", 0.99, 0.32, 1019.0, 980.0, -4.6),
    ("Swiss Alps", 2.39, 0.52, 585.0, 2840.0, 0.5),
    ("High Himalaya", 5.78, 1.38, 7020.0, 2060.0, 5.0),
    ("West Southern Alps", 25.79, 6.01, 11549.0, 7380.0, 10.0),
];

#[test]
fn west_galy_and_bickle_2005_table_2_against_the_soil() {
    // Each catchment: its total denudation (TDR), runoff and temperature, on
    // granodiorite (West's catchments are granitic and gneissic), at the soil
    // air of 10^-2 atm. A catchment of mean annual temperature below 0 C
    // (Slave -4.0, Svalbard -4.6) weathers in its thaw (it was taken as 0 C all
    // year, there being no cold weathering): its year is a sinusoid of the
    // half-range the NCEP land has at 60 to 70 N, 17.43 K (`climate-zones.md`
    // 5.1), above freezing for the share of it and at the mean of that part.
    // SCDR = Ca + Mg + Na + K, t/km2/yr.
    let half_p0_t = 0.5 * SOIL_P0_M_YR * ROCK_G_CM3 * 1e6;
    println!("\nWest 2005 Table 2 on granodiorite, soil only (half the soil production: {half_p0_t:.0} t/km2/yr):");
    println!("{:24} {:>7} {:>6} {:>6} | {:>13} | {:>9} {:>6} | {:>8} | {:>6}", "region", "TDR", "R", "T", "SCDR West", "model", "/West", "law", "0.5m zone");
    let mut slope_pts: Vec<(f64, f64)> = Vec::new();
    for &(nm, scdr, sig, tdr, r, tc) in WEST_TABLE_2.iter() {
        let clim = if tc < 0.0 { sine_year(tc, 17.43, r / 1000.0) } else { climate(tc, r / 1000.0) };
        let e = tdr / ROCK_G_CM3 / 1e6;
        let m = run_at(Rock::Granodiorite, e, 1.0e6, &clim, &soil());
        let mz = run_at(Rock::Granodiorite, e, 1.0e6, &clim, &zone(0.5));
        let (law, kin) = west_scdr_t_km2_yr(tdr, r, tc);
        println!(
            "{nm:24} {tdr:7.1} {r:6.0} {tc:6.1} | {scdr:6.2} +-{sig:5.2} | {:9.3} {:6.2} | {law:7.2}{} | {:6.2}",
            m.scdr,
            m.scdr / scdr,
            if kin { "k" } else { "s" },
            mz.scdr
        );
        if tdr <= half_p0_t {
            // Below half the soil production (Ferrier & Kirchner, Dixon p. 606)
            // the soil is a soil: the model is within West's own 2 sigma of the
            // catchment.
            assert!((m.scdr - scdr).abs() <= 2.0 * sig, "{nm}: model {} vs {scdr} +- {sig}", m.scdr);
            slope_pts.push((tdr, m.scdr));
        } else {
            // Above it the soil is what the production leaves (none above 229
            // t/km2/yr), and the catchment's solute load also comes from the
            // weathering of the debris in transport and of the rock under the
            // soil (Dixon's Wsap), which the model leaves out: the soil alone
            // does not exceed the catchment's.
            assert!(m.scdr <= scdr + 2.0 * sig, "{nm}: model {} above {scdr} +- {sig}", m.scdr);
            if m.scdr < scdr - 2.0 * sig {
                println!("    NOT REPRODUCED: the model's soil weathers {:.2} of the catchment's cations", m.scdr / scdr);
            }
        }
        // West's own supply limit: no catchment, and no model soil, gives more
        // cations than the rock holds (0.1 of the rock, p. 219).
        assert!(m.scdr <= 0.1 * tdr * (1.0 + 1e-9), "{nm}");
    }
    assert_eq!(slope_pts.len(), 8, "eight catchments below half the soil production");
    // The model's cation flux against the denudation across those eight, as
    // West fits it: a log-log slope that is positive (West's supply-limited
    // cratons: 0.96 +/- 0.09; the eight include kinetic-limited ones, whose
    // slope is lower).
    let n = slope_pts.len() as f64;
    let (mx, my) = slope_pts.iter().fold((0.0, 0.0), |a, p| (a.0 + log(p.0) / n, a.1 + log(p.1) / n));
    let (sxy, sxx) = slope_pts.iter().fold((0.0, 0.0), |a, p| (a.0 + (log(p.0) - mx) * (log(p.1) - my), a.1 + (log(p.0) - mx).powi(2)));
    println!("log-log slope of SCDR on TDR over those eight: model {:.2}", sxy / sxx);
    assert!(sxy / sxx > 0.0);
}

// ---------------------------------------------------------------------------
// Dixon & von Blanckenburg 2012: the speed limits
// ---------------------------------------------------------------------------

#[test]
fn the_weathering_stays_under_dixon_and_von_blanckenburgs_speed_limits() {
    // Table 1 (denudation.md 2.5), t/km2/yr: silicate weathering of felsic soils
    // (cosmogenic + CDF), P95 151 (= Wlimit), max 263; river dissolved load of
    // volcanic catchments, P95 222, max 500; soil production P95 450 (=
    // SPlimit). Over temperature 5 and 25 C, runoff 0.3 and 3 m/yr and
    // denudation 20 to 200 m/Myr (and with a weathering zone of 0.5 and 5 m held
    // under the soil), the model's W (the rock's dissolved mass as oxides) is
    // bounded.
    let (mut w_fel, mut w_vol) = (0.0f64, 0.0f64);
    let mut worst_share = 0.0f64;
    let t = Instant::now();
    for z in [0.0, 0.5, 5.0] {
        let set = zone(z);
        for tc in [5.0, 25.0] {
            for q in [0.3, 3.0] {
                for e_myr in [20.0, 45.0, 200.0] {
                    let clim = climate(tc, q);
                    for rock in [Rock::Granodiorite, Rock::Basalt] {
                        let r = run(rock, e_myr, &clim, &set);
                        // Never more than the rock stripped.
                        assert!(r.w <= r.eps, "W {} over the denudation {}", r.w, r.eps);
                        worst_share = worst_share.max(r.w / r.eps);
                        if rock == Rock::Granodiorite {
                            w_fel = w_fel.max(r.w);
                        } else {
                            w_vol = w_vol.max(r.w);
                        }
                    }
                }
            }
        }
    }
    println!(
        "model W maxima over the grid: granodiorite {w_fel:.1} t/km2/yr (Dixon felsic soils: P95 151, max 263); basalt {w_vol:.1} (Dixon volcanic rivers: P95 222, max 500); largest W/denudation {worst_share:.2}; {:?}",
        t.elapsed()
    );
    assert!(w_fel <= 151.0, "felsic W {w_fel} over Dixon's Wlimit");
    assert!(w_vol <= 222.0, "volcanic W {w_vol} over the P95 of Dixon's volcanic rivers");
    // "Wlimit is less than half of SPlimit" (p. 605): 151 < 225.
    assert!(w_fel < 0.5 * 450.0 && w_vol < 450.0);
    // The soil production itself is inside the compilation: under SPlimit.
    assert!(SOIL_P0_M_YR * ROCK_G_CM3 * 1e6 <= 450.0);
}

// ---------------------------------------------------------------------------
// Dessert et al. 2003: basalt
// ---------------------------------------------------------------------------

/// Table 1: name, T C, runoff mm/yr, CO2 consumption 1e6 mol/km2/yr (and the
/// last row Gislason et al. 1996's SW Iceland, as weather__tests.rs's
/// `CATCHMENTS`).
const DESSERT: [(&str, f64, f64, f64); 11] = [
    ("Columbia Plateau", 7.4, 1053.0, 0.37),
    ("Deccan Traps", 27.0, 463.0, 1.26),
    ("Hawaii", 16.0, 1612.0, 0.66),
    ("Iceland c (Louvat)", 2.0, 1883.0, 0.69),
    ("Iceland d (Gislason)", 2.0, 2432.0, 1.11),
    ("Java", 24.8, 4052.0, 6.41),
    ("Massif Central e", 8.7, 406.0, 0.30),
    ("Parana Traps", 20.2, 1020.0, 0.82),
    ("La Reunion", 17.0, 2433.0, 2.26),
    ("Sao Miguel", 16.0, 734.0, 0.56),
    ("SW Iceland (G96)", 5.0, 1982.0, 1.08),
];

#[test]
fn dessert_2003_basalt_co2_consumption_at_the_catchments_climates() {
    // Basalt (the Kilauea norm, crystalline: no glass weathering) at each
    // catchment's temperature and runoff. A land weathers at most what its soil
    // can, so the model's number is its maximum over the denudation (10 to 80
    // m/Myr, the range with a soil). Dessert's own law (Eq. 2) misses its Table
    // 1 by up to 2.21 times (Hawaii, law over measured) and down to 0.67
    // (basalt-weathering.md 1.1): the band the model is held to.
    println!("\nDessert 2003 Table 1: CO2 consumption, 1e6 mol/km2/yr; model = the largest over E = 10 to 80 m/Myr");
    println!("{:22} {:>5} {:>6} | {:>8} {:>6} {:>6} | {:>5} {:>6}", "catchment", "T C", "mm/yr", "Dessert", "law", "model", "at E", "x meas");
    let mut inside = 0;
    for &(nm, tc, ro, co2) in DESSERT.iter() {
        let clim = climate(tc, ro / 1000.0);
        let (mut best, mut at) = (0.0f64, 0.0);
        for e_myr in [10.0, 20.0, 30.0, 40.0, 50.0, 60.0, 70.0, 80.0] {
            let c = run(Rock::Basalt, e_myr, &clim, &soil()).co2;
            if c > best {
                (best, at) = (c, e_myr);
            }
        }
        let law = dessert_co2_mol_km2_yr(ro, tc) / 1e6;
        let ratio = best / co2;
        let ok = (0.67..=2.21).contains(&ratio);
        println!("{nm:22} {tc:5.1} {ro:6.0} | {co2:8.2} {law:6.2} {best:6.2} | {at:5.0} {ratio:6.2}{}", if ok { "" } else { "   NOT REPRODUCED" });
        // The soil never gives more than the catchment: under the band's top.
        assert!(ratio <= 2.21, "{nm}: {best} over Dessert's {co2}");
        inside += ok as usize;
        assert!(best > 0.0);
    }
    // A tripwire on the model as it stands (not a source value): four of the
    // eleven are inside the band (Columbia Plateau, Hawaii, Massif Central, Sao
    // Miguel; Parana is at 0.66, a hair under); the other seven are low, up to
    // 9 times (Java: 6.4 against 0.7). Java, La Reunion and Deccan are warm and
    // wet with deep weathering profiles; the two Iceland catchments are glassy
    // basalt (Gislason: glass dissolves about ten times faster than crystalline
    // basalt, basalt-weathering.md 2). This test's rock is crystalline (its
    // glass share 0); `dessert_2003_with_the_glass_weathered` below weathers
    // glass, and the rock under the soil is not in this model.
    println!("inside Dessert's scatter: {inside} of 11");
    assert!(inside >= 4, "{inside} of 11");
    // The temperature and runoff laws, at a denudation where the soil is
    // kinetic-limited (a 5 m weathering zone, 300 m/Myr) and where it is
    // supply-limited (20 m/Myr). Dessert: F proportional to exp(0.0642 T) (CO2)
    // and, from the three laws, d ln F / dT of 0.0553 to 0.0677; concentration
    // independent of runoff (elasticity 1).
    let f = |e_myr: f64, z: f64, tc: f64, q: f64| run(Rock::Basalt, e_myr, &climate(tc, q), &zone(z)).co2;
    let kin = log(f(300.0, 5.0, 25.0, 1.612) / f(300.0, 5.0, 5.0, 1.612)) / 20.0;
    let sup = log(f(20.0, 0.0, 25.0, 1.612) / f(20.0, 0.0, 5.0, 1.612)) / 20.0;
    let el = log(f(300.0, 5.0, 16.0, 4.0) / f(300.0, 5.0, 16.0, 0.4)) / log(10.0);
    println!("d ln F / dT: kinetic-limited {kin:.4}, supply-limited {sup:.4} (Dessert 0.0553 to 0.0677; CO2 0.0642)");
    println!("runoff elasticity 0.4 to 4 m/yr, kinetic-limited: {el:.3} (Dessert 1)");
    println!("NOT REPRODUCED: the soil's temperature exponent is under Dessert's span and its runoff elasticity far under 1 (a soil is far from equilibrium, so the water carries what the minerals give it)");
    // What does hold: the kinetic limit rises with temperature, below
    // Dessert's span (the box's water is far from saturation, weather.rs), and
    // the supply limit hardly moves with temperature (every weatherable mole
    // is consumed).
    assert!((0.02..=0.0677).contains(&kin), "{kin}");
    assert!(sup.abs() < 0.02, "{sup}");
    assert!((0.0..=1.0).contains(&el));
}

// ---------------------------------------------------------------------------
// Seed 22
// ---------------------------------------------------------------------------

#[test]
fn seed_22_basalt_land_at_its_climate() {
    use crate::world::chem::realm::{Settings as RealmSettings, World};
    use crate::world::cosmos::{Cosmos, Disc};
    use crate::world::geology::{Sky, H, W};
    let rs = RealmSettings::default();
    let w = World::of_seed(22, &rs);
    let cosmos = Cosmos::of_with(22, Disc::Sossi2022);
    let th = Thermostat::of_cosmos(&cosmos);
    println!(
        "\nseed 22: the planet's surface {:.2} K ({:.2} C) at {:.0} ppm CO2 (climate.rs Thermostat::of_cosmos)",
        th.surface_k(),
        th.surface_k() - 273.15,
        th.p_co2_bar() / 1.01325e-6
    );
    // Mean local relief of the land: the highest minus the lowest cell of the
    // 10 km window around each land cell (Montgomery & Brandon's window), every
    // 4th cell, as the realm's heights are in metres (`g.height - g.sea`).
    let relief_of = |ep: usize| -> Vec<f64> {
        let ab = &w.above[ep];
        let mut v = Vec::new();
        for y in (5..H - 5).step_by(4) {
            for x in (5..W - 5).step_by(4) {
                if ab[(y * W + x) as usize] <= 0 {
                    continue;
                }
                let (mut lo, mut hi) = (i32::MAX, i32::MIN);
                for dy in -5..=5i32 {
                    for dx in -5..=5i32 {
                        if dx * dx + dy * dy <= 25 {
                            let h = ab[((y + dy) * W + x + dx) as usize] as i32;
                            lo = lo.min(h);
                            hi = hi.max(h);
                        }
                    }
                }
                v.push((hi - lo) as f64);
            }
        }
        v.sort_by(|a, b| a.partial_cmp(b).unwrap());
        v
    };
    let q_of = |sky: Sky| {
        rs.runoff_m_per_yr[match sky {
            Sky::Humid => 0,
            Sky::Arid => 1,
            Sky::Mild => 2,
        }]
    };
    for (ep, label) in [(0usize, "epoch 0"), (5, "epoch 5"), (12, "epoch 12")] {
        let sky = w.skies[ep];
        let q = q_of(sky);
        let clim = Climate::of_thermostat(&th, q, rs.soil_excess_atm);
        let rel = relief_of(ep);
        println!(
            "{label} ({sky:?}, runoff {q} m/yr): {} land samples, mean relief {:.0} m, median {:.0} m, 90th percentile {:.0} m",
            rel.len(),
            rel.iter().sum::<f64>() / rel.len() as f64,
            rel[rel.len() / 2],
            rel[rel.len() * 9 / 10]
        );
        // Eight equal shares of the land, each at its share's mid-quantile relief.
        for (z, zl) in [(0.0, "soil only"), (0.5, "0.5 m weathering-zone floor")] {
            let set = zone(z);
            let (mut e_sum, mut h_sum, mut w_sum, mut c_sum, mut s_sum) = (0.0, 0.0, 0.0, 0.0, 0.0);
            for k in 0..8 {
                let relief = rel[(rel.len() * (2 * k + 1)) / 16];
                let e = denudation_m_yr(ReliefLaw::MontgomeryBrandon, relief);
                let years = rs.epoch_years;
                let mut st = vec![basalt(e * years * 1.1 + 1.0, AREA)];
                let before = Book::of(&st).unwrap();
                let d = denude(&mut st, AREA, years, &clim, relief, None, &set).unwrap();
                assert_book(&before, &st, &d);
                e_sum += e / 8.0;
                h_sum += d.soil_end_m / 8.0;
                w_sum += d.dissolved_rock_t() / KM2 / years / 8.0;
                s_sum += d.cation_mass_t() / KM2 / years / 8.0;
                c_sum += d.co2_consumed_mol as f64 / KM2 / years / 8.0;
            }
            println!(
                "  {zl:28}: land mean E {:6.1} m/Myr, soil h {:.2} m | W {:6.2} t/km2/yr (cations {:5.2}), CO2 consumed {:.3e} mol/km2/yr",
                e_sum * 1e6,
                h_sum,
                w_sum,
                s_sum,
                c_sum
            );
            // Dixon's volcanic river dissolved load: max 500 t/km2/yr.
            assert!(w_sum <= 500.0);
        }
    }
    // The first epoch, one column at the median relief, with its numbers whole:
    let rel = relief_of(0);
    let relief = rel[rel.len() / 2];
    let clim = Climate::of_thermostat(&th, q_of(w.skies[0]), rs.soil_excess_atm);
    let mut st = vec![basalt(900.0, AREA)];
    let before = Book::of(&st).unwrap();
    let t = Instant::now();
    let d = denude(&mut st, AREA, rs.epoch_years, &clim, relief, None, &soil()).unwrap();
    assert_book(&before, &st, &d);
    println!(
        "seed 22 basalt land, epoch 0 median relief {relief:.0} m: E {:.1} m/Myr ({:.1} t/km2/yr), soil {:.2} m, residence {:.0} yr, stripped {:.0} m of {:.0}; W {:.2} t/km2/yr, CDF {:.3}, CO2 consumed {:.3e} mol/km2/yr (HCO3- {:.3e}); {} soils, {} steps, {:?}",
        d.e_m_yr * 1e6,
        d.denudation_t_km2_yr(),
        d.soil_end_m,
        d.residence_years.0,
        d.stripped_m,
        d.wanted_m,
        d.dissolved_rock_t() / KM2 / rs.epoch_years,
        d.cdf(),
        d.co2_consumed_mol as f64 / KM2 / rs.epoch_years,
        d.hco3_mol as f64 / KM2 / rs.epoch_years,
        d.soils,
        d.steps,
        t.elapsed()
    );
    assert!(d.soil_end_m > 0.0 && d.co2_consumed_mol > 0);
}

#[test]
fn extreme_climates_and_ages_keep_the_book_and_stay_physical() {
    // A dry land (0.05 m/yr: the soil's water takes years to flush), a hot one
    // (99.5 C, the top of the box's range), the edge of the cold (273.2 K), a
    // craton under a half-billion-year soil (0.01 m/Myr) and a drenched one:
    // every run closes the book (`run_at` checks it), strips what was asked,
    // and gives a share of the rock between 0 and 1.
    for (nm, tc, q, e_myr, years) in [
        ("arid", 20.0, 0.05, 1.0, 5.0e6),
        ("hot", 99.5, 1.0, 10.0, 5.0e6),
        ("cold edge", 0.05, 1.0, 10.0, 5.0e6),
        ("very old craton", 15.0, 0.3, 0.01, 1.0e9),
        ("wet", 25.0, 8.0, 30.0, 5.0e6),
    ] {
        let t = Instant::now();
        let r = run_at(Rock::Granodiorite, e_myr * 1e-6, years, &climate(tc, q), &soil());
        println!(
            "{nm}: soil {:.2} m, residence {:.3e} yr, CDF {:.3}, cations {:.3} t/km2/yr, {} steps, {:?}",
            r.d.soil_end_m,
            r.d.residence_years.0,
            r.d.cdf(),
            r.scdr,
            r.d.steps,
            t.elapsed()
        );
        assert!(r.d.cdf() > 0.0 && r.d.cdf() < 1.0 && r.scdr.is_finite() && r.w <= r.eps, "{nm}");
    }
}

// ---------------------------------------------------------------------------
// The year: the land weathers while it is above freezing (no cliff at 273 K)
// ---------------------------------------------------------------------------

#[test]
fn the_cold_share_is_the_sources_unfrozen_water_times_the_arrhenius_fall() {
    // below -21 C 2 percent (Cuozzo's), above it 4 percent, falling with West's 63 kJ/mol from the warm season's temperature
    let c = |t_cold: f64| Climate::seasonal(0.3, 285.0, t_cold, 1.0, 1e-2).cold_share();
    let arr = |t: f64, t0: f64| (-(WEST_EA_KJ_MOL * 1e3 / WEST_R) * (1.0 / t - 1.0 / t0)).exp();
    for t in [272.0, 268.0, 262.0, 255.0] {
        assert!((c(t) - COLD_UNFROZEN_SHARE * arr(t, 285.0)).abs() < 1e-15, "{t}");
    }
    for t in [250.0, 240.0, 220.0] {
        assert!((c(t) - COLD_UNFROZEN_SHARE_DEEP * arr(t, 285.0)).abs() < 1e-15, "{t}");
    }
    // never more than the 4 percent, falling as it gets colder, and none for a year that is never frozen
    let mut prev = f64::MAX;
    for k in 0..40 {
        let v = c(273.0 - k as f64);
        assert!(v > 0.0 && v <= COLD_UNFROZEN_SHARE && v <= prev + 1e-15, "{k}: {v}");
        prev = v;
    }
    assert_eq!(Climate::seasonal(1.0, 285.0, 265.0, 1.0, 1e-2).cold_share(), 0.0);
    assert_eq!(Climate::steady(290.0, 1.0, 1e-2).wet_share(), 1.0);
    // the wet share is continuous across the freezing point: a year frozen all but the least of it is the frozen year's
    let (a, b) = (Climate::seasonal(0.0, 273.15, 272.0, 1.0, 1e-2).wet_share(), Climate::seasonal(0.01, 273.2, 272.0, 1.0, 1e-2).wet_share());
    println!("wet share of a year at 272 K with no warm season {a:.4}, with one percent of one {b:.4}");
    assert!((a - b).abs() < 0.02);
}

#[test]
fn a_year_with_a_warm_season_weathers_for_the_share_of_it_and_a_frozen_year_a_sliver() {
    // Basalt at 25 m/Myr, 1 m/yr: the land wet all year at 285 K; wet for 0.7, 0.5, 0.25 of it with the frozen season at 265 K;
    // frozen all year at 265 K and at 250 K (below -21 C); dry. The book closes every time and the CO2 follows the wet share.
    let (e, years) = (25e-6, 2.0e6);
    let co2 = |c: &Climate| {
        let r = run_at(Rock::Basalt, e, years, c, &soil());
        r.d.co2_consumed_mol as f64
    };
    let full = co2(&Climate::steady(285.0, 1.0, SOIL_AIR));
    let mut prev = full;
    for f in [0.7, 0.5, 0.25] {
        let c = Climate::seasonal(f, 285.0, 265.0, 1.0, SOIL_AIR);
        let x = co2(&c);
        println!("warm share {f}: wet share {:.4}, CO2 {x:.4e} = {:.3} of the land wet all year", c.wet_share(), x / full);
        assert!(x > 0.0 && x < prev, "{f}: {x} not under {prev}");
        // the CO2 falls with the clock and no faster: the same water over a shorter wet time (never under 0.9 of the wet share of it)
        assert!(x / full >= 0.9 * c.wet_share(), "{f}: {} of the wet-all-year CO2 for a wet share {}", x / full, c.wet_share());
        prev = x;
    }
    let cold = co2(&Climate::steady(265.0, 1.0, SOIL_AIR));
    let colder = co2(&Climate::steady(250.0, 1.0, SOIL_AIR));
    println!("frozen all year: 265 K {cold:.3e} mol, 250 K {colder:.3e} mol against {full:.3e} wet all year ({:.5}, {:.5})", cold / full, colder / full);
    assert!(cold > 0.0 && colder > 0.0 && colder < cold && cold < 0.05 * full, "{cold} {colder} {full}");
    assert_eq!(co2(&Climate::steady(285.0, 0.0, SOIL_AIR)), 0.0);
    // an hotter warm season weathers more, at the same share of the year (the kinetics run at the warm season's mean, not the annual)
    let (cool, warm) = (co2(&Climate::seasonal(0.5, 280.0, 262.0, 1.0, SOIL_AIR)), co2(&Climate::seasonal(0.5, 292.0, 262.0, 1.0, SOIL_AIR)));
    assert!(warm > cool, "{warm} {cool}");
}

#[test]
fn a_land_wet_all_year_is_the_old_run_to_the_bit_and_the_book_closes_for_every_year() {
    // wet share 1 is the climate of one temperature that the module weathered in before: the same moles
    for rock in [Rock::Basalt, Rock::Glassy(30), Rock::Granodiorite] {
        let steady = Climate::steady(288.0, 0.8, SOIL_AIR);
        let year = Climate::seasonal(1.0, 288.0, 0.0, 0.8, SOIL_AIR);
        let (a, b) = (run(rock, 20.0, &steady, &soil()), run(rock, 20.0, &year, &soil()));
        assert_eq!(a.d.solute_moles, b.d.solute_moles);
        assert_eq!(a.d.co2_consumed_mol, b.d.co2_consumed_mol);
        assert_eq!(a.d.residue_moles, b.d.residue_moles);
        assert!(a.d.co2_consumed_mol > 0);
        // and a year with a frozen season closes the book (`run` checks it) and gives rock a share of the way
        let y = Climate::seasonal(0.4, 284.0, 262.0, 0.8, SOIL_AIR);
        let c = run(rock, 20.0, &y, &soil());
        assert!(c.d.co2_consumed_mol > 0 && c.d.co2_consumed_mol <= a.d.co2_consumed_mol, "{} of {}", c.d.co2_consumed_mol, a.d.co2_consumed_mol);
    }
}

// ---------------------------------------------------------------------------
// Glass in the soil: Gislason & Oelkers 2003 against Dessert 2003 and
// Gislason et al. 1996
// ---------------------------------------------------------------------------

/// The denudations the benchmark takes the best of, m/Myr: a soil forms and
/// holds rock for years (Heimsath: 88 m/Myr is bare). The largest CO2
/// consumption over them is the most the land's soil can make of the rock.
const E_GRID: [f64; 6] = [10.0, 20.0, 30.0, 40.0, 60.0, 80.0];

/// The most CO2 (1e6 mol/km2/yr) the rock's soil consumes over `E_GRID`, the
/// denudation it does it at, and the dissolved rock (Dixon's W) there.
fn best_over_e(r: Rock, clim: &Climate) -> (f64, f64, f64) {
    let (mut best, mut at, mut w) = (0.0f64, 0.0, 0.0);
    for e_myr in E_GRID {
        let x = run(r, e_myr, clim, &soil());
        if x.co2 > best {
            (best, at, w) = (x.co2, e_myr, x.w);
        }
    }
    (best, at, w)
}

/// Pearson's r of two equal-length samples.
fn pearson(x: &[f64], y: &[f64]) -> f64 {
    let n = x.len() as f64;
    let (mx, my) = (x.iter().sum::<f64>() / n, y.iter().sum::<f64>() / n);
    let (mut sxy, mut sxx, mut syy) = (0.0, 0.0, 0.0);
    for (a, b) in x.iter().zip(y) {
        sxy += (a - mx) * (b - my);
        sxx += (a - mx) * (a - mx);
        syy += (b - my) * (b - my);
    }
    sxy / (sxx * syy).sqrt()
}

/// `f` over `items` on every core, in order.
fn par<T: Sync, R: Send>(items: &[T], f: impl Fn(&T) -> R + Sync) -> Vec<R> {
    std::thread::scope(|sc| {
        let hs: Vec<_> = items.iter().map(|x| sc.spawn(|| f(x))).collect();
        hs.into_iter().map(|h| h.join().expect("a benchmark run")).collect()
    })
}

/// The glass fractions of the benchmark, percent of the rock's mass. No source
/// gives the glass share of a flow (Gislason et al. 1996 give each catchment's
/// age and say glassy basalt dissolves about ten times faster than crystalline):
/// 0 is the crystalline benchmark as it was, 100 the bracket (a hyaloclastite
/// or a quenched flow top), 25 and 50 between.
const GLASS_PC: [u8; 4] = [0, 25, 50, 100];

#[test]
fn dessert_2003_with_the_glass_weathered() {
    println!("\nDessert 2003 Table 1, CO2 consumption 1e6 mol/km2/yr: model = the largest over E = {E_GRID:?} m/Myr, by the glass share of the rock (percent of its mass)");
    print!("{:22} {:>5} {:>6} | {:>7} {:>5} |", "catchment", "T C", "mm/yr", "Dessert", "law");
    for pc in GLASS_PC {
        print!(" {:>6} {:>5} {:>5} |", format!("{pc}% mod"), "x", "at E");
    }
    println!();
    let rows: Vec<Vec<(f64, f64, f64)>> = par(&DESSERT, |&(_, tc, ro, _)| {
        let clim = climate(tc, ro / 1000.0);
        GLASS_PC.iter().map(|&pc| best_over_e(Rock::Glassy(pc), &clim)).collect()
    });
    let mut inside = [0usize; 4];
    let mut lg = [0.0f64; 4];
    for (&(nm, tc, ro, co2), row) in DESSERT.iter().zip(rows.iter()) {
        let law = dessert_co2_mol_km2_yr(ro, tc) / 1e6;
        print!("{nm:22} {tc:5.1} {ro:6.0} | {co2:7.2} {law:5.2} |");
        for (k, &(best, at, _)) in row.iter().enumerate() {
            let x = best / co2;
            inside[k] += (0.67..=2.21).contains(&x) as usize;
            lg[k] += log(x);
            print!(" {best:6.2} {x:5.2} {at:5.0} |");
            // The soil never gives more than the rock holds: full dissolution
            // at the 88 m/Myr of bare rock, 2.6 g/cm3, is 2.0e6 mol/km2/yr.
            assert!(best <= 2.2, "{nm}: {best}");
            assert!(best > 0.0);
        }
        println!();
    }
    for (k, pc) in GLASS_PC.iter().enumerate() {
        let (xs, ys): (Vec<f64>, Vec<f64>) = DESSERT.iter().zip(rows.iter()).map(|(d, r)| (log(d.3), log(r[k].0))).unzip();
        println!(
            "glass {pc:>3}%: {} of 11 inside Dessert's scatter (0.67 to 2.21 of measured), geometric mean model / measured {:.2}, correlation of ln model with ln measured {:.2}",
            inside[k],
            libm::exp(lg[k] / 11.0),
            pearson(&xs, &ys)
        );
    }
    // Glass only adds to what a rock gives: the best a glassier basalt makes
    // is never under the crystalline one's by more than the sweeps' tolerance
    // (3 %), at any catchment.
    for (&(nm, ..), row) in DESSERT.iter().zip(rows.iter()) {
        for k in 1..row.len() {
            assert!(row[k].0 >= 0.97 * row[0].0, "{nm}: {} % glass {} under crystalline {}", GLASS_PC[k], row[k].0, row[0].0);
        }
    }
    // The crystalline benchmark is the one of
    // `dessert_2003_basalt_co2_consumption_at_the_catchments_climates`: four.
    assert!(inside[0] >= 4, "{}", inside[0]);
}

/// The runoff elasticity (0.4 to 4 m/yr at 16 C) and the temperature exponent
/// (5 to 25 C at 1.612 m/yr) of the CO2 the land consumes, for a rock, a
/// denudation and a weathering-zone floor.
fn el_and_t(r: Rock, e_myr: f64, z: f64) -> (f64, f64) {
    let f = |tc: f64, q: f64| run(r, e_myr, &climate(tc, q), &zone(z)).co2;
    let el = log(f(16.0, 4.0) / f(16.0, 0.4)) / log(10.0);
    let t = log(f(25.0, 1.612) / f(5.0, 1.612)) / 20.0;
    (el, t)
}

#[test]
fn the_runoff_and_temperature_laws_with_the_glass_weathered() {
    // Dessert: F proportional to runoff (elasticity 1) and to exp(0.0642 T)
    // (d ln F / dT 0.0553 to 0.0677 over his three laws). The two regimes of
    // `dessert_2003_basalt_co2_consumption_at_the_catchments_climates`
    // (kinetic-limited: a 5 m weathering zone at 300 m/Myr; supply-limited:
    // 20 m/Myr) and the land's own soil (25 m/Myr).
    println!("\nrunoff elasticity 0.4 -> 4 m/yr at 16 C, d ln F/dT 5 -> 25 C at 1.612 m/yr, by glass share");
    println!("{:>6} | {:>20} | {:>20} | {:>20}", "glass", "kinetic (300, 5 m)", "supply (20, 0)", "soil (25, 0)");
    let cfg: [(f64, f64); 3] = [(300.0, 5.0), (20.0, 0.0), (25.0, 0.0)];
    let jobs: Vec<(u8, usize)> = GLASS_PC.iter().flat_map(|&pc| (0..3).map(move |c| (pc, c))).collect();
    let out = par(&jobs, |&(pc, c)| el_and_t(Rock::Glassy(pc), cfg[c].0, cfg[c].1));
    for (k, pc) in GLASS_PC.iter().enumerate() {
        let r = |c: usize| out[k * 3 + c];
        println!(
            "{:>5}% | el {:6.3} dT {:7.4} | el {:6.3} dT {:7.4} | el {:6.3} dT {:7.4}",
            pc,
            r(0).0,
            r(0).1,
            r(1).0,
            r(1).1,
            r(2).0,
            r(2).1
        );
    }
    println!("Dessert: elasticity 1, d ln F/dT 0.0553 to 0.0677");
    // The crystalline row is the old test's (elasticity 0.153, d ln F/dT 0.0251
    // kinetic over 2 to 25 C there; 5 to 25 C here): in the bounds it asserts.
    let (el0, t0) = out[0];
    assert!((0.0..=1.0).contains(&el0), "{el0}");
    assert!((0.0..0.0677).contains(&t0), "{t0}");
    for &(el, t) in &out {
        assert!(el.is_finite() && t.is_finite());
    }
}

/// Gislason, Arnorsson & Armannsson 1996, SW Iceland, from
/// basalt-weathering.md 2.1 (Table 3: runoff in l/km2/s, weighted rock age in
/// million years) and 2.2 (Table 6: Na, K, Ca, Mg fluxes in t/km2/yr, and the
/// total chemical denudation rate TCDR, rock without carbon, t/km2/yr). The
/// mean temperature of the catchments is 5 C (the abstract), the Bruara at
/// Efstidalur 3.3 and the Laxa at Vogatunga 5.5 (the two the text names). Left
/// out: Fossa, Varma and Reykjadalsa (their fluxes are geothermal as well as
/// weathering, Table 6 note 4) and Andakilsa (no values). Name, runoff, age,
/// T C, Na, K, Ca, Mg, TCDR.
const ICELAND: [(&str, f64, f64, f64, f64, f64, f64, f64, f64); 17] = [
    ("Thjorsa", 55.5, 0.6, 5.0, 13.9, 0.82, 7.1, 2.6, 58.0),
    ("Olfusa", 76.4, 0.6, 5.0, 12.9, 0.99, 7.9, 2.5, 62.0),
    ("Stora Laxa", 46.9, 1.9, 5.0, 6.06, 0.7, 4.8, 1.6, 40.0),
    ("Hvita-S, Gullfoss", 66.5, 0.5, 5.0, 12.4, 0.96, 6.7, 2.2, 58.0),
    ("Tungufljot", 65.8, 0.3, 5.0, 8.9, 0.73, 4.1, 1.3, 48.0),
    ("Bruara, Dynjandi", 110.3, 0.3, 5.0, 19.9, 0.99, 9.3, 1.9, 89.0),
    ("Bruara, Efstidalur", 191.6, 0.2, 3.3, 31.5, 1.70, 12.0, 1.1, 146.0),
    ("Sog", 110.7, 0.3, 5.0, 17.8, 1.73, 11.4, 3.2, 80.0),
    ("Ellidaar", 100.1, 0.2, 5.0, 12.8, 0.56, 10.7, 2.3, 69.0),
    ("Laxa, Vogatunga", 54.9, 6.7, 5.5, 4.1, 0.23, 6.2, 1.8, 29.0),
    ("Thvera, Draghals", 123.9, 5.2, 5.0, 7.2, 0.45, 8.3, 3.3, 56.0),
    ("Hvita-W, Ferjukot", 53.3, 3.7, 5.0, 7.2, 0.54, 4.8, 1.8, 38.0),
    ("Grimsa", 69.0, 2.9, 5.0, 8.9, 0.47, 6.3, 2.7, 47.0),
    ("Flokadalsa", 53.8, 2.7, 5.0, 7.2, 0.44, 5.3, 2.1, 40.0),
    ("Hvita-W, Kljafoss", 56.1, 1.0, 5.0, 7.5, 0.55, 4.2, 1.2, 38.0),
    ("Thvera, Borgarfjordur", 52.8, 6.6, 5.0, 6.4, 0.74, 6.8, 3.7, 39.0),
    ("Nordura, Stekkur", 70.5, 7.7, 5.0, 5.7, 0.44, 7.0, 2.5, 41.0),
];

#[test]
fn gislason_1996_iceland_catchments_by_rock_age() {
    // The base cations a catchment carries off, as the CO2 the rock consumed
    // (equivalents, 1e6 mol/km2/yr): the weathering is by carbonic acid, each
    // equivalent of Na, K, Ca and Mg leaves with one HCO3-. (Gislason's own
    // HCO3 includes soil carbon: SW Iceland 66.0 t = 1.08e6 mol against the
    // cations' 1.09e6 eq.) The runoff: 1 l/km2/s is 31.557 mm/yr.
    let obs = |c: &(&str, f64, f64, f64, f64, f64, f64, f64, f64)| -> f64 {
        (c.4 / 22.990 + c.5 / 39.098 + 2.0 * c.6 / 40.078 + 2.0 * c.7 / 24.305) / 1.0
    };
    println!("\nGislason et al. 1996, SW Iceland: base-cation equivalents (1e6 mol/km2/yr, = the CO2 the rock consumed) and TCDR (t/km2/yr) against the soil, the largest over E = {E_GRID:?} m/Myr, by glass share");
    print!("{:22} {:>4} {:>6} {:>5} | {:>6} {:>5} |", "catchment", "age", "mm/yr", "T C", "obs eq", "TCDR");
    for pc in GLASS_PC {
        print!(" {:>6} {:>5} {:>6} |", format!("{pc}% mod"), "x", "W");
    }
    println!();
    let rows: Vec<Vec<(f64, f64, f64)>> = par(&ICELAND, |c| {
        let clim = climate(c.3, c.1 * 31.557 / 1000.0);
        GLASS_PC.iter().map(|&pc| best_over_e(Rock::Glassy(pc), &clim)).collect()
    });
    let young = |c: &(&str, f64, f64, f64, f64, f64, f64, f64, f64)| c.2 <= 1.0;
    // Per group (young: 1.0 My and under; old: 1.9 My and over) and glass share:
    // the geometric mean of model / measured.
    let mut gm = [[0.0f64; 4]; 2];
    let mut cnt = [0usize; 2];
    for (c, row) in ICELAND.iter().zip(rows.iter()) {
        let g = if young(c) { 0 } else { 1 };
        cnt[g] += 1;
        let o = obs(c);
        print!("{:22} {:4.1} {:6.0} {:5.1} | {o:6.2} {:5.0} |", c.0, c.2, c.1 * 31.557, c.3, c.8);
        for (k, &(best, _, w)) in row.iter().enumerate() {
            gm[g][k] += log(best / o);
            print!(" {best:6.2} {:5.2} {w:6.1} |", best / o);
            assert!(best > 0.0 && best <= 2.2);
        }
        println!();
    }
    let (mut oy, mut oo, mut ty, mut to) = (0.0, 0.0, 0.0, 0.0);
    for c in ICELAND.iter() {
        if young(c) {
            oy += log(obs(c));
            ty += log(c.8);
        } else {
            oo += log(obs(c));
            to += log(c.8);
        }
    }
    let (ny, no) = (cnt[0] as f64, cnt[1] as f64);
    println!(
        "observed, geometric mean: young (<= 1 My, {} catchments) {:.2} eq, TCDR {:.0}; old (>= 1.9 My, {}) {:.2} eq, TCDR {:.0}; young / old: {:.2} (eq), {:.2} (TCDR)",
        cnt[0],
        libm::exp(oy / ny),
        libm::exp(ty / ny),
        cnt[1],
        libm::exp(oo / no),
        libm::exp(to / no),
        libm::exp(oy / ny - oo / no),
        libm::exp(ty / ny - to / no)
    );
    for (k, pc) in GLASS_PC.iter().enumerate() {
        let (xs, ys): (Vec<f64>, Vec<f64>) = ICELAND.iter().zip(rows.iter()).map(|(c, r)| (log(obs(c)), log(r[k].0))).unzip();
        println!(
            "glass {pc:>3}%: model / measured, geometric mean: young {:.2}, old {:.2}; correlation of ln model with ln measured over the 17: {:.2}",
            libm::exp(gm[0][k] / ny),
            libm::exp(gm[1][k] / no),
            pearson(&xs, &ys)
        );
    }
    // The glass share at which each age group's model / measured is 1 (linear in
    // the log of the ratio between the shares of the table).
    let need = |g: &[f64; 4], n: f64| -> f64 {
        let l: Vec<f64> = g.iter().map(|x| x / n).collect();
        for k in 1..4 {
            if l[k - 1] <= 0.0 && l[k] >= 0.0 {
                let (a, b) = (GLASS_PC[k - 1] as f64, GLASS_PC[k] as f64);
                return a + (b - a) * (0.0 - l[k - 1]) / (l[k] - l[k - 1]);
            }
        }
        f64::NAN
    };
    let (f_young, f_old) = (need(&gm[0], ny), need(&gm[1], no));
    println!("glass share at which the model matches the group: young {f_young:.0} %, old {f_old:.0} % (percent of the rock's mass)");
    // The soil is blind to a catchment's age and nearly to its climate at a
    // fixed glass share: the model's largest over smallest is under 1.25 at
    // every share, against the measured 3.3 (2.10 over 0.64).
    let o: Vec<f64> = ICELAND.iter().map(obs).collect();
    let spread_obs = o.iter().cloned().fold(0.0, f64::max) / o.iter().cloned().fold(f64::INFINITY, f64::min);
    assert!(spread_obs > 3.0, "{spread_obs}");
    for k in 0..GLASS_PC.len() {
        let m: Vec<f64> = rows.iter().map(|r| r[k].0).collect();
        let spread = m.iter().cloned().fold(0.0, f64::max) / m.iter().cloned().fold(f64::INFINITY, f64::min);
        assert!(spread < 1.25, "model spread {spread} at {} % glass", GLASS_PC[k]);
    }
    // The measured age effect (young over old, 1.5 in the base cations, 1.8 in
    // the TCDR) needs a glass share that falls with age: the shares above.
    assert!(f_young > f_old, "{f_young} {f_old}");
}

#[test]
fn the_book_closes_exactly_with_the_glass_weathered_in_the_soil() {
    // Glass in the slabs: a third glass, all glass, and a stack of glassy over
    // crystalline over glassy rock, at two climates and denudations; every
    // element before + drawn = after + solutes + residue (`assert_book`), and
    // what the soil does to the glass is in the residue's own glass.
    for (pc, e_myr, tc, q) in [(30u8, 25.0, 16.0, 1.6), (100, 40.0, 5.0, 0.3), (30, 80.0, 25.0, 4.0), (60, 10.0, 12.0, 0.8)] {
        let clim = climate(tc, q);
        let r = run(Rock::Glassy(pc), e_myr, &clim, &soil());
        let g_in: i64 = {
            let l = slab(Rock::Glassy(pc), e_myr * 1e-6 * EPOCH_YEARS * 1.2 + 1.0, AREA);
            l.glass.unwrap().el[El::Si as usize]
        };
        let eroded_si: i64 = r.d.eroded.iter().map(|l| l.glass.map_or(0, |g| g.el[El::Si as usize])).sum();
        // A mm glass dissolves in a soil within hundreds of years, so none of
        // the stripped rock's glass is left in the eroded rock; the 20 % of the
        // slab beyond the epoch's strip is untouched, in the stack.
        println!(
            "glass {pc}% E {e_myr} {tc} C {q} m/yr: glass Si in the slab {g_in:.3e}, in the eroded rock {eroded_si:.3e}, CO2 {:.3} 1e6 mol/km2/yr, cdf {:.3}",
            r.co2,
            r.d.cdf()
        );
        assert!(eroded_si < g_in);
        for l in &r.d.eroded {
            l.check().unwrap();
        }
    }
    // Coarse glass (65 mm clasts, 2^16 um) outlives its soil: some of it is
    // in the eroded rock, whole moles, a legal glass, and the book closes.
    let r = run(Rock::GlassyGrain(50, 16), 40.0, &climate(16.0, 1.6), &soil());
    let left: i64 = r.d.eroded.iter().map(|l| l.glass.map_or(0, |g| g.el[El::Si as usize])).sum();
    let all = slab(Rock::GlassyGrain(50, 16), 40e-6 * EPOCH_YEARS * 1.2 + 1.0, AREA).glass.unwrap().el[El::Si as usize];
    println!("65 mm glass at 40 m/Myr: {left:.3e} of the slab's {all:.3e} mol glass Si is in the eroded rock (the slab holds 20 % more than the epoch strips)");
    assert!(left > 0, "the coarse glass should survive in part");
    // Stacked rocks (the top is the last), strips across the layers.
    let mut st = vec![slab(Rock::Glassy(100), 300.0, AREA), basalt(30.0, AREA), slab(Rock::Glassy(40), 30.0, AREA)];
    let before = Book::of(&st).unwrap();
    let d = denude_at_rate(&mut st, AREA, EPOCH_YEARS, &climate(14.0, 1.0), 40e-6, None, &soil()).unwrap();
    assert_book(&before, &st, &d);
    assert!(d.soils >= 3, "{} soils", d.soils);
}

#[test]
fn a_glassy_slab_too_wet_for_one_ledger_is_cut_into_identical_soils() {
    // A land of 2e9 m2 (2000 km2) at 25 m/Myr: the soil's water over its
    // residence is far past the ledger's 2e18 mol, so the slab is run as K
    // identical soils and its moles, glass included, come back K times over,
    // the glass's ferric iron kept inside its iron in the part and the rest.
    let area = 2.0e9;
    let clim = climate(16.0, 1.6);
    let years = 4.0e5;
    let e = 25e-6;
    let mut st = vec![glassy_basalt(0.4, e * years * 1.1 + 1.0, area)];
    let g_in = st[0].glass.unwrap();
    let before = Book::of(&st).unwrap();
    let d = denude_at_rate(&mut st, area, years, &clim, e, None, &soil()).unwrap();
    assert_book(&before, &st, &d);
    let water_per_soil = clim.runoff_m_yr * (d.stripped_m * area / steady_soil_m(e)) * (d.residence_years.0) * 1.0e6 / weather::M_H2O;
    println!("{:.2e} mol of water in the whole slab's one soil, ledger limit 2e18; glass Si {:.3e}, CO2 {:.3e} mol", water_per_soil, g_in.el[El::Si as usize] as f64, d.co2_consumed_mol as f64);
    assert!(water_per_soil > 2.0e18, "the slab is not too wet for one ledger: {water_per_soil:.2e}");
    for l in &d.eroded {
        l.check().unwrap();
    }
}

// ---------------------------------------------------------------------------
// The denudation's response to runoff (erosion-climate.md)
// ---------------------------------------------------------------------------

/// The runoff exponents the sources allow, from `denude.rs`'s constants: the
/// label and m.
const RUNOFF_EXPS: [(&str, f64); 5] = [
    ("Riebe 0", RUNOFF_EXP_RIEBE),
    ("W&T 1/3", RUNOFF_EXP_WHIPPLE_TUCKER_LOW),
    ("W&T 1/2", RUNOFF_EXP_WHIPPLE_TUCKER_HIGH),
    ("Kauai .59", RUNOFF_EXP_FERRIER_KAUAI),
    ("Adams 1", RUNOFF_EXP_ADAMS),
];

fn with_m(m: f64) -> Settings {
    Settings { runoff_exponent: m, ..soil() }
}

/// `f` over `items` on a pool of worker threads (one per core at most), in order.
fn pool<T: Sync, R: Send>(items: &[T], f: impl Fn(&T) -> R + Sync) -> Vec<R> {
    use std::sync::atomic::{AtomicUsize, Ordering};
    use std::sync::Mutex;
    let next = AtomicUsize::new(0);
    let out: Mutex<Vec<Option<R>>> = Mutex::new((0..items.len()).map(|_| None).collect());
    let workers = std::thread::available_parallelism().map_or(4, |n| n.get()).min(items.len().max(1));
    std::thread::scope(|sc| {
        for _ in 0..workers {
            sc.spawn(|| loop {
                let i = next.fetch_add(1, Ordering::Relaxed);
                if i >= items.len() {
                    break;
                }
                let r = f(&items[i]);
                out.lock().unwrap()[i] = Some(r);
            });
        }
    });
    out.into_inner().unwrap().into_iter().map(|r| r.expect("a benchmark run")).collect()
}

/// A land of `relief_m` under a climate, its denudation from the relief law
/// and the runoff exponent of `set`.
fn run_relief(r: Rock, relief_m: f64, clim: &Climate, set: &Settings) -> Run {
    run_at(r, denudation_in_climate_m_yr(set, relief_m, clim.runoff_m_yr), EPOCH_YEARS, clim, set)
}

/// The mean local relief of the benchmarks that give the land's denudation
/// from relief and runoff, m.
// judgment: 63 m, seed 22's epoch-0 median relief (printed by
// `seed_22_basalt_land_at_its_climate`: 2149 land samples, median 63 m). No
// source gives the relief of Dessert's or Gislason's catchments, and the best
// over relief of the old benchmark is blind to the runoff exponent (a free
// relief reaches the best denudation whatever the factor), so one relief
// stands for all; the tests print the others (30 to 200 m).
const BENCH_RELIEF_M: f64 = 63.0;

/// The glass share the headline rows run, percent of the rock's mass: the
/// nearest of `GLASS_PC` to the realm's flow glass share (28 modal %, Baynton
/// basalt, `realm::Settings::flow_glass_share`).
const BENCH_GLASS_PC: u8 = 25;

/// The CO2 (1e6 mol/km2/yr) of every catchment of `rows` (T C, runoff mm/yr)
/// for a glass share, relief and erosion settings, and the denudation each
/// had, m/Myr.
fn co2_of(rows: &[(f64, f64)], pc: u8, relief_m: f64, set: &Settings) -> Vec<(f64, f64)> {
    pool(rows, |&(tc, ro)| {
        let r = run_relief(Rock::Glassy(pc), relief_m, &climate(tc, ro / 1000.0), set);
        (r.co2, r.d.e_m_yr * 1e6)
    })
}

/// A set of model values against measured ones.
struct Score {
    /// Model / measured inside Dessert's own law's scatter (0.67 to 2.21).
    inside: usize,
    /// Rows with no soil (a denudation of 88 m/Myr or more weathers nothing).
    bare: usize,
    /// Geometric mean of model / measured over the rows with a soil.
    geomean: f64,
    /// Correlation of ln model with ln measured over the rows with a soil.
    corr: f64,
    /// Rows.
    n: usize,
}

fn score(model: &[f64], measured: &[f64]) -> Score {
    let (mut inside, mut bare, mut lg) = (0, 0, 0.0);
    let (mut xs, mut ys) = (Vec::new(), Vec::new());
    for (&m, &o) in model.iter().zip(measured) {
        inside += (0.67..=2.21).contains(&(m / o)) as usize;
        if m <= 0.0 {
            bare += 1;
            continue;
        }
        lg += log(m / o);
        xs.push(log(o));
        ys.push(log(m));
    }
    let n = (model.len() - bare) as f64;
    Score { inside, bare, geomean: libm::exp(lg / n), corr: pearson(&xs, &ys), n: model.len() }
}

fn line(label: &str, s: &Score) {
    println!("  {label:11} in band {:2} of {}, bare {:2}, geomean (rows with a soil) {:5.2}, corr {:5.2}", s.inside, s.n, s.bare, s.geomean, s.corr);
}

#[test]
fn the_erosion_responds_to_runoff_by_the_sourced_exponents() {
    let base = Settings::default();
    // The default is Kauai's (basalt; secondary), the reference runoff is the
    // global mean, and nothing saturates or scales the background.
    assert_eq!(base.runoff_exponent, RUNOFF_EXP_FERRIER_KAUAI);
    assert_eq!(base.runoff_ref_m_yr, RUNOFF_REF_M_YR);
    assert!(base.runoff_sat_m_yr.is_infinite() && !base.runoff_scales_background);
    // The sourced exponents, from the sources' own arithmetic. Whipple &
    // Tucker 1999 Eqs (8b) and (10a) with c = 1 and b = 1/2: shear stress
    // K ~ k_q^(2a(1-b)/3), unit stream power K ~ k_q^(a(1-b)).
    let shear = |a: f64, b: f64| 2.0 * a * (1.0 - b) / 3.0;
    let power = |a: f64, b: f64| a * (1.0 - b);
    assert!((shear(1.0, 0.5) - RUNOFF_EXP_WHIPPLE_TUCKER_LOW).abs() < 1e-15);
    assert!((power(1.0, 0.5) - RUNOFF_EXP_WHIPPLE_TUCKER_HIGH).abs() < 1e-15);
    assert!((shear(1.5, 0.5) - RUNOFF_EXP_WHIPPLE_TUCKER_HIGH).abs() < 1e-15);
    // The sources' own checks: Perron 2017's Kauai law K ~ P^0.59 gives a
    // factor 5.7 between 0.5 and 9.5 m/yr (a linear law 19); Adams et al.'s
    // K = Klp R is linear (K at 0.72 and 5.9 m/yr: 1.6e-9 and 1.3e-8).
    let kauai = pow(9.5 / 0.5, RUNOFF_EXP_FERRIER_KAUAI);
    println!("Kauai K ratio 0.5 -> 9.5 m/yr at m 0.59: {kauai:.2} (erosion-climate.md 3.1: 5.7; linear 19)");
    assert!((kauai - 5.7).abs() < 0.05);
    let adams = |r: f64| 2.2e-9 * r;
    assert!((adams(0.72) / 1.6e-9 - 1.0).abs() < 0.02 && (adams(5.9) / 1.3e-8 - 1.0).abs() < 0.02);
    // The factor: 1 at the reference runoff and for m = 0, 10^m for ten times
    // the runoff, zero for none.
    for &(_, m) in RUNOFF_EXPS.iter() {
        let s = with_m(m);
        assert!((runoff_factor(&s, RUNOFF_REF_M_YR) - 1.0).abs() < 1e-15);
        assert!((runoff_factor(&s, 10.0 * RUNOFF_REF_M_YR) - pow(10.0, m)).abs() < 1e-12 * pow(10.0, m));
        assert_eq!(runoff_factor(&s, 0.0) == 0.0, m > 0.0);
        for relief in [0.0, 63.0, 300.0, 1400.0] {
            // At the reference runoff the law is the relief law, whatever m.
            assert_eq!(denudation_in_climate_m_yr(&s, relief, RUNOFF_REF_M_YR), denudation_m_yr(ReliefLaw::MontgomeryBrandon, relief));
            // The rise with runoff, and nothing for m = 0.
            let (dry, wet) = (denudation_in_climate_m_yr(&s, relief, 0.1), denudation_in_climate_m_yr(&s, relief, 2.0));
            assert!(if m > 0.0 && relief > 0.0 { wet > dry } else { wet == dry });
        }
        // The background is not scaled: a flat land erodes at E0 in any rain.
        assert_eq!(denudation_in_climate_m_yr(&s, 0.0, 3.0), 1e-3 * MB_E0_MM_YR);
        // Ahnert too (m = 0 is the relief law at any runoff).
        let a = Settings { law: ReliefLaw::Ahnert, ..s };
        assert_eq!(denudation_in_climate_m_yr(&a, 500.0, RUNOFF_REF_M_YR), denudation_m_yr(ReliefLaw::Ahnert, 500.0));
        assert!(denudation_in_climate_m_yr(&a, 500.0, 2.0) >= denudation_m_yr(ReliefLaw::Ahnert, 500.0));
    }
    // The saturation: nothing above it.
    let sat = Settings { runoff_sat_m_yr: RUNOFF_SAT_DIBIASE_M_YR, ..with_m(1.0) };
    assert_eq!(denudation_in_climate_m_yr(&sat, 100.0, 0.5), denudation_in_climate_m_yr(&sat, 100.0, 5.0));
    assert!(denudation_in_climate_m_yr(&sat, 100.0, 0.3) < denudation_in_climate_m_yr(&sat, 100.0, 0.5));
    // The whole-law variant scales the background as well.
    let whole = Settings { runoff_scales_background: true, ..with_m(1.0) };
    assert_eq!(denudation_in_climate_m_yr(&whole, 0.0, 1.0), 1e-3 * MB_E0_MM_YR * 4.0);
    // `denude` takes its runoff from the climate: the rate it reports is the law's.
    let clim = climate(16.0, 1.612);
    let d = denude(&mut vec![basalt(60.0, AREA)], AREA, 1.0e6, &clim, 150.0, None, &soil()).unwrap();
    assert_eq!(d.e_m_yr, denudation_in_climate_m_yr(&soil(), 150.0, 1.612));
    println!("E at 150 m relief, 1.612 m/yr: {:.1} m/Myr (relief law alone {:.1})", d.e_m_yr * 1e6, 1e6 * denudation_m_yr(ReliefLaw::MontgomeryBrandon, 150.0));
    // A bad exponent is refused.
    for bad in [-0.1, f64::NAN, f64::INFINITY] {
        let r = denude(&mut vec![basalt(60.0, AREA)], AREA, 1.0e6, &clim, 150.0, None, &with_m(bad));
        assert!(matches!(r, Err(DenudeError::Setting(_))), "{bad}");
    }
}

#[test]
fn dessert_2003_with_the_erosion_responding_to_runoff() {
    let rows: Vec<(f64, f64)> = DESSERT.iter().map(|d| (d.1, d.2)).collect();
    let obs: Vec<f64> = DESSERT.iter().map(|d| d.3).collect();
    println!("\nDessert 2003 Table 1, CO2 consumption: E = M&B's relief term x (R / {RUNOFF_REF_M_YR})^m + E0 at relief {BENCH_RELIEF_M} m (no best-over-E); in band = 0.67 to 2.21 of measured");
    let mut grid = Vec::new();
    for &(_, m) in RUNOFF_EXPS.iter() {
        for &pc in GLASS_PC.iter() {
            grid.push((m, pc));
        }
    }
    let res = pool(&grid, |&(m, pc)| co2_of(&rows, pc, BENCH_RELIEF_M, &with_m(m)));
    let mut head = Vec::new();
    for (k, &pc) in GLASS_PC.iter().enumerate() {
        println!("glass {pc} %:");
        for (mi, (lab, _)) in RUNOFF_EXPS.iter().enumerate() {
            let r = &res[mi * GLASS_PC.len() + k];
            let co2: Vec<f64> = r.iter().map(|x| x.0).collect();
            let sc = score(&co2, &obs);
            line(lab, &sc);
            for &c in &co2 {
                // The soil never gives more than the rock holds (the old
                // benchmark's bound: 2.0e6 mol/km2/yr is 88 m/Myr dissolved whole).
                assert!(c.is_finite() && (0.0..=2.2).contains(&c), "{lab} {pc} %: {c}");
            }
            if pc == BENCH_GLASS_PC {
                head.push((sc, r.clone()));
            }
        }
    }
    println!("\nper catchment at glass {BENCH_GLASS_PC} %: E m/Myr and model / measured, by m ({})", RUNOFF_EXPS.map(|x| x.0).join(", "));
    for (ci, d) in DESSERT.iter().enumerate() {
        print!("{:22} {:5.0} mm/yr", d.0, d.2);
        for (_, r) in &head {
            print!(" | {:5.1} {:5.2}{}", r[ci].1, r[ci].0 / d.3, if r[ci].0 <= 0.0 { "b" } else { " " });
        }
        println!();
    }
    // The relief is a free parameter: the default m at others (and m = 0).
    println!("\nrelief sensitivity at glass {BENCH_GLASS_PC} %, m = Kauai 0.59 (m = 0 in brackets):");
    for relief in [30.0, 63.0, 100.0, 150.0, 200.0] {
        let k = score(&co2_of(&rows, BENCH_GLASS_PC, relief, &soil()).iter().map(|x| x.0).collect::<Vec<_>>(), &obs);
        let z = score(&co2_of(&rows, BENCH_GLASS_PC, relief, &with_m(0.0)).iter().map(|x| x.0).collect::<Vec<_>>(), &obs);
        println!(
            "  {relief:4.0} m: in band {:2} (m 0: {:2}), bare {:2} ({:2}), geomean {:5.2} ({:5.2})",
            k.inside, z.inside, k.bare, z.bare, k.geomean, z.geomean
        );
    }
    // DiBiase & Whipple's saturation and the whole-law variant.
    println!("\nsaturation above {RUNOFF_SAT_DIBIASE_M_YR} m/yr, and the factor on the whole law (E0 too), glass {BENCH_GLASS_PC} %:");
    for (lab, m) in RUNOFF_EXPS {
        let sat = score(&co2_of(&rows, BENCH_GLASS_PC, BENCH_RELIEF_M, &Settings { runoff_sat_m_yr: RUNOFF_SAT_DIBIASE_M_YR, ..with_m(m) }).iter().map(|x| x.0).collect::<Vec<_>>(), &obs);
        let whole = score(&co2_of(&rows, BENCH_GLASS_PC, BENCH_RELIEF_M, &Settings { runoff_scales_background: true, ..with_m(m) }).iter().map(|x| x.0).collect::<Vec<_>>(), &obs);
        line(&format!("{lab} sat"), &sat);
        line(&format!("{lab} whole"), &whole);
    }
    // What holds (tripwires on the model as it stands, not source values):
    // the wetter-than-reference catchments get faster with m, the drier ones
    // slower; and the exponent of Kauai's basalt brings no fewer catchments
    // inside Dessert's scatter than the relief law alone.
    let zero = &head[0];
    for (mi, (sc, r)) in head.iter().enumerate().skip(1) {
        for (ci, d) in DESSERT.iter().enumerate() {
            let (e, e0) = (r[ci].1, zero.1[ci].1);
            assert!(if d.2 / 1000.0 > RUNOFF_REF_M_YR { e > e0 } else { e < e0 }, "{} at m {}", d.0, RUNOFF_EXPS[mi].1);
        }
        let _ = sc;
    }
    assert!(head[3].0.inside >= zero.0.inside, "{} vs {}", head[3].0.inside, zero.0.inside);
}

/// The land's CO2 at a runoff and temperature, 1e6 mol/km2/yr, and the
/// concentration the water carries, mol of HCO3- per m3 (the epoch's HCO3-
/// over the water that fell on the ground: runoff x area x years).
fn co2_and_conc(relief_m: f64, tc: f64, q: f64, set: &Settings) -> (f64, f64) {
    let r = run_relief(Rock::Glassy(BENCH_GLASS_PC), relief_m, &climate(tc, q), set);
    (r.co2, r.d.hco3_mol as f64 / (q * AREA * EPOCH_YEARS))
}

#[test]
fn the_runoff_temperature_and_concentration_laws_with_the_erosion_responding_to_runoff() {
    // Dessert: F proportional to runoff (elasticity 1) and to exp(0.0642 T)
    // (d ln F / dT 0.0553 to 0.0677). Godsey, Kirchner & Clow 2009: the
    // concentration goes as C ~ Q^b with b = -0.05 to -0.15 (so the flux as
    // Q^0.85 to 0.95); their slopes are within a catchment, over storms and
    // years, and the model's are across climates of one land, so the
    // comparison is of the exponent, not of the same experiment. The runoff
    // span is 0.25 to 1 m/yr (the reference runoff, and Hawaii's): above it the
    // wet land with a runoff-driven denudation passes 88 m/Myr and is bare
    // (the table's `bare`).
    let (q0, q1) = (RUNOFF_REF_M_YR, 1.0);
    let mut jobs = Vec::new();
    for mi in 0..RUNOFF_EXPS.len() {
        for v in 0..3 {
            for k in 0..4 {
                jobs.push((mi, v, k));
            }
        }
    }
    // v: 0 relief term, 1 the whole law, 2 saturated at 0.5 m/yr.
    let res = pool(&jobs, |&(mi, v, k)| {
        let m = RUNOFF_EXPS[mi].1;
        let set = match v {
            0 => with_m(m),
            1 => Settings { runoff_scales_background: true, ..with_m(m) },
            _ => Settings { runoff_sat_m_yr: RUNOFF_SAT_DIBIASE_M_YR, ..with_m(m) },
        };
        match k {
            0 => co2_and_conc(BENCH_RELIEF_M, 16.0, q0, &set),
            1 => co2_and_conc(BENCH_RELIEF_M, 16.0, q1, &set),
            2 => co2_and_conc(BENCH_RELIEF_M, 5.0, q1, &set),
            _ => co2_and_conc(BENCH_RELIEF_M, 25.0, q1, &set),
        }
    });
    let at = |mi: usize, v: usize, k: usize| res[(mi * 3 + v) * 4 + k];
    println!("\nrelief {BENCH_RELIEF_M} m, glass {BENCH_GLASS_PC} %: runoff elasticity {q0} -> {q1} m/yr at 16 C, d ln F/dT 5 -> 25 C at {q1} m/yr, concentration exponent b = d ln C / d ln Q (HCO3- over the water)");
    println!("Dessert: elasticity 1, d ln F/dT 0.0553 to 0.0677; Godsey: b -0.05 to -0.15");
    let mut el0 = f64::NAN;
    for (mi, (lab, _)) in RUNOFF_EXPS.iter().enumerate() {
        print!("{lab:10}");
        for (v, vl) in ["relief term", "whole law", "sat 0.5"].iter().enumerate() {
            let (a, b) = (at(mi, v, 0), at(mi, v, 1));
            let (t5, t25) = (at(mi, v, 2), at(mi, v, 3));
            if a.0 <= 0.0 || b.0 <= 0.0 || t5.0 <= 0.0 || t25.0 <= 0.0 {
                // A land past 88 m/Myr is bare (the soil-only weathering); only
                // the relief term at the benchmark relief must have a soil in
                // the whole span.
                assert!(v > 0, "{lab}: bare in the span");
                print!(" | {vl}: bare");
                continue;
            }
            let span = log(q1 / q0);
            let (el, b_cq) = (log(b.0 / a.0) / span, log(b.1 / a.1) / span);
            let dt = log(t25.0 / t5.0) / 20.0;
            print!(" | {vl}: el {el:6.3} dT {dt:6.4} b {b_cq:6.3}");
            // The concentration is the flux over the water: b = el - 1.
            assert!((b_cq - (el - 1.0)).abs() < 0.02, "{lab} {vl}: b {b_cq} el {el}");
            // The climate laws stay in the bounds of the benchmark above them:
            // an elasticity between 0 and 1, and a temperature exponent under
            // Dessert's top.
            assert!((0.0..=1.0).contains(&el) && (0.0..0.0677).contains(&dt), "{lab} {vl}: el {el} dT {dt}");
            if v == 0 {
                // An erosion that rises with runoff makes the land more
                // responsive to it than the relief law alone does (not
                // monotonic in m: near 88 m/Myr the soil thins and its
                // weathering turns kinetic-limited, so Adams's m = 1 is under
                // Kauai's).
                if mi == 0 {
                    el0 = el;
                } else {
                    assert!(el > el0, "{lab}: {el} under the relief law's {el0}");
                }
            }
        }
        println!();
    }
}

#[test]
fn gislason_1996_iceland_with_the_erosion_responding_to_runoff() {
    let obs = |c: &(&str, f64, f64, f64, f64, f64, f64, f64, f64)| -> f64 { c.4 / 22.990 + c.5 / 39.098 + 2.0 * c.6 / 40.078 + 2.0 * c.7 / 24.305 };
    let rows: Vec<(f64, f64)> = ICELAND.iter().map(|c| (c.3, c.1 * 31.557)).collect();
    let o: Vec<f64> = ICELAND.iter().map(obs).collect();
    let young: Vec<bool> = ICELAND.iter().map(|c| c.2 <= 1.0).collect();
    let q: Vec<f64> = ICELAND.iter().map(|c| log(c.1)).collect();
    let slope = |y: &[f64]| -> f64 {
        let n = y.len() as f64;
        let (mx, my) = (q.iter().sum::<f64>() / n, y.iter().sum::<f64>() / n);
        q.iter().zip(y).map(|(a, b)| (a - mx) * (b - my)).sum::<f64>() / q.iter().map(|a| (a - mx) * (a - mx)).sum::<f64>()
    };
    let lo: Vec<f64> = o.iter().map(|&x| log(x)).collect();
    println!(
        "\nGislason et al. 1996, SW Iceland, 17 catchments at {} to {} mm/yr and ~5 C: relief {BENCH_RELIEF_M} m, base-cation equivalents (1e6 mol/km2/yr); observed log-log slope on runoff {:.2}; band 0.67 to 2.21 reused from Dessert",
        rows.iter().map(|r| r.1).fold(f64::INFINITY, f64::min).round(),
        rows.iter().map(|r| r.1).fold(0.0, f64::max).round(),
        slope(&lo)
    );
    let mut grid = Vec::new();
    for &(_, m) in RUNOFF_EXPS.iter() {
        for &pc in GLASS_PC.iter() {
            grid.push((m, pc));
        }
    }
    let res = pool(&grid, |&(m, pc)| co2_of(&rows, pc, BENCH_RELIEF_M, &with_m(m)));
    for (k, &pc) in GLASS_PC.iter().enumerate() {
        println!("glass {pc} %:");
        for (mi, (lab, _)) in RUNOFF_EXPS.iter().enumerate() {
            let r = &res[mi * GLASS_PC.len() + k];
            let co2: Vec<f64> = r.iter().map(|x| x.0).collect();
            let sc = score(&co2, &o);
            let (mut gy, mut go, mut ny, mut no) = (0.0f64, 0.0f64, 0.0f64, 0.0f64);
            for (i, &c) in co2.iter().enumerate() {
                if c <= 0.0 {
                    continue;
                }
                if young[i] {
                    gy += log(c / o[i]);
                    ny += 1.0;
                } else {
                    go += log(c / o[i]);
                    no += 1.0;
                }
            }
            // The log-log slope of the model on runoff over the rows with a soil.
            let ys: Vec<f64> = co2.iter().map(|&c| if c > 0.0 { log(c) } else { f64::NAN }).collect();
            let (qq, yy): (Vec<f64>, Vec<f64>) = q.iter().zip(&ys).filter(|(_, y)| y.is_finite()).map(|(a, b)| (*a, *b)).unzip();
            let n = qq.len() as f64;
            let (mx, my) = (qq.iter().sum::<f64>() / n, yy.iter().sum::<f64>() / n);
            let sl = qq.iter().zip(&yy).map(|(a, b)| (a - mx) * (b - my)).sum::<f64>() / qq.iter().map(|a| (a - mx) * (a - mx)).sum::<f64>();
            line(lab, &sc);
            println!("              young {:5.2} (n {}), old {:5.2} (n {}), log-log slope on runoff {:5.2} (observed {:.2})", libm::exp(gy / ny.max(1.0)), ny, libm::exp(go / no.max(1.0)), no, sl, slope(&lo));
            for &c in &co2 {
                assert!(c.is_finite() && (0.0..=2.2).contains(&c), "{lab} {pc} %: {c}");
            }
        }
    }
}

// ---------------------------------------------------------------------------
// The weathering zone: Maher & Chamberlain below the soil (weathering-zone.md)
// ---------------------------------------------------------------------------

/// The zone on (everything else the default): Kauai's 18.3 m, M&C's tau = e^2.
fn with_zone() -> Settings {
    Settings { zone_m: ZONE_KAUAI_TYPICAL_M, ..Settings::default() }
}

/// The zone with another tau (1: Hakim et al. 2021 say Ibarra et al. 2016 use
/// it; the paper's own is e^2) or another Ceq (a sensitivity).
fn zone_with(tau: f64, ceq_scale: f64) -> Settings {
    Settings { zone_tau: tau, zone_ceq_scale: ceq_scale, ..with_zone() }
}

/// The M&C 2014 SI Table S1 state, in its own units (micromol/L, so Ceq 375
/// and Rn,max 1085 per fluid at their porosity): the zone's equation with their
/// numbers.
fn mc_state() -> ZoneState {
    ZoneState {
        ceq_eq_m3: 375.0,
        ph_deep: f64::NAN,
        rate_bulk_eq_m3_yr: 1085.0 * MC_PHI,
        rate_ref_bulk_eq_m3_yr: 1085.0 * MC_PHI,
        probe_share: 0.0,
    }
}

#[test]
fn the_zone_thickness_and_rempe_and_dietrich() {
    // The default is Kauai's: 60 ft (Patterson 1971 p. 4), 18.29 m, up to 125
    // ft, 38.1 m.
    assert!((ZONE_KAUAI_TYPICAL_M - 18.288).abs() < 1e-9 && (ZONE_KAUAI_MAX_M - 38.1).abs() < 1e-9);
    // The zone is off unless asked for; asked for, it is Kauai's.
    assert_eq!(Settings::default().zone_m, 0.0);
    assert_eq!(zone_thickness_m(&Settings::default(), None), 0.0);
    let set = with_zone();
    assert_eq!(set.zone_m, ZONE_KAUAI_TYPICAL_M);
    assert_eq!(zone_thickness_m(&set, None), ZONE_KAUAI_TYPICAL_M);
    // Never thicker than the relief (Eq. 4 is the surface less the water table).
    assert_eq!(zone_thickness_m(&set, Some(63.0)), ZONE_KAUAI_TYPICAL_M);
    assert_eq!(zone_thickness_m(&set, Some(10.0)), 10.0);
    assert_eq!(zone_thickness_m(&soil(), Some(63.0)), 0.0);
    // Rempe & Dietrich Eq. (4) at the divide is the soil surface above the
    // channel (Eq. 1) less the fresh bedrock's top (Eq. 3), Eq. (6) is Eq. (4)
    // over the incision: with a hillslope of 100 m, Co = 0.1 mm/yr and the
    // three observed ratios of the water table to the soil surface at the
    // divide (Zb0/Zs0 0.5 Rondonia, 0.72 Rivendell, 0.83 Coos Bay) the
    // residence time is "on the order of 10^5 to 10^6 years" (Fig. 2 text).
    let (co, l, rho, phi) = (1.0e-4, 100.0, 1.0, 0.05);
    let zs0 = 50.0;
    let d = rho * co * l * l / (2.0 * zs0);
    println!("\nRempe & Dietrich Eq. 4 at the divide of a 100 m hillslope, Co 0.1 mm/yr, Zs0 {zs0} m (D {d} m2/yr):");
    for ratio in [0.5, 0.72, 0.83] {
        let zb0 = ratio * zs0;
        let k = phi * co * l * l / (zb0 * zb0);
        let h0 = rempe_dietrich_h_m(rho, co, d, l, 0.0, phi, k);
        let tr = rempe_dietrich_residence_yr(rho, co, d, l, phi, k);
        println!("  Zb0/Zs0 {ratio}: K {k:.2e} m/yr ({:.1e} m/s), H0 {h0:.1} m, Tr0 {tr:.2e} yr", k / 3.15576e7);
        assert!((h0 - (zs0 - zb0)).abs() < 1e-9 * zs0);
        assert!((tr - h0 / co).abs() < 1e-9 * tr);
        // (0.83 gives 8.5e4: the order of 10^5)
        assert!((5.0e4..=1.0e6).contains(&tr), "{tr}");
        // At the channel the zone is nothing, at the divide the most.
        assert!(rempe_dietrich_h_m(rho, co, d, l, l, phi, k).abs() < 1e-9);
        assert!(rempe_dietrich_h_m(rho, co, d, l, 50.0, phi, k) < h0);
    }
    // The inputs the realm's column lacks (K and a drainable porosity) decide
    // the answer: the zone at Co = 25.8 m/Myr over 63 m of relief, for the
    // conductivities the source allows.
    println!("the zone under 63 m of relief at Co 25.8 m/Myr, hillslope 300 m, phi 0.05, by the bedrock's K:");
    let co = 25.8e-6;
    let l = 300.0;
    let d = co * l * l / (2.0 * 63.0);
    let mut hs = Vec::new();
    for k_s in [1.0e-13, 1.0e-12, 1.0e-11, 1.0e-10, 1.0e-9, 1.0e-8] {
        let h = rempe_dietrich_h_m(1.0, co, d, l, 0.0, 0.05, k_s * 3.15576e7);
        println!("  K {k_s:.0e} m/s: H0 {h:7.1} m");
        hs.push(h);
    }
    assert!(hs[0] < 0.0 && hs[5] > 55.0, "{hs:?}");
}

#[test]
fn the_zone_equation_reproduces_maher_and_chamberlains_worked_numbers() {
    // SI p. 8-9 and the paper: Ceq 375 umol/L, Rn,max 1085 umol/L/yr, so
    // Teq = Ceq / Rn,max = 0.346 yr; "a Dw of 0.3 (global maximum) requires an
    // L phi of 0.1 m for Ts < 1 kyr"; Dw 0.03 at "L phi 0.1 m and Ts of
    // 100,000 years"; Dw 0.003 (about the global minimum) at Ts 1 Myr; m keff
    // A 8.5e-5 g/g/yr.
    let st = mc_state();
    let set = Settings::default();
    println!("\nMaher & Chamberlain 2014, their numbers through `zone_flux` (L phi 0.1 m, T 15 C):");
    assert!((375.0f64 / 1085.0 - 0.346).abs() < 5e-4, "Teq");
    let l = 0.1 / MC_PHI;
    let mut dw = Vec::new();
    for (ts, paper) in [(100.0, 0.3), (1.0e5, 0.03), (1.0e6, 0.003)] {
        let f = zone_flux(&st, 1.0, l / ts, l, &set);
        println!("  Ts {ts:8.0} yr: fw {:.4}, Dw {:.4} m/yr (paper {paper})", f.fw, f.dw_m_yr);
        assert!((f.fw - 1.0 / (1.0 + 8.5e-5 * ts)).abs() < 1e-12);
        dw.push(f.dw_m_yr);
    }
    assert!((dw[0] - 0.3).abs() / 0.3 < 0.05, "Ts 100 yr: {}", dw[0]);
    // Their 0.3 is Dw at fw = 1: L phi Rn,max / Ceq = 0.1 x 1085 / 375 = 0.289.
    assert!((zone_flux(&st, 1.0, 1.0e6 * l, l, &set).dw_m_yr - 0.2893).abs() < 1e-3);
    assert!((dw[1] - 0.03).abs() / 0.03 < 0.03, "Ts 100 kyr: {}", dw[1]);
    assert!((dw[2] - 0.003).abs() / 0.003 < 0.2, "Ts 1 Myr: {}", dw[2]);
    // Eq. (3): C = Ceq x / (1 + x), x = tau Dw / q; the flux W = C q; the
    // slope of ln C on ln q is -1 / (1 + x) (derived, erosion-climate.md 4.1).
    for (e_m_yr, q) in [(l / 1.0e3, 0.4), (l / 1.0e5, 1.0), (l / 1.0e6, 0.25)] {
        let f = zone_flux(&st, q, e_m_yr, l, &set);
        let x = MAHER_TAU * f.dw_m_yr / q;
        assert!((f.x - x).abs() < 1e-12 * x && (f.c_eq_m3 - 375.0 * x / (1.0 + x)).abs() < 1e-9);
        let h = 1e-5;
        let c = |q: f64| zone_flux(&st, q, e_m_yr, l, &set).c_eq_m3;
        let fd = (log(c(q * (1.0 + h))) - log(c(q * (1.0 - h)))) / (log(1.0 + h) - log(1.0 - h));
        assert!((fd - f.slope).abs() < 1e-6, "slope {fd} vs {}", f.slope);
        assert!(f.c_eq_m3 < 375.0 && f.slope < 0.0 && f.slope > -1.0);
    }
    // erosion-climate.md 4.1 (script): Dw 0.3 at q = 0.25, 0.4, 1, 4 m/yr gives
    // slopes -0.10, -0.15, -0.31, -0.64 and flux exponents 0.90, 0.85, 0.69, 0.36;
    // Dw 0.03 at 0.25, 0.4, 1: -0.53, -0.64, -0.82; Dw 0.01 at 0.4: -0.84.
    let slope_at = |dw: f64, q: f64| {
        let e = l / (0.1 * 1085.0 / 375.0 / dw - 0.0); // not used: Dw is set through Ts below
        let _ = e;
        let ts = (0.1 * 1085.0 / 375.0 / dw - 1.0) / 8.5e-5;
        zone_flux(&st, q, l / ts, l, &set).slope
    };
    for (dw, q, want) in [(0.3, 0.25, -0.10), (0.3, 0.4, -0.15), (0.3, 1.0, -0.31), (0.3, 4.0, -0.64), (0.03, 0.25, -0.53), (0.03, 0.4, -0.64), (0.03, 1.0, -0.82), (0.01, 0.4, -0.84)] {
        let got = slope_at(dw, q);
        println!("  Dw {dw} at q {q}: d ln C / d ln q {got:.2} (notes {want})");
        assert!((got - want).abs() < 0.02, "Dw {dw} q {q}: {got} vs {want}");
    }
    // SI S6: the change of the flux per degree is the elasticity x/(1+x) times
    // the runoff's own (6.8 %/C at the high latitudes, 3.2 % the lower bound);
    // the paper prints mountains (Dw 0.3) 5 to 2 %/C, the global average (0.03)
    // 1.2 to 0.7, cratons (0.01) 0.48 to 0.3.
    println!("flux change per degree at 1 m/yr, from the elasticity x/(1+x) x (6.8, 3.2 %/C): paper's range in brackets");
    for (dwv, hi, lo) in [(0.3, 5.0, 2.0), (0.03, 1.2, 0.7), (0.01, 0.48, 0.3)] {
        let el = 1.0 + slope_at(dwv, 1.0);
        println!("  Dw {dwv}: {:.2} to {:.2} %/C ({lo} to {hi})", el * 3.2, el * 6.8);
        assert!((el * 6.8 - hi).abs() / hi < 0.1, "Dw {dwv}: {}", el * 6.8);
    }
    // Godsey et al. 2009 Fig. 2 (read by eye, +/- 0.05, weathering-zone.md 4.1):
    // the Hawaiian basalt slopes (Honolii Ca -0.55 at 3.77 m/yr, Kahakuloa Ca
    // -0.44 at 1.97) need x = 0.82 and 1.27, Dw = x q / tau = 0.42 and 0.34 m/yr.
    for (b, q) in [(-0.55, 3.77), (-0.44, 1.97)] {
        let x = -1.0 / b - 1.0;
        println!("  Godsey Hawaiian basalt slope {b} at {q} m/yr: x {x:.2}, Dw {:.2} m/yr", x * q / MAHER_TAU);
    }
}

#[test]
fn the_zone_numbers_are_the_kinetic_columns() {
    // Ceq and Rn,max of the Kilauea norm from the DEEP column, and how they
    // depend on what the module doc says they are made from.
    let rock = basalt(10.0, AREA);
    let set = Settings::default();
    println!("\nthe zone's numbers for crystalline Kilauea basalt: Ceq (a column of 10 yr of pore-water residence), Rn,max (0.5 mm in 10 m/yr, rain-fed)");
    println!("{:>5} {:>8} | {:>9} {:>6} | {:>10} {:>10} {:>9} {:>8}", "T C", "pCO2 atm", "Ceq eq/m3", "pH", "R eq/m3/yr", "R(15C)", "probe/Ceq", "ms");
    let mut by_t = Vec::new();
    for &(tc, p) in &[(5.0, 1.0e-2), (13.5, 3.16e-4), (13.5, 1.0e-2), (16.0, 1.0e-2), (25.0, 1.0e-2)] {
        let t = Instant::now();
        let key = ZoneKey::of(&rock, 273.15 + tc, p, &set).unwrap();
        let st = zone_state_of(&key, &set).unwrap().expect("a basalt gives cations");
        println!(
            "{tc:5.1} {p:8.1e} | {:9.2} {:6.2} | {:10.3} {:10.3} {:9.1e} {:8.0}",
            st.ceq_eq_m3,
            st.ph_deep,
            st.rate_bulk_eq_m3_yr,
            st.rate_ref_bulk_eq_m3_yr,
            st.probe_share,
            t.elapsed().as_secs_f64() * 1e3
        );
        // The probe's water is far from saturation (the rate is a far-from-
        // equilibrium rate) and the column's is the saturated one.
        assert!(st.probe_share < 1e-3, "the probe's water is {} of Ceq", st.probe_share);
        assert!(st.ceq_eq_m3 > 1.0 && st.rate_bulk_eq_m3_yr > 0.0);
        if p == 1.0e-2 {
            by_t.push((tc, st));
        }
    }
    // Rn,max rises with temperature (every rate does); the same key gives the
    // same numbers (the cache's premise).
    let r: Vec<f64> = by_t.iter().map(|x| x.1.rate_bulk_eq_m3_yr).collect();
    assert!(r.windows(2).all(|w| w[1] > w[0]), "{r:?}");
    let key = ZoneKey::of(&rock, 273.15 + 16.0, 1.0e-2, &set).unwrap();
    assert_eq!(zone_state_of(&key, &set).unwrap(), zone_state_of(&key, &set).unwrap());
    // The same rock at another scale has the same key.
    assert_eq!(Some(key.clone()), ZoneKey::of(&basalt(77.0, 3.0 * AREA), 273.15 + 16.0, 1.0e-2, &set));
    // The effective activation energy of Rn,max over 5 to 25 C against M&C's
    // 38 kJ/mol (feldspars): the zone scales m keff A with Rn,max, not with 38.
    let (t1, t2) = (273.15 + 5.0, 273.15 + 25.0);
    let ea = 8.314462618 * log(r[3] / r[0]) / (1.0 / t1 - 1.0 / t2);
    println!("Rn,max 5 -> 25 C: x{:.1}, effective Ea {:.0} kJ/mol (Maher & Chamberlain: {} kJ/mol, the feldspars' keff)", r[3] / r[0], ea / 1e3, MC_EA_J_MOL / 1e3);
    // Ceq with the reference column's residence time: the DEEP column has no
    // limit (its water keeps gaining solute, pH 11 to 12, as the carbon is
    // spent and hydroxide carries the alkalinity), only a shoulder of 3 to 4.5
    // eq/m3 at 3 to 10 yr. The zone's Ceq is the 10 yr one (`CEQ_RESIDENCE_YR`).
    println!("Ceq by the residence time of the reference column, 16 C, 1 % CO2 (no thermodynamic limit: the shoulder is at 3 to 10 yr):");
    let mut ceq = Vec::new();
    for yrs in [1.0, 3.0, 10.0, 30.0, 100.0] {
        let s = Settings { zone_ceq_residence_yr: yrs, ..Settings::default() };
        let k = ZoneKey::of(&rock, 273.15 + 16.0, 1.0e-2, &s).unwrap();
        let st = zone_state_of(&k, &s).unwrap().unwrap();
        println!("  {yrs:5.0} yr: {:6.2} eq/m3, pH {:.2}", st.ceq_eq_m3, st.ph_deep);
        ceq.push(st.ceq_eq_m3);
    }
    assert!(ceq.windows(2).all(|w| w[1] > w[0]));
    assert!(ceq[2] / ceq[1] < 1.6 && ceq[3] / ceq[2] > 1.5, "{ceq:?}");
    let c: Vec<f64> = by_t.iter().map(|x| x.1.ceq_eq_m3).collect();
    println!(
        "Ceq 5 -> 25 C: x{:.2} (Maher & Chamberlain: about flat). Basalt rivers carry 0.2 to 0.7 meq/L (weather.rs), M&C's global maximum is 0.375 mmol/L SiO2: this Ceq is {:.0} to {:.0} times the rivers'",
        c[3] / c[0],
        c[0] / 0.7,
        c[3] / 0.2
    );
}

#[test]
fn the_rn_max_probe_is_the_limit_of_a_thin_layer_in_fast_water() {
    // A thicker layer, or slower water, loads its water and raises its pH, and
    // the acid-promoted rates fall: the rate per volume depends on the probe;
    // the far-from-equilibrium Rn,max is its limit.
    use crate::world::chem::weather::{weather_column_with, ColumnModel};
    let rock = basalt(10.0, AREA);
    let (tc, p) = (16.0, 1.0e-2);
    let key = ZoneKey::of(&rock, 273.15 + tc, p, &Settings::default()).unwrap();
    println!("\nprobe layer rate, 16 C 1 % CO2, eq per m3 of rock per year, by thickness and runoff (under 4 m of inert spacer):");
    let spacer = probe_layer(&[(Phase::Goethite, 1.0)], key.pm, key.grain, 4.0).unwrap();
    let rate = |tp: f64, q: f64| -> f64 {
        let mut ls = vec![spacer.clone(), probe_layer(&key.shares(), key.pm, key.grain, tp).unwrap()];
        let st = Setting { t_k: 273.15 + tc, runoff_m_per_yr: q, p_co2_atm: p, area_m2: 1.0e6, dt_years: 200.0 };
        let ex = weather_column_with(&mut ls, feed(&st, 200.0), &st, 200.0, &ColumnModel::DEEP);
        ex.profile[1].cations_eq_kg * 1000.0 * q / tp
    };
    let r_probe = rate(5.0e-4, 10.0);
    for tp in [2.5e-4, 5.0e-4, 2.0e-3, 0.05, 0.5, 4.0] {
        print!("  {tp:7.4} m:");
        for q in [1.0, 10.0, 100.0] {
            print!(" {:7.3} ({q} m/yr)", rate(tp, q));
        }
        println!();
    }
    // Half the thickness, or ten times the water, changes the probe's rate by
    // under a tenth; a metre of layer at 1 m/yr is far below it.
    assert!((rate(2.5e-4, 10.0) / r_probe - 1.0).abs() < 0.1);
    assert!((rate(5.0e-4, 100.0) / r_probe - 1.0).abs() < 0.1);
    assert!(rate(0.5, 1.0) < 0.5 * r_probe);
}

#[test]
fn the_book_closes_exactly_with_the_weathering_zone() {
    // The zone's reactions are the ledger's, so every element of the book
    // closes (`run_at` checks it, `assert_book` here again for stacks), the
    // glass is the soil's and not the zone's, and the zone's cations are what
    // the run says they are.
    // (A rock of glass alone has no crystalline phase: no zone, the soil's
    // glass as it was.)
    println!("\nthe zone on four rocks: E m/Myr, T C, q m/yr | zone target eq, delivered eq (1e6 /km2/yr), x, fw, CO2 total and zone's");
    for (r, tc, q, e_myr) in [(Rock::Basalt, 16.0, 1.6, 25.0), (Rock::Glassy(30), 5.0, 0.3, 40.0), (Rock::Granodiorite, 20.0, 0.8, 15.0), (Rock::Glassy(60), 25.0, 4.0, 40.0)] {
        let x = run(r, e_myr, &climate(tc, q), &with_zone());
        let z = x.d.zone.expect("a zone ran");
        let km2yr = KM2 * EPOCH_YEARS * 1.0e6;
        println!(
            "  {e_myr:4.0} {tc:5.1} {q:4.1} | {:7.3} {:7.3} x {:6.3} fw {:.4} | {:6.3} {:6.3}",
            x.d.zone_target_eq / km2yr,
            x.d.zone_eq / km2yr,
            z.x,
            z.fw,
            x.co2,
            x.d.zone_co2_mol as f64 / km2yr
        );
        assert!(x.d.zone_runs >= 1 && x.d.zone_target_eq > 0.0 && x.d.zone_eq > 0.0);
        // The run stops at the equation's amount (within its 2 % and one
        // step's overshoot at the shortest step), or falls short of it.
        assert!(x.d.zone_eq <= 1.25 * x.d.zone_target_eq, "{} over {}", x.d.zone_eq, x.d.zone_target_eq);
        assert!(x.d.zone_co2_mol > 0 && x.d.zone_co2_mol <= x.d.co2_consumed_mol);
        for l in &x.d.eroded {
            l.check().unwrap();
        }
    }
    // Stacked rocks, the top last: the zone is run on every slab.
    let mut st = vec![slab(Rock::Glassy(100), 300.0, AREA), basalt(30.0, AREA), slab(Rock::Glassy(40), 30.0, AREA)];
    let before = Book::of(&st).unwrap();
    let d = denude_at_rate(&mut st, AREA, EPOCH_YEARS, &climate(14.0, 1.0), 40e-6, None, &with_zone()).unwrap();
    assert_book(&before, &st, &d);
    assert!(d.zone_runs >= 2, "{} zone runs", d.zone_runs);
    // No zone: where there is no soil (a land past 88 m/Myr is bare), where
    // there is no water, where the setting is 0, and in a dry cut (the realm's
    // cut of a window). A land frozen all year has the zone of its sliver of
    // unfrozen water (it had none: the cliff).
    let e_bare = 120.0;
    let bare = run(Rock::Basalt, e_bare, &climate(16.0, 1.6), &with_zone());
    assert!(bare.d.zone.is_none() && bare.d.zone_runs == 0 && bare.d.solute_moles.iter().all(|&n| n == 0));
    for clim in [Climate::steady(285.0, 0.0, 1e-2), Climate::steady(0.0, 0.0, 0.0)] {
        let mut s2 = vec![basalt(100.0, AREA)];
        let d = denude_at_rate(&mut s2, AREA, 1.0e6, &clim, 25e-6, None, &with_zone()).unwrap();
        assert!(d.zone.is_none() && d.zone_runs == 0 && d.steps == 0);
    }
    {
        let (mut frozen, mut warm) = (vec![basalt(100.0, AREA)], vec![basalt(100.0, AREA)]);
        let (bf, bw) = (Book::of(&frozen).unwrap(), Book::of(&warm).unwrap());
        let df = denude_at_rate(&mut frozen, AREA, 1.0e6, &Climate::steady(250.0, 1.0, 1e-2), 25e-6, None, &with_zone()).unwrap();
        let dw = denude_at_rate(&mut warm, AREA, 1.0e6, &Climate::steady(285.0, 1.0, 1e-2), 25e-6, None, &with_zone()).unwrap();
        assert_book(&bf, &frozen, &df);
        assert_book(&bw, &warm, &dw);
        println!("zone, frozen all year (250 K) {} mol CO2 against warm (285 K) {}", df.zone_co2_mol, dw.zone_co2_mol);
        assert!(df.zone.is_some() && df.zone_runs >= 1 && df.zone_co2_mol > 0 && df.zone_co2_mol * 20 < dw.zone_co2_mol);
    }
    let off = run(Rock::Glassy(25), 25.0, &climate(16.0, 1.6), &soil());
    assert!(off.d.zone.is_none() && off.d.zone_runs == 0);
    // The relief bounds the zone (`denude` knows it; `denude_at_rate` does not).
    let clim = climate(16.0, 0.5);
    let d10 = denude(&mut vec![basalt(900.0, AREA)], AREA, 1.0e6, &clim, 10.0, None, &with_zone()).unwrap();
    let d63 = denude(&mut vec![basalt(900.0, AREA)], AREA, 1.0e6, &clim, 63.0, None, &with_zone()).unwrap();
    println!("zone thickness at 10 m of relief {:.1} m, at 63 m {:.1} m", d10.zone.unwrap().l_m, d63.zone.unwrap().l_m);
    assert_eq!(d10.zone.unwrap().l_m, 10.0);
    assert_eq!(d63.zone.unwrap().l_m, ZONE_KAUAI_TYPICAL_M);
    // Settings the zone cannot run under are refused.
    for bad in [
        Settings { zone_tau: 0.0, ..with_zone() },
        Settings { zone_ceq_scale: -1.0, ..with_zone() },
        Settings { zone_max_step_share: 0.0, ..with_zone() },
        Settings { zone_ceq_residence_yr: 0.0, ..with_zone() },
        Settings { zone_m: f64::NAN, ..with_zone() },
    ] {
        let r = denude_at_rate(&mut vec![basalt(60.0, AREA)], AREA, 1.0e6, &clim, 25e-6, None, &bad);
        assert!(matches!(r, Err(DenudeError::Setting(_))));
    }
}

#[test]
fn a_zone_slab_too_wet_for_one_ledger_is_cut_into_identical_zones() {
    // As the soil's: 2000 km2 at 25 m/Myr, the zone's water over the rock's
    // residence in it (q x the slab's ground-years) far past the ledger's 2e18
    // mol, so the slab is run as K identical zones and its moles come back K
    // times over; the book closes.
    let area = 2.0e9;
    let clim = climate(16.0, 1.6);
    let (years, e) = (4.0e5, 25e-6);
    let mut st = vec![glassy_basalt(0.4, e * years * 1.1 + 1.0, area)];
    let before = Book::of(&st).unwrap();
    let d = denude_at_rate(&mut st, area, years, &clim, e, None, &with_zone()).unwrap();
    assert_book(&before, &st, &d);
    let water_per_zone = clim.runoff_m_yr * d.stripped_m * area / e * 1.0e6 / weather::M_H2O;
    println!("{water_per_zone:.2e} mol of water in the slab's one zone (ledger limit 2e18); zone target {:.3e} eq, delivered {:.3e}", d.zone_target_eq, d.zone_eq);
    assert!(water_per_zone > 2.0e18);
    assert!(d.zone_runs == 1 && d.zone_eq > 0.0);
    // Per km2 and year the cut slab gives what a single-ledger land does.
    let small = run_at(Rock::Glassy(40), e, years, &clim, &with_zone());
    let per = |d: &Denuded, a: f64| d.zone_eq / (a / 1e6) / years;
    println!("zone eq per km2 and year: 2000 km2 {:.4e}, 1 km2 {:.4e}", per(&d, area), per(&small.d, AREA));
    assert!((per(&d, area) / per(&small.d, AREA) - 1.0).abs() < 0.05);
}

#[test]
fn the_zone_run_converges_with_its_step() {
    // The zone's amount is the equation's; the steps only walk the rock down
    // the reaction path to it. 5 %, 10 % and 25 % of a phase per step, seed
    // 22's climate and relief, crystalline basalt.
    let clim = Climate::steady(273.15 + 13.51, 0.3, 3.16e-4);
    println!("\nthe zone's step share (and the soil's, 5 %), seed 22's land, E {:.1} m/Myr:", 1e6 * denudation_in_climate_m_yr(&with_zone(), 63.0, 0.3));
    println!("{:>6} | {:>10} {:>10} {:>10} | {:>6} {:>6}", "share", "zone eq", "CO2", "W t/km2/yr", "steps", "s");
    let mut co2 = Vec::new();
    for share in [0.05, 0.10, 0.25] {
        let set = Settings { zone_max_step_share: share, ..with_zone() };
        let t = Instant::now();
        let d = denude(&mut vec![basalt(900.0, AREA)], AREA, 2.0e6, &clim, 63.0, None, &set).unwrap();
        println!(
            "{share:6.2} | {:10.3e} {:10.3e} {:10.2} | {:6} {:6.2}",
            d.zone_eq / KM2 / 2.0e6,
            d.co2_consumed_mol as f64 / KM2 / 2.0e6,
            d.dissolved_rock_t() / KM2 / 2.0e6,
            d.steps,
            t.elapsed().as_secs_f64()
        );
        co2.push(d.co2_consumed_mol as f64);
    }
    assert!((co2[2] / co2[0] - 1.0).abs() < 0.1 && (co2[1] / co2[0] - 1.0).abs() < 0.06, "{co2:?}");
}

// ---------------------------------------------------------------------------
// Before and after the zone: the benchmarks of the soil, rerun
// ---------------------------------------------------------------------------

/// One land's numbers for a benchmark row.
#[derive(Clone, Copy, Default)]
struct Row {
    /// CO2 consumed, 1e6 mol/km2/yr, and E, m/Myr.
    co2: f64,
    e_myr: f64,
    /// HCO3- over the water that fell, mol/m3.
    conc: f64,
    /// The zone's CO2, its target and delivery (cation eq, 1e6 /km2/yr), and
    /// the equation's x of the last slab.
    zone_co2: f64,
    target: f64,
    got: f64,
    x: f64,
    /// The share of the stripped rock's base cations (Na + K + 2 Ca + 2 Mg)
    /// that left in solution.
    cat_share: f64,
}

/// A land of `relief_m` (E from the relief law and the runoff exponent of
/// `set`) or of `e_m_yr` (given), at a climate, as a `Row`.
fn row_of(pc: u8, relief_or_e: Result<f64, f64>, tc: f64, q: f64, set: &Settings) -> Row {
    let clim = climate(tc, q);
    let r = match relief_or_e {
        Ok(relief) => run_relief(Rock::Glassy(pc), relief, &clim, set),
        Err(e_myr) => run_at(Rock::Glassy(pc), e_myr * 1e-6, EPOCH_YEARS, &clim, set),
    };
    let km2yr = KM2 * EPOCH_YEARS * 1.0e6;
    let z = r.d.zone;
    let eq = |v: &[i128; N_EL]| (v[El::Na as usize] + v[El::K as usize] + 2 * (v[El::Ca as usize] + v[El::Mg as usize])) as f64;
    let (dissolved, kept) = (eq(&r.d.solute_moles), eq(&r.d.residue_moles));
    Row {
        co2: r.co2,
        e_myr: r.d.e_m_yr * 1e6,
        conc: r.d.hco3_mol as f64 / (q * AREA * EPOCH_YEARS),
        zone_co2: r.d.zone_co2_mol as f64 / km2yr,
        target: r.d.zone_target_eq / km2yr,
        got: r.d.zone_eq / km2yr,
        x: z.map_or(0.0, |z| z.x),
        cat_share: if dissolved + kept > 0.0 { dissolved / (dissolved + kept) } else { 0.0 },
    }
}

/// The soil alone, the zone as it is, the zone with M&C's tau of Ibarra et al.
/// (1), and the zone with a lower Ceq (a sensitivity: how low it would have to
/// be): the settings the benchmarks compare, by label.
fn zone_variants() -> Vec<(&'static str, Settings)> {
    vec![
        ("soil only", soil()),
        ("zone (e^2)", with_zone()),
        ("zone tau 1", zone_with(1.0, 1.0)),
        ("zone Ceq/4", zone_with(MAHER_TAU, 0.25)),
        ("zone Ceq/10", zone_with(MAHER_TAU, 0.1)),
    ]
}

/// Log-log slope by least squares.
fn loglog_slope(x: &[f64], y: &[f64]) -> f64 {
    let (lx, ly): (Vec<f64>, Vec<f64>) = x.iter().zip(y).filter(|(_, b)| **b > 0.0).map(|(a, b)| (log(*a), log(*b))).unzip();
    let n = lx.len() as f64;
    let (mx, my) = (lx.iter().sum::<f64>() / n, ly.iter().sum::<f64>() / n);
    lx.iter().zip(&ly).map(|(a, b)| (a - mx) * (b - my)).sum::<f64>() / lx.iter().map(|a| (a - mx) * (a - mx)).sum::<f64>()
}

#[test]
fn seed_22_basalt_land_before_and_after_the_zone() {
    // Seed 22's land (`seed_22_basalt_land_at_its_climate`): 13.51 C, 316 ppm
    // CO2 in the soil air (the realm's `soil_excess_atm` is 0), the Mild sky's
    // 0.3 m/yr, median relief 63 m, 2 Myr, crystalline Kilauea basalt (the
    // old test's rock) and with 25 % glass (the realm's flow, nearest of the
    // benchmark's shares).
    use crate::world::chem::realm::Settings as RealmSettings;
    use crate::world::cosmos::{Cosmos, Disc};
    let rs = RealmSettings::default();
    let th = Thermostat::of_cosmos(&Cosmos::of_with(22, Disc::Sossi2022));
    let q = rs.runoff_m_per_yr[2];
    let clim = Climate::of_thermostat(&th, q, rs.soil_excess_atm);
    println!("\nseed 22: {:.2} C, {:.0} ppm, runoff {q} m/yr, relief 63 m, {:.0e} yr", th.surface_k() - 273.15, clim.p_co2_atm * 1e6, rs.epoch_years);
    println!(
        "{:22} {:>6} | {:>6} {:>8} {:>10} {:>6} | {:>10} {:>10} {:>10} | {:>5} {:>6} {:>6} {:>6}",
        "", "E", "soil h", "W t/km2", "CO2 mol/km2", "CDF", "zone CO2", "zone eq", "target", "x", "C/Ceq", "steps", "s"
    );
    let mut res = Vec::new();
    for (rock, rl) in [(Rock::Basalt, "crystalline"), (Rock::Glassy(25), "25 % glass")] {
        for (lab, set) in zone_variants().into_iter().take(3) {
            let mut st = vec![slab(rock, 900.0, AREA)];
            let before = Book::of(&st).unwrap();
            let t = Instant::now();
            let d = denude(&mut st, AREA, rs.epoch_years, &clim, 63.0, None, &set).unwrap();
            assert_book(&before, &st, &d);
            let (zx, zc) = d.zone.map_or((0.0, 0.0), |z| (z.x, z.c_eq_m3 / z.ceq_eq_m3));
            println!(
                "{:11} {:11} {:6.1} | {:6.2} {:8.2} {:10.3e} {:6.3} | {:10.3e} {:10.3e} {:10.3e} | {:5.2} {:6.3} {:6} {:6.1}",
                rl,
                lab,
                d.e_m_yr * 1e6,
                d.soil_end_m,
                d.dissolved_rock_t() / KM2 / rs.epoch_years,
                d.co2_consumed_mol as f64 / KM2 / rs.epoch_years,
                d.cdf(),
                d.zone_co2_mol as f64 / KM2 / rs.epoch_years,
                d.zone_eq / KM2 / rs.epoch_years,
                d.zone_target_eq / KM2 / rs.epoch_years,
                zx,
                zc,
                d.steps,
                t.elapsed().as_secs_f64()
            );
            res.push((rock == Rock::Basalt, lab, d.dissolved_rock_t() / KM2 / rs.epoch_years, d.co2_consumed_mol as f64 / KM2 / rs.epoch_years));
            // Dixon's volcanic river dissolved load: max 500 t/km2/yr.
            assert!(res.last().unwrap().2 <= 500.0);
        }
    }
    // Dessert's law for this climate (law 0.23e6), for scale.
    println!("Dessert's law at {q} m/yr, {:.1} C: {:.3e} mol/km2/yr", th.surface_k() - 273.15, dessert_co2_mol_km2_yr(q * 1000.0, th.surface_k() - 273.15));
    // The soil-only number is the old test's (crystalline: 15.2 t, 3.06e5).
    assert!((res[0].3 / 3.063e5 - 1.0).abs() < 0.06, "{}", res[0].3);
}

#[test]
fn the_concentration_discharge_slope_before_and_after_the_zone() {
    // Godsey et al. 2009: C ~ Q^b, b = -0.05 to -0.15 across the 59 US
    // benchmark catchments; the two Hawaiian basalt streams (Honolii, 377
    // cm/yr; Kahakuloa, 197) are the steepest of the 59, b about -0.4 to
    // -0.57 for Ca, Mg and Si, READ BY EYE from their Fig. 2 (+/- 0.05;
    // weathering-zone.md 4.1: FLAG). Their slopes are within one catchment
    // (the same rock, relief and soil, over storms and years): here the land
    // is fixed (E given; 25 % glass, 16 C) and the runoff is varied 0.25 to 1
    // m/yr; and, as the old benchmark, the land's E from the relief law with
    // the runoff exponent (the climate's own response). The concentration is
    // the epoch's HCO3- over the water that fell on the ground (= the base
    // cations' and the CO2's, to the mole).
    let qs = [0.25, 0.4, 0.63, 1.0];
    let es = [25.8, 60.0, 80.0];
    let vars = zone_variants();
    // Land k: 0..3 fixed E, 3 the relief law's.
    let lands = es.len() + 1;
    let jobs: Vec<(usize, usize, usize)> = (0..vars.len()).flat_map(|v| (0..lands).flat_map(move |l| (0..qs.len()).map(move |k| (v, l, k)))).collect();
    let rows: Vec<Row> = pool(&jobs, |&(v, l, k)| {
        let rel = if l < es.len() { Err(es[l]) } else { Ok(BENCH_RELIEF_M) };
        row_of(BENCH_GLASS_PC, rel, 16.0, qs[k], &vars[v].1)
    });
    let at = |v: usize, l: usize, k: usize| rows[(v * lands + l) * qs.len() + k];
    println!("\nC-Q slope b = d ln C / d ln Q over runoff {qs:?} m/yr, 16 C, glass {BENCH_GLASS_PC} %: fixed lands E = {es:?} m/Myr, and the relief law ({BENCH_RELIEF_M} m, exponent {RUNOFF_EXP_FERRIER_KAUAI})");
    println!("Godsey: -0.05 to -0.15 (59 US catchments); Hawaiian basalt about -0.4 to -0.57 (eyeballed: flag); a supply-limited land (flux fixed by E) is -1");
    print!("{:12} |", "");
    for e in es {
        print!(" b E={e:<4}|");
    }
    println!(" b relief law | dissolved share of the rock's cations at q 0.25 .. 1 (E {}) | zone x at q 0.25, 1; delivered / target; -1/(1+x)", es[0]);
    let mut b_all = Vec::new();
    for (v, (lab, _)) in vars.iter().enumerate() {
        print!("{lab:12} |");
        let mut bs = Vec::new();
        for l in 0..lands {
            let conc: Vec<f64> = (0..qs.len()).map(|k| at(v, l, k).conc).collect();
            let b = loglog_slope(&qs, &conc);
            bs.push(b);
            print!(" {b:8.3} |");
        }
        let (a, z) = (at(v, 0, 0), at(v, 0, 3));
        println!(
            " {:5.2} {:5.2} {:5.2} {:5.2} | x {:6.2} {:6.2}; {:4.2} {:4.2}; {:6.3} {:6.3}",
            a.cat_share,
            at(v, 0, 1).cat_share,
            at(v, 0, 2).cat_share,
            z.cat_share,
            a.x,
            z.x,
            if a.target > 0.0 { a.got / a.target } else { 0.0 },
            if z.target > 0.0 { z.got / z.target } else { 0.0 },
            -1.0 / (1.0 + a.x),
            -1.0 / (1.0 + z.x)
        );
        for (l, &b) in bs.iter().enumerate() {
            let verdict = if (-0.15..=-0.05).contains(&b) {
                "in Godsey's -0.05 to -0.15"
            } else if (-0.57..=-0.40).contains(&b) {
                "in the Hawaiian basalt range"
            } else {
                "NOT REPRODUCED"
            };
            println!("{:12}   {} : {b:.3} {verdict}", "", if l < es.len() { format!("E {}", es[l]) } else { "relief law".to_string() });
            // A tripwire on the model as it stands: the water never gets
            // more concentrated with more runoff, and no variant is flatter than
            // the Hawaiian basalt's steeper end by more than the eyeballed
            // reading's error.
            assert!(b.is_finite() && b < 0.0 && b > -1.1, "{lab}: {b}");
        }
        b_all.push(bs);
    }
    // The zone does not make the water chemostatic at the default Ceq: the
    // land's weathering is supply-limited (the rock's cations are mostly gone
    // in zone and soil together), so its flux is E's and the concentration
    // is the dilution of it.
    assert!(b_all[1][0] < -0.5, "{:?}", b_all[1]);
}

#[test]
fn dessert_2003_before_and_after_the_zone() {
    // The headline rows of `dessert_2003_with_the_erosion_responding_to_runoff`
    // (relief 63 m, E from the relief law with Kauai's runoff exponent 0.59,
    // 25 % glass): in band is 0.67 to 2.21 of Dessert's measured CO2.
    let rows: Vec<(f64, f64)> = DESSERT.iter().map(|d| (d.1, d.2)).collect();
    let obs: Vec<f64> = DESSERT.iter().map(|d| d.3).collect();
    let vars = zone_variants();
    let jobs: Vec<(usize, usize)> = (0..vars.len()).flat_map(|v| (0..rows.len()).map(move |c| (v, c))).collect();
    let res: Vec<Row> = pool(&jobs, |&(v, c)| row_of(BENCH_GLASS_PC, Ok(BENCH_RELIEF_M), rows[c].0, rows[c].1 / 1000.0, &vars[v].1));
    let cell = |v: usize, c: usize| res[v * rows.len() + c];
    println!("\nDessert 2003 Table 1, CO2 1e6 mol/km2/yr, relief {BENCH_RELIEF_M} m, glass {BENCH_GLASS_PC} %, m {RUNOFF_EXP_FERRIER_KAUAI}: model / measured (E m/Myr; zone's share of the CO2); 'b' = bare (88 m/Myr passed: no soil, no zone)");
    print!("{:22} {:>5} {:>6} {:>7} |", "catchment", "T C", "mm/yr", "Dessert");
    for (lab, _) in vars.iter().take(3) {
        print!(" {lab:>22} |");
    }
    println!();
    for (c, d) in DESSERT.iter().enumerate() {
        print!("{:22} {:5.1} {:6.0} {:7.2} |", d.0, d.1, d.2, d.3);
        for v in 0..3 {
            let r = cell(v, c);
            print!(" {:6.2} ({:5.1}, {:4.2}){} |", r.co2 / d.3, r.e_myr, if r.co2 > 0.0 { r.zone_co2 / r.co2 } else { 0.0 }, if r.co2 <= 0.0 { "b" } else { " " });
        }
        println!();
    }
    // The laws: elasticity 0.25 -> 1 m/yr at 16 C, d ln F / dT 5 -> 25 C at 1
    // m/yr, concentration exponent b (HCO3- over the water).
    let climates = [(16.0, 0.25), (16.0, 1.0), (5.0, 1.0), (25.0, 1.0)];
    let law_jobs: Vec<(usize, usize)> = (0..vars.len()).flat_map(|v| (0..climates.len()).map(move |k| (v, k))).collect();
    let law: Vec<Row> = pool(&law_jobs, |&(v, k)| row_of(BENCH_GLASS_PC, Ok(BENCH_RELIEF_M), climates[k].0, climates[k].1, &vars[v].1));
    println!("\nin band (0.67 to 2.21), geometric mean model / measured, correlation of ln model with ln measured; runoff elasticity (Dessert 1), d ln F/dT (0.0553 to 0.0677), C-Q exponent b (Godsey -0.05 to -0.15):");
    for (v, (lab, _)) in vars.iter().enumerate() {
        let co2: Vec<f64> = (0..rows.len()).map(|c| cell(v, c).co2).collect();
        let sc = score(&co2, &obs);
        let l = |k: usize| law[v * climates.len() + k];
        let (a, b, t5, t25) = (l(0), l(1), l(2), l(3));
        let el = if a.co2 > 0.0 && b.co2 > 0.0 { log(b.co2 / a.co2) / log(4.0) } else { f64::NAN };
        let dt = if t5.co2 > 0.0 && t25.co2 > 0.0 { log(t25.co2 / t5.co2) / 20.0 } else { f64::NAN };
        let cq = el - 1.0;
        println!(
            "  {lab:12} in band {:2} of {}, bare {:2}, geomean {:5.2}, corr {:5.2} | elasticity {el:6.3}, dT {dt:7.4}, b {cq:6.3}",
            sc.inside, sc.n, sc.bare, sc.geomean, sc.corr
        );
        for r in &co2 {
            assert!(r.is_finite() && *r >= 0.0 && *r <= 6.0, "{lab}: {r}");
        }
    }
    println!("  NOT REPRODUCED where outside Dessert's elasticity 1 and temperature span, or Godsey's b.");
}

#[test]
fn gislason_1996_iceland_before_and_after_the_zone() {
    // As `gislason_1996_iceland_with_the_erosion_responding_to_runoff`: the 17
    // SW Iceland catchments at relief 63 m, 25 % glass, E from the relief law
    // with Kauai's exponent. Observed: base-cation equivalents; young (<= 1 My)
    // over old (>= 1.9 My) 1.49; log-log slope on runoff 0.76.
    let obs = |c: &(&str, f64, f64, f64, f64, f64, f64, f64, f64)| -> f64 { c.4 / 22.990 + c.5 / 39.098 + 2.0 * c.6 / 40.078 + 2.0 * c.7 / 24.305 };
    let o: Vec<f64> = ICELAND.iter().map(obs).collect();
    let young: Vec<bool> = ICELAND.iter().map(|c| c.2 <= 1.0).collect();
    let q: Vec<f64> = ICELAND.iter().map(|c| c.1).collect();
    let vars = zone_variants();
    let jobs: Vec<(usize, usize)> = (0..vars.len()).flat_map(|v| (0..ICELAND.len()).map(move |c| (v, c))).collect();
    let res: Vec<Row> = pool(&jobs, |&(v, c)| row_of(BENCH_GLASS_PC, Ok(BENCH_RELIEF_M), ICELAND[c].3, ICELAND[c].1 * 31.557 / 1000.0, &vars[v].1));
    println!("\nGislason et al. 1996, SW Iceland, 17 catchments, relief {BENCH_RELIEF_M} m, glass {BENCH_GLASS_PC} %, m {RUNOFF_EXP_FERRIER_KAUAI}; base-cation equivalents 1e6 mol/km2/yr; observed log-log slope on runoff {:.2}", loglog_slope(&q, &o));
    println!("{:22} {:>4} {:>6} {:>6} |", "catchment", "age", "mm/yr", "obs");
    for (c, ic) in ICELAND.iter().enumerate() {
        print!("{:22} {:4.1} {:6.0} {:6.2} |", ic.0, ic.2, ic.1 * 31.557, o[c]);
        for v in 0..3 {
            let r = res[v * ICELAND.len() + c];
            print!(" {:5.2} ({:4.1}){} |", r.co2 / o[c], r.e_myr, if r.co2 <= 0.0 { "b" } else { " " });
        }
        println!();
    }
    println!("model / measured by variant ({}):", vars.iter().take(3).map(|v| v.0).collect::<Vec<_>>().join(" | "));
    for (v, (lab, _)) in vars.iter().enumerate() {
        let co2: Vec<f64> = (0..ICELAND.len()).map(|c| res[v * ICELAND.len() + c].co2).collect();
        let sc = score(&co2, &o);
        let (mut gy, mut go, mut ny, mut no) = (0.0f64, 0.0f64, 0.0f64, 0.0f64);
        for (i, &c) in co2.iter().enumerate() {
            if c <= 0.0 {
                continue;
            }
            if young[i] {
                gy += log(c / o[i]);
                ny += 1.0;
            } else {
                go += log(c / o[i]);
                no += 1.0;
            }
        }
        let (qq, yy): (Vec<f64>, Vec<f64>) = q.iter().zip(&co2).filter(|(_, c)| **c > 0.0).map(|(a, b)| (*a, *b)).unzip();
        println!(
            "  {lab:12} in band {:2} of {}, bare {:2}, geomean {:5.2}, corr {:5.2} | young {:5.2} (n {ny}), old {:5.2} (n {no}), slope on runoff {:5.2}",
            sc.inside,
            sc.n,
            sc.bare,
            sc.geomean,
            sc.corr,
            libm::exp(gy / ny.max(1.0)),
            libm::exp(go / no.max(1.0)),
            loglog_slope(&qq, &yy)
        );
        for &c in &co2 {
            assert!(c.is_finite() && (0.0..=6.0).contains(&c), "{lab}: {c}");
        }
    }
}

// ---------------------------------------------------------------------------
// The zone's cache: Ceq, Rn,max and the reaction path by rock and climate
// ---------------------------------------------------------------------------

/// The tests that empty the cache take turns (the others never empty it).
fn zone_cache_lock() -> std::sync::MutexGuard<'static, ()> {
    static L: std::sync::Mutex<()> = std::sync::Mutex::new(());
    L.lock().unwrap_or_else(|e| e.into_inner())
}

fn sub_stats(a: ZoneCacheStats, b: ZoneCacheStats) -> ZoneCacheStats {
    ZoneCacheStats {
        states_built: a.states_built - b.states_built,
        states_asked: a.states_asked - b.states_asked,
        runs_built: a.runs_built - b.runs_built,
        run_steps: a.run_steps - b.run_steps,
        run_hits: a.run_hits - b.run_hits,
        run_fallbacks: a.run_fallbacks - b.run_fallbacks,
    }
}

fn add_stats(a: ZoneCacheStats, b: ZoneCacheStats) -> ZoneCacheStats {
    ZoneCacheStats {
        states_built: a.states_built + b.states_built,
        states_asked: a.states_asked + b.states_asked,
        runs_built: a.runs_built + b.runs_built,
        run_steps: a.run_steps + b.run_steps,
        run_hits: a.run_hits + b.run_hits,
        run_fallbacks: a.run_fallbacks + b.run_fallbacks,
    }
}

/// `f` and what the cache did for it on this thread.
fn scoped<R>(f: impl FnOnce() -> R) -> (R, ZoneCacheStats) {
    let a = zone_cache_thread_stats();
    let r = f();
    (r, sub_stats(zone_cache_thread_stats(), a))
}

/// The zone with every slab probed and run on its own (the reference the cache
/// is compared with).
fn zone_uncached() -> Settings {
    Settings { zone_cache: false, ..with_zone() }
}

/// The relative difference of two numbers (0 for two zeros).
fn rel(a: f64, b: f64) -> f64 {
    if a == 0.0 && b == 0.0 { 0.0 } else { (a - b).abs() / a.abs().max(b.abs()) }
}

/// The largest relative difference of a row's numbers, cached over uncached,
/// and which.
fn row_diff(a: &Row, b: &Row) -> (f64, &'static str) {
    [
        (rel(a.co2, b.co2), "CO2"),
        (rel(a.zone_co2, b.zone_co2), "zone CO2"),
        (rel(a.conc, b.conc), "HCO3- conc."),
        (rel(a.cat_share, b.cat_share), "dissolved cation share"),
        (rel(a.got, b.got), "zone cations"),
    ]
    .into_iter()
    .fold((0.0, "none"), |m, x| if x.0 > m.0 { x } else { m })
}

#[test]
fn the_zone_cache_agrees_with_the_uncached_run_on_the_benchmark_rows() {
    // Dessert 2003 Table 1 (11 catchments) and Gislason 1996 (17), 25 % glass,
    // relief 63 m, as `dessert_2003_before_and_after_the_zone`: every row run
    // with the cache (cold, then again warm) and without it.
    let rows: Vec<(f64, f64, &str)> = DESSERT
        .iter()
        .map(|d| (d.1, d.2 / 1000.0, "Dessert"))
        .chain(ICELAND.iter().map(|c| (c.3, c.1 * 31.557 / 1000.0, "Iceland")))
        .collect();
    let _g = zone_cache_lock();
    zone_cache_clear();
    let cached = with_zone();
    let plain = zone_uncached();
    let t = Instant::now();
    let cold_s: Vec<(Row, ZoneCacheStats)> = pool(&rows, |r| scoped(|| row_of(BENCH_GLASS_PC, Ok(BENCH_RELIEF_M), r.0, r.1, &cached)));
    let t_cold = t.elapsed().as_secs_f64();
    let st = cold_s.iter().fold(ZoneCacheStats::default(), |a, b| add_stats(a, b.1));
    let cold: Vec<Row> = cold_s.into_iter().map(|x| x.0).collect();
    let t = Instant::now();
    let warm_s: Vec<(Row, ZoneCacheStats)> = pool(&rows, |r| scoped(|| row_of(BENCH_GLASS_PC, Ok(BENCH_RELIEF_M), r.0, r.1, &cached)));
    let t_warm = t.elapsed().as_secs_f64();
    let st_warm = warm_s.iter().fold(ZoneCacheStats::default(), |a, b| add_stats(a, b.1));
    let warm: Vec<Row> = warm_s.into_iter().map(|x| x.0).collect();
    let t = Instant::now();
    let plain_rows: Vec<Row> = pool(&rows, |r| row_of(BENCH_GLASS_PC, Ok(BENCH_RELIEF_M), r.0, r.1, &plain));
    let t_plain = t.elapsed().as_secs_f64();
    println!(
        "\nthe zone cache on {} benchmark rows: uncached {t_plain:.1} s, cached cold {t_cold:.1} s, warm {t_warm:.1} s; cold: probes built {} of {} asked, paths built {} ({} steps), slabs served {} and run on their own {}; warm: {} built",
        rows.len(),
        st.states_built,
        st.states_asked,
        st.runs_built,
        st.run_steps,
        st.run_hits,
        st.run_fallbacks,
        st_warm.runs_built + st_warm.states_built
    );
    assert_eq!(st_warm.runs_built + st_warm.states_built + st_warm.run_fallbacks, 0);
    assert_eq!(st.run_fallbacks, 0);
    let mut worst = (0.0f64, "none", 0usize);
    for (i, r) in rows.iter().enumerate() {
        let (d, what) = row_diff(&cold[i], &plain_rows[i]);
        println!("  {:8} {:5.1} C {:5.2} m/yr: CO2 cached {:.4e} uncached {:.4e}; largest difference {:.2} % ({what})", r.2, r.0, r.1, cold[i].co2, plain_rows[i].co2, 100.0 * d);
        if cold[i].co2 > 0.0 && d > worst.0 {
            worst = (d, what, i);
        }
        assert_eq!(cold[i].co2.to_bits(), warm[i].co2.to_bits(), "a warm cache gives the cold cache's number");
    }
    println!("largest relative difference over the rows: {:.2} % ({})", 100.0 * worst.0, worst.1);
    // The headline count is a threshold: a row within the difference of a band's edge can change sides.
    let in_band = |rows: &[Row]| DESSERT.iter().enumerate().filter(|(i, d)| (0.67..=2.21).contains(&(rows[*i].co2 / d.3))).count();
    let edge = DESSERT.iter().enumerate().map(|(i, d)| [(plain_rows[i].co2 / d.3 / 0.67 - 1.0).abs(), (plain_rows[i].co2 / d.3 / 2.21 - 1.0).abs()]).flatten().fold(f64::INFINITY, f64::min);
    println!("Dessert rows in the band 0.67 to 2.21: {} cached, {} uncached of {} (the nearest row to a band edge is {:.1} % from it)", in_band(&cold), in_band(&plain_rows), DESSERT.len(), 100.0 * edge);
    assert!(worst.0 < ZONE_CACHE_TOLERANCE, "{} ({})", worst.0, worst.1);
}

/// `run_at` for a stack that is not one of the `Rock`s.
fn run_stack(mut st: Vec<Layer>, e_m_yr: f64, years: f64, clim: &Climate, set: &Settings) -> Denuded {
    let before = Book::of(&st).unwrap();
    let d = denude_at_rate(&mut st, AREA, years, clim, e_m_yr, None, set).unwrap();
    assert_book(&before, &st, &d);
    d
}

/// Everything a slab's denudation says, as integers (floats by their bits),
/// for comparing two runs bit for bit.
fn signature(d: &Denuded) -> Vec<i128> {
    let mut v: Vec<i128> = Vec::new();
    for a in [&d.solute_moles, &d.drawn_moles, &d.residue_moles] {
        v.extend(a.iter().copied());
    }
    v.extend([d.co2_consumed_mol, d.hco3_mol, d.water_mol, d.zone_co2_mol, i128::from(d.soils), i128::from(d.steps), i128::from(d.zone_runs), i128::from(d.zone_short)]);
    for f in [d.zone_eq, d.zone_target_eq, d.stripped_m, d.soil_end_m, d.solid_mass_before_g, d.solid_mass_after_g] {
        v.push(i128::from(f.to_bits()));
    }
    if let Some(z) = d.zone {
        for f in [z.l_m, z.ts_yr, z.mkeffa_per_yr, z.fw, z.ceq_eq_m3, z.rn_max_eq_m3_yr, z.dw_m_yr, z.x, z.c_eq_m3, z.slope] {
            v.push(i128::from(f.to_bits()));
        }
    }
    v
}

#[derive(Clone, Copy)]
struct ZJob {
    rock: Rock,
    tc: f64,
    q: f64,
    e_myr: f64,
}

/// Four rocks (crystalline basalt, 25 and 50 % glass: a thinner crystalline
/// part, granodiorite) in three climates at three denudations.
fn zone_jobs() -> Vec<ZJob> {
    let mut v = Vec::new();
    for rock in [Rock::Basalt, Rock::Glassy(25), Rock::Glassy(50), Rock::Granodiorite] {
        for (tc, q) in [(5.0, 0.3), (13.5, 0.3), (20.0, 1.0)] {
            for e_myr in [10.0, 27.6, 80.0] {
                v.push(ZJob { rock, tc, q, e_myr });
            }
        }
    }
    v
}

/// The jobs in `order` on `threads` threads, results by job.
fn run_zone_jobs(jobs: &[ZJob], order: &[usize], threads: usize, set: &Settings) -> (Vec<Option<Denuded>>, ZoneCacheStats) {
    use std::sync::atomic::{AtomicUsize, Ordering};
    use std::sync::Mutex;
    let next = AtomicUsize::new(0);
    let out: Mutex<Vec<Option<Denuded>>> = Mutex::new((0..jobs.len()).map(|_| None).collect());
    let total = Mutex::new(ZoneCacheStats::default());
    std::thread::scope(|sc| {
        for _ in 0..threads {
            sc.spawn(|| loop {
                let i = next.fetch_add(1, Ordering::Relaxed);
                if i >= order.len() {
                    break;
                }
                let j = jobs[order[i]];
                let (r, st) = scoped(|| run_at(j.rock, j.e_myr * 1e-6, EPOCH_YEARS, &climate(j.tc, j.q), set));
                out.lock().unwrap()[order[i]] = Some(r.d);
                let mut t = total.lock().unwrap();
                *t = add_stats(*t, st);
            });
        }
    });
    (out.into_inner().unwrap(), total.into_inner().unwrap())
}

#[test]
fn the_zone_cache_gives_the_same_numbers_in_any_order_on_any_threads() {
    // The cache is shared by every thread and filled by whichever slab asks
    // first; a slab must read the same numbers whoever built them. The same 36
    // slabs (4 rocks, 3 climates, 3 denudations: 36 slabs on a few dozen
    // paths) in three orders on one, three and 32 threads, each from an empty
    // cache, bit for bit; and the same again from a full one.
    let _g = zone_cache_lock();
    let jobs = zone_jobs();
    let set = with_zone();
    let n = jobs.len();
    let forward: Vec<usize> = (0..n).collect();
    let reverse: Vec<usize> = (0..n).rev().collect();
    // a fixed shuffle (a multiplicative step coprime with n)
    let shuffled: Vec<usize> = (0..n).map(|i| (i * 11 + 5) % n).collect();
    assert_eq!(shuffled.iter().collect::<std::collections::BTreeSet<_>>().len(), n);
    let mut runs: Vec<Vec<Option<Denuded>>> = Vec::new();
    for (name, order, threads) in [("forward, 1 thread", &forward, 1), ("reverse, 3 threads", &reverse, 3), ("shuffled, 32 threads", &shuffled, 32)] {
        zone_cache_clear();
        let t = Instant::now();
        let (r, st) = run_zone_jobs(&jobs, order, threads, &set);
        runs.push(r);
        println!("  {name:22}: {:6.1} s, {} probes, {} paths ({} steps), {} slabs served, {} run on their own", t.elapsed().as_secs_f64(), st.states_built, st.runs_built, st.run_steps, st.run_hits, st.run_fallbacks);
    }
    // and again on the full cache, in another order
    let t = Instant::now();
    let (r, st) = run_zone_jobs(&jobs, &reverse, 8, &set);
    runs.push(r);
    println!("  {:22}: {:6.1} s, {} new paths, {} new steps", "full cache, 8 threads", t.elapsed().as_secs_f64(), st.runs_built, st.run_steps);
    assert_eq!((st.runs_built, st.run_steps, st.states_built), (0, 0, 0), "a full cache builds nothing");
    for k in 1..runs.len() {
        for i in 0..n {
            let (a, b) = (runs[0][i].as_ref().unwrap(), runs[k][i].as_ref().unwrap());
            assert_eq!(signature(a), signature(b), "job {i} differs between run 0 and run {k}");
            assert!(a.eroded == b.eroded, "job {i}: the eroded slabs differ between run 0 and run {k}");
        }
    }
    let zones = runs[0].iter().filter(|d| d.as_ref().unwrap().zone_runs > 0).count();
    println!("  {n} slabs ({zones} with a zone) identical bit for bit in all four runs");
    assert!(zones >= n / 2);
}

#[test]
fn the_zone_cache_holds_for_rocks_the_key_rounds_and_slabs_of_other_thickness() {
    // The key rounds a rock's volume shares to 1e-4 and the crystalline part's
    // thickness to 0.25 %: slabs a little off the key's rock (each phase's moles
    // changed by up to 3e-4 of itself, so some shares move across a rounding
    // step) against the same slab run on its own. The book closes exactly in
    // both (`run_stack` asserts it).
    let _g = zone_cache_lock();
    let clim = Climate::steady(273.15 + 13.51, 0.3, 3.16e-4);
    let (cached, plain) = (with_zone(), zone_uncached());
    zone_cache_clear();
    let mut seed = 12345u64;
    let mut next = || {
        seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
        ((seed >> 33) as f64 / (1u64 << 31) as f64) * 2.0 - 1.0
    };
    let mut slabs: Vec<(Layer, f64)> = Vec::new();
    for (k, pc) in [0u8, 25, 25, 25, 50, 25, 10, 25].into_iter().enumerate() {
        let mut l = slab(Rock::Glassy(pc), 60.0 + 7.0 * k as f64, AREA);
        for e in l.phases.iter_mut() {
            e.1 = (e.1 as f64 * (1.0 + 3.0e-4 * next())).round() as i64;
        }
        slabs.push((l, 27.6e-6 * (1.0 + 0.2 * next())));
    }
    let jobs: Vec<usize> = (0..slabs.len()).collect();
    let res: Vec<(Denuded, Denuded, ZoneCacheStats)> = pool(&jobs, |&i| {
        let (l, e) = &slabs[i];
        let years = 6.0e5 / (e / 27.6e-6) + 1.0e5;
        let (c, st) = scoped(|| run_stack(vec![l.clone()], *e, years, &clim, &cached));
        (c, run_stack(vec![l.clone()], *e, years, &clim, &plain), st)
    });
    let mut worst = 0.0f64;
    for (i, (c, p, _)) in res.iter().enumerate() {
        let d = rel(c.co2_consumed_mol as f64, p.co2_consumed_mol as f64).max(rel(c.zone_co2_mol as f64, p.zone_co2_mol as f64)).max(rel(c.dissolved_rock_t(), p.dissolved_rock_t()));
        println!("  slab {i}: CO2 cached {:.4e} uncached {:.4e}, zone CO2 {:.4e} / {:.4e}, W {:.3} / {:.3} t/km2/yr: {:.2} %", c.co2_consumed_mol as f64, p.co2_consumed_mol as f64, c.zone_co2_mol as f64, p.zone_co2_mol as f64, c.dissolved_rock_t() / KM2 / 6.0e5, p.dissolved_rock_t() / KM2 / 6.0e5, 100.0 * d);
        worst = worst.max(d);
        assert!(c.zone_runs > 0 && p.zone_runs > 0);
    }
    let st = res.iter().fold(ZoneCacheStats::default(), |a, b| add_stats(a, b.2));
    println!("largest difference {:.2} % over {} slabs; {} served from {} paths, {} run on their own", 100.0 * worst, slabs.len(), st.run_hits, st.runs_built, st.run_fallbacks);
    assert!(worst < ZONE_CACHE_TOLERANCE, "{worst}");
    assert_eq!(st.run_hits, slabs.len() as u64);
}

#[test]
fn the_zone_cache_makes_a_slab_cheap() {
    // Seed 22's land (`seed_22_basalt_land_before_and_after_the_zone`): one
    // 25 % glass slab through the soil alone, through the zone on its own, and
    // through the zone's cache cold and warm.
    let _g = zone_cache_lock();
    let clim = Climate::steady(273.15 + 13.51, 0.3, 3.16e-4);
    let time = |set: &Settings| -> (f64, Denuded, ZoneCacheStats) {
        let mut st = vec![slab(Rock::Glassy(25), 900.0, AREA)];
        let ((t, d), cs) = scoped(|| {
            let t = Instant::now();
            let d = denude(&mut st, AREA, 2.0e7, &clim, 63.0, None, set).unwrap();
            (t.elapsed().as_secs_f64(), d)
        });
        (t, d, cs)
    };
    let (t_soil, _, _) = time(&soil());
    let (t_plain, d_plain, _) = time(&zone_uncached());
    zone_cache_clear();
    let (t_cold, d_cold, a) = time(&with_zone());
    let (t_warm, d_warm, b) = time(&with_zone());
    println!(
        "\none slab, seed 22's land: soil only {t_soil:.2} s; zone on its own {t_plain:.2} s (the zone {:.2} s); zone cached, cold {t_cold:.2} s (the zone {:.2} s: {} probes, {} path steps), warm {t_warm:.2} s (the zone {:.2} s)",
        t_plain - t_soil,
        t_cold - t_soil,
        a.states_built,
        a.run_steps,
        t_warm - t_soil
    );
    println!("  CO2 uncached {:.4e}, cached {:.4e} ({:.2} %); zone eq {:.4e} / {:.4e}", d_plain.co2_consumed_mol as f64, d_cold.co2_consumed_mol as f64, 100.0 * rel(d_plain.co2_consumed_mol as f64, d_cold.co2_consumed_mol as f64), d_plain.zone_eq, d_cold.zone_eq);
    assert!(a.runs_built > 0 && a.run_steps > 0 && a.states_built > 0);
    assert_eq!((b.states_built, b.runs_built, b.run_steps, b.run_fallbacks), (0, 0, 0, 0), "a warm slab builds nothing");
    assert_eq!(signature(&d_cold), signature(&d_warm));
    assert!(rel(d_plain.co2_consumed_mol as f64, d_cold.co2_consumed_mol as f64) < ZONE_CACHE_TOLERANCE);
    // the warm zone is the soil's cost and a few table reads
    assert!(t_warm - t_soil < 0.5 * (t_plain - t_soil).max(0.2), "{t_warm} {t_soil} {t_plain}");
}

// ---------------------------------------------------------------------------
// Young lava (11-27): the model's lowering of young basaltic land against what has been measured
// (PRINTED, never asserted as a hit; sources: source notes: young-lava-erosion.md, the file's numbered sections)
// ---------------------------------------------------------------------------

/// One measurement of the lowering of young basaltic land: (label, age yr low-high, lowering m/Myr low-high or None where the source says only that the
/// surface is preserved, which ground, rain m/yr, source). m/Myr: 1 mm/yr = 1000 m/Myr; 2.6 g/cm3 where a source gives t/km2/yr.
type Obs = (&'static str, (f64, f64), Option<(f64, f64)>, &'static str, Option<(f64, f64)>, &'static str);

const YOUNG_LAVA_OBS: [Obs; 8] = [
    ("Holocene lava, Hualalai and Mauna Loa (Hawaii)", (600.0, 1.3e4), None, "flow tops", None, "Kurz et al. 1990 (6): flows under 10 ka 'well-preserved and exposed', no erosion or soil cover"),
    ("Holocene lava, Belknap and Collier (Oregon)", (1.3e3, 5.0e3), None, "flow tops", Some((2.0, 3.8)), "Jefferson et al. 2010, Cashman et al. 2009 (1, 2): no streams, no fluvial incision, pressure ridges and swales kept"),
    ("Collier lava flow's one gorge (Oregon)", (1.6e3, 1.6e3), Some((5000.0, 5000.0)), "channel (floods)", Some((2.5, 2.5)), "Sweeney & Roering 2017 (8): gorges up to 8 m deep in 1600 yr (mine: 5000 m/Myr)"),
    ("Haleakala summit rim lava (Maui)", (5.0e5, 5.0e5), Some((8.5, 8.5)), "flow top", None, "Craig & Poreda 1986 (5): apparent erosion rate of the order of 8.5 m/Myr (3He)"),
    ("Kauai Na Pali shield lava, ground between valleys", (4.37e6, 4.37e6), Some((5.0, 5.0)), "interfluve (inferred)", Some((0.6, 1.4)), "Mackey et al. 2014 (4): 'a net interfluve lowering rate of 0.005 mm/yr ... unconstrained'"),
    ("Kauai Na Pali shield lava, channel", (4.37e6, 4.37e6), Some((20.0, 30.0)), "channel", Some((0.6, 1.4)), "Mackey et al. 2014 (4): 0.02-0.03 mm/yr vertical erosion upstream of the knickpoint"),
    ("Kauai basins, million-year erosion", (4.0e6, 5.1e6), Some((3.0, 129.0)), "basin mean", Some((0.5, 9.5)), "Ferrier et al. 2013 (11, abstract): 8-335 t/km2/yr at 2.6 g/cm3"),
    ("Cascades basalt, chemical weathering (estimated, not measured)", (1.0e5, 1.0e6), Some((11.0, 18.0)), "chemical lowering", Some((2.0, 3.5)), "Jefferson et al. 2010 (1): 30-50 t/km2/yr at 2800 kg/m3"),
];

#[test]
fn young_lava_erosion_against_the_measurements() {
    // The realm lowers a column at Montgomery & Brandon's relief law in the climate (`denudation_in_climate_m_yr`, runoff exponent 0.59), taking the
    // map's relief; the law has NO AGE: lava a thousand years old and rock of 4 Myr are lowered alike. A shield's flank stands at 3-6 deg (Mark & Moore 1987,
    // shield-slopes.md), so the relief of a 10-km window (the realm's, 5 km radius) is 10 km x tan(4 deg) = 700 m (judgment: 4 deg) of CONSTRUCTIONAL relief,
    // 350 m at 2 deg. The island chain's roofs are lowered at its erosion setting, also without age.
    let set = Settings::default();
    let realm_runoff = crate::world::chem::realm::Settings::default().runoff_m_per_yr;
    let island_e = crate::world::chem::island::Settings::default().erosion_m_myr;
    let e0 = montgomery_brandon_mm_yr(0.0) * 1.0e3;
    println!("[young lava] the model (m/Myr), the same at every age: relief law at R = 350 / 700 m by the realm's skies (runoff m/yr {realm_runoff:?}); flat-land background E0 {e0:.1}; island roofs {island_e:.1}");
    for (name, q) in [("humid", realm_runoff[0]), ("mild", realm_runoff[2]), ("arid", realm_runoff[1])] {
        println!("  sky {name:5} (runoff {q:5.3}): E at 350 m {:6.1}, at 700 m {:6.1}", denudation_in_climate_m_yr(&set, 350.0, q) * 1e6, denudation_in_climate_m_yr(&set, 700.0, q) * 1e6);
    }
    let q = realm_runoff[0];
    println!("[young lava] the measurements, with the model on the same ground (humid sky):");
    for (label, age, e, ground, rain, source) in YOUNG_LAVA_OBS.iter() {
        let age_mid = 0.5 * (age.0 + age.1);
        let rain_s = rain.map_or("-".to_string(), |(a, b)| if a == b { format!("{a:.1}") } else { format!("{a:.1}-{b:.1}") });
        match e {
            Some((lo, hi)) => {
                // like for like: the ground between channels or a flow top against the flat-land background (and the island's roof rate); a channel or a basin
                // against the column's mean at 350-700 m of relief; a gorge cut by floods has no like-for-like in a column of the realm
                let between = ground.starts_with("interfluve") || ground.starts_with("flow top") || ground.starts_with("chemical");
                let (m_lo, m_hi, what) = if between { (e0, e0, "flat-land E0") } else { (denudation_in_climate_m_yr(&set, 350.0, q) * 1e6, denudation_in_climate_m_yr(&set, 700.0, q) * 1e6, "column mean at 350-700 m relief") };
                let near = |a: f64, b: f64| a <= hi * 2.0 && b >= lo * 0.5;
                let verdict = if ground.starts_with("channel (floods)") { "not comparable (a gorge cut by floods)" } else if near(m_lo, m_hi) { "within a factor 2 of the range" } else { "OUTSIDE a factor 2 of the range" };
                println!("  {label:58} age {age_mid:8.0} yr, rain {rain_s:8} m/yr, {ground:20}: measured {lo:7.1}-{hi:7.1} m/Myr; model {what} {m_lo:6.1}-{m_hi:6.1}: {verdict}  [{source}]");
                if between {
                    println!("      island roof rate {island_e:.1} m/Myr: {}", if island_e <= hi * 2.0 && island_e >= lo * 0.5 { "within a factor 2 of the range" } else { "OUTSIDE a factor 2 of the range" });
                }
            }
            None => println!("  {label:58} age {age_mid:8.0} yr, rain {rain_s:8} m/yr, {ground:20}: measured: surface preserved, no incision; model column at 700 m {:6.1} m/Myr, flat-land E0 {e0:.1}, island {island_e:.1}  [{source}]", denudation_in_climate_m_yr(&set, 700.0, q) * 1e6),
        }
    }
    // what the table's numbers must be, whatever the sources say
    assert!(YOUNG_LAVA_OBS.iter().all(|o| (o.1).0 <= (o.1).1 && o.2.map_or(true, |(a, b)| a <= b)));
    // the law has no age: the same relief and runoff give the same lowering (that is what is printed against the ages above)
    assert_eq!(denudation_in_climate_m_yr(&set, 700.0, q), denudation_in_climate_m_yr(&set, 700.0, q));
}

// ---------------------------------------------------------------------------
// THE SOLVER CONVERGES OR SAYS SO (denude's soil box; print only, the asserts are the book's): how many steps of the slabs the realm weathers ended a
// loop of the solver at its cap, how far the answer is from the converged one, and what the converging solver costs.
// ---------------------------------------------------------------------------

mod solver {
    use super::*;
    use crate::world::chem::weather::{self as wx, ColumnModel};

    /// Seed 22's temperature and soil air (`the_zone_cache_makes_a_slab_cheap`), the realm's humid and arid runoff (`realm::Settings::runoff_m_per_yr`).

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

    const T_C: f64 = 13.51;
    const P_ATM: f64 = 3.16e-4;
    const E_M_YR: f64 = 20.0e-6;

    fn climates() -> [(&'static str, Climate); 2] {
        [("humid 1.612", Climate::steady(273.15 + T_C, 1.612, P_ATM)), ("arid 0.05", Climate::steady(273.15 + T_C, 0.05, P_ATM))]
    }

    /// A limestone as the realm lays one: calcite with a little quartz and kaolinite (judgment of this table: 3 and 2 mol %), 15 % porosity, 0.25 mm grains.
    fn limestone(thick_m: f64, area: f64) -> Layer {
        scaled(
            &|k| {
                let mut l = Layer::new(Origin::Precipitated, 0).with_texture(150, 8);
                l.add(Phase::Calcite, (k * 9.5).round() as i64).unwrap();
                l.add(Phase::Quartz, (k * 0.3).round() as i64).unwrap();
                l.add(Phase::Kaolinite, (k * 0.2).round() as i64).unwrap();
                l
            },
            thick_m,
            area,
        )
    }

    /// A marl: calcite and the silicates of an eroded basalt (judgment of this table: half and half by moles of the norm's feldspars and quartz).
    fn marl(thick_m: f64, area: f64) -> Layer {
        scaled(
            &|k| {
                let mut l = Layer::new(Origin::Precipitated, 0).with_texture(150, 8);
                l.add(Phase::Calcite, (k * 5.0).round() as i64).unwrap();
                l.add(Phase::Albite, (k * 2.0).round() as i64).unwrap();
                l.add(Phase::Anorthite, (k * 1.0).round() as i64).unwrap();
                l.add(Phase::KFeldspar, (k * 0.5).round() as i64).unwrap();
                l.add(Phase::Quartz, (k * 1.5).round() as i64).unwrap();
                l
            },
            thick_m,
            area,
        )
    }

    fn rocks() -> Vec<(&'static str, Layer)> {
        let th = E_M_YR * EPOCH_YEARS * 1.2 + 1.0;
        vec![
            ("lava 20% glass", slab(Rock::Glassy(20), th, AREA)),
            ("lava 50% glass", slab(Rock::Glassy(50), th, AREA)),
            ("basalt, crystalline", slab(Rock::Basalt, th, AREA)),
            ("granodiorite", slab(Rock::Granodiorite, th, AREA)),
            ("limestone", limestone(th, AREA)),
            ("marl", marl(th, AREA)),
        ]
    }

    fn set_of(converge: bool) -> Settings {
        Settings { model: ColumnModel { converge, ..ColumnModel::DEEP }, ..Settings::default() }
    }

    struct Out {
        d: Denuded,
        t: wx::TestTally,
        secs: f64,
    }

    /// One land: the slab denuded at 20 m/Myr for 2 Myr under `clim`, with the sweep caps and settings given; the book is asserted.
    fn go(slab: &Layer, clim: &Climate, set: &Settings, caps: Option<usize>) -> Out {
        wx::test_set_caps(caps.map(|c| (c, c)));
        let _ = wx::test_take_tally();
        let mut st = vec![slab.clone()];
        let before = Book::of(&st).unwrap();
        let t0 = cpu_secs();
        let d = denude_at_rate(&mut st, AREA, EPOCH_YEARS, clim, E_M_YR, None, set).unwrap();
        let secs = cpu_secs() - t0;
        let t = wx::test_take_tally();
        wx::test_set_caps(None);
        assert_book(&before, &st, &d);
        Out { d, t, secs }
    }

    fn conv_head() {
        println!(
            "{:<20} {:<12} {:>5} {:>6} | {:>6} {:>6} {:>5} {:>5} {:>5} {:>5} {:>5} | {:>13} {:>7} {:>7} | {:>9} {:>9} {:>9} {:>9} {:>9} | {:>6} {:>7}",
            "rock", "climate", "soils", "steps", "UNCONV", "sweep", "glass", "carb", "pHsol", "bound", "", "trials unconv", "rescued", "extra", "w sweep", "w glass", "w carb", "w pHsol", "w bound", "secs", "s/soil"
        );
    }

    fn conv_row(rock: &str, cl: &str, o: &Out) {
        let c = &o.t.conv;
        println!(
            "{:<20} {:<12} {:>5} {:>6} | {:>6} {:>6} {:>5} {:>5} {:>5} {:>5} {:>5} | {:>6}/{:<6} {:>7} {:>7} | {:>9.2e} {:>9.2e} {:>9.2e} {:>9.2e} {:>9.2e} | {:>6.2} {:>7.3}",
            rock,
            cl,
            o.d.soils,
            c.steps,
            c.unconverged_steps,
            c.steps_by_loop[0],
            c.steps_by_loop[1],
            c.steps_by_loop[2],
            c.steps_by_loop[3],
            c.steps_by_loop[4],
            "",
            c.trial_unconverged,
            c.trial_evals,
            c.trial_rescued,
            c.extra_sweeps,
            c.worst_by_loop[0],
            c.worst_by_loop[1],
            c.worst_by_loop[2],
            c.worst_by_loop[3],
            c.worst_by_loop[4],
            o.secs,
            o.secs / o.d.soils.max(1) as f64
        );
    }

    fn sol_head() {
        println!(
            "{:<42} | {:>9} {:>9} {:>9} {:>9} {:>9} {:>9} | {:>9} {:>6} | {:>10} {:>5}",
            "case", "Na", "K", "Ca", "Mg", "Si", "C (HCO3)", "cat meq", "pH", "CO2 mol/km2/yr", "unc"
        );
    }

    /// The exported solutes as concentrations in the water that left, mmol/kg, the cations in meq/kg, the mean pH over the run's steps.
    fn sol_row(label: &str, o: &Out) {
        let kg = o.d.water_mol as f64 * weather::M_H2O / 1000.0;
        let c = |e: El| 1e3 * o.d.solute_moles[e as usize] as f64 / kg;
        let cat = c(El::Na) + c(El::K) + 2.0 * c(El::Ca) + 2.0 * c(El::Mg);
        println!(
            "{:<42} | {:>9.5} {:>9.5} {:>9.5} {:>9.5} {:>9.5} {:>9.5} | {:>9.5} {:>6.3} | {:>10.4e} {:>5}",
            label,
            c(El::Na),
            c(El::K),
            c(El::Ca),
            c(El::Mg),
            c(El::Si),
            1e3 * o.d.hco3_mol as f64 / kg,
            cat,
            o.t.ph_sum / o.t.ph_steps.max(1) as f64,
            o.d.co2_consumed_mol as f64 / KM2 / (EPOCH_YEARS),
            o.t.conv.unconverged_steps
        );
    }

    /// Table 1c: the slabs the realm weathers, the tally with the loops as they are and with the converging solver.
    #[test]
    fn solver_1c_the_soil_box_tally() {
        println!("=== 1c. denude's soil box: 20 m/Myr for 2 Myr at {T_C} C, soil air {P_ATM} atm; steps (every call of the column, rejected step halvings included) in which a loop ended unmet ===");
        for (i, u) in wx::LOOP_UNITS.iter().enumerate() {
            println!("  loop {i}: {u}");
        }
        let mut off: Vec<wx::Conv> = Vec::new();
        for converge in [false, true] {
            println!("--- switch {} ---", if converge { "ON (converging solver)" } else { "off (today)" });
            conv_head();
            let mut i = 0;
            for (rn, rock) in rocks() {
                for (cn, clim) in climates() {
                    let o = go(&rock, &clim, &set_of(converge), None);
                    conv_row(rn, cn, &o);
                    // what must hold: the converging solver never leaves more steps unmet than the loops as they are
                    if converge {
                        assert!(o.t.conv.unconverged_steps <= off[i].unconverged_steps, "{rn}, {cn}");
                    } else {
                        off.push(o.t.conv);
                    }
                    i += 1;
                }
            }
        }
    }

    /// One land, for tracing: `WP_ROCK` picks the rock (index into `rocks()`), `WP_CLIM` the climate, `WP_CONV` the switch.
    #[test]
    fn solver_zz_one_land() {
        let r: usize = std::env::var("WP_ROCK").ok().and_then(|v| v.parse().ok()).unwrap_or(0);
        let c: usize = std::env::var("WP_CLIM").ok().and_then(|v| v.parse().ok()).unwrap_or(0);
        let conv = std::env::var_os("WP_CONV").is_some();
        let (rn, rock) = rocks().remove(r);
        let (cn, clim) = climates().into_iter().nth(c).unwrap();
        let o = go(&rock, &clim, &set_of(conv), None);
        conv_head();
        conv_row(rn, cn, &o);
        sol_head();
        sol_row(&format!("{rn}, {cn}, converge {conv}"), &o);
    }

    /// Table 1d: the soil's exported solutes at sweep caps today's, 60, 200, 2000 (the loops as they are).
    #[test]
    fn solver_1d_the_soil_box_against_the_cap() {
        println!("=== 1d. denude's soil box against the sweep cap (switch off; the cap is the glassy and the crystalline layer's alike); mmol/kg of the water that left ===");
        for (rn, rock) in rocks() {
            for (cn, clim) in climates() {
                sol_head();
                for cap in [None, Some(60usize), Some(200), Some(2000)] {
                    let o = go(&rock, &clim, &set_of(false), cap);
                    sol_row(&format!("{rn}, {cn}, cap {}", cap.map_or("default".to_string(), |c| c.to_string())), &o);
                    println!("      {:.2} s; {} soils, {} column steps, unmet {} (sweeps {}, carb {}, bound {}); trials unmet {}/{}", o.secs, o.d.soils, o.t.conv.steps, o.t.conv.unconverged_steps, o.t.conv.steps_by_loop[0], o.t.conv.steps_by_loop[2], o.t.conv.steps_by_loop[4], o.t.conv.trial_unconverged, o.t.conv.trial_evals);
                }
            }
        }
    }

    /// Table 1d: the soil's exported solutes against the step: the soil's first step, its shortest and the share of a phase a step may take, each x0.25, x1,
    /// x4; today's loops and the converging solver (the cap-2000 plain loop of the cap table does not close the glassy soils either, and costs minutes).
    #[test]
    fn solver_1d_the_soil_box_against_the_step() {
        println!("=== 1d. denude's soil box against the step (first step 10 yr, shortest 1 yr, share 5 %: each x0.25, x1, x4) ===");
        for (rn, rock) in rocks() {
            for (cn, clim) in climates() {
                sol_head();
                for (mode, caps, converge) in [("today", None, false), ("converge", None, true)] {
                    for f in [0.25, 1.0, 4.0] {
                        let set = Settings { first_step_years: 10.0 * f, min_step_years: 1.0 * f, max_step_share: 0.05 * f, ..set_of(converge) };
                        let o = go(&rock, &clim, &set, caps);
                        sol_row(&format!("{rn}, {cn}, {mode} x{f}"), &o);
                        println!("      {:.2} s; {} soils, {} column steps, unmet {} (sweeps {}, carb {}, bound {}); trials unmet {}/{}", o.secs, o.d.soils, o.t.conv.steps, o.t.conv.unconverged_steps, o.t.conv.steps_by_loop[0], o.t.conv.steps_by_loop[2], o.t.conv.steps_by_loop[4], o.t.conv.trial_unconverged, o.t.conv.trial_evals);
                    }
                }
            }
        }
    }

    /// THE GLASSY LAVAS OF THE SOIL BOX against the step with the sinks' quantum carried (`ColumnModel::hold`): the two glass lavas of `rocks()`, humid and arid,
    /// the soil's first step, its shortest and the share of a phase a step may take each x0.25, x1, x4 (as table 1d), today's loops and the switch on, with
    /// and without the converging solver.
    #[test]
    fn solver_hold_the_glassy_soils_against_the_step() {
        println!("=== the glassy soils of denude's soil box against the step (x0.25, x1, x4: first step 10 yr, shortest 1 yr, share 5 %), the quantum carried or not ===");
        for (rn, rock) in rocks().into_iter().take(2) {
            for (cn, clim) in climates() {
                sol_head();
                for (mode, converge, hold) in [("today", false, false), ("hold", false, true), ("converge", true, false), ("converge+hold", true, true)] {
                    for f in [0.25, 1.0, 4.0] {
                        let set = Settings {
                            first_step_years: 10.0 * f,
                            min_step_years: 1.0 * f,
                            max_step_share: 0.05 * f,
                            model: ColumnModel { converge, hold, ..ColumnModel::DEEP },
                            ..Settings::default()
                        };
                        let o = go(&rock, &clim, &set, None);
                        sol_row(&format!("{rn}, {cn}, {mode} x{f}"), &o);
                        println!("      {:.2} s; {} soils, {} column steps, unmet {}", o.secs, o.d.soils, o.t.conv.steps, o.t.conv.unconverged_steps);
                    }
                }
            }
        }
    }

    /// The cost: CPU seconds of one land (one slab -> one soil), the soil alone and with the zone on (cold cache, the zone's run and its probes
    /// and then the soil on what it left), switch off and on.
    #[test]
    fn solver_2_the_cost_of_a_soil_and_a_zone() {
        let _g = zone_cache_lock();
        println!("=== cost: CPU seconds of one land (one slab -> one soil; with the zone: the zone's runs and then the soil), switch off and on ===");
        println!("{:<20} {:<12} | {:>8} {:>10} | {:>8} {:>10} | {:>6} {:>6}", "rock", "climate", "off soil", "off +zone", "ON soil", "ON +zone", "x soil", "x zone");
        for (rn, rock) in rocks() {
            for (cn, clim) in climates() {
                let mut v = Vec::new();
                for converge in [false, true] {
                    let soil_o = go(&rock, &clim, &set_of(converge), None);
                    zone_cache_clear();
                    let z = Settings { zone_m: ZONE_KAUAI_TYPICAL_M, ..set_of(converge) };
                    let zo = go(&rock, &clim, &z, None);
                    v.push((soil_o.secs, zo.secs, zo.d.zone_runs, zo.t.conv.unconverged_steps, zo.t.conv.steps));
                }
                println!(
                    "{:<20} {:<12} | {:>8.3} {:>10.3} | {:>8.3} {:>10.3} | {:>6.2} {:>6.2}   (zone runs {} / {}; steps unmet with the zone: {} of {} off, {} of {} on)",
                    rn, cn, v[0].0, v[0].1, v[1].0, v[1].1, v[1].0 / v[0].0.max(1e-9), v[1].1 / v[0].1.max(1e-9), v[0].2, v[1].2, v[0].3, v[0].4, v[1].3, v[1].4
                );
            }
        }
    }
}
