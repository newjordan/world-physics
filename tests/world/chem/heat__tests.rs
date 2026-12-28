use super::*;
use crate::world::chem::flex;
use crate::world::chem::layer::{Glass, Origin};
use crate::world::chem::mantle;
use crate::world::cosmos::{Cosmos, Disc};

// Reference numbers come from the source files named per test:
// source notes: heat-production.md, conductivity.md, geotherm.md,
// mcdonough-sun1995.md and tp-vs-heat.md (the ~20 TW). Every assertion is
// inside what a source states (a printed value to its printed rounding, or a
// stated range or spread); where the model is outside a source it is PRINTED
// with the source's number and not asserted, and the reason is in the test.

fn rel(a: f64, b: f64) -> f64 {
    (a - b).abs() / b.abs()
}

/// An Earth's weight, kg (`cosmos.rs` EARTH_KG: Wang, Lineweaver & Ireland).
const EARTH_KG: f64 = 5.9722e24;

fn aw(e: El) -> f64 {
    atomic_weight(e).unwrap()
}

/// Element moles of `mass_kg` of rock holding `u_ppm`, `th_ppm` (by mass) and
/// `k_pct` (wt% of the element), as whole moles.
fn el_of(u_ppm: f64, th_ppm: f64, k_pct: f64, mass_kg: f64) -> [i64; N_EL] {
    let mut el = [0i64; N_EL];
    el[El::U as usize] = (mass_kg * u_ppm * 1.0e-6 * 1.0e3 / aw(El::U)).round() as i64;
    el[El::Th as usize] = (mass_kg * th_ppm * 1.0e-6 * 1.0e3 / aw(El::Th)).round() as i64;
    el[El::K as usize] = (mass_kg * k_pct * 1.0e-2 * 1.0e3 / aw(El::K)).round() as i64;
    el
}

/// W/kg to the table's unit, 1e-13 cal/g/s (1 cal = 4.184 J, the source's own
/// "1 J = 0.239 cal" to 3 figures).
fn to_table_unit(w_per_kg: f64) -> f64 {
    w_per_kg / 4184.0 * 1.0e13
}

// ---- heat production ---------------------------------------------------------

#[test]
fn heat_per_kg_follows_ruedas_table_2_from_its_own_decay_energies() {
    // Ruedas Eq. 2: H = E_H lambda, per kg: E_H (J, Table 2) x ln2/(T1/2 yr)
    // / (u x 1.66053904e-27 kg), year = 31556926 s (Table 1). The four
    // stored specific heats must follow from the printed E_H and half-lives.
    let amu = 1.660539040e-27;
    let year = 31556926.0;
    for (n, e_h, name) in [(&K40, 1.084e-13, "40K"), (&TH232, 6.476e-12, "232Th"), (&U235, 7.110e-12, "235U"), (&U238, 7.634e-12, "238U")] {
        let lambda = LN_2 / (n.half_life_gyr * 1.0e9 * year);
        let h = e_h * lambda / (n.u_amu * amu);
        println!("{name}: E_H {e_h:e} J -> H {h:.4e} W/kg (Table 2: {:.4e})", n.h_w_per_kg);
        // E_H is printed to four figures.
        assert!(rel(h, n.h_w_per_kg) < 1.0e-3, "{name}");
    }
    // Ruedas section 4: the other half-lives (Boehnke & Harrison 2014) give
    // 2.6126e-5 (232Th, 14.13 Gy) and 5.69616e-4 (235U, 702.5 My), "other
    // parameters being equal": H goes as 1/T1/2.
    let th = TH232.h_w_per_kg * 14.0 / 14.13;
    let u5 = U235.h_w_per_kg * 0.704 / 0.7025;
    println!("alt half-lives: Th {th:.4e} (2.6126e-5), 235U {u5:.5e} (5.69616e-4)");
    assert!(rel(th, 2.6126e-5) < 1.0e-3);
    assert!(rel(u5, 5.69616e-4) < 1.0e-3);
}

#[test]
fn element_rows_match_ruedas_table_2_k_and_u() {
    // Table 2, "K (element)" 3.4302e-9 W/kg and "U (element)" 9.8314e-5 W/kg,
    // from Eq. 11, and 232Th's 2.6368e-5. One mole of each element, per kg of
    // the element.
    let k = power_w(Moles { k: 1.0, th: 0.0, u: 0.0 }, 0.0).total() / (aw(El::K) * 1.0e-3);
    let u = power_w(Moles { k: 0.0, th: 0.0, u: 1.0 }, 0.0).total() / (aw(El::U) * 1.0e-3);
    let th = power_w(Moles { k: 0.0, th: 1.0, u: 0.0 }, 0.0).total() / (aw(El::Th) * 1.0e-3);
    println!("per kg of element: K {k:.4e} (3.4302e-9), U {u:.4e} (9.8314e-5), Th {th:.4e} (2.6368e-5)");
    assert!(rel(k, 3.4302e-9) < 1.0e-3);
    assert!(rel(u, 9.8314e-5) < 1.0e-3);
    assert!(rel(th, 2.6368e-5) < 1.0e-3);
    // Present-day abundances are Table 2's.
    let (f40, f5, f8) = atom_fractions(0.0);
    assert!(rel(f40, 1.1668e-4) < 1.0e-12 && rel(f5, 0.0072045) < 1.0e-12 && rel(f8, 0.9927955) < 1.0e-12);
}

#[test]
fn nuclides_were_more_abundant_by_ruedas_section_4_factors() {
    // Ruedas section 4: "approximately 12, 1.25, 84, and 2 times higher" for
    // 40K, 232Th, 235U and 238U at the beginning of the Solar System (4.5
    // Gy). Printed to 2, 3, 2 and 1 figures: half a unit of the last one.
    let g = [growth(&K40, 4.5), growth(&TH232, 4.5), growth(&U235, 4.5), growth(&U238, 4.5)];
    println!("growth at 4.5 Gyr: 40K {:.2} (12), 232Th {:.3} (1.25), 235U {:.2} (84), 238U {:.3} (2)", g[0], g[1], g[2], g[3]);
    assert!((g[0] - 12.0).abs() <= 0.5);
    assert!((g[1] - 1.25).abs() <= 0.005);
    assert!((g[2] - 84.0).abs() <= 0.5);
    assert!((g[3] - 2.0).abs() <= 0.5);
    // The abundances renormalise within the element and stay fractions.
    for age in [0.0, 1.0, 2.5, 4.5, 4.567] {
        let (f40, f5, f8) = atom_fractions(age);
        assert!(f40 > 0.0 && f40 < 1.0);
        assert!((f5 + f8 - 1.0).abs() < 1.0e-12);
    }
    let (f40, f5, _) = atom_fractions(4.567);
    println!("at 4.567 Gyr: 40K/K {f40:.4e}, 235U/U {f5:.4} (cosmos.rs: one part in 680 of K, a quarter of U)");
}

#[test]
fn the_same_rock_made_more_heat_in_the_past() {
    let el = el_of(0.0203, 0.0795, 0.0240, 1.0e12);
    let h0 = heat_production_w_per_kg(&el, 1.0e12, 0.0);
    println!("primitive mantle, W/kg by age (Gyr): now {h0:.3e}");
    let mut last = h0;
    for age in [1.0, 2.0, 3.0, 4.0, 4.5] {
        let h = heat_production_w_per_kg(&el, 1.0e12, age);
        println!("  {age} Gyr ago: {h:.3e} ({:.2}x)", h / h0);
        assert!(h > last);
        last = h;
    }
    assert_eq!(heat_production_w_per_kg(&el, 0.0, 0.0), 0.0);
    // Decay forward from a birth stock gives less than the stock's heat at
    // birth, and the same for no time between.
    let m = Moles::of(&el);
    assert_eq!(power_decayed_w(m, 3.0, 3.0), power_w(m, 3.0));
    assert!(power_decayed_w(m, 3.0, 0.0).total() < power_w(m, 3.0).total());
}

#[test]
fn rock_heat_production_beside_robertson_table_17() {
    // Robertson 1988 Table 17 (image-checked): median U, Th, K of "average"
    // rocks and their heat generation, 1e-13 cal/g/s. Each rock's heat is
    // computed here from its own U, Th, K by the Ruedas rates. The tolerance
    // is set by the source: half a unit of the printed last digit plus 4.5%,
    // the largest disagreement between Ruedas's rates and the Wetherill
    // element rates the report converts with (K: 3.43e-9 against 3.58e-9
    // W/kg, +4.4%).
    const WETH_U: f64 = 0.231e-7; // cal/g/s per g of U (Robertson p. 96)
    const WETH_TH: f64 = 0.634e-8;
    const WETH_K: f64 = 0.856e-12;
    let wetherill = |u: f64, th: f64, k: f64| (u * 1e-6 * WETH_U + th * 1e-6 * WETH_TH + k * 1e-2 * WETH_K) * 1.0e13;
    // (rock, U ppm, Th ppm, K %, printed heat, half a unit of its last digit)
    let rows: [(&str, f64, f64, f64, f64, f64); 15] = [
        ("silicic igneous (granite)", 3.9, 16.0, 4.5, 2.39, 0.005),
        ("granodiorite", 2.3, 9.0, 2.6, 1.33, 0.005),
        ("diorite", 1.7, 7.0, 1.1, 0.93, 0.005),
        ("mafic igneous (basalt)", 0.5, 2.0, 0.3, 0.27, 0.005),
        ("eclogite", 0.3, 0.5, 0.3, 0.11, 0.005),
        ("peridotite", 0.02, 0.06, 0.001, 0.008, 0.0005),
        ("dunite", 0.001, 0.004, 0.001, 0.0003, 0.00005),
        ("upper continental crust", 2.8, 11.0, 3.4, 1.6, 0.05),
        ("whole continental crust", 1.2, 5.0, 2.0, 0.77, 0.005),
        ("lunar highlands", 3.7, 14.0, 0.4, 1.76, 0.005),
        ("lunar maria", 0.8, 3.0, 2.4, 0.39, 0.005),
        ("shale and sandstone", 3.7, 12.0, 2.7, 1.85, 0.005),
        ("limestone", 2.2, 1.0, 0.3, 0.60, 0.005),
        ("quartzite", 3.0, 1.0, 1.4, 0.88, 0.005),
        ("oceanic red clay", 4.0, 7.0, 2.5, 1.58, 0.005),
    ];
    let mass = 1.0e12; // kg: whole moles of the trace rows stay exact enough
    let mut inconsistent = Vec::new();
    println!("rock                       printed   Ruedas  Wetherill(source rates)");
    for &(name, u, th, k, printed, half) in &rows {
        let el = el_of(u, th, k, mass);
        let mine = to_table_unit(heat_production_w_per_kg(&el, mass, 0.0));
        let weth = wetherill(u, th, k);
        println!("{name:26} {printed:8.4} {mine:8.4} {weth:8.4}");
        // The model against the source's own rates on the source's own
        // composition, for every row: only the two sets of element rates
        // differ.
        assert!((mine - weth).abs() <= 0.045 * weth + 1.0e-9, "{name}: {mine} vs the source's rates {weth}");
        if (weth - printed).abs() <= half + 0.045 * printed {
            assert!((mine - printed).abs() <= half + 0.045 * printed, "{name}: {mine} vs printed {printed}");
        } else {
            inconsistent.push(name);
        }
    }
    // Three printed heats (eclogite, dunite, lunar maria) disagree with the
    // report's own element rates applied to the report's own printed U, Th
    // and K, by 15%, 90% and 49% (the Wetherill column): the table is
    // internally inconsistent there (the transcription was checked against
    // the page image), so those rows are not asserted against the printed
    // heat, only against the source's rates above.
    println!("rows whose printed heat disagrees with the report's own rates: {inconsistent:?}");
    assert_eq!(inconsistent, vec!["eclogite", "dunite", "lunar maria"]);
}

#[test]
fn bulk_silicate_earth_heat_is_about_20_tw() {
    // McDonough & Sun 1995 primitive mantle (mcdonough-sun1995.md): K 240 ppm,
    // U 20.3 ppb, Th 79.5 ppb. The source for the total: Korenaga 2006 quoting
    // M&S95, "the radiogenic heat production of the bulk silicate Earth
    // (mantle + continental crust) is ~20 TW" (tp-vs-heat.md, lines 160-170).
    // The bulk silicate Earth's mass: Earth's 5.9722e24 kg (`cosmos.rs`
    // EARTH_KG) less a core of 0.325 of it (`cosmos.rs` Home.core "ours:
    // 325"). judgment: that core share, not from a read source's table.
    let bse_kg = EARTH_KG * (1.0 - 0.325);
    let el = el_of(0.0203, 0.0795, 0.0240, 1.0e12);
    let w_per_kg = heat_production_w_per_kg(&el, 1.0e12, 0.0);
    let tw = w_per_kg * bse_kg / 1.0e12;
    println!("BSE: {w_per_kg:.4e} W/kg x {bse_kg:.4e} kg = {tw:.2} TW (source: ~20 TW)");
    // "~20" is two figures: half a unit of the last.
    assert!((tw - 20.0).abs() <= 0.5);
    // The same by the wide (planet-sized) path: the planet's moles in i128.
    let mut wide = [0i128; N_EL];
    for i in 0..N_EL {
        wide[i] = el[i] as i128 * 1_000_000;
    }
    let w_wide = heat_production_w_per_kg_wide(&wide, 1.0e18, 0.0);
    assert!(rel(w_wide, w_per_kg) < 1.0e-12);
    // The cosmos's own number for our world (`cosmos::OUR_FIRE`, thousand
    // million watts).
    println!("cosmos OUR_FIRE for our world: {:.1} TW", crate::world::cosmos::OUR_FIRE as f64 / 1000.0);
}

#[test]
fn seed_22_silicate_stock_heat_against_the_cosmos_fire() {
    // The whole silicate stock of seed 22 on the Sossi 2022 disc
    // (`mantle::silicate_stock`, pico-Earths of each element), its K, Th, U
    // turned to moles, against the cosmos's own "fire in its deep"
    // (`Home.fire`, thousand-million watts = GW) for the same rock.
    //
    // Different rules, the same physics:
    //  - The cosmos treats the stock as the element weights AT BIRTH, splits
    //    the uranium 0.758/0.242 into 238U/235U and gives 40K 1.47e-3 of K
    //    (cosmos.rs `fire`), decays each nuclide for the star's age with
    //    `decayed` (a 17-step table of 2^(-k/16), interpolated) and multiplies
    //    by a rounded GW per pico-Earth (565, 3398, 1577, 1744 per 1000) and
    //    its own half-lives (4468, 704, 14,050, 1251 My).
    //  - Here: the same birth stock, its isotopes grown back from today's
    //    natural abundances (`atom_fractions`), decayed with exp, Ruedas
    //    2017 heats and half-lives (4468, 704, 14,000, 1248 My), moles of
    //    each nuclide by its atomic mass.
    //  - `as today` below reads the same numbers as the element totals now
    //    (the rule `heat_production_w_per_kg` uses on a layer's present
    //    composition): no decay is applied, so it is the larger by the Th and
    //    U that decay would have taken since birth.
    let c = Cosmos::of_with(22, Disc::Sossi2022);
    let b = &c.bodies[c.home.index];
    let stock = mantle::silicate_stock(b);
    let mol = |e: El| stock[e as usize] as f64 * 1.0e-12 * EARTH_KG * 1.0e3 / aw(e);
    let m = Moles { k: mol(El::K), th: mol(El::Th), u: mol(El::U) };
    let age_gyr = c.star.age as f64 / 1000.0;
    let born = power_decayed_w(m, age_gyr, 0.0);
    let as_today = power_w(m, 0.0);
    let fire = c.home.fire;
    let gw = |w: f64| w / 1.0e9;
    println!("seed 22: star age {} My; stock K {:.3e} mol, Th {:.3e} mol, U {:.3e} mol", c.star.age, m.k, m.th, m.u);
    println!("nuclide        this module (born, decayed)   cosmos fire (GW)   ratio");
    for (name, mine, theirs) in [
        ("238U (+234U)", gw(born.u238), fire.heavy_uranium),
        ("235U", gw(born.u235), fire.light_uranium),
        ("232Th", gw(born.th232), fire.thorium),
        ("40K", gw(born.k40), fire.potassium),
    ] {
        println!("{name:12} {mine:14.1} GW {theirs:16} GW {:9.4}", mine / theirs as f64);
    }
    let (mine, theirs) = (gw(born.total()), fire.all() as f64);
    println!("total        {mine:14.1} GW {theirs:16.1} GW {:9.4}", mine / theirs);
    println!("as today (stock read as the present element totals): {:.1} GW ({:.4} of the cosmos fire)", gw(as_today.total()), gw(as_today.total()) / theirs);
    println!("home heat (cosmos, thousandths of ours per area): {}", c.home.heat);
    // Same physics, different vintages of constants: Ruedas's 40K is 1.5%
    // lower than the cosmos's 0.1744 GW per pico-Earth, the others within
    // 0.5%. The sum is asserted to agree to 3%.
    assert!(rel(mine, theirs) < 0.03);
}

// ---- conductivity ------------------------------------------------------------

/// A layer of `vol_cm3` of the given volume fractions of phases.
fn rock(fracs: &[(Phase, f64)], vol_cm3: f64) -> Layer {
    let mut l = Layer::new(Origin::Intruded, 0);
    for &(p, f) in fracs {
        let mol = (f * vol_cm3 / molar_volume(p).unwrap()).round() as i64;
        l.add(p, mol).unwrap();
    }
    l
}

/// A layer with `u_ppm` and `th_ppm` (by mass) held as a trace glass (the
/// phases hold no Th or U).
fn with_trace(mut l: Layer, u_ppm: f64, th_ppm: f64) -> Layer {
    let mass_g = l.mass_g();
    let mut g = Glass::default();
    g.el[El::U as usize] = (mass_g * u_ppm * 1.0e-6 / aw(El::U)).round() as i64;
    g.el[El::Th as usize] = (mass_g * th_ppm * 1.0e-6 / aw(El::Th)).round() as i64;
    l.add_glass(&g).unwrap();
    l
}

const GRANITE: [(Phase, f64); 5] =
    [(Phase::Quartz, 0.30), (Phase::KFeldspar, 0.33), (Phase::Albite, 0.27), (Phase::Anorthite, 0.05), (Phase::Muscovite, 0.05)];
const BASALT: [(Phase, f64); 5] =
    [(Phase::Anorthite, 0.35), (Phase::Albite, 0.15), (Phase::Diopside, 0.40), (Phase::Enstatite, 0.05), (Phase::Forsterite, 0.05)];
const PYROXENITE: [(Phase, f64); 2] = [(Phase::Diopside, 0.5), (Phase::Enstatite, 0.5)];
const AMPHIBOLITE: [(Phase, f64); 3] = [(Phase::Tremolite, 0.5), (Phase::Anorthite, 0.3), (Phase::Albite, 0.2)];
const PERIDOTITE: [(Phase, f64); 3] = [(Phase::Forsterite, 0.60), (Phase::Enstatite, 0.25), (Phase::Diopside, 0.15)];

fn k_cu(fracs: &[(Phase, f64)], t_k: f64) -> f64 {
    conductivity(&rock(fracs, 1.0e12), t_k).unwrap().k_w_m_k / CU_W_M_K
}

#[test]
fn mineral_mix_conductivity_beside_robertson_and_blackwell() {
    // Robertson, the geometric mix (Eq. 4) at 300 K, dense rock, all of it
    // weighed.
    let c = conductivity(&rock(&BASALT, 1.0e12), 300.0).unwrap();
    assert_eq!(c.unweighed, 0.0);
    // Basalt: "the fully solid intrinsic K = 6.1 CU" for 5% olivine (the
    // report's calculated and observed value). The tolerance is the spread
    // the report itself gives between its mixing rules (parallel, series,
    // their mean, geometric): 10%.
    let basalt = k_cu(&BASALT, 300.0);
    println!("basalt mix {basalt:.2} CU (Robertson: 6.1 intrinsic)");
    assert!(rel(basalt, 6.1) <= 0.10);
    // Pyroxenite, Table 1: 10.3 CU mean (10.1-10.5), 2 samples.
    let pyx = k_cu(&PYROXENITE, 300.0);
    println!("pyroxenite mix {pyx:.2} CU (Table 1: 10.3, range 10.1-10.5)");
    assert!(rel(pyx, 10.3) <= 0.05);
    // Amphibolite, Table 1: mean 6.92, range 6.1-9.1.
    let amph = k_cu(&AMPHIBOLITE, 300.0);
    println!("amphibolite mix {amph:.2} CU (Table 1: 6.92, range 6.1-9.1)");
    assert!((6.1..=9.1).contains(&amph));
    // Granite against Blackwell's two values: "6.5 x 10^-3 cal/cm sec C" for
    // the upper crust and "7.0" for the average of ~100 plutonic sites in the
    // United States, within 5% of the pair.
    let gran = k_cu(&GRANITE, 300.0);
    println!("granite mix {gran:.2} CU (Blackwell 1971: 6.5 model, 7.0 plutonic mean)");
    assert!(gran >= 6.5 * 0.95 && gran <= 7.0 * 1.05);
    // Gabbro, Table 1: 4.93 CU (4.60-5.45), 3 samples: the geometric mean of
    // the quoted mineral values is higher (plagioclase 4 x pyroxene 10); the
    // report's thermal-impedance factors for dense rock (0.62-0.95, Eq. 5)
    // are not applied here, so this is PRINTED and not asserted.
    let gabbro = k_cu(&[(Phase::Anorthite, 0.5), (Phase::Diopside, 0.35), (Phase::Enstatite, 0.15)], 300.0);
    println!("gabbro mix {gabbro:.2} CU (Table 1: 4.93, range 4.60-5.45; Eq. 5 impedance not applied)");
    // The same granite at 300 C: Blackwell's lower crust "5.0 x 10^-3 ...
    // about the value for gabbro or granite of temperatures above 200-300 C";
    // within the 10% used for basalt above.
    let hot = k_cu(&GRANITE, 573.15);
    println!("granite mix at 300 C {hot:.2} CU (Blackwell lower crust: 5.0)");
    assert!(rel(hot, 5.0) <= 0.10);
    // Layer conductivity is in W/m/K: Blackwell's 6.5 CU is 2.72 W/m/K.
    assert!(rel(6.5 * CU_W_M_K, 2.7196) < 1.0e-4);
}

#[test]
fn conductivity_falls_with_temperature_as_robertson_states() {
    // "The thermal conductivity K of most rocks decreases with increase in
    // temperature T, about -30 percent from 0 to 100 C for rocks rich in
    // quartz, calcite, and olivine": the three minerals' own drops bracket
    // the -30%.
    let drop = |p: Phase| mineral_k_at_cu(p, 373.15).unwrap() / mineral_k_at_cu(p, 273.15).unwrap() - 1.0;
    let (q, cc, ol) = (drop(Phase::Quartz), drop(Phase::Calcite), drop(Phase::Forsterite));
    println!("0 -> 100 C: quartz {:.1}%, calcite {:.1}%, olivine {:.1}% (source: about -30%)", 100.0 * q, 100.0 * cc, 100.0 * ol);
    let lo = q.min(cc).min(ol);
    let hi = q.max(cc).max(ol);
    assert!(lo <= -0.30 && hi >= -0.30 && hi < 0.0);
    // "The K of plagioclase and microcline is roughly constant with T."
    let flat = |p: Phase| (mineral_k_at_cu(p, 373.15).unwrap() / mineral_k_at_cu(p, 273.15).unwrap() - 1.0).abs();
    println!("0 -> 100 C: albite {:.1}%, anorthite {:.1}%, microcline {:.1}%", 100.0 * flat(Phase::Albite), 100.0 * flat(Phase::Anorthite), 100.0 * flat(Phase::KFeldspar));
    for p in [Phase::Albite, Phase::Anorthite, Phase::KFeldspar] {
        assert!(flat(p) < 0.10);
    }
    // Robertson's printed mechanisms do not join where their ranges meet
    // (Tables 4 and 5 transcribed here for the 200 C edge, 473.15 K): the
    // reason only the phonon entry is used. K0 (CU) and E (meV), phonon then
    // imperfection.
    let edge = |ph: (f64, f64), im: (f64, f64)| {
        let kt = 1.380649e-23 * 473.15;
        let at = |(k0, e): (f64, f64)| k0 * exp(-e * 1.0e-3 * 1.6022e-19 / kt);
        (at(ph), at(im))
    };
    let micro = edge((5.0, 5.0), (3.0, 30.0));
    let olivine = edge((5.0, -20.0), (5.0, -30.0));
    let quartz = edge((5.0, -40.0), (3.0, -50.0));
    println!("at 200 C, phonon vs imperfection entries (CU): microcline {:.2} / {:.2}, olivine {:.2} / {:.2}, quartz {:.2} / {:.2}", micro.0, micro.1, olivine.0, olivine.1, quartz.0, quartz.1);
    assert!(micro.0 / micro.1 > 3.0);
    // The phonon form, held to 600 C: monotone down for the minerals Table 4
    // gives a negative E, and microcline's rise (E = +5 meV) under 15% from 0
    // to 600 C (printed).
    for p in [Phase::Quartz, Phase::Calcite, Phase::Forsterite, Phase::Enstatite] {
        assert!(mineral_k_at_cu(p, 600.0).unwrap() > mineral_k_at_cu(p, 900.0).unwrap());
        assert!(mineral_k_at_cu(p, 300.0).unwrap() > mineral_k_at_cu(p, 600.0).unwrap());
    }
    println!("microcline 0 -> 600 C: {:+.1}%", 100.0 * (mineral_k_at_cu(Phase::KFeldspar, 873.15).unwrap() / mineral_k_at_cu(Phase::KFeldspar, 273.15).unwrap() - 1.0));
    // Quoted 300 K values are kept exactly.
    assert_eq!(mineral_k_at_cu(Phase::Quartz, T_REF_K).unwrap(), 18.0);
    // Pores: water raises, air lowers, never below air.
    let mut l = rock(&GRANITE, 1.0e12).with_texture(100, 6);
    let k_dry = conductivity(&l, 300.0).unwrap().k_w_m_k;
    l.pore_water = (0.10_f64 * 1.0e12 / 18.015).round() as i64; // 10% of the volume as water
    let k_wet = conductivity(&l, 300.0).unwrap().k_w_m_k;
    let k_solid = conductivity(&rock(&GRANITE, 1.0e12), 300.0).unwrap().k_w_m_k;
    println!("granite 10% porosity: dry {k_dry:.2}, water-filled {k_wet:.2}, solid {k_solid:.2} W/m/K");
    assert!(k_dry < k_wet && k_wet < k_solid);
}

#[test]
fn conductivity_leaves_out_what_no_source_weighs() {
    // Halite has no sourced conductivity: it is left out and its volume
    // share reported; a layer of nothing but it has none.
    let mut l = rock(&[(Phase::Quartz, 0.5)], 1.0e12);
    l.add(Phase::Halite, (0.5e12 / molar_volume(Phase::Halite).unwrap()).round() as i64).unwrap();
    let c = conductivity(&l, 300.0).unwrap();
    assert!((c.unweighed - 0.5).abs() < 1.0e-6);
    assert!(rel(c.k_w_m_k / CU_W_M_K, 18.0) < 1.0e-9);
    let salt = rock(&[(Phase::Halite, 1.0)], 1.0e12);
    assert!(conductivity(&salt, 300.0).is_none());
    // The trace glass (Th, U: almost no volume) leaves the mix intact.
    let g = with_trace(rock(&GRANITE, 1.0e12), 3.0, 10.0);
    assert!(conductivity(&g, 300.0).unwrap().unweighed < 1.0e-4);
}

// ---- heat capacity -----------------------------------------------------------

#[test]
fn forsterite_heat_capacity_matches_robie_hemingway() {
    // ds62-format.md section 5: Robie & Hemingway 1995 (USGS Bull. 2131)
    // forsterite Cp 118.61, 148.28, 175.14, 187.92 J/mol/K at 298.15, 500,
    // 1000, 1500 K; the ds62 polynomial "agrees within 0.5%".
    for (t, rh) in [(298.15, 118.61), (500.0, 148.28), (1000.0, 175.14), (1500.0, 187.92)] {
        let cp = mineral_cp_j_mol_k(Phase::Forsterite, t).unwrap();
        println!("forsterite Cp({t}) = {cp:.2} (R&H {rh})");
        assert!(rel(cp, rh) <= 0.005);
    }
    // ds62-format.md section 1: 118.67 J/mol/K at 298.15 K from the same record.
    assert!(rel(mineral_cp_j_mol_k(Phase::Forsterite, 298.15).unwrap(), 118.67) < 5.0e-4);
}

#[test]
fn rock_heat_capacity_is_the_mass_weighted_mineral_mean() {
    // Goranson's rock values (Robertson Table 12, whose first value column is
    // unlabelled; by its values room temperature): granite 0.65-0.80, basalt
    // 0.85, gabbro 0.72 kJ/kg/K. PRINTED beside the ds62 mix, not asserted:
    // the column's temperature is not stated in the extract.
    for (name, fr) in [("granite", &GRANITE[..]), ("basalt", &BASALT[..]), ("peridotite", &PERIDOTITE[..])] {
        let l = rock(fr, 1.0e12);
        let (cp, skipped) = specific_heat(&l, 300.0).unwrap();
        let (cp600, _) = specific_heat(&l, 600.0).unwrap();
        println!("{name}: Cp {cp:.0} J/kg/K at 300 K, {cp600:.0} at 600 K, unweighed mass {skipped:.3}");
        assert!(skipped < 1.0e-9);
        assert!(cp600 > cp && cp > 600.0 && cp < 1300.0);
    }
    // One mineral alone is its molar Cp over its molar mass.
    let q = rock(&[(Phase::Quartz, 1.0)], 1.0e12);
    let (cp, _) = specific_heat(&q, 500.0).unwrap();
    let want = mineral_cp_j_mol_k(Phase::Quartz, 500.0).unwrap() / (molar_mass(Phase::Quartz) * 1.0e-3);
    assert!(rel(cp, want) < 1.0e-9);
    // Diffusivity: the report's Table 13 gives granite 1.6e-6, basalt 0.9e-6,
    // peridotite 1.7e-6 m2/s (low-precision, room T): printed.
    for (name, fr, table) in [("granite", &GRANITE[..], 1.6e-6), ("basalt", &BASALT[..], 0.9e-6), ("peridotite", &PERIDOTITE[..], 1.7e-6)] {
        let kappa = diffusivity(&rock(fr, 1.0e12), 300.0).unwrap();
        println!("{name}: diffusivity {kappa:.2e} m2/s (Robertson Table 13: {table:.1e})");
        assert!(kappa > 0.0);
    }
}

// ---- the geotherm: continental ----------------------------------------------

const HFU: f64 = 0.04184; // W/m2 per 1e-6 cal/cm2/s: Blackwell's hfu, 1 cal = 4.184 J
const HGU: f64 = 0.4184e-6; // W/m3 per 1e-13 cal/cm3/s: Blackwell's hgu

fn cu(x: f64) -> f64 {
    x * CU_W_M_K
}

/// Blackwell 1971 Table 2 depths: 5, 10, ... 50 km.
const BW_DEPTHS_KM: [f64; 10] = [5.0, 10.0, 15.0, 20.0, 25.0, 30.0, 35.0, 40.0, 45.0, 50.0];

/// Blackwell Table 1 models 1 (name, Q_surf hfu, z layer 2 km, z Moho km,
/// mantle heat flow hfu) and their Table 2 temperatures, C.
type Model1 = (&'static str, f64, f64, f64, f64, [f64; 10]);
const BLACKWELL_1: [Model1; 3] = [
    ("Sierra Nevada 1", 0.95, 10.0, 40.0, 0.42, [63.0, 105.0, 147.0, 189.0, 231.0, 273.0, 315.0, 357.0, 399.0, 441.0]),
    ("Eastern US 1", 1.20, 8.0, 35.0, 0.78, [82.0, 153.0, 230.0, 308.0, 385.0, 463.0, 541.0, 618.0, 696.0, 773.0]),
    ("Basin and Range 1", 1.90, 10.0, 30.0, 1.37, [136.0, 252.0, 389.0, 526.0, 663.0, 800.0, 937.0, 1074.0, 1211.0, 1348.0]),
];

fn blackwell_slabs(z2_km: f64, z_moho_km: f64) -> [Slab; 2] {
    // Surface heat generation 5.3 hgu in layer 1, none in layer 2;
    // conductivities 6.5 and 5.0 x 10^-3 cal/cm s C.
    [
        Slab { thickness_m: z2_km * 1.0e3, k_w_m_k: cu(6.5), a_w_m3: 5.3 * HGU },
        Slab { thickness_m: (z_moho_km - z2_km) * 1.0e3, k_w_m_k: cu(5.0), a_w_m3: 0.0 },
    ]
}

#[test]
fn two_layer_geotherm_reproduces_blackwell_table_2() {
    // Blackwell 1971 Tables 1-2 (image-checked), surface temperature 0 C;
    // below the Moho the lower crust's k and no heat sources. The printed
    // temperatures are whole degrees (half a degree), and the conversion
    // constants (1 cal = 4.184 J) can add a few tenths: asserted to 1 C.
    for (name, q_hfu, z2, z_moho, q_mantle, table) in BLACKWELL_1 {
        let g = solve_slabs(&blackwell_slabs(z2, z_moho), Boundary::SurfaceFlux(q_hfu * HFU), 273.15).unwrap();
        let mut worst = 0.0f64;
        for (i, &z_km) in BW_DEPTHS_KM.iter().enumerate() {
            worst = worst.max((g.temperature_k(z_km * 1.0e3) - 273.15 - table[i]).abs());
        }
        let moho_c = g.temperature_k(z_moho * 1.0e3) - 273.15;
        let q = g.foot.2 / HFU;
        println!(
            "{name}: surface heat flow {:.1} mW/m2; Moho {z_moho} km {moho_c:.0} C; mantle heat flow {q:.3} hfu (Table 1: {q_mantle}); worst |dT| vs Table 2 {worst:.2} C",
            q_hfu * HFU * 1e3
        );
        assert!(worst <= 1.0, "{name}: {worst}");
        // Table 1 prints the mantle heat flow to 0.01 hfu.
        assert!((q - q_mantle).abs() <= 0.005 + 0.005, "{name}: {q}");
    }
}

#[test]
fn exponential_crust_reproduces_blackwell_models_4() {
    // Table 1 models 4: one exponential crust, k 6.5, A0 5.3 hgu, b 10 / 7.5 /
    // 9.4 km (p. 172), Q0 = Q_surf - A0 b (Eq. 1), Table 2 columns SN-4,
    // EUS-4, BR-4; below the Moho the lower crust's k = 5.0 and no sources.
    // Sierra Nevada and Eastern US agree to the printed whole degrees (1 C).
    // Basin and Range is off by up to 2.95 C at 50 km: its printed Q_surf
    // (1.90, three figures) is a rounded input, and 0.005 hfu of it moves the
    // temperature by 0.005 hfu x (thermal resistance down to the depth), so
    // that case is asserted to half a degree plus that rounding envelope.
    let cases: [(&str, f64, f64, f64, f64, [f64; 10]); 3] = [
        ("Sierra Nevada 4", 0.95, 10.0, 40.0, 0.43, [64.0, 116.0, 160.0, 200.0, 236.0, 271.0, 305.0, 339.0, 381.0, 424.0]),
        ("Eastern US 4", 1.20, 7.5, 35.0, 0.81, [84.0, 157.0, 225.0, 290.0, 353.0, 415.0, 478.0, 558.0, 639.0, 719.0]),
        ("Basin and Range 4", 1.90, 9.4, 30.0, 1.42, [138.0, 263.0, 381.0, 494.0, 605.0, 715.0, 857.0, 999.0, 1140.0, 1282.0]),
    ];
    for (name, q_hfu, b_km, z_moho_km, q_mantle_hfu, table) in cases {
        let (a0, b) = (5.3 * HGU, b_km * 1.0e3);
        let q0 = q_hfu * HFU - a0 * b; // Eq. 1
        assert!((exponential_surface_flux(q0, a0, b) - q_hfu * HFU).abs() < 1.0e-12);
        let zm = z_moho_km * 1.0e3;
        let q_m = q0 + a0 * b * exp(-zm / b);
        let t_at = |z: f64| {
            if z <= zm {
                exponential_crust_t_k(z, 273.15, q0, a0, b, cu(6.5))
            } else {
                exponential_crust_t_k(zm, 273.15, q0, a0, b, cu(6.5)) + q_m * (z - zm) / cu(5.0)
            }
        };
        let mut worst = 0.0f64;
        let mut inside = true;
        for (i, &z_km) in BW_DEPTHS_KM.iter().enumerate() {
            let z = z_km * 1.0e3;
            let dt = (t_at(z) - 273.15 - table[i]).abs();
            worst = worst.max(dt);
            // The resistance down to z: k 6.5 to the Moho, 5.0 below.
            let resist = z.min(zm) / cu(6.5) + (z - zm).max(0.0) / cu(5.0);
            let envelope = 0.5 + 0.005 * HFU * resist;
            let allowed = if name.starts_with("Basin") { envelope } else { 1.0 };
            inside &= dt <= allowed;
        }
        println!(
            "{name}: Q0 {:.3} hfu; Moho {z_moho_km} km {:.0} C; flux at Moho {:.3} hfu (Table 1: {q_mantle_hfu}); worst |dT| {worst:.2} C",
            q0 / HFU,
            t_at(zm) - 273.15,
            q_m / HFU
        );
        assert!(inside, "{name}: worst {worst}");
        assert!((q_m / HFU - q_mantle_hfu).abs() <= 0.01);
    }
}

#[test]
fn many_thin_slabs_converge_to_the_exponential_crust() {
    // The exact piecewise solution against the closed form: 400 slabs whose
    // A is the mean of A0 exp(-z/b) over each (exact integral), same k.
    let (a0, b, k, q0) = (5.3 * HGU, 7.5e3, cu(6.5), 0.8025 * HFU);
    let n = 400;
    let h = 35.0e3 / n as f64;
    let slabs: Vec<Slab> = (0..n)
        .map(|i| {
            let (z0, z1) = (i as f64 * h, (i + 1) as f64 * h);
            let mean_a = a0 * b * (exp(-z0 / b) - exp(-z1 / b)) / h;
            Slab { thickness_m: h, k_w_m_k: k, a_w_m3: mean_a }
        })
        .collect();
    let g = solve_slabs(&slabs, Boundary::SurfaceFlux(q0 + a0 * b), 273.15).unwrap();
    let mut worst = 0.0f64;
    for z in [3.0e3, 10.0e3, 22.0e3, 35.0e3] {
        worst = worst.max((g.temperature_k(z) - exponential_crust_t_k(z, 273.15, q0, a0, b, k)).abs());
    }
    println!("400 slabs vs closed form: worst {worst:.5} K");
    assert!(worst < 0.1);
}

#[test]
fn base_temperature_boundary_returns_the_same_column() {
    let slabs = [
        Slab { thickness_m: 8.0e3, k_w_m_k: cu(6.5), a_w_m3: 5.3 * HGU },
        Slab { thickness_m: 27.0e3, k_w_m_k: cu(5.0), a_w_m3: 0.2 * HGU },
    ];
    let a = solve_slabs(&slabs, Boundary::SurfaceFlux(1.2 * HFU), 273.15).unwrap();
    let b = solve_slabs(&slabs, Boundary::BaseTemperature(a.foot.1), 273.15).unwrap();
    assert!((a.q_surface() - b.q_surface()).abs() < 1.0e-12);
    for z in [1.0e3, 8.0e3, 20.0e3, 35.0e3, 50.0e3] {
        assert!((a.temperature_k(z) - b.temperature_k(z)).abs() < 1.0e-6);
    }
    // Energy: the heat out at the top less the heat out at the foot is the
    // heat produced between them.
    let produced: f64 = slabs.iter().map(|s| s.a_w_m3 * s.thickness_m).sum();
    assert!((a.q_surface() - a.foot.2 - produced).abs() < 1.0e-12);
    // Flux is continuous across the interface and the profile has no kink in T.
    let z = 8.0e3;
    assert!((a.temperature_k(z - 1.0e-6) - a.temperature_k(z + 1.0e-6)).abs() < 1.0e-6);
    assert!((a.flux(z - 1.0e-6) - a.flux(z + 1.0e-6)).abs() < 1.0e-9);
    // Bad slabs are refused.
    assert!(solve_slabs(&[Slab { thickness_m: 1.0, k_w_m_k: 0.0, a_w_m3: 0.0 }], Boundary::SurfaceFlux(0.05), 273.15).is_none());
    assert!(solve_slabs(&[], Boundary::BaseTemperature(900.0), 273.15).is_none());
}

#[test]
fn a_column_of_layers_gets_its_geotherm_from_its_own_rock() {
    // Upper crust granite with Table 17's silicic U and Th (3.9, 16 ppm),
    // lower crust mafic (0.5, 2), mantle peridotite (0.02, 0.06): thicknesses
    // 12, 23 and 30 km over a 1 km2 footprint. K comes from the K-feldspar
    // and mica of the phases; U and Th ride in a trace glass.
    let area = 1.0e6;
    let vol = |h_m: f64| area * h_m * 1.0e6; // cm3
    let column = [
        with_trace(rock(&GRANITE, vol(12.0e3)), 3.9, 16.0),
        with_trace(rock(&BASALT, vol(23.0e3)), 0.5, 2.0),
        with_trace(rock(&PERIDOTITE, vol(30.0e3)), 0.02, 0.06),
    ];
    for (l, h) in column.iter().zip([12.0e3, 23.0e3, 30.0e3]) {
        let t = island::bulk_volume_m3(l) / area;
        assert!(rel(t, h) < 1.0e-4, "thickness {t} vs {h}");
    }
    // Each layer's own heat, beside Table 17's rows (printed: K here comes
    // from the minerals, not the table).
    for (name, l, table) in [("granite", &column[0], 2.39), ("mafic", &column[1], 0.27), ("peridotite", &column[2], 0.008)] {
        let h = to_table_unit(layer_heat_w_per_kg(l, 0.0));
        let a = layer_heat_w_per_m3(l, 0.0);
        println!("{name}: {h:.4} x1e-13 cal/g/s (Table 17 rock: {table}), {:.3} uW/m3, density {:.0}", a * 1e6, bulk_density_kg_m3(l));
        assert!((a - layer_heat_w_per_kg(l, 0.0) * bulk_density_kg_m3(l)).abs() < 1.0e-15);
    }
    let set = Setting::new(area, Boundary::SurfaceFlux(0.060), 288.0);
    let g = geotherm_of(&column, &set).unwrap();
    let pts = g.points(5.0e3);
    println!("column geotherm (surface flux 60 mW/m2, 288 K): depth km -> T K");
    for (z, t) in &pts {
        println!("  {:6.1} {:8.1}", z / 1e3, t);
    }
    // Monotonic, finite, starts at the surface temperature.
    assert_eq!(pts[0], (0.0, 288.0));
    assert!(pts.windows(2).all(|w| w[1].0 > w[0].0 && w[1].1 > w[0].1));
    // Energy balance across the column, exactly.
    let produced: f64 = g.slabs.iter().map(|s| s.a_w_m3 * s.thickness_m).sum();
    assert!((g.q_surface() - g.foot.2 - produced).abs() < 1.0e-12);
    // Each layer's k is the layer's conductivity at its own mean temperature.
    let mut z = 0.0;
    for (l, s) in column.iter().zip(&g.slabs) {
        let t_mean = 0.5 * (g.temperature_k(z) + g.temperature_k(z + s.thickness_m));
        let k = conductivity(l, t_mean).unwrap().k_w_m_k;
        assert!(rel(s.k_w_m_k, k) < 2.0e-3, "k {} vs {k} at {t_mean} K", s.k_w_m_k);
        z += s.thickness_m;
    }
    println!("Moho (35 km) {:.0} K, flux there {:.1} mW/m2", g.temperature_k(35.0e3), g.flux(35.0e3) * 1e3);
    // The base-temperature form returns the same column.
    let set_b = Setting::new(area, Boundary::BaseTemperature(g.foot.1), 288.0);
    let gb = geotherm_of(&column, &set_b).unwrap();
    println!("base-temperature form: surface flux {:.4} vs {:.4} mW/m2", gb.q_surface() * 1e3, g.q_surface() * 1e3);
    assert!((gb.q_surface() - g.q_surface()).abs() < 1.0e-5);
    // Heat production grew back in time: for the same surface flux more of
    // it was made inside the column, so less is left for the mantle.
    let mut old = set;
    old.age_gyr = 3.0;
    let go = geotherm_of(&column, &old).unwrap();
    assert!(go.foot.2 < g.foot.2);
    // The temperature field continues below the column.
    assert!(g.temperature_k(80.0e3) > g.foot.1);
}

// ---- the geotherm: the sea floor ---------------------------------------------

#[test]
fn half_space_cooling_follows_sandwell() {
    // Sandwell 2001 (geotherm.md B1): T = Ts + (Tm - Ts) erf(z / 2 sqrt(kappa
    // t)); Ts 0 C, Tm 1300 C, kappa 8e-7 m2/s, k 3.3 W/m/K.
    let (ts, tm, kappa, k) = (273.15, OCEAN_T_MANTLE_K, OCEAN_KAPPA_M2_S, OCEAN_K_W_M_K);
    // Boundary layer: erf(1) = 0.84 and z = 2 sqrt(kappa t) ~ 10 sqrt(age Ma) km
    // ("z(km) ~ 10 sqrt(age(Ma))", printed to 2 figures).
    for age in [1.0, 4.0, 25.0, 100.0] {
        let z = 2.0 * sqrt(kappa * age * MYR_S);
        let frac = (oceanic_t_k(z, age, ts, tm, kappa) - ts) / (tm - ts);
        println!("age {age} Ma: z = 2 sqrt(kappa t) = {:.2} km (10 sqrt(age) = {:.2}); T fraction {frac:.4} (0.84)", z / 1e3, 10.0 * sqrt(age));
        assert!((frac - 0.84).abs() <= 0.005);
        assert!(rel(z / 1.0e3, 10.0 * sqrt(age)) < 0.01);
        // Tl = 1100 C at the base of the boundary layer (0.84 x 1300 = 1092).
        assert!((oceanic_t_k(z, age, ts, tm, kappa) - 273.15 - 1100.0).abs() < 10.0);
    }
    // Surface heat flow (Eq. 29) is the slope of the profile at the surface.
    for age in [5.0, 20.0, 80.0] {
        let q = oceanic_heat_flow_w_m2(age, ts, tm, k, kappa);
        let dz = 1.0;
        let slope = k * (oceanic_t_k(dz, age, ts, tm, kappa) - ts) / dz;
        println!("age {age} Ma: q = {:.1} mW/m2", q * 1e3);
        assert!(rel(q, slope) < 1.0e-4);
    }
    // At age 0 every depth is the mantle's, at the surface the surface's.
    assert_eq!(oceanic_t_k(100.0, 0.0, ts, tm, kappa), tm);
    assert_eq!(oceanic_t_k(0.0, 50.0, ts, tm, kappa), ts);
    // The same profile as flex.rs's half-space cooling (its own KAPPA, 1300 C
    // mantle, 0 C surface): one formula, two modules.
    let mine = oceanic_t_k(30.0e3, 50.0, 273.15, tm, flex::KAPPA) - 273.15;
    let theirs = flex::Cooling::HalfSpace { t_mantle_c: 1300.0 }.temperature_c(0.0, 30.0e3, 50.0);
    assert!((mine - theirs).abs() < 1.0e-9);
    let prof = oceanic_geotherm(50.0, ts, tm, kappa, &[0.0, 10.0e3, 50.0e3, 200.0e3]);
    assert!(prof.windows(2).all(|w| w[1].1 > w[0].1));
}

// ---- P-T path ----------------------------------------------------------------

#[test]
fn pt_path_is_lithostatic_pressure_and_the_geotherm() {
    let area = 1.0e6;
    let vol = |h_m: f64| area * h_m * 1.0e6;
    let column = [with_trace(rock(&GRANITE, vol(10.0e3)), 3.9, 16.0), with_trace(rock(&BASALT, vol(20.0e3)), 0.5, 2.0)];
    let set = Setting::new(area, Boundary::SurfaceFlux(0.065), 288.0);
    let (rho_u, rho_l) = (bulk_density_kg_m3(&column[0]), bulk_density_kg_m3(&column[1]));
    println!("densities: granite {rho_u:.0}, basalt {rho_l:.0} kg/m3");
    assert!((2500.0..2800.0).contains(&rho_u));
    assert!((2800.0..3100.0).contains(&rho_l));
    let g = geotherm_of(&column, &set).unwrap();
    for z in [0.0, 4.0e3, 10.0e3, 18.0e3, 30.0e3] {
        let (p, t) = pt_path(&column, &set, z).unwrap();
        let p_want = (rho_u * z.min(10.0e3) + rho_l * (z - 10.0e3).max(0.0)) * G_STD / 1.0e8;
        println!("z {:5.1} km: P {p:6.3} kbar, T {t:7.1} K", z / 1e3);
        assert!((p - p_want).abs() <= 1.0e-3 * p_want.max(1.0e-9));
        assert!((t - g.temperature_k(z)).abs() < 1.0e-9);
    }
    // About 0.25-0.3 kbar per km of crust (2.5-3.0 g/cm3 x g).
    let (p10, _) = pt_path(&column, &set, 10.0e3).unwrap();
    assert!((2.4..3.0).contains(&p10));
    // Below the column there is no pressure: None, not an invented one.
    assert!(pt_path(&column, &set, 31.0e3).is_none());
    // A planet's own gravity: half the g, half the pressure.
    let mut half = set;
    half.gravity_m_s2 = G_STD / 2.0;
    let (ph, _) = pt_path(&column, &half, 30.0e3).unwrap();
    let (pf, _) = pt_path(&column, &set, 30.0e3).unwrap();
    assert!(rel(ph, pf / 2.0) < 1.0e-12);
}
