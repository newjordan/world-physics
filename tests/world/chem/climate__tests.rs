use super::*;
use crate::world::chem::reaction::{self, balance, Aq, Species};
use crate::world::cosmos::{Class, Cosmos, Disc};

// Reference numbers come from the source files named per test: the scan
// table of `climate-co2.md` section 5 (the file's own arithmetic from the
// transcribed equations, labelled there as not from a source), the stated
// values of Caldeira & Kasting 1992, Gough 1981, Walker et al. 1981, GEOCARB
// III / Royer et al. 2014, Fischer et al. 2019 and IPCC AR6.

fn near(a: f64, b: f64, tol: f64) -> bool {
    (a - b).abs() <= tol
}

fn ppm(p_bar: f64) -> f64 {
    p_bar / P0_BAR * 320.0
}

/// A star like the cosmos makes for a sun: `young` 700 on a grown light of
/// 1000, its age 4600 million years.
fn sunlike() -> Star {
    Star { mass: 1000, class: Class::Yellow, young: 700, light: 1000, life: 10_000, age: 4600 }
}

// ---- Caldeira & Kasting temperature -----------------------------------------

#[test]
fn the_fit_reproduces_the_present_earth() {
    // climate-co2.md section 5: with the last coefficient read as 30,882,
    // dT = 33.0 K at T = 288 K and 320 ppm, albedo 0.2995, T_eff = 254.95 K,
    // and the root is 287.9 K. Box 1 states the mean errors: 0.5 K for eq. 4,
    // 0.01 for eq. 5; the text puts the present Earth at 15 degC at 320 ppm.
    assert!(near(greenhouse_k(288.0, P0_BAR), 33.0, 0.05), "dT {}", greenhouse_k(288.0, P0_BAR));
    assert!(near(albedo(288.0), 0.2995, 5e-4), "albedo {}", albedo(288.0));
    assert!(near(effective_temp_k(1.0, albedo(288.0)), 254.95, 0.05));
    let t = surface_temp_k(P0_BAR, 1.0);
    println!("present Earth: 320 ppm, S/S0 = 1: T = {t:.2} K ({:.2} C); source file 287.9 K; C&K 15 C", t - 273.15);
    assert!(near(t, 287.9, 0.05), "T {t}");
    assert!(near(t, T0_EARTH_K, FIT_ERR_K), "T {t} against 15 C within the fit's 0.5 K");
    assert!(in_fit(P0_BAR, t));
    // The wrong reading of the comma (30.882) is not the one in use: the
    // greenhouse warming grows with CO2.
    assert!(greenhouse_k(288.0, 1e-3) > greenhouse_k(288.0, 1e-4));
}

#[test]
fn the_fit_reproduces_the_source_files_scan_table() {
    // climate-co2.md section 5, equilibrium T from eqs. 2-5 (K).
    let table: [(f64, f64, Option<f64>); 12] = [
        (3.2e-4, 0.9, None),
        (3.2e-4, 1.0, Some(287.9)),
        (3.2e-4, 1.1, Some(335.1)),
        (3.2e-4, 1.2, None),
        (1e-3, 0.9, Some(273.1)),
        (1e-3, 1.0, Some(293.5)),
        (1e-3, 1.1, Some(344.9)),
        (1e-3, 1.2, None),
        (1e-2, 0.9, Some(286.5)),
        (1e-2, 1.0, Some(312.4)),
        (1e-2, 1.1, Some(361.2)),
        (1e-2, 1.2, None),
    ];
    for (p, s, want) in table {
        let t = surface_temp_k(p, s);
        match want {
            Some(w) => assert!(near(t, w, 0.1), "P {p} S {s}: {t} vs {w}"),
            None => assert!(!(FIT_T_MIN_K..=FIT_T_MAX_K).contains(&t), "P {p} S {s}: {t} should be outside the fit's range"),
        }
        println!("P {p:.1e} bar, S {s}: T {t:.2} K{}", if want.is_none() { " (source: none in range)" } else { "" });
    }
    // The source's CO2 doublings at S0: 320 -> 640 ppm +3.2 K, 640 -> 1280 +3.8 K.
    let t = |p: f64| surface_temp_k(p, 1.0);
    assert!(near(t(6.4e-4) - t(3.2e-4), 3.2, 0.1));
    assert!(near(t(1.28e-3) - t(6.4e-4), 3.8, 0.1));
}

#[test]
fn temperature_rises_with_co2_and_with_starlight() {
    for s in [0.8, 1.0, 1.1] {
        let mut last = 0.0;
        for k in 0..30 {
            let p = FIT_P_MIN_BAR * libm::pow(10.0, k as f64 * 6.0 / 29.0);
            let t = surface_temp_k(p, s);
            assert!(t > last, "S {s} P {p}: {t} after {last}");
            last = t;
        }
    }
    let mut last = 0.0;
    for k in 0..20 {
        let t = surface_temp_k(P0_BAR, 0.6 + 0.04 * k as f64);
        assert!(t > last);
        last = t;
    }
}

// ---- IPCC cross-check -------------------------------------------------------

#[test]
fn the_forcing_law_and_climate_sensitivity_beside_the_fit() {
    // 5.35 ln 2 = 3.708 W/m2 (climate-co2.md section 5; AR5 prints 3.71).
    let f2 = ipcc_forcing_w_m2(2.0, 1.0);
    assert!(near(f2, 3.708, 5e-4), "{f2}");
    assert!(near(f2, 3.71, 0.005));
    // Table 6.1: 278 -> 365 ppm is 1.46 W/m2.
    assert!(near(ipcc_forcing_w_m2(365.0, 278.0), 1.46, 0.01));
    // C&K's doubling at 320 ppm warms by (their fit) 3.2 K, which AR6 puts
    // inside its very likely ECS range (2-5 K).
    let ck = surface_temp_k(2.0 * P0_BAR, 1.0) - surface_temp_k(P0_BAR, 1.0);
    let ipcc = ipcc_warming_k(2.0, 1.0, AR6_ECS_BEST_K);
    println!(
        "doubling CO2 at 320 ppm: C&K +{ck:.2} K; AR6 ECS best {ipcc:.1} K, likely {:.1}-{:.1}, very likely {:.1}-{:.1}; Walker 1981 +1.3 K ('typical 2 K' in detailed studies); C&K's own forcing 3.4 W/m2 vs {f2:.2}",
        AR6_ECS_LIKELY_K.0, AR6_ECS_LIKELY_K.1, AR6_ECS_VERY_LIKELY_K.0, AR6_ECS_VERY_LIKELY_K.1
    );
    assert!(ck >= AR6_ECS_VERY_LIKELY_K.0 && ck <= AR6_ECS_VERY_LIKELY_K.1, "C&K doubling {ck}");
    let ck4 = surface_temp_k(4.0 * P0_BAR, 1.0) - surface_temp_k(P0_BAR, 1.0);
    println!("quadrupling: C&K +{ck4:.2} K; ECS 3 K log law +{:.2} K", ipcc_warming_k(4.0, 1.0, 3.0));
}

// ---- The starlight ----------------------------------------------------------

#[test]
fn gough_lights_the_young_sun_at_about_seventy_percent() {
    // Gough 1981: "a rise from about 0.7 L_sun"; abstract: "about 70% of its
    // current value".
    let l0 = solar_rel_sun(0.0);
    println!("Gough: L(0)/L_sun {l0:.4}, 1 Gyr {:.3}, 2 {:.3}, 3 {:.3}, 4 {:.3}, now {:.3}", solar_rel_sun(1.0), solar_rel_sun(2.0), solar_rel_sun(3.0), solar_rel_sun(4.0), solar_rel_sun(SUN_AGE_GYR));
    assert!(near(l0, 0.70, 0.02), "{l0}");
    assert_eq!(solar_rel_sun(SUN_AGE_GYR), 1.0);
    let mut last = 0.0;
    for k in 0..48 {
        let l = solar_rel_sun(0.1 * k as f64);
        assert!(l > last);
        last = l;
    }
    // faint-sun.md section 4: Gough's and C&K's fits differ by 1.5% at the
    // zero-age Sun (0.714 against 0.725).
    for back in [4.5, 3.0, 2.0, 1.0, 0.0] {
        let g = solar_rel_sun(SUN_AGE_GYR - back);
        let c = solar_rel_ck(-back);
        println!("{back} Gyr ago: Gough {g:.3}, C&K eq. 1 {c:.3}");
        assert!((g - c).abs() / c < 0.02, "{back}: {g} vs {c}");
    }
    // C&K's own values (faint-sun.md section 4): 0.727 at -4.5, 0.800 at -3,
    // 0.857 at -2, 0.923 at -1, 1.091 at +1 Gyr.
    for (t, want) in [(-4.5, 0.727), (-3.0, 0.800), (-2.0, 0.857), (-1.0, 0.923), (1.0, 1.091)] {
        assert!(near(solar_rel_ck(t), want, 5e-4), "{t}: {}", solar_rel_ck(t));
    }
}

#[test]
fn the_cosmos_stars_light_uses_gough_only_for_its_evolution() {
    let star = sunlike();
    // Its own two numbers fix the ends: lit at 700 thousandths, 1000 now.
    assert!(near(solar_rel(0.0, &star), 0.7, 1e-12));
    assert_eq!(solar_rel(4.6, &star), 1.0);
    // The Sun's beta, 0.4, is what a young/now of 0.714 gives.
    let sun = Star { young: 714, ..star };
    assert!(near(solar_rel(0.0, &sun), 1.0 / 1.4, 3e-3));
    let p = Planet { light: 1.1, ..Planet::EARTH };
    assert!(near(p.light_at(4.6, &star), 1.1, 1e-12), "the light now is the cosmos's, untouched");
    assert!(p.light_at(1.0, &star) < 1.1);
    // The realm's world on the Sossi disc reads its light from Home::flux.
    let c = Cosmos::of_with(22, Disc::Sossi2022);
    let w = Planet::of(&c);
    assert!(near(w.light, c.home.flux as f64 / 1000.0, 1e-12));
    assert!(near(w.light_at(c.star.age as f64 / 1000.0, &c.star), w.light, 1e-12));
}

// ---- The weathering law -----------------------------------------------------

#[test]
fn walkers_law_is_one_at_the_present_and_has_his_exponents() {
    let t0 = surface_temp_k(P0_BAR, 1.0);
    assert!(near(weathering_factor(Law::Walker1981, P0_BAR, t0, t0), 1.0, 1e-12));
    // (P/Po)^0.3: doubling P at fixed T.
    assert!(near(weathering_factor(Law::Walker1981, 2.0 * P0_BAR, t0, t0), libm::pow(2.0, 0.3), 1e-12));
    // exp(dT/13.7): 13.7 K is a factor e.
    assert!(near(weathering_factor(Law::Walker1981, P0_BAR, t0 + 13.7, t0), core::f64::consts::E, 1e-12));
    // GEOCARB III is also one at the present.
    for law in [Law::GEOCARB3_COLD, Law::GEOCARB3_WARM] {
        assert!(near(weathering_factor(law, P0_BAR, t0, t0), 1.0, 1e-12));
    }
}

#[test]
fn the_urey_net_from_the_reaction_table_is_one_co2_per_cation() {
    // diopside + 4 CO2(aq) + 6 H2O = Ca++ + Mg++ + 4 HCO3- + 2 H4SiO4
    // Ca++ + Mg++ + 4 HCO3- = dolomite + 2 CO2(aq) + 2 H2O
    // sum: diopside + 2 CO2(aq) + 4 H2O = dolomite + 2 H4SiO4: two cations,
    // two CO2 taken (one per cation), two silica made.
    let a = reaction::by_name("diopside: weathering by carbonic acid").expect("table entry");
    let b = reaction::by_name("dolomite: precipitation from sea ions").expect("table entry");
    let coeff = |x: Aq| -> i64 { [a, b].iter().flat_map(|r| r.terms.iter()).filter(|&&(s, _)| s == Species::Aq(x)).map(|&(_, c)| c).sum() };
    assert_eq!(coeff(Aq::CO2aq), -2);
    assert_eq!(coeff(Aq::Ca), 0);
    assert_eq!(coeff(Aq::Mg), 0);
    assert_eq!(coeff(Aq::HCO3), 0);
    assert_eq!(coeff(Aq::H4SiO4), 2);
    assert_eq!(coeff(Aq::H2O), -4);
    for r in [a, b] {
        let (el, q) = balance(r);
        assert!(el.iter().all(|&x| x == 0) && q == 0, "{} is balanced", r.name);
    }
    // The Ca anorthite entry, anorthite + 2 CO2 + 3 H2O = kaolinite + Ca++ +
    // 2 HCO3-, gives 2 HCO3- per Ca; the calcite entry returns 1 CO2 for them.
    let an = reaction::by_name("anorthite to kaolinite: weathering by carbonic acid").expect("table entry");
    let ca = reaction::by_name("calcite: precipitation from sea ions").expect("table entry");
    let net: i64 = [an, ca].iter().flat_map(|r| r.terms.iter()).filter(|&&(s, _)| s == Species::Aq(Aq::CO2aq)).map(|&(_, c)| c).sum();
    assert_eq!(net, -1, "one CO2 per Ca, anorthite to calcite");
}

// ---- Present Earth ----------------------------------------------------------

#[test]
fn the_present_earth_is_a_steady_state() {
    let th = Thermostat::earth();
    let s = th.steady_state().expect("Earth balances");
    println!(
        "present Earth: V = {:.3e} mol/yr, W = {:.3e} mol/yr; steady pCO2 {:.2} ppm (start 320 ppm), T {:.2} K",
        th.outgassing_mol_yr(),
        th.weathering_mol_yr(),
        ppm(s.p_co2_bar),
        s.t_k
    );
    assert!(near(s.p_co2_bar / P0_BAR, 1.0, 1e-9), "steady P {}", s.p_co2_bar);
    assert!(near(s.t_k, surface_temp_k(P0_BAR, 1.0), 1e-6));
    assert!(s.in_fit && !s.frozen);
    assert!(near(th.weathering_mol_yr() / th.outgassing_mol_yr(), 1.0, 1e-6));
    // Fluxes of geocarb3.md B2: Fmc(0) = Fwsi(0) = 6.67e18 mol/Myr.
    assert_eq!(V0_MOL_YR, W0_MOL_YR);
    assert!(near(th.outgassing_mol_yr(), 6.67e12, 1.0));
    // The surface carbon the book keeps: the air and the sea (Walker: the
    // present release doubles the carbon of the ocean and air in 400,000 yr).
    let n = th.surface_c_mol() as f64;
    println!(
        "surface carbon {:.3e} mol (air {:.3e}, ocean DIC {:.0} umol/kg, sea {:.3e} kg); N/V = {:.2e} yr; at Holland's release {:.2e} mol/yr N/V = {:.2e} yr against Walker's {:.1e}",
        n,
        th.air_co2_mol as f64,
        th.dic_mol_kg() * 1e6,
        th.planet.sea_kg(),
        n / th.outgassing_mol_yr(),
        walker_release_mol_yr(),
        n / walker_release_mol_yr(),
        WALKER_DOUBLING_YR
    );
    let walker_time = n / walker_release_mol_yr();
    assert!(walker_time > 0.5 * WALKER_DOUBLING_YR && walker_time < 2.0 * WALKER_DOUBLING_YR, "{walker_time}");
    // A run of 20 Myr sits where it began.
    let mut th = th;
    let (p0, t0) = (th.p_co2_bar(), th.surface_k());
    th.step(2.0e7);
    println!("20 Myr at the present: pCO2 {:.3} ppm -> {:.3}, T {:.3} -> {:.3}", ppm(p0), ppm(th.p_co2_bar()), t0, th.surface_k());
    assert!(near(th.p_co2_bar() / p0, 1.0, 1e-3), "{} vs {}", th.p_co2_bar(), p0);
    assert!(near(th.surface_k(), t0, 0.01));
    assert_eq!(th.book(), th.book_at_start());
}

#[test]
fn what_fischers_measured_vents_alone_would_do() {
    // volcanic-co2.md: subaerial passive degassing 11.7e11 mol/yr (+ 4.1e10
    // eruptive), the ridges 1.32e12, against the balancing 6.67e12.
    let measured = FISCHER_PASSIVE_MOL_YR + FISCHER_ERUPTIVE_MOL_YR + RIDGE_MOL_YR;
    println!(
        "Fischer subaerial {:.2e} + ridges {:.2e} = {:.2e} mol/yr = {:.0}% of the balancing Fmc(0) {:.2e}; Walker's Holland release {:.2e}",
        FISCHER_PASSIVE_MOL_YR + FISCHER_ERUPTIVE_MOL_YR,
        RIDGE_MOL_YR,
        measured,
        100.0 * measured / V0_MOL_YR,
        V0_MOL_YR,
        walker_release_mol_yr()
    );
    assert!(measured < V0_MOL_YR);
    // volcanic-co2.md notes Holland's release (Walker's source term) is the
    // larger category: it is within 20% of the balancing flux.
    assert!(near(walker_release_mol_yr() / V0_MOL_YR, 1.0, 0.2));
    for (name, v) in [("Fischer subaerial only", FISCHER_PASSIVE_MOL_YR + FISCHER_ERUPTIVE_MOL_YR), ("Fischer + ridges", measured)] {
        let mut th = Thermostat::earth();
        th.outgas_scale = v / V0_MOL_YR;
        let s = th.steady_state().expect("balances");
        println!("{name} as the whole source: steady pCO2 {:.1} ppm, T {:.2} K (in fit {})", ppm(s.p_co2_bar), s.t_k, s.in_fit);
        assert!(s.p_co2_bar < P0_BAR);
    }
}

// ---- The faint young Sun ----------------------------------------------------

#[test]
fn the_thermostat_holds_a_faint_young_sun_warmer_than_no_feedback() {
    // Walker et al. 1981: a 25% fall of the Sun's light, dTe = 18 K, with no
    // feedback dT = 2 dTe = 36 K; with the feedback at V/Vo = 1, "dT = 18",
    // as printed (the source notes 265 K there does not reconcile with
    // 285 - 18 = 267 K); it "reduces the magnitude of the problem
    // considerably" but "cannot solve the cool sun problem all by itself".
    let t_now = surface_temp_k(P0_BAR, 1.0);
    println!("S/S0    pCO2 ppm     T K    no-feedback T (320 ppm)   frozen  in-fit");
    let mut last_p = 0.0;
    let mut last_t = 1e9;
    for s in [1.0, 0.9, 0.85, 0.8, 0.75, 0.7] {
        let mut th = Thermostat::earth();
        th.set_light(s);
        let ss = th.steady_state().expect("balances between 1e-9 and 0.1 bar");
        let t_nofb = surface_temp_k(P0_BAR, s);
        println!(
            "{s:.2}  {:>9.0}  {:>7.2}   {:>7.2}   fall with feedback {:>6.2} K, without {:>6.2} K   {}  {}",
            ppm(ss.p_co2_bar),
            ss.t_k,
            t_nofb,
            t_now - ss.t_k,
            t_now - t_nofb,
            ss.frozen,
            ss.in_fit
        );
        // Walker and GEOCARB II: a fainter Sun needs more CO2 to hold the
        // temperature; the temperature still falls.
        assert!(ss.p_co2_bar > last_p, "S {s}");
        assert!(ss.t_k < last_t, "S {s}");
        assert!(ss.t_k >= t_nofb, "the feedback warms the world at S {s}");
        last_p = ss.p_co2_bar;
        last_t = ss.t_k;
    }
    // Walker's own S = 0.75 case, against this model's.
    let mut th = Thermostat::earth();
    th.set_light(0.75);
    let ss = th.steady_state().unwrap();
    let nofb = t_now - surface_temp_k(P0_BAR, 0.75);
    let fb = t_now - ss.t_k;
    println!(
        "S = 0.75: no feedback -{nofb:.1} K (Walker 2 dTe = -36), feedback -{fb:.1} K (Walker -18 as printed, T 265 K as printed); share removed {:.2} (Walker: about a half)",
        1.0 - fb / nofb
    );
    assert!(near(nofb, 36.0, 1.0), "no-feedback fall {nofb} against Walker's 2 dTe = 36 K");
    assert!(near(1.0 - fb / nofb, 0.5, 0.1), "the feedback removes {} of the fall; Walker: about a half", 1.0 - fb / nofb);
    // The CO2 that would hold the surface at freezing, where the model's
    // steady state falls short (the source files give no early-Earth CO2
    // range to compare with).
    for s in [0.8, 0.75, 0.7] {
        let (mut lo, mut hi) = (P0_BAR, P_EXTRAP_MAX_BAR);
        for _ in 0..80 {
            let mid = 0.5 * (lo + hi);
            if surface_temp_k(mid, s) < FIT_T_MIN_K {
                lo = mid;
            } else {
                hi = mid;
            }
        }
        println!("S = {s}: 273.15 K needs {:.0} ppm ({:.4} bar, past the fit's 0.01 bar: {})", ppm(hi), hi, hi > FIT_P_MAX_BAR);
    }
    // the same weathering law with GEOCARB III's f_B
    for law in [Law::GEOCARB3_COLD, Law::GEOCARB3_WARM] {
        th.law = law;
        let g = th.steady_state().unwrap();
        println!("S = 0.75 with {law:?}: pCO2 {:.0} ppm, T {:.2} K", ppm(g.p_co2_bar), g.t_k);
    }
}

// ---- Doubled outgassing -----------------------------------------------------

#[test]
fn doubling_the_outgassing_follows_walkers_equation_two() {
    let t0 = surface_temp_k(P0_BAR, 1.0);
    let mut th = Thermostat::earth();
    th.outgas_scale = 2.0;
    let s = th.steady_state().expect("balances");
    let dt = s.t_k - t0;
    // Walker eq. (2): P/Po = (V/Vo)^(10/3) exp(-dT/4.11) at W = V (his eq. 1
    // with 13.7 K; 0.3 x 13.7 = 4.11).
    let want = libm::pow(2.0, 10.0 / 3.0) * libm::exp(-dt / 4.11);
    println!("2 x outgassing: steady pCO2 {:.0} ppm ({:.2} x), T {:.2} K (+{dt:.2} K); Walker eq. 2 gives {:.4} x from this dT", ppm(s.p_co2_bar), s.p_co2_bar / P0_BAR, s.t_k, want);
    assert!(near(s.p_co2_bar / P0_BAR / want, 1.0, 2e-3), "{} vs {want}", s.p_co2_bar / P0_BAR);
    // Walker's own greenhouse (eq. 6 with dTe = 0: dT = 4.6 (P/Po)^0.364 - 4.6) closes the same eq. 2:
    let mut x = 2.0f64;
    for _ in 0..200 {
        let dt_w = 4.6 * libm::pow(x, 0.364) - 4.6;
        x = libm::pow(2.0, 10.0 / 3.0) * libm::exp(-dt_w / 4.11);
    }
    println!("Walker's own greenhouse at 2 x outgassing: pCO2 {:.2} x, T +{:.2} K", x, 4.6 * libm::pow(x, 0.364) - 4.6);
    for law in [Law::GEOCARB3_COLD, Law::GEOCARB3_WARM] {
        let mut g = Thermostat::earth();
        g.law = law;
        g.outgas_scale = 2.0;
        let gs = g.steady_state().unwrap();
        println!("  {law:?}: {:.2} x CO2, +{:.2} K", gs.p_co2_bar / P0_BAR, gs.t_k - t0);
    }

    // The time scale of the response: start at the present steady state,
    // double the outgassing and watch the surface carbon relax.
    let mut run = Thermostat::earth();
    let tau_before = run.response_time_yr();
    run.outgas_scale = 2.0;
    let n0 = run.surface_c_mol() as f64;
    let dt_chunk = 2.0e4;
    let mut track = vec![(0.0, n0)];
    while run.years < 6.0e7 {
        run.step(dt_chunk);
        track.push((run.years, run.surface_c_mol() as f64));
    }
    let n_inf = track.last().unwrap().1;
    let efold = track.iter().find(|&&(_, n)| (n - n_inf).abs() <= (n0 - n_inf).abs() / core::f64::consts::E).map(|&(t, _)| t).expect("it relaxes");
    let tau_after = run.response_time_yr();
    println!(
        "response of the surface carbon (N {n0:.3e} -> {n_inf:.3e} mol): e-folding {efold:.2e} yr measured; linear 1/(dW/dN) {tau_before:.2e} yr at the old steady state, {tau_after:.2e} at the new; N/V {:.2e}; Walker: ocean+air carbon doubles at the release in {:.1e} yr, 1 bar of CO2 in {:.0e} yr; GEOCARB: carbonate rock turns over in C/Fbc = 5000/20 = 250 Myr (a slower reservoir, not modelled as a lag here)",
        n0 / th.outgassing_mol_yr(),
        WALKER_DOUBLING_YR,
        WALKER_ONE_BAR_YR
    );
    println!("after 60 Myr: pCO2 {:.0} ppm, T {:.2} K; the steady state said {:.0} ppm, {:.2} K", ppm(run.p_co2_bar()), run.surface_k(), ppm(s.p_co2_bar), s.t_k);
    assert!(near(run.p_co2_bar() / s.p_co2_bar, 1.0, 5e-3), "{} vs {}", run.p_co2_bar(), s.p_co2_bar);
    assert_eq!(run.book(), run.book_at_start());
    // The run's e-fold lies between the old and new states' linear times.
    let (lo, hi) = (tau_before.min(tau_after), tau_before.max(tau_after));
    assert!(efold > 0.5 * lo && efold < 2.0 * hi, "e-fold {efold} vs linear {lo}..{hi}");
}

// ---- The realm's world ------------------------------------------------------

#[test]
fn seed_22_on_the_sossi_disc() {
    let c = Cosmos::of_with(22, Disc::Sossi2022);
    let h = &c.home;
    let w = Planet::of(&c);
    let body = &c.bodies[h.index];
    let mut th = Thermostat::of_cosmos(&c);
    let ss = th.steady_state();
    println!(
        "seed 22 (Sossi disc): mass {:.2} Earths, radius {:.2}, g {:.2}, light {:.3} of ours, interior heat per area {:.2} of ours, sea {:.0} m if spread, air {:.2} of ours, star {} age {} Myr (young {} light {})",
        h.mass as f64 / 1000.0,
        h.radius as f64 / 1000.0,
        w.gravity,
        w.light,
        w.heat,
        w.sea_m,
        w.air,
        c.star.class.name(),
        c.star.age,
        c.star.young,
        c.star.light
    );
    println!("  cosmos: airless 'warm' {} K (bare_warmth), 'air at {} degrees above absolute cold' (rule: bare + 33 x blanket)", c.bare_warmth(body), h.warmth);
    let s = ss.expect("seed 22 balances between 1e-9 and 0.1 bar");
    println!(
        "  thermostat: steady pCO2 {:.1} ppm ({:.4} bar, {:.2} x the 320 ppm), T {:.2} K ({:.1} C), in C&K fit {}, frozen {}; V {:.3e} mol/yr = {:.2} x Earth's",
        ppm(s.p_co2_bar),
        s.p_co2_bar,
        s.p_co2_bar / P0_BAR,
        s.t_k,
        s.t_k - 273.15,
        s.in_fit,
        s.frozen,
        th.outgassing_mol_yr(),
        th.outgassing_mol_yr() / V0_MOL_YR
    );
    println!("  at its own 320 ppm start: {:.2} K; C&K's effective (airless-albedo) temperature at its light {:.1} K", th.surface_k(), effective_temp_k(w.light, albedo(s.t_k)));
    // Its star's own evolution (Gough's shape on the cosmos's young and now
    // lights), the world's light then, and where the thermostat sat.
    for age in [0.5, 1.0, 2.5, 4.6] {
        let mut early = Thermostat::of_cosmos(&c);
        early.set_light(w.light_at(age, &c.star));
        match early.steady_state() {
            Some(e) => println!("  star age {age} Gyr: light {:.3} of ours -> steady pCO2 {:.0} ppm, T {:.2} K (in fit {}, frozen {})", early.solar, ppm(e.p_co2_bar), e.t_k, e.in_fit, e.frozen),
            None => println!("  star age {age} Gyr: light {:.3} of ours -> no balance", early.solar),
        }
    }
    let tau = th.response_time_yr();
    println!("  response time {tau:.2e} yr; running {:.1e} yr", 12.0 * tau);
    th.step(12.0 * tau);
    println!("  after the run: pCO2 {:.1} ppm, T {:.2} K", ppm(th.p_co2_bar()), th.surface_k());
    assert!(near(th.p_co2_bar() / s.p_co2_bar, 1.0, 1e-2), "{} vs {}", th.p_co2_bar(), s.p_co2_bar);
    assert_eq!(th.book(), th.book_at_start());
}

// ---- The carbon book --------------------------------------------------------

#[test]
fn the_carbon_book_is_exact_over_a_long_run_with_a_brightening_sun() {
    // 200 Myr of the Sun brightening from age 2.0 to 2.2 Gyr (Gough) on a
    // world that starts at the present Earth's CO2: every step the four
    // stocks sum to what they began as, none goes negative, and the Urey
    // net's silicate and silica made equal the carbonate rock gained.
    let mut th = Thermostat::earth();
    let book = th.book();
    let (rock0, deep0) = (th.rock_at_start(), th.deep_mol);
    let mut last_deep = th.deep_mol;
    for k in 0..200 {
        let age = 2.0 + 0.001 * k as f64;
        th.set_light(solar_rel_sun(age));
        th.step(1.0e6);
        assert_eq!(th.book(), book, "step {k}");
        assert!(th.deep_mol >= 0 && th.air_co2_mol >= 0 && th.ocean_c_mol >= 0 && th.rock_c_mol >= 0);
        assert!(th.deep_mol <= last_deep, "the deep store only gives");
        last_deep = th.deep_mol;
        assert_eq!(th.rock_c_mol - rock0, th.silicate_mol);
        assert_eq!(th.silicate_mol, th.silica_mol);
    }
    let ss = th.steady_state().unwrap();
    println!(
        "200 Myr, Sun age 2.0 -> 2.2 Gyr (light {:.3} -> {:.3}): pCO2 {:.0} ppm, T {:.2} K (steady {:.0} ppm, {:.2} K); deep store gave {:.3e} mol, carbonate rock gained {:.3e} mol (= silicate used = silica made); book {} mol unchanged",
        solar_rel_sun(2.0),
        solar_rel_sun(2.2),
        ppm(th.p_co2_bar()),
        th.surface_k(),
        ppm(ss.p_co2_bar),
        ss.t_k,
        (deep0 - th.deep_mol) as f64,
        (th.rock_c_mol - rock0) as f64,
        book
    );
    assert!(deep0 > th.deep_mol && th.rock_c_mol > rock0);
}
