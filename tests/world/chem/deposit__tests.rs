use super::*;
use crate::world::chem::layer::{Book, Glass, Origin};
use crate::world::chem::oxide::Ox;
use crate::world::chem::quench::{quench, Contact};
use crate::world::chem::sea::{self, Sol};

// Sources: source notes: carbonate-precipitation.md, hydrothermal.md and
// settling.md. Each test names the table or statement it holds the code to.
// Most numbers in them are second-hand (the extracts say whose printing).

const T25: f64 = 298.15;

fn at(e: El) -> usize {
    e as usize
}

fn near(a: f64, b: f64, tol: f64) -> bool {
    (a - b).abs() <= tol
}

fn rel(a: f64, b: f64, tol: f64) -> bool {
    (a - b).abs() <= tol * b.abs()
}

/// 1 mol cm-2 s-1 in umol m-2 h-1: 1e6 x 1e4 x 3600 (carbonate-precipitation.md,
/// "DERIVED: unit conversion").
fn umol_m2_h(mol_cm2_s: f64) -> f64 {
    mol_cm2_s * 3.6e13
}

/// The surface-ocean case of `sea.rs` (DIC 2000, TA 2300 umol/kg, S 35, 25 C:
/// Omega calcite 5.14, aragonite 3.39), as an element vector of `kg`.
fn surface_sea(kg: f64) -> [i64; N_EL] {
    seawater_vector(kg, 35.0, 2000.0e-6, 2300.0e-6)
}

/// Layer + sea: the whole system a deposit moves elements within.
fn whole_book(l: &Layer, sea: &[i64; N_EL]) -> Book {
    let mut b = Book::of(std::slice::from_ref(l)).unwrap();
    for i in 0..N_EL {
        b.el[i] += sea[i] as i128;
    }
    b
}

fn empty_layer() -> Layer {
    Layer::new(Origin::Precipitated, 0)
}

// ---- the sea as a vector ----------------------------------------------------

#[test]
fn the_vector_reads_back_what_built_it() {
    let kg = 1.0e9;
    let v = surface_sea(kg);
    let w = read_sea(&v).unwrap();
    println!(
        "sea: {:.6e} kg, S {:.5}, DIC {:.3} umol/kg, TA {:.3} umol/kg, Ca {:.4} mmol/kg",
        w.kg,
        w.s,
        w.dic * 1e6,
        w.ta * 1e6,
        w.ca * 1e3
    );
    assert!(rel(w.kg, kg, 1e-6), "mass {}", w.kg);
    assert!(near(w.s, 35.0, 1e-4), "salinity from chlorine {}", w.s);
    assert!(near(w.dic, 2000.0e-6, 1e-9));
    assert!(near(w.ta, 2300.0e-6, 2e-9), "TA {}", w.ta);
    assert!(rel(w.ca, sea::calcium(35.0), 1e-6));
    assert!(near(w.mg_rel, 1.0, 1e-6), "Mg/Cl is the reference's: {}", w.mg_rel);
}

#[test]
fn the_conservative_ions_carry_the_reference_alkalinity() {
    // TEOS-10 Table D.3 is charge-balanced: the excess of Na, K, Mg, Ca, Sr
    // over Cl, Br, SO4, F is what HCO3-, CO3 2-, B(OH)4- and OH- carry. That
    // is the alkalinity read_sea reads from the vector, with the minor ions
    // at their reference ratio to chlorine.
    let x = |j: Sol| sea::REFERENCE[j as usize].x as f64;
    let alk_units = x(Sol::HCO3) + 2.0 * x(Sol::CO3) + x(Sol::BOH4) + x(Sol::OH);
    let cons = x(Sol::Na) + x(Sol::K) + 2.0 * x(Sol::Mg) + 2.0 * x(Sol::Ca) - x(Sol::Cl) - 2.0 * x(Sol::SO4)
        + minor_charge_per_cl() * x(Sol::Cl);
    assert!(near(cons, alk_units, 1.0), "{cons} vs {alk_units} (units of 1e-7)");
    // Per kg of reference seawater: the familiar 2.30 mmol/kg.
    let ta = alk_units * 1e-7 * sea::S_R / sea::M_S;
    println!("reference-sample alkalinity {:.4} mmol/kg", ta * 1e3);
    assert!(near(ta, 2.304e-3, 1e-6));
    // Without the minor ions it would be off by 0.73 mmol/kg (Br alone 0.84).
    let no_minor = (cons - minor_charge_per_cl() * x(Sol::Cl)) * 1e-7 * sea::S_R / sea::M_S;
    assert!(near(no_minor - ta, 0.73e-3, 0.02e-3), "{}", no_minor - ta);
}

// ---- carbonate: the law ------------------------------------------------------

#[test]
fn the_rate_table_is_the_reviews_printing_of_burton_and_walter() {
    // Table 2b calcite rows t=5, 25, 37 C and Table 2c aragonite rows.
    assert_eq!(BW_T_C, [5.0, 25.0, 37.0]);
    assert_eq!(BW_CALCITE, [(-12.41, 0.6), (-12.97, 1.9), (-12.99, 2.3)]);
    assert_eq!(BW_ARAGONITE, [(-12.22, 0.4), (-11.95, 1.7), (-11.90, 2.4)]);
    // The law at the three temperatures is the row, and the rate is
    // 3.6e13 x 10^logk x (Omega - 1)^n umol m-2 h-1 (the extract's DERIVED
    // line), checked here with std's powf, independent of libm.
    for (i, &t) in BW_T_C.iter().enumerate() {
        for (which, tab) in [(Polymorph::Calcite, BW_CALCITE), (Polymorph::Aragonite, BW_ARAGONITE)] {
            assert_eq!(rate_law(which, t), tab[i]);
            let want = 3.6e13 * 10f64.powf(tab[i].0) * 3.0f64.powf(tab[i].1);
            assert!(rel(umol_m2_h(rate_mol_cm2_s(which, 4.0, t)), want, 1e-9), "{which:?} {t} C");
        }
    }
    // The extract's derived k at 25 C: calcite 3.86, aragonite 40.4 umol m-2 h-1.
    assert!(near(umol_m2_h(rate_mol_cm2_s(Polymorph::Calcite, 2.0, 25.0)), 3.86, 0.01));
    assert!(near(umol_m2_h(rate_mol_cm2_s(Polymorph::Aragonite, 2.0, 25.0)), 40.4, 0.1));
    // No growth at or below saturation.
    assert_eq!(rate_mol_cm2_s(Polymorph::Calcite, 1.0, 25.0), 0.0);
    assert_eq!(rate_mol_cm2_s(Polymorph::Aragonite, 0.5, 25.0), 0.0);
}

#[test]
fn temperature_runs_between_burton_and_walters_points() {
    let (lk5, n5) = rate_law(Polymorph::Calcite, 5.0);
    let (lk25, n25) = rate_law(Polymorph::Calcite, 25.0);
    let (lk15, n15) = rate_law(Polymorph::Calcite, 15.0);
    assert!(near(lk15, 0.5 * (lk5 + lk25), 1e-12) && near(n15, 0.5 * (n5 + n25), 1e-12));
    // 31 C is half way from 25 to 37.
    let (lk31, n31) = rate_law(Polymorph::Aragonite, 31.0);
    assert!(near(lk31, 0.5 * (-11.95 + -11.90), 1e-12) && near(n31, 0.5 * (1.7 + 2.4), 1e-12));
    // Held at the ends outside the measured range.
    assert_eq!(rate_law(Polymorph::Calcite, -2.0), rate_law(Polymorph::Calcite, 5.0));
    assert_eq!(rate_law(Polymorph::Aragonite, 40.0), rate_law(Polymorph::Aragonite, 37.0));
    // Hashim et al. 2025 p. 7158: "The reaction order is expected to increase by
    // ~0.066 per 1 C (Burton and Walter, 1987)".
    for which in [Polymorph::Calcite, Polymorph::Aragonite] {
        let slope = (rate_law(which, 25.0).1 - rate_law(which, 5.0).1) / 20.0;
        println!("{which:?}: n rises {slope:.4} per C from 5 to 25 C (source 0.066)");
        assert!(near(slope, 0.066, 0.002));
    }
}

#[test]
fn aragonite_against_calcite_follows_burton_and_walters_statements() {
    // Same water: calcite at Omega 5.14 and aragonite at 3.39 (sea.rs's case).
    // BRGM p. 19-20: "The precipitation rates of aragonite relative to those of
    // calcite increased strongly with increasing temperature (at 5C, the
    // precipitation rates of both minerals are nearly equivalent)". And Zhong &
    // Mucci: aragonite precipitated more rapidly than calcite at 25 C at
    // higher saturation (the extract's OCR of the threshold is uncertain).
    let ratio = |t: f64| {
        rate_mol_cm2_s(Polymorph::Aragonite, 3.39, t) / rate_mol_cm2_s(Polymorph::Calcite, 5.14, t)
    };
    println!(
        "aragonite/calcite at the surface Omegas: 5 C {:.2}, 25 C {:.2}, 37 C {:.2}",
        ratio(5.0),
        ratio(25.0),
        ratio(37.0)
    );
    assert!(near(ratio(5.0), 1.0, 0.3), "nearly equivalent at 5 C");
    assert!(ratio(25.0) > 1.0 && ratio(37.0) > ratio(25.0) && ratio(37.0) > 3.0 * ratio(5.0));
}

#[test]
fn the_law_agrees_with_zhong_and_mucci_and_mucci_1989_within_a_factor_three() {
    // Zhong & Mucci 1989 at 25 C in seawater of S = 35 (the extract's Tables
    // 2b, 2c rows, and its DERIVED k): calcite 2.27, aragonite 12.8 umol m-2 h-1.
    let k = |lm: (f64, f64)| umol_m2_h(10f64.powf(lm.0));
    assert!(near(k(ZM89_CALCITE), 2.27, 0.01), "{}", k(ZM89_CALCITE));
    assert!(near(k(ZM89_ARAGONITE), 12.8, 0.05), "{}", k(ZM89_ARAGONITE));
    let zm = |lm: (f64, f64), om: f64| umol_m2_h(10f64.powf(lm.0) * (om - 1.0).powf(lm.1));
    // The extract: at Omega = 4, 2.27 x 3^2.58 = 38.7.
    assert!(near(zm(ZM89_CALCITE, 4.0), 38.7, 0.1));
    println!("Omega   calcite: B&W / Z&M (umol m-2 h-1)        aragonite: B&W / Z&M");
    for om in [2.5, 3.0, 4.0, 5.14, 6.0] {
        let (bc, zc) = (umol_m2_h(rate_mol_cm2_s(Polymorph::Calcite, om, 25.0)), zm(ZM89_CALCITE, om));
        let (ba, za) = (umol_m2_h(rate_mol_cm2_s(Polymorph::Aragonite, om, 25.0)), zm(ZM89_ARAGONITE, om));
        println!("{om:5.2}   {bc:8.1} / {zc:8.1} = {:.2}              {ba:8.1} / {za:8.1} = {:.2}", bc / zc, ba / za);
        assert!(bc / zc > 1.0 / 3.0 && bc / zc < 3.0, "calcite at {om}");
        assert!(ba / za > 1.0 / 3.0 && ba / za < 3.0, "aragonite at {om}");
    }
    // Mucci et al. 1989 aragonite seeds (Hashim et al. sect. 4.3: 26.50
    // umol m-2 h-1, order 1.5), at the surface aragonite Omega.
    let m89 = MUCCI89_ARAGONITE_K_UMOL_M2_H * (3.39f64 - 1.0).powf(MUCCI89_ARAGONITE_N);
    let ours = umol_m2_h(rate_mol_cm2_s(Polymorph::Aragonite, 3.39, 25.0));
    println!(
        "aragonite at Omega 3.39: B&W {ours:.0}, Z&M {:.0}, Mucci et al. 1989 {m89:.0} umol m-2 h-1",
        zm(ZM89_ARAGONITE, 3.39)
    );
    assert!(ours / m89 > 1.0 / 3.0 && ours / m89 < 3.0);
}

#[test]
fn the_surface_ocean_is_supersaturated_and_grows_a_seed_at_micrometres_a_year() {
    let v = surface_sea(1.0e9);
    let (oc, oa) = saturation(&v, T25).unwrap();
    println!("surface ocean: Omega calcite {oc:.3}, aragonite {oa:.3} (sea.rs: 5.14, 3.39)");
    assert!(near(oc, 5.14, 0.01) && near(oa, 3.39, 0.01));
    // The vector's own calcium gives sea.rs's Omega at the reference calcium.
    let c = sea::speciate(2000.0e-6, 2300.0e-6, T25, 35.0).unwrap();
    assert!(rel(oc, c.omega_calcite, 1e-4) && rel(oa, c.omega_aragonite, 1e-4));
    // Growth on a seed: v (mol cm-2 s-1) x molar volume (cm3/mol) = cm/s.
    for (which, om, vol) in [(Polymorph::Calcite, oc, 36.89), (Polymorph::Aragonite, oa, 34.15)] {
        let v = rate_mol_cm2_s(which, om, 25.0);
        let um_yr = v * vol * YEAR_S * 1e4;
        println!("{which:?}: {:.1} umol m-2 h-1 = {um_yr:.0} um/yr of overgrowth on a seed", umol_m2_h(v));
        assert!(um_yr > 1.0 && um_yr < 1000.0);
    }
}

// ---- carbonate: why the open ocean stays supersaturated -------------------------

#[test]
fn magnesium_slows_calcite_and_leaves_aragonite_alone() {
    // Berner 1975 via the BRGM review p. 40.
    assert_eq!(mg_factor(Polymorph::Calcite, 1.0), 1.0, "the B&W constants hold seawater's Mg");
    assert_eq!(mg_factor(Polymorph::Calcite, 1.7), 1.0, "no source above seawater Mg");
    assert!(near(mg_factor(Polymorph::Calcite, 0.05), 20.0, 1e-12), "'a factor greater than 20'");
    assert!(near(mg_factor(Polymorph::Calcite, 0.0), 20.0, 1e-12));
    assert!(near(mg_factor(Polymorph::Calcite, 0.02), 20.0, 1e-12), "'no retardation' below 5 %");
    let mut last = 20.0;
    for f in [0.06, 0.1, 0.3, 0.6, 0.9, 0.99] {
        let m = mg_factor(Polymorph::Calcite, f);
        assert!(m < last && m > 1.0, "monotone: {m}");
        last = m;
    }
    for f in [0.0, 0.05, 0.5, 1.0] {
        assert_eq!(mg_factor(Polymorph::Aragonite, f), 1.0);
    }
    // A Mg-free sea grows calcite twenty times faster at the same Omega.
    let seawater = rate_mol_cm2_s(Polymorph::Calcite, 5.14, 25.0) * mg_factor(Polymorph::Calcite, 1.0);
    let mg_free = rate_mol_cm2_s(Polymorph::Calcite, 5.14, 25.0) * mg_factor(Polymorph::Calcite, 0.0);
    assert!(near(mg_free / seawater, 20.0, 1e-9));
}

#[test]
fn the_open_ocean_has_no_seed_and_is_far_below_the_nucleation_threshold() {
    // Surface Omega_aragonite is far under 13-19: nothing new nucleates.
    let (_, oa) = saturation(&surface_sea(1.0e9), T25).unwrap();
    assert!(oa < NUCLEATION_OMEGA_ARAGONITE.0 / 3.0, "{oa}");
    // And with no seed surface the supersaturated sea grows nothing, however
    // long it waits.
    let mut sea = surface_sea(1.0e9);
    let mut layer = empty_layer();
    let before = sea;
    let p = precipitate_carbonate(&mut sea, &mut layer, Polymorph::Calcite, T25, 0.0, 1.0e9).unwrap();
    assert_eq!(p.mol, 0);
    assert_eq!(sea, before);
    assert!(layer.phases.is_empty());
    // A little seed surface and the same sea does precipitate.
    let p = precipitate_carbonate(&mut sea, &mut layer, Polymorph::Calcite, T25, 1.0e4, 1.0).unwrap();
    assert!(p.mol > 0);
}

// ---- carbonate: precipitating ----------------------------------------------------

#[test]
fn precipitation_moves_whole_moles_and_the_book_is_exact() {
    for which in [Polymorph::Calcite, Polymorph::Aragonite] {
        let mut sea = surface_sea(1.0e9);
        let mut layer = empty_layer();
        let b0 = whole_book(&layer, &sea);
        let w0 = read_sea(&sea).unwrap();
        let p = precipitate_carbonate(&mut sea, &mut layer, which, T25, 1.0e5, 2.0).unwrap();
        assert_eq!(whole_book(&layer, &sea).same(&b0), Ok(()), "{which:?}");
        layer.check().unwrap();
        assert_eq!(layer.mol_of(which.phase()), p.mol);
        assert!(p.mol > 1000);
        // Each CaCO3 takes one Ca and one C from the sea, and two charges of
        // alkalinity (the charge excess falls by the calcium's two).
        let w1 = read_sea(&sea).unwrap();
        assert!(near(w0.ca * w0.kg - w1.ca * w1.kg, p.mol as f64, 1.0));
        assert!(near(w0.dic * w0.kg - w1.dic * w1.kg, p.mol as f64, 1.0));
        assert!(near(w0.ta * w0.kg - w1.ta * w1.kg, 2.0 * p.mol as f64, 1.0));
        assert!(p.omega_end < p.omega_start);
        println!("{which:?}: {} mol, Omega {:.3} -> {:.3} in {} steps", p.mol, p.omega_start, p.omega_end, p.steps);
    }
}

#[test]
fn early_growth_follows_the_law_at_the_starting_omega() {
    // A small area for a short time: the sea hardly changes, so the moles are
    // k (Omega0 - 1)^n x area x time (a 1 % draw on the way to saturation).
    let area = 1.0e4;
    let years = 0.5;
    for which in [Polymorph::Calcite, Polymorph::Aragonite] {
        let mut sea = surface_sea(1.0e9);
        let (oc, oa) = saturation(&sea, T25).unwrap();
        let om0 = if which == Polymorph::Calcite { oc } else { oa };
        let mut layer = empty_layer();
        let p = precipitate_carbonate(&mut sea, &mut layer, which, T25, area, years).unwrap();
        let expect = rate_mol_cm2_s(which, om0, 25.0) * 1e4 * area * years * YEAR_S;
        println!("{which:?}: {} mol against {expect:.0} at the starting Omega", p.mol);
        assert!(p.mol as f64 <= expect + 1.0);
        assert!(rel(p.mol as f64, expect, 0.04), "{} vs {expect}", p.mol);
    }
}

/// An independent integration of the same law, in the test: classical RK4 on
/// x' = area x rate(Omega(x)) over the moles per kg removed, `n` steps.
fn rk4_moles(which: Polymorph, area_m2: f64, years: f64, n: usize) -> f64 {
    let sea0 = surface_sea(1.0e9);
    let w0 = read_sea(&sea0).unwrap();
    let f = |x: f64| -> f64 {
        let w = Water { dic: w0.dic - x, ta: w0.ta - 2.0 * x, ca: w0.ca - x, ..w0 };
        let om = omega_of(&w, which, T25).unwrap();
        // mol/s over the area, per kg of sea.
        rate_mol_cm2_s(which, om, 25.0 + (T25 - 273.15 - 25.0)) * 1e4 * area_m2 / w0.kg
    };
    let h = years * YEAR_S / n as f64;
    let mut x = 0.0;
    for _ in 0..n {
        let k1 = f(x);
        let k2 = f(x + 0.5 * h * k1);
        let k3 = f(x + 0.5 * h * k2);
        let k4 = f(x + h * k3);
        x += h / 6.0 * (k1 + 2.0 * k2 + 2.0 * k3 + k4);
    }
    x * w0.kg
}

#[test]
fn the_stepping_agrees_with_an_independent_integration() {
    // A run that goes most of the way to saturation, against a fine RK4 of the
    // same law and Omega. (Mass change of the sea is left out of the RK4 and
    // is 1e-5 of the sea.)
    for (which, area, years) in [(Polymorph::Calcite, 1.5e5, 1.0), (Polymorph::Aragonite, 5.0e4, 1.0)] {
        let mut sea = surface_sea(1.0e9);
        let mut layer = empty_layer();
        let p = precipitate_carbonate(&mut sea, &mut layer, which, T25, area, years).unwrap();
        let truth = rk4_moles(which, area, years, 4000);
        println!("{which:?}: stepping {} mol, RK4 {truth:.0} mol, Omega {:.3} -> {:.3}", p.mol, p.omega_start, p.omega_end);
        assert!(rel(p.mol as f64, truth, 0.015), "{} vs {truth}", p.mol);
        assert!(p.omega_end > 1.5, "a run that is still on its way");
    }
}

#[test]
fn growth_runs_down_to_saturation_and_stops_there() {
    let mut sea = surface_sea(1.0e9);
    let mut layer = empty_layer();
    let p = precipitate_carbonate(&mut sea, &mut layer, Polymorph::Aragonite, T25, 1.0e9, 1.0e4).unwrap();
    println!("to saturation: {} mol aragonite, Omega {:.3} -> {:.8} in {} steps", p.mol, p.omega_start, p.omega_end, p.steps);
    // Within a mole of saturation (a mole is ~1e-5 of Omega here), not past it.
    assert!(p.omega_end >= 1.0 - 1.0e-5 && p.omega_end - 1.0 < 3.0e-5, "{}", p.omega_end);
    // The calcite Omega of the same water is above 1 still (aragonite is the
    // more soluble); calling again moves nothing more.
    let (oc, oa) = saturation(&sea, T25).unwrap();
    assert!(oc > oa && oc > 1.0);
    let again = precipitate_carbonate(&mut sea, &mut layer, Polymorph::Aragonite, T25, 1.0e9, 1.0e4).unwrap();
    assert!(again.mol <= 1);
    // How much that was: a fraction of a mmol of the sea's 10 mmol of calcium a kg.
    let per_kg = p.mol as f64 / 1.0e9;
    println!("{:.3} mmol/kg of CaCO3 to saturation (Ca is {:.2} mmol/kg)", per_kg * 1e3, sea::calcium(35.0) * 1e3);
    assert!(per_kg > 0.05e-3 && per_kg < 1.0e-3);
}

#[test]
fn pieces_of_time_add_up() {
    let whole = {
        let mut sea = surface_sea(1.0e9);
        let mut layer = empty_layer();
        precipitate_carbonate(&mut sea, &mut layer, Polymorph::Calcite, T25, 1.0e5, 0.8).unwrap().mol
    };
    let mut sea = surface_sea(1.0e9);
    let mut layer = empty_layer();
    let mut sum = 0;
    for _ in 0..4 {
        sum += precipitate_carbonate(&mut sea, &mut layer, Polymorph::Calcite, T25, 1.0e5, 0.2).unwrap().mol;
    }
    println!("0.8 yr in one call {whole} mol, in four {sum} mol");
    assert!(rel(sum as f64, whole as f64, 0.01));
}

#[test]
fn temperature_changes_the_rate_and_the_book_still_closes() {
    let r5 = rate_mol_cm2_s(Polymorph::Calcite, 5.14, 5.0);
    let r25 = rate_mol_cm2_s(Polymorph::Calcite, 5.14, 25.0);
    println!("calcite at Omega 5.14: 5 C {:.1}, 25 C {:.1} umol m-2 h-1", umol_m2_h(r5), umol_m2_h(r25));
    for t in [283.15, 298.15, 308.15] {
        let mut sea = surface_sea(1.0e9);
        let mut layer = empty_layer();
        let b0 = whole_book(&layer, &sea);
        let (oc, _) = saturation(&sea, t).unwrap();
        let p = precipitate_carbonate(&mut sea, &mut layer, Polymorph::Calcite, t, 1.0e5, 1.0).unwrap();
        assert_eq!(whole_book(&layer, &sea).same(&b0), Ok(()));
        println!("{:.0} C: Omega_c {oc:.2}, {} mol in a year on 1e5 m2", t - 273.15, p.mol);
        assert!(p.mol > 0);
    }
}

#[test]
fn a_refusal_changes_nothing() {
    let sea0 = surface_sea(1.0e9);
    let layer0 = empty_layer();
    let cases: [(f64, f64, f64, &str); 5] = [
        (T25, -1.0, 1.0, "negative area"),
        (T25, 1.0, f64::NAN, "NaN years"),
        (T25, f64::INFINITY, 1.0, "infinite area"),
        (270.0, 1.0, 1.0, "too cold"),
        (330.0, 1.0, 1.0, "too hot"),
    ];
    for (t, area, years, why) in cases {
        let mut sea = sea0;
        let mut layer = layer0.clone();
        assert!(precipitate_carbonate(&mut sea, &mut layer, Polymorph::Calcite, t, area, years).is_err(), "{why}");
        assert_eq!(sea, sea0, "{why}");
        assert_eq!(layer, layer0, "{why}");
    }
    // Fresh water (no chlorine) and a brackish sea outside S 5-44.
    let mut fresh = sea0;
    fresh[at(El::Cl)] = 0;
    let mut layer = layer0.clone();
    assert!(matches!(
        precipitate_carbonate(&mut fresh, &mut layer, Polymorph::Calcite, T25, 1.0, 1.0),
        Err(DepositError::Input(_))
    ));
    let mut brackish = seawater_vector(1.0e9, 3.0, 2000.0e-6, 2300.0e-6);
    let b = brackish;
    assert!(matches!(
        precipitate_carbonate(&mut brackish, &mut layer, Polymorph::Calcite, T25, 1.0, 1.0),
        Err(DepositError::Range(_))
    ));
    assert_eq!(brackish, b);
}

// ---- hydrothermal exchange --------------------------------------------------------

/// Prause et al. 2022 Table 2, SE-01 sideromelane (the basalt the quench tests
/// use), wt% of the ten oxides it prints; the stand-in basalt for the rock.
const BASALT: [(Ox, f64); 10] = [
    (Ox::SiO2, 46.66),
    (Ox::TiO2, 2.61),
    (Ox::Al2O3, 16.32),
    (Ox::FeO, 12.33),
    (Ox::MnO, 0.21),
    (Ox::MgO, 5.79),
    (Ox::CaO, 9.59),
    (Ox::Na2O, 3.86),
    (Ox::K2O, 0.71),
    (Ox::P2O5, 0.37),
];

/// Whole moles of `grams` of the analysis, oxygen following the cations (as
/// quench's tests do). All iron is FeO.
fn basalt_glass(grams: f64) -> Glass {
    let mut g = Glass::default();
    for &(ox, wt) in &BASALT {
        let (cat, oxy) = ox.cations_oxygens();
        let el = match ox {
            Ox::SiO2 => El::Si,
            Ox::TiO2 => El::Ti,
            Ox::Al2O3 => El::Al,
            Ox::FeO => El::Fe,
            Ox::MnO => El::Mn,
            Ox::MgO => El::Mg,
            Ox::CaO => El::Ca,
            Ox::Na2O => El::Na,
            Ox::K2O => El::K,
            Ox::P2O5 => El::P,
            _ => unreachable!(),
        };
        let cations = (grams * wt / 100.0 / ox.molar_mass() * cat as f64).round() as i64;
        g.el[at(el)] += cations;
        g.el[at(El::O)] += (cations * oxy as i64 + cat as i64 / 2) / cat as i64;
    }
    g
}

/// 1000 tonnes of basalt, a pillow lava layer.
fn rock() -> Layer {
    quench(&basalt_glass(1.0e9), Contact::Effusive, 0)
}

/// Von Damm's mean of the four 21 N vents with Cl-scaling, written out from
/// the printed rows: per species, mean of (value x 541 / Cl_vent), mmol/kg
/// (umol/kg for Mn and Fe).
fn expected_end_member() -> (f64, f64, f64, f64, f64, f64, f64) {
    let rows = [
        // Na, K, Ca, SiO2, H2S, Mn, Fe, Cl
        (510.0, 25.8, 20.8, 19.5, 6.6, 1002.0, 871.0, 579.0),
        (432.0, 23.2, 15.6, 17.6, 7.3, 960.0, 1664.0, 489.0),
        (439.0, 23.2, 16.6, 17.3, 7.5, 699.0, 750.0, 496.0),
        (443.0, 23.9, 11.7, 15.6, 8.4, 878.0, 2429.0, 496.0),
    ];
    let m = |i: usize| rows.iter().map(|r| [r.0, r.1, r.2, r.3, r.4, r.5, r.6][i] * 541.0 / r.7).sum::<f64>() / 4.0;
    (m(0), m(1), m(2), m(3), m(4), m(5), m(6))
}

#[test]
fn the_end_member_is_the_mean_of_the_four_vents_per_unit_chlorine() {
    let em = end_member(&EPR_21N, 0.541);
    let (na, k, ca, si, h2s, mn, fe) = expected_end_member();
    println!(
        "end-member at Cl 541: Na {na:.1} K {k:.2} Ca {ca:.2} SiO2 {si:.2} H2S {h2s:.2} mmol/kg, Mn {mn:.0} Fe {fe:.0} umol/kg"
    );
    assert!(near(em.na * 1e3, na, 1e-9) && near(em.k * 1e3, k, 1e-9) && near(em.ca * 1e3, ca, 1e-9));
    assert!(near(em.si * 1e3, si, 1e-9) && near(em.h2s * 1e3, h2s, 1e-9));
    assert!(near(em.mn * 1e6, mn, 1e-6) && near(em.fe * 1e6, fe, 1e-6));
    // The raw rows are as the extract's Tables 2a-2c print them.
    assert_eq!(EPR_21N[1].name, "21N EPR OBS");
    assert_eq!((EPR_21N[1].na, EPR_21N[1].ca, EPR_21N[1].cl, EPR_21N[1].h2s), (432.0, 15.6, 489.0, 7.3));
    assert_eq!((EPR_21N[3].mn, EPR_21N[3].fe), (878.0, 2429.0));
    // Each vent's fluid is charge-balanced by what is measured to within 1 %
    // of its chlorine (the rest is Li, Sr, H+ and the like, not transcribed).
    for v in EPR_21N {
        let plus = v.na + v.k + 2.0 * v.ca + 2.0 * (v.mn + v.fe) * 1e-3;
        let resid = plus - v.cl;
        assert!(resid.abs() < 0.01 * v.cl, "{}: {resid:.2} meq/kg", v.name);
    }
}

#[test]
fn per_kg_exchange_is_the_end_member_minus_seawater() {
    // Standard seawater, per kg. The expected differences are Von Damm's own:
    // the end-member (Cl-scaled to his seawater's 541) minus his seawater row
    // (Na 464, K 9.8, Ca 10.2, SiO2 0.16; Mg 52.7 and sulfate 27.9 to zero).
    let v = surface_sea(1.0e9);
    let d = exchange_per_kg(&v, &EPR_21N).unwrap();
    let (na, k, ca, si, h2s, mn, fe) = expected_end_member();
    let want = [
        ("Na", El::Na, na - VD90_SEAWATER.na, 1.0),
        ("K", El::K, k - VD90_SEAWATER.k, 1.0),
        ("Ca", El::Ca, ca - VD90_SEAWATER.ca, 1.0),
        ("Si", El::Si, si - VD90_SEAWATER.sio2, 1.0),
        ("Mg", El::Mg, -VD90_SEAWATER_MG_MMOL, 0.5),
        // The sea's S is sulfate, all lost; the end-member's S is H2S.
        ("S", El::S, h2s - VD90_SEAWATER_SO4_MMOL, 1.0),
        ("Mn", El::Mn, mn * 1e-3, 0.05),
        ("Fe", El::Fe, fe * 1e-3, 0.05),
    ];
    println!("per kg of fluid, mmol: model against Von Damm Table 2 (end-member - seawater)");
    for (name, e, expect, tol) in want {
        let model = d[at(e)] * 1e3;
        println!("  {name:>2}: {model:8.2}  vs {expect:8.2}");
        assert!(near(model, expect, tol), "{name}: {model} vs {expect}");
    }
    // Chlorine, hydrogen and carbon do not move.
    assert_eq!(d[at(El::Cl)], 0.0);
    assert_eq!(d[at(El::H)], 0.0);
    assert_eq!(d[at(El::C)], 0.0);
}

#[test]
fn the_exchange_is_exact_and_goes_the_way_the_sources_say() {
    let mut sea = surface_sea(1.0e9);
    let mut layer = rock();
    let b0 = whole_book(&layer, &sea);
    let (s0, g0) = (sea, layer.glass.unwrap());
    let fluid = 1.0e6;
    let ex = vent_exchange(&mut sea, &mut layer, fluid, 623.15).unwrap();
    assert!(ex.hot);
    assert_eq!(ex.short, [0; N_EL]);
    assert_eq!(whole_book(&layer, &sea).same(&b0), Ok(()), "book");
    layer.check().unwrap();
    let g1 = layer.glass.unwrap();
    for i in 0..N_EL {
        assert_eq!(sea[i] - s0[i], ex.sea_gain[i], "{:?}", ELS[i]);
        assert_eq!(g1.el[i] - g0.el[i], -ex.sea_gain[i], "{:?}", ELS[i]);
    }
    assert_eq!(g1.fe3, g0.fe3);
    // Mg to the rock: the fluid's whole Mg (Tivey Table 1: Mg 0 in the
    // end-member), and the rock gets it.
    let mg_in_fluid = s0[at(El::Mg)] as f64 * fluid / mass_kg(&s0);
    assert!(near(-ex.sea_gain[at(El::Mg)] as f64, mg_in_fluid, 1.0), "{} vs {mg_in_fluid}", ex.sea_gain[at(El::Mg)]);
    assert!(g1.el[at(El::Mg)] > g0.el[at(El::Mg)]);
    // Ca, Si, Fe, Mn, K, Na leave the rock for the sea (hydrothermal.md: "Mg
    // to the rock, Ca, Fe, Mn, Si, K ... from it"); the sea loses sulfate S.
    for e in [El::Ca, El::Si, El::Fe, El::Mn, El::K, El::Na] {
        assert!(ex.sea_gain[at(e)] > 0 && g1.el[at(e)] < g0.el[at(e)], "{e:?}");
    }
    assert!(ex.sea_gain[at(El::S)] < 0 && g1.el[at(El::S)] > 0);
    let g = |e: El| ex.sea_gain[at(e)];
    println!(
        "1e6 kg of fluid, mol to the sea: Mg {} Ca {} Si {} Fe {} Mn {} K {} Na {} S {} O {}",
        g(El::Mg),
        g(El::Ca),
        g(El::Si),
        g(El::Fe),
        g(El::Mn),
        g(El::K),
        g(El::Na),
        g(El::S),
        g(El::O)
    );
    // The fluid's Mg: 0.0528 mol/kg x 1e6 kg.
    assert!(near(-g(El::Mg) as f64, 5.28e4, 1.0e3));
}

#[test]
fn the_vent_fluid_leaves_the_sea_poorer_in_alkalinity_and_less_saturated() {
    // The convention of `Water::ta`: S as sulfate, Fe and Mn uncounted. Per kg
    // of fluid the sea's charge excess changes by 2 dCa + dNa + dK + 2 dMg
    // - 2 dS, about -22 meq/kg (the acid of the sulfide, Fe and Mn that the
    // oxic sea will make).
    let mut sea = surface_sea(1.0e9);
    // A rock big enough that K, the scarcest of what it gives, is not short.
    let mut layer = quench(&basalt_glass(1.0e11), Contact::Effusive, 0);
    let d = exchange_per_kg(&sea, &EPR_21N).unwrap();
    let per_kg = 2.0 * d[at(El::Ca)] + d[at(El::Na)] + d[at(El::K)] + 2.0 * d[at(El::Mg)] - 2.0 * d[at(El::S)];
    println!("alkalinity change per kg of fluid: {:.2} mmol/kg", per_kg * 1e3);
    assert!(per_kg < -0.015 && per_kg > -0.030);
    let w0 = read_sea(&sea).unwrap();
    let (oc0, _) = saturation(&sea, T25).unwrap();
    let ex = vent_exchange(&mut sea, &mut layer, 1.0e7, 623.15).unwrap();
    assert_eq!(ex.short, [0; N_EL]);
    let w1 = read_sea(&sea).unwrap();
    let frac = 1.0e7 / w0.kg;
    assert!(rel(w1.ta - w0.ta, per_kg * frac, 0.002), "{} vs {}", w1.ta - w0.ta, per_kg * frac);
    let (oc1, _) = saturation(&sea, T25).unwrap();
    println!(
        "1 % of the sea through the vents: TA {:.1} -> {:.1} umol/kg, Omega_c {oc0:.3} -> {oc1:.3}",
        w0.ta * 1e6,
        w1.ta * 1e6
    );
    assert!(oc1 < oc0);
    // Mg falls by the circulated fraction.
    assert!(near(w1.mg_rel, 1.0 - frac, 2e-4));
}

#[test]
fn the_sulfate_fate_and_the_calcium_ceiling_agree_with_coogan() {
    // Coogan, Seyfried & Pester 2019: "only ~20% of seawater sulfate escapes
    // precipitation into sulfates and is instead reduced to H2S".
    let n = sea::composition(35.0);
    let d = exchange_per_kg(&surface_sea(1.0e9), &EPR_21N).unwrap();
    let em = end_member(&EPR_21N, n[Sol::Cl as usize]);
    let reduced = em.h2s / n[Sol::SO4 as usize];
    println!("sulfate reduced to H2S: {:.0} % (Coogan: ~20 %)", reduced * 100.0);
    assert!(reduced > 0.15 && reduced < 0.35);
    // Coogan eq. 5, Ca_HF(major) = Ca_SW + Mg_SW - SO4_SW: the most Ca a fluid
    // can carry if all the Mg is exchanged for Ca and all the sulfate leaves as
    // anhydrite; the extract's derived 35.2 mmol/kg with Tivey's values. The
    // end-member Ca sits under that ceiling.
    let ceiling = n[Sol::Ca as usize] + n[Sol::Mg as usize] - n[Sol::SO4 as usize];
    println!("Coogan eq. 5 ceiling {:.1} mmol/kg; 21N end-member Ca {:.1}", ceiling * 1e3, em.ca * 1e3);
    assert!(near(ceiling * 1e3, 35.2, 1.0));
    assert!(em.ca < ceiling);
    // The Mg the rock takes is far more than the Ca it gives at 21 N: the
    // rest goes with the sulfate, as anhydrite, and into Na and K.
    assert!(d[at(El::Ca)] < 0.2 * -d[at(El::Mg)]);
}

#[test]
fn global_fluxes_against_ligi_shalev_and_coogan() {
    // Water flux through hot basalt: 3-5e13 kg/yr (Ligi et al. 2013, "ref. 16"
    // = Elderfield & Schultz 1996, not obtained); Shalev et al. 2019: 0.5-3e13.
    let flux = [3.0e13, 5.0e13];
    let d = exchange_per_kg(&surface_sea(1.0e9), &EPR_21N).unwrap();
    let mg = -d[at(El::Mg)];
    let ca = d[at(El::Ca)];
    let tmol = |per_kg: f64, kg: f64| per_kg * kg / 1.0e12;
    println!(
        "Mg lost to the rock: {:.2}-{:.2} Tmol/yr (Ligi 1.6-2.7; Shalev 0.2-1.4 with 47 mmol/kg)",
        tmol(mg, flux[0]),
        tmol(mg, flux[1])
    );
    assert!(near(tmol(mg, flux[0]), 1.6, 0.1) && near(tmol(mg, flux[1]), 2.7, 0.1));
    assert!(near(tmol(0.047, 3.0e13), 1.4, 0.05), "Shalev's top: 47 mmol/kg x 3e13 kg/yr");
    // Ca: Ligi gives 0.8-1.25e12 mol/yr (refs 6, 15, 20, 24). The 21 N
    // end-member alone gives a third of it ...
    let (lo, hi) = (tmol(ca, flux[0]), tmol(ca, flux[1]));
    println!("Ca gained from the rock, 21 N end-member: {lo:.2}-{hi:.2} Tmol/yr (Ligi 0.8-1.25)");
    assert!(hi < 0.5 * 0.8, "21 N is a Ca-poor field");
    // ... but the mean Ca of the basalt-hosted fields of Von Damm Table 2a
    // (24 vents transcribed in the extract, raw) gives the source's range.
    let ca_vents = [
        40.2, 34.3, 34.3, 24.6, // Galapagos CB GE DL OB
        20.8, 15.6, 16.6, 11.7, // 21N EPR NGS OBS SW HG
        96.4, 84.7, 77.3, // Juan de Fuca Plume, Vent 1, Vent 3
        55.0, 44.6, 53.7, 54.8, 22.5, 35.2, 10.6, // 11-13N EPR
        26.0, // TAG
        9.9, 10.5, // MARK-1, MARK-2
        37.3, 46.8, 10.2, // Axial HE/HI/MR, Inferno, VM/Crack
    ];
    assert_eq!(ca_vents.len(), 24);
    let mean = ca_vents.iter().sum::<f64>() / ca_vents.len() as f64;
    let dca = (mean - VD90_SEAWATER.ca) * 1e-3;
    let (lo, hi) = (tmol(dca, flux[0]), tmol(dca, flux[1]));
    println!("Ca from the all-field mean {mean:.1} mmol/kg: {lo:.2}-{hi:.2} Tmol/yr (Ligi 0.8-1.25)");
    assert!(near(lo, 0.8, 0.1) && near(hi, 1.25, 0.1));
    // And that mean sits at Coogan's eq. 5 ceiling (35.2 mmol/kg) within 5 %.
    assert!(rel(mean, 35.2, 0.05), "{mean}");
}

#[test]
fn a_stripped_sea_loses_calcites_inhibition() {
    // Mg removed by the vents is what lifts calcite's inhibition: circulate
    // most of the sea five times; Mg/Cl falls below 5 % of seawater's and the
    // sea's mg_rel feeds `mg_factor`.
    let mut sea = surface_sea(1.0e6);
    let mut layer = rock();
    let mut w = read_sea(&sea).unwrap();
    assert!(near(w.mg_rel, 1.0, 1e-4));
    for _ in 0..5 {
        let kg = mass_kg(&sea);
        // The rock for the whole run: topped up so it never runs short.
        layer.glass = Some(basalt_glass(1.0e9));
        let ex = vent_exchange(&mut sea, &mut layer, 0.9 * kg, 623.15).unwrap();
        assert_eq!(ex.short, [0; N_EL]);
        w = read_sea(&sea).unwrap();
    }
    println!(
        "after five passes of 90 % of the sea: Mg/Mg_sw {:.2e}, calcite factor {}",
        w.mg_rel,
        mg_factor(Polymorph::Calcite, w.mg_rel)
    );
    assert!(w.mg_rel < MG_NO_RETARDATION_BELOW);
    assert!(near(mg_factor(Polymorph::Calcite, w.mg_rel), 20.0, 1e-9));
}

#[test]
fn cold_glassless_and_scarce_cases_are_handled() {
    let sea0 = surface_sea(1.0e9);
    // Below 150 C nothing moves.
    let mut sea = sea0;
    let mut layer = rock();
    let l0 = layer.clone();
    let ex = vent_exchange(&mut sea, &mut layer, 1.0e6, 400.0).unwrap();
    assert!(!ex.hot);
    assert_eq!(sea, sea0);
    assert_eq!(layer, l0);
    // At 150 C it does (the gate is `>=`).
    let ex = vent_exchange(&mut sea, &mut layer, 1.0e6, VENT_MIN_K).unwrap();
    assert!(ex.hot);
    // No glass: refused, unchanged.
    let mut sea = sea0;
    let mut crystalline = empty_layer();
    assert_eq!(vent_exchange(&mut sea, &mut crystalline, 1.0e6, 623.15), Err(DepositError::NoGlass));
    assert_eq!(sea, sea0);
    // More fluid than the sea holds, a negative mass, no chlorine.
    let mut layer = rock();
    assert!(matches!(vent_exchange(&mut sea, &mut layer, 2.0e9, 623.15), Err(DepositError::Input(_))));
    assert!(matches!(vent_exchange(&mut sea, &mut layer, -1.0, 623.15), Err(DepositError::Input(_))));
    let mut fresh = sea0;
    fresh[at(El::Cl)] = 0;
    assert!(matches!(vent_exchange(&mut fresh, &mut layer, 1.0, 623.15), Err(DepositError::Input(_))));
    assert_eq!(layer, rock());
    // A small rock limits the gain, not the book: the shortfall is reported.
    let mut small = quench(&basalt_glass(1.0e5), Contact::Effusive, 0);
    let mut sea = sea0;
    let b0 = whole_book(&small, &sea);
    let ex = vent_exchange(&mut sea, &mut small, 1.0e8, 623.15).unwrap();
    let short: Vec<_> = ELS.iter().zip(ex.short.iter()).filter(|&(_, &s)| s > 0).map(|(e, s)| (*e, *s)).collect();
    println!("small rock: short of {short:?}");
    assert!(!short.is_empty());
    assert_eq!(whole_book(&small, &sea).same(&b0), Ok(()));
    small.check().unwrap();
    // Ferric iron stays in the glass: a glass of nothing but Fe3+ gives no Fe.
    let mut ferric = quench(&basalt_glass(1.0e9), Contact::Effusive, 0);
    let mut g = ferric.glass.unwrap();
    g.fe3 = g.el[at(El::Fe)];
    ferric.glass = Some(g);
    let mut sea = sea0;
    let ex = vent_exchange(&mut sea, &mut ferric, 1.0e6, 623.15).unwrap();
    assert_eq!(ex.sea_gain[at(El::Fe)], 0);
    assert!(ex.short[at(El::Fe)] > 0);
    ferric.check().unwrap();
}

// ---- settling --------------------------------------------------------------------

/// settling.md, the Wikipedia draft's worked simplification (verbatim):
/// "w_s = 16.17 D^2 / (1.8x10^-5 + (12.1275 D^3)^(0.5))", for sieve diameters,
/// g = 9.8, R = 1.65, nu = 1e-6.
fn draft_simplified(d: f64) -> f64 {
    16.17 * d * d / (1.8e-5 + (12.1275 * d * d * d).sqrt())
}

const G98: f64 = 9.8;
const RHO_W: f64 = 1000.0;
const RHO_QUARTZ: f64 = 2650.0;
const MU: f64 = 1.0e-3; // nu = 1e-6 m2/s at rho_w = 1000

#[test]
fn the_settling_equation_is_the_drafts_worked_formula() {
    for d in [1e-6, 1e-5, 6.3e-5, 1e-4, 2.5e-4, 1e-3, 5e-3, 0.02, 0.1] {
        let w = settling_velocity(d, RHO_QUARTZ, RHO_W, MU, G98);
        let s = draft_simplified(d);
        assert!(rel(w, s, 1e-12), "D {d}: {w} vs {s}");
    }
    assert!(near(NU_FRESH_20C, MU / RHO_W, 1e-18));
    // The extract's DERIVED example values: 0.1 mm 0.0075, 0.25 mm 0.032,
    // 1 mm 0.126, 5 mm 0.324 m/s.
    for (d, v) in [(1e-4, 0.0075), (2.5e-4, 0.032), (1e-3, 0.126), (5e-3, 0.324)] {
        let w = settling_velocity(d, RHO_QUARTZ, RHO_W, MU, G98);
        println!("quartz {:.2} mm: {w:.4} m/s (extract {v})", d * 1e3);
        assert!(rel(w, v, 0.02), "{d}: {w} vs {v}");
    }
    // Silt and sand: 10 um silt falls 9e-5 m/s (Stokes), 0.25 mm sand 0.03
    // m/s, and coarser grains always fall faster.
    let silt = settling_velocity(1e-5, RHO_QUARTZ, RHO_W, MU, G98);
    let sand = settling_velocity(2.5e-4, RHO_QUARTZ, RHO_W, MU, G98);
    println!("10 um silt {silt:.3e} m/s, 0.25 mm sand {sand:.4} m/s");
    assert!(near(silt, 8.9e-5, 0.2e-5) && sand > 300.0 * silt);
    let mut last = 0.0;
    for k in 0..40 {
        let w = settling_velocity(1e-6 * 1.3f64.powi(k), RHO_QUARTZ, RHO_W, MU, G98);
        assert!(w > last);
        last = w;
    }
}

#[test]
fn it_tends_to_stokes_for_fine_grains_and_a_constant_drag_for_coarse() {
    // Abstract: "converges on Stokes' law for small grains and a constant drag
    // coefficient for large grains".
    for shape in [SMOOTH_SPHERES, NATURAL_SIEVE, NATURAL_NOMINAL, ULTRA_ANGULAR] {
        let fine = 1.0e-7;
        let w = settling_velocity_shaped(fine, RHO_QUARTZ, RHO_W, MU, G98, shape);
        let st = stokes_velocity(fine, RHO_QUARTZ, RHO_W, MU, G98, shape);
        assert!(rel(w, st, 1e-3), "{shape:?}: {w} vs Stokes {st}");
        let coarse = 100.0;
        let w = settling_velocity_shaped(coarse, RHO_QUARTZ, RHO_W, MU, G98, shape);
        let dr = drag_velocity(coarse, RHO_QUARTZ, RHO_W, G98, shape);
        assert!(rel(w, dr, 1e-3), "{shape:?}: {w} vs drag {dr}");
    }
    // The extract: "Pure Stokes would give 0.0090, 0.056, 0.90, 22 m/s" at 0.1,
    // 0.25, 1, 5 mm: Stokes is only good below ~0.1 mm.
    for (d, v) in [(1e-4, 0.0090), (2.5e-4, 0.056), (1e-3, 0.90), (5e-3, 22.0)] {
        let st = stokes_velocity(d, RHO_QUARTZ, RHO_W, MU, G98, NATURAL_SIEVE);
        assert!(rel(st, v, 0.03), "{d}: {st} vs {v}");
    }
    // The extract's constants table: smooth spheres fall faster than natural
    // grains, the ultra-angular limit slowest.
    let at_mm = |s| settling_velocity_shaped(1e-3, RHO_QUARTZ, RHO_W, MU, G98, s);
    assert!(at_mm(SMOOTH_SPHERES) > at_mm(NATURAL_SIEVE));
    assert!(at_mm(NATURAL_SIEVE) > at_mm(NATURAL_NOMINAL));
    assert!(at_mm(NATURAL_NOMINAL) > at_mm(ULTRA_ANGULAR));
    // In between, at 1 mm, the formula is under both limits.
    assert!(at_mm(NATURAL_SIEVE) < stokes_velocity(1e-3, RHO_QUARTZ, RHO_W, MU, G98, NATURAL_SIEVE));
    assert!(at_mm(NATURAL_SIEVE) < drag_velocity(1e-3, RHO_QUARTZ, RHO_W, G98, NATURAL_SIEVE));
}

#[test]
fn settling_scales_with_the_water_and_the_pull() {
    // Viscous water slows a fine grain in proportion; a heavier world's pull
    // speeds a coarse one.
    let w1 = settling_velocity(2.0e-5, RHO_QUARTZ, RHO_W, 1.0e-3, G98);
    let w2 = settling_velocity(2.0e-5, RHO_QUARTZ, RHO_W, 2.0e-3, G98);
    assert!(rel(w2 / w1, 0.5, 0.01));
    let a = settling_velocity(0.05, RHO_QUARTZ, RHO_W, MU, 4.9);
    let b = settling_velocity(0.05, RHO_QUARTZ, RHO_W, MU, 9.8);
    assert!(rel(b / a, 2.0f64.sqrt(), 0.01), "drag-limited: w goes as sqrt(g)");
    // A grain no denser than the water, or of no size, does not settle.
    assert_eq!(settling_velocity(1e-3, 1000.0, RHO_W, MU, G98), 0.0);
    assert_eq!(settling_velocity(1e-3, 900.0, RHO_W, MU, G98), 0.0);
    assert_eq!(settling_velocity(0.0, RHO_QUARTZ, RHO_W, MU, G98), 0.0);
}

#[test]
fn the_shields_threshold_matches_the_extracts_values() {
    // settling.md "DERIVED sanity values" (nu 1e-6, R 1.65, g 9.81): D*, then
    // theta by Soulsby & Whitehouse and by Brownlie.
    let rows = [
        (1.0e-4, 2.53, 0.077, 0.096),
        (2.5e-4, 6.32, 0.0415, 0.0439),
        (1.0e-3, 25.3, 0.0314, 0.0348),
        (5.0e-3, 126.0, 0.0526, 0.0506),
        (2.0e-2, 506.0, 0.0555, 0.0570),
    ];
    for (d, dstar, sw, br) in rows {
        let ds = grain_parameter(d, RHO_QUARTZ, RHO_W, MU, 9.81);
        let (a, b) = (critical_shields(ds), critical_shields_brownlie(ds));
        println!(
            "{:5.2} mm: D* {ds:6.2} (extract {dstar})  theta S&W {a:.4} ({sw})  Brownlie {b:.4} ({br})",
            d * 1e3
        );
        assert!(rel(ds, dstar, 0.01), "D*");
        assert!(rel(a, sw, 0.02), "S&W at {d}");
        assert!(rel(b, br, 0.02), "Brownlie at {d}");
    }
    // 0.25 mm quartz: tau_c 0.168 Pa, u*c 0.0130 m/s.
    let tau = critical_shear_stress(2.5e-4, RHO_QUARTZ, RHO_W, MU, 9.81);
    let ustar = (tau / RHO_W).sqrt();
    println!("0.25 mm quartz: tau_c {tau:.3} Pa, u*c {ustar:.4} m/s (extract 0.168, 0.0130)");
    assert!(near(tau, 0.168, 0.003) && near(ustar, 0.0130, 0.0003));
    // Buffington & Montgomery 1997: rough turbulent flow, tau* ~ 0.06 (Shields'
    // one point), 0.045-0.046 (Gessler; Miller et al.), a 0.02-0.065 scatter;
    // both fits' asymptotes sit inside it.
    for ds in [500.0, 2000.0, 20000.0] {
        for th in [critical_shields(ds), critical_shields_brownlie(ds)] {
            assert!((0.045..=0.065).contains(&th), "{th}");
        }
    }
    // The minimum is in coarse sand/fine gravel, near D* ~ 25 (1 mm).
    let th = |d: f64| critical_shields(grain_parameter(d, RHO_QUARTZ, RHO_W, MU, 9.81));
    assert!(th(1e-3) < th(1e-4) && th(1e-3) < th(5e-3));
    // Fine grains: tau* tends to 0.30 (S&W) as D* -> 0.
    assert!(near(critical_shields(1e-6), 0.30, 1e-5));
}

#[test]
fn moves_is_the_stress_beating_the_threshold() {
    let tau_c = critical_shear_stress(2.5e-4, RHO_QUARTZ, RHO_W, MU, 9.81);
    assert!(moves(2.5e-4, 1.01 * tau_c, RHO_QUARTZ, RHO_W, MU, 9.81));
    assert!(!moves(2.5e-4, 0.99 * tau_c, RHO_QUARTZ, RHO_W, MU, 9.81));
    assert!(!moves(2.5e-4, 0.0, RHO_QUARTZ, RHO_W, MU, 9.81));
    // The threshold stress grows with grain size from sand up, so a stress
    // that moves sand does not move cobbles.
    let mut last = 0.0;
    for d in [2.5e-4, 1e-3, 4e-3, 1.6e-2, 6.4e-2] {
        let t = critical_shear_stress(d, RHO_QUARTZ, RHO_W, MU, 9.81);
        println!("{:.2} mm: tau_c {t:.3} Pa", d * 1e3);
        assert!(t > last);
        last = t;
    }
    let sand_tau = 1.0;
    assert!(moves(2.5e-4, sand_tau, RHO_QUARTZ, RHO_W, MU, 9.81));
    assert!(!moves(6.4e-2, sand_tau, RHO_QUARTZ, RHO_W, MU, 9.81));
    // A stronger pull holds grains down: the stress needed rises with g.
    assert!(
        critical_shear_stress(1e-3, RHO_QUARTZ, RHO_W, MU, 19.6) > critical_shear_stress(1e-3, RHO_QUARTZ, RHO_W, MU, 9.8)
    );
    // A grain no denser than the water has no threshold to speak of.
    assert_eq!(critical_shear_stress(1e-3, 900.0, RHO_W, MU, 9.8), 0.0);
}
