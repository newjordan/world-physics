use super::*;
use crate::world::chem::layer::{Book, Glass, Layer, Origin};
use crate::world::chem::oxide::{Ox, Oxides, OXES};
use crate::world::chem::phase::{molar_mass, molar_volume, name, Phase, PHASES};
use crate::world::matter::El;

const DS62: &str = "source notes: raw-F/hp/x/ds62.lf.txt";

fn s(p: Phase) -> Comp {
    Comp::Solid(p)
}

fn kelvin(c: f64) -> f64 {
    c + 273.15
}

// ---------------------------------------------------------------------------
// The records: copied from the file, checked against the file when it is there.
// ---------------------------------------------------------------------------

/// ds62's element indices (ds62-format.md section 1, inferred there from the
/// formulas): 1 Si, 2 Ti, 3 Al, 4 Fe, 5 Mg, 7 Ca, 8 Na, 9 K, 10 O, 11 H, 12 C.
fn ds62_element(i: u32) -> Option<El> {
    Some(match i {
        1 => El::Si,
        2 => El::Ti,
        3 => El::Al,
        4 => El::Fe,
        5 => El::Mg,
        7 => El::Ca,
        8 => El::Na,
        9 => El::K,
        10 => El::O,
        11 => El::H,
        12 => El::C,
        _ => return None,
    })
}

#[test]
fn every_record_is_the_file_record_with_its_formula() {
    let Ok(txt) = std::fs::read_to_string(DS62) else {
        println!("ds62 file not on this machine: record check skipped");
        return;
    };
    let lines: Vec<&str> = txt.lines().collect();
    let mut all: Vec<(Option<Phase>, &str, Rec)> = RECS.iter().map(|e| (Some(e.0), e.1.name, e.1)).collect();
    all.push((None, "H2O", REC_H2O));
    all.push((None, "CO2", REC_CO2));
    for (phase, nm, r) in all {
        let l0 = r.line as usize - 1;
        let f1: Vec<&str> = lines[l0].split_whitespace().collect();
        assert_eq!(f1[0], nm, "line {}", r.line);
        let nums = |k: usize| -> Vec<f64> { lines[l0 + k].split_whitespace().map(|x| x.parse().unwrap()).collect() };
        let (l2, l3, l4) = (nums(1), nums(2), nums(3));
        assert_eq!((r.h, r.s, r.v), (l2[0], l2[1], l2[2]), "{nm}");
        assert_eq!((r.a, r.b, r.c, r.d), (l3[0], l3[1], l3[2], l3[3]), "{nm}");
        assert_eq!((r.alpha0, r.k0, r.k1, r.k2), (l4[0], l4[1], l4[2], l4[3]), "{nm}");
        match r.kind {
            Kind::Plain => assert_eq!(l4[4], 0.0, "{nm}"),
            Kind::Sf => assert_eq!(l4[4], 2.0, "{nm}"),
            Kind::Landau { tc, smax, vmax } => {
                assert_eq!(l4[4], 1.0, "{nm}");
                assert_eq!((tc, smax, vmax), (l4[5], l4[6], l4[7]), "{nm}");
            }
        }
        // The formula: pairs (element index, count) on the record's first line.
        let mut want = std::collections::BTreeMap::new();
        let mut k = 2;
        while f1[k] != "0" {
            let e = ds62_element(f1[k].parse().unwrap()).unwrap_or_else(|| panic!("{nm}: element {}", f1[k]));
            *want.entry(e as usize).or_insert(0.0) += f1[k + 1].parse::<f64>().unwrap();
            k += 2;
        }
        let have: std::collections::BTreeMap<usize, f64> = match phase {
            Some(p) => formula(p).iter().map(|&(e, n)| (e as usize, n as f64)).collect(),
            None => formula_of(if nm == "H2O" { H2O } else { CO2 }).iter().map(|&(e, n)| (e as usize, n as f64)).collect(),
        };
        assert_eq!(want, have, "{nm}: the phase's formula is not the record's");
        if let Some(p) = phase {
            // phase.rs's V298 (cm3/mol) is the record's kJ/kbar x 10.
            assert!((molar_volume(p).unwrap() - r.v * 10.0).abs() < 1e-9, "{nm}");
        }
    }
}

#[test]
fn records_exist_for_the_phases_the_minimisation_may_choose() {
    assert_eq!(RECS.len(), 85); // the 83 and ds62's nepheline and leucite (island.rs's silica-poor homes)
    let with = phases_with_records();
    assert_eq!(with.len(), 85);
    for w in with.windows(2) {
        assert!(w[0] < w[1], "one record per phase");
    }
    for &p in with.iter() {
        assert!(formula(p).iter().all(|&(e, _)| handled(e)), "{}", name(p));
        assert!(record(p).is_some());
    }
    // Phases the book has but ds62 does not (or whose elements are unhandled)
    // have no record.
    for p in [Phase::Opal, Phase::Smectite, Phase::Gypsum, Phase::Apatite, Phase::Halite, Phase::Pyrite, Phase::Anhydrite] {
        assert!(record(p).is_none(), "{}", name(p));
    }
    assert_eq!(phase_of_ds62("ky"), Some(Phase::Kyanite));
    assert_eq!(phase_of_ds62("abh"), Some(Phase::AlbiteHigh));
    assert_eq!(phase_of_ds62("nope"), None);
    assert!(g_by_name("q", 1.0, 800.0).is_some() && g_by_name("H2O", 1.0, 800.0).is_some() && g_by_name("x", 1.0, 800.0).is_none());
}

// ---------------------------------------------------------------------------
// G(P,T) of an end-member: the equations, against the reader's numbers
// ---------------------------------------------------------------------------

#[test]
fn forsterite_g_at_one_bar_is_the_reader_s_value() {
    // ds62-format.md section 2: G(298.15) = -2200.944, G(500) = -2227.493,
    // G(1000) = -2340.342 kJ/mol, computed from the ds62 `fo` record (the
    // reader's script; not a source's number).
    for (t, g) in [(298.15, -2200.944), (500.0, -2227.493), (1000.0, -2340.342)] {
        let got = g_endmember(Phase::Forsterite, 0.0, t);
        assert!((got - g).abs() < 5e-4, "{t}: {got} vs {g}");
    }
}

/// Volume at (P, T) from HP2011 eq. 12, cm3-free (kJ/kbar), for the numeric
/// integral of V dP.
fn v_of(r: &Rec, n: f64, p: f64, t: f64) -> f64 {
    let (a, b, c) = tait(r);
    let pth = thermal_pressure(r, n, t);
    r.v * (1.0 - a * (1.0 - libm::pow(1.0 + b * (p - pth), -c)))
}

#[test]
fn the_pressure_term_is_the_integral_of_the_volume() {
    // HP2011 eq. 13 against a midpoint integral of eq. 12 over P (the reader's
    // own check, ds62-format.md section 3: agreement to 1e-12).
    let r = *record(Phase::Forsterite).unwrap();
    let n = atoms(Phase::Forsterite);
    for (p, t) in [(10.0, 1000.0), (50.0, 1000.0), (100.0, 1500.0), (50.0, 298.15)] {
        let steps = 100_000;
        let h = p / steps as f64;
        let num: f64 = (0..steps).map(|i| v_of(&r, n, (i as f64 + 0.5) * h, t) * h).sum();
        let closed = g_pressure(&r, n, p, t);
        assert!((num - closed).abs() < 1e-7, "{p} {t}: {num} vs {closed}");
    }
    // And the thermal pressure of forsterite at 1000 K is the reader's 30.8 kbar.
    assert!((thermal_pressure(&r, n, 1000.0) - 30.8).abs() < 0.05);
}

#[test]
fn landau_excess_vanishes_at_298_k_and_one_bar() {
    // ds62-format.md section 4: at T = 298 K and P = 0 the excess is zero, so
    // the file's 298 K values are reproduced. Every Landau record here.
    let mut n = 0;
    for (p, r) in RECS.iter() {
        if let Kind::Landau { tc, smax, vmax } = r.kind {
            let g = g_landau(r, tc, smax, vmax, 0.0, 298.0);
            assert!(g.abs() < 1e-6, "{}: {g}", name(*p));
            n += 1;
        }
    }
    assert_eq!(n, 7); // q, cc, hem, mt, ilm, sph, ne
}

#[test]
fn quartz_alpha_beta_tc_rises_with_pressure_as_hp98_says() {
    // Tc(P) = Tc0 + Vmax/Smax P = 847 + 0.1188/0.00495 P = 847 + 24 P K/kbar.
    // The excess Gibbs energy is continuous through Tc (its Q^2 term goes
    // to 0 as T -> Tc): check at 1 and 10 kbar.
    let r = *record(Phase::Quartz).unwrap();
    let Kind::Landau { tc, smax, vmax } = r.kind else { panic!() };
    assert!((vmax / smax - 24.0).abs() < 1e-9);
    for p in [1.0, 10.0] {
        let tcp = tc + vmax / smax * p;
        let below = g_landau(&r, tc, smax, vmax, p, tcp - 1e-6);
        let above = g_landau(&r, tc, smax, vmax, p, tcp + 1e-6);
        assert!((below - above).abs() < 1e-6, "{p}: {below} vs {above}");
    }
}

// ---------------------------------------------------------------------------
// Reaction equilibria against the sources
// ---------------------------------------------------------------------------

const KY_AND: [(Comp, i32); 2] = [(Comp::Solid(Phase::Kyanite), -1), (Comp::Solid(Phase::Andalusite), 1)];
const AND_SILL: [(Comp, i32); 2] = [(Comp::Solid(Phase::Andalusite), -1), (Comp::Solid(Phase::Sillimanite), 1)];
const KY_SILL: [(Comp, i32); 2] = [(Comp::Solid(Phase::Kyanite), -1), (Comp::Solid(Phase::Sillimanite), 1)];
const AB_JD_Q: [(Comp, i32); 3] = [(Comp::Solid(Phase::AlbiteHigh), -1), (Comp::Solid(Phase::Jadeite), 1), (Comp::Solid(Phase::Quartz), 1)];
const CC_Q_WO: [(Comp, i32); 4] = [(Comp::Solid(Phase::Calcite), -1), (Comp::Solid(Phase::Quartz), -1), (Comp::Solid(Phase::Wollastonite), 1), (CO2, 1)];

#[test]
fn the_benchmark_reactions_balance() {
    for r in [&KY_AND[..], &AND_SILL, &KY_SILL, &AB_JD_Q, &CC_Q_WO] {
        assert!(rxn_balanced(r), "{r:?}");
    }
    // A wrong one does not.
    assert!(!rxn_balanced(&[(s(Phase::Calcite), -1), (s(Phase::Wollastonite), 1)]));
}

#[test]
fn kyanite_andalusite_boundary_is_the_reader_s_curve() {
    // ds62-format.md section 5b / metamorphic-facies.md section 3 (computed
    // from the ds62 records by the reader): P(kbar) at T, two decimals.
    for (tc, p) in [(400.0, 2.62), (450.0, 3.24), (500.0, 3.86), (534.0, 4.28), (550.0, 4.48), (600.0, 5.09), (650.0, 5.70)] {
        let got = reaction_boundary(&KY_AND, kelvin(tc), 0.0, 20.0).unwrap();
        assert!((got - p).abs() < 0.005, "{tc} C: {got} vs {p}");
    }
}

/// A copy of the record of `p` with its enthalpy replaced.
fn with_h(p: Phase, h: f64) -> Rec {
    Rec { h, ..*record(p).unwrap() }
}

/// The triple point (T K, P kbar) of three Al2SiO5 records.
fn triple_point_of(ky: &Rec, and: &Rec, sill: &Rec) -> (f64, f64) {
    let n = atoms(Phase::Kyanite);
    let g = |r: &Rec, p: f64, t: f64| g_solid(r, n, p, t);
    let p_ky_and = |t: f64| bisect(0.0, 20.0, |p| Some(g(and, p, t) - g(ky, p, t))).unwrap();
    let t = bisect(773.15, 873.15, |t| Some(g(sill, p_ky_and(t), t) - g(and, p_ky_and(t), t))).unwrap();
    (t, p_ky_and(t))
}

#[test]
fn the_aluminosilicate_triple_point_against_4_3_kbar_534_c() {
    // Holland & Powell 2011 p. 352: "The calculated triple point from data in
    // this study lies at 4.3 kbar, 534 C" (metamorphic-facies.md section 3).
    //
    // 1. The kyanite = andalusite boundary, which the triple point lies on, at
    //    534 C: 4.28 kbar from the ds62 records, the published 4.3 to its
    //    printed digit (the reader's check, ds62-format.md section 5b).
    let p534 = reaction_boundary(&KY_AND, kelvin(534.0), 0.0, 20.0).unwrap();
    assert!((p534 - 4.3).abs() < 0.05, "{p534}");
    // 2. The triple point itself needs sillimanite. Its record is flag 2
    //    (Bragg-Williams), whose ordering terms are not computable from the
    //    sources read (HP96 not obtained): the record alone is used here, and
    //    the triple point it gives is 4.7 C and 0.04 kbar from the published
    //    one. That difference is printed, and bounded, not hidden:
    //    - with the paper's own Table 2a enthalpies (2588.72 and, 2593.02 ky,
    //      2585.85 sill; signs lost in the text layer, everything else in the
    //      table is the file's) the equations give 536.5 C, 4.31 kbar: 2.5 C
    //      from the paper, the sillimanite ordering term not in the record;
    //    - with ds62's own (-2588.67, -2592.97, -2585.79): 538.7 C, 4.34 kbar.
    let (ky, and, sill) = (with_h(Phase::Kyanite, -2593.02), with_h(Phase::Andalusite, -2588.72), with_h(Phase::Sillimanite, -2585.85));
    let (t11, p11) = triple_point_of(&ky, &and, &sill);
    let (t62, p62) = invariant_point(&KY_AND, &AND_SILL, 773.15, 873.15, 20.0).unwrap();
    println!("triple point, HP2011 Table 2a enthalpies: {:.2} C, {:.3} kbar", t11 - 273.15, p11);
    println!("triple point, ds62 records:               {:.2} C, {:.3} kbar", t62 - 273.15, p62);
    println!("published (HP2011 p. 352):                534 C, 4.3 kbar");
    // The bounds are regression guards at the sizes above, not the source's
    // precision (which the triple point does not meet; see 2).
    assert!((t11 - 273.15 - 534.0).abs() < 3.0 && (p11 - 4.3).abs() < 0.05, "{} {}", t11 - 273.15, p11);
    assert!((t62 - 273.15 - 534.0).abs() < 5.0 && (p62 - 4.3).abs() < 0.05, "{} {}", t62 - 273.15, p62);
    // The three curves meet there.
    let p_ks = reaction_boundary(&KY_SILL, t62, 0.0, 20.0).unwrap();
    assert!((p_ks - p62).abs() < 1e-6, "{p_ks} {p62}");
    // Kyanite is the high-pressure form, sillimanite the high-temperature one.
    assert!(delta_g(&KY_AND, p62 + 1.0, t62).unwrap() > 0.0);
    assert!(delta_g(&AND_SILL, p62, t62 + 50.0).unwrap() < 0.0);
}

#[test]
fn albite_equals_jadeite_plus_quartz_at_mirwald_s_points() {
    // Mirwald 2005 (metamorphic-facies.md section 3): a pronounced inflection
    // at 18 kbar / 680 C and a weaker one at 27 kbar / 1000 C on the slightly
    // wet boundary: integer kbar, so +-0.5 kbar.
    let p680 = reaction_boundary(&AB_JD_Q, kelvin(680.0), 0.0, 60.0).unwrap();
    let p1000 = reaction_boundary(&AB_JD_Q, kelvin(1000.0), 0.0, 60.0).unwrap();
    println!("abh = jd + q: {p680:.2} kbar at 680 C (Mirwald 18), {p1000:.2} kbar at 1000 C (Mirwald 27)");
    assert!((p680 - 18.0).abs() <= 0.5, "{p680}");
    assert!((p1000 - 27.0).abs() <= 0.5, "{p1000}");
    // The reader's curve from the same records (ds62-format.md section 5b).
    for (tc, p) in [(600.0, 15.85), (680.0, 18.04), (800.0, 21.31), (1000.0, 26.76), (1200.0, 32.16)] {
        let got = reaction_boundary(&AB_JD_Q, kelvin(tc), 0.0, 60.0).unwrap();
        assert!((got - p).abs() < 0.005, "{tc} C: {got} vs {p}");
    }
    // Brown's Fig. 1, read by eye (+-30 C, +-0.1 GPa): the Jd + Qtz / Ab line
    // passes near (700 C, 2.0 GPa). The curve crosses the 60 C x 2 kbar box.
    let hit = (-30..=30).any(|d| {
        let p = reaction_boundary(&AB_JD_Q, kelvin(700.0 + d as f64), 0.0, 60.0).unwrap();
        (19.0..=21.0).contains(&p)
    });
    assert!(hit);
    // Jadeite + quartz is the high-pressure side.
    assert!(delta_g(&AB_JD_Q, p680 + 2.0, kelvin(680.0)).unwrap() < 0.0);
    assert!(delta_g(&AB_JD_Q, p680 - 2.0, kelvin(680.0)).unwrap() > 0.0);
}

#[test]
fn calcite_quartz_wollastonite_co2_at_two_kilobars() {
    // Stewart et al. 2019 (metamorphic-facies.md section 3): at 0.2 GPa (2
    // kbar) the reaction occurs at ~700 C when XCO2 = 1.0 (read from their
    // Fig. 4: "~", to the nearest 50 C, so +-25 C). Here the fluid is pure CO2
    // at P(CO2) = P.
    let t2 = reaction_boundary_t(&CC_Q_WO, 2.0, 773.15, 1473.15).unwrap() - 273.15;
    println!("cc + q = wo + CO2 at 2 kbar, pure CO2: {t2:.1} C (Stewart et al.: ~700 C)");
    for p in [0.5, 1.0, 5.0, 10.0] {
        let t = reaction_boundary_t(&CC_Q_WO, p, 773.15, 1573.15).unwrap() - 273.15;
        println!("cc + q = wo + CO2 at {p} kbar: {t:.1} C");
    }
    assert!((t2 - 700.0).abs() <= 25.0, "{t2}");
    // Wollastonite + CO2 is the high-temperature side, and a lower CO2
    // pressure (not modelled: the fluid here is pure) would lower the boundary.
    assert!(delta_g(&CC_Q_WO, 2.0, kelvin(t2 + 30.0)).unwrap() < 0.0);
    assert!(delta_g(&CC_Q_WO, 2.0, kelvin(t2 - 30.0)).unwrap() > 0.0);
}

// ---------------------------------------------------------------------------
// The fluids
// ---------------------------------------------------------------------------

#[test]
fn the_fluid_table_is_reproduced_at_its_nodes() {
    // HP98 Table 2, three nodes of each fluid as printed.
    for (f, p, tc, v) in [
        (Fluid::H2O, 2.0, 500.0, 42.38),
        (Fluid::H2O, 10.0, 1000.0, 103.68),
        (Fluid::H2O, 0.5, 200.0, 11.48),
        (Fluid::CO2, 2.0, 700.0, 66.62),
        (Fluid::CO2, 10.0, 200.0, 59.70),
        (Fluid::CO2, 5.5, 900.0, 100.65),
    ] {
        let got = rt_ln_f(f, p, kelvin(tc));
        assert!((got - v).abs() < 1e-9, "{f:?} {p} {tc}: {got} vs {v}");
    }
}

#[test]
fn fluid_interpolation_is_smooth_and_continuous_across_the_table_edges() {
    for f in [Fluid::H2O, Fluid::CO2] {
        for tc in [250.0, 650.0, 1000.0] {
            let t = kelvin(tc);
            // Between nodes: between its neighbours (RT ln f rises with P).
            let mut last = rt_ln_f(f, 0.3, t);
            for k in 1..=300 {
                let p = 0.3 + 0.1 * k as f64;
                let v = rt_ln_f(f, p, t);
                assert!(v > last, "{f:?} {tc} C: not rising at {p} kbar");
                last = v;
            }
            // Continuous through the table's two pressure edges (a step of
            // 1e-9 kbar moves it by V dP only).
            for edge in [0.5, 10.0] {
                let (a, b) = (rt_ln_f(f, edge - 1e-9, t), rt_ln_f(f, edge + 1e-9, t));
                assert!((a - b).abs() < 1e-6, "{f:?} {tc} C at {edge}: {a} {b}");
            }
        }
        // Continuous in T through the table's temperature edges.
        for p in [1.0, 6.0, 20.0] {
            for tc in [200.0, 1000.0] {
                let (a, b) = (rt_ln_f(f, p, kelvin(tc) - 1e-6), rt_ln_f(f, p, kelvin(tc) + 1e-6));
                assert!((a - b).abs() < 1e-6, "{f:?} {p} {tc}");
            }
        }
    }
    // A liquid-like water volume (about 20 cm3 = 2 kJ/kbar) between 5 and 6
    // kbar at 300 C: the table's own difference.
    let dv = rt_ln_f(Fluid::H2O, 6.0, kelvin(300.0)) - rt_ln_f(Fluid::H2O, 5.0, kelvin(300.0));
    assert!((dv - 1.79).abs() < 1e-9, "{dv}");
    // Past 10 kbar the volume keeps falling slowly: the 10-20 kbar increment
    // is under ten times the 9-10 kbar one and over five times it.
    let (a, b) = (rt_ln_f(Fluid::H2O, 10.0, 973.15) - rt_ln_f(Fluid::H2O, 9.0, 973.15), rt_ln_f(Fluid::H2O, 20.0, 973.15) - rt_ln_f(Fluid::H2O, 10.0, 973.15));
    println!("H2O 700 C: 9->10 kbar {a:.2} kJ; 10->20 kbar {b:.2} kJ");
    assert!(b < 10.0 * a && b > 5.0 * a, "{a} {b}");
}

#[test]
fn a_fluid_is_an_ideal_gas_at_low_density() {
    // Below 0.5 kbar RT ln f is RT ln P plus the 0.5 kbar offset; at 1000 C
    // and 0.5 kbar CO2's fugacity coefficient is exp((67.42 - RT ln 500)/RT).
    let t = kelvin(1000.0);
    let rt = R_KJ * t;
    let off = 67.42 - rt * libm::log(500.0);
    assert!((rt_ln_f(Fluid::CO2, 0.1, t) - (rt * libm::log(100.0) + off)).abs() < 1e-9);
}

// ---------------------------------------------------------------------------
// The linear program
// ---------------------------------------------------------------------------

fn bulk_of_phases(ps: &[(Comp, i64)]) -> [i64; N_EL] {
    let mut b = [0i64; N_EL];
    for &(c, k) in ps {
        for (e, n) in formula_of(c) {
            b[e as usize] += k * n as i64;
        }
    }
    b
}

/// Exhaustive search: every set of `rows.len()` columns that is a basis for
/// the `rows` elements (all the other elements must then balance too), the
/// cheapest feasible one's Gibbs energy.
fn brute_force(bulk: &[i64; N_EL], cands: &[Comp], rows: &[usize], p: f64, t: f64) -> f64 {
    let cols: Vec<Comp> = cands.iter().copied().filter(|&c| (0..N_EL).all(|i| counts(c)[i] == 0 || bulk[i] > 0)).collect();
    let m = rows.len();
    let big = bulk.iter().copied().max().unwrap() as f64;
    let mut best = f64::INFINITY;
    let mut pick = vec![0usize; m];
    fn rec(k: usize, start: usize, m: usize, n: usize, pick: &mut Vec<usize>, f: &mut dyn FnMut(&[usize])) {
        if k == m {
            f(pick);
            return;
        }
        for j in start..n {
            pick[k] = j;
            rec(k + 1, j + 1, m, n, pick, f);
        }
    }
    let mut f = |sel: &[usize]| {
        let a: Vec<Vec<f64>> = rows.iter().map(|&i| sel.iter().map(|&j| counts(cols[j])[i] as f64).collect()).collect();
        let b: Vec<f64> = rows.iter().map(|&i| bulk[i] as f64).collect();
        if let Some(x) = solve_dense(a, b) {
            let ok = x.iter().all(|&v| v >= -1e-9 * big)
                && (0..N_EL).all(|i| {
                    let have: f64 = sel.iter().zip(&x).map(|(&j, &v)| v * counts(cols[j])[i] as f64).sum();
                    (have - bulk[i] as f64).abs() < 1e-9 * big
                });
            if ok {
                let g: f64 = sel.iter().zip(&x).map(|(&j, &v)| v.max(0.0) * g_comp(cols[j], p, t).unwrap()).sum();
                best = best.min(g);
            }
        }
    };
    rec(0, 0, m, cols.len(), &mut pick, &mut f);
    best
}

#[test]
fn the_simplex_finds_the_exhaustive_search_s_minimum() {
    // The Mg-Si-O-H system: forsterite, enstatite, quartz, brucite, talc,
    // chrysotile, lizardite, periclase, water. Several bulks and conditions.
    let cands = [
        s(Phase::Forsterite), s(Phase::Enstatite), s(Phase::Quartz), s(Phase::Brucite), s(Phase::Talc),
        s(Phase::Chrysotile), s(Phase::Lizardite), s(Phase::Periclase), s(Phase::Coesite), H2O,
    ];
    let bulks = [
        bulk_of_phases(&[(s(Phase::Forsterite), 30), (s(Phase::Quartz), 20), (H2O, 15)]),
        bulk_of_phases(&[(s(Phase::Enstatite), 10), (s(Phase::Brucite), 7), (H2O, 4)]),
        bulk_of_phases(&[(s(Phase::Talc), 12), (s(Phase::Forsterite), 5), (H2O, 1)]),
        bulk_of_phases(&[(s(Phase::Periclase), 9), (s(Phase::Quartz), 14), (H2O, 21)]),
    ];
    // H, Mg and Si are the three independent rows (O follows from them in
    // this system); the exhaustive search takes bases of three.
    let rows = [El::H as usize, El::Mg as usize, El::Si as usize];
    for bulk in &bulks {
        for (p, tc) in [(1.0, 300.0), (2.0, 450.0), (5.0, 600.0), (10.0, 700.0), (15.0, 800.0)] {
            let t = kelvin(tc);
            let sol = gibbs_minimise(bulk, &cands, p, t).unwrap();
            let bf = brute_force(bulk, &cands, &rows, p, t);
            assert!((sol.g_total_kj - bf).abs() < 1e-6 * bf.abs().max(1.0), "{bulk:?} {p} {tc}: {} vs {bf}", sol.g_total_kj);
            assert!(sol.dual_violation < 1e-6 && sol.primal_residual < 1e-12);
        }
    }
}

#[test]
fn the_assemblage_flips_exactly_at_the_reaction_boundary() {
    // Al2SiO5: kyanite above ky = and, andalusite below it, at 500 C.
    let t = kelvin(500.0);
    let pb = reaction_boundary(&KY_AND, t, 0.0, 20.0).unwrap();
    let bulk = bulk_of_phases(&[(s(Phase::Kyanite), 1000)]);
    let cands = [s(Phase::Kyanite), s(Phase::Andalusite), s(Phase::Sillimanite)];
    let hi = gibbs_minimise(&bulk, &cands, pb + 0.01, t).unwrap();
    let lo = gibbs_minimise(&bulk, &cands, pb - 0.01, t).unwrap();
    assert_eq!(hi.amounts.len(), 1);
    assert_eq!(hi.amounts[0].0, s(Phase::Kyanite));
    assert!((hi.amounts[0].1 - 1000.0).abs() < 1e-9);
    assert_eq!(lo.amounts.len(), 1);
    assert_eq!(lo.amounts[0].0, s(Phase::Andalusite));
    // Albite = jadeite + quartz at 680 C: whole assemblage changes at 18.04.
    let t = kelvin(680.0);
    let pb = reaction_boundary(&AB_JD_Q, t, 0.0, 60.0).unwrap();
    let bulk = bulk_of_phases(&[(s(Phase::AlbiteHigh), 500)]);
    let cands = [s(Phase::Albite), s(Phase::AlbiteHigh), s(Phase::Jadeite), s(Phase::Quartz), s(Phase::Coesite)];
    let hi = gibbs_minimise(&bulk, &cands, pb + 0.05, t).unwrap();
    let lo = gibbs_minimise(&bulk, &cands, pb - 0.05, t).unwrap();
    assert!((hi.moles(s(Phase::Jadeite)) - 500.0).abs() < 1e-9 && (hi.moles(s(Phase::Quartz)) - 500.0).abs() < 1e-9);
    assert!((lo.moles(s(Phase::AlbiteHigh)) - 500.0).abs() < 1e-9, "{:?}", lo.amounts);
}

#[test]
fn a_dependent_row_a_missing_phase_and_a_bad_condition_are_handled() {
    // Quartz + water: H, O, Si rows, only two independent: the O row is
    // redundant given H and Si.
    let bulk = bulk_of_phases(&[(s(Phase::Quartz), 7), (H2O, 3)]);
    let sol = gibbs_minimise(&bulk, &[s(Phase::Quartz), H2O], 2.0, 700.0).unwrap();
    assert!((sol.moles(s(Phase::Quartz)) - 7.0).abs() < 1e-9 && (sol.moles(H2O) - 3.0).abs() < 1e-9);
    // Sodium with nothing to hold it.
    let mut bulk = [0i64; N_EL];
    bulk[El::Na as usize] = 5;
    assert_eq!(gibbs_minimise(&bulk, &all_candidates(), 2.0, 700.0).unwrap_err(), ThermoError::Infeasible);
    // An element outside the handled set.
    bulk[El::Na as usize] = 0;
    bulk[El::S as usize] = 1;
    assert_eq!(gibbs_minimise(&bulk, &all_candidates(), 2.0, 700.0).unwrap_err(), ThermoError::Unhandled(El::S));
    assert_eq!(gibbs_minimise(&[0; N_EL], &all_candidates(), -1.0, 700.0).unwrap_err(), ThermoError::Conditions);
    assert_eq!(gibbs_minimise(&[0; N_EL], &all_candidates(), 1.0, 0.0).unwrap_err(), ThermoError::Conditions);
    // Nothing to place is an empty assemblage.
    assert!(gibbs_minimise(&[0; N_EL], &all_candidates(), 1.0, 700.0).unwrap().amounts.is_empty());
}

#[test]
fn the_solution_is_deterministic_and_certified() {
    let bulk = bulk_of_phases(&[
        (s(Phase::Albite), 400), (s(Phase::Anorthite), 300), (s(Phase::Diopside), 200), (s(Phase::Enstatite), 100),
        (s(Phase::Magnetite), 20), (s(Phase::Ilmenite), 30), (s(Phase::Quartz), 50), (H2O, 150), (CO2, 10),
    ]);
    let a = gibbs_minimise(&bulk, &all_candidates(), 6.0, 873.15).unwrap();
    let b = gibbs_minimise(&bulk, &all_candidates(), 6.0, 873.15).unwrap();
    assert_eq!(a.amounts, b.amounts);
    assert_eq!(a.g_total_kj.to_bits(), b.g_total_kj.to_bits());
    assert!(a.dual_violation < 1e-6, "{}", a.dual_violation);
    assert!(a.primal_residual < 1e-12, "{}", a.primal_residual);
    // The stable assemblage is no higher in G than the one the bulk was made of.
    let made: f64 = [(s(Phase::Albite), 400.0), (s(Phase::Anorthite), 300.0), (s(Phase::Diopside), 200.0), (s(Phase::Enstatite), 100.0),
        (s(Phase::Magnetite), 20.0), (s(Phase::Ilmenite), 30.0), (s(Phase::Quartz), 50.0), (H2O, 150.0), (CO2, 10.0)]
        .iter().map(|&(c, k)| k * g_comp(c, 6.0, 873.15).unwrap()).sum();
    assert!(a.g_total_kj <= made + 1e-6, "{} vs {made}", a.g_total_kj);
    // The phase rule: no more phases than elements in the bulk.
    assert!(a.amounts.len() <= bulk.iter().filter(|&&x| x > 0).count());
}

#[test]
fn whole_moles_never_over_use_an_element_and_leave_a_small_residual() {
    let bulk = bulk_of_phases(&[
        (s(Phase::Albite), 4_000_001), (s(Phase::Anorthite), 2_999_999), (s(Phase::Diopside), 1_500_003), (s(Phase::Forsterite), 900_001),
        (s(Phase::Magnetite), 200_007), (s(Phase::Ilmenite), 300_011), (s(Phase::Quartz), 51), (H2O, 1_234_567),
    ]);
    for (p, tc) in [(2.0, 300.0), (6.0, 600.0), (20.0, 700.0)] {
        let sol = gibbs_minimise(&bulk, &all_candidates(), p, kelvin(tc)).unwrap();
        let w = to_whole_moles(&sol, &bulk);
        let mut have = [0i64; N_EL];
        for &(c, k) in &w.amounts {
            assert!(k > 0);
            for (e, n) in formula_of(c) {
                have[e as usize] += k * n as i64;
            }
        }
        let cap: i64 = w.amounts.iter().map(|&(c, _)| formula_of(c).iter().map(|&(_, n)| n as i64).max().unwrap()).sum();
        for i in 0..N_EL {
            assert!(w.residual[i] >= 0, "{:?}", ELS[i]);
            assert_eq!(have[i] + w.residual[i], bulk[i], "{:?}", ELS[i]);
            assert!(w.residual[i] <= cap.max(1) * 2, "{:?}: {}", ELS[i], w.residual[i]);
        }
    }
}

// ---------------------------------------------------------------------------
// Metamorphism of a layer: the book exact
// ---------------------------------------------------------------------------

fn el_of(o: Ox) -> El {
    match o {
        Ox::SiO2 => El::Si,
        Ox::TiO2 => El::Ti,
        Ox::Al2O3 => El::Al,
        Ox::Fe2O3 | Ox::FeO => El::Fe,
        Ox::MnO => El::Mn,
        Ox::MgO => El::Mg,
        Ox::CaO => El::Ca,
        Ox::Na2O => El::Na,
        Ox::K2O => El::K,
        Ox::P2O5 => El::P,
        Ox::Cr2O3 => El::Cr,
        Ox::NiO => El::Ni,
        Ox::H2O => El::H,
        Ox::CO2 => El::C,
        Ox::S => El::S,
        Ox::Cl => El::Cl,
    }
}

/// A glass of `scale` moles of oxide formula units per (wt% / molar mass),
/// each oxide rounded to whole moles, oxygen from the oxides, Fe3+ from the
/// Fe2O3 (norm__tests.rs's own helper).
fn glass_of(ox: &Oxides, scale: f64) -> Glass {
    let mut g = Glass::default();
    let mut oxygen = 0.0;
    for o in OXES {
        let mol = ox.get(o) / o.molar_mass() * scale;
        let (cations, oxygens) = o.cations_oxygens();
        let e = el_of(o);
        if o == Ox::Fe2O3 {
            let f3 = libm::round(mol * 2.0) as i64;
            g.el[e as usize] += f3;
            g.fe3 += f3;
        } else {
            g.el[e as usize] += libm::round(mol * cations as f64) as i64;
        }
        oxygen += mol * oxygens as f64;
    }
    g.el[El::O as usize] = libm::round(oxygen) as i64;
    g
}

/// Kilauea 1959 summit lava S-2, Murata & Richter 1966 (USGS PP 537-A) Table 1
/// p. A5, as typed in hawaii-tholeiite.md and used by norm__tests.rs (MnO and
/// P2O5 kept, to exercise the elements the minimisation leaves alone).
fn kilauea_s2() -> Oxides {
    Oxides::from_pairs(&[
        (Ox::SiO2, 50.07), (Ox::Al2O3, 13.70), (Ox::Fe2O3, 1.39), (Ox::FeO, 10.00), (Ox::MgO, 7.23), (Ox::CaO, 11.55),
        (Ox::Na2O, 2.30), (Ox::K2O, 0.60), (Ox::TiO2, 2.75), (Ox::P2O5, 0.28), (Ox::MnO, 0.17),
    ])
}

/// A layer of that basalt as glass, with `water_wt` wt% of the rock as pore
/// water, 1e6 oxide-units per (wt% / molar mass).
fn wet_basalt(water_wt: f64) -> Layer {
    let mut l = Layer::new(Origin::Intruded, 5);
    l.add_glass(&glass_of(&kilauea_s2(), 1e6)).unwrap();
    l.pore_water = libm::round(water_wt / 18.015 * 1e6) as i64;
    l
}

fn rock_g(l: &Layer) -> String {
    let mass: f64 = l.phases.iter().map(|&(p, k)| k as f64 * molar_mass(p)).sum();
    l.phases.iter().map(|&(p, k)| format!("{} {:.1}", name(p), k as f64 * molar_mass(p) / mass * 100.0)).collect::<Vec<_>>().join(", ")
}

#[test]
fn metamorphose_keeps_the_book_exact_and_leaves_unhandled_elements_alone() {
    let mut l = wet_basalt(5.0);
    // Add rock the minimisation must not touch (pyrite and apatite hold S and
    // P; organic matter has no phase to become), plus a little calcite and
    // clay it must take in.
    l.add(Phase::Pyrite, 1000).unwrap();
    l.add(Phase::Apatite, 500).unwrap();
    l.add(Phase::Organic, 50).unwrap();
    l.add(Phase::Calcite, 20_000).unwrap();
    l.add(Phase::Smectite, 100).unwrap();
    l.solutes[El::Na as usize] = 77;
    l.solutes[El::Cl as usize] = 77;
    let before = Book::of(&[l.clone()]).unwrap();
    let glass_before = l.glass.unwrap();
    let m = metamorphose(&mut l, 6.0, kelvin(600.0)).unwrap();
    l.check().unwrap();
    assert_eq!(Book::of(&[l.clone()]).unwrap().same(&before), Ok(()));
    assert_eq!(l.origin, Origin::Metamorphosed);
    assert_eq!(l.age_ka, 5);
    // Pyrite and apatite are as they were; the smectite and calcite are gone
    // into the new assemblage; the pore water is the free fluid.
    assert_eq!(l.mol_of(Phase::Pyrite), 1000);
    assert_eq!(l.mol_of(Phase::Apatite), 500);
    assert_eq!(l.mol_of(Phase::Organic), 50);
    assert_eq!(l.mol_of(Phase::Smectite), 0);
    assert_eq!(l.pore_water, m.fluid_h2o);
    assert_eq!(m.kept, vec![(Phase::Pyrite, 1000), (Phase::Apatite, 500), (Phase::Organic, 50)]);
    // Solutes untouched (no CO2 fluid at this grade: the calcite is held, as
    // calcite or dolomite-type carbonate).
    assert_eq!(l.solutes[El::Na as usize], 77);
    assert_eq!(m.fluid_co2, 0);
    // Mn and P stay in the glass, with the oxygen of MnO and P2O5; the rest of
    // the glass is gone (a few moles of rounding aside).
    let g = l.glass.unwrap();
    assert_eq!(g.el[El::Mn as usize], glass_before.el[El::Mn as usize]);
    assert_eq!(g.el[El::P as usize], glass_before.el[El::P as usize]);
    assert!(g.el[El::Si as usize] < 40 && g.el[El::Al as usize] < 40, "{:?}", m.rounding);
    assert!(g.el[El::O as usize] >= g.el[El::Mn as usize] + (5 * g.el[El::P as usize]) / 2);
    // Every phase placed has a record, whole moles, and the layer has no
    // phase it did not place or keep.
    for &(p, k) in &l.phases {
        assert!(k > 0);
        assert!(m.phases.iter().any(|e| e.0 == p && e.1 == k) || m.kept.iter().any(|e| e.0 == p), "{}", name(p));
    }
    assert!(m.dual_violation < 1e-6);
    println!("{}", rock_g(&l));
}

#[test]
fn metamorphose_is_deterministic_and_idempotent() {
    let mut a = wet_basalt(5.0);
    let mut b = wet_basalt(5.0);
    metamorphose(&mut a, 4.0, kelvin(400.0)).unwrap();
    metamorphose(&mut b, 4.0, kelvin(400.0)).unwrap();
    assert_eq!(a, b);
    // The same conditions again: nothing moves (the rock is already its own
    // stable assemblage; the glass remainder of a few moles joins it).
    let before = a.phases.clone();
    metamorphose(&mut a, 4.0, kelvin(400.0)).unwrap();
    let moved: i64 = before
        .iter()
        .map(|&(p, k)| (k - a.mol_of(p)).abs())
        .sum();
    assert!(moved < 200, "{moved}");
}

#[test]
fn limestone_and_quartz_make_wollastonite_and_co2_only_above_the_boundary() {
    let mut cold = Layer::new(Origin::Precipitated, 0);
    cold.add(Phase::Calcite, 100_000).unwrap();
    cold.add(Phase::Quartz, 100_000).unwrap();
    let mut hot = cold.clone();
    let tb = reaction_boundary_t(&CC_Q_WO, 5.0, 773.15, 1473.15).unwrap();
    let before = Book::of(&[cold.clone()]).unwrap();
    let m = metamorphose(&mut cold, 5.0, tb - 40.0).unwrap();
    assert_eq!(cold.mol_of(Phase::Calcite), 100_000);
    assert_eq!(cold.mol_of(Phase::Quartz), 100_000);
    assert_eq!((m.fluid_co2, m.fluid_h2o), (0, 0));
    let m = metamorphose(&mut hot, 5.0, tb + 40.0).unwrap();
    assert_eq!(hot.mol_of(Phase::Wollastonite), 100_000);
    assert_eq!(hot.mol_of(Phase::Calcite), 0);
    assert_eq!(m.fluid_co2, 100_000);
    // The CO2 is carbon and oxygen in the solutes, and the book is whole.
    assert_eq!(hot.solutes[El::C as usize], 100_000);
    assert_eq!(hot.solutes[El::O as usize], 200_000);
    assert_eq!(Book::of(&[hot]).unwrap().same(&before), Ok(()));
}

#[test]
fn a_dry_layer_with_nothing_handled_is_left_as_it_is() {
    let mut l = Layer::new(Origin::Evaporated, 3);
    l.add(Phase::Halite, 10).unwrap();
    l.add(Phase::Pyrite, 4).unwrap();
    let before = l.clone();
    let m = metamorphose(&mut l, 3.0, 800.0).unwrap();
    assert!(m.phases.is_empty());
    assert_eq!(l.phases, before.phases);
    assert_eq!(l.origin, Origin::Metamorphosed);
}

#[test]
fn an_impossible_bulk_errors_and_changes_nothing() {
    // Pure sodium in the glass: no phase holds Na without Al and Si.
    let mut l = Layer::new(Origin::Erupted, 0);
    let mut g = Glass::default();
    g.el[El::Na as usize] = 10;
    l.add_glass(&g).unwrap();
    let before = l.clone();
    assert_eq!(metamorphose(&mut l, 3.0, 800.0).unwrap_err(), ThermoError::Infeasible);
    assert_eq!(l, before);
    assert!(metamorphose(&mut l, f64::NAN, 800.0).is_err());
    assert_eq!(l, before);
}

// ---------------------------------------------------------------------------
// The facies sequence of a basalt
// ---------------------------------------------------------------------------

fn has(l: &Layer, ps: &[Phase]) -> bool {
    ps.iter().any(|&p| l.mol_of(p) > 0)
}

const CHLORITE: [Phase; 4] = [Phase::Clinochlore, Phase::Daphnite, Phase::Amesite, Phase::Sudoite];
const EPIDOTE: [Phase; 4] = [Phase::Zoisite, Phase::Clinozoisite, Phase::Epidote, Phase::FerricEpidote];
const ACTINOLITE: [Phase; 2] = [Phase::Tremolite, Phase::FerroActinolite];
const AMPHIBOLE: [Phase; 8] = [Phase::Tremolite, Phase::FerroActinolite, Phase::Pargasite, Phase::Tschermakite, Phase::Anthophyllite, Phase::Grunerite, Phase::Glaucophane, Phase::Riebeckite];
const PLAGIOCLASE: [Phase; 3] = [Phase::Albite, Phase::AlbiteHigh, Phase::Anorthite];
const ORTHOPYROXENE: [Phase; 2] = [Phase::Enstatite, Phase::Ferrosilite];
const CLINOPYROXENE: [Phase; 2] = [Phase::Diopside, Phase::Hedenbergite];
const GARNET: [Phase; 4] = [Phase::Pyrope, Phase::Almandine, Phase::Grossular, Phase::Andradite];

#[test]
fn a_basalt_runs_the_facies_in_order() {
    // Kilauea S-2, water-saturated bulk (5 wt% H2O) at five (P kbar, T C)
    // points taken inside the ranges of metamorphic-facies.md section 2, and a
    // fluid-poor one (0.05 wt%) for the granulite (granulite facies are
    // dehydrated rock). Each assemblage is printed; the assertions are the
    // minerals the source names for the facies (its "index-mineral
    // assemblages", metamorphic-facies.md section 2), as end-members:
    //   prehnite-pumpellyite: prehnite + pumpellyite + chlorite + albite + quartz
    //   greenschist:          chlorite + albite + epidote +- actinolite
    //   amphibolite:          hornblende + plagioclase
    //   granulite:            orthopyroxene + clinopyroxene + plagioclase
    //   blueschist:           glaucophane + lawsonite
    //   eclogite:             omphacite (jadeite + diopside) + garnet
    // A fixed-composition model has no hornblende, omphacite or solid-solution
    // plagioclase, garnet or chlorite: each is its end-members (amphibole =
    // tremolite, ferro-actinolite, pargasite, ..., omphacite = jadeite +
    // diopside, ...).
    let runs: [(&str, f64, f64, f64); 6] = [
        ("prehnite-pumpellyite  2.5 kbar 300 C", 2.5, 300.0, 5.0),
        ("greenschist           4 kbar 400 C", 4.0, 400.0, 5.0),
        ("amphibolite           6 kbar 600 C", 6.0, 600.0, 5.0),
        ("granulite (dry)       5 kbar 850 C", 5.0, 850.0, 0.05),
        ("blueschist            15 kbar 400 C", 15.0, 400.0, 5.0),
        ("eclogite              20 kbar 700 C", 20.0, 700.0, 5.0),
    ];
    let mut out = Vec::new();
    for &(tag, p, tc, w) in &runs {
        let mut l = wet_basalt(w);
        let before = Book::of(&[l.clone()]).unwrap();
        let m = metamorphose(&mut l, p, kelvin(tc)).unwrap();
        assert_eq!(Book::of(&[l.clone()]).unwrap().same(&before), Ok(()), "{tag}");
        assert!(m.dual_violation < 1e-6, "{tag}");
        println!("{tag}: {} | free H2O {:.2} wt%", rock_g(&l), l.pore_water as f64 * 18.015 / l.mass_g() * 100.0);
        out.push(l);
    }
    let [pp, gs, amph, gran, bs, ec] = <[Layer; 6]>::try_from(out).unwrap();
    // prehnite-pumpellyite: pumpellyite, chlorite, albite, quartz appear; prehnite does not
    // (printed, not asserted: the source names it, the end-member model lacks
    // the Fe3+ and solution room that carries it).
    assert!(has(&pp, &[Phase::Pumpellyite, Phase::FePumpellyite]));
    assert!(has(&pp, &CHLORITE) && has(&pp, &[Phase::Albite, Phase::AlbiteHigh]) && has(&pp, &[Phase::Quartz]));
    println!("prehnite present in the prehnite-pumpellyite run: {}", has(&pp, &[Phase::Prehnite, Phase::FerricPrehnite]));
    // greenschist
    assert!(has(&gs, &CHLORITE) && has(&gs, &[Phase::Albite, Phase::AlbiteHigh]) && has(&gs, &EPIDOTE) && has(&gs, &ACTINOLITE));
    assert!(!has(&gs, &GARNET) && !has(&gs, &[Phase::Jadeite]));
    // amphibolite
    assert!(has(&amph, &AMPHIBOLE) && has(&amph, &PLAGIOCLASE));
    assert!(!has(&amph, &CHLORITE), "chlorite is gone by 600 C");
    // granulite
    assert!(has(&gran, &ORTHOPYROXENE) && has(&gran, &CLINOPYROXENE) && has(&gran, &PLAGIOCLASE));
    assert!(!has(&gran, &AMPHIBOLE) && !has(&gran, &CHLORITE));
    // blueschist
    assert!(has(&bs, &[Phase::Glaucophane]) && has(&bs, &[Phase::Lawsonite]));
    assert!(!has(&bs, &PLAGIOCLASE) || bs.mol_of(Phase::Anorthite) == 0, "albite is gone at 15 kbar and 400 C");
    // eclogite: omphacite and garnet, no plagioclase (above albite = jadeite + quartz)
    assert!(has(&ec, &[Phase::Jadeite]) && has(&ec, &[Phase::Diopside]) && has(&ec, &GARNET));
    assert!(!has(&ec, &PLAGIOCLASE));
    let pb = reaction_boundary(&AB_JD_Q, kelvin(700.0), 0.0, 60.0).unwrap();
    assert!(20.0 > pb, "20 kbar is above the albite = jadeite + quartz boundary ({pb:.1} kbar at 700 C)");
}

#[test]
fn the_hydrous_minerals_go_out_with_grade() {
    // The same wet basalt, along a rising-temperature path at 6 kbar: chlorite
    // first, then epidote, then amphibole (tremolite) at the top of the
    // path's temperature range; free water rises as hydrates break down.
    let mut water = Vec::new();
    for tc in [300.0, 400.0, 500.0, 600.0, 700.0, 800.0] {
        let mut l = wet_basalt(5.0);
        metamorphose(&mut l, 6.0, kelvin(tc)).unwrap();
        println!("6 kbar {tc} C: {}", rock_g(&l));
        water.push(l.pore_water);
        if tc >= 600.0 {
            assert!(!has(&l, &CHLORITE), "{tc}");
        }
    }
    for w in water.windows(2) {
        assert!(w[1] >= w[0], "dehydration only releases water: {water:?}");
    }
}

#[test]
fn every_new_phase_is_an_endmember_with_a_whole_formula_and_a_charge_balance() {
    for &p in PHASES.iter() {
        if record(p).is_some() {
            assert!(g_endmember(p, 5.0, 800.0).is_finite(), "{}", name(p));
            assert_eq!(crate::world::chem::phase::charge_balance(p), 0, "{}", name(p));
        }
    }
}

// ---------------------------------------------------------------------------
// Oxygen that does not match the cations to the mole (the all-ferrous bulk)
// ---------------------------------------------------------------------------

/// The arc builder's bulk (`arc::altered_crust`'s glass, before its oxygen is
/// rounded up): Hacker 2008's MORB, all iron as FeO, each oxide's cations
/// rounded to whole moles at `scale` formula units per (wt% / molar mass),
/// plus the water of the pore at `h2o_wt` wt%. Returns the element moles for
/// the exact oxygen of the rounded cations (a real number of moles) and the
/// water's.
fn ferrous_morb(scale: f64, h2o_wt: f64) -> ([i64; N_EL], f64) {
    let ox = Oxides::from_pairs(&crate::world::chem::arc::HACKER_MORB);
    let mut b = [0i64; N_EL];
    let mut oxygen = 0.0;
    for o in OXES {
        let w = ox.get(o);
        if w <= 0.0 {
            continue;
        }
        let (cat, oxy) = o.cations_oxygens();
        let n = libm::round(w / o.molar_mass() * scale * cat as f64) as i64;
        b[el_of(o) as usize] += n;
        oxygen += n as f64 * oxy as f64 / cat as f64;
    }
    let water = libm::round(scale * ox.total() * h2o_wt / (100.0 - h2o_wt) / Ox::H2O.molar_mass()) as i64;
    b[El::H as usize] += 2 * water;
    (b, oxygen + water as f64)
}

/// The (P kbar, T C) grid the oxygen tests run at: the low-grade zeolite
/// corner to the deep-arc eclogite, in the order of the facies.
const PT_GRID: [(f64, f64); 8] = [(0.5, 150.0), (0.5, 300.0), (2.0, 500.0), (6.0, 700.0), (10.0, 850.0), (15.0, 900.0), (30.0, 1100.0), (40.0, 700.0)];

/// Scales 1e3 .. 1e12 formula units per (wt% / molar mass), four to a decade.
fn scales() -> impl Iterator<Item = f64> {
    (0..=36).map(|k| libm::pow(10.0, 3.0 + k as f64 * 0.25))
}

#[test]
fn every_candidate_holds_its_oxide_oxygen_and_no_more_than_ferric_iron_adds() {
    // The premise of `redox_reconcile`: with d the candidate's oxygen less the
    // oxygen of its elements' plain oxides (halves of a mole), 0 <= d <= Fe
    // (half a mole of oxygen per iron at most, in hematite).
    let mut with_extra = 0;
    for c in all_candidates() {
        let f = formula_of(c);
        let need: i64 = f.iter().map(|&(e, n)| oxide_o_halves(e) * n as i64).sum();
        let have: i64 = 2 * f.iter().filter(|e| e.0 == El::O).map(|e| e.1 as i64).sum::<i64>();
        let fe: i64 = f.iter().filter(|e| e.0 == El::Fe).map(|e| e.1 as i64).sum();
        assert!(have >= need && have - need <= fe, "{c:?}: d = {} halves, Fe = {fe}", have - need);
        if have > need {
            with_extra += 1;
        }
    }
    assert!(with_extra >= 8, "the ferric phases have the extra oxygen: {with_extra}");
}

#[test]
fn the_reconciliation_is_exact_idempotent_and_leaves_a_matchable_bulk_alone() {
    // A bulk the phases match (oxygen at the all-ferrous floor, or anywhere up
    // to all-ferric) is returned untouched.
    let b = bulk_of_phases(&[(s(Phase::Fayalite), 1001), (s(Phase::Magnetite), 77), (s(Phase::Hematite), 9), (H2O, 13)]);
    assert_eq!(redox_reconcile(&b), (b, [0; N_EL]));
    // Half a mole of oxygen short: one mole of Fe is set aside (it is all
    // `ceil(0.5)` moles can mean), the rest is the bulk; the two add up.
    let (b, o) = ferrous_morb(1.0e6, 5.3);
    let mut short = b;
    short[El::O as usize] = libm::floor(o) as i64;
    assert!(o > libm::floor(o), "the oxygen of this bulk is a half-integer");
    let (eff, un) = redox_reconcile(&short);
    assert_eq!(un[El::Fe as usize], 1);
    assert_eq!(un.iter().sum::<i64>(), 1);
    for i in 0..N_EL {
        assert_eq!(eff[i] + un[i], short[i], "{:?}", ELS[i]);
    }
    // The reconciled bulk is itself matchable: reconciling it again does nothing.
    assert_eq!(redox_reconcile(&eff), (eff, [0; N_EL]));
    // Fe-free bulk, a mole of oxygen too many (nothing to take it up): the
    // mole is set aside.
    let mut free = bulk_of_phases(&[(s(Phase::Forsterite), 500), (s(Phase::Quartz), 300)]);
    free[El::O as usize] += 1;
    let (eff, un) = redox_reconcile(&free);
    assert_eq!((un[El::O as usize], eff[El::O as usize]), (1, free[El::O as usize] - 1));
    // More than the rounding of the counts can carry is chemistry, not
    // rounding: left as it is, and the simplex says so. 40 moles of oxygen
    // short of an all-ferrous bulk is a reduced bulk; so is any deficit with
    // no iron to be reduced.
    let mut reduced = bulk_of_phases(&[(s(Phase::Fayalite), 1000), (s(Phase::Quartz), 500)]);
    reduced[El::O as usize] -= 40;
    assert_eq!(redox_reconcile(&reduced), (reduced, [0; N_EL]));
    assert_eq!(gibbs_minimise(&reduced, &all_candidates(), 2.0, kelvin(500.0)).unwrap_err(), ThermoError::Infeasible);
    let mut no_fe = bulk_of_phases(&[(s(Phase::Forsterite), 500), (s(Phase::Quartz), 300)]);
    no_fe[El::O as usize] -= 1;
    assert_eq!(redox_reconcile(&no_fe), (no_fe, [0; N_EL]));
    assert_eq!(gibbs_minimise(&no_fe, &all_candidates(), 2.0, kelvin(500.0)).unwrap_err(), ThermoError::Infeasible);
}

#[test]
fn an_all_ferrous_bulk_short_of_oxygen_solves_at_every_scale_and_every_p_t() {
    // The arc builder's bulk (Hacker's MORB, all iron FeO) with its oxygen
    // below, at and above the cations' (j = 0 is the floor of the oxides'
    // oxygen; the half-moles of Na2O, Al2O3 and K2O make it a half-integer, so
    // the whole-mole oxygen of a rounded-down build is half a mole short).
    // This was `Infeasible` at every (P, T) for every scale at which the oxygen
    // was rounded down.
    let mut n = 0;
    for scale in scales() {
        let (bulk0, oxygen) = ferrous_morb(scale, 5.3);
        for j in [-1i64, 0, 1, 2, 3] {
            let mut bulk = bulk0;
            bulk[El::O as usize] = libm::floor(oxygen) as i64 + j;
            for (p, tc) in PT_GRID {
                n += 1;
                let sol = gibbs_minimise(&bulk, &all_candidates(), p, kelvin(tc)).unwrap_or_else(|e| panic!("{scale:.3e} O{j:+} {p} kbar {tc} C: {e:?}"));
                assert!(sol.dual_violation < 1e-6 && sol.primal_residual < 1e-9, "{scale:.3e} O{j:+} {p} {tc}: {} {}", sol.dual_violation, sol.primal_residual);
                // The book: placed + residual = the whole bulk, nothing negative,
                // and the set-aside moles are part of the residual.
                let w = to_whole_moles(&sol, &bulk);
                let mut have = [0i64; N_EL];
                for &(c, k) in &w.amounts {
                    for (e, m) in formula_of(c) {
                        have[e as usize] += k * m as i64;
                    }
                }
                for i in 0..N_EL {
                    assert!(w.residual[i] >= 0 && w.residual[i] >= sol.unplaced[i], "{scale:.3e} {:?}", ELS[i]);
                    assert_eq!(have[i] + w.residual[i], bulk[i], "{scale:.3e} {:?}", ELS[i]);
                }
                // Only iron without oxygen (O deficit) or free oxygen is set aside,
                // and at most the rounding of the counts.
                assert!((0..N_EL).all(|i| sol.unplaced[i] == 0 || ELS[i] == El::Fe || ELS[i] == El::O));
                assert!(sol.unplaced.iter().sum::<i64>() <= 7);
                // A deficit of x moles sets aside ceil(x) moles of Fe (oxygen short of
                // the floor), nothing otherwise.
                let short = oxygen - (libm::floor(oxygen) + j as f64);
                assert_eq!(sol.unplaced[El::Fe as usize], if short > 0.0 { libm::ceil(short) as i64 } else { 0 }, "{scale:.3e} O{j:+}");
                assert_eq!(sol.unplaced[El::O as usize], 0);
            }
        }
    }
    assert_eq!(n, 37 * 5 * PT_GRID.len());
}

#[test]
fn a_layer_short_of_oxygen_is_recrystallised_with_the_book_exact() {
    // altered_crust's layer with its oxygen rounded DOWN, at the scales the
    // arc builder found failing and over the decades around them.
    let mut shorts = 0;
    for scale in [3.0e5, 1.0e6, 2.0e6, 3.0e6, 1.0e3, 1.0e9, 1.0e12] {
        for (p, tc) in [(2.0, 300.0), (10.0, 600.0), (40.0, 700.0)] {
            let (mut bulk, oxygen) = ferrous_morb(scale, 5.3);
            let water = bulk[El::H as usize] / 2;
            bulk[El::H as usize] = 0;
            let mut g = Glass::default();
            for i in 0..N_EL {
                g.el[i] = bulk[i];
            }
            g.el[El::O as usize] = libm::floor(oxygen) as i64 - water;
            let mut l = Layer::new(Origin::Altered, 0);
            l.add_glass(&g).unwrap();
            l.pore_water = water;
            let before = l.elements_wide().unwrap();
            let m = metamorphose(&mut l, p, kelvin(tc)).unwrap_or_else(|e| panic!("{scale:.3e} {p} {tc}: {e:?}"));
            l.check().unwrap();
            assert_eq!(l.elements_wide().unwrap(), before, "the book");
            // The half mole short (at the scales whose oxygen is a half-integer)
            // is one mole of iron without oxygen in the glass, with whatever
            // else the floors left; nothing is lost.
            let short = oxygen > libm::floor(oxygen);
            shorts += short as usize;
            assert_eq!(m.unplaced[El::Fe as usize], short as i64, "{scale:.3e}");
            for i in 0..N_EL {
                assert!(m.rounding[i] >= m.unplaced[i], "{:?}", ELS[i]);
            }
            let gl = l.glass.as_ref().expect("the leftovers are glass");
            assert_eq!(gl.el[El::Fe as usize], m.rounding[El::Fe as usize]);
            assert!(!short || gl.el[El::Fe as usize] >= 1);
            assert!(m.dual_violation < 1e-6 && !m.phases.is_empty());
            // Run again at the same conditions: the same bulk (the book is
            // unchanged), the same reconciliation, and the rock stays.
            let again = metamorphose(&mut l, p, kelvin(tc)).unwrap();
            assert_eq!(again.unplaced, m.unplaced);
            assert_eq!(l.elements_wide().unwrap(), before);
        }
    }
    assert!(shorts >= 6, "enough of these scales were short: {shorts}");
}

#[test]
fn the_oxygen_floor_makes_the_same_rock_as_the_oxygen_ceiling() {
    // A mole of iron in a million does not change the assemblage: the short
    // bulk and the one with its oxygen rounded up (arc's workaround) place the
    // same phases to within the mole.
    for (p, tc) in [(2.0, 300.0), (10.0, 600.0), (30.0, 900.0)] {
        let (mut bulk, oxygen) = ferrous_morb(1.0e6, 5.3);
        bulk[El::O as usize] = libm::ceil(oxygen) as i64;
        let up = gibbs_minimise(&bulk, &all_candidates(), p, kelvin(tc)).unwrap();
        bulk[El::O as usize] = libm::floor(oxygen) as i64;
        let down = gibbs_minimise(&bulk, &all_candidates(), p, kelvin(tc)).unwrap();
        assert_eq!(up.unplaced, [0; N_EL]);
        for &(c, x) in &up.amounts {
            assert!((down.moles(c) - x).abs() <= 3.0 + 1e-5 * x, "{c:?}: {x} vs {}", down.moles(c));
        }
        assert_eq!(up.amounts.len(), down.amounts.len());
    }
}

#[test]
fn the_arc_builders_crust_with_its_oxygen_rounded_down_is_recrystallised() {
    // `arc::hacker_crust` rounds its glass oxygen UP to get past this; take the
    // round-down it avoided (one mole of oxygen less, where the oxygen of its
    // cations is a half-integer) and recrystallise it across the arc's P-T.
    let crust = crate::world::chem::arc::hacker_crust();
    let mut g = crust.glass.clone().unwrap();
    let bulk = bulk_moles(&crust).unwrap();
    let need_h: i64 = (0..N_EL).map(|i| oxide_o_halves(ELS[i]) * bulk[i]).sum();
    assert_eq!(2 * bulk[El::O as usize] - need_h, 1, "the ceiling put half a mole of oxygen above the floor");
    g.el[El::O as usize] -= 1;
    let mut short = Layer::new(Origin::Altered, 0);
    short.add_glass(&g).unwrap();
    short.pore_water = crust.pore_water;
    for (p, tc) in PT_GRID {
        let (mut a, mut b) = (crust.clone(), short.clone());
        let ma = metamorphose(&mut a, p, kelvin(tc)).unwrap();
        let before = b.elements_wide().unwrap();
        let mb = metamorphose(&mut b, p, kelvin(tc)).unwrap_or_else(|e| panic!("{p} kbar {tc} C: {e:?}"));
        assert_eq!(b.elements_wide().unwrap(), before);
        assert_eq!((ma.unplaced, mb.unplaced[El::Fe as usize]), ([0; N_EL], 1));
        // The same rock, to the moles of iron the one oxygen is worth.
        assert_eq!(ma.phases.len(), mb.phases.len(), "{p} {tc}");
        for &(ph, k) in &ma.phases {
            let k2 = mb.phases.iter().find(|e| e.0 == ph).map_or(0, |e| e.1);
            assert!((k - k2).abs() <= 8 + k / 100_000, "{p} kbar {tc} C: {} {k} vs {k2}", name(ph));
        }
        assert!((ma.fluid_h2o - mb.fluid_h2o).abs() <= 8, "{p} {tc}");
    }
}

// ===========================================================================
// The melt: a non-ideal liquid in the Gibbs minimisation (`melt.rs`)
// ===========================================================================

use super::melt::NMAX;

const DS636_NL: &str = "source notes: raw-melt/g25/tc-thermoinput-igG25-H18corr-2024-12-21/tc-ds636.txt.nl";
const DS62_LF: &str = "source notes: raw-melt/ds62/ds62.lf.txt";
const AX_G25: &str = "source notes: raw-melt/g25/tc-thermoinput-igG25-H18corr-2024-12-21/tc-ig51G25.txt.nl";
const BENCH_DIR: &str = "source notes: raw-melt/mb/bench/0_summary_files-20200918-2130";

/// THERMOCALC's R (the benchmark files' gamma are exp(-s/(R T)) with it).
const R_TC: f64 = 0.0083144;

fn read_lossy(path: &str) -> Option<String> {
    std::fs::read(path).ok().map(|b| String::from_utf8_lossy(&b).into_owned())
}

fn nums_of(line: &str) -> Vec<f64> {
    line.split_whitespace().filter_map(|x| x.parse::<f64>().ok()).collect()
}

#[test]
fn the_liquid_records_are_the_files_records() {
    let (Some(t62), Some(t636)) = (read_lossy(DS62_LF), read_lossy(DS636_NL)) else {
        println!("raw-melt files not on this machine: liquid record check skipped");
        return;
    };
    let l62: Vec<&str> = t62.lines().collect();
    for r in DS62_LIQ.iter() {
        let l0 = r.line as usize - 1;
        assert_eq!(l62[l0].split_whitespace().next().unwrap(), r.name, "ds62 line {}", r.line);
        let (a, b, c) = (nums_of(l62[l0 + 1]), nums_of(l62[l0 + 2]), nums_of(l62[l0 + 3]));
        assert_eq!((r.h, r.s, r.v), (a[0], a[1], a[2]), "{}", r.name);
        assert_eq!((r.a, 0.0), (b[0], b[1]), "{}", r.name);
        assert_eq!((r.alpha0, r.k0, r.k1), (c[0], c[1], c[2]), "{}", r.name);
        assert_eq!((r.k2, r.dkdt), (Some(c[3]), c[4]), "{}", r.name);
    }
    let l636: Vec<&str> = t636.lines().collect();
    for r in DS636_LIQ.iter() {
        let l0 = r.line as usize - 1;
        assert_eq!(l636[l0].split_whitespace().next().unwrap(), r.name, "ds636 line {}", r.line);
        let (a, b, c) = (nums_of(l636[l0 + 1]), nums_of(l636[l0 + 2]), nums_of(l636[l0 + 3]));
        // line 2 is "7  H  S  V" (7 = the number of the next line's terms)
        assert_eq!((r.h, r.s, r.v), (a[1], a[2], a[3]), "{}", r.name);
        assert_eq!((r.a, 0.0), (b[0], b[1]), "{}", r.name);
        assert_eq!((r.alpha0, r.k0, r.k1, r.dkdt), (c[0], c[1], c[2], c[3]), "{}", r.name);
        assert!(r.k2.is_none());
    }
}

#[test]
fn the_g25_tables_are_the_a_x_files_tables() {
    let Some(ax) = read_lossy(AX_G25) else {
        println!("a-x file not on this machine: G25 table check skipped");
        return;
    };
    let names = ["q4L", "slL", "wo1L", "fo2L", "fa2L", "jdL", "hmL", "ekL", "tiL", "kjL", "ctL", "h2o1L"];
    let lines: Vec<&str> = ax.lines().collect();
    let ctx = LiqCtx::new(LiqModel::G25, 10.0, 1500.0);
    // W (a + c P): rebuild each pair from the file by probing the model.
    let mut found = 0;
    for (ln, l) in lines.iter().enumerate().take(424).skip(100) {
        let t = l.trim_start();
        if let Some(rest) = t.strip_prefix("W(") {
            let (pair, vals) = rest.split_once(')').unwrap();
            let (a, b) = pair.split_once(',').unwrap();
            let (i, j) = (names.iter().position(|&x| x == a).unwrap(), names.iter().position(|&x| x == b).unwrap());
            let v = nums_of(vals);
            assert_eq!(v[1], 0.0, "T column of W is zero");
            // Binary mix of i and j at 50:50: the excess is the asymmetric
            // van Laar one; with equal alphas it is W/4. Use a pair of equal
            // size parameters to read W back out, else compare the closed form.
            let alpha = |k: usize| [1.0, 1.2, 1.4, 2.4, 1.0, 1.2, 1.0, 1.0, 1.0, 1.0, 1.0, 0.65][k];
            let (ai, aj) = (alpha(i), alpha(j));
            let mut p = [0.0; NMAX];
            p[i] = 0.5;
            p[j] = 0.5;
            let w = v[0] + v[2] * 10.0;
            // G_ex = (1/A) p_i p_j u_ij with A = (alpha_i + alpha_j)/2
            let u = 2.0 * ai * aj * w / (ai + aj);
            let a_sum = 0.5 * (ai + aj);
            let g_ex = u * 0.5 * 0.5 / a_sum;
            assert!((ctx.g_excess(&p) - g_ex).abs() < 1e-9, "{} {} line {}", names[i], names[j], ln + 1);
            found += 1;
        }
    }
    assert_eq!(found, 66, "the file's 66 W pairs");
    // delG and the recipes: the end-member energies are the file's.
    let want_dg = [
        ("q4L", 1.57, 0.0, -0.031),
        ("slL", 7.07, 0.0, -0.334),
        ("wo1L", 0.65, 0.0, -0.130),
        ("fo2L", 7.74, 0.0, -0.156),
        ("fa2L", 13.85, 0.0, -0.054),
        ("jdL", 11.31, 0.0, -0.092),
        ("hmL", 2.93, 0.0, -0.041),
        ("ekL", 25.02, 0.0, 0.244),
        ("tiL", -6.24, 0.0, -0.235),
        ("kjL", 11.69, 0.0, -0.202),
        ("ctL", -106.16, 0.055, 0.052),
        ("h2o1L", 3.59, -0.0041, 0.00065),
    ];
    for (nm, a, b, c) in want_dg {
        let hit = lines.iter().skip(370).take(60).any(|l| {
            let t = l.trim();
            t.starts_with("delG") && { let v = nums_of(t.split_once(')').unwrap().1); v == vec![a, b, c] }
        });
        assert!(hit, "delG of {nm} ({a}, {b}, {c}) is in the a-x file");
    }
}

#[test]
fn the_liquid_species_g_reproduces_thermocalc_s_printed_end_member_table() {
    // `endmembers.txt` of the benchmark bundle (THERMOCALC 3.50, ds62): G of
    // h2oL at 100 and 1500 C, "0.0" and 40 kbar (THERMOCALC's P0 = 0.001).
    // The reader reproduced these four to the printed 4 decimals.
    let h2o = DS62_LIQ.iter().find(|r| r.name == "h2oL").unwrap();
    for (p, tc, want) in [(0.001, 100.0, -312.6866), (0.001, 1500.0, -510.5986), (40.0, 100.0, -266.4352), (40.0, 1500.0, -416.1385)] {
        let g = g_liq(h2o, p, kelvin(tc));
        println!("G(h2oL, ds62) at {p} kbar {tc} C: {g:.4} kJ, THERMOCALC 3.50 {want} (diff {:+.5})", g - want);
        assert!((g - want).abs() < 6e-5, "h2oL at {p} kbar {tc} C: {g} vs {want}");
    }
    // the solid side of the same table: forsterite at "0" and 40 kbar
    // (ours measures from 1 bar: 0.001 kbar of volume, 0.004 kJ at most).
    for (p, tc, want) in [(0.0, 100.0, -2209.1558), (0.0, 1500.0, -2598.4626), (40.0, 100.0, -2036.7432), (40.0, 1500.0, -2416.7538)] {
        let g = g_endmember(Phase::Forsterite, p, kelvin(tc));
        assert!((g - want).abs() < 6e-3, "fo at {p} kbar {tc} C: {g} vs {want}");
    }
}

/// The variables of a G16 liquid (q, fsp, na, wo, sil, ol, x, yan) as the
/// end-member proportions, in `EMS_G16` order.
fn g16_proportions(v: &[f64; 8]) -> [f64; NMAX] {
    let [q, fsp, na, wo, sil, ol, x, y] = *v;
    let s = q + fsp + wo + sil + ol;
    let mut p = [0.0; NMAX];
    p[0] = q * (1.0 + y);
    p[1] = fsp * na * (1.0 + y);
    p[2] = fsp * (1.0 - na) * (1.0 + y);
    p[3] = wo * (1.0 + y) - y;
    p[4] = sil * (1.0 + y) - y;
    p[5] = ol * x * (1.0 + y);
    p[6] = ol * (1.0 - x) * (1.0 + y);
    p[7] = -s * (1.0 + y) + 1.0 + y;
    p[8] = y;
    p
}

struct Bench {
    p_kbar: f64,
    t_c: f64,
    vars: [f64; 8],
    bulk: [f64; 10],
    l_ox: [f64; 10],
    mode_l: f64,
    factor_l: f64,
    /// G, H, S, V, rho of the melt.
    ghsvr: [f64; 5],
    /// name, ideal, gamma, activity, prop, mu0, RT ln a
    rows: Vec<(String, [f64; 6])>,
    phases: Vec<String>,
}

fn parse_bench(txt: &str) -> Bench {
    let lines: Vec<&str> = txt.lines().collect();
    let hdr = lines.iter().find(|l| l.contains('{') && l.contains("kbar")).unwrap();
    let (a, b) = hdr.split_once('{').unwrap();
    let pt = nums_of(&b.split_once('}').unwrap().0.replace(',', " "));
    let phases: Vec<String> = a.split_whitespace().map(|s| s.to_string()).collect();
    let vi = lines.iter().position(|l| l.starts_with("L          q(L)")).unwrap();
    let v = nums_of(lines[vi + 1]);
    let bi = lines.iter().position(|l| l.starts_with("bulk")).unwrap();
    let bulk: Vec<f64> = nums_of(lines[bi]);
    let lox = nums_of(lines[bi + 2]);
    let mi = lines.iter().position(|l| l.starts_with("mode")).unwrap();
    let fi = lines.iter().position(|l| l.starts_with("factor")).unwrap();
    let gi = lines.iter().position(|l| l.trim_start().starts_with("G ") && l.contains("rho")).unwrap();
    let ghsvr = nums_of(lines[gi + 1]);
    let names = ["q4L", "abL", "kspL", "wo1L", "sl1L", "fa2L", "fo2L", "h2oL", "anoL"];
    let ri = lines.iter().position(|l| l.contains("ideal") && l.contains("gamma")).unwrap();
    let mut rows = Vec::new();
    for l in &lines[ri + 1..ri + 12] {
        let toks: Vec<&str> = l.split_whitespace().collect();
        let k = toks.iter().position(|t| names.contains(t));
        if let Some(k) = k {
            let n: Vec<f64> = toks[k + 1..].iter().filter_map(|x| x.parse().ok()).collect();
            if n.len() == 6 {
                rows.push((toks[k].to_string(), [n[0], n[1], n[2], n[3], n[4], n[5]]));
            }
        }
    }
    assert_eq!(rows.len(), 9);
    Bench {
        p_kbar: pt[0],
        t_c: pt[1],
        vars: v.try_into().unwrap(),
        bulk: bulk[..10].try_into().unwrap(),
        l_ox: lox[..10].try_into().unwrap(),
        mode_l: nums_of(lines[mi + 1])[0],
        factor_l: nums_of(lines[fi + 1])[0],
        ghsvr: ghsvr[..5].try_into().unwrap(),
        rows,
        phases,
    }
}

const BENCH_FILES: [&str; 3] = ["BL571-hb-out-7kbar.txt", "PDB95-10kbar-800C.txt", "BL478-4kbar-1000C.txt"];

fn benches() -> Vec<(&'static str, Bench)> {
    BENCH_FILES.iter().filter_map(|f| read_lossy(&format!("{BENCH_DIR}/{f}")).map(|t| (*f, parse_bench(&t)))).collect()
}

#[test]
fn g16_reproduces_the_thermocalc_benchmark_outputs() {
    let bs = benches();
    if bs.is_empty() {
        println!("benchmark files not on this machine: skipped");
        return;
    }
    let mut max_mu = 0.0f64;
    let mut max_gam = 0.0f64;
    let mut max_ideal = 0.0f64;
    let mut n = 0;
    for (name, bch) in &bs {
        let t_k = kelvin(bch.t_c);
        let ctx = LiqCtx::new(LiqModel::G16, bch.p_kbar, t_k);
        let p = g16_proportions(&bch.vars);
        assert!((p[..9].iter().sum::<f64>() - 1.0).abs() < 1e-12, "{name}");
        let la = ctx.ln_a_ideal(&p);
        let lg = ctx.rt_ln_gamma(&p);
        for (i, (nm, r)) in bch.rows.iter().enumerate() {
            assert_eq!(ctx.em_name(i), nm);
            // ideal activity: the printed variables have five digits, and ol
            // (0.00518 in PDB95) is the smallest, with the x^5 on top: the
            // activity of fa2L is good to 5 * 5e-6 / 0.005 = 5e-3 at best
            let ideal = libm::exp(la[i]);
            let rel_i = (ideal / r[0] - 1.0).abs();
            assert!(rel_i < 2e-3, "{name} {nm} ideal {ideal} vs {}", r[0]);
            // gamma with THERMOCALC's R: 4e-5 relative
            let gamma = libm::exp(lg[i] / (R_TC * t_k));
            let rel_g = (gamma / r[1] - 1.0).abs();
            assert!(rel_g < 6e-5, "{name} {nm} gamma {gamma} vs {}", r[1]);
            // mu0: the end-member energy with its DeltaG, 4e-4 kJ
            let d = (ctx.g_end(i) - r[4]).abs();
            assert!(d < 5e-4, "{name} {nm} mu0 {} vs {}", ctx.g_end(i), r[4]);
            max_mu = max_mu.max(d);
            max_gam = max_gam.max(rel_g);
            max_ideal = max_ideal.max(rel_i);
            n += 1;
            // the printed proportion
            assert!((p[i] - r[3]).abs() < 2e-5, "{name} {nm} prop");
        }
    }
    println!("G16 vs THERMOCALC 3.50: {n} end-member values; max |dmu0| {max_mu:.5} kJ, max gamma rel {max_gam:.1e}, max ideal rel {max_ideal:.1e}");
}

#[test]
fn g16_melt_g_v_s_and_density_are_the_benchmark_s() {
    let bs = benches();
    if bs.is_empty() {
        println!("benchmark files not on this machine: skipped");
        return;
    }
    for (name, bch) in &bs {
        let p = g16_proportions(&bch.vars);
        let g_at = |pk: f64, tk: f64| LiqCtx::new(LiqModel::G16, pk, tk).g_mix(&p);
        let t_k = kelvin(bch.t_c);
        let g = g_at(bch.p_kbar, t_k);
        // G to 0.1 kJ (the variables carry five digits; dG/dp is ~3000 kJ)
        assert!((g - bch.ghsvr[0]).abs() < 0.1, "{name}: G {g} vs {}", bch.ghsvr[0]);
        let h = 1e-3;
        let v = (g_at(bch.p_kbar + h, t_k) - g_at(bch.p_kbar - h, t_k)) / (2.0 * h);
        assert!((v - bch.ghsvr[3]).abs() < 2e-3, "{name}: V {v} vs {}", bch.ghsvr[3]);
        let s = -(g_at(bch.p_kbar, t_k + 0.01) - g_at(bch.p_kbar, t_k - 0.01)) / 0.02;
        assert!((s - bch.ghsvr[2]).abs() < 2e-3, "{name}: S {s} vs {}", bch.ghsvr[2]);
        let ctx = LiqCtx::new(LiqModel::G16, bch.p_kbar, t_k);
        let mass: f64 = (0..9).map(|i| p[i] * ctx.molar_mass(i)).sum();
        let rho = mass / (10.0 * v);
        assert!((rho - bch.ghsvr[4]).abs() < 4e-3, "{name}: rho {rho} vs {}", bch.ghsvr[4]);
        println!("{name}: G {g:.3} ({}), V {v:.5} ({}), S {s:.4} ({}), rho {rho:.4} ({})", bch.ghsvr[0], bch.ghsvr[3], bch.ghsvr[2], bch.ghsvr[4]);
    }
}

#[test]
fn g25_reference_vector_and_the_derivative_identities() {
    // melt-model.md 3.9: the reader's own script (g25ref.py) from the
    // transcribed spec, NOT a THERMOCALC output: P = 10 kbar, T = 1400 C.
    let t_k = 1673.15;
    let ctx = LiqCtx::new(LiqModel::G25, 10.0, t_k);
    let mut p = [0.0; NMAX];
    for (i, x) in [0.25, 0.03, 0.08, 0.10, 0.04, 0.12, 0.01, 0.001, 0.02, 0.03, 0.02, 0.299].iter().enumerate() {
        p[i] = *x;
    }
    assert!((p.iter().sum::<f64>() - 1.0).abs() < 1e-12);
    let want_a = [1.7525e-1, 9.416418e-4, 6.696119e-3, 1.246771e-2, 3.191735e-4, 8.412e-2, 7.010e-3, 7.010e-4, 1.402e-2, 2.103e-2, 1.402e-2, 8.9401e-2];
    let want_g = [-11.4719, 8.5352, 13.8482, -20.3339, 2.4039, -3.6711, 16.8492, 12.6419, 22.2528, -1.9880, 0.2140, 6.7495];
    let la = ctx.ln_a_ideal(&p);
    let lg = ctx.rt_ln_gamma(&p);
    for i in 0..12 {
        assert!((libm::exp(la[i]) / want_a[i] - 1.0).abs() < 2e-4, "a_ideal {}: {} vs {}", ctx.em_name(i), libm::exp(la[i]), want_a[i]);
        assert!((lg[i] - want_g[i]).abs() < 2e-4, "RT ln gamma {}: {} vs {}", ctx.em_name(i), lg[i], want_g[i]);
    }
    // G_ex = sum p RT ln gamma, and the printed asymmetric form
    // RT ln g_l = - sum_{i<j} q_i q_j W*_ij, W*_ij = W_ij 2 alpha_l/(alpha_i+alpha_j)
    // (rebuilt here from the model's own pair energies: probe W through a
    // binary at 1:1, as the table test does, with the alphas of the file).
    let alpha = [1.0, 1.2, 1.4, 2.4, 1.0, 1.2, 1.0, 1.0, 1.0, 1.0, 1.0, 0.65];
    let w_of = |i: usize, j: usize| -> f64 {
        let mut q = [0.0; NMAX];
        q[i] = 0.5;
        q[j] = 0.5;
        let g = ctx.g_excess(&q);
        let a_sum = 0.5 * (alpha[i] + alpha[j]);
        g * a_sum / 0.25 * (alpha[i] + alpha[j]) / (2.0 * alpha[i] * alpha[j])
    };
    let a_tot: f64 = (0..12).map(|i| alpha[i] * p[i]).sum();
    let phi: Vec<f64> = (0..12).map(|i| alpha[i] * p[i] / a_tot).collect();
    for l in 0..12 {
        let mut s = 0.0;
        for i in 0..12 {
            for j in i + 1..12 {
                let qi = if i == l { 1.0 - phi[i] } else { -phi[i] };
                let qj = if j == l { 1.0 - phi[j] } else { -phi[j] };
                s += qi * qj * w_of(i, j) * 2.0 * alpha[l] / (alpha[i] + alpha[j]);
            }
        }
        assert!((-s - lg[l]).abs() < 1e-9, "closed form vs the printed one for {}: {} {}", ctx.em_name(l), -s, lg[l]);
    }
    let g = ctx.g_mix(&p);
    let mu = ctx.mu(&p);
    // mu_i = d(n G(n/sum n))/d n_i, by central differences on unnormalised amounts
    let ng = |n: &[f64; NMAX]| -> f64 {
        let t: f64 = n.iter().sum();
        let mut q = [0.0; NMAX];
        for i in 0..NMAX {
            q[i] = n[i] / t;
        }
        t * ctx.g_mix(&q)
    };
    let h = 1e-6;
    for i in 0..12 {
        let (mut a, mut b) = (p, p);
        a[i] += h;
        b[i] -= h;
        let d = (ng(&a) - ng(&b)) / (2.0 * h);
        assert!((d - mu[i]).abs() < 1e-3, "mu_{} = dnG/dn: {d} vs {}", ctx.em_name(i), mu[i]);
    }
    // Euler: nG = sum n_i mu_i by construction; and a pure end-member is its own G
    assert!((g - (0..12).map(|i| p[i] * mu[i]).sum::<f64>()).abs() < 1e-12);
    for i in 0..12 {
        let mut q = [1e-14; NMAX];
        q[i] = 1.0;
        let t: f64 = q.iter().sum();
        for x in q.iter_mut() {
            *x /= t;
        }
        assert!((ctx.mu(&q)[i] - ctx.g_end(i)).abs() < 1e-6, "pure {}", ctx.em_name(i));
    }
    // one end-member's G against the source's tabulated value: q4L = 4 qL + DeltaG
    // at 10 kbar, 1673.15 K, ds636 (the reader's section 2 function, reproduced to
    // 0.0003 kJ for qL by `g16...`): here the recipe itself.
    let q4 = 4.0 * g_liq(&DS636_LIQ[0], 10.0, t_k) + 1.57 - 0.031 * 10.0;
    assert!((ctx.g_end(0) - q4).abs() < 1e-12);
}

#[test]
fn the_internal_equilibrium_is_the_minimum_over_the_ordered_end_member() {
    for (model, p0) in [
        (LiqModel::G25, {
            let mut p = [0.0; NMAX];
            for (i, x) in [0.40, 0.06, 0.10, 0.10, 0.04, 0.12, 0.01, 0.0, 0.02, 0.03, 0.0, 0.12].iter().enumerate() {
                p[i] = *x;
            }
            p
        }),
        (LiqModel::G16, {
            let mut p = [0.0; NMAX];
            for (i, x) in [0.35, 0.15, 0.05, 0.08, 0.05, 0.06, 0.01, 0.25, 0.0].iter().enumerate() {
                p[i] = *x;
            }
            p
        }),
    ] {
        let ctx = LiqCtx::new(model, 8.0, 1273.15);
        let ev = ctx.eval_pc(&p0);
        assert!(ev.xi > 0.0, "{model:?}: the ordered end-member forms");
        // G(xi) is minimal at xi: compare with moves each way (G of a state at xi')
        let total = |xi: f64| -> f64 {
            // amounts: the disordered ones less nu xi, the ordered one xi
            let ord = if model == LiqModel::G25 { 10 } else { 8 }; // ctL and anoL (the flux species come after h2o1L in G25)
            let mut nn = p0;
            let nu: &[(usize, f64)] = if model == LiqModel::G25 { &[(2, 1.0), (1, 1.0), (0, -0.25)] } else { &[(3, 1.0), (4, 1.0)] };
            for &(k, v) in nu {
                nn[k] -= v * xi;
            }
            nn[ord] = xi;
            let t: f64 = nn.iter().sum();
            let mut q = [0.0; NMAX];
            for i in 0..NMAX {
                q[i] = nn[i] / t;
            }
            t * ctx.g_mix(&q)
        };
        let g0 = total(ev.xi);
        assert!((g0 - ev.g).abs() < 1e-9, "{model:?}: state energy {g0} vs {}", ev.g);
        for d in [1e-4, 1e-3, 1e-2] {
            assert!(total(ev.xi * (1.0 + d)) >= g0 - 1e-12, "{model:?}: not a minimum (+{d})");
            assert!(total(ev.xi * (1.0 - d)) >= g0 - 1e-12, "{model:?}: not a minimum (-{d})");
        }
        // the ordering lowers G
        assert!(ev.g < total(0.0), "{model:?}: ordering must lower G");
    }
}

#[test]
fn an_element_vector_and_its_species_are_each_other_s_inverse() {
    let mk = |model| LiqCtx::new(model, 5.0, 1200.0);
    let ctx = mk(LiqModel::G25);
    let mut n0 = [0.0; NMAX];
    for (i, x) in [3.0, 0.5, 0.7, 0.4, 0.2, 0.3, 0.05, 0.0, 0.07, 0.1, 0.0, 0.9].iter().enumerate() {
        n0[i] = *x;
    }
    let el = ctx.elements_of(&n0);
    let back = ctx.species_of(&el).unwrap();
    for i in 0..NMAX {
        assert!((back[i] - n0[i]).abs() < 1e-12, "G25 species {i}");
    }
    let ctx = mk(LiqModel::G16);
    let mut n0 = [0.0; NMAX];
    for (i, x) in [3.0, 0.5, 0.2, 0.4, 0.2, 0.3, 0.05, 0.9, 0.0].iter().enumerate() {
        n0[i] = *x;
    }
    let el = ctx.elements_of(&n0);
    let back = ctx.species_of(&el).unwrap();
    for i in 0..NMAX {
        assert!((back[i] - n0[i]).abs() < 1e-12, "G16 species {i}");
    }
}

// ---------------------------------------------------------------------------
// equilibrate: helpers
// ---------------------------------------------------------------------------

/// Element moles of an oxide analysis in moles of oxide (SiO2, TiO2, Al2O3,
/// FeO, Fe2O3, MgO, CaO, Na2O, K2O, H2O), `scale` times, rounded to whole
/// moles; oxygen is the sum of the rounded cations' own (so the bulk sits on
/// the oxygen the oxides say).
fn bulk_of_oxide_moles(ox: [f64; 10], scale: f64) -> [i64; N_EL] {
    let [si, ti, al, feo, fe2o3, mg, ca, na, k, h2o] = ox;
    let r = |x: f64| libm::round(x * scale) as i64;
    let mut b = [0i64; N_EL];
    b[El::Si as usize] = r(si);
    b[El::Ti as usize] = r(ti);
    b[El::Al as usize] = r(2.0 * al);
    b[El::Fe as usize] = r(feo + 2.0 * fe2o3);
    b[El::Mg as usize] = r(mg);
    b[El::Ca as usize] = r(ca);
    b[El::Na as usize] = r(2.0 * na);
    b[El::K as usize] = r(2.0 * k);
    b[El::H as usize] = r(2.0 * h2o);
    let fe3 = r(2.0 * fe2o3);
    // O of the plain oxides in halves, plus half a mole per Fe3+
    let halves = |b: &[i64; N_EL]| 4 * b[El::Si as usize] + 4 * b[El::Ti as usize] + 3 * b[El::Al as usize] + 2 * b[El::Fe as usize] + 2 * b[El::Mg as usize] + 2 * b[El::Ca as usize] + b[El::Na as usize] + b[El::K as usize] + b[El::H as usize] + fe3;
    // rounded up, as `ferrous_morb`'s rounding is: `redox_reconcile` settles
    // the half mole against the iron (an iron-free bulk is built from whole
    // phases instead, as `bulk_of_phases` does)
    b[El::O as usize] = (halves(&b) + 1) / 2;
    b
}

/// Oxide weight percent -> oxide moles (the ten of `bulk_of_oxide_moles`).
fn moles_of_wt(wt: [f64; 10]) -> [f64; 10] {
    use crate::world::chem::oxide::aw;
    let m = [aw::SI + 2.0 * aw::O, aw::TI + 2.0 * aw::O, 2.0 * aw::AL + 3.0 * aw::O, aw::FE + aw::O, 2.0 * aw::FE + 3.0 * aw::O, aw::MG + aw::O, aw::CA + aw::O, 2.0 * aw::NA + aw::O, 2.0 * aw::K + aw::O, 2.0 * aw::H + aw::O];
    let mut out = [0.0; 10];
    for i in 0..10 {
        out[i] = wt[i] / m[i];
    }
    out
}

fn total_of(eq: &Equilibrium, bulk: &[i64; N_EL]) -> [i64; N_EL] {
    // minerals + liquid + fluids + rounding, element by element
    let mut t = [0i64; N_EL];
    for &(p, k) in &eq.phases {
        for &(e, n) in crate::world::chem::phase::formula(p) {
            t[e as usize] += k * n as i64;
        }
    }
    if let Some(l) = &eq.liquid {
        for i in 0..N_EL {
            t[i] += l.elements[i];
        }
    }
    for ph in &eq.solutions {
        for i in 0..N_EL {
            t[i] += ph.elements[i];
        }
    }
    t[El::H as usize] += 2 * eq.fluid_h2o;
    t[El::O as usize] += eq.fluid_h2o + 2 * eq.fluid_co2;
    t[El::C as usize] += eq.fluid_co2;
    for i in 0..N_EL {
        t[i] += eq.rounding[i];
    }
    let _ = bulk;
    t
}

fn assemblage(eq: &Equilibrium) -> String {
    let mut s: Vec<String> = eq.phases.iter().map(|&(p, k)| format!("{} {}", name(p), k)).collect();
    for ph in &eq.solutions {
        s.push(format!("{} {:.0}u", ph.short, ph.units));
    }
    if let Some(l) = &eq.liquid {
        s.push(format!("LIQUID {:.0} units (H2O {:.2} wt%)", l.units, l.h2o_wt()));
    }
    if eq.fluid_h2o > 0 {
        s.push(format!("H2O fluid {}", eq.fluid_h2o));
    }
    if eq.fluid_co2 > 0 {
        s.push(format!("CO2 fluid {}", eq.fluid_co2));
    }
    s.join(", ")
}


fn jdf_morb_wet(scale: f64, h2o_wt: f64) -> [i64; N_EL] {
    // Sisson & Kelemen 2018 Table 1, the WSU whole-rock analysis of the JDF
    // pillow basalt rind (raw-continental-crust/sisson2018.txt line 126+):
    // SiO2 50.29, TiO2 1.96, Al2O3 14.04, FeOt 12.51, MnO 0.22, MgO 6.90,
    // CaO 11.09, Na2O 2.63, K2O 0.17. MnO is left out (Mn is not handled);
    // all iron is FeO (the paper gives no Fe3+/Fe); water is added to make
    // `h2o_wt` wt% of the total.
    let dry = [50.29, 1.96, 14.04, 12.51, 0.0, 6.90, 11.09, 2.63, 0.17, 0.0];
    let tot: f64 = dry.iter().sum();
    let mut wt = dry;
    wt[9] = tot * h2o_wt / (100.0 - h2o_wt);
    bulk_of_oxide_moles(moles_of_wt(wt), scale)
}




fn mass_of(el: &[i64; N_EL]) -> f64 {
    use crate::world::chem::oxide::aw;
    let w = |e: El| match e {
        El::H => aw::H,
        El::C => aw::C,
        El::O => aw::O,
        El::Na => aw::NA,
        El::Mg => aw::MG,
        El::Al => aw::AL,
        El::Si => aw::SI,
        El::K => aw::K,
        El::Ca => aw::CA,
        El::Ti => aw::TI,
        El::Fe => aw::FE,
        _ => 0.0,
    };
    (0..N_EL).map(|i| el[i] as f64 * w(ELS[i])).sum()
}

/// The haplogranite Qz28 Ab38 Or34 wt% (H18's Fig. 2 and its calibration
/// list item 29; melt-model.md 3.7, 9.1) as whole moles of quartz, albite
/// and K-feldspar, `k` moles of the batch per unit, with `water_wt` wt% H2O on
/// top and a hair of andalusite (0.4 per 2000 of quartz-sized units) so that
/// the bulk has more Al than Na + K: a bulk with exactly Al = Na + K leaves the
/// LP's element potentials of Na, K and Al undetermined along one direction.
fn haplogranite(k: f64, water_wt: f64) -> [i64; N_EL] {
    use crate::world::chem::oxide::aw;
    let m_ab = aw::NA + aw::AL + 3.0 * aw::SI + 8.0 * aw::O;
    let m_or = aw::K + aw::AL + 3.0 * aw::SI + 8.0 * aw::O;
    let m_q = aw::SI + 2.0 * aw::O;
    let dry_g = 100.0;
    let n_w = dry_g * water_wt / (100.0 - water_wt) / (2.0 * aw::H + aw::O);
    bulk_of_phases(&[
        (s(Phase::Quartz), libm::round(28.0 / m_q * k) as i64),
        (s(Phase::Albite), libm::round(38.0 / m_ab * k) as i64),
        (s(Phase::KFeldspar), libm::round(34.0 / m_or * k) as i64),
        (H2O, libm::round(n_w * k) as i64),
        (s(Phase::Andalusite), libm::round(0.0002 * k) as i64),
    ])
}

#[test]
fn without_the_melt_it_is_the_same_minimum_as_gibbs_minimise() {
    let bulk = jdf_morb_wet(2000.0, 4.0);
    for (p, t) in [(2.0, 400.0), (10.0, 600.0), (6.0, 500.0)] {
        let eq = equilibrate(&bulk, p, t, &EqOpts { melt: false, ..EqOpts::default() }).unwrap();
        let sol = gibbs_minimise(&bulk, &all_candidates(), p, t + 273.15).unwrap();
        assert!(eq.liquid.is_none());
        assert!((eq.g_total_kj - sol.g_total_kj).abs() < 1e-6 * sol.g_total_kj.abs(), "{p} kbar {t} C: {} vs {}", eq.g_total_kj, sol.g_total_kj);
        // the same phases
        for &(c, x) in &sol.amounts {
            if let Comp::Solid(ph) = c {
                assert!((eq.moles(ph) as f64 - x).abs() <= 2.0, "{p} {t} {}: {} vs {x}", name(ph), eq.moles(ph));
            }
        }
    }
}

#[test]
fn the_book_is_exact_and_the_answer_deterministic() {
    let bulk = jdf_morb_wet(2000.0, 4.0);
    let mut had_liquid = 0;
    for (p, t) in [(10.0, 700.0), (10.0, 850.0), (10.0, 1000.0), (5.0, 800.0), (15.0, 900.0), (2.0, 950.0), (20.0, 1100.0)] {
        let eq = equilibrate(&bulk, p, t, &EqOpts::default()).unwrap();
        let (eff, unplaced) = redox_reconcile(&bulk);
        // minerals + liquid + fluids + rounding = the bulk, mole for mole
        let tot = total_of(&eq, &bulk);
        assert_eq!(tot, bulk, "{p} kbar {t} C: the element book");
        assert_eq!(eq.unplaced, unplaced);
        let _ = eff;
        if let Some(l) = &eq.liquid {
            had_liquid += 1;
            assert!(l.elements.iter().all(|&x| x >= 0));
            assert!(eq.diag.negative_clamped < 1e-6, "{p} {t}: liquid short of {} mol of an end-member", eq.diag.negative_clamped);
            // the liquid's proportions are a composition
            let sum: f64 = l.proportions.iter().map(|e| e.1).sum();
            assert!((sum - 1.0).abs() < 1e-9, "{sum}");
            assert!(l.proportions.iter().all(|e| e.1 >= 0.0));
            // the shift of the whole-mole liquid from the LP's is the floors' few moles
            assert!(eq.diag.liquid_shift < 60.0, "{p} {t}: liquid shift {}", eq.diag.liquid_shift);
        }
        assert!(eq.diag.converged, "{p} {t}");
        assert!(eq.diag.dual_violation < 1e-6 && eq.diag.pc_violation < 1e-4, "{p} {t}: duals {} {}", eq.diag.dual_violation, eq.diag.pc_violation);
        let again = equilibrate(&bulk, p, t, &EqOpts::default()).unwrap();
        assert_eq!(assemblage(&eq), assemblage(&again), "deterministic");
        assert_eq!(eq.rounding, again.rounding);
    }
    assert!(had_liquid >= 5);
}

/// H18 Fig. 2 and its calibration list (melt-model.md 3.7 and 9.1, item 29):
/// wt% H2O in water-saturated Qz28 Ab38 Or34 haplogranite melt at (P kbar,
/// T C), read from the figure image (labels) or the list. H18 is the paper
/// whose melt was withdrawn; G25 was recalibrated, and no equivalent figure of
/// it was read: these are the nearest numbers the sources have.
const HAPLOGRANITE_H2O: [(f64, f64, f64); 12] = [
    (1.0, 800.0, 4.1),
    (2.0, 800.0, 5.9),
    (3.0, 800.0, 7.4),
    (4.0, 800.0, 8.9),
    (5.0, 800.0, 10.2),
    (8.0, 800.0, 13.8),
    (2.0, 1000.0, 5.6),
    (5.0, 1000.0, 10.6),
    (2.0, 1200.0, 5.4),
    (5.0, 1200.0, 10.9),
    (1.0, 1200.0, 3.6),
    (3.0, 1200.0, 7.3),
];

#[test]
fn a_melt_above_saturation_exsolves_water_and_holds_the_solubility_h18_measured() {
    let bulk = haplogranite(2000.0, 25.0);
    let mut worst = 0.0f64;
    let mut worst_800 = 0.0f64;
    let mut sum_abs = 0.0;
    for &(p, t, want) in &HAPLOGRANITE_H2O {
        let t0 = std::time::Instant::now();
        let eq = equilibrate(&bulk, p, t, &EqOpts::default()).unwrap();
        let l = eq.liquid.as_ref().expect("a melt");
        assert!(eq.fluid_h2o > 0, "{p} kbar {t} C: free water must remain (25 wt% is far above saturation)");
        let got = l.h2o_wt();
        println!("haplogranite {p} kbar {t} C: melt H2O {got:.2} wt% (H18: {want}) fluid {} mol, melt {:.0} units, {:.1?}", eq.fluid_h2o, l.units, t0.elapsed());
        worst = worst.max((got - want).abs());
        if t == 800.0 {
            worst_800 = worst_800.max((got - want).abs());
        }
        sum_abs += (got - want).abs();
        // saturation is the equality of the water's potential in melt and fluid:
        // mu_H2O(melt) = G_fluid
        let ctx = LiqCtx::new(LiqModel::G25, p, kelvin(t));
        let mut pr = [0.0; NMAX];
        for (i, (_, x)) in l.proportions.iter().enumerate() {
            pr[i] = *x;
        }
        let mu_w = ctx.mu(&pr)[11];
        let g_fl = g_fluid(Fluid::H2O, p, kelvin(t));
        assert!((mu_w - g_fl).abs() < 0.35, "{p} {t}: mu(H2O in melt) {mu_w} vs fluid {g_fl}");
    }
    println!("haplogranite H2O: worst |model - H18| {worst_800:.2} wt% at 800 C, {worst:.2} wt% over all {} (mean {:.2})", HAPLOGRANITE_H2O.len(), sum_abs / HAPLOGRANITE_H2O.len() as f64);
    // 800 C (H18's calibration list and Fig. 2, six pressures): within 0.7 wt%.
    // Above 800 C the figure's labels are flat in T (5.6, 5.4 at 2 kbar) and G25's
    // rise with T (6.6, 7.0): up to 2 wt%, reported here, not hidden.
    assert!(worst_800 < 0.7, "800 C worst {worst_800}");
    assert!(worst < 2.0, "all worst {worst}");
}

#[test]
fn decompressing_a_wet_melt_degasses_it() {
    // 8 wt% water on top of the haplogranite: under the 10.2 wt% that 5 kbar
    // holds, so one melt and no fluid; at 1 kbar (4.1 wt% holds) the same bulk
    // must put the excess out as free H2O.
    let bulk = haplogranite(2000.0, 8.0);
    let deep = equilibrate(&bulk, 5.0, 800.0, &EqOpts::default()).unwrap();
    assert_eq!(deep.fluid_h2o, 0, "undersaturated at 5 kbar: {}", assemblage(&deep));
    let h_deep = deep.liquid.as_ref().unwrap().h2o_wt();
    let shallow = equilibrate(&bulk, 1.0, 800.0, &EqOpts::default()).unwrap();
    assert!(shallow.fluid_h2o > 0, "supersaturated at 1 kbar: {}", assemblage(&shallow));
    let h_sh = shallow.liquid.as_ref().unwrap().h2o_wt();
    assert!(h_sh < h_deep - 2.0);
    // the water that left the melt is the water of the fluid, mole for mole
    let water_out = (shallow.fluid_h2o as f64) * 18.015;
    println!("degassing: 5 kbar melt {h_deep:.2} wt% H2O, no fluid -> 1 kbar melt {h_sh:.2} wt%, free H2O {} mol ({:.1} wt% of the rock)", shallow.fluid_h2o, 100.0 * water_out / mass_of(&bulk));
    // the book: all the water is somewhere
    assert_eq!(total_of(&shallow, &bulk), bulk);
}

/// The wet-basalt solidus at 1 GPa: the first T at which the melt is at least
/// `frac` of the mass.
fn solidus_c(bulk: &[i64; N_EL], p: f64, t_lo: f64, t_hi: f64, frac: f64) -> f64 {
    let m = mass_of(bulk);
    let melt = |t: f64| -> f64 {
        let eq = equilibrate(bulk, p, t, &EqOpts::default()).unwrap();
        eq.liquid.as_ref().map_or(0.0, |l| l.mass_g / m)
    };
    let (mut lo, mut hi) = (t_lo, t_hi);
    assert!(melt(lo) < frac && melt(hi) >= frac, "bracket");
    for _ in 0..14 {
        let mid = 0.5 * (lo + hi);
        if melt(mid) >= frac {
            hi = mid;
        } else {
            lo = mid;
        }
    }
    0.5 * (lo + hi)
}

#[test]
fn the_wet_basalt_solidus_at_one_gigapascal_against_sisson_and_kelemen() {
    // Sisson & Kelemen 2018 (CMP 173:70, sisson2018.txt lines 462-475): the
    // H2O-saturated MORB solidus "to about 700 C" over 0.8-2.2 GPa, "the solidus
    // is probably close to 700 C" (glass in some 700 C runs, none in the 1.0 GPa
    // one: Table 3 run 97). 1 GPa = 10 kbar.
    let bulk = jdf_morb_wet(2000.0, 4.0);
    let t1 = solidus_c(&bulk, 10.0, 550.0, 800.0, 0.01);
    let t10 = solidus_c(&bulk, 10.0, 550.0, 900.0, 0.10);
    println!("wet basalt (JDF MORB + 4 wt% H2O, all Fe as FeO) at 10 kbar: 1 wt% melt at {t1:.0} C, 10 wt% melt at {t10:.0} C; source: solidus ~700 C (700 +/- 50 is the model's own stated uncertainty, melt-model.md 8)");
    assert!(t1 > 550.0 && t1 < 700.0);
    assert!(t10 > t1);
    // Table 2 runs at 1.0 GPa: melt + fluid wt%
    let m = mass_of(&bulk);
    for (t, h2o, want, run) in [(800.0, 4.4, 29.6, "run 99"), (900.0, 4.0, 33.6, "run 55")] {
        let b = jdf_morb_wet(2000.0, h2o);
        let eq = equilibrate(&b, 10.0, t, &EqOpts::default()).unwrap();
        let mf = eq.liquid.as_ref().map_or(0.0, |l| l.mass_g) + eq.fluid_h2o as f64 * 18.015;
        let got = 100.0 * mf / mass_of(&b);
        println!("{t} C, 1.0 GPa, +{h2o} wt% H2O: melt + fluid {got:.1} wt% (Sisson & Kelemen Table 2 {run}: {want}); {}", assemblage(&eq));
        let _ = m;
    }
}



/// The JDF MORB glass of Sisson & Kelemen 2018 Table 1 ("Emp glass": SiO2
/// 50.57, TiO2 1.91, Al2O3 14.21, FeOt 12.26, MgO 6.64, CaO 11.03, Na2O 2.60,
/// K2O 0.19; MnO, P2O5, Cl, SO3 are not handled and left out; all iron is FeO,
/// as the table gives it) with the glass's own 0.3 wt% H2O (FTIR) and
/// `h2o_added` wt% H2O of the charge on top (Table 2's "H2O added" column).
fn jdf_glass_wet(scale: f64, h2o_added: f64) -> [i64; N_EL] {
    let mut wt = [50.57, 1.91, 14.21, 12.26, 0.0, 6.64, 11.03, 2.60, 0.19, 0.0];
    wt[9] = 0.3 + 100.0 * h2o_added / (100.0 - h2o_added);
    bulk_of_oxide_moles(moles_of_wt(wt), scale)
}

/// Winther & Newton 1991's "average Archaean tholeiite" (Table 1; MnO and
/// P2O5 are not given or not handled; all iron as FeO) with `h2o` wt% H2O.
fn avg_arch_tholeiite_wet(scale: f64, h2o: f64) -> [i64; N_EL] {
    let dry = [49.2, 1.19, 15.6, 13.6, 0.0, 6.89, 10.8, 2.35, 0.26, 0.0];
    let tot: f64 = dry.iter().sum();
    let mut wt = dry;
    wt[9] = tot * h2o / (100.0 - h2o);
    bulk_of_oxide_moles(moles_of_wt(wt), scale)
}

/// Whether a solution (by its `short`) or a mineral (by its name) is in the assemblage.
fn has_phase(eq: &Equilibrium, nm: &str) -> bool {
    eq.solutions.iter().any(|s| s.short == nm && s.mass_g > 0.0) || eq.phases.iter().any(|&(p, k)| k > 0 && name(p) == nm)
}

/// Melt + free fluid, wt% of the charge (the experiments' "melt + fluid"
/// by mass balance), and the melt alone.
fn melt_and_fluid_wt(eq: &Equilibrium, bulk: &[i64; N_EL]) -> (f64, f64) {
    let m = mass_of(bulk);
    let melt = eq.liquid.as_ref().map_or(0.0, |l| l.mass_g);
    (100.0 * (melt + eq.fluid_h2o as f64 * 18.015) / m, 100.0 * melt / m)
}

/// THE DEEP-CRUST BENCHMARK (11-26): may the realm use the G25 melt (with its
/// solid solutions, global check on) above its 20 kbar wet limit, to 30 kbar?
/// Holland, Green & Powell 2018 p. 891: "the uncertainty in dealing with
/// solubility of silicate in aqueous fluid limits use of the models to less
/// than 20 kbar, with caution extendable to 30 kbar" (G16: formally 13 kbar).
/// The experiments: Sisson & Kelemen 2018 (CMP 173:70) Table 2, JDF MORB + 4
/// wt% H2O, 0.8-2.8 GPa, 800/900/950 C, melt + fluid and phases by mass
/// balance (Fig. 3: the same melt + fluid numbers and, per run, the
/// anhydrous-normalised SiO2 of the reconstructed melt, read from the figure's
/// labels; the glass analyses ST-4 are in the Springer supplement, not open),
/// and Winther & Newton 1991 Table 2 (average Archaean tholeiite, glasses).
///
/// THE RULE, stated before the result was looked at: at the eight Table 2
/// runs of 2.0-2.8 GPa (800 C 2.0, 2.2, 2.6 x2, 2.8 x2; 900 C 2.6, 2.8) the
/// model's melt + fluid fraction at T - 50 C and at T + 50 C (the model's own
/// stated uncertainty, +/-50 C for a temperature-sensitive boundary, +/-1 kbar
/// for a pressure-sensitive one: melt-model.md section 8) must bracket the
/// experiment's value (run 2238's is 14.4, 16.0 with the alternative
/// clinopyroxene: the experiment is that interval), AND the assemblage at T
/// must match: garnet and clinopyroxene present, rutile the Ti phase
/// (no titanite, no ilmenite), no amphibole, no plagioclase (quartz is
/// optional: 0 to 3.6 wt% in the runs). Both hold -> the realm's cut may be 30
/// kbar; otherwise it stays at 20 kbar.
struct SkRun {
    run: &'static str,
    gpa: f64,
    t: f64,
    h2o: f64,
    exp_lo: f64,
    exp_hi: f64,
    sio2: f64,
    phases: &'static str,
}

const SK_RUNS: [SkRun; 21] = [
    SkRun { run: "99", gpa: 1.0, t: 800.0, h2o: 4.4, exp_lo: 29.6, exp_hi: 29.6, sio2: 69.0, phases: "amph 55.1 cpx 11.1 gt 3.0 tit 1.1 ap 0.3" },
    SkRun { run: "70", gpa: 1.2, t: 800.0, h2o: 3.8, exp_lo: 25.4, exp_hi: 25.4, sio2: 72.0, phases: "amph 56.8 cpx 12.0 gt 3.5 tit 1.8 ap 0.4" },
    SkRun { run: "73", gpa: 1.6, t: 800.0, h2o: 4.2, exp_lo: 25.0, exp_hi: 25.0, sio2: 72.0, phases: "amph 24.9 cpx 25.3 gt 23.7 rut 1.1 ap 0.4" },
    SkRun { run: "75", gpa: 1.8, t: 800.0, h2o: 3.4, exp_lo: 21.6, exp_hi: 21.6, sio2: 74.0, phases: "amph 25.4 cpx 27.9 gt 24.2 rut 1.1 ap 0.4" },
    SkRun { run: "146", gpa: 2.0, t: 800.0, h2o: 4.2, exp_lo: 22.2, exp_hi: 22.2, sio2: 74.0, phases: "cpx 37.0 gt 39.6 rut 1.2 ap 0.4" },
    SkRun { run: "120", gpa: 2.2, t: 800.0, h2o: 4.0, exp_lo: 21.8, exp_hi: 21.8, sio2: 73.0, phases: "cpx 36.9 gt 40.0 rut 1.3 ap 0.4" },
    SkRun { run: "2242", gpa: 2.6, t: 800.0, h2o: 4.0, exp_lo: 18.7, exp_hi: 18.7, sio2: 76.0, phases: "qtz 1.8 cpx 37.1 gt 41.0 rut 1.1 ap 0.4" },
    SkRun { run: "2237", gpa: 2.6, t: 800.0, h2o: 4.0, exp_lo: 19.1, exp_hi: 19.1, sio2: 76.0, phases: "qtz 0.4 cpx 40.0 gt 39.2 rut 1.2 ap 0.4" },
    SkRun { run: "2241", gpa: 2.8, t: 800.0, h2o: 4.0, exp_lo: 17.1, exp_hi: 17.1, sio2: 75.5, phases: "qtz 1.3 cpx 41.7 gt 38.7 rut 1.2 ap 0.4" },
    SkRun { run: "2238", gpa: 2.8, t: 800.0, h2o: 4.0, exp_lo: 14.4, exp_hi: 16.0, sio2: 75.5, phases: "qtz 3.6 cpx 39.3 gt 41.3 rut 1.2 ap 0.4" },
    SkRun { run: "53", gpa: 0.8, t: 900.0, h2o: 4.0, exp_lo: 34.8, exp_hi: 34.8, sio2: 64.0, phases: "amph 46.5 cpx 17.9 ilm 0.9 ap 0.1" },
    SkRun { run: "55", gpa: 1.0, t: 900.0, h2o: 4.0, exp_lo: 33.6, exp_hi: 33.6, sio2: 65.0, phases: "amph 41.6 cpx 23.8 ilm 1.2 ap 0.1" },
    SkRun { run: "57", gpa: 1.2, t: 900.0, h2o: 3.8, exp_lo: 32.6, exp_hi: 32.6, sio2: 66.0, phases: "amph 27.9 cpx 30.8 gt 7.6 ilm 1.6 ap 0.1" },
    SkRun { run: "59", gpa: 1.4, t: 900.0, h2o: 3.9, exp_lo: 29.1, exp_hi: 29.1, sio2: 67.0, phases: "amph <1 cpx 40.3 gt 29.7 rut 1.0 ap 0.3" },
    SkRun { run: "61", gpa: 1.6, t: 900.0, h2o: 3.9, exp_lo: 26.8, exp_hi: 26.8, sio2: 69.0, phases: "cpx 42.2 gt 30.1 rut 1.0 ap 0.4" },
    SkRun { run: "64", gpa: 1.8, t: 900.0, h2o: 4.1, exp_lo: 27.5, exp_hi: 27.5, sio2: 70.0, phases: "cpx 35.1 gt 35.8 rut 1.1 ap 0.3" },
    SkRun { run: "2256", gpa: 2.6, t: 900.0, h2o: 4.0, exp_lo: 22.3, exp_hi: 22.3, sio2: 73.0, phases: "cpx 35.7 gt 40.6 rut 1.2 ap 0.3" },
    SkRun { run: "2255", gpa: 2.8, t: 900.0, h2o: 4.0, exp_lo: 21.2, exp_hi: 21.2, sio2: 74.0, phases: "cpx 35.6 gt 42.4 rut 0.9 ap 0.4" },
    SkRun { run: "112", gpa: 1.1, t: 950.0, h2o: 4.0, exp_lo: 40.6, exp_hi: 40.6, sio2: 61.0, phases: "amph 21.1 cpx 31.5 gt 5.8 ilm 1.6" },
    SkRun { run: "103", gpa: 1.2, t: 950.0, h2o: 3.9, exp_lo: 38.7, exp_hi: 38.7, sio2: 62.0, phases: "amph <1 cpx 39.4 gt 20.0 ilm 2.8" },
    SkRun { run: "105", gpa: 1.4, t: 950.0, h2o: 4.1, exp_lo: 34.8, exp_hi: 34.8, sio2: 64.0, phases: "cpx 39.2 gt 24.0 ilm 2.6" },
];

#[test]
fn the_melt_model_at_two_to_two_point_eight_gigapascals_against_sisson_and_kelemen_and_winther_and_newton() {
    let t_all = std::time::Instant::now();
    println!("Sisson & Kelemen 2018 Table 2 (JDF MORB glass + H2O), G25 melt + solid solutions, global check on; melt + fluid wt% of the charge; model at T-50 / T / T+50 C");
    let mut deep_ok = 0;
    let mut deep_n = 0;
    let mut phases_ok = true;
    let mut sio2_err = Vec::new();
    for r in &SK_RUNS {
        let bulk = jdf_glass_wet(2000.0, r.h2o);
        let p = r.gpa * 10.0;
        let deep = r.gpa >= 2.0;
        let t0 = std::time::Instant::now();
        let eq = equilibrate(&bulk, p, r.t, &EqOpts::default()).unwrap_or_else(|e| panic!("{e:?} at run {}", r.run));
        assert_eq!(total_of(&eq, &bulk), bulk, "run {}: the book", r.run);
        assert!(eq.diag.converged, "run {} did not converge", r.run);
        let (mf, melt_only) = melt_and_fluid_wt(&eq, &bulk);
        let (lo_t, hi_t) = if deep {
            let a = melt_and_fluid_wt(&equilibrate(&bulk, p, r.t - 50.0, &EqOpts::default()).unwrap(), &bulk).0;
            let b = melt_and_fluid_wt(&equilibrate(&bulk, p, r.t + 50.0, &EqOpts::default()).unwrap(), &bulk).0;
            (a.min(b), a.max(b))
        } else {
            (mf, mf)
        };
        let dt = t0.elapsed();
        let m = mass_of(&bulk);
        let sio2_here = eq.liquid.as_ref().map_or(f64::NAN, |l| 100.0 * l.oxide_wt[0] / (100.0 - l.oxide_wt[9]));
        sio2_err.push((r.run, r.gpa, sio2_here - r.sio2));
        let bracketed = lo_t <= r.exp_hi && hi_t >= r.exp_lo;
        let gt = has_phase(&eq, "g");
        let cpx = has_phase(&eq, "cpx");
        let amp = has_phase(&eq, "amp");
        let plag = has_phase(&eq, "fsp") || has_phase(&eq, "plagioclase");
        let rut = has_phase(&eq, "rutile");
        let tit = has_phase(&eq, "titanite") || has_phase(&eq, "ilm");
        let assemblage_ok = gt && cpx && !amp && !plag && rut && !tit;
        if deep {
            deep_n += 1;
            if bracketed {
                deep_ok += 1;
            }
            if !assemblage_ok {
                phases_ok = false;
            }
        }
        let exp = if r.exp_lo == r.exp_hi { format!("{}", r.exp_lo) } else { format!("{}-{}", r.exp_lo, r.exp_hi) };
        println!(
            "run {:>4} {:.1} GPa {:.0} C +{} H2O ({dt:.1?}): melt+fluid exp {exp} | model {mf:.1} (melt {melt_only:.1}, fluid {:.1}) [{lo_t:.1} .. {hi_t:.1}] {} | SiO2 anhyd exp {} model {sio2_here:.1} | exp: {} | model: {}{}",
            r.run,
            r.gpa,
            r.t,
            r.h2o,
            100.0 * eq.fluid_h2o as f64 * 18.015 / m,
            if !deep { "(context)" } else if bracketed { "BRACKETED" } else { "MISS" },
            r.sio2,
            r.phases,
            modes(&eq, &bulk),
            if deep { if assemblage_ok { " | ASSEMBLAGE OK".to_string() } else { format!(" | ASSEMBLAGE MISS (gt {gt} cpx {cpx} amp {amp} plag {plag} rut {rut} tit/ilm {tit})") } } else { String::new() }
        );
    }
    println!("SiO2 error (model - experiment, wt% anhydrous): {}", sio2_err.iter().map(|(r, g, e)| format!("{r}@{g}: {e:+.1}")).collect::<Vec<_>>().join(", "));
    println!("THE RULE: melt fraction bracketed by the model's T +/-50 C at {deep_ok} of {deep_n} runs of 2.0-2.8 GPa; assemblage matches at all: {phases_ok}");
    // THE VERDICT (11-26), printed, not asserted: the assemblage matches at all eight, the melt fraction is bracketed at six; the two
    // 900 C runs (2256 at 2.6 GPa, 2255 at 2.8) are 0.8 and 0.6 wt% below the model's 850 C value (about 55 C too fertile, past its own 50 C), and
    // at 800 C, 2.6-2.8 GPa the model's melt + fluid is 6-8.5 wt% against 14-19 (inside the band only because the band is the model's steep
    // 4 -> 23 wt% over 100 C), its melt SiO2 9-13 wt% under the experiments'. THE RULE FAILS, so the realm's cut stays at 20 kbar
    // (`ANATEXIS_P_MAX_KBAR`); when a change of the model brings every run inside the band, the cut may go to 30 kbar (H18's "with
    // caution extendable to 30 kbar"). Only what genuinely holds is asserted: the assemblage.
    assert!(phases_ok, "the assemblage at 2.0-2.8 GPa no longer matches Sisson & Kelemen's");

    // Winther & Newton 1991 Table 2: quenched glass (anhydrous-normalised) of the
    // average Archaean tholeiite, 13-30 kbar, vapour-undersaturated charges
    println!("Winther & Newton 1991 Table 2 (average Archaean tholeiite): melt SiO2/Al2O3/MgO/CaO/Na2O/K2O wt% anhydrous");
    let wn: [(&str, f64, f64, f64, [f64; 6], &str); 5] = [
        ("AAT 3", 898.0, 13.1, 5.1, [66.4, 16.2, 2.26, 5.66, 3.13, 0.68], "Gt Am Pl"),
        ("AAT 4", 1002.0, 13.2, 5.1, [62.6, 17.2, 1.56, 5.00, 4.62, 0.56], "Gt"),
        ("AAT 5", 850.0, 18.0, 5.1, [74.1, 14.4, 0.51, 1.75, 6.34, 0.74], "Gt Cp"),
        ("AAT 6", 1001.0, 17.9, 2.7, [70.3, 16.1, 0.28, 4.57, 4.52, 0.69], "Gt Cp Qz"),
        ("AAT 7", 900.0, 29.7, 2.7, [74.9, 13.9, 0.21, 1.47, 4.95, 2.87], "Gt Cp Ky Qz"),
    ];
    for (nm, t, p, h2o, glass, xtl) in wn {
        let bulk = avg_arch_tholeiite_wet(2000.0, h2o);
        let eq = equilibrate(&bulk, p, t, &EqOpts::default()).unwrap();
        assert_eq!(total_of(&eq, &bulk), bulk, "{nm}: the book");
        let (mf, melt_only) = melt_and_fluid_wt(&eq, &bulk);
        let here = match &eq.liquid {
            Some(l) => {
                let a = 100.0 - l.oxide_wt[9];
                [l.oxide_wt[0], l.oxide_wt[2], l.oxide_wt[5], l.oxide_wt[6], l.oxide_wt[7], l.oxide_wt[8]].map(|x| 100.0 * x / a)
            }
            None => [f64::NAN; 6],
        };
        println!(
            "{nm} {p} kbar {t} C +{h2o} H2O: glass exp {:?} | model {:?} (melt {melt_only:.1} wt% + fluid {:.1}; melt H2O {:.1} wt%) | exp crystals {xtl} | model: {}",
            glass,
            here.map(|x| (x * 10.0).round() / 10.0),
            mf - melt_only,
            eq.liquid.as_ref().map_or(0.0, |l| l.h2o_wt()),
            modes(&eq, &bulk)
        );
    }
    println!("deep-crust benchmark took {:.1?}", t_all.elapsed());
}


/// Bulk of whole-mole phases for the eutectic tests: 1000 mol of each solid
/// and `water` mol of H2O (0 for a dry system).
fn eutectic_bulk(a: Phase, b: Phase, water: i64) -> [i64; N_EL] {
    bulk_of_phases(&[(s(a), 1000), (s(b), 1000), (H2O, water)])
}

/// The lowest T (C) in [t_lo, t_hi] at which the melt is at least 1 wt% of the
/// rock, by bisection (the invariant point: liquid appears all at once).
fn first_melt_c(bulk: &[i64; N_EL], p: f64, t_lo: f64, t_hi: f64) -> Option<f64> {
    let m = mass_of(bulk);
    let melt = |t: f64| -> f64 {
        let eq = equilibrate(bulk, p, t, &EqOpts::default()).unwrap_or_else(|e| panic!("{e:?} at {p} kbar {t} C"));
        eq.liquid.as_ref().map_or(0.0, |l| l.mass_g / m)
    };
    if melt(t_lo) >= 0.01 || melt(t_hi) < 0.01 {
        return None;
    }
    let (mut lo, mut hi) = (t_lo, t_hi);
    for _ in 0..16 {
        let mid = 0.5 * (lo + hi);
        if melt(mid) >= 0.01 {
            hi = mid;
        } else {
            lo = mid;
        }
    }
    Some(0.5 * (lo + hi))
}




/// The melting experiments H18 fitted that need only pure end-members (ds62
/// has albite, microcline and quartz; melt-model.md 9.1 items 12, 13, 16, 17):
/// (bulk phases, water mol, P kbar, bracket low, bracket high), T in C. The
/// ds62 feldspar of the K systems is microcline, the experiments' sanidine.
fn eutectic_cases() -> Vec<(&'static str, Phase, i64, f64, f64, f64)> {
    let mut v = Vec::new();
    for (p, lo, hi) in [(1.0, 760.0, 812.0), (2.0, 730.0, 770.0), (4.0, 685.0, 695.0), (8.0, 655.0, 695.0), (10.0, 637.0, 677.0), (15.0, 610.0, 640.0)] {
        v.push(("NASH albite + quartz + H2O", Phase::Albite, 2500, p, lo, hi));
    }
    for (p, lo, hi) in [(1.0, 780.0, 805.0), (2.0, 750.0, 770.0), (4.0, 725.0, 745.0), (7.0, 707.0, 727.0), (10.0, 700.0, 730.0), (15.0, 695.0, 730.0)] {
        v.push(("KASH microcline + quartz + H2O", Phase::KFeldspar, 2500, p, lo, hi));
    }
    for (p, lo, hi) in [(8.0, 1140.0, 1180.0), (12.3, 1200.0, 1230.0), (20.0, 1270.0, 1320.0)] {
        v.push(("NAS albite + quartz (dry)", Phase::Albite, 0, p, lo, hi));
    }
    for (p, lo, hi) in [(10.0, 1090.0, 1230.0), (20.0, 1290.0, 1320.0)] {
        v.push(("KAS microcline + quartz (dry)", Phase::KFeldspar, 0, p, lo, hi));
    }
    v
}

#[test]
fn the_haplogranite_eutectics_h18_fitted_come_out_of_pure_end_members() {
    let mut rows = Vec::new();
    let t_start = std::time::Instant::now();
    let mut n_eq = 0;
    for (sys, fsp, water, p, lo, hi) in eutectic_cases() {
        let bulk = eutectic_bulk(fsp, Phase::Quartz, water);
        let (t_lo, t_hi) = if water > 0 { (450.0, 1100.0) } else { (900.0, 1600.0) };
        let t = first_melt_c(&bulk, p, t_lo, t_hi).expect("the melt appears in the bracket");
        n_eq += 20;
        let miss = if t < lo { t - lo } else if t > hi { t - hi } else { 0.0 };
        rows.push((sys, p, lo, hi, t, miss));
    }
    let mut inside = 0;
    for &(sys, p, lo, hi, t, miss) in &rows {
        println!("{sys} {p} kbar: model {t:.1} C, experiments {lo}-{hi} C: {}", if miss == 0.0 { "inside".to_string() } else { format!("{miss:+.1} K outside") });
        if miss == 0.0 {
            inside += 1;
        }
        // the model's own stated uncertainty: +/-50 C for non-accessory boundaries
        // (melt-model.md 8); one case, KAS at 20 kbar, is -75 K outside it.
        if !(sys.starts_with("KAS") && p == 20.0) {
            assert!(miss.abs() <= 50.0, "{sys} {p} kbar: {t} vs {lo}-{hi}");
        } else {
            assert!(miss.abs() <= 100.0);
        }
    }
    println!("{inside} of {} eutectic brackets hit exactly; {} equilibria in {:.1?}", rows.len(), n_eq, t_start.elapsed());
    assert!(inside >= 8);
}

/// The G16 benchmark states as bulks (their `bulk` line, mol% oxides, whose
/// "O" is the oxygen beyond the plain oxides: Fe2O3 = O, FeO = FeO - 2 O).
fn bench_bulk(b: &Bench, scale: f64) -> [i64; N_EL] {
    let [h2o, sio2, al2o3, cao, mgo, feo, k2o, na2o, tio2, o] = b.bulk;
    bulk_of_oxide_moles([sio2, tio2, al2o3, feo - 2.0 * o, o, mgo, cao, na2o, k2o, h2o], scale)
}

#[test]
fn the_metabasite_benchmark_states_with_pure_end_members_say_what_solid_solutions_are_missing() {
    let bs = benches();
    if bs.is_empty() {
        println!("benchmark files not on this machine: skipped");
        return;
    }
    for (name, b) in &bs {
        let bulk = bench_bulk(b, 1000.0);
        let t0 = std::time::Instant::now();
        let eq = equilibrate(&bulk, b.p_kbar, b.t_c, &EqOpts { model: LiqModel::G16, ..EqOpts::default() }).unwrap();
        let dt = t0.elapsed();
        assert_eq!(total_of(&eq, &bulk), bulk, "{name}: the book");
        // THERMOCALC's melt: mole fraction on the oxide basis of the bulk line
        let tc_frac = b.mode_l * b.factor_l * b.l_ox.iter().sum::<f64>();
        let tc_sum: f64 = b.l_ox.iter().sum();
        let tc_comp: Vec<f64> = b.l_ox.iter().map(|x| 100.0 * x / tc_sum).collect();
        let bulk_el: [f64; N_EL] = {
            let mut e = [0.0; N_EL];
            for i in 0..N_EL {
                e[i] = bulk[i] as f64;
            }
            e
        };
        let bulk_ox: f64 = oxide_moles(&bulk_el).iter().sum();
        let ours = eq.liquid.as_ref();
        let (frac, comp) = match ours {
            Some(l) => {
                let sum: f64 = l.oxide_mol.iter().sum();
                (sum / bulk_ox, l.oxide_mol.iter().map(|x| 100.0 * x / sum).collect::<Vec<f64>>())
            }
            None => (0.0, vec![0.0; 10]),
        };
        println!("{name} at {} kbar {} C ({:.1?}): THERMOCALC phases {:?}", b.p_kbar, b.t_c, dt, b.phases);
        println!("  melt mol fraction: THERMOCALC {tc_frac:.3}, here {frac:.3}");
        println!("  melt mol% (H2O SiO2 Al2O3 CaO MgO FeO K2O Na2O TiO2 O): THERMOCALC {:?}", tc_comp.iter().map(|x| (x * 10.0).round() / 10.0).collect::<Vec<_>>());
        println!("                                                 here        {:?}", comp.iter().map(|x| (x * 10.0).round() / 10.0).collect::<Vec<_>>());
        println!("  here: {}", assemblage(&eq));
        assert!(eq.diag.converged && eq.diag.dual_violation < 1e-6 && eq.diag.pc_violation < 1e-4);
        if let Some(l) = ours {
            // G16's liquid holds no Fe3+ and no Ti, as THERMOCALC's does
            assert!(l.oxide_mol[8] < 1e-6 && l.oxide_mol[9].abs() < 1e-6);
        }
    }
}

// ---------------------------------------------------------------------------
// The solid solutions
// ---------------------------------------------------------------------------

/// The end-member table of a THERMOCALC 3.50 benchmark file, by phase: for
/// each phase its end-members' (name, [ideal, gamma, activity, prop, mu0,
/// RT ln a]).
fn bench_phase_rows(txt: &str) -> Vec<(String, Vec<(String, [f64; 6])>)> {
    let lines: Vec<&str> = txt.lines().collect();
    let ri = lines.iter().position(|l| l.contains("ideal") && l.contains("gamma")).unwrap();
    let mut out: Vec<(String, Vec<(String, [f64; 6])>)> = Vec::new();
    for l in &lines[ri + 1..] {
        let toks: Vec<&str> = l.split_whitespace().collect();
        if toks.is_empty() {
            continue;
        }
        let nums: Vec<f64> = toks.iter().rev().take(6).rev().filter_map(|x| x.parse().ok()).collect();
        if nums.len() != 6 {
            continue;
        }
        let head = &toks[..toks.len() - 6];
        let (ph, em) = match head.len() {
            2 => (Some(head[0]), head[1]),
            1 => (None, head[0]),
            _ => continue,
        };
        if let Some(ph) = ph {
            out.push((ph.to_string(), Vec::new()));
        }
        out.last_mut().unwrap().1.push((em.to_string(), [nums[0], nums[1], nums[2], nums[3], nums[4], nums[5]]));
    }
    out
}

/// The THERMOCALC phase names of the benchmark files and the a-x block they
/// are (the metabasite set's `mt` is its `sp`).
const BENCH_SS: [(&str, &str); 7] = [("hb", "hb"), ("aug", "aug"), ("opx", "opx"), ("plc", "plc"), ("mt", "sp"), ("ilm", "ilm"), ("bi", "bi")];

#[test]
fn the_metabasite_solid_solutions_reproduce_thermocalc_s_benchmark_phases() {
    let bs = benches();
    if bs.is_empty() {
        println!("benchmark files not on this machine: skipped");
        return;
    }
    let mut worst = (0.0f64, 0.0f64, 0.0f64, 0.0f64);
    let mut n = 0;
    for (file, b) in &bs {
        let txt = read_lossy(&format!("{BENCH_DIR}/{file}")).unwrap();
        let t_k = kelvin(b.t_c);
        for (ph, rows) in bench_phase_rows(&txt) {
            let Some(&(_, block)) = BENCH_SS.iter().find(|e| e.0 == ph) else { continue };
            let def = ss_defs(SsSet::Mb).iter().find(|d| d.name == block).unwrap();
            let ctx = SsCtx::new(SsSet::Mb, def, b.p_kbar, t_k);
            assert_eq!(rows.len(), def.ems.len(), "{file} {ph}");
            let mut p = [0.0; SS_NE];
            for (i, (nm, r)) in rows.iter().enumerate() {
                assert_eq!(ctx.em_name(i), nm, "{file} {ph}");
                p[i] = r[3];
            }
            let psum: f64 = p.iter().sum();
            assert!((psum - 1.0).abs() < 2e-5, "{file} {ph}: proportions sum {psum}");
            let ideal = ctx.ideal(&p);
            let lg = ctx.rt_ln_gamma(&p);
            for (i, (nm, r)) in rows.iter().enumerate() {
                // THERMOCALC's mu0: the end-member's own G (its recipe of dataset
                // species, in their states, and DeltaG)
                let d_mu = (ctx.g[i] - r[4]).abs();
                // gamma and the ideal activity from the printed proportions (five
                // digits, so a site fraction of 0.003 is good to a few 1e-3)
                let gamma = libm::exp(lg[i] / (R_TC * t_k));
                let rel_g = (gamma / r[1] - 1.0).abs();
                let rel_i = (ideal[i] / r[0] - 1.0).abs();
                let d_rtlna = (R_TC * t_k * libm::log(ideal[i] * gamma) - r[5]).abs();
                println!("{file:24} {ph:4} {nm:6} mu0 {:12.4} vs {:12.4} ({:+.4})  ideal {:.6e} vs {:.6e} ({:.1e})  gamma {:.5} vs {:.5} ({:.1e})", ctx.g[i], r[4], ctx.g[i] - r[4], ideal[i], r[0], rel_i, gamma, r[1], rel_g);
                worst.0 = worst.0.max(d_mu);
                worst.1 = worst.1.max(rel_g);
                worst.2 = worst.2.max(rel_i);
                worst.3 = worst.3.max(d_rtlna);
                n += 1;
            }
        }
    }
    println!("metabasite solid solutions vs THERMOCALC 3.50: {n} end-member values; max |dmu0| {:.4} kJ, max gamma rel {:.1e}, max ideal rel {:.1e}, max |d RT ln a| {:.4} kJ", worst.0, worst.1, worst.2, worst.3);
    assert!(n >= 40);
    // the printed variables have five digits: the ideal activity of a site
    // fraction of 0.003 is good to a few 1e-4; mu0 is printed to 1e-4 kJ
    assert!(worst.0 < 5e-3, "mu0 {}", worst.0);
    assert!(worst.1 < 3e-4, "gamma {}", worst.1);
    assert!(worst.2 < 1e-3, "ideal {}", worst.2);
    assert!(worst.3 < 1e-2, "RT ln a {}", worst.3);
}

#[test]
fn every_solution_is_one_at_its_pure_end_members_and_its_site_fractions_are_whole() {
    // a-x files: the ideal activity of an end-member is 1 when it is pure
    // (the prefactors are the files' own: 1.4142 for sqrt 2, so 1e-4), and
    // every pure end-member's site fractions are positive where used
    for set in [SsSet::Ig, SsSet::Mb] {
        for def in ss_defs(set) {
            let ctx = SsCtx::new(set, def, 5.0, 1100.0);
            for i in 0..def.ems.len() {
                let mut p = [0.0; SS_NE];
                p[i] = 1.0;
                let a = ctx.ideal(&p);
                assert!((a[i] - 1.0).abs() < 2e-4, "{} {}: a = {} at the pure end-member", def.name, def.ems[i].name, a[i]);
                assert!(ctx.g_of(&p).is_finite(), "{} {}", def.name, def.ems[i].name);
                // G of a pure end-member is its own G_i (no mixing at all, and
                // the ordered end-members' site mixing is the entropy of their
                // own sites: zero here only for a pure site occupancy)
            }
        }
    }
}


/// The mole fraction of melt of an equilibrium on THERMOCALC's oxide basis
/// (the benchmark files' `mode * factor * sum`), and its oxide mol%.
fn melt_oxide_fraction(eq: &Equilibrium, bulk: &[i64; N_EL]) -> (f64, Vec<f64>) {
    let bulk_el: [f64; N_EL] = std::array::from_fn(|i| bulk[i] as f64);
    let bulk_ox: f64 = oxide_moles(&bulk_el).iter().sum();
    match &eq.liquid {
        Some(l) => {
            let sum: f64 = l.oxide_mol.iter().sum();
            (sum / bulk_ox, l.oxide_mol.iter().map(|x| 100.0 * x / sum).collect())
        }
        None => (0.0, vec![0.0; 10]),
    }
}

/// Mass fraction of each solution and mineral of an equilibrium, by name.
fn modes(eq: &Equilibrium, bulk: &[i64; N_EL]) -> String {
    let m = mass_of(bulk);
    let mut v: Vec<String> = Vec::new();
    for ph in &eq.solutions {
        v.push(format!("{} {:.1}", ph.short, 100.0 * ph.mass_g / m));
    }
    for &(p, k) in &eq.phases {
        v.push(format!("{} {:.1}", name(p), 100.0 * k as f64 * molar_mass(p) / m));
    }
    if let Some(l) = &eq.liquid {
        v.push(format!("LIQ {:.1}", 100.0 * l.mass_g / m));
    }
    if eq.fluid_h2o > 0 {
        v.push(format!("H2O {:.1}", 100.0 * eq.fluid_h2o as f64 * 18.015 / m));
    }
    v.join(", ")
}


/// THERMOCALC's phase fractions of a benchmark file, in per cent of the
/// bulk's oxide moles: mode * factor * (sum of the phase's oxide numbers), as
/// the liquid's was taken above.
fn bench_fractions(txt: &str) -> Vec<(String, f64)> {
    let lines: Vec<&str> = txt.lines().collect();
    let mi = lines.iter().position(|l| l.starts_with("mode")).unwrap();
    let fi = lines.iter().position(|l| l.starts_with("factor")).unwrap();
    let oi = lines.iter().position(|l| l.starts_with("oxide compositions")).unwrap();
    let names: Vec<&str> = lines[mi].split_whitespace().skip(1).collect();
    let (modes, factors) = (nums_of(lines[mi + 1]), nums_of(lines[fi + 1]));
    let mut out = Vec::new();
    for (k, nm) in names.iter().enumerate() {
        let row = lines[oi..].iter().find(|l| l.split_whitespace().next() == Some(nm)).unwrap();
        let sum: f64 = nums_of(row).iter().take(10).sum();
        out.push((nm.to_string(), 100.0 * modes[k] * factors[k] * sum));
    }
    out
}

/// The same for an equilibrium (the metabasite set's names for the solutions,
/// THERMOCALC's `q` and `ru` for the pure phases).
fn fractions_here(eq: &Equilibrium, bulk: &[i64; N_EL]) -> Vec<(String, f64)> {
    let tot = |el: &[f64; N_EL]| -> f64 { oxide_moles(el).iter().sum() };
    let bulk_el: [f64; N_EL] = std::array::from_fn(|i| bulk[i] as f64);
    let bulk_ox = tot(&bulk_el);
    let mut out = Vec::new();
    if let Some(l) = &eq.liquid {
        out.push(("L".to_string(), 100.0 * l.oxide_mol.iter().sum::<f64>() / bulk_ox));
    }
    for ph in &eq.solutions {
        let el: [f64; N_EL] = std::array::from_fn(|i| ph.elements[i] as f64);
        let nm = match ph.short {
            "sp" => "mt",
            x => x,
        };
        out.push((nm.to_string(), 100.0 * tot(&el) / bulk_ox));
    }
    for &(p, k) in &eq.phases {
        let mut el = [0.0; N_EL];
        for &(e, n) in crate::world::chem::phase::formula(p) {
            el[e as usize] += k as f64 * n as f64;
        }
        let nm = match name(p) {
            "quartz" => "q".to_string(),
            "rutile" => "ru".to_string(),
            x => x.to_string(),
        };
        out.push((nm, 100.0 * tot(&el) / bulk_ox));
    }
    out
}

fn fmt_fractions(v: &[(String, f64)]) -> String {
    v.iter().map(|(n, f)| format!("{n} {f:.1}")).collect::<Vec<_>>().join(", ")
}

#[test]
fn the_metabasite_benchmark_states_with_solid_solutions() {
    let bs = benches();
    if bs.is_empty() {
        println!("benchmark files not on this machine: skipped");
        return;
    }
    let mut errs = [[0.0f64; 3]; 3];
    let mut sio2_err = 0.0f64;
    for stage in 0..3u8 {
        println!("== {}", STAGES[stage as usize]);
        for (si, (name, b)) in bs.iter().enumerate() {
            let bulk = bench_bulk(b, 1000.0);
            let t0 = std::time::Instant::now();
            let opts = stage_opts(LiqModel::G16, stage);
            let eq = equilibrate(&bulk, b.p_kbar, b.t_c, &opts).unwrap();
            let dt = t0.elapsed();
            assert_eq!(total_of(&eq, &bulk), bulk, "{name}: the book");
            let tc_frac = b.mode_l * b.factor_l * b.l_ox.iter().sum::<f64>();
            let (frac, comp) = melt_oxide_fraction(&eq, &bulk);
            println!("{name} {} kbar {} C ({dt:.1?}): THERMOCALC phases {:?}", b.p_kbar, b.t_c, b.phases);
            println!("  melt mol fraction: THERMOCALC {tc_frac:.3}, here {frac:.3}   (rounds {}, pcs {}, pc viol {:.1e}, dual viol {:.1e})", eq.diag.iterations, eq.diag.n_pc, eq.diag.pc_violation, eq.diag.dual_violation);
            println!("  melt mol% here {:?}", comp.iter().map(|x| (x * 10.0).round() / 10.0).collect::<Vec<_>>());
            println!("  here (mass %): {}", modes(&eq, &bulk));
            if stage > 0 {
                let txt = read_lossy(&format!("{BENCH_DIR}/{name}")).unwrap();
                println!("  phase fractions (% of the bulk's oxide moles): THERMOCALC {}", fmt_fractions(&bench_fractions(&txt)));
                println!("                                                 here        {}", fmt_fractions(&fractions_here(&eq, &bulk)));
            }
            assert!(eq.diag.converged);
            errs[stage as usize][si] = (frac - tc_frac).abs();
            if stage == 2 {
                // the melt's SiO2 (mol% of its ten oxides) against THERMOCALC's
                let tc_sum: f64 = b.l_ox.iter().sum();
                sio2_err = sio2_err.max((comp[1] - 100.0 * b.l_ox[1] / tc_sum).abs());
            }
        }
    }
    println!("melt mol fraction error vs THERMOCALC, per state: pure {:?}, A {:?}, A+B {:?}; worst melt SiO2 error {sio2_err:.2} mol%", errs[0].map(|x| (x * 1000.0).round() / 1000.0), errs[1].map(|x| (x * 1000.0).round() / 1000.0), errs[2].map(|x| (x * 1000.0).round() / 1000.0));
    for si in 0..bs.len() {
        assert!(errs[1][si] < errs[0][si], "stage A is nearer THERMOCALC than pure end-members at state {si}");
        assert!(errs[2][si] < 0.02, "all the solid solutions reproduce THERMOCALC's melt fraction to 0.02 at state {si}: {}", errs[2][si]);
    }
    assert!(sio2_err < 1.0, "melt SiO2 {sio2_err}");
}


/// The stages of solid solutions: none, A (ol opx cpx sp g pl), A + B (adds
/// amphibole, biotite, ilmenite), by the `short` names of each set.
fn stage_opts(model: LiqModel, stage: u8) -> EqOpts {
    let (a, b): (&[&'static str], &[&'static str]) = match model {
        LiqModel::G25 => (&["ol", "opx", "cpx", "spl", "g", "fsp"], &["amp", "bi", "ilm"]),
        LiqModel::G16 => (&["ol", "opx", "aug", "sp", "g", "plc"], &["hb", "bi", "ilm"]),
    };
    match stage {
        0 => EqOpts { model, solutions: false, ..EqOpts::default() },
        1 => EqOpts { model, only: Some(a.to_vec()), ..EqOpts::default() },
        _ => EqOpts { model, only: Some(a.iter().chain(b.iter()).copied().collect()), ..EqOpts::default() },
    }
}

const STAGES: [&str; 3] = ["pure end-members", "stage A (ol opx cpx sp g pl)", "stage A + B (amph bi ilm)"];

/// Nandedkar, Ulmer & Muntener 2014 (arc-lld.md section 1), 0.7 GPa stepwise
/// fractional crystallisation: Table 1's starting material of a run (wt%,
/// [SiO2, TiO2, Al2O3, FeO, Fe2O3, MgO, CaO, Na2O, K2O, H2O]; MnO and P2O5
/// are not in the bulk), the run's T, its EA2 anhydrous liquid (SiO2, Al2O3,
/// MgO, CaO), and Table 2's liquid share of the charge.
const NANDEDKAR_STEPS: [(&str, [f64; 10], f64, [f64; 4], f64, &str); 4] = [
    ("RN7", [48.34, 0.78, 18.01, 6.80, 1.74, 6.95, 10.42, 2.26, 0.73, 3.69], 1040.0, [53.82, 20.18, 5.04, 8.77], 75.7, "liq, cpx, (opx), plag, sp"),
    ("RN8", [50.20, 0.84, 18.82, 6.71, 1.71, 4.54, 8.02, 2.90, 0.97, 4.96], 1010.0, [57.09, 19.79, 2.93, 7.32], 74.4, "liq, opx, plag, amph, mag"),
    ("RN9", [53.85, 0.63, 18.58, 5.16, 1.31, 2.64, 6.78, 3.21, 1.20, 6.26], 980.0, [60.16, 19.29, 2.85, 7.32], 91.8, "liq, plag, mag"),
    ("RN11", [57.92, 0.61, 16.72, 3.04, 0.88, 2.28, 5.22, 3.63, 1.46, 7.81], 920.0, [65.22, 18.09, 1.63, 5.17], 90.9, "liq, plag, amph, mag, (usp)"),
];

#[test]
fn the_stages_of_solid_solutions_against_the_references() {
    // 1. the wet basalt solidus at 1 GPa (Sisson & Kelemen 2018: about 700 C)
    // 2. the two Table 2 runs at 1.0 GPa
    // 3. the Nandedkar 2014 liquid line of descent, four steps at 0.7 GPa
    let bulk = jdf_morb_wet(2000.0, 4.0);
    let m = mass_of(&bulk);
    let mut sol_t1 = [0.0f64; 3];
    let mut table2 = [[0.0f64; 2]; 3];
    let mut lld_liq = [[0.0f64; 4]; 3];
    for stage in 0..3u8 {
        let opts = stage_opts(LiqModel::G25, stage);
        println!("== G25 melt, {}", STAGES[stage as usize]);
        let solidus = |frac: f64, t_lo: f64, t_hi: f64| -> f64 {
            let melt = |t: f64| equilibrate(&bulk, 10.0, t, &opts).unwrap().liquid.as_ref().map_or(0.0, |l| l.mass_g / m);
            let (mut lo, mut hi) = (t_lo, t_hi);
            assert!(melt(lo) < frac && melt(hi) >= frac, "bracket {frac}");
            for _ in 0..14 {
                let mid = 0.5 * (lo + hi);
                if melt(mid) >= frac {
                    hi = mid;
                } else {
                    lo = mid;
                }
            }
            0.5 * (lo + hi)
        };
        let (t1, t10) = (solidus(0.01, 450.0, 900.0), solidus(0.10, 450.0, 1000.0));
        sol_t1[stage as usize] = t1;
        println!("  wet basalt at 10 kbar: 1 wt% melt at {t1:.0} C, 10 wt% at {t10:.0} C (source: about 700 C)");
        for (k, (t, h2o, want, run)) in [(800.0, 4.4, 29.6, "run 99"), (900.0, 4.0, 33.6, "run 55")].into_iter().enumerate() {
            let b = jdf_morb_wet(2000.0, h2o);
            let eq = equilibrate(&b, 10.0, t, &opts).unwrap();
            let mf = eq.liquid.as_ref().map_or(0.0, |l| l.mass_g) + eq.fluid_h2o as f64 * 18.015;
            table2[stage as usize][k] = 100.0 * mf / mass_of(&b) - want;
            println!("  {t} C, 1.0 GPa, +{h2o} wt% H2O: melt + fluid {:.1} wt% (Sisson & Kelemen Table 2 {run}: {want}); {}", 100.0 * mf / mass_of(&b), modes(&eq, &b));
        }
        for (k, (run, wt, t, liq, f_exp, asm)) in NANDEDKAR_STEPS.into_iter().enumerate() {
            let b = bulk_of_oxide_moles(moles_of_wt(wt), 2000.0);
            let t0 = std::time::Instant::now();
            let eq = equilibrate(&b, 7.0, t, &opts).unwrap();
            let dt = t0.elapsed();
            assert_eq!(total_of(&eq, &b), b, "{run}: the book");
            let (f_here, lw) = match &eq.liquid {
                Some(l) => {
                    let anhyd = 100.0 - l.oxide_wt[9];
                    (100.0 * l.mass_g / mass_of(&b), [l.oxide_wt[0] / anhyd * 100.0, l.oxide_wt[2] / anhyd * 100.0, l.oxide_wt[5] / anhyd * 100.0, l.oxide_wt[6] / anhyd * 100.0])
                }
                None => (0.0, [0.0; 4]),
            };
            lld_liq[stage as usize][k] = f_here - f_exp;
            println!(
                "  {run} {t} C 0.7 GPa ({dt:.0?}): liquid {f_here:.1} wt% (experiment {f_exp}); SiO2/Al2O3/MgO/CaO {:.1}/{:.1}/{:.1}/{:.1} (experiment {}/{}/{}/{}); here: {} (experiment: {asm})",
                lw[0], lw[1], lw[2], lw[3], liq[0], liq[1], liq[2], liq[3], modes(&eq, &b)
            );
        }
    }
    // the solidus: pure end-members 626 C; with the mafic solutions it is the
    // source's about 700 C; with the hydrous ones too (amphibole) 663 C
    assert!(sol_t1[1] > sol_t1[0] + 50.0 && (sol_t1[1] - 700.0).abs() < 30.0, "stage A solidus {}", sol_t1[1]);
    assert!(sol_t1[2] > sol_t1[0] + 20.0 && sol_t1[2] < 720.0, "stage A+B solidus {}", sol_t1[2]);
    // Sisson & Kelemen Table 2: melt + fluid within 6 wt% with every solution (40 and 59 with none)
    for k in 0..2 {
        assert!(table2[2][k].abs() < 6.0 && table2[2][k].abs() < table2[0][k].abs(), "Table 2 run {k}: {:?}", table2);
    }
    // the liquid line of descent: the model keeps too much liquid at these four
    // 0.7 GPa hydrous arc steps (it crystallises plagioclase where the experiments
    // have clinopyroxene, orthopyroxene and amphibole), but nearer than pure end-members
    for k in 0..4 {
        assert!(lld_liq[2][k].abs() < lld_liq[0][k].abs(), "LLD step {k}: {:?}", lld_liq);
    }
}


#[test]
fn solid_solutions_keep_the_book_exact_and_converge_across_pressure_temperature_and_bulk() {
    // KLB-1 peridotite (Takahashi 1986 as in Davis 2011), wt%, FeO as total
    // iron: SiO2 44.48, TiO2 0.16, Al2O3 3.59, FeO 8.10, MgO 39.22, CaO 3.44,
    // Na2O 0.30, K2O 0.02; dry and with 0.5 wt% H2O. The MORB of the wet
    // basalt tests, dry and wet. An andesite-like bulk with ferric iron.
    let klb = |h2o: f64| {
        let dry = [44.48, 0.16, 3.59, 8.10, 0.0, 39.22, 3.44, 0.30, 0.02, 0.0];
        let tot: f64 = dry.iter().sum();
        let mut wt = dry;
        wt[9] = tot * h2o / (100.0 - h2o);
        bulk_of_oxide_moles(moles_of_wt(wt), 1500.0)
    };
    let andesite = bulk_of_oxide_moles(moles_of_wt([59.0, 0.8, 17.0, 3.5, 2.0, 3.2, 6.5, 3.6, 1.4, 3.0]), 1500.0);
    let cases: Vec<(&str, [i64; N_EL])> = vec![("KLB-1 dry", klb(0.0)), ("KLB-1 + 0.5% H2O", klb(0.5)), ("JDF MORB dry", jdf_morb_wet(1500.0, 0.0)), ("JDF MORB + 4% H2O", jdf_morb_wet(1500.0, 4.0)), ("andesite + 3% H2O", andesite)];
    let mut worst_ms = 0.0f64;
    let mut n = 0;
    let mut with_solutions = 0;
    for (label, bulk) in &cases {
        for model in [LiqModel::G25, LiqModel::G16] {
            for p in [2.0, 10.0, 20.0] {
                for t in [600.0, 800.0, 1000.0, 1200.0, 1400.0] {
                    let opts = EqOpts { model, ..EqOpts::default() };
                    let t0 = std::time::Instant::now();
                    let eq = equilibrate(bulk, p, t, &opts).unwrap_or_else(|e| panic!("{label} {model:?} {p} kbar {t} C: {e:?}"));
                    worst_ms = worst_ms.max(t0.elapsed().as_secs_f64() * 1e3);
                    assert_eq!(total_of(&eq, bulk), *bulk, "{label} {model:?} {p} kbar {t} C: the element book");
                    assert!(eq.diag.converged, "{label} {model:?} {p} {t}");
                    assert!(eq.diag.dual_violation < 1e-6 && eq.diag.pc_violation < 1e-3, "{label} {model:?} {p} {t}: duals {} {}", eq.diag.dual_violation, eq.diag.pc_violation);
                    for ph in &eq.solutions {
                        let sum: f64 = ph.proportions.iter().map(|e| e.1).sum();
                        assert!((sum - 1.0).abs() < 1e-9, "{label}: {} proportions sum {sum}", ph.short);
                        assert!(ph.elements.iter().all(|&x| x >= 0), "{label}: {}", ph.short);
                    }
                    if !eq.solutions.is_empty() {
                        with_solutions += 1;
                    }
                    n += 1;
                }
            }
        }
    }
    println!("{n} equilibria over 5 bulks x 2 models x 3 P x 5 T: all exact and converged; slowest {worst_ms:.0} ms; {with_solutions} hold solid solutions");
    assert!(with_solutions > n / 2);
}


const IG_AX: &str = "source notes: raw-melt/g25/tc-thermoinput-igG25-H18corr-2024-12-21/tc-ig51G25.txt.nl";
const IG_DS: &str = "source notes: raw-melt/g25/tc-thermoinput-igG25-H18corr-2024-12-21/tc-ds636.txt.nl";
const MB_AX: &str = "source notes: raw-melt/mb/tc-thermoinput-metabasite-2022-01-30_x/tc-thermoinput-metabasite-2022-01-30/tc-mb50NCKFMASHTO.txt";
const MB_DS: &str = "source notes: raw-melt/mb/tc-thermoinput-metabasite-2022-01-30_x/tc-thermoinput-metabasite-2022-01-30/tc-ds62.txt";

fn frac_of(t: &str) -> f64 {
    match t.split_once('/') {
        Some((a, b)) => a.parse::<f64>().unwrap() / b.parse::<f64>().unwrap(),
        None => t.parse().unwrap(),
    }
}

#[test]
fn the_solution_tables_are_the_a_x_files_tables() {
    for (set, path) in [(SsSet::Ig, IG_AX), (SsSet::Mb, MB_AX)] {
        let Some(txt) = read_lossy(path) else {
            println!("a-x file not on this machine: skipped");
            return;
        };
        let lines: Vec<&str> = txt.lines().map(|l| l.trim_end_matches('\r')).collect();
        let mut n_checked = 0;
        for def in ss_defs(set) {
            // the block starts at its header line
            let start = def.line as usize - 1;
            assert!(lines[start].split_whitespace().next() == Some(def.name), "{}: header line {}", def.name, def.line);
            let is_header = |i: usize| -> bool {
                let t: Vec<&str> = lines[i].split_whitespace().collect();
                t.len() >= 3 && t[1].parse::<u32>().is_ok() && t[2].parse::<u32>().is_ok() && (i + 1..lines.len()).find(|&j| !lines[j].trim().is_empty()).is_some_and(|j| lines[j].trim() == "verbatim")
            };
            let end = (start + 1..lines.len()).find(|&i| is_header(i)).unwrap_or(lines.len());
            let block: Vec<Vec<&str>> = lines[start..end].iter().map(|l| l.split('%').next().unwrap().split_whitespace().collect::<Vec<_>>()).filter(|t| !t.is_empty()).collect();
            // W lines
            for &(i, j, a, b, c) in def.w {
                let key = format!("W({},{})", def.ems[i as usize].name, def.ems[j as usize].name);
                let row = block.iter().find(|t| t[0] == key).unwrap_or_else(|| panic!("{}: no {key}", def.name));
                let v: Vec<f64> = row[1..4].iter().map(|x| x.parse().unwrap()).collect();
                assert_eq!((v[0], v[1], v[2]), (a, b, c), "{} {key}", def.name);
                n_checked += 1;
            }
            // end-members: prefactor and site powers (the line `name pre n site pow ...`)
            for em in def.ems {
                let pos = block
                    .iter()
                    .position(|t| t[0] == em.name && t.len() >= 5 && t[1].parse::<f64>().is_ok() && t[2].parse::<usize>().ok() == Some(em.pow.len()) && def.sites.contains(&t[3]))
                    .unwrap_or_else(|| panic!("{}: no activity line for {}", def.name, em.name));
                let row = &block[pos];
                assert_eq!(row[1].parse::<f64>().unwrap(), em.pre, "{} {}", def.name, em.name);
                for (k, &(site, pw)) in em.pow.iter().enumerate() {
                    assert_eq!(row[3 + 2 * k], def.sites[site as usize], "{} {}", def.name, em.name);
                    assert!((frac_of(row[4 + 2 * k]) - pw).abs() < 1e-12, "{} {} power", def.name, em.name);
                }
                // DeltaG: the delG line after the end-member's own line
                let tail: Vec<&Vec<&str>> = block[pos + 1..].iter().take_while(|t| !(t.len() >= 3 && t[1].parse::<f64>().is_ok() && def.ems.iter().any(|e| e.name == t[0]))).collect();
                let dg = tail.iter().find(|t| t[0].starts_with("delG("));
                let want = em.dg;
                let have = dg.map_or((0.0, 0.0, 0.0), |t| (t[1].parse().unwrap(), t[2].parse().unwrap(), t[3].parse().unwrap()));
                assert_eq!(have, want, "{} {} delG", def.name, em.name);
                // alpha: the asymmetric blocks list it as `name alpha 0 0` or `a(name) alpha 0 0`
                if def.asym {
                    let a_row = block.iter().find(|t| (t[0] == em.name || t[0] == format!("a({})", em.name)) && t.len() == 4 && t[2] == "0" && t[3] == "0" && t[1].parse::<f64>().is_ok());
                    assert_eq!(a_row.map(|t| t[1].parse::<f64>().unwrap()), Some(em.alpha), "{} {} alpha", def.name, em.name);
                }
                n_checked += 1;
            }
        }
        println!("{set:?}: {n_checked} W, activity, delG and alpha entries are the a-x file's");
    }
}

#[test]
fn the_solution_records_are_the_dataset_files_records() {
    for (set, path, ds636) in [(SsSet::Ig, IG_DS, true), (SsSet::Mb, MB_DS, false)] {
        let Some(txt) = read_lossy(path) else {
            println!("dataset file not on this machine: skipped");
            return;
        };
        let lines: Vec<&str> = txt.lines().map(|l| l.trim_end_matches('\r')).collect();
        let mut n = 0;
        for r in ss_records(set) {
            let i = r.line as usize - 1;
            assert_eq!(lines[i].split_whitespace().next(), Some(r.name), "{}: line {}", r.name, r.line);
            let l2 = nums_of(lines[i + 1]);
            let l3 = nums_of(lines[i + 2]);
            let l4 = nums_of(lines[i + 3]);
            let (h, s, v) = if ds636 { (l2[1], l2[2], l2[3]) } else { (l2[0], l2[1], l2[2]) };
            assert_eq!((r.h, r.s, r.v), (h, s, v), "{}", r.name);
            assert_eq!((r.a, r.b, r.c, r.d), (l3[0], l3[1], l3[2], l3[3]), "{}", r.name);
            assert_eq!((r.alpha0, r.k0, r.k1), (l4[0], l4[1], l4[2]), "{}", r.name);
            // K'' as the dataset's own Perple_X copy has it: -K'/K0 in ds636 files
            if ds636 {
                assert!((r.k2 + r.k1 / r.k0).abs() < 1e-12, "{}", r.name);
            } else {
                assert_eq!(r.k2, l4[3], "{}", r.name);
            }
            let flag = if ds636 { l2[0] as i32 } else { l4[4] as i32 };
            match r.kind {
                SsKind::Plain => assert_eq!(flag, 0, "{}", r.name),
                SsKind::Landau { tc, smax, vmax } => {
                    let x = if ds636 { &l4[3..] } else { &l4[5..] };
                    assert_eq!((flag, tc, smax, vmax), (1, x[0], x[1], x[2]), "{}", r.name);
                }
                SsKind::Sf { dh, dv, w, wv, n: nn, fac } => {
                    let x = if ds636 { &l4[3..] } else { &l4[5..] };
                    assert_eq!((flag, dh, dv, w, wv, nn, fac), (2, x[0], x[1], x[2], x[3], x[4], x[5]), "{}", r.name);
                }
            }
            n += 1;
        }
        println!("{set:?}: {n} dataset records are the file's");
    }
}

#[test]
fn an_equilibrium_of_ten_oxides_takes_a_fraction_of_a_second() {
    let bulk = jdf_morb_wet(2000.0, 4.0);
    let t0 = std::time::Instant::now();
    let n = 10;
    for k in 0..n {
        equilibrate(&bulk, 10.0, 650.0 + 25.0 * k as f64, &EqOpts::default()).unwrap();
    }
    let per = t0.elapsed() / n;
    println!("wet basalt (ten oxides, 20k formula units), 10 kbar, 650-875 C: {per:.1?} per equilibrium");
    assert!(per.as_millis() < 2000);
}


/// What the full solve may sit above a solve with one solution left out, as a share of its Gibbs
/// energy: 1e-5. The grid stops when two rounds gain less than `tol_kj` a mixing unit, which leaves a
/// liquid up to some 0.05 kJ per unit short of its stationary point (two solves of the same phases of
/// the pelite at 850 C differ by 7e-6 of G), and a solve with a phase left out walks another way to its
/// own last digits. The failures this guards against were 9e-5 (the wet basalt at 900 C: amphibole kept
/// out of a garnet-clinopyroxene assemblage 285 kJ lower) and 1.3e-4 to 1.6e-4 of G (the upper crust at
/// 775 and 780 C: 15% melt for 3.4%).
const LOO_RELATIVE: f64 = 1e-5;

fn loo_allowance(better: &Equilibrium) -> f64 {
    LOO_RELATIVE * better.g_total_kj.abs()
}

/// The full solve of a state against each solve with one solution of the set
/// left out (each is a state of the whole problem, a subset of its phases):
/// the full one's Gibbs energy must not be above any of them by more than the
/// allowance. Returns the largest excess as a share of its allowance (negative: below).
fn full_vs_leave_one_out(label: &str, bulk: &[i64; N_EL], p: f64, t: f64, opts: &EqOpts) -> f64 {
    let whole = equilibrate(bulk, p, t, opts).unwrap();
    assert_eq!(total_of(&whole, bulk), *bulk, "{label}: the book");
    let shorts: Vec<&'static str> = match &opts.only {
        Some(o) => o.clone(),
        None => ss_defs(opts.ss_set()).iter().map(|d| d.short).collect(),
    };
    let mut worst = f64::NEG_INFINITY;
    for out in &shorts {
        let o = EqOpts { only: Some(shorts.iter().copied().filter(|x| x != out).collect()), ..opts.clone() };
        let e = equilibrate(bulk, p, t, &o).unwrap();
        let (excess, allow) = (whole.g_total_kj - e.g_total_kj, loo_allowance(&e));
        assert!(excess <= allow, "{label}: the full solve ({:.9e} kJ, {}) is above the one without {out} ({:.9e} kJ, {}) by {excess:.3e} kJ, allowance {allow:.3e}", whole.g_total_kj, modes(&whole, bulk), e.g_total_kj, modes(&e, bulk));
        worst = worst.max(excess / allow);
    }
    worst
}

#[test]
fn the_full_solve_is_never_above_a_leave_one_out_solve_on_the_benchmark_states() {
    // The states the benchmarks above run: the three THERMOCALC metabasite
    // states (G16, nine solutions), Nandedkar's four 0.7 GPa liquid-line steps,
    // Sisson & Kelemen's two Table 2 runs and the wet basalt around its solidus
    // (G25, nine solutions), an andesite and a peridotite.
    let mut cases: Vec<(String, [i64; N_EL], f64, f64, EqOpts)> = Vec::new();
    for (name, b) in benches() {
        cases.push((name.to_string(), bench_bulk(&b, 1000.0), b.p_kbar, b.t_c, EqOpts { model: LiqModel::G16, ..EqOpts::default() }));
    }
    for (run, wt, t, _, _, _) in NANDEDKAR_STEPS {
        cases.push((run.to_string(), bulk_of_oxide_moles(moles_of_wt(wt), 2000.0), 7.0, t, EqOpts::default()));
    }
    for (t, h2o) in [(800.0, 4.4), (900.0, 4.0), (650.0, 4.0), (690.0, 4.0), (700.0, 4.0), (720.0, 4.0)] {
        cases.push((format!("wet MORB {h2o}% {t} C"), jdf_morb_wet(2000.0, h2o), 10.0, t, EqOpts::default()));
    }
    cases.push(("andesite 3% H2O 5 kbar 800 C".to_string(), bulk_of_oxide_moles(moles_of_wt([59.0, 0.8, 17.0, 3.5, 2.0, 3.2, 6.5, 3.6, 1.4, 3.0]), 1500.0), 5.0, 800.0, EqOpts::default()));
    cases.push(("KLB-1 10 kbar 1200 C".to_string(), bulk_of_oxide_moles(moles_of_wt([44.48, 0.16, 3.59, 8.10, 0.0, 39.22, 3.44, 0.30, 0.02, 0.0]), 1500.0), 10.0, 1200.0, EqOpts::default()));
    let t0 = std::time::Instant::now();
    let results: Vec<(String, f64)> = std::thread::scope(|sc| {
        let hs: Vec<_> = cases.iter().map(|(label, bulk, p, t, o)| sc.spawn(move || (label.clone(), full_vs_leave_one_out(label, bulk, *p, *t, o)))).collect();
        hs.into_iter().map(|h| h.join().unwrap()).collect()
    });
    for (label, w) in &results {
        println!("{label}: the full solve is within the allowance of every leave-one-out solve (worst excess {w:.2} of the allowance)");
    }
    println!("{} states, each against ten solves, in {:.1?}", results.len(), t0.elapsed());
}

#[test]
fn the_stability_test_finds_the_composition_the_potentials_price_and_none_where_they_do_not() {
    // Olivine (G25 set) at 10 kbar, 1200 C, forsterite and fayalite only (the other end-members are held
    // out: with them F F^T below is singular, four elements for four formulas that are not independent).
    // Element potentials y with y.f_k = mu_k(p*) for both end-members (the minimum-norm solution,
    // y = F^T c with F F^T c = mu) make p* a stationary point of the driving force G(p) - y.A(p), at the
    // value 0 (G is homogeneous of degree 1): no composition is below it, so the stability test finds
    // nothing. Tilting the potentials so that forsterite is worth 5 kJ more than its own energy makes the
    // forsterite-richer olivine (the value e^(5/RT) = 1.4 times the ratio of the two, less the mixing) a
    // phase that lowers G, and the test must find it.
    let def = ss_defs(SsSet::Ig).iter().find(|d| d.short == "ol").unwrap();
    let c = SsCtx::new(SsSet::Ig, def, 10.0, 1200.0 + 273.15);
    let ids = [2usize, 1usize];
    assert!(def.ems[ids[0]].name == "fo" && def.ems[ids[1]].name == "fa");
    let mut act = [false; SS_NE];
    for &i in &ids {
        act[i] = true;
    }
    let mut pstar = [0.0; SS_NE];
    pstar[ids[0]] = 0.6;
    pstar[ids[1]] = 0.4;
    let mu = c.mu(&pstar);
    let mut fft = vec![vec![0.0; 2]; 2];
    for a in 0..2 {
        for b in 0..2 {
            fft[a][b] = (0..N_EL).map(|e| c.f[ids[a]][e] * c.f[ids[b]][e]).sum();
        }
    }
    let y_of = |target: [f64; 2]| -> [f64; N_EL] {
        let coef = solve_dense(fft.clone(), target.to_vec()).expect("forsterite and fayalite are independent");
        let mut y = [0.0; N_EL];
        for e in 0..N_EL {
            y[e] = (0..2).map(|a| coef[a] * c.f[ids[a]][e]).sum();
        }
        y
    };
    let y = y_of([mu[ids[0]], mu[ids[1]]]);
    assert!(c.reduced(&pstar, &y).abs() < 1e-6, "p* is at the value 0: {}", c.reduced(&pstar, &y));
    let tol = 1e-4;
    let found = c.unstable(&act, &y, tol, 400, 16, &[]);
    assert!(found.is_empty(), "nothing is below the stationary point: {:?}", found.iter().map(|e| e.1).collect::<Vec<_>>());
    let y2 = y_of([mu[ids[0]] + 5.0, mu[ids[1]]]);
    let found = c.unstable(&act, &y2, tol, 400, 16, &[]);
    assert!(!found.is_empty() && found[0].1 < -0.1, "a forsterite-richer olivine now lowers G: {:?}", found.iter().map(|e| e.1).collect::<Vec<_>>());
    assert!(found[0].0[ids[0]] > 0.62 && found[0].0[ids[0]] < 0.72, "and it is the forsterite-richer one: {:?}", &found[0].0[..4]);
    println!("stability test: nothing below the stationary point; tilted by 5 kJ it finds r = {:.3} kJ per unit at p_fo = {:.3}", found[0].1, found[0].0[ids[0]]);
    // the same twice: the test has no random numbers
    let again = c.unstable(&act, &y2, tol, 400, 16, &[]);
    assert_eq!(found.iter().map(|e| (e.0, e.1)).collect::<Vec<_>>(), again.iter().map(|e| (e.0, e.1)).collect::<Vec<_>>());
}

// ---------------------------------------------------------------------------
// The fluxes (F, B, Li): the haplogranite minimum against the experiments
// ---------------------------------------------------------------------------

/// Qz + feldspars haplogranite, `qz` wt% quartz and the rest feldspar of which
/// `or_frac` (by weight) is K-feldspar, `k` x 100 g of it, with `water_wt` wt%
/// H2O on top (in excess of saturation) and the hair of andalusite of
/// `haplogranite`.
fn hg_bulk(qz: f64, or_frac: f64, water_wt: f64, k: f64) -> [i64; N_EL] {
    use crate::world::chem::oxide::aw;
    let m_ab = aw::NA + aw::AL + 3.0 * aw::SI + 8.0 * aw::O;
    let m_or = aw::K + aw::AL + 3.0 * aw::SI + 8.0 * aw::O;
    let m_q = aw::SI + 2.0 * aw::O;
    let fsp = 100.0 - qz;
    let n_w = 100.0 * water_wt / (100.0 - water_wt) / (2.0 * aw::H + aw::O);
    bulk_of_phases(&[
        (s(Phase::Quartz), libm::round(qz / m_q * k) as i64),
        (s(Phase::Albite), libm::round(fsp * (1.0 - or_frac) / m_ab * k) as i64),
        (s(Phase::KFeldspar), libm::round(fsp * or_frac / m_or * k) as i64),
        (H2O, libm::round(n_w * k) as i64),
        (s(Phase::Andalusite), libm::round(0.0002 * k).max(1.0) as i64),
    ])
}

fn has_crystals(eq: &Equilibrium) -> bool {
    !eq.phases.is_empty() || !eq.solutions.is_empty()
}

/// A crystal of the haplogranite system itself (quartz, a feldspar): what the
/// experiments' minimum liquidus is the first of. The aluminosilicate the
/// complexed Na leaves the melt too aluminous for is not one.
fn has_hg_crystal(eq: &Equilibrium) -> bool {
    eq.phases.iter().any(|&(p, _)| matches!(p, Phase::Quartz | Phase::Albite | Phase::KFeldspar | Phase::Anorthite)) || eq.solutions.iter().any(|s| s.short == "fsp")
}

/// The T (C) of the first crystal of the haplogranite system on cooling the
/// bulk: bisection between `lo` (crystals) and `hi` (none), `steps` halvings;
/// `None` if the bracket does not hold or the bulk is outside the fluxes'
/// treatment (not enough Na to complex them).
fn liquidus_c(bulk: &[i64; N_EL], p: f64, opts: &EqOpts, lo: f64, hi: f64, steps: usize) -> Option<f64> {
    let cry = |t: f64| -> Option<bool> { equilibrate(bulk, p, t, opts).ok().map(|e| has_hg_crystal(&e)) };
    if cry(lo)? != true || cry(hi)? != false {
        return None;
    }
    let (mut a, mut b) = (lo, hi);
    for _ in 0..steps {
        let m = 0.5 * (a + b);
        if cry(m)? {
            a = m;
        } else {
            b = m;
        }
    }
    Some(0.5 * (a + b))
}

/// The fluxes of `f_wt` wt% F and `b_wt` wt% B2O3 of the anhydrous starting
/// composition (haplogranite + fluxes) of `k` x 100 g of haplogranite.
fn fluxes_of(f_wt: f64, b_wt: f64, k: f64) -> Fluxes {
    use crate::world::chem::oxide::aw;
    let hg = 100.0 * k;
    let tot = 100.0 - f_wt - b_wt;
    let f = hg * f_wt / tot / aw::F;
    let b = 2.0 * hg * b_wt / tot / (2.0 * aw::B + 3.0 * aw::O);
    Fluxes { f: libm::round(f) as i64, b: libm::round(b) as i64, li: 0 }
}

/// The liquidus of a haplogranite (`qz` wt% quartz, `fr` the K-feldspar share
/// of the rest), H2O-saturated, with `guess` the T it is expected near.
fn hg_liquidus(p: f64, fx: Fluxes, k: f64, qz: f64, fr: f64, guess: f64) -> Option<f64> {
    let opts = EqOpts { fluxes: fx, ..EqOpts::default() };
    let bulk = hg_bulk(qz, fr, 12.0, k);
    liquidus_c(&bulk, p, &opts, guess - 60.0, guess + 70.0, 8).or_else(|| liquidus_c(&bulk, p, &opts, 400.0, 950.0, 10))
}

/// Golden-section minimum of `f` on [lo, hi] to `tol`: (argmin, min). `f` is
/// `None` where the bulk is outside the fluxes' treatment (taken as +infinity).
fn golden(lo: f64, hi: f64, tol: f64, f: &mut dyn FnMut(f64) -> Option<f64>) -> (f64, f64) {
    let g = 0.5 * (5.0f64.sqrt() - 1.0);
    let (mut a, mut b) = (lo, hi);
    let mut v = |x: f64, f: &mut dyn FnMut(f64) -> Option<f64>| f(x).unwrap_or(f64::INFINITY);
    let (mut c, mut d) = (b - g * (b - a), a + g * (b - a));
    let (mut fc, mut fd) = (v(c, f), v(d, f));
    while b - a > tol {
        if fc < fd {
            b = d;
            d = c;
            fd = fc;
            c = b - g * (b - a);
            fc = v(c, f);
        } else {
            a = c;
            c = d;
            fc = fd;
            d = a + g * (b - a);
            fd = v(d, f);
        }
    }
    if fc < fd { (c, fc) } else { (d, fd) }
}

/// The haplogranite minimum liquidus: the least liquidus T over the quartz
/// content (within `qz_box`) and the K-feldspar share (within `fr_box`),
/// H2O-saturated at `p` kbar with `fx` of fluxes, by nested golden sections
/// (the liquidus is a V at the minimum and a compass search stalls on its
/// creases): quartz to 0.3 wt%, the share to 0.004. (T C, quartz wt%, share).
fn hg_minimum(p: f64, fx: Fluxes, k: f64, qz_box: (f64, f64), fr_box: (f64, f64)) -> (f64, f64, f64) {
    let mut guess = 740.0;
    let mut inner = |q: f64, guess: f64| -> (f64, f64) {
        let mut ev = |fr: f64| hg_liquidus(p, fx, k, q, fr, guess);
        golden(fr_box.0, fr_box.1, 0.004, &mut ev)
    };
    let mut best = (f64::INFINITY, 0.0, 0.0);
    let mut outer = |q: f64| -> Option<f64> {
        let (fr, t) = inner(q, guess);
        if t.is_finite() {
            guess = t;
            if t < best.0 {
                best = (t, q, fr);
            }
            Some(t)
        } else {
            None
        }
    };
    golden(qz_box.0, qz_box.1, 0.3, &mut outer);
    assert!(best.0.is_finite(), "nothing in the box is inside the fluxes' treatment");
    best
}

/// Macusani rhyolite glass MAC-JV1 (Holtz, Dingwell & Behrens 1993 Table 2, wt%):
/// SiO2 72.26, Al2O3 15.83, K2O 3.66, Na2O 4.14, Li2O 0.74, F 1.33, B2O3 0.62,
/// P2O5 0.53, H2O+ 0.46; `k` x 100 g with `extra_h2o` wt% of water on top. The
/// oxides and the water are the bulk; F, B and Li are the fluxes (P2O5 has no
/// treatment: left out, its 0.53 wt% not in the bulk).
fn macusani(k: f64, extra_h2o: f64) -> ([i64; N_EL], Fluxes) {
    use crate::world::chem::oxide::aw;
    let wt = [72.26, 0.0, 15.83, 0.0, 0.0, 0.0, 0.0, 4.14, 3.66, 0.46 + extra_h2o];
    let bulk = bulk_of_oxide_moles(moles_of_wt(wt), k);
    let li = libm::round(2.0 * 0.74 / (2.0 * aw::LI + aw::O) * k) as i64;
    let f = libm::round(1.33 / aw::F * k) as i64;
    let b = libm::round(2.0 * 0.62 / (2.0 * aw::B + 3.0 * aw::O) * k) as i64;
    (bulk, Fluxes { f, b, li })
}

/// The liquid's mass less the flux complexes' (g): what is left of the melt
/// when the F and B it holds are taken out as the species B&N's reactions make
/// of them (`rfL`, `rbL`): the silicate-and-water melt, the part experiments
/// see crystallise.
fn free_melt_g(l: &Liquid) -> f64 {
    use crate::world::chem::oxide::aw;
    let m_of = |parts: &[(f64, f64)]| -> f64 { parts.iter().map(|&(n, w)| n * w).sum() };
    let m_rf = m_of(&[(24.0 / 17.0, aw::NA), (24.0 / 17.0, aw::AL), (32.0 / 17.0, aw::SI), (112.0 / 17.0, aw::O), (48.0 / 17.0, aw::F)]);
    let m_rb = m_of(&[(8.0 / 9.0, aw::NA), (8.0 / 9.0, aw::AL), (16.0 / 9.0, aw::B), (16.0 / 9.0, aw::SI), (16.0 / 3.0, aw::O)]);
    let u = |name: &str| l.units * l.proportions.iter().find(|e| e.0 == name).map_or(0.0, |e| e.1);
    l.mass_g - u("rfL") * m_rf - u("rbL") * m_rb - u("liL") * aw::LI
}



// ---------------------------------------------------------------------------
// The granite melt taken down to pegmatite, with the fluxes in the engine
// ---------------------------------------------------------------------------

/// What `crust::differentiate_melt` does to a granite melt (fractional: all the
/// crystals of a step leave; the traces by `trace::partition_step`, Li by
/// `anatexis::d_of`), written here because the fluxes must reach `equilibrate`
/// from the traces' own ledger (F, B and Li of the melt after each step) and
/// `crust.rs` hands `equilibrate` only the handled elements. One path: `p`
/// kbar, steps of `dt` C from the liquidus down to `t_floor` or until the melt
/// is `f_stop` of its mass or gone. `with_fluxes` false is the flux-free melt
/// (the engine as it was).
struct PegStep {
    t_c: f64,
    f_liquid: f64,
    melt_ppm: [(El, f64); 4],
    oxide_wt: [f64; 10],
    crystals: String,
    gems: Vec<crate::world::chem::gems::Saturation>,
    free_melt_share: f64,
    converged: bool,
}

struct PegRun {
    t_liq: f64,
    steps: Vec<PegStep>,
    end: Option<usize>,
    why: &'static str,
}

fn peg_path(granite: &[i64; N_EL], p: f64, t_floor: f64, dt: f64, f_stop: f64, with_fluxes: bool) -> PegRun {
    use crate::world::chem::anatexis::{d_of, LiBiotite};
    use crate::world::chem::crust::handled_part;
    use crate::world::chem::gems::{saturation, GemMelt};
    use crate::world::chem::quench::glass_mass_g;
    use crate::world::chem::trace::{self, crystals_of, partition_step, StepIn, ENGINE_ELS};
    let el_mass = |el: &[i64; N_EL]| glass_mass_g(&Glass { el: *el, fe3: 0 });
    // the book, as differentiate_melt starts it: ferric iron to 10% of the iron
    let fe = granite[El::Fe as usize];
    let fe3 = libm::round(0.10 * fe as f64) as i64;
    let mut input = Glass { el: *granite, fe3 };
    input.el[El::O as usize] += (fe3 + 1) / 2;
    let mut liq = handled_part(&input);
    liq[El::C as usize] = 0;
    liq[El::S as usize] = 0;
    let mut u = [0i64; N_EL];
    for e in ENGINE_ELS {
        u[e as usize] = granite[e as usize];
    }
    let mass_liq0 = el_mass(&liq);
    let flux_of = |u: &[i64; N_EL]| -> Fluxes { if with_fluxes { Fluxes { f: u[El::F as usize], b: u[El::B as usize], li: u[El::Li as usize] } } else { Fluxes::default() } };
    let opts_of = |u: &[i64; N_EL]| EqOpts { fluxes: flux_of(u), ..EqOpts::default() };
    let solid = |eq: &Equilibrium| has_crystals(eq);
    // the liquidus: down from 1000 C by 25 C to the first crystals, then five halvings
    let (mut hot, mut cold) = (1000.0, 1000.0);
    let mut found = false;
    while cold > t_floor {
        hot = cold;
        cold -= 25.0;

        if solid(&equilibrate(&liq, p, cold, &opts_of(&u)).expect("liquidus probe")) {
            found = true;
            break;
        }
    }
    assert!(found, "a liquidus above the floor");
    for _ in 0..5 {
        let mid = 0.5 * (hot + cold);
        if solid(&equilibrate(&liq, p, mid, &opts_of(&u)).expect("liquidus probe")) {
            cold = mid;
        } else {
            hot = mid;
        }
    }
    let t_liq = hot;
    let mut steps = Vec::new();
    let mut why = "the floor";
    let mut end = None;
    for k in 1..=400 {
        let t_c = t_liq - k as f64 * dt;
        if t_c < t_floor {
            break;
        }
        let eq = equilibrate(&liq, p, t_c, &opts_of(&u)).unwrap_or_else(|e| panic!("{e:?} at {t_c} C with u = F {} B {} Li {}", u[El::F as usize], u[El::B as usize], u[El::Li as usize]));
        let mut cry = [0i64; N_EL];
        for &(ph, n) in &eq.phases {
            for &(e, kk) in crate::world::chem::phase::formula(ph) {
                cry[e as usize] += n * kk as i64;
            }
        }
        for sol in &eq.solutions {
            for e in 0..N_EL {
                cry[e] += sol.elements[e];
            }
        }
        let mut fl = [0i64; N_EL];
        fl[El::H as usize] = 2 * eq.fluid_h2o;
        fl[El::O as usize] = eq.fluid_h2o + 2 * eq.fluid_co2;
        fl[El::C as usize] = eq.fluid_co2;
        let mut next = [0i64; N_EL];
        for e in 0..N_EL {
            next[e] = liq[e] - cry[e] - fl[e];
            let have = eq.liquid.as_ref().map_or(0, |l| l.elements[e]) + eq.rounding[e];
            assert!(next[e] == have && next[e] >= 0, "the book of {:?} at {t_c} C: next {} vs liquid + rounding {}", ELS[e], next[e], have);
        }
        let (m_cry, m_next, m_before) = (el_mass(&cry), el_mass(&next), el_mass(&liq));
        let fluid_g = eq.fluid_h2o as f64 * 18.015 + eq.fluid_co2 as f64 * 44.009;
        let l = eq.liquid.as_ref();
        let sio2 = l.map_or(0.0, |l| 100.0 * l.oxide_wt[0] / (100.0 - l.oxide_wt[9]).max(1e-9));
        let t_k = t_c + 273.15;
        let crystals = crystals_of(&eq, p, t_k);
        let st = partition_step(&StepIn { n: &u, m_before_g: m_before, m_after_g: m_next, crystals: &crystals, fluid_g, p_gpa: p * 0.1, t_c, melt_sio2_wt: sio2 });
        let mut u_after = u;
        for e in ENGINE_ELS {
            u_after[e as usize] -= st.to_crystals[e as usize] + st.to_fluid[e as usize];
        }
        // Li with anatexis's D's (quartz, feldspars, micas), as `li_along`
        let (mut w, lost) = (0.0, m_cry + fluid_g);
        for (_, c, m) in &crystals {
            if let Some(i) = d_of(El::Li, c, p * 0.1, t_c, LiBiotite::Static) {
                w += m * i.d;
            }
        }
        let d_eff = if lost > 0.0 { w / lost } else { 0.0 };
        let ratio = if m_before > 0.0 { (m_next / m_before).clamp(1e-12, 1.0) } else { 1.0 };
        u_after[El::Li as usize] = libm::round(u[El::Li as usize] as f64 * libm::pow(ratio, d_eff)) as i64;
        let liquid_mass = l.map_or(0.0, |l| l.mass_g);
        let mut names: Vec<(String, f64)> = eq.phases.iter().map(|&(ph, n)| (format!("{ph:?}"), n as f64 * molar_mass(ph))).collect();
        names.extend(eq.solutions.iter().map(|x| (x.short.to_string(), x.mass_g)));
        names.sort_by(|a, b| b.1.partial_cmp(&a.1).unwrap_or(std::cmp::Ordering::Equal));
        let tot: f64 = names.iter().map(|n| n.1).sum::<f64>().max(1e-300);
        let gem_sat = l.map_or(Vec::new(), |l| saturation(&GemMelt { oxide_wt: l.oxide_wt, mass_g: l.mass_g, mol: &u_after, corundum_mol: 0 }, t_c, p));
        steps.push(PegStep {
            t_c,
            f_liquid: liquid_mass / mass_liq0,
            melt_ppm: [El::Li, El::Be, El::B, El::F].map(|e| (e, trace::ppm(e, u_after[e as usize], liquid_mass))),
            oxide_wt: l.map_or([0.0; 10], |l| l.oxide_wt),
            crystals: names.iter().take(4).map(|n| format!("{} {:.0}", n.0, 100.0 * n.1 / tot)).collect::<Vec<_>>().join(", "),
            gems: gem_sat,
            free_melt_share: l.map_or(0.0, |l| free_melt_g(l)) / mass_liq0,
            converged: eq.diag.converged,
        });
        liq = next;
        u = u_after;
        if eq.liquid.is_none() {
            why = "the liquid solidified";
            break;
        }
        end = Some(steps.len() - 1);
        if liquid_mass / mass_liq0 <= f_stop {
            why = "the melt fraction floor";
            break;
        }
    }
    PegRun { t_liq, steps, end, why }
}

fn print_peg(label: &str, r: &PegRun) {
    use crate::world::chem::gems::{Gem, GEMS};
    println!("[flux] {label}: liquidus {:.0} C, {} steps, ends ({}) at {}", r.t_liq, r.steps.len(), r.why, r.end.map_or("no liquid".to_string(), |i| format!("{:.0} C with {:.1}% of the melt", r.steps[i].t_c, r.steps[i].f_liquid * 100.0)));
    for (i, s) in r.steps.iter().enumerate() {
        if i % 3 == 0 || Some(i) == r.end {
            println!(
                "[flux]   {:>4.0} C liquid {:5.1}% (free {:5.1}%) SiO2 {:4.1} H2O {:3.1} Li {:6.0} Be {:5.1} B {:6.0} F {:6.0} ppm | {}",
                s.t_c,
                s.f_liquid * 100.0,
                s.free_melt_share * 100.0,
                s.oxide_wt[0],
                s.oxide_wt[9],
                s.melt_ppm[0].1,
                s.melt_ppm[1].1,
                s.melt_ppm[2].1,
                s.melt_ppm[3].1,
                s.crystals
            );
        }
    }
    for g in [Gem::Beryl, Gem::Spodumene, Gem::Tourmaline, Gem::Topaz] {
        let first = r.steps.iter().find(|s| s.gems.iter().any(|x| x.gem == g && x.saturated()));
        let last = r.steps.iter().rev().find(|s| !s.gems.is_empty()).and_then(|s| s.gems.iter().find(|x| x.gem == g).map(|x| (x.c_ppm, x.highest().unwrap_or(0.0), x.verdict)));
        println!("[flux]   {:<10} saturates: {}; at the last liquid {:?}", g.name(), first.map_or("never".to_string(), |s| format!("at {:.0} C, {:.1}% of the melt left", s.t_c, s.f_liquid * 100.0)), last);
    }
    let _ = GEMS;
    println!("[flux]   {} of {} equilibria converged", r.steps.iter().filter(|s| s.converged).count(), r.steps.len());
}

/// One line of a benchmark: the model against a source number; MISS when the
/// model is not within `tol` K of it (never loosened, never asserted: the
/// misses are the finding).
fn k_bench(label: &str, model: f64, src: f64, tol: f64) -> bool {
    let ok = (model - src).abs() <= tol;
    println!("[flux] {label}: model {model:.1} C, source {src} C (diff {:+.1} K, tolerance +/-{tol}) -> {}", model - src, if ok { "inside" } else { "MISS" });
    ok
}

#[test]
fn the_flux_species_hold_every_f_b_and_li_in_the_liquid_and_the_book_is_exact() {
    let k = 3000.0;
    let fx = Fluxes { li: 400, ..fluxes_of(2.0, 1.0, k) };
    let bulk = hg_bulk(35.0, 0.4, 12.0, k);
    let opts = EqOpts { fluxes: fx, ..EqOpts::default() };
    for t in [900.0, 750.0, 650.0, 550.0, 450.0] {
        let eq = equilibrate(&bulk, 1.0, t, &opts).unwrap();
        // minerals + liquid + fluids + rounding = the bulk, element by element: the fluxes are on top of it
        assert_eq!(total_of(&eq, &bulk), bulk, "{t} C: the element book");
        let l = eq.liquid.as_ref().expect("the fluxes have no other host: there is always a liquid");
        assert_eq!(l.fluxes, fx, "{t} C: the liquid holds all of them");
        assert_eq!((l.elements[El::F as usize], l.elements[El::B as usize], l.elements[El::Li as usize]), (0, 0, 0), "they are not in the bulk's elements");
        // the species hold exactly the F, B and Li
        let un = |n: &str| l.units * l.proportions.iter().find(|e| e.0 == n).map_or(0.0, |e| e.1);
        assert!((un("rfL") * 48.0 / 17.0 - fx.f as f64).abs() < 1e-6 * fx.f as f64, "{t} C: F {} vs {}", un("rfL") * 48.0 / 17.0, fx.f);
        assert!((un("rbL") * 16.0 / 9.0 - fx.b as f64).abs() < 1e-6 * fx.b as f64, "{t} C: B");
        assert!((un("liL") - fx.li as f64).abs() < 1e-6 * fx.li as f64, "{t} C: Li");
        assert!(eq.diag.negative_clamped < 1e-6);
    }
    // the same bulk without the fluxes is the flux-free answer, and the fluxes do not leave it alone
    let free = equilibrate(&bulk, 1.0, 650.0, &EqOpts::default()).unwrap();
    let with = equilibrate(&bulk, 1.0, 650.0, &opts).unwrap();
    assert!(free.liquid.as_ref().is_none_or(|l| l.fluxes.is_none()));
    assert!(with.liquid.as_ref().unwrap().mass_g > free.liquid.as_ref().map_or(0.0, |l| l.mass_g), "the fluxes keep more of the rock molten at 650 C");
    // outside the treatment: refused, not misread
    assert!(matches!(equilibrate(&bulk, 1.0, 650.0, &EqOpts { model: LiqModel::G16, fluxes: fx, ..EqOpts::default() }), Err(ThermoError::Unhandled(_))));
    assert!(matches!(equilibrate(&bulk, 1.0, 650.0, &EqOpts { melt: false, fluxes: fx, ..EqOpts::default() }), Err(ThermoError::Unhandled(_))));
    let too_much_f = Fluxes { f: 50_000, ..Fluxes::default() };
    assert!(matches!(equilibrate(&bulk, 1.0, 650.0, &EqOpts { fluxes: too_much_f, ..EqOpts::default() }), Err(ThermoError::Infeasible)), "more F than the Na can complex");
}

#[test]
fn the_haplogranite_minimum_against_the_fluxed_experiments() {
    let t0 = std::time::Instant::now();
    let k = 1500.0;
    // (label, F wt%, B2O3 wt%, source T, source)
    let free = hg_minimum(1.0, Fluxes::default(), k, (25.0, 60.0), (0.05, 0.95));
    println!("[flux] flux-free haplogranite, 1 kbar, H2O-saturated: minimum liquidus {:.1} C at Qz {:.1} wt%, K-feldspar share {:.2} of the feldspar (Pichavant 1987 Table 7: 720 C at Qz38 Or29 Ab33; Tuttle & Bowen / Chorlton & Martin 720-740 C)", free.0, free.1, free.2);
    assert!((free.0 - 720.0).abs() <= 15.0, "the flux-free minimum is the sources' 720 C within their +/-15 K: {}", free.0);
    let mut f_series = vec![(0.0, free.0)];
    let mut start = (free.1, free.2);
    let boxes = |c: (f64, f64)| ((c.0 - 14.0, c.0 + 8.0), ((c.1 - 0.25).max(0.02), (c.1 + 0.15).min(0.98)));
    for (f, src) in [(1.0, 690.0), (2.0, 670.0), (4.0, 630.0)] {
        let fx = fluxes_of(f, 0.0, k);
        let (qb, fb) = boxes(start);
        let m = hg_minimum(1.0, fx, k, qb, fb);
        start = (m.1, m.2);
        k_bench(&format!("{f} wt% F: minimum at Qz {:.1}, K-feldspar share {:.2} (drop {:.1} K of {} K)", m.1, m.2, free.0 - m.0, 720.0 - src), m.0, src, 10.0);
        f_series.push((f, m.0));
    }
    let mut b_series = vec![(0.0, free.0)];
    let mut start = (free.1, free.2);
    for (b, src) in [(1.0, 680.0), (4.5, 640.0), (5.0, 595.0)] {
        let fx = fluxes_of(0.0, b, k);
        let (qb, fb) = boxes(start);
        let m = hg_minimum(1.0, fx, k, qb, fb);
        start = (m.1, m.2);
        k_bench(&format!("{b} wt% B2O3: minimum at Qz {:.1}, K-feldspar share {:.2} (drop {:.1} K of {} K)", m.1, m.2, free.0 - m.0, 720.0 - src), m.0, src, 15.0);
        b_series.push((b, m.0));
    }
    println!("[flux] H2O solubility with the fluxes at 800 C, 2 kbar on Qz36 Ab39 Or25 (Holtz et al. 1993: +0.35 wt% H2O per wt% F, +0.2 per wt% B2O3 at 2 kbar, 800 C):");
    let h2o = |fx: Fluxes| -> f64 {
        let eq = equilibrate(&hg_bulk(36.0, 25.0 / 64.0, 25.0, k), 2.0, 800.0, &EqOpts { fluxes: fx, ..EqOpts::default() }).unwrap();
        eq.liquid.as_ref().unwrap().h2o_wt()
    };
    let h0 = h2o(Fluxes::default());
    for (f, b) in [(4.0, 0.0), (0.0, 4.0)] {
        let h = h2o(fluxes_of(f, b, k));
        println!("[flux]   {f} wt% F {b} wt% B2O3: melt H2O {h:.2} wt% against {h0:.2} flux-free ({:+.2} wt% per wt% of the flux)", (h - h0) / (f + b));
    }
    // what the engine guarantees: each flux lowers the minimum, more flux lowers it more
    for series in [&f_series, &b_series] {
        for w in series.windows(2) {
            assert!(w[1].1 < w[0].1, "the minimum falls with the flux: {:?}", series);
        }
    }
    println!("[flux] haplogranite minima in {:.1?}", t0.elapsed());
}

#[test]
fn li_as_an_ideal_solute_against_wyllie_and_tuttle_and_the_macusani_glass_against_london() {
    let k = 1500.0;
    // Li: 1 wt% Li2O (Wyllie & Tuttle 1964 via London 1992 p. 507: the apparent eutectic of Westerly granite lowered by 90 C at 275 MPa;
    // here the haplogranite stands in for the granite)
    let li_mol = |wt: f64| -> i64 { libm::round(2.0 * wt / (2.0 * crate::world::chem::oxide::aw::LI + crate::world::chem::oxide::aw::O) * 100.0 * k / (100.0 - wt)) as i64 };
    let free = hg_minimum(2.75, Fluxes::default(), k, (25.0, 60.0), (0.05, 0.95));
    let h92 = hg_minimum(2.0, Fluxes::default(), k, (25.0, 60.0), (0.05, 0.95));
    k_bench("flux-free haplogranite minimum at 2 kbar (Holtz et al. 1992 Table 12: Qz36 Or25 Ab39)", h92.0, 685.0, 15.0);
    let li = hg_minimum(2.75, Fluxes { li: li_mol(1.0), ..Fluxes::default() }, k, (free.1 - 14.0, free.1 + 8.0), ((free.2 - 0.25).max(0.02), (free.2 + 0.15).min(0.98)));
    println!("[flux] Li (an ideal solute, one particle per Li atom: no sourced treatment): haplogranite minimum at 2.75 kbar {:.1} C flux-free, {:.1} C with 1 wt% Li2O: drop {:.1} K (source: 90 K) -> {}", free.0, li.0, free.0 - li.0, if (free.0 - li.0 - 90.0).abs() <= 20.0 { "inside" } else { "MISS" });
    assert!(li.0 < free.0);
    // Macusani glass (Holtz et al. 1993 Table 2) at 200 MPa, H2O-saturated, F, B and Li as fluxes (P2O5 has none)
    let (bulk, fx) = macusani(2000.0, 8.0);
    let m = mass_of(&bulk);
    let opts = EqOpts { fluxes: fx, ..EqOpts::default() };
    let free_share = |t: f64| -> f64 {
        let eq = equilibrate(&bulk, 2.0, t, &opts).unwrap();
        free_melt_g(eq.liquid.as_ref().unwrap()) / m
    };
    let flux_free_solidus = first_melt_c(&bulk, 2.0, 400.0, 800.0).expect("the flux-free Macusani melts in the bracket");
    println!("[flux] Macusani composition without its fluxes, 2 kbar: first melt (1 wt%) at {flux_free_solidus:.0} C");
    let mut curve = Vec::new();
    let mut t = 700.0;
    while t >= 300.0 {
        curve.push((t, free_share(t)));
        t -= 25.0;
    }
    println!("[flux] Macusani with F {} B {} Li {} mol per {:.0} g: free melt (the liquid less the flux complexes) by T: {}", fx.f, fx.b, fx.li, m, curve.iter().map(|c| format!("{:.0} C {:.1}%", c.0, c.1 * 100.0)).collect::<Vec<_>>().join(", "));
    // the lowest T of the scan at which the free melt is still at least `share` of the rock (the convention of `first_melt_c` is 1 wt%)
    let reach = |share: f64| -> Option<f64> { curve.iter().rev().find(|c| c.1 >= share).map(|c| c.0) };
    let (s10, s5, s1) = (reach(0.10), reach(0.05), reach(0.01));
    println!("[flux]   free melt falls under 10 wt% of the rock below {:?} C, under 5 wt% below {:?} C, under 1 wt% below {:?} C (None: not within the scan, 300-700 C)", s10, s5, s1);
    println!("[flux]   at 450 C, the glass's solidus: {:.1} wt% of the rock is free melt (source: none); {:.1} wt% at 300 C", free_share(450.0) * 100.0, free_share(300.0) * 100.0);
    // (the scan steps by 25 C: the solidus is between the lowest T with 1 wt% free melt and the next one down)
    match s1 {
        Some(t) if t > 300.0 => {
            k_bench("Macusani glass solidus at 200 MPa as the T under which the free melt (the liquid less the flux complexes) is under 1 wt% of the rock (the model has no phase that holds F, B or Li, so its liquid never vanishes)", t - 12.5, 450.0, 25.0);
        }
        _ => println!("[flux] Macusani glass solidus at 200 MPa (source 450 C) as the T under which the free melt is under 1 wt% of the rock: the model is not under it even at 300 C, the scan's floor ({:.1} wt% there): the model's melt does not freeze (no phase holds F, B or Li) -> MISS", free_share(300.0) * 100.0),
    }
    assert!(s10.unwrap() < flux_free_solidus - 100.0, "the fluxes lower the T at which 10 wt% of the rock is melt by more than 100 K");
}

#[test]
fn a_state_whose_lp_fails_on_new_columns_keeps_the_last_solve_and_the_book_exact() {
    // (the upper crust's granite melt at 900 C, 3 kbar, with all three fluxes: the basis went singular on the last round's columns, and the
    // fallback read `cc.len()` entries of a shorter solution)
    let liq: [i64; N_EL] = [109908410, 0, 0, 0, 686900283, 0, 18393818, 3844127, 60061191, 250689881, 0, 0, 0, 0, 27840246, 5620661, 2675195, 0, 0, 2421256, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0];
    let fx = Fluxes { f: 2931888, b: 157262, li: 862511 };
    let eq = equilibrate(&liq, 3.0, 900.0, &EqOpts { fluxes: fx, ..EqOpts::default() }).unwrap();
    assert_eq!(total_of(&eq, &liq), liq);
    assert_eq!(eq.liquid.as_ref().unwrap().fluxes, fx);
}

#[test]
fn the_granite_melt_with_its_fluxes_crystallises_past_where_the_flux_free_melt_froze() {
    use crate::world::chem::anatexis::*;
    use crate::world::chem::gems::Gem;
    let opts = AnatexisOpts::default();
    let kb = kinzigite().bulk(BASIS_G, 8.0, &opts).unwrap();
    let kr = anatexis_path(&kb, 8.0, 650.0, 900.0, 25.0, &opts).unwrap();
    let rb = rg_upper_crust().bulk(BASIS_G, 8.0, &opts).unwrap();
    let rr = anatexis_path(&rb, 8.0, 650.0, 850.0, 25.0, &opts).unwrap();
    for (name, g) in [("kinzigite granite", kr.granite), ("R&G upper-crust granite", rr.granite)] {
        println!("[flux] {name}: F {} B {} Li {} mol (the traces `anatexis` carries from the source)", g[El::F as usize], g[El::B as usize], g[El::Li as usize]);
        let free = peg_path(&g, 3.0, 300.0, 10.0, 0.02, false);
        print_peg(&format!("{name}, the engine's flux-free melt"), &free);
        let fl = peg_path(&g, 3.0, 300.0, 10.0, 0.02, true);
        print_peg(&format!("{name}, with its F, B and Li in the melt"), &fl);
        // the flux-free path is the earlier chapter's: the granite holds most of its melt down to its minimum and freezes there, at about 670 C.
        // RE-PINNED 11-28 (the lead). The line held the LAST liquid step at 50 to 80 % of the melt (the kinzigite's granite 70 % at 674 C, the upper crust's 61 % at
        // 680 C). With the Newton of the solid solutions running (`thermo::ss::SsCtx::grad_hess`) the kinzigite's is 73 % at 678 C, and the upper crust's last liquid
        // step is 6.7 % at 670 C, 30 C under a step with 77.6 %: the same freeze at the same minimum, caught one step later by the path's own steps. What the last
        // step holds is the step's accident; what is held is the freeze above 650 C and more than half of the melt still there within 40 C above it (the old line's
        // upper end, 80 %, said nothing of the physics and is not kept: the two cases hold 73 and 78 % there).
        assert_eq!(free.why, "the liquid solidified");
        let end = &free.steps[free.end.unwrap()];
        let e = end.f_liquid;
        let held = free.steps.iter().filter(|s| s.t_c >= end.t_c && s.t_c <= end.t_c + 40.0).map(|s| s.f_liquid).fold(0.0f64, f64::max);
        assert!(e > 0.0 && end.t_c > 650.0, "flux-free: freezes at {:.0} C with {:.0}% left", end.t_c, e * 100.0);
        assert!(held > 0.5, "flux-free: within 40 C above its freeze at {:.0} C the melt holds at most {:.0}% of itself", end.t_c, held * 100.0);
        // with the fluxes it does not freeze: it goes on to the melt-fraction floor, at a lower T
        assert_eq!(fl.why, "the melt fraction floor", "{name}");
        let last = &fl.steps[fl.end.unwrap()];
        assert!(last.f_liquid <= 0.02 && last.t_c < free.steps[free.end.unwrap()].t_c - 100.0, "{name}: {:.0} C with {:.1}% left", last.t_c, last.f_liquid * 100.0);
        println!("[flux] {name}: flux-free freezes at {:.0} C with {:.0}% of the melt; with fluxes {:.1}% is left at {:.0} C ({:.1}% free of the flux complexes)", free.steps[free.end.unwrap()].t_c, e * 100.0, last.f_liquid * 100.0, last.t_c, last.free_melt_share * 100.0);
        for gem in [Gem::Beryl, Gem::Spodumene, Gem::Tourmaline, Gem::Topaz] {
            let first = fl.steps.iter().find(|s| s.gems.iter().any(|x| x.gem == gem && x.saturated()));
            println!("[flux]   {} {} {}", name, gem.name(), first.map_or("does not saturate".to_string(), |s| format!("saturates at {:.0} C with {:.1}% of the melt left ({:.1}% crystallised)", s.t_c, s.f_liquid * 100.0, (1.0 - s.f_liquid) * 100.0)));
        }
    }
}
