use super::*;

fn table2() -> Oxides {
    Oxides::from_pairs(&[
        (Ox::SiO2, 62.40),
        (Ox::TiO2, 0.55),
        (Ox::Al2O3, 20.01),
        (Ox::FeO, 0.03),
        (Ox::MnO, 0.02),
        (Ox::MgO, 3.22),
        (Ox::CaO, 9.08),
        (Ox::Na2O, 3.52),
        (Ox::K2O, 0.93),
        (Ox::P2O5, 0.12),
        (Ox::H2O, 2.00),
    ])
}

fn goto(h2o: f64) -> Oxides {
    Oxides::from_pairs(&[
        (Ox::SiO2, 76.38),
        (Ox::TiO2, 0.06),
        (Ox::Al2O3, 11.59),
        (Ox::FeO, 1.03),
        (Ox::MnO, 0.05),
        (Ox::MgO, 0.36),
        (Ox::CaO, 3.25),
        (Ox::Na2O, 2.44),
        (Ox::K2O, 4.66),
        (Ox::H2O, h2o),
    ])
}

fn eif() -> Oxides {
    Oxides::from_pairs(&[
        (Ox::SiO2, 41.17),
        (Ox::TiO2, 2.74),
        (Ox::Al2O3, 12.10),
        (Ox::FeO, 10.10),
        (Ox::MnO, 0.18),
        (Ox::MgO, 11.24),
        (Ox::CaO, 15.66),
        (Ox::Na2O, 2.76),
        (Ox::K2O, 3.04),
        (Ox::P2O5, 1.02),
    ])
}

fn rst() -> Oxides {
    Oxides::from_pairs(&[
        (Ox::SiO2, 76.29),
        (Ox::TiO2, 0.14),
        (Ox::Al2O3, 12.04),
        (Ox::FeO, 1.37),
        (Ox::MnO, 0.08),
        (Ox::MgO, 0.04),
        (Ox::CaO, 0.30),
        (Ox::Na2O, 3.39),
        (Ox::K2O, 4.89),
        (Ox::P2O5, 0.01),
        (Ox::H2O, 2.00),
    ])
}

/// Table 2's printed oxide mol% (grd2008.md, "Worked example"), in the model's
/// basis order SiO2 TiO2 Al2O3 FeO(T) MnO MgO CaO Na2O K2O P2O5 H2O F2O-1.
const T2_MOL: [f64; 12] = [62.38, 0.41, 11.79, 0.03, 0.02, 4.80, 9.73, 3.41, 0.59, 0.05, 6.80, 0.0];

/// Table 2's printed normalised wt% ("wt.%N") in the same order.
const T2_WTN: [f64; 12] = [61.23, 0.54, 19.63, 0.03, 0.02, 3.16, 8.91, 3.45, 0.91, 0.12, 2.00, 0.0];

/// Table 2's printed B terms (b1 b2 b3 b4 b5 b6 b7 b11 b12 b13) and C terms
/// (c1 c2 c3 c4 c5 c6 c11).
const T2_B_TERMS: [f64; 10] = [10018.8, -2043.2, 6.69, 363.2, -379.1, -858.7, 1253.4, -738.7, -733.8, 831.6];
const T2_C_TERMS: [f64; 7] = [171.5, 191.8, 40.27, 99.2, -49.21, -204.5, 85.3];

#[test]
fn table2_normalised_wt_and_mol_percent_match_the_printed_columns() {
    let w = basis_wt(&table2()).unwrap();
    let m = mol_pct(&table2());
    for i in 0..N_BASIS {
        // The paper prints two decimals: agreement means within half a unit
        // of the last printed digit.
        assert!((w[i] - T2_WTN[i]).abs() <= 0.005, "wt%N {i}: {} vs {}", w[i], T2_WTN[i]);
        assert!((m[i] - T2_MOL[i]).abs() <= 0.005, "mol% {i}: {} vs {}", m[i], T2_MOL[i]);
    }
    assert!((m.iter().sum::<f64>() - 100.0).abs() < 1e-9);
}

#[test]
fn table2_terms_match_the_printed_terms() {
    // The paper computed each printed term from its own unrounded mol%; ours
    // come from CIAAW 2024 weights through the same rescaling, so a term can
    // differ in the 4th significant digit (e.g. H2O 6.796 against the printed
    // 6.80 moves b7 from 1252.6 to 1253.4 when the rounded value is used).
    let (bt, ct) = vft_terms(&mol_pct(&table2()));
    for i in 0..10 {
        assert!((bt[i] - T2_B_TERMS[i]).abs() <= 1e-3 * T2_B_TERMS[i].abs(), "B term {i}: {} vs {}", bt[i], T2_B_TERMS[i]);
    }
    for i in 0..7 {
        assert!((ct[i] - T2_C_TERMS[i]).abs() <= 1e-3 * T2_C_TERMS[i].abs(), "C term {i}: {} vs {}", ct[i], T2_C_TERMS[i]);
    }
}

#[test]
fn table2_b1_is_exact_on_the_printed_mol_percent_with_the_calculator_coefficient() {
    // Feeding the printed mol% straight in: SiO2 + TiO2 = 62.38 + 0.41 =
    // 62.79, and 62.79 x 159.56 = 10018.8, the printed b1. Table 1's own
    // rounded 159.6 would give 10021.3, so the calculator's 159.56 is the
    // coefficient the printed Table 2 was made with. (The other printed terms
    // came from unrounded mol%, so only b1, built from two large oxides, is
    // reproducible from the rounded column.)
    let (bt, _) = vft_terms(&T2_MOL);
    assert!((bt[0] - 10018.8).abs() < 0.05, "b1 {}", bt[0]);
    assert!((62.79_f64 * 159.6 - 10018.8).abs() > 2.0);
}

#[test]
fn table2_worked_example_gives_the_printed_b_c_and_viscosity() {
    // Paper Table 2: B = 7720, C = 334, "predicted value for this melt at
    // 1273 K is 3.67". Ours: B 7720.9, C 334.4, log eta 3.676 (the 3rd
    // decimal differs from the print: the print used rounded coefficients
    // and mol%; one unit of the last printed digit is the bound).
    let v = grd_vft(&table2());
    assert_eq!(v.a, -4.55);
    assert!((v.b - 7720.0).abs() < 1.0, "B {}", v.b);
    assert!((v.c - 334.0).abs() < 0.5, "C {}", v.c);
    let log_eta = grd_log10_viscosity(&table2(), 1273.0);
    assert!((log_eta - 3.67).abs() < 0.01, "log eta {log_eta}");
}

/// Table 4: label, composition, printed B, C, Tg (K).
fn table4() -> [(&'static str, Oxides, f64, f64, f64); 4] {
    [
        ("GOTO rhyolite, dry", goto(0.0), 11495.0, 342.0, 1037.0),
        ("GOTO rhyolite, 3 wt% H2O", goto(3.0), 10542.0, 102.0, 739.0),
        ("EIF basanite", eif(), 4457.0, 669.0, 938.0),
        ("RST rhyolite, 2 wt% H2O", rst(), 11196.0, 93.4, 770.0),
    ]
}

#[test]
fn table4_compositions_give_the_printed_b_c_and_tg() {
    // B is printed to the unit (the two rhyolites differ from the print by
    // 0.6 and 0.9, so they round to 11,496 and 10,543; the extract's own
    // recomputation with the authors' calculator coefficients gave the same
    // 11496 and 10543). C is printed to the unit, 93.4 to a tenth; Tg to the
    // unit.
    for (label, ox, b, c, tg) in table4() {
        let v = grd_vft(&ox);
        assert!((v.b - b).abs() < 1.0, "{label}: B {} vs {b}", v.b);
        let c_tol = if c < 100.0 && c.fract() != 0.0 { 0.05 } else { 0.5 };
        assert!((v.c - c).abs() < c_tol, "{label}: C {} vs {c}", v.c);
        let got = glass_transition_k(&ox);
        assert!((got - tg).abs() < 0.5, "{label}: Tg {got} vs {tg}");
    }
}

#[test]
fn glass_transition_is_where_log_viscosity_is_twelve() {
    for (label, ox, _, _, _) in table4() {
        let tg = glass_transition_k(&ox);
        assert!((grd_log10_viscosity(&ox, tg) - 12.0).abs() < 1e-9, "{label}");
        // Just above it the melt is less viscous, just below more.
        assert!(grd_log10_viscosity(&ox, tg + 1.0) < 12.0);
        assert!(grd_log10_viscosity(&ox, tg - 1.0) > 12.0);
    }
}

#[test]
fn viscosity_falls_as_temperature_rises() {
    for (label, ox, _, _, _) in table4() {
        let c = grd_vft(&ox).c;
        let mut prev = f64::INFINITY;
        let mut t = c.max(0.0) + 60.0;
        while t <= 2100.0 {
            let l = grd_log10_viscosity(&ox, t);
            assert!(l < prev, "{label}: log eta did not fall at {t} K ({l} vs {prev})");
            prev = l;
            t += 40.0;
        }
    }
}

#[test]
fn viscosity_falls_as_water_is_added() {
    // A basalt (the EIF basanite) and a rhyolite, at a fixed 1473 K, and the
    // glass transition with them (paper section 5.2: volatiles depress Tg).
    let with_water = |base: &Oxides, h2o: f64| {
        let mut o = *base;
        o.0[Ox::H2O as usize] = h2o;
        o
    };
    for base in [eif(), goto(0.0)] {
        let mut prev_eta = f64::INFINITY;
        let mut prev_tg = f64::INFINITY;
        for h2o in [0.0, 0.25, 0.5, 1.0, 2.0, 3.0, 4.0, 6.0, 8.0] {
            let o = with_water(&base, h2o);
            let l = grd_log10_viscosity(&o, 1473.0);
            let tg = glass_transition_k(&o);
            assert!(l < prev_eta, "log eta did not fall at {h2o} wt% H2O ({l} vs {prev_eta})");
            assert!(tg < prev_tg, "Tg did not fall at {h2o} wt% H2O ({tg} vs {prev_tg})");
            prev_eta = l;
            prev_tg = tg;
        }
    }
}

#[test]
fn basalt_flows_far_easier_than_rhyolite_at_the_same_temperature() {
    // At 1473 K the dry basanite is near 10 Pa s, the dry rhyolite near 10^5.
    let basalt = grd_log10_viscosity(&eif(), 1473.0);
    let rhyolite = grd_log10_viscosity(&goto(0.0), 1473.0);
    assert!(basalt > 0.0 && basalt < 2.0, "basanite log eta {basalt}");
    assert!(rhyolite > 4.0 && rhyolite < 7.0, "rhyolite log eta {rhyolite}");
}

#[test]
fn all_iron_counts_as_feo() {
    // Paper section 3: "treat all iron as FeO". 10 wt% Fe2O3 is 8.998 wt% FeO.
    let mut ferrous = eif();
    ferrous.0[Ox::FeO as usize] = 0.0;
    let mut ferric = ferrous;
    ferric.0[Ox::Fe2O3 as usize] = 10.0;
    ferrous.0[Ox::FeO as usize] = ferric.feo_total();
    assert_eq!(grd_vft(&ferrous), grd_vft(&ferric));
}

#[test]
fn analysis_is_rescaled_so_the_anhydrous_part_plus_water_is_one_hundred() {
    // grd08.js molePct: the anhydrous oxides are scaled to 100 - H2O, so a
    // dry analysis totalling 98 gives the same melt as one totalling 100.
    let scaled = |o: &Oxides, k: f64| {
        let mut w = o.0;
        for v in w.iter_mut() {
            *v *= k;
        }
        Oxides(w)
    };
    let a = grd_vft(&eif());
    let b = grd_vft(&scaled(&eif(), 0.98));
    assert!((a.b - b.b).abs() < 1e-9 * a.b.abs() && (a.c - b.c).abs() < 1e-9 * a.c.abs());
}

#[test]
fn species_the_model_has_no_column_for_are_dropped() {
    // judgment (see `basis_wt`): CO2, S, Cl, Cr2O3 and NiO are not in GRD's
    // 12 components, so they do not change the melt's B and C.
    let mut o = eif();
    o.0[Ox::CO2 as usize] = 1.0;
    o.0[Ox::S as usize] = 0.2;
    o.0[Ox::Cl as usize] = 0.1;
    o.0[Ox::Cr2O3 as usize] = 0.05;
    o.0[Ox::NiO as usize] = 0.02;
    let a = grd_vft(&eif());
    let b = grd_vft(&o);
    assert!((a.b - b.b).abs() < 1e-9 * a.b.abs() && (a.c - b.c).abs() < 1e-9 * a.c.abs());
}

#[test]
fn calculator_molar_masses_change_b_and_c_only_in_the_fourth_digit() {
    // grd08.js molePct `mw`: the calculator's own molar masses, in the model's
    // basis order. Ours (CIAAW 2024) differ in the 5th significant figure.
    let mw = [60.0843, 79.8658, 101.961276, 71.8444, 70.937449, 40.3044, 56.0774, 61.97894, 94.1960, 141.9446, 18.01528, 18.9984];
    let w = basis_wt(&table2()).unwrap();
    let mut mp = [0.0; N_BASIS];
    for i in 0..N_BASIS {
        mp[i] = w[i] / mw[i];
    }
    let t: f64 = mp.iter().sum();
    let mut calc = [0.0; N_BASIS];
    for i in 0..N_BASIS {
        calc[i] = 100.0 * mp[i] / t;
    }
    let ours = mol_pct(&table2());
    for i in 0..N_BASIS {
        assert!((calc[i] - ours[i]).abs() < 2e-3, "mol% {i}: {} vs {}", calc[i], ours[i]);
    }
    let (cb, cc) = vft_terms(&calc);
    let (ob, oc) = vft_terms(&ours);
    assert!((cb.iter().sum::<f64>() - ob.iter().sum::<f64>()).abs() < 0.5);
    assert!((cc.iter().sum::<f64>() - oc.iter().sum::<f64>()).abs() < 0.1);
}

#[test]
fn range_accepts_the_papers_own_melts_at_ordinary_temperatures() {
    assert!(in_grd_range(&table2(), 1273.0));
    assert!(in_grd_range(&eif(), 1473.0));
    assert!(in_grd_range(&goto(0.0), 1473.0));
    assert!(in_grd_range(&goto(3.0), 1000.0));
    assert!(in_grd_range(&rst(), 1100.0));
}

#[test]
fn range_rejects_temperatures_outside_the_calculators_window() {
    // 600 to 1800 degC is 873.15 to 2073.15 K. The 3 wt% H2O rhyolite is
    // fluid enough at the cold end and the dry one at the hot end for the
    // window, not the viscosity span, to be what decides.
    assert!(!in_grd_range(&goto(3.0), 873.0));
    assert!(in_grd_range(&goto(3.0), 874.0));
    assert!(in_grd_range(&goto(0.0), 2073.0));
    assert!(!in_grd_range(&goto(0.0), 2074.0));
    assert!(!in_grd_range(&eif(), 300.0));
}

#[test]
fn range_rejects_viscosities_beyond_the_calibration_data() {
    // Inside the temperature window but beyond the data: the dry rhyolite at
    // 900 K is log eta 16 (data end at 13.8); the basanite at 2073 K is below
    // 10^-1 Pa s.
    assert!(grd_log10_viscosity(&goto(0.0), 900.0) > 13.8);
    assert!(!in_grd_range(&goto(0.0), 900.0));
    assert!(grd_log10_viscosity(&eif(), 2073.0) < -1.0);
    assert!(!in_grd_range(&eif(), 2073.0));
}

#[test]
fn range_rejects_compositions_outside_the_calibration() {
    let set = |o: Ox, v: f64| {
        let mut x = eif();
        x.0[o as usize] = v;
        x
    };
    assert!(!in_grd_range(&set(Ox::SiO2, 35.0), 1473.0)); // below 41 wt%
    assert!(!in_grd_range(&set(Ox::K2O, 0.0), 1473.0)); // below 0.3 wt%
    assert!(!in_grd_range(&set(Ox::MnO, 0.6), 1473.0)); // above 0.3 wt%
    assert!(!in_grd_range(&set(Ox::H2O, 9.0), 1473.0)); // above 8 wt%
    // A total outside 97 to 103 wt%.
    let mut low = eif();
    for v in low.0.iter_mut() {
        *v *= 0.9;
    }
    assert!(!in_grd_range(&low, 1473.0));
}

#[test]
fn range_rejects_t_at_or_below_c_and_empty_analyses() {
    let c = grd_vft(&eif()).c;
    assert!(!in_grd_range(&eif(), c));
    assert!(!in_grd_range(&Oxides::default(), 1473.0));
    // No model for nothing, but no NaN either.
    let v = grd_vft(&Oxides::default());
    assert!(v.b == 0.0 && v.c == 0.0);
    assert!(grd_log10_viscosity(&Oxides::default(), 1473.0).is_finite());
}
