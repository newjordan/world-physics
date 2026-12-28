use super::*;

// Reference numbers come from three places, named per test: values the
// sources print (TEOS-10 Manual Tables D.3/D.4, the Guide's chapter 5 check
// values and Table 3, Mucci 1983 Tables 3-5), and an independent Python
// written from the two source extracts, not from this code (named "the
// independent Python" below).

const T25: f64 = 298.15;

fn near(a: f64, b: f64, tol: f64) -> bool {
    (a - b).abs() <= tol
}

fn rel(a: f64, b: f64, tol: f64) -> bool {
    (a - b).abs() <= tol * b.abs()
}

/// `x` rounds to the printed value `want` shown to `decimals` places.
fn prints_as(x: f64, want: f64, decimals: i32) -> bool {
    (x - want).abs() <= 0.5 * libm::pow(10.0, -(decimals as f64)) + 1e-12
}

// ---- Reference Composition -------------------------------------------------

#[test]
fn table_d3_closes_as_the_manual_says() {
    let sx: u32 = REFERENCE.iter().map(|s| s.x).sum();
    assert_eq!(sx, 10_000_000);
    let sxz: i64 = REFERENCE.iter().map(|s| s.x as i64 * s.charge as i64).sum();
    assert_eq!(sxz, 0, "charge balance");
    let sw: f64 = REFERENCE.iter().map(|s| s.w).sum();
    assert!(near(sw, 1.0, 1e-7), "sum W = {sw}");
    // Table D.4: M_S = sum X_j M_j = 31.4038218 g/mol; Z^2 = 1.2452898.
    let ms: f64 = REFERENCE.iter().map(|s| s.x as f64 * 1e-7 * s.molar_mass).sum();
    assert!(near(ms, 31.403_821_8, 5e-8), "M_S = {ms}");
    assert!(near(ms, M_S, 5e-8));
    let z2: f64 = REFERENCE.iter().map(|s| s.x as f64 * 1e-7 * (s.charge * s.charge) as f64).sum();
    assert!(near(z2, 1.245_289_8, 5e-8), "Z^2 = {z2}");
    // u_PS = 35.16504 / 35 = 1.004715...
    assert!(near(U_PS, 1.004_715, 5e-7));
    assert_eq!(Sol::Ca.solute().name, "Ca2+");
}

#[test]
fn printed_mass_fractions_follow_from_the_mole_fractions() {
    // W_j = X_j M_j / sum(X M), printed to 7 places.
    let ms: f64 = REFERENCE.iter().map(|s| s.x as f64 * 1e-7 * s.molar_mass).sum();
    for s in REFERENCE.iter() {
        let w = s.x as f64 * 1e-7 * s.molar_mass / ms;
        assert!(near(w, s.w, 5.1e-8), "{}: {w} vs printed {}", s.name, s.w);
    }
}

#[test]
fn the_reference_sample_has_the_derived_concentrations() {
    // seawater-millero2008.md section 4 (derived there by arithmetic from
    // Table D.3, mmol per kg seawater at S_R = 35.16504).
    let n = composition_sr(S_R);
    for (sol, mmol) in [
        (Sol::Na, 468.9674),
        (Sol::Mg, 52.8171),
        (Sol::Ca, 10.2821),
        (Sol::K, 10.2077),
        (Sol::Sr, 0.0907),
        (Sol::Cl, 545.8696),
        (Sol::SO4, 28.2352),
        (Sol::HCO3, 1.7177),
        (Sol::Br, 0.8421),
        (Sol::CO3, 0.2390),
        (Sol::BOH4, 0.1008),
        (Sol::F, 0.0683),
        (Sol::OH, 0.0080),
        (Sol::BOH3, 0.3143),
        (Sol::CO2, 0.0096),
    ] {
        assert!(prints_as(n[sol as usize] * 1e3, mmol, 4), "{:?}: {} vs {mmol}", sol, n[sol as usize] * 1e3);
    }
    let total: f64 = n.iter().sum::<f64>() * 1e3;
    assert!(prints_as(total, 1119.7694, 4), "total {total}");
}

#[test]
fn scaling_is_conservative_and_mass_closes() {
    let a = composition(35.0);
    let b = composition(17.5);
    let z = composition(0.0);
    for i in 0..N_SOLUTES {
        assert!(rel(b[i], a[i] * 0.5, 1e-14));
        assert_eq!(z[i], 0.0);
        // Ratios to chloride are the same at any salinity.
        let c = composition(41.0);
        assert!(rel(c[i] / c[Sol::Cl as usize], a[i] / a[Sol::Cl as usize], 1e-13));
    }
    // sum n_j M_j (g/kg) = S_R at S_R = 35.16504.
    let m: f64 = composition_sr(S_R).iter().zip(REFERENCE.iter()).map(|(n, s)| n * s.molar_mass).sum();
    assert!(near(m, S_R, 2e-6), "mass {m}");
    assert!(near(reference_salinity(35.0), 35.165_04, 1e-12));
}

#[test]
fn the_reference_agrees_with_the_guides_standard_mean_composition() {
    // Dickson et al. 2007 ch. 5 Table 3 (S = 35, mol/kg-soln, 5 places), a
    // different recipe (chlorinity ratios); the major ions agree to within
    // 1e-5 mol/kg (the printed rounding, 5e-6, plus 5e-6 from the recipes)
    // except sodium, which that recipe takes "from charge balance" and which
    // sits 9e-5 mol/kg (0.02 %) higher.
    let n = composition(35.0);
    for (sol, want) in [
        (Sol::Cl, 0.54586),
        (Sol::SO4, 0.02824),
        (Sol::Br, 0.00084),
        (Sol::F, 0.00007),
        (Sol::Mg, 0.05282),
        (Sol::Ca, 0.01028),
        (Sol::K, 0.01021),
        (Sol::Sr, 0.00009),
    ] {
        assert!(near(n[sol as usize], want, 1e-5), "{:?}: {} vs {want}", sol, n[sol as usize]);
    }
    assert!(near(n[Sol::Na as usize], 0.46906, 1e-4));
    // Total boron: Table 2's 0.000416 (Uppstrom) vs the Reference's 0.000415.
    assert!(near(boron_total(35.0), 0.000416, 2e-6));
    // Ionic strength, Table 3: 0.69734 mol/kg-soln.
    assert!(near(ionic_strength(35.0), 0.69734, 2e-4), "I = {}", ionic_strength(35.0));
    assert_eq!(calcium(35.0), n[Sol::Ca as usize]);
    assert_eq!(sulfate_total(35.0), n[Sol::SO4 as usize]);
    assert_eq!(fluoride_total(35.0), n[Sol::F as usize]);
}

// ---- Equilibrium constants -------------------------------------------------

#[test]
fn every_check_value_the_guide_prints_for_its_constants() {
    let (t, s) = (T25, 35.0);
    // "At S = 35 and t = 25 degC (298.15 K), ..." in each case, to the
    // precision the Guide prints.
    assert!(prints_as(ln_k0(t, s), -3.5617, 4), "{}", ln_k0(t, s));
    assert!(prints_as(log10_k1(t, s), -5.8472, 4), "{}", log10_k1(t, s));
    assert!(prints_as(log10_k2(t, s), -8.9660, 4), "{}", log10_k2(t, s));
    assert!(prints_as(ln_kb(t, s), -19.7964, 4), "{}", ln_kb(t, s));
    assert!(prints_as(ln_ks(t, s), -2.30, 2), "{}", ln_ks(t, s));
    assert!(prints_as(ln_kf(t, s), -6.09, 2), "{}", ln_kf(t, s));
    assert!(prints_as(ln_kw(t, s), -30.434, 3), "{}", ln_kw(t, s));
    // Section 5: B(CO2, 298.15 K) = -123.2 cm3/mol; delta(CO2-air) = 22.5.
    assert!(prints_as(virial_b(t), -123.2, 1), "{}", virial_b(t));
    assert!(prints_as(virial_delta(t), 22.5, 1), "{}", virial_delta(t));
    // Eq. 34's I/m0 at S = 35 against the 0.72275 mol/kg-H2O its Table 3
    // sums from the species (eq. 34 is a fit, 1.3e-5 above).
    assert!(near(ionic_strength_guide(35.0), 0.72275, 2e-5));
}

#[test]
fn constants_off_the_check_point_match_the_independent_python() {
    // (T, S, K0, K1, K2, KB, KS, KF, KW)
    for (t, s, k0, k1, k2, kb, ks, kf, kw) in [
        (278.15, 35.0, 5.213100093352e-02, 8.881085639214e-07, 5.013966511211e-10, 1.430918441540e-09, 2.263363905271e-01, 2.791641016891e-03, 8.550111663792e-15),
        (303.15, 20.0, 2.711963573025e-02, 1.302072417934e-06, 8.675148931952e-10, 2.223320364980e-09, 6.691086198354e-02, 1.835328639960e-03, 6.602483804484e-14),
        (288.15, 30.0, 3.852166564407e-02, 1.095713443608e-06, 6.582852605649e-10, 1.796338804134e-09, 1.334394691347e-01, 2.384214639117e-03, 2.185678751830e-14),
    ] {
        let k = constants(t, s);
        for (name, got, want) in [
            ("K0", k.k0, k0),
            ("K1", k.k1, k1),
            ("K2", k.k2, k2),
            ("KB", k.kb, kb),
            ("KS", k.ks, ks),
            ("KF", k.kf, kf),
            ("KW", k.kw, kw),
        ] {
            assert!(rel(got, want, 1e-9), "{name} at {t} K S {s}: {got} vs {want}");
        }
    }
}

#[test]
fn constants_move_the_way_chemistry_says() {
    // CO2 is more soluble cold; the acids and water dissociate more warm.
    let (c, w) = (constants(278.15, 35.0), constants(303.15, 35.0));
    assert!(c.k0 > w.k0);
    assert!(c.k1 < w.k1 && c.k2 < w.k2 && c.kb < w.kb && c.kw < w.kw);
    // K1 >> K2; pKw near 13.2 on this scale at S = 35, 25 degC.
    let k = constants(T25, 35.0);
    assert!(k.k1 > 1e3 * k.k2);
    let pkw = -log10(k.kw);
    assert!(near(pkw, 13.217, 0.01), "pKw {pkw}");
}

// ---- Mucci 1983 ------------------------------------------------------------

#[test]
fn mucci_printed_values_for_pure_water_and_the_aragonite_offset() {
    // Table 5: pK0c = 8.48 +/- 0.02 at 25 degC (eq. 10 gives 8.4798).
    assert!(near(-log10_ksp_calcite_pure(T25), 8.48, 0.005), "{}", -log10_ksp_calcite_pure(T25));
    assert!(near(-log10_ksp_calcite_pure(T25), 8.4798, 5e-5));
    // eq. 17: pK0a = 8.3038 at 25 degC (the source's recomputation).
    assert!(near(-log10_ksp_aragonite_pure(T25), 8.3038, 5e-5), "{}", -log10_ksp_aragonite_pure(T25));
    // eq. 16: log K0a - log K0c = -0.0385 + 63.974/T, i.e. K0a/K0c = 1.5 at 25 degC.
    for t in [278.15, 298.15, 313.15] {
        let d = log10_ksp_aragonite_pure(t) - log10_ksp_calcite_pure(t);
        assert!(near(d, -0.0385 + 63.974 / t, 1e-9));
    }
    let ratio = libm::exp10(log10_ksp_aragonite_pure(T25) - log10_ksp_calcite_pure(T25));
    assert!(near(ratio, 1.5, 0.005), "ratio {ratio}");
}

#[test]
fn mucci_stoichiometric_products_at_s35_match_the_recomputed_values() {
    // carbonate-constants.md B4: recomputed from eq. 10, 17 + Table 7,
    // x 1e-7 mol^2/kg^2, to the 3 figures printed there.
    for (t, c, a) in [(278.15, 4.31, 6.82), (298.15, 4.27, 6.48), (313.15, 4.11, 5.90)] {
        assert!(near(ksp_calcite(t, 35.0) * 1e7, c, 0.005), "calcite {t}: {}", ksp_calcite(t, 35.0) * 1e7);
        assert!(near(ksp_aragonite(t, 35.0) * 1e7, a, 0.005), "aragonite {t}: {}", ksp_aragonite(t, 35.0) * 1e7);
    }
    // Independent Python, full digits.
    assert!(rel(ksp_calcite(298.15, 20.0), 2.171640204391e-07, 1e-9));
    assert!(rel(ksp_aragonite(298.15, 20.0), 3.497178412555e-07, 1e-9));
}

#[test]
fn mucci_measured_constants_lie_within_the_fit_scatter() {
    // Table 3 (calcite) and Table 4 (aragonite): S (per mil), T (degC),
    // measured K*sp x 1e-7. The fits are good to a few percent (sigma 0.010
    // and 0.009 in log10, i.e. 2.3 % and 2.1 %; the extract finds the
    // worst cell, aragonite at S 15 / 25 degC, 6.7 % off).
    let calcite = [
        (44.0, 25.0, 5.55),
        (35.0, 5.0, 4.41),
        (35.0, 25.0, 4.30),
        (35.0, 40.0, 4.11),
        (25.0, 5.0, 2.90),
        (25.0, 25.0, 2.76),
        (15.0, 5.0, 1.64),
        (15.0, 25.0, 1.52),
        (5.0, 5.0, 0.540),
        (5.0, 25.0, 0.489),
    ];
    let aragonite = [
        (44.0, 25.0, 8.48),
        (35.0, 5.0, 6.82),
        (35.0, 25.0, 6.65),
        (35.0, 40.0, 5.90),
        (25.0, 5.0, 4.74),
        (25.0, 25.0, 4.41),
        (15.0, 5.0, 2.94),
        (15.0, 25.0, 2.43),
        (5.0, 5.0, 0.987),
        (5.0, 25.0, 0.861),
    ];
    let mut worst: f64 = 0.0;
    for (s, tc, meas) in calcite {
        let got = ksp_calcite(tc + 273.15, s) * 1e7;
        let e = (got / meas - 1.0).abs();
        worst = worst.max(e);
        assert!(e < 0.07, "calcite S {s} {tc} C: {got} vs {meas}");
    }
    for (s, tc, meas) in aragonite {
        let got = ksp_aragonite(tc + 273.15, s) * 1e7;
        let e = (got / meas - 1.0).abs();
        worst = worst.max(e);
        assert!(e < 0.07, "aragonite S {s} {tc} C: {got} vs {meas}");
    }
    println!("Mucci fits vs his measured tables: worst cell {:.1} %", worst * 100.0);
    // Aragonite is the more soluble form everywhere in his range.
    for s in [5.0, 20.0, 35.0, 44.0] {
        for tc in [5.0, 25.0, 40.0] {
            assert!(ksp_aragonite(tc + 273.15, s) > ksp_calcite(tc + 273.15, s));
        }
    }
}

// ---- Carbonate speciation --------------------------------------------------

/// Surface-ocean-like case, mol/kg: DIC 2000, TA 2300 umol/kg, 25 degC, S 35.
fn surface() -> Carbonate {
    speciate(2.0e-3, 2.3e-3, T25, 35.0).expect("surface seawater speciates")
}

#[test]
fn a_typical_surface_seawater_is_supersaturated_in_calcite() {
    let c = surface();
    println!(
        "surface seawater (DIC 2000, TA 2300 umol/kg, 25 C, S 35): pH_T {:.4}  CO2* {:.3} HCO3- {:.2} CO3-- {:.2} umol/kg  fCO2 {:.2} pCO2 {:.2} uatm  Omega calcite {:.3} aragonite {:.3}",
        c.ph,
        c.co2 * 1e6,
        c.hco3 * 1e6,
        c.co3 * 1e6,
        c.fco2 * 1e6,
        c.pco2 * 1e6,
        c.omega_calcite,
        c.omega_aragonite
    );
    assert!(c.omega_calcite > 1.0 && c.omega_aragonite > 1.0);
    assert!(c.omega_aragonite < c.omega_calcite);
    // Ocean-surface sanity: pH about 8, pCO2 a few hundred uatm, carbonate
    // ion 0.2 mmol/kg, Omega calcite several.
    assert!(c.ph > 7.9 && c.ph < 8.2);
    assert!(c.pco2 > 300e-6 && c.pco2 < 500e-6);
    assert!(c.co3 > 1.5e-4 && c.co3 < 3e-4);
    assert!(c.omega_calcite > 3.0 && c.omega_calcite < 8.0);
    // Omega is [Ca][CO3]/Ksp with Ca from the scaled reference composition.
    let om = calcium(35.0) * c.co3 / ksp_calcite(T25, 35.0);
    assert_eq!(c.omega_calcite, om);
    // fCO2 is [CO2*]/K0; pCO2 is larger by 1/phi where phi < 1 (about 0.997).
    let k = constants(T25, 35.0);
    assert!(rel(c.fco2, c.co2 / k.k0, 1e-14));
    let phi = fugacity_coefficient(T25, 1.0);
    assert!(phi < 1.0 && phi > 0.995, "phi {phi}");
    assert!(rel(c.pco2, c.fco2 / phi, 1e-14));
    assert!(c.pco2 > c.fco2);
}

#[test]
fn speciation_matches_the_independent_python() {
    // (DIC, TA, T, S, pH_T, [CO2*], [HCO3-], [CO3--], fCO2 atm, pCO2 atm, Omega_c, Omega_a)
    for (dic, ta, t, s, ph, co2, hco3, co3, fco2, pco2, oc, oa) in [
        (2.0e-3, 2.3e-3, 298.15, 35.0, 8.046013973587801, 1.1230802257737411e-05, 0.0017753004314804267, 0.00021346876626183574, 0.00039556385643127554, 0.00039682956648078813, 5.137448848304595, 3.386269702960858),
        (2.0e-3, 2.3e-3, 278.15, 35.0, 8.35871789326102, 8.807236124551946e-06, 0.001786584621033641, 0.00020460814284180664, 0.0001689443127282963, 0.00016964155621321765, 4.882280725203209, 3.08276557282821),
        (1.9e-3, 2.2e-3, 303.15, 35.0, 7.987096597851803, 1.108417977039105e-05, 0.001677723152977403, 0.00021119266725220604, 0.00044034910833449104, 0.000441675513560558, 5.132085521453705, 3.43769472736452),
        (2.0e-3, 2.4e-3, 298.15, 20.0, 8.41264613178209, 5.471910243373356e-06, 0.0016801466917748414, 0.0003143813979817852, 0.00017826264510337317, 0.00017883304307500695, 8.505718542505974, 5.281789538625976),
    ] {
        let c = speciate(dic, ta, t, s).unwrap();
        for (name, got, want) in [
            ("pH", c.ph, ph),
            ("CO2*", c.co2, co2),
            ("HCO3-", c.hco3, hco3),
            ("CO3--", c.co3, co3),
            ("fCO2", c.fco2, fco2),
            ("pCO2", c.pco2, pco2),
            ("Omega calcite", c.omega_calcite, oc),
            ("Omega aragonite", c.omega_aragonite, oa),
        ] {
            assert!(rel(got, want, 1e-8), "{name} at {t} K S {s}: {got} vs {want}");
        }
    }
}

#[test]
fn the_guides_table_3_species_come_out_at_its_printed_precision() {
    // Table 3 (S = 35, 25 degC): TA 2400 umol/kg, pH 8.1, carbon species
    // CO2* 0.00001, HCO3- 0.00177, CO3 2- 0.00026 (DIC = their sum, 0.00204),
    // B(OH)4- 0.00010, B(OH)3 0.00032, OH- 0.00001 mol/kg-soln. Table 3 was
    // computed with an unnamed set of constants; ours (Lueker K1/K2) put the
    // five carbon/borate/hydroxide species inside the printed rounding
    // (5e-6) and pH at 8.126 against the 8.1 it was built at. B(OH)3 is
    // 1e-5 low: that table rounds B(OH)4- to 0.00010 where ours is 0.000105.
    let c = speciate(0.00204, 0.0024, T25, 35.0).unwrap();
    println!(
        "Guide Table 3 case: pH {:.4}  CO2* {:.2e} HCO3- {:.5} CO3-- {:.5} B(OH)4- {:.6} B(OH)3 {:.6} OH- {:.2e}",
        c.ph, c.co2, c.hco3, c.co3, c.boh4, c.boh3, c.oh
    );
    assert!(near(c.ph, 8.1, 0.03));
    for (got, want, tol) in [
        (c.co2, 0.00001, 5e-6),
        (c.hco3, 0.00177, 5e-6),
        (c.co3, 0.00026, 5e-6),
        (c.boh4, 0.00010, 5e-6),
        (c.oh, 0.00001, 5e-6),
        (c.boh3, 0.00032, 1e-5),
    ] {
        assert!(near(got, want, tol), "{got} vs {want}");
    }
}

#[test]
fn the_reference_sample_speciates_to_its_own_carbonate_species() {
    // Table D.3's carbonate species (HCO3-, CO3 2-, CO2, B(OH)4-, OH-) at
    // 25 degC are a seawater in equilibrium: speciating from the DIC and TA
    // they add up to must give them back (X is printed to 4-5 figures, and
    // to 2 for CO2, so 1 % - 3 %).
    let n = composition(35.0);
    let g = |s: Sol| n[s as usize];
    let dic = g(Sol::HCO3) + g(Sol::CO3) + g(Sol::CO2);
    let ta = g(Sol::HCO3) + 2.0 * g(Sol::CO3) + g(Sol::BOH4) + g(Sol::OH);
    let c = speciate(dic, ta, T25, 35.0).unwrap();
    println!(
        "Reference sample: DIC {:.4} TA {:.4} mmol/kg -> pH_T {:.4}; HCO3- {:.4} (ref {:.4}) CO3-- {:.4} ({:.4}) CO2* {:.4} ({:.4}) B(OH)4- {:.4} ({:.4}) mmol/kg",
        dic * 1e3, ta * 1e3, c.ph, c.hco3 * 1e3, g(Sol::HCO3) * 1e3, c.co3 * 1e3, g(Sol::CO3) * 1e3, c.co2 * 1e3, g(Sol::CO2) * 1e3, c.boh4 * 1e3, g(Sol::BOH4) * 1e3
    );
    assert!(rel(c.hco3, g(Sol::HCO3), 0.01));
    assert!(rel(c.co3, g(Sol::CO3), 0.01));
    assert!(rel(c.co2, g(Sol::CO2), 0.03));
    assert!(rel(c.boh4, g(Sol::BOH4), 0.015));
    assert!(rel(c.oh, g(Sol::OH), 0.03));
    assert!(near(c.ph, 8.108, 0.005));
}

#[test]
fn species_rebuild_the_alkalinity_and_obey_the_mass_actions() {
    for (dic, ta, t, s) in [
        (2.0e-3, 2.3e-3, 298.15, 35.0),
        (2.2e-3, 2.4e-3, 275.15, 34.0),
        (1.8e-3, 2.1e-3, 303.15, 38.0),
        (2.1e-3, 2.25e-3, 288.15, 25.0),
        (0.0, 2.3e-3, 298.15, 35.0),
        (4.0e-3, 2.3e-3, 298.15, 35.0),
    ] {
        let c = speciate(dic, ta, t, s).unwrap();
        // Round trip: TA from the species is the TA that went in; DIC too.
        assert!(near(alkalinity_of(&c), ta, 1e-12), "TA {} vs {ta}", alkalinity_of(&c));
        assert!(near(dic_of(&c), dic, 1e-15));
        let k = constants(t, s);
        assert!(rel(c.h * c.hco3 / c.co2, k.k1, 1e-10) || dic == 0.0);
        assert!(rel(c.h * c.co3 / c.hco3, k.k2, 1e-10) || dic == 0.0);
        assert!(rel(c.h * c.boh4 / c.boh3, k.kb, 1e-10));
        assert!(rel(c.h * c.oh, k.kw, 1e-10));
        assert!(rel(c.h_free * c.so4 / c.hso4, k.ks, 1e-10));
        assert!(rel(c.h * (fluoride_total(s) - c.hf) / c.hf, k.kf, 1e-10));
        // pH is -log10 [H+]; the total scale sits just under the free one.
        assert!(near(c.ph, -log10(c.h), 1e-15));
        assert!(near(c.h, c.h_free + c.hso4, 1e-20));
        assert!(c.h > c.h_free);
        // Totals are conserved.
        assert!(rel(c.boh3 + c.boh4, boron_total(s), 1e-12));
        assert!(rel(c.so4 + c.hso4, sulfate_total(s), 1e-12));
        // Rebuilding DIC and TA, then speciating again, gives the same pH.
        if dic > 0.0 {
            let again = speciate(dic_of(&c), alkalinity_of(&c), t, s).unwrap();
            assert!(rel(again.h, c.h, 1e-12));
        }
    }
}

#[test]
fn the_carbonate_system_responds_the_right_way() {
    let base = surface();
    // More DIC at fixed TA: lower pH, more CO2 and pCO2, less carbonate ion.
    let more = speciate(2.1e-3, 2.3e-3, T25, 35.0).unwrap();
    assert!(more.ph < base.ph && more.pco2 > base.pco2 && more.co3 < base.co3);
    assert!(more.omega_calcite < base.omega_calcite);
    // More TA at fixed DIC: higher pH, more carbonate ion, higher Omega.
    let alk = speciate(2.0e-3, 2.4e-3, T25, 35.0).unwrap();
    assert!(alk.ph > base.ph && alk.co3 > base.co3 && alk.omega_calcite > base.omega_calcite);
    // Warmer at fixed DIC and TA: more pCO2, lower pH.
    let warm = speciate(2.0e-3, 2.3e-3, 303.15, 35.0).unwrap();
    assert!(warm.pco2 > base.pco2 && warm.ph < base.ph);
    // Undersaturated water exists: low carbonate ion (DIC 2300, TA 2300).
    let acid = speciate(2.3e-3, 2.3e-3, 278.15, 35.0).unwrap();
    assert!(acid.omega_aragonite < 1.0, "Omega a {}", acid.omega_aragonite);
}

#[test]
fn speciation_refuses_what_has_no_solution_and_repeats_exactly() {
    assert!(speciate(2.0e-3, 100.0, T25, 35.0).is_none());
    assert!(speciate(2.0e-3, -100.0, T25, 35.0).is_none());
    assert!(speciate(-1e-3, 2.3e-3, T25, 35.0).is_none());
    assert!(speciate(2.0e-3, f64::NAN, T25, 35.0).is_none());
    assert!(speciate(2.0e-3, 2.3e-3, 0.0, 35.0).is_none());
    // Fresh-ish water: alkalinity of 1 mmol/kg at S = 0.5 still solves.
    assert!(speciate(1.0e-3, 1.0e-3, T25, 0.5).is_some());
    // Bit-for-bit repeatable.
    assert_eq!(speciate(2.0e-3, 2.3e-3, T25, 35.0), speciate(2.0e-3, 2.3e-3, T25, 35.0));
}

#[test]
fn omega_is_one_at_the_solubility_product() {
    let (ca, ksp) = (calcium(35.0), ksp_calcite(T25, 35.0));
    let co3_sat = ksp / ca;
    assert!(near(omega(ca, co3_sat, ksp), 1.0, 1e-14));
    // Saturation carbonate ion at S 35, 25 degC: about 42 umol/kg for calcite.
    assert!(near(co3_sat * 1e6, 41.55, 0.1), "{}", co3_sat * 1e6);
}
