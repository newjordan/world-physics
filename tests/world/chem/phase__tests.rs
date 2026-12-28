use super::*;

fn count(p: Phase, e: El) -> u32 {
    formula(p).iter().filter(|&&(x, _)| x == e).map(|&(_, n)| n).sum()
}

#[test]
fn phases_list_every_phase_once_in_order() {
    assert_eq!(PHASES.len(), N_PHASES);
    for (i, &p) in PHASES.iter().enumerate() {
        assert_eq!(p as usize, i, "{}", name(p));
    }
    for (i, &p) in PHASES.iter().enumerate() {
        for &q in &PHASES[i + 1..] {
            assert_ne!(name(p), name(q));
        }
    }
}

#[test]
fn formulas_are_whole_counts_in_element_order_with_weighed_elements() {
    for &p in PHASES.iter() {
        let f = formula(p);
        assert!(!f.is_empty(), "{}", name(p));
        for w in f.windows(2) {
            assert!(w[0].0 < w[1].0, "{}: elements out of El order or repeated", name(p));
        }
        for &(e, n) in f {
            assert!(n > 0, "{}", name(p));
            assert!(atomic_weight(e).is_some(), "{}: {:?} has no read atomic weight", name(p), e);
        }
    }
}

#[test]
fn every_formula_charge_balances_to_zero() {
    for &p in PHASES.iter() {
        assert_eq!(charge_balance(p), 0, "{}", name(p));
    }
}

#[test]
fn iron_valences_are_explicit() {
    // magnetite Fe3O4: one Fe2+ and two Fe3+.
    assert_eq!(count(Phase::Magnetite, El::Fe), 3);
    assert_eq!(ferric(Phase::Magnetite), 2);
    // hematite and goethite are all Fe3+; the silicates, ilmenite and pyrite
    // are all Fe2+.
    assert_eq!(ferric(Phase::Hematite), count(Phase::Hematite, El::Fe));
    assert_eq!(ferric(Phase::Goethite), count(Phase::Goethite, El::Fe));
    for p in [Phase::Fayalite, Phase::Ferrosilite, Phase::Hedenbergite, Phase::Annite, Phase::Ilmenite, Phase::Pyrite] {
        assert_eq!(ferric(p), 0, "{}", name(p));
    }
    // no phase has more Fe3+ than iron.
    for &p in PHASES.iter() {
        assert!(ferric(p) <= count(p, El::Fe), "{}", name(p));
    }
}

#[test]
fn smectite_is_the_printed_formula_times_one_hundred() {
    // Palandri & Kharaka 2004 Table 29 note e:
    // K0.04Ca0.5(Al2.8Fe0.53Mg0.7)(Si7.65Al0.35)O20(OH)4, x 100.
    let want = [
        (El::H, 400),
        (El::O, 2400),
        (El::Mg, 70),
        (El::Al, 315),
        (El::Si, 765),
        (El::K, 4),
        (El::Ca, 50),
        (El::Fe, 53),
    ];
    assert_eq!(formula(Phase::Smectite).len(), want.len());
    for &(e, n) in &want {
        assert_eq!(count(Phase::Smectite, e), n, "{:?}", e);
    }
    // 100 is the smallest multiple: the hundredths (Fe 0.53) need it.
    let g = want.iter().map(|&(_, n)| n).fold(0, gcd);
    assert_eq!(g, 1);
    // the printed formula balances only with mixed iron: 45 Fe3+ + 8 Fe2+.
    assert_eq!(ferric(Phase::Smectite), 45);
}

fn gcd(a: u32, b: u32) -> u32 {
    if b == 0 { a } else { gcd(b, a % b) }
}

#[test]
fn a_reaction_balances_by_adding_formula_rows() {
    // forsterite + quartz = enstatite (ds62 writes enstatite as Mg2Si2O6).
    for &e in crate::world::matter::ELS.iter() {
        let lhs = count(Phase::Forsterite, e) + count(Phase::Quartz, e);
        assert_eq!(lhs, count(Phase::Enstatite, e), "{:?}", e);
    }
    // calcite and aragonite are polymorphs: one formula.
    assert_eq!(formula(Phase::Calcite), formula(Phase::Aragonite));
}

/// Robie & Hemingway 1995 printed formula weights (molar-volumes.md Table 2),
/// and how many R&H formulas make our formula unit: enstatite and
/// ferrosilite are per MgSiO3 and FeSiO3 there, two of them in the ds62 unit.
/// Fluorapatite (504.302) is not representable (no fluorine in `El`); the
/// hydroxylapatite row is the one checked.
const RH_WEIGHT: [(Phase, f64, f64); 30] = [
    (Phase::Forsterite, 140.693, 1.0),
    (Phase::Fayalite, 203.777, 1.0),
    (Phase::Enstatite, 100.389, 2.0),
    (Phase::Ferrosilite, 131.931, 2.0),
    (Phase::Diopside, 216.550, 1.0),
    (Phase::Hedenbergite, 248.092, 1.0),
    (Phase::Albite, 262.223, 1.0),
    (Phase::Anorthite, 278.207, 1.0),
    (Phase::KFeldspar, 278.332, 1.0),
    (Phase::Quartz, 60.084, 1.0),
    (Phase::Muscovite, 398.308, 1.0),
    (Phase::Phlogopite, 417.260, 1.0),
    (Phase::Annite, 511.886, 1.0),
    (Phase::Tremolite, 812.366, 1.0),
    (Phase::Magnetite, 231.539, 1.0),
    (Phase::Ilmenite, 151.725, 1.0),
    (Phase::Hematite, 159.692, 1.0),
    (Phase::Goethite, 88.854, 1.0),
    (Phase::Gibbsite, 78.004, 1.0),
    (Phase::Kaolinite, 258.160, 1.0),
    (Phase::Calcite, 100.087, 1.0),
    (Phase::Aragonite, 100.087, 1.0),
    (Phase::Dolomite, 184.401, 1.0),
    (Phase::Gypsum, 172.172, 1.0),
    (Phase::Anhydrite, 136.142, 1.0),
    (Phase::Halite, 58.442, 1.0),
    (Phase::Sylvite, 74.551, 1.0),
    (Phase::Pyrite, 119.979, 1.0),
    (Phase::Apatite, 502.311, 1.0),
    // epsomite, MgSO4.7H2O (robie-hemingway.txt line 1685; the text layer
    // reads the name "EPSCIUTE").
    (Phase::Epsomite, 246.476, 1.0),
];

#[test]
fn molar_masses_match_robie_hemingway_formula_weights() {
    // CIAAW 2024 abridged weights (5 significant figures) against R&H's 1995
    // weights: every phase comes out light by 0.001 to 0.016 g/mol (ilmenite
    // worst, then pyrite, tremolite, annite), the older weights of Ti, S, Fe
    // and H being a little higher. The bound is 0.02, not 0.01, for that
    // reason; it is a judgment, set from the measured spread.
    let mut worst = (0.0f64, Phase::Quartz);
    for &(p, rh, units) in RH_WEIGHT.iter() {
        let d = molar_mass(p) - rh * units;
        if d.abs() > worst.0 {
            worst = (d.abs(), p);
        }
        assert!(d.abs() < 0.02, "{}: {} vs {}", name(p), molar_mass(p), rh * units);
    }
    println!("largest molar-mass difference from R&H: {:.4} g/mol ({})", worst.0, name(worst.1));
}

#[test]
fn molar_mass_is_the_sum_of_atomic_weights() {
    // quartz SiO2 = 28.085 + 2 x 15.999 (the same figure oxide.rs's SiO2 has).
    assert!((molar_mass(Phase::Quartz) - 60.083).abs() < 1e-9);
    // calcite CaCO3 = 40.078 + 12.011 + 3 x 15.999.
    assert!((molar_mass(Phase::Calcite) - 100.086).abs() < 1e-9);
    // organic CH2O = 12.011 + 2 x 1.0080 + 15.999.
    assert!((molar_mass(Phase::Organic) - 30.026).abs() < 1e-9);
}

/// ds62 V298 in cm3/mol (molar-volumes.md Table 1, the file's J/bar x 10).
const DS62_V: [(Phase, f64); 26] = [
    (Phase::Forsterite, 43.66),
    (Phase::Fayalite, 46.31),
    (Phase::Enstatite, 62.62),
    (Phase::Ferrosilite, 65.92),
    (Phase::Diopside, 66.19),
    (Phase::Hedenbergite, 67.95),
    (Phase::Albite, 100.67),
    (Phase::Anorthite, 100.79),
    (Phase::KFeldspar, 108.71),
    (Phase::Quartz, 22.69),
    (Phase::Muscovite, 140.83),
    (Phase::Phlogopite, 149.64),
    (Phase::Annite, 154.32),
    (Phase::Tremolite, 272.70),
    (Phase::Magnetite, 44.52),
    (Phase::Ilmenite, 31.69),
    (Phase::Hematite, 30.27),
    (Phase::Goethite, 20.82),
    (Phase::Kaolinite, 99.34),
    (Phase::Calcite, 36.89),
    (Phase::Aragonite, 34.15),
    (Phase::Dolomite, 64.29),
    (Phase::Anhydrite, 45.94),
    (Phase::Halite, 27.02),
    (Phase::Sylvite, 37.52),
    (Phase::Pyrite, 23.94),
];

/// R&H V298 in cm3/mol (molar-volumes.md Table 2) for the phases ds62 lacks.
const RH_V_ONLY: [(Phase, f64); 4] = [
    (Phase::Gibbsite, 31.96),
    (Phase::Gypsum, 74.69),
    // hydroxylapatite
    (Phase::Apatite, 159.60),
    // epsomite: Table 2 as robie-hemingway.txt line 1685 prints it, not
    // copied into molar-volumes.md.
    (Phase::Epsomite, 146.80),
];

#[test]
fn molar_volumes_equal_the_source_values() {
    for &(p, v) in DS62_V.iter() {
        assert_eq!(molar_volume(p), Some(v), "{}", name(p));
    }
    for &(p, v) in RH_V_ONLY.iter() {
        assert_eq!(molar_volume(p), Some(v), "{}", name(p));
    }
}

#[test]
fn phases_without_a_source_volume_have_none() {
    let none: Vec<Phase> = PHASES.iter().copied().filter(|&p| molar_volume(p).is_none()).collect();
    // The four of before, then the two LLNL minerals (their compositions are
    // not R&H's analcime or any ds62 clay) and the seven evaporite salts that
    // neither ds62 nor R&H Table 2 lists (epsomite is the eighth, with a
    // volume).
    assert_eq!(
        none,
        vec![
            Phase::Opal,
            Phase::Smectite,
            Phase::Illite,
            Phase::Organic,
            Phase::MontmorCa,
            Phase::Analcime,
            Phase::Glauberite,
            Phase::Polyhalite,
            Phase::Hexahydrite,
            Phase::Kieserite,
            Phase::Carnallite,
            Phase::Bischofite,
            Phase::Kainite,
        ]
    );
    for &p in PHASES.iter() {
        if let Some(v) = molar_volume(p) {
            assert!(v > 0.0, "{}", name(p));
        }
        assert_eq!(density(p).is_some(), molar_volume(p).is_some(), "{}", name(p));
    }
}

/// R&H V298 where ds62 also has the phase (Table 2), per R&H formula; the
/// last number is how many R&H formulas make ours.
const RH_V_BOTH: [(Phase, f64, f64); 26] = [
    (Phase::Forsterite, 43.65, 1.0),
    (Phase::Fayalite, 46.31, 1.0),
    (Phase::Enstatite, 31.31, 2.0),
    (Phase::Ferrosilite, 33.00, 2.0),
    (Phase::Diopside, 66.09, 1.0),
    (Phase::Hedenbergite, 67.95, 1.0),
    (Phase::Albite, 100.07, 1.0),
    (Phase::Anorthite, 100.79, 1.0),
    (Phase::KFeldspar, 108.72, 1.0),
    (Phase::Quartz, 22.69, 1.0),
    (Phase::Muscovite, 140.81, 1.0),
    (Phase::Phlogopite, 149.65, 1.0),
    (Phase::Annite, 154.30, 1.0),
    (Phase::Tremolite, 272.90, 1.0),
    (Phase::Magnetite, 44.52, 1.0),
    (Phase::Ilmenite, 31.69, 1.0),
    (Phase::Hematite, 30.27, 1.0),
    (Phase::Goethite, 20.82, 1.0),
    (Phase::Kaolinite, 99.34, 1.0),
    (Phase::Calcite, 36.93, 1.0),
    (Phase::Aragonite, 34.15, 1.0),
    (Phase::Dolomite, 64.34, 1.0),
    (Phase::Anhydrite, 46.01, 1.0),
    (Phase::Halite, 27.02, 1.0),
    (Phase::Sylvite, 37.52, 1.0),
    (Phase::Pyrite, 23.94, 1.0),
];

#[test]
fn ds62_volumes_agree_with_robie_hemingway() {
    // molar-volumes.md: the two sources agree within about 0.35 cm3 for every
    // phase except low albite (0.60 here). The bound 0.61 is that spread.
    for &(p, rh, units) in RH_V_BOTH.iter() {
        let ours = molar_volume(p).unwrap();
        assert!((ours - rh * units).abs() < 0.61, "{}: {} vs {}", name(p), ours, rh * units);
    }
}

#[test]
fn densities_are_sane() {
    // Judgment, not source constants: the bounds are the ranges the minerals
    // are known to fall in; they catch a formula/volume unit mix-up (a factor
    // of two) and nothing finer.
    let bounds = [
        (Phase::Forsterite, 3.1, 3.4),
        (Phase::Quartz, 2.6, 2.7),
        (Phase::Calcite, 2.65, 2.8),
        (Phase::Albite, 2.55, 2.7),
    ];
    for &(p, lo, hi) in &bounds {
        let d = density(p).unwrap();
        println!("{:<12} {:.4} g/cm3  ({:.3} g/mol / {:.2} cm3/mol)", name(p), d, molar_mass(p), molar_volume(p).unwrap());
        assert!(d > lo && d < hi, "{}: {}", name(p), d);
    }
    for &p in PHASES.iter() {
        if let Some(d) = density(p) {
            println!("density {:<12} {:.3} g/cm3", name(p), d);
            assert!(d > 1.5 && d < 5.5, "{}: {}", name(p), d);
        }
    }
}

#[test]
fn montmor_ca_and_analcime_are_the_llnl_formulas_scaled_to_whole_counts() {
    // llnl.dat Montmor-Ca (line 13861): Ca.165 Mg.33 Al1.67 Si4 O10 (OH)2, x 200.
    let want = [(El::H, 400), (El::O, 2400), (El::Mg, 66), (El::Al, 334), (El::Si, 800), (El::Ca, 33)];
    assert_eq!(formula(Phase::MontmorCa).len(), want.len());
    for &(e, n) in &want {
        assert_eq!(count(Phase::MontmorCa, e), n, "{:?}", e);
    }
    // The printed counts are the whole ones over 200 (to the printed digits).
    for (e, printed) in [(El::Ca, 0.165), (El::Mg, 0.33), (El::Al, 1.67), (El::Si, 4.0)] {
        assert!((count(Phase::MontmorCa, e) as f64 / 200.0 - printed).abs() < 1e-12, "{:?}", e);
    }
    assert_eq!(count(Phase::MontmorCa, El::O), 200 * 12);
    assert_eq!(count(Phase::MontmorCa, El::H), 200 * 2);
    // 200 is the smallest multiple that makes every count whole (.165 = 33/200
    // needs it), so the row has no common factor.
    assert_eq!(want.iter().map(|&(_, n)| n).fold(0, gcd), 1);
    assert_eq!(ferric(Phase::MontmorCa), 0);
    // llnl.dat Analcime (line 10057): Na.96 Al.96 Si2.04 O6 . H2O, x 25.
    let want = [(El::H, 50), (El::O, 175), (El::Na, 24), (El::Al, 24), (El::Si, 51)];
    assert_eq!(formula(Phase::Analcime).len(), want.len());
    for &(e, n) in &want {
        assert_eq!(count(Phase::Analcime, e), n, "{:?}", e);
    }
    for (e, printed) in [(El::Na, 0.96), (El::Al, 0.96), (El::Si, 2.04)] {
        assert!((count(Phase::Analcime, e) as f64 / 25.0 - printed).abs() < 1e-12, "{:?}", e);
    }
    assert_eq!(count(Phase::Analcime, El::O), 25 * 7);
    assert_eq!(count(Phase::Analcime, El::H), 25 * 2);
    assert_eq!(want.iter().map(|&(_, n)| n).fold(0, gcd), 1);
    assert_eq!(ferric(Phase::Analcime), 0);
}

#[test]
fn the_evaporite_salts_are_the_pitzer_database_formulas() {
    // pitzer.dat reaction lines (the file's own spelling), as element counts
    // with the water of hydration in H and O.
    //   glauberite  Na2Ca(SO4)2                 320
    //   polyhalite  K2MgCa2(SO4)4:2H2O          404
    //   epsomite    MgSO4:7H2O                  303
    //   hexahydrite MgSO4:6H2O                  340
    //   kieserite   MgSO4:H2O                   356
    //   carnallite  KMgCl3:6H2O                 267
    //   bischofite  MgCl2:6H2O                  243
    //   kainite     KMgClSO4:3H2O               350
    let want: [(Phase, &[(El, u32)]); 8] = [
        (Phase::Glauberite, &[(El::O, 8), (El::Na, 2), (El::S, 2), (El::Ca, 1)]),
        (Phase::Polyhalite, &[(El::H, 4), (El::O, 18), (El::Mg, 1), (El::S, 4), (El::K, 2), (El::Ca, 2)]),
        (Phase::Epsomite, &[(El::H, 14), (El::O, 11), (El::Mg, 1), (El::S, 1)]),
        (Phase::Hexahydrite, &[(El::H, 12), (El::O, 10), (El::Mg, 1), (El::S, 1)]),
        (Phase::Kieserite, &[(El::H, 2), (El::O, 5), (El::Mg, 1), (El::S, 1)]),
        (Phase::Carnallite, &[(El::H, 12), (El::O, 6), (El::Mg, 1), (El::Cl, 3), (El::K, 1)]),
        (Phase::Bischofite, &[(El::H, 12), (El::O, 6), (El::Mg, 1), (El::Cl, 2)]),
        (Phase::Kainite, &[(El::H, 6), (El::O, 7), (El::Mg, 1), (El::S, 1), (El::Cl, 1), (El::K, 1)]),
    ];
    for (p, f) in want {
        assert_eq!(formula(p), f, "{}", name(p));
        assert_eq!(ferric(p), 0, "{}", name(p));
        assert_eq!(charge_balance(p), 0, "{}", name(p));
    }
    // The three magnesium sulphates differ by their water alone.
    for (a, b, dw) in [(Phase::Epsomite, Phase::Hexahydrite, 1), (Phase::Hexahydrite, Phase::Kieserite, 5)] {
        assert_eq!(count(a, El::H) - count(b, El::H), 2 * dw);
        assert_eq!(count(a, El::O) - count(b, El::O), dw);
        assert_eq!(count(a, El::S), count(b, El::S));
    }
    // Epsomite's R&H weight is the formula's (to the older weights' 0.01).
    assert!((molar_mass(Phase::Epsomite) - 246.476).abs() < 0.02);
    // R&H's volume gives a density near the textbook 1.68 g/cm3.
    let d = density(Phase::Epsomite).unwrap();
    assert!(d > 1.6 && d < 1.75, "{d}");
}
