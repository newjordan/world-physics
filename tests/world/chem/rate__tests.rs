use super::*;

const T25: f64 = 298.15;

/// a_H+ at a pH.
fn a_h(ph: f64) -> f64 {
    libm::pow(10.0, -ph)
}

fn close(a: f64, b: f64, rel: f64) -> bool {
    (a - b).abs() <= rel * b.abs()
}

fn log10(x: f64) -> f64 {
    libm::log10(x)
}

// ---- Palandri & Kharaka 2004 -------------------------------------------------

#[test]
fn forsterite_by_hand_at_25c_ph_5_7_9() {
    // Forsterite, Table 23: acid log k -6.85, E 67.2 kJ/mol, n 0.470; neutral
    // log k -10.64, E 79.0; no base mechanism. At 25 C the Arrhenius factor
    // exp[(-E/R)(1/T - 1/298.15)] is exactly 1, so the rate is the sum of
    //   10^log_k_acid x a_H^0.470  +  10^log_k_neutral.
    //
    // pH 5 (a_H = 1e-5):
    //   acid    = 10^-6.85 x (10^-5)^0.470 = 10^-6.85 x 10^-2.35 = 10^-9.20 = 6.30957e-10
    //   neutral = 10^-10.64 = 2.29087e-11
    //   sum     = 6.53866e-10 mol m^-2 s^-1
    // pH 7: acid = 10^(-6.85 - 3.29) = 10^-10.14 = 7.24436e-11; sum = 9.53523e-11
    // pH 9: acid = 10^(-6.85 - 4.23) = 10^-11.08 = 8.31764e-12; sum = 3.12263e-11
    let r = |ph: f64| pk_rate(Mineral::Forsterite, T25, a_h(ph), None, 0.0);
    assert!(close(r(5.0), 6.53866e-10, 1e-5), "{}", r(5.0));
    assert!(close(r(7.0), 9.53523e-11, 1e-5), "{}", r(7.0));
    assert!(close(r(9.0), 3.12263e-11, 1e-5), "{}", r(9.0));
}

// Rate at 25 C, Omega = 0, P(CO2) = 0.01 atm, at pH 5, 7, 9, for every mineral.
// Not a copy of the Rust rows: a separate script re-read each row from the
// Palandri & Kharaka source extract (palandri-kharaka2004.md, the table
// blocks), applied the oddity choices stated in `Mineral::mechanisms`, and
// evaluated the summed-mechanism law of their eq. 7 (forsterite above is the
// same arithmetic done once by hand). The 0.01 atm engages the carbonate
// mechanism of the four carbonates; no other mineral has one.
const AT_25C: [(Mineral, [f64; 3]); N_MINERAL] = [
    (Mineral::Albite, [8.163148908398e-13, 2.854303711348e-12, 3.559907319848e-11]),
    (Mineral::Oligoclase, [2.554614586008e-12, 1.580647027065e-12, 1.461921394661e-12]),
    (Mineral::Andesine, [5.988601124557e-12, 3.603719734864e-12, 3.406265349067e-12]),
    (Mineral::Labradorite, [2.230268770812e-11, 1.286244530962e-11, 1.233402056537e-11]),
    (Mineral::Bytownite, [1.628376610586e-10, 1.514618065945e-10, 1.513570975908e-10]),
    (Mineral::Anorthite, [7.864387867155e-10, 7.586195509276e-10, 7.585776382704e-10]),
    (Mineral::KFeldspar, [6.644762377546e-13, 4.169513470638e-13, 4.079058300494e-13]),
    (Mineral::Quartz, [5.602881802894e-14, 2.019917267912e-13, 1.661620814414e-12]),
    (Mineral::AmorphousSilica, [5.888436553556e-13, 5.888436553556e-13, 5.888436553556e-13]),
    (Mineral::AlphaCristobalite, [4.897788193684e-13, 4.897788193684e-13, 4.897788193684e-13]),
    (Mineral::BetaCristobalite, [7.244359600750e-13, 7.244359600750e-13, 7.244359600750e-13]),
    (Mineral::Nepheline, [7.096702620916e-09, 3.213653212106e-09, 3.850832792023e-09]),
    (Mineral::Leucite, [1.165961272892e-09, 1.193087472456e-09, 2.011842796317e-09]),
    (Mineral::Forsterite, [6.538660210079e-10, 9.535227253518e-11, 3.122631423870e-11]),
    (Mineral::Fayalite, [1.586478085654e-10, 1.743382511707e-12, 1.743382511707e-13]),
    (Mineral::Almandine, [8.414483579385e-11, 2.607898923275e-11, 4.750121975652e-11]),
    (Mineral::Grossular, [9.938544662212e-11, 2.074695138441e-11, 1.996056643204e-11]),
    (Mineral::Andradite, [8.304835759771e-11, 2.058358049417e-11, 1.995893272313e-11]),
    (Mineral::Kyanite, [3.453373487284e-17, 3.720730305854e-18, 3.631042366002e-18]),
    (Mineral::Staurolite, [1.929693473330e-12, 8.020359178442e-13, 1.262040581502e-12]),
    (Mineral::Epidote, [1.538972759203e-12, 1.167911782103e-12, 1.518159454264e-12]),
    (Mineral::Zoisite, [1.063095734448e-10, 1.630957344480e-11, 7.309573444802e-12]),
    (Mineral::Augite, [4.893452853750e-11, 2.976980023201e-12, 1.147377062741e-12]),
    (Mineral::Bronzite, [4.813645246233e-12, 2.136516069431e-12, 2.002341772813e-12]),
    (Mineral::Diopside, [1.307893482475e-10, 1.243982257916e-11, 7.940299107291e-12]),
    (Mineral::Enstatite, [1.145538657818e-12, 2.508020304038e-13, 1.943479657595e-13]),
    (Mineral::Jadeite, [6.324555320337e-10, 3.288170201348e-10, 3.167289532505e-10]),
    (Mineral::Spodumene, [8.444469580870e-09, 8.174149996441e-10, 5.137764877452e-10]),
    (Mineral::Wollastonite, [4.397620861872e-08, 8.079086492476e-09, 2.389776043794e-09]),
    (Mineral::Anthophyllite, [1.299875897412e-14, 6.709391959393e-15, 5.880291914551e-15]),
    (Mineral::Glaucophane, [8.737610581967e-10, 1.110556000741e-10, 8.069174888422e-11]),
    (Mineral::Hornblende, [1.501187233627e-10, 5.642829680753e-11, 5.051683053328e-11]),
    (Mineral::Riebeckite, [6.940530789282e-12, 8.821459876312e-13, 6.409573444802e-13]),
    (Mineral::Tremolite, [2.637778972689e-11, 2.516898303846e-11, 2.512085957741e-11]),
    (Mineral::Biotite, [6.246060796729e-13, 3.123875042586e-13, 2.845609944345e-13]),
    (Mineral::Glauconite, [5.806200570997e-09, 9.938544662212e-10, 8.022715170715e-10]),
    (Mineral::Muscovite, [8.361779138569e-14, 1.295383319559e-13, 2.979980031533e-13]),
    (Mineral::Paragonite, [1.000000000000e-13, 1.000000000000e-13, 1.000000000000e-13]),
    (Mineral::Phlogopite, [3.981071705535e-13, 3.981071705535e-13, 3.981071705535e-13]),
    (Mineral::Pyrophyllite, [3.981071705535e-13, 3.981071705535e-13, 3.981071705535e-13]),
    (Mineral::Kaolinite, [6.874934623162e-14, 8.403450485676e-14, 2.238309695078e-13]),
    (Mineral::Montmorillonite, [3.675662592656e-14, 4.113664130353e-14, 6.347618312833e-14]),
    (Mineral::Smectite, [3.779082555496e-13, 2.286648811474e-13, 2.953052425991e-13]),
    (Mineral::Lizardite, [1.999243386674e-10, 5.409979506826e-12, 5.239997117329e-13]),
    (Mineral::Chrysotile, [1.371535229097e-12, 2.071519305238e-12, 4.090295432514e-12]),
    (Mineral::Chlorite, [3.265422611971e-13, 3.044498809559e-13, 3.022406429318e-13]),
    (Mineral::Talc, [1.000000000000e-12, 1.000000000000e-12, 1.000000000000e-12]),
    (Mineral::Prehnite, [1.231140561235e-12, 4.570399519291e-13, 2.649220184492e-13]),
    (Mineral::Goethite, [1.148153621497e-08, 1.148153621497e-08, 1.148153621497e-08]),
    (Mineral::Hematite, [6.585689209551e-15, 2.552624459290e-15, 2.512293811787e-15]),
    (Mineral::Magnetite, [1.201100857423e-10, 4.523764877344e-11, 2.452088237918e-11]),
    (Mineral::Ilmenite, [4.199349710445e-11, 1.196492268482e-11, 7.644415666625e-12]),
    (Mineral::Uraninite, [1.047128548051e-08, 1.047128548051e-08, 1.047128548051e-08]),
    (Mineral::Brucite, [6.463876490893e-08, 1.164283592693e-08, 6.343243028727e-09]),
    (Mineral::Gibbsite, [3.593957265403e-12, 1.005134745386e-11, 2.578453293428e-10]),
    (Mineral::Diaspore, [4.685573839371e-14, 1.301416325907e-13, 8.457465803016e-11]),
    (Mineral::Calcite, [9.872000170011e-06, 4.910246557101e-06, 4.860629020972e-06]),
    (Mineral::Dawsonite, [1.000000000000e-07, 1.000000000000e-07, 1.000000000000e-07]),
    (Mineral::DolomiteSedimentary, [2.847497153565e-06, 1.009933003362e-06, 8.261765883421e-07]),
    (Mineral::DolomiteHydrothermal, [9.786322790907e-07, 4.840454926189e-07, 4.345868139717e-07]),
    (Mineral::Magnesite, [6.071721549089e-08, 6.071308848399e-08, 6.071304721392e-08]),
    (Mineral::Anglesite, [4.013415698371e-07, 3.378052101084e-07, 3.216979256458e-07]),
    (Mineral::Anhydrite, [6.456542290347e-04, 6.456542290347e-04, 6.456542290347e-04]),
    (Mineral::Gypsum, [1.621810097359e-03, 1.621810097359e-03, 1.621810097359e-03]),
    (Mineral::Barite, [2.258925411794e-08, 1.622003466564e-08, 1.390751085650e-08]),
    (Mineral::Celestite, [6.237348354824e-07, 3.775721909254e-07, 2.285598803375e-07]),
    (Mineral::Halite, [6.165950018615e-01, 6.165950018615e-01, 6.165950018615e-01]),
    (Mineral::Fluorite, [7.406540610486e-13, 2.346246057434e-14, 1.629054456960e-14]),
];

#[test]
fn every_mineral_at_25c_ph_5_7_9_matches_the_independent_evaluation() {
    for (m, want) in AT_25C {
        for (i, ph) in [5.0, 7.0, 9.0].into_iter().enumerate() {
            let got = pk_rate(m, T25, a_h(ph), Some(0.01), 0.0);
            assert!(close(got, want[i], 1e-9), "{} pH {}: {} vs {}", m.name(), ph, got, want[i]);
        }
    }
}

#[test]
fn the_mineral_list_is_complete_and_unique() {
    assert_eq!(MINERALS.len(), N_MINERAL);
    assert_eq!(AT_25C.len(), N_MINERAL);
    for (i, m) in MINERALS.iter().enumerate() {
        assert_eq!(*m as usize, i, "{} is out of table order", m.name());
        assert_eq!(AT_25C[i].0, *m);
        for other in &MINERALS[i + 1..] {
            assert_ne!(m.name(), other.name());
        }
        let row = m.mechanisms();
        assert!(row.acid.is_some() || row.neutral.is_some() || row.base.is_some(), "{} has no mechanism", m.name());
    }
}

#[test]
fn table_oddities_are_kept_as_printed() {
    // Fayalite: n blank in Table 23, 1.0 from Table 20.
    assert_eq!(Mineral::Fayalite.mechanisms().acid, Some(Mech { log_k25: -4.80, ea_kj: 94.4, n: 1.0 }));
    // Kyanite: acid E printed negative.
    assert_eq!(Mineral::Kyanite.mechanisms().acid.unwrap().ea_kj, -53.9);
    // Gypsum: E printed 0.
    assert_eq!(Mineral::Gypsum.mechanisms().neutral.unwrap().ea_kj, 0.0);
    // Quartz base: 108366 printed (joules), used as 108.366 kJ/mol.
    assert_eq!(Mineral::Quartz.mechanisms().base, Some(Mech { log_k25: -16.29, ea_kj: 108.366, n: -0.5 }));
    // Albite: Table 13 as printed (log k of Table 1's non-linear row, n and E
    // of its linear row).
    let ab = Mineral::Albite.mechanisms();
    assert_eq!(ab.acid, Some(Mech { log_k25: -10.16, ea_kj: 65.0, n: 0.457 }));
    assert_eq!(ab.base, Some(Mech { log_k25: -15.60, ea_kj: 71.0, n: -0.572 }));
    // Montmorillonite base E "48." is 48.0.
    assert_eq!(Mineral::Montmorillonite.mechanisms().base.unwrap().ea_kj, 48.0);
    // Muscovite: the first of two rows, with all three mechanisms.
    assert!(Mineral::Muscovite.mechanisms().base.is_some());
    // Magnesite: Table 33's n = 1.000, not Table 2's 0.589.
    assert_eq!(Mineral::Magnesite.mechanisms().acid.unwrap().n, 1.000);
    // Only the carbonates have the carbonate mechanism.
    for m in MINERALS {
        let carb = m.mechanisms().carbonate.is_some();
        let is_carbonate = matches!(
            m,
            Mineral::Calcite | Mineral::DolomiteSedimentary | Mineral::DolomiteHydrothermal | Mineral::Magnesite
        );
        assert_eq!(carb, is_carbonate, "{}", m.name());
    }
}

#[test]
fn printed_a_and_e_reproduce_the_printed_log_k() {
    // Where a row prints A as well as log k and E, log k = log10(A) - E/(R T ln10)
    // at 298.15 K (their eqs. 5 and 6 agree). Tolerance 0.02 in log10, the
    // rounding of the printed digits plus the gas-constant value they used.
    let ln10 = libm::log(10.0);
    let log_k = |a: f64, e_kj: f64| log10(a) - e_kj * 1000.0 / (R_GAS * T25 * ln10);
    // Quartz neutral row e (A 333, E 90.9) -> -13.40.
    assert!((log_k(333.0, 90.9) - (-13.40)).abs() < 0.02);
    // Amorphous silica row d (A 6.65, E 74.5) -> -12.23.
    assert!((log_k(6.65, 74.5) - (-12.23)).abs() < 0.02);
    // alpha- and beta-cristobalite (A 0.12 / 0.076) -> -12.31 / -12.14.
    assert!((log_k(0.12, 65.0) - (-12.31)).abs() < 0.02);
    assert!((log_k(0.076, 62.9) - (-12.14)).abs() < 0.02);
    // Albite, Table 1 linear regression acid row (A 32.3, E 65.0) -> -9.87.
    assert!((log_k(32.3, 65.0) - (-9.87)).abs() < 0.02);
    // Quartz base row (Knauss & Wolery): E 108366 read as joules. The original
    // A = 491 gives the printed -16.29; the printed A = 10 does not (-17.98).
    assert!((log_k(491.0, 108.366) - (-16.29)).abs() < 0.02);
    assert!((log_k(10.0, 108.366) - (-16.29)).abs() > 1.0);
}

#[test]
fn rate_rises_with_temperature() {
    // Arrhenius (their eq. 6): with every E positive, a warmer fluid dissolves
    // faster at the same pH, and a colder one slower. Kyanite (negative acid E)
    // and gypsum (E = 0) are checked on their own below.
    for m in MINERALS {
        if m == Mineral::Kyanite || m == Mineral::Gypsum {
            continue;
        }
        for ph in [5.0, 7.0, 9.0] {
            let r = |t: f64| pk_rate(m, t, a_h(ph), Some(0.01), 0.0);
            assert!(r(278.15) < r(298.15), "{} pH {}", m.name(), ph);
            assert!(r(298.15) < r(308.15), "{} pH {}", m.name(), ph);
            assert!(r(308.15) < r(348.15), "{} pH {}", m.name(), ph);
        }
    }
}

#[test]
fn arrhenius_ratio_of_a_single_mechanism_mineral() {
    // Dawsonite has the neutral mechanism only, E = 62.8 kJ/mol, so at any pH
    // the 50 C / 25 C ratio is exp[(E/R)(1/298.15 - 1/323.15)] = 7.0984.
    let r = |t: f64| pk_rate(Mineral::Dawsonite, t, a_h(5.0), None, 0.0);
    assert!(close(r(323.15) / r(298.15), 7.0983794911501, 1e-9));
    assert!(close(r(298.15), 1e-7, 1e-12)); // log k -7.00 at 25 C
}

#[test]
fn kyanite_and_gypsum_follow_their_printed_energies() {
    // Kyanite acid E = -53.9: that mechanism's k falls by exp[-53900/R x
    // (1/298.15 - 1/308.15)] = 1/2.02506 for +10 K, as printed.
    let acid = Mineral::Kyanite.mechanisms().acid.unwrap();
    assert!(close(acid.k_at(308.15) / acid.k25(), 1.0 / 2.0250581404148664, 1e-9));
    // At pH 5 the acid term dominates (neutral is 10^-17.44 vs acid 10^-16.51),
    // so the whole rate falls: 3.4534e-17 -> 2.2613e-17.
    let r = |t: f64| pk_rate(Mineral::Kyanite, t, a_h(5.0), None, 0.0);
    assert!(close(r(298.15), 3.453373487283691e-17, 1e-9));
    assert!(close(r(308.15), 2.2612821746711868e-17, 1e-9));
    // Gypsum E = 0: no temperature dependence, rate 10^-2.79.
    let g = |t: f64| pk_rate(Mineral::Gypsum, t, a_h(7.0), None, 0.0);
    assert!(close(g(278.15), g(348.15), 1e-12));
    assert!(close(g(298.15), libm::pow(10.0, -2.79), 1e-12));
}

#[test]
fn ordering_at_ph_5_25c_follows_the_numbers() {
    // The rates at pH 5, 25 C (mol m^-2 s^-1): halite 6.2e-1, gypsum 1.6e-3,
    // calcite 6.6e-6, brucite 6.5e-8, wollastonite 4.4e-8, forsterite 6.5e-10,
    // diopside 1.3e-10, enstatite 1.1e-12, albite 8.2e-13, quartz 5.6e-14,
    // kyanite 3.5e-17. Only the order those numbers give is asserted.
    let r = |m: Mineral| pk_rate(m, T25, a_h(5.0), None, 0.0);
    let chain = [
        Mineral::Halite,
        Mineral::Gypsum,
        Mineral::Calcite,
        Mineral::Brucite,
        Mineral::Wollastonite,
        Mineral::Forsterite,
        Mineral::Diopside,
        Mineral::Enstatite,
        Mineral::Albite,
        Mineral::Quartz,
        Mineral::Kyanite,
    ];
    for w in chain.windows(2) {
        assert!(r(w[0]) > r(w[1]), "{} should dissolve faster than {}", w[0].name(), w[1].name());
    }
    // Forsterite >> albite >> quartz: 800x, then 15x.
    assert!(r(Mineral::Forsterite) > 100.0 * r(Mineral::Albite));
    assert!(r(Mineral::Albite) > 10.0 * r(Mineral::Quartz));
    // Forsterite above fayalite (Table 23: 6.5e-10 vs 1.6e-10).
    assert!(r(Mineral::Forsterite) > r(Mineral::Fayalite));
}

#[test]
fn plagioclase_rate_rises_with_anorthite_content_as_the_text_says() {
    // Section 3.1.2.1: "dissolution rates increase continuously with
    // increasing anorthite content" and, at 25 C and pH 5, albite is about
    // log k -12 and labradorite about -11. The table gives -12.09 and -10.65.
    // The text's "-8" for anorthite does not follow from the table (it gives
    // -9.10), and its "almost three orders" labradorite to anorthite is 1.5
    // orders here: recorded, not asserted.
    let r = |m: Mineral| pk_rate(m, T25, a_h(5.0), None, 0.0);
    let series = [
        Mineral::Albite,
        Mineral::Oligoclase,
        Mineral::Andesine,
        Mineral::Labradorite,
        Mineral::Bytownite,
        Mineral::Anorthite,
    ];
    for w in series.windows(2) {
        assert!(r(w[0]) < r(w[1]), "{} then {}", w[0].name(), w[1].name());
    }
    assert!((log10(r(Mineral::Albite)) - (-12.0)).abs() < 0.5);
    assert!((log10(r(Mineral::Labradorite)) - (-11.0)).abs() < 0.5);
    let ratio = r(Mineral::Labradorite) / r(Mineral::Albite);
    assert!(ratio > 10.0 && ratio < 100.0, "{ratio}");
}

#[test]
fn chemical_affinity_follows_the_printed_exponents() {
    let t = T25;
    // Plain (1 - Omega) by default: a mineral with no printed p, q at Omega 0.5
    // is half its far-from-equilibrium rate.
    let far = pk_rate(Mineral::Forsterite, t, a_h(5.0), None, 0.0);
    assert!(close(pk_rate(Mineral::Forsterite, t, a_h(5.0), None, 0.5), 0.5 * far, 1e-12));
    // Magnesite acid p = 4, q = 1; neutral plain. At pH 0 (a_H = 1), Omega 0.5:
    //   acid    = 10^-6.38 x (1 - 0.5^4) = 4.16869e-7 x 0.9375 = 3.90815e-7
    //   neutral = 10^-9.34 x (1 - 0.5)   = 4.57088e-10 x 0.5   = 2.28544e-10
    //   sum     = 3.91044e-7
    // against 4.17326e-7 far from equilibrium.
    let mg = |om: f64| pk_rate(Mineral::Magnesite, t, 1.0, None, om);
    assert!(close(mg(0.5), 3.91043591098247e-07, 1e-9), "{}", mg(0.5));
    assert!(close(mg(0.0), 4.1732647165995037e-07, 1e-9));
    // Albite base p = 0.76, q = 90.0 (printed under Base). At pH 13, Omega 0.01
    // the base term (6.855e-9) is multiplied by (1 - 0.01^0.76)^90 = 0.063302;
    // acid (7.9e-17) and neutral (2.754e-13) keep the plain 0.99:
    //   6.8549e-9 x 0.063302 + (7.9e-17 + 2.7542e-13) x 0.99 = 4.34199e-10
    let ab = |om: f64| pk_rate(Mineral::Albite, t, a_h(13.0), None, om);
    assert!(close(ab(0.01), 4.341987127434819e-10, 1e-9), "{}", ab(0.01));
    // The plain form: (6.8549e-9 + 2.7542e-13 + 7.9e-17) x 0.99 = 6.78661e-9.
    let plain = pk_rate_unit_pq(Mineral::Albite, t, a_h(13.0), None, 0.01);
    assert!(close(plain, 6.786606188980608e-09, 1e-9), "{plain}");
    // Away from albite and magnesite the two forms are the same function.
    for m in MINERALS {
        if m == Mineral::Albite || m == Mineral::Magnesite {
            continue;
        }
        assert_eq!(pk_rate(m, t, a_h(5.0), Some(0.01), 0.3), pk_rate_unit_pq(m, t, a_h(5.0), Some(0.01), 0.3));
    }
    // At and above saturation the dissolution law gives nothing.
    for om in [1.0, 1.5, 10.0] {
        assert_eq!(pk_rate(Mineral::Calcite, t, a_h(5.0), Some(0.01), om), 0.0);
    }
}

#[test]
fn carbonate_mechanism_runs_on_p_co2() {
    // Calcite at pH 5, 25 C: acid 10^-0.30 x 1e-5 = 5.01187e-6, neutral
    // 10^-5.81 = 1.54882e-6 (sum 6.56069e-6, no P(CO2)); carbonate 10^-3.48 x
    // P(CO2)^1.000 adds 3.31131e-6 at 0.01 atm and 3.31131e-4 at 1 atm.
    let c = |p: Option<f64>| pk_rate(Mineral::Calcite, T25, a_h(5.0), p, 0.0);
    assert!(close(c(None), 6.560688955185205e-06, 1e-9));
    assert!(close(c(Some(0.01)), 9.872000170011117e-06, 1e-9));
    assert!(close(c(Some(1.0)) - c(None), 3.311311214825911e-04, 1e-9));
    assert_eq!(c(Some(0.0)), c(None));
    // A mineral without the mechanism ignores P(CO2).
    let q = |p: Option<f64>| pk_rate(Mineral::Quartz, T25, a_h(7.0), p, 0.0);
    assert_eq!(q(None), q(Some(1.0)));
}

#[test]
fn degenerate_inputs_stay_finite() {
    // a_H+ = 0 with a negative order is the singularity the paper warns of.
    for m in MINERALS {
        let r = pk_rate(m, T25, 0.0, Some(0.01), 0.0);
        assert!(r.is_finite() && r >= 0.0, "{}: {r}", m.name());
    }
    assert_eq!(pk_rate(Mineral::Calcite, 0.0, a_h(5.0), None, 0.0), 0.0);
    assert_eq!(basalt_glass_rate(0.0, a_h(5.0), 1e-6), 0.0);
}

// ---- Plummer, Wigley & Parkhurst 1978 ---------------------------------------

#[test]
fn pwp_k1_k2_k3_at_25c_match_the_printed_expressions() {
    // T = 298.15 K, expressions as printed:
    //   log k1 = 0.198 - 444/T       = 0.198 - 1.48916       = -1.29118 -> 0.0511466 cm/s
    //   log k2 = 2.84 - 2177/T       = 2.84 - 7.30169        = -4.46169 -> 3.45387e-5
    //   log k3 = -5.86 - 317/T (eq. 8) = -5.86 - 1.06322     = -6.92322 -> 1.19337e-7
    //   log k3 = -1.10 - 1737/T (eq. 9) = -1.10 - 5.82592    = -6.92593 -> 1.18597e-7
    assert!(close(pwp_k1(T25), 0.05114659222398846, 1e-9));
    assert!(close(pwp_k2(T25), 3.453871865294162e-05, 1e-9));
    // At exactly 25 C the 5-25 C expression (eq. 8) is used.
    assert!(close(pwp_k3(T25), 1.19337460055458e-07, 1e-9));
    // Just above 25 C the 25-48 C expression (eq. 9) takes over; the two differ
    // by 0.003 in log10, as the paper's printed constants imply.
    assert!(close(pwp_k3(298.16), 1.1865030226716547e-07, 1e-9));
    assert!(close(pwp_k3(298.16) / pwp_k3(T25), 1.0, 0.01));
}

#[test]
fn pwp_expressions_agree_with_the_papers_table_3() {
    // Table 3 (p. 197) prints free-drift log k2 and log k3 at five
    // temperatures; the fitted expressions (eqs. 7-9) are separate regressions,
    // so they match it to a few hundredths in log10, not exactly: the largest
    // differences are 0.039 (k2, 34 C) and 0.031 (k3, 34 C). Tolerance 0.05.
    let table_3 = [
        (5.0, -4.959, -7.000),
        (15.0, -4.738, -6.947),
        (25.0, -4.485, -6.924),
        (34.0, -4.287, -6.724),
        (48.0, -3.907, -6.504),
    ];
    for (c, lk2, lk3) in table_3 {
        let t = c + 273.15;
        assert!((log10(pwp_k2(t)) - lk2).abs() < 0.05, "k2 at {c} C");
        assert!((log10(pwp_k3(t)) - lk3).abs() < 0.05, "k3 at {c} C");
    }
    // k3 at 5 C: -5.86 - 317/278.15 = -6.99968, printed -7.000.
    assert!((log10(pwp_k3(278.15)) - (-7.000)).abs() < 0.001);
}

#[test]
fn pwp_forward_in_mol_per_m2_s_and_against_palandri_kharaka_calcite() {
    // pH 5 water with 1e-3 molal H2CO3*, a_H2O = 1, 25 C:
    //   (0.0511466 x 1e-5 + 3.45387e-5 x 1e-3 + 1.19337e-7 x 1) x 10
    //   = (5.11466e-7 + 3.45387e-8 + 1.19337e-7) x 10 = 6.65342e-6 mol m^-2 s^-1
    // (mmol cm^-2 s^-1 x 10 = mol m^-2 s^-1).
    assert!(close(pwp_forward(T25, 1e-5, 1e-3, 1.0), 6.653421009482843e-06, 1e-9));
    // Palandri & Kharaka took their calcite acid constant from this paper: log k
    // -0.30 against log10(10 x k1) = -0.2912.
    let pk_acid = Mineral::Calcite.mechanisms().acid.unwrap().log_k25;
    assert!((log10(pwp_k1(T25) * MMOL_CM2_TO_MOL_M2) - pk_acid).abs() < 0.02);
    // And their calcite rate at pH 5 (acid + neutral, 6.56e-6) is within 5% of
    // this paper's forward rate with no H2CO3* (6.31e-6).
    let pk = pk_rate(Mineral::Calcite, T25, a_h(5.0), None, 0.0);
    let pwp = pwp_forward(T25, a_h(5.0), 0.0, 1.0);
    assert!(close(pwp, pk, 0.05), "{pwp} vs {pk}");
}

#[test]
fn pwp_k4_from_eq_25_closes_the_rate_at_calcite_saturation() {
    // Eq. 25 with k1' = k1: k4 = (K2/Kc){k1 + [k2 a_H2CO3* + k3 a_H2O]/a_H(s)}.
    // The constants below are illustrative, not a measured water: the result
    // that matters holds for any positive values. At saturation a_Ca a_CO3 = Kc
    // and a_CO3 = K2 a_HCO3/a_H, so a_Ca a_HCO3 = Kc a_H/K2, and then
    //   k4 a_Ca a_HCO3 = a_H k1 + k2 a_H2CO3* + k3 a_H2O
    // is the forward rate: the net rate (eq. 6) is zero.
    let (k2_diss, k_calcite, a_h_sat, a_h2co3, a_h2o) = (4.7e-11, 3.3e-9, 1.0e-6, 0.03, 1.0);
    // By hand: k1 + (3.45387e-5 x 0.03 + 1.19337e-7)/1e-6 = 0.0511466 + 1.15557
    // = 1.20672; x 4.7e-11/3.3e-9 (= 0.0142424) = 0.0171856 cm/s.
    let k4 = pwp_k4_eq25(T25, k2_diss, k_calcite, a_h_sat, a_h2co3, a_h2o);
    assert!(close(k4, 0.017185558714479295, 1e-9), "{k4}");
    let a_ca_a_hco3 = k_calcite * a_h_sat / k2_diss; // with a_HCO3 = 1: a_Ca = this
    let back = pwp_backward(k4, a_ca_a_hco3, 1.0);
    let fwd = pwp_forward(T25, a_h_sat, a_h2co3, a_h2o);
    assert!(close(back, fwd, 1e-12), "{back} vs {fwd}");
    assert!(close(fwd, 1.206645611867695e-05, 1e-9));
    // Below saturation the back term is smaller than the forward one.
    assert!(pwp_backward(k4, 0.5 * a_ca_a_hco3, 1.0) < fwd);
}

// ---- Gislason & Oelkers 2003 (as quoted by Aradottir et al. 2013) ------------

#[test]
fn basalt_glass_by_hand() {
    // A_A = 10^-5.6 mol Si cm^-2 s^-1 = 10^-1.6 mol m^-2 s^-1 = 0.0251189;
    // E_A = 25.5 kJ/mol, so at 298.15 K: exp[-25500/(8.314462618 x 298.15)]
    // = exp(-10.2866) = 3.40874e-5; product 8.56236e-7 mol Si m^-2 s^-1 per
    // unit a_H / a_Al^(1/3). With a_H = 1e-5, a_Al = 1e-6 (a_Al^(1/3) = 1e-2):
    // 8.56236e-10.
    assert!(close(basalt_glass_rate(T25, 1e-5, 1e-6), 8.562356017537347e-10, 1e-9));
    // The printed form (a_H^3 / a_Al)^(1/3) (Aradottir 2013 eq. 1).
    let printed = |t: f64, h: f64, al: f64| {
        libm::pow(10.0, -5.6) * 1.0e4 * libm::exp(-25.5e3 / (R_GAS * t)) * libm::cbrt(libm::pow(h, 3.0) / al)
    };
    for (t, h, al) in [(298.15, 1e-5, 1e-6), (323.15, 1e-3, 1e-7), (279.15, 1e-8, 1e-4)] {
        assert!(close(basalt_glass_rate(t, h, al), printed(t, h, al), 1e-9));
    }
    // First order in a_H+, order -1/3 in a_Al3+, rising with T.
    assert!(close(basalt_glass_rate(T25, 1e-3, 1e-6) / basalt_glass_rate(T25, 1e-5, 1e-6), 100.0, 1e-9));
    assert!(close(basalt_glass_rate(T25, 1e-5, 1e-5) / basalt_glass_rate(T25, 1e-5, 1e-6), libm::pow(0.1, 1.0 / 3.0), 1e-9));
    assert!(close(basalt_glass_rate(323.15, 1e-5, 1e-6), 1.8976114558468456e-09, 1e-9));
    assert!(basalt_glass_rate(323.15, 1e-5, 1e-6) > basalt_glass_rate(T25, 1e-5, 1e-6));
    // No Al at all: large, finite.
    assert!(basalt_glass_rate(T25, 1e-5, 0.0).is_finite());
}

// ---- the glass's near-equilibrium factor (Aradottir et al. 2012a, 2013) ------

/// Aradottir et al. 2012a Table 4 (page image checked), log K_i of the oxide
/// reactions at 0, 25, 60, 100, 150, 200, 250, 300 C, with the glass's moles of
/// each oxide per Si (0.36 Al is 0.18 Al2O3; 0.08 Na is 0.04 Na2O; 0.008 K is
/// 0.004 K2O). The K2O entry at 0 C is printed "9.879", which is not on the
/// row's curve (84.0 at 25 C); 89.879 is the value the row's spacing implies and
/// is used here (a typesetting slip in the source, flagged).
const OXIDES_LOG_K: [(f64, [f64; 8]); 7] = [
    (1.0, [-2.947, -2.714, -2.445, -2.202, -1.971, -1.802, -1.684, -1.605]),
    (0.18, [-63.369, -60.908, -58.656, -56.998, -55.809, -55.425, -55.928, -57.757]),
    (0.19, [15.228, 13.532, 11.580, 9.799, 8.039, 6.626, 5.437, 4.381]),
    (0.28, [23.742, 21.335, 18.580, 16.082, 13.638, 11.702, 10.101, 8.716]),
    (0.26, [35.681, 32.576, 29.011, 25.7564, 22.545, 19.988, 17.875, 16.058]),
    (0.04, [73.075, 67.427, 60.985, 55.166, 49.514, 45.114, 41.587, 38.675]),
    (0.004, [89.879, 84.041, 76.192, 69.037, 62.010, 56.474, 51.993, 48.275]),
];

#[test]
fn the_glass_log_k_is_the_printed_table_7_at_its_nodes_and_falls_with_temperature() {
    let t_c = [0.0, 25.0, 60.0, 100.0, 150.0, 200.0, 250.0, 300.0];
    let printed = [6.697, 5.305, 3.609, 1.995, 0.322, -1.121, -2.481, -3.926];
    for (t, p) in t_c.iter().zip(printed) {
        let k = log_k_basalt_glass(273.15 + t).unwrap();
        assert!((k - p).abs() < 1e-9, "{t} C: {k} vs printed {p}");
    }
    let mut last = f64::INFINITY;
    for t in (0..=300).step_by(5) {
        let k = log_k_basalt_glass(273.15 + t as f64).unwrap();
        assert!(k < last, "{t} C: log K must fall with temperature");
        last = k;
    }
    // Outside the table: no value.
    assert_eq!(log_k_basalt_glass(273.0), None);
    assert_eq!(log_k_basalt_glass(574.0), None);
    assert_eq!(log_k_basalt_glass(f64::NAN), None);
    // The interpolation (linear in 1/T) against the other plain choice (linear
    // in T) at the middle of the 40-50 C steps: they differ by up to 0.05 in log
    // K (0.0457 at 80 C, 0.0525 at 125 C), the size of the ambiguity the
    // table's spacing leaves; the glass K itself is good to about 0.5 (the
    // Table 7 vs Table 4 + Eq. 7 offset below).
    let lin_t = |a: usize, b: usize, t: f64| printed[a] + (t - t_c[a]) / (t_c[b] - t_c[a]) * (printed[b] - printed[a]);
    for (a, b) in [(2usize, 3usize), (3, 4), (4, 5)] {
        let t = 0.5 * (t_c[a] + t_c[b]);
        let d = (log_k_basalt_glass(273.15 + t).unwrap() - lin_t(a, b, t)).abs();
        println!("{t} C: linear-in-1/T vs linear-in-T differ by {d:.4} in log K");
        assert!(d < 0.1);
    }
}

#[test]
fn the_glass_reaction_balances_and_table_7_is_not_exactly_table_4_plus_eq_7() {
    // Charge: the printed products (0.36 Al(OH)4-, 0.19 Fe2+, 0.28 Mg2+, 0.26 Ca2+,
    // 0.08 Na+, 0.008 K+) carry +1.188; the H+ must supply it. The paper's Table 3
    // prints 1.15.
    let charge = 2.0 * (0.19 + 0.28 + 0.26) + 0.08 + 0.008 - 0.36;
    assert!((GLASS_NU_H - charge).abs() < 1e-12 && (GLASS_NU_H - 1.188).abs() < 1e-12);
    println!("H+ per Si: balanced {GLASS_NU_H}, printed {GLASS_NU_H_PRINTED} (a {:.3} slip in the source)", GLASS_NU_H - GLASS_NU_H_PRINTED);
    // The same 1.188 falls out of the Table 4 oxide reactions: H+ taken by FeO,
    // MgO, CaO, Na2O, K2O (2 each) less the 2 an Al2O3 gives.
    assert!((2.0 * (0.19 + 0.28 + 0.26 + 0.04 + 0.004) - 2.0 * 0.18 - GLASS_NU_H).abs() < 1e-12);
    // Eq. 7: log K glass = sum n_i log K_i + sum x_i log x_i (x the oxide mole
    // fractions). Table 7's printed glass row is not exactly that sum: it sits
    // 0.43 to 0.49 BELOW it at every temperature (the source does not say why).
    // Printed, not hidden; the model uses the printed Table 7.
    let total: f64 = OXIDES_LOG_K.iter().map(|(n, _)| n).sum();
    let printed = [6.697, 5.305, 3.609, 1.995, 0.322, -1.121, -2.481, -3.926];
    for (i, p) in printed.iter().enumerate() {
        let sum: f64 = OXIDES_LOG_K.iter().map(|(n, k)| n * k[i]).sum();
        let mix: f64 = OXIDES_LOG_K.iter().map(|(n, _)| (n / total) * libm::log10(n / total)).sum();
        let off = p - (sum + mix);
        println!("T index {i}: Eq. 7 from Table 4 {:.3}, Table 7 printed {p:.3}, offset {off:+.3}", sum + mix);
        assert!(off < -0.40 && off > -0.50, "offset {off}");
    }
}

#[test]
fn the_reaction_quotient_is_the_product_activities_over_a_h_to_the_balanced_coefficient() {
    let s = GlassSolutes { a_sio2: 1e-3, a_aloh4: 1e-3, a_fe2: 1e-3, a_mg: 1e-3, a_ca: 1e-3, a_na: 1e-3, a_k: 1e-3 };
    // log Q = 1.188 pH + (1 + 0.36 + 0.19 + 0.28 + 0.26 + 0.08 + 0.008)(-3), by hand.
    let by_hand = 1.188 * 7.0 + (1.0 + 0.36 + 0.19 + 0.28 + 0.26 + 0.08 + 0.008) * -3.0;
    assert!((log_q_basalt_glass(7.0, &s) - by_hand).abs() < 1e-12);
    // One more pH unit raises log Q by the H+ coefficient.
    assert!((log_q_basalt_glass(8.0, &s) - log_q_basalt_glass(7.0, &s) - GLASS_NU_H).abs() < 1e-12);
    // A product with no activity makes Q zero.
    for kill in 0..7 {
        let mut a = [1e-3f64; 7];
        a[kill] = 0.0;
        let z = GlassSolutes { a_sio2: a[0], a_aloh4: a[1], a_fe2: a[2], a_mg: a[3], a_ca: a[4], a_na: a[5], a_k: a[6] };
        assert_eq!(log_q_basalt_glass(7.0, &z), f64::NEG_INFINITY);
    }
    // log (Q/K) is log Q less the table's log K, and None off the table.
    let t = 323.15;
    let lqk = basalt_glass_log_q_over_k(t, 7.0, &s).unwrap();
    assert!((lqk - (log_q_basalt_glass(7.0, &s) - log_k_basalt_glass(t).unwrap())).abs() < 1e-12);
    assert_eq!(basalt_glass_log_q_over_k(600.0, 7.0, &s), None);
}

#[test]
fn the_affinity_factor_is_one_far_away_zero_at_equilibrium_and_negative_beyond() {
    let (t, h, al) = (350.0, 1e-7, 1e-12);
    let far = basalt_glass_rate(t, h, al);
    assert!(far > 0.0);
    // Far undersaturated (Q/K = 1e-12): the far-from-equilibrium rate.
    assert!(close(basalt_glass_rate_affinity(t, h, al, -12.0), far, 1e-11));
    // Q = 0: exactly the far-from-equilibrium rate.
    assert_eq!(basalt_glass_rate_affinity(t, h, al, f64::NEG_INFINITY), far);
    // Q/K = 0.5: half the rate. Q = K: zero. Q/K = 2: minus the rate.
    assert!(close(basalt_glass_rate_affinity(t, h, al, libm::log10(0.5)), 0.5 * far, 1e-12));
    assert!(basalt_glass_rate_affinity(t, h, al, 0.0).abs() < 1e-30);
    assert!(close(basalt_glass_rate_affinity(t, h, al, libm::log10(2.0)), -far, 1e-12));
    // Far over K: large and negative, finite even for an absurd log Q/K.
    let big = basalt_glass_rate_affinity(t, h, al, 1.0e6);
    assert!(big.is_finite() && big < 0.0);
    // Never faster than the law it multiplies.
    for l in [-5.0, -1.0, -0.1, 0.1, 3.0] {
        assert!(basalt_glass_rate_affinity(t, h, al, l) <= far);
    }
}

#[test]
fn the_log_form_of_q_is_the_activity_form() {
    // `log_q_basalt_glass_logs` (the weathering box's form, the logs of the
    // activities in the order SiO2, Al(OH)4-, Fe2+, Mg2+, Ca2+, Na+, K+) is
    // `log_q_basalt_glass` to rounding, and a product with no activity (log
    // minus infinity) makes Q zero in either.
    let s = GlassSolutes { a_sio2: 3e-4, a_aloh4: 2e-6, a_fe2: 2e-8, a_mg: 1e-5, a_ca: 1.4e-4, a_na: 9e-4, a_k: 3e-5 };
    let la = [s.a_sio2, s.a_aloh4, s.a_fe2, s.a_mg, s.a_ca, s.a_na, s.a_k].map(libm::log10);
    for ph in [5.0, 7.0, 9.2, 12.0] {
        assert!((log_q_basalt_glass_logs(ph, &la) - log_q_basalt_glass(ph, &s)).abs() < 1e-12);
    }
    let mut dead = la;
    dead[3] = f64::NEG_INFINITY;
    assert_eq!(log_q_basalt_glass_logs(9.0, &dead), f64::NEG_INFINITY);
}

#[test]
fn table_4s_aluminium_oxide_row_is_not_llnls_and_the_glass_k_carries_the_difference() {
    // gislason-oelkers2003.md and glass-saturation.md section 2. Aradottir et
    // al. 2012a Table 4 prints Al2O3 (corundum) + 5 H2O = 2 Al(OH)4- + 2 H+ at
    // log K -60.908 (25 C). LLNL (phreeqc3 llnl.dat, the lineage of Table 4's
    // other four oxide rows, which match it to the printed digits: lines
    // 13041, 13356, 13987, 14763) has corundum, Al2O3 + 6 H+ = 2 Al+3 + 3 H2O
    // at 18.3121 (lines 11688-11690) and 2 H2O + Al+3 = AlO2- + 4 H+ at
    // -22.8833 (lines 1788-1794): the same reaction at 18.3121 + 2 (-22.8833).
    let llnl = 18.3121 + 2.0 * -22.8833;
    let printed = OXIDES_LOG_K[1].1[1];
    let diff = printed - llnl;
    println!("Al2O3 + 5 H2O = 2 Al(OH)4- + 2 H+ at 25 C: Table 4 {printed}, LLNL {llnl:.4}; Table 4 is {diff:.2} lower, {:.2} in the glass's log K (0.18 per Si)", 0.18 * diff);
    assert!((llnl + 27.4545).abs() < 1e-4);
    assert!((0.18 * diff + 6.0216).abs() < 1e-3);
    // The four other rows against LLNL at 25 C (K2O, Lime, Na2O, Periclase):
    for (printed, llnl) in [(84.041f64, 84.0405f64), (32.576, 32.5761), (67.427, 67.4269), (21.335, 21.3354)] {
        assert!((printed - llnl).abs() < 1e-3);
    }
}
