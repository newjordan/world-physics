use super::*;
use crate::world::chem::layer::{Book, Origin};
use crate::world::chem::phase::{ferric, name, PHASES};

fn at(e: El) -> usize {
    e as usize
}

/// Net coefficient of a species in a reaction (0 if absent).
fn coef(r: &Reaction, s: Species) -> i64 {
    r.terms.iter().filter(|&&(t, _)| t == s).map(|&(_, c)| c).sum()
}

fn rx(reaction_name: &str) -> &'static Reaction {
    by_name(reaction_name).unwrap_or_else(|| panic!("no reaction called {reaction_name:?}"))
}

fn gcd(a: i64, b: i64) -> i64 {
    if b == 0 {
        a.abs()
    } else {
        gcd(b, a % b)
    }
}

/// A layer's element moles plus the solution's, per element, in `i128`: the
/// quantity a reaction must not change.
fn total(layer: &Layer, solution: &[i64; N_EL]) -> [i128; N_EL] {
    let mut b = Book::of(std::slice::from_ref(layer)).unwrap().el;
    for i in 0..N_EL {
        b[i] += solution[i] as i128;
    }
    b
}

fn layer_of(phases: &[(Phase, i64)]) -> Layer {
    let mut l = Layer::new(Origin::Residual, 0);
    for &(p, m) in phases {
        l.add(p, m).unwrap();
    }
    l
}

// ---------------------------------------------------------------- species

#[test]
fn aq_list_is_every_species_once_in_order() {
    assert_eq!(Aq::ALL.len(), N_AQ);
    for (i, &a) in Aq::ALL.iter().enumerate() {
        assert_eq!(a as usize, i, "{}", a.name());
        for &b in &Aq::ALL[i + 1..] {
            assert_ne!(a.name(), b.name());
        }
    }
}

#[test]
fn aq_formulas_are_whole_counts_in_element_order() {
    for &a in Aq::ALL.iter() {
        let f = a.formula();
        assert!(!f.is_empty(), "{}", a.name());
        for w in f.windows(2) {
            assert!(w[0].0 < w[1].0, "{}: elements out of El order or repeated", a.name());
        }
        for &(_, n) in f {
            assert!(n > 0, "{}", a.name());
        }
    }
}

/// The oxidation state of element `e` in species `a`: H +1, O -2 (0 in O2),
/// the alkalis +1, the alkaline earths and Mn +2, Al +3, Si and Ti +4, P +5,
/// Cl -1, C +4 in CO2 and the carbonates, S -2 in HS- and +6 in SO4--, Fe by
/// the species' name.
fn oxidation_state(a: Aq, e: El) -> i32 {
    match e {
        El::H => 1,
        El::O => {
            if matches!(a, Aq::O2aq | Aq::O2g) {
                0
            } else {
                -2
            }
        }
        El::Na | El::K => 1,
        El::Mg | El::Ca | El::Mn => 2,
        El::Al => 3,
        El::Si | El::Ti => 4,
        El::P => 5,
        El::Cl => -1,
        El::C => 4,
        El::S => {
            if a == Aq::HS {
                -2
            } else {
                6
            }
        }
        El::Fe => {
            if a == Aq::Fe3 {
                3
            } else {
                2
            }
        }
        other => panic!("{other:?} is in no species"),
    }
}

#[test]
fn aq_charges_are_the_oxidation_states_summed_over_the_formula() {
    for &a in Aq::ALL.iter() {
        let q: i32 = a.formula().iter().map(|&(e, n)| n as i32 * oxidation_state(a, e)).sum();
        assert_eq!(a.charge(), q, "{}", a.name());
    }
}

// ---------------------------------------------------------------- the table

#[test]
fn every_reaction_balances_elements_and_charge_to_exactly_zero() {
    assert!(reactions().len() >= 80, "{} reactions", reactions().len());
    for r in reactions() {
        let (el, q) = balance(r);
        assert_eq!(el, [0i64; N_EL], "{}: elements", r.name);
        assert_eq!(q, 0, "{}: charge", r.name);
    }
}

#[test]
fn every_entry_is_well_formed() {
    for (i, r) in reactions().iter().enumerate() {
        for s in &reactions()[i + 1..] {
            assert_ne!(r.name, s.name, "two reactions called {}", r.name);
        }
        assert!(!has_glass(r), "{}: no table entry holds glass", r.name);
        assert!(r.terms.iter().any(|&(_, c)| c < 0), "{}: nothing consumed", r.name);
        assert!(r.terms.iter().any(|&(_, c)| c > 0), "{}: nothing produced", r.name);
        for (j, &(s, c)) in r.terms.iter().enumerate() {
            assert_ne!(c, 0, "{}: a zero coefficient", r.name);
            for &(t, _) in &r.terms[j + 1..] {
                assert_ne!(s, t, "{}: a species listed twice", r.name);
            }
        }
        // Reactants first, then products.
        let first_product = r.terms.iter().position(|&(_, c)| c > 0).unwrap();
        assert!(r.terms[first_product..].iter().all(|&(_, c)| c > 0), "{}: reactants and products mixed", r.name);
        // The smallest whole coefficients: no common factor.
        let g = r.terms.iter().fold(0, |g, &(_, c)| gcd(g, c));
        assert_eq!(g, 1, "{}: coefficients share the factor {g}", r.name);
    }
}

#[test]
fn every_phase_dissolves_into_aqueous_species_by_some_reaction() {
    for &p in PHASES.iter() {
        let found = reactions().iter().any(|r| {
            let phases: Vec<_> = r.terms.iter().filter(|&&(s, _)| matches!(s, Species::Phase(_))).collect();
            phases.len() == 1 && phases[0].0 == Species::Phase(p) && phases[0].1 < 0
        });
        assert!(found, "{} has no dissolution into aqueous species", name(p));
    }
}

#[test]
fn by_name_finds_an_entry_and_not_a_missing_one() {
    assert!(by_name("kaolinite to gibbsite: desilication").is_some());
    assert!(by_name("no such reaction").is_none());
}

#[test]
fn glass_in_a_reaction_is_flagged_and_not_counted() {
    let r = Reaction { name: "melt", terms: &[(Species::Phase(Phase::Quartz), -1), (Species::Glass, 1)] };
    assert!(has_glass(&r));
    // Only the quartz is counted, so the reaction reads as unbalanced.
    assert_ne!(balance(&r).0, [0i64; N_EL]);
}

#[test]
fn an_unbalanced_reaction_reads_nonzero_and_a_huge_one_saturates_not_wraps() {
    let r = Reaction {
        name: "lopsided",
        terms: &[(Species::Phase(Phase::Albite), -1), (Species::Phase(Phase::Kaolinite), 1)],
    };
    let (el, q) = balance(&r);
    assert_ne!(el, [0i64; N_EL]);
    assert_eq!(q, 0);
    // 2 x i64::MAX hydrogens in one term cannot be stored; it must not read as 0.
    let big = Reaction { name: "huge", terms: &[(Species::Aq(Aq::H2O), i64::MAX)] };
    let (el, _) = balance(&big);
    assert_eq!(el[at(El::H)], i64::MAX);
    assert_eq!(el[at(El::O)], i64::MAX);
}

// ------------------------------------------------- coefficients, by hand
//
// Pyrite to goethite by hand: FeS2 + O2 + H2O = FeOOH + SO4-- + H+.
// Take 4 FeS2: Fe 4 -> 4 FeOOH; S 8 -> 8 SO4--. Electrons: each Fe goes +2 to
// +3 (4 lost) and each S goes -1 to +6 (7 lost each, 56 in all), 60 lost; each
// O2 takes 4, so 15 O2. Oxygen: 30 (O2) + x (water) = 8 (goethite) + 32
// (sulphate), so x = 10. Hydrogen: 2 x 10 = 20 = 4 (goethite) + h (H+), so
// h = 16, and the charge is +16 - 8 x 2 = 0.
//   4 FeS2 + 15 O2 + 10 H2O = 4 FeOOH + 8 SO4-- + 16 H+

#[test]
fn pyrite_to_goethite_has_the_hand_derived_coefficients() {
    let r = rx("pyrite to goethite: oxidation");
    assert_eq!(coef(r, Species::Phase(Phase::Pyrite)), -4);
    assert_eq!(coef(r, Species::Aq(Aq::O2aq)), -15);
    assert_eq!(coef(r, Species::Aq(Aq::H2O)), -10);
    assert_eq!(coef(r, Species::Phase(Phase::Goethite)), 4);
    assert_eq!(coef(r, Species::Aq(Aq::SO4)), 8);
    assert_eq!(coef(r, Species::Aq(Aq::Hplus)), 16);
    assert_eq!(r.terms.len(), 6);
}

#[test]
fn the_classic_weathering_reactions_have_their_coefficients() {
    use Aq::*;
    let ph = Species::Phase;
    let aq = Species::Aq;
    // 2 NaAlSi3O8 + 2 H+ + 9 H2O = Al2Si2O5(OH)4 + 2 Na+ + 4 H4SiO4
    let r = rx("albite to kaolinite: weathering");
    assert_eq!(r.terms.len(), 6);
    assert_eq!(coef(r, ph(Phase::Albite)), -2);
    assert_eq!(coef(r, aq(Hplus)), -2);
    assert_eq!(coef(r, aq(H2O)), -9);
    assert_eq!(coef(r, ph(Phase::Kaolinite)), 1);
    assert_eq!(coef(r, aq(Na)), 2);
    assert_eq!(coef(r, aq(H4SiO4)), 4);
    // CaAl2Si2O8 + 2 H+ + H2O = Al2Si2O5(OH)4 + Ca++
    let r = rx("anorthite to kaolinite: weathering");
    assert_eq!(r.terms.len(), 5);
    assert_eq!(
        [coef(r, ph(Phase::Anorthite)), coef(r, aq(Hplus)), coef(r, aq(H2O)), coef(r, ph(Phase::Kaolinite)), coef(r, aq(Ca))],
        [-1, -2, -1, 1, 1]
    );
    // 2 KAlSi3O8 + 2 H+ + 9 H2O = kaolinite + 2 K+ + 4 H4SiO4
    let r = rx("k-feldspar to kaolinite: weathering");
    assert_eq!(
        [
            coef(r, ph(Phase::KFeldspar)),
            coef(r, aq(Hplus)),
            coef(r, aq(H2O)),
            coef(r, ph(Phase::Kaolinite)),
            coef(r, aq(K)),
            coef(r, aq(H4SiO4))
        ],
        [-2, -2, -9, 1, 2, 4]
    );
    // Al2Si2O5(OH)4 + 5 H2O = 2 Al(OH)3 + 2 H4SiO4
    let r = rx("kaolinite to gibbsite: desilication");
    assert_eq!(
        [coef(r, ph(Phase::Kaolinite)), coef(r, aq(H2O)), coef(r, ph(Phase::Gibbsite)), coef(r, aq(H4SiO4))],
        [-1, -5, 2, 2]
    );
    // CaCO3 + CO2 + H2O = Ca++ + 2 HCO3-
    let r = rx("calcite: dissolution by carbonic acid");
    assert_eq!(
        [coef(r, ph(Phase::Calcite)), coef(r, aq(CO2aq)), coef(r, aq(H2O)), coef(r, aq(Ca)), coef(r, aq(HCO3))],
        [-1, -1, -1, 1, 2]
    );
    // CaMg(CO3)2 + 2 CO2 + 2 H2O = Ca++ + Mg++ + 4 HCO3-
    let r = rx("dolomite: dissolution by carbonic acid");
    assert_eq!(
        [
            coef(r, ph(Phase::Dolomite)),
            coef(r, aq(CO2aq)),
            coef(r, aq(H2O)),
            coef(r, aq(Ca)),
            coef(r, aq(Mg)),
            coef(r, aq(HCO3))
        ],
        [-1, -2, -2, 1, 1, 4]
    );
    // 2 Fe2SiO4 + O2 + 6 H2O = 4 FeOOH + 2 H4SiO4 (goethite) or
    // 2 Fe2SiO4 + O2 + 4 H2O = 2 Fe2O3 + 2 H4SiO4 (hematite)
    let r = rx("fayalite to goethite: oxidising weathering");
    assert_eq!(
        [coef(r, ph(Phase::Fayalite)), coef(r, aq(O2aq)), coef(r, aq(H2O)), coef(r, ph(Phase::Goethite)), coef(r, aq(H4SiO4))],
        [-2, -1, -6, 4, 2]
    );
    let r = rx("fayalite to hematite: oxidising weathering");
    assert_eq!(
        [coef(r, ph(Phase::Fayalite)), coef(r, aq(O2aq)), coef(r, aq(H2O)), coef(r, ph(Phase::Hematite)), coef(r, aq(H4SiO4))],
        [-2, -1, -4, 2, 2]
    );
    // Mg2SiO4 + 4 H+ = 2 Mg++ + H4SiO4
    let r = rx("forsterite: congruent dissolution");
    assert_eq!(
        [coef(r, ph(Phase::Forsterite)), coef(r, aq(Hplus)), coef(r, aq(Mg)), coef(r, aq(H4SiO4))],
        [-1, -4, 2, 1]
    );
    // CaMgSi2O6 + 4 H+ + 2 H2O = Ca++ + Mg++ + 2 H4SiO4
    let r = rx("diopside: congruent dissolution");
    assert_eq!(
        [
            coef(r, ph(Phase::Diopside)),
            coef(r, aq(Hplus)),
            coef(r, aq(H2O)),
            coef(r, aq(Ca)),
            coef(r, aq(Mg)),
            coef(r, aq(H4SiO4))
        ],
        [-1, -4, -2, 1, 1, 2]
    );
    // CaSO4.2H2O = Ca++ + SO4-- + 2 H2O ; NaCl = Na+ + Cl-
    let r = rx("gypsum: congruent dissolution");
    assert_eq!(
        [coef(r, ph(Phase::Gypsum)), coef(r, aq(Ca)), coef(r, aq(SO4)), coef(r, aq(H2O))],
        [-1, 1, 1, 2]
    );
    let r = rx("halite: congruent dissolution");
    assert_eq!(r.terms.len(), 3);
    assert_eq!([coef(r, ph(Phase::Halite)), coef(r, aq(Na)), coef(r, aq(Cl))], [-1, 1, 1]);
    // Carbonate precipitation from sea ions is the carbonic-acid reaction reversed.
    let fwd = rx("calcite: dissolution by carbonic acid");
    let back = rx("calcite: precipitation from sea ions");
    for &(s, c) in fwd.terms {
        assert_eq!(coef(back, s), -c);
    }
    assert_eq!(back.terms.len(), fwd.terms.len());
}

#[test]
fn scaled_formulas_give_whole_reactions() {
    // Smectite is K4 Ca50 Al315 Fe53 Mg70 Si765 O2400 H400 per formula unit
    // (45 Fe3+, 8 Fe2+). Dissolved to ions, the H+ taken is the charge of the
    // cations: 4 + 2 x 50 + 3 x 315 + 2 x 70 + 3 x 45 + 2 x 8 = 1340, and the
    // water follows from oxygen: 2400 + w = 4 x 765 gives w = 660 taken.
    let r = rx("smectite: congruent dissolution");
    let sme = |c| coef(r, Species::Aq(c));
    assert_eq!(ferric(Phase::Smectite), 45);
    assert_eq!(coef(r, Species::Phase(Phase::Smectite)), -1);
    assert_eq!(sme(Aq::Hplus), -(4 + 2 * 50 + 3 * 315 + 2 * 70 + 3 * 45 + 2 * 8));
    assert_eq!(sme(Aq::Hplus), -1340);
    assert_eq!(sme(Aq::H2O), -660);
    assert_eq!([sme(Aq::K), sme(Aq::Ca), sme(Aq::Al3), sme(Aq::Mg), sme(Aq::Fe3), sme(Aq::Fe2)], [4, 50, 315, 70, 45, 8]);
    assert_eq!(sme(Aq::H4SiO4), 765);
    // Illite is K13 Al53 Si67 O240 H40: H+ = 13 + 3 x 53 = 172; water
    // 240 + w = 4 x 67 gives w = 28 taken.
    let r = rx("illite: congruent dissolution");
    let ill = |c| coef(r, Species::Aq(c));
    assert_eq!(ill(Aq::Hplus), -172);
    assert_eq!(ill(Aq::H2O), -28);
    assert_eq!([ill(Aq::K), ill(Aq::Al3), ill(Aq::H4SiO4)], [13, 53, 67]);
    // The weathering of smectite to kaolinite takes two smectites to make
    // whole kaolinites (315 Al is odd), and K-feldspar to illite takes 53
    // feldspars to one illite (Al 53).
    let r = rx("smectite to kaolinite: weathering (ferric iron to goethite, ferrous iron stays dissolved)");
    assert_eq!(coef(r, Species::Phase(Phase::Smectite)), -2);
    assert_eq!(coef(r, Species::Phase(Phase::Kaolinite)), 315);
    assert_eq!(coef(r, Species::Phase(Phase::Goethite)), 90);
    let r = rx("k-feldspar to illite: weathering");
    assert_eq!(coef(r, Species::Phase(Phase::KFeldspar)), -53);
    assert_eq!(coef(r, Species::Phase(Phase::Illite)), 1);
}

#[test]
fn montmor_ca_and_analcime_have_the_llnl_reactions_times_their_scale() {
    // llnl.dat 13861: Ca.165Mg.33Al1.67Si4O10(OH)2 + 6 H+ = .165 Ca++ + .33 Mg++
    // + 1.67 Al+++ + 4 SiO2 + 4 H2O. Times 200, with SiO2 + 2 H2O = H4SiO4
    // (800 SiO2 take 1600 of the 800 H2O made, so 800 H2O are taken):
    //   Montmor-Ca + 1200 H+ + 800 H2O = 33 Ca++ + 66 Mg++ + 334 Al+++ + 800 H4SiO4
    // Charge: +1200 = 2 x 33 + 2 x 66 + 3 x 334 = 66 + 132 + 1002.
    let r = rx("montmor-ca: congruent dissolution");
    let c = |s| coef(r, s);
    let (p, a) = (Species::Phase, Species::Aq);
    assert_eq!(
        [
            c(p(Phase::MontmorCa)),
            c(a(Aq::Hplus)),
            c(a(Aq::H2O)),
            c(a(Aq::Ca)),
            c(a(Aq::Mg)),
            c(a(Aq::Al3)),
            c(a(Aq::H4SiO4))
        ],
        [-1, -1200, -800, 33, 66, 334, 800]
    );
    assert_eq!(r.terms.len(), 7);
    // llnl.dat 10057: Na.96Al.96Si2.04O6:H2O + 3.84 H+ = .96 Al+++ + .96 Na+ +
    // 2.04 SiO2 + 2.92 H2O. Times 25: 96 H+, 24 Al+++, 24 Na+, 51 SiO2, 73 H2O;
    // 51 SiO2 + 102 H2O = 51 H4SiO4, so 29 H2O are taken.
    let r = rx("analcime: congruent dissolution");
    let c = |s| coef(r, s);
    assert_eq!(
        [c(p(Phase::Analcime)), c(a(Aq::Hplus)), c(a(Aq::H2O)), c(a(Aq::Na)), c(a(Aq::Al3)), c(a(Aq::H4SiO4))],
        [-1, -96, -29, 24, 24, 51]
    );
    assert_eq!(r.terms.len(), 6);
}

#[test]
fn the_evaporite_salts_dissolve_to_the_ions_and_water_the_database_writes() {
    // pitzer.dat 243-404: each salt = its ions + its water of hydration.
    let want: [(&str, Phase, &[(Aq, i64)]); 8] = [
        ("glauberite", Phase::Glauberite, &[(Aq::Na, 2), (Aq::SO4, 2), (Aq::Ca, 1)]),
        ("polyhalite", Phase::Polyhalite, &[(Aq::K, 2), (Aq::Mg, 1), (Aq::Ca, 2), (Aq::SO4, 4), (Aq::H2O, 2)]),
        ("epsomite", Phase::Epsomite, &[(Aq::Mg, 1), (Aq::SO4, 1), (Aq::H2O, 7)]),
        ("hexahydrite", Phase::Hexahydrite, &[(Aq::Mg, 1), (Aq::SO4, 1), (Aq::H2O, 6)]),
        ("kieserite", Phase::Kieserite, &[(Aq::Mg, 1), (Aq::SO4, 1), (Aq::H2O, 1)]),
        ("carnallite", Phase::Carnallite, &[(Aq::K, 1), (Aq::Mg, 1), (Aq::Cl, 3), (Aq::H2O, 6)]),
        ("bischofite", Phase::Bischofite, &[(Aq::Mg, 1), (Aq::Cl, 2), (Aq::H2O, 6)]),
        ("kainite", Phase::Kainite, &[(Aq::K, 1), (Aq::Mg, 1), (Aq::SO4, 1), (Aq::Cl, 1), (Aq::H2O, 3)]),
    ];
    for (nm, ph, ions) in want {
        let d = rx(&format!("{nm}: congruent dissolution"));
        let pr = rx(&format!("{nm}: precipitation from sea ions"));
        assert_eq!(coef(d, Species::Phase(ph)), -1, "{nm}");
        assert_eq!(d.terms.len(), 1 + ions.len(), "{nm}");
        for &(q, n) in ions {
            assert_eq!(coef(d, Species::Aq(q)), n, "{nm} {}", q.name());
            // precipitation is the dissolution run backwards, term for term
            assert_eq!(coef(pr, Species::Aq(q)), -n, "{nm} {}", q.name());
        }
        assert_eq!(coef(pr, Species::Phase(ph)), 1, "{nm}");
        assert_eq!(pr.terms.len(), d.terms.len(), "{nm}");
    }
    // The two LLNL minerals' precipitation entries are theirs run backwards.
    for (nm, ph) in [("montmor-ca", Phase::MontmorCa), ("analcime", Phase::Analcime)] {
        let d = rx(&format!("{nm}: congruent dissolution"));
        let pr = rx(&format!("{nm}: precipitation from aqueous ions"));
        assert_eq!(coef(pr, Species::Phase(ph)), 1);
        for &(s, c) in d.terms {
            assert_eq!(coef(pr, s), -c, "{nm}");
        }
        assert_eq!(pr.terms.len(), d.terms.len(), "{nm}");
    }
}

// ------------------------------------------------------------------ apply

#[test]
fn apply_albite_weathering_moves_the_moles_and_keeps_the_book() {
    let r = rx("albite to kaolinite: weathering");
    let mut layer = layer_of(&[(Phase::Albite, 20), (Phase::Quartz, 7)]);
    let mut sol = [0i64; N_EL];
    sol[at(El::H)] = 1000;
    sol[at(El::O)] = 500;
    let before = total(&layer, &sol);
    let out = apply(r, 10, &mut layer, &mut sol).unwrap();
    // 10 x (2 albite + 2 H+ + 9 H2O = kaolinite + 2 Na+ + 4 H4SiO4).
    assert_eq!(layer.mol_of(Phase::Albite), 0);
    assert_eq!(layer.mol_of(Phase::Kaolinite), 10);
    assert_eq!(layer.mol_of(Phase::Quartz), 7);
    assert_eq!(sol[at(El::Na)], 20);
    assert_eq!(sol[at(El::Si)], 40);
    // The solution gives 2 + 18 = 20 H and 9 O a run and takes 16 H and 16 O
    // back in the silicic acid: H 1000 - 4 x 10 = 960, O 500 + 7 x 10 = 570
    // (the kaolinite in the layer holds the other 4 H and 9 O of each run).
    assert_eq!(sol[at(El::H)], 960);
    assert_eq!(sol[at(El::O)], 570);
    assert_eq!(out, Charge { h_plus: -20, net: 0 });
    assert_eq!(total(&layer, &sol), before);
    layer.check().unwrap();
}

#[test]
fn apply_keeps_the_book_for_every_reaction_and_runs_back() {
    for r in reactions() {
        // Enough of everything consumed: 10^4 mol of each phase, and a solution
        // holding 10^6 mol of every element.
        let consumed: Vec<(Phase, i64)> = r
            .terms
            .iter()
            .filter_map(|&(s, c)| match s {
                Species::Phase(p) if c < 0 => Some((p, 10_000)),
                _ => None,
            })
            .collect();
        let mut layer = layer_of(&consumed);
        let mut sol = [1_000_000i64; N_EL];
        let start_layer = layer.clone();
        let start_sol = sol;
        let before = total(&layer, &sol);
        let out = apply(r, 3, &mut layer, &mut sol).unwrap_or_else(|e| panic!("{}: {e}", r.name));
        assert_eq!(total(&layer, &sol), before, "{}: the book changed", r.name);
        assert_eq!(out.net, 0, "{}", r.name);
        assert_eq!(out.h_plus, 3 * coef(r, Species::Aq(Aq::Hplus)), "{}", r.name);
        for &(s, c) in r.terms {
            if let Species::Phase(p) = s {
                assert_eq!(layer.mol_of(p), start_layer.mol_of(p) + 3 * c, "{}: {}", r.name, name(p));
            }
        }
        layer.check().unwrap();
        // Backwards by the same extent puts everything back.
        let back = apply(r, -3, &mut layer, &mut sol).unwrap_or_else(|e| panic!("{} backwards: {e}", r.name));
        assert_eq!(back.h_plus, -out.h_plus, "{}", r.name);
        assert_eq!(layer, start_layer, "{}: layer after the round trip", r.name);
        assert_eq!(sol, start_sol, "{}: solution after the round trip", r.name);
    }
}

#[test]
fn apply_refuses_to_overdraw_a_phase_and_changes_nothing() {
    let r = rx("albite to kaolinite: weathering");
    // One albite where one run takes two.
    let mut layer = layer_of(&[(Phase::Albite, 1), (Phase::Quartz, 4)]);
    let mut sol = [1000i64; N_EL];
    let (l0, s0) = (layer.clone(), sol);
    let err = apply(r, 1, &mut layer, &mut sol).unwrap_err();
    assert_eq!(err, ReactionError::ShortPhase { phase: Phase::Albite, have: 1, want: 2 });
    assert_eq!((layer.clone(), sol), (l0.clone(), s0));
    // A phase the layer does not hold at all.
    let mut empty = layer_of(&[(Phase::Quartz, 4)]);
    let err = apply(r, 1, &mut empty, &mut sol).unwrap_err();
    assert_eq!(err, ReactionError::ShortPhase { phase: Phase::Albite, have: 0, want: 2 });
    assert_eq!(sol, s0);
    // A huge extent is a shortfall too, not an overflow.
    let err = apply(r, i64::MAX, &mut layer, &mut sol).unwrap_err();
    assert!(matches!(err, ReactionError::ShortPhase { phase: Phase::Albite, .. }), "{err:?}");
    assert_eq!((layer, sol), (l0, s0));
    // Running it backwards overdraws the kaolinite the layer does not have.
    let mut layer = layer_of(&[(Phase::Quartz, 4)]);
    let err = apply(r, -1, &mut layer, &mut sol).unwrap_err();
    assert_eq!(err, ReactionError::ShortPhase { phase: Phase::Kaolinite, have: 0, want: 1 });
}

#[test]
fn apply_refuses_to_overdraw_the_solution_and_changes_nothing() {
    // Ca++ + CO3-- = CaCO3 takes calcium out of the water; the water has none.
    let r = rx("calcite: precipitation from carbonate ion");
    let mut layer = layer_of(&[(Phase::Quartz, 3)]);
    let mut sol = [0i64; N_EL];
    sol[at(El::C)] = 10;
    sol[at(El::O)] = 100;
    let (l0, s0) = (layer.clone(), sol);
    let err = apply(r, 1, &mut layer, &mut sol).unwrap_err();
    assert_eq!(err, ReactionError::ShortSolution { el: El::Ca, have: 0, want: 1 });
    assert_eq!((layer.clone(), sol), (l0.clone(), s0));
    // With the calcium it runs, and the layer gains the calcite.
    sol[at(El::Ca)] = 1;
    apply(r, 1, &mut layer, &mut sol).unwrap();
    assert_eq!(layer.mol_of(Phase::Calcite), 1);
    assert_eq!(sol[at(El::Ca)], 0);
    assert_eq!(sol[at(El::C)], 9);
    assert_eq!(sol[at(El::O)], 97);
}

#[test]
fn apply_refuses_glass_overflow_and_a_bad_layer() {
    let mut sol = [1000i64; N_EL];
    let melt = Reaction { name: "melt", terms: &[(Species::Phase(Phase::Quartz), -1), (Species::Glass, 1)] };
    let mut layer = layer_of(&[(Phase::Quartz, 5)]);
    let (l0, s0) = (layer.clone(), sol);
    assert_eq!(apply(&melt, 1, &mut layer, &mut sol), Err(ReactionError::Glass));
    assert_eq!((layer.clone(), sol), (l0, s0));

    // The kaolinite count would pass i64::MAX.
    let r = rx("albite to kaolinite: weathering");
    let mut full = layer_of(&[(Phase::Albite, 2), (Phase::Kaolinite, i64::MAX)]);
    let mut big = [i64::MAX / 4; N_EL];
    let (l1, s1) = (full.clone(), big);
    assert_eq!(apply(r, 1, &mut full, &mut big), Err(ReactionError::Overflow("phase moles")));
    assert_eq!((full, big), (l1, s1));

    // A solution count that would pass i64::MAX (oxygen gained).
    let mut layer = layer_of(&[(Phase::Albite, 2)]);
    let mut sol = [i64::MAX - 1; N_EL];
    let s2 = sol;
    assert_eq!(apply(r, 1, &mut layer, &mut sol), Err(ReactionError::Overflow("solution moles")));
    assert_eq!(sol, s2);
    assert_eq!(layer.mol_of(Phase::Albite), 2);

    // A layer that fails its own check.
    let mut bad = layer_of(&[(Phase::Quartz, 5)]);
    bad.pore_water = -1;
    let mut sol = [1000i64; N_EL];
    assert!(matches!(apply(r, 1, &mut bad, &mut sol), Err(ReactionError::Layer(_))));
}

#[test]
fn a_phase_listed_twice_nets_out_before_the_check() {
    // -3 quartz and +1 quartz is -2 quartz, so a layer holding 2 can run it.
    // (Not balanced; apply moves moles and does not judge the reaction.)
    let r = Reaction {
        name: "twice",
        terms: &[(Species::Phase(Phase::Quartz), -3), (Species::Phase(Phase::Quartz), 1), (Species::Aq(Aq::H4SiO4), 2)],
    };
    let mut layer = layer_of(&[(Phase::Quartz, 2)]);
    let mut sol = [0i64; N_EL];
    let out = apply(&r, 1, &mut layer, &mut sol).unwrap();
    assert_eq!(layer.mol_of(Phase::Quartz), 0);
    assert_eq!(sol[at(El::Si)], 2);
    assert_eq!(out, Charge { h_plus: 0, net: 0 });
}
