use super::*;
use crate::world::chem::oxide::aw;
use crate::world::chem::phase::{molar_mass, name, PHASES};

const M: i64 = 1_000_000;

fn rel_close(a: f64, b: f64, tol: f64) -> bool {
    (a - b).abs() <= tol * a.abs().max(b.abs()).max(1e-300)
}

/// A layer of these phases (moles), with the given texture.
fn layer_of(phases: &[(Phase, i64)]) -> Layer {
    let mut l = Layer::new(Origin::Erupted, 0);
    for &(p, m) in phases {
        l.add(p, m).unwrap();
    }
    l
}

fn at(e: El) -> usize {
    e as usize
}

#[test]
fn el_order_is_the_index_order() {
    for (i, &e) in ELS.iter().enumerate() {
        assert_eq!(e as usize, i);
    }
}

#[test]
fn basalt_like_layer_has_exact_element_totals() {
    // 40 forsterite + 30 diopside + 50 anorthite + 20 albite + 5 magnetite,
    // each x 1e6 mol.
    let l = layer_of(&[
        (Phase::Forsterite, 40 * M),
        (Phase::Diopside, 30 * M),
        (Phase::Anorthite, 50 * M),
        (Phase::Albite, 20 * M),
        (Phase::Magnetite, 5 * M),
    ]);
    // Hand check of O (x 1e6): forsterite Mg2SiO4 gives 4 x 40 = 160;
    // diopside CaMgSi2O6 6 x 30 = 180; anorthite CaAl2Si2O8 8 x 50 = 400;
    // albite NaAlSi3O8 8 x 20 = 160; magnetite Fe3O4 4 x 5 = 20; sum 920.
    let mut want = [0i64; N_EL];
    want[at(El::O)] = 920 * M;
    want[at(El::Mg)] = (2 * 40 + 30) * M; // 110
    want[at(El::Si)] = (40 + 2 * 30 + 2 * 50 + 3 * 20) * M; // 260
    want[at(El::Ca)] = (30 + 50) * M; // 80
    want[at(El::Al)] = (2 * 50 + 20) * M; // 120
    want[at(El::Na)] = 20 * M;
    want[at(El::Fe)] = 15 * M;
    assert_eq!(l.elements().unwrap(), want);
    let wide = l.elements_wide().unwrap();
    for i in 0..N_EL {
        assert_eq!(wide[i], want[i] as i128);
    }
    // The mass is the element moles x atomic weights: also the phases' masses.
    let by_phase: f64 = l.phases.iter().map(|&(p, m)| m as f64 * molar_mass(p)).sum();
    assert!(rel_close(l.mass_g(), by_phase, 1e-12));
    assert!(rel_close(l.mass_g(), l.solid_mass_g(), 1e-15));
}

#[test]
fn forsterite_oxides_are_its_stoichiometric_wt_percent() {
    let l = layer_of(&[(Phase::Forsterite, 7)]);
    let ox = l.oxides();
    // Mg2SiO4 = 2 MgO + SiO2, masses from the atomic weights.
    let mgo = aw::MG + aw::O;
    let sio2 = aw::SI + 2.0 * aw::O;
    let total = 2.0 * mgo + sio2;
    assert!(rel_close(ox.get(Ox::MgO), 2.0 * mgo / total * 100.0, 1e-12));
    assert!(rel_close(ox.get(Ox::SiO2), sio2 / total * 100.0, 1e-12));
    assert!(rel_close(ox.total(), 100.0, 1e-12));
    // Nothing else is reported; and it does not depend on the mole count.
    for o in [Ox::TiO2, Ox::Al2O3, Ox::Fe2O3, Ox::FeO, Ox::CaO, Ox::H2O, Ox::CO2, Ox::S, Ox::Cl] {
        assert_eq!(ox.get(o), 0.0, "{}", o.name());
    }
    let big = layer_of(&[(Phase::Forsterite, 7 * M * M)]).oxides();
    assert!(rel_close(big.get(Ox::MgO), ox.get(Ox::MgO), 1e-12));
}

#[test]
fn every_phase_sums_to_its_mass_except_where_documented() {
    for &p in PHASES.iter() {
        let l = layer_of(&[(p, 1)]);
        let frac = l.oxides().total() / 100.0;
        let mass = molar_mass(p);
        let mm = |o: Ox| o.molar_mass();
        let expect = match p {
            // The organic phase is left out whole.
            Phase::Organic => 0.0,
            // S as S: sulphate oxygen is not in the analysis.
            Phase::Anhydrite => (mm(Ox::CaO) + aw::S) / mass,
            Phase::Gypsum => (mm(Ox::CaO) + aw::S + 2.0 * mm(Ox::H2O)) / mass,
            // Sulphide and halides: the cation is still reported as an oxide,
            // so its oxygen is extra.
            Phase::Pyrite => (mm(Ox::FeO) + 2.0 * aw::S) / mass,
            Phase::Pyrrhotite => (mm(Ox::FeO) + aw::S) / mass,
            Phase::Halite => (mm(Ox::Na2O) / 2.0 + aw::CL) / mass,
            Phase::Sylvite => (mm(Ox::K2O) / 2.0 + aw::CL) / mass,
            // The salts added with the evaporites follow the same rules:
            // sulphur and chlorine as the elements, hydration water as H2O,
            // each cation as its oxide.
            Phase::Glauberite => (mm(Ox::Na2O) + mm(Ox::CaO) + 2.0 * aw::S) / mass,
            Phase::Polyhalite => (mm(Ox::K2O) + mm(Ox::MgO) + 2.0 * mm(Ox::CaO) + 4.0 * aw::S + 2.0 * mm(Ox::H2O)) / mass,
            Phase::Epsomite => (mm(Ox::MgO) + aw::S + 7.0 * mm(Ox::H2O)) / mass,
            Phase::Hexahydrite => (mm(Ox::MgO) + aw::S + 6.0 * mm(Ox::H2O)) / mass,
            Phase::Kieserite => (mm(Ox::MgO) + aw::S + mm(Ox::H2O)) / mass,
            Phase::Carnallite => (mm(Ox::K2O) / 2.0 + mm(Ox::MgO) + 3.0 * aw::CL + 6.0 * mm(Ox::H2O)) / mass,
            Phase::Bischofite => (mm(Ox::MgO) + 2.0 * aw::CL + 6.0 * mm(Ox::H2O)) / mass,
            Phase::Kainite => (mm(Ox::K2O) / 2.0 + mm(Ox::MgO) + aw::CL + aw::S + 3.0 * mm(Ox::H2O)) / mass,
            // Everything else carries only oxide, hydroxide or carbonate
            // oxygen: the oxides add up to the mass.
            _ => 1.0,
        };
        assert!(rel_close(frac, expect, 1e-12) || (frac == 0.0 && expect == 0.0), "{}: {frac} vs {expect}", name(p));
    }
}

#[test]
fn magnetite_splits_iron_one_to_one_by_moles() {
    let l = layer_of(&[(Phase::Magnetite, 11)]);
    let ox = l.oxides();
    let n_feo = ox.get(Ox::FeO) / Ox::FeO.molar_mass();
    let n_fe2o3 = ox.get(Ox::Fe2O3) / Ox::Fe2O3.molar_mass();
    assert!(rel_close(n_feo, n_fe2o3, 1e-12), "FeO {n_feo} vs Fe2O3 {n_fe2o3}");
    assert!(ox.get(Ox::FeO) > 0.0);
    // Fe3O4 = FeO + Fe2O3, so it sums to its own mass.
    assert!(rel_close(ox.total(), 100.0, 1e-12));
    // Hematite is all Fe2O3; fayalite all FeO.
    let h = layer_of(&[(Phase::Hematite, 3)]).oxides();
    assert_eq!(h.get(Ox::FeO), 0.0);
    assert!(rel_close(h.total(), 100.0, 1e-12));
    let f = layer_of(&[(Phase::Fayalite, 3)]).oxides();
    assert_eq!(f.get(Ox::Fe2O3), 0.0);
    // A glass carries its own split: magnetite melted whole keeps 1:1.
    let mut g = Layer::new(Origin::Quenched, 1);
    g.add_glass(&Glass::of_phase(Phase::Magnetite, 11).unwrap()).unwrap();
    assert_eq!(g.glass.unwrap().fe3, 22);
    assert!(rel_close(g.oxides().get(Ox::FeO), ox.get(Ox::FeO), 1e-12));
    assert!(rel_close(g.oxides().get(Ox::Fe2O3), ox.get(Ox::Fe2O3), 1e-12));
}

#[test]
fn a_transfer_keeps_the_book() {
    let mut a = layer_of(&[(Phase::Forsterite, 100), (Phase::Quartz, 50), (Phase::Magnetite, 10)]);
    let mut b = layer_of(&[(Phase::Albite, 10)]);
    b.pore_water = 3;
    let before = Book::of(&[a.clone(), b.clone()]).unwrap();
    assert_eq!(before.el[at(El::Mg)], 200);
    // 30 forsterite leave A and come into B as glass.
    a.take(Phase::Forsterite, 30).unwrap();
    b.add_glass(&Glass::of_phase(Phase::Forsterite, 30).unwrap()).unwrap();
    assert_eq!(Book::of(&[a.clone(), b.clone()]).unwrap().same(&before), Ok(()));
    // 4 magnetite too: the ferric iron goes with them.
    a.take(Phase::Magnetite, 4).unwrap();
    b.add_glass(&Glass::of_phase(Phase::Magnetite, 4).unwrap()).unwrap();
    assert_eq!(b.glass.unwrap().fe3, 8);
    assert_eq!(b.glass.unwrap().el[at(El::Fe)], 12);
    let after = Book::of(&[a.clone(), b.clone()]).unwrap();
    assert_eq!(after.same(&before), Ok(()));
    assert_eq!(after, before);
    // One mole of quartz lost from A alone shows up as the difference.
    a.take(Phase::Quartz, 1).unwrap();
    let lost = Book::of(&[a, b]).unwrap();
    let d = lost.same(&before).unwrap_err();
    for e in ELS {
        let want = match e {
            El::Si => -1,
            El::O => -2,
            _ => 0,
        };
        assert_eq!(d[at(e)], want, "{e:?}");
    }
    assert_eq!(before.same(&lost).unwrap_err()[at(El::Si)], 1);
}

#[test]
fn take_below_zero_errors_and_changes_nothing() {
    let mut l = Layer::new(Origin::Intruded, 5);
    assert_eq!(l.take(Phase::Forsterite, 1), Err(LayerError::Short { phase: Phase::Forsterite, have: 0, want: 1 }));
    l.add(Phase::Forsterite, 3).unwrap();
    let held = l.clone();
    assert_eq!(l.take(Phase::Forsterite, 4), Err(LayerError::Short { phase: Phase::Forsterite, have: 3, want: 4 }));
    assert_eq!(l.take(Phase::Quartz, 1), Err(LayerError::Short { phase: Phase::Quartz, have: 0, want: 1 }));
    assert_eq!(l.take(Phase::Forsterite, -1), Err(LayerError::Negative("moles taken")));
    assert_eq!(l, held);
    // Taking exactly what is there empties the entry; zero is a no-op.
    l.take(Phase::Forsterite, 0).unwrap();
    assert_eq!(l, held);
    l.take(Phase::Forsterite, 3).unwrap();
    assert!(l.phases.is_empty());
    assert_eq!(l.elements().unwrap(), [0; N_EL]);
}

#[test]
fn add_merges_duplicates_keeps_phase_order_and_rejects_negatives() {
    let mut l = Layer::new(Origin::Clastic, 9);
    l.add(Phase::Quartz, 5).unwrap();
    l.add(Phase::Forsterite, 2).unwrap();
    l.add(Phase::Quartz, 7).unwrap();
    l.add(Phase::Albite, 0).unwrap();
    assert_eq!(l.phases, vec![(Phase::Forsterite, 2), (Phase::Quartz, 12)]);
    assert_eq!(l.mol_of(Phase::Quartz), 12);
    assert_eq!(l.mol_of(Phase::Albite), 0);
    let held = l.clone();
    assert_eq!(l.add(Phase::Quartz, -1), Err(LayerError::Negative("moles added")));
    assert_eq!(l, held);
    // The same moles added in another order are the same layer.
    let mut r = Layer::new(Origin::Clastic, 9);
    r.add(Phase::Quartz, 12).unwrap();
    r.add(Phase::Forsterite, 2).unwrap();
    assert_eq!(l, r);
}

#[test]
fn overflow_is_an_error_never_a_wrap() {
    // Quartz at i64::MAX moles: its Si fits an i64, its 2 O per mole do not.
    let q = layer_of(&[(Phase::Quartz, i64::MAX)]);
    let e = q.elements().unwrap_err();
    assert_eq!(e, LayerError::ElementOverflow(El::O));
    assert!(e.to_string().contains("overflow"), "{e}");
    // The wide sum is still exact.
    assert_eq!(q.elements_wide().unwrap()[at(El::O)], 2 * i64::MAX as i128);
    // Smectite (400 H a unit): H goes first.
    let s = layer_of(&[(Phase::Smectite, i64::MAX)]);
    assert_eq!(s.elements(), Err(LayerError::ElementOverflow(El::H)));
    // Two phases whose Cl each fits an i64 (2^62) but together does not.
    let two = layer_of(&[(Phase::Halite, i64::MAX / 2 + 1), (Phase::Sylvite, i64::MAX / 2 + 1)]);
    assert_eq!(layer_of(&[(Phase::Halite, i64::MAX / 2 + 1)]).elements().map(|e| e[at(El::Cl)]), Ok(1 << 62));
    assert_eq!(two.elements(), Err(LayerError::ElementOverflow(El::Cl)));
    // add refuses to wrap and leaves the layer alone.
    let mut l = layer_of(&[(Phase::Quartz, i64::MAX)]);
    let held = l.clone();
    assert_eq!(l.add(Phase::Quartz, 1), Err(LayerError::Overflow("phase moles")));
    assert_eq!(l, held);
    // So do the glass and the book.
    let mut g = Glass::of_phase(Phase::Halite, i64::MAX / 2).unwrap();
    let half = g;
    assert_eq!(g.add(&half), Ok(()));
    let held = g;
    let two_mol = Glass::of_phase(Phase::Halite, 2).unwrap();
    assert_eq!(g.add(&two_mol), Err(LayerError::Overflow("glass element moles")));
    assert_eq!(g, held);
    assert_eq!(Glass::of_phase(Phase::Quartz, i64::MAX), Err(LayerError::Overflow("glass element moles")));
    let mut b = Book { el: [i128::MAX; N_EL] };
    assert_eq!(b.add_layer(&layer_of(&[(Phase::Quartz, 1)])), Err(LayerError::Overflow("book element moles")));
    assert_eq!(b.el, [i128::MAX; N_EL]);
}

#[test]
fn thickness_of_pure_quartz_matches_hand_arithmetic() {
    // 1e11 mol x 22.69 cm3/mol (ds62 q) = 2.269e12 cm3 = 2.269e6 m3. Over
    // 1 km2 = 1e6 m2 that is 2.269 m of solid; at 100 permille pores the bulk
    // is 2.269 / 0.9 m.
    let km2 = 1.0e6;
    let mut l = layer_of(&[(Phase::Quartz, 100_000_000_000)]);
    assert!(rel_close(l.solid_volume_cm3().unwrap(), 2.269e12, 1e-12));
    assert!(rel_close(l.thickness_m(km2).unwrap(), 2.269, 1e-12));
    l.porosity_pm = 100;
    assert!(rel_close(l.thickness_m(km2).unwrap(), 2.269 / 0.9, 1e-12));
    // Twice the area, half the thickness.
    assert!(rel_close(l.thickness_m(2.0 * km2).unwrap(), 2.269 / 0.9 / 2.0, 1e-12));
    // Nothing to divide by.
    assert_eq!(l.thickness_m(0.0), None);
    assert_eq!(l.thickness_m(f64::NAN), None);
    assert_eq!(l.thickness_m(f64::INFINITY), None);
    l.porosity_pm = 1000;
    assert_eq!(l.thickness_m(km2), None);
    // An empty layer is zero thick, not None.
    assert_eq!(Layer::new(Origin::Erupted, 0).thickness_m(km2), Some(0.0));
}

#[test]
fn volume_is_none_with_glass_or_a_phase_without_a_volume() {
    let mut l = layer_of(&[(Phase::Forsterite, 10)]);
    assert!(rel_close(l.solid_volume_cm3().unwrap(), 436.6, 1e-12));
    // An empty glass is no glass.
    l.glass = Some(Glass::default());
    assert!(l.solid_volume_cm3().is_some());
    l.add_glass(&Glass::of_phase(Phase::Quartz, 1).unwrap()).unwrap();
    assert_eq!(l.solid_volume_cm3(), None);
    assert_eq!(l.thickness_m(1.0), None);
    // Opal, smectite, illite and organic have no read molar volume.
    for p in [Phase::Opal, Phase::Smectite, Phase::Illite, Phase::Organic] {
        let l = layer_of(&[(Phase::Quartz, 1), (p, 1)]);
        assert_eq!(l.solid_volume_cm3(), None, "{}", name(p));
    }
}

#[test]
fn organic_carbon_is_not_co2() {
    let l = layer_of(&[(Phase::Calcite, 1), (Phase::Organic, 10)]);
    let e = l.elements().unwrap();
    assert_eq!(e[at(El::C)], 11);
    assert_eq!(e[at(El::H)], 20);
    assert_eq!(e[at(El::O)], 13);
    assert_eq!(l.organic_c_mol(), 10);
    let ox = l.oxides();
    let solid = aw::CA + aw::C + 3.0 * aw::O + 10.0 * (aw::C + 2.0 * aw::H + aw::O);
    assert!(rel_close(ox.get(Ox::CO2), Ox::CO2.molar_mass() / solid * 100.0, 1e-12));
    assert!(rel_close(ox.get(Ox::CaO), Ox::CaO.molar_mass() / solid * 100.0, 1e-12));
    assert_eq!(ox.get(Ox::H2O), 0.0);
    // The analysis falls short of 100 by exactly the organic matter's share.
    assert!(rel_close(ox.total(), 100.0 * (1.0 - 10.0 * (aw::C + 2.0 * aw::H + aw::O) / solid), 1e-12));
    assert_eq!(layer_of(&[(Phase::Quartz, 4)]).organic_c_mol(), 0);
    // An all-organic layer reports no oxides.
    assert_eq!(layer_of(&[(Phase::Organic, 3)]).oxides().total(), 0.0);
}

#[test]
fn pore_water_and_solutes_count_in_the_book_but_not_in_the_rock_analysis() {
    let mut l = layer_of(&[(Phase::Quartz, 10)]);
    l.pore_water = 100;
    l.solutes[at(El::Na)] = 5;
    l.solutes[at(El::Cl)] = 5;
    let e = l.elements().unwrap();
    assert_eq!(e[at(El::H)], 200);
    assert_eq!(e[at(El::O)], 20 + 100);
    assert_eq!(e[at(El::Si)], 10);
    assert_eq!(e[at(El::Na)], 5);
    assert_eq!(e[at(El::Cl)], 5);
    let mass = 10.0 * (aw::SI + 2.0 * aw::O) + 100.0 * (2.0 * aw::H + aw::O) + 5.0 * aw::NA + 5.0 * aw::CL;
    assert!(rel_close(l.mass_g(), mass, 1e-12));
    assert!(rel_close(l.solid_mass_g(), 10.0 * (aw::SI + 2.0 * aw::O), 1e-12));
    // The rock is quartz alone; the wet analysis is of the whole layer.
    let dry = l.oxides();
    assert!(rel_close(dry.get(Ox::SiO2), 100.0, 1e-12));
    assert_eq!(dry.get(Ox::H2O), 0.0);
    assert_eq!(dry.get(Ox::Na2O), 0.0);
    let wet = l.oxides_wet();
    assert!(rel_close(wet.get(Ox::H2O), 100.0 * Ox::H2O.molar_mass() / mass * 100.0, 1e-12));
    assert!(rel_close(wet.get(Ox::Na2O), 2.5 * Ox::Na2O.molar_mass() / mass * 100.0, 1e-12));
    assert!(rel_close(wet.get(Ox::Cl), 5.0 * aw::CL / mass * 100.0, 1e-12));
    // Dissolved iron has no stated valence: counted as Fe2+.
    l.solutes[at(El::Fe)] = 2;
    assert_eq!(l.oxides_wet().get(Ox::Fe2O3), 0.0);
    assert!(l.oxides_wet().get(Ox::FeO) > 0.0);
}

#[test]
fn elements_without_an_oxide_stay_in_the_book_and_out_of_the_analysis() {
    // Every element is either oxygen, iron, an oxide row, or listed.
    for e in ELS {
        let covered = e == El::O || e == El::Fe || OXIDE_OF.iter().any(|&(x, _)| x == e) || UNANALYSED.contains(&e);
        assert!(covered, "{e:?}");
        if UNANALYSED.contains(&e) {
            assert!(OXIDE_OF.iter().all(|&(x, _)| x != e), "{e:?}");
        }
    }
    let mut g = Glass::default();
    g.el[at(El::Th)] = 2;
    g.el[at(El::U)] = 1;
    g.el[at(El::N)] = 3;
    g.el[at(El::Ar)] = 4;
    g.el[at(El::He)] = 5;
    g.el[at(El::Ne)] = 6;
    let mut l = Layer::new(Origin::Erupted, 0);
    l.add_glass(&g).unwrap();
    assert_eq!(l.elements().unwrap()[at(El::Th)], 2);
    assert_eq!(l.oxides().total(), 0.0);
    // Helium and neon have no read atomic weight, so they are not weighed.
    assert_eq!(l.unweighed_mol(), 11);
    assert!(rel_close(l.mass_g(), 2.0 * aw::TH + aw::U + 3.0 * aw::N + 4.0 * aw::AR, 1e-12));
}

#[test]
fn book_same_reports_the_difference_per_element() {
    let a = Book::of(&[layer_of(&[(Phase::Calcite, 4)])]).unwrap();
    let b = Book::of(&[layer_of(&[(Phase::Calcite, 3)]), layer_of(&[(Phase::Halite, 1)])]).unwrap();
    assert_eq!(a.same(&a), Ok(()));
    let d = a.same(&b).unwrap_err();
    for e in ELS {
        let want = match e {
            El::Ca => 1,
            El::C => 1,
            El::O => 3,
            El::Na | El::Cl => -1,
            _ => 0,
        };
        assert_eq!(d[at(e)], want, "{e:?}");
    }
    assert_eq!(Book::of(&[]).unwrap(), Book::default());
}

#[test]
fn a_handwritten_bad_layer_is_caught_by_check() {
    let mut l = layer_of(&[(Phase::Quartz, 1)]);
    l.phases.push((Phase::Albite, -1));
    assert_eq!(l.check(), Err(LayerError::Negative("phase moles")));
    assert_eq!(l.elements(), Err(LayerError::Negative("phase moles")));
    assert_eq!(Book::of(&[l]), Err(LayerError::Negative("phase moles")));

    let mut g = Layer::new(Origin::Quenched, 0);
    g.glass = Some(Glass { el: [0; N_EL], fe3: 1 });
    assert_eq!(g.check(), Err(LayerError::Fe3 { fe3: 1, fe: 0 }));
    let mut g = layer_of(&[(Phase::Quartz, 1)]);
    let held = g.clone();
    assert_eq!(g.add_glass(&Glass { el: [0; N_EL], fe3: 1 }), Err(LayerError::Fe3 { fe3: 1, fe: 0 }));
    assert_eq!(g, held);

    let mut p = layer_of(&[(Phase::Quartz, 1)]);
    p.porosity_pm = 1001;
    assert_eq!(p.check(), Err(LayerError::Porosity(1001)));
    p.porosity_pm = 5;
    p.pore_water = -1;
    assert_eq!(p.check(), Err(LayerError::Negative("pore water moles")));
    let ok = layer_of(&[(Phase::Quartz, 1)]).with_texture(250, -3);
    assert_eq!((ok.porosity_pm, ok.grain_log2_um), (250, -3));
    assert_eq!(ok.check(), Ok(()));
}

#[test]
#[should_panic(expected = "invalid layer")]
fn a_derived_view_of_an_invalid_layer_panics_clearly() {
    let mut l = layer_of(&[(Phase::Quartz, 1)]);
    l.pore_water = -5;
    let _ = l.mass_g();
}
