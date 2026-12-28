use super::*;

#[test]
fn molar_masses_follow_the_atomic_weights() {
    // SiO2 = 28.085 + 2 x 15.999 = 60.083 g/mol; FeO = 71.844 (GRD's
    // calculator uses 71.8444 from older weights).
    assert!((Ox::SiO2.molar_mass() - 60.083).abs() < 1e-9);
    assert!((Ox::FeO.molar_mass() - 71.844).abs() < 1e-9);
    assert!((Ox::Al2O3.molar_mass() - 101.961).abs() < 1e-9);
    assert!((Ox::H2O.molar_mass() - 18.015).abs() < 1e-9);
}

#[test]
fn anhydrous_sums_to_one_hundred_and_drops_volatiles() {
    let a = Oxides::from_pairs(&[(Ox::SiO2, 50.0), (Ox::MgO, 10.0), (Ox::H2O, 2.0), (Ox::CO2, 0.5)]);
    let d = a.anhydrous();
    assert!((d.total() - 100.0).abs() < 1e-9);
    assert_eq!(d.get(Ox::H2O), 0.0);
    assert!((d.get(Ox::SiO2) - 50.0 * 100.0 / 60.0).abs() < 1e-9);
}

#[test]
fn feo_total_converts_ferric_iron_by_mass() {
    let a = Oxides::from_pairs(&[(Ox::Fe2O3, 10.0)]);
    // 2 x 71.844 / 159.687 = 0.89980...
    assert!((a.feo_total() - 8.998).abs() < 1e-3);
}
