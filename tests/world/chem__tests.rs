//! Cross-module benchmarks: measured lavas run through the chemistry.
use super::lava::*;
use super::name::*;
use super::oxide::{Ox, Oxides};

/// Kilauea 1959 summit lavas, Murata & Richter 1966 (USGS PP 537-A) Table 1
/// p. A5, typed from the page images (source notes: hawaii-tholeiite.md).
/// H2O = H2O+ + H2O-; F left out (the book carries no fluorine).
fn kilauea(id: &str) -> Oxides {
    let row: [f64; 15] = match id {
        // SiO2 Al2O3 Fe2O3 FeO MgO CaO Na2O K2O H2O+ H2O- TiO2 P2O5 MnO CO2 Cl
        "S-1" => [49.91, 12.69, 2.56, 8.86, 8.08, 11.92, 2.13, 0.55, 0.09, 0.02, 2.62, 0.25, 0.17, 0.01, 0.02],
        "S-2" => [50.07, 13.70, 1.39, 10.00, 7.23, 11.55, 2.30, 0.60, 0.00, 0.02, 2.75, 0.28, 0.17, 0.00, 0.02],
        "S-5" => [46.68, 9.52, 1.57, 10.30, 19.52, 8.26, 1.52, 0.35, 0.00, 0.01, 1.80, 0.18, 0.17, 0.02, 0.01],
        _ => unreachable!(),
    };
    let r = row;
    Oxides::from_pairs(&[
        (Ox::SiO2, r[0]),
        (Ox::Al2O3, r[1]),
        (Ox::Fe2O3, r[2]),
        (Ox::FeO, r[3]),
        (Ox::MgO, r[4]),
        (Ox::CaO, r[5]),
        (Ox::Na2O, r[6]),
        (Ox::K2O, r[7]),
        (Ox::H2O, r[8] + r[9]),
        (Ox::TiO2, r[10]),
        (Ox::P2O5, r[11]),
        (Ox::MnO, r[12]),
        (Ox::CO2, r[13]),
        (Ox::Cl, r[14]),
    ])
}

#[test]
fn kilauea_1959_lavas_name_themselves_basalt() {
    // Murata & Richter call them olivine tholeiite (S-5, 19.5% MgO, is
    // olivine-rich); TAS by SiO2 and alkalis alone puts all three in basalt.
    assert_eq!(tas(&kilauea("S-1")), Tas::Basalt);
    assert_eq!(tas(&kilauea("S-2")), Tas::Basalt);
    // S-5 (46.68 SiO2, 1.87 alkalis) sits above picrobasalt's 45% SiO2 edge.
    assert_eq!(tas(&kilauea("S-5")), Tas::Basalt);
}

#[test]
fn kilauea_melt_viscosity_from_its_oxides() {
    for id in ["S-1", "S-2", "S-5"] {
        let ox = kilauea(id);
        for t_c in [1100.0, 1150.0, 1200.0] {
            println!("{id} {t_c} C: log10 eta {:.2} Pa s (in range {})", grd_log10_viscosity(&ox, t_c + 273.15), in_grd_range(&ox, t_c + 273.15));
        }
        println!("{id} Tg {:.0} K", glass_transition_k(&ox));
    }
}
