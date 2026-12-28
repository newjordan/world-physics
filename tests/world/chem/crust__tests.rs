use super::*;
use crate::world::chem::arc::{arc_parcel, ArcParcel, Wedge, DMM_HACKER, NICARAGUA_LOSS_80_100};
use crate::world::chem::oxide::Oxides;
use crate::world::chem::phase::molar_volume;
use crate::world::chem::{mantle, name, primary, quench, ridge};
use crate::world::cosmos::{Cosmos, Disc};

// Reference sources for the benchmarks below (source notes: continental-crust.md):
// - Rudnick & Gao 2003, Table 11 (p. 53): upper / middle / lower / bulk oxides, wt%;
// - Jagoutz & Kelemen 2015: Table 1 (arc-section bulks, `JK_BULK`), Fig. 16b (55-70% of
//   the melt mass foundered; cumulate/crust 2.04-2.39), the garnet instability (>1.0-1.2 GPa);
// - Kelemen & Behn 2016: 25-89%; 3377 kg/m3 pyrolite at 700 C and 3 GPa; BCC SiO2 54-65 wt%,
//   Mg# 0.43-0.55; Jagoutz & Kelemen: BCC SiO2 56-66;
// - Muntener & Ulmer 2018: cumulates 40-45 wt% SiO2, 28-41% liquid left, 60 wt% SiO2 at ~950 C;
// - Christensen & Mooney 1995: 41.1 km, 2830 kg/m3; Korenaga et al. 2017: 2880 kg/m3 (2800-2900),
//   Moho ~500 C, hypsometry Eq. 3.12; Hacker et al. 2015 Table 4: bulk-crust cases 2786-2950
//   kg/m3; ETOPO1: mean land 797 m (Whitehead & Clift 835 m);
// - the Earth's arc parent: the mean of the 35 Mariana primary melts of Kelley et al. 2010
//   (Electronic Appendix 4; arc__tests.rs KELLEY, arc-basalts.md section 2).

fn near(a: f64, b: f64, tol: f64) -> bool {
    (a - b).abs() <= tol
}

/// Rudnick & Gao 2003, Table 11: (oxide, upper, middle, lower, bulk), wt%.
const RG: [(Ox, f64, f64, f64, f64); 9] = [
    (Ox::SiO2, 66.6, 63.5, 53.4, 60.6),
    (Ox::TiO2, 0.64, 0.69, 0.82, 0.72),
    (Ox::Al2O3, 15.4, 15.0, 16.9, 15.9),
    (Ox::FeO, 5.04, 6.02, 8.57, 6.71),
    (Ox::MnO, 0.10, 0.10, 0.10, 0.10),
    (Ox::MgO, 2.48, 3.59, 7.24, 4.66),
    (Ox::CaO, 3.59, 5.25, 9.59, 6.41),
    (Ox::Na2O, 3.27, 3.39, 2.65, 3.07),
    (Ox::K2O, 2.80, 2.30, 0.61, 1.81),
];

/// The mean of the 35 Kelley et al. 2010 Mariana primary melts, wt% (Fe2O3 as FeO: 8.901 +
/// 0.8998 x 2.416), H2O 3.066, computed from the KELLEY table of arc__tests.rs.
fn kelley_mean() -> Oxides {
    Oxides::from_pairs(&[
        (Ox::SiO2, 46.267),
        (Ox::TiO2, 0.594),
        (Ox::Al2O3, 13.495),
        (Ox::FeO, 11.074),
        (Ox::MnO, 0.162),
        (Ox::MgO, 13.425),
        (Ox::CaO, 9.66),
        (Ox::Na2O, 1.683),
        (Ox::K2O, 0.331),
    ])
}

/// An arc parcel of 1e12 g of the Earth's observed primary arc melt (Kelley's mean, 3.066 wt%
/// water), the wedge mantle the DMM of Hacker 2008 (`arc::DMM_HACKER`).
fn earth() -> ArcParcel {
    let src = Oxides::from_pairs(&DMM_HACKER);
    let mut ap = arc_parcel(1350.0, NICARAGUA_LOSS_80_100, &src, &Wedge::default(), 1.0e12);
    let mut el = primary::element_moles(&primary::source_vector(&kelley_mean()), 1.0e12);
    let h2o = libm::round(1.0e12 * 0.03066 / Ox::H2O.molar_mass()) as i64;
    el[El::H as usize] += 2 * h2o;
    el[El::O as usize] += h2o;
    ap.melt = Glass { el, fe3: 0 };
    ap
}

/// Seed 22's arc parcel as the realm makes it (`realm::arc_template`): the planet's own Sossi
/// mantle, T_P from its heat (`ridge::ambient_t_p_c`), the ridge's depleted residue as the wedge,
/// Abers et al.'s Nicaragua slab water (`NICARAGUA_LOSS_80_100`, 10.1 Tg/Myr/m, the realm's
/// `Settings::slab_water_flux`), the default wedge, 1e12 g of mantle; its gravity.
fn seed22() -> (ArcParcel, MeltPath, f64, f64) {
    let c = Cosmos::of_with(22, Disc::Sossi2022);
    let ox = mantle::silicate_oxides(&c.bodies[c.home.index]);
    let (heat, g_milli) = (c.home.heat as f64, c.home.gravity as f64);
    let tp = ridge::ambient_t_p_c(heat);
    let rs = ridge::Settings::default().on_gravity(g_milli);
    let rp = ridge::parcel(tp, ridge::H2O_MOR_PPM, &ox, 1.0e18, &rs);
    let wedge_src = quench::glass_oxides(&rp.residue).anhydrous();
    let wedge = Wedge::default();
    let mut ap = arc_parcel(tp, NICARAGUA_LOSS_80_100, &wedge_src, &wedge, 1.0e12);
    if !ap.arc.melts() {
        ap = arc_parcel(tp, NICARAGUA_LOSS_80_100, &ox, &wedge, 1.0e12);
    }
    (ap, MeltPath::default().on_gravity(g_milli), tp, g_milli)
}

fn dry(l: &Glass) -> Oxides {
    quench::glass_oxides(l).anhydrous()
}

fn mg_number(o: &Oxides) -> f64 {
    let (mg, fe) = (o.get(Ox::MgO) / Ox::MgO.molar_mass(), o.get(Ox::FeO) / Ox::FeO.molar_mass());
    mg / (mg + fe)
}

// ---------------------------------------------------------------------------
// Density at P and T
// ---------------------------------------------------------------------------

#[test]
fn molar_volumes_at_298_k_and_1_bar_are_the_ds62_ones() {
    // V = dG/dP of the record's Tait equation at T0 and 1 bar is the record's V0.
    for p in [Phase::Forsterite, Phase::Diopside, Phase::Albite, Phase::Almandine, Phase::Pargasite, Phase::Anorthite, Phase::Quartz] {
        let v = molar_volume_pt(p, 0.0, thermo::T0).expect("ds62 record");
        let v0 = molar_volume(p).expect("ds62 volume");
        println!("{p:?}: V(1 bar, 298 K) {v:.3} cm3/mol, ds62 V0 {v0:.3} ({:+.2}%)", (v - v0) / v0 * 100.0);
        // Quartz carries the Landau term of its alpha-beta transition, whose pressure derivative adds
        // 0.9% of volume at 298 K: the one phase here that is not V0.
        let tol = if p == Phase::Quartz { 0.015 } else { 0.005 };
        assert!((v - v0).abs() / v0 < tol, "{p:?}: {v} vs {v0}");
    }
    assert!(molar_volume_pt(Phase::Opal, 0.0, 300.0).is_none());
}

#[test]
fn density_rises_with_pressure_and_falls_with_temperature() {
    let rock = [(Phase::Forsterite, 100), (Phase::Diopside, 50)];
    let d = |p: f64, t: f64| density_pt(&rock, p, t).expect("density");
    println!("fo + di: {:.0} (1 bar, 298 K), {:.0} (12 kbar, 773 K), {:.0} (12 kbar, 1273 K), {:.0} (30 kbar, 773 K)", d(0.0, 298.15), d(12.0, 773.15), d(12.0, 1273.15), d(30.0, 773.15));
    assert!(d(12.0, 773.15) > d(0.0, 773.15));
    assert!(d(30.0, 773.15) > d(12.0, 773.15));
    assert!(d(12.0, 1273.15) < d(12.0, 773.15));
    // At 1 bar and 298 K it is the plain ds62 molar-volume density.
    let m = 100.0 * molar_mass(Phase::Forsterite) + 50.0 * molar_mass(Phase::Diopside);
    let v = 100.0 * molar_volume(Phase::Forsterite).unwrap() + 50.0 * molar_volume(Phase::Diopside).unwrap();
    assert!(near(d(0.0, thermo::T0), m / v * 1.0e3, 0.005 * m / v * 1.0e3));
    assert!(density_pt(&[], 1.0, 800.0).is_none());
}

// ---------------------------------------------------------------------------
// The hypsometry and the freeboard
// ---------------------------------------------------------------------------

#[test]
fn korenaga_hypsometry_gives_the_mean_land_height() {
    // Eq. (3.12): continuous at its breaks, sea level at x3, mean land 0.814 km (the extract's
    // integral), inside ETOPO1's 797 m and Whitehead & Clift's 835 m.
    let m = korenaga_land_mean_km();
    println!("mean land height by Eq. 3.12: {:.3} km (ETOPO1 0.797, Whitehead & Clift 0.835, the extract 0.814)", m);
    assert!(m > ETOPO1_LAND_KM && m < 0.835, "{m}");
    assert!(near(m, 0.814, 0.005));
    assert!(near(korenaga_z_km(0.725).unwrap(), 0.0, 0.01));
    assert!(near(korenaga_z_km(0.575).unwrap(), -2.448, 0.01));
    assert!(near(korenaga_z_km(1.0).unwrap(), 5.5, 0.1));
    assert!(korenaga_z_km(0.5).is_none());
    // continuous at x2 (the extract: -0.2045 / -0.2007)
    assert!(near(korenaga_z_km(0.657 - 1e-9).unwrap(), korenaga_z_km(0.657).unwrap(), 0.01));
}

#[test]
fn the_earth_reference_column_stands_at_the_mean_land_height() {
    let f = freeboard(CM_THICKNESS_KM, CM_DENSITY, RHO_MANTLE);
    println!("41.1 km of 2830 over 3300: Airy {:.3} km above the mantle level (the extract: 5.84 at 41.0 km), height {:.3} km", f.airy_km, f.height_km);
    assert!(near(freeboard(41.0, CM_DENSITY, RHO_MANTLE).airy_km, 5.84, 0.01));
    assert!(near(f.height_km, ETOPO1_LAND_KM, 1e-12));
    // Korenaga's 2880 stands 0.6 km lower; a column 72.7 km thick of 3035 stands as high as the 41 km one.
    let k = freeboard(CM_THICKNESS_KM, KORENAGA_RHO_CC, RHO_MANTLE);
    println!("41.1 km of 2880: Airy {:.2} km (the extract: 5.22 at 41 km), height {:.2} km", k.airy_km, k.height_km);
    assert!(near(freeboard(41.0, 2880.0, 3300.0).airy_km, 5.22, 0.01));
    assert!(k.height_km < f.height_km);
    let high = freeboard(72.7, 3035.0, 3300.0);
    assert!(near(high.airy_km, f.airy_km, 0.06), "{}", high.airy_km);
    // A denser crust stands lower.
    assert!(freeboard(41.0, 3000.0, 3300.0).height_km < freeboard(41.0, 2800.0, 3300.0).height_km);
}

// ---------------------------------------------------------------------------
// The experimental liquid lines of descent (arc-lld.md): the benchmarks
// ---------------------------------------------------------------------------

/// An arc parcel of 1e12 g of the melt `ox` (wt%, anhydrous oxides with Fe2O3 and FeO as
/// printed: total iron goes in as FeO and the path's `fe3_over_fe` puts the ferric oxygen back),
/// holding `h2o_wt` wt% H2O of the total, over the Earth's wedge source.
fn parcel_of(ox: &[(Ox, f64)], h2o_wt: f64) -> ArcParcel {
    let mut ap = earth();
    let dry_g = 1.0e12 * (1.0 - h2o_wt / 100.0);
    let mut el = primary::element_moles(&primary::source_vector(&Oxides::from_pairs(ox)), dry_g);
    let h2o = libm::round(1.0e12 * h2o_wt / 100.0 / Ox::H2O.molar_mass()) as i64;
    el[El::H as usize] += 2 * h2o;
    el[El::O as usize] += h2o;
    ap.melt = Glass { el, fe3: 0 };
    ap
}

/// Nandedkar et al. 2014, Table 1: RDC156, the near-primary olivine tholeiite (3.00 wt% H2O
/// in the 100); P2O5 (0.10) is left out (the ten oxides of `primary`).
fn rdc156() -> ArcParcel {
    parcel_of(
        &[
            (Ox::SiO2, 48.43),
            (Ox::TiO2, 0.68),
            (Ox::Al2O3, 15.19),
            (Ox::Fe2O3, 1.64),
            (Ox::FeO, 6.65),
            (Ox::MnO, 0.15),
            (Ox::MgO, 10.13),
            (Ox::CaO, 11.57),
            (Ox::Na2O, 1.86),
            (Ox::K2O, 0.59),
        ],
        3.0,
    )
}

/// Ulmer et al. 2018, Table 1: 85-44, the high-Mg basaltic andesite (5.00 wt% H2O).
fn ulmer_ba() -> ArcParcel {
    parcel_of(
        &[
            (Ox::SiO2, 52.34),
            (Ox::TiO2, 0.64),
            (Ox::Al2O3, 15.80),
            (Ox::Fe2O3, 1.33),
            (Ox::FeO, 6.75),
            (Ox::MnO, 0.19),
            (Ox::MgO, 10.42),
            (Ox::CaO, 9.91),
            (Ox::Na2O, 2.22),
            (Ox::K2O, 0.40),
        ],
        5.0,
    )
}

/// Ulmer et al. 2018, Table 1: RC158c, the high-Mg basalt (3.0 wt% H2O); Cr2O3 0.16 and NiO 0.04
/// are in `primary`'s ten as Cr2O3 only.
fn ulmer_mb() -> ArcParcel {
    parcel_of(
        &[
            (Ox::SiO2, 47.41),
            (Ox::TiO2, 0.72),
            (Ox::Al2O3, 12.80),
            (Ox::Cr2O3, 0.16),
            (Ox::Fe2O3, 3.25),
            (Ox::FeO, 6.44),
            (Ox::MnO, 0.19),
            (Ox::MgO, 17.04),
            (Ox::CaO, 10.33),
            (Ox::Na2O, 1.22),
            (Ox::K2O, 0.40),
        ],
        3.0,
    )
}

/// One experiment of a liquid line of descent: T (C), F (the liquid, % of the initial melt's
/// mass), then the liquid's SiO2, Al2O3, FeO (total), MgO, CaO, anhydrous, wt% (EA2 of
/// Muntener & Ulmer 2018, the authors' own renormalisation).
type Exp = (f64, f64, [f64; 5]);

/// Nandedkar et al. 2014, 0.7 GPa (arc-lld.md 0b and 1.2; EA2 liquids).
const NANDEDKAR: [Exp; 17] = [
    (1170.0, 100.0, [50.33, 15.06, 8.78, 10.18, 12.14]),
    (1150.0, 98.1, [50.50, 15.43, 8.74, 9.57, 12.35]),
    (1100.0, 92.3, [50.52, 16.22, 8.83, 8.63, 11.92]),
    (1070.0, 79.5, [50.78, 18.64, 8.36, 7.23, 10.82]),
    (1055.0, 75.3, [50.78, 19.40, 8.41, 6.73, 10.29]),
    (1040.0, 60.2, [53.82, 20.18, 8.11, 5.04, 8.77]),
    (1025.0, 60.2, [53.59, 19.78, 8.41, 4.74, 8.31]),
    (1010.0, 44.8, [57.09, 19.79, 7.13, 2.93, 7.32]),
    (980.0, 41.1, [60.16, 19.29, 4.70, 2.85, 7.32]),
    (950.0, 35.3, [63.21, 18.40, 4.22, 2.32, 5.81]),
    (920.0, 32.1, [65.22, 18.09, 3.23, 1.63, 5.17]),
    (890.0, 27.8, [69.05, 16.99, 2.06, 1.44, 3.79]),
    (860.0, 26.7, [69.76, 17.12, 1.84, 1.19, 3.73]),
    (830.0, 24.8, [72.51, 16.29, 1.08, 0.92, 2.92]),
    (780.0, 22.0, [74.78, 15.08, 0.77, 0.58, 1.82]),
    (730.0, 19.3, [77.42, 13.67, 0.52, 0.30, 1.03]),
    (700.0, 14.2, [78.23, 13.22, 0.30, 0.13, 0.18]),
];

/// Ulmer et al. 2018, 1.0 GPa, the high-Mg basaltic andesite FC series (arc-lld.md 0b and 3.5).
const ULMER_BA: [Exp; 16] = [
    (1230.0, 100.0, [52.34, 15.73, 8.38, 10.26, 9.89]),
    (1200.0, 97.8, [52.14, 15.68, 8.86, 9.61, 10.17]),
    (1170.0, 89.8, [52.79, 16.76, 8.37, 8.07, 10.20]),
    (1140.0, 85.3, [54.24, 17.02, 7.82, 7.19, 9.99]),
    (1110.0, 80.3, [54.17, 18.20, 6.73, 6.72, 9.74]),
    (1080.0, 70.2, [54.93, 19.66, 6.83, 4.97, 8.65]),
    (1050.0, 65.0, [55.45, 20.00, 6.92, 4.22, 8.76]),
    (1020.0, 60.3, [56.14, 20.39, 6.76, 3.36, 8.52]),
    (990.0, 59.7, [56.20, 20.89, 6.18, 3.65, 8.40]),
    (980.0, 59.2, [55.75, 20.89, 5.97, 3.20, 8.70]),
    (950.0, 54.7, [57.16, 21.47, 5.75, 2.80, 8.14]),
    (900.0, 41.8, [62.29, 19.99, 4.34, 1.23, 6.77]),
    (850.0, 35.6, [66.21, 18.72, 3.23, 0.53, 5.56]),
    (800.0, 26.9, [70.65, 16.90, 1.97, 0.40, 3.68]),
    (750.0, 24.0, [73.63, 15.72, 1.03, 0.47, 2.90]),
    (720.0, 19.7, [74.50, 15.54, 0.91, 0.42, 2.37]),
];

/// Ulmer et al. 2018, 1.0 GPa, the high-Mg basalt FC series (F of the first row is already 89.8).
const ULMER_MB: [Exp; 15] = [
    (1230.0, 89.8, [48.08, 13.28, 10.22, 13.42, 11.97]),
    (1200.0, 82.6, [47.32, 15.19, 9.76, 11.23, 13.39]),
    (1170.0, 67.5, [47.63, 17.65, 9.68, 9.53, 12.10]),
    (1140.0, 57.1, [48.05, 18.52, 10.25, 8.07, 11.16]),
    (1110.0, 43.8, [50.94, 19.59, 9.18, 6.14, 9.48]),
    (1080.0, 38.3, [53.15, 18.85, 9.22, 4.77, 8.56]),
    (1050.0, 36.3, [53.78, 19.26, 9.38, 4.08, 8.52]),
    (1020.0, 34.2, [57.45, 18.92, 7.79, 2.97, 7.46]),
    (990.0, 33.9, [58.96, 18.45, 6.25, 3.01, 7.39]),
    (980.0, 34.0, [57.52, 18.79, 6.96, 2.66, 7.70]),
    (950.0, 32.0, [57.91, 19.24, 6.63, 2.41, 7.42]),
    (900.0, 24.9, [63.48, 19.08, 4.33, 1.12, 6.07]),
    (850.0, 22.5, [66.42, 18.45, 2.99, 0.49, 5.29]),
    (800.0, 18.2, [70.18, 16.84, 1.83, 0.37, 3.53]),
    (750.0, 16.4, [72.40, 16.06, 1.01, 0.42, 3.01]),
];

/// The model's liquid line: (F, anhydrous SiO2, TiO2, Al2O3, FeO, MgO, CaO, Na2O, K2O), starting
/// with the input melt itself at F = 1.
fn model_line(d: &Differentiation) -> Vec<(f64, [f64; 8])> {
    let mut v = Vec::new();
    let el: [f64; N_EL] = std::array::from_fn(|i| d.input.el[i] as f64);
    let w = thermo::oxide_weights(&el);
    let fe = w[4] + w[3] * 2.0 * Ox::FeO.molar_mass() / Ox::Fe2O3.molar_mass();
    let a = [w[0], w[1], w[2], fe, w[5], w[6], w[7], w[8]];
    let t: f64 = a.iter().sum();
    v.push((1.0, a.map(|x| x / t * 100.0)));
    for s in &d.steps {
        if s.f_liquid > 0.0 {
            v.push((s.f_liquid, s.liquid_anhydrous()));
        }
    }
    v
}

/// The model's liquid at liquid fraction `f`, linear between its steps (None outside them).
fn model_at(line: &[(f64, [f64; 8])], f: f64) -> Option<[f64; 8]> {
    for w in line.windows(2) {
        let (a, b) = (w[0], w[1]);
        if f <= a.0 + 1e-12 && f >= b.0 - 1e-12 {
            let x = if (a.0 - b.0).abs() < 1e-12 { 0.0 } else { (a.0 - f) / (a.0 - b.0) };
            return Some(std::array::from_fn(|i| a.1[i] + x * (b.1[i] - a.1[i])));
        }
    }
    None
}

/// Print the model's liquid against an experimental series at the experiments' own F and return
/// the mean absolute difference of each of SiO2, Al2O3, FeO, MgO, CaO over the rows the model
/// reaches (F inside its line), and how many rows that is.
fn compare_line(name: &str, d: &Differentiation, exps: &[Exp]) -> ([f64; 5], usize) {
    let line = model_line(d);
    // the model's own F at each experiment's T by the path (the nearest step in T)
    println!("{name}: liquidus {:.0} C, stop {:?}, {} steps; model liquid at the experiments' F (model / experiment, diff):", d.liquidus_c, d.stop, d.steps.len());
    println!("   T exp |  F exp | model F at T |        SiO2         |        Al2O3        |        FeO          |        MgO          |        CaO");
    let mut sum = [0.0; 5];
    let mut n = 0;
    let idx = [0usize, 2, 3, 4, 5];
    for &(t, f, ex) in exps {
        let near = d.steps.iter().min_by(|a, b| (a.t_c - t).abs().partial_cmp(&(b.t_c - t).abs()).unwrap());
        let fm = near.filter(|s| (s.t_c - t).abs() <= 15.0).map_or(f64::NAN, |s| s.f_liquid * 100.0);
        match model_at(&line, f / 100.0) {
            Some(m) => {
                let cells: Vec<String> = (0..5).map(|k| format!("{:6.2}/{:6.2} {:+6.2}", m[idx[k]], ex[k], m[idx[k]] - ex[k])).collect();
                println!("  {t:6.0} | {f:6.1} | {fm:6.1}       | {}", cells.join(" | "));
                for k in 0..5 {
                    sum[k] += (m[idx[k]] - ex[k]).abs();
                }
                n += 1;
            }
            None => println!("  {t:6.0} | {f:6.1} | {fm:6.1}       | (F outside the model line, which ends at {:.1})", line.last().unwrap().0 * 100.0),
        }
    }
    let mean = sum.map(|s| s / n.max(1) as f64);
    println!("  mean |diff| over {n} rows: SiO2 {:.2}, Al2O3 {:.2}, FeO {:.2}, MgO {:.2}, CaO {:.2}", mean[0], mean[1], mean[2], mean[3], mean[4]);
    (mean, n)
}

fn print_steps(name: &str, d: &Differentiation) {
    println!("{name}: input {:.0} kt melt, liquidus {:.1} C, stop {:?}", quench::glass_mass_g(&d.input) / 1.0e9, d.liquidus_c, d.stop);
    println!("   T C   P kbar   F %   H2O wt  xtal%  rho_Moho equil  rho_800  found | out H2O  CO2 mol | CO2 ppm (cap) | crystals");
    for s in &d.steps {
        let ph: Vec<String> = s.crystals.iter().take(6).map(|(n, w)| format!("{n} {w:.0}")).collect();
        println!(
            "  {:6.1} {:6.2} {:6.1}  {:6.2} {:6.2}  {:7.0} {:7.0} {:7.0}  {:5} | {:9} {:8} | {:6.0} ({:5.0}) | {}",
            s.t_c,
            s.p_kbar,
            s.f_liquid * 100.0,
            s.liquid_wt[9],
            s.crystal_frac * 100.0,
            s.rho_moho,
            s.rho_equil,
            s.rho_mu06,
            s.founders,
            s.h2o_out_mol,
            s.co2_out_mol,
            s.co2_ppm,
            s.co2_capacity_ppm,
            ph.join(", ")
        );
    }
}

fn cached<T: Send + Sync + 'static>(cell: &'static std::sync::OnceLock<T>, f: impl FnOnce() -> T) -> &'static T {
    cell.get_or_init(f)
}

fn run_nandedkar() -> &'static Differentiation {
    static C: std::sync::OnceLock<Differentiation> = std::sync::OnceLock::new();
    cached(&C, || differentiate_melt(&rdc156(), &MeltPath::default().isobaric(7.0)).expect("Nandedkar's path"))
}

fn run_ulmer_ba() -> &'static Differentiation {
    static C: std::sync::OnceLock<Differentiation> = std::sync::OnceLock::new();
    cached(&C, || differentiate_melt(&ulmer_ba(), &MeltPath::default().isobaric(10.0)).expect("Ulmer's ba path"))
}

fn run_ulmer_mb() -> &'static Differentiation {
    static C: std::sync::OnceLock<Differentiation> = std::sync::OnceLock::new();
    cached(&C, || differentiate_melt(&ulmer_mb(), &MeltPath::default().isobaric(10.0)).expect("Ulmer's Mb path"))
}

fn run_seed22() -> &'static Differentiation {
    static C: std::sync::OnceLock<Differentiation> = std::sync::OnceLock::new();
    cached(&C, || {
        let (a, p, _, _) = seed22();
        differentiate_melt(&a, &p).expect("seed 22's path")
    })
}

fn run_earth() -> &'static Differentiation {
    static C: std::sync::OnceLock<Differentiation> = std::sync::OnceLock::new();
    cached(&C, || differentiate_melt(&earth(), &MeltPath::default()).expect("the Earth's path"))
}

// ---------------------------------------------------------------------------
// The melt-based path: books, liquid lines, foundering, gases, crust
// ---------------------------------------------------------------------------

fn closes(d: &Differentiation) {
    let gas = d.gases.elements();
    for k in 0..N_EL {
        assert!(d.crust.el[k] >= 0 && d.cumulates_foundered.el[k] >= 0 && d.cumulates_kept.el[k] >= 0 && d.liquid.el[k] >= 0, "negative moles of element {k}");
        assert_eq!(d.crust.el[k] + d.cumulates_foundered.el[k] + gas[k], d.input.el[k], "element {k}: crust + foundered + gas is not the input");
        assert_eq!(d.liquid.el[k] + d.cumulates_kept.el[k], d.crust.el[k], "element {k}: liquid + kept is not the crust");
    }
    assert_eq!((d.crust.fe3, d.liquid.fe3, d.cumulates_foundered.fe3, d.cumulates_kept.fe3), (0, 0, 0, 0));
    let sum = d.foundered_fraction + d.kept_fraction + d.liquid_fraction + d.gas_fraction;
    assert!((sum - 1.0).abs() < 1e-9, "mass shares sum to {sum}");
}

#[test]
fn the_books_close_in_whole_moles() {
    for (name, d) in [("Nandedkar", run_nandedkar()), ("Ulmer ba", run_ulmer_ba()), ("Ulmer Mb", run_ulmer_mb()), ("seed 22", run_seed22()), ("Earth", run_earth())] {
        closes(d);
        // the air account is the same moles in the book's own type
        let air = d.gases.air_account();
        for k in 0..N_EL {
            assert_eq!(air[k], d.gases.elements()[k] as i128);
        }
        println!(
            "{name}: {} steps, stop {:?}; of the melt {:.3} foundered, {:.3} kept, {:.3} residual liquid, {:.3} gas; every element closes",
            d.steps.len(),
            d.stop,
            d.foundered_fraction,
            d.kept_fraction,
            d.liquid_fraction,
            d.gas_fraction
        );
        assert!(d.steps.iter().all(|s| s.crystal_el.iter().all(|&x| x >= 0)));
        // the input has the oxygen of the ferric iron and the volatiles on its book
        assert!(d.input.fe3 > 0 && d.input.el[El::C as usize] > 0 && d.input.el[El::S as usize] > 0);
    }
}

#[test]
fn a_melt_with_no_liquidus_or_none_is_an_error() {
    let a = earth();
    let mut none = a.clone();
    none.melt = Glass::default();
    assert_eq!(differentiate_melt(&none, &MeltPath::default()), Err(CrustError::NoMelt));
    // the search starts below the liquidus: there is no liquid to start from
    let path = MeltPath { t_top_c: 1000.0, t_max_c: 1000.0, ..MeltPath::default() };
    assert_eq!(differentiate_melt(&a, &path), Err(CrustError::NoLiquidus));
    // (the second pass walks up from the top of the first to `t_max_c`: a window that ends where it starts has no walk, and the melt's liquidus
    // above it is the answer's reason; with the walk, the same melt has its liquidus)
    let d = differentiate_melt(&a, &MeltPath { t_top_c: 1000.0, max_steps: 0, ..MeltPath::default() }).expect("a liquidus above the top, found by walking up");
    assert!(d.liquidus_c > 1000.0 && d.liquidus_c < 1935.0, "{}", d.liquidus_c);
    println!("the Earth's arc melt, a window with its top at 1000 C: liquidus found at {:.1} C by walking up", d.liquidus_c);
}

#[test]
fn the_differentiation_is_deterministic() {
    let d = run_nandedkar();
    let again = differentiate_melt(&rdc156(), &MeltPath::default().isobaric(7.0)).unwrap();
    assert_eq!(*d, again);
}

#[test]
fn the_liquid_line_against_nandedkar_2014_at_0_7_gpa() {
    let d = run_nandedkar();
    print_steps("Nandedkar et al. 2014 RDC156, 0.7 GPa, 3.0 wt% H2O, 30 C steps", d);
    let (mean, n) = compare_line("Nandedkar 2014", d, &NANDEDKAR);
    // the early steps (the liquid more than 90% left) are the olivine and clinopyroxene steps of
    // RN1-RN5: the model is inside 0.8 wt% of the experiments in each of the five oxides. A SOURCE BAND,
    // not loosened: at the global minimum (the engine's stability test) the F 92.3 row's MgO is 1.2 off
    // (9.85 vs 8.63; the earlier local minimum had it inside) and this stays red.
    let line = model_line(d);
    for &(_, f, ex) in NANDEDKAR.iter().filter(|e| e.1 >= 92.0) {
        let m = model_at(&line, f / 100.0).expect("model line reaches F");
        for (k, &i) in [0usize, 2, 3, 4, 5].iter().enumerate() {
            assert!((m[i] - ex[k]).abs() < 0.8, "F {f}: oxide {k} model {} vs {}", m[i], ex[k]);
        }
    }
    // the whole line: mean |difference| over the rows the model reaches. The caps were set 15% over
    // the local-minimum line (SiO2 2.7, Al2O3 2.1, FeO 3.0, MgO 1.2, CaO 1.2 wt%); at the global
    // minimum the line is SiO2 5.1, Al2O3 1.1, FeO 2.3, MgO 1.0, CaO 1.2: the SiO2 cap is MISSED
    // (the liquid sits at SiO2 50 until F 60% where the experiments are at 54) and is not loosened.
    assert!(n >= 14, "{n} rows");
    for (m, cap, o) in [(mean[0], 3.1, "SiO2"), (mean[1], 2.4, "Al2O3"), (mean[2], 3.5, "FeO"), (mean[3], 1.35, "MgO"), (mean[4], 1.45, "CaO")] {
        assert!(m < cap, "{o}: mean |diff| {m} over {cap}");
    }
    // RN7 (1040 C): the experiments put clinopyroxene, plagioclase and spinel on the liquidus
    // together and the liquid's Al2O3 climbs to 20.2 wt% (SiO2 jumps to 53.8). PRINTED, not
    // asserted: the model puts amphibole in at 1048 C in the place of the plagioclase.
    let max_al = d.steps.iter().map(|s| s.liquid_anhydrous()[2]).fold(0.0, f64::max);
    let rn7 = d.steps.iter().min_by(|a, b| (a.t_c - 1040.0).abs().partial_cmp(&(b.t_c - 1040.0).abs()).unwrap()).unwrap();
    println!(
        "RN7 (1040 C): model Al2O3 peaks at {max_al:.1} (experiment 20.2) MISS; step {:.0} C crystals {:?} (experiment cpx + opx + plag + sp), FeO {:.1} (experiment 8.1)",
        rn7.t_c,
        rn7.crystals.iter().take(4).collect::<Vec<_>>(),
        rn7.liquid_anhydrous()[3]
    );
    // the liquidus: 1160 +- 5 C with olivine (p. 10), printed
    println!("liquidus: model {:.0} C, experiment 1160 +- 5 C (olivine) {}; first crystals {:?}", d.liquidus_c, if (d.liquidus_c - 1160.0).abs() <= 5.0 { "inside" } else { "MISS" }, d.steps[0].crystals);
    // the sequence of Nandedkar's abstract (ol -> cpx -> plag -> amph ... -> qz) is the model's up to
    // the order of amphibole and plagioclase; the end is the quartz-saturated granite
    assert_eq!(d.stop, StopReason::GraniteMinimum);
    let last = d.steps.last().unwrap();
    assert!(last.quartz && last.liquid_anhydrous()[0] > 70.0, "last liquid SiO2 {}", last.liquid_anhydrous()[0]);
    println!("granite end: model F {:.1}% SiO2 {:.1}; experiment RN17 (700 C) F 14.2%, SiO2 78.2", last.f_liquid * 100.0, last.liquid_anhydrous()[0]);
    // the melt's water: 3 to 10 wt% (Raman, Table 3: 3.6, 3.2, 4.2, 5.3, 6.2, 7.8, 8.7, 9.9, 9.6, 9.8, 10.7)
    for (t, h2o) in [(1070.0, 4.2), (1040.0, 5.3), (1010.0, 6.2), (950.0, 7.8), (920.0, 8.7), (860.0, 9.9), (830.0, 9.6), (780.0, 9.8), (730.0, 10.7)] {
        let s = d.steps.iter().min_by(|a, b| (a.t_c - t).abs().partial_cmp(&(b.t_c - t).abs()).unwrap()).unwrap();
        println!("  liquid H2O at {t} C: model {:.1} (step {:.0} C) experiment {h2o}", s.liquid_wt[9], s.t_c);
        assert!((s.liquid_wt[9] - h2o).abs() < 2.4, "{t}: {}", s.liquid_wt[9]);
    }
    // the Raman band is 3-10.7 wt%: a source band, not loosened (the global-minimum line tops out at 12.0 and stays red here)
    let h_max = d.steps.iter().map(|s| s.liquid_wt[9]).fold(0.0, f64::max);
    assert!(h_max > 9.5 && h_max < 11.5, "the liquid's water tops out at {h_max}");
    // fractional: nothing of a step's crystals is in the next liquid, so the liquid's MgO falls
    for w in d.steps.windows(2) {
        assert!(w[1].liquid_anhydrous()[4] < w[0].liquid_anhydrous()[4] + 1e-9, "MgO rose");
    }
}

#[test]
fn the_liquid_line_against_ulmer_2018_at_1_0_gpa() {
    let ba = run_ulmer_ba();
    print_steps("Ulmer et al. 2018 85-44 (basaltic andesite), 1.0 GPa, 5.0 wt% H2O", ba);
    let (mb, nb) = compare_line("Ulmer 2018 ba", ba, &ULMER_BA);
    let mbasalt = run_ulmer_mb();
    print_steps("Ulmer et al. 2018 RC158c (high-Mg basalt), 1.0 GPa, 3.0 wt% H2O", mbasalt);
    let (mm, nm) = compare_line("Ulmer 2018 Mb", mbasalt, &ULMER_MB);
    assert!(nb >= 11 && nm >= 14, "{nb} {nm} rows");
    // the caps are 15% over the local-minimum line: ba SiO2 1.3, Al2O3 2.8, FeO 1.4, MgO 1.9, CaO 0.4; Mb 2.4, 1.6, 2.9, 1.4, 1.5.
    // At the global minimum (the engine's stability test) ba is 0.7, 0.8, 0.8, 1.3, 0.8 (CaO MISSES its 0.5 cap) and Mb is 6.7, 2.6,
    // 1.8, 1.6, 1.8 (SiO2, Al2O3 and CaO MISS: the liquid holds SiO2 near 47-49 through garnet + amphibole crystallisation while
    // the experiments' climbs to 57-72). Source benchmarks, not loosened: these stay red.
    for (m, cap, o) in [(mb[0], 1.5, "ba SiO2"), (mb[1], 3.2, "ba Al2O3"), (mb[2], 1.6, "ba FeO"), (mb[3], 2.2, "ba MgO"), (mb[4], 0.5, "ba CaO")] {
        assert!(m < cap, "{o}: mean |diff| {m} over {cap}");
    }
    for (m, cap, o) in [(mm[0], 2.8, "Mb SiO2"), (mm[1], 1.9, "Mb Al2O3"), (mm[2], 3.4, "Mb FeO"), (mm[3], 1.6, "Mb MgO"), (mm[4], 1.8, "Mb CaO")] {
        assert!(m < cap, "{o}: mean |diff| {m} over {cap}");
    }
    // PRINTED, not asserted: (1) the experiments' Al2O3 climbs to 20-21.5 wt% (spinel-bearing,
    // plagioclase-free cpx + opx + amph crystallisation) and the model's stays under 17.4: the
    // RN7 miss again. (2) The ba liquidus: the experiments have orthopyroxene at 1200 C.
    let max_al = |d: &Differentiation| d.steps.iter().map(|s| s.liquid_anhydrous()[2]).fold(0.0, f64::max);
    println!("Al2O3 peaks: ba model {:.1} vs experiment 21.5 MISS, Mb model {:.1} vs 20.0 MISS", max_al(ba), max_al(mbasalt));
    println!("ba liquidus: model {:.0} C, experiment above 1200 C (opx in rk50) MISS", ba.liquidus_c);
}

#[test]
fn the_ulmer_liquid_lines_start_and_end_where_the_model_says() {
    // Kept apart from the benchmark above (whose source caps are red at the global minimum) so these are always run.
    let (ba, mbasalt) = (run_ulmer_ba(), run_ulmer_mb());
    // The Mb liquidus is olivine and above 1230 C, as the experiments' (rk47 at 1230 C already holds 10% olivine): the model meets it
    assert!(mbasalt.liquidus_c > 1230.0 && mbasalt.steps[0].crystals[0].0 == "ol");
    // what holds: the model's liquid ends silica-rich, silica rising from 48-52. The ba liquid ends as quartz-saturated granite. The Mb
    // liquid, at the global minimum (garnet + amphibole crystallise more than the local minimum's pyroxene + plagioclase), reaches the
    // 15% liquid stop (`f_stop`) at an andesite-dacite before quartz joins: a structural change of the stop, not a benchmark
    // (the experiments end at F 14-16% at SiO2 72, a miss printed above in the mean SiO2).
    let last = ba.steps.last().unwrap();
    println!("granite end: model F {:.1}% SiO2 {:.1} at {:.0} C", last.f_liquid * 100.0, last.liquid_anhydrous()[0], last.t_c);
    assert_eq!(ba.stop, StopReason::GraniteMinimum);
    assert!(last.liquid_anhydrous()[0] > 67.0, "{}", last.liquid_anhydrous()[0]);
    let last = mbasalt.steps.last().unwrap();
    println!("Mb end: model F {:.1}% SiO2 {:.1} at {:.0} C, stop {:?}, quartz {}", last.f_liquid * 100.0, last.liquid_anhydrous()[0], last.t_c, mbasalt.stop, last.quartz);
    assert_eq!(mbasalt.stop, StopReason::MeltFraction);
    assert!(!last.quartz && last.liquid_anhydrous()[0] > 57.0, "{}", last.liquid_anhydrous()[0]);
}

#[test]
fn the_cooling_step_does_not_decide_the_line() {
    // 15 C steps against 30: the liquid line at the same F is the same to within the
    // experiments' own scatter (1.5 wt%), the liquidus identical
    let coarse = run_nandedkar();
    let fine = differentiate_melt(&rdc156(), &MeltPath { dt_c: 15.0, ..MeltPath::default().isobaric(7.0) }).unwrap();
    println!("30 C: {} steps, liquidus {:.1}; 15 C: {} steps, liquidus {:.1}", coarse.steps.len(), coarse.liquidus_c, fine.steps.len(), fine.liquidus_c);
    assert!((coarse.liquidus_c - fine.liquidus_c).abs() < 1e-9);
    assert!(fine.steps.len() > coarse.steps.len());
    let (lc, lf) = (model_line(coarse), model_line(&fine));
    let mut worst = 0.0f64;
    for &f in &[0.9, 0.8, 0.7, 0.6, 0.5, 0.4, 0.3, 0.25] {
        let (a, b) = (model_at(&lc, f).unwrap(), model_at(&lf, f).unwrap());
        for i in [0usize, 2, 3, 4, 5] {
            worst = worst.max((a[i] - b[i]).abs());
        }
        println!("  F {f}: SiO2 {:.1}/{:.1}  Al2O3 {:.1}/{:.1}  FeO {:.1}/{:.1}  MgO {:.1}/{:.1}", a[0], b[0], a[2], b[2], a[3], b[3], a[4], b[4]);
    }
    println!("  worst difference {worst:.2} wt%; foundered {:.3} / {:.3}", coarse.foundered_fraction, fine.foundered_fraction);
    assert!(worst < 2.5, "{worst}");
    closes(&fine);
}

#[test]
fn the_cumulates_found_and_the_mantle_does_not() {
    // the criterion of the whole model: a layer founders because it is denser than the mantle at
    // the Moho's P and T (K&B's pyrolite 3377 at 700 C and 3 GPa; Hacker 3250-3350 at Moho depths;
    // Korenaga 3300; here the parcel's own source by the same model: garnet peridotite)
    for (name, d) in [("seed 22", run_seed22()), ("Earth", run_earth()), ("Nandedkar", run_nandedkar()), ("Ulmer ba", run_ulmer_ba()), ("Ulmer Mb", run_ulmer_mb())] {
        println!(
            "{name}: Moho {:.1} kbar {:.0} C: the foundered layers {:.0} kg/m3, the kept {:.0}, the mantle {:.0}; foundered {:.3} as layers, {:.3} as one unit",
            d.moho.0, d.moho.1, d.rho_foundered, d.rho_kept, d.rho_mantle, d.foundered_fraction, d.foundered_unit_fraction
        );
        assert!(d.rho_mantle > 3200.0 && d.rho_mantle < 3450.0, "{name}: mantle {}", d.rho_mantle);
        assert!(d.founders(), "{name}: something founders");
        assert!(d.rho_foundered > d.rho_mantle);
        assert!(d.rho_kept < d.rho_mantle || d.kept_fraction == 0.0, "{name}: the kept pile is lighter than the mantle");
        for s in &d.steps {
            assert_eq!(s.founders, s.rho_equil > d.rho_mantle && s.rho_equil > 0.0);
        }
        // the founders are the olivine cumulates, the garnet layers, and the amphibole layers that
        // turn to garnet granulite at the Moho (their magmatic density is lighter than the mantle's:
        // `rho_moho`, the re-equilibrated `rho_equil` is heavier)
        for s in d.steps.iter().filter(|s| s.founders) {
            assert!(s.rho_equil > d.rho_mantle);
            let plain = s.crystals.iter().all(|(n, _)| n == "ol" || n == "g" || n == "cpx");
            assert!(plain || s.rho_equil > s.rho_moho, "{name} {} C: re-equilibration did not make the layer heavier", s.t_c);
        }
    }
}

#[test]
fn the_amount_foundered_against_the_sources() {
    println!("foundered share of the melt's mass (layer rule at the Moho {:.1} kbar, 800 C); Jagoutz & Kelemen 0.55-0.70; Kelemen & Behn 0.25-0.89; cumulate/crust 2.04-2.39:", Settings::default().moho_p_kbar());
    for (name, d) in [("seed 22", run_seed22()), ("Earth", run_earth()), ("Nandedkar", run_nandedkar()), ("Ulmer ba", run_ulmer_ba()), ("Ulmer Mb", run_ulmer_mb())] {
        let phi = d.foundered_fraction;
        let ratio = phi / (1.0 - phi);
        println!(
            "  {name}: {phi:.3} (all crystals {:.3}, unit rule {:.3}); J&K {}, K&B {}, ratio {ratio:.2} {}",
            d.crystallised_fraction,
            d.foundered_unit_fraction,
            if (0.55..=0.70).contains(&phi) { "inside" } else { "MISS" },
            if (0.25..=0.89).contains(&phi) { "inside" } else { "MISS" },
            if (2.04..=2.39).contains(&ratio) { "inside" } else { "MISS" }
        );
        assert!(phi > 0.0);
        // everything that crystallised is more than what founded; the crystals plus the liquid are the melt
        assert!(d.crystallised_fraction >= phi && d.crystallised_fraction > 0.5);
    }
    // the dependence Jagoutz & Kelemen state (garnet-bearing lower crust denser than the mantle at
    // more than about 1.0-1.2 GPa): the same Earth cumulates founded at a deeper Moho. At the
    // garnet-in of the mantle itself the mantle gets denser too, so the share is printed at three Moho
    // pressures and asserted only to rise from 1.14 GPa to 2.0 GPa
    let d = run_earth();
    let e = earth();
    let share = |p: f64| found_steps(&d.steps, &e.source, p, 800.0, &EqOpts::default()).unwrap().fraction(&d.steps);
    let (s11, s15, s20) = (share(11.4), share(15.0), share(20.0));
    println!("Earth (Kelley) cumulates founded at a Moho of 1.14 / 1.5 / 2.0 GPa (800 C): {s11:.3} / {s15:.3} / {s20:.3}");
    assert!(s20 > s11, "{s11} {s20}");
    // and an arc crust that is itself thicker (the path starts at its Moho, below) founds more
    let dd = run_earth_arc(54.0);
    closes(dd);
    println!(
        "Earth (Kelley), arc crust 54 km (Moho {:.1} kbar): foundered {:.3} (unit rule {:.3}), kept {:.3}, liquid {:.3}, garnet in the cumulates of {} of {} steps; against {:.3} at {:.1} km",
        dd.moho.0,
        dd.foundered_fraction,
        dd.foundered_unit_fraction,
        dd.kept_fraction,
        dd.liquid_fraction,
        dd.steps.iter().filter(|s| s.crystals.iter().any(|(n, _)| n == "g")).count(),
        dd.steps.len(),
        d.foundered_fraction,
        Settings::default().moho_km
    );
    assert!(dd.foundered_fraction > d.foundered_fraction, "{} vs {}", dd.foundered_fraction, d.foundered_fraction);
}

fn run_earth_arc(km: f64) -> &'static Differentiation {
    static C: [std::sync::OnceLock<Differentiation>; 3] = [std::sync::OnceLock::new(), std::sync::OnceLock::new(), std::sync::OnceLock::new()];
    let i = if km < 42.0 { 0 } else if km < 50.0 { 1 } else { 2 };
    cached(&C[i], || differentiate_melt(&earth(), &MeltPath::default().arc_crust_km(km)).expect("the arc's path"))
}

#[test]
fn the_arc_crust_thickness_sets_the_moho_pressure_the_path_and_the_foundering() {
    // Jagoutz & Kelemen 2015: Talkeetna's igneous crust is ~40 km thick; Kohistan's lower crust is
    // denser than the mantle below ~40 km; garnet-bearing lower crust is unstable at more than
    // 1.0-1.2 GPa, granulites at 1.0-1.5 GPa: arc crust of 41, 45 and 54 km (Moho 1.14, 1.25, 1.5 GPa)
    println!("Earth (Kelley) parent, the path starting at the arc's own Moho (end 0.7 GPa), founding at that Moho and 800 C:");
    println!("  arc km | Moho kbar | foundered (J&K .55-.70, K&B .25-.89) | unit | crust SiO2  MgO  Mg#  | column rho | height km (ETOPO1 +0.80) | R&G SiO2 60.6 MgO 4.66 Mg# 0.55");
    let mut shares = Vec::new();
    for km in [41.1, 45.0, 54.0] {
        let d = run_earth_arc(km);
        closes(d);
        let c = dry(&d.crust);
        let col = column(&d.crust, &Settings { keep_water: true, ..Settings::default() }).expect("column");
        let f = freeboard(Settings::default().moho_km, col.rho_mean, RHO_MANTLE);
        println!(
            "  {km:5.1}  | {:8.1}  | {:.3} {} {} | {:.3} | {:5.1} {:5.1} {:.2} | {:6.0}     | {:+.2}",
            d.moho.0,
            d.foundered_fraction,
            if (0.55..=0.70).contains(&d.foundered_fraction) { "J&K inside" } else { "J&K MISS" },
            if (0.25..=0.89).contains(&d.foundered_fraction) { "K&B inside" } else { "K&B MISS" },
            d.foundered_unit_fraction,
            c.get(Ox::SiO2),
            c.get(Ox::MgO),
            mg_number(&c),
            col.rho_mean,
            f.height_km
        );
        // the path starts at the arc's Moho pressure and ends at 0.7 GPa
        assert!((d.steps[0].p_kbar - d.moho.0).abs() < 0.5, "{} vs {}", d.steps[0].p_kbar, d.moho.0);
        assert!((d.steps.last().unwrap().p_kbar - 7.0).abs() < 2.5);
        shares.push(d.foundered_fraction);
    }
    // the thicker the arc crust, the more founders (J&K's depth dependence): the model meets it
    assert!(shares[2] > shares[0], "{shares:?}");
    // and a magma that stays deep (a 54 km arc, the path ending at 1.2 GPa instead of 0.7): at the global minimum the two found 0.724 and
    // 0.736, a difference (0.012) under what the 30 C step alone moves the share (0.015, `the_cooling_step_does_not_decide_the_line`), so
    // the order of the two is not resolved and is printed, not asserted (J&K state no such order: only the garnet-bearing lower crust
    // of the thick arc). What is asserted: the deep path founds more than the 41 km arc's.
    let deep = differentiate_melt(&earth(), &MeltPath { p_end_kbar: 12.0, ..MeltPath::default().arc_crust_km(54.0) }).unwrap();
    closes(&deep);
    let c = dry(&deep.crust);
    println!(
        "  54.0 km, path ends at 1.2 GPa: foundered {:.3} (unit {:.3}), crust SiO2 {:.1} MgO {:.1} Mg# {:.2}, garnet in the cumulates of {} of {} steps",
        deep.foundered_fraction,
        deep.foundered_unit_fraction,
        c.get(Ox::SiO2),
        c.get(Ox::MgO),
        mg_number(&c),
        deep.steps.iter().filter(|s| s.crystals.iter().any(|(n, _)| n == "g")).count(),
        deep.steps.len()
    );
    println!("  54 km: path ending at 1.2 GPa {:.3} against 0.7 GPa {:.3} (order unresolved: within the cooling step's {:.3})", deep.foundered_fraction, shares[2], 0.015);
    assert!(deep.foundered_fraction > shares[0], "{} vs {}", deep.foundered_fraction, shares[0]);
}

#[test]
fn the_cumulate_densities_against_muntener_and_ulmer_2006() {
    // Their convention: the magmatic assemblage after cooling to 800 C at the run pressure
    // (`MeltStep::rho_mu06`); their cumulates 2.91-3.50 g/cm3 (garnet-rich to 3.8)
    println!("cumulate density (as crystallised, 800 C, the step's P) by step, g/cm3; Muntener & Ulmer 2006: {:.2}-{:.2}:", MU06_DENSITY_G_CM3.0, MU06_DENSITY_G_CM3.1);
    for (name, d) in [("Ulmer Mb 1.0 GPa", run_ulmer_mb()), ("Ulmer ba 1.0 GPa", run_ulmer_ba()), ("Nandedkar 0.7 GPa", run_nandedkar()), ("Earth 1.0-0.7 GPa", run_earth())] {
        let rho: Vec<String> = d.steps.iter().filter(|s| s.rho_mu06 > 0.0).map(|s| format!("{:.0}:{:.2}", s.t_c, s.rho_mu06 / 1000.0)).collect();
        println!("  {name}: {}", rho.join(" "));
        for s in d.steps.iter().filter(|s| s.rho_mu06 > 0.0) {
            let g = s.rho_mu06 / 1000.0;
            if s.quartz {
                // the last step is the granite cotectic (quartz + feldspar + amphibole, 2.80-2.92; with
                // garnet 3.14): lighter than the mantle, at the light end of their range (their cumulates
                // stop at the amphibole gabbros)
                assert!(g > 2.6 && g < 3.2, "{name} {}: granite layer {g}", s.t_c);
            } else {
                // A SOURCE BAND, not loosened, and no carve-out: Muntener & Ulmer 2006's range covers hornblende-plagioclase gabbros (Fig. 3
                // caption: "Hornblende-plagioclase rich compositions from experiments at 0.8 GPa show substantially lower densities than upper
                // mantle assemblages"; Fig. 2c, 0.8 GPa: 2.91-3.03; p.2: "the crystallizing assemblage is dominated by hornblende and
                // plagioclase"), modes graphical only, nothing excludes feldspar-dominated cumulates. At the global minimum two of the last
                // layers are under its floor (Nandedkar 692 C: 87% feldspar, 2.73; Earth 747 C: 74% feldspar + 22% amphibole, 2.85). Red.
                assert!(g >= MU06_DENSITY_G_CM3.0 - 0.05 && g <= MU06_DENSITY_G_CM3.1 + 0.05, "{name} {} C: {g} {:?}", s.t_c, s.crystals);
            }
        }
    }
    // their Mb series (FC picrobasalt, 1.0 GPa): the olivine and olivine + clinopyroxene cumulates of
    // 1230-1140 C are 3.31, 3.31, 3.27, 3.33; the model's own ol (+ cpx) layers are 3.26-3.30, inside 2%
    let mb = run_ulmer_mb();
    for s in mb.steps.iter().filter(|s| s.t_c > 1140.0 && s.t_c < 1300.0 && s.crystals.iter().all(|(n, _)| n == "ol" || n == "cpx")) {
        assert!((s.rho_mu06 / 1000.0 - 3.31).abs() < 0.07, "{} C: {}", s.t_c, s.rho_mu06);
    }
    // the garnet-bearing amphibole layers are the densest the model makes (their garnet-hornblendite
    // 3.59-3.81 at 1.2 GPa): above the mantle, at 3.4-3.6
    let dens_g = mb.steps.iter().filter(|s| s.crystals.iter().any(|(n, w)| n == "g" && *w > 10.0) && !s.quartz).map(|s| s.rho_mu06).fold(0.0, f64::max);
    assert!(dens_g > 3400.0 && dens_g < 3700.0, "{dens_g}");
}

#[test]
fn the_gases_the_melt_gives_up() {
    // The arc's gas per kilogram of its magma: Fischer et al. 2019 (CO2 49, SO2 27 Tg/yr, the arcs) over
    // Jagoutz & Kelemen's 12.9 km3/yr at 2700 kg/m3 is 1.41 g CO2 and 0.39 g S per kg; the model's
    // melt carries that (the totals are therefore by construction); no source here gives the water
    // flux of the arcs (Plank et al. 2013: "~4 wt% water" in mafic arc magmas, abstract only)
    println!("Fischer-derived arc gas per kg of magma: CO2 {:.2} g, S {:.2} g (ARC_CO2_PPM {:.0}, ARC_S_PPM {:.0})", ARC_CO2_PPM * 1e-3, ARC_S_PPM * 1e-3, ARC_CO2_PPM, ARC_S_PPM);
    assert!((ARC_CO2_PPM - 1407.0).abs() < 2.0 && (ARC_S_PPM - 388.0).abs() < 2.0);
    for (name, d) in [("seed 22", run_seed22()), ("Earth", run_earth()), ("Nandedkar", run_nandedkar()), ("Ulmer ba", run_ulmer_ba()), ("Ulmer Mb", run_ulmer_mb())] {
        let (h, c, s) = d.gas_g_per_kg();
        let on = d.gases_on_path;
        let (c_in, s_in) = (d.input.el[El::C as usize], d.input.el[El::S as usize]);
        println!(
            "{name}: per kg of arc magma: H2O {h:.1} g, CO2 {c:.2} g, S {s:.2} g; on the path H2O {} mol, CO2 {:.0}% of its CO2, S {} mol; at the freezing of the residual liquid the rest",
            on.h2o_mol,
            on.co2_mol as f64 / c_in as f64 * 100.0,
            on.s_mol
        );
        // CO2 leaves while the melt is molten: the melt carries 1400 ppm into a Dixon solubility of
        // 2000-7000 ppm at these pressures that falls as it cools, so it saturates by about 1050-1000 C and leaves
        // step by step; the liquid never holds more than its solubility after a step
        assert!(on.co2_mol as f64 > 0.5 * c_in as f64, "{name}: only {} of {c_in} mol CO2 left on the path", on.co2_mol);
        for st in &d.steps {
            assert!(st.co2_ppm <= st.co2_capacity_ppm + 1.0, "{name} {} C: {} ppm over {}", st.t_c, st.co2_ppm, st.co2_capacity_ppm);
        }
        let first = d.steps.iter().position(|s| s.co2_out_mol > 0).expect("CO2 leaves");
        assert!(d.steps[first].t_c < d.liquidus_c - 25.0, "{name}: CO2 saturates as the melt crystallises");
        // sulphur: no solubility law (module doc 3): it stays with the liquid and leaves when the
        // liquid is frozen; all the CO2 and sulphur of the input are out of the crust
        assert_eq!(on.s_mol, 0);
        assert_eq!(d.gases.s_mol, s_in);
        assert_eq!(d.gases.co2_mol, c_in);
        assert_eq!(d.crust.el[El::C as usize], 0);
        assert_eq!(d.crust.el[El::S as usize], 0);
        // water: the melt's 3-5 wt% becomes the 10-12 wt% of the evolved liquid; the hydrous minerals keep
        // about a third (amphibole), the rest leaves
        let h2o_in = d.input.el[El::H as usize] / 2;
        assert!(d.gases.h2o_mol > 0 && (d.gases.h2o_mol as f64) < 0.9 * h2o_in as f64 && (d.gases.h2o_mol as f64) > 0.4 * h2o_in as f64, "{name}: {} of {h2o_in}", d.gases.h2o_mol);
        assert!(d.steps.last().unwrap().liquid_wt[9] > 9.0, "{name}: the granite liquid holds 9-13 wt% H2O");
        // the gas is the melt's, the book's air takes it as H, O, C, S
        let air = d.gases.air_account();
        assert_eq!(air[El::C as usize], c_in as i128);
        assert_eq!(air[El::S as usize], s_in as i128);
        assert_eq!(air[El::H as usize], 2 * d.gases.h2o_mol as i128);
    }
    // a free fluid exsolves on the path when the liquid reaches its water saturation: Ulmer Mb's
    // last steps (11.4 wt% H2O at 10 kbar, the liquid's own solubility)
    let mb = run_ulmer_mb();
    assert!(mb.gases_on_path.h2o_mol > 0 && mb.steps.iter().any(|s| s.h2o_out_mol > 0));
    // an unfrozen residual keeps its volatiles
    let keep = differentiate_melt(&rdc156(), &MeltPath { freeze_residual: false, ..MeltPath::default().isobaric(7.0) }).unwrap();
    closes(&keep);
    let n = run_nandedkar();
    assert_eq!(keep.gases, keep.gases_on_path);
    assert!(keep.crust.el[El::H as usize] > n.crust.el[El::H as usize] && keep.crust.el[El::S as usize] == keep.input.el[El::S as usize]);
    println!("unfrozen residual: gas {:?}, the crust keeps {} mol H and {} mol S", keep.gases, keep.crust.el[El::H as usize], keep.crust.el[El::S as usize]);
}

// ---------------------------------------------------------------------------
// The crust, its column and freeboard, seed 22
// ---------------------------------------------------------------------------

#[test]
fn the_crust_against_rudnick_and_gao() {
    let sections = section_target();
    println!("the crust that stays (the frozen residual liquid + the kept cumulates), volatile-free wt%, against Rudnick & Gao 2003 Table 11 and the arc-section bulks of Jagoutz & Kelemen Table 1:");
    println!("  oxide   | R&G bulk (upper/middle/lower)   | arc sections mean (min-max) | Earth (Kelley) | seed 22 | Nandedkar");
    let ds = [dry(&run_earth().crust), dry(&run_seed22().crust), dry(&run_nandedkar().crust)];
    for (i, r) in RG.iter().enumerate() {
        let col: Vec<f64> = JK_BULK.iter().map(|b| b.1[i]).collect();
        let (lo, hi) = (col.iter().cloned().fold(f64::MAX, f64::min), col.iter().cloned().fold(f64::MIN, f64::max));
        println!(
            "  {:6}  | {:5.2} ({:5.2}/{:5.2}/{:5.2})     | {:5.2} ({:5.2}-{:5.2})        | {:6.2}         | {:6.2}  | {:6.2}",
            r.0.name(),
            r.4,
            r.1,
            r.2,
            r.3,
            sections[i],
            lo,
            hi,
            ds[0].get(r.0),
            ds[1].get(r.0),
            ds[2].get(r.0)
        );
    }
    println!("  Mg#     | 0.553 (BCC 0.43-0.55)            |                             | {:.3}          | {:.3}   | {:.3}", mg_number(&ds[0]), mg_number(&ds[1]), mg_number(&ds[2]));
    for (n, d, c) in [("Earth", run_earth(), &ds[0]), ("seed 22", run_seed22(), &ds[1]), ("Nandedkar", run_nandedkar(), &ds[2])] {
        let l = dry(&d.liquid);
        println!("  {n}: residual granite liquid SiO2 {:.1} K2O {:.2} Na2O {:.2} CaO {:.2}  (R&G upper crust 66.6 / 2.80 / 3.27 / 3.59)", l.get(Ox::SiO2), l.get(Ox::K2O), l.get(Ox::Na2O), l.get(Ox::CaO));
        // against the sources' bands (printed; asserted only where the model is inside): R&G bulk
        // SiO2 60.6, Kelemen & Behn 54-65, Jagoutz & Kelemen 56-66, Mg# 0.43-0.55, K2O 1.81
        let (sio2, mg) = (c.get(Ox::SiO2), mg_number(c));
        println!(
            "  {n}: crust SiO2 {sio2:.1} {} (K&B 54-65), Mg# {mg:.2} {} (0.43-0.55), MgO {:.1} {} (R&G 4.66), K2O {:.2} (R&G 1.81; no slab potassium in the melt)",
            if (54.0..=65.0).contains(&sio2) { "inside" } else { "MISS" },
            if (0.43..=0.55).contains(&mg) { "inside" } else { "MISS" },
            c.get(Ox::MgO),
            if (c.get(Ox::MgO) - 4.66).abs() < 0.3 * 4.66 { "inside" } else { "MISS" },
            c.get(Ox::K2O)
        );
        // the liquid line ends in granite where quartz joined the crystals (the granite minimum), else in the evolved liquid of the 15%
        // stop: at the global minimum the Earth's and seed 22's lines reach that stop first (Earth 65.7, close to R&G's upper crust 66.6),
        // so they are asked for a dacite or more silicic liquid (TAS: SiO2 > 63)
        let floor = if d.stop == StopReason::GraniteMinimum { 70.0 } else { 63.0 };
        assert!(l.get(Ox::SiO2) > floor && l.get(Ox::SiO2) < 80.0, "{n}: liquid SiO2 {} (stop {:?})", l.get(Ox::SiO2), d.stop);
    }
    // RE-PINNED 11-28 (the lead). Both the Earth case's and the Nandedkar case's Al2O3 were held within 2 of R&G's 15.9 (they were 14.37 and 16.32). With the
    // Newton of the garnet and the pyroxenes running (`thermo::ss::SsCtx::grad_hess`: it had never taken a step) the Earth case, whose path starts deep and makes
    // garnet, has 13.38: outside by 0.52, and printed as a MISS like the others of this table. The same change takes its SiO2 from 51.05 to 53.18 and its FeO from
    // 8.18 to 6.95, toward R&G's 60.6 and 6.71, and its MgO from 14.44 to 14.93, away from 4.66. The Nandedkar case (0.7 GPa, no garnet on its line) did not move
    // (16.34) and is held.
    let al_earth = ds[0].get(Ox::Al2O3);
    println!("  Earth: crust Al2O3 {al_earth:.2} {} (R&G 15.9, within 2)", if (al_earth - 15.9).abs() < 2.0 { "inside" } else { "MISS" });
    assert!((ds[2].get(Ox::Al2O3) - 15.9).abs() < 2.0, "Nandedkar: Al2O3 {}", ds[2].get(Ox::Al2O3));
}

#[test]
fn the_density_of_each_layer_and_of_the_column() {
    let (_, p22, _, _) = seed22();
    for (name, d, set) in [("Earth (Kelley)", run_earth(), Settings::default()), ("seed 22", run_seed22(), p22.planet), ("Nandedkar", run_nandedkar(), Settings::default())] {
        let set = Settings { keep_water: true, ..set };
        let col = column(&d.crust, &set).expect("column");
        println!("{name}: the column of {:.1} km (Rudnick & Gao's 15 : 11 : 17), q0 {:.0} mW/m2:", set.moho_km, set.q_surface_w_m2 * 1.0e3);
        for r in &col.rows {
            let top: Vec<String> = r.phases.iter().take(5).map(|(p, w)| format!("{p:?} {w:.0}%")).collect();
            println!("  {:6} {:5.1}-{:5.1} km  {:5.2} kbar {:4.0} C  rho {:4.0} kg/m3  k {:.2} W/m/K{}  [{}]", r.name, r.top_km, r.bottom_km, r.p_kbar, r.t_c, r.rho, r.k_w_m_k, if r.k_fallback { " (fallback)" } else { "" }, top.join(", "));
        }
        println!("  mean {:.0} kg/m3 (Christensen & Mooney 2830; Korenaga 2880, 2800-2900; Hacker bulk cases 2786-2950); Moho {:.1} kbar {:.0} C (Korenaga ~500 C)", col.rho_mean, col.moho_p_kbar, col.moho_t_c);
        assert_eq!(col.rows.len(), 3);
        assert!(near(col.rows[0].bottom_km, col.rows[1].top_km, 1e-9) && near(col.rows[2].bottom_km, set.moho_km, 1e-9));
        assert!(col.rows[0].p_kbar < col.rows[1].p_kbar && col.rows[1].p_kbar < col.rows[2].p_kbar);
        assert!(col.rows[0].t_c < col.rows[1].t_c && col.rows[1].t_c < col.rows[2].t_c);
        assert_eq!(col.rows.iter().map(|r| r.a_uw_m3).collect::<Vec<_>>(), RG_HEAT_UW_M3.to_vec());
        assert!(col.rows.iter().all(|r| !r.k_fallback), "{name}: a layer used the fallback conductivity");
        assert!(near(col.moho_t_c, KORENAGA_MOHO_C, 250.0), "{name}: Moho {} C", col.moho_t_c);
        // against Christensen & Mooney 2830, Korenaga 2800-2900, Hacker et al. bulk cases 2786-2950 (printed)
        println!("  {name}: {:.0} kg/m3 {} against Hacker et al.'s 2786-2950", col.rho_mean, if (2786.0..=2950.0).contains(&col.rho_mean) { "inside" } else { "MISS" });
        assert!(col.rho_mean > 2500.0 && col.rho_mean < 3700.0, "{name}: {}", col.rho_mean);
    }
}

#[test]
fn the_freeboard_of_the_stayed_crust() {
    let (_, p22, _, _) = seed22();
    for (name, d, set) in [("Earth (Kelley)", run_earth(), Settings::default()), ("seed 22", run_seed22(), p22.planet)] {
        let col = column(&d.crust, &Settings { keep_water: true, ..set }).unwrap();
        let f = freeboard(41.0, col.rho_mean, RHO_MANTLE);
        println!(
            "{name}: 41 km of {:.0} kg/m3 over {RHO_MANTLE:.0}: Airy {:.2} km above the mantle level (Earth's reference {:.2}); height {:+.2} km against ETOPO1 {:.3} / Korenaga {:.3}: {}",
            col.rho_mean,
            f.airy_km,
            f.earth_airy_km,
            f.height_km,
            ETOPO1_LAND_KM,
            korenaga_land_mean_km(),
            if (f.height_km - ETOPO1_LAND_KM).abs() < 0.5 { "inside 0.5 km" } else { "MISS" }
        );
        assert!(near(f.airy_km, 41.0 * (1.0 - col.rho_mean / RHO_MANTLE), 1e-12));
    }
}

#[test]
fn seed_22s_continental_crust() {
    let (a, path, tp, g_milli) = seed22();
    let d = run_seed22();
    closes(d);
    println!("seed 22 (Sossi disc): T_P {tp:.1} C (ridge::ambient_t_p_c of its heat, Korenaga's T^6.52), gravity {g_milli}/1000, slab water {NICARAGUA_LOSS_80_100} Tg/Myr/m (Abers et al. Nicaragua loss 80-100 km, the realm's default), the Katz wedge: melt fraction {:.3}, water {:.2} wt%", a.arc.f, a.arc.h2o_wt);
    let p = quench::glass_oxides(&a.melt);
    println!("  arc melt  SiO2 {:.2} TiO2 {:.2} Al2O3 {:.2} FeO {:.2} MgO {:.2} CaO {:.2} Na2O {:.2} K2O {:.2} H2O {:.2}  (Mg# {:.2})", p.get(Ox::SiO2), p.get(Ox::TiO2), p.get(Ox::Al2O3), p.get(Ox::FeO), p.get(Ox::MgO), p.get(Ox::CaO), p.get(Ox::Na2O), p.get(Ox::K2O), p.get(Ox::H2O), mg_number(&p.anhydrous()));
    println!(
        "  the path: liquidus {:.0} C at {:.1} kbar, {} steps of {} C to {:.0} C at {:.1} kbar, stop {:?}; Moho {:.1} kbar, founders compared at {:.0} C",
        d.liquidus_c,
        path.p_start(),
        d.steps.len(),
        path.dt_c,
        d.steps.last().unwrap().t_c,
        d.steps.last().unwrap().p_kbar,
        d.stop,
        d.moho.0,
        d.moho.1
    );
    let c = dry(&d.crust);
    let k = dry(&d.cumulates_foundered);
    let kp = dry(&d.cumulates_kept);
    let l = dry(&d.liquid);
    println!(
        "  foundered {:.3} of the melt (cumulate/crust {:.2}): SiO2 {:.1} MgO {:.1} FeO {:.1} CaO {:.1} Al2O3 {:.1}, {:.0} kg/m3 against the mantle's {:.0}; kept cumulates {:.3}: SiO2 {:.1} MgO {:.1}; residual liquid {:.3}: SiO2 {:.1}",
        d.foundered_fraction,
        d.foundered_fraction / (1.0 - d.foundered_fraction),
        k.get(Ox::SiO2),
        k.get(Ox::MgO),
        k.get(Ox::FeO),
        k.get(Ox::CaO),
        k.get(Ox::Al2O3),
        d.rho_foundered,
        d.rho_mantle,
        d.kept_fraction,
        kp.get(Ox::SiO2),
        kp.get(Ox::MgO),
        d.liquid_fraction,
        l.get(Ox::SiO2)
    );
    println!("  the crust   SiO2 {:.2} TiO2 {:.2} Al2O3 {:.2} FeO {:.2} MgO {:.2} CaO {:.2} Na2O {:.2} K2O {:.2}  (Mg# {:.2})", c.get(Ox::SiO2), c.get(Ox::TiO2), c.get(Ox::Al2O3), c.get(Ox::FeO), c.get(Ox::MgO), c.get(Ox::CaO), c.get(Ox::Na2O), c.get(Ox::K2O), mg_number(&c));
    println!("  as a rock: {}", name::tas(&quench::glass_oxides(&d.crust).anhydrous()).name());
    let col = column(&d.crust, &Settings { keep_water: true, ..path.planet }).expect("column");
    let f = freeboard(41.0, col.rho_mean, RHO_MANTLE);
    println!("  column: {:.0} kg/m3 (layers {:.0} / {:.0} / {:.0}); 41 km stands {:.2} km above the mantle level, {:+.2} km against the Earth's reference at 0.797 km", col.rho_mean, col.rows[0].rho, col.rows[1].rho, col.rows[2].rho, f.airy_km, f.height_km);
    let (h, co2, s) = d.gas_g_per_kg();
    println!("  gases out per kg of arc magma: H2O {h:.1} g, CO2 {co2:.2} g, S {s:.2} g ({} mol H2O, {} mol CO2, {} mol S of {} g of melt); into the air account as H {}, O {}, C {}, S {}", d.gases.h2o_mol, d.gases.co2_mol, d.gases.s_mol, quench::glass_mass_g(&d.input), d.gases.air_account()[El::H as usize], d.gases.air_account()[El::O as usize], d.gases.air_account()[El::C as usize], d.gases.air_account()[El::S as usize]);
    assert!(d.founders());
    // Two stops end the path, the first met: quartz joining the crystals, or 15% of the melt left (Ulmer's 16-20%, Nandedkar's 14.2%).
    // At the global minimum seed 22's liquid (garnet + amphibole cumulates) reaches the 15% stop first, at an evolved liquid without quartz
    // (the local minimum put quartz on it first). `liquid_fraction` is the dry residual after the gases leave, of the melt's whole mass.
    let last = d.steps.last().unwrap();
    println!("  end: stop {:?}, last step F {:.1}% SiO2 {:.1} quartz {}; dry residual {:.3} of the melt", d.stop, last.f_liquid * 100.0, last.liquid_anhydrous()[0], last.quartz, d.liquid_fraction);
    assert_eq!(d.stop, StopReason::MeltFraction);
    assert!(!last.quartz && last.f_liquid <= 0.15);
    assert!(d.liquid_fraction > 0.0 && d.liquid_fraction < 0.3 && d.foundered_fraction > 0.0);
    assert!(l.get(Ox::SiO2) > 63.0);
}

/// Seed 22's arc template 0 as the realm builds it (`realm::build_templates`, `arc_template`, at epoch 0's T_P): the planet's own mantle and
/// traces, the ridge's depleted residue as the wedge (its traces by ppm), Abers et al.'s Nicaragua slab water, 1e18 g of mantle. With its
/// gravity in thousandths of Earth's and T_P.
fn seed22_template0() -> (ArcParcel, f64, f64) {
    use crate::world::chem::{arc, planet, realm::RealmPlanet};
    use crate::world::matter::{ELS, N_MAJOR};
    let rp = RealmPlanet::of_seed(22);
    let t_p = planet::Tectonics::new(&rp.spec, rp.hist[0].1).t_p_c;
    let g_milli = rp.spec.planet.gravity * 1000.0;
    let rs = ridge::Settings::default().on_gravity(g_milli);
    let mass = 1.0e18;
    let r = ridge::parcel_traced(t_p, ridge::H2O_MOR_PPM, &rp.spec.mantle, &rp.traces, mass, &rs);
    assert!(r.ridge.melts && r.closes());
    let wedge_src = quench::glass_oxides(&r.residue).anhydrous();
    // the residue's traces and sulphur in ppm, as the realm's `source_ppm_of`
    let mut ten = r.residue;
    for e in ELS[N_MAJOR..].iter() {
        ten.el[*e as usize] = 0;
    }
    ten.el[El::S as usize] = 0;
    let m = quench::glass_mass_g(&ten);
    let mut ppm = primary::trace_ppm_of(&r.residue.el, m);
    let s = primary::s_ppm_of(&r.residue.el, m);
    if s > 0.0 {
        ppm.push((El::S, s));
    }
    let wedge = Wedge::default();
    let mut ap = arc::arc_parcel_traced(t_p, NICARAGUA_LOSS_80_100, &wedge_src, &ppm, &wedge, mass);
    if !ap.arc.melts() {
        ap = arc::arc_parcel_traced(t_p, NICARAGUA_LOSS_80_100, &rp.spec.mantle, &rp.traces, &wedge, mass);
    }
    assert!(ap.arc.melts());
    (ap, g_milli, t_p)
}

#[test]
fn a_melt_whose_first_pass_finds_no_liquidus_gets_the_second_and_the_rest_are_untouched() {
    // Seed 22's arc template 0 is a picrite (MgO 14.6 wt% anhydrous). The engine puts SPECKS of stray minerals (1 to 5 of FeTalc, Periclase,
    // Goethite, Nepheline, quartz ...) in its liquid at many probes from 1300 to 1650 C, weighing at most 2.4e-8 of it, and its olivine, the real
    // liquidus, at 1290-1300 C (3.7e-3 of the liquid at the first probe). The first pass (any crystal counts, the window ends at 1450 C) takes a
    // speck for a liquidus, or a speck at 1450 C for crystals at the top: `NoLiquidus`. The second pass counts the crystals that weigh.
    let (ap, g, tp) = seed22_template0();
    let d = dry(&ap.melt);
    println!("seed 22 template 0: T_P {tp:.0} C, g {g:.0}/1000, arc melt MgO {:.2} SiO2 {:.2} FeO {:.2} wt% anhydrous, H2O {:.2} wt%", d.get(Ox::MgO), d.get(Ox::SiO2), d.get(Ox::FeO), ap.arc.h2o_wt);
    assert!(d.get(Ox::MgO) > 14.0, "a picrite");
    let liquidus_only = |km: f64, dust: f64, tmax: f64| {
        let mut path = MeltPath { liquidus_dust: dust, t_max_c: tmax, max_steps: 0, ..MeltPath::default().on_gravity(g).arc_crust_km(km) };
        path.volatiles = Volatiles { co2_ppm: ARC_CO2_PPM, s_ppm: 0.0 };
        differentiate_melt(&ap, &path).map(|d| d.liquidus_c)
    };
    println!("Moho km: first pass only (dust 0) | with the second pass");
    let (mut second, mut same) = (0, 0);
    // (measured over 24 to 31 km by 0.5: the first pass finds none at 24, 24.5, 25.5, 26, 28.5, 29.5, 30, 30.5 and 31 km, and the second pass finds
    // 1293.8 to 1296.9 C at every one; the first finds 1391 to 1450 C, a speck's, at the other six)
    for km in [25.0, 25.5, 27.5, 28.5, 30.0] {
        let first = liquidus_only(km, 0.0, 1935.0);
        let both = liquidus_only(km, 1.0e-6, 1935.0);
        println!("  {km:4.1}: {first:?} | {both:?}");
        match first {
            // a melt the first pass finds a liquidus for gets the same one, bit for bit: the search is the old search
            Ok(t) => {
                assert_eq!(both, Ok(t), "{km} km");
                same += 1;
            }
            Err(e) => {
                assert_eq!(e, CrustError::NoLiquidus);
                let t = both.expect("the second pass finds the liquidus");
                // the olivine's liquidus, not a speck's: 1290-1300 C at all three Mohos probed (the dust at 1300-1650 C is not it)
                assert!(t > 1250.0 && t < 1350.0, "{km} km: liquidus {t}");
                second += 1;
            }
        }
    }
    assert!(second >= 3 && same >= 2, "{second} melts needed the second pass, {same} did not");
}

#[test]
fn the_picritic_template_0_melt_differentiates_from_its_olivine_liquidus() {
    let (ap, g, _) = seed22_template0();
    // (measured at 28.5 km too: liquidus 1295.3 C, 21 steps, GraniteMinimum at 665 C; of the melt 0.243 foundered, 0.677 kept, 0.054 liquid, 0.027 gas)
    for km in [30.0] {
        let mut path = MeltPath::default().on_gravity(g).arc_crust_km(km);
        path.volatiles = Volatiles { co2_ppm: ARC_CO2_PPM, s_ppm: 0.0 };
        let old = MeltPath { liquidus_dust: 0.0, max_steps: 0, ..path.clone() };
        assert_eq!(differentiate_melt(&ap, &old), Err(CrustError::NoLiquidus), "{km} km: the first pass alone finds none");
        let t0 = std::time::Instant::now();
        let d = differentiate_melt(&ap, &path).expect("the path");
        // the book, with the traces the fluid carried (`closes` is for melts without traces): crust + foundered + gas + fluid-borne = input
        let gas = d.gases.elements();
        for k in 0..N_EL {
            assert_eq!(d.crust.el[k] + d.cumulates_foundered.el[k] + gas[k] + d.fluid_traces[k], d.input.el[k], "{km} km: element {k}");
            assert_eq!(d.liquid.el[k] + d.cumulates_kept.el[k], d.crust.el[k], "{km} km: element {k}");
        }
        let last = d.steps.last().unwrap();
        println!(
            "template 0 at a {km} km Moho ({:.2} kbar): liquidus {:.1} C, {} steps ({:.0} s), stop {:?}, last step {:.1} C F {:.1}% SiO2 {:.1}; of the melt {:.3} foundered, {:.3} kept, {:.3} residual liquid, {:.3} gas; foundered {:.0} kg/m3 against the mantle's {:.0}",
            path.p_start(),
            d.liquidus_c,
            d.steps.len(),
            t0.elapsed().as_secs_f64(),
            d.stop,
            last.t_c,
            last.f_liquid * 100.0,
            last.liquid_anhydrous()[0],
            d.foundered_fraction,
            d.kept_fraction,
            d.liquid_fraction,
            d.gas_fraction,
            d.rho_foundered,
            d.rho_mantle
        );
        assert!(d.liquidus_c > 1250.0 && d.liquidus_c < 1350.0);
        // the steps from the liquidus are olivine's at first: crystals that weigh, which the cumulate pile founders
        let first_real = d.steps.iter().find(|s| s.f_liquid < 0.999).expect("olivine crystallises");
        assert!(first_real.t_c > d.liquidus_c - 3.0 * path.dt_c, "olivine within three steps of the liquidus: {} C", first_real.t_c);
        assert!(d.foundered_fraction > 0.1 && d.founders(), "part of the cumulates founder");
    }
}

// ---------------------------------------------------------------------------
// Two liquids the same to 1e-8 crystallise the same (11-28)
// ---------------------------------------------------------------------------
//
// The N=8 realm's arc audit runs an arc path twice, at the melt's own numbers and at the cache key's (the same to 1e-8, 2e-6 in K, 1e-4 kbar). For epoch 11,
// column 109 (seed 22, the water as the default) the two foundered 45 % against 36 % of the melt. At the first step, 30 C under the liquidus, one liquid gave 5.3 %
// of orthopyroxene and the other none: its solve ended at round 5 NOT CONVERGED, on the all-liquid state. The LP had met a basis `solve_dense` cannot solve (the
// liquid's own pseudocompounds around a bulk that is all liquid, a few thousandths apart, nearly parallel) from the warm basis and from both cold starts, and
// `equilibrate` went back to the last LP that solved; `differentiate_melt` does not ask whether a step converged. The cure is the LP's last resort
// (`thermo::melt::lp_solve_from`, the repair of `Rsm::optimise`).

/// The first-step liquid of that path at the melt's own numbers (`ELS` order, whole moles) and the pressure the path gave the step, kbar.
const ARC_STEP_OWN: ([i64; N_EL], f64) = ([1647540063, 0, 0, 0, 28072582068, 0, 1012635839, 3030322121, 2345204836, 8480450943, 0, 0, 0, 0, 46796427, 1434501771, 88126113, 0, 0, 1467257471, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0], 15.873960328016334);
/// The same step at the cache key's numbers.
const ARC_STEP_KEY: ([i64; N_EL], f64) = ([1647540383, 0, 0, 0, 28072582234, 0, 1012635893, 3030322052, 2345204931, 8480450876, 0, 0, 0, 0, 46796327, 1434501846, 88126088, 0, 0, 1467257530, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0], 15.873850267551884);

#[test]
fn two_liquids_the_same_to_1e_8_crystallise_the_same_orthopyroxene() {
    // 1329.375 C; the liquid's own B and Li (the trace ledger's, whole moles), as the path passed them
    let opts = EqOpts { fluxes: Fluxes { f: 0, b: 87417, li: 1182290 }, ..MeltPath::default().eq };
    let read = |(el, p): &([i64; N_EL], f64)| -> (bool, f64, f64, f64) {
        let eq = equilibrate(el, *p, 1329.375, &opts).expect("equilibrate");
        let m = el_mass_g(el);
        let opx: f64 = eq.solutions.iter().filter(|s| s.short == "opx").map(|s| s.mass_g).sum::<f64>() / m;
        (eq.diag.converged, el_mass_g(&crystal_elements(&eq)) / m, opx, eq.g_total_kj / m)
    };
    let (own, key) = (read(&ARC_STEP_OWN), read(&ARC_STEP_KEY));
    println!("[lp] the melt's own numbers: converged {}, crystals {:.6} of the mass, orthopyroxene {:.6}, {:.9} kJ/g", own.0, own.1, own.2, own.3);
    println!("[lp] the key's numbers:      converged {}, crystals {:.6} of the mass, orthopyroxene {:.6}, {:.9} kJ/g", key.0, key.1, key.2, key.3);
    assert!(own.0 && key.0, "a first step of the arc path did not converge");
    // measured 11-28: 0.053308 and 0.053404, 3.9e-6 kJ/g apart (what is left is the solver's own precision at `EqOpts::tol_kj`)
    assert!(own.2 > 0.04 && key.2 > 0.04, "orthopyroxene {:.4} and {:.4} of the mass: one of the two liquids did not crystallise it", own.2, key.2);
    assert!((own.2 - key.2).abs() < 1.0e-3, "the two liquids' orthopyroxene differs by {:.2e} of the mass", (own.2 - key.2).abs());
    assert!((own.3 - key.3).abs() < 1.0e-4, "the two liquids' Gibbs energy differs by {:.2e} kJ/g", (own.3 - key.3).abs());
}
