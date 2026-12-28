use super::*;
use crate::world::chem::name::{tas, Tas};
use crate::world::chem::primary::{olivine_fractionate, source_vector, KD_OL, N_PRIMARY, OXP};

// Reference sources for the benchmarks below:
// - slab-water.md: Hacker 2008 (Table 1 MORB water at 4 GPa, the slab-top /
//   Moho temperature fits), Abers et al. 2020 Table 1 (water flux by depth),
//   van Keken & Wilson 2023 (below-arc slab-top temperature);
// - arc-basalts.md: Schmidt & Jagoutz 2017 Table 2 (primitive arc melts),
//   Kelley et al. 2010 Electronic Appendix 4 (Mariana primary melts with H2O,
//   T, P), Plank et al. 2013 (arc melt H2O), Grove et al. 2009;
// - katz2003.md: the arc test of Katz et al. 2003 Fig. 12.

fn near(a: f64, b: f64, tol: f64) -> bool {
    (a - b).abs() <= tol
}

fn dmm() -> Oxides {
    Oxides::from_pairs(&DMM_HACKER)
}

// ---------------------------------------------------------------------------
// Transcribed tables
// ---------------------------------------------------------------------------

/// Kelley et al. 2010 Electronic Appendix 4 (arc-basalts.md section 2), the 35
/// reconstructed Mariana primary melts: (sample, volcano, [SiO2, TiO2, Al2O3,
/// Fe2O3, FeO, MnO, MgO, CaO, Na2O, K2O, H2O, F, T C, P GPa]).
const KELLEY: [(&str, &str, [f64; 14]); 35] = [
    ("Agr19", "Agrigan", [45.22, 0.51, 14.01, 2.35, 8.74, 0.16, 13.19, 9.82, 1.47, 0.47, 4.06, 0.210, 1298.0, 1.68]),
    ("Agr19C", "Agrigan", [42.89, 0.45, 11.91, 2.94, 11.19, 0.20, 16.86, 8.23, 1.35, 0.19, 3.80, 0.242, 1406.0, 2.68]),
    ("Agr19E", "Agrigan", [44.67, 0.47, 12.38, 2.75, 10.36, 0.18, 15.62, 8.54, 1.60, 0.24, 3.19, 0.232, 1378.0, 2.18]),
    ("Agr19F", "Agrigan", [45.47, 0.62, 11.56, 2.71, 10.49, 0.16, 15.82, 8.01, 1.73, 0.35, 3.07, 0.165, 1379.0, 2.10]),
    ("AGRI2-31 [1]", "Agrigan", [46.52, 0.71, 12.87, 2.24, 9.32, 0.16, 14.06, 8.91, 1.98, 0.50, 2.73, 0.140, 1341.0, 1.75]),
    ("AGRI2-32 [1]", "Agrigan", [46.15, 0.64, 12.58, 2.27, 9.60, 0.14, 14.48, 8.79, 1.74, 0.46, 3.15, 0.159, 1342.0, 1.80]),
    ("AGRI2-38B [1]", "Agrigan", [46.63, 0.71, 13.27, 2.19, 9.04, 0.17, 13.64, 9.15, 1.88, 0.48, 2.85, 0.139, 1327.0, 1.65]),
    ("AGRI2-42 [1]", "Agrigan", [44.98, 0.58, 14.98, 2.24, 8.11, 0.15, 12.25, 10.54, 1.67, 0.36, 4.13, 0.178, 1280.0, 1.61]),
    ("AGRI2-43 [1]", "Agrigan", [45.03, 0.55, 15.29, 2.17, 7.91, 0.18, 11.94, 10.57, 1.61, 0.37, 4.38, 0.193, 1267.0, 1.55]),
    ("AGRI2-54 [1]", "Agrigan", [44.75, 0.51, 14.85, 2.13, 8.30, 0.19, 12.51, 10.44, 1.69, 0.37, 4.25, 0.209, 1285.0, 1.69]),
    ("Gug#6b", "Guguan", [45.83, 0.56, 14.00, 2.48, 9.36, 0.16, 14.12, 8.97, 1.85, 0.31, 2.36, 0.187, 1347.0, 1.72]),
    ("GugA", "Guguan", [44.96, 0.56, 14.80, 2.52, 9.24, 0.19, 13.93, 9.42, 1.58, 0.17, 2.63, 0.187, 1348.0, 1.87]),
    ("GugC", "Guguan", [45.52, 0.56, 14.15, 2.50, 9.16, 0.20, 13.80, 9.17, 1.61, 0.27, 3.05, 0.188, 1331.0, 1.75]),
    ("GugD", "Guguan", [44.53, 0.58, 14.07, 2.46, 9.58, 0.19, 14.44, 9.83, 1.52, 0.24, 2.56, 0.179, 1368.0, 2.05]),
    ("GugF", "Guguan", [44.43, 0.59, 13.54, 2.54, 10.06, 0.19, 15.16, 9.34, 1.48, 0.24, 2.43, 0.174, 1390.0, 2.20]),
    ("GugXa", "Guguan", [45.71, 0.74, 14.10, 2.45, 9.04, 0.14, 13.63, 9.80, 1.67, 0.18, 2.54, 0.131, 1340.0, 1.72]),
    ("GugAB-1", "Guguan", [43.77, 0.58, 12.03, 2.70, 10.80, 0.17, 16.28, 8.80, 1.31, 0.24, 3.32, 0.178, 1398.0, 2.43]),
    ("GugAE", "Guguan", [46.43, 0.60, 14.03, 2.42, 9.37, 0.17, 14.14, 8.57, 1.62, 0.25, 2.41, 0.173, 1347.0, 1.67]),
    ("GUG-3_44 [1]", "Guguan", [46.08, 0.59, 13.19, 2.45, 9.42, 0.17, 14.21, 9.13, 1.46, 0.26, 3.05, 0.175, 1336.0, 1.69]),
    ("PB14H", "Pagan", [47.69, 0.60, 12.36, 2.50, 9.43, 0.17, 14.23, 8.74, 2.03, 0.41, 1.83, 0.172, 1359.0, 1.62]),
    ("PB14Ka", "Pagan", [47.61, 0.69, 12.20, 2.49, 9.56, 0.15, 14.42, 8.73, 1.84, 0.37, 1.94, 0.144, 1361.0, 1.61]),
    ("PB14Kb", "Pagan", [46.94, 0.65, 12.42, 2.50, 9.71, 0.14, 14.66, 8.97, 1.80, 0.35, 1.85, 0.155, 1375.0, 1.76]),
    ("PB640-1A", "Pagan", [48.23, 0.53, 12.44, 2.64, 9.04, 0.13, 13.64, 8.01, 2.38, 0.50, 2.47, 0.202, 1325.0, 1.49]),
    ("PB640-2", "Pagan", [47.90, 0.60, 12.20, 2.72, 9.60, 0.15, 14.48, 7.73, 1.86, 0.45, 2.31, 0.172, 1348.0, 1.55]),
    ("PB64G", "Pagan", [48.29, 0.49, 13.37, 2.50, 8.35, 0.13, 12.59, 8.29, 2.57, 0.44, 2.99, 0.221, 1290.0, 1.37]),
    ("PAGAN5-2_1 [1]", "Pagan", [46.00, 0.50, 13.34, 2.56, 9.12, 0.20, 13.74, 10.21, 1.61, 0.36, 2.36, 0.217, 1347.0, 1.72]),
    ("PAGAN5-2_78 [1]", "Pagan", [46.85, 0.60, 12.83, 2.46, 9.34, 0.18, 14.09, 9.26, 2.08, 0.46, 1.85, 0.171, 1363.0, 1.77]),
    ("SA93B", "Sarigan", [48.59, 0.89, 14.55, 1.97, 6.64, 0.12, 10.01, 10.44, 2.05, 0.27, 4.47, 0.103, 1208.0, 0.98]),
    ("SA93D", "Sarigan", [49.06, 0.76, 13.55, 1.99, 7.17, 0.15, 10.83, 8.59, 2.28, 0.42, 5.20, 0.126, 1208.0, 1.04]),
    ("SARI-15-02_2 [1]", "Sarigan", [47.17, 0.53, 13.96, 2.28, 7.22, 0.15, 10.90, 12.59, 1.41, 0.22, 3.57, 0.200, 1251.0, 1.11]),
    ("SARI-15-02_10 [1]", "Sarigan", [46.86, 0.53, 14.07, 2.30, 7.28, 0.15, 11.00, 12.73, 1.33, 0.25, 3.49, 0.198, 1256.0, 1.15]),
    ("SARI-15-02_19 [1]", "Sarigan", [46.93, 0.55, 14.25, 2.32, 7.41, 0.14, 11.18, 12.62, 1.24, 0.25, 3.11, 0.190, 1266.0, 1.15]),
    ("SARI-15-03_1 [1]", "Sarigan", [47.26, 0.52, 13.87, 2.34, 7.56, 0.17, 11.39, 11.95, 1.30, 0.37, 3.27, 0.206, 1265.0, 1.16]),
    ("SARI-15-03_3 [1]", "Sarigan", [47.31, 0.65, 15.12, 2.14, 7.13, 0.12, 10.75, 12.01, 0.99, 0.22, 3.56, 0.154, 1243.0, 1.02]),
    ("SARI-15-03_6 [1]", "Sarigan", [47.08, 0.60, 14.17, 2.33, 7.87, 0.16, 11.88, 11.20, 1.33, 0.31, 3.07, 0.172, 1279.0, 1.24]),
];

const K_SIO2: usize = 0;
const K_TIO2: usize = 1;
const K_AL2O3: usize = 2;
const K_FE2O3: usize = 3;
const K_FEO: usize = 4;
const K_MGO: usize = 6;
const K_CAO: usize = 7;
const K_NA2O: usize = 8;
const K_K2O: usize = 9;
const K_H2O: usize = 10;
const K_F: usize = 11;
const K_T: usize = 12;
const K_P: usize = 13;

fn kelley_col(i: usize) -> Vec<f64> {
    KELLEY.iter().map(|r| r.2[i]).collect()
}

/// Total iron as FeO of a Kelley row (FeO + 0.8998 Fe2O3).
fn kelley_feot(r: &[f64; 14]) -> f64 {
    r[K_FEO] + r[K_FE2O3] * 2.0 * Ox::FeO.molar_mass() / Ox::Fe2O3.molar_mass()
}

fn range(v: &[f64]) -> (f64, f64) {
    (v.iter().cloned().fold(f64::INFINITY, f64::min), v.iter().cloned().fold(f64::NEG_INFINITY, f64::max))
}

fn mean(v: &[f64]) -> f64 {
    v.iter().sum::<f64>() / v.len() as f64
}

/// Schmidt & Jagoutz 2017 Table 2 (journal p. 2825; volatile-free, all iron as
/// FeO): (type, [SiO2, TiO2, Al2O3, FeOtot, MnO, MgO, CaO, Na2O, K2O, P2O5]).
/// The first six and the last three of the nine basalt types, then the three
/// andesites: see `SJ_IS_BASALT`.
const SJ: [(&str, [f64; 10]); 12] = [
    ("Cascades thol. basalt", [48.6, 0.71, 17.7, 8.55, 0.16, 10.03, 11.54, 2.45, 0.16, 0.08]),
    ("Cascades calc-alk. basalt", [50.6, 1.30, 16.3, 8.25, 0.14, 9.09, 9.35, 3.29, 1.21, 0.42]),
    ("Cascades calc-alk. andesite", [53.3, 0.96, 16.5, 7.29, 0.13, 8.62, 8.57, 3.35, 1.02, 0.28]),
    ("Mexico calc-alk. basalt", [50.7, 1.04, 16.0, 7.98, 0.14, 9.51, 9.10, 3.55, 1.49, 0.44]),
    ("Mexico calc-alk. andesite", [55.1, 0.90, 15.8, 6.66, 0.12, 8.28, 7.59, 3.81, 1.40, 0.28]),
    ("Central America calc-alk. basalt", [51.1, 1.21, 16.1, 8.39, 0.15, 8.68, 9.63, 2.76, 1.59, 0.47]),
    ("Vanuatu calc-alk. basalt", [49.2, 0.69, 12.9, 9.69, 0.20, 12.93, 11.21, 1.99, 0.97, 0.20]),
    ("Palau thol. basalt", [50.9, 0.57, 16.2, 8.03, 0.16, 10.93, 10.52, 2.38, 0.26, 0.06]),
    ("Izu-Bonin depleted thol. andesite", [57.1, 0.18, 12.1, 8.34, 0.16, 11.62, 8.41, 1.69, 0.43, 0.04]),
    ("Mexico low-Si basalt", [45.8, 1.49, 14.1, 10.37, 0.18, 13.47, 10.53, 2.61, 0.93, 0.46]),
    ("Sunda low-Si shoshonitic basalt", [46.5, 0.92, 12.3, 8.62, 0.16, 11.35, 12.21, 2.14, 4.90, 0.89]),
    ("Mexico shoshonitic basalt", [51.3, 1.57, 13.3, 7.27, 0.13, 9.56, 8.03, 3.14, 4.51, 1.23]),
];
/// Which of the twelve are basalts (S&J p. 2819: "basalt if 48 < SiO2 < 52 wt
/// % ... low-Si basalts" below 48): in the table's order, the two Cascades
/// basalts, the Cascades andesite, the Mexico basalt, the Mexico andesite, the
/// Central America, Vanuatu and Palau basalts, the Izu-Bonin depleted
/// tholeiitic andesite, and the three low-Si and shoshonitic basalts.
const SJ_IS_BASALT: [bool; 12] = [true, true, false, true, false, true, true, true, false, true, true, true];

const S_SIO2: usize = 0;
const S_AL2O3: usize = 2;
const S_FEO: usize = 3;
const S_MGO: usize = 5;
const S_CAO: usize = 6;
const S_NA2O: usize = 7;

fn sj_basalt(i: usize) -> Vec<f64> {
    SJ.iter().zip(SJ_IS_BASALT.iter()).filter(|(_, b)| **b).map(|(r, _)| r.1[i]).collect()
}

/// Abers, van Keken & Wilson 2020 Table 1, mu' = 0 (slab-water.md section 4):
/// (zone, [(depth km, flux, loss)]), Tg/m.y./m.
const ABERS: [(&str, [(f64, f64, f64); 6]); 4] = [
    ("Alaska Peninsula", [(0.0, 26.4, 0.0), (28.0, 26.4, 0.0), (80.0, 26.4, 0.0), (100.0, 15.5, 11.0), (150.0, 15.0, 0.4), (230.0, 4.6, 10.4)]),
    ("Nicaragua", [(0.0, 27.5, 0.0), (20.0, 27.5, 0.0), (80.0, 27.4, 0.2), (100.0, 17.3, 10.1), (150.0, 17.1, 0.2), (230.0, 2.7, 14.4)]),
    ("Northern Honshu", [(0.0, 33.1, 0.0), (21.0, 33.1, 0.0), (80.0, 33.1, 0.0), (100.0, 25.7, 7.3), (150.0, 20.8, 5.0), (230.0, 19.7, 1.1)]),
    ("Washington Cascades", [(0.0, 15.4, 0.0), (40.0, 14.9, 0.5), (80.0, 8.7, 6.2), (100.0, 0.9, 7.8), (150.0, 0.9, 0.0), (230.0, 0.9, 0.0)]),
];

/// The transcription is the source's: a row's flux falls by its loss.
#[test]
fn transcribed_tables_are_the_sources_and_self_consistent() {
    // Abers: flux(k) = flux(k-1) - loss(k) to the table's own rounding, which
    // the table notes ("roundoff"): within 0.15.
    for (zone, rows) in ABERS {
        for w in rows.windows(2) {
            assert!(near(w[1].1, w[0].1 - w[1].2, 0.15), "{zone} at {} km: {} vs {} - {}", w[1].0, w[1].1, w[0].1, w[1].2);
        }
    }
    // Kelley: every row sums to 100 (H2O included) within the printed
    // rounding; S&J: every type sums to 99.9-100.1 (its own note).
    for (name, _, r) in KELLEY.iter() {
        let s: f64 = r[..11].iter().sum();
        assert!(near(s, 100.0, 0.2), "{name}: {s}");
    }
    for (name, r) in SJ.iter() {
        let s: f64 = r.iter().sum();
        assert!(near(s, 100.0, 0.15), "{name}: {s}");
    }
    // The notes' own pooled means of the 35 rows (arc-basalts.md, "all rows
    // pooled"): a transcription check of every column.
    let want = [46.27, 0.59, 13.49, 2.42, 8.90, 0.16, 13.42, 9.66, 1.68, 0.33, 3.07, f64::NAN, 1321.56, 1.64];
    for (i, w) in want.iter().enumerate() {
        if w.is_nan() {
            continue;
        }
        assert!(near(mean(&kelley_col(i)), *w, 0.01 * w.abs().max(1.0)), "column {i}: {} vs {w}", mean(&kelley_col(i)));
    }
    // and the ranges the notes and Kelley's abstract print: T 1208-1406 C,
    // P 0.98-2.68 GPa, F 10-24%, H2O 1.83-5.20 (the 1.5-6 wt% of the abstract
    // is the inclusions before reconstruction).
    assert_eq!(range(&kelley_col(K_T)), (1208.0, 1406.0));
    assert_eq!(range(&kelley_col(K_P)), (0.98, 2.68));
    assert_eq!(range(&kelley_col(K_H2O)), (1.83, 5.20));
    let (flo, fhi) = range(&kelley_col(K_F));
    assert!(near(flo, 0.103, 1e-9) && near(fhi, 0.242, 1e-9), "{flo} {fhi}");
    assert_eq!(KELLEY.len(), 35);
}

// ---------------------------------------------------------------------------
// 1. The slab
// ---------------------------------------------------------------------------

#[test]
fn hacker_s_thermal_parameter_fits_give_the_notes_worked_values() {
    // slab-water.md, "[my computation, plugging his fit]": thermal parameter
    // 1000 km -> slab top 749 C, Moho 590 C, 20 km deep 641 C; 200 km -> 783,
    // 774, 815 C (the notes' own arithmetic: a transcription check of the
    // coefficients 894/21, 1378/114, 1387/108, not an independent value; the
    // notes give whole degrees, one of them truncated: 590.5 as 590).
    for (phi, top, moho, deep) in [(1000.0, 749.0, 590.0, 641.0), (200.0, 783.0, 774.0, 815.0)] {
        assert!(near(hacker_t4_c(SlabLevel::Top, phi), top, 1.0), "{phi}");
        assert!(near(hacker_t4_c(SlabLevel::Moho, phi), moho, 1.0), "{phi}");
        assert!(near(hacker_t4_c(SlabLevel::Deep20, phi), deep, 1.0), "{phi}");
    }
}

#[test]
fn the_slab_path_is_the_sourced_nodes() {
    let path = slab_path(T_BELOW_ARC_C);
    // 0.5 GPa / 200 C start; the forearc interface no hotter than the top of
    // Abers' 350-420 C until the decoupling depth of 80 km; the van Keken &
    // Wilson mean 841 C at the arc, inside their 762-964 C range.
    assert_eq!(path[0], (0.5, 200.0));
    for i in 0..=50 {
        let p = 0.5 + (P_DECOUPLE_GPA - 0.5) * i as f64 / 50.0;
        assert!(path_t_c(&path, p) <= 420.0 + 1e-9, "{p}");
    }
    assert!(near(P_DECOUPLE_GPA * KM_PER_GPA, 80.0, 1e-9));
    assert!(near(path_t_c(&path, P_ARC_GPA), 841.0, 1e-9));
    assert!(T_BELOW_ARC_RANGE_C.0 <= T_BELOW_ARC_C && T_BELOW_ARC_C <= T_BELOW_ARC_RANGE_C.1);
    // Hacker's own correspondence of pressure and depth, both ends.
    assert!(near(0.5 * KM_PER_GPA, 15.0, 1e-9) && near(4.0 * KM_PER_GPA, 120.0, 1e-9));
    // Grove et al. 2009: the arc slab depth 110 +/- 20 km.
    assert!(near(ARC_DEPTH_KM, 110.0, 20.0));
}

#[test]
fn bound_water_in_hackers_morb_at_4_gpa_against_his_table_1() {
    // Hacker 2008 Table 1, MORB: 5.3 wt% H2O at saturation, 2.5 left at 4 GPa
    // on his cold slab path and 0.07 on his hot one (the paths are drawn
    // schematically, with no numeric P-T). His fits for the slab top and Moho
    // temperature at 4 GPa, with van Keken & Wilson's thermal parameters for a
    // cold slab (Calabria/Aeolian, 5600 km) and a hot one (Cascades, 150 km),
    // give the crust's temperatures: top, Moho, and their mean.
    let crust = hacker_crust();
    println!("\nHacker's MORB, {} wt% H2O, bound water at 4 GPa by T (C):", HACKER_MORB_H2O_SAT);
    let mut line = String::new();
    for t in (300..=900).step_by(50) {
        line += &format!(" {t}:{:.2}", bound_h2o_wt(&crust, 4.0, t as f64).unwrap());
    }
    println!("{line}");
    for (tag, phi) in [("cold, phi 5600 km", 5600.0), ("hot, phi 150 km", 150.0)] {
        let (top, moho, mid) = (hacker_t4_c(SlabLevel::Top, phi), hacker_t4_c(SlabLevel::Moho, phi), hacker_crust_t4_c(phi));
        println!(
            "  {tag}: top {top:.0} C -> {:.2}, Moho {moho:.0} C -> {:.2}, crust mean {mid:.0} C -> {:.2} wt%",
            bound_h2o_wt(&crust, 4.0, top).unwrap(),
            bound_h2o_wt(&crust, 4.0, moho).unwrap(),
            bound_h2o_wt(&crust, 4.0, mid).unwrap()
        );
    }
    println!("  Hacker Table 1: cold {HACKER_MORB_H2O_4GPA_COLD}, hot {HACKER_MORB_H2O_4GPA_HOT}");
    let cold = bound_h2o_wt(&crust, 4.0, hacker_crust_t4_c(5600.0)).unwrap();
    let hot = bound_h2o_wt(&crust, 4.0, hacker_crust_t4_c(150.0)).unwrap();
    // Within 10% of his cold value; for the hot one, within his own spread of
    // K2O-limited hot values for MORB-like rocks (Table 1: 0.02-0.3 for the
    // metabasalts with K2O 0.1-0.8; MORB itself 0.07), taking 0.07 + 0.05.
    assert!(near(cold, HACKER_MORB_H2O_4GPA_COLD, 0.25), "cold {cold}");
    assert!(near(hot, HACKER_MORB_H2O_4GPA_HOT, 0.05), "hot {hot}");
    // And the direction of his Fig. 9: bound water at 4 GPa never rises with T.
    let mut prev = f64::INFINITY;
    for t in (300..=900).step_by(25) {
        let b = bound_h2o_wt(&crust, 4.0, t as f64).unwrap();
        assert!(b <= prev + 1e-6, "{t}: {b} after {prev}");
        prev = b;
    }
}

#[test]
fn the_hot_water_is_the_potassium_in_the_rock() {
    // Hacker: "the amount of H2O subducted to postarc depths in hot slabs is
    // proportional to the K2O content of the bulk rock" (para [16]); in hot
    // MORB it is phengite-held. Here: one H2O per K in the mica end-members
    // (muscovite, celadonite, phlogopite) is 2 K2O -> 2 H2O, and the rock's K2O
    // of Table 1 (0.2 wt%) is the ceiling of the mica's water: 0.2 x 2 x
    // 18.015 / 94.2 = 0.076 wt% (of the dry rock).
    let ox = Oxides::from_pairs(&HACKER_MORB);
    let ceiling = 0.2 * 2.0 * Ox::H2O.molar_mass() / Ox::K2O.molar_mass();
    println!("\nK2O-limited mica water {ceiling:.3} wt% of the dry rock");
    let hot = bound_h2o_wt(&altered_crust(&ox, HACKER_MORB_H2O_SAT), 4.0, 850.0).unwrap();
    println!("  bound water at 4 GPa, 850 C: {hot:.3} wt%");
    // Doubling the K2O doubles the hot water, to the zoisite's share.
    let mut k2 = HACKER_MORB.to_vec();
    for e in k2.iter_mut() {
        if e.0 == Ox::K2O {
            e.1 = 0.4;
        }
    }
    let hot2 = bound_h2o_wt(&altered_crust(&Oxides::from_pairs(&k2), HACKER_MORB_H2O_SAT), 4.0, 850.0).unwrap();
    println!("  with 0.4 wt% K2O: {hot2:.3} wt%");
    assert!(hot2 > hot + 0.5 * ceiling && hot2 < hot + 1.5 * ceiling, "{hot} -> {hot2}");
}

#[test]
fn slab_dehydration_against_abers_table_1() {
    // The Nicaragua-like slab (descent rate 63 km/Ma; crust water set so the
    // crust carries Abers' 80-100 km loss, 10.1 Tg/m.y./m). Print the crust
    // beside Abers' four zones; assert what the paper states in words:
    // "Quantitative H2O loss at most subduction zones is slight to nonexistent
    // at depths less than Dc (80 km here), with most dehydration immediately
    // deeper where the slab encounters the hot mantle."
    let slab = nicaragua();
    let d = dehydrate(&slab, 0.05).unwrap();
    let input = d.rows[0].flux;
    println!("\nslab {slab:?}: crust mass flux {:.0} Tg/m.y./m, water in at 0.5 GPa/200 C {input:.2}", d.crust_mass_flux);
    println!("  depth km | flux Tg/m.y./m | share of input | T C | bound wt%");
    for depth in [30.0, 60.0, 80.0, 90.0, 100.0, 110.0, 120.0] {
        let f = d.flux_at_km(depth);
        let r = d.rows.iter().min_by(|a, b| (a.depth_km - depth).abs().partial_cmp(&(b.depth_km - depth).abs()).unwrap()).unwrap();
        println!("  {depth:7.0}  {f:12.2}  {:10.2}  {:6.0}  {:.2}", f / input, r.t_c, r.bound_wt);
    }
    println!("  Abers, van Keken & Wilson 2020 Table 1 (mu' = 0), share of input still in the slab:");
    for (zone, rows) in ABERS {
        let i0 = rows[0].1;
        println!(
            "    {zone:20}: 80 km {:.2}, 100 km {:.2}, 150 km {:.2}, 230 km {:.2}  (loss 80-100: {})",
            rows[2].1 / i0,
            rows[3].1 / i0,
            rows[4].1 / i0,
            rows[5].1 / i0,
            rows[3].2
        );
    }
    // Slight to nonexistent shallower than Dc: the cold zones lose at most
    // 0.2 of 27.5 (Nicaragua, 0.7%); this crust loses nothing.
    let shallow = d.loss_between_km(15.0, 80.0) / input;
    assert!(shallow <= 0.2 / 27.5 + 1e-9, "{shallow}");
    // Most dehydration immediately deeper: the biggest loss per km is between
    // 80 and 120 km, and by the arc (110 km) the crust holds under a fifth of
    // its water (Abers' Cascades: 6% of the input left at 150 km; the cold zones
    // keep 57-63% because their slab mantle and deep crust stay cold, which a
    // crust at the slab-top temperature does not).
    let peak = d.rows.iter().max_by(|a, b| a.loss_per_km.partial_cmp(&b.loss_per_km).unwrap()).unwrap();
    println!("  largest loss per km: {:.2} Tg/m.y./m/km at {:.0} km", peak.loss_per_km, peak.depth_km);
    assert!(peak.depth_km > 80.0 && peak.depth_km <= ARC_DEPTH_KM, "{}", peak.depth_km);
    assert!(d.flux_at_km(ARC_DEPTH_KM) < 0.2 * input);
    // The crust was set to carry Abers' 10.1 at the first node; of it, 80-100
    // km takes all but the phengite's water (K2O-limited, Hacker para [16]).
    let loss = d.loss_between_km(80.0, 100.0);
    println!("  loss 80-100 km: {loss:.2} of {input:.2} (Abers, Nicaragua: {NICARAGUA_LOSS_80_100} of 27.5 whole-slab input)");
    assert!(loss > 0.8 * input, "{loss}");
}

#[test]
fn a_cold_slab_keeps_more_water_than_a_hot_one() {
    // van Keken et al. 2011 (EGU abstract): "mineralogically bound water can
    // pass efficiently through old and fast subduction zones ... but warm
    // subduction zones (such as Cascades) see nearly complete dehydration".
    // Crusts at Hacker's crust temperatures at 4 GPa for a cold (5600 km) and
    // a hot (150 km) thermal parameter, same water.
    let w = 2.0;
    let share = |t_arc: f64| {
        let s = Slab { v_km_myr: 63.0, crust_h2o_wt: w, t_arc_c: t_arc };
        let d = dehydrate(&s, 0.1).unwrap();
        d.rows.last().unwrap().flux / d.rows[0].flux
    };
    let (cold, hot) = (share(hacker_crust_t4_c(5600.0)), share(hacker_crust_t4_c(150.0)));
    println!("\nshare of the crust's water left at 4 GPa: cold {cold:.2}, hot {hot:.2}");
    assert!(cold > 0.5 && hot < 0.2 && cold > 3.0 * hot);
}

// ---------------------------------------------------------------------------
// 2. The wedge
// ---------------------------------------------------------------------------

#[test]
fn the_slab_flux_makes_katz_s_half_percent_of_water() {
    // Abers' Nicaragua loss of 10.1 Tg/m.y./m into the mantle that passes the
    // slab (63 km/Ma over a 10 km layer, rho 3300) is 0.49 wt%: the bulk water
    // of Katz et al. 2003's arc test (0.5 wt%). H_FLUXED_KM is a judgment set
    // so; the check is the unit conversion (1 km x 1 km/Myr x 1 kg/m3 x 1 m
    // = 1e6 kg).
    let x = bulk_water(NICARAGUA_LOSS_80_100, 63.0, H_FLUXED_KM);
    println!("\nNicaragua flux into the wedge: {:.3} wt% bulk water", 100.0 * x);
    // 10.1 Tg = 10.1e9 kg per Myr per m of trench over 63e3 m x 10e3 m x 3300
    // kg/m3 of mantle.
    assert!(near(x, 10.1e9 / (63.0e3 * 10.0e3 * 3300.0), 1e-12));
    assert!(near(100.0 * x, 0.5, 0.05));
    // Twice the flux, twice the water.
    assert!(near(bulk_water(20.2, 63.0, 10.0), 2.0 * x, 1e-12));
}

#[test]
fn katz_arc_test_maximum_melting_of_9_3_percent() {
    // Katz et al. 2003 Fig. 12: "Bulk water of 0.5 wt% is applied only over the
    // corner of the wedge ... The potential temperature of the mantle is taken
    // to be 1350 C ... Maximum is 9.3%", modal cpx 17 wt%, enthalpy conserved at
    // each point (Eq. 24). The paper's wedge temperature field (a corner flow
    // run to steady state, slab dip and rate not stated in what was read) is
    // not in the sources, so the 9.3% cannot be recomputed from the field.
    // What the sources do fix: the hottest mantle there can be is the T_P
    // adiabat; the wedge sits below it; arcs need T above 1200 C (Abers et al.
    // 2020, citing Lee et al. 2009: "upper-mantle temperatures beneath arcs
    // must exceed 1200 C for generation of typical arc basalts"); and the wedge
    // is "a bit too low to trigger melting in anhydrous peridotite but the
    // addition of fluids, that lower the dry solidus by a relatively small
    // amount, appear sufficient" (van Keken & Wilson 2023 section 3.2), with
    // the Hirschmann (2000) dry solidus shifted by 30 and 80 C bracketing arc
    // magmas of 4 wt% water (their Fig. 3 caption). Katz's own dry solidus is
    // 35 C below Hirschmann's (Fig. 7 caption).
    let (x, cpx, f_katz) = (0.005, 0.17, 0.093);
    println!("\nKatz arc test: 0.5 wt% water, cpx 17%, T_P 1350 C, F = 9.3%");
    println!("  P GPa | adiabat C | F on the adiabat | T_i for 9.3% | below adiabat | below Katz dry solidus | below Hirschmann's | F at 1200 C | H2O in melt wt%");
    for p in [1.5, 2.0, 2.5, 3.0] {
        let t_ad = melt::t_solid_adiabat(1350.0, p);
        let f_hot = wedge_corner(p, t_ad, x, cpx).f;
        let t_i = corner_t_i_for_f(p, f_katz, x, cpx);
        let c = wedge_corner(p, t_i, x, cpx);
        let f_1200 = wedge_corner(p, 1200.0, x, cpx).f;
        let sol = melt::t_solidus(p);
        println!(
            "  {p:4.1}   {t_ad:7.0}   {f_hot:6.3}   {t_i:7.1}   {:6.1}   {:6.1}   {:6.1}   {f_1200:6.3}   {:.2}",
            t_ad - t_i,
            sol - t_i,
            sol + 35.0 - t_i,
            c.h2o_wt
        );
        // The wedge that makes Katz's 9.3% is cooler than the adiabat (the
        // adiabat alone melts more than the paper's maximum), hotter than the
        // 1200 C arcs need, and below the dry solidus (flux melting).
        assert!(f_hot > f_katz, "P {p}: the T_P adiabat gives {f_hot}");
        assert!(f_1200 < f_katz, "P {p}: 1200 C already gives {f_1200}");
        assert!(1200.0 < t_i && t_i < t_ad, "P {p}: T_i {t_i}");
        assert!(near(c.f, f_katz, 1e-9));
        assert!(t_i < sol, "P {p}: T_i {t_i} vs dry solidus {sol}");
    }
    // At 2 GPa (60 km, the middle of the pressures the wedge corner spans) the
    // wedge that gives 9.3% lies 30-80 C below Hirschmann's dry solidus.
    let t2 = corner_t_i_for_f(2.0, f_katz, x, cpx);
    let shift = melt::t_solidus(2.0) + 35.0 - t2;
    assert!((30.0..=80.0).contains(&shift), "{shift}");
    // Water is what makes it melt there: the same mantle, dry, does not (T_i is
    // below the dry solidus), and the isenthalpic melt cools (Eq. 24).
    let dry = wedge_corner(2.0, t2, 0.0, cpx);
    let wet_c = wedge_corner(2.0, t2, x, cpx);
    assert_eq!(dry.f, 0.0);
    assert!(wet_c.t_c < t2 && near((wet_c.t_c + melt::KELVIN) * (1000.0 + 300.0 * wet_c.f), (t2 + melt::KELVIN) * 1000.0, 1e-6));
}

#[test]
fn wedge_corner_melting_rises_with_water_and_with_temperature() {
    // Katz principles: dF/dX_bulk > 0 and F rises with T.
    let mut prev = -1.0;
    for x in [0.0, 0.001, 0.003, 0.005, 0.01] {
        let f = wedge_corner(2.0, 1300.0, x, 0.17).f;
        assert!(f >= prev, "{x}: {f} after {prev}");
        prev = f;
    }
    let mut prev = -1.0;
    for t in [1200.0, 1250.0, 1300.0, 1350.0, 1400.0] {
        let f = wedge_corner(2.0, t, 0.005, 0.17).f;
        assert!(f >= prev && f <= 1.0);
        prev = f;
    }
    // Below the wet solidus: nothing melts and nothing cools.
    let c = wedge_corner(2.0, 900.0, 0.005, 0.17);
    assert_eq!((c.f, c.t_c), (0.0, 900.0));
}

// ---------------------------------------------------------------------------
// 3. The arc melt
// ---------------------------------------------------------------------------

fn nicaragua_wedge() -> (Wedge, f64) {
    (Wedge::default(), NICARAGUA_LOSS_80_100)
}

fn fe_total(o: &Oxides) -> f64 {
    o.feo_total()
}

fn xmg(o: &Oxides) -> f64 {
    let mg = o.get(Ox::MgO) / Ox::MgO.molar_mass();
    mg / (mg + fe_total(o) / Ox::FeO.molar_mass())
}

#[test]
fn arc_melt_against_kelley_s_mariana_primary_melts() {
    // T_P 1350 C ("both magma types can form from a mantle of similar potential
    // temperature (~1350 C)", Kelley abstract), Nicaragua's slab water, Hacker's
    // depleted MORB mantle, the melt at 1.64 GPa (the mean of Kelley's modelled
    // pressures). Compared with the 35 reconstructed primary melts (Fo90).
    let (w, flux) = nicaragua_wedge();
    let a = arc(1350.0, flux, &dmm(), &w);
    let p = &a.primary;
    println!("\narc melt, DMM source, T_P 1350 C, flux {flux} Tg/m.y./m: F {:.3}, T {:.0} C, P {:.2} GPa, bulk water {:.2} wt%, onset {:?}", a.f, a.t_melt_c, a.p_gpa, 100.0 * a.x_bulk, a.p_onset_gpa);
    println!("  oxide: model | Kelley min-mean-max (35 melts)");
    let mut miss = Vec::new();
    for (name, ox, col) in [
        ("SiO2", Ox::SiO2, K_SIO2),
        ("TiO2", Ox::TiO2, K_TIO2),
        ("Al2O3", Ox::Al2O3, K_AL2O3),
        ("MgO", Ox::MgO, K_MGO),
        ("CaO", Ox::CaO, K_CAO),
        ("Na2O", Ox::Na2O, K_NA2O),
        ("K2O", Ox::K2O, K_K2O),
        ("H2O", Ox::H2O, K_H2O),
    ] {
        let v = kelley_col(col);
        let (lo, hi) = range(&v);
        let m = p.get(ox);
        println!("  {name:6} {m:7.2} | {lo:6.2} {:6.2} {hi:6.2} {}", mean(&v), if (lo..=hi).contains(&m) { "" } else { "MISS" });
        if !(lo..=hi).contains(&m) {
            miss.push(name);
        }
    }
    let feot: Vec<f64> = KELLEY.iter().map(|r| kelley_feot(&r.2)).collect();
    let (flo, fhi) = range(&feot);
    println!("  FeOt   {:7.2} | {flo:6.2} {:6.2} {fhi:6.2} {}", fe_total(p), mean(&feot), if (flo..=fhi).contains(&fe_total(p)) { "" } else { "MISS" });
    let (tlo, thi) = range(&kelley_col(K_T));
    let (plo, phi) = range(&kelley_col(K_P));
    let (qlo, qhi) = range(&kelley_col(K_F));
    println!("  T C    {:7.0} | {tlo:6.0} {:6.0} {thi:6.0}", a.t_melt_c, mean(&kelley_col(K_T)));
    println!("  P GPa  {:7.2} | {plo:6.2} {:6.2} {phi:6.2}", a.p_gpa, mean(&kelley_col(K_P)));
    println!("  F      {:7.3} | {qlo:6.3} {:6.3} {qhi:6.3}", a.f, mean(&kelley_col(K_F)));
    println!("  not within Kelley's range: {miss:?}");
    // Asserted: T, P, F, H2O and the majors the batch law carries. NOT
    // asserted, printed above: K2O (the source has none printed, and the slab
    // fluid's potassium is not modelled: a miss by construction), and Na2O,
    // which is 0.986 against the table's smallest 0.99 (Hacker's DMM prints
    // Na2O to one figure, 0.2): a miss by 0.004, left as a miss.
    assert!((tlo..=thi).contains(&a.t_melt_c), "T {}", a.t_melt_c);
    assert!((plo..=phi).contains(&a.p_gpa));
    assert!((qlo..=qhi).contains(&a.f), "F {}", a.f);
    let (hlo, hhi) = range(&kelley_col(K_H2O));
    assert!((hlo..=hhi).contains(&a.h2o_wt), "H2O {}", a.h2o_wt);
    for (name, ox, col) in [
        ("SiO2", Ox::SiO2, K_SIO2),
        ("TiO2", Ox::TiO2, K_TIO2),
        ("Al2O3", Ox::Al2O3, K_AL2O3),
        ("MgO", Ox::MgO, K_MGO),
        ("CaO", Ox::CaO, K_CAO),
    ] {
        let (lo, hi) = range(&kelley_col(col));
        assert!((lo..=hi).contains(&p.get(ox)), "{name} {} outside {lo}..{hi}", p.get(ox));
    }
    assert!((flo..=fhi).contains(&fe_total(p)));
    // The analysis totals 100 with its water.
    assert!(near(p.total(), 100.0, 1e-9));
}

#[test]
fn arc_melt_water_against_plank_and_kelley() {
    // Plank et al. 2013 abstract: "Nearly all arc volcanoes are sourced with
    // mafic magmas that contain 2-6 wt% H2O. The average for each arc varies
    // even less, from 3.2 (for the Cascades) to 4.5 (for the Marianas), with a
    // global average of 3.9 +/- 0.4 wt% H2O"; Kelley's 35 primary melts 1.83-5.20.
    // Over the T_P of 1300-1400 C that the sources span (Schmidt & Jagoutz 1300,
    // Kelley 1350, Plank 1400) and the slab fluxes Abers' four zones lose
    // between 80 and 100 km.
    println!("\nmelt H2O wt% by T_P (rows) and 80-100 km loss (columns 7.3, 10.1, 11.0 Tg/m.y./m):");
    let w = Wedge::default();
    let mut all = Vec::new();
    for tp in [1300.0, 1350.0, 1400.0] {
        let mut line = format!("  T_P {tp}:");
        for flux in [7.3, 10.1, 11.0] {
            let a = arc(tp, flux, &dmm(), &w);
            line += &format!("  {:.2} (F {:.2})", a.h2o_wt, a.f);
            all.push(a.h2o_wt);
        }
        println!("{line}");
    }
    let (lo, hi) = range(&all);
    println!("  range {lo:.2}-{hi:.2}; Plank: 2-6, mean 3.9 +/- 0.4 (Marianas 4.5), Kelley primary melts 1.83-5.20 (mean 3.07)");
    // Asserted: the reference case (T_P 1350, the Nicaragua flux) is inside
    // Plank's 2-6 wt% and Kelley's 1.83-5.20. NOT asserted: the global mean
    // 3.9 +/- 0.4 (the model's 2.7 is below it; at T_P 1400 with the smallest
    // flux it is 1.7, below the 2 wt% floor): the water of the melt is
    // bulk water / F, and H_FLUXED_KM is a judgment.
    let a = arc(1350.0, NICARAGUA_LOSS_80_100, &dmm(), &w);
    assert!((2.0..=6.0).contains(&a.h2o_wt), "{}", a.h2o_wt);
    let (klo, khi) = range(&kelley_col(K_H2O));
    assert!((klo..=khi).contains(&a.h2o_wt));
    // T_P and flux move the water the way the physics says: hotter, more melt,
    // less water per kg of melt; more flux, more water.
    for fl in [7.3, 10.1, 11.0] {
        assert!(arc(1300.0, fl, &dmm(), &w).h2o_wt > arc(1400.0, fl, &dmm(), &w).h2o_wt);
    }
    for tp in [1300.0, 1350.0, 1400.0] {
        assert!(arc(tp, 11.0, &dmm(), &w).h2o_wt > arc(tp, 7.3, &dmm(), &w).h2o_wt);
    }
}

#[test]
fn arc_melt_tas_name_is_basalt_or_basaltic_andesite() {
    // Schmidt & Jagoutz 2017 split the arc melts at 52 wt% SiO2 (volatile-free):
    // basalt below, andesite above; TAS calls 52-57 wt% SiO2 with low alkalis
    // basaltic andesite. The wedge of this model makes one or the other,
    // not an andesite or a foidite.
    let w = Wedge::default();
    for (tag, src, cpx) in [("DMM", dmm(), 0.17), ("DMM1", Oxides::from_pairs(&DMM1), M_CPX_DMM1)] {
        for tp in [1300.0, 1350.0, 1400.0] {
            let w = Wedge { m_cpx: cpx, ..w };
            let a = arc(tp, NICARAGUA_LOSS_80_100, &src, &w);
            let d = a.primary.anhydrous();
            println!("  {tag} T_P {tp}: SiO2 {:.1} (volatile-free), {}", d.get(Ox::SiO2), tas(&a.primary).name());
            assert!(matches!(a.tas(), Tas::Basalt | Tas::BasalticAndesite), "{tag} {tp}: {:?}", a.tas());
        }
    }
}

#[test]
fn arc_melt_against_schmidt_and_jagoutz_primitive_arc_melts() {
    // S&J's types are primitive (XMg 0.65-0.75, not primary: they have lost 13-21
    // wt% olivine from melts that left Fo90 mantle, p. 2838), so the primary
    // melt is taken down to their XMg by olivine fractionation (Fe-Mg exchange
    // 0.30, `primary::KD_OL`; Fe2+ 75% of the iron, Kelley's Appendix 3 "Fe2O3
    // calculated as 25% of total Fe") before the majors are compared, on
    // their volatile-free basis.
    let (w, flux) = nicaragua_wedge();
    let a = arc(1350.0, flux, &dmm(), &w);
    let d = a.primary.anhydrous();
    let xs: Vec<f64> = SJ.iter().zip(SJ_IS_BASALT.iter()).filter(|(_, b)| **b).map(|(r, _)| {
        let mg = r.1[S_MGO] / Ox::MgO.molar_mass();
        mg / (mg + r.1[S_FEO] / Ox::FeO.molar_mass())
    }).collect();
    let x_target = mean(&xs);
    let v0 = source_vector(&d);
    let frac_at = |mgo: f64| olivine_fractionate(&v0, 0.75, KD_OL, mgo, 0.002);
    let xmg_of = |v: &[f64; N_PRIMARY]| {
        let img = OXP.iter().position(|o| *o == Ox::MgO).unwrap();
        let ife = OXP.iter().position(|o| *o == Ox::FeO).unwrap();
        let mg = v[img] / Ox::MgO.molar_mass();
        mg / (mg + v[ife] / Ox::FeO.molar_mass())
    };
    // XMg falls as MgO is taken down: bisect the target MgO.
    let (mut lo, mut hi) = (4.0f64, d.get(Ox::MgO));
    for _ in 0..30 {
        let mid = 0.5 * (lo + hi);
        if xmg_of(&frac_at(mid).melt) > x_target { hi = mid } else { lo = mid }
    }
    let fr = frac_at(0.5 * (lo + hi));
    let t: f64 = fr.melt.iter().sum();
    let mut prim = [0.0; N_PRIMARY];
    for i in 0..N_PRIMARY {
        prim[i] = fr.melt[i] * 100.0 / t;
    }
    let ox = |o: Ox| prim[OXP.iter().position(|x| *x == o).unwrap()];
    println!("\nprimary arc melt (volatile-free) and after {:.1}% olivine to XMg {:.3} (the nine basalt types' mean), vs S&J Table 2:", 100.0 * fr.olivine, x_target);
    println!("  oxide: primary | fractionated | S&J nine basalts min-mean-max | all twelve min-max");
    let mut checks = Vec::new();
    for (name, o, col) in [("SiO2", Ox::SiO2, S_SIO2), ("Al2O3", Ox::Al2O3, S_AL2O3), ("FeOt", Ox::FeO, S_FEO), ("MgO", Ox::MgO, S_MGO), ("CaO", Ox::CaO, S_CAO), ("Na2O", Ox::Na2O, S_NA2O)] {
        let b = sj_basalt(col);
        let all: Vec<f64> = SJ.iter().map(|r| r.1[col]).collect();
        let (blo, bhi) = range(&b);
        let (alo, ahi) = range(&all);
        let m0 = d.get(o);
        let m1 = ox(o);
        println!("  {name:6} {m0:6.2} | {m1:6.2} | {blo:6.2} {:6.2} {bhi:6.2} | {alo:6.2} {ahi:6.2} {}", mean(&b), if (blo..=bhi).contains(&m1) { "" } else { "MISS" });
        checks.push((name, m1, blo, bhi));
    }
    println!("  XMg: primary {:.3}, fractionated {:.3}, S&J basalts {:.3}-{:.3}", xmg(&d), xmg_of(&fr.melt), range(&xs).0, range(&xs).1);
    // Asserted: SiO2 and MgO of the fractionated melt within the spread of the
    // nine basalt types. NOT asserted: CaO, which is 14.2 against 8.0-12.2
    // (the primary melt's 12.7 is already above the top): the batch law's D_CaO
    // (Falloon's 1.5 GPa residues) holds too little CaO back, the miss
    // `primary.rs` documents for Hawaii (12.6 against 9.8); and Na2O, 1.1
    // against 2.0-3.6 (DMM's Na2O of 0.2). Arc basalts also lose cpx, which
    // olivine alone does not take out.
    for (name, m, lo, hi) in &checks {
        if ["SiO2", "MgO"].contains(name) {
            assert!((*lo..=*hi).contains(m), "{name}: {m:.2} outside {lo}..{hi}");
        }
    }
    assert!(near(xmg_of(&fr.melt), x_target, 2e-3));
}

#[test]
fn a_wet_primary_melt_is_printed_beside_a_dry_one() {
    // The known effect (water makes a lherzolite melt richer in silica at the
    // same degree of melting) is in no source read for this module (searched
    // peridotite-melts*.md, katz2003.md, arc-basalts.md), so nothing is asserted
    // about it, and the model does not carry it: the D tables come from
    // anhydrous experiments and `batch_melt` has no water term. What water does
    // here is move the solidus: at the same T_P and top pressure a dry column
    // melts less and a wet one more (Katz). Printed: the same wedge dry and wet,
    // and the dry one at the T_P that gives the wet one's melt fraction.
    let w = Wedge::default();
    let wet = arc(1350.0, NICARAGUA_LOSS_80_100, &dmm(), &w);
    let dry = arc(1350.0, 0.0, &dmm(), &w);
    // T_P of the dry column that melts as much as the wet one.
    let (mut lo, mut hi) = (1350.0f64, 1700.0f64);
    for _ in 0..40 {
        let mid = 0.5 * (lo + hi);
        if arc(mid, 0.0, &dmm(), &w).f < wet.f { lo = mid } else { hi = mid }
    }
    let dry_same_f = arc(0.5 * (lo + hi), 0.0, &dmm(), &w);
    println!("\n                         F      T C   SiO2 (volatile-free)  Al2O3  MgO   CaO  H2O");
    for (tag, a) in [("wet T_P 1350", wet), ("dry T_P 1350", dry), (&format!("dry T_P {:.0}", 0.5 * (lo + hi)), dry_same_f)] {
        let d = a.primary.anhydrous();
        println!("  {tag:22} {:.3}  {:6.0}  {:6.2}  {:6.2} {:6.2} {:6.2}  {:.2}", a.f, a.t_melt_c, d.get(Ox::SiO2), d.get(Ox::Al2O3), d.get(Ox::MgO), d.get(Ox::CaO), a.h2o_wt);
    }
    // Asserted, Katz principle 7 (dF/dX_bulk > 0): water adds melt.
    assert!(wet.f > dry.f);
    assert_eq!(dry.h2o_wt, 0.0);
    assert!(near(dry_same_f.f, wet.f, 1e-3));
}

#[test]
fn more_slab_water_more_melt_and_a_wetter_melt_to_saturation() {
    let w = Wedge::default();
    let mut prev_f = -1.0;
    let mut prev_x = -1.0;
    for flux in [0.0, 2.0, 5.0, 10.1, 20.0, 40.0] {
        let a = arc(1350.0, flux, &dmm(), &w);
        println!("  flux {flux:5.1}: bulk {:.3} wt%, F {:.3}, melt H2O {:.2}", 100.0 * a.x_bulk, a.f, a.h2o_wt);
        assert!(a.f >= prev_f - 1e-12, "{flux}");
        assert!(a.x_bulk >= prev_x);
        assert!(a.h2o_wt <= melt::x_sat(a.p_gpa) + 1e-9);
        prev_f = a.f;
        prev_x = a.x_bulk;
    }
    // A mantle too cold to melt dry or wet gives nothing.
    let cold = arc(1000.0, 0.0, &dmm(), &w);
    assert!(!cold.melts() && cold.primary.total() == 0.0 && cold.h2o_wt == 0.0);
}

#[test]
fn the_column_step_is_converged() {
    // `Wedge::default`'s 0.01 GPa step against a five times finer one: the
    // melt fraction and the melt's water and oxides at the top agree to the
    // fourth figure (the entry step, where the fluxed mantle melts at once, is
    // an isenthalpic equilibration whatever the step).
    let (w, flux) = nicaragua_wedge();
    let fine = Wedge { dp_gpa: 0.002, ..w };
    let (a, b) = (arc(1350.0, flux, &dmm(), &w), arc(1350.0, flux, &dmm(), &fine));
    println!("\nF {:.5} / {:.5}, T {:.2} / {:.2}", a.f, b.f, a.t_melt_c, b.t_melt_c);
    assert!(near(a.f, b.f, 1e-3) && near(a.t_melt_c, b.t_melt_c, 1.0) && near(a.h2o_wt, b.h2o_wt, 0.01));
    for o in [Ox::SiO2, Ox::Al2O3, Ox::MgO, Ox::CaO] {
        assert!(near(a.primary.get(o), b.primary.get(o), 0.05), "{o:?}");
    }
}

#[test]
fn pooled_extraction_has_the_same_melt_fraction_and_its_own_chemistry() {
    let (mut w, flux) = nicaragua_wedge();
    let b = arc(1350.0, flux, &dmm(), &w);
    w.extraction = Extraction::Pooled;
    let p = arc(1350.0, flux, &dmm(), &w);
    println!("\nbatch vs pooled (DMM, T_P 1350): F {:.3} / {:.3}", b.f, p.f);
    for (name, o) in [("SiO2", Ox::SiO2), ("Al2O3", Ox::Al2O3), ("FeO", Ox::FeO), ("MgO", Ox::MgO), ("CaO", Ox::CaO), ("H2O", Ox::H2O)] {
        println!("  {name:6} {:6.2} / {:6.2}", b.primary.get(o), p.primary.get(o));
    }
    assert!(near(b.f, p.f, 1e-9));
    assert!(near(p.primary.total(), 100.0, 1e-9));
    // Pooling deep melts (high-pressure garnet-field D) makes a melt lower in Al2O3.
    assert!(p.primary.get(Ox::Al2O3) < b.primary.get(Ox::Al2O3));
    assert!(matches!(p.tas(), Tas::Basalt | Tas::BasalticAndesite));
}

#[test]
fn an_arc_parcel_keeps_every_atom_and_the_slab_water() {
    let (w, flux) = nicaragua_wedge();
    let mass_g = 5.0e6;
    let pc = arc_parcel(1350.0, flux, &dmm(), &w, mass_g);
    assert!(pc.arc.melts());
    // source + slab water = melt + residue, element by element, exactly.
    for k in 0..pc.source.el.len() {
        assert_eq!(pc.source.el[k] + pc.water.el[k], pc.melt.el[k] + pc.residue.el[k], "element {k}");
        assert!(pc.melt.el[k] >= 0 && pc.residue.el[k] >= 0, "element {k}");
    }
    // The water is whole H2O: 2 H per O of it.
    assert_eq!(pc.water.el[El::H as usize], 2 * pc.water.el[El::O as usize]);
    // The melt holds the water the arc says it does, in whole moles, to the
    // rounding of the moles.
    let melt_g = mass_g * pc.arc.f;
    let h_mol = pc.melt.el[El::H as usize] as f64 / 2.0;
    let want = melt_g * pc.arc.h2o_wt / 100.0 / Ox::H2O.molar_mass();
    println!("\nparcel {mass_g} g: melt {melt_g:.0} g, H2O {h_mol:.0} mol (want {want:.0}), slab water {} mol", pc.water.el[El::O as usize]);
    assert!(near(h_mol, want, 1.0));
    // The slab's water is bulk_water x mass: x_bulk x 5e6 g / 18.015.
    let w_mol = pc.arc.x_bulk * mass_g / Ox::H2O.molar_mass();
    assert!(near(pc.water.el[El::O as usize] as f64, w_mol, 1.0));
    // The melt, read back as oxides, is the arc's primary melt (to rounding).
    assert!(pc.melt.el[El::Si as usize] > 0 && pc.melt.el[El::Mg as usize] > 0);
    // No melt: the parcel is the mantle plus the water.
    let cold = arc_parcel(1000.0, 0.0, &dmm(), &w, mass_g);
    assert!(cold.melt.is_empty() && cold.water.is_empty());
    for k in 0..cold.source.el.len() {
        assert_eq!(cold.source.el[k], cold.residue.el[k]);
    }
}

// ---------------------------------------------------------------------------
// Trace elements through the arc (11-26)
// ---------------------------------------------------------------------------

mod traces {
    use super::*;
    use crate::world::chem::phase::atomic_weight;
    use crate::world::chem::{primary, quench, ridge};
    use crate::world::cosmos::{Cosmos, Disc};
    use crate::world::matter::{ELS, N_MAJOR};

    /// McDonough & Sun 1995 primitive mantle, ppm by weight (as `mantle__tests`).
    const MS95_PPM: [(El, f64); 12] = [
        (El::Li, 1.6),
        (El::Be, 0.068),
        (El::B, 0.3),
        (El::F, 25.0),
        (El::Co, 105.0),
        (El::Cu, 30.0),
        (El::Zn, 55.0),
        (El::Zr, 10.5),
        (El::Ag, 0.008),
        (El::Sn, 0.13),
        (El::Au, 0.001),
        (El::Pb, 0.150),
    ];

    fn pm() -> Oxides {
        Oxides::from_pairs(&[
            (Ox::SiO2, 45.0),
            (Ox::TiO2, 0.201),
            (Ox::Al2O3, 4.45),
            (Ox::Cr2O3, 0.384),
            (Ox::FeO, 8.05),
            (Ox::MnO, 0.135),
            (Ox::MgO, 37.8),
            (Ox::CaO, 3.55),
            (Ox::Na2O, 0.36),
            (Ox::K2O, 0.029),
        ])
    }

    /// Schmidt & Jagoutz 2017 Table 2 (arc-basalts.md; journal p. 2825): Zr, Pb and Cr
    /// (ppm) of the twelve primitive arc melt types, in `SJ`'s order. Pb and the fluid-mobile
    /// elements are the slab's in large part (their Pbc, Src rows), and the wedge's mantle
    /// alone is a lower bound for them.
    const SJ_ZR: [f64; 12] = [57.0, 152.0, 127.0, 137.0, 135.0, 165.0, 49.0, 40.0, 25.0, 155.0, 159.0, 454.0];
    const SJ_PB: [f64; 12] = [0.8, 5.7, 4.2, 11.6, 9.6, 4.3, 4.6, 0.9, 0.9, 6.1, 8.2, 23.0];
    const SJ_CR: [f64; 12] = [279.0, 328.0, 385.0, 452.0, 378.0, 335.0, 687.0, 658.0, 781.0, 853.0, 622.0, 412.0];

    /// The wedge's mantle: what a ridge leaves of the primitive mantle (its oxides
    /// and its traces), 1e15 g.
    fn depleted_wedge() -> (Oxides, Vec<(El, f64)>) {
        let rp = ridge::parcel_traced(1350.0, ridge::H2O_MOR_PPM, &pm(), &MS95_PPM, 1.0e15, &ridge::Settings::default());
        let ox = quench::glass_oxides(&rp.residue).anhydrous();
        let ppm = primary::trace_ppm_of(&rp.residue.el, quench::glass_mass_g(&rp.residue));
        (ox, ppm)
    }

    fn melt_ppm(pc: &ArcParcel, e: El) -> f64 {
        // The trace moles are counted on the dry melt (the oxides' basis).
        let dry_g = 5.0e12 * pc.arc.f * (100.0 - pc.arc.h2o_wt) / 100.0;
        pc.melt.el[e as usize] as f64 * atomic_weight(e).unwrap() / dry_g * 1.0e6
    }

    #[test]
    fn a_traced_arc_parcel_keeps_every_atom_and_changes_no_oxide() {
        let (w, flux) = nicaragua_wedge();
        let mass_g = 5.0e12;
        for (src, ppm) in [(dmm(), MS95_PPM.to_vec()), depleted_wedge()] {
            let base = arc_parcel(1350.0, flux, &src, &w, mass_g);
            let tr = arc_parcel_traced(1350.0, flux, &src, &ppm, &w, mass_g);
            assert!(tr.arc.melts());
            // The empty trace source is the old parcel, exactly.
            assert_eq!(arc_parcel_traced(1350.0, flux, &src, &[], &w, mass_g), base);
            assert_eq!(tr.arc, base.arc);
            for k in 0..N_MAJOR {
                assert_eq!(tr.source.el[k], base.source.el[k], "source {k}");
                assert_eq!(tr.melt.el[k], base.melt.el[k], "melt {k}");
                assert_eq!(tr.residue.el[k], base.residue.el[k], "residue {k}");
            }
            // Book: source + slab water = melt + residue, every element, traces too.
            for k in 0..tr.source.el.len() {
                assert_eq!(tr.source.el[k] + tr.water.el[k], tr.melt.el[k] + tr.residue.el[k], "element {k}");
                assert!(tr.melt.el[k] >= 0 && tr.residue.el[k] >= 0, "element {k}");
            }
            // A ridge strips the elements no residue mineral holds (F, Zr, Ag, Sn: no sourced
            // D in the spinel-field olivine, pyroxenes and spinel) from its residue
            // entirely, so a depleted wedge has none to melt (printed below); every trace
            // the wedge holds, its melt takes some of, never more.
            for e in ELS[N_MAJOR..].iter() {
                let k = *e as usize;
                assert!(tr.melt.el[k] <= tr.source.el[k], "{e:?}");
                assert!(tr.source.el[k] == 0 || tr.melt.el[k] > 0, "{e:?} is in the wedge and not in its melt");
            }
            // The slab fluid adds none: nothing of a trace is in the water.
            assert!(!SLAB_FLUID_ADDS_TRACES);
            for e in ELS[N_MAJOR..].iter() {
                assert_eq!(tr.water.el[*e as usize], 0);
            }
        }
        // A mantle that does not melt keeps every trace.
        let cold = arc_parcel_traced(1000.0, 0.0, &dmm(), &MS95_PPM, &w, 5.0e6);
        assert!(cold.melt.is_empty() && cold.residue == cold.source);
        assert!(cold.source.el[El::Zn as usize] > 0);
    }

    #[test]
    fn a_pooled_arc_takes_the_traces_along_its_path() {
        let (w, flux) = nicaragua_wedge();
        let mut wp = w.clone();
        wp.extraction = Extraction::Pooled;
        let mass_g = 5.0e12;
        let (src, ppm) = depleted_wedge();
        let (b, p) = (arc_parcel_traced(1350.0, flux, &src, &ppm, &w, mass_g), arc_parcel_traced(1350.0, flux, &src, &ppm, &wp, mass_g));
        assert!(b.arc.melts() && p.arc.melts());
        for k in 0..p.source.el.len() {
            assert_eq!(p.source.el[k] + p.water.el[k], p.melt.el[k] + p.residue.el[k]);
        }
        println!("batch / pooled arc melt (ppm): F {:.3} / {:.3}", b.arc.f, p.arc.f);
        for e in [El::Li, El::Be, El::Co, El::Zn, El::Zr, El::Pb] {
            println!("  {:>2} {:>9.4} / {:>9.4}", e.sign(), melt_ppm(&b, e), melt_ppm(&p, e));
        }
        // Pooling takes in the deep garnet-field melts as well: more of the garnet-held Li and
        // Zn (a smaller D there, Li 0.01-0.5) and the same of what no residue holds.
        for e in [El::Li, El::Be, El::Co, El::Zn, El::Pb] {
            assert!(melt_ppm(&p, e) > 0.0 && melt_ppm(&b, e) > 0.0, "{e:?}");
        }
    }

    #[test]
    fn the_traces_of_an_arc_melt_beside_schmidt_and_jagoutz_and_the_slab_flag() {
        let (w, flux) = nicaragua_wedge();
        let mass_g = 5.0e12;
        // The wedge a ridge has depleted, and the undepleted primitive mantle beside it.
        let (dep_ox, dep_ppm) = depleted_wedge();
        println!("slab fluid adds traces: {SLAB_FLUID_ADDS_TRACES} (no slab trace content, no fluid/rock D: B, Li, Pb, Cu, Cl, F, Au, Sn are lower bounds)");
        let mut rows = Vec::new();
        for (name, ox, ppm) in [("depleted wedge", dep_ox, dep_ppm.clone()), ("primitive mantle", pm(), MS95_PPM.to_vec())] {
            let pc = arc_parcel_traced(1350.0, flux, &ox, &ppm, &w, mass_g);
            println!("{name}: F {:.3} at {:.2} GPa {:.0} C, H2O {:.2} wt%", pc.arc.f, pc.arc.p_gpa, pc.arc.t_melt_c, pc.arc.h2o_wt);
            println!("   el   source   melt   (ppm)");
            for e in ELS[N_MAJOR..].iter() {
                let src_ppm = pc.source.el[*e as usize] as f64 * atomic_weight(*e).unwrap() / mass_g * 1.0e6;
                println!("   {:>2} {:>9.4} {:>9.4}", e.sign(), src_ppm, melt_ppm(&pc, *e));
            }
            rows.push((name, pc));
        }
        // Schmidt & Jagoutz's tholeiitic basalts (Cascades, Palau) and the calc-alkaline ones: the
        // wedge's own Zr and the oxides' Cr, with the Pb the slab brings missing.
        let pc = &rows[1].1;
        let zr = melt_ppm(pc, El::Zr);
        let ox_cr = {
            // Cr from the primary oxides, as the melt's moles say.
            let k = El::Cr as usize;
            pc.melt.el[k] as f64 * atomic_weight(El::Cr).unwrap() / (mass_g * pc.arc.f * (100.0 - pc.arc.h2o_wt) / 100.0) * 1.0e6
        };
        let pb = melt_ppm(pc, El::Pb);
        println!("primitive-mantle wedge vs S&J 2017 Table 2: Zr {:.0} (types {:.0}-{:.0}), Cr {:.0} ({:.0}-{:.0}), Pb {:.2} ({:.1}-{:.1})", zr, SJ_ZR.iter().cloned().fold(f64::INFINITY, f64::min), SJ_ZR.iter().cloned().fold(0.0, f64::max), ox_cr, SJ_CR.iter().cloned().fold(f64::INFINITY, f64::min), SJ_CR.iter().cloned().fold(0.0, f64::max), pb, SJ_PB.iter().cloned().fold(f64::INFINITY, f64::min), SJ_PB.iter().cloned().fold(0.0, f64::max));
        let _ = primary::N_TR;
    }
    #[test]
    fn seed_22_arc_melt_traces_are_printed_with_the_wedge_the_ridge_left() {
        use crate::world::chem::mantle;
        let c = Cosmos::of_with(22, Disc::Sossi2022);
        let b = &c.bodies[c.home.index];
        let (ox, ppm) = (mantle::silicate_oxides(b), mantle::silicate_trace_source(b));
        let tp = ridge::ambient_t_p_c(c.home.heat as f64);
        let rs = ridge::Settings::default().on_gravity(c.home.gravity as f64);
        let rp = ridge::parcel_traced(tp, ridge::H2O_MOR_PPM, &ox, &ppm, 1.0e18, &rs);
        let wedge_ox = quench::glass_oxides(&rp.residue).anhydrous();
        let wedge_ppm = primary::trace_ppm_of(&rp.residue.el, quench::glass_mass_g(&rp.residue));
        let (w, flux) = nicaragua_wedge();
        let mass_g = 1.0e18;
        // The wedge the ridge left; if it does not melt, the fresh mantle (as crust v1's seed does).
        let mut pc = arc_parcel_traced(tp, flux, &wedge_ox, &wedge_ppm, &w, mass_g);
        let mut which = "the ridge's residue";
        let mut src_ppm = wedge_ppm.clone();
        if !pc.arc.melts() {
            pc = arc_parcel_traced(tp, flux, &ox, &ppm, &w, mass_g);
            which = "the fresh mantle";
            src_ppm = ppm.clone();
        }
        assert!(pc.arc.melts());
        let dry_g = mass_g * pc.arc.f * (100.0 - pc.arc.h2o_wt) / 100.0;
        println!("seed 22 arc (T_P {tp:.0} C, wedge = {which}): F {:.3} at {:.2} GPa {:.0} C, H2O {:.2} wt%; traces (ppm), the slab adds none:", pc.arc.f, pc.arc.p_gpa, pc.arc.t_melt_c, pc.arc.h2o_wt);
        println!("   el   wedge     melt   (fresh mantle melt for scale)");
        let fresh = arc_parcel_traced(tp, flux, &ox, &ppm, &w, mass_g);
        let fresh_g = mass_g * fresh.arc.f * (100.0 - fresh.arc.h2o_wt) / 100.0;
        for (e, c0) in src_ppm.iter() {
            let m = pc.melt.el[*e as usize] as f64 * atomic_weight(*e).unwrap() / dry_g * 1.0e6;
            let f = fresh.melt.el[*e as usize] as f64 * atomic_weight(*e).unwrap() / fresh_g * 1.0e6;
            println!("   {:>2} {:>8.4} {:>9.4}   ({:.4})", e.sign(), c0, m, f);
            assert!(pc.melt.el[*e as usize] <= pc.source.el[*e as usize]);
        }
        // Schmidt & Jagoutz's Zr and Cr beside the fresh-mantle melt's (the wedge's own, the slab brings Pb and the rest).
        let zr = fresh.melt.el[El::Zr as usize] as f64 * atomic_weight(El::Zr).unwrap() / fresh_g * 1.0e6;
        println!("fresh mantle: Zr {zr:.0} ppm (S&J 25-454; tholeiitic basalts 40-57); Cr {:.0} ppm (oxides; S&J 279-853)", fresh.melt.el[El::Cr as usize] as f64 * atomic_weight(El::Cr).unwrap() / fresh_g * 1.0e6);
        assert!(zr > 25.0 && zr < 454.0, "Zr {zr}");
        let _ = (SJ_ZR, SJ_PB, SJ_CR);
    }

}

// ---------------------------------------------------------------------------
// The wedge's sulphide (11-26)
// ---------------------------------------------------------------------------
// Smythe, Wood & Kiseeva 2017 (SCSS), Kiseeva et al. 2017 (the sulphide/silicate D's), Salters &
// Stracke 2004 Table 6 (the depleted mantle and its 119 ppm S); Zhao et al. 2022 (sulphide-dmm.md
// 6b): primary arc melts of 2000-3000 ppm S would need all the sulphide exhausted and F < 7% from a
// 200 ppm mantle, which they reject; at the median arc F of 15% a source of at least 300-450 ppm.

mod sulphide {
    use super::*;
    use crate::world::chem::phase::atomic_weight;
    use crate::world::chem::{primary, quench, ridge};
    use crate::world::cosmos::{Cosmos, Disc};
    use crate::world::matter::N_MAJOR;

    /// Salters & Stracke 2004 Table 6 depleted mantle, ppm (Li Be B F Co Cu Zn Zr Ag Sn Au Pb) and its S.
    const DMM_PPM: [(El, f64); 12] = [
        (El::Li, 0.70),
        (El::Be, 0.025),
        (El::B, 0.060),
        (El::F, 11.0),
        (El::Co, 106.0),
        (El::Cu, 30.0),
        (El::Zn, 56.0),
        (El::Zr, 7.94),
        (El::Ag, 0.006),
        (El::Sn, 0.10),
        (El::Au, 0.001),
        (El::Pb, 0.0232),
    ];

    fn with_s(s: f64) -> Vec<(El, f64)> {
        let mut v = DMM_PPM.to_vec();
        v.push((El::S, s));
        v
    }

    fn dry_melt_g(pc: &ArcParcel, mass_g: f64) -> f64 {
        mass_g * pc.arc.f * (100.0 - pc.arc.h2o_wt) / 100.0
    }

    fn ppm(pc: &ArcParcel, e: El, mass_g: f64) -> f64 {
        pc.melt.el[e as usize] as f64 * atomic_weight(e).unwrap() / dry_melt_g(pc, mass_g) * 1.0e6
    }

    #[test]
    fn an_arc_melt_dissolves_the_wedges_sulphur_and_holds_back_its_chalcophiles() {
        let (w, flux) = nicaragua_wedge();
        let mut wp = w.clone();
        wp.extraction = Extraction::Pooled;
        let mass_g = 5.0e12;
        for (name, wedge) in [("batch", &w), ("pooled", &wp)] {
            let a = arc_parcel_traced(1350.0, flux, &dmm(), &DMM_PPM, wedge, mass_g);
            let b = arc_parcel_traced(1350.0, flux, &dmm(), &with_s(119.0), wedge, mass_g);
            assert!(b.arc.melts() && a.sulphide.is_none());
            assert_eq!(a.arc, b.arc);
            // The book closes in every element with S in it; the traces and oxides are the sulphur-free parcel's, S apart.
            for k in 0..b.source.el.len() {
                assert_eq!(b.source.el[k] + b.water.el[k], b.melt.el[k] + b.residue.el[k], "element {k}");
                assert!(b.melt.el[k] >= 0 && b.residue.el[k] >= 0);
            }
            for k in 0..N_MAJOR {
                if k == El::S as usize {
                    continue;
                }
                assert_eq!((a.source.el[k], a.melt.el[k]), (b.source.el[k], b.melt.el[k]), "element {k}");
            }
            let run = b.sulphide.expect("sulphide on");
            let k = El::S as usize;
            println!("{name} arc (F {:.3}, {:.2} GPa, {:.0} C): S exhausted at F {:?}, SCSS {:.0} ppm; melt S {:.0} ppm ({} of {} mol of the wedge's S)", b.arc.f, b.arc.p_gpa, b.arc.t_melt_c, run.f_exhausted, run.scss_first_ppm, ppm(&b, El::S, mass_g), b.melt.el[k], b.source.el[k]);
            assert!(b.source.el[k] > 0 && b.melt.el[k] > 0 && b.melt.el[k] <= b.source.el[k]);
            // The arc's F melts 119 ppm out: the sulphide is exhausted and the melt holds all the wedge's S, less the
            // share the arc's dry-basis convention leaves (the traces are counted on the DRY melt's mass, as the oxides
            // are, so an element that no mineral holds goes 1 - H2O/100 into the melt: the same as every trace here).
            assert!(run.f_exhausted.is_some() && run.f_exhausted.unwrap() < b.arc.f);
            let share = b.melt.el[k] as f64 / b.source.el[k] as f64;
            assert!((share - (1.0 - b.arc.h2o_wt / 100.0)).abs() < 0.01, "{} of {} ({share:.4}, water {:.2} wt%)", b.melt.el[k], b.source.el[k], b.arc.h2o_wt);
            // Not above its SCSS while sulphide is there, and not above what the source holds either way.
            assert!(ppm(&b, El::S, mass_g) <= run.scss_first_ppm * 1.01 || run.f_exhausted.is_some());
            // The sulphide is gone by the arc's F: a BATCH melt has nothing left to hold its chalcophiles
            // (the silicates' own D's again, the same moles); a POOLED one took its early increments
            // while it was there. The rest are the same either way.
            for e in [El::Cu, El::Ag, El::Au] {
                let (x, y) = (b.melt.el[e as usize], a.melt.el[e as usize]);
                if name == "batch" {
                    assert_eq!(x, y, "{name} {e:?}");
                } else if e == El::Cu {
                    // (Ag and Au that no silicate holds are all in a pooled melt of this F either way.)
                    assert!(x < y, "{name} {e:?}: {x} vs {y}");
                } else {
                    assert!(x <= y, "{name} {e:?}: {x} vs {y}");
                }
            }
            for e in [El::Li, El::Be, El::B, El::F, El::Zr, El::Sn] {
                assert_eq!(b.melt.el[e as usize], a.melt.el[e as usize], "{name} {e:?}");
            }
            println!("   Cu {:.1} -> {:.1}, Ag {:.4} -> {:.4}, Au {:.5} -> {:.5} ppm (sulphide-free -> with 119 ppm S)", ppm(&a, El::Cu, mass_g), ppm(&b, El::Cu, mass_g), ppm(&a, El::Ag, mass_g), ppm(&b, El::Ag, mass_g), ppm(&a, El::Au, mass_g), ppm(&b, El::Au, mass_g));
            // A wedge with more S than the arc's F melts out (400 ppm, a sulphide-rich one: Zhao et al. want 300-450 ppm
            // for arc melts of 2000-3000 ppm S) keeps its sulphide, and the chalcophiles are held back in both extractions.
            let r = arc_parcel_traced(1350.0, flux, &dmm(), &with_s(400.0), wedge, mass_g);
            assert!(r.sulphide.unwrap().f_exhausted.is_none());
            for e in [El::Cu, El::Ag, El::Au] {
                assert!(ppm(&r, e, mass_g) < ppm(&a, e, mass_g), "{name} {e:?} with 400 ppm S: {} vs {}", ppm(&r, e, mass_g), ppm(&a, e, mass_g));
            }
            println!("   with 400 ppm S (sulphide kept): Cu {:.1}, Ag {:.4}, Au {:.5} ppm; melt S {:.0} ppm", ppm(&r, El::Cu, mass_g), ppm(&r, El::Ag, mass_g), ppm(&r, El::Au, mass_g), ppm(&r, El::S, mass_g));
        }
        // More S than the arc melts out (3000 ppm): the sulphide survives (no exhaustion) and S in the melt is the SCSS.
        let big = arc_parcel_traced(1350.0, flux, &dmm(), &with_s(3000.0), &w, mass_g);
        let run = big.sulphide.unwrap();
        assert!(run.f_exhausted.is_none() && run.s_residue_ppm > 0.0);
        assert!((ppm(&big, El::S, mass_g) / run.scss_first_ppm - 1.0).abs() < 0.01, "{} vs {}", ppm(&big, El::S, mass_g), run.scss_first_ppm);
        // Zhao et al.: 2000-3000 ppm S primary arc melts need a source of at least 300-450 ppm at F 15%: what
        // 119 ppm gives, printed.
        let a119 = arc_parcel_traced(1350.0, flux, &dmm(), &with_s(119.0), &w, mass_g);
        println!("arc melt S from a 119 ppm wedge {:.0} ppm; from a 3000 ppm one {:.0} ppm (Zhao et al.: observed primary arc melts 2000-3000 ppm; SCSS here {:.0})", ppm(&a119, El::S, mass_g), ppm(&big, El::S, mass_g), run.scss_first_ppm);
        // A mantle that does not melt keeps its S.
        let cold = arc_parcel_traced(1000.0, 0.0, &dmm(), &with_s(119.0), &w, 5.0e6);
        assert!(cold.melt.is_empty() && cold.residue == cold.source && cold.source.el[El::S as usize] > 0 && cold.sulphide.is_none());
        // An S of 0 is no S.
        assert_eq!(arc_parcel_traced(1350.0, flux, &dmm(), &with_s(0.0), &w, mass_g), arc_parcel_traced(1350.0, flux, &dmm(), &DMM_PPM, &w, mass_g));
    }

    #[test]
    fn seed_22_arc_melt_cu_ag_au_and_s_before_and_after_the_sulphide() {
        let c = Cosmos::of_with(22, Disc::Sossi2022);
        let b = &c.bodies[c.home.index];
        let (ox, ppm_src) = (crate::world::chem::mantle::silicate_oxides(b), crate::world::chem::mantle::silicate_trace_source(b));
        let s_ppm = ox.get(Ox::S) * 1.0e4;
        let tp = ridge::ambient_t_p_c(c.home.heat as f64);
        let rs = ridge::Settings::default().on_gravity(c.home.gravity as f64);
        let mut src_s = ppm_src.clone();
        src_s.push((El::S, s_ppm));
        let mass_g = 1.0e18;
        // The ridge's residue as the wedge, with its S now (what the ridge's sulphide left).
        let rp = ridge::parcel_traced(tp, ridge::H2O_MOR_PPM, &ox, &src_s, mass_g, &rs);
        assert!(rp.closes());
        let res_g = quench::glass_mass_g(&rp.residue);
        let wedge_ox = quench::glass_oxides(&rp.residue).anhydrous();
        let wedge_ppm = primary::trace_ppm_of(&rp.residue.el, res_g);
        let wedge_s = primary::s_ppm_of(&rp.residue.el, res_g);
        let mut wedge_with_s = wedge_ppm.clone();
        wedge_with_s.push((El::S, wedge_s));
        let (w, flux) = nicaragua_wedge();
        println!("seed 22: mantle S {s_ppm:.0} ppm; the ridge's residue holds {wedge_s:.0} ppm of it (the ridge's sulphide exhausted at F {:?})", rp.sulphide.and_then(|s| s.f_exhausted));
        for (which, ox_w, base, withs) in [("the ridge's residue as the wedge", wedge_ox, wedge_ppm, wedge_with_s), ("the fresh mantle as the wedge", ox, ppm_src, src_s)] {
            let before = arc_parcel_traced(tp, flux, &ox_w, &base, &w, mass_g);
            let after = arc_parcel_traced(tp, flux, &ox_w, &withs, &w, mass_g);
            if !before.arc.melts() {
                println!("  {which}: does not melt");
                continue;
            }
            for k in 0..after.source.el.len() {
                assert_eq!(after.source.el[k] + after.water.el[k], after.melt.el[k] + after.residue.el[k], "{which}: element {k}");
            }
            let run = after.sulphide.unwrap();
            println!("  {which}: F {:.3} at {:.2} GPa {:.0} C; sulphide {:?}, SCSS {:.0} ppm", after.arc.f, after.arc.p_gpa, after.arc.t_melt_c, run.f_exhausted.map_or("not exhausted".to_string(), |f| format!("exhausted at F {f:.3}")), run.scss_first_ppm);
            println!("     el   before    after  (melt ppm)");
            for e in [El::Cu, El::Ag, El::Au] {
                println!("     {:>2} {:>9.4} {:>9.4}", e.sign(), ppm(&before, e, mass_g), ppm(&after, e, mass_g));
                assert!(ppm(&after, e, mass_g) <= ppm(&before, e, mass_g), "{which} {e:?}");
            }
            println!("     S  {:>9} {:>9.1}   (melt S moles {}, the wedge's {})", "-", ppm(&after, El::S, mass_g), after.melt.el[El::S as usize], after.source.el[El::S as usize]);
            assert_eq!(before.melt.el[El::S as usize], 0);
        }
    }
    #[test]
    fn the_arc_melts_own_sulphur_is_what_the_crust_degasses() {
        use crate::world::chem::crust::{differentiate_melt, MeltPath, Volatiles};
        // The wedge's 400 ppm S (a sulphide-bearing wedge: 119 ppm gives 690 ppm in the melt, 400 ppm gives its SCSS) in
        // the melt's own El::S; crust.rs adds `ARC_S_PPM` on top by default, so it is set to 0 here to read
        // the melt's own S alone: it is in the input book and it leaves in the gases (the crust path has no S
        // solubility law: it follows the liquid and leaves at the freeze, crust.rs doc).
        let (w, flux) = nicaragua_wedge();
        let pc = arc_parcel_traced(1350.0, flux, &dmm(), &with_s(400.0), &w, 1.0e12);
        let k = El::S as usize;
        assert!(pc.melt.el[k] > 0);
        let mut path = MeltPath::default();
        path.volatiles = Volatiles { co2_ppm: path.volatiles.co2_ppm, s_ppm: 0.0 };
        let d = differentiate_melt(&pc, &path).expect("the arc melt differentiates");
        println!("arc melt S {} mol -> input S {} mol, gases S {} mol, crust S {} mol", pc.melt.el[k], d.input.el[k], d.gases.s_mol, d.crust.el[k]);
        assert_eq!(d.input.el[k], pc.melt.el[k]);
        assert!(d.gases.s_mol > 0 && d.gases.s_mol <= d.input.el[k]);
        assert_eq!(d.gases.s_mol + d.crust.el[k] + d.cumulates_foundered.el[k] + d.cumulates_kept.el[k], d.input.el[k], "every S mole is in the gas, the crust or the cumulates");
    }
}
