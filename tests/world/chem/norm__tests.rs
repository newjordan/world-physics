use super::*;
use crate::world::chem::layer::Book;
use crate::world::chem::oxide::OXES;
use crate::world::chem::phase::molar_mass;

// ---------------------------------------------------------------------------
// The benchmark: Murata and Richter 1966 (USGS Professional Paper 537-A, Table 1
// p. A5 and Table 3 p. A14) printed a norm beside every analysis. Analyses are
// copied from source notes: hawaii-tholeiite.md (typed from the page images
// and checked against the printed subtotals); the norms are read off the page
// image (source notes: raw-D/mr_t1hi-09.png), 2 decimals as printed.
// S-6 and S-23 are not in the table; S-16, S-17 and S-18 have no norm printed.
// ---------------------------------------------------------------------------

/// One analysis with the norm printed beneath it.
struct Sample {
    id: &'static str,
    /// SiO2, Al2O3, Fe2O3, FeO, MgO, CaO, Na2O, K2O, TiO2, P2O5, MnO (wt%).
    ox: [f64; 11],
    /// H2O+ and H2O- together, CO2, Cl, Cr2O3, F (wt%).
    vol: [f64; 5],
    /// Q, Or, Ab, An, Di Wo, Di En, Di Fs, Hy En, Hy Fs, Ol Fo, Ol Fa, Mt, Il, Ap (wt%).
    norm: [f64; 14],
}

const MR: [Sample; 21] = [
    Sample { id: "S-1", ox: [49.91, 12.69, 2.56, 8.86, 8.08, 11.92, 2.13, 0.55, 2.62, 0.25, 0.17], vol: [0.11, 0.01, 0.02, 0.21, 0.04], norm: [1.58, 3.25, 17.75, 23.59, 14.07, 8.83, 4.37, 11.28, 5.59, 0.00, 0.00, 3.71, 4.98, 0.59] },
    Sample { id: "S-2", ox: [50.07, 13.70, 1.39, 10.00, 7.23, 11.55, 2.30, 0.60, 2.75, 0.28, 0.17], vol: [0.02, 0.00, 0.02, 0.00, 0.04], norm: [0.41, 3.54, 19.30, 25.37, 12.48, 6.96, 5.02, 11.04, 7.96, 0.00, 0.00, 2.02, 5.22, 0.66] },
    Sample { id: "S-3", ox: [49.62, 12.82, 2.70, 8.82, 8.85, 11.49, 2.11, 0.50, 2.55, 0.26, 0.18], vol: [0.10, 0.02, 0.01, 0.00, 0.03], norm: [0.75, 2.95, 17.53, 24.20, 12.92, 8.28, 3.79, 13.75, 6.29, 0.00, 0.00, 3.91, 4.84, 0.62] },
    Sample { id: "S-4", ox: [48.99, 11.95, 1.47, 10.08, 11.50, 10.60, 2.05, 0.47, 2.42, 0.23, 0.18], vol: [0.08, 0.02, 0.02, 0.00, 0.03], norm: [0.00, 2.78, 16.95, 22.22, 11.98, 7.60, 3.62, 12.21, 5.82, 6.18, 3.24, 2.13, 4.60, 0.54] },
    Sample { id: "S-5", ox: [46.68, 9.52, 1.57, 10.30, 19.52, 8.26, 1.52, 0.35, 1.80, 0.18, 0.17], vol: [0.01, 0.02, 0.01, 0.00, 0.02], norm: [0.00, 2.07, 12.54, 18.29, 8.94, 6.26, 1.93, 10.68, 3.29, 22.19, 7.53, 2.28, 3.42, 0.43] },
    Sample { id: "S-7", ox: [48.22, 11.56, 1.36, 10.31, 13.67, 9.68, 1.94, 0.45, 2.27, 0.23, 0.18], vol: [0.08, 0.02, 0.01, 0.00, 0.03], norm: [0.00, 2.66, 16.09, 21.67, 10.31, 6.74, 2.85, 11.69, 4.94, 10.94, 5.10, 1.97, 4.31, 0.54] },
    Sample { id: "S-8", ox: [49.12, 12.42, 1.30, 10.17, 10.45, 10.57, 2.09, 0.54, 2.53, 0.25, 0.18], vol: [0.10, 0.01, 0.01, 0.21, 0.04], norm: [0.00, 3.19, 17.48, 23.02, 11.51, 7.12, 3.71, 12.67, 6.61, 4.36, 2.51, 1.88, 4.81, 0.59] },
    Sample { id: "S-9", ox: [48.41, 11.62, 1.36, 10.29, 13.34, 9.77, 1.94, 0.47, 2.30, 0.23, 0.17], vol: [0.04, 0.01, 0.02, 0.00, 0.03], norm: [0.00, 2.78, 16.14, 21.75, 10.46, 6.81, 2.93, 12.14, 5.22, 9.99, 4.74, 1.97, 4.37, 0.54] },
    Sample { id: "S-10", ox: [48.55, 12.09, 1.40, 10.44, 11.61, 10.40, 2.03, 0.48, 2.40, 0.24, 0.18], vol: [0.06, 0.18, 0.02, 0.00, 0.03], norm: [0.00, 2.84, 14.88, 23.68, 10.94, 6.86, 3.41, 14.20, 7.07, 5.50, 3.02, 2.03, 4.56, 0.57] },
    Sample { id: "S-11", ox: [47.98, 11.39, 1.43, 10.26, 14.08, 9.58, 1.89, 0.45, 2.30, 0.23, 0.17], vol: [0.03, 0.00, 0.01, 0.00, 0.03], norm: [0.00, 2.66, 15.91, 21.31, 10.25, 6.78, 2.74, 11.38, 4.60, 11.84, 5.28, 2.07, 4.37, 0.54] },
    Sample { id: "S-12", ox: [49.56, 13.33, 2.30, 9.23, 8.22, 11.16, 2.22, 0.55, 2.77, 0.27, 0.17], vol: [0.07, 0.01, 0.02, 0.00, 0.03], norm: [0.65, 3.25, 18.51, 24.93, 11.91, 7.35, 3.87, 13.12, 6.92, 0.00, 0.00, 3.33, 5.26, 0.64] },
    Sample { id: "S-13", ox: [49.42, 13.22, 1.75, 9.72, 8.92, 11.05, 2.20, 0.54, 2.68, 0.26, 0.18], vol: [0.02, 0.05, 0.02, 0.00, 0.03], norm: [0.00, 3.19, 17.86, 25.00, 11.68, 7.10, 3.94, 13.57, 7.52, 1.07, 0.66, 2.54, 5.09, 0.62] },
    Sample { id: "S-14", ox: [49.45, 13.30, 4.25, 7.52, 8.55, 11.03, 2.19, 0.53, 2.62, 0.26, 0.17], vol: [0.00, 0.01, 0.02, 0.00, 0.03], norm: [2.45, 3.13, 18.25, 25.04, 11.62, 8.20, 2.42, 13.08, 3.86, 0.00, 0.00, 6.16, 4.98, 0.62] },
    Sample { id: "S-15", ox: [46.82, 9.82, 1.37, 10.53, 18.87, 8.31, 1.57, 0.36, 1.86, 0.19, 0.17], vol: [0.00, 0.02, 0.01, 0.00, 0.02], norm: [0.00, 2.13, 12.97, 18.85, 8.78, 6.07, 2.00, 10.71, 3.52, 21.16, 7.67, 1.99, 3.53, 0.45] },
    Sample { id: "S-19", ox: [47.34, 10.47, 1.69, 10.08, 16.59, 8.92, 1.69, 0.41, 2.15, 0.21, 0.17], vol: [0.03, 0.01, 0.02, 0.00, 0.02], norm: [0.00, 2.42, 14.03, 19.92, 9.55, 6.57, 2.21, 12.26, 4.12, 15.75, 5.83, 2.45, 4.08, 0.50] },
    Sample { id: "S-20", ox: [47.74, 10.98, 1.40, 10.35, 15.40, 9.24, 1.82, 0.50, 2.16, 0.21, 0.18], vol: [0.03, 0.01, 0.01, 0.00, 0.03], norm: [0.00, 2.95, 15.20, 20.42, 9.97, 6.68, 2.55, 10.44, 3.98, 14.87, 6.25, 2.03, 4.10, 0.50] },
    Sample { id: "S-21", ox: [46.74, 9.70, 1.36, 10.44, 19.25, 8.16, 1.55, 0.41, 1.92, 0.19, 0.18], vol: [0.01, 0.00, 0.01, 0.00, 0.02], norm: [0.00, 2.42, 13.03, 18.34, 8.69, 6.05, 1.92, 10.11, 3.21, 22.27, 7.79, 1.97, 3.65, 0.45] },
    Sample { id: "S-22", ox: [47.02, 9.86, 1.24, 10.53, 18.26, 8.46, 1.61, 0.40, 2.03, 0.20, 0.18], vol: [0.07, 0.01, 0.02, 0.00, 0.02], norm: [0.00, 2.36, 13.35, 18.64, 9.16, 6.30, 2.12, 10.86, 3.65, 19.83, 7.35, 1.80, 3.86, 0.47] },
    Sample { id: "S-24", ox: [46.99, 10.06, 1.80, 10.04, 18.25, 8.43, 1.61, 0.38, 1.96, 0.20, 0.17], vol: [0.01, 0.00, 0.01, 0.00, 0.02], norm: [0.00, 2.25, 13.54, 19.14, 8.89, 6.22, 1.92, 11.59, 3.58, 19.36, 6.59, 2.61, 3.72, 0.47] },
    Sample { id: "S-25", ox: [49.44, 13.13, 2.34, 9.27, 8.85, 10.97, 2.18, 0.53, 2.67, 0.26, 0.18], vol: [0.08, 0.01, 0.02, 0.00, 0.03], norm: [0.06, 3.13, 18.17, 24.62, 11.67, 7.31, 3.65, 14.72, 7.36, 0.00, 0.00, 3.39, 5.07, 0.62] },
    // Table 3, column 7: the average of six analyses of a low-magnesia summit lava (PP 537-A p. A14), norm printed beside the table.
    Sample { id: "T3-7", ox: [50.10, 13.78, 1.89, 9.46, 7.34, 11.46, 2.25, 0.57, 2.71, 0.27, 0.17], vol: [0.05, 0.02, 0.02, 0.00, 0.04], norm: [1.20, 3.34, 18.86, 25.85, 12.18, 7.10, 4.49, 11.20, 7.26, 0.00, 0.00, 2.78, 5.17, 0.67] },
];

const MR_NAMES: [&str; 14] = ["Q", "Or", "Ab", "An", "Di Wo", "Di En", "Di Fs", "Hy En", "Hy Fs", "Ol Fo", "Ol Fa", "Mt", "Il", "Ap"];

/// The atomic weights in force in 1950, the last table before the 1951
/// revision (Coplen and Peiser 1998, IUPAC Technical Report, Pure Appl. Chem.
/// 70:237-257, Table 1; source notes: raw-O/ciaaw_history_AW_1882-1997.pdf;
/// the year of each value's entry in parentheses): H 1.0080 (1940), C 12.010
/// (1938), O 16.000 (1931), Na 22.997 (1925), Mg 24.32 (1909), Al 26.97 (1925),
/// Si 28.06 (1925), P 30.98 (1939), S 32.056 (1947), Cl 35.457 (1925), K 39.096
/// (1934), Ca 40.08 (1931), Ti 47.90 (1927), Cr 52.01 (1925), Mn 54.93 (1909),
/// Fe 55.85 (1940), Ni 58.69 (1925). Fluorine, which `AtomicWeights` has no
/// field for, is 19.00 (1925). judgment: that the 1966 computer program used
/// this table is inferred, not printed in PP 537-A: with CIAAW 2024 weights the
/// silica and magnesia molar masses alone move Hy En and Ol Fo by 0.07, and with
/// this table every printed value is reproduced (`mr_norms_match_the_print`).
const AW_1950: AtomicWeights = AtomicWeights {
    h: 1.0080,
    c: 12.010,
    o: 16.000,
    na: 22.997,
    mg: 24.32,
    al: 26.97,
    si: 28.06,
    p: 30.98,
    s: 32.056,
    cl: 35.457,
    k: 39.096,
    ca: 40.08,
    ti: 47.90,
    cr: 52.01,
    mn: 54.93,
    fe: 55.85,
    ni: 58.69,
};
const F_1950: f64 = 19.00;

/// The analysis as the 1966 norm took it. Conventions that differ from `cipw`
/// (the print carries minerals it does not list: halite, sodium carbonate,
/// fluorite; the evidence is in source notes: cipw.md):
/// - Cl and Cr2O3 are passed on: `cipw` makes halite (W17 rule 3b) and chromite (3e).
/// - CO2 is taken out of Na2O (sodium carbonate, W17 rule 3h, which asks for
///   cancrinite; `cipw` does not make it).
/// - F is taken out of CaO for fluorite, W17 rule 3g as written: CaO equal to
///   half the F beyond 0.33 of the P2O5 amount (`Ox` has no fluorine).
fn mr_input(s: &Sample, w: &AtomicWeights) -> Oxides {
    let m = |o: Ox| w.molar_mass(o);
    let mut o = Oxides::from_pairs(&[
        (Ox::SiO2, s.ox[0]),
        (Ox::Al2O3, s.ox[1]),
        (Ox::Fe2O3, s.ox[2]),
        (Ox::FeO, s.ox[3]),
        (Ox::MgO, s.ox[4]),
        (Ox::CaO, s.ox[5]),
        (Ox::Na2O, s.ox[6]),
        (Ox::K2O, s.ox[7]),
        (Ox::TiO2, s.ox[8]),
        (Ox::P2O5, s.ox[9]),
        (Ox::MnO, s.ox[10]),
        (Ox::Cl, s.vol[2]),
        (Ox::Cr2O3, s.vol[3]),
    ]);
    o.0[Ox::Na2O as usize] -= s.vol[1] / m(Ox::CO2) * m(Ox::Na2O);
    let p = s.ox[9] / m(Ox::P2O5);
    let f = s.vol[4] / F_1950;
    o.0[Ox::CaO as usize] -= 0.5 * (f - 0.33 * p).max(0.0) * m(Ox::CaO);
    o
}

/// Our values in the order of `Sample::norm`. The print's apatite is the
/// fluorapatite of W17 (3(3CaO.P2O5).CaF2, per P2O5 10/3 CaO + P2O5 + (F2 - O)/3);
/// ours is hydroxylapatite (+ H2O/3): scaled by the ratio of the two.
fn mr_ours(n: &Norm, w: &AtomicWeights) -> [f64; 14] {
    let m = |o: Ox| w.molar_mass(o);
    let oh = 10.0 / 3.0 * m(Ox::CaO) + m(Ox::P2O5) + m(Ox::H2O) / 3.0;
    let fl = 10.0 / 3.0 * m(Ox::CaO) + m(Ox::P2O5) + (2.0 * F_1950 - w.o) / 3.0;
    [n.q, n.or, n.ab, n.an, n.di_wo, n.di_en, n.di_fs, n.hy_en, n.hy_fs, n.fo, n.fa, n.mt, n.il, n.ap * fl / oh]
}

fn mr_diffs(w: &AtomicWeights) -> Vec<(&'static str, [f64; 14], [f64; 14])> {
    MR.iter()
        .map(|s| {
            let n = cipw_with(&mr_input(s, w), w);
            (s.id, mr_ours(&n, w), s.norm)
        })
        .collect()
}

/// The printed value is the true one rounded to 0.01, so ours must lie within
/// 0.005 of it; the 5e-5 relative slack is for constants the 1966 program
/// rounded that are not on record (the worst excess over 0.005 seen is 0.0004
/// on 13.57 wt%, 3e-5 of the value).
fn print_tol(v: f64) -> f64 {
    0.005 + 5e-5 * v.abs()
}

#[test]
fn mr_norms_match_the_print() {
    let mut worst = (0.0f64, "", "");
    for (id, ours, printed) in mr_diffs(&AW_1950).into_iter().filter(|r| r.0 != "T3-7") {
        for i in 0..14 {
            let d = (ours[i] - printed[i]).abs();
            assert!(
                d <= print_tol(printed[i]),
                "{id} {}: ours {:.4}, printed {:.2} (off {:.4}, allowed {:.4})",
                MR_NAMES[i],
                ours[i],
                printed[i],
                d,
                print_tol(printed[i])
            );
            if d > worst.0 {
                worst = (d, id, MR_NAMES[i]);
            }
        }
    }
    println!("20 analyses x 14 printed minerals: worst difference {:.4} ({} {})", worst.0, worst.1, worst.2);
}

#[test]
fn mr_norms_with_modern_weights_differ_by_the_weight_table_only() {
    // Same rules, same conventions, CIAAW 2024 atomic weights: the differences
    // are the effect of the molar masses (silica 60.083 against 60.06, magnesia
    // 40.304 against 40.32, ...). They are not within the print's rounding, they
    // are bounded: Hy En and Ol Fo move most, by up to 0.07.
    let w = AtomicWeights::CIAAW_2024;
    let mut worst = 0.0f64;
    let mut beyond_print = 0;
    for (id, ours, printed) in mr_diffs(&w).into_iter().filter(|r| r.0 != "T3-7") {
        for i in 0..14 {
            let d = (ours[i] - printed[i]).abs();
            assert!(d < 0.08, "{id} {}: {d}", MR_NAMES[i]);
            worst = worst.max(d);
            if d > print_tol(printed[i]) {
                beyond_print += 1;
            }
        }
    }
    assert!(beyond_print > 0, "the weight table must show (else the 1950 table is not what matters)");
    println!("modern weights: worst difference {worst:.4}, {beyond_print} of 280 values beyond the print's rounding");
}

#[test]
fn mr_average_column_is_a_sanity_bound_only() {
    // Table 3 column 7 (the average of six analyses): its printed norm does not
    // follow from its printed analysis at the print's precision: the printed
    // Mt 2.78 needs Fe2O3 1.917 and the analysis says 1.89 (Mt 2.74), Il 5.17
    // needs TiO2 2.72 against 2.71. The norm was evidently made from unrounded
    // averages. So only a sanity bound is asserted, not the print's rounding.
    let (_, ours, printed) = mr_diffs(&AW_1950).into_iter().find(|r| r.0 == "T3-7").unwrap();
    for i in 0..14 {
        assert!((ours[i] - printed[i]).abs() < 0.25, "{}: {} against {}", MR_NAMES[i], ours[i], printed[i]);
    }
    let fe2o3 = MR.iter().find(|s| s.id == "T3-7").unwrap().ox[2];
    let mt_from_print = fe2o3 * (AW_1950.molar_mass(Ox::FeO) + AW_1950.molar_mass(Ox::Fe2O3)) / AW_1950.molar_mass(Ox::Fe2O3);
    assert!((mt_from_print - 2.78).abs() > 0.03, "the printed Mt is not what the printed Fe2O3 gives: {mt_from_print}");
}

#[test]
fn quartz_and_olivine_normative_cases_from_the_print() {
    // S-2 is the quartz-normative basalt of the table (Q 0.41, no olivine), S-5
    // the olivine-normative picrite (Q 0, Ol 29.7): the printed split, found.
    let w = &AW_1950;
    let s2 = MR.iter().find(|s| s.id == "S-2").unwrap();
    let s5 = MR.iter().find(|s| s.id == "S-5").unwrap();
    let n2 = cipw_with(&mr_input(s2, w), w);
    let n5 = cipw_with(&mr_input(s5, w), w);
    assert!(n2.q > 0.4 && n2.ol() == 0.0 && n2.hy() > 18.0 && n2.ne == 0.0, "{n2:?}");
    assert!(n5.q == 0.0 && n5.ol() > 29.0 && n5.hy() > 13.0 && n5.ne == 0.0, "{n5:?}");
    // Olivine and quartz never come together; in the picrite the olivine is
    // forsterite-rich, the same Mg : Fe as the pyroxenes (rule 8c).
    for s in MR.iter() {
        let n = cipw_with(&mr_input(s, w), w);
        assert!(!(n.q > 0.0 && n.ol() > 0.0), "{}", s.id);
        if n.ol() > 0.0 && n.hy() > 0.0 {
            let r_hy = (n.hy_en / (w.molar_mass(Ox::MgO) + w.molar_mass(Ox::SiO2)))
                / (n.hy_en / (w.molar_mass(Ox::MgO) + w.molar_mass(Ox::SiO2))
                    + n.hy_fs / (w.molar_mass(Ox::FeO) + w.molar_mass(Ox::SiO2)));
            let r_ol = (n.fo / (w.molar_mass(Ox::MgO) + 0.5 * w.molar_mass(Ox::SiO2)))
                / (n.fo / (w.molar_mass(Ox::MgO) + 0.5 * w.molar_mass(Ox::SiO2))
                    + n.fa / (w.molar_mass(Ox::FeO) + 0.5 * w.molar_mass(Ox::SiO2)));
            assert!((r_hy - r_ol).abs() < 1e-12, "{}: hy {r_hy}, ol {r_ol}", s.id);
        }
    }
}

// ---------------------------------------------------------------------------
// Rules, one at a time, on compositions built from moles.
// ---------------------------------------------------------------------------

fn m(o: Ox) -> f64 {
    o.molar_mass()
}

fn rel_close(a: f64, b: f64, tol: f64) -> bool {
    (a - b).abs() <= tol * a.abs().max(b.abs()).max(1e-300)
}

/// An analysis from moles of oxide formula units (S, Cl: atoms).
fn ox_mol(parts: &[(Ox, f64)]) -> Oxides {
    let mut w = [0.0; crate::world::chem::oxide::N_OX];
    for &(o, k) in parts {
        w[o as usize] += k * m(o);
    }
    Oxides(w)
}

#[derive(Clone, Copy, Debug, PartialEq)]
enum Group {
    Q,
    C,
    Or,
    Ab,
    An,
    Lc,
    Ne,
    Kp,
    Ac,
    Ns,
    Ks,
    Di,
    Wo,
    Hy,
    Ol,
    Cs,
    Mt,
    Cm,
    Il,
    Hm,
    Tn,
    Pf,
    Ru,
}

const GROUPS: [Group; 23] = [
    Group::Q,
    Group::C,
    Group::Or,
    Group::Ab,
    Group::An,
    Group::Lc,
    Group::Ne,
    Group::Kp,
    Group::Ac,
    Group::Ns,
    Group::Ks,
    Group::Di,
    Group::Wo,
    Group::Hy,
    Group::Ol,
    Group::Cs,
    Group::Mt,
    Group::Cm,
    Group::Il,
    Group::Hm,
    Group::Tn,
    Group::Pf,
    Group::Ru,
];

fn weight_of(n: &Norm, g: Group) -> f64 {
    match g {
        Group::Q => n.q,
        Group::C => n.c,
        Group::Or => n.or,
        Group::Ab => n.ab,
        Group::An => n.an,
        Group::Lc => n.lc,
        Group::Ne => n.ne,
        Group::Kp => n.kp,
        Group::Ac => n.ac,
        Group::Ns => n.ns,
        Group::Ks => n.ks,
        Group::Di => n.di(),
        Group::Wo => n.wo,
        Group::Hy => n.hy(),
        Group::Ol => n.ol(),
        Group::Cs => n.cs,
        Group::Mt => n.mt,
        Group::Cm => n.cm,
        Group::Il => n.il,
        Group::Hm => n.hm,
        Group::Tn => n.tn,
        Group::Pf => n.pf,
        Group::Ru => n.ru,
    }
}

/// A standard mineral as W17 writes it (p. 1163): its oxides, and where the
/// norm reports it. One unit is one molecule as printed there (olivine is
/// 2(Mg,Fe)O.SiO2, apatite, halite and pyrite are tested apart).
struct Min {
    group: Group,
    parts: &'static [(Ox, f64)],
}

const QZ: Min = Min { group: Group::Q, parts: &[(Ox::SiO2, 1.0)] };
const CO: Min = Min { group: Group::C, parts: &[(Ox::Al2O3, 1.0)] };
const OR: Min = Min { group: Group::Or, parts: &[(Ox::K2O, 1.0), (Ox::Al2O3, 1.0), (Ox::SiO2, 6.0)] };
const AB: Min = Min { group: Group::Ab, parts: &[(Ox::Na2O, 1.0), (Ox::Al2O3, 1.0), (Ox::SiO2, 6.0)] };
const AN: Min = Min { group: Group::An, parts: &[(Ox::CaO, 1.0), (Ox::Al2O3, 1.0), (Ox::SiO2, 2.0)] };
const LC: Min = Min { group: Group::Lc, parts: &[(Ox::K2O, 1.0), (Ox::Al2O3, 1.0), (Ox::SiO2, 4.0)] };
const NE: Min = Min { group: Group::Ne, parts: &[(Ox::Na2O, 1.0), (Ox::Al2O3, 1.0), (Ox::SiO2, 2.0)] };
const KP: Min = Min { group: Group::Kp, parts: &[(Ox::K2O, 1.0), (Ox::Al2O3, 1.0), (Ox::SiO2, 2.0)] };
const AC: Min = Min { group: Group::Ac, parts: &[(Ox::Na2O, 1.0), (Ox::Fe2O3, 1.0), (Ox::SiO2, 4.0)] };
const NS: Min = Min { group: Group::Ns, parts: &[(Ox::Na2O, 1.0), (Ox::SiO2, 1.0)] };
const KS: Min = Min { group: Group::Ks, parts: &[(Ox::K2O, 1.0), (Ox::SiO2, 1.0)] };
const DI_MG: Min = Min { group: Group::Di, parts: &[(Ox::CaO, 1.0), (Ox::MgO, 1.0), (Ox::SiO2, 2.0)] };
const DI_FE: Min = Min { group: Group::Di, parts: &[(Ox::CaO, 1.0), (Ox::FeO, 1.0), (Ox::SiO2, 2.0)] };
const WO: Min = Min { group: Group::Wo, parts: &[(Ox::CaO, 1.0), (Ox::SiO2, 1.0)] };
const HY_MG: Min = Min { group: Group::Hy, parts: &[(Ox::MgO, 1.0), (Ox::SiO2, 1.0)] };
const HY_FE: Min = Min { group: Group::Hy, parts: &[(Ox::FeO, 1.0), (Ox::SiO2, 1.0)] };
const FO: Min = Min { group: Group::Ol, parts: &[(Ox::MgO, 2.0), (Ox::SiO2, 1.0)] };
const FA: Min = Min { group: Group::Ol, parts: &[(Ox::FeO, 2.0), (Ox::SiO2, 1.0)] };
const CS: Min = Min { group: Group::Cs, parts: &[(Ox::CaO, 2.0), (Ox::SiO2, 1.0)] };
const MT: Min = Min { group: Group::Mt, parts: &[(Ox::FeO, 1.0), (Ox::Fe2O3, 1.0)] };
const CM: Min = Min { group: Group::Cm, parts: &[(Ox::FeO, 1.0), (Ox::Cr2O3, 1.0)] };
const IL: Min = Min { group: Group::Il, parts: &[(Ox::FeO, 1.0), (Ox::TiO2, 1.0)] };
const HM: Min = Min { group: Group::Hm, parts: &[(Ox::Fe2O3, 1.0)] };
const TN: Min = Min { group: Group::Tn, parts: &[(Ox::CaO, 1.0), (Ox::TiO2, 1.0), (Ox::SiO2, 1.0)] };
const PF: Min = Min { group: Group::Pf, parts: &[(Ox::CaO, 1.0), (Ox::TiO2, 1.0)] };
const RU: Min = Min { group: Group::Ru, parts: &[(Ox::TiO2, 1.0)] };

fn mass(min: &Min) -> f64 {
    min.parts.iter().map(|&(o, k)| k * m(o)).sum()
}

fn build(mix: &[(&Min, f64)]) -> Oxides {
    let mut parts: Vec<(Ox, f64)> = Vec::new();
    for &(min, n) in mix {
        for &(o, k) in min.parts {
            parts.push((o, n * k));
        }
    }
    ox_mol(&parts)
}

/// The assemblage a composition built from it must come back as, mineral by
/// mineral in weight, with nothing else in the norm.
fn assert_comes_back(name: &str, mix: &[(&Min, f64)]) {
    let ox = build(mix);
    let n = cipw(&ox);
    let total: f64 = mix.iter().map(|&(min, k)| k * mass(min)).sum();
    for g in GROUPS {
        let want: f64 = mix.iter().filter(|(min, _)| min.group == g).map(|&(min, k)| k * mass(min)).sum();
        let got = weight_of(&n, g);
        assert!((got - want).abs() <= 1e-9 * total, "{name}: {g:?} wants {want}, got {got}\n{n:?}");
    }
    assert!(n.excess.0.iter().all(|&e| e.abs() <= 1e-9 * total), "{name}: excess {:?}", n.excess);
    assert!(n.si_short.abs() <= 1e-9 * total, "{name}: short {}", n.si_short);
    assert!((n.total() - total).abs() <= 1e-9 * total, "{name}: total");
}

#[test]
fn assemblages_come_back_whole() {
    // Quartz-normative: rules 3f, 4a-4d, 5c, 6, 7a, 7c, 8a, 8b. Diopside and
    // hypersthene share one Mg : Fe (3 : 1), as rule 6 makes them.
    assert_comes_back(
        "quartz basalt",
        &[(&QZ, 5.0), (&OR, 2.0), (&AB, 8.0), (&AN, 10.0), (&DI_MG, 6.0), (&DI_FE, 2.0), (&HY_MG, 3.0), (&HY_FE, 1.0), (&MT, 1.0), (&IL, 1.0)],
    );
    // Rule 4e: corundum, with no diopside (all the lime is in anorthite).
    assert_comes_back("peraluminous", &[(&QZ, 10.0), (&CO, 2.0), (&OR, 2.0), (&AB, 3.0), (&AN, 4.0), (&HY_MG, 2.0), (&HY_FE, 1.0)]);
    // Rule 8c: hypersthene and olivine together, olivine with the pyroxenes' Mg : Fe.
    assert_comes_back(
        "olivine basalt",
        &[(&OR, 1.0), (&AB, 5.0), (&AN, 8.0), (&DI_MG, 3.0), (&DI_FE, 1.0), (&HY_MG, 1.5), (&HY_FE, 0.5), (&FO, 3.0), (&FA, 1.0), (&MT, 1.0), (&IL, 1.0)],
    );
    // Rule 8c's edge: no silica to spare for hypersthene, all of it olivine.
    assert_comes_back("olivine only", &[(&FO, 4.0)]);
    // Rule 8e (equations 3, 4): albite and nepheline.
    assert_comes_back("nepheline basalt", &[(&NE, 3.0), (&AB, 2.0), (&AN, 4.0), (&DI_MG, 3.0), (&FO, 2.0)]);
    assert_comes_back("nepheline only", &[(&NE, 2.0), (&AN, 1.0), (&DI_MG, 1.0), (&FO, 1.0)]);
    // Rule 8f (equations 5, 6): orthoclase and leucite, with all the albite gone to nepheline.
    assert_comes_back("orthoclase leucite nepheline", &[(&OR, 1.0), (&LC, 1.0), (&NE, 1.0)]);
    assert_comes_back("leucite nepheline", &[(&LC, 2.0), (&NE, 3.0), (&AN, 2.0), (&DI_MG, 2.0), (&FO, 1.0)]);
    // Rule 8h (equations 10, 11): kaliophilite.
    assert_comes_back("kaliophilite", &[(&KP, 1.0), (&NE, 2.0)]);
    assert_comes_back("kaliophilite alone", &[(&KP, 1.0)]);
    // Rule 8g, the second case: wollastonite enough to turn some to calcium orthosilicate.
    assert_comes_back("calcium orthosilicate from wollastonite", &[(&WO, 1.0), (&CS, 2.0)]);
    // Rule 8g, the first case (equations 7-9): diopside turned to olivine and orthosilicate.
    assert_comes_back("orthosilicate with diopside", &[(&DI_MG, 1.0), (&FO, 1.0), (&CS, 2.0)]);
    assert_comes_back("orthosilicate without diopside", &[(&FO, 1.0), (&CS, 3.0)]);
    // Rule 8d: titanite to perofskite.
    assert_comes_back("perofskite", &[(&PF, 1.0), (&FO, 1.0)]);
    // Rules 4g, 5a, 5b: acmite, sodium metasilicate; 4b: potassium metasilicate.
    assert_comes_back("acmite metasilicate", &[(&QZ, 1.0), (&AC, 2.0), (&NS, 1.0)]);
    assert_comes_back("potassium metasilicate", &[(&OR, 1.0), (&KS, 1.0)]);
    // Rules 3f, 5d: titanite after anorthite, rutile, hematite.
    assert_comes_back("titanium and hematite", &[(&HM, 2.0), (&RU, 1.0), (&TN, 1.0), (&AN, 1.0)]);
    // Rules 3e, 3f, 5c: chromite, ilmenite and magnetite take their FeO before the silicates.
    assert_comes_back("chromite", &[(&CM, 1.0), (&IL, 1.0), (&MT, 1.0), (&FO, 1.0)]);
    assert_comes_back("hematite quartz", &[(&QZ, 3.0), (&HM, 1.0), (&AB, 1.0)]);
}

#[test]
fn iron_and_magnesium_keep_one_proportion_through_the_pyroxenes_and_olivine() {
    // Rules 6, 7a, 8c: one Mg : Fe after magnetite and ilmenite, for diopside,
    // hypersthene and olivine alike.
    let n = cipw(&build(&[(&AN, 2.0), (&DI_MG, 3.0), (&DI_FE, 1.0), (&HY_MG, 1.5), (&HY_FE, 0.5), (&FO, 3.0), (&FA, 1.0)]));
    let r = |en: f64, fs: f64, a: f64, b: f64| (en / a) / (en / a + fs / b);
    let (mgsi, fesi) = (m(Ox::MgO) + m(Ox::SiO2), m(Ox::FeO) + m(Ox::SiO2));
    assert!(rel_close(r(n.di_en, n.di_fs, mgsi, fesi), 0.75, 1e-12));
    assert!(rel_close(r(n.hy_en, n.hy_fs, mgsi, fesi), 0.75, 1e-12));
    assert!(rel_close(r(n.fo, n.fa, m(Ox::MgO) + 0.5 * m(Ox::SiO2), m(Ox::FeO) + 0.5 * m(Ox::SiO2)), 0.75, 1e-12));
}

#[test]
fn apatite_takes_ten_thirds_lime_and_weighs_as_hydroxylapatite() {
    // Rule 3a: CaO 3.33 times the P2O5 (exactly 10/3: Ca5 per P3). One mole of
    // P2O5 with 10/3 mol CaO is 2/3 mol of Ca5(PO4)3(OH), phase::Apatite's mass.
    let n = cipw(&ox_mol(&[(Ox::CaO, 10.0 / 3.0), (Ox::P2O5, 1.0)]));
    assert!(rel_close(n.ap, 2.0 / 3.0 * molar_mass(Phase::Apatite), 1e-12), "{}", n.ap);
    assert!(n.excess.0.iter().all(|&e| e.abs() < 1e-9));
    // Lime short: only 0.3 of an apatite per CaO; the P2O5 left is in `excess`.
    let n = cipw(&ox_mol(&[(Ox::CaO, 1.0), (Ox::P2O5, 1.0)]));
    assert!(rel_close(n.ap, 0.3 * (10.0 / 3.0 * m(Ox::CaO) + m(Ox::P2O5) + m(Ox::H2O) / 3.0), 1e-12));
    assert!(rel_close(n.excess.get(Ox::P2O5), 0.7 * m(Ox::P2O5), 1e-12));
}

#[test]
fn halite_pyrite_and_chromite_take_what_rules_3b_3d_3e_say() {
    // 3b: Na2O equal to the Cl2: two NaCl for one Na2O.
    let n = cipw(&ox_mol(&[(Ox::Na2O, 1.0), (Ox::Cl, 2.0)]));
    assert!(rel_close(n.hl, 2.0 * (aw::NA + aw::CL), 1e-12) && n.ns == 0.0 && n.ab == 0.0, "{n:?}");
    // Chlorine beyond the sodium stays: 4 Cl with 1 Na2O.
    let n = cipw(&ox_mol(&[(Ox::Na2O, 1.0), (Ox::Cl, 4.0)]));
    assert!(rel_close(n.hl, 2.0 * (aw::NA + aw::CL), 1e-12));
    assert!(rel_close(n.excess.get(Ox::Cl), 2.0 * aw::CL, 1e-12));
    // 3d: FeO equal to half the S: one FeS2 from FeO + 2 S.
    let n = cipw(&ox_mol(&[(Ox::FeO, 1.0), (Ox::S, 2.0)]));
    assert!(rel_close(n.pr, aw::FE + 2.0 * aw::S, 1e-12) && n.hy() == 0.0, "{n:?}");
    let n = cipw(&ox_mol(&[(Ox::FeO, 1.0), (Ox::S, 4.0)]));
    assert!(rel_close(n.excess.get(Ox::S), 2.0 * aw::S, 1e-12));
    // 3e: FeO equal to the Cr2O3; chromium beyond the iron stays.
    let n = cipw(&ox_mol(&[(Ox::FeO, 1.0), (Ox::Cr2O3, 3.0)]));
    assert!(rel_close(n.cm, m(Ox::FeO) + m(Ox::Cr2O3), 1e-12));
    assert!(rel_close(n.excess.get(Ox::Cr2O3), 2.0 * m(Ox::Cr2O3), 1e-12));
}

#[test]
fn manganese_and_nickel_add_to_ferrous_iron_and_water_and_carbon_dioxide_are_not_normative() {
    // Rule 2: MnO and NiO are added to FeO, and weighed as FeO.
    let n = cipw(&ox_mol(&[(Ox::FeO, 1.0), (Ox::MnO, 1.0), (Ox::NiO, 1.0), (Ox::SiO2, 3.0)]));
    assert!(rel_close(n.hy_fs, 3.0 * (m(Ox::FeO) + m(Ox::SiO2)), 1e-12) && n.hy_en == 0.0, "{n:?}");
    // H2O and CO2 go to `excess` whole and change no mineral.
    let base = ox_mol(&[(Ox::SiO2, 6.0), (Ox::Al2O3, 1.0), (Ox::Na2O, 1.0)]);
    let mut wet = base;
    wet.0[Ox::H2O as usize] = 0.7;
    wet.0[Ox::CO2 as usize] = 0.3;
    let (a, b) = (cipw(&base), cipw(&wet));
    assert_eq!(a.ab, b.ab);
    assert_eq!(b.excess.get(Ox::H2O), 0.7);
    assert_eq!(b.excess.get(Ox::CO2), 0.3);
    // Negative entries count as zero.
    let mut neg = base;
    neg.0[Ox::MgO as usize] = -4.0;
    assert_eq!(cipw(&neg), a);
}

#[test]
fn alkali_excess_and_titanium_excess_follow_rules_4b_4g_and_3f() {
    // 4b: K2O beyond the Al2O3 is potassium metasilicate (1 K2O, 0 Al2O3).
    let n = cipw(&ox_mol(&[(Ox::K2O, 1.0), (Ox::SiO2, 1.0)]));
    assert!(rel_close(n.ks, m(Ox::K2O) + m(Ox::SiO2), 1e-12) && n.or == 0.0, "{n:?}");
    // 3f: TiO2 beyond the FeO takes CaO for titanite (once the anorthite is placed), the rest is rutile.
    let n = cipw(&ox_mol(&[(Ox::TiO2, 2.0), (Ox::CaO, 0.5), (Ox::SiO2, 0.5)]));
    assert!(rel_close(n.tn, 0.5 * (m(Ox::CaO) + m(Ox::TiO2) + m(Ox::SiO2)), 1e-12), "{n:?}");
    assert!(rel_close(n.ru, 1.5 * m(Ox::TiO2), 1e-12));
}

#[test]
fn silica_is_all_accounted_for_and_the_exclusions_hold_on_random_rocks() {
    // 4000 analyses over the ranges of the rocks the world makes (and well
    // beyond: peralkaline, nepheline- and leucite-normative, silica-starved).
    let mut g = Lcg(0x5eed_c1b7);
    let mut seen = [0usize; 12];
    for _ in 0..4000 {
        let ox = random_rock(&mut g);
        let n = cipw(&ox);
        // Every weight is finite and not negative.
        let fields = [
            n.q, n.c, n.or, n.ab, n.an, n.lc, n.ne, n.kp, n.hl, n.ac, n.ns, n.ks, n.di_wo, n.di_en, n.di_fs, n.wo, n.hy_en, n.hy_fs,
            n.fo, n.fa, n.cs, n.mt, n.cm, n.il, n.hm, n.tn, n.pf, n.ru, n.ap, n.pr, n.si_short,
        ];
        assert!(fields.iter().all(|&x| x.is_finite() && x >= -1e-12), "{ox:?} -> {n:?}");
        // Silica placed + quartz - shortfall = silica given (private `allocate`).
        let w = AtomicWeights::CIAAW_2024;
        let mol = |o: Ox| ox.get(o) / w.molar_mass(o);
        let a = amounts_of(&ox);
        let al = allocate(&a, f64::INFINITY);
        let si = mol(Ox::SiO2);
        assert!(
            (al.si_use() + al.q - al.short - si).abs() <= 1e-9 * si.max(1e-3),
            "silica: used {} + q {} - short {} vs {si}",
            al.si_use(),
            al.q,
            al.short
        );
        // Exclusions the rules imply.
        if n.q > 0.0 {
            assert!(n.ol() + n.ne + n.lc + n.kp + n.cs + n.pf == 0.0, "quartz with a silica-poor mineral: {n:?}");
            seen[0] += 1;
        }
        if n.ne > 0.0 {
            assert!(n.hy() == 0.0 && n.q == 0.0, "{n:?}");
            seen[1] += 1;
        }
        if n.lc > 0.0 {
            assert!(n.ab == 0.0 && n.hy() == 0.0 && n.q == 0.0, "{n:?}");
            seen[2] += 1;
        }
        if n.kp > 0.0 {
            seen[3] += 1;
        }
        if n.cs > 0.0 {
            seen[4] += 1;
        }
        if n.ol() > 0.0 && n.hy() > 0.0 {
            seen[5] += 1;
        }
        if n.ac > 0.0 {
            seen[6] += 1;
        }
        if n.c > 0.0 {
            seen[7] += 1;
        }
        if n.hm > 0.0 {
            seen[8] += 1;
        }
        if n.tn > 0.0 || n.ru > 0.0 {
            seen[9] += 1;
        }
        if n.si_short > 0.0 {
            seen[10] += 1;
        }
        if n.pf > 0.0 {
            seen[11] += 1;
        }
    }
    println!("random rocks reaching: quartz {} ne {} lc {} kp {} cs {} ol+hy {} ac {} c {} hm {} ti {} short {} pf {}", seen[0], seen[1], seen[2], seen[3], seen[4], seen[5], seen[6], seen[7], seen[8], seen[9], seen[10], seen[11]);
    assert!(seen[0] > 100 && seen[1] > 50 && seen[2] > 20 && seen[5] > 50 && seen[6] > 20 && seen[7] > 20, "the random rocks must reach the branches: {seen:?}");
}

fn amounts_of(ox: &Oxides) -> Amounts {
    let w = AtomicWeights::CIAAW_2024;
    let mol = |o: Ox| ox.get(o) / w.molar_mass(o);
    Amounts {
        si: mol(Ox::SiO2),
        ti: mol(Ox::TiO2),
        al: mol(Ox::Al2O3),
        fe3: mol(Ox::Fe2O3),
        fe2: mol(Ox::FeO) + mol(Ox::MnO) + mol(Ox::NiO),
        mg: mol(Ox::MgO),
        ca: mol(Ox::CaO),
        na: mol(Ox::Na2O),
        k: mol(Ox::K2O),
        p: mol(Ox::P2O5),
        cr: mol(Ox::Cr2O3),
        s: mol(Ox::S),
        cl: mol(Ox::Cl),
    }
}

/// A small deterministic generator (a 64-bit LCG), so the random tests repeat.
struct Lcg(u64);

impl Lcg {
    fn next(&mut self) -> f64 {
        self.0 = self.0.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
        (self.0 >> 11) as f64 / (1u64 << 53) as f64
    }

    fn range(&mut self, lo: f64, hi: f64) -> f64 {
        lo + (hi - lo) * self.next()
    }
}

/// An analysis over wide ranges; each oxide is left out one time in four.
fn random_rock(g: &mut Lcg) -> Oxides {
    let ranges: [(Ox, f64, f64); 17] = [
        (Ox::SiO2, 30.0, 75.0),
        (Ox::TiO2, 0.0, 4.0),
        (Ox::Al2O3, 0.0, 22.0),
        (Ox::Fe2O3, 0.0, 6.0),
        (Ox::FeO, 0.0, 16.0),
        (Ox::MnO, 0.0, 0.4),
        (Ox::MgO, 0.0, 35.0),
        (Ox::CaO, 0.0, 16.0),
        (Ox::Na2O, 0.0, 10.0),
        (Ox::K2O, 0.0, 9.0),
        (Ox::P2O5, 0.0, 2.0),
        (Ox::Cr2O3, 0.0, 1.0),
        (Ox::NiO, 0.0, 0.3),
        (Ox::H2O, 0.0, 2.0),
        (Ox::CO2, 0.0, 1.0),
        (Ox::S, 0.0, 1.0),
        (Ox::Cl, 0.0, 0.6),
    ];
    let mut w = [0.0; crate::world::chem::oxide::N_OX];
    for (o, lo, hi) in ranges {
        let v = g.range(lo, hi);
        w[o as usize] = if g.next() < 0.25 && o != Ox::SiO2 { 0.0 } else { v };
    }
    Oxides(w)
}

#[test]
fn minerals_and_excess_add_up_to_the_analysis() {
    // With no Mn, Ni, S, Cl (their oxides are weighed as FeO, or lose the oxygen
    // S and Cl replace) and no P2O5 (the hydroxyl water of apatite is added),
    // the minerals plus the unplaced oxides are the analysis, to the gram, less
    // any silica the minerals hold beyond what the rock had (`si_short`).
    let mut g = Lcg(77);
    for _ in 0..2000 {
        let mut ox = random_rock(&mut g);
        for o in [Ox::MnO, Ox::NiO, Ox::S, Ox::Cl, Ox::P2O5] {
            ox.0[o as usize] = 0.0;
        }
        let n = cipw(&ox);
        let got = n.total() + n.excess.total() - n.si_short;
        assert!(rel_close(got, ox.total(), 1e-12), "{got} against {}: {n:?}", ox.total());
    }
    // With apatite: the mass added is the hydroxyl's water, 1/3 H2O per P2O5 placed.
    let mut ox = ox_mol(&[(Ox::SiO2, 7.0), (Ox::CaO, 10.0 / 3.0 + 1.0), (Ox::P2O5, 1.0), (Ox::MgO, 1.0)]);
    ox.0[Ox::H2O as usize] = 0.0;
    let n = cipw(&ox);
    let water = n.ap * (m(Ox::H2O) / 3.0) / (10.0 / 3.0 * m(Ox::CaO) + m(Ox::P2O5) + m(Ox::H2O) / 3.0);
    assert!(rel_close(n.total() + n.excess.total() - n.si_short - water, ox.total(), 1e-12));
}

#[test]
fn atomic_weight_table_and_helpers_agree_with_oxide_rs() {
    let w = AtomicWeights::CIAAW_2024;
    for o in OXES {
        assert_eq!(w.molar_mass(o), o.molar_mass(), "{o:?}");
    }
    // Weights equal the book's phase masses where the book has the phase.
    let n = cipw(&build(&[(&AB, 1.0), (&AN, 1.0), (&OR, 1.0), (&QZ, 1.0)]));
    assert!(rel_close(n.ab, 2.0 * molar_mass(Phase::Albite), 1e-12));
    assert!(rel_close(n.an, molar_mass(Phase::Anorthite), 1e-12));
    assert!(rel_close(n.or, 2.0 * molar_mass(Phase::KFeldspar), 1e-12));
    assert!(rel_close(n.q, molar_mass(Phase::Quartz), 1e-12));
    let n = cipw(&build(&[(&DI_MG, 1.0)]));
    assert!(rel_close(n.di(), molar_mass(Phase::Diopside), 1e-12));
    let n = cipw(&build(&[(&DI_FE, 1.0)]));
    assert!(rel_close(n.di(), molar_mass(Phase::Hedenbergite), 1e-12));
    let n = cipw(&build(&[(&HY_MG, 2.0), (&AN, 1.0)]));
    assert!(rel_close(n.hy_en, molar_mass(Phase::Enstatite), 1e-12), "{n:?}");
    let n = cipw(&build(&[(&FO, 1.0)]));
    assert!(rel_close(n.fo, molar_mass(Phase::Forsterite), 1e-12));
    let n = cipw(&build(&[(&FA, 1.0)]));
    assert!(rel_close(n.fa, molar_mass(Phase::Fayalite), 1e-12));
    let n = cipw(&build(&[(&MT, 1.0)]));
    assert!(rel_close(n.mt, molar_mass(Phase::Magnetite), 1e-12));
    let n = cipw(&build(&[(&IL, 1.0)]));
    assert!(rel_close(n.il, molar_mass(Phase::Ilmenite), 1e-12));
    let n = cipw(&build(&[(&HM, 1.0)]));
    assert!(rel_close(n.hm, molar_mass(Phase::Hematite), 1e-12));
    let n = cipw(&ox_mol(&[(Ox::Na2O, 0.5), (Ox::Cl, 1.0)]));
    assert!(rel_close(n.hl, molar_mass(Phase::Halite), 1e-12));
    let n = cipw(&ox_mol(&[(Ox::FeO, 1.0), (Ox::S, 2.0)]));
    assert!(rel_close(n.pr, molar_mass(Phase::Pyrite), 1e-12));
}

// ---------------------------------------------------------------------------
// norm_layer: whole moles of phases, the rest glass, the book exact.
// ---------------------------------------------------------------------------

fn el_of(o: Ox) -> El {
    match o {
        Ox::SiO2 => El::Si,
        Ox::TiO2 => El::Ti,
        Ox::Al2O3 => El::Al,
        Ox::Fe2O3 | Ox::FeO => El::Fe,
        Ox::MnO => El::Mn,
        Ox::MgO => El::Mg,
        Ox::CaO => El::Ca,
        Ox::Na2O => El::Na,
        Ox::K2O => El::K,
        Ox::P2O5 => El::P,
        Ox::Cr2O3 => El::Cr,
        Ox::NiO => El::Ni,
        Ox::H2O => El::H,
        Ox::CO2 => El::C,
        Ox::S => El::S,
        Ox::Cl => El::Cl,
    }
}

/// A glass of `scale` moles of oxide formula units per unit of (wt% / molar
/// mass): each oxide's moles rounded to whole, oxygen from the oxides (so it
/// is within a mole of exact), Fe3+ from the Fe2O3.
fn glass_of(ox: &Oxides, scale: f64) -> Glass {
    let mut g = Glass::default();
    let mut oxygen = 0.0;
    for o in OXES {
        let mol = ox.get(o) / o.molar_mass() * scale;
        let (cations, oxygens) = o.cations_oxygens();
        let e = el_of(o);
        if o == Ox::Fe2O3 {
            let f3 = libm::round(mol * 2.0) as i64;
            g.el[e as usize] += f3;
            g.fe3 += f3;
        } else {
            g.el[e as usize] += libm::round(mol * cations as f64) as i64;
        }
        oxygen += mol * oxygens as f64;
    }
    g.el[El::O as usize] = libm::round(oxygen) as i64;
    g
}

fn glass_book(g: &Glass) -> Book {
    let mut l = Layer::new(Origin::Intruded, 0);
    l.add_glass(g).unwrap();
    Book::of(&[l]).unwrap()
}

fn assert_exact(g: &Glass, origin: Origin) -> Layer {
    let l = norm_layer(g, origin, 7);
    l.check().unwrap();
    assert_eq!(l.origin, origin);
    assert_eq!(l.age_ka, 7);
    assert_eq!(Book::of(&[l.clone()]).unwrap().same(&glass_book(g)), Ok(()), "{l:?}");
    if let Some(r) = &l.glass {
        r.check().unwrap();
    }
    l
}

fn mols(l: &Layer, p: Phase) -> i64 {
    l.mol_of(p)
}

/// The whole-mole basalt of the round-trip tests: every phase the norm places,
/// one Mg : Fe (3 : 1) through diopside, hypersthene and olivine, hydroxyl for
/// the apatite.
fn basalt_phases() -> Vec<(Phase, i64)> {
    vec![
        (Phase::Albite, 4_000_000),
        (Phase::Anorthite, 3_000_000),
        (Phase::KFeldspar, 500_000),
        (Phase::Diopside, 1_500_000),
        (Phase::Hedenbergite, 500_000),
        (Phase::Enstatite, 300_000),
        (Phase::Ferrosilite, 100_000),
        (Phase::Forsterite, 900_000),
        (Phase::Fayalite, 300_000),
        (Phase::Magnetite, 200_000),
        (Phase::Ilmenite, 300_000),
        (Phase::Apatite, 100_000),
    ]
}

fn glass_from_phases(ps: &[(Phase, i64)]) -> Glass {
    let mut g = Glass::default();
    for &(p, k) in ps {
        g.add(&Glass::of_phase(p, k).unwrap()).unwrap();
    }
    g
}

#[test]
fn a_glass_of_phases_comes_back_as_the_same_phases_and_nothing_left() {
    let g = glass_from_phases(&basalt_phases());
    for origin in [Origin::Erupted, Origin::Intruded] {
        let l = assert_exact(&g, origin);
        assert!(l.glass.is_none(), "remainder {:?}", l.glass);
        let mut want = basalt_phases();
        want.sort_by_key(|e| e.0);
        assert_eq!(l.phases, want);
    }
}

#[test]
fn mapping_is_chemistry_the_norm_of_a_real_lava_leaves_almost_no_glass() {
    // S-5 (picrite) and S-2 (quartz basalt) without the constituents the book
    // has no phase for (Mn, Cr, F, Cl, CO2), with 0.2 wt% H2O for the apatite's
    // hydroxyl, as 3e7 mol-units of glass. The phases' mass must be the norm's
    // weights, mineral by mineral, and only the water and a few moles remain.
    for id in ["S-2", "S-5", "S-14", "S-15"] {
        let s = MR.iter().find(|s| s.id == id).unwrap();
        let mut ox = mr_input(s, &AtomicWeights::CIAAW_2024);
        for o in [Ox::MnO, Ox::Cl, Ox::Cr2O3] {
            ox.0[o as usize] = 0.0;
        }
        ox.0[Ox::Na2O as usize] = s.ox[6];
        ox.0[Ox::CaO as usize] = s.ox[5];
        ox.0[Ox::H2O as usize] = 0.2;
        let n = cipw(&ox);
        let g = glass_of(&ox, 3.0e7);
        let l = assert_exact(&g, Origin::Erupted);
        let pm = |ps: &[Phase]| -> f64 { ps.iter().map(|&p| mols(&l, p) as f64 * molar_mass(p)).sum() };
        let pairs = [
            ("or", pm(&[Phase::KFeldspar]), n.or),
            ("ab", pm(&[Phase::Albite]), n.ab),
            ("an", pm(&[Phase::Anorthite]), n.an),
            ("q", pm(&[Phase::Quartz]), n.q),
            ("di", pm(&[Phase::Diopside, Phase::Hedenbergite]), n.di()),
            ("hy", pm(&[Phase::Enstatite, Phase::Ferrosilite]), n.hy()),
            ("ol", pm(&[Phase::Forsterite, Phase::Fayalite]), n.ol()),
            ("mt", pm(&[Phase::Magnetite]), n.mt),
            ("il", pm(&[Phase::Ilmenite]), n.il),
            ("ap", pm(&[Phase::Apatite]), n.ap),
        ];
        // Mass fractions: the phase's share of the layer's solid, the norm
        // weight's share of the analysis (both count the water).
        let total_mass = l.solid_mass_g();
        for (name, got, wt) in pairs {
            if wt > 0.0 {
                let frac_layer = got / total_mass;
                let frac_norm = wt / ox.total();
                assert!((frac_layer - frac_norm).abs() < 2e-6, "{id} {name}: layer {frac_layer} norm {frac_norm}");
            } else {
                assert_eq!(got, 0.0, "{id} {name}");
            }
        }
        // What is left: the water (H, O) and a handful of moles, not feldspar or pyroxene.
        let r = l.glass.unwrap();
        for e in [El::Si, El::Al, El::Mg, El::Ca, El::Na, El::K, El::Ti, El::Fe, El::P] {
            assert!(r.el[e as usize].abs() < 8, "{id} {e:?} left {}", r.el[e as usize]);
        }
    }
}

#[test]
fn a_silica_deficient_melt_leaves_its_nepheline_as_glass() {
    // 3 NE + 2 AB + 4 AN + 3 DI + 2 FO, in 1e6 units: nepheline Na2Al2Si2O8 has
    // no phase, so its Na, Al, Si and O stay as glass.
    let ox = build(&[(&NE, 3.0), (&AB, 2.0), (&AN, 4.0), (&DI_MG, 3.0), (&FO, 2.0)]);
    let g = glass_of(&ox, 1.0e6);
    let l = assert_exact(&g, Origin::Intruded);
    assert_eq!(mols(&l, Phase::Albite), 4_000_000);
    assert_eq!(mols(&l, Phase::Anorthite), 4_000_000);
    assert_eq!(mols(&l, Phase::Diopside), 3_000_000);
    assert_eq!(mols(&l, Phase::Forsterite), 2_000_000);
    assert_eq!(mols(&l, Phase::Quartz), 0);
    let r = l.glass.unwrap();
    let mut want = [0i64; N_EL];
    want[El::Na as usize] = 6_000_000;
    want[El::Al as usize] = 6_000_000;
    want[El::Si as usize] = 6_000_000;
    want[El::O as usize] = 24_000_000;
    assert_eq!(r.el, want);
    assert_eq!(r.fe3, 0);
}

#[test]
fn apatite_needs_hydrogen_from_the_glass() {
    // Ca5P3O12 with no H: no apatite (phase::Apatite is the hydroxyl one), all glass.
    let mut g = Glass::default();
    g.el[El::Ca as usize] = 500_000;
    g.el[El::P as usize] = 300_000;
    g.el[El::O as usize] = 1_200_000;
    let l = assert_exact(&g, Origin::Erupted);
    assert!(l.phases.is_empty());
    assert_eq!(l.glass, Some(g));
    // With 60 000 H (and its O): 60 000 apatite, the rest of the phosphorus stays.
    g.el[El::H as usize] = 60_000;
    g.el[El::O as usize] += 60_000;
    let l = assert_exact(&g, Origin::Erupted);
    assert_eq!(mols(&l, Phase::Apatite), 60_000);
    let r = l.glass.unwrap();
    assert_eq!(r.el[El::P as usize], 300_000 - 180_000);
    assert_eq!(r.el[El::Ca as usize], 500_000 - 300_000);
    assert_eq!(r.el[El::H as usize], 0);
}

#[test]
fn halite_pyrite_hematite_and_chromite_in_a_glass() {
    let g = glass_from_phases(&[(Phase::Halite, 1_000_000), (Phase::Pyrite, 1_000_000), (Phase::Hematite, 1_000_000)]);
    let l = assert_exact(&g, Origin::Erupted);
    assert_eq!(mols(&l, Phase::Halite), 1_000_000);
    assert_eq!(mols(&l, Phase::Pyrite), 1_000_000);
    assert_eq!(mols(&l, Phase::Hematite), 1_000_000);
    assert!(l.glass.is_none());
    // Chromite has no phase: iron and chromium stay in the glass, all of it, with its Fe2+.
    let mut c = Glass::default();
    c.el[El::Fe as usize] = 1_000_000;
    c.el[El::Cr as usize] = 2_000_000;
    c.el[El::O as usize] = 4_000_000;
    let l = assert_exact(&c, Origin::Erupted);
    assert!(l.phases.is_empty());
    assert_eq!(l.glass, Some(c));
}

#[test]
fn rounding_that_would_overdraw_gives_moles_back_and_the_book_stays_exact() {
    // One mole of oxygen short in an exact basalt: flooring places every phase
    // whole, the oxygen then runs out, and the repair returns a mole of a phase.
    let mut g = glass_from_phases(&basalt_phases());
    g.el[El::O as usize] -= 1;
    let l = assert_exact(&g, Origin::Erupted);
    let r = l.glass.unwrap_or_default();
    assert!(r.el.iter().all(|&e| (0..40).contains(&e)), "{r:?}");
    // And with Fe3+ over-claimed against the magnetite and hematite there is.
    let mut g = glass_from_phases(&[(Phase::Magnetite, 10), (Phase::Forsterite, 10)]);
    g.fe3 += 2;
    g.el[El::Fe as usize] += 2;
    g.el[El::O as usize] += 3;
    assert_exact(&g, Origin::Erupted);
}

#[test]
fn the_book_is_exact_for_random_glasses_at_every_scale() {
    // Random analyses (including silica-deficient, peralkaline, Mn-, Cr-, S-,
    // Cl-, H2O- and CO2-bearing ones), as whole-mole glasses from 3e1 to 3e9
    // units: always exact, never a negative mole, Fe3+ within the iron.
    let mut g = Lcg(2024);
    let mut with_phases = 0;
    for k in 0..1500 {
        let ox = random_rock(&mut g);
        let scale = 3.0 * libm::pow(10.0, (k % 9) as f64 + 1.0);
        let glass = glass_of(&ox, scale);
        let l = assert_exact(&glass, if k % 2 == 0 { Origin::Erupted } else { Origin::Intruded });
        if !l.phases.is_empty() {
            with_phases += 1;
        }
    }
    assert!(with_phases > 1000, "{with_phases}");
}

#[test]
#[should_panic(expected = "invalid glass")]
fn a_glass_with_negative_moles_panics_like_the_layer_views() {
    let mut g = Glass::default();
    g.el[El::Si as usize] = -1;
    let _ = norm_layer(&g, Origin::Erupted, 0);
}

// ---------------------------------------------------------------------------
// R1: a mineral is not glass (`norm_moles_with`, `norm_layer_with`)
// ---------------------------------------------------------------------------

/// FNV-1a over the whole of a norm's output (phases in order, remainder element by element, ferric iron): one number that moves if any mole does.
fn norm_digest(phases: &[(Phase, i64)], rem: &Glass, mut h: u64) -> u64 {
    let mut eat = |x: u64| {
        h ^= x;
        h = h.wrapping_mul(0x0000_0100_0000_01b3);
    };
    for &(p, k) in phases {
        eat(p as u64);
        eat(k as u64);
    }
    for e in rem.el {
        eat(e as u64);
    }
    eat(rem.fe3 as u64);
    h
}

#[test]
fn feldspathoids_off_is_the_old_norm_bit_for_bit_and_on_keeps_the_book() {
    // The same 1500 random glasses as `the_book_is_exact_for_random_glasses_at_every_scale`. Off: `norm_moles_with(.., false)` and
    // `norm_layer_with(.., false)` ARE `norm_moles` and `norm_layer` (and the digest printed is the old code's: it is the same number in the tree
    // before this change, which the report quotes). On: the book exact, nothing negative, the old phases the same where no feldspathoid was
    // placed, and nepheline and leucite placed where the norm has them.
    let mut g = Lcg(2024);
    let (mut digest_off, mut digest_on) = (0xcbf2_9ce4_8422_2325u64, 0xcbf2_9ce4_8422_2325u64);
    let (mut with_ne, mut with_lc, mut ne_mol, mut lc_mol) = (0, 0, 0i128, 0i128);
    for k in 0..1500 {
        let ox = random_rock(&mut g);
        let scale = 3.0 * libm::pow(10.0, (k % 9) as f64 + 1.0);
        let glass = glass_of(&ox, scale);
        let origin = if k % 2 == 0 { Origin::Erupted } else { Origin::Intruded };
        let (p0, r0) = norm_moles(&glass);
        let (p1, r1) = norm_moles_with(&glass, false);
        assert_eq!((&p0, &r0), (&p1, &r1), "off is not norm_moles at {k}");
        assert_eq!(norm_layer(&glass, origin, 7), norm_layer_with(&glass, origin, 7, false), "off is not norm_layer at {k}");
        digest_off = norm_digest(&p0, &r0, digest_off);
        // on
        let (pn, rn) = norm_moles_with(&glass, true);
        digest_on = norm_digest(&pn, &rn, digest_on);
        let l = norm_layer_with(&glass, origin, 7, true);
        l.check().unwrap();
        assert_eq!(Book::of(&[l.clone()]).unwrap().same(&glass_book(&glass)), Ok(()), "on: the book at {k}");
        assert!(pn.iter().all(|e| e.1 > 0), "on: a phase of no moles at {k}");
        assert!(rn.el.iter().all(|&e| e >= 0), "on: a negative element in the remainder at {k}");
        // the phases the old norm placed are within a few moles of themselves (the new ones take silica the old left in the remainder)
        let ne = pn.iter().find(|e| e.0 == Phase::Nepheline).map_or(0, |e| e.1);
        let lc = pn.iter().find(|e| e.0 == Phase::Leucite).map_or(0, |e| e.1);
        if ne > 0 {
            with_ne += 1;
        }
        if lc > 0 {
            with_lc += 1;
        }
        ne_mol += ne as i128;
        lc_mol += lc as i128;
        for &(p, n0) in &p0 {
            let n1 = pn.iter().find(|e| e.0 == p).map_or(0, |e| e.1);
            assert!((n0 - n1).abs() <= 8, "on moved {p:?} from {n0} to {n1} at {k}");
        }
        // what is left over has lost exactly the feldspathoids' elements
        let mut moved = [0i128; N_EL];
        for i in 0..N_EL {
            moved[i] = r0.el[i] as i128 - rn.el[i] as i128;
        }
        let dsi = ne as i128 + 2 * lc as i128;
        assert!((moved[El::Si as usize] - dsi).abs() <= 8, "on: Si left the remainder by {} for ne {ne} lc {lc} at {k}", moved[El::Si as usize]);
        assert!((moved[El::Na as usize] - ne as i128).abs() <= 8, "on: Na");
        assert!((moved[El::K as usize] - lc as i128).abs() <= 8, "on: K");
    }
    println!("[norm] 1500 random glasses: digest off {digest_off:016x} (old code: same), digest on {digest_on:016x}; nepheline in {with_ne}, leucite in {with_lc}; {ne_mol} mol nepheline, {lc_mol} mol leucite placed");
    assert!(with_ne > 50, "the random rocks hold too little nepheline to test with: {with_ne}");
}

#[test]
fn a_silica_deficient_melt_places_its_nepheline_and_leucite_with_the_switch_on() {
    // The melt of `a_silica_deficient_melt_leaves_its_nepheline_as_glass`: 3 NE + 2 AB + 4 AN + 3 DI + 2 FO in 1e6 units.
    let ox = build(&[(&NE, 3.0), (&AB, 2.0), (&AN, 4.0), (&DI_MG, 3.0), (&FO, 2.0)]);
    let g = glass_of(&ox, 1.0e6);
    let (ph, rem) = norm_moles_with(&g, true);
    let on = norm_layer_with(&g, Origin::Intruded, 7, true);
    on.check().unwrap();
    assert_eq!(Book::of(&[on.clone()]).unwrap().same(&glass_book(&g)), Ok(()));
    let mol = |p: Phase| ph.iter().find(|e| e.0 == p).map_or(0, |e| e.1);
    println!("[norm] 3 NE + 2 AB + 4 AN + 3 DI + 2 FO: switch on places {:?}, remainder {:?}", ph, rem);
    // the whole nepheline of the melt (3 units of Na2Al2Si2O8 = 6e6 NaAlSiO4) and the old phases as before
    assert_eq!(mol(Phase::Nepheline), 6_000_000);
    assert_eq!(mol(Phase::Albite), 4_000_000);
    assert_eq!(mol(Phase::Anorthite), 4_000_000);
    assert_eq!(mol(Phase::Diopside), 3_000_000);
    assert_eq!(mol(Phase::Forsterite), 2_000_000);
    assert_eq!(mol(Phase::Leucite), 0);
    // nothing of the feldspathoid is left as glass
    for e in [El::Na, El::Al, El::Si] {
        assert!(rem.el[e as usize].abs() < 8, "{e:?} left {}", rem.el[e as usize]);
    }
    // Leucite: 2 LC + 3 NE + 2 AN + 2 DI + 1 FO (rule 8f: all the albite gone to nepheline, orthoclase to leucite).
    let ox = build(&[(&LC, 2.0), (&NE, 3.0), (&AN, 2.0), (&DI_MG, 2.0), (&FO, 1.0)]);
    let g = glass_of(&ox, 1.0e6);
    let (ph, rem) = norm_moles_with(&g, true);
    let on = norm_layer_with(&g, Origin::Intruded, 7, true);
    assert_eq!(Book::of(&[on]).unwrap().same(&glass_book(&g)), Ok(()));
    let mol = |p: Phase| ph.iter().find(|e| e.0 == p).map_or(0, |e| e.1);
    println!("[norm] 2 LC + 3 NE + 2 AN + 2 DI + 1 FO: switch on places {:?}, remainder {:?}", ph, rem);
    assert_eq!(mol(Phase::Leucite), 4_000_000, "2 units of K2O.Al2O3.4SiO2 are 4e6 KAlSi2O6");
    assert_eq!(mol(Phase::Nepheline), 6_000_000);
    for e in [El::Na, El::K, El::Al, El::Si] {
        assert!(rem.el[e as usize].abs() < 8, "{e:?} left {}", rem.el[e as usize]);
    }
}

#[test]
fn kaliophilite_has_no_phase_and_stays_in_the_remainder_with_the_switch_on() {
    // Rule 8h: 1 KP + 2 NE. The nepheline is placed with the switch on; the kaliophilite (KAlSiO4) is not: its K, Al and Si stay as glass.
    let ox = build(&[(&KP, 1.0), (&NE, 2.0)]);
    let g = glass_of(&ox, 1.0e6);
    let (ph_off, rem_off) = norm_moles(&g);
    let (ph_on, rem_on) = norm_moles_with(&g, true);
    println!("[norm] 1 KP + 2 NE: off places {:?} remainder {:?}; on places {:?} remainder {:?}", ph_off, rem_off, ph_on, rem_on);
    assert!(ph_off.is_empty());
    let ne = ph_on.iter().find(|e| e.0 == Phase::Nepheline).map_or(0, |e| e.1);
    assert_eq!(ne, 4_000_000);
    assert_eq!(ph_on.iter().find(|e| e.0 == Phase::Leucite), None);
    // the kaliophilite KAlSiO4 x 2 (1 unit of K2O.Al2O3.2SiO2): K 2e6, Al 2e6, Si 2e6, O 8e6
    assert!((rem_on.el[El::K as usize] - 2_000_000).abs() < 8);
    assert!((rem_on.el[El::Al as usize] - 2_000_000).abs() < 8);
    assert!((rem_on.el[El::Si as usize] - 2_000_000).abs() < 8);
    assert!(rem_on.el[El::Na as usize].abs() < 8);
    let l = norm_layer_with(&g, Origin::Intruded, 7, true);
    assert_eq!(Book::of(&[l]).unwrap().same(&glass_book(&g)), Ok(()));
}
