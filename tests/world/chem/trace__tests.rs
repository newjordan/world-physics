use super::*;
use crate::world::chem::arc::{arc_parcel_traced, ArcParcel, Wedge, NICARAGUA_LOSS_80_100};
use crate::world::chem::crust::{differentiate_melt, Differentiation, MeltPath};
use crate::world::chem::thermo::HANDLED;
use crate::world::matter::ELS;
use crate::world::chem::{mantle, quench, ridge};
use crate::world::cosmos::{Cosmos, Disc};

// Reference sources for the benchmarks below (source notes: trace-partitioning.md):
// - Wood & Blundy 1997 (CMP 129:166): Eq. 10, 12-15, 34; Hart & Dunn's fit E = 280 +- 50 GPa, K about
//   187 GPa, r0 = 1.015 A (Ho); the plateau of D for r 0.977-1.027 A; "more than 92% of calculated
//   D_REE within 0.63 and 1.59 times those observed" (p. 177);
// - van Westrenen, Blundy & Wood 1999: Table 2.5 (garnet/melt D), Table 2.6 (r0, D0, E);
//   van Westrenen et al. 2000: r0(3+) and E(3+) of the abstract, Table 3.4;
// - Davis et al. 2013 Table 13, Brenan et al. 1998 (abstract), Evensen 2001 (abstract), Williams et al.
//   1995 Table 2, Keppler & Audetat 2025 Table 5, Cassidy et al. 2022, Zajacz et al. (abstract).
// The Shannon (1976) VIII-fold radii of the trivalent REE used below are the ones Wood & Blundy took
// (the extract names the table, not the values: Ho 1.015 and the plateau ends Lu 0.977, Dy 1.027 are
// in the paper's text).

fn near(a: f64, b: f64, tol: f64) -> bool {
    (a - b).abs() <= tol
}

fn rel(a: f64, b: f64) -> f64 {
    (a - b).abs() / b.abs().max(1e-300)
}

// ---------------------------------------------------------------------------
// The lattice-strain model
// ---------------------------------------------------------------------------

/// Eq. 10 written out again in SI, with the constants spelled out.
fn eq10_reference(d0: f64, e_gpa: f64, r0_a: f64, ri_a: f64, t_k: f64) -> f64 {
    let (na, r) = (6.02214076e23_f64, 8.314462618_f64);
    let (r0, d) = (r0_a * 1.0e-10, (ri_a - r0_a) * 1.0e-10);
    d0 * (-4.0 * std::f64::consts::PI * e_gpa * 1.0e9 * na * (r0 / 2.0 * d * d + d * d * d / 3.0) / (r * t_k)).exp()
}

#[test]
fn brice_equation_matches_wood_blundy_eq_10_in_si_units() {
    // Hart & Dunn 1993's fit as Wood & Blundy quote it (p. 171): r0 = 1.015 A (Ho), E = 280 GPa.
    for &ri in &[0.977, 0.985, 1.004, 1.015, 1.027, 1.079, 1.160] {
        for &t in &[1273.15, 1473.15, 1673.15] {
            let (a, b) = (brice_d(1.0, 280.0, 1.015, ri, t), eq10_reference(1.0, 280.0, 1.015, ri, t));
            assert!(rel(a, b) < 1e-12, "ri {ri} T {t}: {a} vs {b}");
        }
    }
    // The ion of the site's own radius has the strain-free D0, exactly.
    assert_eq!(brice_d(3.7, 280.0, 1.015, 1.015, 1473.15), 3.7);
    // The parabola is steeper for the larger ion (the cubic term): D(r0 + d) < D(r0 - d).
    assert!(brice_d(1.0, 280.0, 1.015, 1.115, 1473.15) < brice_d(1.0, 280.0, 1.015, 0.915, 1473.15));
    // A stiffer site is tighter, a hotter one looser.
    assert!(brice_d(1.0, 580.0, 1.015, 1.1, 1473.15) < brice_d(1.0, 280.0, 1.015, 1.1, 1473.15));
    assert!(brice_d(1.0, 280.0, 1.015, 1.1, 1673.15) > brice_d(1.0, 280.0, 1.015, 1.1, 1473.15));
    // Worked number: Hart & Dunn's site at 1473 K puts Lu (0.977 A) 0.038 A below r0: strain 2.2 kJ/mol.
    let w = brice_strain_j_mol(280.0, 1.015, 0.977);
    println!("strain energy of Lu in Hart & Dunn's M2 site: {w:.0} J/mol, D/D0 = {:.3}", brice_d(1.0, 280.0, 1.015, 0.977, 1473.15));
    assert!(w > 1500.0 && w < 3500.0);
}

#[test]
fn wood_blundy_clinopyroxene_parameters_are_the_papers() {
    // Eq. 14 at 1.5 GPa and 1473 K is inside Hart & Dunn's fit, 280 +- 50 GPa (p. 171).
    let e3 = cpx_e3_gpa(1.5, 1473.15);
    println!("Eq. 14: E3 = {e3:.1} GPa at 1.5 GPa, 1473 K (Hart & Dunn 280 +- 50)");
    assert!(near(e3, 318.6 + 6.9 * 1.5 - 0.036 * 1473.15, 1e-12) && near(e3, 280.0, 50.0));
    // E3 = 1.5 E2 = 1.5 E_diopside (the extract), E1 = E2 / 2 = E3 / 3 (p. 178).
    let p = 2.0;
    assert!(near(cpx_e_gpa(3, p, 1500.0), 1.5 * cpx_e_gpa(2, p, 1500.0), 1e-9));
    assert!(near(cpx_e_gpa(2, p, 1500.0), 2.0 * cpx_e_gpa(1, p, 1500.0), 1e-9));
    // K = E / 1.5: Hart & Dunn's E = 280 is the paper's K "about 187 GPa" (p. 171) to its three figures.
    assert!(rel(280.0 / 1.5, 187.0) < 0.005);
    // Hazen & Finger (Eq. 12): K = 750 Zc d^-3 with d = r0 + 1.38 A is "quite close" to the fitted average
    // (about 180 GPa, p. 171): 164 GPa for Zc = 3, r0 = 1.015 A.
    let k = 750.0 * 3.0 / (1.015_f64 + 1.38).powi(3);
    println!("Hazen & Finger K(3+, r0 1.015) = {k:.1} GPa (fitted mean about 180)");
    assert!(rel(k, 180.0) < 0.15);
    // Eq. 15: the fitted r0 spans 0.979-1.055 A (p. 171); a diopside-rich pyroxene is inside.
    for &(xca, xal) in &[(0.9, 0.05), (1.0, 0.0), (0.7, 0.15), (0.8, 0.1)] {
        let r0 = cpx_r0(xca, xal);
        assert!(near(r0, 0.974 + 0.067 * xca - 0.051 * xal, 1e-12) && r0 > 0.979 && r0 < 1.055, "{r0}");
    }
    // Eq. 34 in the form the paper writes it: RT ln(D0 X_Mg(M1)/Mg#melt) - 7050 P + 770 P^2 = 88750 - 65.644 T.
    for &(x, mg, pg, t) in &[(0.9, 0.65, 1.5, 1573.15), (0.85, 0.5, 3.0, 1773.15), (0.95, 0.7, 0.5, 1473.15)] {
        let d0 = cpx_d0_3plus(x, mg, pg, t);
        let lhs = 8.314462618 * t * (d0 * x / mg).ln() - 7050.0 * pg + 770.0 * pg * pg;
        let rhs = 88750.0 - 65.644 * t;
        assert!(near(lhs, rhs, 1e-6 * rhs.abs()), "{lhs} vs {rhs}");
        println!("Eq. 34: D0(3+) = {d0:.3} (X_Mg(M1) {x}, Mg# {mg}, {pg} GPa, {t:.0} K)");
        assert!(d0 > 0.05 && d0 < 5.0);
    }
    // Chain: a REE in a diopside-rich pyroxene is compatible at its own radius, falls off either side.
    let (r0, d0) = (cpx_r0(0.9, 0.05), cpx_d0_3plus(0.9, 0.65, 1.5, 1573.15));
    let d = |ri: f64| cpx_d(3, ri, d0, r0, 1.5, 1573.15);
    assert!(rel(d(r0), d0) < 1e-12 && d(1.160) < d(1.079) && d(1.079) < d(1.027) && d(r0 + 0.2) < 0.2 * d0);
    // The plateau of D between Lu (0.977) and Dy (1.027) A of Hauri et al.'s data, K 145-215 GPa
    // (E = 1.5 K = 217-322 GPa): D varies by less than 10% across it, for the whole range of K.
    for &e in &[217.5, 280.0, 322.5] {
        let (lo, hi) = (brice_d(1.0, e, 1.002, 0.977, 1473.15), brice_d(1.0, e, 1.002, 1.027, 1473.15));
        assert!(lo > 0.9 && hi > 0.9, "E {e}: {lo} {hi}");
    }
}

/// Table 2.5 (garnet/melt D; experiments 8, 11, 12, 13, 14): Sm, Tb, Y, Er, Yb, Lu with the
/// Shannon (1976) VIII-fold radius, A.
const REE: [(&str, f64); 6] = [("Sm", 1.079), ("Tb", 1.040), ("Y", 1.019), ("Er", 1.004), ("Yb", 0.985), ("Lu", 0.977)];
/// (name, X_Py, X_Gr, [D of REE], Table 2.6 r0, sd, D0, E, sd)
#[allow(clippy::type_complexity)]
const VW99: [(&str, f64, f64, [f64; 6], f64, f64, f64, f64, f64); 5] = [
    ("Py82Gr18", 0.82, 0.18, [0.27, 1.2, 2.4, 2.8, 3.9, 3.7], 0.940, 0.005, 4.7, 580.0, 40.0),
    ("Py84Gr16", 0.84, 0.16, [0.28, 1.1, 2.0, 2.4, 3.3, 5.7], 0.935, 0.004, 4.8, 590.0, 40.0),
    ("Py65Gr35", 0.65, 0.35, [1.0, 1.9, 2.6, 2.6, 2.9, 3.2], 0.960, 0.008, 3.2, 269.0, 17.0),
    ("Py9Gr91", 0.09, 0.91, [1.3, 2.2, 2.7, 2.5, 2.8, 2.7], 0.99, 0.01, 2.8, 347.0, 20.0),
    ("Py60Gr40", 0.60, 0.40, [1.0, 1.8, 2.3, 2.4, 2.6, 2.9], 0.955, 0.0, 3.1, 257.0, 17.0),
];

#[test]
fn brice_reproduces_van_westrenen_garnet_ree_within_wood_blundys_stated_precision() {
    // The experiments ran 1530-1565 C at 3.0 GPa: the middle, 1548 C (the strain/RT moves 0.3% across).
    let t = 1548.0 + 273.15;
    let (mut n_in, mut n) = (0, 0);
    for (name, _, _, d_meas, r0, _, d0, e, _) in VW99.iter() {
        let mut row = Vec::new();
        for (i, (el, ri)) in REE.iter().enumerate() {
            let d = brice_d(*d0, *e, *r0, *ri, t);
            let ratio = d / d_meas[i];
            row.push(format!("{el} {d:.2}/{} ({:+.0}%)", d_meas[i], (ratio - 1.0) * 100.0));
            n += 1;
            // Wood & Blundy's own stated precision: more than 92% of the D's within 0.63 and 1.59 of observed.
            assert!(ratio > 0.63 && ratio < 1.59, "{name} {el}: model {d} measured {}", d_meas[i]);
            if (ratio - 1.0).abs() < 0.2 {
                n_in += 1;
            }
        }
        println!("{name}: {}", row.join("  "));
    }
    println!("{n_in} of {n} within 20% of the measured D (all within the factor 0.63-1.59)");
}

#[test]
fn garnet_x_site_relations_against_van_westrenen_tables() {
    for (name, py, gr, _, r0_fit, sd, _, e_fit, e_sd) in VW99.iter() {
        let r0 = garnet_r0_3plus(*py, *gr, 0.0, 0.0, 0.0, 3.0);
        let e = garnet_e_3plus_gpa(r0);
        // r0: the relation's +-0.005 A with the experiment's own fit sd, in quadrature.
        let tol = (0.005f64 * 0.005 + sd * sd).sqrt();
        println!("{name}: r0 {r0:.4} (Table 2.6 {r0_fit}, tol {tol:.4}), E {e:.0} GPa (Table 2.6 {e_fit})");
        assert!(near(r0, *r0_fit, tol.max(0.0055)), "{name}: r0 {r0} vs {r0_fit}");
        // E: the 2000 relation (+-30 GPa) for the Mg-rich and the grossular-rich ends it was
        // fitted to. The two Ca-rich runs of the 1999 table (E 269, 257) are a different fit: printed.
        let tol_e = (30.0f64 * 30.0 + e_sd * e_sd).sqrt();
        if (e - e_fit).abs() <= tol_e {
            println!("   E inside");
        } else {
            println!("   MISS: E {e:.0} vs {e_fit} (1999 per-experiment fit, not the 2000 relation)");
            assert!(*gr > 0.3, "{name}: an Mg-rich garnet must agree");
        }
    }
    // A pressure above 3 GPa shrinks r0 (-0.005 A per GPa) and a stiffer, smaller site follows.
    assert!(garnet_r0_3plus(0.8, 0.2, 0.0, 0.0, 0.0, 5.0) < garnet_r0_3plus(0.8, 0.2, 0.0, 0.0, 0.0, 3.0));
}

// ---------------------------------------------------------------------------
// The tabulated D's
// ---------------------------------------------------------------------------

#[test]
fn garnet_li_b_zr_reproduce_van_westrenen() {
    // (X_Gr of the X site, Li, B, Zr): Table 2.5 experiments 8, 11, 12, 13, 14 and Table 3.4
    // experiments 16 (Py72Gr19Alm9) and 18 (Py56Gr13Alm31). B: only experiments 8 and 11.
    let rows: [(&str, f64, f64, Option<f64>, f64); 7] = [
        ("8 Py82Gr18", 0.18, 0.018, Some(0.018), 0.3),
        ("11 Py84Gr16", 0.16, 0.0052, Some(0.0060), 0.4),
        ("12 Py65Gr35", 0.35, 0.48, None, 3.6),
        ("13 Py9Gr91", 0.91, 0.083, None, 1.1),
        ("14 Py60Gr40", 0.40, 0.38, None, 3.1),
        ("16 Py72Gr19Alm9", 0.19, 0.022, None, 0.39),
        ("18 Py56Gr13Alm31", 0.13, 0.0084, None, 0.31),
    ];
    for (name, gr, li, b, zr) in rows {
        let g = Crystal::garnet(1.0 - gr, gr, 0.0);
        let got = |el| d_mineral_melt_info(el, &g, 3.0, 1548.0).expect(name);
        println!("{name}: Li {:.4} ({li}), Zr {:.3} ({zr}){}", got(El::Li).d, got(El::Zr).d, b.map_or(String::new(), |b| format!(", B {:.4} ({b})", got(El::B).d)));
        assert!(rel(got(El::Li).d, li) < 1e-9 && rel(got(El::Zr).d, zr) < 1e-9, "{name}");
        assert!(got(El::Li).in_range && got(El::Zr).in_range);
        if let Some(b) = b {
            assert!(rel(got(El::B).d, b) < 1e-9, "{name}");
        } else if !(0.16..=0.18).contains(&gr) {
            assert!(d_mineral_melt(El::B, &g, 3.0, 1548.0).is_none(), "B has no D outside Gr 0.16-0.18");
        }
    }
    // Between two experiments D lies between them (ln D linear); outside the span there is none.
    let mid = Crystal::garnet(0.75, 0.25, 0.0);
    let d = d_mineral_melt(El::Li, &mid, 3.0, 1548.0).unwrap();
    assert!(d > 0.022 && d < 0.48, "{d}");
    assert!(d_mineral_melt(El::Li, &Crystal::garnet(0.95, 0.05, 0.0), 3.0, 1548.0).is_none());
    assert!(d_mineral_melt(El::Zr, &Crystal::garnet(0.05, 0.95, 0.0), 3.0, 1548.0).is_none());
    // The lattice-strain relations are 3+; none of Li, B, Zr is one (module doc 1): the tables are all there is.
    // Used at the Moho's pressure it is flagged as outside the experiments.
    assert!(!d_mineral_melt_info(El::Li, &mid, 1.2, 1000.0).unwrap().in_range);
}

#[test]
fn tabulated_mineral_melt_d_are_the_sources() {
    // Davis et al. 2013 Table 13 (3 GPa): ol, opx, cpx, grt, spl.
    let cr = [0.79, 8.8, 7.5, 10.2, 54.0];
    let co = [2.37, 1.29, 0.86, 0.83, 3.0];
    let zn = [0.96, 0.451, 0.333, 0.213, 5.2];
    let kinds = [Kind::Olivine, Kind::Orthopyroxene, Kind::Clinopyroxene, Kind::Garnet, Kind::Spinel];
    for (i, &k) in kinds.iter().enumerate() {
        let c = Crystal::of(k);
        for (el, v) in [(El::Cr, cr[i]), (El::Co, co[i]), (El::Zn, zn[i])] {
            let info = d_mineral_melt_info(el, &c, 3.0, 1467.0).unwrap();
            assert_eq!(info.d, v, "{el:?} in {k:?}");
            assert!(info.in_range && info.src.contains("Davis"));
            // At the crust's pressure the same number is used and flagged as outside.
            assert!(!d_mineral_melt_info(el, &c, 0.9, 1100.0).unwrap().in_range);
        }
    }
    // Brenan et al. 1998 (abstract): ol, opx, cpx-melt Li 0.1-0.2, Be and B 0.002-0.03; amphibole Be, Li about 0.2, B about 0.02.
    for k in [Kind::Olivine, Kind::Orthopyroxene, Kind::Clinopyroxene] {
        let c = Crystal::of(k);
        let (li, be, b) = (d_mineral_melt(El::Li, &c, 1.0, 1200.0).unwrap(), d_mineral_melt(El::Be, &c, 1.0, 1200.0).unwrap(), d_mineral_melt(El::B, &c, 1.0, 1200.0).unwrap());
        assert!(li > 0.1 && li < 0.2 && be > 0.002 && be < 0.03 && b > 0.002 && b < 0.03, "{k:?} {li} {be} {b}");
        assert!(d_mineral_melt_info(El::Li, &c, 1.0, 1200.0).unwrap().in_range);
    }
    // Cannao et al. 2022 Table 5, the two dFMQ +1.7 runs (17-8HM, 18-15HM): geometric means, amphibole.
    let amp = Crystal::of(Kind::Amphibole);
    let gm = |a: f64, b: f64| (a * b).sqrt();
    for (el, a, b) in [(El::Pb, 0.091, 0.064), (El::Li, 0.314, 0.257), (El::Be, 0.306, 0.347), (El::B, 0.316, 0.375), (El::Zn, 1.020, 0.923), (El::Cr, 6.636, 37.04), (El::Co, 6.339, 4.285), (El::Zr, 0.394, 0.250)] {
        let i = d_mineral_melt_info(el, &amp, 1.4, 1050.0).unwrap_or_else(|| panic!("{el:?}"));
        assert!(rel(i.d, gm(a, b)) < 1e-12 && i.in_range && i.src.contains("Cannao"), "{el:?}");
    }
    // Sun, Graff & Liang 2017 Table 1: plagioclase An86 (MORB, 1350 C) and An98 (picrite, 1400 C), 0.6 GPa.
    for (el, an86, an98) in [(El::Pb, 0.134, 0.102), (El::Cu, 0.14, 0.08), (El::Zn, 0.082, 0.019), (El::Co, 0.086, 0.019), (El::Zr, 0.015, 0.00022)] {
        assert!(rel(d_mineral_melt(el, &Crystal::plagioclase(0.86), 0.6, 1350.0).unwrap(), an86) < 1e-12, "{el:?}");
        assert!(rel(d_mineral_melt(el, &Crystal::plagioclase(0.98), 0.6, 1400.0).unwrap(), an98) < 1e-12, "{el:?}");
        let mid = d_mineral_melt(el, &Crystal::plagioclase(0.92), 0.6, 1375.0).unwrap();
        assert!(mid < an86 && mid > an98, "{el:?} {mid}");
        // A labradorite is not their anorthite: no D outside An86-98.
        assert!(d_mineral_melt(el, &Crystal::plagioclase(0.6), 0.6, 1350.0).is_none(), "{el:?}");
    }
    // Kiseeva et al. 2017 Table 2 (conditions not stated: always flagged), and magnetite (Simon 2007, Englander 2005).
    let k = |el, kind| d_mineral_melt_info(el, &Crystal::of(kind), 1.0, 1100.0).unwrap();
    assert_eq!((k(El::Pb, Kind::Olivine).d, k(El::Pb, Kind::Clinopyroxene).d, k(El::Pb, Kind::Orthopyroxene).d, k(El::Pb, Kind::Spinel).d), (0.003, 0.1, 0.009, 0.001));
    assert_eq!((k(El::Cu, Kind::Olivine).d, k(El::Cu, Kind::Clinopyroxene).d, k(El::Cu, Kind::Orthopyroxene).d, k(El::Cu, Kind::Spinel).d, k(El::Au, Kind::Olivine).d), (0.05, 0.043, 0.15, 0.22, 0.01));
    assert!(!k(El::Cu, Kind::Olivine).in_range && !k(El::Pb, Kind::Spinel).in_range);
    assert_eq!((k(El::Au, Kind::Magnetite).d, k(El::Cu, Kind::Magnetite).d, k(El::Ag, Kind::Magnetite).d), (4.0, 1.0, 140.0));
    assert!(d_mineral_melt_info(El::Au, &Crystal::of(Kind::Magnetite), 0.13, 800.0).unwrap().in_range);
    // Evensen 2001 (abstract): Be in a haplogranitic melt: plagioclase An31 1.84, muscovite 1.35, biotite 0.39-0.54, alkali
    // feldspar 0.38-0.19, quartz 0.24; cordierite 202.0 at 700 C falling to 6.7 at 850 C.
    assert_eq!(d_mineral_melt(El::Be, &Crystal::plagioclase(0.31), 0.2, 750.0), Some(1.84));
    assert!(d_mineral_melt_info(El::Be, &Crystal::plagioclase(0.31), 0.2, 750.0).unwrap().in_range);
    assert!(d_mineral_melt(El::Be, &Crystal::plagioclase(0.85), 0.2, 750.0).is_none(), "An 85 is not An31");
    assert!(d_mineral_melt(El::Be, &Crystal::plagioclase(0.35), 0.2, 750.0).is_some());
    assert_eq!(d_mineral_melt(El::Be, &Crystal::of(Kind::Muscovite), 0.2, 750.0), Some(1.35));
    assert_eq!(d_mineral_melt(El::Be, &Crystal::of(Kind::Quartz), 0.2, 800.0), Some(0.24));
    let bi = d_mineral_melt(El::Be, &Crystal::of(Kind::Biotite), 0.2, 700.0).unwrap();
    let kf = d_mineral_melt(El::Be, &Crystal::of(Kind::AlkaliFeldspar), 0.2, 700.0).unwrap();
    assert!(bi > 0.39 && bi < 0.54 && kf > 0.19 && kf < 0.38);
    let crd = Crystal::of(Kind::Cordierite);
    assert!(rel(d_mineral_melt(El::Be, &crd, 0.2, 700.0).unwrap(), 202.0) < 1e-12);
    assert!(rel(d_mineral_melt(El::Be, &crd, 0.2, 850.0).unwrap(), 6.7) < 1e-12);
    let mid = d_mineral_melt(El::Be, &crd, 0.2, 775.0).unwrap();
    assert!(mid < 202.0 && mid > 6.7);
    // No source, no number: F, Ag and Sn have no mineral/melt D in any silicate; Au, Cu and Pb none in
    // garnet or the feldspars at An below 0.86.
    for el in [El::F, El::Ag, El::Sn] {
        for k in [Kind::Olivine, Kind::Clinopyroxene, Kind::Plagioclase, Kind::Garnet, Kind::Amphibole] {
            assert!(d_mineral_melt(el, &Crystal::of(k), 1.0, 1100.0).is_none(), "{el:?} {k:?}");
        }
    }
    for el in [El::Au, El::Cu, El::Pb] {
        assert!(d_mineral_melt(el, &Crystal::of(Kind::Garnet), 1.0, 1100.0).is_none(), "{el:?}");
        assert!(d_mineral_melt(el, &Crystal::plagioclase(0.5), 1.0, 1100.0).is_none(), "{el:?}");
    }
    assert!(d_mineral_melt(El::Zr, &Crystal::of(Kind::Clinopyroxene), 1.0, 1100.0).is_none());
    assert!(d_mineral_melt(El::Cr, &Crystal::plagioclase(0.5), 1.0, 1100.0).is_none());
}

#[test]
fn fluid_melt_d_are_the_sources() {
    let ctx = |m: Option<f64>, sio2: f64| FluidCtx::new(m, sio2);
    // Cassidy et al. 2022: F 1.7 (Kelud basaltic andesite) and 0.8 (Quizapu dacite); Cl 3.4 and 11.1.
    assert_eq!((d_fluid_melt(El::F, 0.1, 900.0, &ctx(None, 55.0)), d_fluid_melt(El::F, 0.1, 900.0, &ctx(None, 66.0))), (Some(1.7), Some(0.8)));
    assert_eq!((d_fluid_melt(El::Cl, 0.1, 900.0, &ctx(None, 55.0)), d_fluid_melt(El::Cl, 0.1, 900.0, &ctx(None, 66.0))), (Some(3.4), Some(11.1)));
    assert!(d_fluid_melt_info(El::F, 0.1, 900.0, &ctx(None, 55.0)).unwrap().in_range);
    assert!(!d_fluid_melt_info(El::F, 0.9, 900.0, &ctx(None, 55.0)).unwrap().in_range, "0.9 GPa is outside 50-120 MPa");
    // Williams et al. 1995 Table 2 (800 C, 1 kbar): 3.0 at 0.2 mol/kg Cl, 27 at 0.8, 126-160 at 2.4-3.3; none without Cl.
    for (m, d) in [(0.2, 3.0), (0.8, 27.0), (2.4, 126.0), (3.3, 160.0)] {
        let i = d_fluid_melt_info(El::Cu, 0.1, 800.0, &ctx(Some(m), 70.0)).unwrap();
        assert!(rel(i.d, d) < 1e-12 && i.in_range, "{m}: {}", i.d);
    }
    let (a, b) = (d_fluid_melt(El::Cu, 0.1, 800.0, &ctx(Some(1.2), 70.0)).unwrap(), d_fluid_melt(El::Cu, 0.1, 800.0, &ctx(Some(1.6), 70.0)).unwrap());
    assert!(a > 27.0 && b > a && b < 126.0, "{a} {b}");
    // D(Cu) is linear in the fluid's Cl below the first point (Candela & Holland, via Williams) and flagged outside.
    assert!(rel(d_fluid_melt(El::Cu, 0.1, 800.0, &ctx(Some(0.1), 70.0)).unwrap(), 1.5) < 1e-12);
    assert!(!d_fluid_melt_info(El::Cu, 0.1, 800.0, &ctx(Some(0.1), 70.0)).unwrap().in_range);
    assert!(d_fluid_melt(El::Cu, 0.1, 800.0, &ctx(None, 70.0)).is_none());
    // Keppler & Audetat 2025 Table 5: D_Sn = a NaCl_eq; the slopes; 25 wt% NaCl_eq is the top.
    let nacl10 = |c: FluidCtx| c.nacl_eq_wt().unwrap();
    let mut c = ctx(Some(2.0), 70.0);
    c.cl_mol_kg = Some(10.0 * 1000.0 / (58.44 * 90.0));
    assert!(near(nacl10(c), 10.0, 1e-9));
    for (name, a) in SN_SLOPES {
        c.sn_slope = a;
        assert!(near(d_fluid_melt(El::Sn, 0.15, 800.0, &c).unwrap(), 10.0 * a, 1e-9), "{name}");
    }
    assert_eq!(SN_SLOPES.map(|s| s.1), [0.4224, 0.8690, 0.4727, 0.1571]);
    // Zajacz et al.: 5 to 35 wt% salinity: Li 2-50, Zn 2-100, Pb 1-85.
    let at = |sal: f64| {
        let mut c = ctx(None, 70.0);
        c.cl_mol_kg = Some(sal * 1000.0 / (58.44 * (100.0 - sal)));
        c
    };
    for (el, lo, hi) in [(El::Li, 2.0, 50.0), (El::Zn, 2.0, 100.0), (El::Pb, 1.0, 85.0)] {
        assert!(rel(d_fluid_melt(el, 0.2, 800.0, &at(5.0)).unwrap(), lo) < 1e-9);
        assert!(rel(d_fluid_melt(el, 0.2, 800.0, &at(35.0)).unwrap(), hi) < 1e-9);
        assert!(d_fluid_melt_info(el, 0.2, 800.0, &at(20.0)).unwrap().in_range);
        assert!(!d_fluid_melt_info(el, 0.2, 800.0, &at(2.0)).unwrap().in_range);
    }
    // Simon et al. 2007: D_Au(vapour/melt) 15 (S-free mean), for a 2 wt% NaCl eq vapour; a floor above 3 wt%.
    assert_eq!(d_fluid_melt(El::Au, 0.12, 800.0, &at(2.0)), Some(15.0));
    assert!(d_fluid_melt_info(El::Au, 0.12, 800.0, &at(2.0)).unwrap().in_range);
    assert!(!d_fluid_melt_info(El::Au, 0.12, 800.0, &at(20.0)).unwrap().in_range);
    assert_eq!(d_fluid_melt(El::Au, 0.12, 800.0, &ctx(None, 70.0)), Some(15.0), "Au needs no Cl to read");
    // Maner 2017: D_B of the thirteen runs, 0.73-1.83, their mean about 1.2; no Cl needed.
    let db = d_fluid_melt(El::B, 0.2, 750.0, &ctx(None, 70.0)).unwrap();
    println!("D_B(fluid/melt) {db:.3} (runs 0.73-1.83)");
    assert!(db > 1.1 && db < 1.3 && B_FLUID_RUNS.iter().all(|&d| d > 0.73 - 1e-9 && d < 1.83 + 1e-9));
    // No source: Be, Cr, Co, Zr, Ag.
    for el in [El::Be, El::Cr, El::Co, El::Zr, El::Ag] {
        assert!(d_fluid_melt(el, 0.1, 800.0, &at(20.0)).is_none(), "{el:?}");
    }
}

#[test]
fn the_table_has_one_entry_per_element_and_kind() {
    // An element/kind pair with two entries would hide the second: every lookup is by the first.
    let t = table();
    for (i, a) in t.iter().enumerate() {
        for b in &t[i + 1..] {
            assert!(!(a.el == b.el && a.kind == b.kind), "{:?} in {:?} twice", a.el, a.kind);
        }
        // Every entry is from the thirteen and says where it is from.
        assert!(TRACE_ELS.contains(&a.el) && !a.src.is_empty());
    }
    println!("{} sourced (element, mineral) D's", t.len());
    // (58 + the two F entries of the micas, 11-26: Icenhower & London 1997's biotite range and Price 2007's muscovite, both abstracts: trace.rs, fluxes.md 1m)
    assert_eq!(t.len(), 60);
}

#[test]
fn zircon_saturation_follows_boehnke_2013() {
    // Eq. 2: ln D = 10108/T - 1.16 (M - 1) - 1.48, D = 500000 ppm / [Zr]. The extract's own arithmetic
    // (800 C): M 1.4 gives D 1763 and [Zr]sat 284 ppm; M 1.0 gives D 2805 and 178 ppm.
    assert!(rel(zircon_saturation_zr_ppm(1.4, 1073.15), 284.0) < 0.005, "{}", zircon_saturation_zr_ppm(1.4, 1073.15));
    assert!(rel(zircon_saturation_zr_ppm(1.0, 1073.15), 178.0) < 0.005);
    // A hotter or more peralkaline-ish (higher M) melt holds more Zr.
    assert!(zircon_saturation_zr_ppm(1.4, 1173.15) > zircon_saturation_zr_ppm(1.4, 1073.15));
    assert!(zircon_saturation_zr_ppm(1.8, 1073.15) > zircon_saturation_zr_ppm(1.2, 1073.15));
    // M from a rhyolite's oxides (SiO2 75, Al2O3 13, CaO 1, Na2O 3.5, K2O 4.5; the rest 3): 1.33 by hand, inside 0.88-2.09.
    let w = [75.0, 0.1, 13.0, 0.3, 0.7, 0.1, 1.0, 3.5, 4.5, 2.0];
    let m = melt_m_factor(&w);
    println!("M of the rhyolite {m:.3}; zircon saturates at {:.0} ppm Zr at 750 C", zircon_saturation_zr_ppm(m, 1023.15));
    assert!(m > 1.2 && m < 1.5, "{m}");
}

// ---------------------------------------------------------------------------
// The step engine
// ---------------------------------------------------------------------------

#[test]
fn a_step_closes_in_whole_moles_and_follows_rayleigh_for_a_constant_d() {
    // Olivine takes 4% of the melt's mass at each step for 30 steps; its D's are constants.
    let ol = Crystal::of(Kind::Olivine);
    let els = [El::Li, El::Be, El::B, El::Cr, El::Co, El::Zn, El::Zr, El::Cu];
    let mut n = [0i64; N_EL];
    for e in els {
        n[e as usize] = 4_000_000_000;
    }
    let n0 = n;
    let (m0, mut m) = (1.0e9_f64, 1.0e9_f64);
    let mut all_notes = TraceNotes::default();
    for _ in 0..30 {
        let m_cry = 0.04 * m;
        let out = partition_step(&StepIn { n: &n, m_before_g: m, m_after_g: m - m_cry, crystals: &[("ol".to_string(), ol.clone(), m_cry)], fluid_g: 0.0, p_gpa: 1.0, t_c: 1200.0, melt_sio2_wt: 50.0 });
        for e in els {
            let k = e as usize;
            // Whole moles, never more than the melt held, nothing in the fluid.
            assert!(out.to_crystals[k] >= 0 && out.to_crystals[k] <= n[k] && out.to_fluid[k] == 0);
            n[k] -= out.to_crystals[k] + out.to_fluid[k];
        }
        all_notes.absorb(out.notes);
        m -= m_cry;
    }
    let f = m / m0;
    for e in els {
        let k = e as usize;
        let c_over_c0 = (n[k] as f64 / m) / (n0[k] as f64 / m0);
        match d_mineral_melt(e, &ol, 1.0, 1200.0) {
            Some(d) => {
                let want = f.powf(d - 1.0);
                println!("{e:?}: D {d:.4}, C/C0 {c_over_c0:.4}, Rayleigh F^(D-1) {want:.4} (F {f:.4})");
                assert!(rel(c_over_c0, want) < 1e-6, "{e:?}: {c_over_c0} vs {want}");
            }
            None => {
                // No D in olivine: not partitioned, so it stays in the melt: 1/F, flagged.
                println!("{e:?}: no D in olivine, C/C0 {c_over_c0:.4} = 1/F {:.4}", 1.0 / f);
                assert_eq!(n[k], n0[k]);
                assert!(rel(c_over_c0, 1.0 / f) < 1e-12);
                assert!(all_notes.unpartitioned.contains(&(e, "ol".to_string())));
            }
        }
    }
    // The compatible ones deplete, the incompatible ones enrich.
    assert!((n[El::Co as usize] as f64 / m) < (n0[El::Co as usize] as f64 / m0));
    assert!((n[El::Be as usize] as f64 / m) > 2.0 * (n0[El::Be as usize] as f64 / m0));
}

#[test]
fn the_fluid_carries_its_share_and_the_books_close() {
    // A fluid of 1% of the melt's mass leaves with no crystals: Cl first (Cassidy's D_Cl), and then
    // the Cl-dependent D's read the fluid's own Cl.
    let mut n = [0i64; N_EL];
    for (e, v) in [(El::Cl, 3_000_000_000i64), (El::F, 3_000_000_000), (El::Cu, 800_000_000), (El::Li, 900_000_000), (El::Be, 500_000_000), (El::Sn, 100_000_000), (El::Zn, 700_000_000)] {
        n[e as usize] = v;
    }
    let (m, fl) = (1.0e10_f64, 1.0e8_f64);
    let inp = StepIn { n: &n, m_before_g: m, m_after_g: m - fl, crystals: &[], fluid_g: fl, p_gpa: 0.1, t_c: 850.0, melt_sio2_wt: 55.0 };
    let o = partition_step(&inp);
    let x = (m - fl) / m;
    // Cl: D 3.4, all to the fluid; its molality is what the Cl-dependent D's read.
    let cl_out = n[El::Cl as usize] - (n[El::Cl as usize] as f64 * x.powf(3.4)).round() as i64;
    assert_eq!(o.to_fluid[El::Cl as usize], cl_out);
    let m_cl = cl_out as f64 / (fl / 1000.0);
    assert!(rel(o.fluid_cl_mol_kg.unwrap(), m_cl) < 1e-12);
    println!("fluid Cl {m_cl:.3} mol/kg ({:.2} wt% NaCl eq)", FluidCtx::new(Some(m_cl), 55.0).nacl_eq_wt().unwrap());
    let ctx = FluidCtx::new(Some(m_cl), 55.0);
    for e in [El::F, El::Cu, El::Li, El::Sn, El::Zn] {
        let d = d_fluid_melt(e, 0.1, 850.0, &ctx).unwrap();
        let want = n[e as usize] - (n[e as usize] as f64 * x.powf(d)).round() as i64;
        println!("{e:?}: D(fluid/melt) {d:.3}, to the fluid {} of {} mol", o.to_fluid[e as usize], n[e as usize]);
        assert_eq!(o.to_fluid[e as usize], want, "{e:?}");
        assert!(o.to_crystals[e as usize] == 0 && (o.d_eff[e as usize] - d).abs() < 1e-9);
    }
    // Be has no fluid D: it stays (and is flagged); with no crystals either, nothing of it leaves.
    assert_eq!(o.to_fluid[El::Be as usize] + o.to_crystals[El::Be as usize], 0);
    assert!(o.notes.unpartitioned.contains(&(El::Be, "fluid".to_string())));
    // Without Cl in the melt, the chlorine-dependent D's are None: flagged, none leave.
    let mut n2 = n;
    n2[El::Cl as usize] = 0;
    let o2 = partition_step(&StepIn { n: &n2, ..inp });
    assert_eq!(o2.to_fluid[El::Cu as usize], 0);
    assert!(o2.notes.unpartitioned.contains(&(El::Cu, "fluid".to_string())));
    assert!(o2.fluid_cl_mol_kg.is_none());
}

#[test]
fn second_boiling_splits_by_a_batch_equilibrium() {
    let mut n = [0i64; N_EL];
    for (e, v) in [(El::Cl, 2_000_000_000i64), (El::Cu, 800_000_000), (El::F, 1_000_000_000), (El::Be, 5_000_000)] {
        n[e as usize] = v;
    }
    let (m, fl) = (1.0e10_f64, 2.0e8_f64);
    let (to_f, cl, notes) = freeze_split(&n, m, fl, 0.1, 800.0, 70.0);
    // Cl: n D f / (1 - f + D f), D_Cl 11.1 (dacite).
    let f = fl / m;
    let want = (n[El::Cl as usize] as f64 * 11.1 * f / (1.0 - f + 11.1 * f)).round() as i64;
    assert_eq!(to_f[El::Cl as usize], want);
    assert!(rel(cl.unwrap(), want as f64 / (fl / 1000.0)) < 1e-12);
    assert!(to_f[El::Cu as usize] > 0 && to_f[El::F as usize] > 0 && to_f[El::Be as usize] == 0);
    for e in 0..N_EL {
        assert!(to_f[e] <= n[e]);
    }
    assert!(notes.unpartitioned.contains(&(El::Be, "fluid".to_string())));
    // No fluid, no split.
    assert_eq!(freeze_split(&n, m, 0.0, 0.1, 800.0, 70.0).0, [0i64; N_EL]);
}

// ---------------------------------------------------------------------------
// Seed 22's arc melt through crust v1
// ---------------------------------------------------------------------------

fn seed22() -> (ArcParcel, MeltPath, SeedSource) {
    let c = Cosmos::of_with(22, Disc::Sossi2022);
    let b = &c.bodies[c.home.index];
    let ox = mantle::silicate_oxides(b);
    let (heat, g_milli) = (c.home.heat as f64, c.home.gravity as f64);
    let tp = ridge::ambient_t_p_c(heat);
    let rs = ridge::Settings::default().on_gravity(g_milli);
    let rp = ridge::parcel(tp, ridge::H2O_MOR_PPM, &ox, 1.0e18, &rs);
    let wedge_src = quench::glass_oxides(&rp.residue).anhydrous();
    let wedge = Wedge::default();
    // The arc's primary melt carries the traces itself now (`arc_parcel_traced`: the residue's
    // mineral D's through the primary-melt law): the seed is the real melt's. The traces' source is the
    // planet's silicate (the stone's ppm, as before: a wedge fed by the undepleted mantle).
    let tr = mantle::silicate_trace_source(b);
    let mut ap = arc_parcel_traced(tp, NICARAGUA_LOSS_80_100, &wedge_src, &tr, &wedge, 1.0e12);
    if !ap.arc.melts() {
        ap = arc_parcel_traced(tp, NICARAGUA_LOSS_80_100, &ox, &tr, &wedge, 1.0e12);
    }
    // Cl is the one engine element the primary-melt path does not carry (no mineral D for it
    // either: perfectly incompatible, flagged): it is still seeded by batch melting.
    let ppm = vec![(El::Cl, mantle::silicate_stock(b)[El::Cl as usize] as f64 / b.mantle().max(1) as f64 * 1.0e6)];
    (ap, MeltPath::default().on_gravity(g_milli), SeedSource { ppm })
}

/// The seed-22 mantle's chlorine (ppm of the stone).
struct SeedSource {
    ppm: Vec<(El, f64)>,
}

/// The arc melt's chlorine (`batch_melt_moles` with no residue phase holding it: D = 0), and the bulk D's
/// and the notes of the traces the primary melt already carries (`primary::TraceTable` at the arc's P and
/// F; `primary::trace_notes`).
fn seed_traces(ap: &mut ArcParcel, src: &SeedSource) -> ([f64; N_EL], TraceNotes) {
    let (p_gpa, t_c) = (ap.arc.p_gpa, ap.arc.t_melt_c);
    let melt_g = quench::glass_mass_g(&ap.melt);
    let (mol, _, mut notes) = batch_melt_moles(&src.ppm, ap.arc.f, &[], p_gpa, t_c, melt_g);
    for e in 0..N_EL {
        ap.melt.el[e] += mol[e];
    }
    let mut dbulk = [0.0; N_EL];
    let d = crate::world::chem::primary::TraceTable::new(crate::world::chem::primary::Sets::DEFAULT).d(p_gpa, ap.arc.f);
    for (j, e) in crate::world::chem::trace::TRACE_ELS.iter().enumerate() {
        dbulk[*e as usize] = d[j];
    }
    notes.absorb(crate::world::chem::primary::trace_notes(p_gpa, t_c, crate::world::chem::primary::Sets::DEFAULT));
    (dbulk, notes)
}

fn run22() -> (Differentiation, [f64; N_EL], TraceNotes, ArcParcel) {
    let (mut ap, path, src) = seed22();
    let (dbulk, snotes) = seed_traces(&mut ap, &src);
    let d = differentiate_melt(&ap, &path).expect("seed 22 differentiates");
    (d, dbulk, snotes, ap)
}

#[test]
fn seed_22_arc_melt_through_crust_v1_partitions_its_traces() {
    let (d, dbulk, snotes, ap) = run22();
    let show = [El::Li, El::Be, El::B, El::F, El::Zr, El::Cu, El::Sn];
    let m_in = quench::glass_mass_g(&d.input);
    println!("seed 22: melt {:.3e} g, f {:.3}; {} steps, stop {:?}, liquidus {:.0} C, foundered {:.3}, liquid {:.3}", m_in, ap.arc.f, d.steps.len(), d.stop, d.liquidus_c, d.foundered_fraction, d.liquid_fraction);
    println!("primary melt ppm (batch melting of the stone, bulk D of the residue):");
    for e in ENGINE_ELS {
        let n0 = d.input.el[e as usize];
        println!("   {:>2} {:>10.4} ppm ({} mol), bulk D {:.4}", e.sign(), ppm(e, n0, m_in), n0, dbulk[e as usize]);
    }
    let last = d.steps.last().unwrap();
    println!("residual melt at the last step (T {:.0} C, {:.1} kbar, {:.3} of the melt left):", last.t_c, last.p_kbar, last.f_liquid);
    for e in show {
        let n0 = d.input.el[e as usize];
        let c0 = ppm(e, n0, m_in);
        let c = d.residual_ppm(e);
        println!("   {:>2} {:>10.4} ppm  (primary {:.4}; x{:.2})", e.sign(), c, c0, if c0 > 0.0 { c / c0 } else { 0.0 });
    }
    let m_f = d.gases.mass_g();
    println!("the fluid ({:.3e} g: H2O {} mol, CO2 {} mol, S {} mol; Cl at the freezing {:?} mol/kg):", m_f, d.gases.h2o_mol, d.gases.co2_mol, d.gases.s_mol, d.fluid_cl_freeze_mol_kg);
    for e in [El::Cu, El::Sn, El::F, El::Cl, El::Li, El::Zn, El::Pb] {
        let n = d.fluid_traces[e as usize];
        let g = n as f64 * atomic_weight(e).unwrap_or(0.0);
        println!("   {:>2} {:>12} mol = {:>12.1} g = {:>12.2} ppm of the fluid; on the path {} mol; share of the melt's {:.3}", e.sign(), n, g, g / m_f * 1.0e6, d.fluid_traces_on_path[e as usize], n as f64 / d.input.el[e as usize].max(1) as f64);
    }
    {
        let m = melt_m_factor(&last.liquid_wt);
        let sat = zircon_saturation_zr_ppm(m, last.t_c + 273.15);
        println!("zircon (Boehnke 2013 Eq. 2; diagnostic, the melt model has no zircon): the last liquid has M {m:.2}, holds {:.0} ppm Zr, saturates at {sat:.0} ppm at {:.0} C: {}", d.residual_ppm(El::Zr), last.t_c, if d.residual_ppm(El::Zr) > sat { "SATURATED" } else { "undersaturated" });
    }
    println!("unpartitioned in the primary melt (residue phases with no D): {:?}", snotes.unpartitioned_elements().iter().map(|e| e.sign()).collect::<Vec<_>>());
    println!("unpartitioned on the path ({} pairs): {:?}", d.trace_notes.unpartitioned.len(), d.trace_notes.unpartitioned.iter().map(|(e, p)| format!("{}:{}", e.sign(), p)).collect::<Vec<_>>());
    println!("extrapolated D's on the path: {} uses over {:?}", d.trace_notes.extrapolated.len(), {
        let mut v: Vec<String> = d.trace_notes.extrapolated.iter().map(|(e, p, _)| format!("{}:{}", e.sign(), p)).collect();
        v.dedup();
        v
    });
    println!("where the moles of the melt's traces went (share of the input: foundered / kept cumulates / frozen residual / fluid):");
    for e in [El::Li, El::Be, El::B, El::F, El::Cr, El::Co, El::Cu, El::Zn, El::Zr, El::Sn, El::Pb, El::Au, El::Ag] {
        let k = e as usize;
        let n = d.input.el[k].max(1) as f64;
        println!("   {:>2}: {:.3} / {:.3} / {:.3} / {:.3}", e.sign(), d.cumulates_foundered.el[k] as f64 / n, d.cumulates_kept.el[k] as f64 / n, d.liquid.el[k] as f64 / n, d.fluid_traces[k] as f64 / n);
    }
    for e in [El::Cr, El::Co, El::Zn] {
        let c0 = ppm(e, d.input.el[e as usize], m_in);
        println!("   {:>2}: primary {:.1} ppm -> residual {:.2} ppm; foundered cumulates {:.1} ppm of their mass", e.sign(), c0, d.residual_ppm(e), ppm(e, d.cumulates_foundered.el[e as usize], quench::glass_mass_g(&d.cumulates_foundered)));
    }

    // THE BOOK: input = crust + foundered + gases + fluid-borne traces, element by element, in whole moles.
    let fl = d.fluid_elements();
    for e in 0..N_EL {
        assert_eq!(d.crust.el[e] + d.cumulates_foundered.el[e] + fl[e], d.input.el[e], "{:?}", ELS[e]);
        assert!(d.fluid_traces[e] >= 0 && d.fluid_traces_on_path[e] <= d.fluid_traces[e]);
    }
    // Every step: crystals + fluid + melt after = melt before, per engine element.
    let mut before = [0i64; N_EL];
    for e in ENGINE_ELS {
        before[e as usize] = d.input.el[e as usize];
    }
    for s in &d.steps {
        for e in ENGINE_ELS {
            let k = e as usize;
            assert_eq!(before[k], s.trace.melt_mol[k] + s.trace.to_crystals[k] + s.trace.to_fluid[k], "{e:?} at {} C", s.t_c);
            before[k] = s.trace.melt_mol[k];
        }
    }
    // The residual liquid freezes with what is left of them: liquid = last melt - second boiling.
    for e in ENGINE_ELS {
        let k = e as usize;
        let boil = d.fluid_traces[k] - d.fluid_traces_on_path[k];
        assert_eq!(d.liquid.el[k], d.steps.last().unwrap().trace.melt_mol[k] - boil, "{e:?}");
    }
    // The cumulates take their traces: the foundered pile holds the Cr (D 7-54) the melt lost.
    assert!(d.foundered_fraction > 0.0);
    let cr = El::Cr as usize;
    assert!(d.cumulates_foundered.el[cr] + d.cumulates_kept.el[cr] > d.liquid.el[cr], "most of the chromium is in the cumulates");
    // The melt got Be, B, Li more concentrated than the primary melt (D << 1), the compatible Cr less.
    for e in [El::Li, El::Be, El::B] {
        assert!(d.residual_ppm(e) > ppm(e, d.input.el[e as usize], m_in), "{e:?}");
    }
    assert!(d.residual_ppm(El::Cr) < ppm(El::Cr, d.input.el[cr], m_in));
    // Cl, F and Cu reach the fluid.
    assert!(d.fluid_traces[El::Cl as usize] > 0 && d.fluid_traces[El::F as usize] > 0);
}

#[test]
fn seed_22_enrichment_follows_rayleigh_for_the_models_own_bulk_d() {
    let (d, _, _, _) = run22();
    let m_in = quench::glass_mass_g(&d.input);
    let mut f_tot = 1.0;
    let mut n_pred = [0.0f64; N_EL];
    for e in ENGINE_ELS {
        n_pred[e as usize] = d.input.el[e as usize] as f64;
    }
    let mut prev = {
        let mut a = [0i64; N_EL];
        for e in ENGINE_ELS {
            a[e as usize] = d.input.el[e as usize];
        }
        a
    };
    let mut d_min = [f64::INFINITY; N_EL];
    let mut d_max = [0.0f64; N_EL];
    for s in &d.steps {
        f_tot *= s.trace.mass_ratio;
        for e in ENGINE_ELS {
            let k = e as usize;
            // Each step: the melt keeps x^D_eff of its moles, to the mole (rounded once).
            let want = prev[k] as f64 * s.trace.mass_ratio.powf(s.trace.d_eff[k]);
            assert!(near(s.trace.melt_mol[k] as f64, want, 0.5 + 1e-6 * want), "{e:?} at {} C: {} vs {want}", s.t_c, s.trace.melt_mol[k]);
            n_pred[k] *= s.trace.mass_ratio.powf(s.trace.d_eff[k]);
            prev[k] = s.trace.melt_mol[k];
            if prev[k] > 0 {
                d_min[k] = d_min[k].min(s.trace.d_eff[k]);
                d_max[k] = d_max[k].max(s.trace.d_eff[k]);
            }
        }
    }
    // The ledger's F is the liquid's: the model's masses are the melt's.
    let f_liq = d.steps.last().unwrap().liquid_mass_g / (d.steps[0].liquid_mass_g / d.steps[0].f_liquid);
    println!("F: ledger {f_tot:.5}, liquid {f_liq:.5} (steps {})", d.steps.len());
    assert!(rel(f_tot, f_liq) < 1e-4, "{f_tot} vs {f_liq}");
    // C/C0 = F^(D - 1) for the path's integrated bulk D (the Rayleigh law with D constant on each step).
    for e in [El::Be, El::B, El::Li, El::Zr, El::F, El::Cu, El::Sn] {
        let k = e as usize;
        let c_over_c0 = (prev[k] as f64 / d.steps.last().unwrap().liquid_mass_g) / (d.input.el[k] as f64 / (d.steps[0].liquid_mass_g / d.steps[0].f_liquid));
        let d_bar = 1.0 + c_over_c0.ln() / f_tot.ln();
        println!("{e:?}: C/C0 {c_over_c0:.3} at F {f_tot:.3}: bulk D {d_bar:.4} (steps {:.4}..{:.4}); 1/F {:.3}", d_min[k], d_max[k], 1.0 / f_tot);
        // The integrated bulk D lies between the steps' own (Rayleigh with a varying D is its mean).
        assert!(d_bar >= d_min[k] - 5e-3 && d_bar <= d_max[k] + 5e-3, "{e:?}: {d_bar} outside {}..{}", d_min[k], d_max[k]);
        // The rounded moles follow the unrounded product to the accumulated rounding.
        assert!(near(prev[k] as f64, n_pred[k], 0.5 * d.steps.len() as f64 + 1e-6 * n_pred[k]), "{e:?}: {} vs {}", prev[k], n_pred[k]);
        // The incompatible ones (D < 1 throughout) are bounded by the Rayleigh laws of their extremes.
        if d_max[k] < 1.0 {
            assert!(c_over_c0 >= f_tot.powf(d_max[k] - 1.0) * (1.0 - 5e-3) && c_over_c0 <= f_tot.powf(d_min[k] - 1.0) * (1.0 + 5e-3), "{e:?}");
        }
    }
    let _ = m_in;
}

#[test]
fn switching_the_traces_off_leaves_the_major_elements_alone() {
    let (mut ap, path, src) = seed22();
    seed_traces(&mut ap, &src);
    // 11-26: F, B and Li are now real fluxes in the melt model (EqOpts::fluxes) and gem minerals
    // take them out (MeltPath::gems), so with those on, the traces legitimately move the majors.
    // The invariant held here is the bookkeeping one: with the flux physics and the gem takes off,
    // carrying the traces changes nothing in the majors.
    let path = MeltPath { fluxes: false, gems: false, ..path.clone() };
    let on = differentiate_melt(&ap, &path).unwrap();
    let off = differentiate_melt(&ap, &MeltPath { traces: false, ..path.clone() }).unwrap();
    assert_eq!(on.steps.len(), off.steps.len());
    for (a, b) in on.steps.iter().zip(&off.steps) {
        assert_eq!(a.liquid_wt, b.liquid_wt);
        assert_eq!(a.crystal_el, b.crystal_el);
        assert_eq!(a.founders, b.founders);
    }
    for e in HANDLED.iter().filter(|&&e| e != El::O) {
        assert_eq!(on.crust.el[*e as usize], off.crust.el[*e as usize], "{e:?}");
    }
    // The oxygen differs only by the oxide oxygen that goes with the chromium the crust holds (Cr2O3: 1.5 per Cr).
    let (o, cr) = (El::O as usize, El::Cr as usize);
    let (d_o, d_cr) = (on.crust.el[o] - off.crust.el[o], on.crust.el[cr] - off.crust.el[cr]);
    println!("traces on/off: crust Cr {} / {} mol, O differs by {d_o} (1.5 x dCr = {})", on.crust.el[cr], off.crust.el[cr], 1.5 * d_cr as f64);
    assert!((d_o as f64 - 1.5 * d_cr as f64).abs() <= 2.0, "{d_o} vs {d_cr}");
    // With the traces off nothing is carried by a fluid; D = 1 by mass moves them with the crystals.
    assert!(off.fluid_traces.iter().all(|&n| n == 0));
    assert!(off.trace_notes.unpartitioned.is_empty());
    println!("traces off: foundered Li/Be/Cu moles {} {} {}; on: {} {} {}", off.cumulates_foundered.el[El::Li as usize], off.cumulates_foundered.el[El::Be as usize], off.cumulates_foundered.el[El::Cu as usize], on.cumulates_foundered.el[El::Li as usize], on.cumulates_foundered.el[El::Be as usize], on.cumulates_foundered.el[El::Cu as usize]);
}

// ---------------------------------------------------------------------------
// The sulphide/silicate-melt D's of mantle melting (11-26)
// ---------------------------------------------------------------------------
// Kiseeva, Fonseca & Smythe 2017 (Elements 13:111) Table 1 (trace-partitioning.md G1.1): sulphide
// melt/silicate melt D at 1.5 GPa, 1400 C, FeS-saturated, by the silicate's FeO (andesite 6-9,
// basalt 8-11, komatiite 10-14 wt%): Pb 41-62 / 33-46 / 25-37, Ag 530-700 / 460-580 / 370-490,
// Cu 420-560 / 360-460 / 290-390, Co 56-86 / 45-63 / 34-50; the Pb fit log D = -1.09 log FeO + 2.64
// (R2 0.96); Au 4100-11200 (mean 6300) at 1 atm 1200 C; Zhang & Li 2025: Zn 0.3-7.

#[test]
fn the_sulphide_d_s_are_kiseeva_s_table_1_at_each_columns_middle() {
    // Each column's own FeO middle (7.5, 9.5, 12) lies inside that column's printed range.
    let bands: [(El, [(f64, f64); 3]); 3] = [
        (El::Cu, [(420.0, 560.0), (360.0, 460.0), (290.0, 390.0)]),
        (El::Ag, [(530.0, 700.0), (460.0, 580.0), (370.0, 490.0)]),
        (El::Co, [(56.0, 86.0), (45.0, 63.0), (34.0, 50.0)]),
    ];
    for (e, b) in bands {
        for (k, feo) in [7.5, 9.5, 12.0].iter().enumerate() {
            let i = d_sulphide_melt_info(e, *feo).unwrap();
            assert!(i.d >= b[k].0 && i.d <= b[k].1, "{e:?} at FeO {feo}: {} outside {:?}", i.d, b[k]);
            assert!(i.in_range && i.src.contains("Kiseeva"));
        }
        // D falls as the silicate's FeO rises (the paper: "falls as silicate FeO rises").
        let d: Vec<f64> = [6.0, 8.0, 10.0, 12.0, 14.0].iter().map(|f| d_sulphide_melt(e, *f).unwrap()).collect();
        assert!(d.windows(2).all(|w| w[1] <= w[0]), "{e:?}: {d:?}");
    }
    // Pb: the fit, against the basalt column (33-46) at FeO 8 to 11 (the source's own check: 8 wt% gives 45, 11 wt% gives 32).
    let (a, b) = (d_sulphide_melt(El::Pb, 8.0).unwrap(), d_sulphide_melt(El::Pb, 11.0).unwrap());
    println!("D_Pb sulphide/melt: FeO 8 {a:.1} (source 45), FeO 11 {b:.1} (source 32)");
    assert!((a - 45.0).abs() < 1.5 && (b - 32.0).abs() < 1.5);
    // Au: the printed mean, flagged as outside the mantle's pressure; Zn: the source says caution.
    let au = d_sulphide_melt_info(El::Au, 9.5).unwrap();
    assert_eq!(au.d, 6300.0);
    assert!(!au.in_range);
    let zn = d_sulphide_melt_info(El::Zn, 9.5).unwrap();
    assert!(zn.d > 0.3 && zn.d < 7.0 && !zn.in_range);
    // Outside the three columns' FeO the end value is held and the D is flagged.
    assert!(!d_sulphide_melt_info(El::Cu, 3.0).unwrap().in_range);
    assert_eq!(d_sulphide_melt(El::Cu, 3.0), d_sulphide_melt(El::Cu, 7.5));
    // Sn: no sulphide/silicate D in any source read; the non-chalcophiles have none either.
    for e in [El::Sn, El::Li, El::Be, El::B, El::F, El::Cr, El::Zr] {
        assert!(d_sulphide_melt_info(e, 9.5).is_none(), "{e:?}");
    }
}
