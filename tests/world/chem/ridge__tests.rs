use super::*;
use crate::world::chem::{mantle, name};
use crate::world::cosmos::{Cosmos, Disc};
use crate::world::matter::{ELS, N_MAJOR};

// Where the numbers come from (every one below is in a source file under
// source notes: , quoted there with its page):
//  - ridge-crust.md: McKenzie, Jackson & Priestley 2005 (EPSL 233: 337):
//    12.5 C per km of crust, T_P 1315 C -> 7.0 km, uncertainty +/- 6 C
//    (p. 342), observed crust 7.1 +/- 0.8 km (p. 338), T_P 1408 C -> 16 km
//    (p. 344). Asimow, Dixon & Langmuir 2004 (G-cubed 5, Q01E16): T_P 1380 C
//    (50 ppm H2O) for 7 km; +4 km needs >= 75 C dry; 50 -> 700 ppm H2O adds
//    ~1 km (7.5 -> 8.4) at 1380 C. Su & Buck 1993 p. 12191: mean melt
//    fraction "about 10%", melting begins deeper than 60 km. Herzberg et al.
//    2007: ambient ridge mantle T_P 1280-1400 C.
//  - morb-mean.md: the MORB means are COMPUTED by that file's author from the
//    open EarthChem tables (Jenner & O'Neill 2012 table S2; Gale et al. 2011
//    master glass sheet), NOT printed means of a paper; each is a mean and a
//    sample SD of glass analyses (sections B, C). The source rock for Earth's
//    ridge is Hacker 2008 Table 1's DMM row (Workman & Hart 2005), printed to
//    0.1 wt% (TiO2 0.1, Na2O 0.2, K2O 0.0: rounded, so the model's Ti, Na and
//    K are biased by the rounding); its Cr2O3 and MnO are not in that row and
//    are McDonough & Sun 1995's primitive mantle's (mcdonough-sun1995.md), a
//    judgment. The primitive mantle itself is run beside it.
//  - tp-vs-heat.md: T_P = 1350 C x heat^(1/6.52) (Korenaga 2006 Fig. 1).

fn near(a: f64, b: f64, tol: f64) -> bool {
    (a - b).abs() <= tol
}

fn set() -> Settings {
    Settings::default()
}

/// Hacker 2008 Table 1, DMM (Workman & Hart 2005), with Cr2O3 and MnO from the
/// primitive mantle.
fn dmm() -> Oxides {
    Oxides::from_pairs(&[
        (Ox::SiO2, 44.7),
        (Ox::TiO2, 0.1),
        (Ox::Al2O3, 4.0),
        (Ox::Cr2O3, 0.384),
        (Ox::FeO, 8.2),
        (Ox::MnO, 0.135),
        (Ox::MgO, 38.7),
        (Ox::CaO, 3.2),
        (Ox::Na2O, 0.2),
        (Ox::K2O, 0.0),
    ])
}

/// McDonough & Sun 1995 primitive mantle (the mantle tests' numbers).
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

fn seed22() -> (Oxides, f64, f64) {
    let c = Cosmos::of_with(22, Disc::Sossi2022);
    (mantle::silicate_oxides(&c.bodies[c.home.index]), c.home.heat as f64, c.home.gravity as f64)
}

fn row(ox: &Oxides) -> String {
    oxide_rows(ox).iter().map(|(o, v)| format!("{}={:.2}", o.name(), v)).collect::<Vec<_>>().join(" ")
}

// ---------------------------------------------------------------------------
// The column and the crust
// ---------------------------------------------------------------------------

#[test]
fn a_cold_mantle_makes_no_crust_and_a_hot_one_more() {
    let s = set();
    let cold = ridge(1000.0, H2O_MOR_PPM, &pm(), &s);
    assert!(!cold.melts);
    assert_eq!(cold.crust_km, 0.0);
    let mut last = 0.0;
    let mut t = 1250.0;
    while t <= 1500.0 {
        let k = crust_km(t, H2O_MOR_PPM, &s);
        assert!(k > last, "T_P {t}: {k} km is not more than {last}");
        last = k;
        t += 25.0;
    }
}

#[test]
fn the_crust_is_the_column_times_mean_f_times_the_density_ratio() {
    // h_c = (rho_m / rho_c) H_0 Fbar (module doc, item 2): the same number
    // through the pressure integral and through the column's height.
    let s = set();
    for tp in [1300.0, 1350.0, 1450.0] {
        let r = ridge(tp, H2O_MOR_PPM, &pm(), &s);
        let by_column = r.column_km * r.mean_f * RHO_MANTLE / s.rho_crust;
        assert!(near(r.crust_km, by_column, 1e-6 * r.crust_km), "T_P {tp}: {} vs {}", r.crust_km, by_column);
        // The base of the crust is where the crust's own weight puts it.
        let p_top = s.rho_crust * s.gravity * r.crust_km * 1.0e3 * 1.0e-9;
        assert!(near(r.p_top_gpa, p_top, 1e-9));
        // The column was not cut short at the rise's start.
        assert!(r.p_onset_gpa < s.p_deep_gpa - 1.0, "T_P {tp}: onset {} GPa", r.p_onset_gpa);
        assert!(r.f_max > r.mean_f && r.mean_f > 0.0);
    }
}

#[test]
fn the_regime_changes_the_pooled_melt_not_the_crust() {
    let tri = set();
    let mut col = set();
    col.regime = Regime::Column;
    let (a, b) = (ridge(1315.0, H2O_MOR_PPM, &dmm(), &tri), ridge(1315.0, H2O_MOR_PPM, &dmm(), &col));
    assert_eq!(a.crust_km, b.crust_km);
    assert_eq!(a.mean_f, b.mean_f);
    println!("triangle primary {}", row(&a.primary));
    println!("column   primary {}", row(&b.primary));
    // The triangle weights the deep, small melts more: more Na2O and TiO2
    // (incompatible), less SiO2 than the single column's pool.
    assert!(a.primary.get(Ox::Na2O) > b.primary.get(Ox::Na2O));
    assert!(a.primary.get(Ox::TiO2) > b.primary.get(Ox::TiO2));
    assert!(a.primary.get(Ox::SiO2) < b.primary.get(Ox::SiO2));
    // 32 streamlines are enough: 128 move the pool by under 0.05 wt%.
    let fine = Settings { streamlines: 128, ..set() };
    let c = ridge(1315.0, H2O_MOR_PPM, &dmm(), &fine);
    for o in [Ox::SiO2, Ox::Al2O3, Ox::MgO, Ox::CaO, Ox::Na2O] {
        assert!(near(c.primary.get(o), a.primary.get(o), 0.05), "{o:?}: {} vs {}", c.primary.get(o), a.primary.get(o));
    }
}

#[test]
fn the_step_is_fine_enough() {
    let fine = Settings { dp_gpa: 0.005, ..set() };
    let (a, b) = (crust_km(1315.0, H2O_MOR_PPM, &set()), crust_km(1315.0, H2O_MOR_PPM, &fine));
    println!("crust at 1315 C: {a:.4} km (0.01 GPa step) vs {b:.4} km (0.005)");
    assert!(near(a, b, 0.02));
}

// ---------------------------------------------------------------------------
// Benchmarks against the sources
// ---------------------------------------------------------------------------

#[test]
fn crust_against_mckenzie_and_asimow() {
    let s = set();
    println!("crust (km) by T_P, water 0 / 50 / 125 / 700 ppm:");
    for tp in [1250.0, 1300.0, 1315.0, 1350.0, 1380.0, 1408.0, 1450.0] {
        println!(
            "  T_P {tp:>6.0}: {:>6.2} {:>6.2} {:>6.2} {:>6.2}",
            crust_km(tp, 0.0, &s),
            crust_km(tp, 50.0, &s),
            crust_km(tp, H2O_MOR_PPM, &s),
            crust_km(tp, 700.0, &s)
        );
    }
    // T_P for 7 km. McKenzie: 1315 C, +/- 6 C; Asimow: 1380 C (50 ppm).
    let t125 = t_p_for_crust(7.0, H2O_MOR_PPM, &s);
    let t50 = t_p_for_crust(7.0, 50.0, &s);
    println!("T_P for 7 km: {t125:.1} C at 125 ppm (Katz's MOR water), {t50:.1} C at 50 ppm (Asimow's);");
    println!("  McKenzie 1315 C: off by {:+.1} C (125 ppm) / {:+.1} C (50 ppm);", t125 - 1315.0, t50 - 1315.0);
    println!("  Asimow   1380 C: off by {:+.1} C (125 ppm) / {:+.1} C (50 ppm).", t125 - 1380.0, t50 - 1380.0);
    // Within McKenzie's own stated uncertainty (6 C, p. 342) at the water of
    // Katz's MOR column; and nearer his 1315 C than Asimow's 1380 C at both.
    assert!(near(t125, 1315.0, 6.0), "T_P for 7 km {t125}");
    assert!((t125 - 1315.0).abs() < (t125 - 1380.0).abs());
    assert!((t50 - 1315.0).abs() < (t50 - 1380.0).abs());
    // The observed crust, 7.1 +/- 0.8 km, is a T_P window inside Herzberg
    // et al. 2007's ambient 1280-1400 C.
    let lo = t_p_for_crust(7.1 - 0.8, H2O_MOR_PPM, &s);
    let hi = t_p_for_crust(7.1 + 0.8, H2O_MOR_PPM, &s);
    println!("observed crust 6.3-7.9 km: T_P {lo:.1}-{hi:.1} C (Herzberg ambient 1280-1400 C)");
    assert!(lo >= 1280.0 && hi <= 1400.0);
    // The Earth's nominal ambient T_P (1350 C, Korenaga; Katz's MOR column)
    // gives a thicker crust than observed: printed, not hidden.
    let k1350 = crust_km(T_AMBIENT_EARTH_C, H2O_MOR_PPM, &s);
    println!("at the nominal 1350 C: {k1350:.2} km, {:.1} sd of McKenzie's 7.1 +/- 0.8 km above", (k1350 - 7.1) / 0.8);
}

#[test]
fn the_slope_of_crust_against_temperature() {
    // McKenzie et al. 2005 p. 338: "12.5 C per km". Asimow et al. 2004 as
    // quoted (ridge-crust.md section 2): anhydrous passive flow needs >= 75 C
    // for +4 km (>= 18.75 C/km); McKenzie & Bickle 1988 as quoted there:
    // +3 km for 50 C (16.7 C/km). The sources' stated range is 12.5-18.75;
    // 18.75 is Asimow's lower bound for other models, not a ceiling in the
    // source: asserted as the range, printed against each.
    let s = set();
    let slope = (t_p_for_crust(8.0, H2O_MOR_PPM, &s) - t_p_for_crust(6.0, H2O_MOR_PPM, &s)) / 2.0;
    let dry = (t_p_for_crust(11.0, 0.0, &s) - t_p_for_crust(7.0, 0.0, &s)) / 4.0;
    println!("slope at 7 km: {slope:.1} C/km (125 ppm); dry 7 -> 11 km: {dry:.1} C/km");
    println!(
        "  vs McKenzie 12.5 ({:+.0}%), M&B 16.7 ({:+.0}%), Asimow dry >= 18.75 ({:+.0}%)",
        100.0 * (slope / 12.5 - 1.0),
        100.0 * (slope / 16.7 - 1.0),
        100.0 * (slope / 18.75 - 1.0)
    );
    assert!(slope >= 12.5 && slope <= 18.75, "slope {slope}");
    // McKenzie's second anchor, T_P 1408 C -> 16 km, is an argument that such a
    // T_P is incompatible with the observed crust: the model agrees on
    // incompatibility (above 7.1 + 0.8 km) but does not reach 16 km (printed).
    let k1408 = crust_km(1408.0, H2O_MOR_PPM, &s);
    println!("T_P 1408 C: {k1408:.2} km (McKenzie 16 km: model {:+.1} km: MISS)", k1408 - 16.0);
    assert!(k1408 > 7.9);
}

#[test]
fn water_adds_crust_asimow_says_one_km_the_model_more() {
    // Asimow 2004: 50 -> 700 ppm at 1380 C adds ~1 km (7.5 -> 8.4). Katz's wet
    // tail adds more here: printed as a miss, the sign asserted.
    let s = set();
    let (a, b) = (crust_km(1380.0, 50.0, &s), crust_km(1380.0, 700.0, &s));
    println!("1380 C, 50 -> 700 ppm: {a:.2} -> {b:.2} km (+{:.2}); Asimow 7.5 -> 8.4 (+0.9): MISS by +{:.2} km", b - a, (b - a) - 0.9);
    assert!(b > a);
}

#[test]
fn mean_melt_fraction_and_column_depth_against_su_and_buck() {
    // Su & Buck 1993 p. 12191: mean melting "about 10%" (read as one
    // significant figure, 5-15%), melting begins deeper than 60 km, crust
    // 6-7 km.
    let s = set();
    let r = ridge(t_p_for_crust(7.0, H2O_MOR_PPM, &s), H2O_MOR_PPM, &dmm(), &s);
    let depth_km = r.p_onset_gpa * 1.0e9 / (RHO_MANTLE * s.gravity) * 1.0e-3;
    println!(
        "7 km crust: mean F {:.3}, F at the base {:.3}, melting from {:.1} GPa = {depth_km:.0} km deep, column {:.0} km",
        r.mean_f, r.f_max, r.p_onset_gpa, r.column_km
    );
    assert!(r.mean_f >= 0.05 && r.mean_f <= 0.15);
    assert!(depth_km > 60.0);
    // Katz et al. 2003 [45]: Hirth & Kohlstedt put onset "about 115 km" at
    // 1350 C; printed (a different parameterisation).
    let k = ridge(1350.0, H2O_MOR_PPM, &dmm(), &s);
    println!("1350 C, 125 ppm: onset {:.0} km (Katz / Hirth & Kohlstedt about 115 km)", k.p_onset_gpa * 1.0e9 / (RHO_MANTLE * s.gravity) * 1.0e-3);
}

// ---------------------------------------------------------------------------
// MORB against the open-data means
// ---------------------------------------------------------------------------

/// (oxide, mean, sd) rows of morb-mean.md, in wt%, as printed there.
type Means = [(Ox, f64, f64); 8];

/// Section B: Jenner & O'Neill 2012, spreading ridge, MgO >= 8 wt%, N = 161.
const JENNER_PRIMITIVE: Means = [
    (Ox::SiO2, 50.000, 0.993),
    (Ox::TiO2, 1.069, 0.238),
    (Ox::Al2O3, 16.069, 0.883),
    (Ox::FeO, 9.304, 0.574),
    (Ox::MgO, 8.588, 0.438),
    (Ox::CaO, 12.205, 0.633),
    (Ox::Na2O, 2.252, 0.284),
    (Ox::K2O, 0.084, 0.049),
];
/// Section B: Jenner & O'Neill 2012, all spreading-ridge glasses, N = 497.
const JENNER_RIDGE: Means = [
    (Ox::SiO2, 50.538, 0.904),
    (Ox::TiO2, 1.457, 0.448),
    (Ox::Al2O3, 15.253, 1.057),
    (Ox::FeO, 10.276, 1.406),
    (Ox::MgO, 7.553, 0.947),
    (Ox::CaO, 11.639, 0.821),
    (Ox::Na2O, 2.497, 0.390),
    (Ox::K2O, 0.166, 0.177),
];
/// Section C: Gale et al. EarthChem master glass sheet, non-back-arc, N = 11962.
const GALE_GLASS: Means = [
    (Ox::SiO2, 50.369, 0.852),
    (Ox::TiO2, 1.613, 0.405),
    (Ox::Al2O3, 14.922, 0.967),
    (Ox::FeO, 10.279, 1.549),
    (Ox::MgO, 7.604, 0.931),
    (Ox::CaO, 11.423, 0.820),
    (Ox::Na2O, 2.779, 0.406),
    (Ox::K2O, 0.185, 0.168),
];

/// The model's analysis over the table's eight oxides, rescaled to 100 (the
/// table has no Cr2O3, MnO or P2O5); the means are rescaled the same way.
fn model8(ox: &Oxides) -> Vec<f64> {
    let v: Vec<f64> = GALE_GLASS.iter().map(|(o, _, _)| ox.get(*o)).collect();
    let t: f64 = v.iter().sum();
    v.iter().map(|x| 100.0 * x / t).collect()
}

fn means8(m: &Means) -> Vec<(f64, f64)> {
    let t: f64 = m.iter().map(|(_, v, _)| v).sum();
    m.iter().map(|(_, v, sd)| (100.0 * v / t, 100.0 * sd / t)).collect()
}

/// Print the model beside each row and return z = (model - mean) / SD, by row.
fn z_table(label: &str, morb: &Oxides, rows: &[(&str, &Means)]) -> Vec<Vec<f64>> {
    let model = model8(morb);
    println!("MORB {label}: model vs the open-data means (z = (model - mean) / SD):");
    print!("  {:<6} {:>7}", "oxide", "model");
    for (n, _) in rows {
        print!(" | {:^25}", n);
    }
    println!();
    let mut zs = vec![vec![0.0; 8]; rows.len()];
    for (i, (o, _, _)) in GALE_GLASS.iter().enumerate() {
        print!("  {:<6} {:>7.2}", o.name(), model[i]);
        for (j, (_, m)) in rows.iter().enumerate() {
            let (mean, sd) = means8(m)[i];
            let z = (model[i] - mean) / sd;
            zs[j][i] = z;
            print!(" | {:>7.2} +/-{:>5.2} z{:>+6.1}", mean, sd, z);
        }
        println!();
    }
    zs
}

#[test]
fn morb_oxides_against_the_open_data_means() {
    // The ridge of a 7 km crust (the model's own T_P for it: 1315 C), Earth's
    // MORB source, the triangular regime. Printed for the DMM and the
    // primitive mantle, the triangle and the single column.
    let s = set();
    let tp = t_p_for_crust(7.0, H2O_MOR_PPM, &s);
    let rows: [(&str, &Means); 3] = [("Jenner MgO>=8 N161", &JENNER_PRIMITIVE), ("Jenner ridge N497", &JENNER_RIDGE), ("Gale glass N11962", &GALE_GLASS)];
    let r = ridge(tp, H2O_MOR_PPM, &dmm(), &s);
    println!(
        "T_P {tp:.1} C, crust {:.2} km, mean F {:.3}, olivine off {:.3} (Fo {:.3} -> {:.3}), primary {}",
        r.crust_km, r.mean_f, r.olivine, r.fo_first, r.fo_last, row(&r.primary)
    );
    let z = z_table("DMM source, triangle (default)", &r.morb, &rows);
    println!("  water: primary {:.3} wt% H2O, MORB {:.3} wt% (Herzberg 2007 [37]: normal MORB 0.04-0.20)", r.primary_h2o_wt, r.morb_h2o_wt);
    let mut col = set();
    col.regime = Regime::Column;
    let rc = ridge(tp, H2O_MOR_PPM, &dmm(), &col);
    z_table("DMM source, single column", &rc.morb, &rows);
    let rp = ridge(tp, H2O_MOR_PPM, &pm(), &s);
    z_table("primitive mantle source, triangle", &rp.morb, &rows);
    println!("Hacker 2008 MORB (printed, no SD): SiO2 50.6 TiO2 1.5 Al2O3 15.7 FeO 10.6 MgO 7.6 CaO 11.1 Na2O 2.6 K2O 0.2");

    let names: Vec<&str> = GALE_GLASS.iter().map(|(o, _, _)| o.name()).collect();
    println!("z against the MgO>=8 row, DMM triangle:");
    for (i, n) in names.iter().enumerate() {
        println!("  {n:<6} z {:+.1}  {}", z[0][i], if z[0][i].abs() <= 2.0 { "within 2 SD" } else { "MISS" });
    }
    // Asserted: the oxides within 2 SD of the primitive-glass row (the row at
    // the model's own MgO, 8.5 vs 8.59): MgO, TiO2, FeO and Na2O. K2O is left
    // out of the assertion though it passes: the DMM row prints 0.0, so the
    // model's 0.00 is the rounding, not the melt. The MISSES, printed above and
    // listed in the report, are SiO2 (z -4.9), Al2O3 (+2.4) and CaO (+7.5). They
    // trace to `primary::bulk_d`'s tables, not to this module: the 1.0/1.5 GPa
    // sets' anchors start at F 0.125 (cpx all but gone) and the 5 GPa set at
    // F 0.059, so the ridge's cpx-bearing 1-15% melts take D's that carry too
    // little cpx (CaO and Al2O3 too high, SiO2 too low).
    for (i, n) in names.iter().enumerate() {
        if ["MgO", "TiO2", "FeO", "Na2O"].contains(n) {
            assert!(z[0][i].abs() <= 2.0, "{n}: z {}", z[0][i]);
        }
    }
    // The ten oxides total 100 and the olivine stopped at the plagioclase-in MgO.
    assert!(near(r.morb.total(), 100.0, 1e-9) && near(r.primary.total(), 100.0, 1e-9));
    assert!(near(r.morb.get(Ox::MgO), MGO_PLAG_IN, 0.01));
    assert!(r.primary.get(Ox::MgO) > r.morb.get(Ox::MgO) && r.olivine > 0.0 && r.olivine < 0.3);
    // Olivine in Fe-Mg equilibrium with a MORB-primary melt: Fo about 0.85-0.92.
    assert!(r.fo_first > 0.85 && r.fo_first < 0.92, "Fo {}", r.fo_first);
    // Normal MORB's water, Herzberg et al. 2007 [37]: 0.04-0.20 wt%.
    assert!(r.morb_h2o_wt > 0.04 && r.morb_h2o_wt < 0.20, "H2O {}", r.morb_h2o_wt);
}

#[test]
fn the_morb_is_a_basalt_on_the_tas_diagram() {
    // TAS (Le Bas et al. 1986): the DMM's MORB at 7 km is a basalt. With the
    // triangle its SiO2 is only just over the 45 wt% boundary (printed), so
    // the field is a narrow pass; the single column's has room to spare.
    let s = set();
    let tp = t_p_for_crust(7.0, H2O_MOR_PPM, &s);
    let r = ridge(tp, H2O_MOR_PPM, &dmm(), &s);
    let d = r.morb.anhydrous();
    println!("MORB (DMM, triangle): SiO2 {:.2}, Na2O+K2O {:.2} -> {}", d.get(Ox::SiO2), d.get(Ox::Na2O) + d.get(Ox::K2O), name::tas(&r.morb).name());
    assert_eq!(name::tas(&r.morb), name::Tas::Basalt);
    let mut col = set();
    col.regime = Regime::Column;
    let rc = ridge(tp, H2O_MOR_PPM, &dmm(), &col);
    println!("MORB (DMM, column): SiO2 {:.2} -> {}", rc.morb.anhydrous().get(Ox::SiO2), name::tas(&rc.morb).name());
    assert_eq!(name::tas(&rc.morb), name::Tas::Basalt);
    let (rp, rpc) = (ridge(tp, H2O_MOR_PPM, &pm(), &s), ridge(tp, H2O_MOR_PPM, &pm(), &col));
    println!(
        "primitive mantle: triangle {} (SiO2 {:.2}), column {} (SiO2 {:.2})",
        name::tas(&rp.morb).name(),
        rp.morb.anhydrous().get(Ox::SiO2),
        name::tas(&rpc.morb).name(),
        rpc.morb.anhydrous().get(Ox::SiO2)
    );
}

// ---------------------------------------------------------------------------
// Whole moles
// ---------------------------------------------------------------------------

#[test]
fn the_parcel_conserves_every_element() {
    let s = set();
    for (src, tp) in [(dmm(), 1315.0), (pm(), 1350.0), (dmm(), 1450.0)] {
        let p = parcel(tp, H2O_MOR_PPM, &src, 1.0e9, &s);
        assert!(p.ridge.melts);
        assert!(p.closes(), "T_P {tp}: the parcel's book does not close");
        // The melt is mean_f of the mass, to rounding: Mg moles of the melt
        // against the pooled analysis.
        let mg_melt = p.primary.el[El::Mg as usize] as f64;
        let mg_src = p.source.el[El::Mg as usize] as f64;
        let expect = 1.0e9 * p.ridge.mean_f * p.ridge.primary.get(Ox::MgO) / 100.0 / (aw::MG + aw::O);
        assert!(mg_melt / expect > 0.97 && mg_melt / expect < 1.03, "Mg {mg_melt} vs {expect}");
        assert!(mg_melt < mg_src);
        // The MORB's Si and Ca against its own analysis (rounding only).
        let m_morb = 1.0e9 * p.ridge.mean_f * (1.0 - p.ridge.olivine);
        for (e, o, m) in [(El::Si, Ox::SiO2, Ox::SiO2.molar_mass()), (El::Ca, Ox::CaO, Ox::CaO.molar_mass())] {
            let got = p.morb.el[e as usize] as f64;
            let want = m_morb * p.ridge.morb.get(o) / 100.0 / m;
            assert!(got / want > 0.99 && got / want < 1.01, "{e:?} {got} vs {want}");
        }
        // Olivine holds Mg, Fe, Si and O only; the melt keeps all its Ti, Al, Ca, Na.
        for e in [El::Ti, El::Al, El::Ca, El::Na, El::K, El::Mn, El::Cr] {
            assert_eq!(p.cumulate.el[e as usize], 0, "{e:?} in the olivine");
        }
        assert!(p.cumulate.el[El::Mg as usize] > 0);
        // The MORB's water stays in it; the olivine has none.
        assert_eq!(p.cumulate.el[El::H as usize], 0);
        assert!(p.morb.el[El::H as usize] > 0);
        assert_eq!(p.morb.fe3 + p.residue.fe3 + p.cumulate.fe3, 0);
    }
}

#[test]
fn a_parcel_that_never_melts_is_all_residue() {
    let p = parcel(1000.0, H2O_MOR_PPM, &dmm(), 1.0e6, &set());
    assert!(!p.ridge.melts);
    assert!(p.closes());
    assert_eq!(p.residue, p.source);
    assert!(p.morb.el.iter().all(|&v| v == 0));
}

// ---------------------------------------------------------------------------
// Seed 22
// ---------------------------------------------------------------------------

#[test]
fn ambient_t_p_follows_the_heat() {
    assert!(near(ambient_t_p_c(1000.0), 1350.0, 1e-9));
    assert!(ambient_t_p_c(897.0) < 1350.0 && ambient_t_p_c(1200.0) > 1350.0);
    // Q ~ T^6.52: 10% less heat is 1.6% less T.
    assert!(near(ambient_t_p_c(900.0), 1350.0 * libm::pow(0.9, 1.0 / 6.52), 1e-9));
}

#[test]
fn seed_22s_ridge_from_its_own_sossi_mantle() {
    let (ox, heat, g_milli) = seed22();
    let tp = ambient_t_p_c(heat);
    let s = set().on_gravity(g_milli);
    let r = ridge(tp, H2O_MOR_PPM, &ox, &s);
    println!(
        "seed 22 (Sossi disc): heat {heat}/1000, gravity {g_milli}/1000 -> ambient T_P {tp:.1} C (flagged: Korenaga's whole-mantle Q ~ T^6.52 heat law; the water is Katz's 125 ppm, not the world's)"
    );
    println!("  mantle {}", row(&ox));
    println!(
        "  crust {:.2} km (onset {:.2} GPa, column {:.1} km, mean F {:.3}, F at the base {:.3}); at Earth's gravity the same T_P makes {:.2} km",
        r.crust_km,
        r.p_onset_gpa,
        r.column_km,
        r.mean_f,
        r.f_max,
        crust_km(tp, H2O_MOR_PPM, &set())
    );
    println!("  primary {}  [{}]", row(&r.primary), name::tas(&r.primary).name());
    println!("  MORB    {}  [{}]  olivine off {:.3}, H2O {:.3} wt%", row(&r.morb), name::tas(&r.morb).name(), r.olivine, r.morb_h2o_wt);
    let earth = ridge(tp, H2O_MOR_PPM, &dmm(), &set());
    println!("  (the same T_P on Earth's DMM: {:.2} km, MORB {} [{}])", earth.crust_km, row(&earth.morb), name::tas(&earth.morb).name());
    assert!(r.melts && r.crust_km > 1.0 && r.crust_km < 15.0, "crust {}", r.crust_km);
    // More gravity, thinner crust, for the same melt column in pressure.
    assert!(r.crust_km < crust_km(tp, H2O_MOR_PPM, &set()));
    assert!(near(r.morb.total(), 100.0, 1e-9));
    // Its parcel closes in whole moles.
    let p = parcel(tp, H2O_MOR_PPM, &ox, 1.0e9, &s);
    assert!(p.closes());
}

// ---------------------------------------------------------------------------
// Trace elements through the ridge (11-26)
// ---------------------------------------------------------------------------

/// McDonough & Sun 1995 primitive mantle, ppm by weight, as `mantle__tests`
/// has them (EarthRef GERM's transcription; mcdonough-sun1995.md, ore-metals.md 3c).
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

/// Ocean-ridge basalt glasses, ppm by weight (Au and Ag in ppm too: ng/g / 1000):
/// the mean and sample SD of the spreading-ridge glasses of Jenner & O'Neill 2012
/// (G-cubed 13, Q02005) Table S2 (LA-ICP-MS; EarthChem record 264, CC-BY-NC-SA)
/// with MgO 8-9 wt% (n = 133; Ag n = 66, Au n = 30), the MgO the model's MORB stops
/// olivine fractionation at (8.5). MY COMPUTATION from the authors' open table, as
/// morb-mean.md's major-element means are (that file prints none of the traces):
/// Li 4.73 +- 0.77, Be 0.334 +- 0.097, Cr 340.5 +- 62.8, Co 46.6 +- 2.77, Cu 95.7
/// +- 19.4, Zn 90.1 +- 9.1, Zr 58.7 +- 18.2, Ag 0.027 +- 0.005, Sn 0.819 +- 0.216,
/// Au 2.15 +- 1.51 ppb, Pb 0.356 +- 0.128. The wider set (all 497 ridge glasses,
/// MgO 3.5-9.7) has Li 5.7, Cu 88, Zn 105, Zr 87, Pb 0.51: the spread with MgO is
/// the spread to read the model against. B and F are not in that table.
const MORB_OBS: [(El, f64, f64); 11] = [
    (El::Li, 4.734, 0.765),
    (El::Be, 0.334, 0.097),
    (El::Cr, 340.5, 62.8),
    (El::Co, 46.60, 2.768),
    (El::Cu, 95.73, 19.42),
    (El::Zn, 90.13, 9.148),
    (El::Zr, 58.67, 18.18),
    (El::Ag, 0.0270, 0.005),
    (El::Sn, 0.819, 0.216),
    (El::Au, 0.00215, 0.00151),
    (El::Pb, 0.356, 0.128),
];

/// A parcel's MORB, ppm by weight of its (dry) mass.
fn morb_ppm(p: &Parcel, e: El) -> f64 {
    let m = p.mass_g * p.ridge.mean_f * (1.0 - p.ridge.olivine);
    p.morb.el[e as usize] as f64 * crate::world::chem::phase::atomic_weight(e).unwrap() / m * 1.0e6
}

fn primary_ppm(p: &Parcel, e: El) -> f64 {
    let m = p.mass_g * p.ridge.mean_f;
    p.primary.el[e as usize] as f64 * crate::world::chem::phase::atomic_weight(e).unwrap() / m * 1.0e6
}

#[test]
fn a_traced_ridge_parcel_keeps_every_atom_and_changes_no_oxide() {
    let s = set();
    for (src, tp) in [(pm(), 1350.0), (dmm(), 1315.0), (pm(), 1450.0)] {
        let base = parcel(tp, H2O_MOR_PPM, &src, 1.0e12, &s);
        let tr = parcel_traced(tp, H2O_MOR_PPM, &src, &MS95_PPM, 1.0e12, &s);
        assert!(tr.closes(), "T_P {tp}: the traced parcel's book does not close");
        // Empty trace source: the parcel, exactly.
        assert_eq!(parcel_traced(tp, H2O_MOR_PPM, &src, &[], 1.0e12, &s), base);
        // The traces only ADD entries: every original element's moles are the parcel's.
        for k in 0..N_MAJOR {
            for (a, b) in [(&tr.source, &base.source), (&tr.residue, &base.residue), (&tr.primary, &base.primary), (&tr.morb, &base.morb), (&tr.cumulate, &base.cumulate)] {
                assert_eq!(a.el[k], b.el[k], "element {k}");
            }
        }
        assert_eq!(tr.ridge, base.ridge);
        // Traces: in the source, the melt takes no more than the source holds.
        for e in ELS[N_MAJOR..].iter() {
            let k = *e as usize;
            assert!(tr.source.el[k] > 0, "{e:?} not in the source");
            assert!(tr.primary.el[k] > 0 && tr.primary.el[k] <= tr.source.el[k], "{e:?}");
            assert_eq!(tr.source.el[k], tr.residue.el[k] + tr.primary.el[k]);
            assert_eq!(tr.primary.el[k], tr.morb.el[k] + tr.cumulate.el[k]);
        }
    }
}

#[test]
fn the_traces_of_a_ridge_parcel_beside_the_morb_glasses() {
    // The primitive mantle (the traces of McDonough & Sun 1995) at Earth's ridge: the
    // same oxide source `ridge__tests` uses, so the melting is the one tested above.
    let (tp, s) = (1350.0, set());
    let p = parcel_traced(tp, H2O_MOR_PPM, &pm(), &MS95_PPM, 1.0e12, &s);
    println!("ridge at T_P {tp} C on the primitive mantle: crust {:.2} km, mean F {:.3}, olivine {:.3}", p.ridge.crust_km, p.ridge.mean_f, p.ridge.olivine);
    println!("  el    source   primary      MORB   observed  (sd)       model/obs  z");
    let mut worst = (El::H, 1.0f64);
    for (e, obs, sd) in MORB_OBS {
        let src = p.source.el[e as usize] as f64 * crate::world::chem::phase::atomic_weight(e).unwrap() / 1.0e12 * 1.0e6;
        let (pr, mo) = (primary_ppm(&p, e), morb_ppm(&p, e));
        let r = mo / obs;
        println!("  {:>2} {:>9.4} {:>9.4} {:>9.4} {:>9.4} ({:.4}) {:>9.2} {:>6.1}", e.sign(), src, pr, mo, obs, sd, r, (mo - obs) / sd);
        if e != El::Cr && (r.ln()).abs() > worst.1.ln().abs() {
            worst = (e, r);
        }
    }
    println!("  (B and F: no MORB table here) B {:.3}, F {:.2} ppm in the MORB", morb_ppm(&p, El::B), morb_ppm(&p, El::F));
    println!("  worst non-Cr ratio: {:?} {:.2}", worst.0, worst.1);
}

#[test]
fn the_traces_are_linear_in_the_source_so_the_planets_are_the_primitive_mantles_scaled() {
    // The D's do not depend on the concentration, and melting and Rayleigh are linear in it: the
    // MORB's ppm of a trace scale with the source's ppm, element by element (to the moles'
    // rounding). So the planet's MORB is the primitive mantle's (benchmarked below) times
    // source / primitive mantle, and the spread of the sources IS the spread of the models.
    let s = set();
    let base = parcel_traced(1350.0, H2O_MOR_PPM, &pm(), &MS95_PPM, 1.0e18, &s);
    let scale = [2.0, 0.5, 3.0, 1.0, 0.1, 5.0, 1.0, 2.5, 1.0, 1.0, 4.0, 0.2];
    let scaled: Vec<(El, f64)> = MS95_PPM.iter().zip(scale).map(|((e, c), k)| (*e, c * k)).collect();
    let big = parcel_traced(1350.0, H2O_MOR_PPM, &pm(), &scaled, 1.0e18, &s);
    for ((e, _), k) in MS95_PPM.iter().zip(scale) {
        let (a, b) = (morb_ppm(&base, *e), morb_ppm(&big, *e));
        assert!((b / (a * k) - 1.0).abs() < 1e-5, "{e:?}: {b} vs {}", a * k);
        let (a, b) = (primary_ppm(&base, *e), primary_ppm(&big, *e));
        assert!((b / (a * k) - 1.0).abs() < 1e-5, "{e:?}");
    }
}

#[test]
fn the_morb_traces_against_the_open_glass_means_where_the_source_spread_supports_it() {
    // The primitive mantle (McDonough & Sun 1995) at Earth's ridge against the MORB glasses (MORB_OBS).
    // What the comparison can bear: MORB comes from a mantle already depleted of its
    // incompatible elements (the continents were taken out), so a primitive-mantle source must
    // lie ABOVE the glasses in Li, Be, Zr, Sn, Pb by about the depletion (DMM/PM: Pb 0.023 / 0.15 ppm,
    // Kiseeva et al. 2017's depleted mantle; the model's own ratio below is 4.4, i.e. 0.68 ppm
    // for a DMM 6.5 times thinner against 0.36 observed); Co and Zn are not depleted (DMM = PM
    // to 10-20%), so the model must hit them: Co and Zn within 30%. Cu, Ag and Au are over by the
    // sulphide the crust path does not have: trace.rs leaves out the sulphide/silicate D's of
    // Kiseeva et al. (Cu 540-635, Ag 2000, Au 7000; the mantle's sulphide holds them in the
    // residue), so these three are upper bounds and the direction is the test.
    let p = parcel_traced(1350.0, H2O_MOR_PPM, &pm(), &MS95_PPM, 1.0e18, &set());
    assert!(p.closes());
    let ratio = |e: El| morb_ppm(&p, e) / MORB_OBS.iter().find(|r| r.0 == e).unwrap().1;
    println!("model / observed MORB on the primitive mantle:");
    for (e, _, _) in MORB_OBS {
        if e != El::Cr {
            println!("  {:>2} {:.2}", e.sign(), ratio(e));
        }
    }
    for (e, tol) in [(El::Co, 0.30), (El::Zn, 0.30)] {
        assert!((ratio(e) - 1.0).abs() < tol, "{e:?}: model/obs {:.2}", ratio(e));
    }
    for e in [El::Li, El::Be, El::Zr, El::Sn, El::Pb] {
        let r = ratio(e);
        assert!(r > 1.0 && r < 6.0, "{e:?}: model/obs {r:.2} is not the depletion of the source");
    }
    for e in [El::Cu, El::Ag, El::Au] {
        let r = ratio(e);
        assert!(r > 1.0 && r < 10.0, "{e:?}: model/obs {r:.2}");
    }
    // Olivine: Co is the one trace it holds a lot of (D 2.37): the MORB has less Co than the primary
    // melt, more Li (olivine 0.14), and the cumulate has the Co.
    assert!(morb_ppm(&p, El::Co) < primary_ppm(&p, El::Co));
    assert!(morb_ppm(&p, El::Li) > primary_ppm(&p, El::Li));
    assert!(p.cumulate.el[El::Co as usize] > 0);
    // Cr: the oxides' (a measured D of the same runs, none in olivine): reported, not asserted.
    let cr = |g: &crate::world::chem::layer::Glass, m: f64| g.el[El::Cr as usize] as f64 * 51.9961 / m * 1.0e6;
    println!("Cr (oxide path, no Cr in the olivine or in later cpx and spinel): primary {:.0}, MORB {:.0} ppm vs {:.0} +- {:.0} observed (x{:.1})", cr(&p.primary, p.mass_g * p.ridge.mean_f), cr(&p.morb, p.mass_g * p.ridge.mean_f * (1.0 - p.ridge.olivine)), 340.5, 62.8, cr(&p.morb, p.mass_g * p.ridge.mean_f * (1.0 - p.ridge.olivine)) / 340.5);
}

#[test]
fn seed_22_and_an_earth_analogue_morb_traces_are_printed() {
    use crate::world::cosmos::Disc;
    let ours = std::sync::Arc::new(Cosmos::ours_with(1, Disc::Sossi2022));
    for (name, c) in [("seed 22", Cosmos::of_with(22, Disc::Sossi2022)), ("Earth analogue", ours)] {
        let b = &c.bodies[c.home.index];
        let (ox, ppm) = (mantle::silicate_oxides(b), mantle::silicate_trace_source(b));
        // The Earth analogue's ridge is Earth's (the ambient 1350 C the MORB glasses are of); seed 22's is
        // the planet's own (its fire).
        let tp = if name == "seed 22" { ambient_t_p_c(c.home.heat as f64) } else { T_AMBIENT_EARTH_C };
        let rs = if name == "seed 22" { Settings::default().on_gravity(c.home.gravity as f64) } else { Settings::default() };
        let p = parcel_traced(tp, H2O_MOR_PPM, &ox, &ppm, 1.0e18, &rs);
        println!("{name}: T_P {tp:.0} C, crust {:.2} km, mean F {:.3}, olivine {:.3}", p.ridge.crust_km, p.ridge.mean_f, p.ridge.olivine);
        println!("   el   source   primary      MORB   observed   model/obs");
        assert!(p.ridge.melts && p.closes());
        for (e, c0) in &ppm {
            let src = p.source.el[*e as usize] as f64 * crate::world::chem::phase::atomic_weight(*e).unwrap() / p.mass_g * 1.0e6;
            assert!((src / c0 - 1.0).abs() < 1e-4, "{e:?}");
            let obs = MORB_OBS.iter().find(|r| r.0 == *e).map(|r| r.1);
            println!("   {:>2} {:>8.4} {:>9.4} {:>9.4} {:>9} {:>9}", e.sign(), src, primary_ppm(&p, *e), morb_ppm(&p, *e), obs.map_or("-".to_string(), |o| format!("{o:.4}")), obs.map_or("-".to_string(), |o| format!("{:.2}", morb_ppm(&p, *e) / o)));
            assert!(primary_ppm(&p, *e) > 0.0 && morb_ppm(&p, *e) > 0.0, "{e:?}");
        }
        // Co is neither depleted in the mantle nor held by anything the model lacks (no sulphide takes it): it is the
        // trace the glasses test, and the planets' sources (116-122 ppm against the primitive mantle's 105)
        // must give it within the source spread.
        let r = morb_ppm(&p, El::Co) / 46.6;
        assert!(r > 0.8 && r < 1.5, "{name}: Co model/obs {r:.2}");
    }
}

// ---------------------------------------------------------------------------
// Sulphide in the melting, and the depleted-mantle MORB (11-26)
// ---------------------------------------------------------------------------

/// Salters & Stracke 2004 (G3 5, Q05004) Table 6, "Estimate of the Composition of the Depleted
/// Mantle" (sulphide-dmm.md 7a), ppm by weight: Li 0.70, Be 25 ppb, B 0.060, F 11.0, Co 106,
/// Cu 30, Zn 56, Zr 7.94, Ag 6 ppb, Sn 0.10, Au 1.0 ppb, Pb 23.2 ppb. The source says Cu, Zn, Be are
/// "order of magnitude estimates" from continental-crust ratios and a factor of two uncertainty
/// "can generally be assumed" outside the standard spider set. (Cr, 2500 ppm there, is the
/// oxides': `dmm()`'s Cr2O3 is the primitive mantle's 0.384 wt%.)
const SS04_DMM_PPM: [(El, f64); 12] = [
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

/// The same depleted mantle's S, 119 ppm (Salters & Stracke Table 6, from S/Dy, 25%).
const SS04_DMM_S_PPM: f64 = 119.0;

fn dmm_with_s() -> Vec<(El, f64)> {
    let mut v = SS04_DMM_PPM.to_vec();
    v.push((El::S, SS04_DMM_S_PPM));
    v
}

/// The observed MORB mean and SD of an element of `MORB_OBS`.
fn obs_of(e: El) -> (f64, f64) {
    MORB_OBS.iter().find(|r| r.0 == e).map(|r| (r.1, r.2)).unwrap()
}

#[test]
fn the_depleted_mantle_morb_with_sulphide_against_the_glass_means() {
    // Salters & Stracke's depleted mantle (S 119 ppm) at Earth's ridge, with and without its sulphide,
    // against the Jenner & O'Neill glass means (MORB_OBS, MgO 8-9 wt%) and, from the older test, the
    // primitive mantle without sulphide.
    let (tp, s) = (1350.0, set());
    let with = parcel_traced(tp, H2O_MOR_PPM, &dmm(), &dmm_with_s(), 1.0e18, &s);
    let without = parcel_traced(tp, H2O_MOR_PPM, &dmm(), &SS04_DMM_PPM, 1.0e18, &s);
    let pm_old = parcel_traced(tp, H2O_MOR_PPM, &pm(), &MS95_PPM, 1.0e18, &s);
    assert!(with.closes() && without.closes());
    let sp = with.sulphide.expect("an S in the source switches the sulphide on");
    assert!(without.sulphide.is_none());
    println!("DMM at T_P {tp}: crust {:.2} km, mean F {:.3}, olivine {:.3}; sulphide exhausted at F {:?} (Ding & Dasgupta 4-19%), in {:.0}% of the pooled melt; SCSS {:.0} at the onset, {:.0} at the axis streamline's exhaustion step", with.ridge.crust_km, with.ridge.mean_f, with.ridge.olivine, sp.f_exhausted, 100.0 * sp.exhausted_share, sp.scss_first_ppm, sp.scss_axis_last_ppm);
    println!("  el   source  MORB(PM,no S) MORB(DMM,no S)  MORB(DMM+S)  observed (sd)         x obs: PM  DMM  DMM+S   z(DMM+S)");
    let mut inside = Vec::new();
    for (e, obs, sd) in MORB_OBS {
        if e == El::Cr {
            continue;
        }
        let src = SS04_DMM_PPM.iter().find(|r| r.0 == e).unwrap().1;
        let (a, b, c) = (morb_ppm(&pm_old, e), morb_ppm(&without, e), morb_ppm(&with, e));
        let z = (c - obs) / sd;
        println!("  {:>2} {:>8.4} {:>11.4} {:>14.4} {:>12.4}  {:>8.4} ({:.4})  {:>8.2} {:>5.2} {:>5.2} {:>8.1}", e.sign(), src, a, b, c, obs, sd, a / obs, b / obs, c / obs, z);
        // Within the glass means' own spread (2 SD), or within the factor of two Salters & Stracke
        // say their elements outside the standard spider set are uncertain by.
        let ok = z.abs() < 2.0 || (c / obs < 2.0 && c / obs > 0.5);
        if !ok {
            println!("     MISS: {e:?} model/obs {:.2}, z {:.1}", c / obs, z);
        } else if z.abs() >= 2.0 {
            println!("     {e:?}: {:.1} SD from the glass mean, inside the source's factor of two (x{:.2})", z.abs(), c / obs);
        }
        inside.push((e, ok, z, c / obs));
    }
    for (e, ok, z, r) in &inside {
        assert!(*ok, "{e:?}: model/obs {r:.2} (z {z:.1}) is outside the spread and outside the source's factor of two");
    }
    let r = |p: &Parcel, e: El| morb_ppm(p, e) / obs_of(e).0;
    // The sulphide takes Cu, Ag and Au DOWN from the sulphide-free model, on the same source, toward the glasses.
    for e in [El::Cu, El::Ag, El::Au] {
        assert!(r(&with, e) < r(&without, e), "{e:?}");
    }
    // The non-chalcophiles are untouched by it, to the digit, and Co and Zn to within 1%.
    for e in [El::Li, El::Be, El::B, El::F, El::Zr, El::Sn] {
        assert_eq!(morb_ppm(&with, e), morb_ppm(&without, e), "{e:?}");
    }
    for e in [El::Co, El::Zn] {
        assert!((morb_ppm(&with, e) / morb_ppm(&without, e) - 1.0).abs() < 0.01, "{e:?}");
    }
    // Zr: Salters & Stracke's 7.94 ppm against Workman & Hart's 5.082 (the other DMM): linear in the source.
    println!("  Zr with Workman & Hart's 5.082 ppm DMM instead of 7.94: model/obs {:.2}", r(&with, El::Zr) * 5.082 / 7.94);
    // The sulphide: exhausted inside Ding & Dasgupta's span, S in the MORB near the S/Dy 220 x Dy MORB mean that
    // Arevalo & McDonough derive (1100 ppm), and every S atom accounted for.
    let fe = sp.f_exhausted.expect("119 ppm S is exhausted on this column");
    assert!((0.04..=0.19).contains(&fe), "exhausted at F {fe}");
    let s_morb = morb_ppm(&with, El::S);
    println!("  S: source {SS04_DMM_S_PPM}, primary melt {:.0}, MORB {:.0} ppm (Arevalo & McDonough's derived 1100)", primary_ppm(&with, El::S), s_morb);
    assert!(s_morb > 550.0 && s_morb < 2200.0, "MORB S {s_morb}");
    let (si, re, mo, pr, cu) = (with.source.el[El::S as usize], with.residue.el[El::S as usize], with.morb.el[El::S as usize], with.primary.el[El::S as usize], with.cumulate.el[El::S as usize]);
    assert!(si > 0 && re + pr == si && pr == mo + cu && cu == 0, "S book {si} {re} {pr} {mo} {cu}");
    // The source's S is 119 ppm of the parcel's mass, to a mole.
    let want = (119.0e-6 * 1.0e18 / 32.06_f64).round() as i64;
    assert!((si - want).abs() <= 1, "{si} vs {want}");
    // SCSS of the MORB at Smythe's own MORB application (1230 C, 0.3 GPa, X_FeS 0.7): printed beside its S.
    let morb_raw = primary::source_vector(&with.ridge.morb);
    println!("  the MORB's S {s_morb:.0} ppm against its SCSS {:.0} ppm at 1230 C, 0.3 GPa, X_FeS 0.7 (Smythe 2017: MORB glasses are sulphide-saturated; sulphide saturation after the primary melt is not modelled)", primary::scss_ppm(&morb_raw, 1230.0, 0.3, 0.7));
}

#[test]
fn a_ridge_with_sulphide_changes_only_the_chalcophiles_and_the_sulphur() {
    let s = set();
    let mut src_ppm = SS04_DMM_PPM.to_vec();
    src_ppm.push((El::S, 0.0));
    // An S of 0 is no S.
    assert_eq!(parcel_traced(1350.0, H2O_MOR_PPM, &dmm(), &src_ppm, 1.0e15, &s), parcel_traced(1350.0, H2O_MOR_PPM, &dmm(), &SS04_DMM_PPM, 1.0e15, &s));
    for tp in [1300.0, 1350.0, 1450.0] {
        let a = parcel_traced(tp, H2O_MOR_PPM, &dmm(), &SS04_DMM_PPM, 1.0e15, &s);
        let b = parcel_traced(tp, H2O_MOR_PPM, &dmm(), &dmm_with_s(), 1.0e15, &s);
        assert!(b.closes(), "T_P {tp}");
        assert_eq!(a.ridge, b.ridge);
        // The oxides and the olivine are the same atoms.
        for k in 0..N_MAJOR {
            if k == El::S as usize {
                continue;
            }
            assert_eq!((a.source.el[k], a.primary.el[k], a.morb.el[k], a.cumulate.el[k]), (b.source.el[k], b.primary.el[k], b.morb.el[k], b.cumulate.el[k]), "element {k}");
        }
        // S: in the source, the primary melt and the MORB (olivine takes none); the melt never holds more than the source.
        let k = El::S as usize;
        assert!(b.source.el[k] > 0 && b.primary.el[k] > 0 && b.primary.el[k] <= b.source.el[k]);
        assert_eq!(b.morb.el[k], b.primary.el[k]);
        assert_eq!(b.cumulate.el[k], 0);
        // A hot mantle melts out all of its sulphide; a cold one holds some back.
        let sp = b.sulphide.unwrap();
        println!("T_P {tp}: F mean {:.3}, sulphide exhausted at {:?}, S in the primary melt {:.0} ppm, residue keeps {:.1}% of the S", b.ridge.mean_f, sp.f_exhausted, sp.s_primary_ppm, 100.0 * b.residue.el[k] as f64 / b.source.el[k] as f64);
    }
    // A mantle that never melts: its S stays in the residue.
    let cold = parcel_traced(1000.0, H2O_MOR_PPM, &dmm(), &dmm_with_s(), 1.0e12, &s);
    assert!(!cold.ridge.melts && cold.residue == cold.source && cold.source.el[El::S as usize] > 0 && cold.sulphide.is_none());
}

#[test]
fn seed_22_and_an_earth_analogue_ridges_with_and_without_their_sulphide_are_printed() {
    use crate::world::cosmos::Disc;
    let ours = std::sync::Arc::new(Cosmos::ours_with(1, Disc::Sossi2022));
    for (name, c) in [("seed 22", Cosmos::of_with(22, Disc::Sossi2022)), ("Earth analogue", ours)] {
        let b = &c.bodies[c.home.index];
        let (ox, ppm) = (mantle::silicate_oxides(b), mantle::silicate_trace_source(b));
        // The mantle's S, ppm by weight of the oxides' mass, as `silicate_trace_source` counts the traces
        // (the oxide view's S is an element, wt% of the stone).
        let s_ppm = ox.get(Ox::S) * 1.0e4;
        let tp = if name == "seed 22" { ambient_t_p_c(c.home.heat as f64) } else { T_AMBIENT_EARTH_C };
        let rs = if name == "seed 22" { Settings::default().on_gravity(c.home.gravity as f64) } else { Settings::default() };
        let mut with_s = ppm.clone();
        with_s.push((El::S, s_ppm));
        let before = parcel_traced(tp, H2O_MOR_PPM, &ox, &ppm, 1.0e18, &rs);
        let after = parcel_traced(tp, H2O_MOR_PPM, &ox, &with_s, 1.0e18, &rs);
        assert!(before.closes() && after.closes());
        println!("{name}: T_P {tp:.0} C, mantle S {s_ppm:.1} ppm, crust {:.2} km, mean F {:.3}", after.ridge.crust_km, after.ridge.mean_f);
        if let Some(sp) = after.sulphide {
            println!("   sulphide exhausted at F {:?}, in {:.0}% of the melt; SCSS {:.0} -> {:.0} ppm; S in the primary melt {:.0} ppm, MORB {:.0} ppm", sp.f_exhausted, 100.0 * sp.exhausted_share, sp.scss_first_ppm, sp.scss_axis_last_ppm, sp.s_primary_ppm, morb_ppm(&after, El::S));
        }
        println!("   el    before(primary / MORB)    after(primary / MORB)   observed");
        for e in [El::Cu, El::Ag, El::Au, El::Pb, El::Co, El::Zn] {
            let obs = obs_of(e).0;
            println!("   {:>2}  {:>9.4} / {:>9.4}   {:>9.4} / {:>9.4}   {obs:.4}  (x{:.2} -> x{:.2})", e.sign(), primary_ppm(&before, e), morb_ppm(&before, e), primary_ppm(&after, e), morb_ppm(&after, e), morb_ppm(&before, e) / obs, morb_ppm(&after, e) / obs);
        }
        println!("   S  {:>9} / {:>9}   {:>9.1} / {:>9.1}", "-", "-", primary_ppm(&after, El::S), morb_ppm(&after, El::S));
        for e in [El::Cu, El::Ag, El::Au] {
            assert!(morb_ppm(&after, e) < morb_ppm(&before, e), "{name} {e:?}");
        }
        // Without an S the older numbers stand: no S in any glass.
        assert_eq!(before.source.el[El::S as usize], 0);
        if s_ppm > 0.0 {
            assert!(after.primary.el[El::S as usize] > 0);
        }
    }
}
