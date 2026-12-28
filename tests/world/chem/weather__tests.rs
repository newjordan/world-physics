use super::*;
use crate::world::chem::layer::{Book, Origin};
use crate::world::chem::phase::{molar_mass, name};

// Where the numbers come from, per test: values the sources print
// (source notes: freshwater-carbonate.md, rain.md, basalt-weathering.md,
// weathering-profiles.md, hawaii-tholeiite.md, cia-nesbitt1982.md), or
// arithmetic from those that a test writes out. Benchmark tests print the
// comparison; they assert only what the sources' own scatter supports, and
// say so beside each bound. The benchmarks run with structural settings fixed
// before any run (judgments, not fits): a 1 m thick layer of 1.024 mm grains
// (grain_log2_um 10), 30 % porosity, a 1 km^2 footprint, the water open to the
// atmosphere's 10^-3.5 atm CO2 (rain.md: PHREEQC examples 4 and 5) with 10^-2.5
// as the soil case (Perez-Fodich & Derry's 3000 ppmv), a 20-year step. The
// model's absolute flux is proportional to thickness / grain size, so the
// absolute level means little by itself; the temperature law and the order of
// loss are what the kinetics decide.

const AREA: f64 = 1e6;
const THICK_M: f64 = 1.0;
const LOG_P_AIR: f64 = -3.5;
const LOG_P_SOIL: f64 = -2.5;

fn pw(x: f64) -> f64 {
    libm::pow(10.0, x)
}

fn near(a: f64, b: f64, tol: f64) -> bool {
    (a - b).abs() <= tol
}

fn at(e: El) -> usize {
    e as usize
}

fn layer_of(phases: &[(Phase, i64)]) -> Layer {
    let mut l = Layer::new(Origin::Intruded, 0).with_texture(300, 10);
    for &(p, m) in phases {
        l.add(p, m).unwrap();
    }
    l
}

/// Element totals of layer + reservoir + (optionally) what left, in i128.
fn book(l: &Layer, sol: &[i64; N_EL], out: Option<&[i64; N_EL]>) -> [i128; N_EL] {
    let mut b = Book::of(std::slice::from_ref(l)).unwrap().el;
    for i in 0..N_EL {
        b[i] += sol[i] as i128;
        if let Some(o) = out {
            b[i] += o[i] as i128;
        }
    }
    b
}

fn setting(t_c: f64, runoff_m: f64, log_p: f64, dt: f64) -> Setting {
    Setting { t_k: 273.15 + t_c, runoff_m_per_yr: runoff_m, p_co2_atm: pw(log_p), area_m2: AREA, dt_years: dt }
}

// ---------------------------------------------------------------------------
// The fresh basalt
// ---------------------------------------------------------------------------

/// The crystalline assemblage of a Kilauea summit lava. Murata & Richter 1966
/// (USGS PP 537-A) print the CIPW norm of the Table 3 average (column 7):
/// Q 1.20, Or 3.34, Ab 18.86, An 25.85, Di (Wo 12.18, En 7.10, Fs 4.49), Hy
/// (En 11.20, Fs 7.26), Mt 2.78, Il 5.17, Ap 0.67 wt% (hawaii-tholeiite.md
/// A2). The norm is the crystalline equivalent of the lava, so it is glass-free
/// by construction; it holds no olivine (it is quartz-normative). Each norm
/// component becomes the layer's phases by moles: Di's En and Fs parts are
/// diopside and hedenbergite (one MgSiO3 or FeSiO3 each), Hy's are enstatite
/// and ferrosilite (`phase.rs` writes them per two Si). Per 100 g, in mol.
fn norm_phases() -> Vec<(Phase, f64)> {
    let mgsio3 = 24.305 + 28.085 + 3.0 * 15.999;
    let fesio3 = 55.845 + 28.085 + 3.0 * 15.999;
    vec![
        (Phase::Quartz, 1.20 / molar_mass(Phase::Quartz)),
        (Phase::KFeldspar, 3.34 / molar_mass(Phase::KFeldspar)),
        (Phase::Albite, 18.86 / molar_mass(Phase::Albite)),
        (Phase::Anorthite, 25.85 / molar_mass(Phase::Anorthite)),
        (Phase::Diopside, 7.10 / mgsio3),
        (Phase::Hedenbergite, 4.49 / fesio3),
        (Phase::Enstatite, 11.20 / mgsio3 / 2.0),
        (Phase::Ferrosilite, 7.26 / fesio3 / 2.0),
        (Phase::Magnetite, 2.78 / molar_mass(Phase::Magnetite)),
        (Phase::Ilmenite, 5.17 / molar_mass(Phase::Ilmenite)),
        (Phase::Apatite, 0.67 / molar_mass(Phase::Apatite)),
    ]
}

/// Olivine mass fraction of Kilauea 1959 lava S-5 by MgO balance: the whole
/// lava has 19.52 wt% MgO (Murata & Richter Table 4's whole-lava line,
/// hawaii-tholeiite.md A3), its glass S-5g 10.20; Wright 1971 (PP 735 Table 14
/// caption) gives Kilauea's olivine as Fa13.8, so Fo86.2. Returns (mass
/// fraction, Fo fraction, Fa fraction).
fn olivine_fraction() -> (f64, f64, f64) {
    let (fo, fa) = (0.862, 0.138);
    let m_ol = fo * molar_mass(Phase::Forsterite) + fa * molar_mass(Phase::Fayalite);
    let mgo_ol = fo * 2.0 * (24.305 + 15.999) / m_ol * 100.0;
    ((19.52 - 10.20) / (mgo_ol - 10.20), fo, fa)
}

/// The benchmark layer: the norm assemblage scaled to `THICK_M` of solid over
/// `AREA` (30 % porosity, 1.024 mm grains). With `olivine`, 25.7 wt% of the
/// mass is olivine (S-5's mass balance above) and the rest the norm assemblage:
/// a composite of two measured pieces, not an analysed rock.
fn kilauea(olivine: bool) -> Layer {
    kilauea_thick(olivine, THICK_M)
}

/// `kilauea` scaled to `thick_m` of solid over `AREA`.
fn kilauea_thick(olivine: bool, thick_m: f64) -> Layer {
    let mut w: Vec<(Phase, f64)> = norm_phases();
    if olivine {
        let (x, fo, fa) = olivine_fraction();
        let m_ol = fo * molar_mass(Phase::Forsterite) + fa * molar_mass(Phase::Fayalite);
        // Per 100 g of mixture: (1 - x) of the norm assemblage, x of olivine.
        for e in w.iter_mut() {
            e.1 *= 1.0 - x;
        }
        w.push((Phase::Forsterite, 100.0 * x * fo / m_ol));
        w.push((Phase::Fayalite, 100.0 * x * fa / m_ol));
    }
    let build = |k: f64| {
        let mut l = Layer::new(Origin::Intruded, 0).with_texture(300, 10);
        for &(p, n) in &w {
            l.add(p, (n * k).round() as i64).unwrap();
        }
        l
    };
    let unit = build(1e6);
    build(1e6 * thick_m / unit.thickness_m(AREA).unwrap())
}

fn retained(now: &[i64; N_EL], before: &[i64; N_EL], e: El) -> f64 {
    now[at(e)] as f64 / before[at(e)] as f64
}

// ---------------------------------------------------------------------------
// Equilibria and rain
// ---------------------------------------------------------------------------

#[test]
fn the_constants_at_25c_match_the_printed_values() {
    // freshwater-carbonate.md A1 (printed log K at 25 C, with their tolerances
    // where printed) and D (the lane's recomputation of the same expressions).
    let t = 298.15;
    assert!(near(log_k_henry(t), -1.468, 0.0005), "K_H {}", log_k_henry(t));
    assert!(near(log_k_henry(t), -1.4679, 0.00006));
    assert!(near(pk1(t), 6.351, 0.01) && near(pk1(t), 6.3519, 0.00006), "pK1 {}", pk1(t));
    assert!(near(pk2(t), 10.33, 0.01) && near(pk2(t), 10.3289, 0.00006), "pK2 {}", pk2(t));
    assert!(near(log_kw(t), -14.000, 0.001) && near(log_kw(t), -13.9995, 0.00006), "Kw {}", log_kw(t));
    assert!(near(log_ksp_calcite(t), -8.48, 0.02) && near(log_ksp_calcite(t), -8.4798, 0.00006));
    assert!(near(log_ksp_aragonite(t), -8.336, 0.001) && near(log_ksp_aragonite(t), -8.3361, 0.00006));
    // phreeqc.dat prints -17.09 for dolomite at 25 C; its analytic gives
    // -17.084 (the file's own rounding of the three terms).
    assert!(near(log_ksp_dolomite(t), -17.09, 0.01), "dolomite {}", log_ksp_dolomite(t));
}

#[test]
fn the_temperature_table_of_the_file_is_reproduced() {
    // freshwater-carbonate.md D: pK1, pK2, log K_H, log Kw (WATEQ4F), log Ksp
    // calcite, printed to four places by the lane's script from the typed
    // expressions (so this checks the transcription, not the physics).
    let rows: [(f64, f64, f64, f64, f64, f64); 12] = [
        (0.0, 6.5786, 10.6286, -1.1084, -14.9421, -8.3814),
        (5.0, 6.5163, 10.5544, -1.1921, -14.7322, -8.3942),
        (10.0, 6.4633, 10.4879, -1.2694, -14.5338, -8.4105),
        (15.0, 6.4188, 10.4284, -1.3408, -14.3461, -8.4302),
        (20.0, 6.3819, 10.3756, -1.4069, -14.1682, -8.4533),
        (25.0, 6.3519, 10.3289, -1.4679, -13.9995, -8.4798),
        (30.0, 6.3281, 10.2879, -1.5244, -13.8395, -8.5098),
        (40.0, 6.2974, 10.2217, -1.6249, -13.5431, -8.5797),
        (50.0, 6.2858, 10.1744, -1.7108, -13.2751, -8.6628),
        (60.0, 6.2903, 10.1438, -1.7840, -13.0323, -8.7588),
        (80.0, 6.3382, 10.1256, -1.8987, -12.6121, -8.9886),
        (100.0, 6.4266, 10.1552, -1.9792, -12.2654, -9.2665),
    ];
    for (tc, p1, p2, kh, kw, ksp) in rows {
        let t = tc + 273.15;
        let tol = 6e-5;
        assert!(near(pk1(t), p1, tol), "pK1 at {tc}: {} vs {p1}", pk1(t));
        assert!(near(pk2(t), p2, tol), "pK2 at {tc}: {} vs {p2}", pk2(t));
        assert!(near(log_k_henry(t), kh, tol), "logKH at {tc}: {} vs {kh}", log_k_henry(t));
        assert!(near(log_kw(t), kw, tol), "logKw at {tc}: {} vs {kw}", log_kw(t));
        assert!(near(log_ksp_calcite(t), ksp, tol), "Ksp at {tc}: {} vs {ksp}", log_ksp_calcite(t));
    }
}

#[test]
fn henrys_one_over_t_squared_term_carries_the_sign_the_file_resolved() {
    // The file: with +669365/T^2 the expression returns -1.4679 at 298.15 K,
    // matching the printed -1.468; with the minus sign Table 2 prints it
    // returns -16.53.
    let mut wrong = HENRY;
    wrong[4] = -669365.0;
    assert!(near(analytic(298.15, &wrong), -16.53, 0.01), "{}", analytic(298.15, &wrong));
    assert!(near(log_k_henry(298.15), -1.4679, 0.0001));
}

#[test]
fn debye_huckel_a_and_b_match_the_wateq4f_recomputation_and_the_llnl_table() {
    // freshwater-carbonate.md A2: the lane's recomputation with the FORTRAN
    // (A 0.4911, 0.5093, 0.5459, 0.6007; B 0.3247, 0.3283, 0.3344, 0.3424 at
    // 0.01, 25, 60, 100 C) and llnl.dat's table (A 0.4939, 0.5114, 0.5465,
    // 0.5995; B 0.3253, 0.3288, 0.3346, 0.3421), which the file says agrees to
    // under 0.5 %. The file's own numbers differ by 0.57 % at 0.01 C (0.4911 vs
    // 0.4939), so the bound against llnl is 0.6 %.
    let t_c = [0.01, 25.0, 60.0, 100.0];
    let a_w = [0.4911, 0.5093, 0.5459, 0.6007];
    let b_w = [0.3247, 0.3283, 0.3344, 0.3424];
    let a_l = [0.4939, 0.5114, 0.5465, 0.5995];
    let b_l = [0.3253, 0.3288, 0.3346, 0.3421];
    for i in 0..4 {
        let t = t_c[i] + 273.15;
        assert!(near(dh_a(t), a_w[i], 6e-5), "A at {}: {}", t_c[i], dh_a(t));
        assert!(near(dh_b(t), b_w[i], 6e-5), "B at {}: {}", t_c[i], dh_b(t));
        assert!((dh_a(t) - a_l[i]).abs() / a_l[i] < 0.006, "A vs llnl at {}", t_c[i]);
        assert!((dh_b(t) - b_l[i]).abs() / b_l[i] < 0.006, "B vs llnl at {}", t_c[i]);
    }
}

#[test]
fn davies_is_the_manuals_equation() {
    // PHREEQC manual p. 201: log gamma = -A z^2 (sqrt I / (1 + sqrt I) - 0.3 I);
    // uncharged 0.1 I. By hand at I = 0.01, A = 0.5093: sqrt I = 0.1,
    // 0.1 / 1.1 = 0.090909, - 0.003 = 0.087909; z = 1: -0.044772; z = 2:
    // -0.179088.
    assert!(near(log_gamma_davies(1.0, 0.01, 0.5093), -0.044772, 1e-6));
    assert!(near(log_gamma_davies(2.0, 0.01, 0.5093), -0.179088, 1e-6));
    assert_eq!(log_gamma_neutral(0.01), 0.001);
}

#[test]
fn clean_rain_is_about_ph_5_6() {
    // rain.md: USGS "clean or unpolluted rain has a slightly acidic pH of 5.6"
    // (no pCO2 or T given, one decimal); Gislason et al. 1996: Icelandic rain
    // (mean 5.4) "is about 0.2 pH units lower than the pH of pure water
    // saturated with air at 25 C", i.e. 5.6. The file's own arithmetic with
    // activity coefficients 1: 5.660, 5.41, 4.91 at log pCO2 -3.5, -3.0, -2.0.
    let r = rain(298.15, pw(-3.5));
    assert!((r.ph - 5.6).abs() <= 0.1, "pH {}", r.ph);
    assert!(near(r.ph, 5.660, 0.002), "pH {}", r.ph);
    // Davies at I = 2e-6 moves it by 0.0005; no more, and only upward in H+.
    let r0 = 0.5 * (pk1(298.15) - log_k_henry(298.15) + 3.5);
    assert!(near(r.ph, r0, 0.001) && r.ph < r0 + 1e-9, "pH {} vs closed form {r0}", r.ph);
    assert!(near(rain(298.15, pw(-3.0)).ph, 5.41, 0.002));
    assert!(near(rain(298.15, pw(-2.0)).ph, 4.91, 0.002));
    println!("rain 25 C, 10^-3.5 atm: pH {:.4} (USGS 5.6; file arithmetic 5.660), I {:.2e}", r.ph, r.ionic_strength);
}

#[test]
fn rain_satisfies_every_mass_action_law_and_the_charge_balance() {
    for tc in [0.0, 5.0, 15.0, 25.0, 40.0, 60.0, 90.0] {
        for lp in [-4.0, -3.5, -2.0, 0.0] {
            let t = tc + 273.15;
            let r = rain(t, pw(lp));
            let imb = r.hco3 + 2.0 * r.co3 + r.oh - r.h;
            assert!(imb.abs() <= 1e-9 * r.h.max(1e-12), "charge at {tc} C, {lp}: {imb:e}");
            // Mass action, with the activity coefficients at the reported I.
            let l1 = log_gamma_davies(1.0, r.ionic_strength, dh_a(t));
            let g1 = pw(l1);
            let g2 = pw(4.0 * l1);
            let g0 = pw(log_gamma_neutral(r.ionic_strength));
            let a_h = pw(-r.ph);
            assert!((a_h / g1 - r.h).abs() <= 1e-9 * r.h);
            let a_co2 = r.co2_aq * g0;
            assert!((a_co2 / (pw(log_k_henry(t)) * pw(lp)) - 1.0).abs() < 1e-9, "Henry at {tc} C");
            assert!(((a_h * r.hco3 * g1) / a_co2 / pw(-pk1(t)) - 1.0).abs() < 1e-8, "K1 at {tc} C");
            assert!(((a_h * r.co3 * g2) / (r.hco3 * g1) / pw(-pk2(t)) - 1.0).abs() < 1e-8, "K2 at {tc} C");
            assert!(((a_h * r.oh * g1) / pw(log_kw(t)) - 1.0).abs() < 1e-8, "Kw at {tc} C");
        }
    }
}

#[test]
fn rain_is_more_acid_when_the_air_holds_more_co2_and_colder_water_is_more_acid() {
    let mut last = 99.0;
    for lp in [-4.5, -4.0, -3.5, -3.0, -2.0, -1.0, 0.0] {
        let ph = rain(298.15, pw(lp)).ph;
        assert!(ph < last);
        last = ph;
    }
    // Pure CO2 water: [H+]^2 = K1 K_H p, so 0 C is 0.07 pH below 25 C at
    // 10^-3.5 (closed form 5.5935 vs 5.6599).
    assert!(near(rain(273.15, pw(-3.5)).ph, 5.5935, 0.001));
    assert!(rain(273.15, pw(-3.5)).ph < rain(298.15, pw(-3.5)).ph);
}

#[test]
fn air_saturated_water_at_0c_carries_gislasons_1_66_mg_per_l_of_carbon() {
    // rain.md section 4 (Gislason et al. 1996 pp. 860-861): "The total
    // dissolved carbon concentration in precipitation is calculated assuming
    // air saturation of pure water at 0 C, cast in terms of HCO3 (1.66
    // mg/l)". The paper's pCO2 is not printed; the air's was 280 ppm before
    // industry and about 360 ppm in the 1990s, so 1.66 must lie between what
    // the model gives at those two.
    let hco3_g_per_mol = aw::H + 12.011 + 3.0 * aw::O;
    let dic_mg = |ppm: f64| {
        let r = rain(273.15, ppm * 1e-6);
        (r.co2_aq + r.hco3 + r.co3) * hco3_g_per_mol * 1000.0
    };
    let (lo, mid, hi) = (dic_mg(280.0), dic_mg(316.2), dic_mg(360.0));
    println!("0 C DIC as HCO3: {lo:.3} (280 ppm), {mid:.3} (10^-3.5), {hi:.3} (360 ppm) mg/kg vs Gislason's 1.66");
    assert!(lo <= 1.66 && 1.66 <= hi);
}

#[test]
fn alkaline_water_open_to_air_solves_the_charge_balance() {
    // 1 meq/kg of alkalinity at 25 C and 10^-3.5 atm: all bicarbonate, pH from
    // pK1 - log K_H + 3.5 + log a(HCO3-) (about 8.3), and the balance holds.
    let r = speciate(298.15, pw(-3.5), 1e-3, Some(1.5e-3));
    assert!(near(r.hco3 + 2.0 * r.co3 + r.oh - r.h, 1e-3, 1e-12));
    let g1 = pw(log_gamma_davies(1.0, 1.5e-3, dh_a(298.15)));
    let ph_hand = pk1(298.15) - log_k_henry(298.15) + 3.5 + libm::log10(r.hco3 * g1);
    assert!(near(r.ph, ph_hand, 1e-3), "{} vs {ph_hand}", r.ph);
    assert!(r.ph > 8.2 && r.ph < 8.4, "{}", r.ph);
    // Zero alkalinity is rain.
    assert!(near(speciate(298.15, pw(-3.5), 0.0, None).ph, rain(298.15, pw(-3.5)).ph, 1e-12));
}

// ---------------------------------------------------------------------------
// Area, routes
// ---------------------------------------------------------------------------

#[test]
fn a_moles_surface_is_a_spheres_area_over_its_volume_times_the_molar_volume() {
    // Forsterite, 1 mm: 6 / 1e-3 m^-1 x 43.66 cm3 x 1e-6 m3/cm3 = 0.26196 m2.
    assert!(near(area_per_mol(Phase::Forsterite, 1e-3).unwrap(), 0.26196, 1e-9));
    // Halving the grain doubles it; a phase with no molar volume has none.
    assert!(near(area_per_mol(Phase::Forsterite, 0.5e-3).unwrap(), 0.52392, 1e-9));
    assert!(area_per_mol(Phase::Opal, 1e-3).is_none());
    let l = layer_of(&[]).with_texture(0, 10);
    assert!(near(grain_m(&l), 1.024e-3, 1e-12));
    assert!(near(grain_m(&l.with_texture(0, 0)), 1e-6, 1e-15));
}

#[test]
fn the_route_table_names_real_reactions_that_consume_their_phase() {
    for p in route_phases() {
        let (per, aq) = route_stoich(p).unwrap_or_else(|| panic!("{p:?}"));
        assert!(per > 0, "{p:?}");
        // Net ferrous iron never leaves in solution: every iron route ends in
        // goethite or hematite. And Al never leaves either.
        assert_eq!(aq[Aq::Fe2 as usize] + aq[Aq::Fe3 as usize], 0, "{p:?} leaves iron dissolved");
        assert_eq!(aq[Aq::Al3 as usize] + aq[Aq::AlOH4 as usize], 0, "{p:?} leaves aluminium dissolved");
    }
    for p in [
        Phase::Opal,
        Phase::Smectite,
        Phase::Illite,
        Phase::Organic,
        Phase::Ilmenite,
        Phase::Apatite,
        Phase::Sylvite,
        Phase::Pyrite,
        Phase::Gibbsite,
        Phase::Goethite,
        Phase::Hematite,
    ] {
        assert!(!weathers(p), "{p:?}");
    }
    for p in [Phase::Forsterite, Phase::Albite, Phase::Calcite, Phase::Kaolinite, Phase::Magnetite] {
        assert!(weathers(p), "{p:?}");
    }
}

#[test]
fn plagioclase_rows_follow_the_names_of_the_iugs_divisions() {
    assert_eq!(plagioclase_row(0.0), Mineral::Albite);
    assert_eq!(plagioclase_row(0.2), Mineral::Oligoclase);
    assert_eq!(plagioclase_row(0.4), Mineral::Andesine);
    assert_eq!(plagioclase_row(0.564), Mineral::Labradorite);
    assert_eq!(plagioclase_row(0.8), Mineral::Bytownite);
    assert_eq!(plagioclase_row(1.0), Mineral::Anorthite);
    // The benchmark's plagioclase (the norm's An 25.85 to Ab 18.86 by mole) is
    // a labradorite.
    let w = norm_phases();
    let ab = w.iter().find(|e| e.0 == Phase::Albite).unwrap().1;
    let an = w.iter().find(|e| e.0 == Phase::Anorthite).unwrap().1;
    assert_eq!(plagioclase_row(an / (an + ab)), Mineral::Labradorite);
}

// ---------------------------------------------------------------------------
// The box: exactness
// ---------------------------------------------------------------------------

#[test]
fn the_book_is_exact_over_a_long_run() {
    // Layer + reservoir + export identical before and after, per element, in
    // i128, over 200 kyr of the olivine basalt with every route active.
    let mut l = kilauea(true);
    let set = setting(16.0, 1.612, LOG_P_AIR, 100.0);
    let years = 200_000.0;
    let mut sol = feed(&set, years);
    let before = book(&l, &sol, None);
    let ex = weather(&mut l, &mut sol, &set, years).unwrap();
    assert!(ex.stop.is_none());
    assert_eq!(ex.steps, 2000);
    let after = book(&l, &sol, Some(&ex.out));
    assert_eq!(before, after, "the book moved");
    assert_eq!(ex.charge(), 0, "export is not charge neutral");
    assert!(ex.cation_eq() > 0.0 && ex.load[Aq::HCO3 as usize] > 0);
    println!(
        "200 kyr: {} steps, pH {:.2} -> {:.2}, flush time {:.2} yr, water {:.3e} mol, CO2 consumed {:.3e} mol",
        ex.steps,
        ex.ph_first,
        ex.ph_last,
        ex.flush_years.unwrap(),
        ex.water_mol as f64,
        ex.co2_consumed as f64
    );
}

#[test]
fn the_export_is_the_species_the_reactions_made_plus_the_runoff_and_its_co2() {
    let mut l = kilauea(true);
    let set = setting(16.0, 1.612, LOG_P_AIR, 20.0);
    let mut sol = feed(&set, 400.0);
    let ex = weather(&mut l, &mut sol, &set, 400.0).unwrap();
    // Rebuild `out` from the load: each species' formula, the water, and the
    // CO2 in it (the C the HCO3 does not account for).
    let mut want = [0i128; N_EL];
    for a in Aq::ALL {
        for &(e, n) in a.formula() {
            want[at(e)] += ex.load[a as usize] as i128 * n as i128;
        }
    }
    want[at(El::H)] += 2 * ex.water_mol as i128;
    want[at(El::O)] += ex.water_mol as i128;
    let co2 = ex.out[at(El::C)] as i128 - want[at(El::C)];
    assert!(co2 > 0, "the runoff carries dissolved CO2");
    want[at(El::C)] += co2;
    want[at(El::O)] += 2 * co2;
    for i in 0..N_EL {
        assert_eq!(ex.out[i] as i128, want[i], "{:?}", ELS[i]);
    }
    // The CO2 in the water is Henry's: K_H p / gamma per kg of water.
    let kg = ex.water_mol as f64 * M_H2O / 1000.0;
    let m_co2 = co2 as f64 / kg;
    let m_henry = pw(log_k_henry(289.15)) * pw(LOG_P_AIR);
    assert!((m_co2 / m_henry - 1.0).abs() < 0.01, "CO2(aq) {m_co2:e} vs Henry {m_henry:e}");
}

#[test]
fn every_phase_the_box_moves_weathers_alone_and_keeps_the_book_and_charge() {
    for p in route_phases() {
        if !weathers(p) {
            continue;
        }
        let n = 1_000_000_000i64;
        let mut l = layer_of(&[(p, n)]).with_texture(300, 6);
        let set = setting(20.0, 1.0, LOG_P_AIR, 10.0);
        let mut sol = feed(&set, 100.0);
        let before = book(&l, &sol, None);
        let ex = weather(&mut l, &mut sol, &set, 100.0).unwrap();
        assert_eq!(book(&l, &sol, Some(&ex.out)), before, "{}: book", name(p));
        assert_eq!(ex.charge(), 0, "{}: charge", name(p));
        assert!(l.mol_of(p) < n, "{}: nothing dissolved in 100 yr of 64 um grains", name(p));
        assert!(ex.stop.is_none(), "{}: stopped {:?} after {} steps", name(p), ex.stop, ex.steps);
    }
}

#[test]
fn albite_weathers_to_kaolinite_in_whole_bundles_by_the_stoichiometry() {
    // 2 albite + 2 CO2 + 11 H2O = kaolinite + 2 Na+ + 2 HCO3- + 4 H4SiO4.
    let mut l = layer_of(&[(Phase::Albite, 4_000_000_000)]).with_texture(300, 6);
    let al0 = l.elements().unwrap()[at(El::Al)];
    let set = setting(16.0, 1.0, LOG_P_AIR, 10.0);
    let mut sol = feed(&set, 200.0);
    let ex = weather(&mut l, &mut sol, &set, 200.0).unwrap();
    let lost = 4_000_000_000 - l.mol_of(Phase::Albite);
    assert!(lost > 1_000_000 && lost % 2 == 0);
    // The kaolinite it made weathers in its turn (kaolinite + 5 H2O = 2
    // gibbsite + 2 H4SiO4, at P&K's kaolinite rate): kaolinite + gibbsite / 2
    // is what the albite made, and the silica is 2 per albite plus 1 per gibbsite.
    let gib = l.mol_of(Phase::Gibbsite);
    assert!(gib % 2 == 0);
    assert_eq!(l.mol_of(Phase::Kaolinite) + gib / 2, lost / 2);
    assert_eq!(ex.load[Aq::Na as usize], lost);
    assert_eq!(ex.load[Aq::HCO3 as usize], lost);
    assert_eq!(ex.load[Aq::H4SiO4 as usize], 2 * lost + gib);
    assert_eq!(ex.co2_consumed, lost);
    // Aluminium stays in the layer.
    assert_eq!(l.elements().unwrap()[at(El::Al)], al0);
    assert_eq!(ex.out[at(El::Al)], 0);
    assert_eq!(ex.out[at(El::Na)], lost);
}

#[test]
fn hedenbergite_iron_ends_as_goethite_and_the_acid_is_closed_by_carbonic_acid() {
    // 4 hedenbergite + 16 H+ + 8 H2O = 8 H4SiO4 + 4 Ca++ + 4 Fe++, then
    // 4 Fe++ + O2 + 6 H2O = 4 goethite + 8 H+; the net 8 H+ is carbonic acid.
    let mut l = layer_of(&[(Phase::Hedenbergite, 4_000_000_000)]).with_texture(300, 6);
    let set = setting(16.0, 1.0, LOG_P_AIR, 10.0);
    let mut sol = feed(&set, 200.0);
    let ex = weather(&mut l, &mut sol, &set, 200.0).unwrap();
    let lost = 4_000_000_000 - l.mol_of(Phase::Hedenbergite);
    assert!(lost > 100_000 && lost % 4 == 0);
    assert_eq!(l.mol_of(Phase::Goethite), lost);
    assert_eq!(ex.load[Aq::Ca as usize], lost);
    assert_eq!(ex.load[Aq::Fe2 as usize], 0);
    // Net acid consumed is 2 H+ per hedenbergite (16 - 8 per four): HCO3-.
    assert_eq!(ex.load[Aq::HCO3 as usize], 2 * lost);
    assert_eq!(ex.charge(), 0);
}

#[test]
fn one_step_of_forsterite_is_the_palandri_kharaka_rate_times_the_area() {
    // 1e9 mol forsterite in 1 mm grains for one 1-year step at 16 C, 1 m/yr:
    // dissolved moles = rate(pH of the step's water) x area x dt, by hand from
    // `rate`, with the pH the box reports; and that pH is the one the
    // alkalinity (4 HCO3- per forsterite) gives.
    let n0 = 1_000_000_000i64;
    let mut l = layer_of(&[(Phase::Forsterite, n0)]).with_texture(300, 10);
    let set = setting(16.0, 1.0, LOG_P_AIR, 1.0);
    let mut sol = feed(&set, 1.0);
    let ex = weather(&mut l, &mut sol, &set, 1.0).unwrap();
    assert_eq!(ex.steps, 1);
    let lost = n0 - l.mol_of(Phase::Forsterite);
    let a_h = pw(-ex.ph_first);
    let area = n0 as f64 * area_per_mol(Phase::Forsterite, grain_m(&l)).unwrap();
    let hand = pk_rate_unit_pq(Mineral::Forsterite, set.t_k, a_h, Some(set.p_co2_atm), 0.0) * area * YEAR_S;
    assert!((lost as f64 - hand).abs() <= 1.0 + 1e-6 * hand, "lost {lost} vs hand {hand}");
    assert_eq!(ex.load[Aq::Mg as usize], 2 * lost);
    assert_eq!(ex.load[Aq::H4SiO4 as usize], lost);
    assert_eq!(ex.load[Aq::HCO3 as usize], 4 * lost);
    // The pH: alkalinity per kg of water through the box, at the load's
    // ionic strength (Mg++ twice, HCO3- four times per forsterite).
    let kg = set.runoff_m_per_yr * AREA * 1000.0;
    let alk = 4.0 * lost as f64 / kg;
    let i = 0.5 * (4.0 * (2.0 * lost as f64) / kg + 4.0 * lost as f64 / kg);
    let r = speciate(set.t_k, set.p_co2_atm, alk, Some(i));
    assert!(near(r.ph, ex.ph_first, 1e-4), "pH {} vs {}", r.ph, ex.ph_first);
    println!("forsterite 1 mm, 16 C, 1 m/yr: lost {:.4e} of 1e9 in a year, pH {:.3}", lost as f64, ex.ph_first);
}

#[test]
fn a_box_with_nothing_that_makes_alkalinity_stays_at_rain_ph() {
    // Quartz dissolves to silicic acid, which adds no alkalinity: the box
    // water is rain.
    let mut l = layer_of(&[(Phase::Quartz, 1_000_000_000)]).with_texture(300, 6);
    let set = setting(16.0, 1.0, LOG_P_AIR, 10.0);
    let mut sol = feed(&set, 100.0);
    let ex = weather(&mut l, &mut sol, &set, 100.0).unwrap();
    let r = rain(set.t_k, set.p_co2_atm);
    assert!(near(ex.ph_mean, r.ph, 5e-3), "{} vs rain {}", ex.ph_mean, r.ph);
    assert!(ex.load[Aq::H4SiO4 as usize] > 0 && ex.load[Aq::HCO3 as usize] == 0);
}

#[test]
fn a_calcite_box_leaves_the_water_saturated_unless_the_runoff_outruns_it() {
    // Omega from the sources' log Ksp (P&B 1982 via WATEQ4F) recomputed from
    // the export alone: the water leaving, with the carbonate system solved
    // independently for its alkalinity (2 Ca).
    let omega_of = |ex: &Export, set: &Setting| {
        let kg = ex.water_mol as f64 * M_H2O / 1000.0;
        let m_ca = ex.load[Aq::Ca as usize] as f64 / kg;
        let i = 0.5 * (4.0 * m_ca + 2.0 * m_ca);
        let r = speciate(set.t_k, set.p_co2_atm, 2.0 * m_ca, Some(i));
        let g2 = pw(4.0 * log_gamma_davies(1.0, i, dh_a(set.t_k)));
        (g2 * m_ca * g2 * r.co3 / pw(log_ksp_calcite(set.t_k)), m_ca, r.ph)
    };
    // 1e7 mol of 16 mm calcite (about 1.4e-2 m^2 a mole), one year, 25 C.
    let mut om = Vec::new();
    for runoff in [0.001, 0.01, 0.1, 1.0, 10.0, 100.0] {
        let mut l = layer_of(&[(Phase::Calcite, 10_000_000)]).with_texture(300, 14);
        let set = setting(25.0, runoff, LOG_P_AIR, 0.1);
        let mut sol = feed(&set, 1.0);
        let ex = weather(&mut l, &mut sol, &set, 1.0).unwrap();
        let (o, m_ca, ph) = omega_of(&ex, &set);
        println!("calcite, 25 C, 10^-3.5 atm, runoff {runoff} m/yr: Ca {:.3} mmol/kg, pH {ph:.2}, Omega {o:.4}", m_ca * 1000.0);
        assert_eq!(ex.charge(), 0);
        om.push(o);
    }
    // Starved water is saturated (Omega 1, to the accuracy of the same Davies
    // model recomputed outside the box), Omega falls as the runoff rises, and
    // flushed water is far from saturation.
    assert!(near(om[0], 1.0, 0.02), "Omega {}", om[0]);
    // (Whole moles: the lowest runoff exports about 48 mol of Ca a step, so
    // Omega is good to about 2 % there; the order is held to 1 %.)
    for w in om.windows(2) {
        assert!(w[1] <= w[0] + 0.01, "Omega rose with runoff: {om:?}");
    }
    assert!(om[5] < 0.5, "{om:?}");
}

#[test]
fn the_run_converges_as_the_step_shrinks() {
    // Explicit Euler in the extents: the relative change in the exported load
    // is bounded by rate x dt (about 1.4e-4 per year x dt).
    let run = |dt: f64| {
        let mut l = kilauea(true);
        let set = setting(16.0, 1.5, LOG_P_AIR, dt);
        let mut sol = feed(&set, 1000.0);
        weather(&mut l, &mut sol, &set, 1000.0).unwrap().cation_mass_g()
    };
    let (c5, c20, c100) = (run(5.0), run(20.0), run(100.0));
    println!("cation load over 1 kyr at dt 5/20/100 yr: {c5:.5e} {c20:.5e} {c100:.5e} g");
    assert!((c20 / c5 - 1.0).abs() < 0.005, "{}", c20 / c5 - 1.0);
    assert!((c100 / c5 - 1.0).abs() < 0.015, "{}", c100 / c5 - 1.0);
}

#[test]
fn a_reservoir_that_runs_dry_stops_the_run_and_the_step_changes_nothing() {
    let mut l = kilauea(true);
    let set = setting(16.0, 1.5, LOG_P_AIR, 20.0);
    // Water for 3 of the 10 steps.
    let mut sol = feed(&set, 60.0);
    let before = book(&l, &sol, None);
    let ex = weather(&mut l, &mut sol, &set, 200.0).unwrap();
    assert!(matches!(ex.stop, Some(Stop::Starved(_))), "{:?}", ex.stop);
    assert!(ex.steps >= 2 && ex.steps < 10, "{} steps", ex.steps);
    assert!(near(ex.years, ex.steps as f64 * 20.0, 1e-9));
    assert_eq!(book(&l, &sol, Some(&ex.out)), before);
    // No reservoir at all: nothing happens.
    let mut l2 = kilauea(true);
    let l2_before = l2.clone();
    let mut empty = [0i64; N_EL];
    let ex2 = weather(&mut l2, &mut empty, &set, 200.0).unwrap();
    assert_eq!(ex2.steps, 0);
    assert!(ex2.stop.is_some());
    assert_eq!(l2, l2_before);
    assert_eq!(empty, [0i64; N_EL]);
    assert!(ex2.out.iter().all(|&x| x == 0));
}

#[test]
fn bad_settings_are_refused_and_zero_years_change_nothing() {
    let mut l = kilauea(false);
    let l0 = l.clone();
    let good = setting(16.0, 1.0, LOG_P_AIR, 10.0);
    let mut sol = feed(&good, 10.0);
    for bad in [
        Setting { t_k: 100.0, ..good },
        Setting { t_k: 500.0, ..good },
        Setting { runoff_m_per_yr: 0.0, ..good },
        Setting { runoff_m_per_yr: f64::NAN, ..good },
        Setting { p_co2_atm: 0.0, ..good },
        Setting { area_m2: -1.0, ..good },
        Setting { dt_years: 0.0, ..good },
    ] {
        assert!(matches!(weather(&mut l, &mut sol, &bad, 10.0), Err(WeatherError::Setting(_))), "{bad:?}");
    }
    assert!(matches!(weather(&mut l, &mut sol, &good, -1.0), Err(WeatherError::Setting(_))));
    let ex = weather(&mut l, &mut sol, &good, 0.0).unwrap();
    assert_eq!(ex.steps, 0);
    assert_eq!(l, l0);
}

#[test]
fn sub_mole_remainders_cost_at_most_a_bundle_per_call() {
    // Two half runs against one full run: each call drops under one bundle
    // (4 mol of hedenbergite) of remainder, so the totals agree to a few moles.
    let make = || layer_of(&[(Phase::Hedenbergite, 10_000_000)]).with_texture(300, 6);
    let set = setting(16.0, 1.0, LOG_P_AIR, 5.0);
    let mut one = make();
    let mut sol = feed(&set, 200.0);
    weather(&mut one, &mut sol, &set, 200.0).unwrap();
    let mut two = make();
    let mut sol2 = feed(&set, 200.0);
    weather(&mut two, &mut sol2, &set, 100.0).unwrap();
    weather(&mut two, &mut sol2, &set, 100.0).unwrap();
    let a = 10_000_000 - one.mol_of(Phase::Hedenbergite);
    let b = 10_000_000 - two.mol_of(Phase::Hedenbergite);
    println!("hedenbergite lost: one call {a}, two calls {b}");
    assert!(a > 1000 && (a - b).abs() <= 8, "{a} vs {b}");
}

// ---------------------------------------------------------------------------
// The index
// ---------------------------------------------------------------------------

#[test]
fn cia_of_the_reference_minerals() {
    // cia-nesbitt1982.md reference table (Bahlburg & Dobrzinski 2011, Nesbitt
    // & Young 1989): kaolinite 100, muscovite 75, feldspars 50, illite 75 to
    // c. 90. The index is of oxides in moles.
    let one = |p: Phase| cia(&layer_of(&[(p, 1000)])).unwrap();
    assert!(near(one(Phase::Kaolinite), 100.0, 1e-9));
    assert!(near(one(Phase::Muscovite), 75.0, 1e-9));
    assert!(near(one(Phase::Albite), 50.0, 1e-9));
    assert!(near(one(Phase::KFeldspar), 50.0, 1e-9));
    assert!(near(one(Phase::Anorthite), 50.0, 1e-9));
    let ill = one(Phase::Illite);
    assert!((75.0..=90.0).contains(&ill), "illite {ill}");
    // CaO* leaves carbonate Ca out: calcite beside kaolinite does not lower it.
    let mixed = cia(&layer_of(&[(Phase::Kaolinite, 1000), (Phase::Calcite, 5000)])).unwrap();
    assert!(near(mixed, 100.0, 1e-9));
    assert!(cia(&layer_of(&[(Phase::Quartz, 1000)])).is_none());
}

#[test]
fn the_fresh_benchmark_basalt_is_a_fresh_basalt_by_the_index() {
    // Fresh basalt 30-45 (Bahlburg & Dobrzinski quoting Nesbitt & Young);
    // Nesbitt & Wilson 1992 give 36 for unweathered Koloa basalt; the Baynton
    // A-1 corestone's CIA from their Table 1 (Al2O3 13.58, Na2O 2.99, K2O 1.31,
    // CaO 8.39 wt%) is 38.6 by hand below.
    let al = 13.58 / 101.961;
    let a1 = 100.0 * al / (al + 2.99 / 61.979 + 1.31 / 94.196 + 8.39 / 56.077);
    assert!(near(a1, 38.6, 0.1), "{a1}");
    for ol in [false, true] {
        let c = cia(&kilauea(ol)).unwrap();
        println!("fresh benchmark basalt (olivine {ol}): CIA {c:.1} (Koloa 36, Baynton A-1 {a1:.1})");
        assert!((30.0..=45.0).contains(&c));
    }
}

// ---------------------------------------------------------------------------
// Benchmark: Dessert et al. 2003 and Gislason et al. 1996
// ---------------------------------------------------------------------------

/// Dessert et al. 2003 Table 1 (basalt-weathering.md 1.2): name, T C, runoff
/// mm/yr, cationic weathering t/km2/yr, CO2 consumption 1e6 mol/km2/yr. The
/// last row is Gislason et al. 1996's SW Iceland average (basalt-weathering.md
/// 2.1, 2.2): 5 C, 62.8 l/km2/s = 1982 mm/yr, cations Na 12.1 + K 0.81 + Ca
/// 6.9 + Mg 2.4 = 22.2 t/km2/yr, HCO3 66.0 t/km2/yr = 1.08e6 mol (it includes
/// soil CO2; Dessert's Iceland d is the same catchments).
const CATCHMENTS: [(&str, f64, f64, f64, f64); 11] = [
    ("Columbia Plateau", 7.4, 1053.0, 7.7, 0.37),
    ("Deccan Traps", 27.0, 463.0, 25.1, 1.26),
    ("Hawaii", 16.0, 1612.0, 11.9, 0.66),
    ("Iceland c (Louvat)", 2.0, 1883.0, 17.7, 0.69),
    ("Iceland d (Gislason)", 2.0, 2432.0, 20.9, 1.11),
    ("Java", 24.8, 4052.0, 152.0, 6.41),
    ("Massif Central e", 8.7, 406.0, 5.6, 0.30),
    ("Parana Traps", 20.2, 1020.0, 20.6, 0.82),
    ("La Reunion", 17.0, 2433.0, 48.4, 2.26),
    ("Sao Miguel", 16.0, 734.0, 13.3, 0.56),
    ("SW Iceland (G96)", 5.0, 1982.0, 22.2, 1.08),
];

/// The model's flux over the first 200 years of fresh rock: (cation t/km2/yr,
/// CO2 consumption 1e6 mol/km2/yr, mean pH).
fn fresh_flux(olivine: bool, t_c: f64, runoff_m: f64, log_p: f64) -> (f64, f64, f64) {
    let mut l = kilauea(olivine);
    let set = setting(t_c, runoff_m, log_p, 20.0);
    let mut sol = feed(&set, 200.0);
    let ex = weather(&mut l, &mut sol, &set, 200.0).unwrap();
    assert!(ex.flush_years.unwrap() < set.dt_years / 5.0, "the box is not quasi-steady");
    let km2 = AREA / 1e6;
    (
        ex.cation_mass_g() / 1e6 / 200.0 / km2,
        ex.load[Aq::HCO3 as usize] as f64 / 200.0 / 1e6 / km2,
        ex.ph_mean,
    )
}

#[test]
fn dessert_table_1_fluxes_against_the_model() {
    // Dessert's own laws (their eqs. 2 and 3; eq. 3 with R in m/yr, which is
    // what reproduces their Table 1, basalt-weathering.md 1.1) are printed
    // beside the measured, to show the scatter the law itself leaves.
    let law_cat = |t: f64, r_m: f64| r_m * 6.69 * libm::exp(0.0677 * t);
    let law_co2 = |t: f64, r_mm: f64| r_mm * 323.44 * libm::exp(0.0642 * t) / 1e6;
    for (olivine, log_p) in [(false, LOG_P_AIR), (true, LOG_P_AIR), (false, LOG_P_SOIL)] {
        println!(
            "\nFresh Kilauea-norm basalt{}, 1 m of 1 mm grains, p_CO2 10^{log_p} atm, first 200 yr:",
            if olivine { " + 25.7 wt% olivine" } else { "" }
        );
        println!(
            "{:22} {:>5} {:>6} | {:>7} {:>7} {:>6} {:>6} | {:>6} {:>6} {:>6} {:>6} | pH",
            "catchment", "T C", "mm/yr", "cat_obs", "cat_mod", "x", "x_law", "co2obs", "co2mod", "x", "x_law"
        );
        let mut lg_cat = 0.0;
        let mut lg_co2 = 0.0;
        let (mut worst_cat, mut worst_co2) = (1.0f64, 1.0f64);
        let mut co2_in_range = true;
        for &(nm, tc, ro, cat, co2) in CATCHMENTS.iter() {
            let (mc, mk, ph) = fresh_flux(olivine, tc, ro / 1000.0, log_p);
            println!(
                "{nm:22} {tc:5.1} {ro:6.0} | {cat:7.1} {mc:7.1} {:6.2} {:6.2} | {co2:6.2} {mk:6.2} {:6.2} {:6.2} | {ph:.2}",
                mc / cat,
                law_cat(tc, ro / 1000.0) / cat,
                mk / co2,
                law_co2(tc, ro) / co2
            );
            lg_cat += libm::log(mc / cat);
            lg_co2 += libm::log(mk / co2);
            if (mc / cat).max(cat / mc) > worst_cat.max(1.0 / worst_cat) {
                worst_cat = mc / cat;
            }
            if (mk / co2).max(co2 / mk) > worst_co2.max(1.0 / worst_co2) {
                worst_co2 = mk / co2;
            }
            // Dessert p. 259: "Values of CO2 consumption rates range from 0.30
            // and 6.41 x 10^6 mol/km2/year".
            co2_in_range &= (0.30..=6.41).contains(&mk);
        }
        let gm_cat = libm::exp(lg_cat / 11.0);
        let gm_co2 = libm::exp(lg_co2 / 11.0);
        println!("geometric mean model/measured: cations {gm_cat:.2}, CO2 {gm_co2:.2}; worst: cations x{worst_cat:.2}, CO2 x{worst_co2:.2}");
        // Bound from the source's own scatter: Dessert's regression laws miss
        // their own Table 1 by up to 2.21x (Hawaii, eq. 2 over measured) and
        // 0.67 to 1.48 for the rest. A model whose catchments average inside
        // [1/2.21, 2.21] of the measured sits within the law's own worst miss.
        // The absolute level scales with thickness / grain size (judgments
        // fixed before the run), so this is a tripwire on the machinery at
        // those values, not a validation of them.
        assert!((1.0 / 2.21..=2.21).contains(&gm_cat), "cation geometric mean {gm_cat}");
        assert!((1.0 / 2.21..=2.21).contains(&gm_co2), "CO2 geometric mean {gm_co2}");
        // And no catchment's CO2 consumption leaves the measured envelope
        // (0.30 to 6.41 x 10^6 mol/km2/yr) the table spans.
        assert!(co2_in_range, "a catchment's CO2 consumption is outside the measured envelope");
    }
}

#[test]
fn dessert_temperature_law() {
    // Dessert eqs. 2 and 3: f propto exp(0.0642 T) (CO2) and exp(0.0677 T)
    // (cations); eq. 4's TDS_w exponent is 0.0553. Their three exponents span
    // 0.0553 to 0.0677. The model's exponent between 2 and 25 C at a fixed
    // 1.5 m/yr comes from the P&K activation energies alone.
    let slope = |olivine: bool, log_p: f64| {
        let (c2, k2, _) = fresh_flux(olivine, 2.0, 1.5, log_p);
        let (c25, k25, _) = fresh_flux(olivine, 25.0, 1.5, log_p);
        (libm::log(c25 / c2) / 23.0, libm::log(k25 / k2) / 23.0)
    };
    let e_app = |s: f64| s * 8.314462618 * 288.0 * 288.0 / 1000.0;
    for (olivine, log_p) in [(false, LOG_P_AIR), (false, LOG_P_SOIL), (true, LOG_P_AIR), (true, LOG_P_SOIL)] {
        let (sc, sk) = slope(olivine, log_p);
        println!(
            "olivine {olivine}, p_CO2 10^{log_p}: d ln F/dT cations {sc:.4}, CO2 {sk:.4} (Dessert 0.0677, 0.0642; TDS_w 0.0553); E_app {:.1} kJ/mol (Dessert 46.7 and 44.3)",
            e_app(sc)
        );
    }
    // The assertion: the olivine-free assemblage (the sourced norm, the
    // benchmark proper) lands inside the span of Dessert's own three exponents.
    // The olivine composite, whose forsterite has E = 79 kJ/mol, steepens it;
    // that is printed, not asserted: the span is the source's scatter and
    // olivine-rich basalt is not what Dessert's catchments average.
    let (sc, sk) = slope(false, LOG_P_AIR);
    assert!((0.0553..=0.0677).contains(&sc), "cation exponent {sc}");
    assert!((0.0553..=0.0677).contains(&sk), "CO2 exponent {sk}");
    // Internally: an exponent is an activation energy / (R T^2); the model's
    // lies between the smallest and largest E of the phases that supply the
    // load (P&K Tables 13, 23, 26, 31: magnetite 18.6, labradorite neutral
    // 45.2, forsterite neutral 79.0, diopside acid 96.1 kJ/mol).
    let (so, _) = slope(true, LOG_P_AIR);
    assert!((18.6..=96.1).contains(&e_app(so)), "{}", e_app(so));
}

#[test]
fn dessert_runoff_law_is_the_known_gap_silicate_saturation_is_not_in_the_sources() {
    // Dessert: concentrations are "relatively independent of runoff", so flux
    // rises in proportion to runoff (elasticity d ln F / d ln R = 1);
    // Gislason et al. 1996: flux rises with runoff and "the saturation state of
    // basaltic minerals is the most important variable". The model's silicates
    // are far from equilibrium (no silicate log K in the sources), so the flux
    // is set by area and kinetics and barely moves with runoff. This test
    // records that: a limitation pinned, not a benchmark passed. If a later
    // step adds silicate saturation, this bound is the one to move.
    for olivine in [false, true] {
        let (c_lo, k_lo, ph_lo) = fresh_flux(olivine, 16.0, 0.4, LOG_P_AIR);
        let (c_hi, k_hi, ph_hi) = fresh_flux(olivine, 16.0, 4.0, LOG_P_AIR);
        let ec = libm::log(c_hi / c_lo) / libm::log(10.0);
        let ek = libm::log(k_hi / k_lo) / libm::log(10.0);
        println!(
            "olivine {olivine}: runoff 0.4 -> 4 m/yr at 16 C: cation flux {c_lo:.1} -> {c_hi:.1} t/km2/yr, elasticity {ec:.3} (CO2 {ek:.3}), pH {ph_lo:.2} -> {ph_hi:.2}; Dessert's law: 1.0"
        );
        assert!(ec > -0.1 && ec < 0.3, "{ec}");
        assert!(ek > -0.1 && ek < 0.3, "{ek}");
        // More water means a lower pH, never a higher one.
        assert!(ph_hi < ph_lo);
    }
}

#[test]
fn gislasons_relative_mobilities_against_the_model_fresh_crystalline_basalt() {
    // Gislason et al. 1996 Table 5 (basalt-weathering.md 2.3): relative
    // mobility R(X) = (X/Na)_water / (X/Na)_rock. SW Iceland rivers: Si 0.08,
    // Mg 0.07, Ca 0.11, K 0.70, Al 0.0018, Ti 0.0011, Fe 0.0005. Dissolution
    // experiments at 25 C: crystalline basalt Si 0.2, Mg 0.1, Ca 0.3, K 0.4;
    // basaltic glass Si 0.6, Mg 0.6, Ca 0.6, K 0.8. Here: the first 200 yr of
    // the fresh rock at 5 C, 1.98 m/yr.
    for olivine in [false, true] {
        let mut l = kilauea(olivine);
        let rock = l.elements().unwrap();
        let set = setting(5.0, 1.982, LOG_P_AIR, 20.0);
        let mut sol = feed(&set, 200.0);
        let ex = weather(&mut l, &mut sol, &set, 200.0).unwrap();
        let na_w = ex.load[Aq::Na as usize] as f64;
        let mob = |a: Aq, e: El| (ex.load[a as usize] as f64 / na_w) / (rock[at(e)] as f64 / rock[at(El::Na)] as f64);
        let (si, mg, ca, k) = (mob(Aq::H4SiO4, El::Si), mob(Aq::Mg, El::Mg), mob(Aq::Ca, El::Ca), mob(Aq::K, El::K));
        let (al, fe, ti) = (ex.out[at(El::Al)], ex.out[at(El::Fe)], ex.out[at(El::Ti)]);
        println!(
            "olivine {olivine}: model mobility Si {si:.3} Mg {mg:.3} Ca {ca:.3} K {k:.3}; Al/Fe/Ti exported {al}/{fe}/{ti} mol \
             | rivers Si 0.08 Mg 0.07 Ca 0.11 K 0.70 | crystalline lab Si 0.2 Mg 0.1 Ca 0.3 K 0.4"
        );
        // Na is the most mobile of Ca and Mg in every column of the table (Ca
        // 0.06 to 0.40 and Mg 0.009 to 0.40 against Na = 1) and Si is below
        // Na in all of them.
        assert!(ca < 1.0, "Ca {ca}");
        assert!(si < 1.0, "Si {si}");
        assert_eq!((al, fe, ti), (0, 0, 0));
    }
}

// ---------------------------------------------------------------------------
// Benchmark: the order of loss and the index against the Hawaiian and
// Baynton profiles
// ---------------------------------------------------------------------------

/// Nesbitt & Wilson 1992 Table 1 rows (weathering-profiles.md 2.1), wt%:
/// SiO2 TiO2 Al2O3 Fe2O3 FeO MgO CaO Na2O K2O.
const A1: [f64; 9] = [52.56, 1.91, 13.58, 2.13, 7.65, 7.57, 8.39, 2.99, 1.31];
const A9: [f64; 9] = [38.73, 3.15, 21.53, 19.60, 0.37, 1.13, 0.60, 0.09, 0.22];
const C4: [f64; 9] = [38.37, 3.02, 20.99, 18.61, 0.25, 1.10, 0.64, 0.07, 0.14];
const C5: [f64; 9] = [38.97, 3.14, 21.57, 19.62, 0.26, 1.45, 0.60, 0.07, 0.09];

/// CIA of a Baynton row (oxides in moles; CaO as printed: the rows list no CO2
/// beyond the loss on ignition).
fn baynton_cia(r: &[f64; 9]) -> f64 {
    let al = r[2] / 101.961;
    100.0 * al / (al + r[6] / 56.077 + r[7] / 61.979 + r[8] / 94.196)
}

/// Fraction of an element kept, Ti-normalised, weathered row against parent
/// (Nesbitt & Wilson's method, eq. 2): (X/Ti)_w / (X/Ti)_p.
fn baynton_kept(w: &[f64; 9], p: &[f64; 9], i: usize) -> f64 {
    (w[i] / w[1]) / (p[i] / p[1])
}

#[test]
fn the_order_of_loss_and_the_rise_of_the_index_against_the_profiles() {
    // Hawaiian-type climate for the run: 16 C, 1.612 m/yr (Dessert's Hawaii
    // row), atmospheric CO2; 400 kyr with checkpoints. Measured: Patterson
    // 1971 (Kauai, PP 656 Table 7) and Nesbitt & Wilson 1992 (Baynton Table 1;
    // Koloa pp. 757-758) as typed in weathering-profiles.md.
    let mut l = kilauea(true);
    let before = l.elements().unwrap();
    let cia0 = cia(&l).unwrap();
    let set = setting(16.0, 1.612, LOG_P_AIR, 100.0);
    let mut sol = feed(&set, 400_000.0);
    let mut t = 0.0;
    let mut rows: Vec<(f64, f64, [f64; 7])> = Vec::new();
    let mut last_cia = cia0;
    println!("\nHawaiian-type run, olivine basalt, 16 C, 1.612 m/yr, p_CO2 10^-3.5; fraction of each element kept:");
    println!(
        "{:>8} {:>5} {:>6} | {:>6} {:>6} {:>6} {:>6} {:>6} {:>6} {:>6}",
        "years", "CIA", "pH", "Na", "Ca", "Mg", "K", "Si", "Al", "Fe"
    );
    for chunk in [1_000.0, 4_000.0, 5_000.0, 10_000.0, 20_000.0, 60_000.0, 100_000.0, 200_000.0] {
        let ex = weather(&mut l, &mut sol, &set, chunk).unwrap();
        t += chunk;
        let now = l.elements().unwrap();
        let k = [El::Na, El::Ca, El::Mg, El::K, El::Si, El::Al, El::Fe].map(|e| retained(&now, &before, e));
        let c = cia(&l).unwrap();
        println!(
            "{t:8.0} {c:5.1} {:6.2} | {:6.3} {:6.3} {:6.3} {:6.3} {:6.3} {:6.3} {:6.3}",
            ex.ph_mean, k[0], k[1], k[2], k[3], k[4], k[5], k[6]
        );
        // The index only rises as bases leave.
        assert!(c > last_cia, "CIA fell: {last_cia} -> {c}");
        last_cia = c;
        // Ti is conserved by construction (ilmenite is not weathered), and so
        // are Al and Fe (every route keeps them in kaolinite, gibbsite,
        // goethite, hematite), as Nesbitt & Wilson find for moderately to
        // extensively weathered basalt (Al/Ti within 12 %, Fe/Ti 10 to 20 %
        // above fresh); here exactly.
        assert_eq!(now[at(El::Ti)], before[at(El::Ti)]);
        assert_eq!(now[at(El::Al)], before[at(El::Al)]);
        assert_eq!(now[at(El::Fe)], before[at(El::Fe)]);
        // The order of loss, as the weathering-profile sources have it for
        // basalt: Na, Ca and Mg leave ahead of Si (Baynton A-9: Na 2 %, Ca
        // 4 %, Mg 9 % kept against Si 45 %; Patterson's moderately weathered
        // Kauai saprolite loses 94 to 98 % of its Na, K and Mg against 68 to
        // 75 % of its Si), and Si ahead of Al and Fe.
        assert!(k[0] < k[4] && k[1] < k[4] && k[2] < k[4], "at {t}: Na {} Ca {} Mg {} vs Si {}", k[0], k[1], k[2], k[4]);
        assert!(k[4] < k[5] && k[4] < k[6]);
        rows.push((t, c, k));
    }
    // The index ends where the strongly weathered Koloa samples sit: Nesbitt &
    // Wilson print 98.3 to 99.5 for samples of 4 wt% TiO2 and more.
    let c_end = rows[rows.len() - 1].1;
    assert!((98.3..=100.0).contains(&c_end), "final CIA {c_end}");
    // The first element out is Na (as in Gislason's river order S > F > Na >
    // K, and Baynton's A-9, where Na is the least kept).
    let first = rows[0].2;
    assert!(first[0] <= first[1] && first[0] <= first[3] && first[0] <= first[4]);

    // At the model's CIA matching Baynton A-9 / C-5:
    let (a9, c5, c4) = (baynton_cia(&A9), baynton_cia(&C5), baynton_cia(&C4));
    println!("\nBaynton CIA: A-1 {:.1}, C-4 {c4:.1}, A-9 {a9:.1}, C-5 {c5:.1}", baynton_cia(&A1));
    let at_row = rows.iter().find(|r| r.1 >= a9).unwrap();
    println!("model reaches CIA {:.1} at {:.0} yr (Baynton A-9: {a9:.1}); fraction kept, Ti-normalised:", at_row.1, at_row.0);
    let names = ["Na", "Ca", "Mg", "K", "Si", "Al"];
    // Baynton columns: SiO2 0, TiO2 1, Al2O3 2, Fe2O3 3 (+FeO 4), MgO 5, CaO 6, Na2O 7, K2O 8.
    let idx = [7usize, 6, 5, 8, 0, 2];
    for (j, nm) in names.iter().enumerate() {
        let a = baynton_kept(&A9, &A1, idx[j]);
        let c = baynton_kept(&C5, &A1, idx[j]);
        println!("  {nm:3} model {:.3}   Baynton A-9 {a:.3}  C-5 {c:.3}   model/A-9 {:.2}", at_row.2[j], at_row.2[j] / a);
    }
    // The measured side of the class order, from the typed rows: the classes
    // asserted for the model hold in all three late Baynton samples.
    for w in [&A9, &C5, &C4] {
        let na = baynton_kept(w, &A1, 7);
        let ca = baynton_kept(w, &A1, 6);
        let mg = baynton_kept(w, &A1, 5);
        let si = baynton_kept(w, &A1, 0);
        let al = baynton_kept(w, &A1, 2);
        assert!(na < si && ca < si && mg < si && si < al);
    }
}

#[test]
fn the_order_of_mineral_loss_against_nesbitt_wilson_and_patterson() {
    // Nesbitt & Wilson 1992: "olivine > glass > plagioclase > clinopyroxene >
    // Fe-Ti-oxide", the glass, plagioclase and clinopyroxene at grossly
    // similar rates; Patterson 1971 (PP 656 p. 27): "Members of the pyroxene
    // group are the last minerals to be destroyed as the rock weathers to
    // saprolite". Fraction of each primary phase left after 10 kyr at 16 C.
    let mut l = kilauea(true);
    let l0 = l.clone();
    let set = setting(16.0, 1.612, LOG_P_AIR, 50.0);
    let mut sol = feed(&set, 10_000.0);
    weather(&mut l, &mut sol, &set, 10_000.0).unwrap();
    let left = |p: Phase| l.mol_of(p) as f64 / l0.mol_of(p) as f64;
    println!("\nfraction left after 10 kyr, 16 C, 1.612 m/yr:");
    for (p, _) in &l0.phases {
        println!("  {:13} {:.3}", name(*p), left(*p));
    }
    let plag = (l.mol_of(Phase::Albite) + l.mol_of(Phase::Anorthite)) as f64
        / (l0.mol_of(Phase::Albite) + l0.mol_of(Phase::Anorthite)) as f64;
    // Olivine and plagioclase go ahead of every pyroxene.
    for px in [Phase::Diopside, Phase::Hedenbergite, Phase::Enstatite, Phase::Ferrosilite] {
        assert!(left(Phase::Forsterite) < left(px), "forsterite vs {px:?}");
        assert!(plag < left(px), "plagioclase vs {px:?}");
    }
    // The two feldspars of the plagioclase leave at one fractional rate.
    assert!((left(Phase::Albite) - left(Phase::Anorthite)).abs() < 0.01);
    // Ilmenite and apatite are not weathered here, and quartz hardly.
    assert_eq!(left(Phase::Ilmenite), 1.0);
    assert!(left(Phase::Quartz) > 0.98);
    // The reported miss against Nesbitt & Wilson: the model's magnetite is the
    // fastest oxide dissolver (P&K's lab rate), where they find Fe-Ti oxide the
    // most resistant. Printed above; not asserted.
}

#[test]
fn hawaiian_chronosequence_at_20_kyr_against_the_model() {
    // Perez-Fodich & Derry 2019 (weathering-profiles.md section 4): at
    // Laupahoehoe (20 kyr, 2.5 m/yr rain, 1.06 m/yr infiltration, 16 C) "Mg and
    // Ca are totally depleted", Si losses > 90 %, Al loss about 50 %, Fe loss
    // > 50 %; field soils have pH below 4.5. Printed against the model at the
    // infiltration flux, atmospheric and 10x soil CO2. Not asserted: the model
    // keeps Al and Fe by construction, and its Ca and Mg are not depleted.
    for lp in [LOG_P_AIR, LOG_P_SOIL] {
        let mut l = kilauea(true);
        let before = l.elements().unwrap();
        let set = setting(16.0, 1.06, lp, 50.0);
        let mut sol = feed(&set, 20_000.0);
        let ex = weather(&mut l, &mut sol, &set, 20_000.0).unwrap();
        let now = l.elements().unwrap();
        println!(
            "20 kyr, p_CO2 10^{lp}: kept Ca {:.2} Mg {:.2} Si {:.2} Al {:.2} Fe {:.2}; CIA {:.1}; pH {:.2} (field < 4.5)",
            retained(&now, &before, El::Ca),
            retained(&now, &before, El::Mg),
            retained(&now, &before, El::Si),
            retained(&now, &before, El::Al),
            retained(&now, &before, El::Fe),
            cia(&l).unwrap(),
            ex.ph_mean
        );
    }
}

// ---------------------------------------------------------------------------
// Silicate saturation: the LLNL constants, Omega, the runoff dependence
// ---------------------------------------------------------------------------

/// Every LLNL entry the module uses: name, coefficients, the printed log_k at
/// 25 C and the printed -delta_H (kJ/mol), from `phreeqc3_master_llnl.dat`.
const LLNL: [(&str, &[f64; 6], f64, f64); 23] = [
    ("Albite", &LLNL_ALBITE, 2.7645, -51.8523),
    ("Anorthite", &LLNL_ANORTHITE, 26.578, -303.039),
    ("K-Feldspar", &LLNL_KFELD, -0.2753, -23.9408),
    ("Forsterite", &LLNL_FORSTERITE, 27.8626, -205.614),
    ("Enstatite", &LLNL_ENSTATITE, 11.3269, -82.7302),
    ("Diopside", &LLNL_DIOPSIDE, 20.9643, -133.775),
    ("Quartz", &LLNL_QUARTZ, -3.9993, 32.949),
    ("Muscovite", &LLNL_MUSCOVITE, 13.5858, -243.224),
    ("Phlogopite", &LLNL_PHLOGOPITE, 37.44, -310.503),
    ("Tremolite", &LLNL_TREMOLITE, 61.2367, -406.404),
    ("Kaolinite", &LLNL_KAOLINITE, 6.8101, -151.779),
    ("Gibbsite", &LLNL_GIBBSITE, 7.756, -102.788),
    ("HSiO3-", &LLNL_HSIO3, -9.9525, 25.991),
    ("AlOH++", &LLNL_ALOH, -4.9571, 49.798),
    ("Al(OH)2+", &LLNL_AL_OH2, -10.5945, 98.2822),
    ("HAlO2", &LLNL_HALO2, -16.4329, 144.704),
    ("AlO2-", &LLNL_ALO2, -22.8833, 180.899),
    ("CaHCO3+", &LLNL_CAHCO3, 1.0467, 1.45603),
    ("CaCO3", &LLNL_CACO3, -7.0017, 30.5767),
    ("MgHCO3+", &LLNL_MGHCO3, 1.0357, 2.15476),
    ("MgCO3", &LLNL_MGCO3, -7.3499, 23.8279),
    ("NaHCO3", &LLNL_NAHCO3, 0.1541, -13.7741),
    ("NaCO3-", &LLNL_NACO3, -9.8144, -5.6521),
];

#[test]
fn the_llnl_constants_reproduce_their_printed_log_k_and_enthalpy() {
    // PHREEQC uses the -analytic expression where there is one (manual pp. 24,
    // 128, 200), a fit to log K at 0.01 to 300 C, which does not return the
    // printed log_k exactly: the file's own residual at 25 C is up to 0.14 for
    // the minerals (0.31 for tremolite) and up to 0.03 for the aqueous species.
    // This pins the transcription: a wrong digit in any coefficient moves
    // log K at 25 C or the van't Hoff slope by far more than these bounds. The
    // slope is d log K / dT = dH / (ln 10 R T^2) with the printed -delta_H.
    const R: f64 = 8.314462618e-3;
    let t = 298.15;
    println!("{:11} {:>9} {:>9} {:>7} | {:>9} {:>9}", "entry", "analytic", "log_k", "diff", "dH an.", "dH printed");
    for (i, (nm, a, lk, dh)) in LLNL.iter().enumerate() {
        let an = analytic(t, a);
        let slope = analytic(t + 0.5, a) - analytic(t - 0.5, a);
        let dh_an = slope * LN10 * R * t * t;
        println!("{nm:11} {an:9.4} {lk:9.4} {:7.4} | {dh_an:9.2} {dh:9.2}", an - lk);
        let bound = if i < 12 { 0.35 } else { 0.05 };
        assert!((an - lk).abs() <= bound, "{nm}: analytic {an} vs log_k {lk}");
        assert!((dh_an - dh).abs() <= 5.0, "{nm}: dH {dh_an} vs {dh}");
    }
}

#[test]
fn every_dissolution_in_the_table_balances_against_the_phase_formula() {
    // phase + h H+ = sum nu_j ions + al Al+++ + water, per LLNL formula unit
    // (enstatite's phase unit, Mg2Si2O6, is two of LLNL's MgSiO3): the
    // elements Na, K, Ca, Mg, Si and Al, and the charge (h = sum of the
    // positive charge released), against `phase.rs`.
    let rows: [(Phase, usize, f64); N_DISS] = [
        (Phase::Albite, D_ALBITE, 1.0),
        (Phase::Anorthite, D_ANORTHITE, 1.0),
        (Phase::KFeldspar, D_KFELD, 1.0),
        (Phase::Forsterite, D_FORSTERITE, 1.0),
        (Phase::Enstatite, D_ENSTATITE, 2.0),
        (Phase::Diopside, D_DIOPSIDE, 1.0),
        (Phase::Quartz, D_QUARTZ, 1.0),
        (Phase::Muscovite, D_MUSCOVITE, 1.0),
        (Phase::Phlogopite, D_PHLOGOPITE, 1.0),
        (Phase::Tremolite, D_TREMOLITE, 1.0),
        (Phase::Nepheline, D_NEPHELINE, 1.0),
        // the ferrous silicates (bind under `ColumnModel::anoxic` only); ferrosilite's phase unit, Fe2Si2O6, is two of LLNL's FeSiO3
        (Phase::Fayalite, D_FAYALITE, 1.0),
        (Phase::Ferrosilite, D_FERROSILITE, 2.0),
        (Phase::Hedenbergite, D_HEDENBERGITE, 1.0),
        (Phase::Annite, D_ANNITE, 1.0),
        // magnetite under an air without O2: Fe3O4 + 2 H+ = Fe++ + 2 FeOOH, so two of its three Fe stay in the layer as goethite
        (Phase::Magnetite, D_MAGNETITE, 1.0),
    ];
    for (p, d, units) in rows {
        let n = |e: El| formula(p).iter().filter(|x| x.0 == e).map(|x| x.1 as f64).sum::<f64>() / units;
        let dd = &DISS[d];
        let kept_fe = if p == Phase::Magnetite { 2.0 } else { 0.0 };
        let want = [n(El::Na), n(El::K), n(El::Ca), n(El::Mg), n(El::Si), n(El::Fe) - kept_fe];
        for j in 0..N_ION {
            assert_eq!(dd.nu[j], want[j], "{}: ion {j}", name(p));
        }
        assert_eq!(dd.al, n(El::Al), "{}: Al", name(p));
        let charge = want[0] + want[1] + 2.0 * want[2] + 2.0 * want[3] + 2.0 * want[5] + 3.0 * n(El::Al);
        assert_eq!(dd.h, charge, "{}: H+ against the charge released", name(p));
    }
}

/// What an export of a single step says about the water that left, by code that
/// does not go through the box: molalities per kg, ionic strength, Davies.
struct Leaving {
    ph: f64,
    i: f64,
    l1: f64,
    m: [f64; N_ION],
}

fn leaving(ex: &Export, set: &Setting) -> Leaving {
    assert_eq!(ex.steps, 1);
    let kg = ex.water_mol as f64 * M_H2O / 1000.0;
    let m = |a: Aq| ex.load[a as usize] as f64 / kg;
    let i = 0.5 * (m(Aq::Na) + m(Aq::K) + 4.0 * m(Aq::Ca) + 4.0 * m(Aq::Mg) + m(Aq::HCO3));
    Leaving {
        ph: ex.ph_first,
        i,
        l1: log_gamma_davies(1.0, i, dh_a(set.t_k)),
        m: [m(Aq::Na), m(Aq::K), m(Aq::Ca), m(Aq::Mg), m(Aq::H4SiO4), m(Aq::Fe2)],
    }
}

/// log10 a(H4SiO4) of that water: the free silica after the H3SiO4- complex
/// (LLNL's HSiO3-, the one complex that matters for the single-phase boxes).
fn la_si_of(w: &Leaving, t_k: f64) -> f64 {
    let f = pw(analytic(t_k, &LLNL_HSIO3) + w.ph + 0.1 * w.i - w.l1);
    libm::log10(w.m[I_SI] / (1.0 + f)) + 0.1 * w.i
}

fn la_al_of(w: &Leaving, t_k: f64) -> f64 {
    let la_si = la_si_of(w, t_k);
    (analytic(t_k, &LLNL_GIBBSITE) - 3.0 * w.ph).min(0.5 * analytic(t_k, &LLNL_KAOLINITE) - 3.0 * w.ph - la_si)
}

#[test]
fn quartz_and_k_feldspar_leave_the_water_saturated_and_never_past_it() {
    // One 10-year step, 1e9 mol of 64 um grains, the runoff low enough that the
    // rate (area x P&K) far outruns what the water can carry. Omega recomputed
    // from the export alone: 1 to within the whole-mole rounding and the finite
    // kinetic reach, and never above 1 (a phase does not dissolve into water
    // that is past its saturation).
    let t = 16.0;
    let set = setting(t, 0.0003, LOG_P_AIR, 10.0);
    // Quartz: SiO2 = SiO2(aq).
    let mut l = layer_of(&[(Phase::Quartz, 1_000_000_000)]).with_texture(300, 6);
    let mut sol = feed(&set, 10.0);
    let ex = weather(&mut l, &mut sol, &set, 10.0).unwrap();
    let w = leaving(&ex, &set);
    let omega_q = pw(la_si_of(&w, set.t_k) - analytic(set.t_k, &LLNL_QUARTZ));
    println!("quartz alone, 16 C, 0.3 mm/yr: Si {:.3e} mol/kg, Omega {omega_q:.4}", w.m[I_SI]);
    assert!(omega_q <= 1.0 + 1e-3 && omega_q > 0.97, "quartz Omega {omega_q}");
    // K-feldspar: KAlSi3O8 + 4 H+ = K+ + Al+++ + 3 SiO2 + 2 H2O, Al by the buffer.
    let mut l = layer_of(&[(Phase::KFeldspar, 1_000_000_000)]).with_texture(300, 6);
    let mut sol = feed(&set, 10.0);
    let ex = weather(&mut l, &mut sol, &set, 10.0).unwrap();
    let w = leaving(&ex, &set);
    let lo = libm::log10(w.m[I_K]) + w.l1 + la_al_of(&w, set.t_k) + 3.0 * la_si_of(&w, set.t_k) + 4.0 * w.ph
        - analytic(set.t_k, &LLNL_KFELD);
    println!(
        "K-feldspar alone, 16 C, 0.3 mm/yr: K {:.3e} Si {:.3e} mol/kg, pH {:.2}, Omega {:.4}; box reports {:?}",
        w.m[I_K], w.m[I_SI], w.ph, pw(lo), ex.omega_first
    );
    assert!(pw(lo) <= 1.0 + 1e-3 && pw(lo) > 0.95, "K-feldspar Omega {}", pw(lo));
    assert!((pw(lo) - ex.omega_first[0].1).abs() < 0.02, "the box's own Omega differs from the recomputed one");
}

#[test]
fn the_pooled_plagioclase_has_one_omega_the_mole_weighted_stoichiometric_one() {
    // Labradorite An58: both end members carry the one Omega, the geometric mean
    // of IAP_i / (K_i x_i) weighted by mole fraction. Recomputed from a
    // single-step export (the box's Ca complexes, 3 % of Ca here, and the
    // H3SiO4- one are the only differences, hence 0.1 in log10).
    let set = setting(16.0, 1.612, LOG_P_AIR, 20.0);
    let mut l = kilauea(false);
    let (n_ab, n_an) = (l.mol_of(Phase::Albite) as f64, l.mol_of(Phase::Anorthite) as f64);
    let mut sol = feed(&set, 20.0);
    let ex = weather(&mut l, &mut sol, &set, 20.0).unwrap();
    let w = leaving(&ex, &set);
    let (x_ab, x_an) = (n_ab / (n_ab + n_an), n_an / (n_ab + n_an));
    let la_si = la_si_of(&w, set.t_k);
    let la_al = la_al_of(&w, set.t_k);
    let lo_ab = libm::log10(w.m[I_NA]) + w.l1 + la_al + 3.0 * la_si + 4.0 * w.ph - analytic(set.t_k, &LLNL_ALBITE);
    let lo_an = libm::log10(w.m[I_CA]) + 4.0 * w.l1 + 2.0 * la_al + 2.0 * la_si + 8.0 * w.ph - analytic(set.t_k, &LLNL_ANORTHITE);
    let pooled = x_ab * (lo_ab - libm::log10(x_ab)) + x_an * (lo_an - libm::log10(x_an));
    let boxed: Vec<f64> = ex.omega_first.iter().filter(|e| e.0 == Phase::Albite || e.0 == Phase::Anorthite).map(|e| e.1).collect();
    println!("labradorite: pure albite log Omega {lo_ab:.2}, pure anorthite {lo_an:.2}, pooled {pooled:.2} (box {:.2})", libm::log10(boxed[0]));
    assert_eq!(boxed.len(), 2);
    assert_eq!(boxed[0], boxed[1]);
    assert!((libm::log10(boxed[0]) - pooled).abs() < 0.1, "{} vs {pooled}", libm::log10(boxed[0]));
}

#[test]
fn kaolinite_desilicates_only_down_to_the_kaolinite_gibbsite_boundary() {
    // Kaolinite + 5 H2O = 2 gibbsite + 2 H4SiO4 runs while a(H4SiO4) is below
    // a_eq = sqrt(K_kao) / K_gib (the boundary where the Al held by kaolinite
    // and the Al held by gibbsite are equal) and stops there.
    let set = setting(16.0, 0.02, LOG_P_AIR, 10.0);
    let a_eq = pw(0.5 * (analytic(set.t_k, &LLNL_KAOLINITE) - 2.0 * analytic(set.t_k, &LLNL_GIBBSITE)));
    let n0 = 1_000_000_000i64;
    let mut l = layer_of(&[(Phase::Kaolinite, n0)]).with_texture(300, 6);
    let mut sol = feed(&set, 10.0);
    let ex = weather(&mut l, &mut sol, &set, 10.0).unwrap();
    let w = leaving(&ex, &set);
    let a_si = pw(la_si_of(&w, set.t_k));
    println!(
        "kaolinite alone, 16 C, 20 mm/yr: a(H4SiO4) {a_si:.3e}, boundary {a_eq:.3e}; gibbsite made {}",
        l.mol_of(Phase::Gibbsite)
    );
    assert!(l.mol_of(Phase::Gibbsite) > 0);
    assert!((a_si / a_eq).powi(2) <= 1.0 + 1e-3 && (a_si / a_eq).powi(2) > 0.95, "{a_si} vs {a_eq}");
    // With quartz beside it (4 um grains, so its rate outruns the water: quartz
    // alone would hold a = 10^-4.2 at 16 C, the boundary being 10^-4.5) the
    // water sits above the boundary, and kaolinite does not dissolve at all.
    let mut l = layer_of(&[(Phase::Kaolinite, n0), (Phase::Quartz, n0)]).with_texture(300, 2);
    let mut sol = feed(&set, 10.0);
    let ex = weather(&mut l, &mut sol, &set, 10.0).unwrap();
    let w = leaving(&ex, &set);
    println!("kaolinite + quartz: a(H4SiO4) {:.3e} (boundary {a_eq:.3e}); kaolinite lost {}", pw(la_si_of(&w, set.t_k)), n0 - l.mol_of(Phase::Kaolinite));
    assert!(pw(la_si_of(&w, set.t_k)) > a_eq);
    assert_eq!(l.mol_of(Phase::Kaolinite), n0);
    assert_eq!(l.mol_of(Phase::Gibbsite), 0);
}

#[test]
fn a_phase_in_water_past_its_saturation_does_not_dissolve() {
    // The Kilauea assemblage at low runoff, one step: every phase whose Omega
    // the box reports at 1 or above stays whole; every one below 1 loses moles.
    for ro in [0.05, 0.4, 1.6] {
        let set = setting(16.0, ro, LOG_P_AIR, 20.0);
        let mut l = kilauea(true);
        let l0 = l.clone();
        let mut sol = feed(&set, 20.0);
        let ex = weather(&mut l, &mut sol, &set, 20.0).unwrap();
        for &(p, om) in &ex.omega_first {
            let lost = l0.mol_of(p) - l.mol_of(p);
            if om >= 1.0 {
                assert_eq!(lost, 0, "{} dissolved at Omega {om} (runoff {ro})", name(p));
            } else if om < 0.5 {
                assert!(lost > 0, "{} did not dissolve at Omega {om} (runoff {ro})", name(p));
            }
        }
    }
}

#[test]
fn saturation_lifts_the_runoff_elasticity_but_not_to_dessert_s_one() {
    // d ln F / d ln R of the cation flux, 16 C, atmospheric CO2, the fresh
    // rock: 0.4 -> 4 m/yr. Before silicate saturation this was 0.014 (no
    // olivine) and 0.092 (with); the CO2 flux 0.015 and 0.110. Dessert's law is
    // 1.0. The silicates the water saturates at low runoff are quartz,
    // K-feldspar and the pyroxenes (and forsterite below 0.2 m/yr); the
    // plagioclase, as a stoichiometric solid solution, is not (its pure albite
    // end member is past saturation below 0.4 m/yr, its anorthite one is a
    // million times short of it), and silica is held by nothing here (no opal
    // or clay takes it up: the water holds 4e-3 mol/kg at 0.1 m/yr, three times
    // the 1.4e-3 of amorphous silica at 16 C, llnl.dat SiO2(am) line 15547).
    println!("\nrunoff m/yr   cation flux t/km2/yr (no olivine | olivine)   pH");
    // (Below 0.1 m/yr the pore water takes more than a fifth of the 20-year
    // step to flush, outside what `fresh_flux` and the quasi-steady box allow.)
    let runs = [0.1, 0.2, 0.4, 1.6, 4.0, 16.0];
    let mut last = [0.0f64; 2];
    let mut f = [[0.0f64; 6]; 2];
    for (i, &ro) in runs.iter().enumerate() {
        let (c0, _, p0) = fresh_flux(false, 16.0, ro, LOG_P_AIR);
        let (c1, _, p1) = fresh_flux(true, 16.0, ro, LOG_P_AIR);
        println!("{ro:8.2}      {c0:8.1} | {c1:8.1}      {p0:.2} | {p1:.2}");
        // More water never means less flux.
        assert!(c0 >= last[0] - 1e-9 && c1 >= last[1] - 1e-9, "flux fell with runoff at {ro}");
        last = [c0, c1];
        f[0][i] = c0;
        f[1][i] = c1;
    }
    let el = |a: f64, b: f64| libm::log(b / a) / libm::log(10.0);
    let (e0, e1) = (el(f[0][2], f[0][4]), el(f[1][2], f[1][4]));
    println!("elasticity 0.4 -> 4 m/yr: {e0:.3} without olivine, {e1:.3} with (Dessert 1.0; before saturation 0.014, 0.092)");
    assert!(e0 > 0.04 && e0 < 0.5, "{e0}");
    assert!(e1 > 0.10 && e1 < 0.5, "{e1}");
}

#[test]
fn the_water_the_box_makes_carries_dissolved_silica_and_aluminium_of_river_size() {
    // Gislason et al. 1996 (basalt-weathering.md 2.2): SW Iceland, 1980 mm/yr,
    // SiO2 27.3 t/km2/yr = 2.3e-4 mol/kg, Al (filtered) 101 kg/km2/yr = 1.9e-6
    // mol/kg. The model's silica is a first-step value of the fresh rock at 5 C
    // and that runoff; its aluminium is the dissolved Al(III) of water held at
    // kaolinite or gibbsite saturation, which a filtered river sample (colloids,
    // organics) exceeds, so it is bounded above by the river's.
    let set = setting(5.0, 1.982, LOG_P_AIR, 20.0);
    let mut l = kilauea(false);
    let mut sol = feed(&set, 20.0);
    let ex = weather(&mut l, &mut sol, &set, 20.0).unwrap();
    println!(
        "5 C, 1.98 m/yr, fresh Kilauea-norm rock, first step: pH {:.2}, Si {:.2e} mol/kg (Gislason 2.3e-4), dissolved Al {:.2e} mol/kg (filtered river 1.9e-6); complexes carry {:.1} % of the alkalinity",
        ex.ph_first,
        ex.si_first,
        ex.al_first,
        100.0 * ex.complexed_alk_first
    );
    assert!(ex.si_first > 2.3e-4 / 4.0 && ex.si_first < 2.3e-4 * 4.0, "Si {}", ex.si_first);
    assert!(ex.al_first > 1e-12 && ex.al_first < 1.9e-6, "Al {}", ex.al_first);
    // The complexes the pH solve leaves out of the alkalinity are a few per cent
    // of it at the benchmark's runoff.
    assert!(ex.complexed_alk_first < 0.05, "{}", ex.complexed_alk_first);
}

// ===========================================================================
// The column: water percolating down a stack of layers
// ===========================================================================
//
// Sources: source notes: maher.md (Maher 2010, EPSL 294: 101-110; Maher &
// Chamberlain 2014, Science 343: 1502-1504 and its Supplementary Materials).
// The mechanics tests pin what the column must do whatever the numbers; the
// quartz test checks it against Maher & Chamberlain's own closed forms; the
// benchmarks print before (the single 1 m box) and after (columns of 1 m
// layers of the same rock) and assert only the structural facts the sources
// support, each said beside it.

/// Element totals of a column + reservoir + (optionally) what left, in i128.
fn book_all(ls: &[Layer], sol: &[i64; N_EL], out: Option<&[i64; N_EL]>) -> [i128; N_EL] {
    let mut b = Book::of(ls).unwrap().el;
    for i in 0..N_EL {
        b[i] += sol[i] as i128;
        if let Some(o) = out {
            b[i] += o[i] as i128;
        }
    }
    b
}

/// A layer `h` m thick of one phase (0.7 solid, 1 mm grains, as `layer_of`).
fn mono_slice(p: Phase, h: f64) -> Layer {
    let vm = molar_volume(p).unwrap() * 1e-6;
    layer_of(&[(p, (h * 0.7 * AREA / vm).round() as i64)])
}

/// What a column of fresh Kilauea-norm layers does in its first step.
struct Col {
    /// Cation flux, t/km2/yr.
    cat: f64,
    /// CO2 consumption (HCO3- exported), 1e6 mol/km2/yr.
    co2: f64,
    ex: Export,
}

/// One step of a fresh column of `n` Kilauea-norm layers, each 1 m of 1 mm
/// grains: the profile the fresh rock holds. The step is five column transit
/// times (at least 200 years) so the quasi-steady column is flushed many times
/// in it; the flux is the export over the step.
fn column_flux(olivine: bool, n: usize, t_c: f64, runoff_m: f64, log_p: f64) -> Col {
    let mut ls: Vec<Layer> = (0..n).map(|_| kilauea(olivine)).collect();
    let probe = setting(t_c, runoff_m, log_p, 1.0);
    let transit: f64 = ls.iter().map(|l| residence_years(l, &probe).unwrap()).sum();
    let dt = (5.0 * transit).max(200.0);
    let set = setting(t_c, runoff_m, log_p, dt);
    let sol = feed(&set, dt);
    let ex = weather_column(&mut ls, sol, &set, dt);
    assert!(ex.refused.is_none() && ex.stop.is_none(), "{:?} {:?}", ex.refused, ex.stop);
    assert!(ex.flush_years.unwrap() <= dt / 5.0 + 1e-9, "the column is not quasi-steady");
    let km2 = AREA / 1e6;
    Col {
        cat: ex.cation_mass_g() / 1e6 / dt / km2,
        co2: ex.load[Aq::HCO3 as usize] as f64 / dt / 1e6 / km2,
        ex,
    }
}

/// d log F / d log q between two runoffs.
fn elasticity(f_lo: f64, f_hi: f64, q_lo: f64, q_hi: f64) -> f64 {
    libm::log(f_hi / f_lo) / libm::log(q_hi / q_lo)
}

#[test]
fn a_column_of_one_layer_is_the_box() {
    // The column is the box plus an inlet that is empty at the top: one layer
    // must give exactly what `weather` gives, to the mole and the bit.
    for olivine in [false, true] {
        let set = setting(16.0, 1.5, LOG_P_AIR, 20.0);
        let mut a = kilauea(olivine);
        let mut sol = feed(&set, 400.0);
        let sol0 = sol;
        let ex = weather(&mut a, &mut sol, &set, 400.0).unwrap();
        let mut b = vec![kilauea(olivine)];
        let col = weather_column(&mut b, sol0, &set, 400.0);
        assert!(col.refused.is_none() && col.stop.is_none());
        assert_eq!(b[0], a, "the layer after");
        assert_eq!(col.out, ex.out);
        assert_eq!(col.load, ex.load);
        assert_eq!(col.water_mol, ex.water_mol);
        assert_eq!(col.co2_consumed, ex.co2_consumed);
        assert_eq!((col.steps, col.years), (ex.steps, ex.years));
        assert_eq!((col.ph_first, col.ph_last, col.ph_mean), (ex.ph_first, ex.ph_last, ex.ph_mean));
        assert_eq!(col.omega_first, ex.omega_first);
        assert_eq!((col.al_first, col.si_first), (ex.al_first, ex.si_first));
        assert_eq!(col.flush_years, ex.flush_years);
        assert_eq!(col.unspent, sol, "what the box left in its reservoir is what the column reports unspent");
        assert_eq!(col.profile.len(), 1);
    }
}

#[test]
fn the_book_is_exact_down_a_column() {
    // Layers + reservoir left + what left the bottom, per element, in i128:
    // a mixed column (olivine basalt, calcite, half a metre of plain basalt,
    // a layer with nothing in it) over ten steps.
    let mut ls = vec![
        kilauea(true),
        layer_of(&[(Phase::Calcite, 600_000_000)]),
        kilauea_thick(false, 0.5),
        Layer::new(Origin::Intruded, 0).with_texture(300, 10),
    ];
    let set = setting(16.0, 1.0, LOG_P_AIR, 20.0);
    let years = 200.0;
    let sol = feed(&set, years);
    let before = book_all(&ls, &sol, None);
    let parts: f64 = ls.iter().map(|l| residence_years(l, &set).unwrap()).sum();
    let ex = weather_column(&mut ls, sol, &set, years);
    assert!(ex.refused.is_none() && ex.stop.is_none(), "{:?} {:?}", ex.refused, ex.stop);
    assert_eq!(ex.steps, 10);
    assert_eq!(book_all(&ls, &ex.unspent, Some(&ex.out)), before, "the book moved");
    assert_eq!(ex.charge(), 0, "export is not charge neutral");
    assert!(ex.cation_eq() > 0.0 && ex.load[Aq::HCO3 as usize] > 0);
    // The export is the species the column made, the runoff and its CO2.
    let mut want = [0i128; N_EL];
    for a in Aq::ALL {
        for &(e, n) in a.formula() {
            want[at(e)] += ex.load[a as usize] as i128 * n as i128;
        }
    }
    want[at(El::H)] += 2 * ex.water_mol as i128;
    want[at(El::O)] += ex.water_mol as i128;
    let co2 = ex.out[at(El::C)] as i128 - want[at(El::C)];
    assert!(co2 > 0);
    want[at(El::C)] += co2;
    want[at(El::O)] += 2 * co2;
    for i in 0..N_EL {
        assert_eq!(ex.out[i] as i128, want[i], "{:?}", ELS[i]);
    }
    // The column's transit is the sum of its layers' as they stood before the
    // run (the empty one adds none).
    let t = ex.flush_years.unwrap();
    assert!(near(t, parts, 1e-12), "{t} vs {parts}");
    assert_eq!(ex.profile.len(), 4);
    println!(
        "mixed 4-layer column, 200 yr: transit {:.2} yr, pH down the column {:.2?}, cations {:.3?} meq/kg",
        t,
        ex.profile.iter().map(|p| p.ph).collect::<Vec<_>>(),
        ex.profile.iter().map(|p| p.cations_eq_kg * 1e3).collect::<Vec<_>>()
    );
}

#[test]
fn water_that_has_loaded_up_dissolves_less_downstream() {
    // Two identical layers of the olivine basalt. The second meets water that
    // already carries the first's solutes, at a higher pH, so its minerals sit
    // closer to saturation and it dissolves less: the throttle that makes a
    // column's flux depend on runoff.
    let set = setting(16.0, 0.4, LOG_P_AIR, 20.0);
    let mut ls = vec![kilauea(true), kilauea(true)];
    let before = ls.clone();
    let sol = feed(&set, 20.0);
    let ex = weather_column(&mut ls, sol, &set, 20.0);
    assert!(ex.refused.is_none() && ex.stop.is_none());
    let lost = |k: usize, p: Phase| before[k].mol_of(p) - ls[k].mol_of(p);
    // (Diopside, enstatite and quartz are at saturation in the top layer at
    // this runoff and lose nothing in either.)
    for p in [Phase::Forsterite, Phase::Anorthite] {
        let (up, down) = (lost(0, p), lost(1, p));
        println!("{}: the upper layer lost {up} mol, the lower {down} mol", name(p));
        assert!(up > 0 && down < up, "{}: {down} downstream of {up}", name(p));
    }
    // The profile: pH and the load rise down the column, by less each layer.
    let (a, b) = (ex.profile[0], ex.profile[1]);
    assert!(b.ph > a.ph && b.cations_eq_kg > a.cations_eq_kg && b.si_mol_kg > a.si_mol_kg);
    assert!(b.cations_eq_kg < 2.0 * a.cations_eq_kg, "the second layer added as much as the first");
    assert!(ex.ph_first == b.ph, "the export's pH is the bottom layer's");
    // So a column of two exports more than one layer and less than two boxes.
    let mut one = vec![kilauea(true)];
    let one_ex = weather_column(&mut one, feed(&set, 20.0), &set, 20.0);
    let (c1, c2) = (one_ex.cation_mass_g(), ex.cation_mass_g());
    assert!(c2 > c1 && c2 < 2.0 * c1, "one {c1} two {c2}");
}

#[test]
fn a_layer_with_nothing_to_dissolve_only_passes_the_water_on() {
    let set = setting(16.0, 1.0, LOG_P_AIR, 20.0);
    let run = |ls: &mut Vec<Layer>| weather_column(ls, feed(&set, 100.0), &set, 100.0);
    let mut a = vec![kilauea(true)];
    let mut b = vec![kilauea(true), Layer::new(Origin::Intruded, 0).with_texture(300, 10)];
    let mut c = vec![Layer::new(Origin::Intruded, 0).with_texture(300, 10), kilauea(true)];
    let (ea, eb, ec) = (run(&mut a), run(&mut b), run(&mut c));
    assert_eq!(ea.out, eb.out, "an empty layer below changed the export");
    assert_eq!(ea.load, eb.load);
    assert_eq!(ea.water_mol, eb.water_mol);
    assert_eq!(a[0], b[0]);
    // And above: the same, since pure rain arrives at rain's own equilibrium.
    assert_eq!(ea.load, ec.load);
    assert_eq!(a[0], c[1]);
}

#[test]
fn a_column_the_reservoir_cannot_pay_for_stops_and_a_refused_call_changes_nothing() {
    let set = setting(16.0, 1.5, LOG_P_AIR, 20.0);
    let mut ls = vec![kilauea(true), kilauea(false), kilauea(true)];
    // Water for 3 of the 10 steps.
    let sol = feed(&set, 60.0);
    let before = book_all(&ls, &sol, None);
    let ex = weather_column(&mut ls, sol, &set, 200.0);
    assert!(matches!(ex.stop, Some(Stop::Starved(_))), "{:?}", ex.stop);
    assert!(ex.refused.is_none());
    assert!(ex.steps >= 2 && ex.steps < 10, "{} steps", ex.steps);
    assert!(near(ex.years, ex.steps as f64 * 20.0, 1e-9));
    assert_eq!(book_all(&ls, &ex.unspent, Some(&ex.out)), before);
    // No reservoir at all: nothing happens.
    let mut l2 = vec![kilauea(true), kilauea(false)];
    let l2_before = l2.clone();
    let ex2 = weather_column(&mut l2, [0i64; N_EL], &set, 200.0);
    assert_eq!(ex2.steps, 0);
    assert!(ex2.stop.is_some());
    assert_eq!(l2, l2_before);
    assert_eq!(ex2.unspent, [0i64; N_EL]);
    assert!(ex2.out.iter().all(|&x| x == 0));

    // Refusals: each says why, changes no layer, and hands the reservoir back.
    let sol = feed(&set, 200.0);
    let good = vec![kilauea(false)];
    let cases: Vec<(&str, Vec<Layer>, Setting, f64)> = vec![
        ("hot", good.clone(), Setting { t_k: 400.0, ..set }, 200.0),
        ("no runoff", good.clone(), Setting { runoff_m_per_yr: 0.0, ..set }, 200.0),
        ("no co2", good.clone(), Setting { p_co2_atm: -1.0, ..set }, 200.0),
        ("no area", good.clone(), Setting { area_m2: 0.0, ..set }, 200.0),
        ("no dt", good.clone(), Setting { dt_years: f64::NAN, ..set }, 200.0),
        ("negative years", good.clone(), set, -1.0),
        ("no layers", Vec::new(), set, 200.0),
        ("a bad layer", vec![kilauea(false), Layer::new(Origin::Intruded, 0).with_texture(2000, 10)], set, 200.0),
    ];
    for (what, mut ls, st, yrs) in cases {
        let snap = ls.clone();
        let ex = weather_column(&mut ls, sol, &st, yrs);
        assert!(ex.refused.is_some(), "{what}: not refused");
        assert_eq!(ls, snap, "{what}: a layer changed");
        assert_eq!(ex.unspent, sol, "{what}: the reservoir was not handed back");
        assert_eq!((ex.steps, ex.out), (0, [0i64; N_EL]), "{what}");
    }
    // Zero years: a good call that does nothing; the transit is still reported.
    let mut z = vec![kilauea(false), kilauea(false)];
    let ex = weather_column(&mut z, sol, &set, 0.0);
    assert!(ex.refused.is_none() && ex.stop.is_none() && ex.steps == 0);
    assert_eq!(ex.unspent, sol);
    assert!(ex.flush_years.unwrap() > 0.0);
}

// ---------------------------------------------------------------------------
// Against Maher & Chamberlain's closed forms
// ---------------------------------------------------------------------------

#[test]
fn the_reference_formulas_are_the_papers_and_behave() {
    // tau = e^2 (SI p. 2).
    assert!(near(MAHER_TAU, libm::exp(2.0), 1e-12));
    // Eq. 1 / S9: Dw = L phi Rn / Ceq, here by hand: 0.1 m x 1085 umol/L/yr /
    // 375 umol/L = 0.289 m/yr, the paper's "global maximum Dw" of 0.3.
    assert!(near(maher_dw(0.1, 1085.0, 375.0), 0.2893, 1e-4));
    // S10 with C0 = 0: C -> 0 as Dw/q -> 0, C -> Ceq as it grows, half at tau Dw = q.
    assert!(maher_mixed(375.0, 0.0, 1e-6, 1.0, MAHER_TAU) < 4e-3);
    assert!(maher_mixed(375.0, 0.0, 1e6, 1.0, MAHER_TAU) > 374.99);
    assert!(near(maher_mixed(375.0, 0.0, 1.0 / MAHER_TAU, 1.0, MAHER_TAU), 187.5, 1e-9));
    // With an initial concentration, the weighted mean S10 prints.
    assert!(near(maher_mixed(375.0, 100.0, 0.3, 1.0, MAHER_TAU), (100.0 + 375.0 * 2.2167) / 3.2167, 1e-3));
    // Mixing dilutes: the exponential-travel-time mean is below the single
    // flowpath's (SI Fig. S1), at every Dw / q; both -> Ceq at large Dw / q.
    for x in [0.01, 0.1, 1.0, 3.0, 10.0] {
        assert!(maher_mixed(1.0, 0.0, x, 1.0, 1.0) < maher_piston(1.0, 0.0, x, 1.0, 1.0));
    }
    // The elasticity: the analytic derivative of W = q C(q), by finite difference.
    for (dw, q) in [(0.3, 0.4), (0.3, 4.0), (0.03, 1.0), (3.0, 1.0)] {
        let w = |q: f64| q * maher_mixed(1.0, 0.0, dw, q, MAHER_TAU);
        let h = 1e-6;
        let fd = (libm::log(w(q * (1.0 + h))) - libm::log(w(q * (1.0 - h)))) / (libm::log(1.0 + h) - libm::log(1.0 - h));
        assert!(near(fd, maher_elasticity(dw, q, MAHER_TAU), 1e-6), "Dw {dw} q {q}: {fd}");
    }
    // The numbers the notes quote: Dw 0.3 gives 0.85 at 0.4 m/yr and 0.36 at 4.
    assert!(near(maher_elasticity(0.3, 0.4, MAHER_TAU), 0.847, 1e-3));
    assert!(near(maher_elasticity(0.3, 4.0, MAHER_TAU), 0.356, 1e-3));
}

#[test]
fn a_quartz_column_follows_the_mixed_form_for_one_layer_and_tends_to_the_single_flowpath() {
    // Quartz, SiO2 + 2 H2O = H4SiO4, is the one silicate whose throttle is
    // first order in the load: r = r0 A (1 - m / m_eq), so a quartz layer is
    // exactly Maher's dc/dt = Rn (1 - c / ceq) (SI S7) and the box's balance
    // is S10 with tau = 1: c / ceq = Da / (1 + Da), Da = Dw / q. N layers in
    // series each with Da / N give c / ceq = 1 - (1 + Da / N)^-N, which tends to
    // the single flowpath S3, 1 - exp(-Da). Dw is built from the model's own
    // numbers: Dw = r0 A / (ceq kg per m/yr).
    let t_c = 16.0;
    let tk = 273.15 + t_c;
    let p = pw(LOG_P_AIR);
    let ceq = pw(log_k_diss(D_QUARTZ, tk));
    let a_h = pw(-rain(tk, p).ph);
    let r0 = pk_rate_unit_pq(Mineral::Quartz, tk, a_h, Some(p), 0.0);
    let total_m = 40.0;
    let run = |n: usize, q: f64| -> (f64, f64) {
        let mut ls: Vec<Layer> = (0..n).map(|_| mono_slice(Phase::Quartz, total_m / n as f64)).collect();
        let area: f64 =
            ls.iter().map(|l| l.mol_of(Phase::Quartz) as f64 * area_per_mol(Phase::Quartz, grain_m(l)).unwrap()).sum();
        let dw = r0 * area / (ceq * AREA * RHO_W / YEAR_S);
        let dt = 300.0;
        let set = setting(t_c, q, LOG_P_AIR, dt);
        let ex = weather_column(&mut ls, feed(&set, dt), &set, dt);
        assert!(ex.refused.is_none() && ex.stop.is_none());
        assert!(ex.flush_years.unwrap() <= dt / 5.0);
        // Mean concentration of the water leaving, over its saturation.
        let c = ex.load[Aq::H4SiO4 as usize] as f64 / (q * AREA * RHO_W * dt);
        (c / ceq, dw)
    };
    println!(
        "\nquartz, {total_m} m, 16 C: c / ceq of the water leaving (model | exact first-order series), Dw from r0 = {r0:.3e} mol/m2/s, ceq = {ceq:.3e} mol/kg"
    );
    println!("{:>6} {:>7} {:>8} | {}", "q", "Dw", "Da", "N = 1, 2, 4, 8, 40 | single flowpath S3");
    for q in [0.4, 1.6, 4.0] {
        let mut row = String::new();
        let mut prev = 0.0;
        let mut dw0 = 0.0;
        for n in [1usize, 2, 4, 8, 40] {
            let (c, dw) = run(n, q);
            dw0 = dw;
            let da = dw / q;
            let exact = 1.0 - libm::pow(1.0 + da / n as f64, -(n as f64));
            row += &format!(" {c:.4}|{exact:.4}");
            assert!((c / exact - 1.0).abs() < 2e-3, "q {q} N {n}: model {c} exact {exact}");
            assert!(c > prev, "more stages in series must load the water more");
            prev = c;
            if n == 1 {
                // S10 itself, written with the paper's function.
                let s10 = maher_mixed(1.0, 0.0, dw, q, 1.0);
                assert!((c / s10 - 1.0).abs() < 2e-3, "q {q}: model {c} S10 {s10}");
            }
        }
        let piston = maher_piston(1.0, 0.0, dw0, q, 1.0);
        // 40 tanks in series sit within x^2 / 2N of the plug (4 % at x = 1.8).
        assert!(prev < piston && (prev / piston - 1.0).abs() < 0.05, "q {q}: 40 stages {prev}, S3 {piston}");
        println!("{q:6.1} {dw0:7.3} {:8.3} |{row} | {piston:.4}", dw0 / q);
    }
    // The flux and its elasticity over 0.4 -> 4 m/yr, one stage and a deep column.
    let flux = |n: usize, total: f64, q: f64| {
        let mut ls: Vec<Layer> = (0..n).map(|_| mono_slice(Phase::Quartz, total / n as f64)).collect();
        let dt = 600.0;
        let set = setting(t_c, q, LOG_P_AIR, dt);
        let ex = weather_column(&mut ls, feed(&set, dt), &set, dt);
        assert!(ex.refused.is_none() && ex.stop.is_none());
        ex.load[Aq::H4SiO4 as usize] as f64 / dt
    };
    let dw = run(1, 1.0).1;
    let e1 = elasticity(flux(1, 40.0, 0.4), flux(1, 40.0, 4.0), 0.4, 4.0);
    let w = |q: f64| q * maher_mixed(1.0, 0.0, dw, q, 1.0);
    let e1_paper = elasticity(w(0.4), w(4.0), 0.4, 4.0);
    assert!(near(e1, e1_paper, 2e-3), "one stage: model {e1} S10 {e1_paper}");
    // A column deep enough for Da >> 1 at the top runoff is at the
    // thermodynamic limit: flux = q ceq, elasticity 1 (Maher 2010 Eq. 4 beyond Leq).
    let deep = elasticity(flux(100, 4000.0, 0.4), flux(100, 4000.0, 4.0), 0.4, 4.0);
    println!(
        "quartz runoff elasticity 0.4 -> 4 m/yr: 40 m in one stage {e1:.3} (S10 {e1_paper:.3}, Dw {dw:.3} m/yr); 4 km in 100 stages {deep:.3}"
    );
    assert!(deep > 0.95, "{deep}");
    assert!(e1 < 0.6, "{e1}");
}

// ---------------------------------------------------------------------------
// Benchmarks: runoff elasticity, temperature, the catchments
// ---------------------------------------------------------------------------

#[test]
fn runoff_elasticity_rises_with_column_depth_toward_dessert_s_one() {
    // d ln F / d ln R of the cation flux, 16 C, atmospheric CO2, fresh rock,
    // 0.4 -> 4 m/yr, against the depth of the column (1 m layers). Dessert et
    // al. 2003: flux proportional to runoff (1.0). Before: the single 1 m box,
    // 0.073 without olivine and 0.154 with (printed by
    // `saturation_lifts_the_runoff_elasticity_but_not_to_dessert_s_one`; the
    // one-layer row below is the same box in one 200-yr step). Maher &
    // Chamberlain 2014 Eq. 3: W = q C with
    // C = Ceq x / (1 + x), x = tau Dw / q, so the elasticity is x / (1 + x) and
    // Dw follows from it; their global river Dw runs 0.003 to 0.3 m/yr
    // (mean 0.03) and the paper says basalt rivers are at the high end.
    // Maher 2010 Table 1: the equilibration length of feldspar at 1 m/yr is
    // 15 to 27 m and at 10 m/yr 160 to 320 m, so a column must be a few
    // hundred metres deep for the water to saturate at 4 m/yr.
    println!("\nrunoff elasticity 0.4 -> 4 m/yr at 16 C, fresh rock, 1 m layers");
    println!(
        "{:>5} | {:>9} {:>9} {:>6} {:>9} {:>11} | {:>9} {:>9} {:>6} {:>9}",
        "m", "no-ol 0.4", "no-ol 4", "el", "Dw m/yr", "meq/kg @1.6", "ol 0.4", "ol 4", "el", "Dw m/yr"
    );
    let depths = [1usize, 3, 10, 30, 100, 300];
    let mut el = [[0.0f64; 6]; 2];
    for (di, &n) in depths.iter().enumerate() {
        let mut line = format!("{n:>5} |");
        for (oi, olivine) in [false, true].into_iter().enumerate() {
            let lo = column_flux(olivine, n, 16.0, 0.4, LOG_P_AIR);
            let hi = column_flux(olivine, n, 16.0, 4.0, LOG_P_AIR);
            let e = elasticity(lo.cat, hi.cat, 0.4, 4.0);
            el[oi][di] = e;
            // Maher's Eq. 3 at the geometric-mean runoff: x / (1 + x) = e.
            let q_mid = libm::sqrt(0.4 * 4.0);
            let dw = e * q_mid / (1.0 - e);
            if oi == 0 {
                let mid = column_flux(olivine, n, 16.0, 1.6, LOG_P_AIR);
                let m = mid.ex.profile.last().unwrap().cations_eq_kg * 1e3;
                line += &format!(" {:9.1} {:9.1} {e:6.3} {dw:9.3} {m:11.2} |", lo.cat, hi.cat);
            } else {
                line += &format!(" {:9.1} {:9.1} {e:6.3} {dw:9.3}", lo.cat, hi.cat);
            }
        }
        println!("{line}");
    }
    println!("Dessert 2003: 1.0 | before (single box): 0.073 without olivine, 0.154 with | M&C 2014 global Dw 0.003-0.3 m/yr (mean 0.03)");
    for oi in 0..2 {
        // More depth, never less elasticity.
        for di in 1..depths.len() {
            assert!(el[oi][di] >= el[oi][di - 1] - 1e-3, "olivine {oi}: elasticity fell with depth: {:?}", el[oi]);
        }
        // One layer is still the old box on the kinetic plateau, and the
        // deepest column (300 m, several times the 60 to 120 m that Maher's
        // Table 1 interpolates to for Leq of feldspar at 4 m/yr) is near the
        // thermodynamic limit for most of the decade.
        assert!(el[oi][0] < 0.2, "{}", el[oi][0]);
        assert!(el[oi][5] > 0.6 && el[oi][5] < 1.05, "{}", el[oi][5]);
    }
}

#[test]
fn the_temperature_law_weakens_as_the_column_saturates() {
    // Dessert eqs. 2 and 3: f propto exp(0.0642 T) and exp(0.0677 T), the
    // single box's 0.063 sits inside that. Maher 2010 Section 3.4: where
    // weathering is transport-controlled (the water at saturation) "the effect
    // of temperature on weathering rates is due largely to changes in the
    // solubility of minerals", a weak one: albite's solubility changes about
    // 20 % over 13 to 25 C against a factor of 3 in its rate. So the exponent
    // must fall as the column deepens; the 1 m box keeps Dessert's.
    println!("\nd ln F / dT between 2 and 25 C at 1.5 m/yr, atmospheric CO2, no olivine");
    let mut last = f64::INFINITY;
    for n in [1usize, 3, 10, 30, 100] {
        let c2 = column_flux(false, n, 2.0, 1.5, LOG_P_AIR).cat;
        let c25 = column_flux(false, n, 25.0, 1.5, LOG_P_AIR).cat;
        let s = libm::log(c25 / c2) / 23.0;
        println!("  {n:>3} m: {s:.4}  (Dessert 0.0677 cations; span 0.0553 to 0.0677)");
        if n == 1 {
            assert!((0.0553..=0.0677).contains(&s), "the box's exponent {s}");
        }
        assert!(s < last + 1e-4, "exponent rose with depth at {n}: {s} after {last}");
        last = s;
    }
    assert!(last < 0.0553, "a 100 m column kept the kinetic exponent: {last}");
}

#[test]
fn dessert_and_gislason_catchments_against_columns_of_growing_depth() {
    // The Table 1 catchments (and Gislason's SW Iceland) of the single-box
    // benchmark, now with columns of 1 m layers of the same fresh rock.
    // Geometric mean of model / measured, cations and CO2; the olivine-free
    // rock at atmospheric CO2. The box is `fresh_flux` (20 yr steps over 200 yr);
    // a column is one step of five transits (>= 200 yr).
    println!("\nmodel / measured, geometric mean over the 11 catchments, no olivine, p_CO2 10^-3.5");
    println!("{:>6} | {:>8} {:>8} | {:>11} {:>11}", "layers", "cations", "CO2", "worst cat", "worst CO2");
    let mut last = 0.0;
    for n in [0usize, 1, 3, 10, 30] {
        let (mut lc, mut lk) = (0.0, 0.0);
        let (mut wc, mut wk) = (1.0f64, 1.0f64);
        for &(_, tc, ro, cat, co2) in CATCHMENTS.iter() {
            let (mc, mk) = if n == 0 {
                let f = fresh_flux(false, tc, ro / 1000.0, LOG_P_AIR);
                (f.0, f.1)
            } else {
                let c = column_flux(false, n, tc, ro / 1000.0, LOG_P_AIR);
                (c.cat, c.co2)
            };
            lc += libm::log(mc / cat);
            lk += libm::log(mk / co2);
            if (mc / cat).max(cat / mc) > wc.max(1.0 / wc) {
                wc = mc / cat;
            }
            if (mk / co2).max(co2 / mk) > wk.max(1.0 / wk) {
                wk = mk / co2;
            }
        }
        let (gc, gk) = (libm::exp(lc / 11.0), libm::exp(lk / 11.0));
        println!(
            "{:>6} | {gc:8.2} {gk:8.2} | {wc:>11.2} {wk:>11.2}   {}",
            if n == 0 { "box".to_string() } else { n.to_string() },
            if n == 0 { "(the single box, `fresh_flux`: the benchmark above)" } else { "" }
        );
        if n == 0 || n == 1 {
            assert!((1.0 / 2.21..=2.21).contains(&gc), "cation geometric mean {gc} at {n}");
        }
        // Each metre of column adds flux, so the ratio grows with depth.
        assert!(gc >= last - 1e-9, "the ratio fell with depth: {gc} after {last}");
        last = gc;
    }
    println!(
        "the saturated water is the limit: the 100 m column at 1.6 m/yr leaves at {:.0} meq/kg of cations against 0.2-0.7 in Dessert's basalt rivers (open CO2, no silica sink)",
        column_flux(false, 100, 16.0, 1.6, LOG_P_AIR).ex.profile.last().unwrap().cations_eq_kg * 1e3
    );
}

#[test]
fn feldspar_equilibration_lengths_against_maher_2010_table_1() {
    // Maher 2010 Table 1: the distance Leq over which water loads to saturation
    // in a feldspar column (CrunchFlow, 13 C, rain of pH 5.13), by flow rate:
    //   q m/yr    K-feldspar        albite
    //   0.1       2.0 +/- 0.7       3.2 +/- 1.0
    //   1.0       15.5 +/- 2.8      27.4 +/- 8.5
    //   10        160 +/- 34        321 +/- 21
    // (and 0.01: 0.9, 1.6; anorthite 2.1, 17.5, 174 at 0.1, 1, 10.) Leq = q
    // ceq / Rd is the length from the water's initial gradient (his Eq. 4:
    // dc/dz = (ceq - c0) / Leq), so it grows in proportion to the flow. Here:
    // columns of the single phase in slices growing from 1 cm, the water open
    // to 10^-2.5 atm CO2, which at 13 C is rain of pH 5.13 (printed), the
    // saturation value read at the foot of a column far deeper than Leq and Leq
    // from the first slice. The model's areas are geometric 1 mm grains and the
    // paper's are measured ones, so only the proportion to q, and the order of
    // size, are asserted. (Anorthite alone is left out: it weathers to kaolinite
    // without releasing silica, so its Omega stays zero and no column of it
    // saturates.)
    let tk = 273.15 + 13.0;
    println!("\nrain at 13 C, 10^-{}: pH {:.3} (Maher 2010: 5.13)", 2.5, rain(tk, pw(LOG_P_SOIL)).ph);
    assert!(near(rain(tk, pw(LOG_P_SOIL)).ph, 5.13, 0.02));
    let table = [(Phase::KFeldspar, [2.0, 15.5, 160.0]), (Phase::Albite, [3.2, 27.4, 321.0])];
    for (p, maher) in table {
        let mut leq = [0.0f64; 3];
        for (i, q) in [0.1, 1.0, 10.0].into_iter().enumerate() {
            // 500 m per m/yr deep: 14 Leq of albite, 100 of K-feldspar by Maher's
            // numbers, and a transit of 150 yr (porosity 0.3) at every flow rate,
            // so the step can be long against the transit and short against the
            // time the top centimetre takes to dissolve.
            let mut hs = Vec::new();
            let (mut h, mut z) = (0.01, 0.0);
            while z < 500.0 * q {
                hs.push(h);
                z += h;
                h *= 1.25;
            }
            let mut ls: Vec<Layer> = hs.iter().map(|&h| mono_slice(p, h)).collect();
            let probe = setting(13.0, q, LOG_P_SOIL, 1.0);
            let transit: f64 = ls.iter().map(|l| residence_years(l, &probe).unwrap()).sum();
            let dt = (5.0 * transit).max(50.0);
            assert!(dt < 2000.0, "{dt}");
            let set = setting(13.0, q, LOG_P_SOIL, dt);
            let ex = weather_column(&mut ls, feed(&set, dt), &set, dt);
            assert!(ex.refused.is_none() && ex.stop.is_none(), "{:?} {:?}", ex.refused, ex.stop);
            let c_sat = ex.profile.last().unwrap().cations_eq_kg;
            // The water has saturated: the last slices add almost nothing.
            let c_prev = ex.profile[ex.profile.len() - 6].cations_eq_kg;
            assert!(c_sat < c_prev * 1.05, "{}: not saturated by the foot at {q} m/yr", name(p));
            leq[i] = c_sat * hs[0] / ex.profile[0].cations_eq_kg;
        }
        let slope = |a: usize, b: usize| libm::log(leq[b] / leq[a]) / libm::log(10.0);
        let mslope = |a: usize, b: usize| libm::log(maher[b] / maher[a]) / libm::log(10.0);
        println!(
            "{:10} Leq m at q = 0.1, 1, 10 m/yr: model {:6.1} {:6.1} {:6.1} | Maher {:6.1} {:6.1} {:6.1} | model/Maher {:.2} {:.2} {:.2} | log-slope 1->10: model {:.2} Maher {:.2}, 0.1->1: model {:.2} Maher {:.2}",
            name(p), leq[0], leq[1], leq[2], maher[0], maher[1], maher[2],
            leq[0] / maher[0], leq[1] / maher[1], leq[2] / maher[2], slope(1, 2), mslope(1, 2), slope(0, 1), mslope(0, 1)
        );
        // Proportional to the flow (his log-slopes 0.89 to 1.07 over the two
        // decades), as Eq. 4 has it: Leq = q ceq / Rd.
        assert!((0.9..=1.1).contains(&slope(1, 2)), "{}: slope 1 -> 10 is {}", name(p), slope(1, 2));
        assert!((0.9..=1.1).contains(&slope(0, 1)), "{}: slope 0.1 -> 1 is {}", name(p), slope(0, 1));
        // Metres to hundreds of metres, as his: albite within a factor of 2 of
        // his at every flow rate (the area is the geometric one, an accident
        // of the 1 mm grains that is not asserted to be more than that),
        // K-feldspar within a factor of 5 (the model's K-feldspar is the faster
        // to saturate by 3.5).
        let tol = if p == Phase::Albite { 2.0 } else { 5.0 };
        for i in 0..3 {
            assert!(leq[i] / maher[i] > 1.0 / tol && leq[i] / maher[i] < tol, "{}: {:?} vs {:?}", name(p), leq, maher);
        }
    }
}

// ===========================================================================
// The deep column: CO2 closed below the soil zone, and the silica and cation
// sinks (opal, smectite)
// ===========================================================================
//
// Sources: `soil-co2.md` (Maher 2010's soil PCO2 0.01 bar, Trainer & Heath's
// 1 to 3 % as Dyer & Brook 1991 quote them) for the soil air; the LLNL
// log K's of SiO2(am) and Montmor-Ca (llnl.dat lines 15547 and 13860).

/// The soil air's CO2 pressure of the deep benchmarks: 10^-2 atm, Maher 2010's
/// own soil value (and the 1 % Trainer & Heath assume for the non-growing season).
const LOG_P_SOIL_1PCT: f64 = -2.0;

/// `column_flux` under a `ColumnModel`.
fn column_flux_with(model: ColumnModel, olivine: bool, n: usize, t_c: f64, runoff_m: f64, log_p: f64) -> Col {
    let mut ls: Vec<Layer> = (0..n).map(|_| kilauea(olivine)).collect();
    let probe = setting(t_c, runoff_m, log_p, 1.0);
    let transit: f64 = ls.iter().map(|l| residence_years(l, &probe).unwrap()).sum();
    let dt = (5.0 * transit).max(200.0);
    let set = setting(t_c, runoff_m, log_p, dt);
    let sol = feed(&set, dt);
    let ex = weather_column_with(&mut ls, sol, &set, dt, &model);
    assert!(ex.refused.is_none() && ex.stop.is_none(), "{:?} {:?}", ex.refused, ex.stop);
    assert!(ex.flush_years.unwrap() <= dt / 5.0 + 1e-9, "the column is not quasi-steady");
    let km2 = AREA / 1e6;
    Col {
        cat: ex.cation_mass_g() / 1e6 / dt / km2,
        co2: ex.load[Aq::HCO3 as usize] as f64 / dt / 1e6 / km2,
        ex,
    }
}

#[test]
fn the_sinks_llnl_constants_reproduce_their_printed_log_k_and_enthalpy() {
    // As `the_llnl_constants_reproduce_...` for the entries the sinks add.
    // llnl.dat prints log_k 2.4952 and -delta_H -100.154 kJ for Montmor-Ca
    // (lines 13860-13866), log_k -2.7136, -delta_H +20.0539 kJ for SiO2(am)
    // (lines 15547-15553) and log_k 6.1396, -delta_H -75.844 kJ for Analcime
    // (lines 10056-10062); the -analytic fit is within the file's own 0.14 of
    // log_k for the minerals.
    const R: f64 = 8.314462618e-3;
    let t = 298.15;
    for (nm, a, lk, dh) in [
        ("Montmor-Ca", &LLNL_MONTMOR_CA, 2.4952, -100.154),
        ("SiO2(am)", &LLNL_SIO2_AM, -2.7136, 20.0539),
        ("Analcime", &LLNL_ANALCIME, 6.1396, -75.844),
    ] {
        let an = analytic(t, a);
        let slope = analytic(t + 0.5, a) - analytic(t - 0.5, a);
        let dh_an = slope * LN10 * R * t * t;
        println!("{nm:11} analytic {an:8.4} log_k {lk:8.4} diff {:7.4} | dH {dh_an:8.2} printed {dh:8.2}", an - lk);
        assert!((an - lk).abs() <= 0.35, "{nm}: analytic {an} vs log_k {lk}");
        assert!((dh_an - dh).abs() <= 5.0, "{nm}: dH {dh_an} vs {dh}");
    }
}

#[test]
fn the_sink_reactions_balance_and_the_saturation_formulas_are_llnls() {
    // Opal: H4SiO4 = opal + 2 H2O, one bundle one mole of opal.
    let (n, aq) = sink_stoich(Phase::Opal).unwrap();
    assert_eq!(n, 1);
    assert_eq!(aq[Aq::H4SiO4 as usize], -1);
    assert_eq!(aq[Aq::H2O as usize], 2);
    // Smectite: a bundle makes 2 smectite out of 311 kaolinite (315, less the 4
    // the K-feldspar run leaves) + 106 goethite (90 and the 16 that the backward
    // oxidation turns into Fe++) + 8 K-feldspar + 100 Ca++ + 140 Mg++ + 884 H4SiO4
    // (900, less the 16 the K-feldspar run releases) and 8 CO2(aq), and gives
    // 488 H+ (520 less the 32 the oxidation takes), 1795 H2O (1815 + 24 - 44), 4
    // O2(aq) and 8 HCO3-. K+ is made (8) and used (8): the net is nil, which is
    // what takes the water's K out of the sink's budget.
    let (n, aq) = sink_stoich(Phase::Smectite).unwrap();
    assert_eq!(n, 2);
    let want = [
        (Aq::K, 0),
        (Aq::Ca, -100),
        (Aq::Mg, -140),
        (Aq::H4SiO4, -884),
        (Aq::Hplus, 488),
        (Aq::H2O, 1795),
        (Aq::O2aq, 4),
        (Aq::CO2aq, -8),
        (Aq::HCO3, 8),
        (Aq::Fe2, 0),
        (Aq::Fe3, 0),
        (Aq::Al3, 0),
    ];
    for (a, v) in want {
        assert_eq!(aq[a as usize], v, "{}", a.name());
    }
    // Charge: the species the bundle makes carry none net.
    let charge: i64 = Aq::ALL.iter().map(|&a| aq[a as usize] * a.charge() as i64).sum();
    assert_eq!(charge, 0);
    // The sink strips cations and acidifies by what it takes: alkalinity -480
    // (H+ 488 against 8 HCO3-); the solids it uses are the pool's.
    let st = sink_stoich_of(&SINKS[1]);
    assert_eq!(st.alk, -480);
    assert_eq!(st.sol, [-311, -106, -8]);
    // Calcite: Ca++ + 2 HCO3- = calcite + CO2(aq) + H2O, one mole a bundle, the
    // water losing one carbon and two equivalents of alkalinity.
    let (n, aq) = sink_stoich(Phase::Calcite).unwrap();
    assert_eq!(n, 1);
    for (a, v) in [(Aq::Ca, -1), (Aq::HCO3, -2), (Aq::CO2aq, 1), (Aq::H2O, 1), (Aq::K, 0), (Aq::Hplus, 0)] {
        assert_eq!(aq[a as usize], v, "{}", a.name());
    }
    assert_eq!(sink_stoich_of(&SINKS[S_CALCITE]).alk, -2);
    // The saturation formulas: SiO2(am) is SiO2 = SiO2, Montmor-Ca takes 6 H+
    // (the charge it releases: 2 x .165 + 2 x .33 + 3 x 1.67 = 6) for .165 Ca,
    // .33 Mg, 1.67 Al and 4 Si.
    assert_eq!((SINK_DISS[0].h, SINK_DISS[0].nu[I_SI], SINK_DISS[0].al), (0.0, 1.0, 0.0));
    let m = &SINK_DISS[1];
    assert!(near(m.nu[I_CA], 0.165, 1e-12) && near(m.nu[I_MG], 0.33, 1e-12) && near(m.nu[I_SI], 4.0, 1e-12));
    assert!(near(m.al, 1.67, 1e-12));
    assert!(near(m.h, 2.0 * m.nu[I_CA] + 2.0 * m.nu[I_MG] + 3.0 * m.al, 1e-12));
    // Opal's solubility at 25 C is 10^-2.7 = 2 mmol/kg, and the sinks are
    // sorted by it: amorphous silica holds more than quartz (10^-4) holds.
    assert!(analytic(298.15, &LLNL_SIO2_AM) > analytic(298.15, &LLNL_QUARTZ) + 1.0);
}

#[test]
fn closed_water_is_the_open_waters_carbon_at_the_same_alkalinity() {
    // The closed solve and the open one are the same carbonate system: carry
    // the open solution's carbon into the closed solve with the same alkalinity
    // and it must return the same pH, and with silica added it must come out
    // lower (H3SiO4- carries some of the alkalinity).
    let set = setting(16.0, 1.0, LOG_P_SOIL_1PCT, 20.0);
    let mut ctx = make_ctx(&set, 20.0);
    ctx.closed = true;
    for alk in [1e-4, 1e-3, 5e-3, 2e-2] {
        let open = speciate(set.t_k, set.p_co2_atm, alk, Some(1e-3));
        let dic = open.co2_aq + open.hco3 + open.co3;
        let ph = ctx.solve_closed(dic, alk, 0.0, 1e-3);
        assert!(near(ph, open.ph, 1e-6), "alk {alk}: closed {ph} open {}", open.ph);
        let ph_si = ctx.solve_closed(dic, alk, 3e-3, 1e-3);
        println!("alk {alk:.0e}: pH {ph:.3} (open water's {:.3}); with 3 mmol/kg silica {ph_si:.3}", open.ph);
        assert!(ph_si < ph);
        // The carbon partition at that pH sums to the carbon.
        let (m0, m1, m3) = ctx.closed_parts(ph, dic, 1e-3);
        assert!(near(m0 + m1 + m3, dic, 1e-15));
        assert!(near(m0, open.co2_aq, 1e-6 * open.co2_aq.max(1e-9)), "{m0} {}", open.co2_aq);
    }
}

#[test]
fn below_the_soil_zone_the_layer_is_closed_and_its_carbon_is_conserved() {
    // Five 1 m layers of the fresh rock at 1.6 m/yr under soil air at 10^-2
    // atm, soil zone 2 m: layers 0 and 1 are open (mid-depth 0.5 and 1.5 m),
    // 2 to 4 closed. The carbon the water carries leaves the soil zone and
    // stays the same through the closed layers (no carbonate in the rock; every
    // weathering takes its acid from the CO2 and gives it back as HCO3-), and
    // the pH rises through them past the open column's.
    let set = setting(16.0, 1.6, LOG_P_SOIL_1PCT, 200.0);
    let run = |model: ColumnModel| {
        let mut ls: Vec<Layer> = (0..5).map(|_| kilauea(false)).collect();
        weather_column_with(&mut ls, feed(&set, 200.0), &set, 200.0, &model)
    };
    let open = run(ColumnModel::OPEN);
    let shut = run(ColumnModel { soil_zone_m: Some(SOIL_ZONE_M), sinks: false, glass: false, front: None, converge: false, hold: false, gas: None, pool_debt: false, anoxic: false });
    assert!(open.refused.is_none() && shut.refused.is_none());
    let flags: Vec<bool> = shut.profile.iter().map(|p| p.closed).collect();
    assert_eq!(flags, [false, false, true, true, true]);
    assert!(open.profile.iter().all(|p| !p.closed));
    // Open layers and the open column agree down to the soil zone.
    for k in 0..2 {
        assert_eq!(shut.profile[k].ph, open.profile[k].ph, "layer {k}");
        assert_eq!(shut.profile[k].cations_eq_kg, open.profile[k].cations_eq_kg);
    }
    let dic2 = shut.profile[2].dic_mol_kg;
    for k in 3..5 {
        assert!(near(shut.profile[k].dic_mol_kg, dic2, 1e-12), "carbon changed in the closed zone");
    }
    println!(
        "pH down the column, open {:?}\n                    closed {:?}\ncations meq/kg open {:?}\n                closed {:?}\ncarbon mmol/kg closed {:?}",
        open.profile.iter().map(|p| (p.ph * 100.0).round() / 100.0).collect::<Vec<_>>(),
        shut.profile.iter().map(|p| (p.ph * 100.0).round() / 100.0).collect::<Vec<_>>(),
        open.profile.iter().map(|p| (p.cations_eq_kg * 1e5).round() / 100.0).collect::<Vec<_>>(),
        shut.profile.iter().map(|p| (p.cations_eq_kg * 1e5).round() / 100.0).collect::<Vec<_>>(),
        shut.profile.iter().map(|p| (p.dic_mol_kg * 1e5).round() / 100.0).collect::<Vec<_>>(),
    );
    // The closed layers sit at a higher pH than the open column's, and carry
    // less of the load for it.
    for k in 2..5 {
        assert!(shut.profile[k].ph > open.profile[k].ph + 0.5, "layer {k}");
    }
    assert!(shut.profile[4].cations_eq_kg < open.profile[4].cations_eq_kg);
    // A layer of unknown thickness stays open (and so do all below it).
    let mut ls = vec![kilauea(false), Layer::new(Origin::Intruded, 0).with_texture(300, 10)];
    ls[1].porosity_pm = 1000;
    let e = weather_column_with(&mut ls, feed(&set, 20.0), &set, 20.0, &ColumnModel::DEEP);
    assert!(e.refused.is_none() || matches!(e.refused, Some(WeatherError::Layer(_))));
}

#[test]
fn the_deep_column_keeps_the_book_exact_and_the_charge_zero() {
    // 12 layers (open, closed, both sinks acting) over ten steps: layers +
    // reservoir left + what left the bottom, per element, in i128 exactly; the
    // export carries no net charge; the sinks made smectite and opal.
    for (log_p, runoff) in [(LOG_P_SOIL_1PCT, 0.4), (LOG_P_AIR, 1.6)] {
        let mut ls: Vec<Layer> = (0..12).map(|_| kilauea(true)).collect();
        let set = setting(16.0, runoff, log_p, 20.0);
        let years = 200.0;
        let sol = feed(&set, years);
        let before = book_all(&ls, &sol, None);
        let ex = weather_column_with(&mut ls, sol, &set, years, &ColumnModel::DEEP);
        assert!(ex.refused.is_none() && ex.stop.is_none(), "{:?} {:?}", ex.refused, ex.stop);
        assert_eq!(ex.steps, 10);
        let after = book_all(&ls, &ex.unspent, Some(&ex.out));
        assert_eq!(before, after, "the book moved");
        assert_eq!(ex.charge(), 0);
        let made = |p: Phase| ex.sunk.iter().find(|x| x.0 == p).unwrap().1;
        println!(
            "12 layers, 10^{log_p} atm, {runoff} m/yr: smectite made {} mol, opal {} mol; Omega at the bottom {:?}",
            made(Phase::Smectite),
            made(Phase::Opal),
            ex.omega_sinks_first
        );
        assert!(made(Phase::Smectite) > 0);
        // What they made is in the layers (kaolinite and goethite paid for it).
        let layers_smectite: i64 = ls.iter().map(|l| l.mol_of(Phase::Smectite)).sum();
        assert_eq!(layers_smectite, made(Phase::Smectite));
        let layers_opal: i64 = ls.iter().map(|l| l.mol_of(Phase::Opal)).sum();
        assert_eq!(layers_opal, made(Phase::Opal));
        // Calcite too, less what a later step's undersaturated water took back.
        let layers_calcite: i64 = ls.iter().map(|l| l.mol_of(Phase::Calcite)).sum();
        assert!(made(Phase::Calcite) > 0 && layers_calcite > 0 && layers_calcite <= made(Phase::Calcite));
    }
}

#[test]
fn opal_holds_a_deep_columns_silica_at_amorphous_silica() {
    // The open column's silica climbs with depth (the module doc: nothing
    // holds it): 8 mmol/kg at 30 m, 1.4 mmol/kg being amorphous silica's
    // solubility at 16 C (llnl.dat SiO2(am), the test of the old box says the
    // same). With the opal sink on the water leaves at Omega 1, the silica
    // activity at the LLNL log K, and the total above it by the H3SiO4- the
    // exit pH puts with it.
    let tk = 273.15 + 16.0;
    let a_eq = pw(analytic(tk, &LLNL_SIO2_AM));
    let m_eq = a_eq / pw(0.0); // an uncharged species at low ionic strength: gamma = 1
    let sinks = ColumnModel { soil_zone_m: None, sinks: true, glass: false, front: None, converge: false, hold: false, gas: None, pool_debt: false, anoxic: false };
    let open = column_flux_with(ColumnModel::OPEN, false, 30, 16.0, 0.4, LOG_P_AIR);
    let with = column_flux_with(sinks, false, 30, 16.0, 0.4, LOG_P_AIR);
    let (si_open, si_with) = (open.ex.profile.last().unwrap().si_mol_kg, with.ex.profile.last().unwrap().si_mol_kg);
    // The total silica is the free H4SiO4 plus the H3SiO4- the pH puts with it
    // (LLNL's constant, activity coefficients left at 1).
    let ph = with.ex.profile.last().unwrap().ph;
    let m_tot = m_eq * (1.0 + pw(analytic(tk, &LLNL_HSIO3) + ph));
    println!(
        "30 m, 0.4 m/yr, 16 C: silica {:.2} mmol/kg open, {:.2} with the opal sink (amorphous silica {:.2}); Omega of the opal {:?}",
        si_open * 1e3,
        si_with * 1e3,
        m_eq * 1e3,
        with.ex.omega_sinks_first
    );
    println!("  (with the H3SiO4- the exit pH {ph:.2} adds: {:.2})", m_tot * 1e3);
    assert!(si_open > 3.0 * m_eq, "{si_open} {m_eq}");
    // (Within 10 %: the activity coefficients at the water's ionic strength, a
    // few per cent at 20 meq/kg, are left out of m_tot.)
    assert!((si_with / m_tot - 1.0).abs() < 0.10, "{si_with} {m_tot}");
    let om = with.ex.omega_sinks_first.iter().find(|x| x.0 == Phase::Opal).unwrap().1;
    assert!((om - 1.0).abs() < 1e-6, "Omega of the opal {om}");
    let made = with.ex.sunk.iter().find(|x| x.0 == Phase::Opal).unwrap().1;
    assert!(made > 0);
}

/// What a column of `n` fresh 1 m layers does under `model`: the cation
/// concentration of the water leaving at 1.6 m/yr (meq/kg), its pH and
/// silica (mmol/kg), the cation flux there (t/km2/yr), the runoff elasticity
/// 0.4 -> 4 m/yr, and the temperature exponent 2 -> 25 C at 1.5 m/yr, all at
/// 16 C except the last.
struct DeepRow {
    conc: f64,
    ph: f64,
    si: f64,
    flux: f64,
    el: f64,
    texp: f64,
    smectite: i64,
    opal: i64,
}

fn deep_row(model: ColumnModel, n: usize, log_p: f64) -> DeepRow {
    let mid = column_flux_with(model, false, n, 16.0, 1.6, log_p);
    let pt = *mid.ex.profile.last().unwrap();
    let lo = column_flux_with(model, false, n, 16.0, 0.4, log_p);
    let hi = column_flux_with(model, false, n, 16.0, 4.0, log_p);
    let c2 = column_flux_with(model, false, n, 2.0, 1.5, log_p).cat;
    let c25 = column_flux_with(model, false, n, 25.0, 1.5, log_p).cat;
    let made = |p: Phase| mid.ex.sunk.iter().find(|x| x.0 == p).map_or(0, |x| x.1);
    DeepRow {
        conc: pt.cations_eq_kg * 1e3,
        ph: pt.ph,
        si: pt.si_mol_kg * 1e3,
        flux: mid.cat,
        el: elasticity(lo.cat, hi.cat, 0.4, 4.0),
        texp: libm::log(c25 / c2) / 23.0,
        smectite: made(Phase::Smectite),
        opal: made(Phase::Opal),
    }
}

#[test]
fn the_deep_column_against_the_open_column_and_the_rivers() {
    // The finding: every layer open to the soil air and no silica or cation
    // sink beyond kaolinite and gibbsite put the saturated water at 30 to 50
    // meq/kg of cations against 0.2 to 0.7 in Dessert's basalt rivers
    // (Table 1: TDS_cat 7 to 54 mg/l, the HCO3- they balance 0.35 to 2.7 meq/l;
    // Gislason's SW Iceland 66 t/km2/yr of HCO3- is 0.55 meq/l at 1980 mm/yr),
    // so a 100 to 300 m column exports a multiple of Dessert's flux while its
    // elasticity climbs and its temperature exponent falls. Here: `OPEN` (the
    // column as it was), the closure alone, the sinks alone, and `DEEP` (both),
    // 1 m layers of the fresh Kilauea-norm rock at 16 C, soil air at 10^-2 atm
    // (Maher 2010's own soil value) and at 10^-3.5. Dessert's law at 16 C,
    // 1.6 m/yr: 1.6 x 6.69 x exp(0.0677 x 16) = 31.6 t/km2/yr; its elasticity 1,
    // its temperature exponent 0.0677.
    let dessert = |t: f64, q: f64| q * 6.69 * libm::exp(0.0677 * t);
    let river_hi = 0.7;
    let rows: [(&str, ColumnModel); 4] = [
        ("OPEN", ColumnModel::OPEN),
        ("closed", ColumnModel { soil_zone_m: Some(SOIL_ZONE_M), sinks: false, glass: false, front: None, converge: false, hold: false, gas: None, pool_debt: false, anoxic: false }),
        ("sinks", ColumnModel { soil_zone_m: None, sinks: true, glass: false, front: None, converge: false, hold: false, gas: None, pool_debt: false, anoxic: false }),
        ("DEEP", ColumnModel::DEEP),
    ];
    let mut deep_rows: Vec<(f64, usize, DeepRow)> = Vec::new();
    let mut open_rows: Vec<(f64, usize, DeepRow)> = Vec::new();
    for log_p in [LOG_P_SOIL_1PCT, LOG_P_AIR] {
        println!("\nsoil air 10^{log_p} atm, fresh rock, 1 m layers, 16 C (conc, pH, Si at 1.6 m/yr; elasticity 0.4 -> 4 m/yr; d ln F/dT 2 -> 25 C at 1.5 m/yr)");
        println!(
            "{:>6} {:>4} | {:>9} {:>5} {:>7} | {:>9} {:>6} | {:>6} {:>7} | {:>8} {:>8}",
            "model", "m", "meq/kg", "pH", "Si mM", "flux t/km2", "x Dess", "el", "d/dT", "smectite", "opal"
        );
        for (nm, model) in rows {
            // The attribution rows (closure alone, sinks alone) at two depths.
            let depths: &[usize] = if nm == "OPEN" || nm == "DEEP" { &[1, 3, 10, 30, 100, 300] } else { &[10, 100] };
            for &n in depths {
                // (300 m at the second pressure is left out: the table is long enough.)
                if n == 300 && log_p != LOG_P_SOIL_1PCT {
                    continue;
                }
                let r = deep_row(model, n, log_p);
                println!(
                    "{nm:>6} {n:>4} | {:9.2} {:5.2} {:7.2} | {:9.1} {:6.1} | {:6.3} {:7.4} | {:>8} {:>8}",
                    r.conc,
                    r.ph,
                    r.si,
                    r.flux,
                    r.flux / dessert(16.0, 1.6),
                    r.el,
                    r.texp,
                    r.smectite,
                    r.opal
                );
                if nm == "DEEP" && log_p == LOG_P_SOIL_1PCT {
                    deep_rows.push((log_p, n, r));
                } else if nm == "OPEN" && log_p == LOG_P_SOIL_1PCT {
                    open_rows.push((log_p, n, r));
                }
            }
        }
    }
    println!(
        "Dessert: concentration 0.2-0.7 meq/kg in the basalt rivers of basalt-weathering.md (Table 1 HCO3-: 0.35-2.7), elasticity 1, d ln F/dT 0.0553-0.0677, flux 31.6 t/km2/yr at 16 C, 1.6 m/yr"
    );
    // The soil-zone depth is a judgment (`SOIL_ZONE_M`): the same 30 m column,
    // soil air at 10^-2 atm, with the zone 0 (closed from the top, Maher 2010 Table 1) to 10 m deep.
    println!("\nsoil-zone depth, 30 m DEEP column, 10^{LOG_P_SOIL_1PCT} atm:");
    for z in [0.0, 0.5, 1.0, 2.0, 5.0, 10.0] {
        let m = ColumnModel { soil_zone_m: Some(z), sinks: true, glass: false, front: None, converge: false, hold: false, gas: None, pool_debt: false, anoxic: false };
        let r = deep_row(m, 30, LOG_P_SOIL_1PCT);
        println!(
            "  zone {z:>4} m: {:6.2} meq/kg, pH {:5.2}, elasticity {:.3}, d ln F/dT {:.4}, flux {:.1} x Dessert",
            r.conc,
            r.ph,
            r.el,
            r.texp,
            r.flux / dessert(16.0, 1.6)
        );
    }
    // The controls lower the saturated concentration: below the open column's
    // at every depth that has a closed layer (3 m and down), and by a factor of
    // three or more at 100 m (measured: 3.4 against 51 meq/kg; 7.0 before the
    // calcite sink and the K fix).
    for ((_, n, d), (_, _, o)) in deep_rows.iter().zip(open_rows.iter()) {
        if *n >= 3 {
            assert!(d.conc < o.conc, "{n} m: DEEP {} OPEN {}", d.conc, o.conc);
        }
        if *n == 100 {
            assert!(d.conc < o.conc / 3.0, "{} {}", d.conc, o.conc);
        }
    }
    // What they do NOT do, pinned (the limitation is the result): no column
    // depth here has both a river's concentration (at most 0.7 meq/kg) and
    // an elasticity near Dessert's one (0.8 or more); the 1 m box has the
    // first and none of the second, the deep column the second's rise to
    // about 0.7 (0.5 before the calcite sink) and none of the first (3 to 4
    // meq/kg: Na+ 1.8 mmol/kg with no sink, Ca++ 0.8 at calcite's saturation);
    // and the temperature exponent still falls below Dessert's span in the
    // deep column (0.017 at 100 m).
    for (_, n, d) in &deep_rows {
        assert!(!(d.conc <= river_hi && d.el >= 0.8), "{n} m is river-like and elastic: {} meq/kg, {}", d.conc, d.el);
    }
    let d100 = &deep_rows.iter().find(|x| x.1 == 100).unwrap().2;
    assert!(d100.texp < 0.0553, "{}", d100.texp);
}

#[test]
fn the_deep_column_against_the_dessert_catchments() {
    // The geometric mean of model / measured over the 11 catchments (Dessert
    // Table 1 and Gislason's SW Iceland, `CATCHMENTS`), cations and CO2, as
    // `dessert_and_gislason_catchments_against_columns_of_growing_depth` prints
    // it for the open column, now beside `DEEP`. Atmospheric-CO2 soil air (the
    // old table's) and 10^-2 atm. The CO2 column is the HCO3- the column
    // exports, which in closed water is alkalinity (carbonate, hydroxide and
    // silicate carry some of it once it passes the carbon the water holds).
    println!("\nmodel / measured, geometric mean over the 11 catchments, no olivine");
    println!("{:>6} {:>9} | {:>8} {:>8} | {:>11} {:>11}", "layers", "model", "cations", "CO2", "worst cat", "worst CO2");
    for log_p in [LOG_P_AIR, LOG_P_SOIL_1PCT] {
        let mut open_gc = [0.0f64; 4];
        for (mi, (nm, model)) in [("OPEN", ColumnModel::OPEN), ("DEEP", ColumnModel::DEEP)].into_iter().enumerate() {
            for (ni, n) in [1usize, 3, 10, 30].into_iter().enumerate() {
                let (mut lc, mut lk) = (0.0, 0.0);
                let (mut wc, mut wk) = (1.0f64, 1.0f64);
                for &(_, tc, ro, cat, co2) in CATCHMENTS.iter() {
                    let c = column_flux_with(model, false, n, tc, ro / 1000.0, log_p);
                    lc += libm::log(c.cat / cat);
                    lk += libm::log(c.co2 / co2);
                    if (c.cat / cat).max(cat / c.cat) > wc.max(1.0 / wc) {
                        wc = c.cat / cat;
                    }
                    if (c.co2 / co2).max(co2 / c.co2) > wk.max(1.0 / wk) {
                        wk = c.co2 / co2;
                    }
                }
                let (gc, gk) = (libm::exp(lc / 11.0), libm::exp(lk / 11.0));
                println!("{n:>6} {:>9} | {gc:8.2} {gk:8.2} | {wc:>11.2} {wk:>11.2}", format!("{nm} 10^{log_p}"));
                if mi == 0 {
                    open_gc[ni] = gc;
                } else {
                    // The controls only take load away at the same depth.
                    assert!(gc <= open_gc[ni] * 1.001, "{n} layers, 10^{log_p}: DEEP {gc} above OPEN {}", open_gc[ni]);
                }
                if n == 1 {
                    // One 1 m layer is inside the soil zone: the box's own band.
                    assert!((1.0 / 2.21..=2.21).contains(&gc), "cation geometric mean {gc} at {n}");
                }
            }
        }
    }
}

#[test]
fn maher_s_forms_and_lengths_hold_under_the_closure() {
    // (1) Quartz, whose throttle is first order exactly (the test of the open
    // column): a deep column of it follows Maher & Chamberlain's S10 for one
    // stage and the exact series for N stages, closure and sinks on, since
    // neither touches silica below amorphous silica's solubility.
    let t_c = 16.0;
    let tk = 273.15 + t_c;
    let p = pw(LOG_P_AIR);
    let ceq = pw(log_k_diss(D_QUARTZ, tk));
    let a_h = pw(-rain(tk, p).ph);
    let r0 = pk_rate_unit_pq(Mineral::Quartz, tk, a_h, Some(p), 0.0);
    for q in [0.4, 1.6, 4.0] {
        for n in [1usize, 4] {
            let mut ls: Vec<Layer> = (0..n).map(|_| mono_slice(Phase::Quartz, 40.0 / n as f64)).collect();
            let area: f64 = ls
                .iter()
                .map(|l| l.mol_of(Phase::Quartz) as f64 * area_per_mol(Phase::Quartz, grain_m(l)).unwrap())
                .sum();
            let dw = r0 * area / (ceq * AREA * RHO_W / YEAR_S);
            let dt = 300.0;
            let set = setting(t_c, q, LOG_P_AIR, dt);
            let ex = weather_column_with(&mut ls, feed(&set, dt), &set, dt, &ColumnModel::DEEP);
            assert!(ex.refused.is_none() && ex.stop.is_none());
            let c = ex.load[Aq::H4SiO4 as usize] as f64 / (q * AREA * RHO_W * dt) / ceq;
            let exact = 1.0 - libm::pow(1.0 + dw / q / n as f64, -(n as f64));
            assert!((c / exact - 1.0).abs() < 2e-3, "q {q} N {n}: model {c} exact {exact}");
        }
    }
    // (2) Maher 2010 Table 1 is a saturated column with no gas phase, the rain's
    // CO2 its only acid (p. 103): a column closed from the top. There the
    // saturated concentration does not depend on the flow and Leq = q ceq / Rd
    // is proportional to q exactly, as his Eq. 4 has it (log-slopes 0.89 to
    // 1.07 in the table). Rain of 10^-2.5 atm at 13 C, slices from 1 cm as the
    // open test's. Where the open box (1 mm grains: the area is a geometric
    // one) met his lengths within 1.1 to 1.3 for albite, the closed column's
    // saturated water carries 4 times less (0.26 against 1.17 meq/kg), so its
    // Leq is that much shorter; only the proportion and the order of size are
    // asserted, as there.
    let table = [(Phase::KFeldspar, [2.0, 15.5, 160.0]), (Phase::Albite, [3.2, 27.4, 321.0])];
    let from_top = ColumnModel { soil_zone_m: Some(0.0), sinks: true, glass: false, front: None, converge: false, hold: false, gas: None, pool_debt: false, anoxic: false };
    for (ph, maher) in table {
        let mut leq = [0.0f64; 3];
        let mut csat = [0.0f64; 3];
        for (i, q) in [0.1, 1.0, 10.0].into_iter().enumerate() {
            let mut hs = Vec::new();
            let (mut h, mut z) = (0.01, 0.0);
            while z < 500.0 * q {
                hs.push(h);
                z += h;
                h *= 1.25;
            }
            let mut ls: Vec<Layer> = hs.iter().map(|&h| mono_slice(ph, h)).collect();
            let probe = setting(13.0, q, LOG_P_SOIL, 1.0);
            let transit: f64 = ls.iter().map(|l| residence_years(l, &probe).unwrap()).sum();
            let dt = (5.0 * transit).max(50.0);
            let set = setting(13.0, q, LOG_P_SOIL, dt);
            let ex = weather_column_with(&mut ls, feed(&set, dt), &set, dt, &from_top);
            assert!(ex.refused.is_none() && ex.stop.is_none(), "{:?} {:?}", ex.refused, ex.stop);
            assert!(ex.profile.iter().all(|p| p.closed));
            let c_sat = ex.profile.last().unwrap().cations_eq_kg;
            let c_prev = ex.profile[ex.profile.len() - 6].cations_eq_kg;
            assert!(c_sat < c_prev * 1.05, "{}: not saturated by the foot at {q} m/yr", name(ph));
            leq[i] = c_sat * hs[0] / ex.profile[0].cations_eq_kg;
            csat[i] = c_sat * 1e3;
        }
        let slope = |a: usize, b: usize| libm::log(leq[b] / leq[a]) / libm::log(10.0);
        println!(
            "{:10} closed from the top: c_sat {:.3} {:.3} {:.3} meq/kg; Leq m at q = 0.1, 1, 10 m/yr: model {:6.2} {:6.2} {:6.2} | Maher {:6.1} {:6.1} {:6.1} | model/Maher {:.2} {:.2} {:.2} | log-slope 1->10 {:.2} (Maher 1.07 or 1.01), 0.1->1 {:.2}",
            name(ph), csat[0], csat[1], csat[2], leq[0], leq[1], leq[2], maher[0], maher[1], maher[2],
            leq[0] / maher[0], leq[1] / maher[1], leq[2] / maher[2], slope(1, 2), slope(0, 1)
        );
        assert!((0.9..=1.1).contains(&slope(1, 2)) && (0.9..=1.1).contains(&slope(0, 1)), "{}: {:?}", name(ph), leq);
        assert!(near(csat[0], csat[2], 1e-3 * csat[0]), "the saturated water depends on the flow: {csat:?}");
        for i in 0..3 {
            let r = leq[i] / maher[i];
            assert!(r > 0.1 && r < 3.0, "{}: {:?} vs {:?}", name(ph), leq, maher);
        }
    }
}

/// The deep column's first-step water at its bottom, from the ledger (what
/// actually left): (Ca++, Mg++, Na+, K+) in mmol/kg.
fn deep_water(c: &Col, q: f64) -> (f64, f64, f64, f64) {
    let ex = &c.ex;
    let kg = q * AREA * RHO_W * ex.years;
    let mm = |a: Aq| ex.load[a as usize] as f64 / kg * 1e3;
    (mm(Aq::Ca), mm(Aq::Mg), mm(Aq::Na), mm(Aq::K))
}

#[test]
fn the_calcite_sink_holds_the_deep_water_at_calcite_saturation() {
    // Before the sink the finding was: at 100 m, 1.6 m/yr, soil air 10^-2 atm the
    // closed deep water sat at pH 10.54 with DIC 1.97 mM, CO3-- 1.26 mM and
    // Ca 2.53 mM, about 390 times over calcite (Davies, complexes ignored), for
    // nothing limited the Ca that anorthite releases. Now calcite precipitates
    // out of it (reaction.rs "precipitation from sea ions", whole moles into the
    // layer) and the water leaves at Omega 1. Checked here against the water
    // the LEDGER exports (not the profile the solve reports): its calcium, the
    // closed carbonate system at its pH and carbon with the LLNL complexes of the
    // calcium speciated, Davies activities, calcite's WATEQ4F Ksp.
    let c = column_flux_with(ColumnModel::DEEP, false, 100, 16.0, 1.6, LOG_P_SOIL_1PCT);
    let ex = &c.ex;
    assert!(ex.refused.is_none() && ex.stop.is_none());
    let pt = *ex.profile.last().unwrap();
    let kg = 1.6 * AREA * RHO_W * ex.years;
    let ca = ex.load[Aq::Ca as usize] as f64 / kg;
    let set = setting(16.0, 1.6, LOG_P_SOIL_1PCT, ex.years);
    let mut ctx = make_ctx(&set, ex.years);
    ctx.closed = true;
    let i = 0.5
        * ((ex.load[Aq::Na as usize] + ex.load[Aq::K as usize]) as f64 / kg
            + 4.0 * (ex.load[Aq::Ca as usize] + ex.load[Aq::Mg as usize]) as f64 / kg
            + pt.alk_eq_kg);
    let w = ctx.water(pt.ph, i, pt.dic_mol_kg);
    let (_, _, m3) = ctx.closed_parts(pt.ph, pt.dic_mol_kg, i);
    let (_, g2, _) = ctx.carb.gammas(i);
    let la_ca_free = libm::log10(ca) + w.off[I_CA];
    let omega_free = pw(la_ca_free) * g2 * m3 / pw(log_ksp_calcite(set.t_k));
    let omega_total = g2 * ca * g2 * m3 / pw(log_ksp_calcite(set.t_k));
    let made = ex.sunk.iter().find(|x| x.0 == Phase::Calcite).unwrap().1;
    let om = ex.omega_sinks_first.iter().find(|x| x.0 == Phase::Calcite).unwrap().1;
    println!(
        "100 m DEEP, 1.6 m/yr: pH {:.2}, DIC {:.3} mM, CO3-- {:.3} mM, Ca {:.3} mM; calcite Omega: solve {om:.6}, ledger water free ions {omega_free:.4}, total ions {omega_total:.2} (before the sink, total ions: 390); calcite made {made} mol = {:.2} mM of the water",
        pt.ph,
        pt.dic_mol_kg * 1e3,
        m3 * 1e3,
        ca * 1e3,
        made as f64 / kg * 1e3
    );
    assert!((om - 1.0).abs() < 1e-6, "the solve's Omega {om}");
    assert!((omega_free - 1.0).abs() < 0.02, "the exported water's free-ion Omega {omega_free}");
    // Ignoring the complexes (what the old finding did) reads high by the share
    // of the Ca they carry.
    assert!(omega_total > omega_free && omega_total < 3.0, "{omega_total}");
    assert!(made > 0);
}

#[test]
fn the_calcite_sink_takes_calcium_and_carbon_in_the_book_and_leaves_the_rest() {
    // Calcite in the layers is what the sink made, whole moles; its Ca and C
    // left the water (the ledger) and the book is exact. 12 layers, ten steps,
    // soil air 10^-2 atm, 0.4 m/yr (some water carbon to spend).
    let mut ls: Vec<Layer> = (0..12).map(|_| kilauea(true)).collect();
    let set = setting(16.0, 0.4, LOG_P_SOIL_1PCT, 20.0);
    let years = 200.0;
    let sol = feed(&set, years);
    let before = book_all(&ls, &sol, None);
    let ex = weather_column_with(&mut ls, sol, &set, years, &ColumnModel::DEEP);
    assert!(ex.refused.is_none() && ex.stop.is_none(), "{:?} {:?}", ex.refused, ex.stop);
    assert_eq!(before, book_all(&ls, &ex.unspent, Some(&ex.out)), "the book moved");
    assert_eq!(ex.charge(), 0);
    let made = ex.sunk.iter().find(|x| x.0 == Phase::Calcite).unwrap().1;
    let in_layers: i64 = ls.iter().map(|l| l.mol_of(Phase::Calcite)).sum();
    println!("12 layers, 0.4 m/yr: calcite made {made} mol, in the layers {in_layers}");
    assert!(made > 0 && in_layers > 0);
    // What the layers hold is what the sink made less what its own route took
    // back in a later step (the route dissolves it where the water is under).
    assert!(in_layers <= made);
}

#[test]
fn calcite_growth_in_dilute_water_is_fast_beside_the_water_s_passage() {
    // Why the calcite sink is an equilibrium and not a rate. The deep water is
    // dilute (I = 3 mM, Mg nearly nil), so the rates are the dilute-solution
    // seeded growth of carbonate-precipitation.md Table 2a, from the BRGM
    // review R39062 (secondary: the papers were not read): Reddy & Gaillard
    // 1981, 25 C, NaHCO3 + CaCl2, log k -10.62 (the slowest of its seed
    // loadings) mol cm^-2 s^-1, order 2: R = k (Omega - 1)^2 per m^2 of calcite.
    // (deposit.rs's Burton & Walter law is for seawater, whose Mg and sulphate
    // slow calcite twenty-fold, and PWP's k4 stops at pH 7.7.) A well-mixed layer
    // that passes q kg/s of water per m^2 of footprint and must take dC mol/kg of
    // calcium out of it, with a calcite surface A (m^2 per m^2 of footprint),
    // balances q dC = A k (Omega_out - 1)^2: the Omega_out - 1 it reaches.
    let k = pw(-10.62) * 1e4; // mol m^-2 s^-1
    let layer = kilauea(false);
    let grain_area = 6.0 / grain_m(&layer) * 0.7; // m^2 of grain per m^2 of footprint, 1 m of 30 % pores
    let c = column_flux_with(ColumnModel::DEEP, false, 100, 16.0, 1.6, LOG_P_SOIL_1PCT);
    let kg = 1.6 * AREA * RHO_W * c.ex.years;
    let made = c.ex.sunk.iter().find(|x| x.0 == Phase::Calcite).unwrap().1 as f64;
    // The whole column's calcite in one layer is the most any layer can ask.
    let d_c = made / kg;
    let q = 1.6 / YEAR_S * RHO_W;
    println!("calcite taken by 100 layers {:.2} mmol/kg (the most one layer could take); grain area {grain_area:.0} m2 per m2 of footprint", d_c * 1e3);
    for frac in [0.1, 0.01, 0.001] {
        let a = frac * grain_area;
        let d_om = libm::sqrt(q * d_c / (a * k));
        println!("  calcite on {:>5.1} % of the grains: Omega - 1 = {d_om:.3} at the exit of that layer", frac * 100.0);
        if frac >= 0.01 {
            assert!(d_om <= 0.1 * 1.05, "{frac}: {d_om}");
        }
    }
    // The layer's water is changed in months (porosity x thickness / runoff).
    let tau = residence_years(&layer, &setting(16.0, 1.6, LOG_P_SOIL_1PCT, 1.0)).unwrap();
    println!("  a 1 m layer's water is changed every {:.2} yr = {:.1} months", tau, tau * 12.0);
    assert!(tau < 0.25);
}

#[test]
fn the_profile_the_deep_column_reports_is_the_water_the_ledger_exports() {
    // The sinks are limited by what the layer's solids can pay (`pool_cap`), and
    // the solve knows it: the water the profile describes is the water whose
    // species the whole-mole ledger sends out. (Without the cap the smectite
    // sink asked for iron the layers did not have, whole bundles fell short, and
    // the profile read 2.9 meq/kg where the ledger exported 3.9.)
    for n in [10usize, 30, 100] {
        let c = column_flux_with(ColumnModel::DEEP, false, n, 16.0, 1.6, LOG_P_SOIL_1PCT);
        let ex = &c.ex;
        let kg = 1.6 * AREA * RHO_W * ex.years;
        let pt = *ex.profile.last().unwrap();
        let ledger_cat = ex.cation_eq() / kg;
        let ledger_alk = ex.load[Aq::HCO3 as usize] as f64 / kg;
        println!(
            "{n:>3} m: profile {:.4} meq/kg of cations, ledger {:.4}; alkalinity profile {:.4}, ledger {:.4}",
            pt.cations_eq_kg * 1e3,
            ledger_cat * 1e3,
            pt.alk_eq_kg * 1e3,
            ledger_alk * 1e3
        );
        assert!(near(pt.cations_eq_kg, ledger_cat, 3e-3 * ledger_cat), "{n} m: {} {}", pt.cations_eq_kg, ledger_cat);
        assert!(near(pt.alk_eq_kg, ledger_alk, 3e-3 * ledger_alk), "{n} m: {} {}", pt.alk_eq_kg, ledger_alk);
    }
}

#[test]
fn the_smectite_sink_is_no_longer_capped_by_k_and_says_what_limits_it_now() {
    // The finding: the sink's extent was capped by the scarcest ion of P&K's
    // formula (K 4 : Ca 50 : Mg 70 : Si 765), K, which the water holds near 1e-4
    // of its Ca, so it stopped far short of Montmor-Ca's saturation (the LLNL
    // formula has no K): the 12-layer column left Omega 8.6e4 and the 100 m column
    // made 165 078 mol. The K now comes from the layer's K-feldspar inside the
    // bundle (net nil in the water). What it does now:
    // (1) a layer whose solids pay the sink (the first metre, open to the soil
    // air) holds the water at Omega 1;
    let c1 = column_flux_with(ColumnModel::DEEP, false, 1, 16.0, 1.6, LOG_P_SOIL_1PCT);
    let om1 = c1.ex.omega_sinks_first.iter().find(|x| x.0 == Phase::Smectite).unwrap().1;
    println!("1 m: smectite Omega at the exit {om1:.8}");
    assert!((om1 - 1.0).abs() < 1e-6, "{om1}");
    // (2) the 100 m column makes seven times what the K-starved sink did, and
    // the magnesium it takes is nearly all there is;
    let c100 = column_flux_with(ColumnModel::DEEP, false, 100, 16.0, 1.6, LOG_P_SOIL_1PCT);
    let made = c100.ex.sunk.iter().find(|x| x.0 == Phase::Smectite).unwrap().1;
    let om100 = c100.ex.omega_sinks_first.iter().find(|x| x.0 == Phase::Smectite).unwrap().1;
    let (ca, mg, na, k) = deep_water(&c100, 1.6);
    println!(
        "100 m: smectite made {made} mol (the K-starved sink: 165078), Omega at the exit {om100:.0}; the water leaves with Ca {ca:.3} Mg {mg:.4} Na {na:.3} K {k:.4} mmol/kg"
    );
    // The Fe-free Montmor-Ca sink (below) takes Mg and Ca beside this one in
    // the closed layers and pulls the pH up, so this sink's own count is lower
    // than it was (1 239 542 before it was added); the K cap is gone all the
    // same: the P&K clay alone is three times what the K-starved sink made and
    // the two clays together more than seven times.
    let made_fe_free = c100.ex.sunk.iter().find(|x| x.0 == Phase::MontmorCa).unwrap().1;
    println!("  and the Fe-free Montmor-Ca sink made {made_fe_free} mol beside it");
    assert!(made > 3 * 165_078, "{made}");
    assert!(made + made_fe_free > 7 * 165_078, "{made} + {made_fe_free}");
    assert!(mg < 0.01, "Mg {mg} mmol/kg");
    // (3) and where the solids cannot pay (kaolinite's Al at depth, goethite's
    // iron above) it is limited by them, and says so: the water leaves over
    // smectite's saturation by the amount the P&K formula's Al 315 and Fe 53
    // cannot be had. Not a K cap: K is in the water at the K-feldspar's level
    // all the same.
    assert!(om100 > 1e2, "{om100}");
    let mut ls: Vec<Layer> = (0..100).map(|_| kilauea(false)).collect();
    let set = setting(16.0, 1.6, LOG_P_SOIL_1PCT, 200.0);
    let ex = weather_column_with(&mut ls, feed(&set, 200.0), &set, 200.0, &ColumnModel::DEEP);
    let kaol: i64 = ls.iter().map(|l| l.mol_of(Phase::Kaolinite)).sum();
    let goet: i64 = ls.iter().map(|l| l.mol_of(Phase::Goethite)).sum();
    let smec = ex.sunk.iter().find(|x| x.0 == Phase::Smectite).unwrap().1;
    println!("  after the step the layers hold kaolinite {kaol} mol, goethite {goet} mol, smectite {smec} mol (the sink used 311 kaolinite and 106 goethite per 2 smectite)");
    assert!(ls.iter().map(|l| l.mol_of(Phase::Smectite)).sum::<i64>() == smec);
}


// ===========================================================================
// The Fe-free clay (Montmor-Ca) and the Na zeolite (analcime) sinks
// ===========================================================================
//
// Sources: llnl.dat Montmor-Ca (13860-13866) and Analcime (10056-10062) for the
// saturation and the formulas, `reaction.rs`'s entries for the bundles.

/// llnl.dat Natrolite, Na2Al2Si3O10:2H2O + 8 H+ = 2 Al+++ + 2 Na+ + 3 SiO2 + 6
/// H2O (lines 14139-14145, log_k 18.5204): the other Na zeolite the choice
/// was made against.
const LLNL_NATROLITE: [f64; 6] = [-2.7712e1, -2.7963e-3, 1.6075e4, 1.5332, -9.5765e5, 0.0];
/// llnl.dat Montmor-Na, Na.33Mg.33Al1.67Si4O10(OH)2 + 6 H+ = .33 Mg++ + .33 Na+
/// + 1.67 Al+++ + 4 SiO2 + 4 H2O (lines 13892-13898, log_k 2.4844): the clay
/// the choice was made against.
const LLNL_MONTMOR_NA: [f64; 6] = [1.9601, 1.1342e-2, 1.6051e4, -1.4718e1, -1.816e6, 0.0];

#[test]
fn the_two_new_bundles_balance_against_the_formulas_and_the_saturation_is_llnls() {
    use crate::world::chem::phase::formula as phase_formula;
    // Montmor-Ca: 167 "kaolinite: congruent dissolution" (334 Al+++, 334 H4SiO4,
    // 1002 H+ taken, 167 H2O made) then 33 Ca++ + 66 Mg++ + 334 Al+++ + 800
    // H4SiO4 = Montmor-Ca + 1200 H+ + 800 H2O: net 33 Ca++ + 66 Mg++ + 466
    // H4SiO4 + 167 kaolinite = Montmor-Ca + 198 H+ + 967 H2O.
    let (n, aq) = sink_stoich(Phase::MontmorCa).unwrap();
    assert_eq!(n, 1);
    for (a, v) in [
        (Aq::Ca, -33),
        (Aq::Mg, -66),
        (Aq::H4SiO4, -466),
        (Aq::Hplus, 198),
        (Aq::H2O, 967),
        (Aq::Al3, 0),
        (Aq::K, 0),
        (Aq::Na, 0),
        (Aq::Fe2, 0),
        (Aq::Fe3, 0),
    ] {
        assert_eq!(aq[a as usize], v, "{}", a.name());
    }
    let st = sink_stoich_of(&SINKS[S_MONTMOR]);
    assert_eq!((st.phase, st.alk, st.sol), (1, -198, [-167, 0, 0]));
    // Analcime: 12 kaolinite runs (24 Al+++, 24 H4SiO4, 72 H+ taken, 12 H2O
    // made) then 24 Na+ + 24 Al+++ + 51 H4SiO4 = analcime + 96 H+ + 29 H2O:
    // net 24 Na+ + 27 H4SiO4 + 12 kaolinite = analcime + 24 H+ + 41 H2O.
    let (n, aq) = sink_stoich(Phase::Analcime).unwrap();
    assert_eq!(n, 1);
    for (a, v) in [(Aq::Na, -24), (Aq::H4SiO4, -27), (Aq::Hplus, 24), (Aq::H2O, 41), (Aq::Al3, 0), (Aq::Ca, 0), (Aq::Mg, 0)] {
        assert_eq!(aq[a as usize], v, "{}", a.name());
    }
    let st = sink_stoich_of(&SINKS[S_ANALCIME]);
    assert_eq!((st.phase, st.alk, st.sol), (1, -24, [-12, 0, 0]));
    // Both bundles, summed over the phase and the aqueous species and the
    // kaolinite they use, are exact in every element and in charge.
    for (p, kaolinite) in [(Phase::MontmorCa, 167i64), (Phase::Analcime, 12)] {
        let (made, aq) = sink_stoich(p).unwrap();
        let mut el = [0i64; N_EL];
        for &(e, c) in phase_formula(p) {
            el[at(e)] += made * c as i64;
        }
        for &(e, c) in phase_formula(Phase::Kaolinite) {
            el[at(e)] -= kaolinite * c as i64;
        }
        let mut q = 0i64;
        for a in Aq::ALL {
            for &(e, c) in a.formula() {
                el[at(e)] += aq[a as usize] * c as i64;
            }
            q += aq[a as usize] * a.charge() as i64;
        }
        assert_eq!(el, [0i64; N_EL], "{p:?}: elements");
        assert_eq!(q, 0, "{p:?}: charge");
    }
    // The saturation: the Montmor-Ca sink is held where the P&K smectite's
    // is (LLNL Montmor-Ca), analcime where its own dissolution puts it: 3.84 H+
    // (the charge .96 Na + 3 x .96 Al released) for .96 Na, .96 Al, 2.04 Si.
    assert_eq!(sink_diss(S_MONTMOR), sink_diss(1));
    let a = &SINK_DISS[sink_diss(S_ANALCIME)];
    assert!(near(a.nu[I_NA], 0.96, 1e-12) && near(a.nu[I_SI], 2.04, 1e-12) && near(a.al, 0.96, 1e-12));
    assert!(near(a.h, a.nu[I_NA] + 3.0 * a.al, 1e-12));
    for j in [I_K, I_CA, I_MG] {
        assert_eq!(a.nu[j], 0.0);
    }
}

#[test]
fn the_na_sink_is_analcime_the_zeolite_that_needs_no_magnesium() {
    // The water at the bottom of the 100 m DEEP column, 1.6 m/yr, soil air
    // 10^-2 atm, as the column left it before the Na sink existed (the
    // benchmark of 11-25: pH 10.69, Na 1.848, Ca 0.757, Mg 0.00036, K 0.0016,
    // Si 3.784 mmol/kg, alkalinity 3.365 meq/kg). Omega of each candidate Na
    // sink there, with Davies activities (no complexes), Al at kaolinite or
    // gibbsite saturation as everywhere in the box, LLNL's -analytic at 16 C.
    let t_k = 273.15 + 16.0;
    let (ph, na, ca, mg, k, si, alk) = (10.69, 1.848e-3, 0.757e-3, 0.36e-6, 0.0016e-3, 3.784e-3, 3.365e-3);
    let ionic = 0.5 * (na + k + 4.0 * (ca + mg) + alk);
    let l1 = log_gamma_davies(1.0, ionic, dh_a(t_k));
    let la = |c: f64, z: f64| libm::log10(c) + z * z * l1;
    let (la_na, la_mg, la_si) = (la(na, 1.0), la(mg, 2.0), libm::log10(si) + log_gamma_neutral(ionic));
    let la_al = (analytic(t_k, &LLNL_GIBBSITE) - 3.0 * ph).min(0.5 * analytic(t_k, &LLNL_KAOLINITE) - 3.0 * ph - la_si);
    let _ = (ca, k);
    // log10 Omega = h pH - log K + sum nu log a + al log a(Al+++)
    let lo = |k: &[f64; 6], h: f64, parts: &[(f64, f64)], al: f64| -> f64 {
        h * ph - analytic(t_k, k) + parts.iter().map(|&(n, l)| n * l).sum::<f64>() + al * la_al
    };
    let analcime = lo(&LLNL_ANALCIME, 3.84, &[(0.96, la_na), (2.04, la_si)], 0.96);
    let natrolite = lo(&LLNL_NATROLITE, 8.0, &[(2.0, la_na), (3.0, la_si)], 2.0);
    let montmor_na = lo(&LLNL_MONTMOR_NA, 6.0, &[(0.33, la_na), (0.33, la_mg), (4.0, la_si)], 1.67);
    let albite = lo(&LLNL_ALBITE, 4.0, &[(1.0, la_na), (3.0, la_si)], 1.0);
    println!(
        "Omega in the deep water before the Na sink: analcime {:.0}, natrolite {:.0}, Montmor-Na {:.3e} (Mg {:.1e} mol/kg against Na {:.1e}), albite {:.0}",
        pw(analcime),
        pw(natrolite),
        pw(montmor_na),
        mg,
        na,
        pw(albite)
    );
    // Analcime is over its saturation and by more than natrolite is: it holds
    // the Na lower.
    assert!(analcime > 0.0 && analcime > natrolite && natrolite > 0.0);
    // Montmor-Na is over it by more still, but takes one Mg for each Na and the
    // water has a thousandth of the Mg it would need: it cannot be the sink.
    assert!(montmor_na > analcime);
    assert!(mg < 1e-3 * na);
    // The LLNL fit is valid 0-300 C, so 16 C is inside it for all three.
    assert!(t_k - 273.15 > 0.0 && t_k - 273.15 < 300.0);
}

#[test]
fn the_new_sinks_belong_to_the_closed_water_and_leave_the_older_models_as_they_were() {
    // (1) The sinks-only model (no closure) and an open column never run the
    // Fe-free clay or the zeolite: their sinks are the older three.
    let sinks = ColumnModel { soil_zone_m: None, sinks: true, glass: false, front: None, converge: false, hold: false, gas: None, pool_debt: false, anoxic: false };
    let c = column_flux_with(sinks, false, 30, 16.0, 0.4, LOG_P_AIR);
    for p in [Phase::MontmorCa, Phase::Analcime] {
        assert_eq!(c.ex.sunk.iter().find(|x| x.0 == p).unwrap().1, 0, "{p:?}");
    }
    assert!(c.ex.omega_sinks_first.iter().all(|x| x.0 != Phase::MontmorCa && x.0 != Phase::Analcime));
    // (2) A DEEP column of one open layer is the same.
    let c1 = column_flux_with(ColumnModel::DEEP, false, 1, 16.0, 1.6, LOG_P_SOIL_1PCT);
    assert_eq!(c1.ex.sunk.iter().find(|x| x.0 == Phase::Analcime).unwrap().1, 0);
    assert_eq!(c1.ex.sunk.iter().find(|x| x.0 == Phase::MontmorCa).unwrap().1, 0);
    // (3) Where the water is closed they make rock, to the mole, and the book
    // stays exact and charge zero: 12 layers of the olivine-free rock, ten
    // steps, at 0.4 and at 1.6 m/yr. (The olivine rock at 0.4 m/yr leaves the
    // water at Omega 0.25 of analcime, under its saturation, and the sink makes
    // none there.)
    for runoff in [0.4, 1.6] {
        let mut ls: Vec<Layer> = (0..12).map(|_| kilauea(false)).collect();
        let set = setting(16.0, runoff, LOG_P_SOIL_1PCT, 20.0);
        let years = 200.0;
        let sol = feed(&set, years);
        let before = book_all(&ls, &sol, None);
        let ex = weather_column_with(&mut ls, sol, &set, years, &ColumnModel::DEEP);
        assert!(ex.refused.is_none() && ex.stop.is_none(), "{:?} {:?}", ex.refused, ex.stop);
        assert_eq!(before, book_all(&ls, &ex.unspent, Some(&ex.out)), "the book moved");
        assert_eq!(ex.charge(), 0);
        for p in [Phase::MontmorCa, Phase::Analcime] {
            let made = ex.sunk.iter().find(|x| x.0 == p).unwrap().1;
            let held: i64 = ls.iter().map(|l| l.mol_of(p)).sum();
            println!("12 layers, {runoff} m/yr, 10^-2 atm: {p:?} made {made} mol, in the layers {held}");
            assert!(made > 0, "{p:?} at {runoff}");
            // nothing dissolves them (no route), so the layers hold what was made
            assert_eq!(held, made, "{p:?}");
            // and the open layers above the soil zone hold none
            for l in &ls[..2] {
                assert_eq!(l.mol_of(p), 0, "{p:?} in an open layer");
            }
        }
    }
}

#[test]
fn the_na_sink_takes_the_deep_waters_sodium_down() {
    // Before the sink (the benchmark of 11-25, mmol/kg at 1.6 m/yr, soil air
    // 10^-2 atm, 16 C): Na 1.257 at 10 m, 1.828 at 30 m, 1.848 at 100 m and
    // 1.872 at 300 m (albite's, with nothing to take it back out); Ca 0.075,
    // 0.582, 0.757 and 1.237. Now analcime holds it at its saturation
    // wherever the kaolinite lasts, and takes what the kaolinite allows below.
    let rows: [(usize, f64); 4] = [(10, 1.257), (30, 1.828), (100, 1.848), (300, 1.872)];
    for (n, na_before) in rows {
        let c = column_flux_with(ColumnModel::DEEP, false, n, 16.0, 1.6, LOG_P_SOIL_1PCT);
        let (ca, mg, na, k) = deep_water(&c, 1.6);
        let pt = *c.ex.profile.last().unwrap();
        let made = c.ex.sunk.iter().find(|x| x.0 == Phase::Analcime).unwrap().1;
        let om = c.ex.omega_sinks_first.iter().find(|x| x.0 == Phase::Analcime).unwrap().1;
        println!(
            "{n:>3} m: Na {na:.3} mmol/kg (was {na_before}), Ca {ca:.3} Mg {mg:.5} K {k:.4}, pH {:.2}, {:.3} meq/kg; analcime made {made} mol, Omega at the exit {om:.2}",
            pt.ph,
            pt.cations_eq_kg * 1e3
        );
        assert!(made > 0);
        // The sodium falls: by 30 % at 10 m, where analcime's saturation is
        // 0.9 mmol/kg at the pH there, and by five sixths below.
        assert!(na < if n == 10 { 0.75 } else { 0.25 } * na_before, "{n} m: Na {na} against {na_before}");
        // Where the layers' kaolinite pays for it the water is held at analcime's
        // saturation; where it does not, it leaves over it, and says so.
        assert!(om >= 1.0 - 1e-6, "{n} m: Omega {om}");
        if n <= 30 {
            assert!((om - 1.0).abs() < 1e-6, "{n} m: Omega {om}");
        }
    }
}

// ---------------------------------------------------------------------------
// Glass: Gislason & Oelkers 2003
// ---------------------------------------------------------------------------

/// The Kilauea norm melted whole: the element moles of `norm_phases()` (per
/// 100 g) times `k`, as one glass (`Glass::of_phase` of each norm phase,
/// summed): the lava's own bulk as a glass, ferric iron from the magnetite.
fn kilauea_glass(k: f64) -> Glass {
    let mut g = Glass::default();
    for (p, n) in norm_phases() {
        g.add(&Glass::of_phase(p, (n * k).round() as i64).unwrap()).unwrap();
    }
    g
}

/// A layer of the Kilauea bulk with a mass fraction `f` of it as glass and the
/// rest as the norm assemblage, `thick_m` of solid over `AREA` (30 % porosity,
/// 1.024 mm grains, as `kilauea`).
fn glassy(f: f64, thick_m: f64) -> Layer {
    let build = |k: f64| {
        let mut l = Layer::new(Origin::Intruded, 0).with_texture(300, 10);
        for (p, n) in norm_phases() {
            l.add(p, (n * k * (1.0 - f)).round() as i64).unwrap();
        }
        if f > 0.0 {
            l.add_glass(&kilauea_glass(k * f)).unwrap();
        }
        l
    };
    let unit = build(1e6);
    build(1e6 * thick_m / layer_thickness_m(&unit, AREA).unwrap())
}

/// A glass of the given moles, with the oxygen its cations' oxides need (and
/// that of Ti and P, which stay).
#[allow(clippy::too_many_arguments)]
fn glass_of(si: i64, al: i64, fe3: i64, fe2: i64, mn: i64, mg: i64, ca: i64, na: i64, k: i64, ti: i64, p: i64) -> Glass {
    let c = Cat { si, al, fe3, fe2, mn, mg, ca, na, k };
    let mut g = Glass::default();
    for (e, n) in [
        (El::Si, si),
        (El::Al, al),
        (El::Fe, fe3 + fe2),
        (El::Mn, mn),
        (El::Mg, mg),
        (El::Ca, ca),
        (El::Na, na),
        (El::K, k),
        (El::Ti, ti),
        (El::P, p),
    ] {
        g.el[e as usize] = n;
    }
    g.fe3 = fe3;
    g.el[El::O as usize] = (c.two_o() as i64 + 1) / 2 + 2 * ti + 3 * p;
    g.check().unwrap();
    g
}

#[test]
fn the_glass_rate_is_gislason_and_oelkers_eq_1() {
    // r = A_A exp(-E_A / RT) (a_H+^3 / a_Al+++)^(1/3), A_A = 10^-5.6 mol Si per
    // cm^2 per s, E_A = 25.5 kJ/mol (gislason-oelkers2003.md A, B). At a_H+ =
    // a_Al+++ = 1 and 25 C: 10^-5.6 x 1e4 x exp(-25500 / (R x 298.15)).
    let r = |t: f64| glass_rate_m2(t, 0.0, 0.0);
    let k25 = pw(-5.6) * 1e4 * libm::exp(-25500.0 / (8.314462618 * 298.15));
    assert!((r(298.15) / k25 - 1.0).abs() < 1e-12, "{} {}", r(298.15), k25);
    println!(
        "glass: k(25 C) = {:.4e} mol Si m^-2 s^-1 per unit activity ratio; the file's Table 4 (Aradottir's TOUGHREACT conversion) prints 4.096e-7: {:.2} times the Eq. 1 constants (not reproduced; Eq. 1 is the paper's equation, Table 4 a conversion)",
        k25,
        4.096e-7 / k25
    );
    // The activation energy: d ln r / d(1/T) = -E_A / R.
    let (t1, t2) = (278.15, 298.15);
    let ea = -8.314462618 * libm::log(r(t2) / r(t1)) / (1.0 / t2 - 1.0 / t1);
    assert!((ea - 25500.0).abs() < 1e-6, "{ea}");
    // The orders: first in a_H+ (Table 4: n(H+) 1.00) and -1/3 in a_Al+++ (n(Al+3) -0.33).
    let t = 288.15;
    assert!((glass_rate_m2(t, 5.0, -10.0) / glass_rate_m2(t, 6.0, -10.0) - 10.0).abs() < 1e-9);
    assert!((glass_rate_m2(t, 7.0, -12.0) / glass_rate_m2(t, 7.0, -9.0) - 10.0).abs() < 1e-9);
    // Held at gibbsite's saturation (a_Al+++ = K_gib a_H+^3) the rate does not
    // depend on the pH at all; its temperature exponent is E_A / RT^2 plus the
    // gibbsite solubility's own (the Al falls as the water warms, the glass
    // speeds up): 0.0865 from 5 to 25 C, above Dessert's 0.0553 to 0.0677 where
    // the glass is kinetic-limited, and 0 where it is supply-limited.
    let lk_gib = |t: f64| analytic(t, &LLNL_GIBBSITE);
    let r_gib = |t: f64, ph: f64| glass_rate_m2(t, ph, lk_gib(t) - 3.0 * ph);
    assert!((r_gib(t, 5.0) / r_gib(t, 9.0) - 1.0).abs() < 1e-9);
    let slope = libm::log(r_gib(298.15, 7.0) / r_gib(278.15, 7.0)) / 20.0;
    println!(
        "glass at gibbsite saturation: {:.3e} mol Si m^-2 s^-1 at 16 C, any pH; d ln r / dT 5 -> 25 C: {slope:.4} (E_A alone {:.4}; Dessert 0.0553 to 0.0677)",
        r_gib(289.15, 7.0),
        25500.0 / (8.314462618 * 288.15 * 288.15)
    );
    assert!(slope > 25500.0 / (8.314462618 * 288.15 * 288.15) && slope < 0.1, "{slope}");
}

#[test]
fn a_glass_piece_is_whole_moles_and_balances_every_element_and_the_charge() {
    let glasses = [
        ("Kilauea bulk", kilauea_glass(1e6)),
        ("Al-rich (Si under Al)", glass_of(1000, 3001, 7, 12, 3, 40, 60, 17, 9, 11, 5)),
        ("odd counts", glass_of(10101, 3101, 55, 171, 33, 1117, 1311, 723, 301, 211, 13)),
        ("no iron, no Al", glass_of(5000, 0, 0, 0, 0, 100, 100, 1, 0, 0, 0)),
        ("ferric only", glass_of(4000, 900, 400, 0, 0, 300, 300, 200, 50, 80, 7)),
    ];
    for (name, g0) in glasses {
        let si = g0.el[El::Si as usize];
        for k in [1, 7, 50, si / 3 + 1, si, 2 * si] {
            let Some(pc) = glass_piece(&g0, k) else {
                println!("{name}: k {k}: no piece");
                continue;
            };
            // The piece is what was asked for, to the few moles the trimming costs.
            let want = k.min(si);
            assert_eq!(pc.cat.si, want, "{name} {k}");
            let have = Cat::of(&g0);
            for (x, h, e) in [
                (pc.cat.al, have.al, "Al"),
                (pc.cat.mg, have.mg, "Mg"),
                (pc.cat.ca, have.ca, "Ca"),
                (pc.cat.na, have.na, "Na"),
                (pc.cat.fe3 + pc.cat.fe2, have.fe3 + have.fe2, "Fe"),
            ] {
                let ideal = h as f64 * want as f64 / si as f64;
                assert!((x as f64 - ideal).abs() <= 4.0, "{name} {k} {e}: {x} for {ideal}");
            }
            assert_eq!(pc.cat.fe2 % 4, 0);
            // The balance, in integers: oxygen, hydrogen and the O2 of the oxidation.
            assert_eq!(pc.o2, pc.cat.fe2 / 4);
            assert_eq!(pc.r_o + pc.w + 2 * pc.o2, 4 * pc.n_si + 9 * pc.n_kao + 3 * pc.n_gib + 2 * pc.n_goe);
            assert_eq!(2 * pc.w + pc.p, 4 * pc.n_si + 4 * pc.n_kao + 3 * pc.n_gib + pc.n_goe);
            assert_eq!(pc.cat.si, pc.n_si + 2 * pc.n_kao);
            assert_eq!(pc.cat.al, 2 * pc.n_kao + pc.n_gib);
            // Applied: layer + reservoir exact, the glass legal, the charge zero.
            let mut l = layer_of(&[(Phase::Quartz, 1000)]);
            l.add_glass(&g0).unwrap();
            let mut sol = [0i64; N_EL];
            sol[El::H as usize] = 10_000_000;
            sol[El::O as usize] = 10_000_000;
            let before = book(&l, &sol, None);
            let led = apply_glass(&mut l, &mut sol, &pc).unwrap();
            assert_eq!(before, book(&l, &sol, None), "{name} {k}: the book moved");
            let charge: i128 = Aq::ALL.iter().map(|&a| led[a as usize] * a.charge() as i128).sum();
            assert_eq!(charge, 0, "{name} {k}");
            l.check().unwrap();
            // What the box expects the piece to be, per mole of Si, in real numbers.
            if k >= 1000 {
                let u = glass_unit(&g0).unwrap();
                for a in [Aq::Na, Aq::K, Aq::Mg, Aq::Ca, Aq::H4SiO4, Aq::Hplus, Aq::H2O, Aq::O2aq] {
                    let per = led[a as usize] as f64 / want as f64;
                    assert!((per - u.aq[a as usize]).abs() <= 6.0 / want as f64 + 1e-3 * u.aq[a as usize].abs(), "{name} {k} {a:?}: {per} against {}", u.aq[a as usize]);
                }
            }
        }
        // Dissolved a handful of silicon at a time to the end: what is left is
        // what stays (Ti, P, the oxygen of their oxides) and the few moles the
        // trimming kept back (under 4 of each oxide-forming element).
        let mut l = layer_of(&[(Phase::Quartz, 1000)]);
        l.add_glass(&g0).unwrap();
        let mut sol = [0i64; N_EL];
        sol[El::H as usize] = 1_000_000_000_000;
        sol[El::O as usize] = 1_000_000_000_000;
        let before = book(&l, &sol, None);
        let mut guard = 0;
        while let Some(g) = l.glass {
            if g.el[El::Si as usize] <= 0 {
                break;
            }
            let pc = glass_piece(&g, (g0.el[El::Si as usize] / 40).max(977)).unwrap();
            apply_glass(&mut l, &mut sol, &pc).unwrap();
            guard += 1;
            assert!(guard < 400);
        }
        assert_eq!(before, book(&l, &sol, None), "{name}");
        let left = l.glass.unwrap_or_default();
        assert_eq!(left.el[El::Ti as usize], g0.el[El::Ti as usize], "{name}");
        assert_eq!(left.el[El::P as usize], g0.el[El::P as usize], "{name}");
        let c = Cat::of(&left);
        for (x, e) in [(c.si, "Si"), (c.al, "Al"), (c.mg, "Mg"), (c.ca, "Ca"), (c.na, "Na"), (c.k, "K"), (c.mn, "Mn")] {
            assert!(x <= 4, "{name}: {x} mol {e} left of the glass");
        }
        assert!(c.fe2 <= 3 && c.fe3 <= 4, "{name}: Fe {} {}", c.fe2, c.fe3);
        println!(
            "{name}: dissolved in {guard} pieces; left in the glass Ti {} P {} O {} and {} {} {} {} {} {} of Si Al Mg Ca Na K",
            left.el[El::Ti as usize],
            left.el[El::P as usize],
            left.el[El::O as usize],
            c.si,
            c.al,
            c.mg,
            c.ca,
            c.na,
            c.k
        );
    }
    // A glass without the oxygen its cations need is not an oxide glass: no piece.
    let mut dry = glass_of(1000, 100, 0, 0, 0, 10, 10, 10, 0, 0, 0);
    dry.el[El::O as usize] = 10;
    assert!(glass_piece(&dry, 10).is_none() && glass_unit(&dry).is_none());
    // And none without silicon (the rate is per mole of it).
    assert!(glass_piece(&glass_of(0, 10, 0, 0, 0, 10, 10, 10, 0, 0, 0), 10).is_none());
}

/// The glassy benchmark rock as a column of one layer `thick_m` thick.
fn glass_column(f: f64, thick_m: f64) -> Vec<Layer> {
    vec![glassy(f, thick_m)]
}

#[test]
fn glass_weathers_in_the_deep_column_and_stays_put_in_the_open_one() {
    let set = setting(16.0, 1.6, LOG_P_SOIL_1PCT, 5.0);
    let years = 20.0;
    // OPEN: the glass is left alone, as it always was.
    let mut ls = glass_column(0.3, 0.05);
    let g0 = ls[0].glass.unwrap();
    let ex = weather_column_with(&mut ls, feed(&set, years), &set, years, &ColumnModel::OPEN);
    assert!(ex.refused.is_none() && ex.stop.is_none());
    assert_eq!(ex.glass_si, 0);
    assert_eq!(ls[0].glass, Some(g0));
    // DEEP: it dissolves, in whole moles, and the book and the charge stay exact.
    let mut ls = glass_column(0.3, 0.05);
    let sol = feed(&set, years);
    let before = book_all(&ls, &sol, None);
    let (kao0, goe0) = (ls[0].mol_of(Phase::Kaolinite), ls[0].mol_of(Phase::Goethite));
    let ex = weather_column_with(&mut ls, sol, &set, years, &ColumnModel::DEEP);
    assert!(ex.refused.is_none() && ex.stop.is_none(), "{:?} {:?}", ex.refused, ex.stop);
    assert_eq!(before, book_all(&ls, &ex.unspent, Some(&ex.out)), "the book moved");
    assert_eq!(ex.charge(), 0);
    let g1 = ls[0].glass.unwrap();
    assert!(ex.glass_si > 0);
    assert_eq!(g0.el[El::Si as usize] - g1.el[El::Si as usize], ex.glass_si, "the Export's glass is what the glass lost");
    // Ti and P stay; kaolinite and goethite are made from the Al and the Fe.
    assert_eq!(g1.el[El::Ti as usize], g0.el[El::Ti as usize]);
    assert_eq!(g1.el[El::P as usize], g0.el[El::P as usize]);
    assert!(ls[0].mol_of(Phase::Goethite) > goe0 && ls[0].mol_of(Phase::Kaolinite) > kao0);
    // The cations leave with the runoff as the glass's: Mg and Ca (calcite
    // takes some Ca) and Na, none left over in the water of what the glass held
    // that the box does not export (K and Na are the glass's only sources here
    // beside the crystalline rock; the glass is 30 % of it).
    let dissolved = (g0.el[El::Si as usize] - g1.el[El::Si as usize]) as f64 / g0.el[El::Si as usize] as f64;
    println!(
        "0.05 m of the 30 % glassy rock, DEEP, 20 yr at 16 C, 1.6 m/yr: {:.1} % of the glass's Si dissolved ({} mol), pH {:.2}, {:.2} meq/kg, Si {:.2e} mol/kg; sunk {:?}",
        100.0 * dissolved,
        ex.glass_si,
        ex.ph_mean,
        ex.profile[0].cations_eq_kg * 1e3,
        ex.profile[0].si_mol_kg,
        ex.sunk
    );
    assert!(dissolved > 0.0 && dissolved < 1.0);
}

#[test]
fn one_step_of_glass_is_the_law_times_the_geometric_area() {
    // A little glass in a lot of water: the silica stays under the kaolinite-
    // gibbsite boundary, so the water's Al is gibbsite's and the rate is the
    // pH-free `glass_rate_m2` at gibbsite saturation. One step of dt years
    // dissolves rate x area x dt mol of Si (to the whole mole and the
    // trimmed few).
    let set = setting(16.0, 4.0, LOG_P_SOIL_1PCT, 0.05);
    let mut ls = glass_column(1.0, 1e-4);
    let g0 = ls[0].glass.unwrap();
    let grain = grain_m(&ls[0]);
    let area = glass_area_m2(&g0, grain);
    let sol = feed(&set, 0.05);
    let ex = weather_column_with(&mut ls, sol, &set, 0.05, &ColumnModel { soil_zone_m: None, sinks: false, glass: true, front: None, converge: false, hold: false, gas: None, pool_debt: false, anoxic: false });
    assert!(ex.refused.is_none() && ex.stop.is_none());
    // The boundary the box's own constants give, mol/kg: a(H4SiO4)^2 = K_kao / K_gib^2.
    let boundary = pw(0.5 * (analytic(set.t_k, &LLNL_KAOLINITE) - 2.0 * analytic(set.t_k, &LLNL_GIBBSITE)));
    assert!(ex.si_first < 0.1 * boundary, "silica {} against the boundary {boundary}", ex.si_first);
    let r = glass_rate_m2(set.t_k, 7.0, analytic(set.t_k, &LLNL_GIBBSITE) - 21.0);
    let want = r * area * 0.05 * YEAR_S;
    println!("glass: {} mol Si dissolved in a step; the law x the area x dt: {want:.1} (area {area:.3e} m2, grain {:.2} mm)", ex.glass_si, grain * 1e3);
    assert!((ex.glass_si as f64 - want).abs() <= 8.0 + 1e-6 * want, "{} against {want}", ex.glass_si);
    // Twice the grain, half the area, half the dissolution.
    let mut ls2 = glass_column(1.0, 1e-4);
    ls2[0].grain_log2_um += 1;
    let g2 = ls2[0].glass.unwrap();
    let area2 = glass_area_m2(&g2, grain_m(&ls2[0]));
    assert!((area2 / area - 0.5).abs() < 1e-9);
}

#[test]
fn glass_dissolves_in_the_closed_layers_below_the_soil_zone_too() {
    // 15 layers of 0.2 m of the 20 % glassy rock: the first ten are in the soil
    // zone (mid-depth under 2 m), the last five closed to CO2. The book and the
    // charge stay exact, every layer's glass is legal, and the closed layers'
    // water (their carbon used up) takes the glass's cations on at a higher pH.
    let mut ls: Vec<Layer> = (0..15).map(|_| glassy(0.2, 0.2)).collect();
    let g0: Vec<Glass> = ls.iter().map(|l| l.glass.unwrap()).collect();
    let set = setting(16.0, 1.6, LOG_P_SOIL_1PCT, 10.0);
    let years = 60.0;
    let sol = feed(&set, years);
    let before = book_all(&ls, &sol, None);
    let ex = weather_column_with(&mut ls, sol, &set, years, &ColumnModel::DEEP);
    assert!(ex.refused.is_none() && ex.stop.is_none(), "{:?} {:?}", ex.refused, ex.stop);
    assert_eq!(before, book_all(&ls, &ex.unspent, Some(&ex.out)), "the book moved");
    assert_eq!(ex.charge(), 0);
    let lost: i64 = ls.iter().zip(&g0).map(|(l, g)| g.el[El::Si as usize] - l.glass.map_or(0, |x| x.el[El::Si as usize])).sum();
    assert_eq!(lost, ex.glass_si);
    let closed = ex.profile.iter().filter(|p| p.closed).count();
    println!(
        "15 x 0.2 m of the 20 % glassy rock, DEEP: {closed} layers closed; glass Si dissolved {} of {} ({:.1} %); pH {:.2} at the bottom, {:.2} meq/kg",
        ex.glass_si,
        g0.iter().map(|g| g.el[El::Si as usize]).sum::<i64>(),
        100.0 * ex.glass_si as f64 / g0.iter().map(|g| g.el[El::Si as usize]).sum::<i64>() as f64,
        ex.profile.last().unwrap().ph,
        ex.profile.last().unwrap().cations_eq_kg * 1e3
    );
    assert_eq!(closed, 5);
    for l in &ls {
        l.check().unwrap();
    }
    // How much of each layer's glass went (printed: the water arrives at the
    // lower layers loaded, and the Al it feels is the saturation's).
    let share = |k: usize| 1.0 - ls[k].glass.map_or(0, |x| x.el[El::Si as usize]) as f64 / g0[k].el[El::Si as usize] as f64;
    println!("glass dissolved by layer: {:.3} {:.3} {:.3} ... {:.3} {:.3}", share(0), share(1), share(2), share(13), share(14));
    assert!(share(0) > 0.0);
}

// ---------------------------------------------------------------------------
// Glass: the saturation brake (Aradottir et al. 2013, eq. 4)
// ---------------------------------------------------------------------------
//
// The brake is the (1 - Q/K) of the glass's own reaction (`rate.rs`: Aradottir
// et al. 2012a Tables 3 and 7), Q from the water's own activities
// (`Ctx::glass_log_q_over_k`). Sources and the choice among laws:
// source notes: glass-saturation.md. The benchmarks print; they assert only
// what the books and the sign of the thermodynamics support.

use crate::world::chem::rate::{basalt_glass_log_q_over_k, GlassSolutes};

/// Closed to CO2 from the top (the rain's carbon the only carbon), every
/// secondary phase on, the glass on: the nearest the box has to a closed
/// glass-water run.
const CLOSED_FROM_TOP: ColumnModel = ColumnModel { soil_zone_m: Some(0.0), sinks: true, glass: true, front: None, converge: false, hold: false, gas: None, pool_debt: false, anoxic: false };

/// log10 (Q/K) of the glass in a measured fresh water, by `rate.rs` alone:
/// molalities from mg/L (the water taken as 1 kg/L), Davies activity
/// coefficients at the ionic strength the cations' charge makes (Na, K, 4 Ca,
/// 4 Mg and the anions that balance them), the dissolved Al all as Al(OH)4-
/// (at pH 9 and above LLNL puts 99 % of it there), the iron the box's own
/// `GLASS_FE_FREE_MOL_KG`. `m` is mg/L of SiO2, Na, Ca, K, Mg and Al.
fn water_glass_log_q_over_k(t_c: f64, ph: f64, m: [f64; 6]) -> f64 {
    let t_k = 273.15 + t_c;
    let mol = |mg: f64, w: f64| mg * 1e-3 / w;
    let (si, na, ca, k, mg, al) =
        (mol(m[0], 60.084), mol(m[1], 22.990), mol(m[2], 40.078), mol(m[3], 39.098), mol(m[4], 24.305), mol(m[5], 26.982));
    let i = 0.5 * (na + k + 4.0 * ca + 4.0 * mg + (na + k + 2.0 * ca + 2.0 * mg));
    let a = dh_a(t_k);
    let g = |z: f64| pw(log_gamma_davies(z, i, a));
    let s = GlassSolutes {
        a_sio2: si * pw(log_gamma_neutral(i)),
        a_aloh4: al * g(1.0),
        a_fe2: GLASS_FE_FREE_MOL_KG * g(2.0),
        a_mg: mg * g(2.0),
        a_ca: ca * g(2.0),
        a_na: na * g(1.0),
        a_k: k * g(1.0),
    };
    basalt_glass_log_q_over_k(t_k, ph, &s).unwrap()
}

#[test]
fn the_boxs_q_over_k_is_rate_rs_on_the_waters_own_activities() {
    // The plumbing: a water at 4 C, pH 9.2, with the totals below, through
    // `Ctx::glass_log_q_over_k` and through `rate.rs`'s activity form with
    // every activity built by hand from the same speciation, must agree to
    // rounding (the product order, the coefficients, the Al(OH)4- from LLNL's
    // AlO2- constant, the iron, the divalent coefficient).
    // (A water nearly free of CO2, 10^-6 atm: at pH 9.2 a water open to 1 % CO2
    // would hold 0.16 mol/kg of HCO3- and its Ca and Mg would be complexed away.)
    let set = setting(4.0, 1.0, -6.0, 1.0);
    let ctx = make_ctx(&set, 1.0);
    let (ph, i) = (9.2, 2.0e-3);
    let w = ctx.water(ph, i, 0.0);
    let c = [8.0e-4, 1.0e-5, 9.0e-5, 7.0e-5, 2.5e-4, 0.0];
    let la_si = log10(c[I_SI]) + w.off[I_SI];
    let from_box = ctx.glass_log_q_over_k(ph, la_si, &c, &w);
    let la = |j: usize| log10(c[j]) + w.off[j];
    let s = GlassSolutes {
        a_sio2: pw(la_si),
        a_aloh4: pw(ctx.la_al(ph, la_si) + analytic(set.t_k, &LLNL_ALO2) + 4.0 * ph),
        a_fe2: GLASS_FE_FREE_MOL_KG * pw(4.0 * w.l1),
        a_mg: pw(la(I_MG)),
        a_ca: pw(la(I_CA)),
        a_na: pw(la(I_NA)),
        a_k: pw(la(I_K)),
    };
    let by_rate_rs = basalt_glass_log_q_over_k(set.t_k, ph, &s).unwrap();
    println!("glass Q/K plumbing: box {from_box:.9}, rate.rs on hand-built activities {by_rate_rs:.9}");
    assert!((from_box - by_rate_rs).abs() < 1e-9, "{from_box} against {by_rate_rs}");
    // One more pH unit at the same activities raises log Q by the H+
    // coefficient less what the Al does (Al(OH)4- at gibbsite saturation rises
    // one decade per pH unit: 0.36 of a decade).
    let w1 = ctx.water(ph + 1.0, i, 0.0);
    let up = ctx.glass_log_q_over_k(ph + 1.0, la_si, &c, &w1) - from_box;
    println!("one pH unit up at the same totals: log Q/K moves {up:+.4} (1.188 from H+, +0.36 from the Al(OH)4-)");
    // (the rest of the 0.03 is the carbonate complexes of Ca and Mg, which grow
    // with the pH even at 10^-6 atm).
    assert!((up - (rate_h() + 0.36)).abs() < 0.05, "{up}");
}

/// The H+ coefficient of the glass reaction, rate.rs.
fn rate_h() -> f64 {
    crate::world::chem::rate::GLASS_NU_H
}

#[test]
fn the_brake_leaves_a_far_from_saturation_water_alone_and_binds_a_closed_one() {
    // Far: the 15-layer, 20 % glassy column of the closed-layers test (soil
    // zone over five closed layers), DEEP. Every layer's water is 3 or more
    // decades under the glass's solubility: the brake is (1 - 10^-3) or
    // nearer 1. The books stay exact whatever the brake does.
    let mk = || -> Vec<Layer> { (0..15).map(|_| glassy(0.2, 0.2)).collect() };
    let set = setting(16.0, 1.6, LOG_P_SOIL_1PCT, 10.0);
    let years = 60.0;
    let mut on = mk();
    let sol = feed(&set, years);
    let before = book_all(&on, &sol, None);
    let ex_on = weather_column_with(&mut on, sol, &set, years, &ColumnModel::DEEP);
    assert!(ex_on.refused.is_none() && ex_on.stop.is_none(), "{:?} {:?}", ex_on.refused, ex_on.stop);
    assert_eq!(before, book_all(&on, &ex_on.unspent, Some(&ex_on.out)), "the book moved");
    assert_eq!(ex_on.charge(), 0);
    let worst = ex_on.profile.iter().map(|p| p.glass_log_q_over_k).fold(f64::NEG_INFINITY, f64::max);
    println!(
        "far: 15 x 0.2 m of the 20 % glassy rock, DEEP, 16 C, 1.6 m/yr, 60 yr: log Q/K by layer {:?}; closest to saturation {worst:.2}",
        ex_on.profile.iter().map(|p| (p.glass_log_q_over_k * 100.0).round() / 100.0).collect::<Vec<_>>()
    );
    assert!(worst < -3.0, "{worst}");
    // The law as it was (brake off) is untouched: the numbers the column gave
    // before the brake existed, to the mole.
    let mut off = mk();
    let ex_off = weather_column_with_glass_brake(&mut off, feed(&set, years), &set, years, &ColumnModel::DEEP, false);
    println!(
        "far, brake on / off: glass Si {} / {} ({:.1} / {:.1} %), bottom pH {:.2} / {:.2}, {:.2} / {:.2} meq/kg",
        ex_on.glass_si,
        ex_off.glass_si,
        100.0 * ex_on.glass_si as f64 / 10565061345.0,
        100.0 * ex_off.glass_si as f64 / 10565061345.0,
        ex_on.profile.last().unwrap().ph,
        ex_off.profile.last().unwrap().ph,
        1e3 * ex_on.profile.last().unwrap().cations_eq_kg,
        1e3 * ex_off.profile.last().unwrap().cations_eq_kg
    );
    // The glass's Si is 10565061345 mol and the unbraked column dissolved
    // 7260046295 of it, bottom water pH 10.19, 69.42 meq/kg: those were the
    // numbers of `glass_dissolves_in_the_closed_layers_below_the_soil_zone_too`
    // before the brake. The brake-off run reproduces them (bit for bit in the
    // integers).
    assert_eq!(ex_off.glass_si, 7_260_046_295);
    assert!((ex_off.profile.last().unwrap().ph - 10.19).abs() < 0.005);
    // Near: whole-glass layers closed to CO2 from the top at 5 C, 0.5 m/yr:
    // with only the rain's carbon the water has nothing to hold its cations
    // but OH- and silicate, and the unbraked glass runs past its own
    // solubility (log Q/K above zero in the lower layers, where Aradottir's
    // eq. 4 would go negative); braked, the glass stops at saturation.
    let set = setting(5.0, 0.5, LOG_P_SOIL_1PCT, 10.0);
    let years = 60.0;
    let run = |brake: bool| {
        let mut ls: Vec<Layer> = (0..10).map(|_| glassy(1.0, 0.2)).collect();
        let g0: i64 = ls.iter().map(|l| l.glass.unwrap().el[El::Si as usize]).sum();
        let sol = feed(&set, years);
        let before = book_all(&ls, &sol, None);
        let ex = weather_column_with_glass_brake(&mut ls, sol, &set, years, &CLOSED_FROM_TOP, brake);
        assert!(ex.refused.is_none() && ex.stop.is_none(), "{:?} {:?}", ex.refused, ex.stop);
        assert_eq!(before, book_all(&ls, &ex.unspent, Some(&ex.out)), "the book moved, brake {brake}");
        assert_eq!(ex.charge(), 0, "charge, brake {brake}");
        for l in &ls {
            l.check().unwrap();
        }
        (ex, g0)
    };
    let (ex_b, g0) = run(true);
    let (ex_u, _) = run(false);
    for (name, ex) in [("braked", &ex_b), ("unbraked", &ex_u)] {
        println!(
            "near, {name}: glass {:.1} % of its Si; by layer pH {:?}, log Q/K {:?}, cations meq/kg {:?}",
            100.0 * ex.glass_si as f64 / g0 as f64,
            ex.profile.iter().map(|p| (p.ph * 100.0).round() / 100.0).collect::<Vec<_>>(),
            ex.profile.iter().map(|p| (p.glass_log_q_over_k * 100.0).round() / 100.0).collect::<Vec<_>>(),
            ex.profile.iter().map(|p| (p.cations_eq_kg * 1e5).round() / 100.0).collect::<Vec<_>>()
        );
    }
    // The brake never speeds the glass up, and here it slows it by more than half.
    assert!(ex_b.glass_si < ex_u.glass_si / 2, "{} against {}", ex_b.glass_si, ex_u.glass_si);
    // Unbraked, the bottom water is over the glass's solubility; braked it sits
    // at it to within a few per cent.
    assert!(ex_u.profile.last().unwrap().glass_log_q_over_k > 0.0);
    let lb = ex_b.profile.last().unwrap().glass_log_q_over_k;
    assert!(lb < 0.0 && lb > -0.1, "braked bottom log Q/K {lb}");
}

#[test]
fn glass_brake_against_basalt_waters_printed() {
    // 1. Natural cold basalt springs (Gislason & Rettig 1986, USGS OFR 87-49
    // Table 3; glass-saturation.md 4a): their log Q/K against the printed K.
    // mg/L of SiO2, Na, Ca, K, Mg and the unacidified Al.
    let springs: [(&str, f64, f64, [f64; 6]); 5] = [
        ("SP 24", 3.1, 9.15, [15.0, 7.63, 3.52, 0.42, 1.70, 0.036]),
        ("SP 25", 3.9, 9.18, [15.0, 8.00, 3.51, 0.41, 1.66, 0.043]),
        ("SP 26", 3.9, 9.45, [16.0, 9.23, 3.46, 0.44, 1.50, 0.040]),
        ("SP 30", 2.8, 9.20, [16.0, 8.48, 3.41, 0.54, 2.10, 0.035]),
        ("SP 17 (34 C)", 34.2, 10.23, [45.5, 37.3, 1.27, 0.95, 0.04, 0.13]),
    ];
    let mut worst = f64::NEG_INFINITY;
    for (name, t_c, ph, m) in springs {
        let l = water_glass_log_q_over_k(t_c, ph, m);
        println!("spring {name}: {t_c} C, pH {ph}: glass log Q/K {l:.2} (K 10^{:.2})", log_k_basalt_glass(273.15 + t_c).unwrap());
        worst = worst.max(l);
    }
    // They are all under the glass's solubility, by 4 decades or more (a
    // sanity check of the data and the K together: a spring over it would say
    // one of them is wrong).
    assert!(worst < 0.0);
    // 2. The seed-22 tube water as the speleo test prints it (after 80 %
    // evaporation: Ca 8.58e-4, Mg 6.8e-6, Na 0.148, K 7.1e-5, Si 1.53e-3 mol/kg,
    // pH_air 9.84), and as it was before the evaporation (a fifth). No Al is
    // printed; the box holds it at gibbsite saturation (the Al(OH)4- of
    // 1e-15.1+pH at 25 C, 3e-6 mol/kg at 9.84: the value used). 15 C.
    let al_mg_l = 3e-6 * 26.982 * 1e3;
    for (what, f) in [("after the 80 % evaporation", 1.0), ("before it", 0.2)] {
        let m = [1.53e-3 * f * 60.084e3, 0.148 * f * 22.99e3, 8.58e-4 * f * 40.078e3, 7.1e-5 * f * 39.098e3, 6.8e-6 * f * 24.305e3, al_mg_l];
        let l = water_glass_log_q_over_k(15.0, 9.84, m);
        println!("seed-22 tube water {what}: pH 9.84, 15 C: glass log Q/K {l:.2}");
        assert!(l < 0.0);
    }
    // 3. The size of the Al2O3 slip in Aradottir 2012a Table 4 (glass-saturation.md
    // 2): K 6.02 higher with LLNL's aluminate: the brake would be that much weaker.
    println!("with LLNL's aluminate the glass K would be 6.02 log units higher: every log Q/K above 6.02 lower");
    // 4. The closed glass-water run against the springs: 10 x 0.2 m of whole
    // glass, closed to CO2 from the top, 5 C, 0.5 m/yr, 60 yr; the water as each
    // layer leaves it, braked and unbraked, and the silica-only affinity
    // (Grambow's form, 1 - a_Si / K_SiO2(am)) beside Aradottir's (1 - Q/K).
    let set = setting(5.0, 0.5, LOG_P_SOIL_1PCT, 10.0);
    let k_am = pw(analytic(set.t_k, &LLNL_SIO2_AM));
    let years = 60.0;
    for brake in [true, false] {
        let mut ls: Vec<Layer> = (0..10).map(|_| glassy(1.0, 0.2)).collect();
        let ex = weather_column_with_glass_brake(&mut ls, feed(&set, years), &set, years, &CLOSED_FROM_TOP, brake);
        assert!(ex.refused.is_none() && ex.stop.is_none());
        println!("closed glass-water run, brake {brake} (the springs: pH 9.0-9.45, Si 0.25-0.30 mmol/kg, 0.7-1.4 meq/kg):");
        for (k, p) in ex.profile.iter().enumerate() {
            println!(
                "  layer {k}: pH {:.2}, Si {:.3} mmol/kg, cations {:.3} meq/kg, alkalinity {:.3} meq/kg; log Q/K {:.2} (1 - Q/K = {:.3}); silica-only 1 - a_Si/K_am = {:.3}",
                p.ph,
                p.si_mol_kg * 1e3,
                p.cations_eq_kg * 1e3,
                p.alk_eq_kg * 1e3,
                p.glass_log_q_over_k,
                1.0 - pw(p.glass_log_q_over_k.min(0.0)),
                1.0 - p.si_mol_kg / k_am
            );
        }
    }
    // 5. Short contact, the nearest the box has to a flow-through experiment
    // (Galeczka et al. 2014: pure water through Stapafell glass of 45-100 um
    // grains, 22 C, 2.3 m of column, pH 6.7 to 9-9.5; their flow rate is in the
    // paper, not in the review read): 12 x 0.2 m of whole glass of 64 um grains
    // closed to CO2 from the top (rain's carbon only), 22 C, at runoffs from
    // 0.5 to 500 m/yr; the water leaving the column, braked and unbraked.
    let set_at = |q: f64| setting(22.0, q, LOG_P_SOIL_1PCT, 1.0);
    for q in [0.5, 5.0, 50.0, 500.0] {
        let set = set_at(q);
        for brake in [true, false] {
            let mut ls: Vec<Layer> = (0..12)
                .map(|_| {
                    let mut l = glassy(1.0, 0.2);
                    l.grain_log2_um = 6;
                    l
                })
                .collect();
            let ex = weather_column_with_glass_brake(&mut ls, feed(&set, 3.0), &set, 3.0, &CLOSED_FROM_TOP, brake);
            assert!(ex.refused.is_none(), "{:?}", ex.refused);
            if ex.profile.is_empty() {
                println!("flow-through, {q} m/yr, brake {brake}: stopped {:?}", ex.stop);
                continue;
            }
            let p = ex.profile.last().unwrap();
            println!(
                "flow-through, 2.4 m of 64 um glass, 22 C, {q:>5} m/yr, brake {brake:>5}: exit pH {:.2}, Si {:.3} mmol/kg, cations {:.3} meq/kg, alkalinity {:.3} meq/kg, log Q/K {:.2}; residence {:.3} yr",
                p.ph,
                p.si_mol_kg * 1e3,
                p.cations_eq_kg * 1e3,
                p.alk_eq_kg * 1e3,
                p.glass_log_q_over_k,
                ex.flush_years.unwrap_or(f64::NAN)
            );
        }
    }
    // 6. The CO2-charged closed run (Gysi & Stefansson 2012b, 40 C batch,
    // Stapafell glass of 45-125 um, initial CO2 24 to 305 mmol/kg: "the pH
    // increased rapidly from <4.5 to ~4.5-6 ... to >6.5", up to >8 for the
    // least CO2; glass-saturation.md 4b): the rain taken at 1 atm of CO2
    // (about 30 mmol/kg of carbon at 40 C), 12 x 0.2 m of whole glass of 64 um
    // grains closed to CO2 from the top, 5 m/yr, the water as each layer leaves it.
    let set = setting(40.0, 5.0, 0.0, 1.0);
    for brake in [true, false] {
        let mut ls: Vec<Layer> = (0..12)
            .map(|_| {
                let mut l = glassy(1.0, 0.2);
                l.grain_log2_um = 6;
                l
            })
            .collect();
        let ex = weather_column_with_glass_brake(&mut ls, feed(&set, 3.0), &set, 3.0, &CLOSED_FROM_TOP, brake);
        if ex.profile.is_empty() {
            println!("CO2-charged closed run, brake {brake}: stopped {:?} {:?}", ex.stop, ex.refused);
            continue;
        }
        println!(
            "CO2-charged closed run, 40 C, 1 atm, brake {brake}: pH by layer {:?}; carbon {:?} mmol/kg; Si {:?} mmol/kg",
            ex.profile.iter().map(|p| (p.ph * 100.0).round() / 100.0).collect::<Vec<_>>(),
            ex.profile.iter().map(|p| (p.dic_mol_kg * 1e5).round() / 100.0).collect::<Vec<_>>(),
            ex.profile.iter().map(|p| (p.si_mol_kg * 1e5).round() / 100.0).collect::<Vec<_>>()
        );
    }
}

// ---------------------------------------------------------------------------
// R1: nepheline is a mineral with its own law and constant; leucite has no constant
// ---------------------------------------------------------------------------

#[test]
fn nepheline_has_llnls_constant_and_the_table_balances_its_reaction() {
    // LLNL nepheline (llnl.dat lines 14227-14233): log_k 13.8006 at 25 C, -delta_H 135.068 kJ, -analytic as `LLNL_NEPHELINE`. The same bounds
    // as `the_llnl_constants_reproduce_their_printed_log_k_and_enthalpy` keeps for a mineral (0.35 log units, 5 kJ).
    const R: f64 = 8.314462618e-3;
    let t = 298.15;
    let an = analytic(t, &LLNL_NEPHELINE);
    let slope = analytic(t + 0.5, &LLNL_NEPHELINE) - analytic(t - 0.5, &LLNL_NEPHELINE);
    let dh_an = slope * LN10 * R * t * t;
    println!("nepheline: analytic {an:.4} against log_k 13.8006 (diff {:.4}); dH {dh_an:.2} against the printed -delta_H -135.068 kJ", an - 13.8006);
    assert!((an - 13.8006).abs() <= 0.35);
    assert!((dh_an - (-135.068)).abs() <= 5.0);
    // the route's reaction takes 2 nepheline for a kaolinite, 2 Na+ and 2 HCO3- and no silica
    let (per, aq) = route_stoich(Phase::Nepheline).expect("nepheline has a route");
    assert_eq!(per, 2);
    assert_eq!(aq[Aq::Na as usize], 2);
    assert_eq!(aq[Aq::HCO3 as usize], 2);
    assert_eq!(aq[Aq::H4SiO4 as usize], 0);
    assert!(weathers(Phase::Nepheline));
    // log10 K(T) over the temperatures the box runs at
    for t_c in [4.0, 12.0, 25.0, 60.0] {
        println!("  nepheline log K at {t_c} C: {:.3}; kaolinite {:.3}; albite {:.3}", analytic(273.15 + t_c, &LLNL_NEPHELINE), analytic(273.15 + t_c, &LLNL_KAOLINITE), analytic(273.15 + t_c, &LLNL_ALBITE));
    }
}

#[test]
fn nepheline_weathers_to_kaolinite_in_whole_bundles_by_the_stoichiometry() {
    // 2 nepheline + 2 CO2 + 3 H2O = kaolinite + 2 Na+ + 2 HCO3-, and the kaolinite weathers on to gibbsite as the albite's does.
    let mut l = layer_of(&[(Phase::Nepheline, 4_000_000_000)]).with_texture(300, 6);
    let al0 = l.elements().unwrap()[at(El::Al)];
    let set = setting(16.0, 1.0, LOG_P_AIR, 10.0);
    let mut sol = feed(&set, 200.0);
    let before = book(&l, &sol, None);
    let ex = weather(&mut l, &mut sol, &set, 200.0).unwrap();
    assert!(ex.stop.is_none());
    assert_eq!(book(&l, &sol, Some(&ex.out)), before, "the book moved");
    assert_eq!(ex.charge(), 0);
    let lost = 4_000_000_000 - l.mol_of(Phase::Nepheline);
    assert!(lost > 1_000_000 && lost % 2 == 0, "lost {lost}");
    let gib = l.mol_of(Phase::Gibbsite);
    assert!(gib % 2 == 0);
    assert_eq!(l.mol_of(Phase::Kaolinite) + gib / 2, lost / 2);
    assert_eq!(ex.load[Aq::Na as usize], lost);
    assert_eq!(ex.load[Aq::HCO3 as usize], lost);
    // the only silica that leaves is the kaolinite's own, one per gibbsite
    assert_eq!(ex.load[Aq::H4SiO4 as usize], gib);
    assert_eq!(ex.co2_consumed, lost);
    assert_eq!(l.elements().unwrap()[at(El::Al)], al0);
    assert_eq!(ex.out[at(El::Al)], 0);
    println!("nepheline alone, 200 yr, 64 um, 1 m/yr: {:.2} % dissolved, pH {:.2}..{:.2}, Omega {:?}", 100.0 * lost as f64 / 4.0e9, ex.ph_first, ex.ph_last, ex.omega_first);
}

#[test]
fn nepheline_goes_toward_its_own_saturation_as_the_water_slows() {
    // Omega of nepheline in the water the box leaves rises toward 1 as the runoff falls (the water loads, Na climbs): its saturation is LLNL's.
    // (With albite beside it for the water's silica: nepheline alone gives the water none, its Si being the kaolinite's, and its Omega is nil.)
    let mut om = Vec::new();
    for runoff in [100.0, 1.0, 0.1] {
        let mut l = layer_of(&[(Phase::Nepheline, 100_000_000), (Phase::Albite, 100_000_000)]).with_texture(300, 6);
        let set = setting(16.0, runoff, LOG_P_AIR, 10.0);
        let mut sol = feed(&set, 20.0);
        let ex = weather(&mut l, &mut sol, &set, 20.0).unwrap();
        let o = ex.omega_first.iter().find(|e| e.0 == Phase::Nepheline).map(|e| e.1).unwrap_or_else(|| panic!("nepheline's Omega is reported (stop {:?})", ex.stop));
        println!("nepheline alone, runoff {runoff} m/yr: pH {:.2}, Omega {:.3e}", ex.ph_first, o);
        assert!(o >= 0.0 && o <= 1.0 + 1e-9, "Omega {o}");
        om.push(o);
    }
    assert!(om[0] < om[1] && om[1] < om[2], "{om:?}");
}

#[test]
fn leucite_has_a_phase_and_a_rate_row_but_no_route_and_sits_inert() {
    // llnl.dat (the source of every silicate constant here) has no leucite, so the box has no saturation for it: `weathers(Leucite)` is false and
    // a layer of it is left alone, book exact. (Printed: what the missing constant would be from ds62's own G, anchored on K-feldspar and quartz.)
    assert!(!weathers(Phase::Leucite));
    assert!(route_stoich(Phase::Leucite).is_none());
    let mut l = layer_of(&[(Phase::Leucite, 1_000_000_000)]).with_texture(300, 6);
    let set = setting(16.0, 1.0, LOG_P_AIR, 10.0);
    let mut sol = feed(&set, 100.0);
    let before = book(&l, &sol, None);
    let ex = weather(&mut l, &mut sol, &set, 100.0).unwrap();
    assert_eq!(l.mol_of(Phase::Leucite), 1_000_000_000);
    assert_eq!(book(&l, &sol, Some(&ex.out)), before);
    assert_eq!(ex.load[Aq::K as usize], 0);
}

#[test]
fn the_ds62_anchor_for_a_leucite_constant_printed_with_its_check_on_nepheline() {
    // PRINT ONLY. Not wired: it mixes ds62 (HP2011) minerals with LLNL's. log K of a dissolution X + 4 H+ = Al+++ + M+ + n SiO2 + 2 H2O is
    // that of the feldspar with the same cation (LLNL) less n_f - n of quartz's SiO2 = SiO2(aq) (LLNL) plus the log K of the solid-solid
    // reaction X + (n_f - n) quartz = feldspar (ds62's G, `thermo::delta_g`, 1 bar). Checked on nepheline against albite (ne + 2 q = ab), whose
    // LLNL log K is printed in the file; leucite against K-feldspar (lc + q = mic), whose ds62 end-member is the microcline LLNL's K-Feldspar is.
    use crate::world::chem::thermo::{delta_g, rxn_balanced, Comp};
    const R: f64 = 8.314462618e-3;
    for t_c in [12.0, 25.0] {
        let t = 273.15 + t_c;
        let lk = |a: &[f64; 6]| analytic(t, a);
        let log_kr = |r: &[(Comp, i32)]| {
            assert!(rxn_balanced(r));
            -delta_g(r, 0.0, t).expect("ds62 has them") / (R * t * LN10)
        };
        let q = Comp::Solid(Phase::Quartz);
        let ne_ab = [(Comp::Solid(Phase::Nepheline), -1), (q, -2), (Comp::Solid(Phase::Albite), 1)];
        let lc_mic = [(Comp::Solid(Phase::Leucite), -1), (q, -1), (Comp::Solid(Phase::KFeldspar), 1)];
        let ne_derived = lk(&LLNL_ALBITE) - 2.0 * lk(&LLNL_QUARTZ) + log_kr(&ne_ab);
        let lc_derived = lk(&LLNL_KFELD) - lk(&LLNL_QUARTZ) + log_kr(&lc_mic);
        println!(
            "{t_c} C: nepheline by ds62 anchor on albite {ne_derived:.3} against LLNL {:.3} (diff {:.3}); leucite by ds62 anchor on K-feldspar {lc_derived:.3} (no LLNL value)",
            lk(&LLNL_NEPHELINE),
            ne_derived - lk(&LLNL_NEPHELINE)
        );
    }
}

// ---------------------------------------------------------------------------
// R4: the pH bound says when it binds
// ---------------------------------------------------------------------------

#[test]
fn the_ph_bound_is_counted_where_the_solver_ends_on_it_and_only_there() {
    // An ordinary open box: the pH solves well inside (1, 13), nothing is at a bound.
    let mut l = kilauea(true);
    let set = setting(16.0, 1.612, LOG_P_AIR, 100.0);
    let mut sol = feed(&set, 2000.0);
    let ex = weather(&mut l, &mut sol, &set, 2000.0).unwrap();
    assert!(ex.ph_first > 1.0 && ex.ph_first < 13.0);
    assert_eq!(ex.ph_bound_steps, 0);
    // The closed glass-water run of `glass_brake_against_basalt_waters_printed` (10 x 0.2 m of whole glass, closed from the top, 5 C, 0.5 m/yr): its
    // first layers leave at pH 12.6 and above, and the bound of 13 binds in some layer; the flag, the count and the pH say the same thing.
    let set = setting(5.0, 0.5, LOG_P_SOIL_1PCT, 10.0);
    let mut ls: Vec<Layer> = (0..10).map(|_| glassy(1.0, 0.2)).collect();
    let years = 60.0;
    let ex = weather_column_with(&mut ls, feed(&set, years), &set, years, &CLOSED_FROM_TOP);
    assert!(ex.refused.is_none() && ex.stop.is_none());
    println!(
        "closed glass run: pH by layer {:?}, at the bound {:?}; steps at a bound {} of {}",
        ex.profile.iter().map(|p| (p.ph * 1000.0).round() / 1000.0).collect::<Vec<_>>(),
        ex.profile.iter().map(|p| p.ph_bound).collect::<Vec<_>>(),
        ex.ph_bound_steps,
        ex.steps
    );
    for p in &ex.profile {
        // a flagged point sits at the end of the bracket (within its 12 / 2^32 resolution); an unflagged one does not
        let at_end = p.ph > 13.0 - 1e-8 || p.ph < 1.0 + 1e-8;
        assert_eq!(p.ph_bound, at_end, "layer pH {} flag {}", p.ph, p.ph_bound);
    }
    assert!(ex.ph_bound_steps <= ex.steps);
    if ex.profile.iter().any(|p| p.ph_bound) {
        assert!(ex.ph_bound_steps >= 1, "a layer at a bound in the first step is a counted step");
    }
}

// ===========================================================================
// THE ROCK FRONT (R2, "rock is not soil"; `Front`, `ColumnModel::front`). Sources: source notes: rock-water-access.md A (the rinds) and B
// (the wetted surface). Asserts only what must hold (the book, the cap, the origins, front None = the old column); the benchmarks print.
// ===========================================================================

mod rockfront {
    use super::*;

    /// A coherent layer for a one-step run: the Kilauea norm assemblage with a quarter of its mass as glass, `thick_m` thick over `AREA`.
    fn lava(thick_m: f64, origin: Origin) -> Layer {
        let mut l = glassy(0.25, thick_m);
        l.origin = origin;
        l
    }

    fn tight() -> Front {
        Front { wetted_m2_m3: 4.6, speed_m_yr: front_speed_m_yr(285.15) }
    }

    fn model(front: Option<Front>) -> ColumnModel {
        ColumnModel { soil_zone_m: Some(SOIL_ZONE_M), front, ..ColumnModel::DEEP }
    }

    fn run(l: &Layer, front: Option<Front>, years: f64, dt: f64) -> (Layer, Export, [i64; N_EL]) {
        let set = setting(12.0, 1.6, LOG_P_AIR, dt);
        let mut sol = feed(&set, years);
        // the carbon a glassy layer may ask of the reservoir (as `speleo::weather_drip` gives it): one HCO3- per base-cation equivalent, at most
        let e = l.elements().unwrap();
        let eq = e[at(El::Na)] as i128 + e[at(El::K)] as i128 + 2 * (e[at(El::Mg)] as i128 + e[at(El::Ca)] as i128);
        sol[at(El::C)] += eq as i64;
        sol[at(El::O)] += 4 * eq as i64;
        let mut col = vec![l.clone()];
        let ex = weather_column_with(&mut col, sol, &set, years, &model(front));
        assert!(ex.refused.is_none() && ex.stop.is_none(), "{:?} {:?}", ex.refused, ex.stop);
        (col.pop().unwrap(), ex, sol)
    }

    #[test]
    fn the_front_speed_is_the_guadeloupe_rate_at_23_c_with_arrhenius_at_50_kj() {
        // 0.18 mm/kyr at 23 C (rock-water-access.md A2: Sak et al. 2018 p. 27)
        assert!((front_speed_m_yr(FRONT_T_REF_K) - 0.18e-3 / 1000.0).abs() < 1e-18);
        assert!((front_speed_m_yr(273.15 + 23.0) * 1.0e6 - 0.18).abs() < 1e-9, "m/yr to mm/kyr is 1e6");
        // Arrhenius at 50 kJ/mol (A1): the ratio over 10 K, and monotone
        let (t0, t1) = (283.15, 293.15);
        let want = exp(50.0e3 / R_GAS * (1.0 / t0 - 1.0 / t1));
        assert!((front_speed_m_yr(t1) / front_speed_m_yr(t0) / want - 1.0).abs() < 1e-12);
        let mut last = 0.0;
        for t in (273..=373).step_by(5) {
            let v = front_speed_m_yr(t as f64);
            assert!(v > last);
            last = v;
        }
        // the design's number at the seed 22 tube's temperature (12 C): 0.082 mm/kyr
        println!("front speed at 12 C: {:.4} mm/kyr (the design's arithmetic 0.082); at 285.12 K {:.4}; at 23 C {:.4}", 1e6 * front_speed_m_yr(285.15), 1e6 * front_speed_m_yr(285.12), 1e6 * front_speed_m_yr(296.15));
        assert!((1e6 * front_speed_m_yr(285.15) - 0.082).abs() < 0.002);
    }

    #[test]
    fn the_wetted_surface_formulas_reproduce_the_sources_own_arithmetic() {
        // B2: w = 0.25 m -> 4.6 m2/m3, 0.5 m -> 2.3, 1 m -> 1.15 (shared face counted once); both walls double it (9.2, 4.6, 2.3)
        for (w, once, both) in [(0.25, 4.6, 9.2), (0.5, 2.3, 4.6), (1.0, 1.15, 2.3)] {
            assert!((joint_surface_m2_m3(w) - once).abs() < 0.03, "{w}: {}", joint_surface_m2_m3(w));
            assert!((joint_wetted_m2_m3(w) - both).abs() < 0.06);
        }
        // B4: clinker as spheres of d = 1, 5, 10, 30 cm: 600, 120, 60, 20 m2 per m3 of clinker; x 0.39 -> 234, 47, 23, 8 m2/m3 of the flow
        for (d, per_clinker, per_flow) in [(0.01, 600.0, 234.0), (0.05, 120.0, 47.0), (0.10, 60.0, 23.0), (0.30, 20.0, 8.0)] {
            assert!((clinker_surface_m2_m3(1.0, d) - per_clinker).abs() < 1e-9);
            assert!((clinker_surface_m2_m3(CLINKER_SHARE, d) - per_flow).abs() < 0.6, "{d}: {}", clinker_surface_m2_m3(CLINKER_SHARE, d));
        }
        let (p, a) = (Front::pahoehoe(285.15), Front::aa(285.15));
        println!("pahoehoe joints, a {} m column, both walls: {:.4} m2/m3 (the design's 4.6); aa adds the clinker, {} of the flow in {} m pieces: {:.4} (the design's 27.6)", COLUMN_WIDTH_M, p.wetted_m2_m3, CLINKER_SHARE, CLINKER_D_M, a.wetted_m2_m3);
        assert!((p.wetted_m2_m3 - 4.6).abs() < 0.05 && (a.wetted_m2_m3 - 27.6).abs() < 0.6);
        assert_eq!(p.speed_m_yr, a.speed_m_yr);
    }

    #[test]
    fn a_front_that_lets_everything_through_is_no_front_bit_for_bit() {
        // share 1 (S v dt >= 1): the cap is what the layer holds, exactly as without a front
        let l = lava(10.0, Origin::Erupted);
        let (l0, e0, s0) = run(&l, None, 100.0, 100.0);
        let big = Front { wetted_m2_m3: 1.0e30, speed_m_yr: 1.0 };
        let (l1, e1, s1) = run(&l, Some(big), 100.0, 100.0);
        assert_eq!(format!("{e0:?}"), format!("{e1:?}"));
        assert_eq!(format!("{l0:?}"), format!("{l1:?}"));
        assert_eq!(s0, s1);
        // and a zero surface or speed is a closed rock (nothing weathers), not an error
        let (l2, e2, _) = run(&l, Some(Front { wetted_m2_m3: 0.0, speed_m_yr: 1.0e-7 }), 100.0, 100.0);
        assert_eq!(e2.glass_si, 0);
        assert_eq!(l2.phases, l.phases, "a rock with no wetted surface keeps every phase");
    }

    #[test]
    fn a_step_takes_at_most_the_front_s_share_of_each_primary_phase_and_of_the_glass_and_the_book_is_exact() {
        let l = lava(10.0, Origin::Erupted);
        let years = 100.0;
        let f = tight();
        let share = f.share(years);
        let (after, ex, sol) = run(&l, Some(f), years, years);
        assert_eq!(ex.steps, 1, "one step, so the cap is on what the layer held at the start");
        // the book: layer + unspent + out = layer + reservoir before
        let mut b0 = Book::of(std::slice::from_ref(&l)).unwrap();
        for i in 0..N_EL {
            b0.el[i] += sol[i] as i128;
        }
        let mut b1 = Book::of(std::slice::from_ref(&after)).unwrap();
        for i in 0..N_EL {
            b1.el[i] += ex.unspent[i] as i128 + ex.out[i] as i128;
        }
        assert!(b1.same(&b0).is_ok(), "the book is not exact under a front");
        assert_eq!(ex.charge(), 0);
        let mut bound = 0;
        for &(p, n0) in &l.phases {
            let gone = n0 - after.mol_of(p);
            let cap = n0 as f64 * share;
            println!("{:<14} held {:>12}  cap {:>12.1}  gone {:>10}  ({:.3} of the cap)", format!("{p:?}"), n0, cap, gone, gone as f64 / cap);
            if matches!(p, Phase::Calcite | Phase::Aragonite | Phase::Dolomite | Phase::Kaolinite) {
                continue;
            }
            assert!(gone as f64 <= cap + 1e-6 * cap.max(1.0), "{p:?} lost {gone} of a cap {cap}");
            if gone as f64 > 0.5 * cap {
                bound += 1;
            }
        }
        let g0 = l.glass.as_ref().unwrap().el[El::Si as usize];
        let gcap = g0 as f64 * share;
        println!("glass Si held {g0}  cap {gcap:.1}  gone {}  ({:.3} of the cap); share per step {share:.3e}", ex.glass_si, ex.glass_si as f64 / gcap);
        assert!(ex.glass_si as f64 <= gcap + 1e-6 * gcap.max(1.0), "the glass lost {} of a cap {gcap}", ex.glass_si);
        // (printed, not asserted: the laboratory rates are far above the front, so the front is what binds)
        println!("{bound} primary phases went at more than half their cap; without a front the same step takes {:.3e} of the glass", run(&l, None, years, years).1.glass_si as f64 / g0 as f64);
    }

    #[test]
    fn only_igneous_and_metamorphic_layers_are_coherent_rock_and_the_carbonates_and_kaolinite_are_not_capped() {
        use Origin::*;
        let all = [Erupted, Quenched, Intruded, Clastic, Precipitated, Evaporated, Biogenic, Altered, Metamorphosed, Residual];
        let f = Some(tight());
        for o in all {
            assert_eq!(front_applies(o), matches!(o, Erupted | Intruded | Metamorphosed), "{o:?}");
            let l = lava(10.0, o);
            let (la, ea, _) = run(&l, None, 100.0, 100.0);
            let (lb, eb, _) = run(&l, f, 100.0, 100.0);
            let same = format!("{ea:?}") == format!("{eb:?}") && format!("{la:?}") == format!("{lb:?}");
            println!("{o:?}: front {} the layer", if same { "leaves" } else { "caps" });
            assert_eq!(same, !front_applies(o), "{o:?}");
        }
        // a coherent layer of calcite and kaolinite only: nothing for the front to cap
        let mut l = Layer::new(Origin::Metamorphosed, 0).with_texture(300, 10);
        l.add(Phase::Calcite, 2_000_000).unwrap();
        l.add(Phase::Kaolinite, 500_000).unwrap();
        let (la, ea, _) = run(&l, None, 100.0, 20.0);
        let (lb, eb, _) = run(&l, f, 100.0, 20.0);
        assert_eq!(format!("{ea:?}"), format!("{eb:?}"));
        assert_eq!(format!("{la:?}"), format!("{lb:?}"));
        assert!(ea.co2_consumed > 0 || la.mol_of(Phase::Calcite) < 2_000_000, "the calcite dissolved");
    }

    #[test]
    fn a_tighter_cap_never_gives_more_solute() {
        let l = lava(10.0, Origin::Erupted);
        let v = front_speed_m_yr(285.15);
        let mut last: Option<(f64, f64, f64)> = None;
        println!("{:>10} {:>14} {:>14} {:>12}", "S m2/m3", "cations eq", "glass Si", "pH last");
        for s in [0.1, 0.5, 1.15, 2.3, 4.6, 9.2, 27.6, 100.0, 1.0e3, 1.0e30] {
            let (_, ex, _) = run(&l, Some(Front { wetted_m2_m3: s, speed_m_yr: v }), 200.0, 50.0);
            let cat = ex.cation_eq();
            println!("{s:>10.3e} {:>14.5e} {:>14} {:>12.3}", cat, ex.glass_si, ex.ph_last);
            if let Some((_, pc, pg)) = last {
                assert!(cat >= pc * (1.0 - 1e-9), "S = {s}: cations {cat} against the tighter cap's {pc}");
                assert!(ex.glass_si as f64 >= pg - 1.0, "S = {s}: glass {} against the tighter cap's {pg}", ex.glass_si);
            }
            last = Some((s, cat, ex.glass_si as f64));
        }
        let (_, e_none, _) = run(&l, None, 200.0, 50.0);
        println!("{:>10} {:>14.5e} {:>14} {:>12.3}", "no front", e_none.cation_eq(), e_none.glass_si, e_none.ph_last);
        assert!(e_none.cation_eq() >= last.unwrap().1 * (1.0 - 1e-9));
    }

    #[test]
    fn a_front_with_a_negative_or_unreadable_surface_or_speed_is_refused() {
        let l = lava(10.0, Origin::Erupted);
        let set = setting(12.0, 1.6, LOG_P_AIR, 100.0);
        for f in [
            Front { wetted_m2_m3: -1.0, speed_m_yr: 1e-7 },
            Front { wetted_m2_m3: 4.6, speed_m_yr: -1e-7 },
            Front { wetted_m2_m3: f64::NAN, speed_m_yr: 1e-7 },
            Front { wetted_m2_m3: 4.6, speed_m_yr: f64::INFINITY },
        ] {
            let mut col = vec![l.clone()];
            let ex = weather_column_with(&mut col, feed(&set, 100.0), &set, 100.0, &model(Some(f)));
            assert!(matches!(ex.refused, Some(WeatherError::Setting(_))), "{f:?}");
            assert_eq!(col[0], l, "a refused front changes nothing");
        }
    }
}

// ---------------------------------------------------------------------------
// THE QUANTUM CARRIES (`ColumnModel::hold`): the export ledger the column keeps back from what the sinks still owe the water
// ---------------------------------------------------------------------------

#[test]
fn hold_keeps_the_export_neutral_and_never_asks_the_reservoir_for_what_it_does_not_hold() {
    // a deterministic stream of ledgers (the species the step's reactions left, whole moles, charge-neutral through HCO3-) and targets
    let mut seed = 0x9e3779b97f4a7c15u64;
    let mut next = |m: u64| -> i64 {
        seed ^= seed << 13;
        seed ^= seed >> 7;
        seed ^= seed << 17;
        (seed % m) as i64
    };
    let z = |q: Aq| q.charge() as i128;
    let mut held = [0i64; N_AQ];
    for _ in 0..2000 {
        let mut ledger = [0i128; N_AQ];
        for q in [Aq::Na, Aq::K, Aq::Mg, Aq::Ca, Aq::Mn2, Aq::H4SiO4] {
            ledger[q as usize] = next(600) as i128 - 40;
        }
        let cations: i128 = [Aq::Na, Aq::K, Aq::Mg, Aq::Ca, Aq::Mn2].iter().map(|&q| z(q) * ledger[q as usize]).sum();
        ledger[Aq::HCO3 as usize] = cations.max(0) + next(50) as i128;
        let before = ledger;
        let held_before = held;
        let mut target = [0i64; N_AQ];
        for q in [Aq::Na, Aq::K, Aq::Mg, Aq::Ca, Aq::Mn2, Aq::H4SiO4] {
            target[q as usize] = next(300);
        }
        target[Aq::HCO3 as usize] = [Aq::Na, Aq::K, Aq::Mg, Aq::Ca, Aq::Mn2].iter().map(|&q| z(q) as i64 * target[q as usize]).sum();
        hold_adjust(&mut ledger, &mut held, &target);
        for q in [Aq::Na, Aq::K, Aq::Mg, Aq::Ca, Aq::Mn2, Aq::H4SiO4, Aq::HCO3] {
            let i = q as usize;
            // what is kept never goes below nothing or above what the reservoir held plus what the step left of it, and the book of the species is exact:
            // exported + kept after = exported + kept before
            assert!(held[i] >= 0, "{q:?} held {}", held[i]);
            assert!(held[i] as i128 <= (held_before[i] as i128 + before[i]).max(0), "{q:?} holds more than there is");
            assert_eq!(ledger[i] + held[i] as i128, before[i] + held_before[i] as i128, "{q:?}: what was kept and what leaves are not what was there");
            if before[i] + held_before[i] as i128 >= 0 {
                assert!(ledger[i] >= 0, "{q:?}: a negative export");
            }
        }
        // the kept ions are neutral in themselves (the bicarbonate that goes with them is held with them)
        let kept: i128 = [Aq::Na, Aq::K, Aq::Mg, Aq::Ca, Aq::Mn2].iter().map(|&q| z(q) * held[q as usize] as i128).sum::<i128>() - held[Aq::HCO3 as usize] as i128;
        assert_eq!(kept, 0, "the kept ions are not neutral");
    }
}

#[test]
fn hold_off_leaves_no_trace_in_a_column_without_sinks() {
    // a column with the sinks off has no carried remainder to hold: `hold` changes nothing, bit for bit
    let layer = |_: ()| {
        let mut l = Layer::new(Origin::Erupted, 0).with_texture(100, 10);
        l.add(Phase::Albite, 3_000_000).unwrap();
        l.add(Phase::Anorthite, 1_000_000).unwrap();
        l.add(Phase::Forsterite, 2_000_000).unwrap();
        l
    };
    let set = Setting { t_k: 285.0, runoff_m_per_yr: 1.0, p_co2_atm: 4.5e-4, area_m2: 100.0, dt_years: 5.0 };
    let m_off = ColumnModel { soil_zone_m: None, sinks: false, glass: false, front: None, converge: false, hold: false, gas: None, pool_debt: false, anoxic: false };
    let m_on = ColumnModel { hold: true, ..m_off };
    let run = |m: &ColumnModel| {
        let mut ls = vec![layer(())];
        let ex = weather_column_with(&mut ls, feed(&set, 50.0), &set, 50.0, m);
        (format!("{:?}", ex), ls)
    };
    let (a, la) = run(&m_off);
    let (b, lb) = run(&m_on);
    assert_eq!(a, b);
    assert_eq!(la, lb);
}

// ---------------------------------------------------------------------------
// THE AIR WITHOUT OXYGEN (`ColumnModel::anoxic`)
// ---------------------------------------------------------------------------

/// The O2 a run took from the reservoir (rain water and air): what it drew, element by element (`solution` less what is left of it), is a H2O + b CO2
/// + c O2, so c = (O - H / 2 - 2 C) / 2 (the realm books the land's weathering this way).
fn o2_drawn(sol: &[i64; N_EL], ex: &Export) -> i128 {
    let d = |e: El| sol[e as usize] as i128 - ex.unspent[e as usize] as i128;
    let twice = d(El::O) * 2 - d(El::H) - 4 * d(El::C);
    assert_eq!(twice % 4, 0, "the reservoir gave O2 in whole moles");
    twice / 4
}

/// Every anoxic route and sink balances in elements and charge, takes and gives no O2, and leaves the phase's ferrous iron in the water (`route_bundle`):
/// fayalite, ferrosilite, hedenbergite all of theirs, annite all three (its Al held as kaolinite), magnetite the one of its three that is ferrous.
#[test]
fn the_anoxic_routes_and_sinks_balance_and_take_no_o2() {
    for (p, fe_per) in [(Phase::Fayalite, 2), (Phase::Ferrosilite, 2), (Phase::Hedenbergite, 1), (Phase::Annite, 3), (Phase::Magnetite, 1)] {
        let (n, aq) = route_stoich_anoxic(p).unwrap();
        assert_eq!(aq[Aq::O2aq as usize], 0, "{}: O2", name(p));
        assert_eq!(aq[Aq::Fe2 as usize], fe_per * n, "{}: Fe++ per {n} of the phase", name(p));
        assert_eq!(aq[Aq::Fe3 as usize], 0, "{}: Fe+++", name(p));
        assert_eq!(aq[Aq::Al3 as usize], 0, "{}: Al+++ (held as kaolinite)", name(p));
        let charge: i64 = Aq::ALL.iter().map(|&a| a.charge() as i64 * aq[a as usize]).sum();
        assert_eq!(charge, 0, "{}: charge", name(p));
        // with O2 the same phase's route took O2 (or none, for the ones that have no iron to oxidise)
        let (_, aq_ox) = route_stoich(p).unwrap();
        println!("{}: anoxic per {n}: Fe++ {} | oxic O2 {}", name(p), aq[Aq::Fe2 as usize], aq_ox[Aq::O2aq as usize]);
    }
    for p in [Phase::Smectite, Phase::Siderite] {
        let (n, aq) = sink_stoich_anoxic(p).unwrap();
        assert_eq!(aq[Aq::O2aq as usize], 0, "{} sink: O2", name(p));
        let charge: i64 = Aq::ALL.iter().map(|&a| a.charge() as i64 * aq[a as usize]).sum();
        assert_eq!(charge, 0, "{} sink: charge", name(p));
        println!("{} sink, anoxic, per {n}: Fe++ {}", name(p), aq[Aq::Fe2 as usize]);
    }
    // the oxic smectite bundle passes 4 O2 per 2 units through the water (the backward oxidation); the anoxic one takes its Fe++ from the water
    assert_eq!(sink_stoich(Phase::Smectite).unwrap().1[Aq::Fe2 as usize], 0);
    assert_eq!(sink_stoich_anoxic(Phase::Smectite).unwrap().1[Aq::Fe2 as usize], -16);
    // the siderite sink does not act with O2 (the oxic table has it, the water never holds the Fe++ it needs)
    assert_eq!(sink_stoich(Phase::Siderite).unwrap().1[Aq::Fe2 as usize], -1);
}

/// The deep Kilauea column (12 layers of the olivine basalt, the top one 30 % glass) with and without O2 in the air: both books exact and the charge
/// zero; with O2 the reservoir gives O2 (the Fe++ to goethite), without it none, the ferrous iron leaves in the water as Fe++ or stays as siderite,
/// and the goethite made is only magnetite's ferric iron (and the glass's).
#[test]
fn the_air_without_oxygen_keeps_the_deep_columns_book_and_takes_no_o2() {
    for (log_p, runoff) in [(LOG_P_SOIL_1PCT, 0.4), (LOG_P_AIR, 1.6), (-1.0, 0.4)] {
        let mut row = Vec::new();
        for anoxic in [false, true] {
            let mut ls: Vec<Layer> = (0..12).map(|k| if k == 0 { glassy(0.3, THICK_M) } else { kilauea(true) }).collect();
            let set = setting(16.0, runoff, log_p, 20.0);
            let years = 200.0;
            let sol = feed(&set, years);
            let before = book_all(&ls, &sol, None);
            let mag0: i64 = ls.iter().map(|l| l.mol_of(Phase::Magnetite)).sum();
            let model = ColumnModel { anoxic, ..ColumnModel::DEEP };
            let ex = weather_column_with(&mut ls, sol, &set, years, &model);
            assert!(ex.refused.is_none() && ex.stop.is_none(), "{:?} {:?}", ex.refused, ex.stop);
            assert_eq!(before, book_all(&ls, &ex.unspent, Some(&ex.out)), "the book moved (anoxic {anoxic})");
            assert_eq!(ex.charge(), 0);
            let o2 = o2_drawn(&sol, &ex);
            let goe: i64 = ls.iter().map(|l| l.mol_of(Phase::Goethite)).sum();
            let sid: i64 = ls.iter().map(|l| l.mol_of(Phase::Siderite)).sum();
            let mag: i64 = ls.iter().map(|l| l.mol_of(Phase::Magnetite)).sum();
            let made = |p: Phase| ex.sunk.iter().find(|x| x.0 == p).map_or(0, |x| x.1);
            println!(
                "10^{log_p} atm, {runoff} m/yr, anoxic {anoxic}: O2 drawn {o2} mol, Fe out {} mol, goethite {goe}, siderite {sid} (sunk {}), smectite sunk {}, magnetite {mag0} -> {mag}, pH mean {:.2}, CO2 consumed {} mol; Fe water {:?}",
                ex.out[El::Fe as usize],
                made(Phase::Siderite),
                made(Phase::Smectite),
                ex.ph_mean,
                ex.co2_consumed,
                ex.fe_first
            );
            if anoxic {
                assert_eq!(o2, 0, "no O2 from an air that holds none");
                assert!(ex.fe_first.is_some());
                assert!(ex.sunk.iter().any(|x| x.0 == Phase::Siderite));
                assert_eq!(ls.iter().map(|l| l.mol_of(Phase::Hematite)).sum::<i64>(), 0, "no hematite without O2");
            } else {
                assert!(o2 > 0, "with O2 the ferrous iron's goethite takes it");
                assert!(ex.fe_first.is_none());
                assert!(!ex.sunk.iter().any(|x| x.0 == Phase::Siderite), "the oxic list is the five sinks it always was");
            }
            row.push((goe, ex.out[El::Fe as usize] as i128 + sid as i128));
        }
        // the anoxic column keeps less iron as goethite and sends (or keeps as siderite) what the oxic one oxidised
        assert!(row[1].0 < row[0].0, "goethite: anoxic {} against oxic {}", row[1].0, row[0].0);
        assert!(row[1].1 > 0);
    }
}

/// THE AIR WITHOUT OXYGEN, the diagnostic: the deep column of the test above (a glassy top over eleven 1 m Kilauea layers, 16 C, 10^-2 atm soil
/// CO2, 0.4 m/yr) weathered ANOXIC_YEARS (default 200) under both airs, layer by layer from the top: each layer's iron against what it held
/// (its Ti is never weathered, so this is Fe/Ti against the parent, tau_Fe + 1) and its iron by phase, to target/planet-cache/anoxic/column-<arm>.csv.
#[test]
#[ignore]
fn anoxic_column_profile_dump() {
    use std::fmt::Write as _;
    let years: f64 = std::env::var("ANOXIC_YEARS").ok().and_then(|v| v.parse().ok()).unwrap_or(200.0);
    let fe = El::Fe as usize;
    let fe_of = |p: Phase| crate::world::chem::phase::formula(p).iter().filter(|x| x.0 == El::Fe).map(|x| x.1 as i64).sum::<i64>();
    const PH: [Phase; 9] =
        [Phase::Fayalite, Phase::Ferrosilite, Phase::Hedenbergite, Phase::Annite, Phase::Magnetite, Phase::Goethite, Phase::Siderite, Phase::Smectite, Phase::Greenalite];
    // ANOXIC_OUT: the directory (v1's by default); ANOXIC_DT: the step, years (20 by default); ANOXIC_ARMS: on, off or both
    let dir = std::env::var("ANOXIC_OUT").unwrap_or_else(|_| "target/planet-cache/anoxic".to_string());
    let dt: f64 = std::env::var("ANOXIC_DT").ok().and_then(|v| v.parse().ok()).unwrap_or(20.0);
    let arms: Vec<bool> = match std::env::var("ANOXIC_ARMS").as_deref() {
        Ok("on") => vec![true],
        Ok("off") => vec![false],
        _ => vec![false, true],
    };
    let _ = std::fs::create_dir_all(&dir);
    for anoxic in arms {
        let mut ls: Vec<Layer> = (0..12).map(|k| if k == 0 { glassy(0.3, THICK_M) } else { kilauea(true) }).collect();
        let fe0: Vec<i128> = ls.iter().map(|l| l.elements_wide().expect("a layer")[fe]).collect();
        let set = setting(16.0, 0.4, LOG_P_SOIL_1PCT, dt);
        let sol = feed(&set, years);
        let t0 = std::time::Instant::now();
        let ex = weather_column_with(&mut ls, sol, &set, years, &ColumnModel { anoxic, ..ColumnModel::DEEP });
        println!("[column] {years} y at dt {dt}: {:.1} s, {} steps", t0.elapsed().as_secs_f64(), ex.steps);
        assert!(ex.refused.is_none() && ex.stop.is_none());
        let mut s = String::from("layer,top_m,fe_ratio,glass_fe,ferrous_silicates");
        for p in PH {
            let _ = write!(s, ",{}", crate::world::chem::phase::name(p));
        }
        s.push_str(",kaolinite,calcite\n");
        for (k, l) in ls.iter().enumerate() {
            let f = l.elements_wide().expect("a layer")[fe];
            let sil: i64 = PH[..4].iter().map(|&p| l.mol_of(p) * fe_of(p)).sum();
            let _ = write!(s, "{k},{:.1},{:.4},{},{sil}", k as f64 * THICK_M, f as f64 / fe0[k] as f64, l.glass.as_ref().map_or(0, |g| g.el[fe]));
            for p in PH {
                let _ = write!(s, ",{}", l.mol_of(p) * fe_of(p));
            }
            let _ = writeln!(s, ",{},{}", l.mol_of(Phase::Kaolinite), l.mol_of(Phase::Calcite));
        }
        let arm = if anoxic { "on" } else { "off" };
        std::fs::write(format!("{dir}/column-{arm}-{years}y-dt{dt}.csv"), &s).expect("write");
        println!("[column {arm} {years} y] Fe out {} mol, CO2 {} mol, O2 drawn {}\n{s}", ex.out[fe], ex.co2_consumed, o2_drawn(&sol, &ex));
    }
}

/// THE FE(II) SILICATES (ANOXIC v2), the thermodynamics: a soil water at siderite's saturation under a soil air of pCO2 and at its own silicic acid
/// holds a(Fe++) = Ksp a(H+)^2 / (K_H K1 K2 pCO2); at greenalite's, a(Fe++)^3 = K a(H+)^6 / a(H4SiO4)^2. Both go as a(H+)^2, so which holds the
/// iron lower (the stable one) is set by pCO2 and a(H4SiO4) alone: siderite takes over above
/// log pCO2* = log Ksp - log(K_H K1 K2) - (log K - 2 log a(H4SiO4)) / 3.
/// Rye, Kuo & Holland 1995 read the absence of siderite in the Mt Roe paleosol as pCO2 < 10^-1.4 atm; Rye & Holland 2000 (Am. J. Sci.) put the
/// Fe(II) sheet silicate's uptake as needing pCO2 <= 2e-2 atm (`anoxic2-fe-silicates.md` s.6). The box's crossover, at a soil water at
/// amorphous silica's saturation (the silica-richest a soil water gets, its opal sink), at 25 C: 10^-1.79 atm with LLNL's greenalite, inside both.
/// At quartz saturation the crossover falls below 10^-2.6 (siderite at a 1 % soil air), and with minnesotaite (more stable, but a metamorphic
/// product: Tosca & Tutolo 2023, "a demonstrably secondary mineral") it rises to 10^-0.7.
#[test]
fn the_soils_ferrous_phase_turns_from_greenalite_to_siderite_at_rye_and_hollands_co2() {
    let t = 298.15;
    let lkkk = log_k_henry(t) - pk1(t) - pk2(t);
    let crossover = |lk_sheet: f64, n_si: f64, la_si: f64| log_ksp_siderite(t) - lkkk - (lk_sheet - n_si * la_si) / 3.0;
    let (la_am, la_qz) = (log_k_sio2_am(t), analytic(t, &LLNL_QUARTZ));
    let rows = [
        ("greenalite (LLNL)", log_k_greenalite(t), 2.0),
        ("greenalite precursor (Sevgen 2025)", log_k_greenalite_precursor(t), 2.0),
        ("minnesotaite (LLNL)", log_k_minnesotaite(t), 4.0),
    ];
    for (nm, lk, n) in rows {
        println!("{nm:36} log K {lk:7.3}: siderite above log pCO2 {:6.2} (amorphous silica, log a {la_am:.2}), {:6.2} (quartz, {la_qz:.2})", crossover(lk, n, la_am), crossover(lk, n, la_qz));
    }
    let g_am = crossover(log_k_greenalite(t), 2.0, la_am);
    // at a 1 % soil air (Rye's Mt Roe case) greenalite holds the iron where the water is at amorphous silica; siderite takes over below Rye's bound
    assert!(g_am > LOG_P_SOIL_1PCT, "greenalite at 1e-2 atm: crossover 10^{g_am:.2}");
    assert!(g_am < -1.4, "siderite takes over below Rye et al.'s 10^-1.4: 10^{g_am:.2}");
    // the crossover rises with silica (2/3 a decade per decade) and is the same at every pH (checked by the formula's two waters below)
    assert!(crossover(log_k_greenalite(t), 2.0, la_qz) < LOG_P_SOIL_1PCT);
    for ph in [6.0, 8.0, 10.0] {
        let la_h = -ph;
        let la_fe_sid = log_ksp_siderite(t) + 2.0 * la_h - lkkk - g_am;
        let la_fe_gre = (log_k_greenalite(t) + 6.0 * la_h - 2.0 * la_am) / 3.0;
        assert!((la_fe_sid - la_fe_gre).abs() < 1e-9, "pH {ph}: {la_fe_sid} vs {la_fe_gre}");
    }
}

/// THE FE(II) SILICATES, the column: the deep Kilauea column under an air without O2 at soil airs from the open air's to 10 %, which ferrous
/// phase its layers keep (the greenalite and siderite sinks, each at its saturation in the layer's own water) and the bottom water's saturations.
/// Books exact, no O2, both sinks balanced; printed for the report.
#[test]
fn the_anoxic_column_keeps_its_iron_as_the_waters_own_saturation_says() {
    for log_p in [LOG_P_AIR, LOG_P_SOIL_1PCT, -1.4, -1.0] {
        let mut ls: Vec<Layer> = (0..12).map(|k| if k == 0 { glassy(0.3, THICK_M) } else { kilauea(true) }).collect();
        let set = setting(16.0, 0.4, log_p, 20.0);
        let years = 200.0;
        let sol = feed(&set, years);
        let before = book_all(&ls, &sol, None);
        let ex = weather_column_with(&mut ls, sol, &set, years, &ColumnModel { anoxic: true, ..ColumnModel::DEEP });
        assert!(ex.refused.is_none() && ex.stop.is_none(), "{:?} {:?}", ex.refused, ex.stop);
        assert_eq!(before, book_all(&ls, &ex.unspent, Some(&ex.out)));
        assert_eq!(ex.charge(), 0);
        assert_eq!(o2_drawn(&sol, &ex), 0);
        let made = |p: Phase| ex.sunk.iter().find(|x| x.0 == p).map_or(0, |x| x.1);
        let per_layer: Vec<(i64, i64)> = ls.iter().map(|l| (l.mol_of(Phase::Siderite), l.mol_of(Phase::Greenalite))).collect();
        println!(
            "10^{log_p} atm: siderite {} mol, greenalite {} mol (Fe {}), Fe out {}, pH mean {:.2}; layers (sid, gre) {:?}; bottom water {:?}",
            made(Phase::Siderite),
            made(Phase::Greenalite),
            3 * made(Phase::Greenalite),
            ex.out[El::Fe as usize],
            ex.ph_mean,
            per_layer,
            ex.fe_first
        );
        // greenalite forms at every soil air; at the open air's CO2 it holds all the ferrous iron the closed layers below the top keep
        assert!(made(Phase::Greenalite) > 0, "10^{log_p}: greenalite");
        if log_p == LOG_P_AIR {
            assert!(per_layer[1..].iter().all(|&(sid, gre)| sid == 0 && gre > 0), "10^{log_p}: {per_layer:?}");
        }
    }
}

/// THE FE(II) SILICATES: the greenalite sink's bundle balances in elements and charge, takes no O2 and takes three Fe++ and two H4SiO4 per unit.
#[test]
fn the_greenalite_sink_balances_and_takes_no_o2() {
    let (n, aq) = sink_stoich_anoxic(Phase::Greenalite).unwrap();
    assert_eq!(aq[Aq::O2aq as usize], 0);
    assert_eq!(aq[Aq::Fe2 as usize], -3 * n);
    assert_eq!(aq[Aq::H4SiO4 as usize], -2 * n);
    let charge: i64 = Aq::ALL.iter().map(|&a| a.charge() as i64 * aq[a as usize]).sum();
    assert_eq!(charge, 0);
    // the oxic table carries it too (its sink never acts there: `sinks_on`)
    assert_eq!(sink_stoich(Phase::Greenalite).unwrap().1[Aq::Fe2 as usize], -3 * n);
}

/// THE AIR WITHOUT OXYGEN's LLNL entries, pinned as `the_llnl_constants_reproduce_their_printed_log_k_and_enthalpy` pins the others: each
/// `-analytic` against its printed log_k at 25 C and its van't Hoff slope against its printed -delta_H (`phreeqc3_master_llnl.dat`, the lines
/// the constants cite), with that test's bounds for minerals (0.35) and aqueous species (0.05).
#[test]
fn the_ferrous_llnl_constants_reproduce_their_printed_log_k_and_enthalpy() {
    const R: f64 = 8.314462618e-3;
    let t = 298.15;
    let rows: [(&str, &[f64; 6], f64, f64, f64); 10] = [
        ("Fayalite", &LLNL_FAYALITE, 19.1113, -152.256, 0.35),
        ("Ferrosilite", &LLNL_FERROSILITE, 7.4471, -60.6011, 0.35),
        ("Hedenbergite", &LLNL_HEDENBERGITE, 19.606, -124.507, 0.35),
        ("Annite", &LLNL_ANNITE, 29.4693, -259.964, 0.35),
        ("Siderite", &LLNL_SIDERITE, -0.192, -32.5306, 0.35),
        ("CO3-2", &LLNL_HCO3_CO3, -10.3288, 14.6984, 0.05),
        ("Greenalite", &LLNL_GREENALITE, 22.6701, -165.297, 0.35),
        ("Minnesotaite", &LLNL_MINNESOTAITE, 13.9805, -105.211, 0.35),
        ("Magnetite", &LLNL_MAGNETITE, 10.4724, -216.597, 0.35),
        ("Goethite", &LLNL_GOETHITE, 0.5345, -61.9291, 0.35),
    ];
    for (nm, a, lk, dh, bound) in rows {
        let an = analytic(t, a);
        let dh_an = (analytic(t + 0.5, a) - analytic(t - 0.5, a)) * LN10 * R * t * t;
        println!("{nm:12} {an:9.4} {lk:9.4} {:7.4} | {dh_an:9.2} {dh:9.2}", an - lk);
        assert!((an - lk).abs() <= bound, "{nm}: analytic {an} vs log_k {lk}");
        assert!((dh_an - dh).abs() <= 5.0, "{nm}: dH {dh_an} vs {dh}");
    }
    // the magnetite route's own: magnetite less twice goethite, at every temperature the box runs
    for tk in [273.15, 298.15, 323.15, 373.15] {
        let d = analytic(tk, &LLNL_MAGNETITE_TO_GOETHITE) - (analytic(tk, &LLNL_MAGNETITE) - 2.0 * analytic(tk, &LLNL_GOETHITE));
        assert!(d.abs() < 1e-9, "{tk} K: {d}");
    }
    // siderite's solubility product, the sink's: the two fits summed (-10.57 at 25 C), within the fits' own residuals of the printed -10.52
    assert_eq!(log_ksp_siderite(t), analytic(t, &LLNL_SIDERITE) + analytic(t, &LLNL_HCO3_CO3));
    assert!((log_ksp_siderite(t) - (-0.192 - 10.3288)).abs() < 0.1, "{}", log_ksp_siderite(t));
}

/// ANOXIC v3, THE TOP LAYER (diagnostic; ANOXIC_YEARS total, ANOXIC_CHUNK years per call, ANOXIC_DT the step): the Kilauea column of
/// `anoxic_column_profile_dump` at a 1 % soil air, run in chunks; after each, every layer's water (the chunk's first step, `Export::profile`):
/// its H4SiO4 against amorphous silica's and quartz's saturation and against the silica the water needs for greenalite to hold its iron
/// below siderite at this soil air (from the crossover of `the_soils_ferrous_phase_turns_from_greenalite_to_siderite_at_rye_and_hollands_co2`:
/// log a(H4SiO4)* = (log K_gre - 3 (log Ksp - log K_H K1 K2 - log pCO2)) / 2), and the siderite and greenalite the layer holds.
#[test]
#[ignore]
fn anoxic3_top_layer_silica_diagnostic() {
    use std::fmt::Write as _;
    let years: f64 = std::env::var("ANOXIC_YEARS").ok().and_then(|v| v.parse().ok()).unwrap_or(20000.0);
    let chunk: f64 = std::env::var("ANOXIC_CHUNK").ok().and_then(|v| v.parse().ok()).unwrap_or(1000.0);
    let dt: f64 = std::env::var("ANOXIC_DT").ok().and_then(|v| v.parse().ok()).unwrap_or(200.0);
    let dir = std::env::var("ANOXIC_OUT").unwrap_or_else(|_| "target/planet-cache/anoxic3/out".to_string());
    let _ = std::fs::create_dir_all(&dir);
    let set = setting(16.0, 0.4, LOG_P_SOIL_1PCT, dt);
    let t = 273.15 + 16.0;
    let lkkk = log_k_henry(t) - pk1(t) - pk2(t);
    let la_star = (log_k_greenalite(t) - 3.0 * (log_ksp_siderite(t) - lkkk - LOG_P_SOIL_1PCT)) / 2.0;
    let (la_am, la_qz) = (log_k_sio2_am(t), analytic(t, &LLNL_QUARTZ));
    println!("[top] 16 C, 1 % soil air: greenalite over siderite above log a(H4SiO4) {la_star:.3}; amorphous silica {la_am:.3}, quartz {la_qz:.3}");
    let mut ls: Vec<Layer> = (0..12).map(|k| if k == 0 { glassy(0.3, THICK_M) } else { kilauea(true) }).collect();
    let mut s = format!("# la_star {la_star:.4} la_am {la_am:.4} la_qz {la_qz:.4}\nyears,layer,closed,ph,si_mol_kg,log_si,residence_y,siderite,greenalite\n");
    let mut done = 0.0;
    while done < years - 1e-9 {
        let y = chunk.min(years - done);
        let sol = feed(&set, y);
        let ex = weather_column_with(&mut ls, sol, &set, y, &ColumnModel { anoxic: true, ..ColumnModel::DEEP });
        assert!(ex.refused.is_none() && ex.stop.is_none());
        done += y;
        for (k, p) in ex.profile.iter().enumerate().take(4) {
            let _ = writeln!(
                s,
                "{done},{k},{},{:.4},{:.4e},{:.3},{:.1},{},{}",
                p.closed,
                p.ph,
                p.si_mol_kg,
                p.si_mol_kg.max(1e-30).log10(),
                p.residence_years.unwrap_or(f64::NAN),
                ls[k].mol_of(Phase::Siderite),
                ls[k].mol_of(Phase::Greenalite)
            );
        }
    }
    std::fs::write(format!("{dir}/top-si-{years}y-c{chunk}-dt{dt}.csv"), &s).expect("write");
    println!("{s}");
}
