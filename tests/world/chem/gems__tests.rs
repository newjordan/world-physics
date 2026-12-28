use super::*;
use crate::world::chem::arc::{arc_parcel, ArcParcel, Wedge, DMM_HACKER, NICARAGUA_LOSS_80_100};
use crate::world::chem::crust::{differentiate_melt, handled_part, MeltPath};
use crate::world::chem::layer::Glass;
use crate::world::chem::oxide::Oxides;
use crate::world::chem::trace::{batch_melt_moles, crystals_of, Crystal};
use crate::world::chem::{mantle, primary, ridge};
use crate::world::cosmos::{Cosmos, Disc};

// Reference sources for the benchmarks below (source notes: trace-partitioning.md):
// - Boehnke et al. 2013 (Chem. Geol. 351:324), G2: Eq. 1 (Watson & Harrison as quoted) and Eq. 2; Table 3's run 15
//   (800 C, M 1.36, 155 ppm Zr measured) as the extract's own arithmetic check reads it;
// - Evensen 2001 (dissertation) 2.4 and 4.1: 400 ppmw BeO at 700 C (Evensen et al. 1999), F <= 0.05, 6 ppmw Be mean
//   of the cordierite-free granites, apical facies 69 (11-145);
// - Maneta et al. 2014 (500-3000 ppm Li) against Gardiner et al. 2024 (5000 ppm): 4.4, G4;
// - Maner 2017 (Wolf & London 1997 restated): tourmaline, G3; Dolejs & Baker abstracts: topaz, 4.3;
// - Zwaan et al. 2005: emerald, G5; McDonough & Sun 1995 (GERM rows): the Earth's primitive-mantle ppm.

fn rel(a: f64, b: f64) -> f64 {
    (a - b).abs() / b.abs().max(1e-300)
}

// ---------------------------------------------------------------------------
// The parents (the same two the trace tests and the crust tests run)
// ---------------------------------------------------------------------------

/// The mean of the 35 Kelley et al. 2010 Mariana primary melts, wt% (crust__tests.rs `kelley_mean`).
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

/// 1e12 g of the Earth's observed primary arc melt (Kelley's mean, 3.066 wt% water) over the DMM wedge.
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

/// McDonough & Sun 1995 primitive mantle (the GERM rows, germrd-c3-primitive-mantle-rows.txt), ppm by weight: the
/// Earth's source of the traces. JUDGMENT: the primitive mantle, not the (more depleted) wedge: the enrichments
/// below are those of a fertile source.
fn earth_source_ppm() -> Vec<(El, f64)> {
    vec![
        (El::Li, 1.6),
        (El::Be, 0.068),
        (El::B, 0.3),
        (El::F, 25.0),
        (El::Cl, 17.0),
        (El::Cr, 2625.0),
        (El::Co, 105.0),
        (El::Cu, 30.0),
        (El::Zn, 55.0),
        (El::Zr, 10.5),
        (El::Ag, 0.008),
        (El::Sn, 0.130),
        (El::Au, 0.001),
        (El::Pb, 0.150),
    ]
}

/// The arc melt's traces: batch melting of `source_ppm` with the residue `equilibrate` gives the source at the arc's P, T.
fn add_traces(ap: &mut ArcParcel, source_ppm: &[(El, f64)]) {
    let (p_gpa, t_c) = (ap.arc.p_gpa, ap.arc.t_melt_c);
    let eq = equilibrate(&handled_part(&ap.source), p_gpa * 10.0, t_c, &EqOpts::default()).expect("the source at the arc's P and T");
    let residue: Vec<(String, Crystal, f64)> = crystals_of(&eq, p_gpa * 10.0, t_c + 273.15);
    let melt_g = quench::glass_mass_g(&ap.melt);
    let (mol, _, _) = batch_melt_moles(source_ppm, ap.arc.f, &residue, p_gpa, t_c, melt_g);
    for e in 0..N_EL {
        ap.melt.el[e] += mol[e];
    }
}

fn seed22() -> (ArcParcel, MeltPath) {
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
    let b = &c.bodies[c.home.index];
    let mut ppm_src = mantle::silicate_trace_ppm(b);
    ppm_src.push((El::Cl, mantle::silicate_stock(b)[El::Cl as usize] as f64 / b.mantle().max(1) as f64 * 1.0e6));
    add_traces(&mut ap, &ppm_src);
    (ap, MeltPath::default().on_gravity(g_milli))
}

fn run22() -> &'static (Differentiation, MeltPath) {
    static C: std::sync::OnceLock<(Differentiation, MeltPath)> = std::sync::OnceLock::new();
    C.get_or_init(|| {
        let (ap, path) = seed22();
        (differentiate_melt(&ap, &path).expect("seed 22 differentiates"), path)
    })
}

fn run_earth() -> &'static (Differentiation, MeltPath) {
    static C: std::sync::OnceLock<(Differentiation, MeltPath)> = std::sync::OnceLock::new();
    C.get_or_init(|| {
        let mut ap = earth();
        add_traces(&mut ap, &earth_source_ppm());
        let path = MeltPath::default();
        (differentiate_melt(&ap, &path).expect("the Earth differentiates"), path)
    })
}

// ---------------------------------------------------------------------------
// The tests' melts
// ---------------------------------------------------------------------------

/// A haplogranite, wt%: SiO2 75, Al2O3 14 (peraluminous, A/CNK 1.23), Na2O 3.5, K2O 4.5, CaO 0.4, H2O 2.0.
const GRANITE: [f64; 10] = [75.0, 0.05, 14.0, 0.1, 0.4, 0.05, 0.4, 3.5, 4.5, 2.0];

/// A rhyodacite inside Boehnke's calibration (SiO2 69 wt% anhydrous), wt%.
const RHYODACITE: [f64; 10] = [68.0, 0.4, 15.0, 0.5, 2.0, 0.6, 2.0, 3.5, 3.5, 2.0];

fn melt_with(w: [f64; 10], mol: &[i64; N_EL], mass_g: f64) -> GemMelt<'_> {
    GemMelt { oxide_wt: w, mass_g, mol, corundum_mol: 0 }
}

/// The moles of a melt of `mass_g` holding `ppm` of the elements.
fn moles_of(mass_g: f64, ppm: &[(El, f64)]) -> [i64; N_EL] {
    let mut m = [0i64; N_EL];
    for &(e, p) in ppm {
        m[e as usize] = libm::round(p * 1.0e-6 * mass_g / atomic_weight(e).unwrap()) as i64;
    }
    m
}

fn test_of(v: &[Saturation], g: Gem) -> &Saturation {
    v.iter().find(|s| s.gem == g).unwrap()
}

// ---------------------------------------------------------------------------
// Formulas
// ---------------------------------------------------------------------------

#[test]
fn the_gems_formulas_balance_in_charge() {
    // Charge by the usual oxidation states: Zr4+ Si4+ O2- ; Be2+ Fe2+ ; Al3+ B3+ ; Li+ Na+ H+ ; F- (stoichiometry, not a source).
    let q = |e: El| -> i64 {
        match e {
            El::Zr | El::Si => 4,
            El::Be | El::Fe => 2,
            El::Al | El::B => 3,
            El::Li | El::Na | El::H => 1,
            El::O => -2,
            El::F => -1,
            _ => unreachable!(),
        }
    };
    for g in GEMS {
        let net: i64 = g.formula().iter().map(|&(e, n)| n * q(e)).sum();
        assert_eq!(net, 0, "{}", g.name());
        assert!(g.key_per_formula() >= 1);
        println!("{:>10}: key {}, {} per formula, {:.3} g/mol", g.name(), g.key().sign(), g.key_per_formula(), g.molar_mass());
    }
    assert_eq!(Gem::Beryl.key_per_formula(), 3);
    assert_eq!(Gem::Tourmaline.key_per_formula(), 3);
    assert_eq!(Gem::Topaz.key_per_formula(), 2);
}

// ---------------------------------------------------------------------------
// Zircon: Boehnke et al. 2013
// ---------------------------------------------------------------------------

#[test]
fn zircon_saturation_reproduces_a_boehnke_worked_example() {
    // The extract's own check against Boehnke's Table 3, run 15: 800 C, M 1.36, 155 ppm Zr measured in the melt
    // pool. Eq. 2 predicts 500000 / exp(10108/1073.15 - 1.16 x 0.36 - 1.48).
    let (t_k, m) = (800.0 + 273.15, 1.36);
    let by_hand = 500_000.0 / libm::exp(10108.0 / t_k - 1.16 * (m - 1.0) - 1.48);
    let pred = zircon_saturation_zr_ppm(m, t_k);
    let wh = zircon_saturation_wh83_zr_ppm(m, t_k);
    println!("Boehnke Table 3 run 15 (800 C, M {m}): Eq. 2 predicts {pred:.1} ppm Zr, Watson & Harrison (Eq. 1) {wh:.1}, measured 155; ratio {:.2} (the paper's runs scatter by up to a factor 1.7-1.8)", pred / 155.0);
    assert!(rel(pred, by_hand) < 1e-12);
    assert!((pred - 271.0).abs() < 1.5, "{pred}");
    // The paper's own two checks (the extract): M 1.4 at 800 C is 284 ppm; M 1.0 is 178.
    assert!(rel(zircon_saturation_zr_ppm(1.4, t_k), 284.0) < 0.005);
    assert!(rel(zircon_saturation_zr_ppm(1.0, t_k), 178.0) < 0.005);
    // The inverse is the temperature of the same melt: a round trip.
    for (zr, mm) in [(100.0, 1.2), (216.0, 1.4), (500.0, 1.6)] {
        let tk = zircon_saturation_t_k(zr, mm);
        assert!(rel(zircon_saturation_zr_ppm(mm, tk), zr) < 1e-9);
    }
    // The old calibration at the same melt gives another temperature (Boehnke p. 332: the Bishop Tuff inclusions came out
    // 745 C by Watson & Harrison, 704 C by Eq. 2): the sign of that difference is checked here, not its size.
    let t_new = zircon_saturation_t_k(120.0, 1.3);
    let t_old = 12900.0 / (libm::log(500_000.0 / 120.0) + 0.85 * 0.3 + 3.80);
    println!("a melt of 120 ppm Zr, M 1.3: zircon saturation T {:.0} C (Eq. 2), {:.0} C (Watson & Harrison)", t_new - 273.15, t_old - 273.15);
    assert!(t_old > t_new);
}

/// Boehnke et al. 2013 (Chem. Geol. 351:324), Table 3 (p. 326), all 41 SIMS runs, read from the author copy at sims.ess.ucla.edu (the UCLA SIMS
/// lab's own page, `source notes: trace-partitioning.md` G2): (run, T C, P kbar, melt oxides [SiO2, TiO2, Al2O3, FeO, MgO, CaO, Na2O, K2O]
/// wt% as printed, hydrous basis with analytical totals of 88-96%, M as printed, [Zr] ppm, its 2 sigma). The paper's Eq. 2 is fitted on these
/// (and on Rubatto & Hermann's re-measured glasses); `b.d.` MgO is 0.
#[rustfmt::skip]
const BOEHNKE_TABLE_3: [(&str, f64, f64, [f64; 8], f64, f64, f64); 41] = [
    ("1", 930.0, 6.0, [54.2, 0.5, 16.9, 4.1, 2.0, 7.6, 2.3, 0.8], 1.90, 1442.0, 117.0),
    ("2", 930.0, 6.0, [56.2, 0.6, 16.8, 3.1, 1.6, 5.9, 3.3, 1.4], 1.79, 1339.0, 119.0),
    ("3", 930.0, 6.0, [57.4, 0.7, 16.8, 2.6, 1.2, 4.8, 3.7, 3.0], 1.83, 1405.0, 121.0),
    ("4", 930.0, 6.0, [58.8, 0.6, 17.1, 3.6, 1.4, 2.6, 1.5, 3.3], 1.01, 367.0, 47.0),
    ("5", 1020.0, 6.0, [56.5, 0.5, 16.8, 3.4, 2.4, 8.4, 2.5, 0.8], 2.09, 3178.0, 332.0),
    ("6", 1020.0, 6.0, [58.2, 0.7, 16.6, 2.6, 2.4, 6.8, 3.4, 1.5], 2.02, 2801.0, 285.0),
    ("7", 1020.0, 6.0, [58.4, 0.7, 16.1, 2.2, 1.5, 5.6, 3.7, 3.0], 2.05, 3452.0, 342.0),
    ("8", 1020.0, 6.0, [61.6, 0.8, 17.7, 2.8, 1.4, 2.8, 1.4, 3.6], 1.01, 864.0, 107.0),
    ("9", 930.0, 6.0, [66.6, 0.4, 13.6, 1.2, 0.6, 2.1, 3.5, 4.0], 1.52, 701.0, 97.0),
    ("10", 930.0, 6.0, [63.8, 0.4, 14.2, 1.6, 0.8, 3.0, 3.5, 3.6], 1.63, 852.0, 130.0),
    ("11", 930.0, 6.0, [58.9, 0.7, 15.8, 4.1, 1.4, 5.6, 2.2, 0.9], 1.50, 917.0, 139.0),
    ("12", 930.0, 6.0, [59.4, 0.7, 16.5, 3.2, 1.5, 4.7, 3.4, 1.8], 1.61, 995.0, 63.0),
    ("13", 930.0, 6.0, [59.4, 0.6, 17.2, 2.3, 0.8, 4.4, 3.6, 3.3], 1.70, 1183.0, 98.0),
    ("14", 930.0, 6.0, [64.2, 0.6, 17.8, 3.7, 1.6, 1.8, 1.6, 3.8], 0.88, 300.0, 75.0),
    ("15", 800.0, 1.7, [68.1, 0.1, 13.0, 1.1, 0.1, 1.2, 3.4, 4.2], 1.36, 155.0, 14.0),
    ("16", 800.0, 1.7, [68.1, 0.2, 13.0, 1.0, 0.1, 1.2, 3.6, 4.5], 1.44, 223.0, 59.0),
    ("20", 800.0, 1.7, [69.5, 0.2, 13.2, 1.4, 0.7, 1.5, 1.6, 4.2], 1.05, 226.0, 65.0),
    ("21", 800.0, 1.2, [66.6, 0.2, 13.7, 1.4, 0.0, 0.8, 4.6, 5.2], 1.61, 748.0, 53.0),
    ("22", 800.0, 1.2, [66.4, 0.2, 14.2, 1.2, 0.0, 1.4, 3.8, 4.8], 1.47, 452.0, 29.0),
    ("24", 800.0, 1.2, [68.5, 0.4, 13.3, 1.9, 0.8, 1.6, 1.7, 4.2], 1.10, 178.0, 24.0),
    ("25", 750.0, 2.1, [68.9, 0.1, 12.4, 0.9, 0.0, 1.0, 3.5, 4.4], 1.41, 206.0, 30.0),
    ("26", 750.0, 2.1, [69.0, 0.1, 12.6, 1.0, 0.0, 1.0, 3.0, 4.6], 1.32, 265.0, 50.0),
    ("ZSAT5A", 850.0, 10.0, [71.9, 0.1, 12.2, 0.7, 0.1, 0.2, 3.6, 3.5], 1.15, 277.0, 15.0),
    ("ZSAT7A", 925.0, 10.0, [71.7, 0.1, 12.1, 0.8, 0.1, 0.2, 4.1, 3.5], 1.24, 666.0, 35.0),
    ("ZSAT7B", 925.0, 10.0, [70.4, 0.2, 12.4, 1.3, 0.7, 1.3, 4.1, 3.3], 1.46, 742.0, 40.0),
    ("ZSAT7C", 925.0, 10.0, [68.3, 0.4, 13.2, 1.9, 0.9, 2.0, 4.2, 3.0], 1.55, 849.0, 56.0),
    ("ZSAT7D", 925.0, 10.0, [64.1, 0.4, 15.0, 3.0, 0.9, 3.3, 4.3, 2.3], 1.63, 1000.0, 69.0),
    ("ZSAT7E", 925.0, 10.0, [65.3, 0.5, 15.7, 2.9, 0.8, 3.2, 3.4, 2.7], 1.42, 755.0, 52.0),
    ("ZSAT9A", 930.0, 24.0, [68.3, 0.8, 15.2, 0.8, 0.1, 0.3, 4.9, 4.6], 1.34, 968.0, 92.0),
    ("ZSAT9B", 930.0, 24.0, [67.9, 0.5, 15.0, 0.7, 0.3, 1.0, 4.6, 4.5], 1.43, 1084.0, 82.0),
    ("ZSAT9C", 930.0, 24.0, [68.1, 0.3, 14.6, 0.7, 0.3, 1.1, 4.6, 4.0], 1.42, 842.0, 69.0),
    ("ZSAT9D", 930.0, 24.0, [66.7, 0.3, 15.6, 0.7, 0.3, 2.0, 5.0, 2.4], 1.39, 749.0, 61.0),
    ("ZSAT9E", 930.0, 24.0, [68.0, 0.3, 15.3, 0.7, 0.2, 1.3, 3.8, 4.8], 1.35, 933.0, 76.0),
    ("ZSAT10A", 1000.0, 25.0, [70.4, 0.1, 13.9, 0.9, 0.2, 0.3, 5.0, 4.3], 1.42, 1396.0, 112.0),
    ("ZSAT10B", 1000.0, 25.0, [69.3, 0.2, 14.6, 0.3, 0.9, 1.0, 4.9, 4.3], 1.49, 1060.0, 84.0),
    ("ZSAT10C", 1000.0, 25.0, [69.1, 0.4, 14.7, 0.9, 0.4, 1.4, 4.7, 3.7], 1.45, 1333.0, 104.0),
    ("ZSAT10D", 1000.0, 25.0, [65.9, 0.5, 15.8, 1.1, 0.4, 2.5, 5.1, 2.1], 1.49, 1358.0, 116.0),
    ("ZSAT10E", 1000.0, 25.0, [68.1, 0.4, 14.8, 0.9, 0.2, 1.7, 3.7, 4.5], 1.42, 2318.0, 229.0),
    ("ZSAT11B", 1020.0, 10.0, [71.0, 0.2, 13.6, 0.4, 1.0, 1.7, 4.3, 3.2], 1.45, 996.0, 38.0),
    ("ZSAT11C", 1020.0, 10.0, [66.7, 0.5, 13.4, 1.1, 1.9, 2.8, 4.0, 2.7], 1.64, 1692.0, 39.0),
    ("ZSAT11D", 1020.0, 10.0, [57.0, 0.8, 16.0, 2.4, 2.6, 5.1, 3.7, 1.6], 1.81, 2384.0, 67.0),
];

#[test]
fn zircon_saturation_equation_reproduces_boehnkes_own_runs_within_the_scatter_the_paper_states() {
    // WHAT THE PAPER STATES: Eq. 2 is the best fit of the T + M model (probability 0.9975, Table 4) with a "nominal 5% error in T" (p. 330, Fig. 7);
    // the runs below 900 C "show greater scatter" (p. 328) and the 1983 data at 750 C "could have +-100% uncertainty" (p. 324); each [Zr] carries its 2 sigma.
    // So the benchmark is Eq. 2's temperature for each run's measured [Zr] and M against the run's T, inside 5%, and no bias.
    // The equation is Boehnke's OWN recalibration (`zircon_saturation_zr_ppm` is Eq. 2; Watson & Harrison's Eq. 1 is `_wh83_`, for comparison only).
    println!("Boehnke et al. 2013 Table 3: [Zr] measured (2 sigma) against Eq. 2 (the paper's recalibration) and Eq. 1 (Watson & Harrison 1983, as the paper quotes it);");
    println!("T_calc = Eq. 2 inverted at the run's measured [Zr] and M; 'in 5%' = |T_calc - T| <= 5% of T in K (the paper's nominal error).");
    println!("{:8} {:>5} {:>4} {:>5} {:>5} | {:>6} {:>5} | {:>7} {:>5} | {:>7} {:>5} | {:>6} {:>6}", "run", "T C", "kbar", "M tab", "M mine", "[Zr]", "2sig", "Eq.2", "ratio", "Eq.1", "ratio", "T_calc", "dT");
    let (mut ln2, mut ln1, mut dts, mut max_dm) = (Vec::new(), Vec::new(), Vec::new(), 0.0f64);
    let (mut out_k, mut out_c) = (Vec::new(), Vec::new());
    for &(name, t_c, kbar, ox, m_tab, zr, sig) in BOEHNKE_TABLE_3.iter() {
        let t_k = t_c + 273.15;
        // M from the oxides as the paper says (p. 330: moles of the cations, renormalised; Table 3's oxides are rounded to 0.1 wt%)
        let m = melt_m_factor(&[ox[0], ox[1], ox[2], 0.0, ox[3], ox[4], ox[5], ox[6], ox[7], 0.0]);
        max_dm = max_dm.max((m - m_tab).abs());
        let (e2, e1) = (zircon_saturation_zr_ppm(m_tab, t_k), zircon_saturation_wh83_zr_ppm(m_tab, t_k));
        let t_calc = zircon_saturation_t_k(zr, m_tab) - 273.15;
        let dt = t_calc - t_c;
        ln2.push(libm::log(e2 / zr));
        ln1.push(libm::log(e1 / zr));
        dts.push(dt);
        if dt.abs() > 0.05 * t_k {
            out_k.push(name);
        }
        if dt.abs() > 0.05 * t_c {
            out_c.push(name);
        }
        println!("{name:8} {t_c:5.0} {kbar:4.1} {m_tab:5.2} {m:5.2}  | {zr:6.0} {sig:5.0} | {e2:7.0} {:5.2} | {e1:7.0} {:5.2} | {t_calc:6.0} {dt:+6.0}", e2 / zr, e1 / zr);
    }
    let n = BOEHNKE_TABLE_3.len() as f64;
    let rms = |v: &[f64]| libm::sqrt(v.iter().map(|x| x * x).sum::<f64>() / v.len() as f64);
    let mean = |v: &[f64]| v.iter().sum::<f64>() / v.len() as f64;
    let mean_t = BOEHNKE_TABLE_3.iter().map(|r| r.1).sum::<f64>() / n;
    println!(
        "Eq. 2: mean ln(model/measured) {:+.3}, rms {:.3} (a factor {:.2}); Eq. 1: mean {:+.3}, rms {:.3}; T_calc - T: mean {:+.1} C, rms {:.1} C ({:.1}% of the mean run T, {:.0} C)",
        mean(&ln2),
        rms(&ln2),
        libm::exp(rms(&ln2)),
        mean(&ln1),
        rms(&ln1),
        mean(&dts),
        rms(&dts),
        rms(&dts) / mean_t * 100.0,
        mean_t
    );
    println!("outside 5% of T in K ({}): {out_k:?}; outside 5% of T in C ({}): {out_c:?}; the M recomputed from the rounded oxides is within {max_dm:.3} of the table's", out_k.len(), out_c.len());
    println!("run 15 (800 C, M 1.36): Eq. 2 271 ppm against 155 measured is a {:+.0} C miss, one of the runs below 900 C (p. 328: 'greater scatter'); Eq. 1 gives 183 there but misses runs 21 and 26 by more ({:.2} and {:.2} of the measurement)", dts[14], BOEHNKE_TABLE_3.iter().position(|r| r.0 == "21").map(|i| libm::exp(ln1[i])).unwrap(), BOEHNKE_TABLE_3.iter().position(|r| r.0 == "26").map(|i| libm::exp(ln1[i])).unwrap());
    // the table's M is the oxides' M (to their rounding)
    assert!(max_dm < 0.04, "M from the oxides is {max_dm} off the table's");
    // no bias, and the scatter is the paper's 5% in T (not loosened: 4 of 41 runs are outside it in K, 7 in C, listed above)
    assert!(mean(&dts).abs() < 10.0, "mean dT {}", mean(&dts));
    assert!(rms(&dts) < 0.05 * (mean_t + 273.15), "rms dT {} C", rms(&dts));
    assert!(out_k.len() <= 4 && out_c.len() <= 7, "{out_k:?} {out_c:?}");
    // the recalibration fits the paper's runs better than the equation it replaces
    assert!(rms(&ln2) < rms(&ln1), "Eq. 2 rms {} against Eq. 1 {}", rms(&ln2), rms(&ln1));
    // the worked example the extract carries: run 15 is Eq. 2's, not Eq. 1's, 271 ppm
    assert!((zircon_saturation_zr_ppm(1.36, 1073.15) - 271.0).abs() < 1.5);
    assert!((zircon_saturation_wh83_zr_ppm(1.36, 1073.15) - 183.0).abs() < 1.5);
}

#[test]
fn zircon_saturates_in_a_melt_at_exactly_boehnkes_line() {
    let mass = 1.0e9;
    let w = RHYODACITE;
    let (t_c, p) = (800.0, 3.0);
    let m = melt_with(w, &[0i64; N_EL], mass).m_factor();
    let sat = zircon_saturation_zr_ppm(m, t_c + 273.15);
    println!("rhyodacite M {m:.3}: zircon saturates at {sat:.1} ppm Zr at {t_c} C");
    for (f, want) in [(0.99, Verdict::Undersaturated), (1.01, Verdict::Saturated)] {
        let mol = moles_of(mass, &[(El::Zr, sat * f)]);
        let s = saturation(&melt_with(w, &mol, mass), t_c, p);
        let z = test_of(&s, Gem::Zircon);
        assert_eq!(z.verdict, want, "{f}");
        assert!(z.outside.is_empty(), "inside the calibration: {:?}", z.outside);
        if want == Verdict::Saturated {
            // A 1% excess over 1e9 g of melt: whole zircon formula units that bring it back to the line.
            let n = z.excess_mol;
            assert!(n > 0);
            let a = atomic_weight(El::Zr).unwrap();
            let after = (mol[El::Zr as usize] - n) as f64 * a / (mass - n as f64 * Gem::Zircon.molar_mass()) * 1.0e6;
            let one = a / mass * 1.0e6;
            assert!(after >= sat * (1.0 - 1e-12) && after - sat <= one * 1.01, "after {after} vs line {sat} (one formula unit is {one})");
        } else {
            assert_eq!(z.excess_mol, 0);
        }
    }
    // A melt outside the calibration says so (T below 750 C; a peralkaline melt).
    let cold = saturation(&melt_with(w, &moles_of(mass, &[(El::Zr, 10.0)]), mass), 700.0, 3.0);
    assert!(test_of(&cold, Gem::Zircon).outside.iter().any(|s| s.starts_with("T 700")));
    let peralk = [72.0, 0.1, 10.0, 0.5, 2.0, 0.1, 0.2, 6.0, 5.0, 2.0];
    let pa = saturation(&melt_with(peralk, &moles_of(mass, &[(El::Zr, 10.0)]), mass), 800.0, 3.0);
    assert!(test_of(&pa, Gem::Zircon).outside.iter().any(|s| s.contains("peralkaline")));
}

// ---------------------------------------------------------------------------
// Beryl: Evensen
// ---------------------------------------------------------------------------

#[test]
fn beryl_saturation_against_evensens_numbers() {
    let be = be_ppm_of_beo(BERYL_BEO_PPM);
    println!("beryl: 400 ppmw BeO = {be:.2} ppm Be at {BERYL_T_C} C (Evensen et al. 1999, simple peraluminous haplogranite)");
    // BeO is 36% Be by mass (9.012 / 25.011): 400 ppmw BeO is 144 ppmw Be.
    assert!(rel(be, 400.0 * 9.0122 / 25.0116) < 1e-3, "{be}");
    // Evensen's own field numbers: the cordierite-free granites hold 6 ppmw Be, the richest apical facies 145. Fully
    // incompatible Be would need the residual fraction 6/144 = 0.042: Evensen's "F <= 0.05".
    let f_incompat = GRANITE_BE_PPM / be;
    println!("from the granites' 6 ppmw Be to saturation, fully incompatible: F = {f_incompat:.3} (Evensen: F <= {BERYL_PEGMATITE_F}); the richest apical facies holds {} ppmw, saturation is {be:.0}", APICAL_BE_PPM.2);
    assert!(f_incompat <= BERYL_PEGMATITE_F);
    assert!(APICAL_BE_PPM.2 >= be && APICAL_BE_PPM.2 / be < 1.01, "the apical facies' maximum is the saturation: {}", APICAL_BE_PPM.2 / be);
    // The test flips at the line; a melt at 700 C in the source's own conditions has nothing metaluminous or off-T.
    let mass = 1.0e9;
    for (f, want) in [(0.99, Verdict::Undersaturated), (1.01, Verdict::Saturated), (2.0, Verdict::Saturated)] {
        let mol = moles_of(mass, &[(El::Be, be * f)]);
        let s = saturation(&melt_with(GRANITE, &mol, mass), BERYL_T_C, 2.0);
        let b = test_of(&s, Gem::Beryl);
        assert_eq!(b.verdict, want, "{f}: {}", b.why);
        assert!(b.outside.iter().all(|o| !o.contains("metaluminous") && !o.starts_with("T ")), "{:?}", b.outside);
        if want == Verdict::Saturated {
            // Beryl takes 3 Be per formula; the melt ends up at the line within one formula unit.
            let n = b.excess_mol;
            assert!(n > 0);
            let a = atomic_weight(El::Be).unwrap();
            let after = (mol[El::Be as usize] - 3 * n) as f64 * a / (mass - n as f64 * Gem::Beryl.molar_mass()) * 1.0e6;
            let one = 3.0 * a / mass * 1.0e6;
            assert!(after >= be * (1.0 - 1e-9) && after - be <= one * 1.01, "after {after} vs {be}");
        }
    }
    // At another temperature the threshold is used and listed (the source gives no T function).
    let hot = saturation(&melt_with(GRANITE, &moles_of(mass, &[(El::Be, 1.0)]), mass), 760.0, 2.0);
    assert!(test_of(&hot, Gem::Beryl).outside.iter().any(|o| o.starts_with("T 760")));
}

// ---------------------------------------------------------------------------
// Spodumene, tourmaline, topaz, corundum
// ---------------------------------------------------------------------------

#[test]
fn spodumene_keeps_both_thresholds_and_calls_the_gap_disputed() {
    let mass = 1.0e9;
    let at = |li: f64| {
        let s = saturation(&melt_with(GRANITE, &moles_of(mass, &[(El::Li, li)]), mass), 650.0, 5.0);
        test_of(&s, Gem::Spodumene).clone()
    };
    let (lo, mid, hi, very) = (at(400.0), at(1000.0), at(4000.0), at(6000.0));
    println!("spodumene: Li 400 {:?}, 1000 {:?}, 4000 {:?}, 6000 {:?}; excess each at 6000: {:?}", lo.verdict, mid.verdict, hi.verdict, very.verdict, very.excess_each);
    assert_eq!(lo.verdict, Verdict::Undersaturated);
    assert_eq!(mid.verdict, Verdict::Disputed);
    assert_eq!(hi.verdict, Verdict::Disputed);
    assert_eq!(very.verdict, Verdict::Saturated);
    assert_eq!(very.thresholds.iter().map(|t| t.0).collect::<Vec<_>>(), vec![500.0, 3000.0, 5000.0]);
    // Nothing crystallises on a dispute; above all of them it takes the least gem (down to the highest threshold).
    assert!(mid.excess_mol == 0 && hi.excess_mol == 0);
    assert!(mid.excess_each[0] > 0 && hi.excess_each[1] > 0, "a dispute still says what each threshold would take");
    assert!(very.excess_each[0] > very.excess_each[1] && very.excess_each[1] > very.excess_each[2]);
    assert_eq!(very.excess_mol, very.excess_each[2]);
    // The same melt at 500 MPa, 650 C is inside Maneta's conditions.
    assert!(very.outside.is_empty(), "{:?}", very.outside);
}

#[test]
fn tourmaline_and_topaz_use_only_the_thresholds_the_sources_give() {
    let mass = 1.0e9;
    let b_line = b_ppm_of_b2o3_wt(TOURMALINE_B2O3_WT);
    let b_rich = moles_of(mass, &[(El::B, b_line * 1.5)]);
    // GRANITE: A/CNK 1.23, above Wolf & London's 1.2 as read; a less aluminous variant below it.
    let mut low = GRANITE;
    low[2] = 12.5;
    let (asi, asi_low) = (melt_with(GRANITE, &b_rich, mass).asi(), melt_with(low, &b_rich, mass).asi());
    println!("tourmaline: B line {b_line:.0} ppm (2 wt% B2O3); granite A/CNK {asi:.2}, the less aluminous {asi_low:.2}");
    assert!(asi >= TOURMALINE_ASI_MIN && asi_low < TOURMALINE_ASI_MIN);
    let t = |w: [f64; 10], mol: &[i64; N_EL], t_c: f64| test_of(&saturation(&melt_with(w, mol, mass), t_c, 2.0), Gem::Tourmaline).clone();
    let yes = t(GRANITE, &b_rich, 740.0);
    assert_eq!(yes.verdict, Verdict::Saturated, "{}", yes.why);
    assert!(yes.excess_mol > 0);
    assert_eq!(t(low, &b_rich, 740.0).verdict, Verdict::Undersaturated, "ASI below 1.2");
    assert_eq!(t(GRANITE, &b_rich, 760.0).verdict, Verdict::Undersaturated, "not stable above 750 C");
    assert_eq!(t(GRANITE, &moles_of(mass, &[(El::B, b_line * 0.9)]), 740.0).verdict, Verdict::Undersaturated, "B2O3 below 2 wt%");
    // Topaz: 1.7 wt% F in a peraluminous melt; none for a metaluminous or a peralkaline melt.
    let f_rich = moles_of(mass, &[(El::F, TOPAZ_F_WT * 1.0e4 * 1.2)]);
    let f_poor = moles_of(mass, &[(El::F, TOPAZ_F_WT * 1.0e4 * 0.8)]);
    let tp = |w: [f64; 10], mol: &[i64; N_EL]| test_of(&saturation(&melt_with(w, mol, mass), 720.0, 1.0), Gem::Topaz).clone();
    assert!(melt_with(GRANITE, &f_rich, mass).asi() > 1.0);
    let topaz = tp(GRANITE, &f_rich);
    assert_eq!(topaz.verdict, Verdict::Saturated, "{}", topaz.why);
    assert!(topaz.outside.is_empty(), "720 C, 100 MPa is the abstract's own: {:?}", topaz.outside);
    assert_eq!(tp(GRANITE, &f_poor).verdict, Verdict::Undersaturated);
    let meta = [68.0, 0.5, 14.0, 1.0, 3.0, 1.5, 4.0, 3.0, 2.5, 2.0];
    assert!(melt_with(meta, &f_rich, mass).asi() < 1.0);
    let m = tp(meta, &f_rich);
    assert_eq!(m.verdict, Verdict::NoSourcedThreshold, "{}", m.why);
    assert_eq!(m.excess_mol, 0);
    println!("topaz in a metaluminous melt: {}", m.why);
}

#[test]
fn corundum_is_what_equilibrate_puts_in_the_assemblage() {
    // A silica-poor, alumina-rich bulk (nepheline-syenite-like with excess Al): corundum may be stable; a granite has none.
    let mass = 1.0e9;
    let bulk = |pairs: &[(Ox, f64)], h2o_wt: f64| {
        let mut el = primary::element_moles(&primary::source_vector(&Oxides::from_pairs(pairs)), mass);
        let h2o = libm::round(mass * h2o_wt / 100.0 / Ox::H2O.molar_mass()) as i64;
        el[El::H as usize] += 2 * h2o;
        el[El::O as usize] += h2o;
        el
    };
    let granite = bulk(&[(Ox::SiO2, 74.0), (Ox::Al2O3, 14.0), (Ox::Na2O, 3.5), (Ox::K2O, 4.5), (Ox::CaO, 0.4), (Ox::FeO, 1.0)], 3.0);
    let desilicated = bulk(&[(Ox::SiO2, 32.0), (Ox::Al2O3, 50.0), (Ox::Na2O, 6.0), (Ox::K2O, 5.0), (Ox::CaO, 1.0), (Ox::FeO, 1.0)], 3.0);
    let (g, d) = (corundum_of(&granite, 5.0, 750.0, &EqOpts::default()).unwrap(), corundum_of(&desilicated, 5.0, 750.0, &EqOpts::default()).unwrap());
    println!("corundum in the equilibrate assemblage at 750 C, 5 kbar: granite {g} mol, desilicated alumina-rich bulk {d} mol");
    assert_eq!(g, 0);
    // Whatever equilibrate says, the verdict follows it.
    for n in [g, d] {
        let m = GemMelt { oxide_wt: GRANITE, mass_g: mass, mol: &[0i64; N_EL], corundum_mol: n };
        let s = saturation(&m, 750.0, 5.0);
        let c = test_of(&s, Gem::Corundum);
        assert_eq!(c.verdict, if n > 0 { Verdict::Saturated } else { Verdict::Undersaturated });
        assert_eq!(c.excess_mol, n);
        assert!(c.thresholds.is_empty());
    }
}

// ---------------------------------------------------------------------------
// The record: crystallising along a path, in whole moles
// ---------------------------------------------------------------------------

#[test]
fn a_saturated_gem_leaves_the_melt_in_whole_moles_along_the_path() {
    // Seed 22's real path with its melt's zirconium and beryllium multiplied (a synthetic enrichment: the real melt
    // saturates neither), so that gems form at several steps.
    let (d0, path) = run22();
    // (the older walk: a differentiation without the loop's own gem tests and takes, so that the record tests every gem itself on the numbers
    // given it; the loop's version is `anatexis`'s `the_loops_gems_take_their_elements_out_of_the_melt_in_whole_moles`)
    let mut d0 = d0.clone();
    for s in d0.steps.iter_mut() {
        s.gem_tests.clear();
        s.gems.clear();
    }
    let d0 = &d0;
    let (kz, kb) = (5i64, 300i64);
    let mut d = d0.clone();
    for s in d.steps.iter_mut() {
        s.trace.melt_mol[El::Zr as usize] *= kz;
        s.trace.melt_mol[El::Be as usize] *= kb;
    }
    let rec = gem_record(&d, &path.planet);
    let zr_ev: Vec<&GemEvent> = rec.events.iter().filter(|e| e.gem == Gem::Zircon && e.verdict == Verdict::Saturated).collect();
    let be_ev: Vec<&GemEvent> = rec.events.iter().filter(|e| e.gem == Gem::Beryl && e.verdict == Verdict::Saturated).collect();
    println!(
        "enriched seed 22: zircon at {} steps ({} mol), beryl at {} steps ({} mol), gems {:.2e} of the magma",
        zr_ev.len(),
        rec.moles(Gem::Zircon),
        be_ev.len(),
        rec.moles(Gem::Beryl),
        rec.mass_share()
    );
    assert!(!zr_ev.is_empty() && !be_ev.is_empty(), "the enriched melt saturates both");
    // The first zircon event: the melt after it stands at Boehnke's line within one formula unit.
    let e = zr_ev[0];
    let s = &d.steps[e.step];
    assert!(e.depth_km > 0.0 && e.t_c == s.t_c && e.p_kbar == s.p_kbar);
    // With zirconium alone enriched (no earlier gem has taken any of the melt's mass), the first zircon event leaves the
    // melt at Boehnke's line within one formula unit.
    let mut dz = d0.clone();
    for s in dz.steps.iter_mut() {
        s.trace.melt_mol[El::Zr as usize] *= kz;
    }
    let recz = gem_record(&dz, &path.planet);
    let ez = recz.events.iter().find(|x| x.gem == Gem::Zircon && x.verdict == Verdict::Saturated).expect("zircon forms");
    let sz = &dz.steps[ez.step];
    let a = atomic_weight(El::Zr).unwrap();
    let after = (sz.trace.melt_mol[El::Zr as usize] - ez.mol) as f64 * a / (sz.liquid_mass_g - ez.mol as f64 * Gem::Zircon.molar_mass()) * 1.0e6;
    let one = a / sz.liquid_mass_g * 1.0e6;
    println!("first zircon at {:.0} C, {:.1} km: {} mol; the melt after it {after:.4} ppm Zr against the line {:.4} (one formula unit {one:.2e})", ez.t_c, ez.depth_km, ez.mol, ez.sat_ppm);
    assert!(after >= ez.sat_ppm * (1.0 - 1e-12) && after - ez.sat_ppm <= one * 1.01, "after {after} vs line {} (one unit {one})", ez.sat_ppm);
    // The book of the key elements: what the gems took is a whole number of formula units, and the melt keeps the rest.
    assert_eq!(rec.taken[El::Zr as usize], rec.moles(Gem::Zircon));
    assert_eq!(rec.taken[El::Be as usize], 3 * rec.moles(Gem::Beryl));
    for el in TRACKED {
        let k = el as usize;
        let k_in = if el == El::Zr { kz } else if el == El::Be { kb } else { 1 };
        assert!(rec.melt_left[k] >= 0 && rec.taken[k] + rec.melt_left[k] <= d.input.el[k] * k_in, "{el:?}");
    }
    // Gems take little of the magma (the major elements are not drawn from the engine's liquid).
    assert!(rec.mass_share() < 1.0e-2, "{}", rec.mass_share());
    // The next step sees the depleted melt: less zirconium than the engine's own, un-depleted, melt holds there.
    let j = e.step + 1;
    let z = rec.per_step[j].iter().find(|x| x.gem == Gem::Zircon).unwrap();
    let engine_ppm = ppm(El::Zr, d.steps[j].trace.melt_mol[El::Zr as usize], d.steps[j].liquid_mass_g);
    println!("the step after the first zircon: the melt holds {:.1} ppm Zr, the engine's own melt {engine_ppm:.1}", z.c_ppm);
    assert!(z.c_ppm < engine_ppm);
}

/// A peraluminous granite melt's ledgers (whole moles; the oxides: SiO2 7000, Al2O3 1200, Na2O 400, K2O 300, CaO 20, FeO `fe`, H2O 800, and the
/// oxygen of them plus `ferric_halves` half moles) and a trace ledger rich in the fluxes (F 3000, Li 500, Be 90, B 400).
fn ledgers(fe: i64, ferric_halves: i64) -> ([i64; N_EL], [i64; N_EL]) {
    let mut liq = [0i64; N_EL];
    liq[El::Si as usize] = 7000;
    liq[El::Al as usize] = 2400;
    liq[El::Na as usize] = 800;
    liq[El::K as usize] = 600;
    liq[El::Ca as usize] = 20;
    liq[El::Fe as usize] = fe;
    liq[El::H as usize] = 1600;
    liq[El::O as usize] = (2 * 7000 + 3 * 1200 + 400 + 300 + 20 + fe + 800) + ferric_halves / 2;
    let mut u = [0i64; N_EL];
    u[El::F as usize] = 3000;
    u[El::Li as usize] = 500;
    u[El::Be as usize] = 90;
    u[El::B as usize] = 400;
    (liq, u)
}

fn asi_of(liq: &[i64; N_EL]) -> f64 {
    let g = |e: El| liq[e as usize] as f64;
    0.5 * g(El::Al) / (g(El::Ca) + 0.5 * (g(El::Na) + g(El::K)))
}

#[test]
fn a_gem_leaves_the_ledgers_with_its_formula_and_the_oxygen_of_its_oxides() {
    let mut carry = OxygenCarry::default();
    let (mut liq, mut u) = ledgers(100, 0);
    let (liq0, u0) = (liq, u);
    // seven spodumene units: Li from the trace ledger; Al, Si from the liquid's with the oxygen of Al2O3 and SiO2 (3/2 + 4 = 5.5 per unit, 38.5 -> 39)
    let c = crystallise_from(Gem::Spodumene, 7, &mut liq, &mut u, &mut carry).expect("spodumene");
    assert_eq!(c.mol, 7);
    assert_eq!((c.elements[El::Li as usize], c.elements[El::Al as usize], c.elements[El::Si as usize], c.elements[El::O as usize]), (7, 7, 14, 39));
    assert_eq!(carry, OxygenCarry { halves: 77, taken: 39 });
    // one more: the half mole is carried, so the eight units have taken exactly 44 (not 39 + 6 or 39 + 5 by turns of rounding)
    let c1 = crystallise_from(Gem::Spodumene, 1, &mut liq, &mut u, &mut carry).unwrap();
    assert_eq!(c1.elements[El::O as usize], 5);
    assert_eq!(carry, OxygenCarry { halves: 88, taken: 44 });
    // the ledgers lost exactly what the crystals have
    for e in 0..N_EL {
        let took = c.elements[e] + c1.elements[e];
        if thermo::handled(ELS[e]) {
            assert_eq!(liq0[e] - liq[e], took, "{:?}", ELS[e]);
            assert_eq!(u[e], u0[e]);
        } else {
            assert_eq!(u0[e] - u[e], took, "{:?}", ELS[e]);
            assert_eq!(liq[e], liq0[e]);
        }
    }
    assert_eq!(2 * carry.taken - carry.halves, 0, "the liquid's oxygen is its oxides' to the half mole");
    // beryl: Be3 Al2 Si6 O18 with 15 oxygen (Al2O3 3 + SiO2 12); tourmaline: Na Fe3 Al6 B3 Si6 H4 with 26.5; topaz: Al2 Si F2 with 5
    let (mut liq, mut u) = ledgers(100, 0);
    let mut carry = OxygenCarry::default();
    let b = crystallise_from(Gem::Beryl, 10, &mut liq, &mut u, &mut carry).unwrap();
    assert_eq!((b.elements[El::Be as usize], b.elements[El::Al as usize], b.elements[El::Si as usize], b.elements[El::O as usize]), (30, 20, 60, 150));
    let t = crystallise_from(Gem::Tourmaline, 4, &mut liq, &mut u, &mut carry).unwrap();
    assert_eq!(t.mol, 4);
    assert_eq!((t.elements[El::B as usize], t.elements[El::Na as usize], t.elements[El::Fe as usize], t.elements[El::H as usize], t.elements[El::O as usize]), (12, 4, 12, 16, 106));
    let z = crystallise_from(Gem::Topaz, 3, &mut liq, &mut u, &mut carry).unwrap();
    assert_eq!((z.elements[El::F as usize], z.elements[El::Al as usize], z.elements[El::O as usize]), (6, 6, 15));
    assert_eq!(2 * carry.taken - carry.halves, 0);
    assert_eq!(u[El::F as usize], 3000 - 6);
    // a gem asks for no more than it is given
    let (mut liq, mut u) = ledgers(100, 0);
    let c = crystallise_from(Gem::Beryl, 1_000_000, &mut liq, &mut u, &mut OxygenCarry::default()).unwrap();
    assert!(c.mol <= 90 / 3, "Be 90 mol is 30 units at most: {}", c.mol);
    println!("beryl asked for a million units takes {} (the alumina floor or the Be: Be 90 mol -> 30)", c.mol);
}

#[test]
fn the_alumina_floors_stop_a_gem_before_it_makes_the_melt_peralkaline_or_under_its_own_asi() {
    // topaz takes Al2 per unit and needs A/CNK >= 1: the most units that leave the melt at A/CNK >= 1, and one more would not
    let (mut liq, mut u) = ledgers(100, 0);
    let before = asi_of(&liq);
    let c = crystallise_from(Gem::Topaz, 1_000_000, &mut liq, &mut u, &mut OxygenCarry::default()).unwrap();
    let after = asi_of(&liq);
    println!("topaz: A/CNK {before:.3} -> {after:.3} with {} units (F {} of 3000 mol left)", c.mol, u[El::F as usize]);
    assert!(after >= 1.0 - 1e-12 && after < 1.0 + 2.0 / (liq[El::Ca as usize] as f64 + 0.5 * (liq[El::Na as usize] + liq[El::K as usize]) as f64) * 1.01, "{after}");
    let mut one_more = liq;
    one_more[El::Al as usize] -= 2;
    assert!(asi_of(&one_more) < 1.0, "one more unit would take it under 1");
    // tourmaline: A/CNK >= 1.2 (Maner 2017)
    let (mut liq, mut u) = ledgers(100_000, 0);
    let c = crystallise_from(Gem::Tourmaline, 1_000_000, &mut liq, &mut u, &mut OxygenCarry::default()).unwrap();
    println!("tourmaline: {} units, A/CNK {:.3}", c.mol, asi_of(&liq));
    assert!(asi_of(&liq) >= TOURMALINE_ASI_MIN - 1e-12);
    // a melt with no alumina over its alkalis (Al = Na + K) gives nothing, to any gem
    let (mut liq, mut u) = ledgers(100, 0);
    liq[El::Al as usize] = liq[El::Na as usize] + liq[El::K as usize];
    for g in FLUX_GEMS {
        assert!(crystallise_from(g, 10, &mut liq, &mut u, &mut OxygenCarry::default()).is_none(), "{}", g.name());
    }
    // tourmaline's Fe is the liquid's Fe2+ only: Fe 100 of which 30 are ferric (60 half moles of oxygen over the oxides'), 2 in reserve
    let (mut liq, mut u) = ledgers(100, 60);
    let c = crystallise_from(Gem::Tourmaline, 1_000_000, &mut liq, &mut u, &mut OxygenCarry::default()).unwrap();
    assert_eq!(c.mol, (100 - 30 - 2) / 3, "Fe2+ 70 less 2, three to a unit");
    assert!(liq[El::Fe as usize] >= 30 + 2);
}

fn print_record(name: &str, d: &Differentiation, path: &MeltPath) -> GemRecord {
    let rec = gem_record(d, &path.planet);
    // The last step that still has a liquid (a run that solidifies ends on one without).
    let li = rec.per_step.iter().rposition(|v| !v.is_empty()).expect("a step with a liquid");
    let last = &d.steps[li];
    let m_kg = rec.input_g / 1000.0;
    println!(
        "--- {name}: {:.3e} g of magma, {} steps, stop {:?}, last step {:.0} C at {:.1} kbar (depth {:.1} km), {:.3} of the melt left",
        rec.input_g,
        d.steps.len(),
        d.stop,
        last.t_c,
        last.p_kbar,
        depth_km(last.p_kbar, &path.planet),
        last.f_liquid
    );
    println!("  step   T C  depth km |  Zr ppm (sat)  |  Be ppm (sat) | Li ppm | B ppm | F ppm | A/CNK |   M");
    for (i, (s, st)) in d.steps.iter().zip(&rec.per_step).enumerate() {
        if st.is_empty() || (i % 3 != 0 && i != li) {
            continue;
        }
        let g = |x: Gem| st.iter().find(|y| y.gem == x).unwrap();
        let melt = GemMelt { oxide_wt: s.liquid_wt, mass_g: s.liquid_mass_g, mol: &s.trace.melt_mol, corundum_mol: 0 };
        println!(
            "  {:>3} {:>6.0} {:>8.1} | {:>6.1} ({:>6.1}) | {:>5.2} ({:>5.1}) | {:>6.1} | {:>5.1} | {:>5.0} | {:>5.2} | {:>4.2}",
            i,
            s.t_c,
            depth_km(s.p_kbar, &path.planet),
            g(Gem::Zircon).c_ppm,
            g(Gem::Zircon).highest().unwrap_or(0.0),
            g(Gem::Beryl).c_ppm,
            g(Gem::Beryl).highest().unwrap_or(0.0),
            g(Gem::Spodumene).c_ppm,
            g(Gem::Tourmaline).c_ppm,
            g(Gem::Topaz).c_ppm,
            melt.asi(),
            melt.m_factor()
        );
    }
    let ls = &rec.per_step[li];
    for g in GEMS {
        let t = ls.iter().find(|x| x.gem == g).unwrap();
        let close = rec.closest(g).map(|(r, i)| format!("closest {:.1}% of its threshold at step {i} ({:.0} C)", r * 100.0, d.steps[i].t_c)).unwrap_or_else(|| "no sourced threshold reached".to_string());
        println!("  {:>10}: last step {:?}; {}; {}", g.name(), t.verdict, close, t.why);
        if let Some(e) = rec.first(g) {
            println!(
                "              CRYSTALLISED {} mol = {:.3e} mol per kg of magma ({:.3e} g per kg), from {:.0} C at {:.1} km depth, {} steps",
                rec.moles(g),
                rec.mol_per_kg(g),
                rec.mass_g(g) / m_kg,
                e.t_c,
                e.depth_km,
                rec.events.iter().filter(|x| x.gem == g && x.verdict == Verdict::Saturated).count()
            );
        }
        for e in rec.events.iter().filter(|e| e.gem == g && e.verdict == Verdict::Disputed).take(1) {
            println!("              DISPUTED from {:.0} C at {:.1} km: would crystallise {:?} mol by its thresholds", e.t_c, e.depth_km, e.would_mol);
        }
        if !t.outside.is_empty() {
            println!("              used outside the source's conditions at the last step: {:?}", t.outside);
        }
    }
    // How much further would it have to crystallise (Rayleigh with the last step's own D)?
    for g in [Gem::Zircon, Gem::Beryl, Gem::Spodumene, Gem::Tourmaline, Gem::Topaz] {
        let t = ls.iter().find(|x| x.gem == g).unwrap();
        let Some(hi) = t.highest() else { continue };
        let dd = last.trace.d_eff[g.key() as usize];
        match further_fractionation(t.c_ppm, hi, dd) {
            Some(f) => println!(
                "  {:>10}: the last step's D({}) {:.3}: saturation (highest threshold {:.1} ppm) at a further residual fraction {:.2e} (beryl pegmatites: Evensen F <= {BERYL_PEGMATITE_F})",
                g.name(),
                g.key().sign(),
                dd,
                hi,
                f
            ),
            None => println!("  {:>10}: D({}) {:.3} >= 1: the element never reaches saturation", g.name(), g.key().sign(), dd),
        }
    }
    let m_last = GemMelt { oxide_wt: last.liquid_wt, mass_g: last.liquid_mass_g, mol: &last.trace.melt_mol, corundum_mol: 0 }.m_factor();
    let zr_t = zircon_saturation_t_k(ppm(El::Zr, rec.melt_left[El::Zr as usize], last.liquid_mass_g), m_last);
    println!("  the last melt's zircon saturation temperature (Boehnke, its own Zr after any zircon and its M): {:.0} C; the path's last liquid step is at {:.0} C", zr_t - 273.15, last.t_c);
    let fl = fluid_record(d);
    println!(
        "  the fluid ({:.3e} g, Cl {:?} mol/kg): Cu {:.1} ppm ({} mol), Sn {:.2} ppm ({} mol), F {:.1} ppm, Cl {:.0} ppm; {:.3} g Cu per kg of magma",
        fl.fluid_g,
        fl.cl_mol_kg.map(|x| (x * 100.0).round() / 100.0),
        fl.cu.1,
        fl.cu.0,
        fl.sn.1,
        fl.sn.0,
        fl.f.1,
        fl.cl.1,
        fl.cu.0 as f64 * atomic_weight(El::Cu).unwrap() / m_kg
    );
    let fl_mol = rec.moles(Gem::Fluorite);
    let max_idx = d.steps.iter().filter_map(|s| s.fluorite.map(|f| f.log_q)).fold(f64::NEG_INFINITY, f64::max);
    println!(
        "  fluorite (F sink of a Ca-bearing melt, Dolejs & Baker 2006): {} mol of CaF2 ({:.3e} per kg of magma), {:.2}% of the input F; the melt's highest saturation index on the path {:+.2} (0 = on the isotherm)",
        fl_mol,
        fl_mol as f64 / m_kg,
        100.0 * (2 * fl_mol) as f64 / d.input.el[El::F as usize].max(1) as f64,
        max_idx
    );
    let em = emerald_setting(d);
    println!("  emerald setting: {}; {}", if em.possible { "POSSIBLE" } else { "not possible" }, em.why);
    println!("                   Cr in the kept cumulates {:.0} ppm; the foundered cumulates took {} mol Cr (out of reach)", em.cr_host.1, em.cr_foundered_mol);
    rec
}

#[test]
fn seed_22_gems_along_its_arc_path() {
    let (d, path) = run22();
    let rec = print_record("seed 22", d, path);
    // Whatever formed was tested, whole, and the books of the key elements hold.
    for e in &rec.events {
        if e.verdict == Verdict::Saturated {
            assert!(e.mol > 0 && e.c_ppm >= e.sat_ppm * (1.0 - 1e-12) || e.gem == Gem::Corundum);
        }
    }
    for st in &rec.per_step {
        assert_eq!(st.len(), GEMS.len());
    }
    for el in TRACKED {
        assert!(rec.taken[el as usize] >= 0 && rec.taken[el as usize] + rec.melt_left[el as usize] <= d.input.el[el as usize]);
    }
}

#[test]
fn an_earth_like_granite_residual_gems() {
    let (d, path) = run_earth();
    let rec = print_record("Earth (Kelley parent, McDonough & Sun source)", d, path);
    for e in &rec.events {
        if e.verdict == Verdict::Saturated {
            assert!(e.mol > 0 && e.c_ppm >= e.sat_ppm * (1.0 - 1e-12) || e.gem == Gem::Corundum);
        }
    }
    for el in TRACKED {
        assert!(rec.taken[el as usize] >= 0 && rec.taken[el as usize] + rec.melt_left[el as usize] <= d.input.el[el as usize]);
    }
}

#[test]
fn emerald_is_recorded_as_a_setting_with_its_sources() {
    for (name, (d, _)) in [("seed 22", run22()), ("Earth", run_earth())] {
        let em = emerald_setting(d);
        println!("{name}: {}", em.why);
        // The setting is possible exactly when its parts are there; no threshold behind it.
        assert_eq!(em.possible, em.be_residual.0 + em.be_fluid_mol > 0 && em.fluid.fluid_g > 0.0 && em.host_mafic && em.cr_host.0 > 0);
        // The engine has no sourced fluid/melt D for Be: its fluid carries none, and the setting says where the Be is.
        assert!(!em.be_fluid_has_sourced_d && em.be_fluid_mol == 0);
        assert!(em.be_residual.0 > 0 && em.be_residual.1 > 0.0);
        // The Cr is in the crust's own cumulates: the foundered ones are out of reach (listed).
        assert_eq!(em.cr_host.0, d.cumulates_kept.el[El::Cr as usize]);
        assert!(em.cr_foundered_mol >= 0);
        assert!(em.fluid.cu.0 > 0 || em.fluid.fluid_g == 0.0);
    }
}

// ---------------------------------------------------------------------------
// The pegmatite stage: the same engine run on past the granite minimum
// ---------------------------------------------------------------------------

fn run_on(ap: &ArcParcel, path: &MeltPath) -> Differentiation {
    // The path of `crust.rs` unchanged but for where it stops: through the quartz-feldspar cotectic, to 2% of the melt left
    // (Evensen's beryl pegmatites need F <= 0.05 of the granite melt: the stop is below it) or the floor.
    let on = MeltPath { stop_at_quartz: false, f_stop: 0.02, t_floor_c: 600.0, max_steps: 80, ..path.clone() };
    differentiate_melt(ap, &on).expect("the path runs on")
}

#[test]
fn the_pegmatite_stage_seed_22_and_the_earth() {
    let (mut ap, path) = seed22();
    let d22 = run_on(&ap, &path);
    let r22 = print_record("seed 22, run on to 2% melt", &d22, &path);
    ap = earth();
    add_traces(&mut ap, &earth_source_ppm());
    let de = run_on(&ap, &MeltPath::default());
    let re = print_record("Earth, run on to 2% melt", &de, &MeltPath::default());
    for r in [&r22, &re] {
        for el in TRACKED {
            assert!(r.taken[el as usize] >= 0 && r.melt_left[el as usize] >= 0);
        }
    }
}

// ---------------------------------------------------------------------------
// Fluorite: Dolejs & Baker 2006 (Chem. Geol. 225:40; source notes: fluxes.md section 1l)
// ---------------------------------------------------------------------------

/// Table 4, the fluorite-saturated glasses (wt% as analysed, over the 90-95% totals that leave the water out): run, T (C), SiO2, Al2O3, CaO, Na2O, K2O, F.
const DB06_TABLE4: [(u32, f64, f64, f64, f64, f64, f64, f64); 43] = [
    (443, 800.0, 72.78, 11.052, 0.5488, 3.569, 4.430, 0.388),
    (444, 800.0, 71.28, 10.785, 0.6661, 5.112, 4.338, 0.511),
    (445, 800.0, 70.93, 12.717, 1.3181, 3.522, 4.359, 0.8683),
    (493, 800.0, 73.77, 11.54, 0.539, 3.659, 4.486, 0.3249),
    (494, 800.0, 69.68, 13.44, 1.916, 3.066, 3.897, 0.892),
    (495, 800.0, 70.49, 10.741, 0.8014, 5.121, 4.291, 0.4860),
    (618, 800.0, 70.59, 13.32, 2.16, 3.029, 4.13, 0.767),
    (619, 800.0, 68.52, 12.23, 1.247, 3.120, 4.148, 1.218),
    (620, 800.0, 71.09, 12.812, 1.265, 3.378, 3.923, 1.919),
    (621, 800.0, 69.95, 12.693, 1.0262, 3.338, 4.032, 2.857),
    (622, 800.0, 66.07, 12.690, 1.1108, 3.048, 3.516, 5.514),
    (623, 800.0, 67.4, 11.95, 1.55, 4.79, 4.25, 0.427),
    (624, 800.0, 71.92, 10.831, 0.279, 4.946, 4.215, 0.721),
    (625, 800.0, 68.64, 10.597, 0.1232, 4.593, 4.065, 1.246),
    (626, 800.0, 68.48, 10.557, 0.0425, 4.179, 3.519, 4.418),
    (627, 800.0, 72.86, 12.34, 2.137, 3.357, 4.110, 0.530),
    (628, 800.0, 71.44, 10.731, 0.460, 3.306, 4.208, 0.666),
    (629, 800.0, 71.60, 10.593, 0.2461, 3.158, 4.436, 1.017),
    (630, 800.0, 71.97, 10.802, 0.7761, 3.414, 4.184, 0.386),
    (631, 950.0, 73.23, 11.163, 1.153, 3.522, 4.390, 0.781),
    (632, 950.0, 69.27, 12.608, 2.532, 3.381, 4.178, 1.506),
    (638, 950.0, 69.50, 10.300, 1.984, 4.893, 4.267, 1.245),
    (360, 800.0, 71.80, 10.72, 0.477, 3.363, 4.420, 0.314),
    (361, 800.0, 71.4, 10.54, 0.52, 3.187, 4.122, 1.12),
    (362, 800.0, 71.1, 10.67, 0.178, 3.08, 3.992, 1.96),
    (363, 800.0, 69.0, 11.01, 0.238, 3.19, 3.51, 5.27),
    (364, 800.0, 68.7, 12.41, 1.140, 3.214, 4.311, 0.696),
    (365, 800.0, 68.58, 12.34, 1.30, 3.16, 4.06, 1.65),
    (366, 800.0, 68.31, 12.34, 0.755, 2.97, 3.76, 2.576),
    (367, 800.0, 65.7, 12.57, 0.970, 2.89, 3.274, 5.98),
    (368, 800.0, 69.29, 10.42, 0.584, 4.52, 4.20, 0.426),
    (398, 800.0, 70.83, 10.75, 0.117, 3.09, 4.08, 1.107),
    (399, 800.0, 69.25, 12.55, 0.846, 3.224, 4.079, 1.582),
    (401, 800.0, 70.21, 10.881, 0.044, 4.868, 3.96, 2.60),
    (402, 800.0, 68.37, 11.40, 0.0065, 4.62, 3.511, 6.01),
    (433, 800.0, 69.72, 10.73, 0.020, 4.44, 3.557, 4.50),
    (451, 800.0, 73.2, 10.93, 0.479, 3.456, 4.55, 0.404),
    (452, 800.0, 72.50, 10.860, 0.463, 3.373, 4.51, 0.385),
    (453, 800.0, 71.69, 10.785, 0.458, 3.378, 4.376, 0.383),
    (473, 800.0, 70.79, 10.68, 0.626, 4.83, 4.18, 0.505),
    (474, 800.0, 68.86, 12.26, 1.216, 3.176, 4.23, 0.800),
    (475, 800.0, 70.40, 11.68, 1.470, 3.14, 4.27, 0.451),
    (476, 800.0, 73.01, 10.87, 0.501, 3.480, 4.58, 0.369),
];

fn db06_melt(r: &(u32, f64, f64, f64, f64, f64, f64, f64)) -> FluoriteMelt {
    let w = [r.2, 0.0, r.3, 0.0, 0.0, 0.0, r.4, r.5, r.6, 0.0];
    FluoriteMelt::from_wt(&w, 100.0, r.7 / atomic_weight(El::F).unwrap())
}

#[test]
fn fluorite_saturation_against_dolejs_and_bakers_own_melts() {
    // The glasses of Table 4 are fluorite-saturated by experiment: the equation's saturation index of each is ~0 (log10 of K X(CaO) X(F2O-1)^c), the
    // scatter of the paper's own regression. PRINTED (never loosened, never asserted); what is asserted is what the procedure guarantees.
    for (t_lo, t_hi) in [(799.0, 801.0), (949.0, 951.0)] {
        let rows: Vec<&_> = DB06_TABLE4.iter().filter(|r| r.1 > t_lo && r.1 < t_hi).collect();
        let q: Vec<f64> = rows.iter().map(|r| db06_melt(r).test(r.1 + 273.15).log_q).collect();
        let n = q.len() as f64;
        let mean = q.iter().sum::<f64>() / n;
        let rms = libm::sqrt(q.iter().map(|x| x * x).sum::<f64>() / n);
        let worst = q.iter().cloned().fold(0.0f64, |a, b| if b.abs() > a.abs() { b } else { a });
        println!("[fluorite] {} glasses at {:.0} C: log10 saturation index mean {mean:+.3}, rms {rms:.3}, worst {worst:+.3} (0 = on the isotherm; the index is in X(CaO) to the first power, so +-0.3 is a factor of 2 in CaO)", rows.len(), (t_lo + t_hi) / 2.0);
        println!("[fluorite]   within a factor of 2 in CaO (|index| <= 0.301): {}/{}", q.iter().filter(|x| x.abs() <= 0.301).count(), q.len());
    }
    // Table 5: the join solubilities, wt% CaF2 of the anhydrous melt, by aluminosity: Al/(Na+K) cation ratio -> measured at 800 and 950 C
    let (sio2_mol, alk) = (1.3227, 0.11504); // the haplogranite HPG-2 of Table 1, per 100 g: mol SiO2, mol Na2O + K2O
    for (label, ratio, m800, m950) in [("peralkaline", 0.824, 1.054, 2.90), ("subaluminous", 1.036, 0.822, 1.71), ("peraluminous", 1.219, 1.92, 3.57)] {
        let al2o3 = ratio * alk;
        let n0 = 2.0 * sio2_mol + 3.0 * al2o3 + alk;
        let e = 100.0 * alk * (ratio - 1.0) / n0;
        let w = {
            let m = FluoriteMelt { ca: 0.0, al: 2.0 * al2o3, na: alk, k: alk, o_anhydrous: n0, f: 0.0, mass_g: 100.0 };
            m.w_kj()
        };
        for (t, meas) in [(800.0, m800), (950.0, m950)] {
            let x = fluorite_join_x(t + 273.15, w * 1.0e3);
            let n = 0.5 * x * n0 / (1.0 - x);
            let wt = 100.0 * CaF2_G_MOL * n / (100.0 + CaF2_G_MOL * n);
            println!("[fluorite] join {label} (Al2O3exc {e:+.2}, W {w:.1} kJ) at {t:.0} C: model {wt:.3} wt% CaF2, measured {meas} -> {}", if (wt / meas).max(meas / wt) <= 1.3 { "inside x1.3" } else { "MISS" });
        }
    }
    // the domain: Table 4's glasses are inside it except those above Al2O3exc +1.13, where c = -0.92 Al2O3exc + 1.042 is negative (five of them, +1.2 to +1.5);
    // a basalt is not (Al2O3exc about +3)
    let outside: Vec<u32> = DB06_TABLE4.iter().filter(|r| !db06_melt(r).in_domain()).map(|r| r.0).collect();
    let above: Vec<u32> = DB06_TABLE4.iter().filter(|r| db06_melt(r).al2o3_exc() > FLUORITE_AL2O3_EXC.1).map(|r| r.0).collect();
    println!("[fluorite] Table 4 glasses outside the law's domain (c < 0): {outside:?}");
    assert_eq!(outside, above, "only the aluminosity puts a glass of Table 4 outside (none has under 0.31 wt% F)");
    assert!(outside.len() == 5 && outside.iter().all(|&r| db06_melt(DB06_TABLE4.iter().find(|x| x.0 == r).unwrap()).test(1073.15).c < 0.0));
    let basalt = FluoriteMelt::from_wt(&[50.0, 1.0, 15.0, 1.0, 8.0, 7.0, 10.0, 3.0, 1.0, 2.0], 100.0, 0.02);
    assert!(!basalt.in_domain() && basalt.excess_units(1473.15) == 0, "Al2O3exc {:+.2}", basalt.al2o3_exc());
    // fluorite takes no F from a melt below the lowest F of the experiments: a Ca-rich melt of 0.2 wt% F that the isotherm says is over the line keeps its F
    let thin = FluoriteMelt::from_wt(&[72.0, 0.1, 12.0, 0.0, 1.0, 0.1, 3.0, 3.5, 4.5, 6.0], 100.0, 0.2 / 18.998);
    println!("[fluorite] a melt of {:.2} wt% F, 3 wt% CaO at 800 C: index {:+.2}, domain {}", thin.f_wt(), thin.test(1073.15).log_q, thin.in_domain());
    assert!(thin.f_wt() < FLUORITE_F_WT_MIN && thin.excess_units(1073.15) == 0);
    // the guarantees: the solubility rises with T and the melt's Ca and F both raise the index
    let m = FluoriteMelt::from_wt(&[72.0, 0.1, 12.0, 0.0, 1.0, 0.1, 0.5, 3.5, 4.5, 6.0], 100.0, 0.02);
    let (a, b) = (m.test(1073.15), m.test(1173.15));
    assert!(b.x_join > a.x_join && b.log_q < a.log_q, "a hotter melt holds more fluorite");
    let more_f = FluoriteMelt { f: m.f * 2.0, ..m };
    let more_ca = FluoriteMelt { ca: m.ca * 2.0, ..m };
    assert!(more_f.test(1073.15).log_q > a.log_q && more_ca.test(1073.15).log_q > a.log_q);
    // the saturation line is where it says: the melt put on its x_cao_sat has index 0
    let on = FluoriteMelt { ca: a.x_cao_sat * m.anions(), ..m }.test(1073.15);
    assert!(on.log_q.abs() < 5e-3, "the isotherm is the isotherm ({:+.4})", on.log_q);
}

const CaF2_G_MOL: f64 = 78.075;

#[test]
fn fluorite_leaves_the_melt_in_whole_formula_units_down_to_its_line() {
    // a Ca-rich melt over the line: the take is the whole units that bring it to the isotherm, at most what it holds
    let mass = 1.0e9;
    let w = [70.0, 0.2, 13.0, 0.1, 1.5, 0.3, 1.2, 3.5, 4.0, 5.0];
    let f_mol = 3.0e-2 * mass / atomic_weight(El::F).unwrap();
    let m = FluoriteMelt::from_wt(&w, mass, f_mol);
    let t = 1073.15;
    let test = m.test(t);
    assert!(test.log_q > 0.0, "3 wt% F with 1.2 wt% CaO at 800 C is over the line ({:+.2})", test.log_q);
    let n = m.excess_units(t);
    assert!(n > 0 && (n as f64) <= m.ca.min(0.5 * m.f));
    assert!(m.less(n as f64).test(t).log_q >= 0.0, "the melt keeps at most one unit over the line");
    assert!(m.less(n as f64 + 1.0).test(t).log_q < 0.0, "and one more unit would cross it");
    println!("[fluorite] 3 wt% F, 1.2 wt% CaO at 800 C: index {:+.2}, {n} units of {:.2e} mol Ca, {:.2e} mol F: F left {:.2} wt% (the paper: 0.5-0.8 wt% F in a Ca-rich melt)", test.log_q, m.ca, m.f, 100.0 * (m.f - 2.0 * n as f64) * atomic_weight(El::F).unwrap() / mass);
    // below the line: nothing
    let dry = FluoriteMelt { f: m.f * 1.0e-3, ..m };
    assert_eq!(dry.excess_units(t), 0);
}
