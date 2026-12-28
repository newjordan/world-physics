use super::*;
use crate::world::cosmos::{Cosmos, Disc};
use crate::world::matter::{El, KG};

// Reference numbers come from the source files named per test:
// `tectonic-fluxes.md` (Bird 2003, Jagoutz & Kelemen 2015, Kelemen & Manning
// 2015, Plank & Manning 2019, Marty & Tolstikhin 1998 [abstract only],
// Burton et al. 2013), `ridge-crust.md` (McKenzie et al. 2005, Langmuir &
// Forsyth 2007), `plate-cooling.md` (Labrosse & Jaupart 2007, Jaupart,
// Labrosse & Mareschal 2007, Becker et al. 2009), `tp-vs-heat.md` and
// `climate.rs` (its own Earth).

fn near(a: f64, b: f64, tol: f64) -> bool {
    (a - b).abs() <= tol
}

fn rel(a: f64, b: f64) -> f64 {
    (a - b).abs() / b.abs()
}

fn within(x: f64, lo: f64, hi: f64) -> bool {
    x >= lo && x <= hi
}

fn ppm(p_bar: f64) -> f64 {
    p_bar / P0_BAR * 320.0
}

/// Earth's tectonics and its Earth-day fluxes at the present burial.
fn earth() -> (Spec, Tectonics, Fluxes) {
    let sp = Spec::earth();
    let t = Tectonics::new(&sp, 1.0);
    let w = walker_weathering(sp.planet, 1.0);
    let f = fluxes(&sp, &t, w(P0_BAR, climate::surface_temp_k(P0_BAR, 1.0)), 1.0);
    (sp, t, f)
}

// ---- Earth's plate boundaries ----------------------------------------------

#[test]
fn bird_histogram_is_birds_ridge() {
    // TF 1a: the histogram's lengths sum to the ridge's (the table prints 67,338
    // km; the file's own sum was 67,335; the 160-170 bin is empty there).
    let km: f64 = BIRD_RATE_BINS.iter().map(|b| b.2).sum();
    println!("histogram km {km} against Bird's {BIRD_RIDGE_KM}");
    assert!(rel(km, BIRD_RIDGE_KM) < 1.0e-3, "{km}");
    // Its mean, from bin mid-points (the bins are 10 mm/yr wide), is Bird's
    // mean velocity 46.6 (the file's own mean 46.62).
    let m = histogram_mean_mm_yr();
    println!("histogram mean {m:.2} mm/yr against Bird's {BIRD_RIDGE_MM_YR}");
    assert!(near(m, BIRD_RIDGE_MM_YR, 1.0), "{m}");
    // The divergent share Bird's area production implies (0.9589) is the
    // file's own divergent mean over the total mean, 44.68 / 46.6.
    let d = BIRD_RIDGE_DIVERGENT_MM_YR / BIRD_RIDGE_MM_YR;
    println!("divergent share {:.5} (Bird's table) against {d:.5} (the steps file's mean)", divergent_share());
    assert!(rel(divergent_share(), d) < 1.0e-3);
    // TF: 0.095348 m2/s = 3.009 km2/yr.
    assert!(near(bird_ridge_km2_yr(), 3.009, 5.0e-4));
    // Bird's subduction class: 0.086516 m2/s = 2.730 km2/yr over 51,310 km is
    // a convergent rate of 53.2 mm/yr (TF 3c: "mean convergent component 53.2").
    let sub = BIRD_SUB_M2_S * YEAR_S / 1.0e6;
    println!("Bird SUB {sub:.3} km2/yr, {:.1} mm/yr convergent", sub / BIRD_SUB_KM * 1.0e6);
    assert!(near(sub, 2.730, 5.0e-4));
    assert!(near(sub / BIRD_SUB_KM * 1.0e6, 53.2, 0.3));
    // K&M's subduction (44,500 km at 0.05 m/yr = 2.225 km2/yr) is the
    // geometry the carbon numbers use, 18% under Bird's class.
    println!("K&M subducted area {:.3} km2/yr, Bird's {sub:.3}", km_subducted_km2_yr());
    assert!(rel(km_subducted_km2_yr(), sub) < 0.25);
}

#[test]
fn earth_ridge_by_the_cooling_law_against_bird_and_the_crust() {
    let (_, t, _) = earth();
    let (s_lo, s_mid, s_hi) = JLM_S_KM2_YR;
    println!(
        "Earth: ridge {:.0} km (Bird {BIRD_RIDGE_KM}), full rate {:.1} mm/yr (Bird {BIRD_RIDGE_MM_YR}), S {:.3} km2/yr (Bird {:.3}; sources {s_lo}-{s_hi}, Jaupart {s_mid}), tau_m {:.1} Myr, T_P {:.0} C, crust {:.3} km, {:.2} km3/yr",
        t.ridge_km, t.full_rate_mm_yr, t.area_km2_yr, bird_ridge_km2_yr(), t.tau_m_myr, t.t_p_c, t.crust_km, t.crust_km3_yr
    );
    // Ridge length is still Bird's (a judgment: it scales with the radius).
    assert!(near(t.ridge_km, BIRD_RIDGE_KM, 1.0e-6));
    // MOVED (was: full rate == Bird's 46.6 mm/yr and area == Bird's 3.009
    // km2/yr to 1e-9). The area is now the cooling law's S for Earth's 29 TW,
    // 3.09e14 m2 and 1333 C: inside the sources' own spread of the sea floor's
    // production (Jaupart p. 18, 2.85-3.45 km2/yr) and within 5% of the 3.34
    // Jaupart adopts, with tau_m at his and Becker's 180 +/- 5 Myr. Bird's ridge
    // class (3.009) is inside the same spread, 14% under the law's S.
    assert!(near(t.area_km2_yr, earth_production_km2_yr(), 1.0e-12));
    assert!(within(t.area_km2_yr, s_lo, s_hi), "S {}", t.area_km2_yr);
    assert!(rel(t.area_km2_yr, s_mid) < 0.05, "S {}", t.area_km2_yr);
    assert!(near(t.tau_m_myr, LJ_TAU_MAX_MYR, 5.0), "tau_m {}", t.tau_m_myr);
    assert!(within(bird_ridge_km2_yr(), s_lo, s_hi));
    // The mean rate is that S over Bird's ridge; the rates the sources' spread
    // of S implies over Bird's ridge hold Bird's 46.6 and ours.
    let u_of = |s: f64| s / (BIRD_RIDGE_KM * divergent_share()) * 1.0e6;
    println!("rates the sources' S imply: {:.1}-{:.1} mm/yr", u_of(s_lo), u_of(s_hi));
    assert!(within(BIRD_RIDGE_MM_YR, u_of(s_lo), u_of(s_hi)));
    assert!(within(t.full_rate_mm_yr, u_of(s_lo), u_of(s_hi)), "rate {}", t.full_rate_mm_yr);
    assert!(near(t.full_rate_mm_yr, earth_full_rate_mm_yr(), 1.0e-9));
    // McKenzie et al. 2005 p. 342/344: T_P 1315 C generates 7.0 km, and the
    // observed crust is 7.1 +/- 0.8 km.
    assert!(near(t.t_p_c, MCKENZIE_T_P_C, 1.0e-9));
    assert!(near(t.crust_km, 7.0, 0.1), "crust {}", t.crust_km);
    assert!(within(t.crust_km, MCKENZIE_CRUST_KM.0 - MCKENZIE_CRUST_KM.1, MCKENZIE_CRUST_KM.0 + MCKENZIE_CRUST_KM.1));
    // The production is S x the thickness. MOVED (was: inside Bird's area x
    // 6.0-7.1 km = 18.1-21.4 km3/yr): the law's S is 14% over Bird's, so the
    // production is 24.2, 13% over that bracket and 27% over the review's
    // 18-19 (Jagoutz & Kelemen p. 390). The bracket now is the sources' S
    // spread times the two thicknesses (Langmuir & Forsyth 6.0, McKenzie 7.1).
    // White, Crisp & Spera 2006 give per 100 km of ridge and no global total,
    // so they are not a benchmark.
    let (lo, hi) = (s_lo * LF_CRUST_KM, s_hi * MCKENZIE_CRUST_KM.0);
    println!(
        "Earth crust {:.2} km3/yr; bracket {lo:.1}-{hi:.1} (Bird's S: {:.1}-{:.1}); review {:?}; {:+.0}% against the review's upper 19",
        t.crust_km3_yr,
        bird_ridge_km2_yr() * LF_CRUST_KM,
        bird_ridge_km2_yr() * MCKENZIE_CRUST_KM.0,
        JK_CRUST_KM3_YR,
        100.0 * (t.crust_km3_yr / JK_CRUST_KM3_YR.1 - 1.0)
    );
    assert!(near(t.crust_km3_yr, t.area_km2_yr * t.crust_km, 1.0e-12));
    assert!(within(t.crust_km3_yr, lo, hi), "{}", t.crust_km3_yr);
    assert!(near(bird_ridge_km2_yr() * LF_CRUST_KM, 18.1, 0.05) && near(bird_ridge_km2_yr() * MCKENZIE_CRUST_KM.0, 21.4, 0.05));
    // The crust's mass and the mantle it takes the melt from.
    assert!(rel(t.crust_kg_yr, t.crust_km3_yr * 1.0e9 * ridge::RHO_CRUST) < 1.0e-12);
    assert!(t.mantle_kg_yr > 10.0 * t.crust_kg_yr, "F is {} of the column", t.mean_f);
    // Arc magma on Earth: 186 km3/km/Myr (Jicha & Jagoutz mid) over K&M's
    // trench is inside Jicha & Jagoutz's own 6.8-9.8 km3/yr (TF 2c) and the
    // span of the sources' global values, 0.9 (Reymer & Schubert) to 14
    // km3/yr (Jagoutz & Schmidt 11-14).
    let ktr = KM_TRENCH_KM * 1.0e-6;
    println!(
        "arc magma {:.2} km3/yr; Jicha & Jagoutz {:.1}-{:.1}; Clift {:.1}-{:.1}; Reymer & Schubert {:.1}-{:.1}",
        t.arc_km3_yr,
        JICHA_ARC_KM3_KM_MYR.0 * ktr,
        JICHA_ARC_KM3_KM_MYR.1 * ktr,
        CLIFT_ARC_KM3_KM_MYR.0 * ktr,
        CLIFT_ARC_KM3_KM_MYR.1 * ktr,
        REYMER_ARC_KM3_KM_MYR.0 * ktr,
        REYMER_ARC_KM3_KM_MYR.1 * ktr
    );
    assert!(within(t.arc_km3_yr, JICHA_ARC_KM3_KM_MYR.0 * ktr, JICHA_ARC_KM3_KM_MYR.1 * ktr));
    assert!(within(t.arc_km3_yr, REYMER_ARC_KM3_KM_MYR.0 * ktr, 14.0));
    // The convergence is K&M's 0.05 m/yr.
    assert!(near(t.convergence_mm_yr, 50.0, 1.0e-9));
}

#[test]
fn the_half_space_cooling_law_is_labrosse_and_jauparts_on_earth() {
    // `plate-cooling.md` sec 0, 2b, 2c, 3: a triangular age distribution
    // dA/dtau = S (1 - tau/tau_m) over half-space cooling, q = k T_M /
    // sqrt(pi kappa tau), gives Q_oc = (4/3) S k T_M sqrt(tau_m / (pi kappa)),
    // A = S tau_m / 2.
    let (_, t, _) = earth();
    let q = 1.0e12 * JLM_OCEAN_PLATE_TW;
    assert!(near(t.ocean_heat_tw, JLM_OCEAN_PLATE_TW, 1.0e-9));
    assert!(near(ocean_heat_share(), 29.0 / 46.0, 1.0e-15));
    assert!(near(t.t_m_c, LJ_T_M_C, 1.0e-9));
    assert!(near(t.ocean_area_km2, LJ_OCEAN_AREA_M2 * 1.0e-6, 1.0e-3));
    // The inverse is the forward law's: S and tau_m put back in give 29 TW.
    let (s_m2, tau_s) = (t.area_km2_yr * 1.0e6 / YEAR_S, t.tau_m_myr * 1.0e6 * YEAR_S);
    let back = 4.0 / 3.0 * s_m2 * LJ_K_W_M_K * LJ_T_M_C * sqrt(tau_s / (PI * LJ_KAPPA_M2_S));
    println!("Earth: S {:.3} km2/yr, tau_m {:.1} Myr, forward Q {:.3} TW (input 29), mean flux {:.1} mW/m2", t.area_km2_yr, t.tau_m_myr, back * 1.0e-12, q / (LJ_OCEAN_AREA_M2) * 1.0e3);
    assert!(rel(back, q) < 1.0e-12);
    assert!(rel(0.5 * s_m2 * tau_s, LJ_OCEAN_AREA_M2) < 1.0e-12);
    // Labrosse & Jaupart's own printout: their inputs give 28.96 TW and
    // S = 3.43 km2/yr (DERIVED in the source file; 3.44 at 29 TW).
    let s_28_96 = plate_production_m2_s(28.96e12, LJ_OCEAN_AREA_M2, LJ_T_M_C) * YEAR_S * 1.0e-6;
    assert!(near(s_28_96, 3.43, 0.01), "{s_28_96}");
    assert!(near(t.area_km2_yr, 3.44, 0.01));
    // The mean oceanic flux is Jaupart's Table 12 (94 mW/m2) to 1%.
    assert!(rel(q / LJ_OCEAN_AREA_M2 * 1.0e3, JLM_OCEAN_FLUX_MW_M2) < 0.01);
    // The law's own scalings (sec 0): fixed area, Q goes as sqrt(S), so S as
    // Q^2; S as 1/A at fixed Q; S as 1/T_M^2; tau_m = 2 A / S.
    let s0 = plate_production_m2_s(q, LJ_OCEAN_AREA_M2, LJ_T_M_C);
    assert!(near(plate_production_m2_s(2.0 * q, LJ_OCEAN_AREA_M2, LJ_T_M_C) / s0, 4.0, 1.0e-12));
    assert!(near(plate_production_m2_s(q, 2.0 * LJ_OCEAN_AREA_M2, LJ_T_M_C) / s0, 0.5, 1.0e-12));
    assert!(near(plate_production_m2_s(q, LJ_OCEAN_AREA_M2, 2.0 * LJ_T_M_C) / s0, 0.25, 1.0e-12));
    assert!(near(max_age_myr(s0, LJ_OCEAN_AREA_M2), t.tau_m_myr, 1.0e-9));
    // Jaupart p. 52: at a fixed ocean, more heat loss is a younger sea floor
    // (shorter tau_m) made faster.
    let sp = Spec::earth();
    let (a, b, c) = (Tectonics::new(&sp, 0.6), Tectonics::new(&sp, 1.0), Tectonics::new(&sp, 1.5));
    println!("tau_m at heat 0.6 / 1 / 1.5: {:.0} / {:.0} / {:.0} Myr; S {:.2} / {:.2} / {:.2}", a.tau_m_myr, b.tau_m_myr, c.tau_m_myr, a.area_km2_yr, b.area_km2_yr, c.area_km2_yr);
    assert!(a.tau_m_myr > b.tau_m_myr && b.tau_m_myr > c.tau_m_myr);
    assert!(a.area_km2_yr < b.area_km2_yr && b.area_km2_yr < c.area_km2_yr);
}

#[test]
fn the_1350_anchor_of_ridge_rs_makes_too_much_crust_for_earth() {
    // ridge.rs's T_AMBIENT_EARTH_C (Korenaga's 1350 C) gives 9.3 km of crust
    // under Katz's melting, over the observed 7.1 +/- 0.8 km by 2.7 sigma;
    // Earth's production would be 28 km3/yr, over the sourced bracket. Why this
    // module anchors on McKenzie's 1315 C (module doc, judgments).
    let set = ridge::Settings::default();
    let h = ridge::crust_km(ridge::T_AMBIENT_EARTH_C, ridge::H2O_MOR_PPM, &set);
    let v = bird_ridge_km2_yr() * h;
    println!("1350 C: {h:.2} km, {v:.1} km3/yr");
    assert!(h > MCKENZIE_CRUST_KM.0 + 2.0 * MCKENZIE_CRUST_KM.1);
    assert!(v > bird_ridge_km2_yr() * MCKENZIE_CRUST_KM.0);
}

// ---- Earth's carbon fluxes ---------------------------------------------------

#[test]
fn earth_outgassing_against_the_sources() {
    let (_, _, f) = earth();
    let mt = mol_to_mt_c;
    let co2 = 44.0095 / 12.011;
    println!(
        "Earth, Mt C/yr: ridge {:.1}, plume {:.1}, arc {:.1} (wedge {:.1}, slab {:.1}), metamorphic {:.1}; out {:.1} = {:.3e} mol/yr",
        mt(f.ridge),
        mt(f.plume),
        mt(f.arc()),
        mt(f.arc_mantle),
        mt(f.arc_slab),
        mt(f.metamorphic),
        mt(f.out()),
        f.out()
    );
    // Ridge: the calibration sits at Marty & Tolstikhin's 2.2e12 mol/yr (not a
    // test: it is the input), and is inside the other sources' own ranges:
    // K&M 8-42 Mt C/yr (ridges and ocean islands) and Burton's 97 +/- 40 Mt CO2.
    assert!(near(f.ridge, MT_RIDGE_MOL_YR, 1.0e6));
    assert!(within(f.ridge, MT_RIDGE_MOL_YR - MT_RIDGE_SIGMA_MOL_YR, MT_RIDGE_MOL_YR + MT_RIDGE_SIGMA_MOL_YR));
    assert!(within(mt(f.ridge), KM_RIDGE_OI_MT_C.0, KM_RIDGE_OI_MT_C.1));
    assert!(within(mt(f.ridge) * co2, BURTON_MOR_MT_CO2.0 - BURTON_MOR_MT_CO2.1, BURTON_MOR_MT_CO2.0 + BURTON_MOR_MT_CO2.1));
    // P&M's MORB 16 Mt C/yr is the same flux 1.65 x lower: inside M&T's 1 sigma
    // (1.3e12 mol/yr = 15.6 Mt C/yr).
    assert!(mt(f.ridge) / PM_MORB_MT_C < 2.0);
    // Plume: M&T "<= 3e12", and K&M's "10-100% of the ridge flux".
    assert!(f.plume <= MT_PLUME_MAX_MOL_YR);
    assert!(within(f.plume / f.ridge, KM_PLUME_SHARE.0, KM_PLUME_SHARE.1));
    // Arc: K&M's 18-43 Mt C/yr to the air at arc volcanoes, M&T's 2.5e12.
    assert!(within(mt(f.arc()), KM_ARC_AIR_MT_C.0, KM_ARC_AIR_MT_C.1));
    assert!(rel(f.arc(), MT_ARC_MOL_YR) < 0.05, "arc {:.3e}", f.arc());
    // M&T: about 80% of the arc's carbon is the slab's.
    assert!(near(f.arc_slab / f.arc(), MT_ARC_FROM_SLAB, 1.0e-12));
    // P&M: arcs are 27 (+23/-16)% of the input; the slab's part of ours is
    // inside that span.
    let share = f.arc_slab / f.into_slab();
    println!("arc (slab part) / carbon in: {share:.2}; P&M 0.27 (+0.23/-0.16)");
    assert!(within(share, 0.27 - 0.16, 0.27 + 0.23));
    // The whole: P&M's 79 +/- 9 Mt C/yr, the sum of K&M's three outputs (30-97),
    // M&T's global 4-10e12 mol/yr, and the thermostat's present Earth
    // (Royer et al. 2014: Fmc(0) = Fwsi(0) = 6.67e12 mol/yr).
    assert!(within(mt(f.out()), PM_OUT_MT_C.0 - PM_OUT_MT_C.1, PM_OUT_MT_C.0 + PM_OUT_MT_C.1));
    let km_sum = (KM_ARC_AIR_MT_C.0 + KM_ARC_DIFFUSE_MT_C.0 + KM_RIDGE_OI_MT_C.0, KM_ARC_AIR_MT_C.1 + KM_ARC_DIFFUSE_MT_C.1 + KM_RIDGE_OI_MT_C.1);
    assert!(within(mt(f.out()), km_sum.0, km_sum.1));
    assert!(within(f.out(), MT_GLOBAL_MOL_YR.0, MT_GLOBAL_MOL_YR.2));
    assert!(rel(f.out(), W0_MOL_YR) < 0.01, "{:.4e} against {:.4e}", f.out(), W0_MOL_YR);
    // Burton's 540 Mt CO2/yr of subaerial volcanoes is NOT reproduced: ours is
    // far under it (K&M's SI critiques it as too high), so it is not asserted.
    println!("all outgassing here {:.0} Mt CO2/yr; Burton's {BURTON_SUBAERIAL_MT_CO2} subaerial alone", mt(f.out()) * co2);
}

#[test]
fn earth_carbon_in_and_out_at_subduction() {
    let (_, _, f) = earth();
    let mt = mol_to_mt_c;
    let (aoc, sed, outer, inn) = (mt(f.aoc), mt(f.sediment), mt(f.outer_rise), mt(f.into_slab()));
    println!("in, Mt C/yr: altered crust {aoc:.1}, sediment {sed:.1}, outer rise {outer:.1} = {inn:.1} (K&M 40-66; P&M 82 +/- 14)");
    // K&M: AOC 22-29, sediments 13-23, outer rise 4-15, total 40-66 (table).
    assert!(within(aoc, KM_AOC_MT_C.0, KM_AOC_MT_C.1));
    assert!(within(sed, KM_SED_MT_C.0, KM_SED_MT_C.1));
    assert!(within(outer, KM_OUTER_RISE_MT_C.0, KM_OUTER_RISE_MT_C.1));
    assert!(within(inn, KM_IN_MT_C.0, KM_IN_MT_C.1));
    // P&M's input (68-96) is higher than ours: their sediment is 57-60, K&M's
    // 13-23; we are on K&M's side and say so.
    assert!(inn < PM_IN_MT_C.0 - PM_IN_MT_C.1);
    // The altered crust's carbon is inside K&M's 500-600 ppm.
    assert!(within(AOC_PPM_C, KM_AOC_PPM_C.0, KM_AOC_PPM_C.1));
    // Out: K&M's total outputs from subduction zones, 14-66; what the slab
    // gives the air (arc slab part and metamorphic), and what goes deep
    // (0.0001-52) or is left in the lithosphere (0-47).
    let out = mt(f.arc_slab + f.metamorphic);
    let deep = mt(f.deep);
    let kept = inn - out - deep;
    println!("out of the slab to the air {out:.1} (K&M total outputs 14-66), deep {deep:.1} (0.0001-52), stored {kept:.1} (0-47)");
    assert!(within(out, KM_OUT_MT_C.0, KM_OUT_MT_C.1));
    assert!(within(deep, 0.0001, 52.0));
    assert!(within(kept, 0.0, 47.0));
    // The shares sum under one: nothing is made in the slab.
    assert!(ARC_SLAB_SHARE + META_SHARE + DEEP_SHARE < 1.0);
    assert!(near((out + deep + kept) / inn, 1.0, 1.0e-12));
}

// ---- The ledger ---------------------------------------------------------------

#[test]
fn the_carbon_book_is_exact_and_every_stock_moves_by_its_flows() {
    let sp = Spec::earth();
    let w = walker_weathering(sp.planet, 1.0);
    let rows = run_epochs(&sp, &vec![(4600.0, 1.0, 1.0); 24], EPOCH_YEARS, &w).expect("Earth's book closes");
    assert_eq!(rows.len(), 24);
    // Every epoch's three stocks sum to the same whole moles.
    let start = Carbon::new(&sp);
    for r in &rows {
        assert!(r.book_ok);
        assert_eq!(r.mantle_mol + r.slab_mol + r.surface_mol, start.book_at_start(), "epoch {}", r.epoch);
    }
    // Each stock changed by exactly what moved (whole moles).
    let (m0, s0, f0) = (start.mantle_mol, start.slab_mol, start.surface_mol());
    let mut mv = Moved::default();
    for r in &rows {
        let m = r.moved;
        mv.ridge += m.ridge;
        mv.plume += m.plume;
        mv.arc_mantle += m.arc_mantle;
        mv.arc_slab += m.arc_slab;
        mv.metamorphic += m.metamorphic;
        mv.aoc += m.aoc;
        mv.sediment += m.sediment;
        mv.outer_rise += m.outer_rise;
        mv.deep += m.deep;
    }
    let last = rows.last().unwrap();
    assert_eq!(last.mantle_mol, m0 - mv.ridge - mv.plume - mv.arc_mantle + mv.deep);
    assert_eq!(last.slab_mol, s0 + mv.into_slab() - mv.arc_slab - mv.metamorphic - mv.deep);
    assert_eq!(last.surface_mol, f0 + mv.out() - mv.into_slab());
    let per_yr = |m: Mol| mol_to_mt_c(m as f64 / 4.8e8);
    println!(
        "480 Myr of Earth, Mt C/yr: mantle {:+.1}, slab {:+.1}, surface {:+.1} (out {:.1}, in {:.1})",
        per_yr(last.mantle_mol - m0),
        per_yr(last.slab_mol - s0),
        per_yr(last.surface_mol - f0),
        per_yr(mv.out()),
        per_yr(mv.into_slab())
    );
    // Nothing is made: a one-mole tamper is caught.
    let mut c = Carbon::new(&sp);
    assert_eq!(c.same(), Ok(()));
    c.slab_mol += 1;
    assert_eq!(c.same(), Err(1));
    c.slab_mol -= 1;
    c.th.air_co2_mol -= 3;
    assert_eq!(c.same(), Err(-3));
}

#[test]
fn weathering_is_an_input_closure() {
    let sp = Spec::earth();
    // A bare number (no climate feedback): bury nothing for 20 Myr and the
    // surface gains what comes up less what goes down, exactly.
    let none = |_p: f64, _t: f64| 0.0;
    let rows = run_epochs(&sp, &[(4600.0, 1.0, 1.0)], EPOCH_YEARS, &none).unwrap();
    let r = &rows[0];
    let surf0 = Carbon::new(&sp).surface_mol();
    assert_eq!(r.surface_mol - surf0, r.moved.out() - r.moved.into_slab());
    assert_eq!(r.moved.weathering, 0);
    println!("no burial for 20 Myr: {:.0} ppm", ppm(r.p_co2_bar));
    assert!(r.p_co2_bar > 10.0 * P0_BAR, "no burial: the CO2 piles up ({} ppm)", ppm(r.p_co2_bar));
    // The thermostat closes on the closure: twice the land (twice the
    // weathering at any CO2 and T) settles colder and thinner in CO2, half the
    // land warmer and richer.
    let t = Tectonics::new(&sp, 1.0);
    let at = |land: f64| steady_state(&sp, &t, 1.0, &walker_weathering(sp.planet, land)).expect("balances");
    let (a, b, c) = (at(0.5), at(1.0), at(2.0));
    println!("land 0.5 / 1 / 2: {:.0} / {:.0} / {:.0} ppm, {:.2} / {:.2} / {:.2} K", ppm(a.p_co2_bar), ppm(b.p_co2_bar), ppm(c.p_co2_bar), a.t_k, b.t_k, c.t_k);
    assert!(a.p_co2_bar > b.p_co2_bar && b.p_co2_bar > c.p_co2_bar);
    assert!(a.t_k > b.t_k && b.t_k > c.t_k);
    // And the run follows it: 20 Myr under half the land ends near its steady
    // state (the response is some 1e5-1e6 yr).
    let half = walker_weathering(sp.planet, 0.5);
    let run = run_epochs(&sp, &[(4600.0, 1.0, 1.0)], EPOCH_YEARS, &half).unwrap();
    println!("half the land, 20 Myr: {:.0} ppm, {:.2} K; steady {:.0} ppm, {:.2} K", ppm(run[0].p_co2_bar), run[0].t_k, ppm(a.p_co2_bar), a.t_k);
    assert!(rel(run[0].p_co2_bar, a.p_co2_bar) < 0.02);
    assert!(run[0].book_ok);
}

// ---- The climate -----------------------------------------------------------------

#[test]
fn earth_under_its_own_fluxes_stays_where_climate_rs_puts_it() {
    let (sp, t, _) = earth();
    let w = walker_weathering(sp.planet, 1.0);
    let s = steady_state(&sp, &t, 1.0, &w).expect("Earth balances");
    let reference = climate::surface_temp_k(P0_BAR, 1.0);
    println!(
        "Earth steady under the tectonic fluxes: {:.1} ppm, {:.3} K; climate.rs: 320 ppm, {:.3} K (C&K: 15 C = {:.2} K, fit error {} K)",
        ppm(s.p_co2_bar),
        s.t_k,
        reference,
        climate::T0_EARTH_K,
        climate::FIT_ERR_K
    );
    // climate.rs's own tests: present Earth sits at 287.9 K (C&K's 15 degC
    // within the fit's 0.5 K), inside the fit, not frozen.
    assert!(s.in_fit && !s.frozen);
    assert!(near(s.t_k, climate::T0_EARTH_K, climate::FIT_ERR_K), "T {}", s.t_k);
    assert!(near(s.t_k, reference, 0.1));
    assert!(rel(s.p_co2_bar, P0_BAR) < 0.02);
    // climate.rs's own thermostat, given this total outgassing, settles at the
    // same CO2 (the two close on the same law).
    let f = fluxes(&sp, &t, w(s.p_co2_bar, s.t_k), 1.0);
    let mut th = Thermostat::earth();
    th.outgas_scale = f.out() / climate::V0_MOL_YR;
    let ts = th.steady_state().unwrap();
    assert!(rel(ts.p_co2_bar, s.p_co2_bar) < 1.0e-6, "{} vs {}", ts.p_co2_bar, s.p_co2_bar);
    // A run sits there: 20 Myr from 320 ppm.
    let rows = run_epochs(&sp, &[(4600.0, 1.0, 1.0)], EPOCH_YEARS, &w).unwrap();
    println!("20 Myr: {:.1} ppm, {:.3} K", ppm(rows[0].p_co2_bar), rows[0].t_k);
    assert!(rel(rows[0].p_co2_bar, s.p_co2_bar) < 5.0e-3);
    assert!(near(rows[0].t_k, s.t_k, 0.02));
    assert!(rows[0].book_ok);
}

// ---- The scaling laws --------------------------------------------------------------

#[test]
fn a_planet_scales_from_earth_by_its_heat_and_its_size() {
    let sp = Spec::earth();
    let e = Tectonics::new(&sp, 1.0);
    // Heat: the ambient T_P follows ridge.rs's law (Korenaga: heat^(1/6.52)).
    for h in [0.5, 0.8, 1.25, 1.6] {
        let t = Tectonics::new(&sp, h);
        let law = ridge::ambient_t_p_c(1000.0 * h) / ridge::ambient_t_p_c(1000.0);
        assert!(near(t.t_p_c / e.t_p_c, law, 1.0e-12), "heat {h}");
        // The cooling law: S = (3 Q / (4 k T_M))^2 pi kappa / (2 A), Q = 46 TW
        // x heat x R^2 x the oceans' share, T_M following T_P: at R = 1,
        // S and the rate go as heat^(2 - 2/6.52) (MOVED: were linear in heat),
        // and so does the subducted area; tau_m goes as its inverse.
        let p = 2.0 - 2.0 / ridge::HEAT_EXPONENT;
        let hp = pow(h, p);
        assert!(near(t.t_m_c / e.t_m_c, t.t_p_c / e.t_p_c, 1.0e-12));
        assert!(near(t.ocean_heat_tw / e.ocean_heat_tw, h, 1.0e-12));
        assert!(near(t.full_rate_mm_yr / e.full_rate_mm_yr, hp, 1.0e-12));
        assert!(near(t.area_km2_yr / e.area_km2_yr, hp, 1.0e-12));
        assert!(near(t.subducted_km2_yr / e.subducted_km2_yr, hp, 1.0e-12));
        assert!(near(t.tau_m_myr * hp / e.tau_m_myr, 1.0, 1.0e-12));
    }
    // A hotter mantle melts more (thicker crust, more crust a year).
    let (a, b, c) = (Tectonics::new(&sp, 0.6), Tectonics::new(&sp, 1.0), Tectonics::new(&sp, 1.4));
    assert!(a.crust_km < b.crust_km && b.crust_km < c.crust_km);
    assert!(a.crust_km3_yr < b.crust_km3_yr && b.crust_km3_yr < c.crust_km3_yr);
    assert!(a.t_p_c < b.t_p_c && b.t_p_c < c.t_p_c);
    // Size: ridge and trench length follow the radius, the area production its square.
    let mut big = sp.clone();
    big.planet.area = 1.44;
    let t = Tectonics::new(&big, 1.0);
    assert!(near(t.ridge_km / e.ridge_km, 1.2, 1.0e-12));
    assert!(near(t.trench_km / e.trench_km, 1.2, 1.0e-12));
    assert!(near(t.full_rate_mm_yr / e.full_rate_mm_yr, 1.2, 1.0e-12));
    assert!(near(t.area_km2_yr / e.area_km2_yr, 1.44, 1.0e-12));
    // The ocean's area and heat go with the surface, so tau_m does not change.
    assert!(near(t.ocean_area_km2 / e.ocean_area_km2, 1.44, 1.0e-12));
    assert!(near(t.tau_m_myr, e.tau_m_myr, 1.0e-9));
    // Bird's histogram scales with it (its rates by full rate / 46.6, so its
    // mean is this planet's rate) and keeps its shape.
    let (mut s, mut l) = (0.0, 0.0);
    for (a, b, km) in t.rate_bins() {
        s += 0.5 * (a + b) * km;
        l += km;
    }
    assert!(near(s / l, histogram_mean_mm_yr() * t.full_rate_mm_yr / BIRD_RIDGE_MM_YR, 1.0e-9));
    assert!(rel(s / l, t.full_rate_mm_yr) < 0.03, "{} vs {}", s / l, t.full_rate_mm_yr);
    assert!(near(l, BIRD_RATE_BINS.iter().map(|x| x.2).sum::<f64>() * 1.2, 1.0e-6));
    // No heat, no plates.
    assert!(Tectonics::new(&sp, 0.0).area_km2_yr < 1.0e-3 * e.area_km2_yr);
}

#[test]
fn the_ridge_carries_the_carbon_of_the_planets_own_mantle() {
    let sp = Spec::earth();
    let t = Tectonics::new(&sp, 1.0);
    let w = 6.67e12;
    let f1 = fluxes(&sp, &t, w, 1.0);
    // Half the mantle's carbon left: half the ridge, plume and wedge carbon;
    // the slab's does not change.
    let f2 = fluxes(&sp, &t, w, 0.5);
    assert!(near(f2.ridge / f1.ridge, 0.5, 1.0e-12));
    assert!(near(f2.plume / f1.plume, 0.5, 1.0e-12));
    assert_eq!(f2.aoc, f1.aoc);
    assert_eq!(f2.arc_slab, f1.arc_slab);
    // A mantle twice as rich in carbon: twice the ridge's.
    let mut rich = sp.clone();
    rich.c_src_mol_kg *= 2.0;
    assert!(near(fluxes(&rich, &t, w, 1.0).ridge / f1.ridge, 2.0, 1.0e-12));
    // The sediment follows the burial.
    assert!(near(fluxes(&sp, &t, 2.0 * w, 1.0).sediment / f1.sediment, 2.0, 1.0e-12));
    // The mantle store in a run drains by what the ridges take less what comes
    // back, a small share of it in 20 Myr.
    let wl = walker_weathering(sp.planet, 1.0);
    let r = run_epochs(&sp, &[(4600.0, 1.0, 1.0)], EPOCH_YEARS, &wl).unwrap();
    let drained = sp.mantle_c_mol - r[0].mantle_mol;
    println!(
        "Earth's mantle {:.3e} mol of carbon ({:.0} ppm C of {:.2e} kg), drained {:.3e} mol in 20 Myr; source {:.1} ppm C",
        sp.mantle_c_mol as f64,
        sp.mantle_c_mol as f64 * c_weight() / 1000.0 / sp.mantle_kg * 1.0e6,
        sp.mantle_kg,
        drained as f64,
        sp.c_src_mol_kg * c_weight() * 1000.0
    );
    assert!(drained > 0 && (drained as f64) < 1.0e-3 * sp.mantle_c_mol as f64);
}

// ---- Seed 22 -----------------------------------------------------------------------

#[test]
fn seed_22_planet_per_epoch() {
    let c = Cosmos::of_with(22, Disc::Sossi2022);
    let h = &c.home;
    let (sp, rows) = run_cosmos(&c, 24, 1.0).expect("seed 22's book closes");
    println!(
        "seed 22 (Sossi disc): {:.2} Earths, radius {:.3}, g {:.3}, heat now {:.3} of ours, star age {} Myr; mantle {:.3e} kg, its carbon {:.3e} mol ({:.0} ppm C), {:.3} x our cloud's; source {:.1} ppm C",
        h.mass as f64 / 1000.0,
        h.radius as f64 / 1000.0,
        sp.planet.gravity,
        sp.planet.heat,
        c.star.age,
        sp.mantle_kg,
        sp.mantle_c_mol as f64,
        sp.mantle_c_mol as f64 * c_weight() / 1000.0 / sp.mantle_kg * 1.0e6,
        sp.richness,
        sp.c_src_mol_kg * c_weight() * 1000.0
    );
    println!("epoch   age  heat  T_P  T_M | Q_oc TW  S km2/yr tau_m Myr | ridge km u mm/yr crust km km3/yr | arc km3/yr conv mm/yr | CO2 out / in mol/yr   | T K    pCO2 ppm  (steady K, ppm)");
    for r in &rows {
        let t = &r.tect;
        let st = r.steady.map_or((f64::NAN, f64::NAN), |s| (s.t_k, ppm(s.p_co2_bar)));
        println!(
            "{:5} {:5.0} {:5.3} {:5.0} {:5.0} | {:6.1} {:8.3} {:8.1} | {:8.0} {:7.1} {:8.2} {:6.1} | {:8.2} {:8.1} | {:.3e} {:.3e} | {:6.2} {:8.1}  ({:.2}, {:.1})",
            r.epoch,
            r.age_myr,
            t.heat,
            t.t_p_c,
            t.t_m_c,
            t.ocean_heat_tw,
            t.area_km2_yr,
            t.tau_m_myr,
            t.ridge_km,
            t.full_rate_mm_yr,
            t.crust_km,
            t.crust_km3_yr,
            t.arc_km3_yr,
            t.convergence_mm_yr,
            r.flux.out(),
            r.flux.into_slab(),
            r.t_k,
            ppm(r.p_co2_bar),
            st.0,
            st.1
        );
    }
    let l = rows.last().unwrap();
    println!(
        "last epoch, mol/yr: ridge {:.3e} plume {:.3e} arc {:.3e} metamorphic {:.3e}; in: altered crust {:.3e} sediment {:.3e} outer rise {:.3e}; weathering {:.3e}; climate.rs's old outgassing law V0 x heat x area gave {:.3e}",
        l.flux.ridge,
        l.flux.plume,
        l.flux.arc(),
        l.flux.metamorphic,
        l.flux.aoc,
        l.flux.sediment,
        l.flux.outer_rise,
        l.flux.weathering,
        climate::V0_MOL_YR * sp.planet.heat * sp.planet.area
    );
    // The planet's own mantle: the cosmos's silicate carbon, in whole moles.
    let body = &c.bodies[h.index];
    let stock = mantle::silicate_stock(body)[El::C as usize] as f64 * KG as f64 * 1000.0 / c_weight();
    assert!(rel(sp.mantle_c_mol as f64, stock) < 1.0e-12);
    assert!(rel(sp.mantle_kg, body.mantle() as f64 * KG as f64) < 1.0e-12);
    assert!(rows.iter().all(|r| r.book_ok));
    for r in &rows {
        let t = &r.tect;
        assert!(t.ridge_km > 0.0 && t.full_rate_mm_yr > 0.0 && t.crust_km > 0.0 && t.crust_km3_yr > 0.0);
        assert!(r.flux.out().is_finite() && r.flux.out() > 0.0 && r.flux.into_slab() > 0.0);
        assert!(r.t_k > climate::FIT_T_MIN_K && r.t_k < climate::FIT_T_MAX_K, "epoch {} T {}", r.epoch, r.t_k);
        assert!(r.p_co2_bar > 0.0 && r.p_co2_bar < climate::FIT_P_MAX_BAR);
    }
    // Its heat declines toward now, and so do its plates, its crust and what
    // they make.
    assert!(rows[0].tect.heat > rows[23].tect.heat);
    assert!(rows[0].tect.crust_km3_yr > rows[23].tect.crust_km3_yr);
    // The sea floor is made faster and lives shorter while the heat is higher.
    assert!(rows[0].tect.area_km2_yr > rows[23].tect.area_km2_yr);
    assert!(rows[0].tect.tau_m_myr < rows[23].tect.tau_m_myr);
    assert!(rows.iter().all(|r| r.tect.tau_m_myr.is_finite() && r.tect.tau_m_myr > 0.0 && r.tect.area_km2_yr > 0.0));
    // A bigger world: longer ridges, and thinner crust than ours at the same
    // T_P (its gravity shortens the melting column).
    assert!(rows[23].tect.ridge_km > BIRD_RIDGE_KM);
    let earth_crust_same_tp = ridge::crust_km(rows[23].tect.t_p_c, ridge::H2O_MOR_PPM, &ridge::Settings::default());
    assert!(rows[23].tect.crust_km < earth_crust_same_tp);
}
