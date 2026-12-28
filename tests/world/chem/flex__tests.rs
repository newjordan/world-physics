use super::*;
use crate::world::chem::layer::{Layer, Origin};
use crate::world::chem::phase::Phase;

// Reference numbers come from the source files named per test:
// source notes: flexure.md, hawaii-subsidence.md, reef-growth.md and
// seafloor-depth.md. A value read from one of those files' own DERIVED tables
// is said so. Every assertion is inside what a source states (a printed
// value to its printed rounding, or a stated range); where the model is
// outside a source it is PRINTED with the source's number and not asserted.

fn near(a: f64, b: f64, tol: f64) -> bool {
    (a - b).abs() <= tol
}

fn rel(a: f64, b: f64) -> f64 {
    (a - b).abs() / b.abs()
}

/// Trapezoid rule over `n` points of `f` on [a, b].
fn integrate(f: &dyn Fn(f64) -> f64, a: f64, b: f64, n: usize) -> f64 {
    let h = (b - a) / n as f64;
    let mut s = 0.5 * (f(a) + f(b));
    for i in 1..n {
        s += f(a + i as f64 * h);
    }
    s * h
}

// ---- the thin plate ----------------------------------------------------------

#[test]
fn rigidity_and_wavelength_follow_turcotte_schubert() {
    // flexure.md B4 and C3: Te 25 km, E 70 GPa, nu 0.25, rho_m 3300, rho_c 2800
    // is 50% compensated at lambda = 420 km (printed on p. 220); the file's
    // own arithmetic gives D = 9.72e22 N m and 419 km.
    let d = rigidity(70.0e9, 25.0e3, 0.25);
    println!("T&S p. 220: D = {d:.3e} N m (file: 9.72e22)");
    assert!(rel(d, 9.72e22) < 0.002);
    let lambda = 2.0 * PI * pow(d / (500.0 * G_STD), 0.25);
    println!("T&S p. 220: C = 0.5 at lambda = {:.1} km (printed 420)", lambda / 1e3);
    assert!(lambda / 1e3 >= 415.0 && lambda / 1e3 <= 425.0, "{lambda}");
    // T&S p. 221 sigma_c: 6.4 GPa printed; the file's arithmetic gives 6.33.
    let sc = sqrt(100.0e9 * 50.0e3 * 2300.0 * G_STD / (3.0 * (1.0 - 0.0625)));
    println!("T&S p. 221: sigma_c = {:.2} GPa (printed 6.4, file's own arithmetic 6.33: printed, not asserted)", sc / 1e9);
}

#[test]
fn flexural_parameters_reproduce_the_files_derived_table() {
    // flexure.md E, DERIVED illustration (E 100 GPa, nu 0.25, g 9.81):
    // Te 26.7 / infill 2701 -> 102 and 72 km; 1030 -> 74 and 52; Te 30 -> 112
    // and 79; Te 40 -> 139 and 98 (line-load forebulge pi alpha 321, 232, 351,
    // 435 km). The Colorado/gFlex relation alpha_axi = alpha_line / sqrt 2.
    let rows: [(f64, f64, f64, f64, f64); 4] = [
        (26.7e3, 2701.0, 102.0, 72.0, 321.0),
        (26.7e3, 1030.0, 74.0, 52.0, 232.0),
        (30.0e3, 2701.0, 112.0, 79.0, 351.0),
        (40.0e3, 2701.0, 139.0, 98.0, 435.0),
    ];
    for (te, infill, a1, a2, bulge) in rows {
        let p = Plate { g: 9.81, rho_infill: infill, ..Plate::hawaii(te) };
        println!(
            "Te {:.1} km infill {infill}: alpha_line {:.1} (file {a1}), alpha_axi {:.1} ({a2}), pi alpha {:.1} km ({bulge})",
            te / 1e3,
            p.alpha_line() / 1e3,
            p.alpha_axi() / 1e3,
            p.line_bulge_m() / 1e3
        );
        assert!(near(p.alpha_line() / 1e3, a1, 0.5) && near(p.alpha_axi() / 1e3, a2, 0.5) && near(p.line_bulge_m() / 1e3, bulge, 1.0));
        assert!(rel(p.alpha_axi(), p.alpha_line() / sqrt(2.0)) < 1e-12);
    }
}

#[test]
fn line_load_is_the_colorado_solution() {
    let p = Plate::hawaii(26.7e3);
    let a = p.alpha_line();
    let v0 = 1.0e12; // N per metre of ridge
    // w0 = V0 alpha^3 / (8 D) = V0 / (2 drho g alpha) (flexure.md C1, C3, D1 note).
    let w0 = p.line_deflection(v0, 0.0);
    assert!(rel(w0, v0 / (2.0 * p.drho() * p.g * a)) < 1e-12);
    // The crossing at 0.75 pi alpha and the crest at pi alpha, found from the profile.
    let f = |x: f64| p.line_deflection(v0, x);
    let (mut lo, mut hi) = (a, 3.0 * a);
    for _ in 0..80 {
        let m = 0.5 * (lo + hi);
        if f(m) > 0.0 {
            lo = m;
        } else {
            hi = m;
        }
    }
    assert!(rel(lo, p.line_zero_m()) < 1e-9, "{lo}");
    let mut best = (0.0, 0.0);
    let mut x = 0.5 * p.line_zero_m();
    while x < 6.0 * a {
        if f(x) < best.1 {
            best = (x, f(x));
        }
        x += a / 400.0;
    }
    assert!(rel(best.0, p.line_bulge_m()) < 2e-3, "crest {} vs {}", best.0, p.line_bulge_m());
    // UBC eq. 23: xb - x0 = pi alpha / 4.
    assert!(near(p.line_bulge_m() - p.line_zero_m(), PI * a / 4.0, 1e-6 * a));
    // "just under 5%" of the depression (Colorado text, flexure.md C1).
    let share = -best.1 / w0;
    println!("line load: bulge {:.2}% of the depression (source: just under 5%), zero at {:.0} km, crest {:.0} km", 100.0 * share, p.line_zero_m() / 1e3, p.line_bulge_m() / 1e3);
    assert!(share < 0.05 && share > 0.04 && rel(share, Plate::line_bulge_share()) < 2e-3);
    // The Archimedes check the Colorado notes print: the integral of w over
    // both sides is V0 / (drho g).
    let area = 2.0 * integrate(&f, 0.0, 40.0 * a, 40_000);
    assert!(rel(area, v0 / (p.drho() * p.g)) < 1e-4, "{area}");
}

// ---- the Kelvin functions and the axisymmetric loads --------------------------

#[test]
fn kelvin_functions_obey_their_identities() {
    // kei(0) = -pi/4 (the point load's centre); ker(1), kei(1) of A&S Table 9.12.
    assert!(near(kelvin(1e-9).kei, -PI / 4.0, 1e-9));
    let k1 = kelvin(1.0);
    assert!(near(k1.ker, 0.286_706_2, 1e-6) && near(k1.kei, -0.494_994_6, 1e-6), "{k1:?}");
    // The differential equation: ker'' + ker'/x + kei = 0, kei'' + kei'/x - ker = 0.
    for &x in &[0.3, 1.0, 2.5, 5.0, 9.0] {
        let h = 1e-4;
        let (m, c, p) = (kelvin(x - h), kelvin(x), kelvin(x + h));
        let r1 = (p.dker - m.dker) / (2.0 * h) + c.dker / x + c.kei;
        let r2 = (p.dkei - m.dkei) / (2.0 * h) + c.dkei / x - c.ker;
        assert!(r1.abs() < 1e-5 && r2.abs() < 1e-5, "x {x}: {r1} {r2}");
        // The stored derivatives are the derivatives.
        assert!(near((p.kei - m.kei) / (2.0 * h), c.dkei, 1e-6) && near((p.ker - m.ker) / (2.0 * h), c.dker, 1e-6));
    }
    // int_0^inf x kei dx = -1 and int x ker dx = 0 (the point load's Archimedes check).
    let ik = integrate(&|x| x * kelvin(x).kei, 1e-12, 30.0, 300_000);
    let ir = integrate(&|x| x * kelvin(x).ker, 1e-12, 30.0, 300_000);
    assert!(near(ik, -1.0, 1e-3) && near(ir, 0.0, 1e-3), "{ik} {ir}");
    // The series and the asymptotic form meet at x = 14.
    let (s, a) = (kelvin(KELVIN_SERIES_MAX - 1e-9), kelvin(KELVIN_SERIES_MAX + 1e-9));
    assert!(near(s.kei, a.kei, 2e-7) && near(s.ker, a.ker, 2e-7), "{s:?} {a:?}");
    // kei crosses zero at 3.91 and peaks at 4.93 (derived, not in the sources).
    println!("kei: zero at {:.4} alpha, crest at {:.4} alpha (line load: 3 pi/4 alpha_line = {:.4} alpha_axi, pi alpha_line = {:.4})", kei_zero(), kei_peak(), 0.75 * PI * sqrt(2.0), PI * sqrt(2.0));
    assert!(near(kelvin(kei_zero()).kei, 0.0, 1e-12) && near(kelvin(kei_peak()).dkei, 0.0, 1e-12));
}

#[test]
fn point_and_disc_loads_agree_with_the_sourced_greens_function() {
    let p = Plate::hawaii(26.7e3);
    let al = p.alpha_axi();
    // The point load of gFlex (flexure.md D2): Archimedes, int w dA = P / (drho g).
    let pl = 1.0e15;
    let vol = integrate(&|r| 2.0 * PI * r * p.point_deflection(pl, r), 0.0, 20.0 * al, 200_000);
    assert!(rel(vol, pl / (p.drho() * p.g)) < 1e-3, "{vol}");
    // Under the point: kei(0) = -pi/4, so w = P alpha^2 / (8 D).
    assert!(rel(p.point_deflection(pl, 0.0), pl * al * al / (8.0 * p.rigidity())) < 1e-9);
    // The disc: centre (derived closed form) against the point-load solution
    // integrated over the disc, and outside (Johnson & Sandwell eq. 4) against
    // the same Green's function integrated over the disc in two dimensions.
    let p0 = 1.0e8;
    for &a in &[0.2 * al, 0.8 * al, 2.0 * al, 5.0 * al] {
        let centre_num = integrate(&|s| p0 * 2.0 * PI * s * p.point_deflection(1.0, s), 0.0, a, 20_000);
        let centre = p.disc_center(p0, a);
        assert!(rel(centre, centre_num) < 1e-4, "a {a}: {centre} vs {centre_num}");
        for &k in &[1.0, 1.5, 3.0] {
            let r = k * a;
            // Ring integral at distance r: int s ds int dphi G(|r - s|).
            let ring = |s: f64| {
                let m = 400;
                let h = 2.0 * PI / m as f64;
                let mut t = 0.0;
                for i in 0..m {
                    let phi = (i as f64 + 0.5) * h;
                    t += p.point_deflection(1.0, sqrt(r * r + s * s - 2.0 * r * s * cos(phi)));
                }
                t * h * s
            };
            let num = p0 * integrate(&ring, 0.0, a, 800);
            let w = p.disc_deflection(p0, a, r);
            assert!(rel(w, num) < 2e-3 || (w - num).abs() < 1e-3, "a {a} r {r}: {w} vs {num}");
        }
        // Small disc: the point load of the same total force.
        if a <= 0.25 * al {
            let far = 3.0 * al;
            let w_disc = p.disc_deflection(p0, a, far);
            let w_pt = p.point_deflection(p0 * PI * a * a, far);
            assert!(rel(w_disc, w_pt) < 0.02, "{w_disc} {w_pt}");
        }
    }
    // A wide disc is local isostasy at its centre: drho g w = p0.
    assert!(rel(p.disc_center(p0, 30.0 * al), p0 / (p.drho() * p.g)) < 1e-9);
}

// ---- the thermal model, Te and the sea floor -------------------------------------

#[test]
fn the_thermal_constants_reproduce_the_printed_coefficients() {
    // seafloor-depth.md 4 (DERIVED) and the papers: kappa = k / (rho C_p) = 0.80e-6.
    println!("kappa = {KAPPA:.4e} m2/s (file: 0.80e-6)");
    assert!(rel(KAPPA, 0.804e-6) < 0.002);
    // The half-space depth coefficient from the papers' own parameters: GDH1
    // (3.1e-5, 1450 C) gives the printed 365 m / sqrt(Myr); P&S (3.2e-5, 1350 C)
    // the printed 350, whose parameters are printed to two figures (+-0.05 in
    // 3.2 is 1.6 %).
    let g = halfspace_depth_coef(GDH1_ALPHA, GDH1_T_BASE_C, T_SURFACE_C);
    let ps = halfspace_depth_coef(PS77_ALPHA, PS77_T_BASE_C, T_SURFACE_C);
    println!("half-space coefficient: GDH1 {g:.2} (printed 365), P&S {ps:.2} (printed 350)");
    assert!(g > 364.5 && g < 365.5);
    assert!(rel(ps, 350.0) < 0.016);
    // GDH1's plate: exp(-kappa pi^2 t / a^2) is the printed 0.0278 per Myr and
    // 8/pi^2 (5651 - 2600) the printed 2473.
    let k = KAPPA * PI * PI / (GDH1_PLATE_M * GDH1_PLATE_M) * MYR_S;
    let amp = 8.0 / (PI * PI) * (GDH1_ASYMPTOTE_M - GDH1_RIDGE_M);
    println!("GDH1 plate: rate {k:.5} /Myr (printed 0.0278), amplitude {amp:.1} m (printed 2473)");
    assert!(k > 0.02775 && k < 0.02785 && amp > 2472.5 && amp < 2473.5);
    // P&S: tau = a^2 / (pi^2 kappa) and amplitude (8/pi^2)(6400 - 2500), PRINTED
    // against 62.8 and 3200 (the paper's own fit, not asserted).
    let tau = PS77_PLATE_M * PS77_PLATE_M / (PI * PI * KAPPA) / MYR_S;
    println!("P&S plate: tau {tau:.1} Myr (printed 62.8), amplitude {:.0} m (printed 3200)", 8.0 / (PI * PI) * (PS77_ASYMPTOTE_M - PS77_RIDGE_M));
}

#[test]
fn te_is_the_450c_isotherm_of_the_cooling_plate() {
    let cools = [("half-space GDH1", Cooling::GDH1_HALF_SPACE), ("plate GDH1", Cooling::GDH1_PLATE), ("half-space P&S", Cooling::PS77_HALF_SPACE), ("plate P&S", Cooling::PS77_PLATE)];
    for (name, c) in cools {
        let mut prev = 0.0;
        let row: Vec<String> = [20.0, 50.0, 90.0, 130.0]
            .iter()
            .map(|&age| {
                let te = elastic_thickness_m(c, age);
                // The isotherm is where T = 450 C.
                assert!(near(c.temperature_c(T_SURFACE_C, te, age), TE_ISOTHERM_C, 1e-6));
                assert!(te > prev, "Te rises with age");
                prev = te;
                // Bellas et al. 2022 p. 7: "~10-40 km depth for seafloor age 20-130 Ma".
                assert!(te / 1e3 >= 10.0 && te / 1e3 <= 40.0, "{name} {age}: {te}");
                format!("{:.1}", te / 1e3)
            })
            .collect();
        println!("Te (km) at 20, 50, 90, 130 Ma, {name}: {}", row.join(", "));
        // Watts et al. 2025: 17-37 km along the Hawaiian Ridge (loaded at ~90 Ma).
        let te90 = elastic_thickness_m(c, HAWAII_PLATE_AGE_MA) / 1e3;
        assert!(te90 >= 17.0 && te90 <= 37.0, "{name}: {te90}");
    }
    let te = elastic_thickness_m(Cooling::GDH1_HALF_SPACE, 90.0) / 1e3;
    println!("Hawaii (90 Ma, GDH1 half-space): Te {te:.1} km; MacGregor 2023 best fit 26.7; Bellas 2022 p. 13: 30-35 km (printed; outside)");
    // The plate model is the half-space until the foot is felt, and thinner after.
    assert!(rel(elastic_thickness_m(Cooling::GDH1_PLATE, 5.0), elastic_thickness_m(Cooling::GDH1_HALF_SPACE, 5.0)) < 1e-3);
    assert!(elastic_thickness_m(Cooling::GDH1_PLATE, 130.0) < elastic_thickness_m(Cooling::GDH1_HALF_SPACE, 130.0));
}

#[test]
fn seafloor_depth_matches_gdh1_and_parsons_sclater() {
    use DepthModel::{Gdh1, Ps77};
    // The printed ridge depths and asymptotes.
    assert_eq!(seafloor_depth_m(Gdh1, 0.0), 2600.0);
    assert_eq!(seafloor_depth_m(Ps77, 0.0), 2500.0);
    assert!(near(seafloor_depth_m(Gdh1, 2000.0), 5651.0, 0.01) && near(seafloor_depth_m(Ps77, 2000.0), 6400.0, 0.01));
    // "GDH1 predicts an asymptotic depth of 5,651 m, considerably shallower than the 6,400 m for PSM".
    assert!(seafloor_depth_m(Ps77, 2000.0) - seafloor_depth_m(Gdh1, 2000.0) > 700.0);
    // seafloor-depth.md 4, the file's own table (DERIVED from the equations).
    let table: [(f64, f64, f64); 4] = [(20.0, 4232.7, 4073.0), (50.0, 5035.0, 4957.0), (90.0, 5448.0, 5637.0), (120.0, 5563.0, 5927.0)];
    for (t, g, p) in table {
        let (mg, mp) = (seafloor_depth_m(Gdh1, t), seafloor_depth_m(Ps77, t));
        println!("age {t:>5.0} Myr: GDH1 {mg:7.1} m (file {g}), P&S exponential {mp:7.1} m (file {p})");
        assert!(near(mg, g, 1.0) && near(mp, p, 1.0), "{t}: {mg} {mp}");
    }
    let (g100, p100) = (seafloor_depth_m(Gdh1, 100.0), seafloor_depth_m(Ps77, 100.0));
    println!("age   100 Myr: GDH1 {g100:.1} m, P&S {p100:.1} m (between the file's 90 and 120 Myr rows)");
    assert!(g100 > 5448.0 && g100 < 5563.0 && p100 > 5637.0 && p100 < 5927.0);
    // The join: GDH1 4232.3 / 4232.7 and P&S 4065 / 4073 (the file's continuity check).
    assert!(near(GDH1_RIDGE_M + GDH1_SQRT_COEF * sqrt(20.0), 4232.3, 0.5));
    assert!(near(PS77_RIDGE_M + PS77_SQRT_COEF * sqrt(20.0), 4065.0, 1.0));
    // The thermal subsidence rate (file section 4 table: GDH1 0.030 at 30 Myr,
    // P&S 0.032; 0.0056 and 0.012 at 90) and Rooney et al.'s NWHI 0.02-0.03 mm/yr.
    for (m, t, want) in [(Gdh1, 30.0, 0.030), (Ps77, 30.0, 0.032), (Gdh1, 90.0, 0.0056), (Ps77, 90.0, 0.012), (Gdh1, 1.0, 0.183), (Ps77, 10.0, 0.055)] {
        let r = seafloor_rate_mm_yr(m, t);
        println!("{m:?} rate at {t} Myr: {r:.4} mm/yr (file {want})");
        assert!(rel(r, want) < 0.03, "{m:?} {t}: {r}");
    }
    for t in [30.0, 40.0] {
        let r = seafloor_rate_mm_yr(Gdh1, t);
        assert!(r >= 0.02 && r <= 0.03 + 1e-4, "GDH1 at {t} Myr: {r} (Rooney et al.: 0.02-0.03 mm/yr)");
    }
}

// ---- the island on the plate -------------------------------------------------------

const Q_KILAUEA_KM3_YR: f64 = 0.11; // Moore 1987 p. 95: Kilauea's output (Swanson 1972)
const RHO_LOAD: f64 = 2737.0; // MacGregor et al. 2023: the average load density

fn pile(set: &FlexSettings, q_km3_yr: f64, dt: f64, years: f64) -> SubsideRun {
    let n = (years / dt) as usize;
    let steps: Vec<Step> = (0..n).map(|_| Step { dt_years: dt, volume_m3: q_km3_yr * 1.0e9 * dt, density_kg_m3: RHO_LOAD, sea_level_m: 0.0 }).collect();
    subside(set, &steps).unwrap()
}

#[test]
fn a_hawaii_sized_load_on_a_90_myr_plate() {
    // The Big Island's footprint (10,433 km2, the figure island.rs cites) at
    // Kilauea's output: the Hawaii of the files, on 90 Ma floor of GDH1 depth.
    let set = FlexSettings::default();
    let run = pile(&set, Q_KILAUEA_KM3_YR, 2_000.0, 1_800_000.0);
    let te = run.rows[0].te_m / 1e3;
    println!("Hawaii: plate 90 Ma, floor {:.0} m, Te {te:.1} km, alpha_axi {:.1} km, load radius {:.1} km (X = {:.2})", run.floor_depth0_m, run.rows[0].alpha_m / 1e3, run.a_m / 1e3, run.a_m / run.rows[0].alpha_m);
    assert!(te >= 17.0 && te <= 37.0);
    let em = run.rows.iter().position(|r| r.emerged).expect("the volcano reaches the sea");
    let top4 = run.rows.iter().position(|r| r.top_m >= 4000.0).expect("and stands 4 km above it");
    let (r_em, r_top) = (run.rows[em], run.rows[top4]);
    println!("  emerges at {:.0} kyr (Hawaii: < 1 Myr old, Grigg 1983 p. 8); {:.0} kyr to stand +4 km", r_em.t_years / 1e3, r_top.t_years / 1e3);
    assert!(r_em.t_years < 1.0e6);
    // Rates: submarine part and subaerial part (Moore p. 99: 4 and 12 mm/yr from
    // the slope of the M-discontinuity), measured sites 1.5 to 4.1 mm/yr.
    let sub_rate = run.rows[0].flex_rate_mm_yr;
    let air_rate = run.rows[top4].flex_rate_mm_yr;
    println!("  flexural subsidence rate: submarine {sub_rate:.2} mm/yr (Moore p. 99: 4), subaerial {air_rate:.2} mm/yr (Moore: 12); ratio {:.2} (Moore 3.0)", air_rate / sub_rate);
    println!("  measured: Hilo 2.4 (4.1 older), Kealakekua 1.9, Honaunau 1.5, NW Hawaii reefs 1.8-3 (2.6 Ludwig, 2.7 Szabo & Moore), cone centre 2.5 (Moore Fig. 2.12)");
    assert!(sub_rate >= 1.5 && sub_rate <= 4.1, "{sub_rate}");
    assert!(air_rate >= 4.0 && air_rate <= 12.0, "{air_rate}");
    // Totals at the time the top stands 4 km up ("the highest ... more than 4 km").
    let since_em = r_top.flex_center_m - r_em.flex_center_m + r_top.thermal_m - r_em.thermal_m;
    println!("  at +4 km: sag under the centre {:.2} km (Moore: bases 5-8 km, old floor 5-7 km (Watts 1985)); since emergence {:.2} km (Moore: tops 2-4 km); offset {:.3} (Moore: one-half to two-thirds)", r_top.flex_center_m / 1e3, since_em / 1e3, r_top.flex_center_m / r_top.built_m);
    assert!(r_top.flex_center_m >= 5000.0 && r_top.flex_center_m <= 8000.0);
    assert!(since_em >= 2000.0 && since_em <= 4000.0);
    // Offset at Kilauea's height (stands 5-6 km above the old floor, top near the sea).
    let kil = run.rows.iter().position(|r| r.built_m - r.flex_center_m >= 5500.0).unwrap();
    let rk = run.rows[kil];
    println!("  when it stands 5.5 km above the old floor (Moore p. 88: 5-6): sag {:.2} km (Moore 5-8), offset {:.3} (Moore: 0.5-0.67; Loihi 0.40, Haleakala 0.53); top {:+.0} m", rk.flex_center_m / 1e3, rk.flex_center_m / rk.built_m, rk.top_m);
    // The moat: 140 km out (the Hawaiian Deep), "~0.7 km deeper than the adjacent
    // ocean floor" after its partial filling (MacGregor 2023): the deflection is
    // at least that.
    println!("  moat at 140 km: {:.0} m deflection now (observed moat ~700 m, partially filled), {:.0} m when the top stands 5.5 km above the floor", r_top.moat_m, rk.moat_m);
    assert!(r_top.moat_m >= 700.0);
    // The arch, from the disc's centre.
    let arch = run.arch(2_000.0, 800.0e3).unwrap();
    println!("  arch (disc): depression ends {:.0} km out, crest {:.0} km (MacGregor 2023: arch 250-300 km from the ridge axis; flexure 200-250 km each side), up {:.0} m", arch.zero_m / 1e3, arch.crest_m / 1e3, arch.uplift_m);
    // Thermal subsidence of this floor: 0.0056 mm/yr, "orders below" the loading.
    assert!(near(run.rows[0].thermal_m / 2000.0 * 1e3, 0.0056, 0.0008));
}

#[test]
fn the_offset_by_subsidence_depends_on_the_load_radius() {
    // Moore p. 98: the downwarping zone is "roughly circular with a 100-km
    // radius"; read as the load's footprint it gives the share of the upbuilding
    // offset by subsidence that Moore states (one-half to two-thirds, p. 99).
    // The Big Island's sea-level footprint gives less (it is narrower than alpha).
    for (name, r_km) in [("Big Island area (57.6 km)", 57.63), ("Moore's downwarp zone (100 km)", 100.0)] {
        let mut set = FlexSettings::default();
        set.area_m2 = PI * r_km * 1e3 * r_km * 1e3;
        let run = pile(&set, Q_KILAUEA_KM3_YR, 10_000.0, 1_000_000.0);
        let off = run.rows[0].flex_center_m / run.rows[0].built_m;
        println!("{name}: submarine offset {off:.3}, rate at Kilauea's output {:.2} mm/yr (Moore: Loihi 40 %, Haleakala 53 %, whole 50-67 %; cone centre 2.5 mm/yr)", run.rows[0].flex_rate_mm_yr);
        if r_km >= 100.0 {
            assert!(off >= 0.5 && off <= 2.0 / 3.0, "{off}");
        }
    }
}

#[test]
fn the_moat_and_arch_geometry_against_the_hawaiian_ridge() {
    // The ridge as a line load on MacGregor's plate: Te 26.7 km, infill 2701.
    let sed = Plate::hawaii(26.7e3);
    let wat = Plate { rho_infill: 1030.0, ..sed };
    println!("line load, Te 26.7 km: depression ends {:.0} km, arch crest {:.0} km (sediment-filled moat); {:.0} / {:.0} km (water-filled)", sed.line_zero_m() / 1e3, sed.line_bulge_m() / 1e3, wat.line_zero_m() / 1e3, wat.line_bulge_m() / 1e3);
    println!("  MacGregor 2023: flexure ~200-250 km to each side; arch 250-300 km from the ridge axis; moat ~0.7 km");
    // "Broad flexure of Pacific crust (extending ~200-250 km to each side of the ridge)".
    let z = sed.line_zero_m() / 1e3;
    assert!(z >= 200.0 && z <= 250.0, "{z}");
    // The arch lies between the water-filled and sediment-filled crests.
    assert!(wat.line_bulge_m() / 1e3 < 250.0 && sed.line_bulge_m() / 1e3 > 300.0);
    println!("  the sediment-filled crest ({:.0} km) is outside 250-300: printed, not asserted", sed.line_bulge_m() / 1e3);
    // The Hawaiian Deep's 140 km: where a 5-km-deep sag under the ridge has fallen to.
    let v0 = 2.0 * sed.drho() * sed.g * sed.alpha_line() * 6.0e3; // 6 km at the axis (MacGregor: 6-7 km vertical)
    let w140 = sed.line_deflection(v0, 140.0e3);
    println!("  line load with 6 km under the axis: {:.0} m at 140 km (the moat is ~700 m deeper than the floor, partly filled)", w140);
    assert!(w140 >= 700.0);
}

// ---- the island's own history, through the hook ----------------------------------------

#[test]
fn island_history_follows_a_load_that_stops() {
    // A Hawaii-sized pile that stops growing just above the sea, on a plate that
    // keeps sinking (thermal + the swell the island rides off, Huppert 2020:
    // 0.37 mm/yr), with a coral-only Hawaii reef.
    let dt = 5_000.0;
    let mut inp = IslandInput {
        flex: FlexSettings::default(),
        reef: ReefSettings::site(Site::Hawaii),
        years: 4.0e6,
        dt_years: dt,
        erupt_km3_per_yr: Q_KILAUEA_KM3_YR,
        erupt_years: 4.0e6,
        density_kg_m3: RHO_LOAD,
        sea_fall_m: 0.0,
        sea_fall_from: 1.0,
        sea_fall_to: 1.0,
    };
    inp.flex.swell_mm_yr = SWELL_MM_YR_PACIFIC;
    // Stop the eruption when the top stands 100 m above the sea.
    let probe = island_history(&inp).unwrap();
    let k = probe.run.rows.iter().position(|r| r.top_m >= 100.0).unwrap();
    inp.erupt_years = probe.run.rows[k].t_years;
    let h = island_history(&inp).unwrap();
    let ch = stage_changes(&h.reef);
    println!("island_history: eruption stops at {:.0} kyr", inp.erupt_years / 1e3);
    for (t, s) in &ch {
        println!("  {:>9.0} kyr  {}", t / 1e3, s.label());
    }
    let order: Vec<Stage> = ch.iter().map(|c| c.1).collect();
    assert_eq!(order, vec![Stage::NoReef, Stage::Fringing, Stage::Barrier, Stage::Atoll], "Darwin's sequence");
    let atoll_at = ch[3].0;
    assert!(atoll_at > inp.erupt_years);
    // The reef keeps up (10.6 mm/yr against 0.4 mm/yr) all the way: no drowning.
    assert!(h.reef.iter().all(|r| r.stage != Stage::Drowned));
    let last = h.reef.last().unwrap();
    assert!(last.mode == Mode::KeepUp && last.depth_m <= 1.0);
    // The summit goes down at the plate's thermal rate plus the swell's.
    let rate = (h.run.rows[h.run.rows.len() - 1].thermal_m - h.run.rows[h.run.rows.len() - 2].thermal_m) / dt * 1e3;
    println!("  late subsidence {rate:.3} mm/yr (thermal GDH1 at ~95 Myr + 0.37 swell)");
    assert!(rate > 0.37 && rate < 0.40);
}

#[test]
fn the_island_rs_defaults_barely_flex_the_plate() {
    // island.rs's own island: 150 km2 on a 27 km plate is far inside alpha: the
    // plate carries it (a few per cent of the pile).
    let set = island::Settings::default();
    let inp = IslandInput::from_island(&set, 200_000.0, 10_000.0, HAWAII_PLATE_AGE_MA, 2900.0, Site::Hawaii);
    let h = island_history(&inp).unwrap();
    let r = h.run.rows.last().unwrap();
    println!("island.rs default (150 km2, 200 kyr): built {:.0} m, sag {:.1} m ({:.2} %), thermal {:.2} m, top {:+.0} m, stage {}", r.built_m, r.flex_center_m, 100.0 * r.flex_center_m / r.built_m, r.thermal_m, r.top_m, h.reef.last().unwrap().stage.label());
    assert!(r.flex_center_m / r.built_m < 0.02);
    assert!(h.reef.last().unwrap().stage != Stage::NoReef);
}

#[test]
fn a_layers_density_comes_from_the_phase_table() {
    let mut l = Layer::new(Origin::Erupted, 0);
    l.add(Phase::Forsterite, 2_000_000).unwrap();
    l.add(Phase::Diopside, 3_000_000).unwrap();
    l.add(Phase::Anorthite, 4_000_000).unwrap();
    let d = layer_density_kg_m3(&l);
    println!("olivine + diopside + anorthite layer: {d:.0} kg/m3 (basalt 2.9-3.0 t/m3)");
    assert!(d > 2800.0 && d < 3300.0);
    let s = Step::of_layer(&l, 1000.0, 0.0);
    assert!(near(s.volume_m3 * s.density_kg_m3, l.solid_mass_g() / 1000.0, 1e-6 * l.solid_mass_g()));
}

// ---- the reef ------------------------------------------------------------------------

/// Sea level against time since the last glacial maximum from the sourced rates
/// (reef-growth.md 2; Rooney et al. 2008 pp. 44-45): -132 m at 19 ka (-130 to
/// -135), 4 mm/yr to 14.5 ka, the 24 m pulse of MWP-1A by 13.5 ka, 13 mm/yr to
/// 11 ka, the 28 m of MWP-1B in ~620 yr (45 mm/yr), then 10 mm/yr to the modern.
fn deglacial_sea_m(ka_before_present: f64) -> f64 {
    let knots = [(19.0, -132.0), (14.5, -114.0), (13.5, -90.0), (11.0, -57.5), (10.4, -29.5), (7.45, 0.0)];
    let t = ka_before_present;
    if t >= 19.0 {
        return -132.0;
    }
    for w in knots.windows(2) {
        let (a, b) = (w[0], w[1]);
        if t <= a.0 && t >= b.0 {
            return a.1 + (b.1 - a.1) * (a.0 - t) / (a.0 - b.0);
        }
    }
    0.0
}

#[test]
fn the_growth_law_is_the_porites_curve() {
    // Fletcher et al. 2008: 13.5 mm/yr at 6 m, the exponential fit 3.26 at 50 m,
    // 14 % inhibited at 3 m; Grigg's table is at 10 m.
    assert!(near(porites_mm_yr(6.0), 13.5, 1e-9) && near(porites_mm_yr(50.0), 3.26, 1e-9));
    assert!(near(porites_mm_yr(3.0), 13.5 * 0.86, 1e-9));
    assert!(near(growth_shape(10.0), 1.0, 1e-12));
    let s = ReefSettings::site(Site::Hawaii);
    println!("Hawaii coral accretion at 0 / 10 / 30 / 50 / 60 m: {:.1} / {:.1} / {:.1} / {:.1} / {:.1} mm/yr", s.capacity_mm_yr(0.0), s.capacity_mm_yr(10.0), s.capacity_mm_yr(30.0), s.capacity_mm_yr(50.0), s.capacity_mm_yr(60.0));
    assert!(near(s.capacity_mm_yr(10.0), 10.6, 1e-9));
    assert_eq!(s.capacity_mm_yr(50.1), 0.0);
    let mut prev = f64::MAX;
    for z in [6.0, 10.0, 20.0, 30.0, 40.0, 50.0] {
        assert!(s.capacity_mm_yr(z) < prev);
        prev = s.capacity_mm_yr(z);
    }
}

#[test]
fn a_reef_around_a_sinking_island_runs_fringing_barrier_atoll() {
    // Darwin's sequence on a foundation sinking at the NW Hawaii reefs' 2.6
    // mm/yr (Ludwig et al. 1991; Webster et al. 2009), sea level fixed, a
    // volcano 150 m high that sinks with it, a Hawaii reef (10.6 mm/yr).
    let dt = 100.0;
    let sink = 2.6e-3 * dt;
    let n = 1000usize;
    let forcing: Vec<Forcing> = (0..n).map(|k| Forcing { sea_level_m: 0.0, subsidence_m: sink, summit_m: 150.0 - sink * (k as f64 + 1.0) }).collect();
    let rows = reef(&ReefSettings::site(Site::Hawaii), dt, 0.0, &forcing);
    let ch = stage_changes(&rows);
    for (t, s) in &ch {
        println!("  Hawaii reef on 2.6 mm/yr: {:>8.0} yr  {}", t, s.label());
    }
    let st: Vec<Stage> = ch.iter().map(|c| c.1).collect();
    assert_eq!(st, vec![Stage::Fringing, Stage::Barrier, Stage::Atoll]);
    // The lagoon reaches 6 m at 6 / 2.6e-3 = 2308 yr; the summit goes under at 150 / 2.6e-3 = 57.7 kyr.
    // (The reef begins at the end of the first step, so the lagoon is counted from 100 yr.)
    assert!(near(ch[1].0, 2400.0, 100.0) && near(ch[2].0, 57_700.0, 100.0), "{ch:?}");
    // The reef keeps up: its top stays at the sea surface, 2.6 mm/yr of growth.
    let last = rows.last().unwrap();
    assert!(last.mode == Mode::KeepUp && last.depth_m < 1.0 && near(last.growth_mm_yr, 2.6, 0.05));
    assert!(last.lagoon_m > 100.0, "the lagoon deepens by the whole subsidence");
    // The same island with Kure's corals alone (0.2 mm/yr) is outrun and drowns
    // under the sea before the summit does: a drowned barrier, then a guyot.
    let rows = reef(&ReefSettings::site(Site::Kure), dt, 0.0, &forcing);
    let ch = stage_changes(&rows);
    for (t, s) in &ch {
        println!("  Kure reef (corals alone) on 2.6 mm/yr: {:>8.0} yr  {}", t, s.label());
    }
    let st: Vec<Stage> = ch.iter().map(|c| c.1).collect();
    assert_eq!(st, vec![Stage::Fringing, Stage::Barrier, Stage::Drowned]);
    assert!(rows.iter().any(|r| r.mode == Mode::CatchUp) && rows.last().unwrap().mode == Mode::GiveUp);
}

#[test]
fn erosion_is_a_flagged_gap() {
    // No file gives an erosion rate: the setting is 0 and the emergent summit is not worn.
    assert_eq!(ReefSettings::site(Site::Hawaii).erosion_mm_yr, 0.0);
    let f: Vec<Forcing> = (0..100).map(|_| Forcing { sea_level_m: 0.0, subsidence_m: 0.0, summit_m: 50.0 }).collect();
    let rows = reef(&ReefSettings::site(Site::Hawaii), 1000.0, 0.0, &f);
    assert!(rows.iter().all(|r| r.summit_m == 50.0));
    // With a rate it is worn, and an island on a stable foundation becomes an atoll.
    let mut s = ReefSettings::site(Site::Hawaii);
    s.erosion_mm_yr = 1.0;
    let rows = reef(&s, 1000.0, 0.0, &f);
    assert_eq!(rows.last().unwrap().stage, Stage::Atoll);
}

#[test]
fn the_darwin_point_is_where_growth_stops_keeping_up() {
    // Present rise a reef must outgrow: the tide gauges' 1.2-1.5 mm/yr at Honolulu
    // (Moore p. 86: 1.2 for 1935-83; Rooney Table 14.3: 1.47 for 1905-2003), plus
    // the NWHI's thermal subsidence 0.02-0.03 mm/yr.
    let (lo, hi) = (1.2 + 0.02, 1.47 + 0.03);
    println!("modern relative sea-level rise on the NWHI: {lo:.2}-{hi:.2} mm/yr");
    for site in [Site::Hawaii, Site::Oahu, Site::FrenchFrigateShoals] {
        let c = ReefSettings::site(site).capacity_mm_yr(GRIGG_TABLE_DEPTH_M);
        println!("{site:?}: corals {c:.1} mm/yr: keeps up {}", keeps_up(c, hi));
        assert!(keeps_up(c, hi));
    }
    // Kure: corals alone (0.2) cannot (Grigg: a fifth of what keeps pace), with the
    // algae of Grigg's suggestion (0.6) still not at the tide gauges' rate, with
    // Siciliano's net accretion (1.7) it does ("the reef at Kure has kept pace").
    let kure = ReefSettings::site(Site::Kure);
    assert!(!keeps_up(kure.coral_mm_yr, lo));
    let algae = kure.clone().with_total(KURE_WITH_ALGAE_MM_YR);
    let net = kure.clone().with_total(KURE_NET_FORE_REEF_MM_YR);
    println!("Kure at -10 m: corals {:.1}, with algae {:.1} (below the {lo:.2}-{hi:.2} rise: printed), Siciliano net {:.1} mm/yr: keeps up {}", kure.coral_mm_yr, algae.coral_mm_yr + algae.other_mm_yr, net.coral_mm_yr + net.other_mm_yr, keeps_up(net.capacity_mm_yr(0.0), hi));
    assert!(keeps_up(net.capacity_mm_yr(0.0), hi));
    // What Grigg's shares imply for the carbonate needed at Kure: 0.2 / 0.60 to 0.2 / 0.22, and 0.2 / 0.20.
    let (need_lo, need_hi) = (0.2 / KURE_CORAL_SHARE_RANGE.1, 0.2 / KURE_CORAL_SHARE_RANGE.0);
    println!("carbonate needed at Kure implied by Grigg/Rooney: {need_lo:.2}-{need_hi:.2} mm/yr (Grigg 1983: {:.2}); the tide gauges' {lo:.2}-{hi:.2} is above it (printed)", 0.2 / KURE_CORAL_SHARE_GRIGG1983);
    assert!(near(need_lo, 0.333, 0.001) && near(need_hi, 0.909, 0.001));
    // The latitude facts: Kure's 29 N is inside both the guyot range and the drowning zone.
    assert!(DARWIN_POINT_LAT_N >= GUYOT_LAT_RANGE_N.0 && DARWIN_POINT_LAT_N <= GUYOT_LAT_RANGE_N.1);
    assert!(DARWIN_POINT_LAT_N >= ATOLL_DROWNING_ZONE_N.0 && DARWIN_POINT_LAT_N <= ATOLL_DROWNING_ZONE_N.1);
    // Run it: Kure's corals alone drown a reef at the modern rate; Hawaii's do not.
    let f: Vec<Forcing> = (0..300).map(|k| Forcing { sea_level_m: 1.47e-3 * 1000.0 * (k as f64 + 1.0), subsidence_m: 0.024e-3 * 1000.0, summit_m: 2000.0 }).collect();
    let rows = reef(&kure, 1000.0, 0.0, &f);
    let drown = rows.iter().find(|r| r.stage == Stage::Drowned).map(|r| r.t_years);
    println!("Kure, corals alone, modern rise: drowned after {:?} yr (50 m at ~1.3 mm/yr is ~39 kyr)", drown);
    assert!(drown.is_some());
    let rows = reef(&ReefSettings::site(Site::Hawaii), 1000.0, 0.0, &f);
    assert!(rows.iter().all(|r| r.stage != Stage::Drowned) && rows.last().unwrap().mode == Mode::KeepUp);
}

#[test]
fn drowned_reefs_at_the_deglaciation() {
    // A reef growing at the sea surface at the glacial maximum (-132 m, 19 ka)
    // against the deglacial rise of the sourced rates; with and without the NW
    // Hawaii subsidence of 2.6 mm/yr. Reefs of lower accretion drown earlier
    // (the Darwin Point's logic); every drowning happens while the rise outruns
    // the growth (Ludwig et al. 1991).
    let dt = 100.0;
    let n = 190usize;
    let mut ages = Vec::new();
    for site in [Site::Hawaii, Site::Oahu, Site::FrenchFrigateShoals, Site::Kure] {
        let f: Vec<Forcing> = (0..n)
            .map(|k| Forcing { sea_level_m: deglacial_sea_m(19.0 - (k as f64 + 0.5) * dt / 1000.0), subsidence_m: 2.6e-3 * dt, summit_m: 500.0 })
            .collect();
        let rows = reef(&ReefSettings::site(site), dt, -132.0, &f);
        let k = rows.iter().position(|r| r.stage == Stage::Drowned).expect("drowns");
        let r = rows[k];
        let t_ka = 19.0 - r.t_years / 1000.0;
        // Depth of the drowned top today: it sank 2.6 mm/yr since, and the sea rose to 0.
        let now = r.depth_m - r.sea_level_m + 2.6e-3 * (r.t_years_ago(19_000.0));
        println!("{site:?}: drowns at {t_ka:.1} ka at {:.0} m below the sea of {:.0} m; reef top now {now:.0} m down (Moore & Fornari: -150 m terrace drowned 13.25 ka; Webster: 12 drowned reefs)", r.depth_m, r.sea_level_m);
        assert!(r.rsl_mm_yr > r.growth_mm_yr, "{site:?}: drowns only while the rise outruns the growth");
        ages.push(t_ka);
    }
    assert!(ages.windows(2).all(|w| w[0] <= w[1]), "the poorer the reef the earlier it drowns: {ages:?}");
    // The depth arithmetic of a drowned terrace: depth now = subsidence x age + sea
    // level then (below today) + depth under the sea when it drowned.
    // Moore & Fornari: the -150 m terrace drowned 13.25 ka at 2.6 mm/yr:
    let sea_then = -deglacial_sea_m(13.25);
    let implied = 150.0 - 2.6e-3 * 13_250.0 - sea_then;
    println!("-150 m terrace, drowned 13.25 ka: implied depth under the sea when it drowned {implied:.0} m (reefs accrete only above -50 m, Fletcher p. 472; NWHI critical -30 to -40 m)");
    assert!(implied >= 0.0 && implied <= DROWN_DEPTH_M);
    // The older terraces: -390 m at 145 ka and -580 m at 255 ka. At a uniform 2.6 mm/yr
    // 255 ka is 663 m: more than the terrace's depth (the reef would have been above
    // the sea); Moore & Fornari find the rate was lower earlier (1.8 mm/yr to 3+).
    for (depth, ka) in [(390.0, 145.0), (580.0, 255.0)] {
        println!("-{depth} m terrace at {ka} ka: 2.6 mm/yr x age = {:.0} m, 1.8 mm/yr x age = {:.0} m", 2.6 * ka, 1.8 * ka);
    }
    assert!(2.6 * 255.0 > 580.0 && 1.8 * 255.0 < 580.0);
    println!("total subsidence over 450-500 ka: Ludwig 2.6 mm/yr x 475 ka = {:.2} km; Zhong & Watts (via MacGregor): ~1.5 km in 450 ka; Sharp & Renne 2.7 +- 0.7 x 402 ka = {:.2} km", 2.6 * 475.0 / 1000.0, 2.7 * 402.0 / 1000.0);
}

trait Ago {
    fn t_years_ago(&self, start: f64) -> f64;
}
impl Ago for ReefRow {
    fn t_years_ago(&self, start: f64) -> f64 {
        start - self.t_years
    }
}
