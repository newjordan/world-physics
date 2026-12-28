use super::*;

// The ground water's physics, alone: the profile's integrals, the solver against the closed forms (the Dupuit parabola, the Ghyben-Herzberg lens), the
// balance, the laws' limits. The realm's own tests are in `realm_water__tests.rs`. Benchmarks are printed, never asserted.
//
// Run: cd target/planet-cache/geolab && CARGO_TARGET_DIR=target/planet-cache/geolab-target-ground cargo test --offline --release --lib chem::ground -- --nocapture

const G: f64 = 9.80665;

/// A strip island: `w` cells across, the sea at both ends (cells at or under 0), `rows` rows (the top and bottom edges are no-flow), a ground `z` m high.
fn strip(w: usize, rows: usize, dx: f64, z: f64, k: f64, n: f64, delta: f64) -> (Vec<f64>, Solution) {
    let mut zm = vec![z; w * rows];
    for y in 0..rows {
        zm[y * w] = -1.0e-9;
        zm[y * w + w - 1] = -1.0e-9;
    }
    let block = vec![0u32; w * rows];
    let rech = vec![n; w * rows];
    let p = Profile::uniform(k, 0.1, 10.0 * z);
    let g = Grid { w, h: rows, dx_m: dx, z_m: &zm, block: &block, recharge_m_yr: &rech };
    let sol = solve(&g, &[p], delta, &Numerics::default(), None);
    ((0..w).map(|x| sol.head_m[w + x]).collect(), sol)
}

#[test]
fn the_solver_reproduces_the_dupuit_parabola_and_the_ghyben_herzberg_lens() {
    // an island 40 km across: land cells 1..39 of 1 km, the sea at the two ends. delta 0 is the plain Dupuit aquifer on a flat bed (h^2 = N x (2L - x) / K);
    // delta 33.3 (the realm's sea) and 40 (Earth's 1.025) are the lens, h^2 = N x (2L - x) / (K (1 + delta)) (Fetter 1972 as printed in Chesnaux et al.)
    let (k, n) = (1000.0, 0.1);
    for delta in [0.0, 33.3, 40.0] {
        let (hs, sol) = strip(41, 3, 1000.0, 1.0e4, k, n, delta);
        let mut worst = 0.0f64;
        for x in 1..40 {
            let xm = x as f64 * 1000.0;
            let exact = (n * xm * (40000.0 - xm) / (k * (1.0 + delta))).sqrt();
            worst = worst.max((hs[x] - exact).abs() / exact);
        }
        println!("[ground] delta {delta}: worst relative error {worst:.4} over the strip; {} Picard, {} CG iterations; imbalance {:.1e}", sol.outer, sol.cg, sol.imbalance());
        assert!(sol.converged, "delta {delta}: did not converge");
        // (the 1 km cells: the discretisation's error is under 1.5 % everywhere, 0.7 % measured)
        assert!(worst < 0.015, "delta {delta}: the head is {worst} off the closed form");
        assert!(sol.imbalance().abs() < 1.0e-6, "delta {delta}: the water does not balance: {}", sol.imbalance());
    }
}

#[test]
fn the_lens_closed_form_agrees_with_the_solver_and_the_interface_is_delta_times_the_head() {
    let delta = delta_of(1000.0, 1025.0);
    assert!((delta - 40.0).abs() < 1.0e-9);
    let (k, n, half) = (500.0, 0.3, 10_000.0);
    let h_mid = lens_head_m(0.0, half, n, k, delta);
    assert!((h_mid - sqrt(n * half * half / (k * 41.0))).abs() < 1.0e-12);
    assert_eq!(lens_head_m(half, half, n, k, delta), 0.0, "the lens has no head at the coast");
    // a uniform rock: the transmissivity of the fresh water is K x its thickness = K (1 + delta) h
    let p = Profile::uniform(k, 0.1, 1.0e5);
    let t = p.transmissivity(2000.0, 5.0, delta);
    assert!((t - k * 41.0 * 5.0).abs() < 1.0e-6 * t, "T {t} against {}", k * 41.0 * 5.0);
    // its water: porosity x (1 + delta) h
    assert!((p.water_m(2000.0, 5.0, delta) - 0.1 * 41.0 * 5.0).abs() < 1.0e-9);
    // the Kirchhoff potential is the integral of T over the head: K (1 + delta) h^2 / 2
    let phi = p.potential(2000.0, 5.0, delta);
    assert!((phi - k * 41.0 * 25.0 / 2.0).abs() < 1.0e-6 * phi, "potential {phi}");
}

#[test]
fn the_depth_law_is_continuous_integrates_exactly_and_is_saar_and_mangas_at_100_m() {
    let law = DepthLaw::default();
    // continuity at 0.8 km, where Saar & Manga's two laws meet
    let (a, b) = (law.f(800.0 - 1.0e-9), law.f(800.0 + 1.0e-9));
    assert!((a - b).abs() < 1.0e-6 * a);
    // the volcanic class (Gleeson 2011, -12.5) at 100 m against Saar & Manga's 5e-13 exp(-0.1 / 0.25 km) = 3.35e-13: within 6 %
    let class = pow(10.0, -12.5);
    let sm = 5.0e-13 * exp(-0.4);
    println!("[ground] Gleeson's volcanic class {:.3e} m2 at 100 m against Saar & Manga's {:.3e} (ratio {:.3})", class, sm, class / sm);
    assert!((class / sm - 1.0).abs() < 0.06);
    // the power law past 0.8 km is Manning & Ingebritsen's 1e-14 (z / 1 km)^-3.2 (in its own k_ref frame: the ratio of two depths)
    let r = law.f(4000.0) / law.f(2000.0);
    assert!((r - pow(2.0, -3.2)).abs() < 1.0e-9, "{r}");
    // the integral is the numerical one
    for &(x0, x1) in &[(0.0, 50.0), (0.0, 800.0), (300.0, 1500.0), (900.0, 9000.0), (0.0, 10000.0)] {
        let n = 200_000;
        let h = (x1 - x0) / n as f64;
        let num: f64 = (0..n).map(|i| law.f(x0 + (i as f64 + 0.5) * h)).sum::<f64>() * h;
        let ex = law.integral(x0, x1);
        assert!((num - ex).abs() < 1.0e-5 * ex, "[{x0}, {x1}]: {ex} against {num}");
    }
}

#[test]
fn the_profile_integrates_a_layered_column_exactly() {
    let law = DepthLaw::default();
    let strata = [Stratum { th_m: 30.0, k_m_yr: 2000.0, porosity: 0.2 }, Stratum { th_m: 200.0, k_m_yr: 10.0, porosity: 0.05 }];
    let below = Stratum { th_m: 0.0, k_m_yr: 0.5, porosity: 0.01 };
    let p = Profile::new(&strata, below, law, 10_000.0);
    // I(d) against a direct quadrature of K(z) = k_stratum f(z)
    let k_of = |z: f64| -> f64 {
        let k = if z < 30.0 { 2000.0 } else if z < 230.0 { 10.0 } else { 0.5 };
        k * law.f(z)
    };
    for d in [5.0, 29.0, 30.0, 100.0, 229.0, 231.0, 800.0, 3000.0, 9999.0] {
        let n = 400_000;
        let h = d / n as f64;
        let num: f64 = (0..n).map(|i| k_of((i as f64 + 0.5) * h)).sum::<f64>() * h;
        let got = p.cum_t(d);
        assert!((num - got).abs() < 2.0e-3 * got.max(1.0e-9), "I({d}) = {got} against {num}");
    }
    // pore water: exact (porosity is constant in each stratum, and the table has every edge)
    assert!((p.pore_m(30.0) - 6.0).abs() < 1.0e-9);
    assert!((p.pore_m(130.0) - (6.0 + 5.0)).abs() < 1.0e-9);
    assert!((p.pore_m(230.0) - (6.0 + 10.0)).abs() < 1.0e-9);
    assert!((p.pore_m(1230.0) - (6.0 + 10.0 + 10.0)).abs() < 1.0e-9);
    // J is the integral of I
    let d = 700.0;
    let n = 100_000;
    let h = d / n as f64;
    let num: f64 = (0..n).map(|i| p.cum_t((i as f64 + 0.5) * h)).sum::<f64>() * h;
    assert!((num - p.cum_j(d)).abs() < 1.0e-3 * p.cum_j(d), "J {} against {num}", p.cum_j(d));
    // a deeper water table is a smaller transmissivity: monotone
    let ts: Vec<f64> = [0.0, 10.0, 50.0, 200.0, 800.0].iter().map(|&h| p.transmissivity(1000.0, 1000.0 - h, 0.0)).collect();
    for w in ts.windows(2) {
        assert!(w[0] >= w[1], "the transmissivity grew with the depth: {ts:?}");
    }
}

#[test]
fn a_head_that_would_stand_over_the_ground_is_held_at_it_and_the_surplus_leaves_as_springs() {
    // a rock too tight for its recharge: the table is at the ground, every cell a spring, and the water leaves by the springs and the shore
    let (hs, sol) = strip(41, 3, 1000.0, 20.0, 5.0, 1.0, 40.0);
    for x in 1..40 {
        assert!(hs[x] <= 20.0 + 1.0e-9, "the head {} is over the ground", hs[x]);
    }
    let held = (1..40).filter(|&x| (hs[x] - 20.0).abs() < 1.0e-9).count();
    println!("[ground] a tight rock: {held} of 39 cells at the ground, springs take {:.3} of the recharge", sol.springs_m3_yr / sol.recharge_m3_yr);
    assert!(held >= 30, "the tight rock should hold its table at the ground nearly everywhere ({held})");
    assert!(sol.springs_m3_yr > 0.0);
    assert!(sol.imbalance().abs() < 1.0e-6, "{}", sol.imbalance());
    // a spring gives water: no spring cell takes any in
    for i in 0..sol.spring.len() {
        if sol.spring[i] {
            assert!(sol.spring_m3_yr[i] >= 0.0);
        }
    }
}

/// A rough, heterogeneous continent on the realm's own map size, for the balance and the monotone responses.
fn continent(amp: f64) -> (Vec<f64>, Vec<u32>) {
    let (w, h) = (240usize, 176usize);
    let mut z = vec![0.0; w * h];
    for y in 0..h {
        for x in 0..w {
            let (fx, fy) = (x as f64 / w as f64, y as f64 / h as f64);
            let a = (fx * 9.0).sin() * (fy * 7.0 + 1.0).cos() + 0.5 * (fx * 23.0 + fy * 17.0).sin() + 0.25 * (fx * 61.0).cos() * (fy * 53.0).sin();
            let edge = (fx.min(1.0 - fx).min(fy).min(1.0 - fy) * 6.0).min(1.0);
            z[y * w + x] = (amp * (a + 0.3) * edge + 40.0 * edge - 30.0).round();
        }
    }
    let block: Vec<u32> = (0..w * h).map(|i| (((i % w) / 8 + ((i / w) / 8) * 3) % 16) as u32).collect();
    (z, block)
}

fn profiles_of(k_ref: f64, spread: f64) -> Vec<Profile> {
    (0..16)
        .map(|b| {
            let k = k_ref * pow(10.0, (b as f64 - 7.5) * spread);
            Profile::new(&[Stratum { th_m: 50.0, k_m_yr: k * 3.0, porosity: 0.1 }], Stratum { th_m: 0.0, k_m_yr: k, porosity: 0.03 }, DepthLaw::default(), 10_000.0)
        })
        .collect()
}

#[test]
fn the_water_balances_on_a_rough_heterogeneous_continent_and_responds_the_right_way() {
    let (z, block) = continent(600.0);
    let profs = profiles_of(3000.0, 0.35);
    let run = |n: f64, kscale: f64| -> Solution {
        let ps: Vec<Profile> = if kscale == 1.0 { profs.clone() } else { profiles_of(3000.0 * kscale, 0.35) };
        let r = vec![n; 240 * 176];
        let g = Grid { w: 240, h: 176, dx_m: 1000.0, z_m: &z, block: &block, recharge_m_yr: &r };
        solve(&g, &ps, 33.3, &Numerics::default(), None)
    };
    let mean_depth = |s: &Solution| -> f64 {
        let v: Vec<f64> = (0..z.len()).filter(|&i| z[i] > 0.0).map(|i| z[i] - s.head_m[i]).collect();
        v.iter().sum::<f64>() / v.len() as f64
    };
    let base = run(0.3, 1.0);
    println!("[ground] continent: {} Picard, {} CG, converged {}, springs {:.3} of the recharge, shore {:.3}, imbalance {:.1e}, mean depth {:.1} m", base.outer, base.cg, base.converged, base.springs_m3_yr / base.recharge_m3_yr, base.coast_total_m3_yr / base.recharge_m3_yr, base.imbalance(), mean_depth(&base));
    assert!(base.converged && base.resid_m < 1.0e-6, "resid {} m", base.resid_m);
    assert!(base.imbalance().abs() < 1.0e-6, "{}", base.imbalance());
    for i in 0..z.len() {
        if z[i] > 0.0 {
            assert!(base.head_m[i] >= -1.0e-9 && base.head_m[i] <= z[i] + 1.0e-9, "cell {i}: head {} under ground {}", base.head_m[i], z[i]);
        }
    }
    // more rain: a higher table (shallower), more springs; a more permeable rock: a lower table (deeper)
    let wet = run(0.9, 1.0);
    let leaky = run(0.3, 10.0);
    println!("[ground] mean depth: {:.1} m at N 0.3, {:.1} m at N 0.9, {:.1} m at ten times the permeability", mean_depth(&base), mean_depth(&wet), mean_depth(&leaky));
    assert!(mean_depth(&wet) < mean_depth(&base));
    assert!(mean_depth(&leaky) > mean_depth(&base));
    assert!(wet.springs_m3_yr / wet.recharge_m3_yr >= base.springs_m3_yr / base.recharge_m3_yr);
    // the answer is the same from a warm start (the start is the ground's own head whatever is given): deterministic
    let r = vec![0.3; 240 * 176];
    let g = Grid { w: 240, h: 176, dx_m: 1000.0, z_m: &z, block: &block, recharge_m_yr: &r };
    let again = solve(&g, &profs, 33.3, &Numerics::default(), Some(&base.head_m));
    assert_eq!(again.head_m, base.head_m);
}

#[test]
fn the_laws_hold_at_their_limits() {
    let set = Set::default();
    // K = k rho g / mu: k = 1e-12 m2 is 9.8e-6 m/s on Earth, and goes with gravity
    let k = set.k_m_yr(-12.0, G);
    assert!((k / YEAR_S - 9.80665e-6).abs() < 1.0e-9, "{}", k / YEAR_S);
    assert!((set.k_m_yr(-12.0, 2.0 * G) / k - 2.0).abs() < 1.0e-12);
    // lava loses its permeability with age: monotone, held outside the points, the floor is the crystalline class
    let ages = [1.0e2, 1.0e4, 1.0e5, 1.0e6, 2.0e6, 5.0e6, 1.0e7, 1.0e9];
    let ks: Vec<f64> = ages.iter().map(|&a| set.basalt_log_k(a)).collect();
    for w in ks.windows(2) {
        assert!(w[0] >= w[1], "{ks:?}");
    }
    // RESTATED (WATER TABLE v2, 12-02): the points are now Hawaii's measured dike-free lava (`young_k_hawaii`: Kona 7,500 ft/d at 10 kyr, Koolau's
    // sqrt(1,500 x 2,000) ft/d at 2.2 Myr) in place of the Cascades judgments (-10.0, -13.0 at 2 Myr), which stay pinned to the bit in
    // `the_lava_law_is_hawaiis_dike_free_lava_and_the_old_law_is_kept_for_comparison` (`YOUNG_K_CASCADES`); the same exact equalities, on the new points.
    assert_eq!(ks[0], log_k_of_ft_d(7_500.0));
    assert_eq!(*ks.last().unwrap(), set.log_k_crystalline);
    assert!((set.basalt_log_k(2.2e6) - log_k_of_ft_d((1_500.0f64 * 2_000.0).sqrt())).abs() < 1.0e-12);
    // the debris' classes: coarse / fine by the grain, unconsolidated while young
    assert_eq!(set.debris(8, 1.0e5), Lith::UnconsolidatedCoarse);
    assert_eq!(set.debris(5, 1.0e5), Lith::Unconsolidated);
    assert_eq!(set.debris(2, 1.0e5), Lith::UnconsolidatedFine);
    assert_eq!(set.debris(8, 5.0e7), Lith::SiliciclasticCoarse);
    assert_eq!(set.debris(2, 5.0e7), Lith::SiliciclasticFine);
    // Gleeson's table, as printed
    let r = |l| Rock { lith: l, age_yr: 1.0e8, th_m: 1.0, porosity: 0.1 };
    assert_eq!(set.log_k(&r(Lith::Carbonate)), -11.8);
    assert_eq!(set.log_k(&r(Lith::Crystalline)), -14.1);
    assert_eq!(set.log_k(&r(Lith::SiliciclasticFine)), -16.5);
    assert_eq!(set.log_k(&r(Lith::UnconsolidatedCoarse)), -10.9);
    // infiltration excess: a ground that takes far more than the storm sheds none, far less sheds all, and it is monotone
    assert!(set.runoff_share(1.0e9) < 1.0e-9);
    assert!(set.runoff_share(1.0e-9) > 1.0 - 1.0e-6);
    let shares: Vec<f64> = [1.0e-3, 1.0, 10.0, 100.0, 1.0e3, 1.0e5].iter().map(|&k| set.runoff_share(k)).collect();
    for w in shares.windows(2) {
        assert!(w[0] >= w[1], "{shares:?}");
    }
    // at K = i the excess is 1 / e
    let i_m_yr = set.storm.mean_mm_h * 1.0e-3 * YEAR_S / 3600.0;
    assert!((set.runoff_share(i_m_yr) - exp(-1.0)).abs() < 1.0e-12);
    // the water-table ratio: R L^2 / (m K H d), the sources' worked example (R 0.1 m/yr, K 1e-7 m/s, H 100, d 500, L 10 km, m 8) gives 7.9
    let w = wtr(0.1, 10_000.0, 1.0e-7 * YEAR_S, 100.0, 500.0, 8.0);
    assert!((w - 7.9).abs() < 0.05, "{w}");
}

#[test]
fn fans_bins_hold_the_whole_land_once() {
    let depths = [0.0, 0.1, 0.5, 1.5, 2.5, 4.0, 7.0, 15.0, 30.0, 70.0, 150.0, 0.0, 6.0];
    let b = fan_bins(&depths);
    assert!((b.iter().sum::<f64>() - 100.0).abs() < 1.0e-9);
    assert!((b[0] - 200.0 / 13.0).abs() < 1.0e-9, "two of 13 at the surface");
    assert!((b[6] - 200.0 / 13.0).abs() < 1.0e-9, "7 and 6 m: 5-10 m");
    assert!((b[10] - 100.0 / 13.0).abs() < 1.0e-9, "150 m: over 100");
}

#[test]
fn a_hawaiian_basal_lens_printed_against_the_usgs_numbers() {
    // PP 1412-B p. B27: the unconfined basal lens has its water table "a foot or so above sea level at the shore, rising inland at about 1 to 2 ft/mi to an
    // altitude of about 10 ft above sea level several miles inland. A freshwater lens with this configuration is no more than about 400 ft thick".
    // An island 25 km across (Oahu between the Waianae and Koolau ranges), recharge 28 in/yr (0.71 m/yr: PP 1412-B's 792 Mgal/d over 593 mi2), dike-free
    // lava of K = 1500 ft/d (457 m/d: the Souza & Voss calibration, PP 1412-B p. B22) against the realm's own law for young basalt.
    let n = 0.71;
    let delta = 40.0;
    let ft = 0.3048;
    let mi = 1609.344;
    let mut s = String::new();
    for (tag, k_m_d) in [("USGS dike-free lava K = 1500 ft/d", 457.2), ("the realm's young basalt (k 1e-10 m2)", Set::default().k_m_yr(-10.0, G) / 365.25)] {
        let k = k_m_d * 365.25;
        let ground = 600.0; // the height of the shield above the coast: the lens is under it
        let w = 26usize;
        let mut zm = vec![ground; w * 3];
        for y in 0..3 {
            zm[y * w] = -1.0e-9;
            zm[y * w + w - 1] = -1.0e-9;
        }
        let block = vec![0u32; w * 3];
        let r = vec![n; w * 3];
        // (a uniform rock: the depth law is the realm's, not in this strip, so the comparison is of the closed form's physics)
        let p = Profile::uniform(k, 0.1, 10.0 * ground);
        let g = Grid { w, h: 3, dx_m: 1000.0, z_m: &zm, block: &block, recharge_m_yr: &r };
        let sol = solve(&g, &[p], delta, &Numerics::default(), None);
        let head = |km: usize| sol.head_m[w + km];
        let slope_ft_mi = (head(5) - head(2)) / ft / ((3.0 * 1000.0) / mi);
        s.push_str(&format!(
            "[ground] Hawaii lens, {tag}: head {:.2} ft at 1 km (USGS: about 1 ft at the shore), {:.1} ft at 8 km (USGS: about 10 ft several miles inland), slope {:.1} ft/mi at 2-5 km (USGS 1-2), the centre {:.1} ft, the lens {:.0} ft thick (USGS: no more than about 400)\n",
            head(1) / ft,
            head(8) / ft,
            slope_ft_mi,
            head(13) / ft,
            41.0 * head(13) / ft
        ));
    }
    print!("{s}");
}

#[test]
fn newton_and_picard_find_the_same_table() {
    // two methods of the same equation: the Picard iteration (damped, accelerated, in stages) and Newton-Krylov, on a rough heterogeneous continent
    let (z, block) = continent(600.0);
    let profs = profiles_of(3000.0, 0.35);
    let r = vec![0.3; 240 * 176];
    let g = Grid { w: 240, h: 176, dx_m: 1000.0, z_m: &z, block: &block, recharge_m_yr: &r };
    let a = solve(&g, &profs, 33.3, &Numerics::default(), None);
    let b = solve_picard(&g, &profs, 33.3, &Numerics { newton: false, ..Numerics::default() }, None);
    assert!(a.converged && b.converged, "newton {} picard {}", a.converged, b.converged);
    let mut worst = 0.0f64;
    for i in 0..z.len() {
        if z[i] > 0.0 {
            worst = worst.max((a.head_m[i] - b.head_m[i]).abs());
        }
    }
    println!("[ground] Newton {} rounds {} Krylov iterations, Picard {} rounds {} CG: the largest difference between the two tables {worst:.3} m", a.outer, a.cg, b.outer, b.cg);
    assert!(worst < 0.5, "the two methods are {worst} m apart");
    assert_eq!(a.spring.iter().filter(|&&s| s).count(), b.spring.iter().filter(|&&s| s).count());
}

#[test]
fn the_stiff_arid_case_converges_where_damped_picard_does_not() {
    // a high range under a dry sky: the recharge cannot be carried below a few hundred metres, the transmissivity is thousandfold between a deep table
    // and a shallow one. Newton from the ground's head finds the table; the residual is the proof
    let (w, h) = (60usize, 40usize);
    let mut z = vec![0.0; w * h];
    for y in 0..h {
        for x in 0..w {
            let d = ((x as f64 - 30.0).powi(2) + (y as f64 - 20.0).powi(2)).sqrt();
            z[y * w + x] = if d < 26.0 { 3000.0 * (1.0 - d / 26.0) + 5.0 } else { -50.0 };
        }
    }
    let block = vec![0u32; w * h];
    let r = vec![0.05; w * h];
    let prof = Profile::new(&[Stratum { th_m: 50.0, k_m_yr: 30.0, porosity: 0.05 }], Stratum { th_m: 0.0, k_m_yr: 3.0, porosity: 0.01 }, DepthLaw::default(), 10_000.0);
    let g = Grid { w, h, dx_m: 1000.0, z_m: &z, block: &block, recharge_m_yr: &r };
    let sol = solve(&g, &[prof], 33.3, &Numerics::default(), None);
    println!("[ground] stiff arid mountain: {} rounds, resid {:.1e} m, springs {:.2} of the recharge, converged {}", sol.outer, sol.resid_m, sol.springs_m3_yr / sol.recharge_m3_yr, sol.converged);
    assert!(sol.converged && sol.resid_m < 1.0e-6);
    assert!(sol.imbalance().abs() < 1.0e-6);
}

// ---------------------------------------------------------------------------
// THE STORM as a family and THE WEATHERED MANTLE (HANDOFF-FIRST-PRINCIPLES.md "THE WEATHERED MANTLE: SOURCES READ", "THE STORM: SOURCES READ")
// ---------------------------------------------------------------------------

#[test]
fn the_incomplete_gamma_function_is_the_closed_forms_where_there_are_some_and_a_quadrature_elsewhere() {
    // Q(1, x) = exp(-x); Q(2, x) = (1 + x) exp(-x); Q(3, x) = (1 + x + x^2 / 2) exp(-x); Q(1/2, x) = erfc(sqrt x)
    for &x in &[1.0e-9, 1.0e-3, 0.1, 0.5, 1.0, 2.5, 5.0, 12.0, 30.0, 80.0] {
        assert!((gamma_q(1.0, x) - exp(-x)).abs() <= 1.0e-14 * exp(-x).max(1.0e-300) + 1.0e-300, "Q(1, {x}) = {} against {}", gamma_q(1.0, x), exp(-x));
        let q2 = (1.0 + x) * exp(-x);
        assert!((gamma_q(2.0, x) - q2).abs() <= 1.0e-13 * q2 + 1.0e-300, "Q(2, {x})");
        let q3 = (1.0 + x + 0.5 * x * x) * exp(-x);
        assert!((gamma_q(3.0, x) - q3).abs() <= 1.0e-13 * q3 + 1.0e-300, "Q(3, {x})");
        let h = libm::erfc(sqrt(x));
        assert!((gamma_q(0.5, x) - h).abs() <= 1.0e-12 * h + 1.0e-300, "Q(1/2, {x}) = {} against erfc {}", gamma_q(0.5, x), h);
    }
    assert_eq!(gamma_q(2.7, 0.0), 1.0);
    // the series and the continued fraction meet at x = a + 1 without a step
    for &a in &[0.4, 1.0, 1.6667, 3.0, 7.5] {
        let (lo, hi) = (gamma_q(a, a + 1.0 - 1.0e-9), gamma_q(a, a + 1.0 + 1.0e-9));
        assert!((lo - hi).abs() < 1.0e-8, "a {a}: {lo} {hi}");
    }
    // monotone in x
    let qs: Vec<f64> = (0..60).map(|i| gamma_q(1.6667, 0.05 * i as f64 * i as f64 / 10.0)).collect();
    for w in qs.windows(2) {
        assert!(w[0] >= w[1], "{qs:?}");
    }
}

/// E[(P - K)+] / E[P] of a Weibull of mean 1 and shape `k` by Simpson's rule on the survival function in ln x (the tail runs to (x / scale)^k = 60): no
/// incomplete gamma in it.
fn weibull_share_by_quadrature(k: f64, k_over_mean: f64) -> f64 {
    let lam = 1.0 / tgamma(1.0 + 1.0 / k);
    let integrand = |t: f64| {
        let x = exp(t);
        exp(-pow(x / lam, k)) * x
    };
    let (lo, hi, n) = (libm::log(k_over_mean), libm::log(lam * pow(60.0, 1.0 / k)), 40_000);
    let h = (hi - lo) / n as f64;
    let mut sum = integrand(lo) + integrand(hi);
    for i in 1..n {
        sum += (if i % 2 == 1 { 4.0 } else { 2.0 }) * integrand(lo + i as f64 * h);
    }
    sum * h / 3.0
}

#[test]
fn the_storm_family_is_the_readers_table_and_the_exponential_at_shape_one() {
    // storm-intensity.md section 2 (the reader's own quadrature of the survival function): the share of the rain that is infiltration excess, K in units of
    // the mean; the exponential column and Weibull 0.6
    let table = [
        (0.5, 0.607, 0.698),
        (1.0, 0.368, 0.525),
        (2.0, 0.135, 0.324),
        (3.0, 0.0498, 0.213),
        (5.0, 0.0067, 0.103),
        (8.0, 0.00034, 0.040),
    ];
    for (r, exp_printed, weib_printed) in table {
        let (e, w) = (Storm { mean_mm_h: 3.7, shape: 1.0 }.excess_share(r * 3.7), Storm { mean_mm_h: 3.7, shape: 0.6 }.excess_share(r * 3.7));
        let tol_e = if exp_printed >= 0.1 { 5.0e-4 } else if exp_printed >= 0.001 { 5.0e-5 } else { 5.0e-6 };
        println!("[storm] K / mean {r}: exponential {e:.5} (printed {exp_printed}), Weibull 0.6 {w:.5} (printed {weib_printed})");
        assert!((e - exp_printed).abs() <= tol_e, "exponential at {r}: {e} against {exp_printed}");
        assert!((w - weib_printed).abs() <= 5.0e-4, "Weibull 0.6 at {r}: {w} against {weib_printed}");
    }
    // the same by quadrature, for the shapes the sources and the family's neighbours give, down to the tail
    for &k in &[0.4, 0.6, 0.8, 1.5, 2.0, 3.0] {
        for &r in &[0.05, 0.5, 1.0, 2.0, 4.0, 8.0] {
            let got = Storm { mean_mm_h: 1.0, shape: k }.excess_share(r);
            let quad = weibull_share_by_quadrature(k, r);
            assert!((got - quad).abs() <= 2.0e-6 * quad.max(1.0e-3) + 1.0e-9, "shape {k}, K / mean {r}: {got} against the quadrature {quad}");
        }
    }
    // shape 1 is the old expression to the last bit (and the mean scales K)
    for &mean in &[1.43, 2.12, 5.0, 0.3] {
        for &k in &[0.0, 1.0e-6, 0.37, 1.0, 3.6, 22.0, 400.0, 1.0e5] {
            let old = exp(-k / mean).clamp(0.0, 1.0);
            assert_eq!(Storm { mean_mm_h: mean, shape: 1.0 }.excess_share(k).to_bits(), old.to_bits(), "mean {mean}, K {k}");
        }
    }
    // the default is today's: the exponential of mean 5, and the realm's runoff share is the old closed form to the bit
    let set = Set::default();
    assert_eq!(set.storm, Storm { mean_mm_h: 5.0, shape: 1.0 });
    for &k_m_yr in &[1.0e-9, 1.0e-3, 0.7, 10.0, 125.0, 1.0e3, 1.0e5, 1.0e9] {
        let old = exp(-(k_m_yr * 1000.0 / (YEAR_S / 3600.0)) / 5.0).clamp(0.0, 1.0);
        assert_eq!(set.runoff_share(k_m_yr).to_bits(), old.to_bits(), "K {k_m_yr} m/yr");
    }
    // the heavier tail sheds more of a tight ground's water at K above the mean, and the same at K 0
    let (e, w) = (Storm { mean_mm_h: 5.0, shape: 1.0 }, Storm { mean_mm_h: 5.0, shape: 0.6 });
    assert!(w.excess_share(15.0) > e.excess_share(15.0) && w.excess_share(0.0) == 1.0 && e.excess_share(0.0) == 1.0);
}

#[test]
fn the_mantle_is_on_by_default_and_off_is_the_old_ground_water_to_the_bit() {
    // (renamed from `the_mantle_is_off_by_default_...`; the lead's decision of 11-28: the water is the default, so the default is `mantle: true`. The claim "off is the
    // old ground water to the bit" is the same: it is run on a set with the switch put off by hand)
    let set = Set::default();
    assert!(set.mantle, "on by default");
    let set = Set { mantle: false, ..set };
    let beds = [
        Rock { lith: Lith::Crystalline, age_yr: 3.0e7, th_m: 400.0, porosity: 0.01 },
        Rock { lith: Lith::Basalt, age_yr: 2.0e7, th_m: 120.0, porosity: 0.1 },
    ];
    let land = Land { e_mean_m_yr: 2.0e-5, e_end_m_yr: 1.5e-5, surface_age_yr: 2.0e7, zone_m: 18.288 };
    // off: nothing is laid, the profile is the beds' (as the old `profile_of`), the surface is the top bed's
    for top in &beds {
        assert!(set.mantle_over(top, &land).is_empty());
    }
    let g = 12.8;
    let p = set.profile_of(&beds, g);
    let strata: Vec<Stratum> = beds.iter().map(|r| set.stratum(r, g)).collect();
    let below = Stratum { th_m: 0.0, k_m_yr: set.k_m_yr(set.log_k_crystalline, g), porosity: set.below_porosity };
    let old = Profile::new(&strata, below, set.depth, set.d_max_m);
    let (a, b) = (p.tables(), old.tables());
    assert_eq!(a.0, b.0);
    assert_eq!(a.1, b.1);
    assert_eq!(a.2, b.2);
    assert_eq!(a.3, b.3);
    assert_eq!(set.surface_k_of(&beds, g), Some(set.surface_k_m_yr(&beds[0], g)));
    assert_eq!(set.surface_k_of(&[], g), None);
}

#[test]
fn the_mantle_follows_its_sources_and_denudes_own_soil_rule() {
    let mut set = Set::default();
    set.mantle = true;
    let m = &set.mantle_laws;
    // the fissured layer's K is the geometric mean of the three printed pumping tests (Marechal et al. 2003 Table 2): 3.94e-6 m/s
    let geo = pow(8.5e-7 * 8.0e-7 * 9.0e-5, 1.0 / 3.0);
    assert!((m.fissured_mean_k_m_s() - geo).abs() < 1.0e-18);
    println!("[mantle] saprolite {:.2e} m/s, fissured layer {:.3e} m/s over {} m, lava clay {:.3e} m/s (0.147 cm/h; Oahu's saprolite 3.5e-6 to 3.5e-9)", m.saprolite_k_m_s, geo, m.fissured_th_m, m.lava_clay_k_m_s());
    assert!((geo - 3.94e-6).abs() < 0.01e-6);
    assert!((m.lava_clay_k_m_s() - 4.0833e-7).abs() < 1.0e-10);
    assert!(m.lava_clay_k_m_s() < 3.5e-6 && m.lava_clay_k_m_s() > 3.5e-9, "inside Oahu's printed saprolite range");
    // conversion: on Earth's gravity (9.8) the printed K comes back (k = K / 9.8e6, K = k rho g / mu); on another gravity it scales with g
    let k_of = |l: Lith, g: f64| set.k_m_yr(set.log_k(&Rock { lith: l, age_yr: 1.0, th_m: 1.0, porosity: 0.1 }), g) / YEAR_S;
    assert!((k_of(Lith::Saprolite, 9.8) / 1.0e-6 - 1.0).abs() < 1.0e-12);
    assert!((k_of(Lith::Fissured, 9.8) / geo - 1.0).abs() < 1.0e-12);
    assert!((k_of(Lith::LavaClay, 9.8) / m.lava_clay_k_m_s() - 1.0).abs() < 1.0e-12);
    assert!((k_of(Lith::Saprolite, 12.8) / k_of(Lith::Saprolite, 9.8) - 12.8 / 9.8).abs() < 1.0e-12);

    let top_x = Rock { lith: Lith::Crystalline, age_yr: 3.0e7, th_m: 400.0, porosity: 0.02 };
    let top_l = Rock { lith: Lith::Basalt, age_yr: 2.0e7, th_m: 120.0, porosity: 0.1 };
    let zone = 18.288;
    let land = |e_mean: f64, e_end: f64, age: f64| Land { e_mean_m_yr: e_mean, e_end_m_yr: e_end, surface_age_yr: age, zone_m: zone };
    // crystalline rock: a soil (E under the soil production's 88 m/Myr) gives the saprolite over the zone and the fissured layer under it
    let mx = set.mantle_over(&top_x, &land(3.0e-5, 2.0e-5, 2.0e7));
    assert_eq!(mx.iter().map(|r| r.lith).collect::<Vec<_>>(), vec![Lith::Saprolite, Lith::Fissured]);
    assert_eq!(mx[0].th_m, zone);
    assert_eq!(mx[1].th_m, 37.5);
    assert_eq!(mx[0].porosity, 0.02);
    // bare: the mean E at or over the production, or no soil at the end, keeps the rock; so does a land with no zone
    assert!(set.mantle_over(&top_x, &land(denude::SOIL_P0_M_YR, 1.0e-5, 2.0e7)).is_empty());
    assert!(set.mantle_over(&top_x, &land(5.0e-5, denude::SOIL_P0_M_YR * 1.01, 2.0e7)).is_empty());
    assert!(set.mantle_over(&top_x, &Land { zone_m: 0.0, ..land(3.0e-5, 2.0e-5, 2.0e7) }).is_empty());
    // every other class is unchanged
    for l in [Lith::Carbonate, Lith::Evaporite, Lith::SiliciclasticCoarse, Lith::Unconsolidated, Lith::Saprolite] {
        assert!(set.mantle_over(&Rock { lith: l, age_yr: 1.0e8, th_m: 50.0, porosity: 0.1 }, &land(1.0e-5, 1.0e-5, 1.0e8)).is_empty(), "{l:?}");
    }
    // lava: the soil law must have had time to make 1.0 m. Under no denudation Heimsath et al.'s production makes it in 29.9 kyr (Hawaii's 30 kyr is the CHECK)
    let t_1m = |e: f64| -> f64 {
        let (mut lo, mut hi) = (1.0, 1.0e9);
        for _ in 0..200 {
            let mid = 0.5 * (lo + hi);
            if denude::soil_after_m(0.0, e, mid) >= 1.0 { hi = mid } else { lo = mid }
        }
        hi
    };
    let t0 = t_1m(0.0);
    println!("[mantle] the soil law's 1.0 m: {:.1} kyr under no denudation, {:.1} kyr at 5 m/Myr, {:.1} kyr at 10, {:.1} kyr at 15; none (steady soil under 1.0 m) from {:.1} m/Myr (Hawaii's switch, measured: about 30 kyr)", t0 / 1.0e3, t_1m(5.0e-6) / 1.0e3, t_1m(1.0e-5) / 1.0e3, t_1m(1.5e-5) / 1.0e3, 1.0e6 * denude::SOIL_P0_M_YR * exp(-1.0 / denude::SOIL_H0_M));
    assert!((t0 - 29.9e3).abs() < 0.1e3, "{t0}");
    assert!(set.mantle_over(&top_l, &land(1.0e-5, 1.0e-5, 0.9 * t_1m(1.0e-5))).is_empty(), "a lava younger than its soil's metre has no clay");
    let ml = set.mantle_over(&top_l, &land(1.0e-5, 1.0e-5, 1.1 * t_1m(1.0e-5)));
    assert_eq!(ml.iter().map(|r| r.lith).collect::<Vec<_>>(), vec![Lith::LavaClay]);
    assert_eq!(ml[0].th_m, zone);
    // a lava stripped fast enough that its steady soil is under 1.0 m never has the clay, however old (E over 16 m/Myr)
    assert!(set.mantle_over(&top_l, &land(2.0e-5, 2.0e-5, 1.0e9)).is_empty());
    assert!(!set.mantle_over(&top_l, &land(1.5e-5, 1.5e-5, 1.0e9)).is_empty());

    // the profile: a layer's transmissivity is its K times its thickness (Marechal's T = K b), on this planet's gravity; the rock under keeps its law
    let g = 12.8;
    let mut rocks = mx.clone();
    rocks.push(top_x);
    let p = set.profile_of(&rocks, g);
    let t_sap = p.cum_t(zone);
    let t_fis = p.cum_t(zone + 37.5) - p.cum_t(zone);
    let (k_sap, k_fis) = (set.k_m_yr(set.log_k(&mx[0]), g), set.k_m_yr(set.log_k(&mx[1]), g));
    assert!((t_sap / (k_sap * zone) - 1.0).abs() < 1.0e-9, "{t_sap} against {}", k_sap * zone);
    assert!((t_fis / (k_fis * 37.5) - 1.0).abs() < 1.0e-9, "{t_fis} against {}", k_fis * 37.5);
    // the bed under the mantle is the old stratum, starting at the mantle's foot
    let bare = set.profile_of(&[top_x], g);
    let foot = zone + 37.5;
    assert!((p.cum_t(foot + 100.0) - p.cum_t(foot) - (bare.cum_t(foot + 100.0) - bare.cum_t(foot))).abs() > 0.0, "the depth law runs on under the mantle: the same rock, deeper");
    assert!(p.cum_t(2000.0) > bare.cum_t(2000.0), "the mantle adds transmissivity");
    // M2: the surface's limit against the storm is the LEAST conductive layer of the mantle, not the top bed's
    let k_s = set.surface_k_of(&rocks, g).expect("a surface");
    assert_eq!(k_s, k_sap.min(k_fis));
    assert!(k_s > set.surface_k_m_yr(&top_x, g), "the saprolite takes more than the fresh rock");
    let mut clay_rocks = ml.clone();
    clay_rocks.push(top_l);
    assert_eq!(set.surface_k_of(&clay_rocks, g), Some(set.k_m_yr(set.log_k(&ml[0]), g)));
    // a mantle over a rock whose bulk is looser than it (a young lava under a clay) is still limited by the clay
    assert!(set.surface_k_of(&clay_rocks, g).unwrap() < set.surface_k_m_yr(&Rock { age_yr: 1.0e4, ..top_l }, g));
}

/// The share of the net water a ground of K (mm/h) sheds over its surface under a storm, as a ratio to what soaks in.
fn runoff_over_recharge(share: f64) -> f64 {
    if share < 1.0 { share / (1.0 - share) } else { f64::INFINITY }
}

#[test]
fn the_mantle_printed_against_hawaii_and_the_cascades() {
    // THE COLUMN: the overland share and the runoff over the recharge of a lava column by age, mantle off and on, against Perez-Fodich et al. 2024 (EPSL 635:
    // 118687, p. 3): runoff / recharge 0.07 on bedrock under 30 kyr and 1.14 over 30 kyr, rain over 1.54 m/yr (the realm's humid sky: 1.612). The soil
    // law decides when the clay is there (denudation E under no denudation, and at 5 and 10 m/Myr); the planet's gravity is Earth's (the sources' is).
    let g = 9.8;
    let storms: [(&str, Storm); 6] = [
        ("exp 5.00", Storm { mean_mm_h: 5.0, shape: 1.0 }),
        ("exp 1.43", Storm { mean_mm_h: 1.43, shape: 1.0 }),
        ("exp 2.12", Storm { mean_mm_h: 2.12, shape: 1.0 }),
        ("W0.6 1.43", Storm { mean_mm_h: 1.43, shape: 0.6 }),
        ("W0.6 2.12", Storm { mean_mm_h: 2.12, shape: 0.6 }),
        ("W0.6 5.00", Storm { mean_mm_h: 5.0, shape: 0.6 }),
    ];
    let mut s = String::new();
    s.push_str("[mantle:hawaii] lava column, runoff / recharge (overland share in brackets); Hawaii (Perez-Fodich 2024): 0.07 under 30 kyr, 1.14 over 30 kyr at over 1.54 m/yr of rain\n");
    s.push_str(&format!("[mantle:hawaii] {:>10} {:>9}", "age yr", "E m/Myr"));
    for (n, _) in &storms {
        s.push_str(&format!(" {:>16}", n));
    }
    s.push('\n');
    let mut set = Set::default();
    for mantle in [false, true] {
        set.mantle = mantle;
        for &age in &[1.0e3, 1.0e4, 3.0e4, 1.0e5, 1.0e6, 1.0e7] {
            for &e_myr in if mantle { &[0.0, 5.0, 10.0][..] } else { &[0.0][..] } {
                let top = Rock { lith: Lith::Basalt, age_yr: age, th_m: 100.0, porosity: 0.1 };
                let land = Land { e_mean_m_yr: e_myr * 1.0e-6, e_end_m_yr: e_myr * 1.0e-6, surface_age_yr: age, zone_m: 18.288 };
                let mut rocks = set.mantle_over(&top, &land);
                let has = !rocks.is_empty();
                rocks.push(top);
                let k = set.surface_k_of(&rocks, g).unwrap();
                s.push_str(&format!("[mantle:hawaii] {:>10.0e} {:>9} mantle {:<5} clay {:<5}", age, if mantle { format!("{e_myr}") } else { "-".into() }, mantle, has));
                for (_, st) in &storms {
                    let share = st.excess_share(k * 1000.0 / (YEAR_S / 3600.0));
                    s.push_str(&format!(" {:>7.3} ({:5.3})", runoff_over_recharge(share), share));
                }
                s.push('\n');
            }
        }
    }
    print!("{s}");

    // THE SPRINGS: a shield of lava of one age under the humid sky (net water 1.612 m/yr), the ground water solved on 1 km cells; the springs' discharge over the
    // island's land against the Cascades (Jefferson et al. 2010, ESPL 35:803, PDF p. 6; young-lava-erosion.md section 1): large-spring discharge 0.067 m3/s/km2 on
    // basalts under 12 ka, 0.026 on those of 25 to 780 ka, zero on older units (rain 2000-3500 mm/yr). The model's "springs" are every cell where the table
    // stands at the ground (the streams' baseflow), not the Cascades' large springs: the comparison is of the sequence (young: all of the rain under
    // ground; old: none), printed, not scored.
    let net = 1.612;
    let n = 61usize;
    let (cx, cy) = (30.0f64, 30.0f64);
    let z: Vec<f64> = (0..n * n)
        .map(|i| {
            let (x, y) = ((i % n) as f64, (i / n) as f64);
            let r = sqrt((x - cx) * (x - cx) + (y - cy) * (y - cy));
            if r < 26.0 { 5.0 + 1400.0 * (1.0 - r / 26.0) } else { -20.0 }
        })
        .collect();
    let land_km2 = z.iter().filter(|&&v| v > 0.0).count() as f64;
    let block = vec![0u32; n * n];
    let mut s = String::new();
    s.push_str("[mantle:cascades] lava shield 26 km in radius, 1400 m high, humid sky net 1.612 m/yr, exponential storm of mean 5 mm/h: springs' discharge (m3/s/km2 of land), share of the recharge that leaves as springs, overland share; Cascades 0.067 (<12 ka), 0.026 (25-780 ka), 0 (older)\n");
    for mantle in [false, true] {
        set.mantle = mantle;
        for &age in &[1.0e3, 1.0e4, 3.0e4, 1.0e5, 7.8e5, 2.0e6, 1.0e7] {
            let top = Rock { lith: Lith::Basalt, age_yr: age, th_m: 1400.0, porosity: 0.1 };
            let land = Land { e_mean_m_yr: 1.0e-5, e_end_m_yr: 1.0e-5, surface_age_yr: age, zone_m: 18.288 };
            let mut rocks = set.mantle_over(&top, &land);
            let has = !rocks.is_empty();
            rocks.push(top);
            let prof = set.profile_of(&rocks, g);
            let share = set.runoff_share(set.surface_k_of(&rocks, g).unwrap());
            let rech = vec![net * (1.0 - share); n * n];
            let grid = Grid { w: n, h: n, dx_m: 1000.0, z_m: &z, block: &block, recharge_m_yr: &rech };
            let sol = solve(&grid, &[prof], 33.3, &Numerics::default(), None);
            let springs_m3_s_km2 = sol.springs_m3_yr / YEAR_S / land_km2;
            s.push_str(&format!(
                "[mantle:cascades] mantle {:<5} clay {:<5} age {:>8.1e} yr: springs {:.4} m3/s/km2 ({:.3} of the recharge), shore {:.3}, overland share {:.3}, converged {}\n",
                mantle,
                has,
                age,
                springs_m3_s_km2,
                sol.springs_m3_yr / sol.recharge_m3_yr,
                sol.coast_total_m3_yr / sol.recharge_m3_yr,
                share,
                sol.converged
            ));
        }
    }
    print!("{s}");
}

#[test]
fn the_overland_share_by_rock_class_sky_and_storm_printed() {
    // BENCHMARK 2: what a column of each class sheds over the ground under each storm, and what runs off it a year (overland m/yr), by sky. The share is
    // sky-free (a share of the net water); the sky enters through E (the realm's relief law, `denude::denudation_in_climate_m_yr` at 200 m of relief and the sky's
    // net water: 1.612, 0.3, 0.05 m/yr) which decides whether the land carries a soil (E under 88 m/Myr) and whether a lava has had time to make 1.0 m of it.
    // judgment: 200 m of relief (the realm's land at N = 8 has a median relief of that order); the mantle's zone 18.288 m (Kauai's 60 ft).
    let storms: [(&str, Storm); 6] = [
        ("exp 5.00", Storm { mean_mm_h: 5.0, shape: 1.0 }),
        ("exp 1.43", Storm { mean_mm_h: 1.43, shape: 1.0 }),
        ("exp 2.12", Storm { mean_mm_h: 2.12, shape: 1.0 }),
        ("W0.6 1.43", Storm { mean_mm_h: 1.43, shape: 0.6 }),
        ("W0.6 2.12", Storm { mean_mm_h: 2.12, shape: 0.6 }),
        ("W0.6 5.00", Storm { mean_mm_h: 5.0, shape: 0.6 }),
    ];
    let skies = [("humid", 1.612), ("mild", 0.3), ("arid", 0.05)];
    let dset = denude::Settings::default();
    let mut s = String::new();
    for g in [9.8, 12.8] {
        s.push_str(&format!("[mantle:table] ===== gravity {g} m/s2 ({}) =====\n", if g == 9.8 { "Earth's: the sources' own" } else { "seed 22's" }));
        for (sky, net) in skies {
            let e = denude::denudation_in_climate_m_yr(&dset, 200.0, net);
            s.push_str(&format!("[mantle:table] {sky} sky, net water {net} m/yr, E at 200 m of relief {:.1} m/Myr (soil {})\n", e * 1.0e6, if e < denude::SOIL_P0_M_YR { format!("{:.2} m steady", denude::steady_soil_m(e)) } else { "none: bare".to_string() }));
            s.push_str(&format!("[mantle:table] {:<34}", "class (overland share, m/yr)"));
            for (n, _) in &storms {
                s.push_str(&format!(" {:>16}", n));
            }
            s.push('\n');
            let mut classes: Vec<(String, Vec<Rock>)> = Vec::new();
            let bed = |l: Lith, age: f64| Rock { lith: l, age_yr: age, th_m: 300.0, porosity: 0.05 };
            let mut with = Set::default();
            with.mantle = true;
            let off = Set::default();
            for (name, set_, l, age, surface) in [
                ("crystalline, no mantle", &off, Lith::Crystalline, 1.0e8, 1.0e8),
                ("crystalline, mantle (if soil)", &with, Lith::Crystalline, 1.0e8, 1.0e8),
                ("coarse sedimentary (-12.5)", &off, Lith::SiliciclasticCoarse, 1.0e8, 1.0e8),
                ("fine sedimentary (-16.5)", &off, Lith::SiliciclasticFine, 1.0e8, 1.0e8),
                ("carbonate (-11.8)", &off, Lith::Carbonate, 1.0e8, 1.0e8),
            ] {
                let top = bed(l, age);
                let mut rocks = set_.mantle_over(&top, &Land { e_mean_m_yr: e, e_end_m_yr: e, surface_age_yr: surface, zone_m: 18.288 });
                rocks.push(top);
                classes.push((name.to_string(), rocks));
            }
            for mantle in [false, true] {
                let set_ = if mantle { &with } else { &off };
                for &age in &[1.0e3, 1.0e4, 3.0e4, 1.0e5, 1.0e6, 1.0e7] {
                    let top = bed(Lith::Basalt, age);
                    let mut rocks = set_.mantle_over(&top, &Land { e_mean_m_yr: e, e_end_m_yr: e, surface_age_yr: age, zone_m: 18.288 });
                    let clay = !rocks.is_empty();
                    rocks.push(top);
                    classes.push((format!("lava {:.0e} yr, {}", age, if !mantle { "no mantle" } else if clay { "clay mantle" } else { "no clay yet" }), rocks));
                }
            }
            // the realm's law never goes under its background E0 (0.01 mm/yr = 10 m/Myr, Montgomery & Brandon 2002): a flat lava under the clay is at E = 10
            for &age in &[1.0e3, 1.0e4, 3.0e4, 1.0e5, 1.0e6, 1.0e7] {
                let top = bed(Lith::Basalt, age);
                let mut rocks = with.mantle_over(&top, &Land { e_mean_m_yr: 1.0e-5, e_end_m_yr: 1.0e-5, surface_age_yr: age, zone_m: 18.288 });
                let clay = !rocks.is_empty();
                rocks.push(top);
                classes.push((format!("lava {:.0e} yr, E 10 m/Myr, {}", age, if clay { "clay mantle" } else { "no clay yet" }), rocks));
            }
            for (name, rocks) in &classes {
                s.push_str(&format!("[mantle:table] {:<34}", name));
                for (_, st) in &storms {
                    let mut set = Set::default();
                    set.storm = *st;
                    let share = set.runoff_share(off.surface_k_of(rocks, g).unwrap());
                    s.push_str(&format!(" {:>7.3} {:>8.4}", share, share * net));
                }
                s.push('\n');
            }
        }
    }
    print!("{s}");
}

#[test]
fn the_storm_by_sky_is_earths_by_default_none_is_the_one_storm_and_each_sky_reads_its_own_storm() {
    // (the lead's pick of 11-27 20:45: Weibull 0.6 at Dunkerley 2019's wet-hour means, 1.43 mm/h humid and mild, 2.12 arid; the order is the realm's `runoff_m_per_yr`'s)
    // (renamed from `the_storm_by_sky_is_off_by_default_...`; the lead's decision of 11-28: the default is Earth's storm by sky. The "None: the one storm, to the bit" part
    // is the same claim, run on a set with `storm_by_sky: None` put by hand)
    let set = Set::default();
    assert_eq!(set.storm_by_sky, Some(Storm::earth_by_sky()), "Earth's by default");
    let set = Set { storm_by_sky: None, ..set };
    let ks = [0.0, 1.0e-6, 0.37, 1.0, 3.6, 22.0, 400.0, 1.0e5, 1.0e9];
    // None: every sky reads the one storm, and `runoff_share_in` is `runoff_share` to the bit
    for sky in 0..3 {
        assert_eq!(set.storm_in(sky), set.storm);
        for &k in &ks {
            assert_eq!(set.runoff_share_in(sky, k).to_bits(), set.runoff_share(k).to_bits(), "sky {sky} K {k}");
        }
    }
    // three equal entries are the one storm, to the bit (and a sky beyond the table is the last)
    let eq = Set { storm_by_sky: Some([set.storm; 3]), ..Set::default() };
    for sky in 0..3 {
        for &k in &ks {
            assert_eq!(eq.runoff_share_in(sky, k).to_bits(), set.runoff_share(k).to_bits());
        }
    }
    // Earth's: Weibull 0.6, 1.43 / 2.12 / 1.43 in the order humid, arid, mild
    let earth = Storm::earth_by_sky();
    assert_eq!(earth[0], Storm { mean_mm_h: 1.43, shape: 0.6 });
    assert_eq!(earth[1], Storm { mean_mm_h: 2.12, shape: 0.6 });
    assert_eq!(earth[2], Storm { mean_mm_h: 1.43, shape: 0.6 });
    let by = Set { storm_by_sky: Some(earth), ..Set::default() };
    for (sky, st) in earth.iter().enumerate() {
        assert_eq!(by.storm_in(sky), *st);
        for &k_m_yr in &[1.0e-9, 1.0e-3, 0.7, 10.0, 125.0, 1.0e3, 1.0e5, 1.0e9] {
            let k_mm_h = k_m_yr * 1000.0 / (YEAR_S / 3600.0);
            assert_eq!(by.runoff_share_in(sky, k_m_yr).to_bits(), st.excess_share(k_mm_h).to_bits(), "sky {sky} K {k_m_yr}");
        }
    }
    // the arid sky's heavier mean sheds more of a tight ground's water than the wet skies' at the same K above the mean
    let k = 4.0e-3 * (YEAR_S / 3600.0);
    assert!(by.runoff_share_in(1, k) > by.runoff_share_in(0, k), "the arid mean 2.12 sheds more than 1.43 at K 4 mm/h");
    assert_eq!(by.runoff_share_in(0, k).to_bits(), by.runoff_share_in(2, k).to_bits(), "the mild sky takes the wet value");
    // the share of a coarse sandstone's ground (Gleeson -12.5) in each sky, printed
    let rocks = [Rock { lith: Lith::SiliciclasticCoarse, age_yr: 5.0e7, th_m: 300.0, porosity: 0.1 }];
    let g_m_s2 = 9.8;
    for (sky, st) in earth.iter().enumerate() {
        let k = by.surface_k_of(&rocks, g_m_s2).unwrap();
        println!("[ground] storm by sky {sky}: Weibull 0.6 at {} mm/h sheds {:.4} of a coarse sandstone's water (K {:.1} mm/h)", st.mean_mm_h, by.runoff_share_in(sky, k), k * 1000.0 / (YEAR_S / 3600.0));
    }
}

// ---------------------------------------------------------------------------
// THE CLOSING OF THE STIFF PASSES: replay of the passes a shadow play recorded (`SHADOW_DUMP`, realm_water__tests.rs `dump_pass`)
// ---------------------------------------------------------------------------

/// A recorded pass: the ground, the blocks, the recharge and the profiles' tables, as `dump_pass` writes them.
struct Dumped {
    delta: f64,
    z: Vec<f64>,
    block: Vec<u32>,
    rech: Vec<f64>,
    profiles: Vec<Profile>,
}

fn read_dump(path: &str) -> Dumped {
    let text = std::fs::read_to_string(path).unwrap_or_else(|e| panic!("{path}: {e}"));
    let nums = |s: &str| -> Vec<f64> { s.split_whitespace().map(|x| x.parse::<f64>().expect("a number")).collect() };
    let (mut delta, mut z, mut block, mut rech, mut profiles) = (0.0, Vec::new(), Vec::new(), Vec::new(), Vec::new());
    for l in text.lines() {
        if let Some(r) = l.strip_prefix("delta ") {
            delta = r.trim().parse().expect("delta");
        } else if let Some(r) = l.strip_prefix("z ") {
            z = nums(r);
        } else if let Some(r) = l.strip_prefix("block ") {
            block = r.split_whitespace().map(|x| x.parse::<u32>().expect("a block")).collect();
        } else if let Some(r) = l.strip_prefix("rech ") {
            rech = nums(r);
        } else if let Some(r) = l.strip_prefix("profile ") {
            let t: Vec<Vec<f64>> = r.split('|').map(nums).collect();
            profiles.push(Profile::from_tables(t[0].clone(), t[1].clone(), t[2].clone(), t[3].clone()));
        }
    }
    Dumped { delta, z, block, rech, profiles }
}

/// The solver's replay of recorded passes: DUMPS (comma list of paths), ROUNDS (the Newton cap, default the realm's 150), RESCUE (0 / 1, default the settings'). Prints rounds, residual, imbalance and time.
#[test]
#[ignore = "replay of recorded passes (DUMPS=a.txt,b.txt ROUNDS=n RESCUE=0|1): prints the solver's rounds, residual, balance and time"]
fn replay_recorded_passes() {
    let paths: Vec<String> = std::env::var("DUMPS").unwrap_or_default().split(',').filter(|s| !s.is_empty()).map(String::from).collect();
    let mut nu = Numerics::default();
    if let Some(r) = std::env::var("ROUNDS").ok().and_then(|v| v.parse::<usize>().ok()) {
        nu.max_newton = r;
    }
    if let Some(r) = std::env::var("RESCUE").ok().and_then(|v| v.parse::<u8>().ok()) {
        nu.rescue = r != 0;
    }
    if let Some(r) = std::env::var("RESCUE_ROUNDS").ok().and_then(|v| v.parse::<usize>().ok()) {
        nu.rescue_rounds = r;
    }
    if let Some(r) = std::env::var("RESCUE_TOP").ok().and_then(|v| v.parse::<f64>().ok()) {
        nu.rescue_top = r;
    }
    if let Some(r) = std::env::var("PTC_ROUNDS").ok().and_then(|v| v.parse::<usize>().ok()) {
        nu.ptc_rounds = r;
    }
    if let Some(r) = std::env::var("PTC_MU").ok().and_then(|v| v.parse::<f64>().ok()) {
        nu.ptc_mu0 = r;
    }
    if let Some(r) = std::env::var("RESCUE_TOL").ok().and_then(|v| v.parse::<f64>().ok()) {
        nu.rescue_stage_tol_m = r;
    }
    for p in &paths {
        let d = read_dump(p);
        let g = Grid { w: 240, h: 176, dx_m: 1000.0, z_m: &d.z, block: &d.block, recharge_m_yr: &d.rech };
        let t0 = std::time::Instant::now();
        let sol = solve(&g, &d.profiles, d.delta, &nu, None);
        println!("[replay] {p}: converged {} rounds {} cg {} resid {:.2e} m imbalance {:+.2e} springs {} land {} {:.1} s", sol.converged, sol.outer, sol.cg, sol.resid_m, sol.imbalance(), sol.spring.iter().filter(|&&x| x).count(), d.z.iter().filter(|&&x| x > 0.0).count(), t0.elapsed().as_secs_f64());
    }
}

#[test]
fn the_rescue_closes_what_the_plain_newton_leaves_at_its_cap_and_never_touches_a_pass_that_closed() {
    // a strip island 40 km across (the Dupuit test's): from the ground's own head the plain Newton needs rounds. With a cap of 2 rounds it ends unclosed; the rescue (a continuation
    // in the recharge, `rescue_ladder`) closes it to the same table; with the default cap the plain rounds close and the rescue never runs, so the answer is the same to the bit on or off
    let (w, rows, dx, z, k, n, delta) = (41usize, 3usize, 1000.0, 1.0e4, 1000.0, 0.1, 33.3);
    let mut zm = vec![z; w * rows];
    for y in 0..rows {
        zm[y * w] = -1.0e-9;
        zm[y * w + w - 1] = -1.0e-9;
    }
    let block = vec![0u32; w * rows];
    let rech = vec![n; w * rows];
    let p = Profile::uniform(k, 0.1, 10.0 * z);
    let g = Grid { w, h: rows, dx_m: dx, z_m: &zm, block: &block, recharge_m_yr: &rech };
    let run = |nu: Numerics| solve(&g, &[p.clone()], delta, &nu, None);
    let bits = |s: &Solution| s.head_m.iter().map(|x| x.to_bits()).collect::<Vec<_>>();
    let base = Numerics::default();
    assert!(base.rescue, "the rescue is on in the settings");
    let (a, b) = (run(base), run(Numerics { rescue: false, ..base }));
    assert!(a.converged && b.converged && !a.rescued && !b.rescued, "the plain rounds close this pass");
    assert_eq!(bits(&a), bits(&b), "a pass that closes is the same to the bit with the rescue on or off");
    assert_eq!((a.outer, a.cg, a.resid_m.to_bits()), (b.outer, b.cg, b.resid_m.to_bits()));
    // (the first fallback, the plain rounds on from where they stopped, switched off here so that the ladder is what is under test)
    let capped = Numerics { max_newton: 2, rescue_extend: 0, ..base };
    let (off, on) = (run(Numerics { rescue: false, ..capped }), run(capped));
    assert!(!off.converged && !off.rescued, "two rounds do not close it ({} rounds, residual {:.2e} m)", off.outer, off.resid_m);
    assert!(on.converged && on.rescued && on.resid_m < base.resid_tol_m * 10.0, "the rescue closes it: {} rounds, residual {:.2e} m", on.outer, on.resid_m);
    let worst = (0..w * rows).map(|i| (on.head_m[i] - a.head_m[i]).abs()).fold(0.0f64, f64::max);
    println!("[ground] rescue: the plain Newton at a cap of 2 rounds ends at residual {:.2e} m; the rescue closes in {} rounds (residual {:.2e} m), the table within {worst:.1e} m of the plain answer", off.resid_m, on.outer, on.resid_m);
    assert!(worst < 1.0e-2, "the rescued table is the plain table: {worst}");
    // the first fallback alone (the rounds on, no ladder, no pseudo-transient) closes it too
    let extended = run(Numerics { rescue_stages: 0, ptc_rounds: 0, rescue_extend: 350, ..capped });
    let worst_ext = (0..w * rows).map(|i| (extended.head_m[i] - a.head_m[i]).abs()).fold(0.0f64, f64::max);
    println!("[ground] rescue: the rounds on alone close {} in {} rounds, the table within {worst_ext:.1e} m of the plain answer", extended.converged, extended.outer);
    assert!(extended.converged && extended.rescued && worst_ext < 1.0e-2);
    // the pseudo-transient fallback alone (the ladder given no stages) closes it too, to the same table
    let ptc = run(Numerics { rescue_stages: 0, ..capped });
    let worst_ptc = (0..w * rows).map(|i| (ptc.head_m[i] - a.head_m[i]).abs()).fold(0.0f64, f64::max);
    println!("[ground] rescue: the pseudo-transient fallback alone closes {} in {} rounds, the table within {worst_ptc:.1e} m of the plain answer", ptc.converged, ptc.outer);
    assert!(ptc.converged && ptc.rescued && worst_ptc < 1.0e-2, "the pseudo-transient fallback closes the strip island");
    println!("[ground] rescue: imbalance plain {:+.2e}, rescued {:+.2e}", a.imbalance(), on.imbalance());
    assert!((on.imbalance() - a.imbalance()).abs() < 1.0e-4, "the water balances as the plain pass's does");
}

#[test]
fn a_mantled_mountain_under_a_dry_sky_closes_by_the_rescue() {
    // THE STIFF CASE of the weathered mantle: a mountain 2.5 km high under a dry sky (0.01 m/yr reaches the table), its rock a saprolite of 18 m and a fissured layer of 37.5 m
    // (a transmissivity a thousandfold that of the crystalline rock under them, Marechal et al. 2003, Lachassagne et al.: `Set::mantle`) over 500 m of crystalline rock. The
    // transmissivity falls by orders at the mantle's foot, and the plain Newton rounds from the ground's own head do not close it (printed: at 150 rounds and at 20000 the
    // line search sits on a plateau of the residual, the regularisation having ratcheted up); the rescue does, to the residual and the balance of any other pass: first by starting the rounds again from the heads they reached (17 more rounds), and, with that switched off, by `rescue_ladder` (a continuation in the recharge).
    let (w, h) = (60usize, 40usize);
    let mut z = vec![0.0; w * h];
    for y in 0..h {
        for x in 0..w {
            let d = ((x as f64 - 30.0).powi(2) + (y as f64 - 20.0).powi(2)).sqrt();
            z[y * w + x] = if d < 26.0 { 2500.0 * (1.0 - d / 26.0) + 5.0 } else { -50.0 };
        }
    }
    let block = vec![0u32; w * h];
    let r = vec![0.01; w * h];
    let set = Set { mantle: true, ..Set::default() };
    let rocks = [
        Rock { lith: Lith::Saprolite, age_yr: 1.0e8, th_m: 18.3, porosity: 0.02 },
        Rock { lith: Lith::Fissured, age_yr: 1.0e8, th_m: 37.5, porosity: 0.02 },
        Rock { lith: Lith::Crystalline, age_yr: 1.0e8, th_m: 500.0, porosity: 0.01 },
    ];
    let prof = set.profile_of(&rocks, 12.8);
    let g = Grid { w, h, dx_m: 1000.0, z_m: &z, block: &block, recharge_m_yr: &r };
    let plain = solve(&g, &[prof.clone()], 33.3, &Numerics { rescue: false, ..Numerics::default() }, None);
    // (the first fallback, the plain rounds on from their heads with the regularisation started again, closes this pass in 17 more rounds: printed; it is switched off for the rest so
    // that the ladder, then the pseudo-transient rounds, are what is under test)
    let extended = solve(&g, &[prof.clone()], 33.3, &Numerics::default(), None);
    println!("[ground] mantled mountain: the rounds on (the first fallback): converged {} in {} rounds", extended.converged, extended.outer);
    assert!(extended.converged && extended.resid_m < 1.0e-5 && extended.imbalance().abs() < 1.0e-6);
    let sol = solve(&g, &[prof.clone()], 33.3, &Numerics { rescue_extend: 0, ..Numerics::default() }, None);
    println!(
        "[ground] mantled mountain: plain Newton {} rounds, residual {:.1e} m, converged {}; rescued {} rounds, residual {:.1e} m, imbalance {:+.1e}, springs {:.2} of the recharge, converged {}",
        plain.outer,
        plain.resid_m,
        plain.converged,
        sol.outer,
        sol.resid_m,
        sol.imbalance(),
        sol.springs_m3_yr / sol.recharge_m3_yr,
        sol.converged
    );
    assert!(sol.converged && sol.resid_m < 1.0e-5 && sol.imbalance().abs() < 1.0e-6, "the rescue closes the pass");
    // (if the plain rounds ever close it, the rescue is not run and the answers are the same pass: never touched)
    if plain.converged {
        assert!(!sol.rescued);
        assert_eq!(plain.head_m.iter().map(|x| x.to_bits()).collect::<Vec<_>>(), sol.head_m.iter().map(|x| x.to_bits()).collect::<Vec<_>>());
    } else {
        assert!(sol.rescued);
    }
    // the table is the steady state: every head is between the sea and the ground, and a second solve with a different ladder (top 8, stage tolerance 1e-3) gives the same table
    assert!((0..w * h).all(|i| z[i] <= 0.0 || (sol.head_m[i] >= -1.0e-9 && sol.head_m[i] <= z[i] + 1.0e-6)));
    let other = solve(&g, &[prof], 33.3, &Numerics { rescue_extend: 0, rescue_top: 8.0, rescue_stage_tol_m: 1.0e-3, ..Numerics::default() }, None);
    let worst = (0..w * h).map(|i| (other.head_m[i] - sol.head_m[i]).abs()).fold(0.0f64, f64::max);
    println!("[ground] mantled mountain: another ladder (top 8, stage tolerance 1e-3 m) closes {} in {} rounds; the largest head difference {worst:.2e} m", other.converged, other.outer);
    assert!(other.converged && worst < 1.0e-2, "the answer is the pass's, not the ladder's: {worst}");
    // (the second fallback, `ptc_loop`, does NOT close this pass alone in 3000 rounds, and the ladder does not close the recorded pass (seed 25, N=16, epoch 8's end pass) that the pseudo-transient rounds close in 167: the two are complementary)
}

// ---------------------------------------------------------------------------
// THE HILLSLOPE INSIDE THE CELL (`Set::hillslope`, `Hillslope`, `Drains`, `solve_with`): off by default, bit for bit; the ground's law against the paper's own numbers; the
// saturated share and its linear limit; the drain
// ---------------------------------------------------------------------------

fn bits(v: &[f64]) -> Vec<u64> {
    v.iter().map(|x| x.to_bits()).collect()
}

/// The linear law with the density ratio of 1 and K = 0.01 m2/yr, L = 100 m: the design's first form (relief E L^2 / 2K).
fn linear_hill() -> Hillslope {
    Hillslope { length_m: 100.0, diffusivity_m2_yr: 0.01, critical_gradient: f64::INFINITY, density_ratio: 1.0, min_shed: 0.01 }
}

#[test]
fn the_hillslope_is_on_by_default_and_a_pass_without_drains_is_the_old_pass_to_the_bit() {
    // RE-PINNED 11-28 (the lead): the first line said the rule is off by default, and the test's name with it. The rule is the default now (`Set::hillslope`'s
    // judgment line says why). What the test holds is unchanged: a pass given no drains, or drains no cell has, is the pass before the rule, to the bit.
    assert_eq!(Set::default().hillslope, Some(Hillslope::default()));
    let (z, block) = continent(600.0);
    let profs = profiles_of(3000.0, 0.35);
    let r = vec![0.3; 240 * 176];
    let g = Grid { w: 240, h: 176, dx_m: 1000.0, z_m: &z, block: &block, recharge_m_yr: &r };
    let a = solve(&g, &profs, 33.3, &Numerics::default(), None);
    let b = solve_with(&g, &profs, 33.3, &Numerics::default(), None, None);
    // (a pass given drains that no cell has: the same pass too)
    let none = Drains { stage_m: vec![f64::NAN; z.len()], e_m_yr: vec![f64::NAN; z.len()], l_m: vec![100.0; z.len()], law: Hillslope::default() };
    let c = solve_with(&g, &profs, 33.3, &Numerics::default(), None, Some(&none));
    for (name, s) in [("solve_with None", &b), ("drains no cell has", &c)] {
        assert_eq!(bits(&a.head_m), bits(&s.head_m), "{name}: heads");
        assert_eq!(a.spring, s.spring, "{name}: springs");
        assert_eq!(bits(&a.spring_m3_yr), bits(&s.spring_m3_yr), "{name}: spring flows");
        assert_eq!(bits(&a.coast_m3_yr), bits(&s.coast_m3_yr), "{name}: coast flows");
        assert_eq!(a.springs_m3_yr.to_bits(), s.springs_m3_yr.to_bits(), "{name}: springs total");
        assert_eq!((a.outer, a.cg, a.converged), (s.outer, s.cg, s.converged), "{name}: rounds");
        assert_eq!(a.resid_m.to_bits(), s.resid_m.to_bits(), "{name}: residual");
        assert!(s.stream_m3_yr.iter().all(|&x| x == 0.0) && s.streams_m3_yr == 0.0, "{name}: no stream water");
        assert!(s.hill_sat.iter().all(|x| x.is_nan()), "{name}: no saturated share");
    }
    println!("[hillslope] no drains: solve, solve_with None and drains no cell has agree to the bit ({} rounds, springs {:.4e} m3/yr)", a.outer, a.springs_m3_yr);
}

#[test]
fn the_default_hillslope_is_lifeless_and_inside_the_sourced_ranges() {
    let d = Hillslope::default();
    // the lifeless range read: Dry Valleys 1e-5 to 1e-4, Earth's unvegetated sites 5.1e-5 to 3.3e-3, rain splash 4.9e-4 to 7.0e-4 (hillslope-creep.md 1.1, 1.2, 1.6)
    assert!((1.0e-5..=3.3e-3).contains(&d.diffusivity_m2_yr), "K {}", d.diffusivity_m2_yr);
    // the abiotic critical gradient (Roering et al. 2001 Geology: 0.56 +- 0.02), against 0.8-1.25 on vegetated Earth
    assert!((d.critical_gradient - 0.56).abs() < 1.0e-12);
    assert!((1.5..=2.0).contains(&d.density_ratio));
    assert!((15.0..=200.0).contains(&d.length_m));
    assert!(d.applies(0.19) && !d.applies(1.0e-9));
    assert!(!d.is_linear() && linear_hill().is_linear());
}

#[test]
fn the_nonlinear_profile_is_roerings_law_and_reproduces_his_table_1() {
    // R*(E*) as the paper's eq. 10, against its Table 1: E* 6.33 gives R* 0.65 (Oregon Coast Range), E* 1.68 gives 0.33 (Gabilan Mesa); the reader's table from eq. 10 gives
    // 0.648 and 0.336
    let (r1, r2) = (relief_star(6.33), relief_star(1.68));
    println!("[hillslope] Roering et al. 2007 Table 1: R*(6.33) = {r1:.4} (printed 0.65), R*(1.68) = {r2:.4} (printed 0.33)");
    assert!((r1 - 0.648).abs() < 1.0e-3 && (r2 - 0.336).abs() < 1.0e-3);
    assert!((r1 - 0.65).abs() < 0.005 && (r2 - 0.33).abs() < 0.01);
    // the reader's other points of eq. 10
    for (es, rs) in [(0.1, 0.025), (0.5, 0.121), (1.0, 0.226), (2.0, 0.377), (5.0, 0.597), (10.0, 0.734), (20.0, 0.834), (100.0, 0.951), (1000.0, 0.993)] {
        assert!((relief_star(es) - rs).abs() < 1.0e-3, "E* {es}: {} against {rs}", relief_star(es));
    }
    // R* is about E*/4 for small E* and never over 1
    assert!((relief_star(1.0e-4) - 2.5e-5).abs() < 1.0e-9);
    assert!(relief_star(1.0e6) < 1.0 && relief_star(1.0e6) > 0.999);
    // the sites of Table 1 from their own inputs: Oregon K 0.003, S_c 1.2, E 0.1 mm/yr, rho 2.0, L_H 57 m (relief printed 44 m, E* 6.3); Gabilan K 0.038, S_c 1.2, E 0.36 mm/yr,
    // rho 1.5, L_H 72 m (relief printed 29 m, E* 1.68)
    let oregon = Hillslope { length_m: 57.0, diffusivity_m2_yr: 0.003, critical_gradient: 1.2, density_ratio: 2.0, min_shed: 0.0 };
    let gabilan = Hillslope { length_m: 72.0, diffusivity_m2_yr: 0.038, critical_gradient: 1.2, density_ratio: 1.5, min_shed: 0.0 };
    println!(
        "[hillslope] Oregon: E* {:.2} (printed 6.3), relief {:.1} m (printed 44), mean gradient {:.2} (printed 0.78); Gabilan: E* {:.2} (printed 1.68), relief {:.1} m (printed 29), mean gradient {:.2} (printed 0.40)",
        oregon.e_star(1.0e-4),
        oregon.relief_m(1.0e-4),
        oregon.relief_m(1.0e-4) / 57.0,
        gabilan.e_star(3.6e-4),
        gabilan.relief_m(3.6e-4),
        gabilan.relief_m(3.6e-4) / 72.0
    );
    assert!((oregon.relief_m(1.0e-4) - 44.0).abs() < 1.0, "{}", oregon.relief_m(1.0e-4));
    assert!((gabilan.relief_m(3.6e-4) - 29.0).abs() < 1.0, "{}", gabilan.relief_m(3.6e-4));
    assert!((oregon.relief_m(1.0e-4) / 57.0 - 0.78).abs() < 0.03 && (gabilan.relief_m(3.6e-4) / 72.0 - 0.40).abs() < 0.03);
    // the profile is the paper's eq. 7 (written out again here) and its gradient eq. 6, for the Oregon hillslope
    let (k, sc, rho, e, l) = (0.003f64, 1.2f64, 2.0f64, 1.0e-4f64, 57.0f64);
    let eq7 = |x: f64| {
        let a = 2.0 * rho * e * x / (k * sc);
        let r = (1.0 + a * a).sqrt();
        k * sc * sc / (2.0 * rho * e) * ((0.5 * (r + 1.0)).ln() - r + 1.0)
    };
    let eq6 = |x: f64| {
        let a = 2.0 * rho * e * x / (k * sc);
        k * sc * sc / (2.0 * rho * e * x) * ((1.0 + a * a).sqrt() - 1.0)
    };
    let mut worst = 0.0f64;
    for j in 0..=20 {
        let xf = j as f64 / 20.0;
        let g = oregon.ground_m(e, xf);
        worst = worst.max((g - (eq7(xf * l) - eq7(l))).abs());
        if j > 0 {
            worst = worst.max((oregon.gradient(e, xf) - eq6(xf * l)).abs());
            // the gradient is the profile's own slope
            let h = 1.0e-5;
            let slope = (oregon.ground_m(e, xf - h) - oregon.ground_m(e, xf + h)) / (2.0 * h * l);
            worst = worst.max((slope - oregon.gradient(e, xf)).abs() * 1.0e-2);
        }
    }
    assert!(worst < 1.0e-9, "eqs. 6 and 7 against the code: {worst}");
    assert!(oregon.ground_m(e, 1.0).abs() < 1.0e-12 && (oregon.ground_m(e, 0.0) - oregon.relief_m(e)).abs() < 1.0e-12);
    // never over S_c L, and the plane's mean over the channel is half of it
    let steep = Hillslope { length_m: 100.0, diffusivity_m2_yr: 5.0e-4, critical_gradient: 0.56, density_ratio: 2.0, min_shed: 0.0 };
    assert!(steep.relief_m(1.0) <= 0.56 * 100.0 && steep.relief_m(1.0) > 0.99 * 56.0);
    assert!((steep.mean_ground_m(1.0) / steep.relief_m(1.0) - 0.5).abs() < 0.01, "a plane: {}", steep.mean_ground_m(1.0) / steep.relief_m(1.0));
    // the linear sub-case: the parabola, relief (rho_r/rho_s) E L^2 / 2K, the mean over the channel 2/3 of it; and the nonlinear profile with a huge S_c is the same
    let lin = Hillslope { density_ratio: 2.0, ..linear_hill() };
    assert!((lin.relief_m(1.0e-4) - 2.0 * 1.0e-4 * 1.0e4 / 0.02).abs() < 1.0e-9);
    assert!((lin.mean_ground_m(1.0e-4) - 2.0 / 3.0 * lin.relief_m(1.0e-4)).abs() < 1.0e-9);
    let big = Hillslope { critical_gradient: 1.0e9, ..lin };
    for xf in [0.0, 0.3, 0.7, 1.0] {
        assert!((big.ground_m(1.0e-4, xf) - lin.ground_m(1.0e-4, xf)).abs() < 1.0e-6 * lin.relief_m(1.0e-4), "x {xf}: {} against {}", big.ground_m(1.0e-4, xf), lin.ground_m(1.0e-4, xf));
    }
    let tiny_e = 1.0e-10;
    assert!((Hillslope { density_ratio: 2.0, ..big }.relief_m(tiny_e) / lin.relief_m(tiny_e) - 1.0).abs() < 1.0e-6);
}

#[test]
fn the_linear_hillslope_is_two_parabolas_over_a_channel_and_the_criterion_is_n_over_t_against_the_density_ratio_e_over_k() {
    // Perron's ground and Carlston's table in the linear sub-case, with the density ratio: z(x) = (rho E / 2K)(L^2 - x^2), h(x) = (N / 2T)(L^2 - x^2), against a quadrature
    let hill = Hillslope { density_ratio: 2.0, ..linear_hill() };
    let (e, n, t) = (1.0e-4, 0.24, 7000.0);
    let l = hill.length_m;
    assert!((hill.relief_m(e) - 100.0).abs() < 1.0e-9, "2 x 1e-4 x 1e4 / 0.02 = 100 m");
    assert!((hill.mound_m(n, t) - 0.24 * 1.0e4 / 14000.0).abs() < 1.0e-12);
    let steps = 200_000usize;
    let (mut mean_z, mut mean_h, mut mean_under) = (0.0f64, 0.0f64, 0.0f64);
    for k in 0..steps {
        let x = (k as f64 + 0.5) / steps as f64 * l;
        let z = 2.0 * e / (2.0 * 0.01) * (l * l - x * x);
        let h = n / (2.0 * t) * (l * l - x * x);
        mean_z += z / steps as f64;
        mean_h += h / steps as f64;
        mean_under += (z - h) / steps as f64;
    }
    assert!((mean_z - hill.mean_ground_m(e)).abs() < 1.0e-4, "the mean ground over the channel is 2/3 of the relief: {mean_z}");
    // the mean head over the stage is N L^2 / 3T, and the drain 3T / L^2 of it takes N
    assert!((mean_h - n * l * l / (3.0 * t)).abs() < 1.0e-6, "{mean_h}");
    assert!((3.0 * t / (l * l) * mean_h - n).abs() < 1.0e-6);
    // the mean depth under the whole hillslope, (L^2 / 3)((rho E / K) - N/T), is the unsaturated part's (all of it) mean
    let nt = n / t;
    assert!((mean_under - hill.mean_unsaturated_depth_m(e, nt)).abs() < 1.0e-4, "{mean_under} against {}", hill.mean_unsaturated_depth_m(e, nt));
    assert!((hill.mean_unsaturated_depth_m(e, nt) - l * l / 3.0 * (2.0 * e / 0.01 - nt)).abs() < 1.0e-9);
    // THE LINEAR LIMIT OF THE SATURATED SHARE: 1 where N/T >= (rho_r/rho_s) E / K, 0 under it, whatever L is
    for &len in &[15.0, 100.0, 160.0] {
        for &(rho, k) in &[(1.0, 0.01), (2.0, 0.01), (2.0, 5.0e-4), (1.5, 0.038)] {
            let hs = Hillslope { length_m: len, density_ratio: rho, diffusivity_m2_yr: k, ..linear_hill() };
            let crit = rho * 1.0e-4 / k;
            for &(nt, below) in &[(0.5 * crit, true), (0.999 * crit, true), (1.001 * crit, false), (2.0 * crit, false)] {
                let share = hs.saturated_share(1.0e-4, nt);
                assert_eq!(share, if below { 0.0 } else { 1.0 }, "L {len}, rho {rho}, K {k}, N/T {nt:.3e} against {crit:.3e}");
            }
        }
    }
    // the same with a critical gradient so large that the law is linear in all but name
    let big = Hillslope { critical_gradient: 1.0e9, ..hill };
    for &nt in &[0.5 * 0.02, 1.5 * 0.02] {
        assert_eq!(big.saturated_share(1.0e-4, nt), hill.saturated_share(1.0e-4, nt));
    }
    // no mean depth where the table would stand over the ground
    assert_eq!(hill.mean_unsaturated_depth_m(e, 10.0), 0.0);
}

#[test]
fn the_nonlinear_saturated_share_starts_at_the_foot_and_is_the_stretch_where_the_table_is_over_the_ground() {
    let hill = Hillslope { length_m: 100.0, diffusivity_m2_yr: 0.003, critical_gradient: 1.2, density_ratio: 2.0, min_shed: 0.01 };
    let e = 1.0e-4;
    let (l, r, s_l) = (hill.length_m, hill.relief_m(e), hill.gradient(e, 1.0));
    println!("[hillslope] nonlinear hillslope: relief {r:.1} m, gradient at the channel {s_l:.3}, mean ground over the channel {:.1} m ({:.3} of the relief)", hill.mean_ground_m(e), hill.mean_ground_m(e) / r);
    // the foot is saturated iff N L / T > S(L); the whole hillslope iff N L^2 / 2T >= R
    let nt_foot = s_l / l;
    let nt_all = 2.0 * r / (l * l);
    assert_eq!(hill.saturated_share(e, 0.999 * nt_foot), 0.0);
    let just = hill.saturated_share(e, 1.001 * nt_foot);
    assert!(just > 0.0 && just < 0.05, "just over the foot's threshold only the foot: {just}");
    assert_eq!(hill.saturated_share(e, nt_all), 1.0);
    assert!(hill.saturated_share(e, 0.999 * nt_all) < 1.0 && hill.saturated_share(e, 0.999 * nt_all) > 0.9);
    // monotone in the supply, and against a brute force over a fine grid of the hillslope's length
    let mut last = 0.0f64;
    for k in 0..=60 {
        let nt = nt_foot * (0.9 + 0.1 * k as f64 * (nt_all / nt_foot - 0.9) / 6.0 * 0.1);
        let share = hill.saturated_share(e, nt);
        assert!(share + 1.0e-12 >= last, "monotone: {share} after {last}");
        last = share;
        let steps = 20_000usize;
        let brute = (0..steps).filter(|&j| { let x = (j as f64 + 0.5) / steps as f64; hill.table_m(nt, x) >= hill.ground_m(e, x) }).count() as f64 / steps as f64;
        assert!((brute - share).abs() < 2.0e-4, "N/T {nt:.3e}: brute {brute} against {share}");
        // and the saturated stretch is the foot: every point from x_c to the channel is at or over the ground, every point before it under
        let x_c = 1.0 - share;
        if share > 0.0 && share < 1.0 {
            assert!(hill.table_m(nt, x_c + 1.0e-3) >= hill.ground_m(e, x_c + 1.0e-3) - 1.0e-9 && hill.table_m(nt, x_c - 1.0e-3) < hill.ground_m(e, x_c - 1.0e-3));
        }
    }
    // the mean depth under the unsaturated part against a quadrature, and the depth profile's own count of zeros against the share
    let nt = 0.5 * (nt_foot + nt_all);
    let share = hill.saturated_share(e, nt);
    let prof = hill.depth_profile_m(e, nt, 1000);
    let zeros = prof.iter().filter(|&&d| d <= 0.0).count() as f64 / 1000.0;
    let (mut sum, mut cnt) = (0.0f64, 0usize);
    for &d in &prof {
        if d > 0.0 {
            sum += d;
            cnt += 1;
        }
    }
    println!("[hillslope] at N/T {nt:.3e}: share saturated {share:.4} (depth profile: {zeros:.4}), mean depth under the rest {:.3} m (profile: {:.3})", hill.mean_unsaturated_depth_m(e, nt), sum / cnt as f64);
    assert!((zeros - share).abs() < 2.0e-3);
    assert!((sum / cnt as f64 - hill.mean_unsaturated_depth_m(e, nt)).abs() < 0.01 * hill.mean_unsaturated_depth_m(e, nt) + 1.0e-3);
    // the linear limit of the nonlinear law's own threshold: S(L)/L is rho E / K as the hillslope gets gentle
    let gentle = Hillslope { critical_gradient: 1.0e6, ..hill };
    assert!((gentle.gradient(1.0e-8, 1.0) / gentle.length_m - 2.0 * 1.0e-8 / 0.003).abs() < 1.0e-6 * 2.0 * 1.0e-8 / 0.003);
}

#[test]
fn a_cell_lower_than_its_hillslope_is_high_has_a_shorter_hillslope_and_its_stage_is_the_sea() {
    let hill = Hillslope::default();
    let e = 1.0e-4;
    let mean = hill.mean_ground_m(e);
    println!("[hillslope] the default hillslope's mean height over its channel at E {e}: {mean:.1} m (relief {:.1} m)", hill.relief_m(e));
    let z = [500.0, mean + 1.0, 18.0, 0.5, -5.0, 300.0];
    let es = [e, e, e, e, e, f64::NAN];
    let dr = hill.drains(&z, &es);
    // a cell as high as the hillslope's mean or over it keeps the law's length and a stage that far under its ground
    assert_eq!(dr.l_m[0], hill.length_m);
    assert!((dr.stage_m[0] - (500.0 - mean)).abs() < 1.0e-9);
    assert!((dr.stage_m[1] - 1.0).abs() < 1.0e-9);
    // a lower cell has a stage at the sea and a hillslope shortened until its mean height over the channel is the cell's own height
    for i in [2, 3] {
        assert_eq!(dr.stage_m[i], 0.0);
        assert!(dr.l_m[i] < hill.length_m && dr.l_m[i] > 0.0);
        let short = dr.law_at(i);
        assert!((short.mean_ground_m(e) - z[i]).abs() < 1.0e-6, "cell {i}: mean {} against the cell's {}", short.mean_ground_m(e), z[i]);
    }
    assert!(dr.l_m[3] < dr.l_m[2], "the lower the cell, the shorter its hillslope");
    // the sea and the cell the rule does not apply to have none
    assert!(dr.stage_m[4].is_nan() && dr.stage_m[5].is_nan());
    // in the solver: a low plateau (18 m, a stream at the sea) closes, its head is over the sea and its depth under its own ground
    let (zc, n, k, delta) = (18.0, 0.3, 3.3, 0.0);
    let (sol, stage, _) = plateau(zc, 6, 6, k, n, delta, &hill, e);
    println!("[hillslope] low plateau: stage {stage}, head {:.4} m, saturated share {:.4}, depth under the rest {:.3} m, imbalance {:+.1e}", sol.head_m[14], sol.hill_sat[14], sol.hill_depth_m[14], sol.imbalance());
    assert!(sol.converged && sol.imbalance().abs() < 1.0e-9);
    assert!(stage == 0.0 && sol.head_m[14] > 0.0 && sol.head_m[14] <= zc);
}

/// A plateau of `w` x `h` land cells at `z` m with no sea on it and no head difference anywhere: no flow between the cells, so each cell is its own hillslope.
fn plateau(z: f64, rows: usize, w: usize, k: f64, n: f64, delta: f64, hill: &Hillslope, e: f64) -> (Solution, f64, Profile) {
    let zm = vec![z; w * rows];
    let block = vec![0u32; w * rows];
    let rech = vec![n; w * rows];
    let p = Profile::uniform(k, 0.1, 1.0e6);
    let g = Grid { w, h: rows, dx_m: 1000.0, z_m: &zm, block: &block, recharge_m_yr: &rech };
    let dr = hill.drains(&zm, &vec![e; w * rows]);
    let sol = solve_with(&g, std::slice::from_ref(&p), delta, &Numerics::default(), None, Some(&dr));
    (sol, dr.stage_m[0], p)
}

#[test]
fn a_cell_with_a_drain_stands_at_the_stage_plus_its_mound_or_at_the_ground_and_the_water_balances() {
    let hill = linear_hill();
    let (z, n, k, delta) = (300.0, 0.3, 3.3, 0.0);
    let area = 1.0e6;
    // DRY: E / K = 1e-2 per m against N / T about 3e-4: the table stands under the ground, the mound over the stage is N L^2 / 3T of the head's own T
    let (sol, stage, p) = plateau(z, 8, 8, k, n, delta, &hill, 1.0e-4);
    let head = sol.head_m[27];
    let t_at = p.transmissivity(z, head, delta);
    let mound = n * hill.length_m * hill.length_m / (3.0 * t_at);
    println!("[hillslope] dry plateau: relief {:.1} m, stage {stage:.2} m, head {head:.4} m, N L^2/3T {mound:.4} m (T {t_at:.1} m2/yr), imbalance {:+.1e}, {} rounds, saturated share {}", hill.relief_m(1.0e-4), sol.imbalance(), sol.outer, sol.hill_sat[27]);
    assert!(sol.converged && sol.imbalance().abs() < 1.0e-9, "{}", sol.imbalance());
    assert!((head - stage - mound).abs() < 1.0e-6, "the head is the stage plus the mound: {} against {}", head - stage, mound);
    assert!(head < z && sol.spring.iter().all(|&s| !s), "no spring: N/T < rho E / K");
    assert!(sol.hill_sat.iter().all(|&f| f == 0.0), "nothing saturated");
    // the depth to water the callers read is the mean under the whole hillslope: the mean ground less the mean table
    assert!((sol.hill_depth_m[27] - (z - head)).abs() < 1.0e-6 && (z - head - (hill.mean_ground_m(1.0e-4) - mound)).abs() < 1.0e-6);
    // the drain takes all the recharge: stream water, in the springs' book, none at the shore
    assert!(sol.stream_m3_yr.iter().all(|&q| (q - n * area).abs() < 1.0e-3 * n * area), "each cell's streams take its recharge: {} against {}", sol.stream_m3_yr[27], n * area);
    assert!((sol.streams_m3_yr - sol.springs_m3_yr).abs() < 1.0e-9 * sol.springs_m3_yr && (sol.springs_m3_yr - sol.recharge_m3_yr).abs() < 1.0e-6 * sol.recharge_m3_yr);
    assert!(sol.coast_total_m3_yr == 0.0);
    // WET: E / K = 1e-4 per m against N / T about 3e-4: the mound is over the ground; the whole hillslope is saturated, the cell is at a spring and the ground's own drain takes the rest
    let (wet, stage_w, _) = plateau(z, 8, 8, k, n, delta, &hill, 1.0e-6);
    println!("[hillslope] wet plateau: stage {stage_w:.2} m, head {:.4} m (the ground is {z} m), spring {}, saturated share {}, spring flow {:.3e} of {:.3e} m3/yr, stream flow {:.3e}, imbalance {:+.1e}", wet.head_m[27], wet.spring[27], wet.hill_sat[27], wet.spring_m3_yr[27], n * area, wet.stream_m3_yr[27], wet.imbalance());
    assert!(wet.converged && wet.imbalance().abs() < 1.0e-9);
    assert!(wet.spring.iter().all(|&s| s) && wet.hill_sat.iter().all(|&f| f == 1.0), "N/T >= rho E / K: every hillslope is saturated to its top");
    assert!((wet.head_m[27] - z).abs() < 1.0e-6);
    assert!((wet.spring_m3_yr[27] - n * area).abs() < 1.0e-6 * n * area, "spring flow {} against the recharge {}", wet.spring_m3_yr[27], n * area);
    assert!(wet.stream_m3_yr[27] > 0.0 && wet.stream_m3_yr[27] < wet.spring_m3_yr[27]);
    // THE NONLINEAR LAW on the plateau: the hillslope is partly saturated; the saturated share is the law's own for the cell's supply and T, the head the table clipped at the ground
    let nl = Hillslope { length_m: 100.0, diffusivity_m2_yr: 0.003, critical_gradient: 1.2, density_ratio: 2.0, min_shed: 0.01 };
    let e = 1.0e-4;
    let (_, _, pp) = plateau(z, 8, 8, k, n, delta, &nl, e);
    // a supply between the foot's threshold and the whole hillslope's: N / T of 0.9 of the way up, found by the cell's own T at the ground
    let t_gnd = pp.transmissivity(z, z, delta);
    let n_mid = 0.5 * (nl.gradient(e, 1.0) / nl.length_m + 2.0 * nl.relief_m(e) / (nl.length_m * nl.length_m)) * t_gnd;
    let (part, stage_p, pp) = plateau(z, 8, 8, k, n_mid, delta, &nl, e);
    let (f, depth) = (part.hill_sat[27], part.hill_depth_m[27]);
    let t_p = pp.transmissivity(z, part.head_m[27], delta);
    println!("[hillslope] nonlinear plateau: N {n_mid:.3} m/yr, stage {stage_p:.2} m, share saturated {f:.4}, depth under the rest {depth:.3} m, head {:.4} m, converged {}, imbalance {:+.1e}, T {t_p:.0} m2/yr", part.head_m[27], part.converged, part.imbalance());
    assert!(part.converged && part.imbalance().abs() < 1.0e-9);
    assert!(f > 0.0 && f < 1.0, "partly saturated: {f}");
    let nt = part.hill_nt[27];
    assert_eq!(f, nl.saturated_share(e, nt));
    assert!((part.head_m[27] - (z - (1.0 - f) * depth)).abs() < 1.0e-9);
    assert!(!part.spring[27], "a hillslope that is not all saturated is not at a spring");
    assert!((part.spring_m3_yr[27] - n_mid * area).abs() < 1.0e-6 * n_mid * area, "the supply is the recharge");
    // the stage is the mean ground less the nonlinear profile's mean over the channel
    assert!((stage_p - (z - nl.mean_ground_m(e))).abs() < 1.0e-9);
    // the Jacobian with the drains in: the exact slope of the residual. (Away from the kinks: a finite difference steps over the drain's own kink at the stage, and in the
    // rock of the highest transmissivity the mound N L^2 / 3T is a hundred-thousandth of a metre, so the step is a nanometre; the check without drains printed beside it
    // is the old Jacobian's on the same heads)
    let nu = Numerics::default();
    let (zc, block) = continent(600.0);
    let profs = profiles_of(3000.0, 0.35);
    let r = vec![0.3; 240 * 176];
    let g = Grid { w: 240, h: 176, dx_m: 1000.0, z_m: &zc, block: &block, recharge_m_yr: &r };
    let dr = Hillslope::default().drains(&zc, &vec![1.0e-4; zc.len()]);
    let on = solve_with(&g, &profs, 33.3, &nu, None, Some(&dr));
    assert!(on.converged, "the continent with drains closes ({} rounds, residual {:.1e})", on.outer, on.resid_m);
    let err_off = jacobian_check_with(&g, &profs, 33.3, &nu, None, &on.head_m, 1.0e-9, 1.0);
    let err = jacobian_check_with(&g, &profs, 33.3, &nu, Some(&dr), &on.head_m, 1.0e-9, 1.0);
    let off = solve(&g, &profs, 33.3, &nu, None);
    let land = zc.iter().filter(|&&v| v > 0.0).count();
    let sat: f64 = (0..zc.len()).filter(|&i| zc[i] > 0.0).map(|i| on.hill_sat[i]).sum();
    println!(
        "[hillslope] the Jacobian against the finite difference at the solution with the drains: with the drains in {err:.2e}, without them {err_off:.2e}; the continent with drains: {} rounds, residual {:.1e} m, imbalance {:+.1e}, {:.3} of the recharge leaves by the streams' drains, saturated share of the land {:.4} ({} cells flagged at a spring) of {land} land cells (without drains: {} rounds, {} at a spring, {:.3} of the recharge as springs)",
        on.outer,
        on.resid_m,
        on.imbalance(),
        on.streams_m3_yr / on.recharge_m3_yr,
        sat / land as f64,
        on.spring.iter().filter(|&&s| s).count(),
        off.outer,
        off.spring.iter().filter(|&&s| s).count(),
        off.springs_m3_yr / off.recharge_m3_yr
    );
    assert!(err < 1.0e-3, "the Jacobian with the drains: {err}");
    assert!(on.imbalance().abs() < 1.0e-6, "the book closes with the drains: {}", on.imbalance());
}

// ───────────────────────── WATER TABLE v2: the lava's law from Hawaii, the lava pile's depth, the ocean island, the springs as points ─────────────────────────
// Sources: source notes: watertable-v2.md. Diagnosis: target/experiments/water-table-v2/diagnosis.txt.

#[test]
fn the_lava_law_is_hawaiis_dike_free_lava_and_the_old_law_is_kept_for_comparison() {
    let set = Set::default();
    // the points are the printed conductivities carried to permeability: Kona 7,500 ft/d, Koolau sqrt(1,500 x 2,000), Waimea Canyon flank flows 200 ft/d
    let ft_d = |log_k: f64| 10f64.powf(log_k) * K_PER_K_M2_EARTH * 86_400.0 / 0.3048;
    assert!((ft_d(set.basalt_log_k(1.0e4)) - 7_500.0).abs() < 1.0e-6 * 7_500.0);
    assert!((ft_d(set.basalt_log_k(2.2e6)) - (1_500.0f64 * 2_000.0).sqrt()).abs() < 1.0e-6 * 1_732.0);
    assert!((ft_d(set.basalt_log_k(4.5e6)) - 200.0).abs() < 1.0e-6 * 200.0);
    assert_eq!(set.basalt_log_k(1.0e7), -14.1);
    assert_eq!(set.basalt_log_k(1.0e9), -14.1);
    // Oahu's Koolau Basalt (1.8-2.6 Ma) sits inside Hunt's "500 to 5,000 ft/d" at every age the dates span
    for a in [1.8e6, 2.2e6, 2.6e6] {
        let k = ft_d(set.basalt_log_k(a));
        assert!((500.0..=5_000.0).contains(&k), "{a} yr: {k} ft/d");
    }
    // the old law is the old numbers
    let old = Set { young_k: YOUNG_K_CASCADES, lava_depth: None, ..Set::default() };
    assert_eq!(old.basalt_log_k(1.0e4), -10.0);
    assert_eq!(old.basalt_log_k(2.0e6), -13.0);
    assert_eq!(old.basalt_log_k(5.0e7), -14.1);
    println!(
        "[wt2] lava log10 k (m2) by age, the Hawaiian law against the old: 10 kyr {:.2} / {:.2}; 0.5 Myr {:.2} / {:.2}; 2.2 Myr {:.2} / {:.2}; 4.5 Myr {:.2} / {:.2}; 7 Myr {:.2} / {:.2}",
        set.basalt_log_k(1.0e4),
        old.basalt_log_k(1.0e4),
        set.basalt_log_k(5.0e5),
        old.basalt_log_k(5.0e5),
        set.basalt_log_k(2.2e6),
        old.basalt_log_k(2.2e6),
        set.basalt_log_k(4.5e6),
        old.basalt_log_k(4.5e6),
        set.basalt_log_k(7.0e6),
        old.basalt_log_k(7.0e6)
    );
}

#[test]
fn the_lava_pile_keeps_its_permeability_kilometres_down_and_every_other_rock_follows_the_old_law() {
    let set = Set::default();
    let lava = Rock { lith: Lith::Basalt, age_yr: 1.0e6, th_m: 5_000.0, porosity: 0.1 };
    let gabbro = Rock { lith: Lith::Crystalline, age_yr: 2.0e7, th_m: 5_000.0, porosity: 0.01 };
    let old_lava = Rock { age_yr: 8.0e6, ..lava };
    let p_lava = set.profile_of(&[lava], G);
    let k0 = set.k_m_yr(set.log_k(&lava), G);
    // flat to 3,048 m, the power law under it
    for d in [1.0, 100.0, 1_000.0, 3_000.0] {
        assert!((p_lava.k_at(d) / k0 - 1.0).abs() < 1.0e-9, "lava at {d} m: {}", p_lava.k_at(d) / k0);
    }
    let d = 4_000.0;
    assert!((p_lava.k_at(d) / k0 - (3_048.0f64 / d).powf(3.2)).abs() < 0.02, "lava at {d} m: {}", p_lava.k_at(d) / k0);
    // the rest keeps Saar & Manga's exponential (bit for bit with the old profile)
    let old = Set { lava_depth: None, ..Set::default() };
    for r in [gabbro, old_lava] {
        let (a, b) = (set.profile_of(&[r], G), old.profile_of(&[r], G));
        for d in [0.5, 50.0, 400.0, 900.0, 5_000.0] {
            assert_eq!(a.k_at(d).to_bits(), b.k_at(d).to_bits(), "{:?} at {d} m", r.lith);
        }
    }
    // a lava under a gabbro cover: the cover falls, the lava under it does not
    let p = set.profile_of(&[Rock { th_m: 200.0, ..gabbro }, lava], G);
    assert!((p.k_at(1_500.0) / k0 - 1.0).abs() < 1.0e-9);
    assert!(p.k_at(150.0) < set.k_m_yr(-14.1, G));
    // the surface the storm meets: the lava's own value (no exponential's 1.49 over it)
    assert!((set.surface_k_m_yr(&lava, G) / k0 - 1.0).abs() < 1.0e-12);
}

/// A round island of `r_km` on 1 km cells (a cone `peak` m high), one rock stack everywhere, `n` m/yr of recharge on the land; the heads along the row through the
/// centre, from the west shore to the middle.
fn round_island(set: &Set, rocks: &[Rock], r_km: f64, peak: f64, n: f64) -> (Vec<f64>, Solution, Grid<'static>) {
    let w = (2.0 * r_km) as usize + 4;
    let c = w as f64 / 2.0;
    let z: Vec<f64> = (0..w * w)
        .map(|i| {
            let (x, y) = ((i % w) as f64 + 0.5 - c, (i / w) as f64 + 0.5 - c);
            let r = (x * x + y * y).sqrt();
            if r < r_km { (peak * (1.0 - r / r_km)).max(1.0) } else { -50.0 }
        })
        .collect();
    let z: &'static [f64] = Box::leak(z.into_boxed_slice());
    let block: &'static [u32] = Box::leak(vec![0u32; w * w].into_boxed_slice());
    let rech: &'static [f64] = Box::leak(z.iter().map(|&v| if v > 0.0 { n } else { 0.0 }).collect::<Vec<_>>().into_boxed_slice());
    let g = Grid { w, h: w, dx_m: 1000.0, z_m: z, block, recharge_m_yr: rech };
    let p = set.profile_of(rocks, G);
    let sol = solve(&g, &[p], delta_of(1000.0, 1025.0), &Numerics::default(), None);
    let row = w / 2;
    let heads = (0..w / 2).map(|x| sol.head_m[row * w + x]).collect();
    (heads, sol, g)
}

#[test]
fn an_ocean_island_of_the_realms_lava_against_oahus_measured_basal_lens() {
    // THE BENCHMARK (WATER TABLE v2). Oahu, dike-free Koolau lava, unconfined: the table "a foot or so above sea level at the shore, rising inland at about 1 to 2
    // ft/mi to an altitude of about 10 ft above sea level several miles inland", the lens "no more than about 400 ft thick" (PP 1412-B p. B27). The realm's own
    // law (`Set::profile_of`, a lava pile 3 km thick of Koolau's age, 2.2 Myr) on a round island 20 km in radius with a 900 m shield, Oahu's island-mean
    // recharge 0.71 m/yr (792 Mgal/d over 593 mi2, PP 1412-B p. B43), the sea at 1025 kg/m3 (PP 1412-B's 40:1). Against it the old law (Cascades), which
    // stands the table hundreds of metres up the shield.
    let ft = 0.3048;
    let mi = 1609.344;
    let lava = |age: f64| Rock { lith: Lith::Basalt, age_yr: age, th_m: 3_000.0, porosity: 0.1 };
    let new = Set::default();
    let old = Set { young_k: YOUNG_K_CASCADES, lava_depth: None, ..Set::default() };
    let mut rows = Vec::new();
    for (tag, set, age) in [("the realm's law, Koolau's age 2.2 Myr", &new, 2.2e6), ("the realm's law, Kona's 10 kyr", &new, 1.0e4), ("the realm's law, Kauai's 4.5 Myr", &new, 4.5e6), ("the OLD law, 2.2 Myr", &old, 2.2e6)] {
        let (h, sol, g) = round_island(set, &[lava(age)], 20.0, 900.0, 0.71);
        assert!(sol.converged && sol.imbalance().abs() < 1.0e-6, "{tag}: converged {} imbalance {}", sol.converged, sol.imbalance());
        // the first land cell from the west shore
        let x0 = h.iter().position(|&v| v > 0.0).unwrap_or(0);
        let at = |km: usize| h[(x0 + km).min(h.len() - 1)];
        let top = h.iter().cloned().fold(0.0f64, f64::max);
        let slope = (at(8) - at(2)) / ft / (6_000.0 / mi);
        let land = (0..g.z_m.len()).filter(|&i| g.z_m[i] > 0.0).count();
        let springs = sol.spring.iter().filter(|&&s| s).count();
        rows.push(format!(
            "[wt2] ocean island, {tag}: head {:.2} ft in the first km cell (USGS: about 1 ft at the shore), {:.1} ft 5 km in, {:.1} ft 8 km in (about 10 ft several miles inland), slope {:.2} ft/mi 2-8 km in (1-2), the centre {:.1} ft = {:.1} m, the lens {:.0} ft thick there (no more than about 400 ft); {springs} of {land} cells at a spring, {:.2} of the recharge to the coast underground",
            at(0) / ft,
            at(5) / ft,
            at(8) / ft,
            slope,
            top / ft,
            top,
            (1.0 + delta_of(1000.0, 1025.0)) * top / ft,
            sol.coast_total_m3_yr / sol.recharge_m3_yr
        ));
        if age == 2.2e6 && std::ptr::eq(set, &new) {
            // a basal lens, not a mountain-high table: the head stays inside a factor 3 of Hunt's numbers at the shore and several miles in, and the lens inside 3 x 400 ft
            assert!(at(8) / ft > 10.0 / 3.0 && at(8) / ft < 30.0, "8 km in: {} ft", at(8) / ft);
            assert!((1.0 + delta_of(1000.0, 1025.0)) * top / ft < 1_200.0, "the lens: {} ft", 41.0 * top / ft);
            assert!(springs == 0, "a dike-free lava island has no spring inland");
        }
    }
    for r in rows {
        println!("{r}");
    }
}

#[test]
fn springs_are_points_where_the_dry_sides_table_meets_the_ground_and_carry_the_flow_under_the_dry_land() {
    // A slope of permeable rock above (the dry side) running down to a low, tight lowland at the ground (a wet staircase of whole metres), its edge running
    // DIAGONALLY over the map: the springs follow the edge, one point a cell at the margin; the steps inside the lowland have none.
    let (w, h) = (40usize, 40usize);
    let mut z = vec![0.0f64; w * h];
    let mut block = vec![0u32; w * h];
    for y in 0..h {
        for x in 0..w {
            let i = y * w + x;
            let u = (x + y) as f64; // the diagonal coordinate
            if x == 0 || y == 0 {
                z[i] = -5.0; // the sea on two sides
            } else if u < 30.0 {
                z[i] = (2.0 + 0.5 * u).floor(); // the lowland: whole metres
                block[i] = 1;
            } else {
                z[i] = 17.0 + 25.0 * (u - 30.0);
            }
        }
    }
    let rech: Vec<f64> = z.iter().map(|&v| if v > 0.0 { 0.3 } else { 0.0 }).collect();
    let profs = [Profile::uniform(3.0, 0.05, 5_000.0), Profile::uniform(200.0, 0.1, 5_000.0)];
    // the upland is block 0 (tight enough to stand its table under the ground?): use the permeable profile for it, the tight one for the lowland
    let block: Vec<u32> = block.iter().map(|&b| 1 - b).collect();
    let g = Grid { w, h, dx_m: 1000.0, z_m: &z, block: &block, recharge_m_yr: &rech };
    let nu = Numerics::default();
    let sol = solve(&g, &profs, 33.3, &nu, None);
    assert!(sol.converged);
    let pts = spring_points(&g, &profs, 33.3, &nu, &sol.head_m, 0.01);
    let wet: usize = (0..w * h).filter(|&i| z[i] > 0.0 && z[i] - sol.head_m[i] <= 0.01).count();
    println!("[wt2] springs as points: {} points over {wet} cells at the ground, {:.3e} m3/yr out of them against {:.3e} at the ground in all", pts.len(), pts.iter().map(|p| p.q_m3_yr).sum::<f64>(), sol.springs_m3_yr);
    assert!(!pts.is_empty() && pts.len() < wet, "springs only at the margin: {} of {wet}", pts.len());
    for p in &pts {
        let (x, y) = (p.cell % w, p.cell / w);
        // the cell is at the ground and has a drier neighbour above it; the point lies within a cell of it, toward the dry side
        assert!(z[p.cell] - sol.head_m[p.cell] <= 0.01);
        let (cx, cy) = ((x as f64 + 0.5) * 1000.0, (y as f64 + 0.5) * 1000.0);
        assert!((p.x_m - cx).abs() <= 1000.0 + 1e-6 && (p.y_m - cy).abs() <= 1000.0 + 1e-6);
        assert!(p.x_m + p.y_m >= cx + cy - 1.0e-6, "toward the upland (the diagonal rises): {:?}", p);
        assert!(p.q_m3_yr > 0.0);
    }
    // not in rows: the points' rows span the whole margin
    let ys: std::collections::BTreeSet<i64> = pts.iter().map(|p| (p.y_m / 250.0).round() as i64).collect();
    assert!(ys.len() > 10, "the points follow the diagonal margin, not one row: {} distinct quarter-km rows", ys.len());
    // the flow they carry is the lateral flow across the margin links, which is part of what the wet cells give back
    let q: f64 = pts.iter().map(|p| p.q_m3_yr).sum();
    assert!(q > 0.0 && q <= sol.springs_m3_yr * (1.0 + 1.0e-9));
}
