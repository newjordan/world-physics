use super::*;

/// NCEP/NCAR Reanalysis 1, 1991-2020 (CZ 5.1, `ncep_calc.py`): per 10 degree
/// band, south to north: centre latitude, annual T (C), the seasonal amplitude
/// (half of the warmest minus the coldest monthly zonal mean, K) of all
/// surface, land and ocean, the land fraction, and the share of the twelve
/// months above 0 C for all surface and for land.
#[allow(clippy::type_complexity)]
const NCEP: [(f64, f64, f64, f64, f64, f64, f64, f64); 18] = [
    (-85.0, -35.09, 15.26, 15.25, 15.27, 0.86, 0.00, 0.00),
    (-75.0, -24.68, 13.05, 13.86, 11.93, 0.59, 0.00, 0.00),
    (-65.0, -5.24, 5.94, 9.35, 5.86, 0.05, 0.23, 0.00),
    (-55.0, 3.75, 1.96, 3.73, 1.94, 0.01, 0.89, 0.91),
    (-45.0, 10.57, 2.51, 5.91, 2.43, 0.03, 1.00, 0.96),
    (-35.0, 17.04, 3.35, 6.97, 3.00, 0.12, 1.00, 1.00),
    (-25.0, 21.59, 2.92, 5.42, 2.46, 0.23, 1.00, 0.99),
    (-15.0, 24.38, 1.29, 2.25, 1.54, 0.21, 1.00, 1.00),
    (-5.0, 25.58, 0.73, 0.48, 0.96, 0.23, 1.00, 1.00),
    (5.0, 26.19, 0.47, 1.48, 0.53, 0.23, 1.00, 1.00),
    (15.0, 25.97, 2.10, 4.89, 1.51, 0.26, 1.00, 1.00),
    (25.0, 22.14, 4.99, 8.25, 3.16, 0.40, 0.99, 0.98),
    (35.0, 14.73, 7.99, 11.90, 5.55, 0.42, 0.93, 0.83),
    (45.0, 7.82, 10.44, 15.06, 5.96, 0.53, 0.80, 0.67),
    (55.0, 2.05, 11.70, 15.88, 6.78, 0.58, 0.65, 0.53),
    (65.0, -5.32, 15.20, 17.43, 9.95, 0.71, 0.43, 0.36),
    (75.0, -11.46, 13.32, 15.47, 12.61, 0.25, 0.26, 0.15),
    (85.0, -15.28, 15.44, 16.73, 15.38, 0.05, 0.21, 0.08),
];

fn earth_land(lat: f64) -> f64 {
    NCEP.iter().find(|r| (lat - r.0).abs() <= 5.0).map_or(0.285, |r| r.5)
}

fn earth_params() -> Params {
    Params { land: Land::Profile(earth_land), ..Params::default() }
}

fn earth(p: &Params) -> Zones {
    Zones::solve(&Orbit::EARTH, 1.0, 14.24 + T_FREEZE_K, p).expect("the Earth's zones")
}

fn rms(v: &[f64]) -> f64 {
    (v.iter().map(|x| x * x).sum::<f64>() / v.len() as f64).sqrt()
}

#[test]
fn the_insolation_is_bergers_the_year_mean_is_the_closed_form_and_s2_is_norths() {
    let p = Params::default();
    // the global annual mean is S0/4 / sqrt(1 - e^2) (CZ 4.2: exact in the source's own check)
    for e in [0.0, EARTH_ECCENTRICITY, 0.2, 0.5] {
        let o = Orbit { eccentricity: e, ..Orbit::EARTH };
        let got = Zones::insolation_mean_w_m2(&o, &p, 1368.0);
        let want = 1368.0 / 4.0 / (1.0 - e * e).sqrt();
        println!("[zones] e {e}: global annual mean insolation {got:.3} W/m2 (S0/4/sqrt(1-e^2) {want:.3})");
        assert!((got / want - 1.0).abs() < 2.0e-3, "e {e}: {got} against {want}");
    }
    // the annual-mean shape 1 + S2 P2 (CZ 4.2's table, its own code)
    for (obl, s2) in [(0.0, -0.6250), (10.0, -0.5967), (20.0, -0.5153), (23.44, -0.4767), (30.0, -0.3906), (45.0, -0.1563), (60.0, 0.0781), (90.0, 0.3125)] {
        let o = Orbit { obliquity_deg: obl, eccentricity: 0.0, ..Orbit::EARTH };
        let got = Zones::insolation_s2(&o, &p);
        println!("[zones] obliquity {obl}: S2 {got:.4} (CZ 4.2 {s2:.4})");
        assert!((got - s2).abs() < 0.004, "obliquity {obl}: {got} against {s2}");
    }
    // North's own number at the Earth's tilt, and the first-order slope dS2/d(obliquity) = 0.0115 per degree
    let at = |d: f64| Zones::insolation_s2(&Orbit { obliquity_deg: d, ..Orbit::EARTH }, &p);
    assert!((at(23.446) + 0.477).abs() < 0.004);
    let slope = (at(24.5) - at(22.1)) / 2.4;
    println!("[zones] dS2/d(obliquity) {slope:.4} per degree (NCC81 0.0115)");
    assert!((slope - 0.0115).abs() < 0.0015);
    // the orbit: perihelion flux over aphelion flux is ((1 + e) / (1 - e))^2, and the longitude runs once round a year
    let o = Orbit::EARTH;
    let n = 3600;
    let mut lam: Vec<f64> = (0..=n).map(|k| longitude_at(k as f64 / n as f64, &o)).collect();
    assert!((lam[n] - lam[0] - 2.0 * std::f64::consts::PI).abs() < 1e-9, "one turn a year");
    assert!(lam.windows(2).all(|w| w[1] > w[0]), "the longitude only advances");
    lam.truncate(n);
    let perihelion = lam.iter().position(|&l| l >= o.perihelion_deg.to_radians()).unwrap();
    let t_peri = perihelion as f64 / n as f64;
    let r = |l: f64| (1.0 + o.eccentricity * (l - o.perihelion_deg.to_radians()).cos()).powi(2) / (1.0 - o.eccentricity.powi(2)).powi(2);
    println!("[zones] perihelion {:.1} days after the winter solstice; flux there {:.4}, at aphelion {:.4}", t_peri * 365.2422, r(o.perihelion_deg.to_radians()), r(o.perihelion_deg.to_radians() + std::f64::consts::PI));
    assert!(t_peri * 365.2422 > 5.0 && t_peri * 365.2422 < 20.0, "Earth's perihelion is in early January");
    let ratio = r(o.perihelion_deg.to_radians()) / r(o.perihelion_deg.to_radians() + std::f64::consts::PI);
    assert!((ratio - ((1.0 + o.eccentricity) / (1.0 - o.eccentricity)).powi(2)).abs() < 1e-9);
}

#[test]
fn the_pin_holds_for_every_global_mean_and_the_albedo_has_no_step_at_freezing() {
    // the model's annual global mean is the thermostat's, through the seasons, from a frozen world to a hot one
    for t_k in [250.0, 260.0, 268.0, 272.0, 272.87, 273.5, 278.0, 288.15, 295.0, 305.0] {
        let z = Zones::solve(&Orbit::EARTH, 1.0, t_k, &Params::default()).unwrap_or_else(|e| panic!("{t_k} K: {e}"));
        let g = z.global_k();
        println!("[zones] pin {t_k:7.2} K: model {g:.4} K (dA {:+6.1} W/m2, {} Newton steps, {} years); ice line {:?}, land above 0 C {:.3}", z.a_offset_w_m2, z.evals, z.years, z.isotherm_deg(ICE_LINE_C, Surface::Mean).map(|x| (x * 10.0).round() / 10.0), z.land_above_freezing());
        assert!((g - t_k).abs() < 2.0 * PIN_TOL_K, "{t_k}: {g}");
        assert!((z.model_k - t_k).abs() < 2.0 * PIN_TOL_K);
        // every belt and every step is a number a world can have
        assert!(z.t_land.iter().chain(&z.t_ocean).all(|t| t.is_finite() && *t > 120.0 && *t < 420.0));
    }
    // the albedo is smooth through 273 K (Held et al.: a step makes the cap unstable): its steps are small
    let (a1, a2) = (albedo(272.0), albedo(274.0));
    assert!((a1 - a2).abs() < 0.17, "{a1} {a2}");
    assert!((albedo(268.0) - ALBEDO_MID).abs() < 1e-12);
    assert!((albedo(400.0) - (ALBEDO_MID - ALBEDO_SPAN)).abs() < 1e-9 && (albedo(100.0) - (ALBEDO_MID + ALBEDO_SPAN)).abs() < 1e-9);
    // cold or tilted worlds that the pin cannot hold are refused, not made up
    assert!(Zones::solve(&Orbit::EARTH, 1.0, 100.0, &Params::default()).is_err());
    assert!(Zones::solve(&Orbit::EARTH, 0.0, 288.0, &Params::default()).is_err());
    assert!(Zones::solve(&Orbit::EARTH, 1.0, 288.0, &Params { bands: 7, ..Params::default() }).is_err());
}

#[test]
fn the_earth_in_the_models_zones_is_the_ncep_climatology_within_its_scatter() {
    let z = earth(&earth_params());
    println!("[zones] Earth (NCEP land by band, pinned at the NCEP global mean 14.24 C): dA {:+.2} W/m2 of NCC81's A = 203.3, {} Newton steps, {} years", z.a_offset_w_m2, z.evals, z.years);
    // NCC81's A, a fit to the Earth, needs only a few W/m2 to hold the Earth's own mean
    assert!(z.a_offset_w_m2.abs() < 5.0, "dA {}", z.a_offset_w_m2);
    // THE ZONAL ANNUAL T. Equator to pole: the two-mode T2 against the file's own scatter (NH -25.95, global -28.84, SH -30.16 K: 1.5 T2 is 38.9 to 45.2 K) and the band difference against NCEP's 41.5 K
    let (t0, t2) = z.legendre_k();
    let (eq_pole, band_diff) = (-1.5 * t2, z.annual_k(5.0, Surface::Mean) - z.annual_k(85.0, Surface::Mean));
    println!("[zones] T0 {:.2} C, T2 {:.2} K (NCEP -28.84; NH -25.95, SH -30.16), 1.5 T2 {:.1} K, 5 N minus 85 N {:.1} K (NCEP 41.5)", t0 - T_FREEZE_K, t2, eq_pole, band_diff);
    assert!(eq_pole > 1.5 * 25.95 - 0.5 && eq_pole < 1.5 * 30.16 + 0.5, "{eq_pole}");
    assert!((band_diff - 41.5).abs() < 3.0, "{band_diff}");
    // every band's annual T within 3 K of the NCEP's, but the south of 70 S (the Antarctic plateau stands 2.5 to 4 km up: the file calls polar and high rows indicative only)
    let mut worst = (0.0f64, 0.0);
    for r in NCEP {
        let t = z.annual_k(r.0, Surface::Mean) - T_FREEZE_K;
        println!("[zones] {:4.0}: annual T {:6.2} C (NCEP {:6.2}), amplitude all {:5.2} (NCEP {:5.2}), land {:5.2} ({:5.2}), ocean {:5.2} ({:5.2}); months above 0 C all {:.2} ({:.2}), land {:.2} ({:.2})",
            r.0, t, r.1, z.amplitude_k(r.0, Surface::Mean), r.2, z.amplitude_k(r.0, Surface::Land), r.3, z.amplitude_k(r.0, Surface::Ocean), r.4, z.warm_months(r.0, Surface::Mean), r.6, z.warm_months(r.0, Surface::Land), r.7);
        if r.0 >= -70.0 {
            worst = if (t - r.1).abs() > worst.0 { ((t - r.1).abs(), r.0) } else { worst };
            assert!((t - r.1).abs() < 3.0, "{} deg: {t} against {}", r.0, r.1);
        }
    }
    println!("[zones] worst annual-T miss {:.2} K at {} deg", worst.0, worst.1);
    // THE SEASONAL AMPLITUDE of the belt (all surface) within 3 K, to 70 S; and the land's within 4 K over the belts where the land is a half or more (35 to 85 N)
    for r in NCEP {
        if r.0 >= -70.0 {
            let a = z.amplitude_k(r.0, Surface::Mean);
            assert!((a - r.2).abs() < 3.0, "{} deg: amplitude {a} against {}", r.0, r.2);
        }
        if (35.0..=85.0).contains(&r.0) {
            let a = z.amplitude_k(r.0, Surface::Land);
            assert!((a - r.3).abs() < 4.0, "{} deg: land amplitude {a} against {}", r.0, r.3);
        }
    }
    // THE MONTHS ABOVE FREEZING of the land and of all the surface within two and a half months of NCEP's (a count of months is
    // quantised by half a month either way), 75 N to 45 S: the southern rows 55 to 65 S (ocean, with a sliver of land) and the polar
    // rows are printed and left out; their misses are in the report
    for r in NCEP {
        let (a, l) = (z.warm_months(r.0, Surface::Mean), z.warm_months(r.0, Surface::Land));
        let inside = (-45.0..=75.0).contains(&r.0);
        println!("[zones] {:4.0}: months above 0 C, all {a:.2} (NCEP {:.2}), land {l:.2} ({:.2}){}", r.0, r.6, r.7, if inside { "" } else { "   [not asserted]" });
        if inside {
            assert!((a - r.6).abs() <= 2.5 / 12.0 + 1e-9, "{} deg: months above 0 C {a} against {}", r.0, r.6);
            assert!((l - r.7).abs() <= 2.5 / 12.0 + 1e-9, "{} deg: land months above 0 C {l} against {}", r.0, r.7);
        }
    }
    // THE LAND ABOVE FREEZING: NCEP's land-months above 0 C are 0.736 of the land
    let up = z.land_above_freezing();
    println!("[zones] land area above 0 C (month-resolved) {up:.3} (NCEP 0.736)");
    assert!((up - 0.736).abs() < 0.03, "{up}");
    // THE ICE LINE: the -10 C isotherm of the annual mean (NCC81 Eq. 15) between the file's NH and SH rows (interpolated between band centres: 72.6 N and 67.4 S), the 0 C line near 60 N
    let (ice, zero) = (z.isotherm_deg(ICE_LINE_C, Surface::Mean).expect("an ice line"), z.isotherm_deg(0.0, Surface::Mean).expect("a freezing line"));
    println!("[zones] -10 C isotherm {ice:.1} deg (NCEP 72.6 N, 67.4 S), 0 C isotherm {zero:.1} deg (NCEP 57.8 N on the 10 deg rows, 59.6 N on the 2.5 deg grid)");
    assert!(ice >= 67.4 && ice <= 72.6, "{ice}");
    assert!(zero >= 56.0 && zero <= 61.0, "{zero}");
}

#[test]
fn the_land_sea_exchange_is_the_one_that_fits_the_ncep_land_amplitude() {
    // NCC81 give nu only as "very nearly zero"; the sweep over it, the RMS miss of the land's seasonal amplitude over
    // the northern belts 5 to 85 N (where the land is a half of the belt or more at 45 to 65)
    let mut best = (f64::MAX, 0.0);
    for nu in [0.0, 0.5, 1.0, 2.0, 4.0, 8.0] {
        let z = Zones::solve(&Orbit::EARTH, 1.0, 14.24 + T_FREEZE_K, &Params { nu_w_m2_k: nu, ..earth_params() }).unwrap();
        let miss: Vec<f64> = NCEP.iter().filter(|r| r.0 > 0.0).map(|r| z.amplitude_k(r.0, Surface::Land) - r.3).collect();
        let miss_all: Vec<f64> = NCEP.iter().filter(|r| r.0 > 0.0).map(|r| z.amplitude_k(r.0, Surface::Mean) - r.2).collect();
        println!("[zones] nu {nu}: RMS miss of the land's amplitude {:.2} K, of the belt's {:.2} K; land above 0 C {:.3}", rms(&miss), rms(&miss_all), z.land_above_freezing());
        if rms(&miss) < best.0 {
            best = (rms(&miss), nu);
        }
    }
    assert_eq!(best.1, NU_W_M2_K, "the swept optimum {} is the setting {}", best.1, NU_W_M2_K);
}

#[test]
fn a_uniform_land_the_planets_own_and_a_world_without_a_tilt() {
    // the planet-generic case (Earth's land share in every belt): the same Earth, and a tilt-free world has no seasons
    let u = earth(&Params::default());
    println!("[zones] uniform land share {EARTH_LAND_SHARE}: dA {:+.2} W/m2, 1.5 T2 {:.1} K, land above 0 C {:.3}, mean latitude {:.1} deg", u.a_offset_w_m2, -1.5 * u.legendre_k().1, u.land_above_freezing(), u.mean_latitude_deg());
    assert!((-1.5 * u.legendre_k().1 - 40.0).abs() < 4.0);
    assert!(u.land_above_freezing() > 0.6 && u.land_above_freezing() < 0.9);
    // where the annual mean is the global mean: the mid-latitude P2 puts it at 35.26 deg
    assert!((u.mean_latitude_deg() - 35.26).abs() < 4.0, "{}", u.mean_latitude_deg());
    let flat = Orbit { obliquity_deg: 0.0, eccentricity: 0.0, ..Orbit::EARTH };
    let z = Zones::solve(&flat, 1.0, 288.15, &Params::default()).unwrap();
    for lat in [5.0, 35.0, 65.0] {
        assert!(z.amplitude_k(lat, Surface::Mean) < 0.2, "{lat}: {}", z.amplitude_k(lat, Surface::Mean));
    }
    // the equator warms and the pole freezes more where there is no tilt (the annual mean's S2 is -0.625)
    assert!(-1.5 * z.legendre_k().1 > -1.5 * u.legendre_k().1);
    // a tilted world has a wider swing at its poles than at its equator, and a high tilt a wider one than a low
    let (lo, hi) = (Orbit { obliquity_deg: 10.0, ..Orbit::EARTH }, Orbit { obliquity_deg: 40.0, ..Orbit::EARTH });
    let (zl, zh) = (Zones::solve(&lo, 1.0, 288.15, &Params::default()).unwrap(), Zones::solve(&hi, 1.0, 288.15, &Params::default()).unwrap());
    println!("[zones] amplitude at 65 N, tilt 10 deg {:.1} K, 23 deg {:.1} K, 40 deg {:.1} K", zl.amplitude_k(65.0, Surface::Land), u.amplitude_k(65.0, Surface::Land), zh.amplitude_k(65.0, Surface::Land));
    assert!(zl.amplitude_k(65.0, Surface::Land) < u.amplitude_k(65.0, Surface::Land));
    assert!(u.amplitude_k(65.0, Surface::Land) < zh.amplitude_k(65.0, Surface::Land));
    // a longer day (a slower spin) carries heat further: the pole-to-equator span falls with it (CZ 3's rotation law)
    let slow = Orbit { day_hours: 48.0, ..Orbit::EARTH };
    let zs = Zones::solve(&slow, 1.0, 288.15, &Params::default()).unwrap();
    assert!(-1.5 * zs.legendre_k().1 < -1.5 * u.legendre_k().1, "{} {}", zs.legendre_k().1, u.legendre_k().1);
    // the year's own length sets the land's lag: a short year (100 days) leaves less of the swing in the ocean than the Earth's
    let short = Orbit { year_days: 100.0, ..Orbit::EARTH };
    let zy = Zones::solve(&short, 1.0, 288.15, &Params::default()).unwrap();
    assert!(zy.amplitude_k(45.0, Surface::Ocean) < u.amplitude_k(45.0, Surface::Ocean));
}

#[test]
fn there_is_no_cliff_the_land_warm_share_rises_smoothly_through_freezing() {
    // The defect: one global mean with a hard gate at 273 K. Through it the share of the year the realm's latitude
    // is above freezing must rise smoothly, with no jump, from a cold world through half a year to a warm one.
    let mut prev: Option<(f64, f64)> = None;
    let mut worst_step = 0.0f64;
    for k in 0..=20 {
        let t_k = 266.0 + 0.8 * k as f64;
        let z = Zones::solve(&Orbit::EARTH, 1.0, t_k, &Params::default()).unwrap();
        let col = z.column(z.mean_latitude_deg(), Surface::Land);
        println!("[zones] global {t_k:6.2} K: realm latitude {:5.2} deg, land annual {:6.2} K, warm share {:.3}, warm-season mean {:6.2} K, cold-season mean {:6.2} K", col.lat_deg, col.annual_k, col.warm_frac, col.warm_mean_k, col.cold_mean_k);
        if let Some((pt, pw)) = prev {
            assert!(col.warm_frac >= pw - 0.03, "the warm share falls from {pw} to {} at {pt} -> {t_k}", col.warm_frac);
            worst_step = worst_step.max(col.warm_frac - pw);
        }
        prev = Some((t_k, col.warm_frac));
    }
    println!("[zones] largest rise of the warm share in a 0.8 K step: {worst_step:.3}");
    assert!(worst_step < 0.2, "{worst_step}");
    // at the global mean of seed 22's first epoch, 272.87 K, the land is above freezing for a part of the year, not none and not all
    let z = Zones::solve(&Orbit::EARTH, 1.0, 272.87, &Params::default()).unwrap();
    let c = z.column(z.mean_latitude_deg(), Surface::Land);
    assert!(c.warm_frac > 0.2 && c.warm_frac < 0.8, "{}", c.warm_frac);
    assert!(c.warm_mean_k > T_FREEZE_K && c.cold_mean_k < T_FREEZE_K);
}

#[test]
fn seed_22s_home_world_in_the_zones_at_the_realms_first_epoch() {
    use crate::world::cosmos::{Cosmos, Disc};
    // the realm's own cosmos (`Realm::new`)
    let c = Cosmos::of_with(22, Disc::Sossi2022);
    let h = c.home;
    let o = Orbit::of_home(&h);
    println!("[zones] seed 22's home (body {}): tilt {} deg, day {} h, year {} days, flux {:.3}, warmth {} K", h.index, h.tilt, h.day, h.year, h.flux as f64 / 1000.0, h.warmth);
    println!("[zones] its transport D {:.3} W/m2/K (our day's {NCC_D_W_M2_K})", o.diffusion_w_m2_k(NCC_D_W_M2_K));
    // the thermostat's first epoch of this world (the handoff: 272.87 K at 353 ppm)
    for t_k in [272.87, 284.1] {
        let z = Zones::solve(&o, h.flux as f64 / 1000.0, t_k, &Params::default());
        match z {
            Ok(z) => {
                let lat = z.mean_latitude_deg();
                let (l, m) = (z.column(lat, Surface::Land), z.column(lat, Surface::Mean));
                println!(
                    "[zones] seed 22 at {t_k} K: dA {:+.1} W/m2; ice line {:?} deg; 1.5 T2 {:.1} K; land above 0 C {:.3}; realm latitude {:.1} deg: land annual {:.1} K, range {:.1} to {:.1} K, warm share {:.3}, warm-season mean {:.1} K, cold-season mean {:.1} K; belt mean warm share {:.3}",
                    z.a_offset_w_m2, z.isotherm_deg(ICE_LINE_C, Surface::Mean), -1.5 * z.legendre_k().1, z.land_above_freezing(), lat, l.annual_k, l.min_k, l.max_k, l.warm_frac, l.warm_mean_k, l.cold_mean_k, m.warm_frac
                );
            }
            Err(e) => println!("[zones] seed 22 at {t_k} K: {e}"),
        }
    }
}
