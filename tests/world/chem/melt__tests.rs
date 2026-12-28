use super::*;

// Reference numbers: an independent Python of Katz Eqs. 2-19 written by the
// lane-A source reader (source notes: katz_check_derived.py, table in
// source notes: katz2003.md "DERIVED numbers"), not this code.

fn near(a: f64, b: f64, tol: f64) -> bool {
    (a - b).abs() <= tol
}

#[test]
fn the_three_curves_and_saturation_match_table_two() {
    assert!(near(t_solidus(0.0), 1085.7, 1e-9));
    assert!(near(t_solidus(1.0), 1213.5, 1e-9));
    assert!(near(t_lherz(2.0), 1622.2, 1e-9));
    assert!(near(t_liquidus(3.0), 1897.0, 1e-9));
    // "about 13 wt% at 1 GPa" (Katz principle 7).
    assert!(near(x_sat(1.0), 13.0, 1e-9));
    assert!(near(x_sat(2.0), 20.189, 1e-3));
    assert_eq!(x_sat(0.0), 0.0);
    assert!(near(f_cpx_out(1.0, 0.15), 0.2586, 1e-4));
}

#[test]
fn dry_melt_fractions_match_the_independent_check() {
    let m = 0.15;
    for (p, t, f) in [
        (0.0, 1200.0, 0.1591),
        (0.0, 1300.0, 0.3149),
        (1.0, 1250.0, 0.0354),
        (1.0, 1300.0, 0.1293),
        (1.0, 1400.0, 0.2835),
        (1.0, 1500.0, 0.3903),
        (3.0, 1500.0, 0.1237),
        (3.0, 1700.0, 0.4612),
    ] {
        let got = f_of_t(p, t, 0.0, m);
        assert!(near(got, f, 1e-4), "P {p} T {t}: {got} vs {f}");
    }
    assert_eq!(f_of_t(3.0, 1400.0, 0.0, m), 0.0);
}

#[test]
fn wet_melting_matches_the_independent_check() {
    // P = 1 GPa, M_cpx = 0.17, 200 ppm bulk water (the authors' own test
    // program's case, MPgetFEquilib(1.0, 1300, 0.0002, 0.17)).
    for (t, f) in [(1150.0, 0.0011), (1200.0, 0.0163), (1250.0, 0.0621), (1300.0, 0.1502), (1350.0, 0.2732)] {
        let got = f_of_t(1.0, t, 0.0002, 0.17);
        assert!(near(got, f, 1e-4), "T {t}: {got} vs {f}");
    }
    // Wet solidus at 1 GPa against bulk water.
    for (x, ts) in [(0.0, 1213.5), (1e-4, 1170.5), (2e-4, 1141.2), (1e-3, 971.7), (3e-3, 919.1), (1e-2, 919.1)] {
        assert!(near(t_of_f(1.0, 0.0, x, 0.15), ts, 0.1), "x {x}");
    }
}

#[test]
fn the_solid_adiabat_rises_about_eighteen_kelvin_a_gigapascal_near_1500_k() {
    // Katz: "Below the solidus at 1500 K this amounts to about 18 K/GPa."
    let tp = 1500.0 - KELVIN;
    let slope = t_solid_adiabat(tp, 0.01) - t_solid_adiabat(tp, 0.0);
    assert!(near(slope * 100.0, 18.2, 0.2), "{}", slope * 100.0);
}

#[test]
fn a_rising_column_keeps_its_entropy_and_melts_more_as_it_rises() {
    let r = rise(1350.0, 0.0, 0.10, 6.0, 0.0, 0.005);
    let p0 = r.p_onset.expect("Tp 1350 melts");
    let mut s_err: f64 = 0.0;
    for w in r.path.windows(2) {
        assert!(w[1].f >= w[0].f, "F fell on the way up");
        let mix = w[0].f * katz::ALPHA_F / katz::RHO_F + (1.0 - w[0].f) * katz::ALPHA_S / katz::RHO_S;
        let ds = katz::CP * libm::log((w[1].t + KELVIN) / (w[0].t + KELVIN)) + katz::DS * (w[1].f - w[0].f)
            - mix * (w[1].p - w[0].p) * 1e9;
        s_err = s_err.max(ds.abs());
    }
    assert!(s_err < 1e-6, "entropy balance off by {s_err} J/kg/K in a step");
    let top = r.top();
    println!("dry Tp1350: onset {p0:.3} GPa, top F {:.4} T {:.1}, mean F {:.4}", top.f, top.t, r.f_mean());
    assert!(top.f > 0.0 && top.f < 1.0);
}

#[test]
fn ridge_mantle_with_ambient_water_starts_melting_deep() {
    // Katz Sec. 6.1 / Fig. 11: Hirth & Kohlstedt's "125 +- 75 wt ppm" water
    // and "a potential temperature for the mantle of about 1350 C ... melting
    // should begin under ridges at about 115 km depth ... Our calculations
    // agree quite well". Modal cpx 10 wt% (Fig. 11 caption).
    let wet = rise(1350.0, 125e-6, 0.10, 8.0, 0.0, 0.005);
    let dry = rise(1350.0, 0.0, 0.10, 8.0, 0.0, 0.005);
    let (pw, pd) = (wet.p_onset.unwrap(), dry.p_onset.unwrap());
    println!("onset wet {pw:.3} GPa dry {pd:.3} GPa; top F wet {:.4} dry {:.4}", wet.top().f, dry.top().f);
    assert!(pw > pd, "water deepens the onset");
}

#[test]
fn katz_at_the_hawaiian_plume_temperature_meets_herzbergs_melt_fraction() {
    // Independent sources meeting: Herzberg & Asimow 2015 (PRIMELT3, MKea
    // sheet; source notes: primary-melt.md (d)) put Mauna Kea's primary
    // magma at T_P 1526 C (accumulated fractional; batch 1549 C), F 0.163,
    // final melting 3.1-3.5 GPa ("depths of final melting of 100-115 km").
    // Katz's law is calibrated on other experiments entirely.
    for (tp, label) in [(1526.0, "AFM Tp"), (1549.0, "batch Tp")] {
        for p_top in [3.1, 3.3, 3.5] {
            for (x, m) in [(0.0, 0.15), (0.0, 0.17), (125e-6, 0.15)] {
                let r = rise(tp, x, m, 8.0, p_top, 0.002);
                println!(
                    "{label} {tp}: top {p_top} GPa water {x} cpx {m}: onset {:.2} GPa, F at top {:.4}",
                    r.p_onset.unwrap_or(f64::NAN),
                    r.top().f
                );
            }
        }
    }
    // Like for like: Katz's batch isentrope at Herzberg's BATCH T_P (1549 C)
    // over Herzberg's final-melting range 3.1-3.5 GPa brackets Herzberg's
    // batch F 0.16258 (measured 11-24: 0.1367 at 3.5 GPa .. 0.1667 at 3.1).
    let f_at = |p_top: f64| rise(1549.0, 0.0, 0.15, 8.0, p_top, 0.002).top().f;
    let (lo, hi) = (f_at(3.5), f_at(3.1));
    assert!(lo < 0.16258 && 0.16258 < hi, "Katz {lo:.4}..{hi:.4} misses Herzberg's 0.16258");
}
