use super::*;
use crate::world::chem::layer::{Book, Origin};
use crate::world::chem::weather::{pk1, pk2};
use crate::world::matter::El;

// Where the numbers come from, per test: values the sources print
// (source notes: karst-palmer-dreybrodt.md "L1", speleothems.md "L2"; the
// two places a number comes from outside those extracts are named at the test:
// Fohlmeister et al. 2020's own text in raw-L/arxiv2005.02787.txt), or
// arithmetic from those that a test writes out. Benchmark tests print the
// comparison; they assert only what a source states, or a tolerance the source
// itself gives, and say which beside each bound. Where the sources print no
// number the test says so and only prints.
//
// The standard fracture is the book's Table 3.1 (Dreybrodt, Gabrovsek &
// Romanov 2005 p. 36): a0 0.02 cm, L 1e5 cm, b0 100 cm, gradient 0.05 (head
// 5000 cm), k1 4e-11, kn 4e-8, cs 1.8e-6, ceq 2e-6 mol/cm3, eta 1.2e-2, rho 1.
// The segment grid is 141 segments growing by 5 % from 5 cm (the book: "the
// discretisation of x has to be done with care").

const L_STD: f64 = 1.0e5;
const A0_STD: f64 = 0.02;
const B_STD: f64 = 100.0;
const I_STD: f64 = 0.05;
const CEQ_STD: f64 = 2.0e-6;
const N_SEG: usize = 141;
const RATIO: f64 = 1.05;

fn t_k(c: f64) -> f64 {
    273.15 + c
}

fn rel(a: f64, b: f64) -> f64 {
    (a - b) / b
}

fn std_water() -> Water {
    Water { ceq: CEQ_STD, c_in: 0.0 }
}

/// Breakthrough of a fracture of `a0`, `l` (cm) at gradient `i` for the water
/// `ceq` (c_in 0), fixed steps of `dt` years.
fn run(kin: &Kinetics, ceq: f64, a0: f64, l: f64, i: f64, dt: f64) -> Breakthrough {
    let mut c = Conduit::new(l, a0, B_STD, N_SEG, RATIO);
    c.run_to_breakthrough(kin, &Water { ceq, c_in: 0.0 }, i * l, dt, 5.0e6)
}

fn tb(kin: &Kinetics, ceq: f64, a0: f64, l: f64, i: f64, dt: f64) -> f64 {
    run(kin, ceq, a0, l, i, dt).q_ratio_yr.expect("the fracture broke through")
}

// ---------------------------------------------------------------------------
// The rate law and wall retreat
// ---------------------------------------------------------------------------

#[test]
fn wall_retreat_factor_comes_from_calcites_molar_volume() {
    // The sources' conversion: 1.168e9 cm/yr per mol cm^-2 s^-1 (Dreybrodt &
    // Romanov 2008 Eq. 5, from 100 / 2.7 = 37.04 cm3/mol and 3.15e7 s; the
    // 2002 chapter prints 1.17e9) and 1.7e9 on book p. 35, which the
    // extract flags as a typo (Fig. 2.4 reads 0.047 cm/yr at 4e-11, not 0.068).
    // Fohlmeister's M/rho is 100.09 / 2.689 = 37.22. phase.rs: 36.89 (ds62).
    println!("calcite V = {V_CALCITE} cm3/mol, gamma = {GAMMA:.4e} cm/yr per mol cm-2 s-1 (book 1.168e9, typo 1.7e9)");
    println!("  against 1.168e9: {:+.2} %", 100.0 * rel(GAMMA, 1.168e9));
    // The two sources' own molar volumes (37.04 and 37.22) differ by 0.5 %;
    // ds62's 36.89 sits 0.4 % below the first.
    assert!(rel(GAMMA, 1.168e9).abs() < 0.01, "gamma {GAMMA}");
    assert!(GAMMA < 1.3e9, "nowhere near the book's p. 35 typo 1.7e9");
}

#[test]
fn dreybrodt_rate_law_matches_the_books_constants() {
    let k = Kinetics::dreybrodt();
    // kn = k1 (1 - cs/ceq)^(1-n) (book p. 41) and the stated kn = 4e-8
    // (p. 30).
    println!("kn from continuity {:.6e} (book 4e-8)", k.k_near);
    assert!(rel(k.k_near, 4.0e-8).abs() < 1e-12);
    assert_eq!(k.n_near, 4.0);
    assert!((k.u_switch - 0.1).abs() < 1e-15, "cs = 0.9 ceq");
    // Continuity at the switch (no diffusion cap: the book's Eq. 2.12).
    let mut bare = k;
    bare.d = None;
    let eps = 1e-9;
    let (hi, lo) = (bare.flux(0.1 + eps, 0.02, CEQ_STD), bare.flux(0.1 - eps, 0.02, CEQ_STD));
    println!("flux just above / below the switch: {hi:.6e} / {lo:.6e}");
    assert!(rel(hi, lo).abs() < 1e-6);
    // Fig. 2.4: the left axis tops at 4.0e-11 mol cm^-2 s^-1 (c = 0), which
    // reads 0.047 cm/yr on the right axis (read to two figures).
    let s0 = bare.retreat_cm_yr(1.0, 0.02, CEQ_STD);
    println!("F(c = 0) = 4e-11 -> {s0:.5} cm/yr (Fig. 2.4: 0.047; gamma 1.7e9 would give 0.068)");
    assert!((s0 - 0.047).abs() < 0.0005, "{s0}");
    println!("   c/ceq     F mol cm-2 s-1      cm/yr");
    for sat in [0.0, 0.5, 0.8, 0.9, 0.95, 0.99] {
        let f = bare.flux(1.0 - sat, 0.02, CEQ_STD);
        println!("   {sat:5.2}   {f:.4e}   {:.3e}", GAMMA * f);
    }
    // Table 2.1's laminar cap: 1.3 % at the standard aperture, half the rate
    // at 1.5 cm (k1 a / (3 D ceq) = 1 at a = 1.5).
    let cap = k.flux(1.0, 0.02, CEQ_STD) / bare.flux(1.0, 0.02, CEQ_STD);
    println!("diffusion cap at a = 0.02 cm: x{cap:.4}; at 1.5 cm: x{:.3}", k.flux(1.0, 1.5, CEQ_STD) / bare.flux(1.0, 1.5, CEQ_STD));
    assert!((cap - 1.0 / (1.0 + 4e-11 * 0.02 / (3.0 * 1e-5 * CEQ_STD))).abs() < 1e-12);
    // The near-equilibrium branch's own diffusion cap binds only above about
    // 1 cm (the module's stated limit on its validity).
    assert!(!k.diffusion_binds_near(0.099, 0.5, CEQ_STD));
    assert!(k.diffusion_binds_near(0.099, 2.0, CEQ_STD));
}

#[test]
fn palmer_law_gives_the_wall_retreat_figures_palmer_states() {
    // Palmer 2002 p. 48-49: S = 11.7 k (1 - C/Cs)^n, (k, n) = (0.015, 1.7)
    // below C/Cs 0.7 and (0.24, 4) above; "limestone surfaces in the cave
    // will dissolve as fast as 0.15 cm/yr" at saturation ratios 0.1-0.5;
    // "a water-filled cave can increase its diameter up to 2-3 m in 1000
    // years" (twice the retreat); soil-fed water at 0.75-0.95 grows a
    // passage "no more than about 20 cm per 1000 years".
    println!("   C/Cs    S cm/yr    diameter cm/1000 yr");
    for sat in [0.1, 0.3, 0.5, 0.7, 0.75, 0.8, 0.9, 0.95] {
        let s = palmer_retreat_cm_yr(sat);
        println!("   {sat:4.2}   {s:.5}   {:.1}", 2000.0 * s);
    }
    let s01 = palmer_retreat_cm_yr(0.1);
    assert!(s01 <= 0.15, "{s01}: 'as fast as 0.15 cm/yr'");
    let d = 2000.0 * s01;
    assert!((200.0..=300.0).contains(&d), "{d} cm in 1000 yr: '2-3 m'");
    for sat in [0.1, 0.2, 0.3, 0.4, 0.5] {
        assert!(palmer_retreat_cm_yr(sat) <= 0.15);
    }
    // Soil-fed water: the printed 0.75 row is 21.9 cm per 1000 years against
    // the source's "about 20"; every row from 0.8 up is under 20.
    for sat in [0.8, 0.85, 0.9, 0.95] {
        assert!(2000.0 * palmer_retreat_cm_yr(sat) <= 20.0, "{sat}");
    }
    // The two branches join at the switch (the extract's own check: 0.4 %).
    let (a, b) = (palmer_retreat_cm_yr(0.7 - 1e-12), palmer_retreat_cm_yr(0.7));
    println!("Palmer branches at 0.7: {a:.6e} / {b:.6e} ({:+.2} %)", 100.0 * rel(b, a));
    assert!(rel(b, a).abs() < 0.005);
    // The model's Kinetics::palmer is the same law as a flux.
    let kp = Kinetics::palmer();
    for sat in [0.1, 0.5, 0.75, 0.9] {
        assert!(rel(kp.retreat_cm_yr(1.0 - sat, 0.02, CEQ_STD), palmer_retreat_cm_yr(sat)).abs() < 1e-12);
    }
}

#[test]
fn maximum_wall_retreat_against_palmers_stated_range() {
    // Palmer 1991 abstract: "As discharge increases, a maximum rate of wall
    // retreat is approached, typically about 0.01-0.1 cm/yr, determined by
    // chemical kinetics but nearly unaffected by further increase in
    // discharge". The sweep: the standard 1 km fracture, fresh water (c = 0),
    // discharge raised from its starting 0.27 cm3/s by factors of 100.
    let kin = Kinetics::dreybrodt();
    let w = std_water();
    let c = Conduit::new(L_STD, A0_STD, B_STD, N_SEG, RATIO);
    let q0 = c.flow(Drive::Head(I_STD * L_STD));
    println!("Dreybrodt law, c_in = 0, mean wall retreat over 1 km vs discharge:");
    let mut prev = 0.0;
    let mut last = 0.0;
    for k in 0..=5 {
        let q = q0 * pow(100.0, k as f64);
        let s = c.mean_retreat_cm_yr(&kin, &w, q);
        println!("   Q = {q:10.3e} cm3/s   {s:.5e} cm/yr");
        assert!(s > prev, "retreat rises with discharge");
        prev = s;
        last = s;
    }
    // The ceiling is the entrance rate: k1 with the laminar cap at a = 0.02.
    let ceiling = kin.retreat_cm_yr(1.0, A0_STD, CEQ_STD);
    println!("ceiling gamma k_eff = {ceiling:.5} cm/yr; Palmer: 0.01-0.1");
    assert!((0.01..=0.1).contains(&ceiling));
    assert!(rel(last, ceiling).abs() < 0.005, "{last} vs ceiling {ceiling}");
    // Palmer's law at a ponor's saturation 0.1: the same plateau idea,
    // and "as fast as 0.15".
    let kp = Kinetics::palmer();
    let wp = Water { ceq: CEQ_STD, c_in: 0.1 * CEQ_STD };
    let sp = c.mean_retreat_cm_yr(&kp, &wp, q0 * 1e12);
    println!("Palmer law, c_in = 0.1 ceq, huge Q: {sp:.5} cm/yr (stated: as fast as 0.15)");
    assert!(sp <= 0.15 && rel(sp, palmer_retreat_cm_yr(0.1)).abs() < 1e-6);
    // After breakthrough "the entire route enlarges ... at a roughly uniform
    // rate of about 0.001-0.01 cm/yr, depending on the water chemistry"
    // (Palmer p. 46): Dreybrodt's law for water that arrives at the switch,
    // c = 0.9 ceq, the epikarst water of the 0.75-0.95 range.
    let ws = Water { ceq: CEQ_STD, c_in: 0.9 * CEQ_STD };
    let ss = c.mean_retreat_cm_yr(&kin, &ws, q0 * 1e12);
    println!("Dreybrodt law, c_in = 0.9 ceq, huge Q: {ss:.5} cm/yr (Palmer after breakthrough: 0.001-0.01)");
    assert!((0.001..=0.01).contains(&ss), "{ss}");
}

#[test]
fn pwp_forward_rate_is_an_upper_bound_to_the_natural_limestone_law() {
    // PWP 1978 (rate.rs): their pure-CO2-water law "predicts only an upper
    // limit for natural waters", and Dreybrodt et al. (book p. 27): "natural
    // limestone exhibits much lower rates than predicted by the PWP equation"
    // near equilibrium. At c = 0 the two can be set side by side.
    let kin = Kinetics::dreybrodt();
    for (t, p) in [(10.0, 1e-2), (10.0, 5e-2), (20.0, 1e-2)] {
        let f = pwp_upper_flux(t_k(t), p);
        println!(
            "PWP forward at {t} C, pCO2 {p}: {f:.3e} mol cm-2 s-1 = {:.3} cm/yr; k1 law {:.4} cm/yr",
            GAMMA * f,
            kin.retreat_cm_yr(1.0, 0.02, CEQ_STD)
        );
        assert!(f >= K1, "PWP bound {f} below the natural limestone's k1");
    }
}

// ---------------------------------------------------------------------------
// Equilibrium calcium from the carbonate equilibria
// ---------------------------------------------------------------------------

/// Dreybrodt's Eq. 2.5 before its "~", [Ca]eq^3 = pCO2 KH K1 Kc / (4 K2
/// gamma_Ca gamma_HCO3^2) (calcite Kc = a_Ca a_CO3, K1 and K2 the carbonic
/// acid dissociations, KH Henry's), with this module's own constants and Davies
/// activities at the ionic strength of the water it found, mol/kg. judgment:
/// the extract prints the constants as "K1 K2 / Kc"; the mass-action algebra
/// (a_CO3 = K2 a_HCO3^2 / (K1 KH p), a_Ca a_CO3 = Kc, HCO3 = 2 Ca) puts Kc on
/// top and K2 below, and the printed text of that equation is flagged garbled.
fn eq_2_5_exact_form(t: f64, p: f64) -> f64 {
    let m = ceq_open_molal(t, p);
    let i = omega_open(t, p, m).1.ionic_strength;
    let a = dh_a(t);
    let g_ca = pow(10.0, log_gamma_davies(2.0, i, a));
    let g_h = pow(10.0, log_gamma_davies(1.0, i, a));
    let k = k_henry(t) * pow(10.0, -pk1(t)) * pow(10.0, log_ksp_calcite(t)) / (4.0 * pow(10.0, -pk2(t)));
    libm::cbrt(p * k / (g_ca * g_h * g_h))
}

#[test]
fn open_system_ceq_against_dreybrodts_formula_and_fohlmeisters_value() {
    // Dreybrodt 2005 Eq. 2.5 (p. 24): ceq = (the cube root above) ~ 10.75 (1 - 0.0139 T) cbrt(pCO2) umol/cm3, valid
    // for pCO2 > 3e-4 atm. Fohlmeister et al. 2020 Sec. 5.3
    // (raw-L/arxiv2005.02787.txt, line 837): "a typical cave air pCO2 of 500
    // ppm, the equilibrium [Ca2+] is about 0.77e-3 moles/l" (modelling at 10 C).
    println!("   T    pCO2     ceq (this)    Eq 2.5 fit    ratio   exact cube-root form");
    let mut worst_form: f64 = 0.0;
    let mut worst_f: f64 = 0.0;
    let (mut lo, mut hi) = (f64::MAX, f64::MIN);
    for t in [0.0, 10.0, 20.0, 30.0] {
        for p in [3.5e-4, 5e-4, 1e-3, 1e-2, 5e-2] {
            let ours = ceq_open(t_k(t), p);
            let eq25 = 10.75 * (1.0 - 0.0139 * t) * libm::cbrt(p) * 1e-6;
            let form = eq_2_5_exact_form(t_k(t), p) * 1e-3;
            // What the expression drops: HCO3- = 2 Ca - 2 CO3-- - OH- + H+, so
            // its HCO3- is too high by the fraction f.
            let r = omega_open(t_k(t), p, ceq_open_molal(t_k(t), p)).1;
            let f = (2.0 * r.co3 + r.oh - r.h) / r.hco3;
            worst_form = worst_form.max(rel(ours, form).abs() - f.abs());
            worst_f = worst_f.max(f.abs());
            lo = lo.min(rel(ours, eq25));
            hi = hi.max(rel(ours, eq25));
            println!("  {t:4.0}  {p:7.1e}  {ours:.4e}  {eq25:.4e}  {:+5.1} %  {form:.4e} ({:+.2} %)", 100.0 * rel(ours, eq25), 100.0 * rel(ours, form));
        }
    }
    println!("against the printed fit 10.75 (1 - 0.0139 T) cbrt(p): {:+.1} % to {:+.1} % over the grid", 100.0 * lo, 100.0 * hi);
    // The printed fit holds the activity coefficients fixed; nothing in the
    // source gives a tolerance for its "~", and none is asserted on it. What
    // is asserted is the source's own formula: the model's ceq is the
    // cube-root expression with the activities of the water it found, to
    // within what the expression drops from the charge balance (CO3--, OH- and
    // H+, a fraction f of the bicarbonate, largest in the lowest-Ca corner of
    // the grid, printed).
    println!("dropped terms reach {:.2} % of the bicarbonate; departure from the cube-root form beyond them: {:+.2e}", 100.0 * worst_f, worst_form.max(0.0));
    assert!(worst_form < 1.0e-3, "beyond the dropped terms: {worst_form}");
    let c500 = ceq_open(t_k(10.0), 5.0e-4);
    // mol/cm3 x 1e6 = mmol/L.
    println!("10 C, 500 ppm: {:.4} mmol/L (Fohlmeister about 0.77, Eq. 2.5 fit {:.4})", c500 * 1e6, 10.75 * (1.0 - 0.139) * libm::cbrt(5e-4) * 1e-6 * 1e6);
    // The ion pairs CaHCO3+ and CaCO3(aq), left out here (module doc), would
    // lift the total Ca of a CaveCalc-type (PHREEQC) equilibrium a little over
    // this free-ion value (not computed here): 10 % either way is the
    // tolerance (the two sources' own values, 0.77 and 0.735, differ by
    // 4.7 %).
    assert!((c500 * 1e6 / 0.77 - 1.0).abs() < 0.10, "{} mmol/L", c500 * 1e6);
    // ceq rises with pCO2 and falls with temperature.
    assert!(ceq_open(t_k(10.0), 1e-2) > ceq_open(t_k(10.0), 1e-3));
    assert!(ceq_open(t_k(20.0), 1e-2) < ceq_open(t_k(10.0), 1e-2));
    // Saturation: Omega = 1 at the found Ca.
    let m = ceq_open_molal(t_k(10.0), 1e-2);
    let om = omega_open(t_k(10.0), 1e-2, m).0;
    assert!((om - 1.0).abs() < 1e-6, "Omega {om}");
}

#[test]
fn closed_system_ceq_against_the_books_standard_water() {
    // Closed to CO2 after meeting `p0`: book Table 3.1 uses ceq = 2e-6 mol/cm3
    // ("2e-3 mmol/cm3 in vegetated areas", 2002 chapter p. 125); the 2019
    // paper's closed-system run is at pCO2 = 0.02 with "ceq = 1e-6". The
    // temperature is not printed beside either (Palmer's runs: 10 C).
    for p0 in [1e-3, 5e-3, 1e-2, 2e-2, 5e-2] {
        let cl = ceq_closed(t_k(10.0), p0);
        let op = ceq_open(t_k(10.0), p0);
        let eq26 = p0 - cl.ceq * 1e3 / k_henry(t_k(10.0));
        println!(
            "10 C, p0 {p0:6.0e}: closed {:.4e} (open {op:.4e}), ends at {:.3e} atm; Eq. 2.6 p0 - ceq/KH {eq26:.3e}",
            cl.ceq, cl.p_end_atm
        );
        assert!(cl.ceq < op, "closed is below open");
        assert!(cl.p_end_atm < p0);
    }
    let c5 = ceq_closed(t_k(10.0), 5e-2).ceq;
    let c2 = ceq_closed(t_k(10.0), 2e-2).ceq;
    println!("closed 0.05: {c5:.4e} vs 2e-6 ({:+.1} %); closed 0.02: {c2:.4e} vs 1e-6 ({:+.1} %)", 100.0 * rel(c5, 2e-6), 100.0 * rel(c2, 1e-6));
    // 10 % because the sources do not say at what temperature: over a 5 K
    // spread around Palmer's 10 C this equilibrium moves by 7 % (printed
    // below).
    assert!(rel(c5, 2e-6).abs() < 0.10);
    assert!(rel(c2, 1e-6).abs() < 0.10);
    for t in [5.0, 10.0, 15.0] {
        println!("   T {t:4.1}: closed 0.05 {:.4e}", ceq_closed(t_k(t), 5e-2).ceq);
    }
    // The carbon budget closes: DIC after = DIC before + Ca, at the end state.
    let cl = ceq_closed(t_k(10.0), 5e-2);
    let r0 = rain(t_k(10.0), 5e-2);
    let ca = cl.ceq * 1e3;
    let r = omega_open(t_k(10.0), cl.p_end_atm, ca).1;
    let before = r0.co2_aq + r0.hco3 + r0.co3 + ca;
    let after = r.co2_aq + r.hco3 + r.co3;
    println!("DIC budget: before + Ca {before:.6e}, after {after:.6e}");
    assert!(rel(after, before).abs() < 1e-6);
}

// ---------------------------------------------------------------------------
// The conduit
// ---------------------------------------------------------------------------

#[test]
fn uniform_fracture_flow_is_the_books_cubic_law() {
    // Eq. 3.22 (p. 40): P / Q = 24 eta L / (rho g a^3 h) for a wide fracture,
    // P = 2 b. The model's M = 1 - 0.6 a / b (Eq. 3.4) is the only difference.
    let c = Conduit::new(L_STD, A0_STD, B_STD, 50, 1.0);
    let q = c.flow(Drive::Head(I_STD * L_STD));
    let q22 = analytic::q_uniform(Fluid::TABLE_3_1, A0_STD, B_STD, L_STD, I_STD * L_STD);
    println!("Q0 = {q:.5} cm3/s, Eq. 3.22: {q22:.5} ({:+.4} %)", 100.0 * rel(q, q22));
    assert!(rel(q, q22).abs() < 2.0e-4);
    // The grid does not matter for a uniform fracture.
    let g = Conduit::new(L_STD, A0_STD, B_STD, N_SEG, RATIO);
    assert!(rel(g.flow(Drive::Head(5000.0)), q).abs() < 1e-12);
    println!("Re(0) = {:.3}", c.reynolds(q));
    assert!(c.reynolds(q) < 1.0);
}

#[test]
fn concentration_profile_is_the_books_closed_form() {
    // Eq. 3.16 and 3.18: below the switch 1 - c/ceq = (1 - c0/ceq)
    // exp(-P k1 x / (Q ceq)), reached at xs = (Q ceq / (P k1)) ln[(1 -
    // c0/ceq) / (1 - cs/ceq)]; beyond it the 4th-order law integrates to
    // u^-3 = u_s^-3 + 3 P kn (x - xs) / (Q ceq). The diffusion cap off (the
    // closed forms are for a uniform k1).
    let mut kin = Kinetics::dreybrodt();
    kin.d = None;
    let w = std_water();
    let c = Conduit::new(L_STD, A0_STD, B_STD, N_SEG, RATIO);
    let q = c.flow(Drive::Head(I_STD * L_STD));
    let pr = c.profile(&kin, &w, q);
    let p = c.perimeter_cm();
    let lam1 = q * CEQ_STD / (p * K1);
    let xs = lam1 * log(1.0 / 0.1);
    let kn = kin.k_near;
    println!("lambda1 = {lam1:.2} cm, xs = {xs:.2} cm (the extract's arithmetic: 68 cm, 157 cm)");
    let (mut worst_lin, mut worst_non): (f64, f64) = (0.0, 0.0);
    for j in 0..c.n() {
        let x = c.x_cm[j + 1];
        let u = if x <= xs {
            exp(-x / lam1)
        } else {
            pow(pow(0.1, -3.0) + 3.0 * p * kn * (x - xs) / (q * CEQ_STD), -1.0 / 3.0)
        };
        let e = rel(pr.u_out[j], u).abs();
        if x <= xs {
            worst_lin = worst_lin.max(e);
        } else {
            worst_non = worst_non.max(e);
        }
    }
    let exit_c = 1.0 - pr.u_out[c.n() - 1];
    println!("worst relative error: linear zone {worst_lin:.2e}, nonlinear {worst_non:.2e}; exit c/ceq {exit_c:.5}");
    assert!(worst_lin < 1e-9 && worst_non < 1e-9);
    // Mass balance: the water's gain is the sum of the wall fluxes x area.
    let gain = q * CEQ_STD * (1.0 - pr.u_out[c.n() - 1]);
    let walls: f64 = (0..c.n()).map(|j| pr.flux[j] * p * (c.x_cm[j + 1] - c.x_cm[j])).sum();
    assert!(rel(gain, walls).abs() < 1e-9);
}

#[test]
fn breakthrough_of_the_books_standard_fracture() {
    // Book Fig. 3.3 (p. 37): Table 3.1's fracture breaks through at
    // 19.152 ky (the last profile, "the hydraulic head breaks down"); the
    // book's analytic TB (Eq. 3.35) is "an upper limit", 1.03e5 yr by the
    // extract's own arithmetic; Eq. 3.12 with tau 9e-14 gives 3.8e5, a tenth
    // of that "for wide fractures". The three definitions "give similar
    // results for most cases of interest" (p. 38).
    let kin = Kinetics::dreybrodt();
    let w = std_water();
    let mut c = Conduit::new(L_STD, A0_STD, B_STD, N_SEG, RATIO);
    let q0 = c.flow(Drive::Head(5000.0));
    let b = c.run_to_breakthrough(&kin, &w, 5000.0, 1.0, 1.0e6);
    let (lin, qr, tur) = (b.linear_exit_yr.unwrap(), b.q_ratio_yr.unwrap(), b.turbulent_yr.unwrap());
    let tb35 = analytic::tb_eq_3_35(&kin, Fluid::TABLE_3_1, CEQ_STD, A0_STD, L_STD, 5000.0);
    let tb312 = analytic::tb_eq_3_12(&kin, analytic::TAU_EQ_3_12, CEQ_STD, A0_STD, L_STD, I_STD);
    println!("standard fracture, Q0 = {q0:.4} cm3/s (Eq. 3.22 value 0.2725)");
    println!("  linear branch reaches the exit  {lin:9.0} yr");
    println!("  Q/Q0 = 1e3                      {qr:9.0} yr");
    println!("  Re = 2000                       {tur:9.0} yr");
    println!("  book numerical (Fig. 3.3)       {:9.0} yr   (model {:+.1} %)", 19152.0, 100.0 * rel(qr, 19152.0));
    println!("  Eq. 3.35, upper limit           {tb35:9.0} yr   (the extract's arithmetic: 1.03e5)");
    println!("  Eq. 3.12, tau 9e-14 / 9e-15     {tb312:9.0} / {:.0} yr", tb312 / 10.0);
    assert!(rel(tb35, 1.03e5).abs() < 0.01, "Eq. 3.35 as the extract computed it");
    assert!(rel(tb312, 3.8e5).abs() < 0.02, "Eq. 3.12 as the extract computed it");
    // The book's own stated agreement between its power law and its numerics
    // is "less than 15 % for TB > 10^4 years"; the model is held to that.
    assert!(rel(qr, 19152.0).abs() < 0.15, "model {qr} vs 19152");
    assert!(qr < tb35, "Eq. 3.35 is an upper limit");
    // Similar results for the three definitions: within 1 % of each other.
    assert!(lin <= qr && qr <= tur);
    assert!((tur - lin) / qr < 0.01, "linear {lin}, Q ratio {qr}, Re {tur}");
    assert!(b.q0 == q0);
}

#[test]
fn breakthrough_is_slow_widening_then_a_runaway() {
    // "The flow rate exhibits a slow increase that is enhanced in time until
    // it is drastically accelerated" and "at breakthrough the concentration
    // drops drastically" (book p. 36-38, Fig. 3.3a, 3.3d). The exit is first
    // saturated (nonlinear branch); the first-order region "penetrates
    // downstream" with the flow.
    let kin = Kinetics::dreybrodt();
    let w = std_water();
    let mut c = Conduit::new(L_STD, A0_STD, B_STD, N_SEG, RATIO);
    let q0 = c.flow(Drive::Head(5000.0));
    let mut series: Vec<(f64, f64, f64)> = Vec::new();
    let mut t = 0.0;
    let mut q_prev = q0;
    let mut t_b: Option<f64> = None;
    while t < 30_000.0 {
        let st = c.step(&kin, &w, Drive::Head(5000.0), 1.0);
        t += 1.0;
        assert!(st.q >= q_prev * (1.0 - 1e-12), "the flow never falls");
        q_prev = st.q;
        series.push((t, st.q / q0, 1.0 - st.u_exit));
        if t_b.is_none() && st.q >= 1e3 * q0 {
            t_b = Some(t);
        }
        if let Some(tb0) = t_b {
            if t > tb0 + 10.0 {
                break;
            }
        }
    }
    let t_b = t_b.expect("breakthrough");
    let at = |frac: f64| -> (f64, f64, f64) { series[((frac * t_b) as usize).min(series.len() - 1) - 1] };
    println!("   t/TB      t yr      Q/Q0    exit c/ceq");
    for f in [0.1, 0.25, 0.5, 0.75, 0.9, 0.95, 0.99, 0.999] {
        let (tt, q, cc) = at(f);
        println!("  {f:6.3}  {tt:8.0}  {q:9.2}  {cc:.5}");
    }
    // Growth rate of the flow, d ln Q / dt, rises through the run.
    let dlnq = |f: f64| {
        let i = ((f * t_b) as usize).min(series.len() - 2);
        (log(series[i + 1].1) - log(series[i].1)) / (series[i + 1].0 - series[i].0)
    };
    println!("d ln Q/dt per yr: 0.25 TB {:.2e}, 0.5 TB {:.2e}, 0.9 TB {:.2e}, 0.99 TB {:.2e}", dlnq(0.25), dlnq(0.5), dlnq(0.9), dlnq(0.99));
    assert!(dlnq(0.25) < dlnq(0.5) && dlnq(0.5) < dlnq(0.9) && dlnq(0.9) < dlnq(0.99), "the feedback is enhanced in time");
    // Slow: less than a fifth of the eventual rise in ln Q (to 1e3) happens in
    // the first half of the time.
    let half = log(at(0.5).1);
    println!("ln(Q/Q0) at TB/2 = {half:.2} of {:.2} at TB", log(1e3));
    assert!(half < 0.2 * log(1e3));
    // The exit stays on the nonlinear branch (c above cs = 0.9 ceq) until the
    // runaway, then drops: a few years past breakthrough c/ceq is far below
    // the switch.
    assert!(at(0.9).2 > 0.9 && at(0.99).2 > 0.9);
    let last = series.last().unwrap();
    println!("after breakthrough, t = {:.0}: Q/Q0 {:.0}, exit c/ceq {:.4}", last.0, last.1, last.2);
    assert!(last.2 < 0.5, "the concentration drops drastically at breakthrough");
}

#[test]
fn breakthrough_time_does_not_depend_on_step_or_grid() {
    // Numerical convergence of this model (not a source range): halving the
    // step, or doubling the segments with the first one half as long, moves
    // the time by under 1 %.
    let kin = Kinetics::dreybrodt();
    let w = std_water();
    let mut times = Vec::new();
    for (n, ratio, dt) in [(141usize, 1.05f64, 2.0f64), (141, 1.05, 1.0), (141, 1.05, 0.5), (280, 1.025, 1.0), (80, 1.1, 1.0)] {
        let mut c = Conduit::new(L_STD, A0_STD, B_STD, n, ratio);
        let b = c.run_to_breakthrough(&kin, &w, 5000.0, dt, 1.0e6);
        println!("  {n:4} segments (first {:.2} cm), dt {dt}: Q/Q0 = 1e3 at {:?} yr", c.x_cm[1], b.q_ratio_yr);
        times.push(b.q_ratio_yr.unwrap());
    }
    let (lo, hi) = times.iter().fold((f64::MAX, 0.0f64), |(l, h), &t| (l.min(t), h.max(t)));
    println!("spread {:.3} %", 100.0 * (hi - lo) / lo);
    assert!((hi - lo) / lo < 0.01);
}

#[test]
fn breakthrough_sensitivity_to_the_diffusion_cap() {
    // The cap's 3 (Table 2.1) against 6 (Eq. 3.37) and none: printed (the
    // sources disagree; the module doc says which it uses).
    let mut none = Kinetics::dreybrodt();
    none.d = None;
    let mut six = Kinetics::dreybrodt();
    six.d = Some(2.0 * D_CA); // k1 a / (3 (2 D) ceq) = k1 a / (6 D ceq)
    let t3 = tb(&Kinetics::dreybrodt(), CEQ_STD, A0_STD, L_STD, I_STD, 1.0);
    let t6 = tb(&six, CEQ_STD, A0_STD, L_STD, I_STD, 1.0);
    let t0 = tb(&none, CEQ_STD, A0_STD, L_STD, I_STD, 1.0);
    println!("TB with the cap's 3: {t3:.0}, with 6: {t6:.0}, without: {t0:.0} yr; book numerical 19152");
    println!("   (model - book): {:+.1} %, {:+.1} %, {:+.1} %", 100.0 * rel(t3, 19152.0), 100.0 * rel(t6, 19152.0), 100.0 * rel(t0, 19152.0));
    assert!(t3 < t6 && t6 < t0, "a stronger cap shortens the time (less is used up near the entrance)");
    // Palmer's law in the same fracture, for the record.
    let tp = tb(&Kinetics::palmer(), CEQ_STD, A0_STD, L_STD, I_STD, 1.0);
    println!("Palmer law, same fracture: {tp:.0} yr");
}

#[test]
fn breakthrough_scales_as_the_books_power_law_and_palmers_dependences() {
    // Eq. 3.12: TB ~ (L/i)^(n/(n-1)) a0^(-(2n+1)/(n-1)) = (L/i)^(4/3) a0^-3
    // "error is less than 15 % for TB > 10^4 years"; Palmer 2002 p. 47:
    // TB ~ w^-3 (i/L)^-1.4 (P_CO2 exponent unread). Each ratio is tested
    // where both runs are over 1e4 years, the stated range of the 15 %.
    let kin = Kinetics::dreybrodt();
    let ceq = CEQ_STD;
    let t_a15 = tb(&kin, ceq, 0.015, L_STD, I_STD, 0.5);
    let t_a20 = tb(&kin, ceq, 0.020, L_STD, I_STD, 0.5);
    let t_l1 = tb(&kin, ceq, A0_STD, 1.0e5, I_STD, 1.0);
    let t_l2 = tb(&kin, ceq, A0_STD, 2.0e5, I_STD, 1.0);
    let t_i02 = tb(&kin, ceq, A0_STD, L_STD, 0.02, 1.0);
    let t_i05 = t_l1;
    let exp_a = log(t_a15 / t_a20) / log(0.020 / 0.015);
    let exp_l = log(t_l2 / t_l1) / log(2.0);
    let exp_i = log(t_i02 / t_i05) / log(0.05 / 0.02);
    println!("a0 0.015 -> 0.02: {t_a15:.0} -> {t_a20:.0}; exponent {exp_a:.2} (book 3, Palmer 3)");
    println!("L 1e5 -> 2e5:     {t_l1:.0} -> {t_l2:.0}; exponent {exp_l:.3} (book 4/3 = 1.333, Palmer 1.4)");
    println!("i 0.05 -> 0.02:   {t_i05:.0} -> {t_i02:.0}; exponent {exp_i:.3} (same)");
    let pa = pow(0.020 / 0.015, 3.0);
    let pl = pow(2.0, 4.0 / 3.0);
    let pi = pow(0.05 / 0.02, 4.0 / 3.0);
    println!(
        "ratio vs power law: a0 {:+.1} %, L {:+.1} %, i {:+.1} %",
        100.0 * rel(t_a15 / t_a20, pa),
        100.0 * rel(t_l2 / t_l1, pl),
        100.0 * rel(t_i02 / t_i05, pi)
    );
    assert!(rel(t_a15 / t_a20, pa).abs() < 0.15);
    assert!(rel(t_l2 / t_l1, pl).abs() < 0.15);
    assert!(rel(t_i02 / t_i05, pi).abs() < 0.15);
    for (n, t) in [("a0 0.015", t_a15), ("L 2e5", t_l2), ("i 0.02", t_i02), ("standard", t_l1)] {
        assert!(t > 1.0e4, "{n}: {t} is inside the book's stated range");
    }
    // Palmer's directions (abstract): the time "varies directly with flow
    // distance and temperature and inversely with initial fracture width,
    // discharge [here gradient], gradient, and PCO2".
    assert!(t_l2 > t_l1, "longer is slower");
    assert!(t_a15 > t_a20, "narrower is slower");
    assert!(t_i02 > t_i05, "weaker gradient is slower");
    let t_lo_p = tb(&kin, ceq_closed(t_k(10.0), 1e-2).ceq, A0_STD, L_STD, I_STD, 2.0);
    let t_hi_p = tb(&kin, ceq_closed(t_k(10.0), 5e-2).ceq, A0_STD, L_STD, I_STD, 1.0);
    println!("closed 10 C, p0 0.01: {t_lo_p:.0} yr; p0 0.05: {t_hi_p:.0} yr");
    assert!(t_lo_p > t_hi_p, "more CO2 is faster");
    let mut prev = 0.0;
    for t in [0.0, 10.0, 20.0] {
        let cc = ceq_closed(t_k(t), 5e-2).ceq;
        let tt = tb(&kin, cc, A0_STD, L_STD, I_STD, 1.0);
        println!("closed p0 0.05, {t:4.1} C: ceq {cc:.3e}, TB {tt:.0} yr");
        assert!(tt > prev, "warmer is slower (Palmer: 'an increase in breakthrough time with rising temperature')");
        prev = tt;
    }
}

#[test]
fn palmers_worked_example_and_open_against_closed() {
    // Palmer 2002 p. 47: 1 km fissure, w 0.02 cm, gradient 0.02, pCO2 0.05, 10 C,
    // closed to further CO2 uptake: "the maximum rate of enlargement is reached
    // in about 30,000 years", and Dreybrodt's modelling "suggest[s] even
    // shorter breakthrough times". p. 48: "breakthrough time decreases as much
    // as 5 times if the CO2 consumed by carbonate dissolution is quickly
    // replaced".
    let closed = ceq_closed(t_k(10.0), 5e-2).ceq;
    let open = ceq_open(t_k(10.0), 5e-2);
    let td = tb(&Kinetics::dreybrodt(), closed, A0_STD, L_STD, 0.02, 1.0);
    let tp = tb(&Kinetics::palmer(), closed, A0_STD, L_STD, 0.02, 1.0);
    let td_open = tb(&Kinetics::dreybrodt(), open, A0_STD, L_STD, 0.02, 1.0);
    let tp_open = tb(&Kinetics::palmer(), open, A0_STD, L_STD, 0.02, 1.0);
    println!("Palmer's example (closed, ceq {closed:.3e}): Dreybrodt law {td:.0} yr, Palmer law {tp:.0} yr; Palmer states about 30000");
    println!("  open (ceq {open:.3e}): Dreybrodt law {td_open:.0} yr, Palmer law {tp_open:.0} yr");
    println!("  closed / open: Dreybrodt {:.2}, Palmer {:.2} (stated: as much as 5)", td / td_open, tp / tp_open);
    assert!(td / td_open > 1.0 && td / td_open <= 5.0);
    assert!(tp / tp_open > 1.0 && tp / tp_open <= 5.0);
}

#[test]
fn model_conserves_the_calcite_it_dissolves() {
    // The water's gain Q (c_out - c_in) dt and the volume the walls lost are
    // one number (P = 2 b, width held): the conduit's volume change over
    // calcite's molar volume equals the dissolved moles to rounding.
    let kin = Kinetics::dreybrodt();
    let w = std_water();
    let mut c = Conduit::new(L_STD, A0_STD, B_STD, N_SEG, RATIO);
    let v0 = c.volume_cm3();
    for _ in 0..5000 {
        c.step(&kin, &w, Drive::Head(5000.0), 1.0);
    }
    let dv = c.volume_cm3() - v0;
    let mol = dv / V_CALCITE;
    println!("5000 yr: volume gained {dv:.6e} cm3 = {mol:.6e} mol; dissolved {:.6e} mol; water {:.4e} cm3", c.dissolved_mol, c.water_cm3);
    assert!(rel(mol, c.dissolved_mol).abs() < 1e-9);
    // And never more than the water can carry: ceq x the water that passed.
    assert!(c.dissolved_mol <= CEQ_STD * c.water_cm3);
}

// ---------------------------------------------------------------------------
// Speleothems in the dry cave
// ---------------------------------------------------------------------------

#[test]
fn speleothem_law_against_dreybrodt_and_romanovs_numbers() {
    // Dreybrodt & Romanov 2008: alpha(0 C) = 5.2e-6, alpha(30 C) = 5.3e-5 "a
    // factor of ten", 1.3e-5 cm/s at 10 C; 1 mol cm^-2 s^-1 = 1.168e9 cm/yr;
    // R_eq = sqrt(V_drop / (pi alpha tau)) = 9 cm for V_drop 0.1 cm3, tau 30 s,
    // alpha 1.3e-5 (10 C).
    let a0 = alpha_precip_cm_s(0.0);
    let a10 = alpha_precip_cm_s(10.0);
    let a30 = alpha_precip_cm_s(30.0);
    println!("alpha: 0 C {a0:.3e} (5.2e-6), 10 C {a10:.3e} (1.3e-5), 30 C {a30:.3e} (5.3e-5), x{:.2} (ten)", a30 / a0);
    assert!(rel(a0, 5.2e-6).abs() < 1e-9);
    assert!(rel(a30, 5.3e-5).abs() < 0.01, "5.32e-5 rounds to the paper's 5.3e-5");
    assert!((a10 - 1.3e-5).abs() < 0.05e-5);
    assert!((9.5..=11.0).contains(&(a30 / a0)));
    let req = equilibrium_radius_cm(0.1, 1.3e-5, 30.0);
    let req10 = equilibrium_radius_cm(0.1, a10, 30.0);
    println!("R_eq = {req:.3} cm (paper: 9), with alpha(10 C) {req10:.3} cm");
    assert!((req - 9.0).abs() < 0.1, "{req}");
    // Eq. 4-5 and 6-7: the drop's whole excess Ca is the calcite laid on the
    // top: W0 pi R_eq^2 / V_m = (V_drop / tau)(c - ceq) per year.
    let (c_in, ceq) = (1.0e-6, 0.4e-6);
    let w0 = apex_growth_cm_yr(c_in, ceq, 10.0);
    let lhs = w0 * std::f64::consts::PI * req10 * req10 / V_CALCITE;
    let rhs = 0.1 / 30.0 * (c_in - ceq) * YEAR_S;
    println!("calcite laid per year: {lhs:.6e} mol = drop's excess Ca {rhs:.6e} mol");
    assert!(rel(lhs, rhs).abs() < 1e-12);
    // The apex rate carries no drip interval (Eq. 5): the film law reduces to
    // it for a short interval and falls as 1/interval for a long one.
    let thin = film_growth_cm_yr(c_in, ceq, 10.0, FILM_CM, 1e-3);
    assert!(rel(thin, w0).abs() < 1e-3);
    let mut prev = f64::MAX;
    for dt in [1.0, 10.0, 30.0, 100.0, 1000.0, 1e4] {
        let g = film_growth_cm_yr(c_in, ceq, 10.0, FILM_CM, dt);
        println!("  drip interval {dt:7.0} s: {:.4e} mm/yr", 10.0 * g);
        assert!(g < prev, "slower dripping, slower growth (Fohlmeister: 'a faster growth rate requires a shorter drip interval')");
        prev = g;
    }
    assert!(film_growth_cm_yr(c_in, ceq, 10.0, FILM_CM, 1e5) < 0.1 * w0);
    // No growth, and dissolution (the law's sign), at or below equilibrium.
    assert!(apex_growth_cm_yr(ceq, ceq, 10.0) == 0.0 && apex_growth_cm_yr(0.5 * ceq, ceq, 10.0) < 0.0);
}

#[test]
fn stalagmite_growth_rate_against_the_measured_range() {
    // Fohlmeister et al. 2020 Sec. 4.2 (raw-L/arxiv2005.02787.txt, line 568),
    // 94 speleothems of the SISAL database: "average growth rates vary between
    // ~2e-5 and 1 mm/a". Their modelling case (Sec. 4 and 5.3): soil gas
    // 10 000 ppm, 10 C, cave air 500 ppm, a drop each second, water saturated
    // on leaving the soil air. Drip water here: saturated against soil air at
    // 1e-2 and 5e-2 atm, open or closed, and the 0.75-0.95 range Palmer gives
    // for epikarst water.
    let cave = Air { t_k: t_k(10.0), p_co2_atm: 5.0e-4 };
    let ceq_cave = ceq_open(cave.t_k, cave.p_co2_atm);
    println!("cave air 500 ppm, 10 C: ceq {ceq_cave:.4e} mol/cm3");
    println!("  soil     system  sat    drip Ca        mm/yr (1 s)   mm/yr (30 s)  mm/yr (500 s)");
    let mut n_grow = 0;
    for (p_soil, closed) in [(1e-2, false), (5e-2, true), (5e-2, false)] {
        for sat in [0.75, 0.9, 1.0] {
            let ca = drip_ca(cave.t_k, p_soil, closed, sat);
            let g: Vec<f64> = [1.0, 30.0, 500.0].iter().map(|&dt| 10.0 * film_growth_cm_yr(ca, ceq_cave, 10.0, FILM_CM, dt)).collect();
            println!("  {p_soil:5.0e}  {}  {sat:4.2}  {ca:.4e}  {:.4e}  {:.4e}  {:.4e}", if closed { "closed" } else { "open  " }, g[0], g[1], g[2]);
            if ca > ceq_cave {
                n_grow += 1;
                for x in &g {
                    assert!((2.0e-5..=1.0).contains(x), "{x} mm/yr outside the measured 2e-5 to 1 mm/a");
                }
            }
        }
    }
    assert!(n_grow >= 6);
    // Soil air at 1e-2, closed: the water carries less Ca than 500 ppm air
    // holds at equilibrium, so there is nothing to lay down.
    let ca_closed = drip_ca(cave.t_k, 1e-2, true, 1.0);
    println!("closed 1e-2 water {ca_closed:.4e} against cave ceq {ceq_cave:.4e}: growth {:.3e} mm/yr", 10.0 * apex_growth_cm_yr(ca_closed, ceq_cave, 10.0));
    assert!(ca_closed < ceq_cave && apex_growth_cm_yr(ca_closed, ceq_cave, 10.0) < 0.0);
    // The sources print no growth rate against a stated Ca and pCO2: the
    // compiler's own illustration in speleothems.md is 1.5e-3 cm/yr for a
    // supersaturation of 1e-7 mol/cm3 at 10 C (assumed, not measured).
    let ill = apex_growth_cm_yr(1.0e-7, 0.0, 10.0);
    println!("illustration in speleothems.md section 4: {ill:.3e} cm/yr (stated 1.5e-3)");
    assert!(rel(ill, 1.5e-3).abs() < 0.03);
}

const AIR: Air = Air { t_k: 283.15, p_co2_atm: 5.0e-4 };
const DRIP: Drip = Drip { ca: 1.8e-6, v_drop_cm3: 0.1, interval_s: 30.0, film_cm: FILM_CM, sites: 1.0 };

fn grown_cave(years: usize) -> (Cave, Kinetics, Water) {
    let kin = Kinetics::dreybrodt();
    let w = std_water();
    let mut cave = Cave::new(Conduit::new(L_STD, A0_STD, B_STD, N_SEG, RATIO), 0.0);
    for _ in 0..years {
        let h = cave.step(&kin, &w, Drive::Head(5000.0), &DRIP, &AIR, 1.0e6, 1.0);
        assert_eq!(h, Hydro::Flooded);
    }
    (cave, kin, w)
}

#[test]
fn a_dry_passage_stops_widening_and_grows_stalagmites() {
    // The water table falls: Flooded (widens) -> WaterTable (no pressure flow)
    // -> Dry (stalagmites). Palmer: "enlargement rate usually decreases as
    // passages become air-filled"; "the cave typically evolves by diversion of
    // water to new and lower routes as the fluvial base level drops".
    let (mut cave, kin, w) = grown_cave(8000);
    let wide = cave.conduit.a_cm.clone();
    let dissolved = cave.conduit.dissolved_mol;
    let roof = cave.z_roof_cm();
    println!(
        "after 8000 flooded years: apertures {:.3} (entrance) ... {:.4} (exit) cm, roof {roof:.2} cm, dissolved {dissolved:.4e} mol",
        wide[0],
        wide[wide.len() - 1]
    );
    assert!(wide.iter().any(|&a| a > 5.0 * A0_STD), "it has widened");
    assert_eq!(cave.hydro(roof + 1.0), Hydro::Flooded);
    assert_eq!(cave.hydro(0.5 * roof), Hydro::WaterTable);
    assert_eq!(cave.hydro(0.0), Hydro::Dry);
    assert_eq!(cave.hydro(-300.0), Hydro::Dry);
    // The water table sits in the passage for 500 years, then drops below it.
    for _ in 0..500 {
        assert_eq!(cave.step(&kin, &w, Drive::Head(5000.0), &DRIP, &AIR, 0.5 * roof, 1.0), Hydro::WaterTable);
    }
    assert_eq!(cave.conduit.a_cm, wide, "no widening with the water table in the passage");
    assert_eq!(cave.stalagmite_cm, 0.0);
    let n_dry = 5000;
    for _ in 0..n_dry {
        assert_eq!(cave.step(&kin, &w, Drive::Head(5000.0), &DRIP, &AIR, -100.0, 1.0), Hydro::Dry);
    }
    assert_eq!(cave.conduit.a_cm, wide, "a dry passage does not widen by flow");
    assert_eq!(cave.conduit.dissolved_mol, dissolved);
    let ceq_cave = ceq_open(AIR.t_k, AIR.p_co2_atm);
    let w_cm_yr = film_growth_cm_yr(DRIP.ca, ceq_cave, 10.0, FILM_CM, DRIP.interval_s);
    let h = cave.stalagmite_cm;
    println!(
        "{n_dry} dry years: stalagmite {h:.3} cm = {:.4} mm/yr (cave ceq {ceq_cave:.3e}, drip {:.3e}); calcite laid {:.2} mol; R_eq {:.2} cm",
        10.0 * h / n_dry as f64,
        DRIP.ca,
        cave.deposited_mol,
        equilibrium_radius_cm(0.1, alpha_precip_cm_s(10.0), 30.0)
    );
    assert!(rel(h, w_cm_yr * n_dry as f64).abs() < 1e-9);
    assert!(h > 0.0 && cave.deposited_mol > 0.0);
    assert_eq!(cave.dry_years, n_dry as f64);
    // Water table back above the roof: it floods and widens again.
    assert_eq!(cave.step(&kin, &w, Drive::Head(5000.0), &DRIP, &AIR, 1.0e6, 1.0), Hydro::Flooded);
    assert!(cave.conduit.dissolved_mol > dissolved);
}

#[test]
fn undersaturated_drip_lays_nothing_in_a_dry_cave() {
    let (mut cave, kin, w) = grown_cave(2000);
    let poor = Drip { ca: 0.2e-6, ..DRIP };
    for _ in 0..100 {
        cave.step(&kin, &w, Drive::Head(5000.0), &poor, &AIR, -100.0, 1.0);
    }
    assert_eq!(cave.stalagmite_cm, 0.0, "nothing to dissolve, nothing laid");
    assert_eq!(cave.deposited_mol, 0.0);
    assert_eq!(cave.take_deposit_moles(), 0);
}

// ---------------------------------------------------------------------------
// The book
// ---------------------------------------------------------------------------

fn limestone(mol: i64) -> Layer {
    let mut l = Layer::new(Origin::Precipitated, 0).with_texture(50, 10);
    l.add(Phase::Calcite, mol).unwrap();
    l
}

fn total(l: &Layer, water: &[i64; N_EL]) -> [i128; N_EL] {
    let mut b = Book::of(std::slice::from_ref(l)).unwrap().el;
    for i in 0..N_EL {
        b[i] += water[i] as i128;
    }
    b
}

fn show(tag: &str, l: &Layer, water: &[i64; N_EL]) {
    let e = l.elements().unwrap();
    println!(
        "  {tag:7} layer: CaCO3 {:>10}  Ca {:>10} C {:>10} O {:>10} | water: H {:>12} O {:>12} C {:>9} Ca {:>9}",
        l.mol_of(Phase::Calcite),
        e[El::Ca as usize],
        e[El::C as usize],
        e[El::O as usize],
        water[El::H as usize],
        water[El::O as usize],
        water[El::C as usize],
        water[El::Ca as usize]
    );
}

#[test]
fn book_exact_limestone_and_water_through_a_dissolving_conduit() {
    // The conduit's dissolved calcite, in whole moles, moved from a limestone
    // layer into the water that passed by reaction.rs's `apply`.
    let kin = Kinetics::dreybrodt();
    let w = std_water();
    let mut c = Conduit::new(L_STD, A0_STD, B_STD, N_SEG, RATIO);
    for _ in 0..12_000 {
        c.step(&kin, &w, Drive::Head(5000.0), 1.0);
    }
    let n = c.take_moles();
    println!("12000 yr: {:.6} mol dissolved, {n} whole moles to move, {:.4e} cm3 of water", c.dissolved_mol, c.water_cm3);
    assert!(n > 1000);
    assert!(c.dissolved_mol - n as f64 >= 0.0 && c.dissolved_mol - (n as f64) < 1.0);
    // The water: its own H2O, plus CO2 headroom (a reservoir; the book is
    // exact whatever is supplied).
    let n_w = (c.water_cm3 / 18.015).round() as i64;
    let mut water = [0i64; N_EL];
    water[El::H as usize] = 2 * n_w;
    water[El::O as usize] = n_w + 2 * (2 * n);
    water[El::C as usize] = 2 * n;
    let mut layer = limestone(10 * n);
    let before_total = total(&layer, &water);
    let (l0, w0) = (layer.clone(), water);
    show("before", &layer, &water);
    let ch = move_calcite(&mut layer, &mut water, n).unwrap();
    show("after", &layer, &water);
    assert_eq!(ch.net, 0, "charge balances");
    assert_eq!(total(&layer, &water), before_total, "every element, exactly");
    // Per element: calcite + CO2 + H2O = Ca++ + 2 HCO3-.
    assert_eq!(layer.mol_of(Phase::Calcite), 10 * n - n);
    let (e0, e1) = (l0.elements().unwrap(), layer.elements().unwrap());
    for (el, d) in [(El::Ca, -n), (El::C, -n), (El::O, -3 * n)] {
        assert_eq!(e1[el as usize] - e0[el as usize], d, "layer {el:?}");
    }
    for (el, d) in [(El::Ca, n), (El::C, n), (El::O, 3 * n), (El::H, 0)] {
        assert_eq!(water[el as usize] - w0[el as usize], d, "water {el:?}");
    }
    // The rock lost the volume the conduit gained, to the moles' rounding.
    let dv_mol = (c.volume_cm3() - L_STD * A0_STD * B_STD) / V_CALCITE;
    println!("conduit volume gained / V_m = {dv_mol:.4} mol; moved {n}");
    assert!((dv_mol - n as f64).abs() < 1.0);
    // Refused move: nothing changes (a layer with too little calcite).
    let mut small = limestone(3);
    let (s0, wv0) = (small.clone(), water);
    assert!(move_calcite(&mut small, &mut water, 4).is_err());
    assert_eq!(small, s0);
    assert_eq!(water, wv0);
}

#[test]
fn book_exact_calcite_laid_down_in_the_dry_cave() {
    // Drip water gives up calcite to the cave floor: the reaction run
    // backwards, limestone gains what the water loses.
    let (mut cave, kin, w) = grown_cave(3000);
    for _ in 0..4000 {
        cave.step(&kin, &w, Drive::Head(5000.0), &DRIP, &AIR, -100.0, 1.0);
    }
    let sites = Drip { sites: 40.0, ..DRIP };
    for _ in 0..4000 {
        cave.step(&kin, &w, Drive::Head(5000.0), &sites, &AIR, -100.0, 1.0);
    }
    let n = cave.take_deposit_moles();
    println!("4000 + 4000 dry years (1 then 40 drip sites): {:.3} mol laid, {n} whole moles to move", cave.deposited_mol);
    assert!(n > 100);
    let mut water = [0i64; N_EL];
    water[El::Ca as usize] = 2 * n;
    water[El::C as usize] = 3 * n;
    water[El::H as usize] = 4 * n;
    water[El::O as usize] = 12 * n;
    let mut floor = limestone(1000);
    let before_total = total(&floor, &water);
    let (l0, w0) = (floor.clone(), water);
    show("before", &floor, &water);
    move_calcite(&mut floor, &mut water, -n).unwrap();
    show("after", &floor, &water);
    assert_eq!(total(&floor, &water), before_total);
    assert_eq!(floor.mol_of(Phase::Calcite), 1000 + n);
    for (el, d) in [(El::Ca, -n), (El::C, -n), (El::O, -3 * n), (El::H, 0)] {
        assert_eq!(water[el as usize] - w0[el as usize], d, "water {el:?}");
    }
    let (e0, e1) = (l0.elements().unwrap(), floor.elements().unwrap());
    for (el, d) in [(El::Ca, n), (El::C, n), (El::O, 3 * n)] {
        assert_eq!(e1[el as usize] - e0[el as usize], d, "floor {el:?}");
    }
}

#[test]
fn the_run_is_deterministic() {
    let kin = Kinetics::dreybrodt();
    let w = std_water();
    let go = || {
        let mut c = Conduit::new(L_STD, A0_STD, B_STD, N_SEG, RATIO);
        let b = c.run_to_breakthrough(&kin, &w, 5000.0, 1.0, 1.0e6);
        (c, b)
    };
    let (c1, b1) = go();
    let (c2, b2) = go();
    assert_eq!(c1, c2);
    assert_eq!(b1, b2);
    assert_eq!(ceq_closed(t_k(10.0), 1e-2), ceq_closed(t_k(10.0), 1e-2));
}
