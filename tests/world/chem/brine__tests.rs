use super::*;
use crate::world::chem::phase;

/// Moles of water in a brine of 1e7 kg (1e7 kg / 18.0153 g/mol): whole-mole
/// rounding then moves a saturation index by under 1e-5 for the salts that
/// matter.
const W: i64 = 555_083_700;

// ---------------------------------------------------------------------------
// helpers
// ---------------------------------------------------------------------------

/// The whole book of a brine, water and salts, in moles of each element, as
/// exact integers: brine + water as H2O + salts laid + water evaporated.
fn book(brine: &[i64; N_EL], water: i64, laid: &[(Salt, i64)], evaporated: i64) -> [i128; N_EL] {
    let mut t = [0i128; N_EL];
    for i in 0..N_EL {
        t[i] = brine[i] as i128;
    }
    t[El::H as usize] += 2 * (water + evaporated) as i128;
    t[El::O as usize] += (water + evaporated) as i128;
    for &(s, n) in laid {
        for (e, c) in s.elements() {
            t[e as usize] += c as i128 * n as i128;
        }
    }
    t
}

/// Concentration factor of the first laying of `salt`, if any.
fn first_cf(ev: &Evaporation, w0: i64, salt: Salt) -> Option<f64> {
    ev.events.iter().find(|e| e.salt == salt && e.mol > 0).map(|e| w0 as f64 / e.water_after as f64)
}

/// The first salt of `set` laid, with the factor.
fn first_of(ev: &Evaporation, w0: i64, set: &[Salt]) -> Option<(Salt, f64)> {
    ev.events.iter().find(|e| set.contains(&e.salt) && e.mol > 0).map(|e| (e.salt, w0 as f64 / e.water_after as f64))
}

/// PHREEQC Example 17B's mineral list (manual.txt 16830-16842).
const EX17B: [Salt; 11] = [
    Salt::Calcite,
    Salt::Gypsum,
    Salt::Anhydrite,
    Salt::Glauberite,
    Salt::Polyhalite,
    Salt::Epsomite,
    Salt::Kieserite,
    Salt::Hexahydrite,
    Salt::Halite,
    Salt::Bischofite,
    Salt::Carnallite,
];

// ---------------------------------------------------------------------------
// the tables are the database
// ---------------------------------------------------------------------------

#[test]
fn salts_hold_the_formulas_of_the_table_phases() {
    for (i, s) in Salt::ALL.iter().enumerate() {
        assert_eq!(*s as usize, i);
    }
    for s in Salt::ALL {
        if let Some(p) = s.phase() {
            let mut want: Vec<(El, i64)> = phase::formula(p).iter().map(|&(e, n)| (e, n as i64)).collect();
            want.sort_by_key(|&(e, _)| e as usize);
            assert_eq!(s.elements(), want, "{} against phase {:?}", s.name(), p);
        }
    }
    // every salt of the database is neutral
    for s in Salt::ALL {
        let d = s.def();
        let charge = d.nu[0] as i32 + d.nu[1] as i32 + 2 * d.nu[2] as i32 + 2 * d.nu[3] as i32
            - d.nu[4] as i32
            - 2 * d.nu[C_SO4] as i32
            - 2 * d.nu[C_CO3] as i32
            + d.q as i32;
        assert_eq!(charge, 0, "{} is not neutral", s.name());
    }
}

/// A_phi is PHREEQC's `A0` (utilities.cpp 96-121): the Bradley-Pitzer
/// dielectric constant of water at 25 C and 1 atm and its density give the
/// Debye-Hueckel slope.
#[test]
fn a_phi_is_phreeqcs_a0() {
    let t = T_REF;
    let (u1, u2, u3, u4, u5, u6, u7, u8, u9) =
        (3.4279e2, -5.0866e-3, 9.469e-7, -2.0525, 3.1159e3, -1.8289e2, -8.0325e3, 4.2142e6, 2.1417);
    let d1000 = u1 * exp(t * (u2 + t * u3));
    let c = u4 + u5 / (u6 + t);
    let b = u7 + u8 / t + u9 * t;
    let pb = 1.01325; // 1 atm in bar
    let eps = d1000 + c * log((b + pb) / (b + 1e3));
    assert!((eps - 78.384).abs() < 0.001, "dielectric constant {eps}");
    // density of water at 25 C, 1 atm: 0.997043 g/cm3 (calc_rho_0, utilities.cpp 161-229)
    let rho = 0.997043;
    let e2_dkt = 1.671008e-3 / (eps * t);
    let dh_b = sqrt(8.0 * 3.14159265358979 * 6.02252e23 * e2_dkt * rho / 1e3);
    let a0 = dh_b * e2_dkt / 6.0;
    assert!((a0 - A_PHI).abs() < 2e-6, "A_phi {a0} against the constant {A_PHI}");
}

#[test]
fn log_k_follows_the_database_rules() {
    // An analytic expression replaces log_k: halite, pitzer.dat 337 gives
    // 1.5816 (the log_k line 336 says 1.57).
    assert!((Salt::Halite.log_k() - 1.5816).abs() < 5e-4);
    // gypsum, 332: -4.6005 (log_k -4.58)
    assert!((Salt::Gypsum.log_k() + 4.6005).abs() < 5e-4);
    // a fixed log_k where there is no expression: polyhalite, line 405
    assert_eq!(Salt::Polyhalite.log_k(), -13.744);
    assert_eq!(Salt::Polyhalite.pitzer_dat_lines(), (404, 405));
    // the water constant: log Kw = -13.9948 (130)
    assert!((log_k_25(&K_WATER) + 13.9948).abs() < 1e-3);
    // The master file's anhydrite expression (208) gives -4.2513, not its
    // own log_k -4.362 (207); PHREEQC uses the expression (tidy.cpp
    // `select_log_k_expression`), so this module does too. Written down so
    // the difference is seen if the database is updated.
    assert!((Salt::Anhydrite.log_k() + 4.2513).abs() < 5e-4);
}

// ---------------------------------------------------------------------------
// the equations
// ---------------------------------------------------------------------------

/// The excess Gibbs energy per kg of water, G^ex/(n_w R T), written from the
/// virial expansion itself (Pitzer 1973; Harvie, Moller & Weare 1984 eq. A.1),
/// not from the derived sums `pitzer` uses.
fn g_excess(m: &[f64; N_SP]) -> f64 {
    let mut ionic = 0.0;
    let mut zsum = 0.0;
    for s in 0..N_SP {
        ionic += 0.5 * m[s] * z_of(s) * z_of(s);
        zsum += m[s] * z_of(s).abs();
    }
    let di = sqrt(ionic);
    let mut g = -4.0 * A_PHI * ionic / B_DH * log(1.0 + B_DH * di);
    for p in CA_PARAMS.iter() {
        let (c, a) = (p.c as usize, p.a as usize);
        let (al1, al2) = alphas(c, a);
        let b = p.b0 + p.b1 * g_fun(al1 * di) + p.b2 * g_fun(al2 * di);
        let cmx = p.c0 / (2.0 * sqrt((z_of(c) * z_of(a)).abs()));
        g += m[c] * m[a] * (2.0 * b + zsum * cmx);
    }
    let mut theta = [[0.0_f64; N_SP]; N_SP];
    for t in THETAS.iter() {
        theta[t.i as usize][t.j as usize] = t.theta;
        theta[t.j as usize][t.i as usize] = t.theta;
    }
    for (lo, hi) in [(0, N_CATIONS), (N_CATIONS, N_IONS)] {
        for i in lo..hi {
            for j in (i + 1)..hi {
                let (e, _) = etheta(z_of(i), z_of(j), ionic);
                g += 2.0 * m[i] * m[j] * (theta[i][j] + e);
            }
        }
    }
    for p in PSIS.iter() {
        g += m[p.i as usize] * m[p.j as usize] * m[p.k as usize] * p.psi;
    }
    for p in LAMBDAS.iter() {
        let (n, i) = (p.n as usize, p.i as usize);
        g += if n == i { m[n] * m[n] * p.lambda } else { 2.0 * m[n] * m[i] * p.lambda };
    }
    for p in ZETAS.iter() {
        g += m[p.n as usize] * m[p.c as usize] * m[p.a as usize] * p.zeta;
    }
    g
}

/// The activity coefficients and the osmotic coefficient are the derivatives
/// of one excess Gibbs energy: ln gamma_i = dg/dm_i, and
/// (phi - 1) sum(m) = sum(m_i ln gamma_i) - g. Tested on seawater and on a
/// brine at 20 times its concentration, with every species present.
#[test]
fn pitzer_derives_from_one_excess_gibbs_energy() {
    for cf in [1.0, 20.0] {
        let mut b = reference_brine(35.0, W);
        for e in [El::Na, El::K, El::Mg, El::Ca, El::Cl, El::S, El::C] {
            b[e as usize] = (b[e as usize] as f64 * cf) as i64;
        }
        // silica too, so that every species of the model is present (H4SiO4 and H3SiO4-: their
        // lambdas and unlike-charge terms are checked against the one Gibbs energy)
        b[El::Si as usize] = 20_000;
        // ANOXIC v3: and the sea's boron (B(OH)3, B(OH)4- and its Ca and Mg pairs, `Bulk::from_sea`) and a trace of Fe++ (which no
        // brine of the book carries: the speciation leaves it at zero, so it is set here), so that the species v3 added are checked
        // against the one Gibbs energy as well
        let mut bulk = Bulk::from_brine(&b, W);
        bulk.boron = Bulk::from_sea(&b, W).boron;
        let sp = speciate(&bulk);
        let mut m = sp.m;
        m[Sp::Fe as usize] = 1.0e-4 * cf;
        assert!(m.iter().all(|&x| x > 0.0));
        let pz = pitzer(&m);
        let osum: f64 = m.iter().sum();
        let g0 = g_excess(&m);
        let mut sum_m_lng = 0.0;
        for s in 0..N_SP {
            // Central difference. A species at trace level (H+, OH-, CO2,
            // MgCO3) takes a step of half its molality: g is polynomial in it
            // there, and a relative step of 1e-5 would drown in rounding.
            let h = if m[s] < 1e-3 { 0.5 * m[s] } else { 1e-5 * m[s] };
            let (mut up, mut dn) = (m, m);
            up[s] += h;
            dn[s] -= h;
            let d = (g_excess(&up) - g_excess(&dn)) / (2.0 * h);
            assert!(
                (d - pz.ln_gamma[s]).abs() < 1e-6 * (1.0 + d.abs()),
                "cf {cf} species {s}: dg/dm {d} against ln gamma {}",
                pz.ln_gamma[s]
            );
            sum_m_lng += m[s] * pz.ln_gamma[s];
        }
        let lhs = (pz.osmotic - 1.0) * osum;
        let rhs = sum_m_lng - g0;
        assert!((lhs - rhs).abs() < 1e-7 * (1.0 + lhs.abs()), "cf {cf}: (phi-1) sum m {lhs} against {rhs}");
        // and ln a_w = -phi sum(m) / 55.50837
        assert!((pz.ln_aw + pz.osmotic * osum / MOL_PER_KG).abs() < 1e-14);
    }
}

/// Harvie, Moller & Weare 1984, Table 8: 35 permil artificial seawater,
/// molalities and total ion activity coefficients on the MacInnes convention,
/// a_w = .981. The MacInnes convention fixes gamma(Cl) to the mean activity
/// coefficient of KCl at the same ionic strength, which rescales every ion by
/// exp(z (ln gamma_Cl - ln gamma_KCl)); done here as pitzer.cpp 1137-1156 does.
#[test]
fn harvie_table8_seawater() {
    let mut m = [0.0; N_SP];
    m[Sp::Na as usize] = 0.48695;
    m[Sp::K as usize] = 0.01063;
    m[Sp::Ca as usize] = 0.01073;
    m[Sp::Mg as usize] = 0.05516;
    m[Sp::Cl as usize] = 0.56817;
    m[Sp::SO4 as usize] = 0.02939;
    m[Sp::HCO3 as usize] = 0.00185;
    m[Sp::CO3 as usize] = 0.000276;
    m[Sp::CO2 as usize] = 9.63e-6;
    let pz = pitzer(&m);
    // ln gamma +- KCl at this ionic strength (pitzer.cpp 1134-1136)
    let kcl = CA_PARAMS.iter().find(|p| p.c == Sp::K && p.a == Sp::Cl).unwrap();
    let di = sqrt(pz.ionic);
    let f_dh = -A_PHI * (di / (1.0 + B_DH * di) + 2.0 * log(1.0 + B_DH * di) / B_DH);
    // XXX of pitzer.cpp 1127-1130: (1 - (1 + x - x^2/2) e^-x) / x^2 at x = 2 sqrt(I)
    let x = 2.0 * di;
    let xxx = (1.0 - (1.0 + x - x * x * 0.5) * exp(-x)) / (x * x);
    let ln_kcl = f_dh + 2.0 * pz.ionic * (kcl.b0 + kcl.b1 * xxx) + 1.5 * kcl.c0 * pz.ionic * pz.ionic;
    let phimac = pz.ln_gamma[Sp::Cl as usize] - ln_kcl;
    let mac = |s: Sp| exp(pz.ln_gamma[s as usize] + z_of(s as usize) * phimac);
    // water activity: .981 printed to three places
    assert!((exp(pz.ln_aw) - 0.981).abs() < 0.001, "a_w {}", exp(pz.ln_aw));
    // Table 8: Na .706, K .651, Ca .229, Mg .251, Cl .623, SO4 .0864.
    // pitzer.dat has the Mg-SO4 and Ca-SO4 parameters refit since 1984 (lines
    // 531, 560-561, 584, 617: Ca-SO4 B0 .20 -> 0, B2 -54.24 -> -59.3; Mg-SO4
    // B2 -37.23 -> -32.45), which moves the single-ion coefficients of the
    // divalent ions by a few percent: 4% for those, 1% where the monovalent
    // chlorides decide.
    println!(
        "Table 8 against pitzer.dat (MacInnes): Na {:.3}/.706 K {:.3}/.651 Ca {:.3}/.229 Mg {:.3}/.251 Cl {:.3}/.623 SO4 {:.4}/.0864; a_w {:.4}/.981",
        mac(Sp::Na),
        mac(Sp::K),
        mac(Sp::Ca),
        mac(Sp::Mg),
        mac(Sp::Cl),
        mac(Sp::SO4),
        exp(pz.ln_aw)
    );
    for (s, want, tol) in [
        (Sp::Na, 0.706, 0.01),
        (Sp::K, 0.651, 0.01),
        (Sp::Cl, 0.623, 0.01),
        (Sp::Ca, 0.229, 0.04),
        (Sp::Mg, 0.251, 0.04),
        (Sp::SO4, 0.0864, 0.04),
    ] {
        let got = mac(s);
        assert!((got / want - 1.0).abs() < tol, "{:?}: {} against Table 8's {}", s, got, want);
    }
}

#[test]
fn halite_saturates_carpenters_brine() {
    // PHREEQC Example 17 solution 2, "composition during halite precipitation"
    // (manual.txt 16675-16690): Table 50's molalities, no calcium (printed 0).
    let kg = W as f64 / MOL_PER_KG;
    let mol = |m: f64| (m * kg).round() as i64;
    let mut b = [0i64; N_EL];
    b[El::Mg as usize] = mol(2.354);
    b[El::Na as usize] = mol(2.720);
    b[El::K as usize] = mol(0.4578);
    b[El::S as usize] = mol(0.8986);
    b[El::C as usize] = mol(7.206e-6);
    // chloride from the charge balance at the printed alkalinity (7.758e-6)
    let cat = b[El::Na as usize] + b[El::K as usize] + 2 * b[El::Mg as usize];
    b[El::Cl as usize] = cat - 2 * b[El::S as usize] - mol(7.758e-6);
    dress(&mut b);
    let sp = speciation(&b, W);
    let si = saturation_index(Salt::Halite, &sp);
    // The brine is halite's own: the sample was taken while halite
    // precipitated. Pitzer saturation indices of NaCl in brines are good to
    // 0.1 (the database's own halite log_k and expression differ by 0.012).
    assert!(si.abs() < 0.1, "SI halite {si}");
}

// ---------------------------------------------------------------------------
// seawater
// ---------------------------------------------------------------------------

#[test]
fn reference_seawater_speciates_as_teos_has_it() {
    let b = reference_brine(35.0, W);
    // the book conventions
    assert_eq!(b[El::O as usize], 4 * b[El::S as usize] + 3 * b[El::C as usize]);
    let strong = b[El::Na as usize] + b[El::K as usize] + 2 * (b[El::Mg as usize] + b[El::Ca as usize])
        - b[El::Cl as usize]
        - 2 * b[El::S as usize];
    assert_eq!(b[El::H as usize], 2 * b[El::C as usize] - strong);
    let sp = speciation(&b, W);
    assert!(sp.charge_residual().abs() < 1e-12, "charge {}", sp.charge_residual());
    // H = 2 C - E is the hydrogen of the carbonate species with H+ and OH-
    // counted in the water: HCO3- + 2 CO2(aq, as H2CO3) + H+ - OH-.
    let kg = W as f64 / MOL_PER_KG;
    let h_species =
        sp.m[Sp::HCO3 as usize] + 2.0 * sp.m[Sp::CO2 as usize] + sp.m[Sp::H as usize] - sp.m[Sp::OH as usize];
    assert!(
        (b[El::H as usize] as f64 / kg - h_species).abs() < 1e-8,
        "H {} against species {}",
        b[El::H as usize] as f64 / kg,
        h_species
    );

    // Table D.3's carbonate species, per kg of solution: HCO3-, CO3-- (the
    // concentration TEOS's K2 is written for, free plus paired), CO2.
    use sea::Sol as S;
    let n = sea::composition(35.0);
    let w_per_sol = 1.0 - sea::reference_salinity(35.0) / 1000.0;
    let hco3 = sp.m[Sp::HCO3 as usize] * w_per_sol;
    let co3 = (sp.m[Sp::CO3 as usize] + sp.m[Sp::MgCO3 as usize]) * w_per_sol;
    let co2 = sp.m[Sp::CO2 as usize] * w_per_sol;
    // 5%: K1 and K2 here are the database's thermodynamic constants with
    // Pitzer activities, TEOS's are Lueker's stoichiometric fits; they agree
    // to 0.3% on HCO3-, 2% on CO3--, 4% on CO2.
    for (got, want, name) in
        [(hco3, n[S::HCO3 as usize], "HCO3"), (co3, n[S::CO3 as usize], "CO3"), (co2, n[S::CO2 as usize], "CO2")]
    {
        assert!((got / want - 1.0).abs() < 0.05, "{name}: {got} against TEOS {want}");
    }

    // saturation of calcite and aragonite against sea.rs's Mucci-based Omega
    let dic = n[S::HCO3 as usize] + n[S::CO3 as usize] + n[S::CO2 as usize];
    let ta = n[S::HCO3 as usize] + 2.0 * n[S::CO3 as usize] + n[S::BOH4 as usize] + n[S::OH as usize];
    let c = sea::speciate(dic, ta, 298.15, 35.0).unwrap();
    let si = saturation_indices(&b, W);
    let d_cal = si[Salt::Calcite as usize] - log10(c.omega_calcite);
    let d_arag = si[Salt::Aragonite as usize] - log10(c.omega_aragonite);
    println!(
        "calcite SI {:+.3} (Mucci {:+.3}), aragonite SI {:+.3} (Mucci {:+.3})",
        si[Salt::Calcite as usize],
        log10(c.omega_calcite),
        si[Salt::Aragonite as usize],
        log10(c.omega_aragonite)
    );
    // Two independent routes (database constants with Pitzer activities;
    // Mucci's empirical stoichiometric products): 0.15 log units. The three
    // uncertainties that add are Mucci's stated +-0.02 on pK0 (sea.rs), the
    // 0.04 between the two calcite pK0 (8.4395 here, 8.4798 Mucci) and the
    // 10% (0.04) Harvie, Moller & Weare claim for their own seawater calcite
    // solubility (their section on Fig. 15), 0.10 together, with room for
    // them not adding.
    assert!(d_cal.abs() < 0.15, "calcite SI differs from Mucci by {d_cal}");
    assert!(d_arag.abs() < 0.15, "aragonite SI differs from Mucci by {d_arag}");
    // Seawater is supersaturated with both and undersaturated with every
    // evaporite.
    assert!(si[Salt::Calcite as usize] > 0.5 && si[Salt::Aragonite as usize] > 0.3);
    for s in [Salt::Gypsum, Salt::Anhydrite, Salt::Halite, Salt::Sylvite, Salt::Epsomite, Salt::Carnallite] {
        assert!(si[s as usize] < 0.0, "{} is already saturated in seawater", s.name());
    }
    // Dolomite is supersaturated by orders of magnitude, which is why the
    // marine set leaves it out.
    assert!(si[Salt::Dolomite as usize] > 2.0);
    // The activity of water of seawater (HMW Table 8 prints .981).
    assert!((sp.a_w() - 0.981).abs() < 0.001);
}

// ---------------------------------------------------------------------------
// the books
// ---------------------------------------------------------------------------

#[test]
fn evaporation_books_close_exactly() {
    for (set, redissolve, frac) in
        [(&MARINE_SALTS[..], false, 0.97), (&MARINE_SALTS[..], true, 0.97), (&EX17B[..], true, 0.97)]
    {
        let b0 = reference_brine(35.0, W);
        let (mut b, mut w) = (b0, W);
        let before = book(&b, w, &[], 0);
        let ev = evaporate_salts(&mut b, &mut w, frac, set, redissolve);
        assert!(!ev.events.is_empty() && ev.water_removed > 0);
        let after = book(&b, w, &ev.laid, ev.water_removed);
        assert_eq!(before, after, "the book does not close (redissolve {redissolve})");
        assert_eq!(w + ev.water_removed + ev.laid.iter().map(|&(s, n)| n * s.water() as i64).sum::<i64>(), W);
        // nothing negative
        assert!(b.iter().all(|&x| x >= 0) && w > 0);
        assert!(ev.laid.iter().all(|&(_, n)| n > 0));
        // the events sum to what is laid
        for s in Salt::ALL {
            let net: i64 = ev.events.iter().filter(|e| e.salt == s).map(|e| e.mol).sum();
            let laid = ev.laid.iter().find(|&&(t, _)| t == s).map_or(0, |&(_, n)| n);
            assert_eq!(net, laid);
        }
        // the oxygen and hydrogen of the brine still follow the components
        let mut d = b;
        assert!(dress(&mut d));
        assert_eq!(d, b, "the brine's O and H drifted from the book's convention");
        // only fractional crystallisation never takes salt back
        if !redissolve {
            assert!(ev.events.iter().all(|e| e.mol > 0));
        }
    }
}

#[test]
fn evaporate_lays_only_table_phases_and_closes() {
    let b0 = reference_brine(35.0, W);
    let (mut b, mut w) = (b0, W);
    let laid = evaporate(&mut b, &mut w, 0.95);
    assert!(!laid.is_empty());
    // The brine's loss is the laid salts' dissolved part: the brine after,
    // plus the salts laid less their water of hydration, is the brine before
    // (the water itself is in `water_mol`, and the vapour is not returned).
    let mut total = [0i128; N_EL];
    for i in 0..N_EL {
        total[i] = b[i] as i128 - b0[i] as i128;
    }
    let mut hydration = 0i128;
    for &(p, n) in &laid {
        let salt = TABLE_SALTS.iter().find(|s| s.phase() == Some(p)).unwrap_or_else(|| panic!("{p:?} is not a table salt"));
        for &(e, c) in phase::formula(p) {
            total[e as usize] += c as i128 * n as i128;
        }
        // the water of hydration is in the phase's formula, not in the brine
        hydration += salt.water() as i128 * n as i128;
    }
    total[El::H as usize] -= 2 * hydration;
    total[El::O as usize] -= hydration;
    assert_eq!(total, [0i128; N_EL]);
    // and the water: what is left, plus the hydration, plus the vapour (not
    // returned, so only bounded) is what began
    assert!(w as i128 + hydration <= W as i128 && w > W / 25);
    for p in [Phase::Calcite, Phase::Gypsum, Phase::Halite] {
        assert!(laid.iter().any(|&(q, n)| q == p && n > 0), "{p:?} missing from {laid:?}");
    }
}

#[test]
fn bad_asks_leave_the_book_alone() {
    let b0 = reference_brine(35.0, W);
    for frac in [-0.1, 1.0, 2.0, f64::NAN] {
        let (mut b, mut w) = (b0, W);
        assert!(evaporate(&mut b, &mut w, frac).is_empty());
        assert_eq!((b, w), (b0, W));
    }
    let (mut b, mut w) = (b0, 1);
    assert!(evaporate(&mut b, &mut w, 0.5).is_empty());
}

#[test]
fn the_brine_past_the_data_is_left_alone() {
    // The table salts leave the bittern's MgCl2 (bischofite is laid in whole
    // moles but the water is gone first), the carbonate carbon, which no
    // table salt but calcite and aragonite takes, and the Na and K sulphates
    // the table does not hold; the brine climbs past the data (bischofite
    // saturates at I = 17) and the evaporation stops at I_MAX with water
    // still unevaporated.
    let b0 = reference_brine(35.0, W / 10);
    let (mut b, mut w) = (b0, W / 10);
    let ev = evaporate_salts(&mut b, &mut w, 0.999, &TABLE_SALTS, false);
    let sp = speciation(&b, w);
    assert!(sp.ionic > I_MAX && sp.ionic < 1.2 * I_MAX, "stopped at I = {}", sp.ionic);
    assert!(ev.water_removed < (0.999 * (W / 10) as f64) as i64);
}

#[test]
fn nothing_stays_supersaturated_by_more_than_a_mole() {
    let b0 = reference_brine(35.0, W);
    let (mut b, mut w) = (b0, W);
    evaporate_salts(&mut b, &mut w, 0.97, &MARINE_SALTS, false);
    assert!(w < W / 20);
    let bulk = Bulk::from_brine(&b, w);
    let sp = speciate(&bulk);
    for s in MARINE_SALTS {
        let si = saturation_index(s, &sp);
        // The excess, in moles of the salt by the ideal-solution slope, is
        // under one mole (1.5 allowed for ideal against real).
        let moles = si.max(0.0) / ideal_slope(&bulk, s);
        assert!(moles < 1.5, "{} left {moles} mol supersaturated (SI {si})", s.name());
    }
}

#[test]
fn the_evaporation_is_deterministic_and_scale_free() {
    let run = |w: i64| {
        let mut b = reference_brine(35.0, w);
        let mut water = w;
        let ev = evaporate_salts(&mut b, &mut water, 0.93, &MARINE_SALTS, false);
        (b, water, ev)
    };
    let a = run(W);
    let a2 = run(W);
    assert_eq!(a.0, a2.0);
    assert_eq!(a.1, a2.1);
    assert_eq!(a.2, a2.2);
    // A hundred times less sea (1e5 kg): the onsets move by the one-mole
    // rounding only.
    let s = run(W / 100);
    for salt in [Salt::Gypsum, Salt::Halite] {
        let big = first_cf(&a.2, W, salt).unwrap();
        let small = first_cf(&s.2, W / 100, salt).unwrap();
        assert!((big / small - 1.0).abs() < 0.02, "{}: {big} against {small}", salt.name());
    }
}

/// `phase::formula` summed over what a run laid, in `i128`: the book in phases
/// (the salts' water of hydration is in each formula).
fn phase_book(brine: &[i64; N_EL], water: i64, laid: &[(Salt, i64)], vapour: i64) -> [i128; N_EL] {
    let mut t = [0i128; N_EL];
    for i in 0..N_EL {
        t[i] = brine[i] as i128;
    }
    t[El::H as usize] += 2 * (water + vapour) as i128;
    t[El::O as usize] += (water + vapour) as i128;
    for &(s, n) in laid {
        let p = s.phase().expect("a salt of the table has a phase");
        for &(e, c) in phase::formula(p) {
            t[e as usize] += c as i128 * n as i128;
        }
    }
    t
}

#[test]
fn the_bittern_salts_are_laid_as_rock_and_the_book_closes_to_the_mole() {
    // To 99.5 % of the sea's water gone: past the points where epsomite,
    // kieserite, kainite, polyhalite, glauberite, carnallite and bischofite
    // come out. `evaporate` hands them back as table phases whose formulas
    // (the salt and its water of hydration) carry the book to the mole.
    let b0 = reference_brine(35.0, W);
    let (mut b, mut w) = (b0, W);
    let ev = evaporate_salts(&mut b, &mut w, 0.995, &TABLE_SALTS, false);
    assert!(ev.water_removed > (0.99 * W as f64) as i64, "stopped early at {}", ev.water_removed);
    assert_eq!(phase_book(&b0, W, &[], 0), phase_book(&b, w, &ev.laid, ev.water_removed));
    let laid = |s: Salt| ev.laid.iter().find(|&&(t, _)| t == s).map_or(0, |&(_, n)| n);
    for s in [
        Salt::Glauberite,
        Salt::Polyhalite,
        Salt::Kainite,
        Salt::Epsomite,
        Salt::Kieserite,
        Salt::Carnallite,
        Salt::Bischofite,
    ] {
        assert!(laid(s) > 0, "{} was not laid", s.name());
    }
    // `evaporate` is the same run in phases, the same moles.
    let (mut b2, mut w2) = (b0, W);
    let phases = evaporate(&mut b2, &mut w2, 0.995);
    assert_eq!((b2, w2), (b, w));
    assert_eq!(phases.len(), ev.laid.len());
    for (&(p, n), &(s, m)) in phases.iter().zip(ev.laid.iter()) {
        assert_eq!((Some(p), n), (s.phase(), m));
    }
    // Into a layer: the rock holds them, and the layer's element book is the
    // brine's loss plus the water of hydration.
    let mut layer = crate::world::chem::layer::Layer::new(crate::world::chem::layer::Origin::Evaporated, 0);
    for &(p, n) in &phases {
        layer.add(p, n).unwrap();
    }
    for &(s, n) in &ev.laid {
        assert_eq!(layer.mol_of(s.phase().unwrap()), n);
    }
    layer.check().unwrap();
}

#[test]
fn the_new_phases_close_the_book_against_their_own_formulas_at_any_depth_of_evaporation() {
    // The same sum at three depths of evaporation, with the redissolving
    // equilibrium mode too: nothing is made or lost, to the mole.
    for (frac, redissolve) in [(0.97, false), (0.99, false), (0.995, false), (0.99, true)] {
        let b0 = reference_brine(35.0, W / 10);
        let (mut b, mut w) = (b0, W / 10);
        let ev = evaporate_salts(&mut b, &mut w, frac, &TABLE_SALTS, redissolve);
        assert!(ev.laid.iter().all(|&(s, _)| TABLE_SALTS.contains(&s)));
        assert_eq!(
            phase_book(&b0, W / 10, &[], 0),
            phase_book(&b, w, &ev.laid, ev.water_removed),
            "{frac} {redissolve}"
        );
    }
}

// ---------------------------------------------------------------------------
// the benchmark
// ---------------------------------------------------------------------------

/// Reference seawater evaporated to a concentration factor of 100 by
/// fractional crystallisation, against McCaffrey, Lazar & Holland 1987 (the
/// abstract in source notes: evaporites.md): CaCO3 begins at 1.8 times
/// seawater, gypsum 3.8, halite 10.6, magnesium sulfate "about 70", potassium
/// phases "greater than 90".
#[test]
fn seawater_lays_salt_in_the_measured_order() {
    let frac = 1.0 - 1.0 / 100.0;
    let (mut b, mut w) = (reference_brine(35.0, W), W);
    let all = evaporate_salts(&mut b, &mut w, frac, &MARINE_SALTS, false);
    let (mut b17, mut w17) = (reference_brine(35.0, W), W);
    let ex = evaporate_salts(&mut b17, &mut w17, frac, &EX17B, false);

    let cc = first_of(&all, W, &[Salt::Calcite, Salt::Aragonite]).unwrap();
    let gyp = first_of(&all, W, &[Salt::Gypsum, Salt::Anhydrite]).unwrap();
    let hal = first_cf(&all, W, Salt::Halite).unwrap();
    let mgs = first_of(&all, W, &[Salt::Epsomite, Salt::Hexahydrite, Salt::Kieserite]).unwrap();
    let mgs17 = first_of(&ex, W, &[Salt::Epsomite, Salt::Hexahydrite, Salt::Kieserite]).unwrap();
    let kcl = first_of(&all, W, &[Salt::Sylvite, Salt::Carnallite]);
    let kcl17 = first_of(&ex, W, &[Salt::Sylvite, Salt::Carnallite]).unwrap();
    let ksalt = first_of(
        &all,
        W,
        &[
            Salt::Polyhalite,
            Salt::Kainite,
            Salt::Syngenite,
            Salt::Leonite,
            Salt::Schoenite,
            Salt::Glaserite,
            Salt::Arcanite,
        ],
    );

    println!("{:<34}{:>8}  McCaffrey et al. 1987", "first laid at concentration x", "model");
    println!("{:<34}{:>8.2}  1.8 (CaCO3)", format!("{} (all salts)", cc.0.name()), cc.1);
    println!("{:<34}{:>8.2}  3.8", gyp.0.name(), gyp.1);
    println!("{:<34}{:>8.2}  10.6", "halite", hal);
    println!("{:<34}{:>8.2}  ~70 (MgSO4)", format!("{} (all salts)", mgs.0.name()), mgs.1);
    println!("{:<34}{:>8.2}", format!("{} (ex.17B set)", mgs17.0.name()), mgs17.1);
    println!(
        "{:<34}{:>8}  >90 (K phases)",
        "sylvite/carnallite (all salts)",
        kcl.map_or("none to 100".to_string(), |k| format!("{} {:.1}", k.0.name(), k.1))
    );
    println!("{:<34}{:>8}", format!("{} (ex.17B set)", kcl17.0.name()), format!("{:.2}", kcl17.1));
    println!(
        "{:<34}{:>8}",
        "first K sulfate (all salts)",
        ksalt.map_or("none".to_string(), |k| format!("{} {:.1}", k.0.name(), k.1))
    );

    // The order.
    assert!(cc.1 <= gyp.1 && gyp.1 < hal && hal < mgs.1);
    assert!(hal < mgs17.1 && mgs17.1 < kcl17.1);

    // Calcium carbonate: the model's equilibrium onset is the start. The
    // sea is supersaturated at concentration 1 (see
    // reference_seawater_speciates_as_teos_has_it), where the field brine
    // laid nothing until 1.8: an inhibited nucleation, outside equilibrium.
    assert_eq!(cc.1, 1.0);
    let held = {
        let (mut b2, mut w2) = (reference_brine(35.0, W), W);
        evaporate_salts(&mut b2, &mut w2, 1.0 - 1.0 / 1.8, &[], false);
        saturation_indices(&b2, w2)
    };
    println!(
        "held back to 1.8x the sea carries SI calcite {:+.2}, aragonite {:+.2}",
        held[Salt::Calcite as usize],
        held[Salt::Aragonite as usize]
    );
    assert!(held[Salt::Calcite as usize] > held[Salt::Aragonite as usize] && held[Salt::Aragonite as usize] > 0.0);

    // Gypsum and halite: +-12%. Both onsets are where a two-ion activity
    // product crosses K, so an error of 0.1 in the saturation index (the
    // size of the database's own log_k against expression differences, and
    // of the Mucci comparison above) moves the factor by 10^(0.1/2) = 12%.
    assert!((gyp.1 / 3.8 - 1.0).abs() < 0.12, "gypsum {} against 3.8", gyp.1);
    assert!((hal / 10.6 - 1.0).abs() < 0.12, "halite {hal} against 10.6");
    // Magnesium sulfate "about 70": +-30%, the abstract's own looseness (a
    // laboratory evaporation of three brines, "about").
    assert!((mgs.1 / 70.0 - 1.0).abs() < 0.3, "MgSO4 {} against about 70", mgs.1);
    assert!((mgs17.1 / 70.0 - 1.0).abs() < 0.3, "MgSO4 {} against about 70", mgs17.1);
    // Potassium chlorides: not before 90, in both salt sets.
    if let Some(k) = kcl {
        assert!(k.1 > 90.0, "{} at {}", k.0.name(), k.1);
    }
    assert!(kcl17.1 > 90.0);

    // The salts `evaporate` lays as rock (`TABLE_SALTS`: the table's 14):
    // the same sea, to the same concentration, by fractional crystallisation.
    let (mut bt, mut wt) = (reference_brine(35.0, W), W);
    let tab = evaporate_salts(&mut bt, &mut wt, 1.0 - 1.0 / 200.0, &TABLE_SALTS, false);
    println!("{:<34}{:>8}  McCaffrey et al. 1987   (the table's 14 salts, to 200x)", "first laid at concentration x", "model");
    for s in TABLE_SALTS {
        if let Some(x) = first_cf(&tab, W, s) {
            println!("{:<34}{:>8.2}", s.name(), x);
        }
    }
    let gyp_t = first_cf(&tab, W, Salt::Gypsum).unwrap();
    let hal_t = first_cf(&tab, W, Salt::Halite).unwrap();
    let mgs_t = first_of(&tab, W, &[Salt::Epsomite, Salt::Hexahydrite, Salt::Kieserite]).unwrap();
    let kcl_t = first_of(&tab, W, &[Salt::Sylvite, Salt::Carnallite]).unwrap();
    // The onsets of the salts the two sets share do not move (the sodium and
    // potassium sulphates the table leaves out come after them), and every
    // assert above holds for the table's set too.
    assert!((gyp_t / gyp.1 - 1.0).abs() < 1e-9 && (hal_t / hal - 1.0).abs() < 1e-9);
    assert!((gyp_t / 3.8 - 1.0).abs() < 0.12 && (hal_t / 10.6 - 1.0).abs() < 0.12);
    assert!((mgs_t.1 / 70.0 - 1.0).abs() < 0.3, "MgSO4 {} against about 70", mgs_t.1);
    assert!(kcl_t.1 > 90.0, "{} at {}", kcl_t.0.name(), kcl_t.1);
    // and the bittern salts are all laid by 200x, magnesium sulphate before
    // carnallite before bischofite (the model's own order; only the Mg
    // sulphate and K-phase onsets are McCaffrey's).
    let at = |s: Salt| first_cf(&tab, W, s).unwrap_or_else(|| panic!("{} not laid by 200x", s.name()));
    for s in [Salt::Glauberite, Salt::Polyhalite, Salt::Kainite, Salt::Kieserite, Salt::Bischofite] {
        at(s);
    }
    assert!(at(Salt::Halite) < at(Salt::Epsomite));
    assert!(at(Salt::Epsomite) < at(Salt::Carnallite) && at(Salt::Carnallite) < at(Salt::Bischofite));
}

/// PHREEQC Example 17B (manual.txt 16795-16872): Black Sea water evaporated
/// with the Pitzer database, the salts in equilibrium (gypsum goes over to
/// anhydrite, glauberite redissolves). The manual says polyhalite forms when
/// the water is 80 times concentrated, and that the forward model's K+ is
/// 0.313 M at a concentration factor of 88.
#[test]
fn black_sea_water_example_17() {
    // manual.txt 16660-16672 and Table 50 (16744-16750): molalities of
    // solution 1; carbon and alkalinity at the printed pH 8 / CO2(g) -3.5.
    let kg = W as f64 / MOL_PER_KG;
    let mol = |m: f64| (m * kg).round() as i64;
    let mut b = [0i64; N_EL];
    b[El::Na as usize] = mol(0.2544);
    b[El::K as usize] = mol(4.960e-3);
    b[El::Mg as usize] = mol(2.807e-2);
    b[El::Ca as usize] = mol(5.841e-3);
    b[El::S as usize] = mol(1.527e-2);
    b[El::C as usize] = mol(8.453e-4);
    // judgment: the printed analysis is not charge balanced (PHREEQC runs it
    // as it is); a closed brine needs electroneutrality, so chloride (with
    // bromide, 0.2930 + 0.00044 printed) is set by the balance at the printed
    // alkalinity 8.684e-4. It moves chloride by 0.8%.
    let cat = b[El::Na as usize] + b[El::K as usize] + 2 * (b[El::Mg as usize] + b[El::Ca as usize]);
    b[El::Cl as usize] = cat - 2 * b[El::S as usize] - mol(8.684e-4);
    dress(&mut b);
    let w0 = W;
    let mut w = W;
    let ev = evaporate_salts(&mut b, &mut w, 1.0 - 1.0 / 88.0, &EX17B, true);
    let cf = w0 as f64 / w as f64;
    let k_molal = b[El::K as usize] as f64 / (w as f64 / MOL_PER_KG);
    let poly = first_cf(&ev, w0, Salt::Polyhalite).unwrap();
    let glau = first_cf(&ev, w0, Salt::Glauberite).unwrap();
    let hal = first_cf(&ev, w0, Salt::Halite).unwrap();
    let gyp = first_cf(&ev, w0, Salt::Gypsum).unwrap();
    println!(
        "Black Sea water (Example 17B, equilibrium): gypsum {gyp:.2}, glauberite {glau:.2} (manual: 30), halite {hal:.2}, polyhalite {poly:.2} (manual: 80)"
    );
    println!("at concentration {cf:.2}: K {k_molal:.4} mol/kg (manual 0.313 at 88)");
    // Polyhalite "when the water is 80 times concentrated" is read off a
    // log plot of a forward model: +-10%.
    assert!((poly / 80.0 - 1.0).abs() < 0.10, "polyhalite at {poly}");
    // K+ 0.313 at 88, three digits: +-5% (0.7% in concentration between the
    // 88 printed and the factor reached here, and whatever the refit of the
    // database since the manual's figure moves).
    assert!(cf > 88.0 && cf < 89.5, "concentration reached {cf}");
    assert!((k_molal / 0.313 - 1.0).abs() < 0.05, "K {k_molal}");
    // polyhalite was laid, and in equilibrium some salt went back into
    // solution on the way
    assert!(ev.laid.iter().any(|&(s, n)| s == Salt::Polyhalite && n > 0));
    assert!(ev.events.iter().any(|e| e.mol < 0));
    // gypsum, glauberite and halite are all laid before polyhalite's 80.
    assert!(gyp < hal && hal < poly && glau < poly);
}

/// The salts of the database that `phase::Phase` cannot hold. The eight the
/// first version listed (glauberite, polyhalite, epsomite, hexahydrite,
/// kieserite, carnallite, bischofite, kainite) now have their phases: each
/// has one whose formula is the salt's (`salts_hold_the_formulas_of_the_table_phases`
/// checks the elements), and they are in `TABLE_SALTS`.
#[test]
fn salts_without_a_phase_are_listed() {
    let missing: Vec<&str> = Salt::ALL.iter().filter(|s| s.phase().is_none()).map(|s| s.name()).collect();
    println!("salts the table cannot hold: {missing:?}");
    for had_none in
        [Salt::Glauberite, Salt::Polyhalite, Salt::Epsomite, Salt::Hexahydrite, Salt::Kieserite, Salt::Carnallite, Salt::Bischofite, Salt::Kainite]
    {
        assert!(had_none.phase().is_some(), "{}", had_none.name());
        assert!(TABLE_SALTS.contains(&had_none), "{}", had_none.name());
    }
    // what is still missing: sodium and potassium sulphates, the lower
    // hydrates of MgCl2 and the soda-lake salts (the sodium carbonates,
    // burkeite, the Ca-Na carbonates, nesquehonite and the sepiolites); the
    // realm holds those by their formulas (`Column::minerals`)
    assert_eq!(
        missing,
        [
            "thenardite", "mirabilite", "bloedite", "syngenite", "arcanite", "glaserite", "leonite", "schoenite", "mgcl24h2o", "mgcl22h2o",
            "nahcolite", "natron", "trona", "burkeite", "gaylussite", "pirssonite", "nesquehonite", "sepiolite(d)", "sepiolite"
        ]
    );
    assert_eq!(TABLE_SALTS.iter().filter(|s| s.phase().is_some()).count(), TABLE_SALTS.len());
    // and every salt with a phase is in the table, except dolomite (never laid) and the three the
    // marine table never had: magnesite, amorphous silica and quartz
    for s in Salt::ALL {
        let outside = matches!(s, Salt::Dolomite | Salt::Magnesite | Salt::SilicaAm | Salt::Quartz);
        assert_eq!(s.phase().is_some() && !outside, TABLE_SALTS.contains(&s), "{}", s.name());
    }
}

// ---------------------------------------------------------------------------
// the soda-lake pathway (Hardie & Eugster 1970)
// ---------------------------------------------------------------------------

/// A dilute water of molalities (mmol/kg) as a brine of `kg` kilograms of water: Na, K, Mg, Ca, Cl, SO4, the
/// carbonate alkalinity (E = Na + K + 2 Mg + 2 Ca - Cl - 2 SO4, all as HCO3-: C = E), Si.
fn dilute_water(na: f64, k: f64, mg: f64, ca: f64, cl: f64, so4: f64, si: f64, kg: f64) -> ([i64; N_EL], i64) {
    let w = (kg * MOL_PER_KG).round() as i64;
    let mol = |mmol: f64| (mmol * 1e-3 * kg).round() as i64;
    let mut b = [0i64; N_EL];
    b[El::Na as usize] = mol(na);
    b[El::K as usize] = mol(k);
    b[El::Mg as usize] = mol(mg);
    b[El::Ca as usize] = mol(ca);
    b[El::Cl as usize] = mol(cl);
    b[El::S as usize] = mol(so4);
    b[El::Si as usize] = mol(si);
    let e = b[El::Na as usize] + b[El::K as usize] + 2 * b[El::Mg as usize] + 2 * b[El::Ca as usize] - b[El::Cl as usize] - 2 * b[El::S as usize];
    b[El::C as usize] = e;
    dress(&mut b);
    (b, w)
}

/// pCO2 of the atmosphere Hardie & Eugster hold their waters at (p. 274), atm.
const P_CO2_HE: f64 = 3.162_277_660_168_379_5e-4;

/// The book of a brine held with a gas: the brine, the water, the salts laid and the vapour are what began plus the CO2
/// the gas gave (C and 2 O a mole).
fn gas_book(brine: &[i64; N_EL], water: i64, ev: &Evaporation) -> [i128; N_EL] {
    let mut t = book(brine, water, &ev.laid, ev.water_removed);
    t[El::C as usize] -= ev.co2_in as i128;
    t[El::O as usize] -= 2 * ev.co2_in as i128;
    t
}

/// The first of each salt's onset, in order laid, with the concentration factor.
fn onsets(ev: &Evaporation, w0: i64) -> Vec<(Salt, f64)> {
    let mut v: Vec<(Salt, f64)> = Vec::new();
    for e in &ev.events {
        if e.mol > 0 && !v.iter().any(|x| x.0 == e.salt) {
            v.push((e.salt, w0 as f64 / e.water_after as f64));
        }
    }
    v
}

/// Hardie & Eugster 1970's divide for a water whose carbonate alkalinity exceeds its calcium (Na-HCO3 water, W 2.9 and
/// Lake Magadi's inflows: p. 277-280): calcite first, the "calcite divide" sending it to a carbonate-rich brine; then
/// sepiolite (their Mg sink; a Mg-silicate in the database: `sepiolite(d)`), their silica buffered by amorphous silica;
/// no gypsum (no calcium left, little sulphate); then, at atmospheric pCO2, TRONA (Fig. 9's primary field, not nahcolite
/// or natron), the brine alkaline (pH 10 or more), and halite only after. The brine is held with the 10^-3.5 atm gas as
/// theirs is.
#[test]
fn a_sodium_bicarbonate_water_follows_hardie_and_eugsters_path() {
    let kg = 1.0e7;
    // Na 12, K 0.3, Mg 0.25, Ca 0.4, Cl 1.0, SO4 0.2 mmol/kg, Si 0.5: alkalinity 12.2 meq/kg > 2 Ca (a basalt's weathering
    // water on the Na side of the calcite divide; silica enough for the sepiolite of all its magnesium: 1.5 Si to a Mg)
    let (b0, w0) = dilute_water(12.0, 0.3, 0.25, 0.4, 1.0, 0.2, 0.5, kg);
    let e = |b: &[i64; N_EL]| b[El::Na as usize] + b[El::K as usize] + 2 * (b[El::Mg as usize] + b[El::Ca as usize]) - b[El::Cl as usize] - 2 * b[El::S as usize];
    assert!(e(&b0) > 2 * b0[El::Ca as usize], "alkalinity {} against 2 Ca {}", e(&b0), 2 * b0[El::Ca as usize]);
    let (mut b, mut w) = (b0, w0);
    let before = gas_book(&b, w, &Evaporation::default());
    let ev = evaporate_salts_gas(&mut b, &mut w, 0.9993, &LAKE_SALTS, false, Some(P_CO2_HE));
    let seq = onsets(&ev, w0);
    println!("soda water: onsets {:?}", seq.iter().map(|(s, cf)| (s.name(), (cf * 100.0).round() / 100.0)).collect::<Vec<_>>());
    println!("soda water: laid {:?}, co2 in {}, end CF {:.0}, pH {:.2}, I {:.2}", ev.laid.iter().map(|(s, n)| (s.name(), *n)).collect::<Vec<_>>(), ev.co2_in, w0 as f64 / w as f64, speciation(&b, w).ph(), speciation(&b, w).ionic);
    let cf = |s: Salt| seq.iter().find(|x| x.0 == s).map(|x| x.1);
    // the order: calcite, then the Mg silicate, then trona
    let (calcite, sepiolite, trona) = (cf(Salt::Calcite).expect("calcite"), cf(Salt::SepioliteD).expect("a Mg silicate"), cf(Salt::Trona).expect("trona"));
    // (calcite first and the Mg silicate while the water is still dilute, p. 277-280: this water is saturated with both when
    // it is brought to the atmosphere's pCO2, so both come in the first settling, at the factor of 1)
    assert!(calcite < 1.01 && sepiolite < 1.01 && sepiolite < trona, "calcite {calcite}, sepiolite(d) {sepiolite}, trona {trona}");
    assert!(seq[..2].iter().all(|x| x.0 == Salt::Calcite || x.0 == Salt::SepioliteD), "{:?}", seq);
    // the silica the sepiolite leaves is held by amorphous silica (their buffer), after, in the concentrated brine
    assert!(cf(Salt::SilicaAm).map_or(true, |x| x > sepiolite && x < trona));
    // the divide: no gypsum or any calcium sulphate, and the Na carbonate laid is trona (not nahcolite or natron)
    for s in [Salt::Gypsum, Salt::Anhydrite, Salt::Glauberite, Salt::Nahcolite, Salt::Natron] {
        assert!(cf(s).is_none() || cf(s).unwrap() > trona, "{} before trona", s.name());
    }
    // calcite took the calcium, the sepiolite the magnesium (the two sinks of their flow sheet): what is left is Na-CO3
    assert!(b[El::Ca as usize] <= b0[El::Ca as usize] / 100, "calcium left {}", b[El::Ca as usize]);
    assert!(b[El::Mg as usize] <= b0[El::Mg as usize] / 100, "magnesium left {}", b[El::Mg as usize]);
    let laid = |s: Salt| ev.laid.iter().find(|x| x.0 == s).map_or(0, |x| x.1);
    assert!(laid(Salt::Calcite) >= b0[El::Ca as usize] - 1, "calcite {}", laid(Salt::Calcite));
    assert_eq!(4 * laid(Salt::SepioliteD) + b[El::Mg as usize], b0[El::Mg as usize], "the sepiolite's magnesium");
    assert!(laid(Salt::Trona) > 0);
    // the brine of that stage is alkaline (Magadi's pH is above 9.5; theirs at I 5 was carbonate rich)
    let sp = speciation(&b, w);
    assert!(sp.ph() > 9.5, "pH {}", sp.ph());
    // the book: brine + water + salts + vapour = what began + the CO2 the gas gave
    assert_eq!(gas_book(&b, w, &ev), before, "the book with the gas");
    // the brine's O and H still follow its components
    let mut d = b;
    dress(&mut d);
    assert_eq!(d, b, "the brine's O and H drifted from the book's convention");
    // (the same water in a CLOSED carbonate system does not do it: each calcite leaves its CO2, the pH falls to 6
    // and neither the Mg silicate nor trona saturates: it is why the gas is there)
    let (mut bc, mut wc) = (b0, w0);
    let evc = evaporate_salts(&mut bc, &mut wc, 0.99, &LAKE_SALTS, false);
    assert!(evc.laid.iter().all(|x| x.0 != Salt::SepioliteD && x.0 != Salt::Trona), "closed: {:?}", evc.laid);
}

/// The other side of the calcite divide (Hardie & Eugster p. 277-280): a water whose calcium exceeds its alkalinity
/// (2 Ca > E) is carbonate-poor after its calcite: it lays gypsum and keeps its calcium, and no sodium carbonate ever.
#[test]
fn a_calcium_rich_water_takes_the_other_divide_and_lays_gypsum_not_trona() {
    let kg = 1.0e7;
    let (b0, w0) = dilute_water(1.0, 0.1, 0.5, 2.0, 1.0, 1.2, 0.3, kg);
    let e = b0[El::Na as usize] + b0[El::K as usize] + 2 * (b0[El::Mg as usize] + b0[El::Ca as usize]) - b0[El::Cl as usize] - 2 * b0[El::S as usize];
    assert!(e < 2 * b0[El::Ca as usize], "alkalinity {e} against 2 Ca {}", 2 * b0[El::Ca as usize]);
    let (mut b, mut w) = (b0, w0);
    let ev = evaporate_salts_gas(&mut b, &mut w, 0.9995, &LAKE_SALTS, false, Some(P_CO2_HE));
    let seq = onsets(&ev, w0);
    println!("calcium water: onsets {:?}", seq.iter().map(|(s, cf)| (s.name(), (cf * 100.0).round() / 100.0)).collect::<Vec<_>>());
    let cf = |s: Salt| seq.iter().find(|x| x.0 == s).map(|x| x.1);
    assert_eq!(seq[0].0, Salt::Calcite);
    assert!(cf(Salt::Gypsum).is_some(), "the calcium-rich divide lays gypsum");
    for s in [Salt::Trona, Salt::Nahcolite, Salt::Natron, Salt::Burkeite] {
        assert!(cf(s).is_none(), "{} on the calcium divide", s.name());
    }
    assert!(b[El::Ca as usize] > 0 && speciation(&b, w).ph() < 9.5);
    assert_eq!(gas_book(&b, w, &ev), gas_book(&b0, w0, &Evaporation::default()));
}

/// The soda-lake salts and the species they need are the database's: each log K at 25 C from the line cited, each salt
/// neutral and with the formula of its mineral, and silicic acid is a weak acid with the database's pK.
#[test]
fn the_soda_lake_salts_are_the_databases_with_their_own_formulas() {
    let close = |a: f64, b: f64| (a - b).abs() < 1e-9;
    assert!(close(Salt::Nahcolite.log_k(), -10.742) && Salt::Nahcolite.pitzer_dat_lines() == (388, 389));
    assert!(close(Salt::Natron.log_k(), -0.825) && Salt::Natron.pitzer_dat_lines() == (392, 393));
    assert!(close(Salt::Trona.log_k(), -11.384) && Salt::Trona.pitzer_dat_lines() == (450, 451));
    assert!(close(Salt::Burkeite.log_k(), -0.772) && Salt::Burkeite.pitzer_dat_lines() == (258, 259));
    assert!(close(Salt::Gaylussite.log_k(), -9.421) && close(Salt::Pirssonite.log_k(), -9.234));
    assert!(close(Salt::Magnesite.log_k(), -7.834) && close(Salt::Nesquehonite.log_k(), -5.167));
    // sepiolite: twice the database's formula unit, log K twice
    assert!(close(Salt::SepioliteD.log_k(), 2.0 * 18.66) && close(Salt::Sepiolite.log_k(), 2.0 * 15.76));
    // the analytic expressions: amorphous silica (-2.66 at 25 C from 20.42 + 3.107e-3 T - 1492/T - 7.68 log T) and
    // the first dissociation of silicic acid (-9.831 from its -analytic, the -log_k -9.83 it replaces)
    assert!((Salt::SilicaAm.log_k() + 2.662).abs() < 0.01, "{}", Salt::SilicaAm.log_k());
    assert!((log_k_25(&K_SI1) + 9.83).abs() < 0.01, "{}", log_k_25(&K_SI1));
    assert!((log_k_25(&K_CO2G) + 1.465).abs() < 0.001, "{}", log_k_25(&K_CO2G));
    // the formulas, crystal water included (H, O in the table's order of `El`)
    let f = |s: Salt| s.elements().iter().map(|&(e, n)| format!("{e:?}{n}")).collect::<Vec<_>>().join(" ");
    assert_eq!(f(Salt::Nahcolite), "H1 C1 O3 Na1");
    assert_eq!(f(Salt::Natron), "H20 C1 O13 Na2");
    assert_eq!(f(Salt::Trona), "H5 C2 O8 Na3");
    assert_eq!(f(Salt::Burkeite), "C1 O11 Na6 S2");
    assert_eq!(f(Salt::Gaylussite), "H10 C2 O11 Na2 Ca1");
    assert_eq!(f(Salt::SepioliteD), "H14 O23 Mg4 Si6");
    assert_eq!(f(Salt::SilicaAm), "O2 Si1");
    // their water as the book takes it (the silicic acid's two waters included)
    assert_eq!((Salt::Trona.water(), Salt::SepioliteD.water(), Salt::SilicaAm.water(), Salt::Natron.water()), (2, 11, 0, 10));
    assert_eq!((Salt::Nahcolite.protons(), Salt::Trona.protons(), Salt::SepioliteD.protons(), Salt::Natron.protons()), (1, 1, -8, 0));
    // silicic acid is a weak acid: m(H3SiO4-) / m(H4SiO4) = K gamma(H4SiO4) / (gamma(H3SiO4-) a(H+)), at pH 9.82 half is ionised
    let (b, w) = dilute_water(5.0, 0.0, 0.0, 0.0, 0.0, 0.0, 2.0, 1.0e6);
    let sp = speciation(&b, w);
    let ratio = sp.m[Sp::H3SiO4 as usize] / sp.m[Sp::H4SiO4 as usize];
    let want = aq_k().si1 * (sp.ln_gamma[Sp::H4SiO4 as usize] - sp.ln_gamma[Sp::H3SiO4 as usize]).exp() / exp(sp.ln_a_h);
    assert!((ratio / want - 1.0).abs() < 1e-9, "{ratio} against {want}");
    assert!(sp.charge_residual().abs() < 1e-12);
    // no silica, no change to a marine brine: its silica species are zero
    let sw = speciation(&reference_brine(35.0, W), W);
    assert_eq!((sw.m[Sp::H3SiO4 as usize], sw.m[Sp::H4SiO4 as usize]), (0.0, 0.0));
}

/// Each new salt, laid one mole at a time out of a brine that holds its ions, moves exactly its own formula out of the
/// book (its elements, its crystal water out of the water, its H+ out of the brine's hydrogen).
#[test]
fn every_soda_salt_closes_the_book_against_its_own_formula() {
    for &salt in &[
        Salt::Nahcolite, Salt::Natron, Salt::Trona, Salt::Burkeite, Salt::Gaylussite, Salt::Pirssonite, Salt::Magnesite, Salt::Nesquehonite,
        Salt::SepioliteD, Salt::Sepiolite, Salt::SilicaAm, Salt::Quartz,
    ] {
        let mut b = [0i64; N_EL];
        for e in [El::Na, El::K, El::Mg, El::Ca, El::Cl, El::S, El::C, El::Si] {
            b[e as usize] = 1000;
        }
        dress(&mut b);
        let w0 = 1_000_000i64;
        let before = book(&b, w0, &[], 0);
        let (mut b1, mut w1) = (b, w0);
        apply(&mut b1, &mut w1, salt, 7);
        let after = book(&b1, w1, &[(salt, 7)], 0);
        assert_eq!(before, after, "{}: the book", salt.name());
        // and the brine still follows the convention: what the salt took of the components is all that moved
        let mut d = b1;
        dress(&mut d);
        assert_eq!(d, b1, "{}: O and H follow the components after the salt", salt.name());
    }
}

/// ANOXIC v3 diagnostic (ignored; prints): reference seawater through Pitzer's own carbonate system against the Guide's. The
/// Pitzer brine is the Reference Composition's six major ions and DIC 2.0 mmol/kg (per kg of water), its strong-ion charge excess set
/// to each of: the sea vector's (Reference-Composition TA 2.3 + the minor ions brine.rs leaves out), TA 2.3, and the Guide's
/// carbonate alkalinity at TA 2.3 (TA less borate, OH and the rest). Prints the activity pH, the free H+ against the Guide's, the
/// total-scale pH Pitzer's free H+ gives through the Guide's KS, and the carbonate species and their activity coefficients.
#[test]
#[ignore]
fn anoxic3_pitzer_seawater_ph_diagnostic() {
    let s = 35.0;
    let t_k = 298.15;
    let n = sea::composition(s);
    let kgw = 1.0 - 35.16504e-3; // kg water per kg solution (S_R g/kg)
    let x = |j: sea::Sol| n[j as usize] / kgw;
    let (dic, ta) = (2.0e-3, 2.3e-3);
    let g = sea::speciate(dic, ta, t_k, s).unwrap();
    let ca_guide = g.hco3 + 2.0 * g.co3;
    let minor = 2.0 * x(sea::Sol::Sr) - x(sea::Sol::Br) - x(sea::Sol::F);
    println!(
        "Guide: pH_T {:.4} h_free {:.4e} (pH_F {:.4}) HCO3 {:.4e} CO3 {:.4e} CO2 {:.4e} BOH4 {:.4e} OH {:.3e} CA {:.4e} (per kg soln); minor charge (2Sr-Br-F) {:.4e} mol/kg w",
        g.ph, g.h_free, -log10(g.h_free), g.hco3, g.co3, g.co2, g.boh4, g.oh, ca_guide, minor
    );
    for (label, excess) in [("sea vector (TA 2.3 + minor ions)", ta / kgw - minor), ("TA 2.3", ta / kgw), ("Guide's carbonate alkalinity", ca_guide / kgw)] {
        let strong = x(sea::Sol::Na) + x(sea::Sol::K) + 2.0 * x(sea::Sol::Mg) + 2.0 * x(sea::Sol::Ca) - x(sea::Sol::Cl) - 2.0 * x(sea::Sol::SO4);
        let na = x(sea::Sol::Na) + excess - strong;
        let b = Bulk { n: [na, x(sea::Sol::K), x(sea::Sol::Mg), x(sea::Sol::Ca), x(sea::Sol::Cl), x(sea::Sol::SO4), dic / kgw, 0.0], water: MOL_PER_KG, minor_eq: 0.0, boron: 0.0 };
        let sp = speciate(&b);
        let m = |q: Sp| sp.m[q as usize];
        let gm = |q: Sp| sp.gamma(q);
        let h_free = exp(sp.ln_a_h) / gm(Sp::H);
        let st = x(sea::Sol::SO4);
        let ks = sea::constants(t_k, s).ks;
        let ph_t = -log10(h_free * (1.0 + st / ks) * kgw);
        let c_tot = m(Sp::HCO3) + m(Sp::CO3) + m(Sp::CO2) + m(Sp::MgCO3);
        println!(
            "Pitzer [{label}] excess {:.4e}: pH(act) {:.4} free H {:.4e} (pH_F {:.4}) -> pH_T {:.4}; HCO3 {:.4e} g {:.4}; CO3 free {:.4e} g {:.4}; MgCO3 {:.4e}; CO2 {:.4e} g {:.4}; gT(CO3) {:.4}, gT(HCO3) {:.4}; g(H) {:.4} g(Mg) {:.4} g(Ca) {:.4} g(Na) {:.4}; I {:.4}; C {:.4e}",
            excess, sp.ph(), h_free, -log10(h_free), ph_t, m(Sp::HCO3), gm(Sp::HCO3), m(Sp::CO3), gm(Sp::CO3), m(Sp::MgCO3), m(Sp::CO2), gm(Sp::CO2),
            gm(Sp::CO3) * m(Sp::CO3) / (m(Sp::CO3) + m(Sp::MgCO3)), gm(Sp::HCO3), gm(Sp::H), gm(Sp::Mg), gm(Sp::Ca), gm(Sp::Na), sp.ionic, c_tot
        );
    }
}

/// ANOXIC v3: THE SEA'S ONE CHEMISTRY. The realm's sea vector (`deposit::seawater_vector`: its Na set so the strong ions with the
/// Reference Composition's minor ions make the total alkalinity) read by `speciate_sea` (the minor ions' charge and the borate,
/// `Bulk::from_sea`) gives the Dickson Guide's carbonate system: at 25 C the total-scale pH from Pitzer's free H+ (through the Guide's
/// KS) within 0.03 of the Guide's for reference seawater (measured 8.070 vs 8.046), 0.05 for a sea of DIC 10 / TA 10 (7.428 vs 7.385)
/// and at 2 C (8.359 vs 8.408: the interaction parameters stay at 25 C, and the database's borate constants carry no enthalpy), 0.03
/// at 15 C (8.193 vs 8.199); and the vector's total alkalinity back to 1 %.
/// Read as before (`speciation`: the strong-ion excess all carbonate alkalinity) reference seawater stands at pH 9.2.
#[test]
fn the_seas_vector_speciates_to_the_guides_carbonate_system() {
    let s = 35.0;
    for (t_c, dic, ta, tol) in [(25.0, 2.0e-3, 2.3e-3, 0.03), (25.0, 10.0e-3, 10.0e-3, 0.05), (2.0, 2.0e-3, 2.3e-3, 0.06), (15.0, 2.0e-3, 2.3e-3, 0.03)] {
        let t_k = 273.15 + t_c;
        let v = crate::world::chem::deposit::seawater_vector(1.0e9, s, dic, ta);
        let water = v[El::H as usize] / 2;
        let g = sea::speciate(dic, ta, t_k, s).unwrap();
        let sp = speciate_sea(&v, water, t_k, None);
        let old = speciation(&v, water);
        let kgw = water as f64 / MOL_PER_KG;
        let kg_soln = 1.0e9; // the vector is 1e9 kg of solution (whole moles: a kg would round each ion by a fifth of the alkalinity)
        let st = sea::composition(s)[sea::Sol::SO4 as usize];
        let ks = sea::constants(t_k, s).ks;
        let h_free = exp(sp.ln_a_h) / sp.gamma(Sp::H); // mol/kg water
        let ph_t = -log10(h_free * kgw / kg_soln * (1.0 + st / ks));
        let ta_back = total_alkalinity(&sp) * kgw / kg_soln;
        let co3_t = (sp.m[Sp::CO3 as usize] + sp.m[Sp::MgCO3 as usize]) * kgw;
        println!(
            "{t_c} C DIC {:.1} TA {:.1}: Guide pH_T {:.4} CO3 {:.4e}; Pitzer (sea) pH_T {:.4} pH(act) {:.4} CO3+MgCO3 {:.4e} TA back {:.4e} B(OH)4 {:.3e} (Guide {:.3e}) gamma Fe {:.4} Mg {:.4}; as before (`speciation`) pH(act) {:.4}",
            dic * 1e3, ta * 1e3, g.ph, g.co3, ph_t, sp.ph(), co3_t, ta_back, sp.m[Sp::BOH4 as usize] * kgw, g.boh4, sp.gamma(Sp::Fe), sp.gamma(Sp::Mg), old.ph()
        );
        assert!((ph_t - g.ph).abs() < tol, "{t_c} C: Pitzer pH_T {ph_t} vs the Guide's {}", g.ph);
        assert!((ta_back / ta - 1.0).abs() < 0.01, "alkalinity back {ta_back} vs {ta}");
        assert!(sp.charge_residual().abs() < 1e-12, "charge {}", sp.charge_residual());
        if t_c == 25.0 && dic == 2.0e-3 {
            assert!(old.ph() > 9.0, "the old reading: {}", old.ph());
        }
    }
    // a brine of the book (no minor ions, no boron) is read exactly as before
    let b = reference_brine(35.0, W);
    let a = speciation(&b, W);
    let c = speciate_gas_h(&Bulk::from_brine(&b, W), &[0.0; N_SP], None, None);
    assert_eq!(a.ln_a_h.to_bits(), c.ln_a_h.to_bits());
    assert_eq!((a.m[Sp::BOH4 as usize], a.m[Sp::BOH3 as usize], a.m[Sp::Fe as usize], a.minor), (0.0, 0.0, 0.0, 0.0));
}
