use super::*;
use crate::world::chem::deposit::{seawater_vector, VENT_MIN_K};
use crate::world::chem::layer::Glass;
use crate::world::chem::oxide::Ox;
use crate::world::chem::phase::{charge_balance, density, formula};
use crate::world::chem::quench::{quench, Contact};
use std::sync::OnceLock;

// Sources: source notes: hydrothermal.md (Von Damm 1990, Tivey 2007),
// vms.md (USGS SIR 2010-5070-C, read from raw-R/SIR10-5070-C.pdf; Tivey 2007),
// raw-J/phreeqc3_master_llnl.dat. Each benchmark names the statement it holds
// the code to, prints what the model gives, and asserts only what that
// statement says.

const T_SEA: f64 = 275.15; // 2 C: Tivey 2007 Table 1, seawater T
const T_VENT: f64 = 273.15 + 350.0; // 21 N EPR black smokers: 350-355 C (Von Damm Table 2a)

fn at(e: El) -> usize {
    e as usize
}

fn rel(a: f64, b: f64, tol: f64) -> bool {
    (a - b).abs() <= tol * b.abs()
}

fn sea_vector(kg: f64) -> [i64; N_EL] {
    seawater_vector(kg, 35.0, 2000.0e-6, 2300.0e-6)
}

fn sea_pool(kg: f64) -> Pool {
    Pool::seawater(sea_vector(kg)).unwrap()
}

fn cl_of(p: &Pool) -> f64 {
    p.el[at(El::Cl)] as f64 / p.kg()
}

/// The sum of the main book of two pools and a deposit.
fn book(a: &Pool, b: &Pool, d: Option<&Deposit>) -> [i128; N_EL] {
    let mut t = [0i128; N_EL];
    for i in 0..N_EL {
        t[i] = a.el[i] as i128 + b.el[i] as i128;
    }
    if let Some(d) = d {
        let e = d.elements().unwrap();
        for i in 0..N_EL {
            t[i] += e[i] as i128;
        }
    }
    t
}

struct Run {
    fluid0: Pool,
    sea0: Pool,
    fluid: Pool,
    sea: Pool,
    dep: Deposit,
    ratios: Vec<f64>,
}

/// The baseline run, once: 1e6 kg of the 21 N end-member (24 mol of Cu, 91 of
/// Zn, 1500 of Fe) mixed with up to 40 kg of seawater per kg along the default
/// path, from 350 C to 11 C.
fn run() -> &'static Run {
    static R: OnceLock<Run> = OnceLock::new();
    R.get_or_init(|| {
        let sea0 = sea_pool(1.0e8);
        let fluid0 = end_member_fluid(1.0e6, cl_of(&sea0)).unwrap();
        let (mut fluid, mut sea) = (fluid0, sea0);
        let ratios = default_ratios();
        let dep = vent_mixing(&mut fluid, &mut sea, &ratios, T_VENT, T_SEA).unwrap();
        Run { fluid0, sea0, fluid, sea, dep, ratios }
    })
}

// ---- the phase and the minerals ---------------------------------------------

#[test]
fn pyrrhotite_is_llnls_monosulphide_with_troilites_volume() {
    // llnl.dat 15075: FeS + H+ = Fe+2 + HS-.
    assert_eq!(formula(Phase::Pyrrhotite), &[(El::S, 1), (El::Fe, 1)]);
    assert_eq!(charge_balance(Phase::Pyrrhotite), 0);
    // R&H Table 2 troilite FeS: formula weight 87.913, V 18.20 cm3/mol
    // (robie-hemingway.txt line 844); CIAAW 2024 weights give 87.905.
    assert!(rel(molar_mass(Phase::Pyrrhotite), 87.913, 2.0e-4));
    assert_eq!(molar_volume(Phase::Pyrrhotite), Some(18.20));
    let d = density(Phase::Pyrrhotite).unwrap();
    println!("pyrrhotite (FeS): {:.3} g/mol, 18.20 cm3/mol, {d:.3} g/cm3", molar_mass(Phase::Pyrrhotite));
    assert!((4.7..4.95).contains(&d));
}

/// (book elements, Cu, Zn, charge) of an ion or mineral of the precipitation
/// reactions; H2 stands for the reducing equivalents the chalcopyrite reaction
/// gives back to the water.
fn species_counts(name: &str) -> ([i64; N_EL], i64, i64, i64) {
    let mut el = [0i64; N_EL];
    let (mut cu, mut zn, mut q) = (0, 0, 0);
    let mut add = |e: El, n: i64| el[e as usize] += n;
    match name {
        "Ca++" => {
            add(El::Ca, 1);
            q = 2;
        }
        "SO4--" => {
            add(El::S, 1);
            add(El::O, 4);
            q = -2;
        }
        "Fe++" => {
            add(El::Fe, 1);
            q = 2;
        }
        "Zn++" => {
            zn = 1;
            q = 2;
        }
        "Cu+" => {
            cu = 1;
            q = 1;
        }
        "HS-" => {
            add(El::H, 1);
            add(El::S, 1);
            q = -1;
        }
        "H+" => {
            add(El::H, 1);
            q = 1;
        }
        "H2" => add(El::H, 2),
        "anhydrite" | "pyrrhotite" | "sphalerite" | "chalcopyrite" => {
            let m = PRECIPS.iter().find(|m| m.name() == name).unwrap();
            for &(e, n) in m.book_formula() {
                add(e, n as i64);
            }
            cu = m.trace().0 as i64;
            zn = m.trace().1 as i64;
        }
        _ => panic!("{name}"),
    }
    (el, cu, zn, q)
}

#[test]
fn every_precipitation_reaction_balances_in_the_book_the_ledger_and_charge() {
    // Ca++ + SO4-- = anhydrite; Fe++ + HS- = pyrrhotite + H+; Zn++ + HS- =
    // sphalerite + H+; and chalcopyrite, written from the file's CuFeS2 + 2 H+
    // = Cu++ + Fe++ + 2 HS- and Cu++ + 0.5 H2O = Cu+ + H+ + 0.25 O2, which
    // add to CuFeS2 + H+ + 0.5 H2O = Cu+ + Fe++ + 2 HS- + 0.25 O2; with the
    // oxygen taken as water by 0.5 H2 (H2 + 0.5 O2 = H2O) that is, run
    // backwards, 2 Cu+ + 2 Fe++ + 4 HS- = 2 CuFeS2 + 2 H+ + H2.
    let rxns: [(&str, &[(&str, i64)]); 4] = [
        ("anhydrite", &[("Ca++", -1), ("SO4--", -1), ("anhydrite", 1)]),
        ("pyrrhotite", &[("Fe++", -1), ("HS-", -1), ("pyrrhotite", 1), ("H+", 1)]),
        ("sphalerite", &[("Zn++", -1), ("HS-", -1), ("sphalerite", 1), ("H+", 1)]),
        ("chalcopyrite", &[("Cu+", -2), ("Fe++", -2), ("HS-", -4), ("chalcopyrite", 2), ("H+", 2), ("H2", 1)]),
    ];
    for (nm, terms) in rxns {
        let mut el = [0i64; N_EL];
        let (mut cu, mut zn, mut q) = (0, 0, 0);
        for &(sp, c) in terms {
            let (e, a, b, z) = species_counts(sp);
            for i in 0..N_EL {
                el[i] += c * e[i];
            }
            cu += c * a;
            zn += c * b;
            q += c * z;
        }
        assert_eq!(el, [0i64; N_EL], "{nm}: book");
        assert_eq!((cu, zn, q), (0, 0, 0), "{nm}: ledger and charge");
    }
    // The pyrrhotite entries in reaction.rs are the same reaction, forwards
    // and backwards.
    for nm in ["pyrrhotite: congruent dissolution", "pyrrhotite: precipitation from ferrous iron and hydrosulphide"] {
        let r = by_name(nm).unwrap();
        let (el, q) = crate::world::chem::reaction::balance(r);
        assert_eq!((el, q), ([0i64; N_EL], 0), "{nm}");
    }
}

#[test]
fn the_minerals_have_the_robie_hemingway_weights_and_volumes() {
    // R&H Table 2: chalcopyrite 183.525 g/mol, 43.92 cm3 (line 822);
    // sphalerite 97.456, 23.83 (line 938); CIAAW 2024 weights differ in the
    // fourth figure.
    assert!(rel(Precip::Chalcopyrite.molar_mass(), 183.525, 2.0e-4));
    assert!(rel(Precip::Sphalerite.molar_mass(), 97.456, 2.0e-4));
    assert!(rel(Precip::Anhydrite.molar_mass(), 136.142, 2.0e-4));
    for m in PRECIPS {
        println!(
            "{:13} {:8.3} g/mol {:6.2} cm3/mol {:5.3} g/cm3",
            m.name(),
            m.molar_mass(),
            m.molar_volume(),
            m.molar_mass() / m.molar_volume()
        );
    }
    // Each mineral's book formula and trace share make its whole formula.
    assert_eq!(Precip::Chalcopyrite.trace(), (1, 0));
    assert_eq!(Precip::Sphalerite.trace(), (0, 1));
    assert_eq!(Precip::Pyrrhotite.trace(), (0, 0));
}

// ---- LLNL --------------------------------------------------------------------

#[test]
fn the_llnl_expressions_give_back_their_printed_log_k_at_25_c_within_the_files_fit() {
    // weather.rs found the file's analytic expressions differ from the printed
    // log_k by up to about 0.1; here the worst is printed.
    let all: [(&str, Llnl); 27] = [
        ("anhydrite", L_ANHYDRITE),
        ("pyrrhotite", L_PYRRHOTITE),
        ("pyrite", L_PYRITE),
        ("chalcopyrite", L_CHALCOPYRITE),
        ("sphalerite", L_SPHALERITE),
        ("Cu+2/Cu+", L_CU_REDOX),
        ("HS-", L_HS_REDOX),
        ("OH-", L_OH),
        ("H2S", L_H2S),
        ("HSO4-", L_HSO4),
        ("NaCl", L_NACL),
        ("KCl", L_KCL),
        ("NaSO4-", L_NASO4),
        ("CaSO4", L_CASO4),
        ("MgSO4", L_MGSO4),
        ("CaCl+", L_CACL),
        ("CaCl2", L_CACL2),
        ("MgCl+", L_MGCL),
        ("FeCl+", L_FECL),
        ("FeCl2", L_FECL2),
        ("MnCl+", L_MNCL),
        ("ZnCl+", L_ZNCL),
        ("ZnCl2", L_ZNCL2),
        ("ZnCl3-", L_ZNCL3),
        ("ZnCl4--", L_ZNCL4),
        ("CuCl2-", L_CUCL2),
        ("CO2", L_CO2),
    ];
    let mut worst: f64 = 0.0;
    for (nm, r) in all {
        let d = r.log_k(298.15) - r.log_k;
        worst = worst.max(d.abs());
        assert!(d.abs() <= 0.1, "{nm}: {d}");
        // Held at the end of the fit above 300 C and at 0 C below.
        assert_eq!(r.log_k(900.0), r.log_k(T_FIT_MAX_K), "{nm}");
        assert_eq!(r.log_k(200.0), r.log_k(T_FIT_MIN_K), "{nm}");
    }
    println!("worst analytic-vs-printed log K at 25 C over {} entries: {worst:.4}", all.len());
    // The Cu(I) chlorides have no temperature dependence in the file.
    assert!(L_CUCL2.an.is_none() && L_CUCL3.an.is_none());
    assert_eq!(L_CUCL2.log_k(350.0), L_CUCL2.log_k(500.0));
}

// ---- speciation --------------------------------------------------------------

#[test]
fn the_pools_read_their_measured_ph_at_25_c() {
    let sea = sea_pool(1.0e8);
    let sp = sea.speciate(298.15).unwrap();
    println!("seawater at 25 C: pH {:.3}, I {:.3}, free SO4 {:.4} of {:.4} mol/kg", sp.ph, sp.ionic, sp.free[SO4], sea.totals()[SO4]);
    assert!((sp.ph - PH25_SEAWATER).abs() < 1.0e-6);
    let fl = end_member_fluid(1.0e6, cl_of(&sea)).unwrap();
    let sp = fl.speciate(298.15).unwrap();
    println!("end-member at 25 C: pH {:.3}, I {:.3}", sp.ph, sp.ionic);
    assert!((sp.ph - end_member_ph25()).abs() < 1.0e-6);
    // The unmeasured charge of the fluid is a few mmol/kg of anion, as the
    // table's pH, Br (0.8-0.9 mmol/kg, Table 2b) and sulphate leave.
    let u = fl.charge_mol / fl.kg();
    println!("unmeasured charge: fluid {u:.3e}, sea {:.3e} mol/kg", sea.charge_mol / sea.kg());
    assert!(u < 0.0 && u > -5.0e-3);
}

#[test]
fn speciation_conserves_every_total_and_balances_charge() {
    let sea = sea_pool(1.0e8);
    let fl = end_member_fluid(1.0e6, cl_of(&sea)).unwrap();
    for (nm, p) in [("fluid", fl), ("seawater", sea)] {
        for t in [275.15, 373.15, 473.15, 573.15] {
            let tot = p.totals();
            let u = p.charge_mol / p.kg();
            let sp = speciate(t, &tot, u, None, None).unwrap();
            // Each master's free amount plus what the species hold.
            let mut have = sp.free;
            for (i, s) in SPECIES.iter().enumerate() {
                have[s.m1] += s.n1 as f64 * sp.cx[i];
                if s.n2 != 0 {
                    have[s.m2] += s.n2 as f64 * sp.cx[i];
                }
            }
            for m in 0..N_M {
                if tot[m] > 0.0 {
                    assert!(rel(have[m], tot[m], 1.0e-9), "{nm} {t} K master {m}: {} vs {}", have[m], tot[m]);
                }
            }
            // Charge: everything but H+ sums to minus the H+ molality, which
            // is positive and smaller than the ionic strength.
            let mut q = u;
            for m in 0..N_M {
                q += Z_M[m] * sp.free[m];
            }
            for (i, s) in SPECIES.iter().enumerate() {
                q += s.z * sp.cx[i];
            }
            let mh = -q;
            assert!(mh > 0.0 && mh < sp.ionic, "{nm} {t} K: H+ {mh}");
            assert!(sp.ph > 0.5 && sp.ph < 13.0 && sp.ionic > 0.0);
        }
    }
}

// ---- the benchmarks ------------------------------------------------------------

#[test]
fn heated_seawater_saturates_anhydrite_at_about_150_c_and_loses_a_third_of_its_sulphate() {
    // Tivey 2007 p. 54: "Anhydrite (CaSO4) has retrograde solubility and
    // precipitates from seawater at temperatures in excess of ~150C (Bischoff
    // and Seyfried, 1978). Its precipitation removes all of the Ca from
    // seawater and about one-third of seawater sulfate."
    let sea = sea_pool(2.0e8);
    let on = seawater_anhydrite_onset_k(&sea).unwrap().unwrap() - 273.15;
    println!("seawater saturates anhydrite at {on:.1} C (Tivey: in excess of ~150 C)");
    assert!((on - 150.0).abs() <= 10.0, "{on}");
    for t_c in [150.0, 200.0, 250.0, 300.0] {
        let mut s = sea;
        let mut layer = Layer::new(Origin::Precipitated, 0);
        let (ca0, s0) = (s.el[at(El::Ca)] as f64, s.el[at(El::S)] as f64);
        let n = heat_seawater(&mut s, &mut layer, 273.15 + t_c).unwrap();
        println!(
            "seawater heated to {t_c:.0} C: Ca removed {:.3}, sulphate removed {:.3} (the source: all, about one-third)",
            n as f64 / ca0,
            n as f64 / s0
        );
    }
    // At the top of the fit (300 C): about one third of the sulphate. The Ca
    // is not "all" in this model: LLNL's anhydrite at 300 C leaves 13% of it
    // (the source's statement is for the hotter fluid; the fit stops at 300 C).
    let mut s = sea;
    let mut layer = Layer::new(Origin::Precipitated, 0);
    let s0 = s.el[at(El::S)] as f64;
    let n = heat_seawater(&mut s, &mut layer, T_FIT_MAX_K).unwrap();
    let frac = n as f64 / s0;
    assert!((0.29..=0.37).contains(&frac), "{frac}");
    // The whole closed pool keeps its book: the anhydrite is the loss.
    assert_eq!(s.el[at(El::Ca)] + n, sea.el[at(El::Ca)]);
    assert_eq!(s.el[at(El::S)] + n, sea.el[at(El::S)]);
}

#[test]
fn the_end_member_sits_near_saturation_in_the_sulphides_it_vents() {
    // Von Damm Table 2 gives the measured fluids; the model's saturation of
    // each at its own temperature, with its own Cu, is printed. No source
    // states these saturation indices, so nothing here is asserted beyond that
    // they are finite and the iron sulphide (the one whose Fe and H2S the
    // table gives) is within 1.5 log units of saturation: a sanity check on
    // the model, not a benchmark.
    let temps = [273.15 + 273.0, 273.15 + 350.0, 273.15 + 355.0, 273.15 + 351.0];
    let cu_umol = [0.02, 35.0, 9.7, 44.0]; // NGS: "< 0.02", the bound
    for (i, v) in EPR_21N.iter().enumerate() {
        let mut t = [0.0; N_M];
        t[NA] = v.na * 1e-3;
        t[K] = v.k * 1e-3;
        t[CA] = v.ca * 1e-3;
        t[CL] = v.cl * 1e-3;
        t[HS] = v.h2s * 1e-3;
        t[FE] = v.fe * 1e-6;
        t[MN] = v.mn * 1e-6;
        t[CU] = cu_umol[i] * 1e-6;
        t[ZN] = EPR_21N_CU_ZN_UMOL[i].1 * 1e-6;
        t[HCO3] = EPR_21N_CO2_MMOL * 1e-3;
        let q = charge_at_ph(298.15, &t, EPR_21N_PH25[i]).unwrap();
        let sp = speciate(temps[i], &t, -q, None, None).unwrap();
        let si = saturation(&sp);
        println!(
            "{} at {:.0} C, Cu {:5.2} Zn {:3.0} Fe {:4.0} umol/kg: pH(T) {:.2} SI pyrrhotite {:5.2} sphalerite {:5.2} chalcopyrite {:5.2}",
            v.name,
            temps[i] - 273.15,
            cu_umol[i],
            EPR_21N_CU_ZN_UMOL[i].1,
            v.fe,
            sp.ph,
            si[1],
            si[2],
            si[3]
        );
        assert!(si.iter().all(|x| x.is_finite()));
        assert!(si[Precip::Pyrrhotite as usize].abs() < 1.5);
    }
}

#[test]
fn the_mixing_line_books_the_water_the_deposit_and_the_trace_ledger_exactly() {
    let r = run();
    // The main book: fluid + sea + deposit before and after, every element.
    assert_eq!(book(&r.fluid0, &r.sea0, None), book(&r.fluid, &r.sea, Some(&r.dep)));
    // The Cu and Zn ledger: only the fluid holds them, and the deposit's are
    // its chalcopyrite and sphalerite.
    assert_eq!(r.fluid0.cu, r.fluid.cu + r.dep.cu());
    assert_eq!(r.fluid0.zn, r.fluid.zn + r.dep.zn());
    assert_eq!((r.sea0.cu, r.sea0.zn, r.sea.cu, r.sea.zn), (0, 0, 0, 0));
    // Sulphur: the sulphide is spent by the sulphides, the sulphate by the
    // anhydrite, and nothing else.
    let sulphide_used = r.dep.mol(Precip::Pyrrhotite) + r.dep.mol(Precip::Sphalerite) + 2 * r.dep.mol(Precip::Chalcopyrite);
    assert_eq!(r.fluid0.s_sulfide + r.sea0.s_sulfide, r.fluid.s_sulfide + r.sea.s_sulfide + sulphide_used);
    let sulphate = |p: &Pool| p.el[at(El::S)] - p.s_sulfide;
    assert_eq!(sulphate(&r.fluid0) + sulphate(&r.sea0), sulphate(&r.fluid) + sulphate(&r.sea) + r.dep.mol(Precip::Anhydrite));
    // The unmeasured charge only moves.
    let q0 = r.fluid0.charge_mol + r.sea0.charge_mol;
    let q1 = r.fluid.charge_mol + r.sea.charge_mol;
    assert!((q0 - q1).abs() <= 1.0e-9 * q0.abs(), "{q0} {q1}");
    // Nothing is negative; the layer is valid.
    assert!(r.fluid.el.iter().chain(r.sea.el.iter()).all(|&n| n >= 0));
    assert!(r.fluid.cu >= 0 && r.fluid.zn >= 0 && r.fluid.s_sulfide >= 0 && r.fluid.s_sulfide <= r.fluid.el[at(El::S)]);
    r.dep.layer.check().unwrap();
    // The seawater drawn is the last ratio of the fluid's mass.
    let kg_drawn = (r.sea0.kg() - r.sea.kg()) / r.fluid0.kg();
    println!("seawater drawn: {kg_drawn:.3} kg per kg of fluid (last ratio {:.3})", r.ratios.last().unwrap());
    assert!(rel(kg_drawn, *r.ratios.last().unwrap(), 1.0e-5));
}

#[test]
fn each_step_is_at_the_mass_weighted_temperature_and_nothing_is_left_supersaturated_by_a_mole() {
    let r = run();
    assert_eq!(r.dep.zones.len(), r.ratios.len());
    assert_eq!(r.dep.zones[0].ratio, 0.0);
    for z in &r.dep.zones {
        assert!(rel(z.t_k, (T_VENT + z.ratio * T_SEA) / (1.0 + z.ratio), 1.0e-12));
    }
    assert!(r.dep.zones.windows(2).all(|w| w[0].t_k > w[1].t_k && w[0].ratio < w[1].ratio));
    // After each step the iron sulphide and anhydrite are never above the
    // saturation that the one whole mole the step could not lay down leaves:
    // with at least 20 mol of the iron left (Fe 1500, 19 at the end) one mole
    // is 5% of it, 0.021 log units.
    for z in &r.dep.zones {
        assert!(z.si[Precip::Anhydrite as usize] < 0.03, "r {}: {:?}", z.ratio, z.si);
        assert!(z.si[Precip::Pyrrhotite as usize] < 0.03, "r {}: {:?}", z.ratio, z.si);
    }
    // The vent fluid itself, before any seawater, is nowhere supersaturated.
    assert_eq!(r.dep.zones[0].mol, [0, 0, 0, 0]);
}

#[test]
fn zoning_against_the_chimney_sections_of_haymon_and_koski() {
    // USGS SIR 2010-5070-C Figure 8-3 caption (p. 142): "Each chimney has an
    // inner wall dominated by copper-iron sulfides, a middle wall containing
    // abundant zinc sulfides, and an outer rind dominated by iron sulfides."
    // Tivey 2007 p. 57: "Chalcopyrite (CuFeS2) is deposited against the
    // inner wall". Tivey's Fig. 5b (p. 60), an EPR spire: an inner zone of
    // pyrrhotite, wurtzite and cubanite, a mid-layer of wurtzite, pyrite and
    // chalcopyrite, an outer layer of marcasite. Falling mixture temperature runs from the inner wall (hot
    // fluid) outwards (cold seawater).
    let r = run();
    let d = &r.dep;
    println!("{:13} {:>8} {:>8} {:>8} {:>8}", "mineral", "mol", "onset C", "mean C", "last C");
    for m in PRECIPS {
        let c = |t: Option<f64>| t.map_or("-".to_string(), |t| format!("{:.0}", t - 273.15));
        println!("{:13} {:8} {:>8} {:>8} {:>8}", m.name(), d.mol(m), c(d.onset_t_k(m)), c(d.mean_t_k(m)), c(d.last_t_k(m)));
    }
    let mean = |m| d.mean_t_k(m).unwrap();
    let last = |m| d.last_t_k(m).unwrap();
    // Copper-iron sulphide hottest, then zinc, then iron.
    assert!(mean(Precip::Chalcopyrite) > mean(Precip::Sphalerite));
    assert!(mean(Precip::Sphalerite) > mean(Precip::Pyrrhotite));
    assert!(last(Precip::Chalcopyrite) > last(Precip::Sphalerite));
    assert!(last(Precip::Sphalerite) > last(Precip::Pyrrhotite));
    // The iron sulphide runs to the coldest water: the outer rind.
    assert!(last(Precip::Pyrrhotite) - 273.15 < 100.0);
    // SIR p. 139 (Fig. 8-1A, p. 140): "At temperatures up to about 250 C,
    // barite, anhydrite, silica, sphalerite, and marcasite are precipitated";
    // "When temperature increases to about 350 C, these minerals are replaced
    // by pyrite, wurtzite, chalcopyrite, pyrrhotite, and isocubanite".
    // Sphalerite's whole range is under 250 C here and chalcopyrite starts
    // above 300 C.
    assert!(d.onset_t_k(Precip::Sphalerite).unwrap() - 273.15 <= 250.0);
    assert!(d.onset_t_k(Precip::Chalcopyrite).unwrap() - 273.15 > 300.0);
    // Per-step profile, mol per 1e6 kg of fluid.
    println!("{:>8} {:>7} {:>5} {:>27} {:>6} {:>6} {:>6} {:>6}", "ratio", "T C", "pH", "SI anh  po  sph  cp", "anh", "po", "sph", "cp");
    for z in d.zones.iter().step_by(3) {
        println!(
            "{:8.4} {:7.1} {:5.2} {:6.2} {:6.2} {:6.2} {:6.2} {:6} {:6} {:6} {:6}",
            z.ratio,
            z.t_k - 273.15,
            z.ph,
            z.si[0],
            z.si[1],
            z.si[2],
            z.si[3],
            z.mol[0],
            z.mol[1],
            z.mol[2],
            z.mol[3]
        );
    }
}

#[test]
fn metals_vented_and_metals_the_chimney_keeps() {
    // USGS SIR 2010-5070-C p. 211: "In the case of buoyant hydrothermal
    // plumes (as observed in modern black and white smoker systems), probably
    // >95 percent of the entrained metals are lost from the immediate site of
    // venting. In the case of stagnant hydrothermal fluids, probably >95
    // percent of the metals are retained at the site of fluid venting." Tivey
    // 2007 p. 57: "As long as the chimney conduit remains open, the majority
    // of vent fluid exits at the top into seawater and rises in a large plume
    // where abundant metals precipitate." And p. 211: "a high-temperature
    // suite forms involving the limited solubility of Cu ... a low-temperature
    // suite forms ... involving Zn".
    //
    // The chemistry answers how much of a parcel's metal is laid down at all
    // and where along the mixing line; how much of the vent's flow goes
    // through the chimney wall (and so has a matrix to be held in) is a flow
    // question it does not answer. So the source's number is printed beside
    // the model's, not asserted against it.
    let r = run();
    let d = &r.dep;
    let fe0 = r.fluid0.el[at(El::Fe)] as f64;
    let cu0 = r.fluid0.cu as f64;
    let zn0 = r.fluid0.zn as f64;
    let fe_used = (d.mol(Precip::Pyrrhotite) + d.mol(Precip::Chalcopyrite)) as f64;
    println!("vented per 1e6 kg fluid: Fe {fe0:.0} Cu {cu0:.0} Zn {zn0:.0} mol");
    println!(
        "laid down as sulphide along the whole line: Fe {:.1}%  Cu {:.1}%  Zn {:.1}%",
        100.0 * fe_used / fe0,
        100.0 * d.cu() as f64 / cu0,
        100.0 * d.zn() as f64 / zn0
    );
    let kept = |m: Precip| d.retained(m).unwrap();
    println!(
        "of it, formed above the heated-seawater anhydrite onset (held in the wall): pyrrhotite {:.1}%  sphalerite {:.1}%  chalcopyrite {:.1}%",
        100.0 * kept(Precip::Pyrrhotite),
        100.0 * kept(Precip::Sphalerite),
        100.0 * kept(Precip::Chalcopyrite)
    );
    let keep_cu = kept(Precip::Chalcopyrite) * d.cu() as f64 / cu0;
    println!(
        "Cu held in the matrix: {:.0}% of the parcel's; the source's >{:.0}% plume loss then means at most {:.1}% of a smoker's flow goes through the wall",
        100.0 * keep_cu,
        100.0 * PLUME_LOSS,
        100.0 * (1.0 - PLUME_LOSS) / keep_cu
    );
    // Source-supported: the high-temperature Cu suite is laid down before (and
    // held more than) the low-temperature Zn suite.
    assert!(kept(Precip::Chalcopyrite) >= kept(Precip::Sphalerite));
    assert!(d.onset_t_k(Precip::Chalcopyrite).unwrap() > d.onset_t_k(Precip::Sphalerite).unwrap());
    // And every metal the fluid vented is laid down as sulphide somewhere on
    // the line, bar what is under a whole mole (the black smoke of the
    // plume is that sulphide as particles).
    assert!(d.cu() as f64 >= 0.95 * cu0 && d.zn() as f64 >= 0.95 * zn0 && fe_used >= 0.95 * fe0);
}

#[test]
fn grade_against_the_vms_grades_the_source_quotes() {
    // USGS SIR 2010-5070-C p. 15: "Deposits are characterized by abundant Fe
    // sulfides (pyrite or pyrrhotite) and variable but subordinate amounts of
    // chalcopyrite and sphalerite". Quoted grades (pp. 208-209): TAG mound 2.7
    // Mt at 2 percent Cu; Kizilkaya 10 Mt 1% Cu, 1.5% Zn; Undu 6% Cu, 7% Zn;
    // Boliden 1.4% Cu; Tsuchihata 1.2% Cu. The grade of an ore is quoted on
    // the sulphide; the anhydrite of a vent dissolves from a seafloor deposit
    // once it cools, so the sulphide grade is the comparison.
    let d = &run().dep;
    let g = d.grade();
    let s = d.sulphide_grade();
    println!("whole precipitate (anhydrite matrix in): Cu {:.2}  Zn {:.2}  Fe {:.1}  S {:.1}  Ca {:.1} wt%", g.cu, g.zn, g.fe, g.s, g.ca);
    println!("sulphide fraction:                       Cu {:.2}  Zn {:.2}  Fe {:.1}  S {:.1} wt%", s.cu, s.zn, s.fe, s.s);
    println!("source: TAG 2% Cu; Kizilkaya 1% Cu 1.5% Zn; Undu 6% Cu 7% Zn; Boliden 1.4% Cu; Tsuchihata 1.2% Cu");
    println!(
        "deposit: {:.1} t, {:.1} m3 per 1e6 kg of fluid (anhydrite {:.0}% by volume)",
        d.mass_g() / 1.0e6,
        d.volume_cm3() / 1.0e6,
        100.0 * d.mol(Precip::Anhydrite) as f64 * Precip::Anhydrite.molar_volume() / d.volume_cm3()
    );
    // Fe sulphide abundant, chalcopyrite and sphalerite subordinate.
    assert!(d.mol(Precip::Pyrrhotite) > 5 * d.mol(Precip::Chalcopyrite));
    assert!(d.mol(Precip::Pyrrhotite) > 5 * d.mol(Precip::Sphalerite));
    assert!(s.fe > s.zn && s.fe > s.cu);
    // Inside the span of the quoted grades.
    assert!((1.0..=6.0).contains(&s.cu), "Cu {}", s.cu);
    assert!((1.5..=7.0).contains(&s.zn), "Zn {}", s.zn);
    // The wt% add up: Fe + Zn + Cu + S + Ca of the whole precipitate, with
    // the anhydrite's oxygen the remainder.
    let o = 4.0 * d.mol(Precip::Anhydrite) as f64 * aw::O / d.mass_g() * 100.0;
    assert!((g.cu + g.zn + g.fe + g.s + g.ca + o - 100.0).abs() < 1.0e-9);
}

// ---- the hook ------------------------------------------------------------------

const BASALT: [(Ox, f64); 10] = [
    (Ox::SiO2, 46.66),
    (Ox::TiO2, 2.61),
    (Ox::Al2O3, 16.32),
    (Ox::FeO, 12.33),
    (Ox::MnO, 0.21),
    (Ox::MgO, 5.79),
    (Ox::CaO, 9.59),
    (Ox::Na2O, 3.86),
    (Ox::K2O, 0.71),
    (Ox::P2O5, 0.37),
];

/// 1000 tonnes of the stand-in basalt (Prause et al. 2022, as deposit's
/// tests), a pillow-lava layer.
fn rock() -> Layer {
    let mut g = Glass::default();
    for &(ox, wt) in &BASALT {
        let (cat, oxy) = ox.cations_oxygens();
        let el = match ox {
            Ox::SiO2 => El::Si,
            Ox::TiO2 => El::Ti,
            Ox::Al2O3 => El::Al,
            Ox::FeO => El::Fe,
            Ox::MnO => El::Mn,
            Ox::MgO => El::Mg,
            Ox::CaO => El::Ca,
            Ox::Na2O => El::Na,
            Ox::K2O => El::K,
            Ox::P2O5 => El::P,
            _ => unreachable!(),
        };
        let cations = (1.0e9 * wt / 100.0 / ox.molar_mass() * cat as f64).round() as i64;
        g.el[at(el)] += cations;
        g.el[at(El::O)] += (cations * oxy as i64 + cat as i64 / 2) / cat as i64;
    }
    quench(&g, Contact::Effusive, 0)
}

fn whole(sea: &[i64; N_EL], rock: &Layer, dep: Option<&Deposit>) -> [i128; N_EL] {
    let mut t = [0i128; N_EL];
    let r = rock.elements().unwrap();
    for i in 0..N_EL {
        t[i] = sea[i] as i128 + r[i] as i128;
    }
    if let Some(d) = dep {
        let e = d.elements().unwrap();
        for i in 0..N_EL {
            t[i] += e[i] as i128;
        }
    }
    t
}

#[test]
fn the_island_hook_closes_the_sea_the_rock_the_deposit_and_the_ledger() {
    let mut sea = sea_vector(4.0e8);
    let mut rk = rock();
    let (sea0, rock0) = (sea, rk.clone());
    let before = whole(&sea, &rk, None);
    let ratios = ratio_path(0.01, 20.0, 16);
    let site = ore_from_vents(&mut sea, &mut rk, 2.0e5, T_VENT, T_SEA, &ratios).unwrap();
    assert!(site.exchange.hot);
    // sea + rock + deposit = sea + rock before, every element, exactly.
    assert_eq!(whole(&sea, &rk, Some(&site.deposit)), before);
    // The rock gave what the exchange says: its glass is what changed.
    assert_ne!(rk, rock0);
    // The ledger: what the fluid took from the rock is in the deposit or the
    // plume.
    assert_eq!(site.cu_from_rock, site.plume_cu + site.deposit.cu());
    assert_eq!(site.zn_from_rock, site.plume_zn + site.deposit.zn());
    println!(
        "hook: {:.0} t fluid -> Cu {} Zn {} mol from the rock; deposit anh {} po {} sph {} cp {}; plume Cu {} Zn {}; sea drawn {:.2e} kg",
        2.0e5 / 1000.0,
        site.cu_from_rock,
        site.zn_from_rock,
        site.deposit.mol(Precip::Anhydrite),
        site.deposit.mol(Precip::Pyrrhotite),
        site.deposit.mol(Precip::Sphalerite),
        site.deposit.mol(Precip::Chalcopyrite),
        site.plume_cu,
        site.plume_zn,
        site.sea_kg_used
    );
    assert!(site.deposit.mol(Precip::Anhydrite) > 0 && site.deposit.mol(Precip::Pyrrhotite) > 0);
    assert!(site.cu_from_rock > 0 && site.zn_from_rock > 0);
    // Whole moles in, whole moles out: the same call twice is the same.
    let mut sea2 = sea0;
    let mut rk2 = rock0.clone();
    let again = ore_from_vents(&mut sea2, &mut rk2, 2.0e5, T_VENT, T_SEA, &ratios).unwrap();
    assert_eq!((sea2, &rk2, &again), (sea, &rk, &site));
}

#[test]
fn a_cold_fluid_makes_no_ore_and_a_refusal_changes_nothing() {
    let mut sea = sea_vector(4.0e8);
    let mut rk = rock();
    let (sea0, rock0) = (sea, rk.clone());
    let ratios = ratio_path(0.01, 20.0, 6);
    // Below 150 C the exchange does nothing (deposit.rs), so there is no ore.
    let cold = ore_from_vents(&mut sea, &mut rk, 2.0e5, VENT_MIN_K - 1.0, T_SEA, &ratios).unwrap();
    assert!(!cold.exchange.hot);
    assert_eq!((cold.cu_from_rock, cold.zn_from_rock), (0, 0));
    assert!(cold.deposit.zones.is_empty() && cold.deposit.mol(Precip::Anhydrite) == 0);
    assert_eq!((sea, &rk), (sea0, &rock0));
    // Refusals: no mass, a ratio path that is not increasing or empty, more
    // seawater than the sea holds.
    for (kg, ratios) in [(0.0, ratios.clone()), (2.0e5, vec![0.5, 0.2]), (2.0e5, vec![0.0, 1.0e6]), (2.0e5, vec![])] {
        assert!(ore_from_vents(&mut sea, &mut rk, kg, T_VENT, T_SEA, &ratios).is_err());
        assert_eq!((sea, &rk), (sea0, &rock0));
    }
    // vent_mixing leaves both pools alone on a refusal too.
    let s = sea_pool(1.0e7);
    let f = end_member_fluid(1.0e5, cl_of(&s)).unwrap();
    let (mut f1, mut s1) = (f, s);
    assert_eq!(vent_mixing(&mut f1, &mut s1, &[0.0, 1.0e6], T_VENT, T_SEA), Err(OreError::ShortSea));
    assert_eq!(
        vent_mixing(&mut f1, &mut s1, &[1.0, 1.0], T_VENT, T_SEA).unwrap_err(),
        OreError::Input("the mixing ratios must be finite, not negative and strictly increasing")
    );
    assert_eq!(
        vent_mixing(&mut f1, &mut s1, &[0.0, 1.0], 0.0, T_SEA).unwrap_err(),
        OreError::Input("temperatures must be above zero kelvin")
    );
    assert_eq!((f1, s1), (f, s));
}

#[test]
fn the_ratio_path_is_zero_then_geometric() {
    let p = ratio_path(0.005, 40.0, 48);
    assert_eq!(p.len(), 49);
    assert_eq!(p[0], 0.0);
    assert!(rel(p[1], 0.005, 1e-12) && rel(p[48], 40.0, 1e-9));
    let f = p[2] / p[1];
    assert!(p[1..].windows(2).all(|w| rel(w[1] / w[0], f, 1e-9)));
    assert_eq!(default_ratios(), p);
}
