//! Tests of the live chemistry (`world::react`): every reaction keeps its books to the mole, each law gives its source's
//! numbers, the air's chemistry (not a rule) stops sulphide oxidation, the heat field conducts as the slab solution says,
//! the overlay keeps what it registers. The `#[ignore]`d `demo_*` tests run seed 22's own world and write
//! target/experiments/react/.

use super::book::m_h2o;
use super::hook::set_book;
use super::rx::{self, WaterView};
use super::*;
use crate::world::chem::layer::{Layer, Origin};
use crate::world::chem::phase::{formula, Phase};
use crate::world::chem::tube;
use crate::world::liquid::props::Melt;
use crate::world::liquid::Set;
use crate::world::makeup::{bake_path, bake_path_v2, bake_path_wt2, Bake, Makeup};
use crate::world::matter::{El, N_EL};

pub(super) fn i(e: El) -> usize {
    e as usize
}

/// Seed 22's makeup from its bake on disk (WATER TABLE v2's, else v3, else the v2 file): never bakes (the makeup lane's hour of work).
pub(super) fn mk22() -> Makeup {
    for p in [bake_path_wt2(22, 8), bake_path(22, 8), bake_path_v2(22, 8)] {
        if let Some(b) = std::fs::read(&p).ok().and_then(|b| Bake::from_bytes(&b)) {
            return Makeup::of_bake(b);
        }
    }
    panic!("no bake of seed 22 at {} or {}", bake_path(22, 8).display(), bake_path_v2(22, 8).display());
}

pub(super) fn air22() -> Air {
    Air::of_world(&crate::world::settings::Settings::of(22), None)
}

fn engine() -> React {
    React::new(Cfg::default(), air22(), Arc::new(Overlay::new()))
}

pub(super) fn rock_of(layer: Layer) -> Rock {
    Rock {
        book: RockBook { layer, inert: [0; N_EL] },
        rind: Default::default(),
        from: AnyKey::Lava,
        mat: crate::world::voxel::rock_mat(crate::world::geology::Rock::Basalt),
        name: "test rock".into(),
        volume_m3: 1.0,
        porosity: 0.0,
        carry: Carry::default(),
        dirty: false,
        laid: Vec::new(),
        set_g: 0,
    }
}

pub(super) fn water_book(kg: f64, solutes: &[(El, i64)]) -> WaterBook {
    let w = (kg * 1000.0 / m_h2o()).round() as i64;
    let mut el = [0i64; N_EL];
    el[i(El::H)] = 2 * w;
    el[i(El::O)] = w;
    for &(e, n) in solutes {
        el[i(e)] += n;
    }
    WaterBook { el }
}

pub(super) fn body(book: WaterBook, t_k: f64, air: Air) -> Body {
    Body { book, t_k, open_m2: 0.0, air, p_pa: air.p_pa, reservoir: false, floor: Vec::new(), name: "test water".into(), carry_co2: 0.0, open_sea_s: 0.0, sea_dt_s: 0.0 }
}

/// Fresh water of `kg` holding `ca` mol/kg of Ca(HCO3)2 and the CO2(aq) of `p_atm` of CO2 at `t_k`.
pub(super) fn carbonated(kg: f64, ca: f64, p_atm: f64, t_k: f64) -> WaterBook {
    let kh = libm::exp10(crate::world::chem::weather::log_k_henry(t_k));
    let co2 = (kh * p_atm * kg).round() as i64;
    let ca = (ca * kg).round() as i64;
    // Ca(HCO3)2 = Ca + 2 C + 6 O + 2 H; CO2 = C + 2 O
    water_book(kg, &[(El::Ca, ca), (El::C, 2 * ca + co2), (El::O, 6 * ca + 2 * co2), (El::H, 2 * ca)])
}

fn dummy_comp() -> crate::world::makeup::Comp {
    crate::world::makeup::Comp {
        name: String::new(),
        mat: 0,
        source: crate::world::makeup::Source::Judgment,
        minerals: Vec::new(),
        el: [0.0; N_EL],
        glass_el: [0.0; N_EL],
        trace_el: [0.0; N_EL],
        density: 2800.0,
        porosity: 0.0,
    }
}

/// The reference tholeiite's melt (Kilauea, `chem::tube`) as `kg` of glass.
pub(super) fn tholeiite(kg: f64, set: Set) -> RockBook {
    let m = Melt::of_oxides(tube::reference_oxides(), 2800.0);
    set_book(set, &m.el, kg, &dummy_comp())
}

fn el_of(terms: &[(Phase, i64)], water: i64, silica: i64, h2: i64) -> [i64; N_EL] {
    let mut s = [0i64; N_EL];
    for &(p, c) in terms {
        for &(e, n) in formula(p) {
            s[i(e)] += c * i64::from(n);
        }
    }
    // water given to the solution (negative: taken), H4SiO4 given, H2 given
    s[i(El::H)] += 2 * water + 4 * silica + 2 * h2;
    s[i(El::O)] += water + 4 * silica;
    s[i(El::Si)] += silica;
    s
}

// ───────────────────────── books ─────────────────────────

#[test]
fn water_book_split_join_is_exact() {
    // a kilogram-scale sea: 1000 kg of water with sea water's major ions (mol), the sulphate's and carbonate's oxygen
    let b = water_book(1000.0, &[(El::Na, 480), (El::Cl, 560), (El::Mg, 54), (El::Ca, 10), (El::S, 29), (El::C, 2), (El::K, 10), (El::Si, 1), (El::Fe, 1), (El::O, 4 * 29 + 3 * 2)]);
    let (br, w, rest) = b.split();
    assert_eq!(WaterBook::join(&br, w, &rest), b);
    let w0 = (1.0e6 / m_h2o()).round() as i64;
    eprintln!("split: water {w} of {w0}; rest {rest:?}");
    assert!(w > w0 - 100 && w <= w0 + 10, "{w}");
    assert!(rest.iter().all(|&x| x >= 0), "{rest:?}");
}

#[test]
fn quenched_lava_keeps_the_melts_moles() {
    let m = Melt::of_oxides(tube::reference_oxides(), 2800.0);
    for set in [Set::Hyaloclastite, Set::Pillow, Set::GlassyCrust] {
        let b = tholeiite(2800.0, set);
        let e = b.elements();
        for k in 0..N_EL {
            let w = super::book::aw(crate::world::matter::ELS[k]);
            let want = if w > 0.0 { (m.el[k] * 2_800_000.0 / w).round() as i128 } else { 0 };
            assert_eq!(e[k], want, "{set:?} element {k}");
        }
        assert!((b.mass_kg() - 2800.0).abs() < 0.01 * 2800.0, "{set:?}: {} kg", b.mass_kg());
    }
}

#[test]
fn every_world_composition_reads_into_a_book() {
    // STRICT (REACT v2): every solid composition of the world reads into a book whose elements ARE its element book in whole
    // moles, every element, no excess and nothing lost; and its minerals and its elements agree (the makeup's own check).
    let mk = mk22();
    let mut n = 0;
    let mut worst_kg = 0.0f64;
    for (id, c) in mk.comps.iter().enumerate() {
        if !crate::world::voxel::is_solid(c.mat) {
            continue;
        }
        n += 1;
        let kg = 1000.0;
        let b = RockBook::of_comp(c, kg);
        let e = b.elements();
        assert!(b.layer.check().is_ok(), "{}: an invalid layer", c.name);
        let mut want_g = 0.0;
        for k in 0..N_EL {
            let w = super::book::aw(crate::world::matter::ELS[k]);
            let want = if w > 0.0 { (c.el[k] * kg * 1000.0 / w).round().max(0.0) as i128 } else { 0 };
            assert_eq!(e[k], want, "{id} {}: element {:?}", c.name, crate::world::matter::ELS[k]);
            want_g += want as f64 * w;
        }
        assert!((b.mass_kg() - want_g / 1000.0).abs() < 1e-9 * kg, "{}", c.name);
        worst_kg = worst_kg.max((b.mass_kg() - kg).abs());
    }
    eprintln!("{n} solid compositions read exactly into their element books; the largest mass off 1000 kg (rounding each element to the mole): {worst_kg:.4} kg");
    // the rounding of 35 elements to the mole is under a kilogram of a tonne
    assert!(worst_kg < 1.0, "{worst_kg}");
    assert!(n > 3000, "{n}");
}

#[test]
fn rock_book_reads_minerals_exactly() {
    // a composition whose minerals and element book agree reads to within rounding
    let mk = mk22();
    let c = mk
        .comps
        .iter()
        .filter(|c| crate::world::voxel::is_solid(c.mat) && !c.minerals.is_empty())
        .min_by(|a, b| {
            let e = |c: &crate::world::makeup::Comp| (RockBook::of_comp(c, 1000.0).mass_kg() - 1000.0).abs();
            e(a).partial_cmp(&e(b)).unwrap()
        })
        .unwrap();
    let b = RockBook::of_comp(c, 1000.0);
    eprintln!("{}: {:.4} kg", c.name, b.mass_kg());
    assert!((b.mass_kg() - 1000.0).abs() < 1e-3 * 1000.0);
    for &(m, f) in &c.minerals {
        if let crate::world::makeup::Mineral::Phase(p) = m {
            let want = (f * 1.0e6 / crate::world::chem::phase::molar_mass(p)).round() as i64;
            assert_eq!(b.layer.mol_of(p), want, "{p:?}");
        }
    }
}

// ───────────────────────── serpentine ─────────────────────────

#[test]
fn serpentine_reactions_balance() {
    for (name, r) in [("R1", rx::R1), ("R2", rx::R2), ("R2A", rx::R2A)] {
        assert_eq!(el_of(r.0, r.1, r.2, r.3), [0i64; N_EL], "{name} does not balance");
    }
}

#[test]
fn serpentine_fit_gives_mccollom_runs() {
    for run in [rx::OLIV200, rx::OLIV230] {
        let k = rx::olivine_k(run.0, rx::OLIVINE_REF_M);
        let x = 1.0 - (1.0 - k * run.1 * 3600.0).powi(3);
        assert!((x - run.2).abs() < 1e-9, "extent {x} against {}", run.2);
    }
    let ea = rx::olivine_ea();
    eprintln!("olivine Ea {:.0} kJ/mol", ea / 1000.0);
    assert!((100e3..250e3).contains(&ea), "{ea}");
    assert!((rx::h2_per_g(473.15) - 100.0e-6).abs() < 1e-12);
    assert!((rx::h2_per_g(503.15) - 188.0e-6).abs() < 1e-12);
}

#[test]
fn serpentine_stability_from_ds62() {
    assert!(rx::serpentine_stable(503.15, 0.0));
    assert!(rx::serpentine_stable(573.15, 1.0));
    assert!(!rx::serpentine_stable(873.15, 1.0), "chrysotile + brucite should not be stable against forsterite + water at 600 C");
}

fn olivine_rock() -> Rock {
    let mut l = Layer::new(Origin::Altered, 0);
    l.add(Phase::Forsterite, 9000).unwrap();
    l.add(Phase::Fayalite, 1000).unwrap();
    rock_of(l)
}

#[test]
fn serpentinisation_makes_h2_with_exact_books() {
    let mut r = engine();
    r.put_rock([0, 0, 0], olivine_rock());
    let b = r.add_body(body(water_book(1000.0, &[]), 503.15, r.air));
    let links = [Link { rock: [0, 0, 0], to: Side::Body(b), area_m2: 1.0 }];
    // grains of 26.5 um (the runs' own)
    r.cfg.grain_m = rx::OLIVINE_REF_M;
    let t0 = r.total();
    r.fast_forward(&links, 0.1, 60.0, 86_400.0);
    assert_eq!(r.total(), t0, "books moved");
    let rock = &r.rocks[&[0, 0, 0]];
    let fo = rock.book.layer.mol_of(Phase::Forsterite);
    let fa = rock.book.layer.mol_of(Phase::Fayalite);
    let g = (9000 - fo) as f64 * crate::world::chem::phase::molar_mass(Phase::Forsterite)
        + (1000 - fa) as f64 * crate::world::chem::phase::molar_mass(Phase::Fayalite);
    let h2 = r.ledger.h2_mol as f64;
    eprintln!(
        "0.1 year at 230 C: forsterite {fo}, fayalite {fa}, chrysotile {}, brucite {}, magnetite {}, H2 {h2} mol ({:.0} umol/g reacted)",
        rock.book.layer.mol_of(Phase::Chrysotile),
        rock.book.layer.mol_of(Phase::Brucite),
        rock.book.layer.mol_of(Phase::Magnetite),
        h2 / g * 1e6
    );
    assert!(fo < 9000 && h2 > 0.0);
    // the measured H2 per gram, within the whole-run rounding of the magnetite (3 fayalite per 2 H2)
    assert!((h2 / g - rx::h2_per_g(503.15)).abs() < 3.0 / g + 0.05 * rx::h2_per_g(503.15), "{} umol/g", h2 / g * 1e6);
    // the shrinking core: 0.1 year at 230 C on 26.5 um grains
    let k = rx::olivine_k(503.15, rx::OLIVINE_REF_M);
    let want = 1.0 - (1.0 - (k * 0.1 * YEAR_S).min(1.0)).powi(3);
    let got = 1.0 - fo as f64 / 9000.0;
    eprintln!("forsterite reacted {got:.4}, the law {want:.4}");
    assert!((got - want).abs() < 0.01, "reacted {got} against the law's {want}");
}

#[test]
fn serpentinisation_is_slow_when_warm_only() {
    let mut r = engine();
    r.put_rock([0, 0, 0], olivine_rock());
    let b = r.add_body(body(water_book(1000.0, &[]), 333.15, r.air));
    let links = [Link { rock: [0, 0, 0], to: Side::Body(b), area_m2: 1.0 }];
    r.fast_forward(&links, 1.0, 60.0, 86_400.0);
    let k = rx::olivine_k(333.15, r.cfg.grain_m);
    eprintln!("60 C, 1 mm grains: core constant {k:.3e} /s, {:.2e} of the olivine a year", 1.0 - (1.0 - k * YEAR_S).powi(3));
    assert_eq!(r.ledger.h2_mol, 0);
    assert_eq!(r.rocks[&[0, 0, 0]].book.layer.mol_of(Phase::Forsterite), 9000);
}

// ───────────────────────── pyrite ─────────────────────────

#[test]
fn pyrite_rate_is_williamson_and_rimstidts() {
    // Lapakko 2006 quoting W&R 1994: 2.625e-4 mol/kg DO at pH 3 and 7 gives 2.2e-10 and 6.2e-10 mol/m2/s
    let r3 = rx::pyrite_rate(2.625e-4, 1e-3);
    let r7 = rx::pyrite_rate(2.625e-4, 1e-7);
    eprintln!("W&R at DO saturation: pH 3 {r3:.3e}, pH 7 {r7:.3e} mol/m2/s");
    assert!((r3 / 2.2e-10 - 1.0).abs() < 0.03, "{r3}");
    assert!((r7 / 6.2e-10 - 1.0).abs() < 0.03, "{r7}");
    // NIST's Henry constant at our air's 0.2095 atm of O2 and 25 C: near the saturation W&R quote
    let m = rx::o2_henry_mol_kg_atm(298.15) * 0.2095;
    eprintln!("NIST Henry, 0.2095 atm at 25 C: {m:.3e} mol/kg");
    assert!((m / 2.625e-4 - 1.0).abs() < 0.1, "{m}");
}

#[test]
fn pyrite_does_not_oxidise_in_this_worlds_air() {
    for (name, o2, want_moved) in [("seed 22's air", None, false), ("our air (contrast)", Some(0.2095), true)] {
        let mut a = air22();
        if let Some(o) = o2 {
            a.p_o2_atm = o;
        }
        let mut l = Layer::new(Origin::Altered, 0);
        l.add(Phase::Pyrite, 1000).unwrap();
        let mut r = React::new(Cfg::default(), a, Arc::new(Overlay::new()));
        r.put_rock([0, 0, 0], rock_of(l));
        let b = r.add_body(body(water_book(1000.0, &[(El::Na, 100), (El::Cl, 100)]), 298.15, a));
        let links = [Link { rock: [0, 0, 0], to: Side::Body(b), area_m2: 100.0 }];
        let t0 = r.total();
        r.fast_forward(&links, 100.0, 3600.0, 3.0e6);
        assert_eq!(r.total(), t0, "{name}: books moved");
        let left = r.rocks[&[0, 0, 0]].book.layer.mol_of(Phase::Pyrite);
        eprintln!("{name}: pO2 {} atm; pyrite after 100 years {left} of 1000 mol; O2 taken from the air {} mol", a.p_o2_atm, -r.ledger.air[i(El::O)] / 2);
        assert_eq!(left < 1000, want_moved, "{name}");
        if !want_moved {
            assert_eq!(r.ledger.pyrite_mol, 0);
        } else {
            assert!(r.rocks[&[0, 0, 0]].book.layer.mol_of(Phase::Goethite) > 0);
        }
    }
    assert_eq!(air22().p_o2_atm, 0.0);
}

// ───────────────────────── palagonite ─────────────────────────

#[test]
fn glass_palagonitises_with_exact_books() {
    let mk = mk22();
    let sea = mk.chem.sea.clone().expect("the bake holds its sea");
    let mut r = engine();
    r.put_rock([0, 0, 0], rock_of(tholeiite(2800.0, Set::Hyaloclastite).layer));
    let mut sb = body(WaterBook::of_sea_moles(&sea.el, sea.kg, 1.0e6), sea.t_k, r.air);
    sb.reservoir = true;
    let b = r.add_body(sb);
    let links = [Link { rock: [0, 0, 0], to: Side::Body(b), area_m2: 6.0 }];
    let t0 = r.total();
    let si0 = r.rocks[&[0, 0, 0]].book.layer.glass.unwrap().el[i(El::Si)];
    for (years, label) in [(1.0, "1 year"), (99.0, "100 years"), (900.0, "1000 years")] {
        r.fast_forward(&links, years, 3600.0, 3.0e7);
        assert_eq!(r.total(), t0, "books moved");
        let rk = &r.rocks[&[0, 0, 0]];
        eprintln!(
            "{label} in the sea at {:.1} K: glass Si converted {} of {si0} mol (gel + matured Si {})",
            sea.t_k,
            r.ledger.glass_si_mol,
            rk.rind.gel.el[i(El::Si)] + rk.rind.mature.el[i(El::Si)]
        );
    }
    assert!(r.ledger.glass_si_mol > 0, "no palagonite in a thousand years");
}

// ───────────────────────── carbonate ─────────────────────────

/// A cave pool on calcite under the still, saturated air of a cave holding 0.01 atm of CO2 (judgment for the test: a
/// soil-gas level; this lifeless world's caves hold no such air, see the demo): it takes CO2 from the cave air at the
/// transfer law's rate and dissolves the wall toward saturation. Then the cave is opened to air at 300 uatm, half
/// saturated: the pool degasses, lays calcite back, and dries.
#[test]
fn carbonate_dissolves_degasses_and_lays_with_exact_books() {
    let mut a = air22();
    a.p_co2_atm = 3.0e-4; // judgment for the unit test: about the realm's air (realm-22 run: 252-320 uatm)
    let t = 288.15;
    let p_cave = 0.01;
    let mut l = Layer::new(Origin::Altered, 0);
    l.add(Phase::Calcite, 100_000).unwrap();
    let mut r = React::new(Cfg::default(), a, Arc::new(Overlay::new()));
    r.put_rock([0, 0, 0], rock_of(l));
    let mut cave_air = a;
    cave_air.p_co2_atm = p_cave;
    cave_air.rh = 1.0;
    // 100 t of water (whole moles: 10 umol/kg resolution) with a little Ca(HCO3)2, at the world's air's CO2
    let mut pool = body(carbonated(1.0e5, 1.0e-4, 3.0e-4, t), t, cave_air);
    pool.open_m2 = 10.0;
    let b = r.add_body(pool);
    let links = [Link { rock: [0, 0, 0], to: Side::Body(b), area_m2: 10.0 }];
    let t0 = r.total();
    r.fast_forward(&links, 2.0, 60.0, 30.0 * 86_400.0);
    assert_eq!(r.total(), t0);
    let v = WaterView::of(&r.bodies[b]);
    let mut no_ca = v.ions;
    no_ca.ca = 0.0;
    let ca_open = crate::world::chem::speleo::ca_equilibrium(t, p_cave, &no_ca, false);
    eprintln!(
        "two years under cave air at {p_cave} atm: pCO2 {:.2e}, Ca {:.3} mmol/kg (open saturation {:.3}); CO2 taken from the air {} mol, calcite dissolved {} mol",
        v.p_co2_atm,
        v.ions.ca * 1e3,
        ca_open * 1e3,
        -r.ledger.co2_out_mol,
        r.ledger.calcite_net_mol
    );
    assert!(r.ledger.calcite_net_mol > 0 && r.ledger.co2_out_mol < 0);
    assert!(v.ions.ca <= ca_open * 1.01, "past saturation");
    assert!(v.ions.ca > 0.8 * ca_open, "two years should bring it near saturation: {} of {}", v.ions.ca, ca_open);
    let dissolved = r.ledger.calcite_net_mol;
    let co2_before = r.ledger.co2_out_mol;
    // open the cave: the pool meets the world's air
    r.bodies[b].air = a;
    r.fast_forward(&links, 1.0, 60.0, 30.0 * 86_400.0);
    assert_eq!(r.total(), t0);
    let v = WaterView::of(&r.bodies[b]);
    let laid = dissolved - r.ledger.calcite_net_mol - r.ledger.aragonite_net_mol;
    eprintln!(
        "opened a year: pCO2 {:.2e} atm, Ca {:.3} mmol/kg; CO2 out {} mol; calcite laid by the PWP law {} mol; water evaporated {} mol; salts laid drying {:?}",
        v.p_co2_atm,
        v.ions.ca * 1e3,
        r.ledger.co2_out_mol - co2_before,
        laid,
        r.ledger.vapour_mol,
        r.ledger.salts
    );
    assert!(r.ledger.co2_out_mol > co2_before, "no degassing");
    // laid back: on the wall by the PWP law, or in the drying pool by the Pitzer model's saturation (it takes the
    // supersaturation the degassing makes as the pool dries: `body_step` runs after the wall's step)
    let in_pool = r.ledger.salts.get(&Phase::Calcite).copied().unwrap_or(0) + r.ledger.salts.get(&Phase::Aragonite).copied().unwrap_or(0);
    assert!(laid + in_pool as i128 > 0, "nothing laid back");
}

#[test]
fn pwp_net_is_nought_at_saturation() {
    let a = air22();
    let t = 288.15;
    let ions = crate::world::chem::speleo::Ions { ca: 0.0, mg: 0.0, na: 0.0, k: 0.0, so4: 0.0, cl: 0.0, fe: 0.0, mn: 0.0, si: 0.0, sr: 0.0, ba: 0.0 };
    let ca = crate::world::chem::speleo::ca_equilibrium(t, 0.01, &ions, false);
    let rain = crate::world::chem::weather::speciate(t, 0.01, 2.0 * ca, None);
    let dic = rain.co2_aq + rain.hco3 + rain.co3;
    // a pond of 1000 t: whole moles resolve its molalities to a micromole per kg
    let mut wb = water_book(1.0e6, &[]);
    let w = wb.water_mol() as f64 * m_h2o() / 1000.0;
    // CaO and CO2 into the water: Ca(HCO3)2 and CO2(aq) with the water's own H and O
    let (n_ca, n_c) = ((ca * w).round() as i64, (dic * w).round() as i64);
    wb.el[i(El::Ca)] += n_ca;
    wb.el[i(El::C)] += n_c;
    wb.el[i(El::O)] += n_ca + 2 * n_c;
    let v = WaterView::of(&body(wb, t, a));
    eprintln!("ca_eq(open 0.01) {ca:.4e}, dic {dic:.4e}; view: p {:.4e} dic {:.4e} ph {:.3} i {:.3e} ca {:.4e} alk {:.4e}", v.p_co2_atm, v.dic, v.ph, v.i, v.ions.ca, v.ions.alk());
    let (net, eq) = rx::pwp_net(&v, false).unwrap();
    let fwd = crate::world::chem::rate::pwp_forward(t, 1e-7, 1e-3, 1.0);
    eprintln!("at saturation: net {net:.3e} mol/m2/s (forward alone at pH 7 {fwd:.3e}), Ca {:.4} eq {:.4} mmol", v.ions.ca * 1e3, eq * 1e3);
    assert!(net.abs() < 0.02 * fwd, "{net}");
}

// ───────────────────────── evaporites ─────────────────────────

/// A pool of the realm's own sea water dries: a carbonate first, then gypsum (or anhydrite), then halite, every mole booked.
#[test]
fn realm_sea_dries_to_carbonate_gypsum_halite() {
    let mk = mk22();
    let sea = mk.chem.sea.clone().expect("the bake holds its sea");
    let mut a = air22();
    a.p_co2_atm = super::air::co2_of_sea(&sea).expect("the sea's pCO2");
    let mut r = React::new(Cfg::default(), a, Arc::new(Overlay::new()));
    let mut b = body(WaterBook::of_sea_moles(&sea.el, sea.kg, 1000.0), sea.t_k, a);
    b.open_m2 = 4.0;
    b.floor = vec![[0, 0, 0], [1, 0, 0], [0, 1, 0], [1, 1, 0]];
    let bi = r.add_body(b);
    let t0 = r.total();
    let w0 = r.bodies[bi].book.water_mol();
    let mut days = 0;
    let mut first: Vec<Phase> = Vec::new();
    while r.bodies[bi].book.water_mol() > w0 / 100 && days < 3650 {
        r.step(&[], 86_400.0);
        days += 1;
        assert_eq!(r.total(), t0, "books moved");
        for (&p, _) in &r.ledger.salts {
            if !first.contains(&p) {
                first.push(p);
            }
        }
    }
    let crust = &r.rocks[&[0, 0, 0]].laid;
    eprintln!("sea pCO2 {:.0} uatm; dried to {} of {w0} mol water in {days} days; salts in the order first laid {first:?}; one floor cell, bottom up: {crust:?}", a.p_co2_atm * 1e6, r.bodies[bi].book.water_mol());
    eprintln!("salts laid: {:?}", r.ledger.salts);
    let crust = &first.iter().map(|&p| (p, 0i64)).collect::<Vec<_>>();
    let pos = |p: Phase| crust.iter().position(|x| x.0 == p);
    let carb = pos(Phase::Calcite).into_iter().chain(pos(Phase::Aragonite)).min().expect("a carbonate");
    let gyp = pos(Phase::Gypsum).into_iter().chain(pos(Phase::Anhydrite)).min().expect("gypsum or anhydrite");
    let hal = pos(Phase::Halite).expect("halite");
    assert!(carb < gyp && gyp < hal, "order {crust:?}");
}

// ───────────────────────── heat ─────────────────────────

/// A rod of rock held 100 K over the ground at one end (its sides insulated: no rock beside it): the temperature along it
/// after a time is the semi-infinite slab's, T0 + dT erfc(x / 2 sqrt(kappa t)), to the grid's accuracy.
#[test]
fn heat_conducts_as_the_slab_solution() {
    let (k, cap, h) = (2.0, 2.5e6, 0.25);
    let mut heat = Heat::new(h, 300.0);
    heat.props = Some(Box::new(move |v: V3, _t| if v[1] == 0 && v[2] == 0 && v[0] > 0 { Some((k, cap)) } else { None }));
    heat.fix([0, 0, 0], 400.0);
    let dt = 600.0;
    let steps = 1000;
    for _ in 0..steps {
        heat.step(dt);
    }
    let kappa = k / cap;
    let tt = dt * steps as f64;
    let mut worst: f64 = 0.0;
    for c in 1..12 {
        // the held cell's centre is the boundary; cell c's centre is c h from it, and the conductance from the held cell
        // is the full cell's (a Dirichlet value at the neighbouring centre)
        let x = c as f64 * h;
        let want = 300.0 + 100.0 * libm::erfc(x / (2.0 * (kappa * tt).sqrt()));
        let got = heat.t([c, 0, 0]).unwrap_or(300.0);
        worst = worst.max((got - want).abs());
        eprintln!("x {x:.2} m: {got:.2} K, slab {want:.2} K");
    }
    assert!(worst < 1.0, "worst {worst} K of a 100 K step");
}

// ───────────────────────── overlay ─────────────────────────

#[test]
fn overlay_registers_dedups_and_round_trips() {
    let mk = mk22();
    let ov = Overlay::new();
    let basalt = mk.comps.iter().position(|c| crate::world::voxel::is_solid(c.mat) && !c.minerals.is_empty()).unwrap() as crate::world::makeup::CompId;
    let from = AnyKey::World(mk.key(basalt));
    let b1 = RockBook::of_comp(mk.comp(basalt), 2000.0);
    let id1 = ov.register_book(&b1, from, mk.comp(basalt).mat, "a", 1.0, 0.1).unwrap();
    let id1b = ov.register_book(&b1, from, mk.comp(basalt).mat, "a", 1.0, 0.1).unwrap();
    assert_eq!(id1, id1b, "the same book twice is one composition");
    let mut b2 = b1.clone();
    b2.layer.add(Phase::Calcite, 1).unwrap();
    let id2 = ov.register_book(&b2, from, mk.comp(basalt).mat, "a", 1.0, 0.1).unwrap();
    assert_ne!(id1, id2);
    let lava = ov.register_book(&tholeiite(2800.0, Set::Hyaloclastite), AnyKey::Lava, 3, "hyaloclastite", 1.0, 0.2).unwrap();
    assert!(id1 >= OVERLAY_BASE && id2 >= OVERLAY_BASE && lava >= OVERLAY_BASE);
    let c2 = ov.made(id2).unwrap();
    assert!((c2.comp.el.iter().sum::<f64>() - 1.0).abs() < 1e-9);
    assert_eq!(c2.book, b2);
    let bytes = ov.to_bytes();
    let back = Overlay::new();
    let ids = back.load(&mk, &bytes).expect("loads");
    assert_eq!(ids.len(), 3);
    for id in [id1, id2, lava] {
        let a = ov.made(id).unwrap();
        let bid = back.id_of(a.key).unwrap();
        let b = back.made(bid).unwrap();
        assert_eq!(a.book, b.book);
        assert_eq!(a.comp.el, b.comp.el);
    }
    let comps = Comps { mk: &mk, ov: &ov };
    assert_eq!(comps.comp(basalt).name, mk.comp(basalt).name);
    assert_eq!(comps.id_of(comps.key(id2)), Some(id2));
    assert_eq!(comps.id_of(comps.key(basalt)), Some(basalt));
}

// ───────────────────────── cost ─────────────────────────

/// The kernels' cost: a voxel-step of glass, olivine, calcite and pyrite rock under waters (the chemistry only).
#[test]
fn cost_per_voxel_step() {
    let mk = mk22();
    let sea = mk.chem.sea.clone().unwrap();
    let mut r = engine();
    let mut sb = body(WaterBook::of_sea_moles(&sea.el, sea.kg, 1.0e6), sea.t_k, r.air);
    sb.reservoir = true;
    let s = r.add_body(sb);
    let f = r.add_body(body(carbonated(1.0e5, 1.0e-4, 0.01, 288.15), 288.15, r.air));
    let mut links = Vec::new();
    for n in 0..4000i32 {
        let at = [n, 0, 0];
        let mut l = match n % 4 {
            0 => tholeiite(2800.0, Set::Hyaloclastite).layer,
            _ => Layer::new(Origin::Altered, 0),
        };
        match n % 4 {
            1 => {
                l.add(Phase::Forsterite, 30_000).unwrap();
                l.add(Phase::Fayalite, 3_000).unwrap();
            }
            2 => l.add(Phase::Calcite, 27_000).unwrap(),
            3 => l.add(Phase::Pyrite, 100).unwrap(),
            _ => {}
        }
        r.put_rock(at, rock_of(l));
        links.push(Link { rock: at, to: Side::Body(if n % 4 == 2 { f } else { s }), area_m2: 1.0 });
    }
    for _ in 0..20 {
        r.step(&links, 1.0);
    }
    let us = r.kernel_ns as f64 / 1000.0 / r.voxel_steps as f64;
    eprintln!("{} voxel-steps in {:.1} ms: {us:.2} us per voxel-step (kernels, both bodies' views and steps included)", r.voxel_steps, r.kernel_ns as f64 / 1e6);
    assert!(us < 50.0, "{us} us per voxel-step");
}

// ───────────────────────── REACT v2: open sea, skin, merges ─────────────────────────

#[test]
fn okubo_exchange_time() {
    // Okubo's sigma2 = 0.0108 t^2.34 (cm2, s) read back: the time for the variance to reach the scale squared
    for l in [48.0, 100.0, 1000.0] {
        let t = open_sea_time_s(l);
        let var = OKUBO_A * libm::pow(t, OKUBO_N);
        assert!((var / (l * 100.0).powi(2) - 1.0).abs() < 1e-9);
        eprintln!("open sea of {l} m: replaced on {:.2} h", t / 3600.0);
    }
    let t48 = open_sea_time_s(48.0);
    assert!((2.0 * 3600.0..4.0 * 3600.0).contains(&t48), "{t48}");
}

#[test]
fn an_open_sea_keeps_the_glass_reacting() {
    // the same glass under the same 1000 t of the realm's sea, closed and open to the realm's sea (on Okubo's time for 48 m)
    let mk = mk22();
    let sea = mk.chem.sea.clone().expect("sea");
    let run = |open: bool| -> (i128, i64, f64) {
        let mut r = engine();
        r.sea = Some((sea.el, sea.kg));
        let mut b = body(WaterBook::of_sea_moles(&sea.el, sea.kg, 1.0e6), 283.15, r.air);
        if open {
            b.open_sea_s = open_sea_time_s(48.0);
        }
        let bi = r.add_body(b);
        let mut links = Vec::new();
        for n in 0..10 {
            let mut rk = rock_of(tholeiite(2800.0, Set::Hyaloclastite).layer);
            rk.book.inert = [0; N_EL];
            r.put_rock([n, 0, 0], rk);
            links.push(Link { rock: [n, 0, 0], to: Side::Body(bi), area_m2: 1.0 });
        }
        let t0 = r.total();
        r.fast_forward(&links, 100.0, 3600.0, 3.0e7);
        assert_eq!(r.total(), t0, "books moved (open {open})");
        let si = r.bodies[bi].book.molal(El::Si);
        (r.ledger.glass_si_mol, r.bodies[bi].book.el[i(El::Si)], si)
    };
    let (closed, _, si_c) = run(false);
    let (open, _, si_o) = run(true);
    let si_sea = WaterBook::of_sea_moles(&sea.el, sea.kg, 1.0e6).molal(El::Si);
    eprintln!("100 years, ten glass cells in 1000 t of the realm's sea: closed {closed} mol Si to palagonite (water's Si {:.3} mmol/kg), open {open} ({:.3} mmol/kg; the sea's own {:.3})", si_c * 1e3, si_o * 1e3, si_sea * 1e3);
    assert!(open > closed + closed / 2, "the open sea keeps the rate: {open} against {closed}");
    assert!((si_o - si_sea).abs() < (si_c - si_sea).abs(), "the open water stays near the sea's silica");
}

#[test]
fn the_skin_profile_is_linear_through_the_wall_cell() {
    let mut h = Heat::new(1.0, 290.0);
    h.fix([0, 0, 0], 500.0);
    h.cells.insert([1, 0, 0], heat::Cell { t: 400.0, k: 2.0, cap: 2.0e6 });
    h.cells.insert([2, 0, 0], heat::Cell { t: 340.0, k: 2.0, cap: 2.0e6 });
    let s = h.skin([1, 0, 0], 4).expect("a wall cell");
    // slabs at 1/8, 3/8 (face to centre: 500 -> 400), 5/8, 7/8 (centre to the next centre: 400 -> 340)
    let want = [475.0, 425.0, 392.5, 377.5];
    for (a, b) in s.iter().zip(want) {
        assert!((a - b).abs() < 1e-9, "{s:?}");
    }
    assert!(h.skin([2, 0, 0], 4).is_none(), "no liquid beside it");
}

/// The heat a field holds is summed in the cells' own order, not a `HashMap`'s (which differs from map to map, and a float
/// sum differs with its order): two fields of the same cells put in in opposite orders give the same joules to the bit.
#[test]
fn the_heat_in_the_field_sums_to_the_same_bits_whatever_the_order_it_was_built_in() {
    let build = |rev: bool| {
        let mut h = Heat::new(1.0, 288.15);
        let mut keys: Vec<V3> = (0..6000).map(|n| [n % 20, (n / 20) % 20, n / 400]).collect();
        if rev {
            keys.reverse();
        }
        for k in keys {
            let w = f64::from(k[0] * 7 + k[1] * 13 + k[2] * 29);
            // widely different magnitudes, so that the order of the sum shows in its last bits
            h.cells.insert(k, heat::Cell { t: 288.15 + 1.0e3 / (1.0 + 0.37 * w) + 1.0e-7 * w, k: 2.0, cap: 2.0e6 + 1.234_567e3 * f64::from(k[0] * k[1] + k[2]) * w });
        }
        h
    };
    let bits: Vec<u64> = [false, true, false, true].iter().map(|&rev| build(rev).excess_j().to_bits()).collect();
    assert!(bits.iter().all(|&b| b == bits[0]), "{bits:x?}");
    assert!(f64::from_bits(bits[0]) > 0.0);
}

#[test]
fn a_hot_walls_skin_serpentinises_faster_than_its_mean() {
    // a wall cell of olivine beside 230 C water, the rock beyond at 100 C: the cell's mean sits between, its skin at the water's
    let run = |skin: bool| -> i128 {
        let mut r = engine();
        r.put_rock([1, 0, 0], olivine_rock());
        r.cfg.grain_m = rx::OLIVINE_REF_M;
        r.heat.fix([0, 0, 0], 503.15);
        r.heat.cells.insert([1, 0, 0], heat::Cell { t: 0.5 * (503.15 + 373.15), k: 2.0, cap: 2.0e6 });
        r.heat.cells.insert([2, 0, 0], heat::Cell { t: 373.15, k: 2.0, cap: 2.0e6 });
        let b = r.add_body(body(water_book(1000.0, &[]), 503.15, r.air));
        let links = [Link { rock: [1, 0, 0], to: Side::Body(b), area_m2: if skin { 1.0 } else { 0.0 } }];
        let t0 = r.total();
        for _ in 0..120 {
            r.step(&links, 86_400.0);
        }
        assert_eq!(r.total(), t0);
        r.ledger.h2_mol
    };
    let (mean, wall) = (run(false), run(true));
    eprintln!("120 days on 26.5 um olivine, a 230 C wall over 100 C rock: H2 at the cell's mean {mean} mol, through its skin {wall} mol");
    assert!(wall > 2 * mean.max(1), "the skin: {wall} against {mean}");
}

#[test]
fn serpentine_below_200_c_follows_the_dissolution_law() {
    // the 200 C constant carried down at Rimstidt et al.'s slope (66 kJ/mol), the McCollom runs untouched
    let ea = rx::olivine_ea_low();
    assert!((ea / 1000.0 - 66.34).abs() < 0.05, "{ea}");
    let (k200, k150) = (rx::olivine_k(473.15, 1e-3), rx::olivine_k(423.15, 1e-3));
    let want = libm::exp(-ea / crate::world::chem::rate::R_GAS * (1.0 / 423.15 - 1.0 / 473.15));
    assert!((k150 / k200 / want - 1.0).abs() < 1e-12);
    let old = libm::exp(-rx::olivine_ea() / crate::world::chem::rate::R_GAS * (1.0 / 423.15 - 1.0 / 473.15));
    eprintln!("150 C over 200 C: {:.3e} (the runs' own 150 kJ/mol line would give {old:.3e})", k150 / k200);
}

/// A liquid of a few cells for the coupler: water by cell, rock by cell, nothing moving.
struct Mock {
    reg: crate::world::liquid::Region,
    water: std::collections::HashMap<[usize; 3], i64>,
    rock: std::collections::HashSet<[usize; 3]>,
    /// What the coupler asked of the liquid: (place, kg, true for water taken).
    calls: Vec<([f64; 3], f64, bool)>,
}

impl super::hook::LiquidSim for Mock {
    fn region(&self) -> crate::world::liquid::Region {
        self.reg
    }
    fn kept(&self) -> Vec<([usize; 3], [usize; 3])> {
        vec![([0, 0, 0], self.reg.n)]
    }
    fn is_rock(&self, c: [usize; 3]) -> bool {
        self.rock.contains(&c)
    }
    fn grams(&self, c: [usize; 3]) -> (i64, i64) {
        (self.water.get(&c).copied().unwrap_or(0), 0)
    }
    fn temps(&self, _: [usize; 3]) -> (f64, f64) {
        (290.0, 0.0)
    }
    fn set_as(&self, _: [usize; 3]) -> Option<Set> {
        None
    }
    fn frozen(&self, _: [usize; 3]) -> (i64, Option<Set>) {
        (0, None)
    }
    fn set_comp(&self, _: Set) -> crate::world::makeup::Comp {
        dummy_comp()
    }
    fn melt(&self) -> ([f64; N_EL], f64) {
        ([0.0; N_EL], 2800.0)
    }
    fn take_water(&mut self, at: [f64; 3], kg: f64) -> f64 {
        self.calls.push((at, kg, true));
        kg
    }
    fn give_water(&mut self, at: [f64; 3], kg: f64, _: f64) {
        self.calls.push((at, kg, false));
    }
}

#[test]
fn merged_bodies_leave_no_empty_body_and_the_coupled_books_hold() {
    use super::hook::Coupler;
    let mk = Arc::new(mk22());
    let sea = mk.chem.sea.clone().expect("sea");
    let sea_id = mk.fixed(crate::world::voxel::SEA);
    let reg = crate::world::liquid::Region { x0: 0.0, y0: 0.0, z0: 0.0, h: 1.0, n: [9, 3, 2] };
    // a floor of rock under two pools of sea water, x 1-3 and 5-7, one cell deep
    let mut m = Mock { reg, water: Default::default(), rock: Default::default(), calls: Vec::new() };
    for i in 0..9 {
        for j in 0..3 {
            m.rock.insert([i, j, 0]);
        }
    }
    for i in [1usize, 2, 3, 5, 6, 7] {
        m.water.insert([i, 1, 1], 1_000_000);
    }
    let rock_id = mk.comps.iter().position(|c| crate::world::voxel::is_solid(c.mat)).unwrap() as crate::world::makeup::CompId;
    let rock_mat = mk.comp(rock_id).mat;
    let world: Arc<dyn Fn([f64; 3]) -> (crate::world::voxel::Mat, crate::world::makeup::CompId) + Send + Sync> =
        Arc::new(move |p: [f64; 3]| if p[2] < 1.0 { (rock_mat, rock_id) } else { (crate::world::voxel::SEA, sea_id) });
    let mut cp = Coupler::new(mk.clone(), world);
    let mut r = engine();
    // the books: the rocks the coupler reads in are new to the engine; the water it gives the bodies is booked as come in
    // (`sea_in`), so the total is the rocks' own (nothing reacts in a second at 17 C here)
    let rocks = |r: &React| {
        let mut t = [0i128; N_EL];
        for x in r.rocks.values() {
            let e = x.book.elements();
            for k in 0..N_EL {
                t[k] += e[k];
            }
        }
        t
    };
    let rep = cp.couple(&mut r, &mut m, 1.0);
    assert_eq!(r.total(), rocks(&r), "the world's water given to the bodies is booked as come in");
    assert_eq!((rep.bodies, r.bodies.len(), rep.pruned), (2, 2, 0));
    // the pools join: one water, the other body's book added to it, and the emptied body gone
    m.water.insert([4, 1, 1], 1_000_000);
    let rep = cp.couple(&mut r, &mut m, 1.0);
    assert_eq!(r.total(), rocks(&r), "books moved through the merge");
    eprintln!("merge: {} water, {} bodies held, {} pruned", rep.bodies, r.bodies.len(), rep.pruned);
    assert_eq!((rep.bodies, r.bodies.len(), rep.pruned), (1, 1, 1));
    assert!(r.bodies.iter().all(|b| b.book.el.iter().any(|&x| x != 0)));
    // the water reaches the region's side: it is open to the realm's sea
    assert_eq!(r.bodies[0].open_sea_s, 0.0, "x 1-7 of 9, y 1 of 3: not at a side");
    m.water.insert([0, 1, 1], 1_000_000);
    cp.couple(&mut r, &mut m, 1.0);
    assert!(r.bodies[0].open_sea_s > 0.0, "it reaches the side at x 0");
    assert_eq!(r.total(), rocks(&r));
    let _ = sea;
}

/// A coupled second asks the liquid for the same water in the same place every run: the cell it takes or gives a body's
/// water at is the body's wettest (the lowest index among equals), not the first cell a `HashMap` happens to yield (its order
/// differs from one map to the next, so two runs of one demo handed the liquid sim different cells and its faces came out
/// 2729 and 2672 at 120 s).
#[test]
fn the_coupler_hands_the_liquid_the_same_cell_every_run() {
    use super::hook::Coupler;
    let mk = Arc::new(mk22());
    let sea_id = mk.fixed(crate::world::voxel::SEA);
    let reg = crate::world::liquid::Region { x0: 0.0, y0: 0.0, z0: 0.0, h: 1.0, n: [9, 5, 3] };
    let rock_id = mk.comps.iter().position(|c| crate::world::voxel::is_solid(c.mat)).unwrap() as crate::world::makeup::CompId;
    let rock_mat = mk.comp(rock_id).mat;
    let world: Arc<dyn Fn([f64; 3]) -> (crate::world::voxel::Mat, crate::world::makeup::CompId) + Send + Sync> =
        Arc::new(move |p: [f64; 3]| if p[2] < 1.0 { (rock_mat, rock_id) } else { (crate::world::voxel::SEA, sea_id) });
    let mut runs: Vec<Vec<([f64; 3], f64, bool)>> = Vec::new();
    for _ in 0..8 {
        // one sea of 5 x 3 cells a metre deep, the middle's cell the wettest, under open air
        let mut m = Mock { reg, water: Default::default(), rock: Default::default(), calls: Vec::new() };
        for i in 0..9 {
            for j in 0..5 {
                m.rock.insert([i, j, 0]);
            }
        }
        for i in 2..7usize {
            for j in 1..4usize {
                m.water.insert([i, j, 1], if (i, j) == (4, 2) { 1_000_000 } else { 400_000 });
            }
        }
        let mut cp = Coupler::new(mk.clone(), world.clone());
        let mut r = engine();
        for _ in 0..3 {
            cp.couple(&mut r, &mut m, 3600.0);
        }
        runs.push(m.calls);
    }
    eprintln!("calls of the first run: {:?}", runs[0]);
    assert!(!runs[0].is_empty(), "the water the sea lost to the air was never handed back: the path is not exercised");
    for (n, c) in runs.iter().enumerate() {
        assert_eq!(c, &runs[0], "run {n} asked the liquid for other cells");
    }
    assert!(runs[0].iter().all(|c| c.0 == [4.5, 2.5, 1.5]), "not the wettest cell: {:?}", runs[0]);
}

// ───────────────────────── demos on seed 22 ─────────────────────────

pub(super) const OUT: &str = "target/experiments/react";

fn note(path: &str, text: &str) {
    let _ = std::fs::create_dir_all(OUT);
    std::fs::write(format!("{OUT}/{path}"), text).expect("written");
    eprintln!("{text}");
}

/// Seed 22's voxels with the fine ground from its cache.
fn voxels22() -> crate::world::voxel::Voxels {
    crate::world::voxel::Voxels::new(crate::world::settings::Settings::of(22), crate::world::voxel::Spec::default()).with_fine(Some("target/planet-cache/fine-cache".into()))
}

/// The world at a point: its material and composition, cached per point (`Makeup::comp_in` over the voxels' column).
fn world_fn(v: Arc<crate::world::voxel::Voxels>, mk: Arc<Makeup>) -> Arc<dyn Fn([f64; 3]) -> (crate::world::voxel::Mat, crate::world::makeup::CompId) + Send + Sync> {
    let cache: std::sync::Mutex<std::collections::HashMap<[i64; 3], (u8, u16)>> = Default::default();
    Arc::new(move |p: [f64; 3]| {
        let key = [(p[0] * 8.0).round() as i64, (p[1] * 8.0).round() as i64, (p[2] * 8.0).round() as i64];
        if let Some(&x) = cache.lock().unwrap().get(&key) {
            return x;
        }
        let col = v.column(p[0], p[1], true);
        let m = v.mat_in(&col, p[2]);
        let id = mk.comp_in(m, p[0], p[1], p[2], col.ground - p[2], crate::world::makeup::wet_of_column(&col));
        cache.lock().unwrap().insert(key, (m, id));
        (m, id)
    })
}

/// The column's basalt as a melt (its flow, pillow or intrusive bed, as the planet film's `melt_at`), else Kilauea's.
fn melt_at(mk: &Makeup, mx: f64, my: f64) -> (Melt, Option<crate::world::makeup::Comp>, String) {
    use crate::world::chem::realm::Kind as BedKind;
    use crate::world::makeup::Source as CSource;
    let s = crate::world::settings::Settings::of(22);
    let a = crate::world::liquid::props::Ambient::of_world(&s, true);
    if let Some(ci) = mk.column_of(mx, my) {
        let col = &mk.strata.cols[ci as usize];
        for want in [BedKind::Flow, BedKind::Pillow, BedKind::Hyaloclastite, BedKind::Intrusive, BedKind::Basement, BedKind::Cumulate] {
            for (bi, b) in col.beds.iter().enumerate().rev() {
                if b.kind != want {
                    continue;
                }
                if let Some(c) = mk.comps.iter().find(|c| matches!(c.source, CSource::Bed(x, y) if x == ci && usize::from(y) == bi)) {
                    let m = Melt::degassed(&c.el, c.density, a.p_pa, 1150.0 + 273.15);
                    return (m, Some(c.clone()), format!("{} of column {:?}", c.name, col.at));
                }
            }
        }
    }
    (Melt::of_oxides(tube::reference_oxides(), 2800.0), None, "reference tholeiite".into())
}

fn temp_colour(t: f64) -> [u8; 3] {
    temp_colour_in(t, 280.0, 1400.0)
}

/// `lo` K dark blue-grey to `hi` K pale yellow, through red (tonal, no stark white).
fn temp_colour_in(t: f64, lo: f64, hi: f64) -> [u8; 3] {
    let f = ((t - lo) / (hi - lo)).clamp(0.0, 1.0);
    let stops: [(f64, [f64; 3]); 5] = [(0.0, [40.0, 44.0, 60.0]), (0.15, [90.0, 40.0, 90.0]), (0.4, [180.0, 50.0, 40.0]), (0.7, [230.0, 140.0, 40.0]), (1.0, [235.0, 220.0, 150.0])];
    for w in stops.windows(2) {
        if f <= w[1].0 {
            let u = (f - w[0].0) / (w[1].0 - w[0].0);
            let c = |k: usize| (w[0].1[k] + u * (w[1].1[k] - w[0].1[k])) as u8;
            return [c(0), c(1), c(2)];
        }
    }
    [235, 220, 150]
}

/// Lava entering seed 22's sea at its west shore (the planet film's coast, the vent's latitude): the liquid sim runs the
/// entry (the hook couples the chemistry every sim second), then the chemistry and heat run on for six hours, then a
/// thousand years.
#[test]
#[ignore]
fn demo_lava_into_sea() {
    use crate::world::liquid::{Kind as LKind, Liquids, Region, Source};
    use super::hook::LiquidSim;
    use super::png::{text, Img};
    let wall = std::time::Instant::now();
    let s = crate::world::settings::Settings::of(22);
    let vox = Arc::new(voxels22());
    let mk = Arc::new(mk22());
    // the shore west of the film's vent (94 250, 39 975): the first column going west whose ground is under the sea
    let y = 39_975.0;
    let mut shore = None;
    let mut x = 94_250.0;
    while x > 93_400.0 {
        if vox.ground_m(x, y) < 0.0 {
            shore = Some(x);
            break;
        }
        x -= 1.0;
    }
    let shore = shore.expect("a shore west of the vent");
    let region = Region { x0: (shore - 40.0).floor(), y0: y - 24.0, z0: -16.0, h: 1.0, n: [72, 48, 40] };
    let (melt, flow, mname) = melt_at(&mk, shore + 12.0, y);
    let amb = crate::world::liquid::props::Ambient::of_world(&s, true);
    let mut l = Liquids::from_world(&vox, region, amb, melt);
    l.flow_comp = flow;
    let g = vox.ground_m(shore + 12.0, y);
    // REACT v2: 1.5 m3/s of lava (the Kamokuna ocean entry's "between one and two cubic meters ... per second", Discover
    // Magazine 2017: `source notes: react2.md`) at 1150 C (Cashman et al.'s Hawaiian eruption temperature, as the film);
    // judgment (the demo's staging): the vent 12 m inland of the shore, the entry ten minutes
    let kg_s = 1.5 * l.melt.density;
    l.sources.push(Source { at: [shore + 12.0, y, g + 1.5], kind: LKind::Lava, kg_s, t_k: 1150.0 + 273.15, from_s: 0.0, to_s: 1.0e9 });
    let sea = mk.chem.sea.clone().expect("sea");
    let mut air = Air::of_world(&s, Some(&sea));
    air.wind_m_s = 3.0; // judgment: the film's sea breeze
    // the overlay over the world's makeup: what the chemistry makes is the makeup's (REACT v2)
    let mut r = React::new(Cfg { h: 1.0, grain_m: 1.0e-3 }, air, Arc::new(Overlay::over(mk.clone())));
    let mut cp = super::hook::Coupler::new(mk.clone(), world_fn(vox.clone(), mk.clone()));
    r.heat.props = Some(cp.heat_props(region));
    let (w0, _, _) = l.water_total_g();
    let mut log = format!(
        "LAVA INTO THE SEA, seed 22 (REACT v2: the region's sea open to the realm's)\nshore at x {shore:.0}, y {y:.0}; region {:?} at ({}, {}, {}), 1 m cells; sea in the region {:.0} t\nmelt: {mname}; {:.0} kg/m3, sets to {:.0} kg/m3; vent {:.1} m up, 12 m inland, 1.5 m3/s (Kamokuna's 1-2 m3/s) at 1150 C (vent place and ten-minute entry: judgment)\nair: {:.2} bar, {:.1} K, pO2 {} atm, pCO2 {:.0} uatm (the realm's sea's own)\n",
        region.n, region.x0, region.y0, region.z0, w0 as f64 / 1e6, l.melt.density, l.melt.solid_density, g + 1.5, air.p_pa / 1e5, air.t_k, air.p_o2_atm, air.p_co2_atm * 1e6
    );
    let secs = 600;
    let tl0 = std::time::Instant::now();
    let mut react_ns = 0u128;
    let mut pruned = 0usize;
    for sec in 0..secs {
        for _ in 0..60 {
            l.step(1.0 / 60.0);
        }
        let t = std::time::Instant::now();
        let rep = cp.couple(&mut r, &mut l, 1.0);
        react_ns += t.elapsed().as_nanos();
        pruned += rep.pruned;
        if sec % 60 == 59 {
            let (ll, lf, lr) = l.lava_total_g();
            let line = format!(
                "t {:4.0} s: lava {:.0} t liquid, {:.0} t set; boiled {:.1} t; bodies {}, faces {}, rock voxels in the chemistry {} ({} set from lava), heat cells {}\n",
                l.time,
                ll as f64 / 1e6,
                (lf + lr) as f64 / 1e6,
                l.ledger.boiled_g as f64 / 1e6,
                rep.bodies,
                rep.links,
                r.rocks.len(),
                r.rocks.values().filter(|x| x.from == AnyKey::Lava).count(),
                rep.heat_cells
            );
            eprint!("{line}");
            log.push_str(&line);
        }
    }
    let liquid_s = tl0.elapsed().as_secs_f64() - react_ns as f64 / 1e9;
    log.push_str(&format!(
        "the entry: {secs} s of sim in {liquid_s:.0} s of liquid sim and {:.2} s of chemistry coupling ({:.1} ms a coupling); {:.1} t of sea boiled to steam, {:.2e} J carried off in it\n",
        react_ns as f64 / 1e9,
        react_ns as f64 / 1e6 / secs as f64,
        l.ledger.boiled_g as f64 / 1e6,
        l.ledger.steam_out_j
    ));
    let open: Vec<String> = r.bodies.iter().filter(|b| b.open_sea_s > 0.0).map(|b| format!("{} of {:.0} t open on {:.1} h", b.name, b.book.kg() / 1000.0, b.open_sea_s / 3600.0)).collect();
    // the bodies a merge emptied are dropped (REACT v2); a water the liquid no longer holds at all (boiled or drained away
    // whole) keeps its last book: counted here
    let live = cp.last.bodies;
    let stale_kg: f64 = r.bodies.iter().filter(|b| b.open_sea_s <= 0.0).map(|b| b.book.kg()).sum();
    log.push_str(&format!(
        "bodies at the end of the entry: {} in the list, {live} of them waters the liquid holds; open to the realm's sea: {}; bodies dropped empty after merges over the entry: {pruned}; the bodies other than the open sea hold {:.1} t between them\n",
        r.bodies.len(),
        open.join("; "),
        stale_kg / 1000.0
    ));
    let t0 = r.total();
    // the hours: lava still liquid crystallises in place and cools by conduction into its rock and the sea
    let settled = cp.settle(&mut r, &l);
    let links = cp.last_links.clone();
    let e0 = r.heat.excess_j();
    let th = std::time::Instant::now();
    let steps = r.fast_forward(&links, 6.0 / 8766.0, 1.0, 600.0);
    let hot = r.heat.cells.values().filter(|c| c.t > 373.15).count();
    log.push_str(&format!(
        "six hours on ({steps} steps, {:.1} s): {settled} cells of liquid lava held as crystallising rock; heat over the ground in the field {:.2e} J -> {:.2e} J; cells over 100 C {hot} of {}\n",
        th.elapsed().as_secs_f64(),
        e0,
        r.heat.excess_j(),
        r.heat.cells.len()
    ));
    assert_eq!(r.total(), t0, "books moved in the hours");
    let row = region.n[1] / 2;
    let draw = |r: &React, l: &Liquids, name: &str, title: &str| {
        let sc = 6;
        let (w, h) = (region.n[0] * sc, region.n[2] * sc + 40);
        let mut img = Img::new(w * 2 + 8, h, [18, 18, 22]);
        for k in 0..region.n[2] {
            for i in 0..region.n[0] {
                let c = [i, row, k];
                let v: V3 = [i as i32, row as i32, k as i32];
                let yk = region.n[2] - 1 - k;
                let (wg, lg) = l.grams(i, row, k);
                let solid = l.solid[l.cell(i, row, k)] != 0;
                let col = if let Some(rk) = r.rocks.get(&v) {
                    // made from lava: by its glass and the share of it now palagonite
                    if rk.from == AnyKey::Lava {
                        let glass = rk.book.layer.glass.map(|g| g.el[i_si()]).unwrap_or(0);
                        if glass == 0 {
                            [70, 64, 62]
                        } else {
                            let p = (rk.rind.gel.el[i_si()] + rk.rind.mature.el[i_si()]) as f64 / glass as f64;
                            [(40.0 + 160.0 * p) as u8, (34.0 + 110.0 * p) as u8, (30.0 + 20.0 * p) as u8]
                        }
                    } else {
                        [120, 116, 108]
                    }
                } else if solid {
                    [96, 92, 86]
                } else if lg > 0 {
                    [200, 90, 30]
                } else if wg > 0 {
                    [40, 70, 120]
                } else {
                    [18, 18, 22]
                };
                img.block(i, yk, sc, col);
                let _ = c;
                let t = r.heat.t(v).unwrap_or(if wg > 0 { l.temps([i, row, k]).0 } else { f64::NAN });
                let tc = if t.is_finite() { temp_colour(t) } else if solid { [60, 60, 66] } else { [18, 18, 22] };
                for yy in 0..sc {
                    for xx in 0..sc {
                        img.set(w + 8 + i * sc + xx, yk * sc + yy, tc);
                    }
                }
            }
        }
        text(&mut img, 4, region.n[2] * sc + 6, 2, [200, 200, 190], title);
        text(&mut img, 4, region.n[2] * sc + 22, 2, [160, 160, 150], "LEFT: ROCK GREY, LAVA ROCK BLACK TO TAN BY PALAGONITE, SEA BLUE. RIGHT: T 280-1400 K");
        img.save(std::path::Path::new(&format!("{OUT}/{name}"))).unwrap();
    };
    draw(&r, &l, "lava-sea-6h.png", "LAVA INTO THE SEA, SEED 22: X-Z SECTION AT THE VENT ROW, SIX HOURS ON");
    // the years: the same contacts, the heat run on, the glass palagonitising
    for (years, tag) in [(1.0, "1 year"), (9.0, "10 years"), (90.0, "100 years"), (900.0, "1000 years")] {
        let tt = std::time::Instant::now();
        let st = r.fast_forward(&links, years, 600.0, 3.0e7);
        assert_eq!(r.total(), t0, "books moved");
        let glass_si: i64 = r.rocks.values().filter_map(|x| x.book.layer.glass.map(|g| g.el[i_si()])).sum();
        let hot = r.heat.cells.values().filter(|c| c.t > 300.0).count();
        // the rim: lava cells by the share of their glass now palagonite
        let shares: Vec<f64> = r
            .rocks
            .values()
            .filter(|x| x.from == AnyKey::Lava)
            .filter_map(|x| x.book.layer.glass.map(|g| (x.rind.gel.el[i_si()] + x.rind.mature.el[i_si()]) as f64 / g.el[i_si()].max(1) as f64))
            .collect();
        let over = |f: f64| shares.iter().filter(|&&p| p > f).count();
        let line = format!(
            "{tag}: {st} steps in {:.1} s; glass Si converted to palagonite {} of {glass_si} mol; glassy lava cells {} of them over 10 % palagonite {}, over 50 % {}, the most {:.0} %; cells over 300 K {hot}; H2 {} mol; the sea's exchange in {:+} mol Si\n",
            tt.elapsed().as_secs_f64(),
            r.ledger.glass_si_mol,
            shares.len(),
            over(0.1),
            over(0.5),
            100.0 * shares.iter().cloned().fold(0.0, f64::max),
            r.ledger.h2_mol,
            r.ledger.sea_in[i_si()]
        );
        eprint!("{line}");
        log.push_str(&line);
    }
    draw(&r, &l, "lava-sea-1000y.png", "LAVA INTO THE SEA, SEED 22: THE SAME SECTION A THOUSAND YEARS ON");
    // REACT v2: the rim from above: each column its lava rock's most palagonitised cell (black to tan), else the sea or rock
    {
        let sc = 8;
        let (nx, ny, nz) = (region.n[0], region.n[1], region.n[2]);
        let mut img = Img::new(nx * sc, ny * sc + 56, [18, 18, 22]);
        for j in 0..ny {
            for i in 0..nx {
                let mut best: Option<f64> = None;
                let (mut wet, mut lava) = (false, false);
                for k in 0..nz {
                    if l.grams(i, j, k).0 > 0 {
                        wet = true;
                    }
                    if let Some(rk) = r.rocks.get(&[i as i32, j as i32, k as i32]) {
                        if rk.from == AnyKey::Lava {
                            lava = true;
                            if let Some(g) = rk.book.layer.glass.filter(|g| g.el[i_si()] > 0) {
                                let p = (rk.rind.gel.el[i_si()] + rk.rind.mature.el[i_si()]) as f64 / g.el[i_si()] as f64;
                                best = Some(best.map_or(p, |b: f64| b.max(p)));
                            }
                        }
                    }
                }
                let col = match best {
                    Some(p) => [(40.0 + 160.0 * p) as u8, (34.0 + 110.0 * p) as u8, (30.0 + 20.0 * p) as u8],
                    None if lava => [70, 64, 62],
                    None if wet => [40, 70, 120],
                    None => [96, 92, 86],
                };
                img.block(i, ny - 1 - j, sc, if j == row && i % 2 == 0 { [150, 60, 60] } else { col });
            }
        }
        text(&mut img, 4, ny * sc + 6, 2, [200, 200, 190], "THE RIM FROM ABOVE, 1000 YEARS ON");
        text(&mut img, 4, ny * sc + 22, 2, [160, 160, 150], "LAVA ROCK BLACK TO TAN BY PALAGONITE");
        text(&mut img, 4, ny * sc + 38, 2, [160, 160, 150], "SEA BLUE, ROCK GREY, RED DASH THE SECTION");
        img.save(std::path::Path::new(&format!("{OUT}/lava-sea-rim-1000y.png"))).unwrap();
    }
    let ids = r.commit();
    log.push_str(&format!(
        "registered {} voxel compositions in the overlay ({} distinct), each the makeup's own (ids {:?}, {} made in it); books exact: totals unchanged through the hours and the years\nchemistry cost: {} voxel-steps, {:.2} us each\nwall {:.0} s\n",
        ids.len(),
        r.overlay.len(),
        mk.made_ids(),
        mk.made_len(),
        r.voxel_steps,
        r.kernel_ns as f64 / 1e3 / r.voxel_steps.max(1) as f64,
        wall.elapsed().as_secs_f64()
    ));
    note("lava-sea.txt", &log);
}

fn i_si() -> usize {
    El::Si as usize
}

/// The cave by the planet film's shaft (138 500, 150 500): the lowest dry floor in the void under the shaft, and the
/// columns round it (within `r_m`) whose void reaches over that floor: (floor z, the pool's columns as (x, y)).
fn cave_pocket(v: &crate::world::voxel::Voxels, r_m: f64, step: f64) -> (f64, Vec<(f64, f64, f64)>) {
    let (sx, sy) = (138_500.0, 150_500.0);
    let col = v.column(sx, sy, true);
    // the deepest dry void of the shaft's column
    let (lo, _hi, _) = col.voids.iter().filter(|x| !x.2).min_by(|a, b| a.0.partial_cmp(&b.0).unwrap()).copied().expect("a dry void under the shaft");
    let mut cells = Vec::new();
    let n = (r_m / step).round() as i32;
    for dj in -n..=n {
        for di in -n..=n {
            let (x, y) = (sx + f64::from(di) * step, sy + f64::from(dj) * step);
            if (x - sx).hypot(y - sy) > r_m {
                continue;
            }
            let c = v.column(x, y, true);
            // its void over the shaft's floor: its own floor within a cell of it
            if let Some(&(b, t, wet)) = c.voids.iter().find(|&&(b, t, _)| b <= lo + step && t > lo + step) {
                if !wet && (b - lo).abs() <= step {
                    cells.push((x, y, b.min(t)));
                }
            }
        }
    }
    (lo, cells)
}

fn layer_thickness_mm(p: Phase, mol: i64, area_m2: f64) -> f64 {
    let rho = crate::world::chem::phase::density(p).unwrap_or(2.3); // g/cm3; judgment 2.3 where the table has no volume
    mol as f64 * crate::world::chem::phase::molar_mass(p) / rho / 1.0e6 / area_m2 * 1000.0
}

fn salt_colour(p: Phase) -> [u8; 3] {
    match p {
        Phase::Calcite | Phase::Aragonite => [205, 196, 170],
        Phase::Gypsum | Phase::Anhydrite => [170, 150, 190],
        Phase::Halite => [120, 160, 175],
        _ => [175, 120, 95],
    }
}

/// A pool of the realm's own sea water on the floor of the cave under the film's shaft dries in the cave's air: its salts
/// fall on the floor in the order the Pitzer model lays them.
#[test]
#[ignore]
fn demo_cave_pool_dries() {
    use super::png::{text, Img};
    let wall = std::time::Instant::now();
    let s = crate::world::settings::Settings::of(22);
    let vox = Arc::new(voxels22());
    let mk = Arc::new(mk22());
    let world = world_fn(vox.clone(), mk.clone());
    let sea = mk.chem.sea.clone().expect("sea");
    let h = 0.5;
    let (floor_z, pool) = cave_pocket(&vox, 3.0, h);
    assert!(!pool.is_empty(), "no pocket");
    let mut air = Air::of_world(&s, Some(&sea));
    // judgment: a cave's air, still and damp (rh 0.8), at the ground's temperature (the world's air's)
    air.rh = 0.8;
    air.wind_m_s = 0.0;
    let mut r = React::new(Cfg { h, grain_m: 1.0e-3 }, air, Arc::new(Overlay::new()));
    // the pool: one cell deep (0.5 m) over each pocket column; its floor the cells it stands in (the crust lies there)
    let area = h * h * pool.len() as f64;
    let kg = area * h * 1025.0;
    let mut b = Body { book: WaterBook::of_sea_moles(&sea.el, sea.kg, kg), t_k: air.t_k, open_m2: area, air, p_pa: air.p_pa, reservoir: false, floor: Vec::new(), name: "cave pool of sea water".into(), carry_co2: 0.0, open_sea_s: 0.0, sea_dt_s: 0.0 };
    let mut links = Vec::new();
    for (n, &(x, y, _)) in pool.iter().enumerate() {
        let v: V3 = [n as i32, 0, 1];
        b.floor.push(v);
        // the rock under it, the world's own
        let (m, id) = world([x, y, floor_z - 0.5 * h]);
        if crate::world::voxel::is_solid(m) {
            let rv: V3 = [n as i32, 0, 0];
            r.add_rock(rv, mk.comp(id), AnyKey::World(mk.key(id)), h * h * h);
            links.push(Link { rock: rv, to: Side::Body(0), area_m2: h * h });
        }
    }
    let rock_names: std::collections::BTreeSet<String> = r.rocks.values().map(|x| x.name.clone()).collect();
    r.add_body(b);
    let t0 = r.total();
    let w0 = r.bodies[0].book.water_mol();
    let mut days = 0;
    let mut log = format!(
        "A CAVE POOL DRIES, seed 22\nthe cave under the shaft at (138 500, 150 500): its lowest dry floor at z {floor_z:.2} m; {} floor cells of 0.5 m within 3 m\npool: {:.0} kg of the realm's own sea water (S {:.2}, pH {:.3}), 0.5 m deep (judgment: a pool the sea's spray or a storm left; the cave is {floor_z:.0} m over the sea)\nfloor rock: {rock_names:?}\ncave air: {:.2} bar, {:.1} K, rh 0.8, still (judgment); pCO2 {:.0} uatm (the sea's), pO2 {} atm\n",
        pool.len(),
        kg,
        sea.salinity,
        sea.ph,
        air.p_pa / 1e5,
        air.t_k,
        air.p_co2_atm * 1e6,
        air.p_o2_atm
    );
    let mut marks: Vec<(i64, String)> = Vec::new();
    let mut seen: Vec<Phase> = Vec::new();
    while r.bodies[0].book.water_mol() > w0 / 200 && days < 20 * 365 {
        r.step(&links, 86_400.0);
        days += 1;
        for (&p, _) in &r.ledger.salts {
            if !seen.contains(&p) {
                seen.push(p);
                marks.push((days, format!("day {days}: {p:?} first laid, water left {:.1} %", 100.0 * r.bodies[0].book.water_mol() as f64 / w0 as f64)));
            }
        }
        assert_eq!(r.total(), t0, "books moved");
    }
    for (_, m) in &marks {
        log.push_str(m);
        log.push('\n');
    }
    log.push_str(&format!(
        "dried to {:.2} % of its water in {days} days ({:.1} years); salts laid (mol): {:?}; CO2 to the air {} mol\nwater to the air as vapour {} mol\n",
        100.0 * r.bodies[0].book.water_mol() as f64 / w0 as f64,
        days as f64 / 365.25,
        r.ledger.salts,
        r.ledger.co2_out_mol,
        r.ledger.vapour_mol
    ));
    // the crust of the first floor cell, bottom up, with thicknesses
    let crust = r.rocks.get(&[0, 0, 1]).map(|x| x.laid.clone()).unwrap_or_default();
    let mut total_mm = 0.0;
    for &(p, m) in &crust {
        total_mm += layer_thickness_mm(p, m, h * h);
    }
    log.push_str(&format!("crust of one floor cell (0.25 m2), bottom up: {:?}; {total_mm:.2} mm in all\n", crust.iter().map(|&(p, m)| format!("{p:?} {m} mol ({:.3} mm)", layer_thickness_mm(p, m, h * h))).collect::<Vec<_>>()));
    // picture: each floor cell's crust as a column of bands, bottom up, its height to scale (mm)
    let ncell = pool.len().min(24);
    let colw = 28;
    let tallest = (0..pool.len() as i32)
        .map(|c| r.rocks.get(&[c, 0, 1]).map_or(0.0, |x| x.laid.iter().map(|&(p, m)| layer_thickness_mm(p, m, h * h)).sum::<f64>()))
        .fold(0.0f64, f64::max);
    log.push_str(&format!("crust thickness over the floor cells: up to {tallest:.2} mm\n"));
    let scale_px_per_mm = 260.0 / tallest.max(1e-3);
    let (w, hpx) = (ncell * colw + 220, 360);
    let mut img = Img::new(w, hpx, [18, 18, 22]);
    let base = 300usize;
    for c in 0..ncell {
        // the rock under the pool
        for y in base..base + 20 {
            for x in 0..colw - 2 {
                img.set(c * colw + x + 10, y, [96, 92, 86]);
            }
        }
        let laid = r.rocks.get(&[c as i32, 0, 1]).map(|x| x.laid.clone()).unwrap_or_default();
        let mut z = base as f64;
        for &(p, m) in &laid {
            let t = layer_thickness_mm(p, m, h * h) * scale_px_per_mm;
            let (y0, y1) = ((z - t).max(0.0) as usize, z as usize);
            for y in y0..y1 {
                for x in 0..colw - 2 {
                    img.set(c * colw + x + 10, y, salt_colour(p));
                }
            }
            z -= t;
        }
    }
    let lx = ncell * colw + 24;
    for (k, (p, name)) in [(Phase::Calcite, "CALCITE"), (Phase::Gypsum, "GYPSUM"), (Phase::Halite, "HALITE"), (Phase::Epsomite, "OTHER SALTS")].iter().enumerate() {
        for y in 0..10 {
            for x in 0..10 {
                img.set(lx + x, 40 + k * 18 + y, salt_colour(*p));
            }
        }
        text(&mut img, lx + 16, 41 + k * 18, 2, [200, 200, 190], name);
    }
    text(&mut img, 10, 8, 2, [200, 200, 190], &format!("CAVE POOL OF SEA WATER DRIED, {days} DAYS: CRUST PER FLOOR CELL"));
    text(&mut img, 10, 24, 2, [160, 160, 150], &format!("HEIGHT TO SCALE: {tallest:.1} MM AT FULL HEIGHT; ROCK BELOW"));
    img.save(std::path::Path::new(&format!("{OUT}/cave-pool-crust.png"))).unwrap();
    log.push_str(&format!("chemistry: {} voxel-steps, {:.2} us each; wall {:.0} s\n", r.voxel_steps, r.kernel_ns as f64 / 1e3 / r.voxel_steps.max(1) as f64, wall.elapsed().as_secs_f64()));
    note("cave-pool.txt", &log);
    let pos = |p: Phase| seen.iter().position(|x| *x == p);
    let carb = pos(Phase::Calcite).into_iter().chain(pos(Phase::Aragonite)).min();
    let gyp = pos(Phase::Gypsum).into_iter().chain(pos(Phase::Anhydrite)).min();
    let hal = pos(Phase::Halite);
    assert!(matches!((carb, gyp, hal), (Some(a), Some(b), Some(c)) if a < b && b < c), "order {seen:?}");
}

/// The most olivine-rich rock of seed 22, round a spring of warm water rising through it: the heat soaks into the rock from
/// the conduit and the olivine serpentinises where and when it is warm, giving H2.
#[test]
#[ignore]
fn demo_serpentinising_spring() {
    use super::png::{text, Img};
    let wall = std::time::Instant::now();
    let s = crate::world::settings::Settings::of(22);
    let mk = Arc::new(mk22());
    use crate::world::makeup::Mineral;
    let oliv = |c: &crate::world::makeup::Comp| c.minerals.iter().filter(|m| matches!(m.0, Mineral::Phase(Phase::Forsterite) | Mineral::Phase(Phase::Fayalite))).map(|m| m.1).sum::<f64>();
    let (ci, c) = mk.comps.iter().enumerate().filter(|(_, c)| crate::world::voxel::is_solid(c.mat)).max_by(|a, b| oliv(a.1).partial_cmp(&oliv(b.1)).unwrap()).unwrap();
    let where_ = match c.source {
        crate::world::makeup::Source::Bed(col, _) => format!("column {:?}", mk.strata.cols.get(col as usize).map(|x| x.at)),
        ref o => format!("{o:?}"),
    };
    let sea = mk.chem.sea.clone();
    let air = Air::of_world(&s, sea.as_ref());
    let fresh = &mk.fluids.fresh;
    let mut log = format!(
        "A SERPENTINISING SPRING, seed 22\nthe rock: {} ({where_}), olivine {:.1} wt% ({:?}); density {:.0} kg/m3\nthe spring: the realm's fresh water (its rivers'), held at its chemistry (a spring renews it: judgment), rising through a 1 m conduit; the rock round it 1 m cells, grains 1 mm (judgment); the conduit runs through a block 41 x 41 x 24 m the heat field holds, the ground beyond at its own temperature (judgment); the chemistry runs on the middle 12 m\n",
        c.name,
        100.0 * oliv(c),
        c.minerals.iter().take(5).map(|m| (format!("{:?}", m.0), (m.1 * 1000.0).round() / 10.0)).collect::<Vec<_>>(),
        c.density
    );
    let mut pics = Vec::new();
    for t_c in [60.0, 150.0, 230.0] {
        let t_k = t_c + 273.15;
        let mut r = React::new(Cfg { h: 1.0, grain_m: 1.0e-3 }, air, Arc::new(Overlay::new()));
        let cc = c.clone();
        let p = crate::world::mechanics::Props::of(&cc);
        let (kc, rho) = (p.cond, cc.density);
        // rock everywhere about the conduit (a block 41 x 41 x 12 m: the field grows into it as it warms)
        // judgment: the rock about the conduit is held in a block 41 x 41 x 24 m; beyond it the ground stays at its own
        // temperature (a sink a thousand years' warming would push back: the block's faces are 10-20 m from the conduit)
        r.heat.props = Some(Box::new(move |v: V3, t| if !(v[0] == 0 && v[1] == 0) { Some((kc, rho * crate::world::mechanics::heat_capacity_at(&cc, t))) } else { None }));
        r.heat.bound = Some(([-20, -20, -6], [20, 20, 17]));
        let mut spring = Body { book: WaterBook::of_fluid(fresh, 1.0e4), t_k, open_m2: 0.0, air, p_pa: air.p_pa + 1025.0 * 13.19 * 6.0, reservoir: true, floor: Vec::new(), name: format!("spring at {t_c} C"), carry_co2: 0.0, open_sea_s: 0.0, sea_dt_s: 0.0 };
        spring.air.rh = 1.0;
        let b = r.add_body(spring);
        let mut links = Vec::new();
        // the conduit carries the spring's heat through the whole block (it rises from below and goes on above); the
        // chemistry runs on the 12 m in the middle
        for z in -6..18 {
            r.heat.fix([0, 0, z], t_k);
        }
        for z in 0..12 {
            for d in [[1, 0], [-1, 0], [0, 1], [0, -1]] {
                let v: V3 = [d[0], d[1], z];
                r.add_rock(v, c, AnyKey::World(mk.key(ci as crate::world::makeup::CompId)), 1.0);
                links.push(Link { rock: v, to: Side::Body(b), area_m2: 1.0 });
            }
        }
        // the rock beyond the walls reacts where warm too: every rock cell within 6 m holds pore water of the spring's
        // (judgment: the spring's water fills the rock's pores near it)
        for z in 0..12 {
            for j in -6..=6i32 {
                for i in -6..=6i32 {
                    if (i == 0 && j == 0) || (i.abs() + j.abs() == 1) {
                        continue;
                    }
                    let v: V3 = [i, j, z];
                    r.add_rock(v, c, AnyKey::World(mk.key(ci as crate::world::makeup::CompId)), 1.0);
                    links.push(Link { rock: v, to: Side::Body(b), area_m2: 0.0 });
                }
            }
        }
        let t0 = r.total();
        let ol0: i64 = r.rocks.values().map(|x| x.book.layer.mol_of(Phase::Forsterite) + x.book.layer.mol_of(Phase::Fayalite)).sum();
        let mut prev_h2 = 0i128;
        let mut prev_t = 0.0;
        for years in [1.0, 10.0, 100.0, 1000.0] {
            let st = r.fast_forward(&links, years - prev_t, 3600.0, 1.0e8);
            assert_eq!(r.total(), t0, "books moved");
            let h2 = r.ledger.h2_mol;
            let warm = r.heat.cells.values().filter(|x| x.t > t_k - 0.5 * (t_k - air.t_k)).count();
            let k = rx::olivine_k(t_k, 1.0e-3);
            let wall_flux = (1.0 - (1.0 - k * YEAR_S).max(0.0).powi(3)) * (r.rocks[&[1, 0, 0]].carry.olivine0) * rx::h2_per_g(t_k) * crate::world::chem::phase::molar_mass(Phase::Forsterite);
            let tr: Vec<String> = [1, 2, 3, 5, 10].iter().map(|&x| format!("{x} m {:.0} K", r.heat.t([x, 0, 6]).unwrap_or(f64::NAN))).collect();
            let line = format!(
                "{t_c:>5} C, {years:>6} years ({st} steps; rock {tr:?}): H2 {h2} mol (+{} since), {:.2e} mol/m2/yr over the 48 m2 of conduit wall; chrysotile {} brucite {} magnetite {} mol; olivine reacted {:.2e} of {ol0} mol; rock within half the spring's excess heat {warm} cells; the law's H2 at a wall cell at the spring's heat {wall_flux:.2e} mol/yr\n",
                h2 - prev_h2,
                (h2 - prev_h2) as f64 / 48.0 / (years - prev_t),
                r.ledger.chrysotile_mol,
                r.ledger.brucite_mol,
                r.ledger.magnetite_mol,
                1.0 - r.rocks.values().map(|x| x.book.layer.mol_of(Phase::Forsterite) + x.book.layer.mol_of(Phase::Fayalite)).sum::<i64>() as f64 / ol0 as f64
            );
            eprint!("{line}");
            log.push_str(&line);
            prev_h2 = h2;
            prev_t = years;
        }
        // section at mid height: temperature and serpentine (the right panel scaled to the most reacted cell)
        let fmax = r.rocks.values().map(|rk| rk.carry.reacted / rk.carry.olivine0.max(1.0)).fold(0.0f64, f64::max);
        let sc = 12;
        let mut img = Img::new(13 * sc * 2 + 10, 13 * sc + 72, [18, 18, 22]);
        for j in -6..=6i32 {
            for i in -6..=6i32 {
                let v: V3 = [i, j, 6];
                let (x, y) = ((i + 6) as usize, (6 - j) as usize);
                let t = r.heat.t(v).unwrap_or(air.t_k);
                img.block(x, y, sc, temp_colour_in(t, 280.0, 520.0));
                let f = r.rocks.get(&v).map(|rk| {
                    let o0 = rk.carry.olivine0.max(1.0);
                    ((rk.carry.reacted / o0) / fmax.max(1e-12)).min(1.0)
                });
                let col = match f {
                    Some(f) => [(80.0 + 120.0 * f) as u8, (90.0 + 130.0 * f) as u8, (70.0 + 60.0 * f) as u8],
                    None => [40, 70, 120],
                };
                for yy in 0..sc {
                    for xx in 0..sc {
                        img.set(13 * sc + 10 + x * sc + xx, y * sc + yy, col);
                    }
                }
            }
        }
        text(&mut img, 4, 13 * sc + 6, 2, [200, 200, 190], &format!("SPRING {t_c:.0} C, 1000 YR, 13 X 13 M"));
        text(&mut img, 4, 13 * sc + 22, 2, [160, 160, 150], "LEFT T 280-520 K");
        text(&mut img, 4, 13 * sc + 38, 2, [160, 160, 150], "RIGHT OLIVINE REACTED");
        text(&mut img, 4, 13 * sc + 54, 2, [160, 160, 150], &format!("H2 {} MOL, MOST {:.1e}", r.ledger.h2_mol, fmax));
        let name = format!("spring-{t_c:.0}C.png");
        img.save(std::path::Path::new(&format!("{OUT}/{name}"))).unwrap();
        pics.push(name);
    }
    log.push_str(&format!("pictures {pics:?}; wall {:.0} s\n", wall.elapsed().as_secs_f64()));
    note("spring.txt", &log);
}

/// The cave under the shaft with a pool of the realm's fresh water on its walls' rock: closed (still, saturated air), then
/// opened to the world's air (drier, a draught). What the carbonate does follows from this lifeless world's air.
#[test]
#[ignore]
fn demo_cave_opened_to_air() {
    let wall = std::time::Instant::now();
    let s = crate::world::settings::Settings::of(22);
    let vox = Arc::new(voxels22());
    let mk = Arc::new(mk22());
    let world = world_fn(vox.clone(), mk.clone());
    let sea = mk.chem.sea.clone().expect("sea");
    let h = 0.5;
    let (floor_z, pool) = cave_pocket(&vox, 3.0, h);
    let open_air = Air::of_world(&s, Some(&sea));
    let mut closed = open_air;
    closed.rh = 1.0;
    closed.wind_m_s = 0.0;
    let mut r = React::new(Cfg { h, grain_m: 1.0e-3 }, closed, Arc::new(Overlay::new()));
    let area = h * h * pool.len() as f64;
    // judgment: a cave lake of 1000 t over the pocket's floor (whole moles resolve the realm's fresh water, Ca 0.1
    // mmol/kg, only in a water this size: a 4 t pool rounds its Ca to nothing)
    let kg = 1.0e6;
    let fresh = &mk.fluids.fresh;
    let mut links = Vec::new();
    let mut walls = std::collections::BTreeMap::new();
    for (n, &(x, y, _)) in pool.iter().enumerate() {
        let (m, id) = world([x, y, floor_z - 0.5 * h]);
        if crate::world::voxel::is_solid(m) {
            let rv: V3 = [n as i32, 0, 0];
            r.add_rock(rv, mk.comp(id), AnyKey::World(mk.key(id)), h * h * h);
            links.push(Link { rock: rv, to: Side::Body(0), area_m2: h * h });
            *walls.entry(mk.comp(id).name.clone()).or_insert(0) += 1;
        }
    }
    let cal0: i64 = r.rocks.values().map(|x| x.book.layer.mol_of(Phase::Calcite) + x.book.layer.mol_of(Phase::Aragonite)).sum();
    r.add_body(Body { book: WaterBook::of_fluid(fresh, kg), t_k: closed.t_k, open_m2: area, air: closed, p_pa: closed.p_pa, reservoir: false, floor: Vec::new(), name: "cave pool of fresh water".into(), carry_co2: 0.0, open_sea_s: 0.0, sea_dt_s: 0.0 });
    let v0 = WaterView::of(&r.bodies[0]);
    let mut log = format!(
        "A CAVE OPENED TO THE AIR, seed 22\nthe cave under the shaft (138 500, 150 500), its lowest dry floor z {floor_z:.2}; {} floor cells ({area:.0} m2); their rock {walls:?}; carbonate in it {cal0} mol\nlake: {kg:.0} kg of the realm's fresh water (its rivers'), over the pocket's floor: Ca {:.3} mmol/kg, DIC {:.3} mmol/kg, pH {:.2}, its own pCO2 {:.0} uatm\nthe world's air: pCO2 {:.0} uatm (the realm's sea's), pO2 {}: no life, no soil gas, so a closed cave's air holds the world's air's CO2 (nothing in it makes more)\n",
        pool.len(),
        v0.ions.ca * 1e3,
        v0.dic * 1e3,
        v0.ph,
        v0.p_co2_atm * 1e6,
        open_air.p_co2_atm * 1e6,
        open_air.p_o2_atm
    );
    let t0 = r.total();
    r.fast_forward(&links, 1.0, 600.0, 30.0 * 86_400.0);
    assert_eq!(r.total(), t0);
    let v1 = WaterView::of(&r.bodies[0]);
    log.push_str(&format!(
        "closed a year (rh 1, still: judgment): Ca {:.3} mmol/kg, pCO2 {:.0} uatm, pH {:.2}; carbonate dissolved {} mol; CO2 from the air {} mol; evaporated {} mol\n",
        v1.ions.ca * 1e3,
        v1.p_co2_atm * 1e6,
        v1.ph,
        r.ledger.calcite_net_mol + r.ledger.aragonite_net_mol,
        -r.ledger.co2_out_mol,
        r.ledger.vapour_mol
    ));
    let (d0, c0) = (r.ledger.calcite_net_mol + r.ledger.aragonite_net_mol, r.ledger.co2_out_mol);
    let mut open = open_air;
    open.rh = 0.6; // judgment: the outside air, drier
    open.wind_m_s = 0.5; // judgment: a draught through the opened cave
    r.bodies[0].air = open;
    r.fast_forward(&links, 1.0, 600.0, 30.0 * 86_400.0);
    assert_eq!(r.total(), t0);
    let v2 = WaterView::of(&r.bodies[0]);
    log.push_str(&format!(
        "opened a year (rh 0.6, 0.5 m/s draught: judgment): Ca {:.3} mmol/kg, pCO2 {:.0} uatm; CO2 out {} mol; carbonate on the wall net {} mol (negative: laid); salts the drying laid {:?}; water left {:.1} %\n",
        v2.ions.ca * 1e3,
        v2.p_co2_atm * 1e6,
        r.ledger.co2_out_mol - c0,
        r.ledger.calcite_net_mol + r.ledger.aragonite_net_mol - d0,
        r.ledger.salts,
        100.0 * r.bodies[0].book.water_mol() as f64 / ((kg * 1000.0 / m_h2o()) as f64)
    ));
    let vw = WaterView::of(&r.bodies[0]);
    let k_wall = rx::pwp_net(&vw, false).map(|x| x.0).unwrap_or(0.0);
    let om = crate::world::chem::speleo::omega_carbonate(vw.t_k, vw.p_co2_atm, &vw.ions, false);
    let ca_eq = rx::ca_closed_saturation(&vw, false);
    log.push_str(&format!(
        "the lake at the year's end: calcite Omega {om:.2} (its own ions and CO2), closed saturation Ca {:.3} mmol/kg against its {:.3}; the rate owed on the wall cells, under a whole mole on each, {:+.2} mol in all (positive: dissolving; the closed year's remainders, which the opened year's laying has not yet worked off)\n",
        ca_eq * 1e3,
        vw.ions.ca * 1e3,
        r.rocks.values().map(|x| x.carry.carbonate).sum::<f64>()
    ));
    log.push_str(&format!(
        "the wall's PWP rate in the lake at the year's end: {k_wall:.2e} mol/m2/s (positive dissolving; at that rate, were the lake renewed, {:.0} mm of calcite a thousand years)\nreading: the realm's fresh water holds less CO2 than its air (no life, no soil gas to charge it), and a closed cave's air is the world's air, so opening a cave does not degas its waters: they take CO2 up, closed or open. What opening changes is the drying.\n",
        k_wall * 1000.0 * YEAR_S * 100.09 / 2.71 / 1.0e6 * 1000.0
    ));
    log.push_str(&format!("wall {:.0} s\n", wall.elapsed().as_secs_f64()));
    note("cave-opened.txt", &log);
}

#[test]
fn carbonate_lays_from_a_supersaturated_water() {
    let t = 288.15;
    for (mg, label) in [(0i64, "no Mg"), (2000, "Mg/Ca 1")] {
        let mut l = Layer::new(Origin::Altered, 0);
        l.add(Phase::Calcite, 1000).unwrap();
        let mut r = engine();
        r.put_rock([0, 0, 0], rock_of(l));
        // 1000 t holding 2 mmol/kg Ca(HCO3)2 at 300 uatm: well over saturation
        let mut wb = carbonated(1.0e6, 2.0e-3, 3.0e-4, t);
        wb.el[i(El::Mg)] += mg;
        wb.el[i(El::Cl)] += 2 * mg;
        let b = r.add_body(body(wb, t, r.air));
        let links = [Link { rock: [0, 0, 0], to: Side::Body(b), area_m2: 10.0 }];
        let v = WaterView::of(&r.bodies[b]);
        let (net, eq) = rx::pwp_net(&v, false).unwrap();
        let t0 = r.total();
        r.fast_forward(&links, 0.1, 60.0, 86_400.0);
        assert_eq!(r.total(), t0);
        let rk = &r.rocks[&[0, 0, 0]];
        eprintln!(
            "{label}: net {net:.2e} mol/m2/s, Ca {:.3} -> closed saturation {:.3} mmol/kg; laid calcite {} aragonite {} (ledger {} {}); wall now calcite {} aragonite {}",
            v.ions.ca * 1e3,
            eq * 1e3,
            -r.ledger.calcite_net_mol,
            -r.ledger.aragonite_net_mol,
            r.ledger.calcite_net_mol,
            r.ledger.aragonite_net_mol,
            rk.book.layer.mol_of(Phase::Calcite),
            rk.book.layer.mol_of(Phase::Aragonite)
        );
        assert!(net < 0.0);
        assert!(r.ledger.calcite_net_mol + r.ledger.aragonite_net_mol < 0, "{label}: nothing laid");
    }
}



// ───────────────────────── repeatability ─────────────────────────

fn fnv(h: &mut u64, bytes: &[u8]) {
    for &b in bytes {
        *h = (*h ^ u64::from(b)).wrapping_mul(0x100_0000_01b3);
    }
}

/// What the liquid sim holds, cell by cell and by its books (the temperatures by their bits).
fn liquid_digest(l: &crate::world::liquid::Liquids) -> u64 {
    let mut h = 0xcbf2_9ce4_8422_2325u64;
    let [nx, ny, nz] = l.region.n;
    for k in 0..nz {
        for j in 0..ny {
            for i in 0..nx {
                let (w, lv) = l.grams(i, j, k);
                let (tw, tl, xl, sk) = l.cell_heat(i, j, k);
                let fg = l.frozen_g(i, j, k);
                if w != 0 || lv != 0 || fg != 0 {
                    fnv(&mut h, format!("{i},{j},{k}:{w},{lv},{fg},{:x},{:x},{:x},{:x};", tw.to_bits(), tl.to_bits(), xl.to_bits(), sk.to_bits()).as_bytes());
                }
            }
        }
    }
    fnv(&mut h, format!("{:?}", l.ledger).as_bytes());
    let mut made: Vec<_> = l.made.iter().map(|(k, v)| (*k, format!("{v:?}"))).collect();
    made.sort();
    fnv(&mut h, format!("{made:?}").as_bytes());
    h
}

/// What the engine holds: every book, the ledger, the bodies, the heat field (sorted), by their bits.
fn react_digest(r: &React) -> u64 {
    let mut h = 0xcbf2_9ce4_8422_2325u64;
    fnv(&mut h, format!("{:?}", r.total()).as_bytes());
    fnv(&mut h, format!("{:?}", r.ledger).as_bytes());
    fnv(&mut h, format!("{:?}", r.bodies).as_bytes());
    fnv(&mut h, format!("{:?}", r.rocks).as_bytes());
    let mut cells: Vec<(V3, u64)> = r.heat.cells.iter().map(|(k, c)| (*k, c.t.to_bits() ^ c.cap.to_bits().rotate_left(7))).collect();
    cells.sort();
    fnv(&mut h, format!("{cells:?}").as_bytes());
    h
}

#[derive(Debug, PartialEq)]
struct Trace {
    at_s: f64,
    liquid: u64,
    react: u64,
    rep: super::hook::Report,
}

/// A short lava entry into seed 22's sea (the demo's shore and melt, a small region, `secs` seconds), coupled to the
/// chemistry every second: what the sim and the engine hold after each second.
fn short_entry(vox: &Arc<crate::world::voxel::Voxels>, mk: &Arc<Makeup>, secs: usize) -> Vec<Trace> {
    use crate::world::liquid::{Kind as LKind, Liquids, Region, Source};
    let s = crate::world::settings::Settings::of(22);
    let y = 39_975.0;
    let mut shore = None;
    let mut x = 94_250.0;
    while x > 93_400.0 {
        if vox.ground_m(x, y) < 0.0 {
            shore = Some(x);
            break;
        }
        x -= 1.0;
    }
    let shore = shore.expect("a shore west of the vent");
    let region = Region { x0: (shore - 24.0).floor(), y0: y - 16.0, z0: -16.0, h: 1.0, n: [48, 32, 32] };
    let (melt, flow, _) = melt_at(mk, shore + 12.0, y);
    let amb = crate::world::liquid::props::Ambient::of_world(&s, true);
    let mut l = Liquids::from_world(vox, region, amb, melt);
    l.flow_comp = flow;
    let g = vox.ground_m(shore + 12.0, y);
    let kg_s = 1.5 * l.melt.density;
    l.sources.push(Source { at: [shore + 12.0, y, g + 1.5], kind: LKind::Lava, kg_s, t_k: 1150.0 + 273.15, from_s: 0.0, to_s: 1.0e9 });
    let sea = mk.chem.sea.clone().expect("sea");
    let mut air = Air::of_world(&s, Some(&sea));
    air.wind_m_s = 3.0;
    let mut r = React::new(Cfg { h: 1.0, grain_m: 1.0e-3 }, air, Arc::new(Overlay::over(mk.clone())));
    let mut cp = super::hook::Coupler::new(mk.clone(), world_fn(vox.clone(), mk.clone()));
    r.heat.props = Some(cp.heat_props(region));
    let mut out = Vec::new();
    for _ in 0..secs {
        for _ in 0..60 {
            l.step(1.0 / 60.0);
        }
        let rep = cp.couple(&mut r, &mut l, 1.0);
        out.push(Trace { at_s: l.time, liquid: liquid_digest(&l), react: react_digest(&r), rep });
    }
    out
}

fn first_difference(a: &[Trace], b: &[Trace]) -> Option<String> {
    a.iter().zip(b).position(|(x, y)| x != y).map(|n| format!("second {}: {:?} vs {:?}", n + 1, a[n], b[n]))
}

/// Two runs of a short lava entry into seed 22's sea, the liquid sim coupled to the chemistry every second, are the same
/// run: the same liquid cell by cell (grams, temperatures by their bits, books), the same engine (every book, ledger, body and
/// heat cell), the same faces and bodies each second. (The demo's two runs differed: faces 2729 and 2672 at 120 s.) The sea
/// the chemistry takes water from is the cell the coupler names, and that was the first cell a `HashMap` yielded.
#[test]
fn a_short_coupled_lava_entry_runs_the_same_twice() {
    let vox = Arc::new(crate::world::voxel::Voxels::new(crate::world::settings::Settings::of(22), crate::world::voxel::Spec::default()));
    let mk = Arc::new(mk22());
    let secs = 8;
    let (a, b) = (short_entry(&vox, &mk, secs), short_entry(&vox, &mk, secs));
    if let Some(d) = first_difference(&a, &b) {
        panic!("two runs of the same coupled entry differ at {d}");
    }
    let taken: f64 = a.iter().map(|t| t.rep.water_taken_kg).sum();
    let faces = a.last().unwrap().rep.links;
    eprintln!("{secs} s coupled twice: identical each second; {faces} faces at the end; {taken:.3} kg of the sea taken for the chemistry");
    assert!(faces > 0 && taken > 0.0, "the run touched nothing: {faces} faces, {taken} kg taken");
}

// ───────────────────────── WIRE: the coupled loop ─────────────────────────

/// A slab of the world for the wire's tests: the makeup's limestone to z 16 m (a 4 x 4 x 3 m cave at z 3-6, x and y 8-12, and what `dug` names
/// open), air over it; as the grain store's ground and the coupler's world alike.
struct Slab {
    mk: Arc<Makeup>,
    lime: (crate::world::voxel::Mat, crate::world::makeup::CompId),
    dug: Vec<[usize; 3]>,
}

impl Slab {
    fn at(&self, p: [f64; 3]) -> (crate::world::voxel::Mat, crate::world::makeup::CompId) {
        let c = [p[0].floor() as i64, p[1].floor() as i64, p[2].floor() as i64];
        let cave = (3..6).contains(&c[2]) && (8..12).contains(&c[0]) && (8..12).contains(&c[1]);
        let dug = self.dug.iter().any(|d| [d[0] as i64, d[1] as i64, d[2] as i64] == c);
        if p[2] >= 16.0 || cave || dug {
            (crate::world::voxel::AIR, self.mk.fixed(crate::world::voxel::AIR))
        } else {
            self.lime
        }
    }
}

impl crate::world::grain::Ground for Slab {
    fn makeup(&self) -> &Makeup {
        &self.mk
    }
    fn domain(&self) -> crate::world::grain::Domain {
        // the store's regions are 1024 m (`grain::Cfg::region_l` 10): the slab's world is one region
        crate::world::grain::Domain::of_metres([0.0, 0.0, -512.0], [1024.0, 1024.0, 512.0])
    }
    fn top_level(&self) -> i8 {
        10
    }
    fn world_id(&self) -> u64 {
        0x5eed_0022
    }
    fn sample(&self, p: [f64; 3]) -> (crate::world::voxel::Mat, crate::world::makeup::CompId) {
        self.at(p)
    }
}

/// The makeup's own limestone (the most calcite of its solid compositions).
fn lime_of(mk: &Makeup) -> (crate::world::voxel::Mat, crate::world::makeup::CompId) {
    use crate::world::makeup::Mineral;
    let id = (0..mk.comps.len())
        .filter(|&i| crate::world::voxel::is_solid(mk.comps[i].mat))
        .max_by(|&a, &b| mk.comps[a].mineral(Mineral::Phase(Phase::Calcite)).total_cmp(&mk.comps[b].mineral(Mineral::Phase(Phase::Calcite))).then(b.cmp(&a)))
        .unwrap() as crate::world::makeup::CompId;
    (mk.comp(id).mat, id)
}

/// The slab's ground water: every rock cell's pores (porosity `phi`, conductivity `k`) full to the table at `table_z`, the west half the makeup's
/// column `cw`'s water, the east half `ce`'s.
fn slab_seed(l: &crate::world::liquid::Liquids, phi: f64, k_m_s: f64, table_z: f64, cw: u32, ce: u32) -> Vec<crate::world::makeup::SeedCell> {
    use crate::world::makeup::SeedCell;
    let r = l.region;
    let [nx, ny, nz] = r.n;
    let mut out = vec![SeedCell::NONE; nx * ny * nz];
    let cap = phi * r.h * r.h * r.h * 1000.0;
    for k in 0..nz {
        for j in 0..ny {
            for i in 0..nx {
                let x = l.cell(i, j, k);
                if l.solid[x] == 0 {
                    continue;
                }
                let share = ((table_z - (r.z0 + k as f64 * r.h)) / r.h).clamp(0.0, 1.0);
                out[x] = SeedCell {
                    saturation: share as f32,
                    porosity: phi as f32,
                    water_kg: (share * cap) as f32,
                    head_m: table_z as f32,
                    permeability_m2: 0.0,
                    pores: u8::from(share > 0.0),
                    h2o_kg: share * cap,
                    cap_h2o_kg: cap,
                    conductivity_m_s: k_m_s as f32,
                    column: if i < nx / 2 { cw } else { ce },
                };
            }
        }
    }
    out
}

/// The wire's test scene: the slab's cave below a table at 13 m held at the region's sides, the chemistry over the makeup's limestone.
fn wired_cave(mk: Arc<Makeup>) -> (super::wire::Wire, Arc<Slab>) {
    use crate::world::liquid::ground::Ground as GroundWater;
    use crate::world::liquid::{props::Ambient, Liquids, Region};
    let s = crate::world::settings::Settings::of(22);
    let a = Ambient::of_world(&s, false);
    let n = [20, 20, 20];
    let mut l = Liquids::new(Region { x0: 0.0, y0: 0.0, z0: 0.0, h: 1.0, n }, a, Melt::of_oxides(tube::reference_oxides(), 2800.0));
    let lime = lime_of(&mk);
    let slab = Arc::new(Slab { mk: mk.clone(), lime, dug: (6..16).map(|k| [9, 9, k]).collect() });
    for k in 0..16 {
        for j in 0..20 {
            for i in 0..20 {
                let cave = (3..6).contains(&k) && (8..12).contains(&i) && (8..12).contains(&j);
                if !cave {
                    let c = l.cell(i, j, k);
                    l.solid[c] = lime.0;
                }
            }
        }
    }
    let (cw, ce) = (mk.column_of(150_000.0, 150_000.0).unwrap_or(0), mk.column_of(150_200.0, 150_000.0).unwrap_or(1));
    let seed = slab_seed(&l, 0.2, 2.0e-5, 13.0, cw, ce);
    let mut gr = GroundWater::seed(&l, &seed);
    for j in 0..20 {
        for i in 0..20 {
            if i == 0 || j == 0 || i == 19 || j == 19 {
                gr.held[j * 20 + i] = Some(13.0);
            }
        }
    }
    let mut air = air22();
    air.wind_m_s = 0.0;
    let r = React::new(Cfg { h: 1.0, grain_m: 1.0e-3 }, air, Arc::new(Overlay::over(mk.clone())));
    let sl = slab.clone();
    let world: Arc<dyn Fn([f64; 3]) -> (crate::world::voxel::Mat, crate::world::makeup::CompId) + Send + Sync> = Arc::new(move |p| sl.at(p));
    let cp = super::hook::Coupler::new(mk.clone(), world);
    let mut r = r;
    r.heat.props = Some(cp.heat_props(l.region));
    (super::wire::Wire::new(l, gr, r, cp, mk), slab)
}

/// Run the wire's cave: sealed for `sealed` ticks, the shaft dug, open for `open` ticks with rain; the books checked at every tick.
fn run_wired_cave(w: &mut super::wire::Wire, sealed: usize, open: usize) -> Vec<String> {
    use crate::world::liquid::ground::SteadyRain;
    let mut log = Vec::new();
    for t in 0..sealed {
        w.tick(20.0, 0.5, None);
        if let Err(e) = w.books().check() {
            panic!("sealed tick {t}: {e}");
        }
    }
    log.push(format!("sealed {:.1} h: cave water {:.2} m3; ground water to the liquid {} g; bodies {}", w.time_s / 3600.0, (3..6).flat_map(|k| (8..12).flat_map(move |j| (8..12).map(move |i| [i, j, k]))).map(|c| w.l.grams(c[0], c[1], c[2]).0).sum::<i64>() as f64 / 1e6, w.books().ground_to_liquid_g, w.r.bodies.len()));
    let mut pore = 0;
    let mut dug_rocks = 0;
    for k in (6..16).rev() {
        let (g, rk) = w.dig([9, 9, k]).expect("rock dug");
        pore += g;
        dug_rocks += usize::from(rk.is_some());
    }
    w.books().check().unwrap_or_else(|e| panic!("after the dig: {e}"));
    log.push(format!("dug the shaft: {pore} g of pore water let out, {dug_rocks} rocks the chemistry ran taken out"));
    // judgment: 10 mm/h of rain (a heavy shower) on the open top
    let rain = SteadyRain(10.0 / 3600.0);
    for t in 0..open {
        w.tick(20.0, 0.5, Some(&rain));
        if let Err(e) = w.books().check() {
            panic!("open tick {t}: {e}");
        }
    }
    log
}

/// The coupled loop's books are exact at every tick: the liquid's water, the ground's per column, the makeup's draw, the chemistry's moles (its bodies
/// taking the columns' own ground water as it seeps into the cave, the walls dissolving); rain splits exactly; what the chemistry made goes into the
/// grain store as the makeup's own compositions and comes back from its save.
#[test]
fn wired_books_are_exact_through_seeps_digs_rain_and_dissolving_walls() {
    use crate::world::grain::Grain;
    let mk = Arc::new(mk22());
    let (mut w, slab) = wired_cave(mk.clone());
    // WIRE v3: 240 open ticks (v2: 60). The layered ground drains the rock beside the cave first, so in v2's 60 ticks only 10.7 t of the columns'
    // water came in, too little for one whole mole of their carbon (8.4e-7 by mass); the year then had no DIC to dissolve calcite with. In 240
    // ticks 25.9 t comes, and the asserts are v2's.
    let log = run_wired_cave(&mut w, 60, 240);
    for x in &log {
        eprintln!("{x}");
    }
    let b = w.books();
    eprintln!("{b:?}");
    eprintln!("ledger: calcite net {} mol, ground in H {} mol, out H {} mol; bodies {}; walls {}", w.r.ledger.calcite_net_mol, b.react_ground_in_h_mol, b.react_ground_out_h_mol, w.r.bodies.len(), w.r.rocks.len());
    for c in w.gr.book.columns() {
        if let Some(fl) = mk.fluid_of(c, crate::world::makeup::Pores::Fresh) {
            let wb = super::book::WaterBook::of_fluid(fl, 1000.0);
            eprintln!("  column {c}'s ground water: {} dissolved {:.2e}, Ca {:.3e} C {:.3e} (mass fractions); a tonne's book Ca {} C {} mol", fl.name, fl.dissolved, fl.el[i(El::Ca)], fl.el[i(El::C)], wb.el[i(El::Ca)], wb.el[i(El::C)]);
        }
    }
    for bd in &w.r.bodies {
        let v = WaterView::of(bd);
        eprintln!("  body {}: {:.1} t, pH {:.2}, Ca {:.4} mmol/kg, DIC {:.4} mmol/kg, pCO2 {:.0} uatm, pwp {:?}, open {:.1} m2", bd.name, bd.book.kg() / 1e3, v.ph, v.ions.ca * 1e3, v.dic * 1e3, v.p_co2_atm * 1e6, v.pwp, bd.open_m2);
    }
    assert!(b.ground_to_liquid_g > 10_000_000, "the cave took ground water: {} g", b.ground_to_liquid_g);
    assert!(b.makeup_drawn_g != 0 && b.makeup_drawn_g == b.ground_drawn_g, "the makeup's draw is the ground's");
    assert!(b.rain_fallen_g > 0 && b.rain_liquid_g + b.rain_pores_g == b.rain_fallen_g);
    // the bodies took the ground water as its column's (2 mol H a mole of water, the solutes' own besides)
    let h2o_mol = b.flows_in_g as f64 / m_h2o();
    assert!(b.react_ground_in_h_mol as f64 >= 1.99 * h2o_mol && (b.react_ground_in_h_mol as f64) < 2.05 * h2o_mol, "ground water's H {} mol for {h2o_mol:.0} mol of water", b.react_ground_in_h_mol);
    // a year on (the chemistry over the same contacts: the hours' fractions of a mole are carried, not booked): the walls dissolve into the water
    let links = w.cp.last_links.clone();
    let steps = w.r.fast_forward(&links, 1.0, 600.0, 3.0e6);
    w.books().check().expect("books after the year");
    let v = WaterView::of(&w.r.bodies[0]);
    eprintln!("a year on ({steps} steps): calcite net {} mol dissolved; the water pH {:.2}, Ca {:.4} mmol/kg, pCO2 {:.0} uatm", w.r.ledger.calcite_net_mol, v.ph, v.ions.ca * 1e3, v.p_co2_atm * 1e6);
    assert!(w.r.ledger.calcite_net_mol > 0, "the cave's water dissolves its limestone walls");
    // what the chemistry made, into the grain store and back from its save
    let mut g = Grain::with_ground(Slab { mk: mk.clone(), lime: slab.lime, dug: slab.dug.clone() });
    let placed = w.commit_to_grain(&mut g);
    assert!(!placed.is_empty(), "the walls changed");
    let saved = g.save_all();
    let mut g2 = Grain::with_ground(Slab { mk: mk.clone(), lime: slab.lime, dug: slab.dug.clone() });
    for (_, bytes) in &saved {
        g2.load_region(bytes).expect("loads");
    }
    for &(at, id, _) in &placed {
        let (lo, hi) = super::wire::cell_box(&w.l, at);
        let p = [(lo[0] + hi[0]) / 2.0, (lo[1] + hi[1]) / 2.0, (lo[2] + hi[2]) / 2.0];
        assert_eq!(g.sample(p, 0).comp, id, "placed at {at:?}");
        assert_eq!(g2.sample(p, 0).comp, id, "saved and loaded at {at:?}");
        assert!(mk.made_ids().contains(&id), "a composition made in play (the makeup's own): {id}");
    }
    eprintln!("committed {} cells into the grain store, saved in {} regions ({} bytes), loaded back the same; made compositions {}", placed.len(), saved.len(), saved.iter().map(|x| x.1.len()).sum::<usize>(), mk.made_len());
    w.books().check().expect("books after the commit");
}

/// Two runs of the coupled loop come to the same bits.
#[test]
fn wired_runs_repeat_to_the_bit() {
    use crate::world::liquid::ground::SteadyRain;
    let mk = Arc::new(mk22());
    // two wires in step, compared part by part at every tick (the first tick they part names what parted)
    let (mut a, _) = wired_cave(mk.clone());
    let (mut b, _) = wired_cave(Arc::new(mk22()));
    assert_eq!(a.digest_parts(), b.digest_parts(), "at the start");
    let rain = SteadyRain(10.0 / 3600.0);
    for t in 0..40 {
        if t == 20 {
            for k in (6..16).rev() {
                a.dig([9, 9, k]);
                b.dig([9, 9, k]);
            }
        }
        let rn: Option<&dyn crate::world::liquid::ground::RainIn> = if t >= 20 { Some(&rain) } else { None };
        a.tick(20.0, 0.5, rn);
        b.tick(20.0, 0.5, rn);
        assert_eq!(a.digest_parts(), b.digest_parts(), "tick {t}: [liquid, ground, rocks, bodies]");
    }
    eprintln!("digests {:016x} {:016x}", a.digest(), b.digest());
}

/// The coupled loop's digest, for the same run on 1 and on N threads: run it under `taskset -c 0` and `taskset -c 0-9` and compare the lines
/// (`liquid::par` sizes its pool by the threads the process may use).
#[test]
#[ignore]
fn wired_digest_for_thread_counts() {
    let mk = Arc::new(mk22());
    let (mut w, _) = wired_cave(mk);
    run_wired_cave(&mut w, 20, 20);
    eprintln!("WIRE DIGEST threads {}: {:016x}", std::thread::available_parallelism().map(|n| n.get()).unwrap_or(0), w.digest());
}

/// WIRE scout: seed 22's dry cave pieces under the makeup's table (roof under the table by the most, within 30 m of the ground), and its springs fed
/// from upslope.
#[test]
#[ignore]
fn wire_scout_seed22() {
    let vox = voxels22();
    let mk = mk22();
    {
        let (x, y) = (138_500.0, 150_500.0);
        let col = vox.column(x, y, true);
        for &(b, t, wet) in &col.voids {
            let w = mk.water_at(&vox, x, y, b - 0.5);
            let id = mk.comp_in(vox.mat_in(&col, b - 0.5), x, y, b - 0.5, col.ground - b + 0.5, crate::world::makeup::wet_of_column(&col));
            eprintln!("film cave void {b:.1}-{t:.1} wet {wet}, ground {:.1}: under its floor {} calcite {:.2}, table {:.1}, porosity {:.3}, K {:.2e}", col.ground, mk.comp(id).name, mk.comp(id).mineral(crate::world::makeup::Mineral::Phase(Phase::Calcite)), w.head_m, w.porosity, w.conductivity_m_s);
        }
    }
    let mut c = Vec::new();
    let mut n = [0usize; 6];
    let mut carb_all = Vec::new();
    for (pi, p) in vox.caves.iter().enumerate() {
        for (si, g) in p.segs.iter().enumerate().step_by(7) {
            n[0] += 1;
            let m = [(g.a[0] + g.b[0]) / 2.0, (g.a[1] + g.b[1]) / 2.0, (g.a[2] + g.b[2]) / 2.0];
            let col = vox.column(m[0], m[1], true);
            let Some(&(b, t, wet)) = col.voids.iter().find(|v| v.0 <= m[2] + 0.5 && v.1 >= m[2] - 0.5) else { continue };
            n[1] += 1;
            if wet {
                continue;
            }
            n[2] += 1;
            if col.ground < 2.0 || col.ground - b > 90.0 {
                continue;
            }
            n[3] += 1;
            // the water in the rock over the roof (the void itself holds none of the ground's)
            let w = mk.water_at(&vox, m[0], m[1], t + 0.5);
            if !w.head_m.is_finite() {
                continue;
            }
            n[4] += 1;
            // carbonate: the rock's carbon as calcite's share (calcite is 12.0 % C by mass)
            let cal = mk.comp(mk.comp_in(vox.mat_in(&col, t + 0.5), m[0], m[1], t + 0.5, col.ground - t - 0.5, crate::world::makeup::wet_of_column(&col))).el[i(El::C)] / 0.12;
            if cal > 0.33 && col.ground - b < 60.0 && w.head_m > t + 1.0 && w.porosity > 0.0 {
                carb_all.push((w.head_m - t, m, b, t, col.ground, w.porosity, w.conductivity_m_s, cal));
            }
            if col.ground - b > 26.0 || w.porosity < 0.01 || w.conductivity_m_s < 1.0e-7 {
                continue;
            }
            n[5] += 1;
            let cal = mk.comp(mk.comp_in(vox.mat_in(&col, t + 0.5), m[0], m[1], t + 0.5, col.ground - t - 0.5, crate::world::makeup::wet_of_column(&col))).mineral(crate::world::makeup::Mineral::Phase(Phase::Calcite));
            c.push((w.head_m - t, pi, si, m, b, t, col.ground, w.head_m, w.porosity, w.conductivity_m_s, g.w, g.h, cal));
        }
    }
    eprintln!("pieces sampled {}, with a void at their middle {}, dry {}, land within 90 m {}, a table {}, within 26 m with pores 1 % and K 1e-7 {}", n[0], n[1], n[2], n[3], n[4], n[5]);
    carb_all.sort_by(|a, b| b.0.total_cmp(&a.0));
    eprintln!("carbonate-roofed dry pieces under the table by 2 m, floor within 40 m of the ground: {}", carb_all.len());
    for x in carb_all.iter().take(8) {
        eprintln!("  carb at ({:.0}, {:.0}, {:.1}): void {:.1}-{:.1}, ground {:.1}, {:.1} m of table over the roof; porosity {:.4}, K {:.2e}; calcite {:.2}", x.1[0], x.1[1], x.1[2], x.2, x.3, x.4, x.0, x.5, x.6, x.7);
    }
    let carb: Vec<_> = c.iter().filter(|x| x.12 > 0.33).collect();
    eprintln!("of them in a rock a third calcite or more: {}", carb.len());
    for x in carb.iter().take(5) {
        eprintln!("carbonate piece {}/{} at ({:.0}, {:.0}, {:.1}): void {:.1}-{:.1}, ground {:.1}, table {:.1} ({:.1} over the roof); porosity {:.3}, K {:.2e} m/s; calcite {:.2}", x.1, x.2, x.3[0], x.3[1], x.3[2], x.4, x.5, x.6, x.7, x.0, x.8, x.9, x.12);
    }
    c.sort_by(|a, b| b.0.total_cmp(&a.0));
    eprintln!("{} dry cave pieces under the table within 90 m of the ground (of {} pieces), {} with the table over the roof by 2 m or more", c.len(), vox.caves.iter().map(|p| p.segs.len()).sum::<usize>(), c.iter().filter(|x| x.0 > 2.0).count());
    for x in c.iter().take(15) {
        eprintln!("piece {}/{} at ({:.0}, {:.0}, {:.1}): void {:.1}-{:.1}, ground {:.1}, table {:.1} ({:.1} over the roof); porosity {:.3}, K {:.2e} m/s; tube {:.1} x {:.1}; calcite {:.2}", x.1, x.2, x.3[0], x.3[1], x.3[2], x.4, x.5, x.6, x.7, x.0, x.8, x.9, x.10, x.11, x.12);
    }
    let mut s = mk.springs();
    s.retain(|x| x.column.is_some() && x.lateral_m3_yr > 0.0 && x.ground_m > 2.0);
    s.sort_by(|a, b| b.lateral_m3_yr.total_cmp(&a.lateral_m3_yr));
    eprintln!("{} springs fed from upslope", s.len());
    for x in s.iter().take(8) {
        let g = vox.ground_m(x.x_m, x.y_m);
        eprintln!("spring {:?} at ({:.0}, {:.0}): ground {:.1} (the voxels' {:.1}), head {:.1}, {:.2} L/s, upslope {:.0} m3/yr, own recharge {:.0} m3/yr, column {:?}", x.cell, x.x_m, x.y_m, x.ground_m, g, x.head_m, x.discharge_l_s, x.lateral_m3_yr, x.local_recharge_m3_yr, x.column);
    }
}

const WIRE_OUT: &str = "target/experiments/wire";

fn wire_note(path: &str, text: &str) {
    let _ = std::fs::create_dir_all(WIRE_OUT);
    std::fs::write(format!("{WIRE_OUT}/{path}"), text).expect("written");
    eprintln!("{text}");
}

/// Seed 22's own world coupled over a region: the liquids from the voxels, the ground's water the makeup bakes (`Makeup::seed_water`), the chemistry
/// over the makeup's compositions (`world_fn`). `seal`: open cells on the region's sides under the ground less a metre are closed (judgment: the
/// passage beyond the region is shut, so the air a cave holds stays in it); the world reads such a cell as the rock under it.
fn wire_world(vox: &Arc<crate::world::voxel::Voxels>, mk: &Arc<Makeup>, region: crate::world::liquid::Region, sea_air: bool, seal: bool) -> super::wire::Wire {
    use crate::world::liquid::ground::Ground as GroundWater;
    use crate::world::liquid::{props::Ambient, Liquids};
    let s = crate::world::settings::Settings::of(22);
    let amb = Ambient::of_world(&s, sea_air);
    let mut l = Liquids::from_world(vox, region, amb, Melt::of_oxides(tube::reference_oxides(), 2800.0));
    let base = world_fn(vox.clone(), mk.clone());
    let [nx, ny, nz] = region.n;
    let h = region.h;
    let mut sealed: std::collections::HashSet<[usize; 3]> = Default::default();
    if seal {
        for k in 0..nz {
            for j in 0..ny {
                for i in 0..nx {
                    if !(i == 0 || j == 0 || i == nx - 1 || j == ny - 1) {
                        continue;
                    }
                    let c = l.cell(i, j, k);
                    let (x, y, z) = (region.x0 + (i as f64 + 0.5) * h, region.y0 + (j as f64 + 0.5) * h, region.z0 + (k as f64 + 0.5) * h);
                    if l.solid[c] == 0 && z < vox.ground_m(x, y) - 1.0 {
                        let mut zz = z;
                        let mut m = base([x, y, zz]);
                        while !crate::world::voxel::is_solid(m.0) && zz > z - 64.0 {
                            zz -= h;
                            m = base([x, y, zz]);
                        }
                        if crate::world::voxel::is_solid(m.0) {
                            l.solid[c] = m.0;
                            sealed.insert([i, j, k]);
                        }
                    }
                }
            }
        }
    }
    let seed = mk.seed_water(vox, &region);
    let gr = GroundWater::seed(&l, &seed);
    let world: Arc<dyn Fn([f64; 3]) -> (crate::world::voxel::Mat, crate::world::makeup::CompId) + Send + Sync> = if sealed.is_empty() {
        base
    } else {
        let r0 = region;
        Arc::new(move |p: [f64; 3]| {
            let c = [((p[0] - r0.x0) / r0.h).floor(), ((p[1] - r0.y0) / r0.h).floor(), ((p[2] - r0.z0) / r0.h).floor()];
            if c.iter().all(|&v| v >= 0.0) && sealed.contains(&[c[0] as usize, c[1] as usize, c[2] as usize]) {
                let mut zz = p[2];
                let mut m = base([p[0], p[1], zz]);
                while !crate::world::voxel::is_solid(m.0) && zz > p[2] - 64.0 {
                    zz -= r0.h;
                    m = base([p[0], p[1], zz]);
                }
                m
            } else {
                base(p)
            }
        })
    };
    let sea = mk.chem.sea.clone().expect("sea");
    let mut air = Air::of_world(&s, Some(&sea));
    air.wind_m_s = 0.0; // judgment: still air (in a cave; over the pools)
    let mut r = React::new(Cfg { h, grain_m: 1.0e-3 }, air, Arc::new(Overlay::over(mk.clone())));
    let cp = super::hook::Coupler::new(mk.clone(), world);
    r.heat.props = Some(cp.heat_props(region));
    super::wire::Wire::new(l, gr, r, cp, mk.clone())
}

/// The books of a wire as lines for the account, and `check`'s verdict.
fn wire_books_text(w: &super::wire::Wire) -> String {
    let b = w.books();
    let verdict = match b.check() {
        Ok(()) => "every book closes to the gram and the mole".to_string(),
        Err(e) => format!("BOOKS OFF: {e}"),
    };
    format!(
        "  books: liquid water {:.3} t (its ledger {:.3} t); ground water {:.3} t (its book {:.3} t, {} columns off); ground to the liquid {} g by the ground, {} g by the liquid; rain fallen {} g = pores {} g + liquid {} g (liquid's ledger {} g); the makeup's draw {} g, the ground's {} g ({} columns off); chemistry moles moved {}; ground water into the bodies {} mol H (out {} mol H) for {} g in, {} g out\n  {verdict}\n",
        b.liquid_mg as f64 / 1e9,
        b.liquid_expected_mg as f64 / 1e9,
        b.ground_g as f64 / 1e6,
        b.ground_expected_g as f64 / 1e6,
        b.ground_columns_off,
        b.ground_to_liquid_g,
        b.liquid_from_ground_g,
        b.rain_fallen_g,
        b.rain_pores_g,
        b.rain_liquid_g,
        b.liquid_rain_g,
        b.makeup_drawn_g,
        b.ground_drawn_g,
        b.draw_columns_off,
        if b.react == b.react0 { "none".to_string() } else { format!("{:?}", (0..N_EL).map(|i| b.react[i] - b.react0[i]).collect::<Vec<_>>()) },
        b.react_ground_in_h_mol,
        b.react_ground_out_h_mol,
        b.flows_in_g,
        b.flows_out_g
    )
}

/// An x-z section of a wire at row `j`: rock grey (blue-tinted by the share of its pores the ground water fills; brown where the chemistry runs it),
/// open water blue, air near black; the ground's table a pale line; `mark` cells outlined red.
fn wire_section(w: &super::wire::Wire, j: usize, path: &str, title: &str, mark: &[[usize; 3]]) {
    use super::png::{text, Img};
    let [nx, _, nz] = w.l.region.n;
    let sc = (900 / nx).clamp(4, 12);
    let mut img = Img::new(nx * sc, nz * sc + 56, [18, 18, 22]);
    for k in 0..nz {
        for i in 0..nx {
            let yk = nz - 1 - k;
            let rock = super::hook::LiquidSim::is_rock(&w.l, [i, j, k]);
            let (wg, lg) = w.l.grams(i, j, k);
            let col = if rock {
                let cap = w.gr.cell_capacity(i, j, k).max(1) as f64;
                let f = (w.gr.cell_grams(i, j, k) as f64 / cap).clamp(0.0, 1.0);
                if w.r.rocks.contains_key(&[i as i32, j as i32, k as i32]) {
                    [(120.0 - 30.0 * f) as u8, (98.0 - 10.0 * f) as u8, (80.0 + 30.0 * f) as u8]
                } else {
                    [(100.0 - 50.0 * f) as u8, (98.0 - 30.0 * f) as u8, (94.0 + 20.0 * f) as u8]
                }
            } else if lg > 0 {
                [200, 90, 30]
            } else if wg > 0 {
                let (fw, _, _) = w.l.fills(i, j, k);
                let f = fw.clamp(0.0, 1.0);
                [(30.0 + 10.0 * (1.0 - f)) as u8, (60.0 + 20.0 * (1.0 - f)) as u8, (110.0 + 40.0 * f) as u8]
            } else {
                [18, 18, 22]
            };
            img.block(i, yk, sc, col);
            if mark.contains(&[i, j, k]) {
                for d in 0..sc {
                    img.set(i * sc + d, yk * sc, [190, 70, 60]);
                    img.set(i * sc + d, yk * sc + sc - 1, [190, 70, 60]);
                    img.set(i * sc, yk * sc + d, [190, 70, 60]);
                    img.set(i * sc + sc - 1, yk * sc + d, [190, 70, 60]);
                }
            }
        }
        // the ground's table over the column
    }
    let r = w.l.region;
    for i in 0..nx {
        if let Some(hd) = w.gr.head(j * nx + i) {
            let z = (hd - r.z0) / r.h;
            if z > 0.0 && z < nz as f64 {
                let y = ((nz as f64 - z) * sc as f64) as usize;
                for d in 0..sc {
                    img.set(i * sc + d, y.min(nz * sc - 1), [200, 196, 150]);
                }
            }
        }
    }
    text(&mut img, 4, nz * sc + 6, 2, [200, 200, 190], title);
    text(&mut img, 4, nz * sc + 22, 2, [160, 160, 150], "ROCK GREY, BLUER THE FULLER ITS PORES; BROWN: THE CHEMISTRY RUNS IT; WATER BLUE");
    text(&mut img, 4, nz * sc + 38, 2, [160, 160, 150], "PALE LINE: THE GROUND'S TABLE; RED: DUG");
    img.save(std::path::Path::new(&format!("{WIRE_OUT}/{path}"))).unwrap();
}

/// A line chart of series over time (each its colour), with a dashed level.
fn wire_chart(path: &str, title: &str, series: &[(&str, [u8; 3], Vec<(f64, f64)>)], level: Option<(f64, &str)>) {
    use super::png::{text, Img};
    let (w, h) = (900usize, 420usize);
    let mut img = Img::new(w, h + 40 + 16 * series.len(), [18, 18, 22]);
    // `level`: a dashed vertical line at a time (the dig)
    let pts: Vec<(f64, f64)> = series.iter().flat_map(|s| s.2.iter().copied()).collect();
    let (t0, t1) = (pts.iter().map(|p| p.0).fold(f64::INFINITY, f64::min), pts.iter().map(|p| p.0).fold(f64::NEG_INFINITY, f64::max));
    let (y0, y1) = (pts.iter().map(|p| p.1).fold(f64::INFINITY, f64::min), pts.iter().map(|p| p.1).fold(f64::NEG_INFINITY, f64::max));
    let (y0, y1) = (y0 - 0.05 * (y1 - y0).max(1e-9), y1 + 0.05 * (y1 - y0).max(1e-9));
    let px = |t: f64| (40.0 + (t - t0) / (t1 - t0).max(1e-9) * (w as f64 - 60.0)) as usize;
    let py = |y: f64| (h as f64 - 20.0 - (y - y0) / (y1 - y0) * (h as f64 - 40.0)) as usize;
    for x in 40..w - 20 {
        img.set(x, h - 20, [90, 90, 96]);
    }
    for y in 20..h - 20 {
        img.set(40, y, [90, 90, 96]);
    }
    if let Some((lv, _)) = level {
        for y in (20..h - 20).step_by(6) {
            for d in 0..3 {
                img.set(px(lv), y + d, [200, 196, 150]);
            }
        }
    }
    for (_, c, s) in series {
        for p in s.windows(2) {
            let n = 40;
            for q in 0..=n {
                let u = q as f64 / n as f64;
                let (t, y) = (p[0].0 + u * (p[1].0 - p[0].0), p[0].1 + u * (p[1].1 - p[0].1));
                img.set(px(t), py(y), *c);
                img.set(px(t), py(y) + 1, *c);
            }
        }
    }
    text(&mut img, 4, 4, 2, [200, 200, 190], title);
    text(&mut img, 44, h - 14, 1, [160, 160, 150], &format!("T {t0:.2} TO {t1:.2}; Y {y0:.2} TO {y1:.2}"));
    for (n, (name, c, _)) in series.iter().enumerate() {
        text(&mut img, 4, h + 8 + 16 * n, 2, *c, name);
    }
    if let Some((lv, name)) = level {
        text(&mut img, 500, h + 8, 2, [200, 196, 150], &format!("DASHED: {name} {lv:.2}"));
    }
    img.save(std::path::Path::new(&format!("{WIRE_OUT}/{path}"))).unwrap();
}

/// WIRE G2 on seed 22: three scenes where the air, the water, the rock, the heat and the chemistry trade through the same books (`react::wire`).
/// `WIRE_SCENES` picks them (default `cave,spring,lava`). Writes target/experiments/wire/.
#[test]
#[ignore]
fn demo_wired_seed22() {
    let scenes = std::env::var("WIRE_SCENES").unwrap_or_else(|_| "cave,spring,lava".into());
    let vox = Arc::new(voxels22());
    let mk = Arc::new(mk22());
    // WIRE v3: the compositions read the sub-cell table under these voxels (`attach_voxels`), as the seed does
    mk.attach_voxels(vox.clone());
    let threads = std::thread::available_parallelism().map(|n| n.get()).unwrap_or(0);
    if scenes.contains("cave") {
        wire_cave_scene(&vox, &mk, threads);
    }
    if scenes.contains("spring") {
        wire_spring_scene(&vox, &mk, threads);
    }
    if scenes.contains("lava") {
        wire_lava_scene(&vox, &mk, threads);
    }
}

fn wire_cave_scene(vox: &Arc<crate::world::voxel::Voxels>, mk: &Arc<Makeup>, threads: usize) {
    use crate::world::liquid::ground::SteadyRain;
    use crate::world::liquid::Region;
    let wall = std::time::Instant::now();
    // the dry cave piece whose roof the makeup's table stands highest over, within 26 m of the ground
    let mut best: Option<(f64, [f64; 3], f64, f64, f64, f64)> = None;
    let world = world_fn(vox.clone(), mk.clone());
    for p in &vox.caves {
        for g in p.segs.iter().step_by(7) {
            let m = [(g.a[0] + g.b[0]) / 2.0, (g.a[1] + g.b[1]) / 2.0, (g.a[2] + g.b[2]) / 2.0];
            let col = vox.column(m[0], m[1], true);
            let Some(&(b, t, wet)) = col.voids.iter().find(|v| v.0 <= m[2] && v.1 >= m[2]) else { continue };
            if wet || col.ground < 2.0 || col.ground - b > 30.0 || g.w > 14.0 {
                continue;
            }
            let wa = mk.water_at(vox, m[0], m[1], t + 0.5);
            // pores with water to give (judgment: 0.2 % porosity, 1e-8 m/s) under 5 m of table, in a carbonate roof (judgment: its carbon a third
            // of calcite's 12.0 % or more)
            if !wa.head_m.is_finite() || wa.head_m < t + 5.0 || wa.porosity < 0.002 || wa.conductivity_m_s < 1.0e-8 {
                continue;
            }
            let (_, id) = world([m[0], m[1], t + 0.5]);
            if mk.comp(id).el[i(El::C)] / 0.12 < 0.33 {
                continue;
            }
            // the most water the roof can give: porosity x conductivity x the table over it
            let score = wa.porosity * wa.conductivity_m_s * (wa.head_m - t);
            if best.map_or(true, |x| score > x.0) {
                best = Some((score, m, b, t, col.ground, wa.head_m));
            }
        }
    }
    let (_, m, b, t, ground, head) = best.expect("a dry cave in carbonate under the table");
    let over = head - t;
    let (nx, ny) = (40usize, 40usize);
    let z0 = (b - 3.0).floor();
    let mut gmax: f64 = ground;
    for dj in [-20.0, 0.0, 19.0] {
        for di in [-20.0, 0.0, 19.0] {
            gmax = gmax.max(vox.ground_m(m[0] + di, m[1] + dj));
        }
    }
    let nz = ((gmax - z0).ceil() as usize + 4).min(48);
    let region = Region { x0: (m[0] - 20.0).floor(), y0: (m[1] - 20.0).floor(), z0, h: 1.0, n: [nx, ny, nz] };
    let mut w = wire_world(vox, mk, region, false, true);
    let (ci, cj) = (20usize, 20usize);
    // the cave's cells: open cells under the ground less a metre
    let cave: Vec<[usize; 3]> = (0..nz)
        .flat_map(|k| (0..ny).flat_map(move |j| (0..nx).map(move |i| [i, j, k])))
        .filter(|c| {
            let z = region.z0 + c[2] as f64 + 0.5;
            !super::hook::LiquidSim::is_rock(&w.l, *c) && z < vox.ground_m(region.x0 + c[0] as f64 + 0.5, region.y0 + c[1] as f64 + 0.5) - 1.0
        })
        .collect();
    let cave_m3 = |w: &super::wire::Wire| cave.iter().map(|c| w.l.grams(c[0], c[1], c[2]).0).sum::<i64>() as f64 / 1e6;
    let col = mk.column_of(m[0], m[1]);
    let rec = col.and_then(|c| mk.chem.cols[c as usize].water).map(|x| x.recharge_m_yr).unwrap_or(0.0);
    let wa = mk.water_at(vox, m[0], m[1], t + 0.5);
    let mut log = format!(
        "A CAVE UNDER THE TABLE FLOODS WHEN A DIG OPENS IT, seed 22 (WIRE)\nthe dry cave piece at ({:.0}, {:.0}), its void {b:.1} to {t:.1} m, the ground {ground:.1} m; the makeup's table there {head:.1} m ({over:.1} m over the roof), porosity {:.3}, K {:.2e} m/s, column {col:?}\nregion {:?} at ({}, {}, {}), 1 m cells; {} open cells of the cave in it ({:.0} m3); the passages at the region's sides shut (judgment: the air the cave holds stays in it)\nthe ground's water seeded from the makeup: {:.1} t in {} columns; {threads} threads\n",
        m[0], m[1], wa.porosity, wa.conductivity_m_s, region.n, region.x0, region.y0, region.z0, cave.len(), cave.len() as f64, w.gr.total_g() as f64 / 1e6, w.gr.book.columns().len()
    );
    let mut s_cave = Vec::new();
    let mut s_ground = Vec::new();
    // sealed: the cave takes what water its air lets in
    let (gdt, lsec) = (120.0, 1.0);
    for n in 0..240 {
        w.tick(gdt, lsec, None);
        if n % 10 == 9 {
            s_cave.push((w.time_s / 3600.0, cave_m3(&w)));
            s_ground.push((w.time_s / 3600.0, w.books().ground_to_liquid_g as f64 / 1e6));
        }
    }
    let pockets: Vec<String> = w.gr.pockets.iter().map(|p| format!("{} cells at {:.3} bar", p.cells.len(), p.p_pa / 1e5)).collect();
    log.push_str(&format!("sealed, {:.1} h: the cave holds {:.2} m3 of the ground's water; sealed pockets {pockets:?}; walls the chemistry runs {}, bodies {}\n", w.time_s / 3600.0, cave_m3(&w), w.r.rocks.len(), w.r.bodies.len()));
    log.push_str(&wire_books_text(&w));
    wire_section(&w, cj, "cave-sealed.png", "SEED 22 CAVE UNDER THE TABLE, SEALED, 8 H: X-Z AT ITS MIDDLE", &[]);
    // the dig: a shaft from the ground down to the cave's roof over its middle
    let roof = (0..nz).filter(|&k| cave.contains(&[ci, cj, k])).max();
    let (mut shaft, mut pore, mut rocks_out) = (Vec::new(), 0i64, 0usize);
    if let Some(roof) = roof {
        let top = ((vox.ground_m(region.x0 + ci as f64 + 0.5, region.y0 + cj as f64 + 0.5) - region.z0).floor() as usize).min(nz - 1);
        for k in roof + 1..=top {
            if let Some((g, rk)) = w.dig([ci, cj, k]) {
                pore += g;
                rocks_out += usize::from(rk.is_some());
                shaft.push([ci, cj, k]);
            }
        }
    }
    log.push_str(&format!("dug a shaft of {} cells from the ground to the cave's roof over its middle: {pore} g of pore water let out into it, {rocks_out} cells the chemistry ran taken out\n", shaft.len()));
    let t_dig = w.time_s / 3600.0;
    // open: the rain's share that soaks in (the makeup's recharge at the column, the stand-in for the weather's rain: see WORLD-LIQUID.md)
    let rain = SteadyRain(rec * 1000.0 / (365.25 * 86400.0));
    let cal0 = w.r.ledger.calcite_net_mol;
    for n in 0..720 {
        w.tick(gdt, lsec, Some(&rain));
        if n % 10 == 9 {
            s_cave.push((w.time_s / 3600.0, cave_m3(&w)));
            s_ground.push((w.time_s / 3600.0, w.books().ground_to_liquid_g as f64 / 1e6));
        }
        if n == 179 {
            wire_section(&w, cj, "cave-opened-6h.png", "THE SAME SECTION 6 H AFTER THE DIG", &shaft);
        }
    }
    // WIRE v3: the shaft's water by its volume: up from the cave's roof through the shaft's full cells, the first part-full cell's fill on top (v2 read
    // the highest wet cell of the column: the rain's film on the ground at the shaft's mouth, 128.01 m over a 124.4 m ground). The liquid's own reading
    // at the roof (`water_head`, its pressure) beside it
    let level = roof.map(|roof| {
        let mut z = region.z0 + (roof + 1) as f64;
        for c in &shaft {
            let f = w.l.fills(c[0], c[1], c[2]).0.min(1.0);
            z += f;
            if f < 0.99 {
                break;
            }
        }
        z
    });
    let head_at_roof = roof.and_then(|k| w.l.water_head(ci, cj, k));
    let top_wet = (0..nz).rev().find(|&k| w.l.grams(ci, cj, k).0 > 0).map(|k| region.z0 + k as f64 + w.l.fills(ci, cj, k).0.min(1.0));
    log.push_str(&format!(
        "opened, {:.1} h after the dig: the cave holds {:.2} m3 (of {} m3 open), the shaft's water at {:.2?} m by its volume (the liquid's pressure head at the cave's roof {:.2?} m; the column's highest wet cell {:.2?} m, the ground there {:.2} m), the ground's table beside it {:.2} m; sealed pockets left {}; the walls' carbonate dissolved in the hours {} mol (CaCO3 net, the ledger's); bodies {}, walls run {}\n",
        w.time_s / 3600.0 - t_dig,
        cave_m3(&w),
        cave.len(),
        level,
        head_at_roof,
        top_wet,
        vox.ground_m(region.x0 + ci as f64 + 0.5, region.y0 + cj as f64 + 0.5),
        w.gr.head(cj * nx + ci + 2).unwrap_or(f64::NAN),
        w.gr.pockets.len(),
        w.r.ledger.calcite_net_mol - cal0,
        w.r.bodies.len(),
        w.r.rocks.len()
    ));
    log.push_str(&wire_books_text(&w));
    wire_section(&w, cj, "cave-opened-24h.png", "THE SAME SECTION 24 H AFTER THE DIG", &shaft);
    wire_chart(
        "cave-flooding.png",
        "SEED 22 CAVE: WATER IN IT (M3) AND THE GROUND'S WATER GIVEN (T), BY HOUR",
        &[("CAVE WATER M3", [90, 140, 200], s_cave), ("GROUND WATER TO THE LIQUID T", [200, 150, 80], s_ground)],
        Some((t_dig, "THE DIG, H")),
    );
    // a year on: the cave's water and its walls (the chemistry and its heat run on the same contacts; the liquid and the ground held)
    let links = w.cp.last_links.clone();
    let tt = std::time::Instant::now();
    let steps = w.r.fast_forward(&links, 1.0, 600.0, 3.0e6);
    let calc = w.r.ledger.calcite_net_mol - cal0;
    let wall_m2 = links.iter().map(|x| x.area_m2).sum::<f64>();
    log.push_str(&format!(
        "a year on (the chemistry {steps} steps, {:.1} s; the liquid and the ground water held as they stood): the walls' carbonate dissolved {calc} mol over {wall_m2:.0} m2 of wall in contact = {:.3} mm of wall (calcite 36.9 cm3/mol: the phase table's); bodies {:?}\n",
        tt.elapsed().as_secs_f64(),
        calc as f64 * crate::world::chem::phase::molar_mass(Phase::Calcite) / crate::world::chem::phase::density(Phase::Calcite).unwrap_or(2.71) / 1.0e6 / wall_m2.max(1e-9) * 1000.0,
        w.r.bodies.iter().map(|b| { let v = WaterView::of(b); format!("{} {:.1} t pH {:.2} Ca {:.3} mmol/kg", b.name, b.book.kg() / 1e3, v.ph, v.ions.ca * 1e3) }).collect::<Vec<_>>()
    ));
    log.push_str(&wire_books_text(&w));
    // what the chemistry made, into seed 22's grain store, saved and loaded back
    let mut g = crate::world::grain::Grain::with_ground(crate::world::grain::RealmGround::new(vox.clone(), mk.clone()));
    let placed = w.commit_to_grain(&mut g);
    let saved = g.save_all();
    let mut g2 = crate::world::grain::Grain::with_ground(crate::world::grain::RealmGround::new(vox.clone(), mk.clone()));
    for (_, bytes) in &saved {
        g2.load_region(bytes).expect("the save loads");
    }
    let same = placed
        .iter()
        .filter(|&&(at, id, _)| {
            let (lo, hi) = super::wire::cell_box(&w.l, at);
            let p = [(lo[0] + hi[0]) / 2.0, (lo[1] + hi[1]) / 2.0, (lo[2] + hi[2]) / 2.0];
            g.sample(p, 0).comp == id && g2.sample(p, 0).comp == id
        })
        .count();
    let (gms, lms, rms) = w.costs.per_tick_ms();
    log.push_str(&format!(
        "grain: {} changed walls placed as the makeup's made compositions ({} of them read back the same from the store and from its save: {} regions, {} bytes); net {:.3} kg\ncost per tick ({} ticks): ground {gms:.1} ms, liquid {lms:.1} ms ({lsec} s), chemistry {rms:.1} ms\ndigest {:016x} ({threads} threads)\nwall {:.0} s\n",
        placed.len(),
        same,
        saved.len(),
        saved.iter().map(|x| x.1.len()).sum::<usize>(),
        placed.iter().map(|x| x.2).sum::<f64>(),
        w.costs.ticks,
        w.digest(),
        wall.elapsed().as_secs_f64()
    ));
    log.push_str(&wire_books_text(&w));
    wire_note("cave.txt", &log);
}

/// WATER TABLE v2's spring points of seed 22 (`makeup::spring_points_path_wt2`): (x, y, the map cell, m3/yr), the largest first.
fn wt2_spring_points() -> Vec<(f64, f64, usize, f64)> {
    let txt = std::fs::read_to_string(crate::world::makeup::spring_points_path_wt2(22, 8)).expect("WATER TABLE v2's spring points");
    let mut v: Vec<(f64, f64, usize, f64)> = txt
        .lines()
        .filter(|l| !l.starts_with('#'))
        .map(|l| {
            let f: Vec<&str> = l.split_whitespace().collect();
            (f[0].parse().unwrap(), f[1].parse().unwrap(), f[2].parse().unwrap(), f[3].parse().unwrap())
        })
        .collect();
    v.sort_by(|a, b| b.3.total_cmp(&a.3));
    v
}

/// THE SPRING (WIRE v2): staged at one of WATER TABLE v2's spring points, the first of the largest whose sub-cell table (`Makeup::table_sub`) meets the
/// voxels' ground over 2-70 % of a 128 m box round it (the line where it meets the slope inside the box); the ground's water seeded from the makeup, the rock under the box's
/// floor passing the realm's flow (`Makeup::seed_base_t`), the cell's own recharge as rain; a pit dug where the table is 1-4 m down and pumped dry.
/// WIRE v3: the far boundary's distance the spring scene runs at (the convergence sweep's: see WORLD-LIQUID.md "Ground water").
const WIRE_FAR_M_DEFAULT: f64 = 512.0;

fn wire_spring_scene(vox: &Arc<crate::world::voxel::Voxels>, mk: &Arc<Makeup>, threads: usize) {
    use crate::world::liquid::ground::SteadyRain;
    use crate::world::liquid::Region;
    use crate::world::makeup::aquifer::MeanGround;
    let wall = std::time::Instant::now();
    let (h, nx, ny) = (2.0, 64usize, 64usize);
    let maps = mk.chem.maps.as_ref().expect("the 1 km maps");
    let mut log = String::from("A SPRING AT ONE OF WATER TABLE v2's SPRING POINTS, seed 22 (WIRE v2)\n");
    let mut pick = None;
    for (n, p) in wt2_spring_points().iter().enumerate().take(40) {
        let mut mg = MeanGround::default();
        mg.fill(vox, p.0 - 80.0, p.1 - 80.0, p.0 + 80.0, p.1 + 80.0);
        let Some(ci) = mk.column_of(p.0, p.1) else { continue };
        let (mut wet, mut all) = (0, 0);
        for b in 0..16 {
            for a in 0..16 {
                let (x, y) = (p.0 - 64.0 + (a as f64 + 0.5) * 8.0, p.1 - 64.0 + (b as f64 + 0.5) * 8.0);
                let g = vox.ground_m(x, y);
                if g <= 0.0 {
                    continue;
                }
                all += 1;
                if mk.table_sub(vox, &mg, ci, x, y, g).is_some_and(|t| t.depth_m <= 0.0) {
                    wet += 1;
                }
            }
        }
        let share = wet as f64 / all.max(1) as f64;
        log.push_str(&format!("  spring point #{n} ({:.0}, {:.0}), {:.2e} m3/yr: the sub-cell table at the ground over {:.0} % of the box\n", p.0, p.1, p.3, 100.0 * share));
        if all == 256 && share > 0.02 && share < 0.7 {
            pick = Some((n, *p, share));
            break;
        }
    }
    let (pn, (cx, cy, cell, q_pt), share) = pick.expect("a spring point whose table meets the slope in its box");
    let mut gmin = f64::INFINITY;
    let mut gmax = f64::NEG_INFINITY;
    for j in 0..ny {
        for i in 0..nx {
            let g = vox.ground_m(cx - 64.0 + (i as f64 + 0.5) * h, cy - 64.0 + (j as f64 + 0.5) * h);
            gmin = gmin.min(g);
            gmax = gmax.max(g);
        }
    }
    let z0 = ((gmin - 16.0) / h).floor() * h;
    let nz = (((gmax - z0) / h).ceil() as usize + 3).min(56);
    let region = Region { x0: cx - 64.0, y0: cy - 64.0, z0, h, n: [nx, ny, nz] };
    let mut w = wire_world(vox, mk, region, false, false);
    // WIRE_SPRING_BASE=0: without the rock under the floor (the region's own rock only), =t: v2's one slab with no vertical resistance; else (WIRE v3)
    // the layered rock under the floor (`seed_base_layers`)
    let base_mode = std::env::var("WIRE_SPRING_BASE").unwrap_or_default();
    let use_base = base_mode != "0";
    let base = if use_base { mk.seed_base_t(vox, &region) } else { vec![0.0; nx * ny] };
    let mut slabs_n = 0usize;
    if base_mode == "t" || !use_base {
        w.gr.set_base_t(&base);
    } else {
        let sl = mk.seed_base_layers(vox, &region);
        slabs_n = sl.iter().map(|v| v.len()).max().unwrap_or(0);
        w.gr.set_base(&sl);
    }
    // WIRE v3: the far ground, a general-head boundary at WIRE_FAR_M beyond the sides (the realm's sub-cell table there); WIRE_FAR_M=0: v2's held
    // head one cell away
    let far_m: f64 = std::env::var("WIRE_FAR_M").ok().and_then(|v| v.parse().ok()).unwrap_or(WIRE_FAR_M_DEFAULT);
    if far_m > 0.0 {
        let far = mk.seed_far_heads(vox, &region, far_m);
        w.gr.set_far(&far, far_m);
    }
    log.push_str(&format!(
        "WIRE v3: the ground in layers (each full cell its own head, K_v = K_h x {:.4}), the rock under the floor {} ({} slabs at most), the far ground {}\n",
        w.gr.kv_over_kh,
        if !use_base { "left out" } else if base_mode == "t" { "v2's one slab" } else { "in slabs" },
        slabs_n,
        if far_m > 0.0 { format!("the realm's sub-cell table {far_m:.0} m beyond each side (a general-head boundary)") } else { "v2's: each side column's own head one cell away".into() }
    ));
    let rec = f64::from(maps.recharge_m_yr[cell]);
    let base_mean = base.iter().sum::<f64>() / base.len() as f64;
    log.push_str(&format!(
        "staged at spring point #{pn} ({cx:.0}, {cy:.0}) of map cell ({}, {}): WATER TABLE v2's link flux there {:.3e} m3/yr = {:.1} L/s, across the cell's 1 km side; the sub-cell table at the ground over {:.0} % of the box\nregion {:?} at ({:.0}, {:.0}, {:.0}), {h} m cells, ground {gmin:.1} to {gmax:.1} m; the ground's water seeded from the makeup: {:.1} t in {} columns; the rock under the floor passes {base_mean:.3e} m2/s a column on the mean (the realm's own layers to the fresh water's bottom); recharge (the stand-in for the weather's) the cell's own {rec:.3} m/yr; {threads} threads\n",
        cell % 240, cell / 240, q_pt, q_pt / 31_557.6, 100.0 * share, region.n, region.x0, region.y0, region.z0, w.gr.total_g() as f64 / 1e6, w.gr.book.columns().len()
    ));
    // the pit: the column nearest the box's middle whose table is 1-4 m under its ground, away from the sides; dug 3 cells (6 m) and pumped dry
    let mut pit = None;
    'f: for rr in 0..24i32 {
        for dj in -rr..=rr {
            for di in -rr..=rr {
                if di.abs().max(dj.abs()) != rr {
                    continue;
                }
                let (i, j) = ((nx as i32 / 2 + di) as usize, (ny as i32 / 2 + dj) as usize);
                let (x, y) = (region.x0 + (i as f64 + 0.5) * h, region.y0 + (j as f64 + 0.5) * h);
                let g = vox.ground_m(x, y);
                let Some(hd) = w.gr.head(j * nx + i) else { continue };
                if g - hd > 1.0 && g - hd < 4.0 && i > 12 && j > 12 && i < nx - 12 && j < ny - 12 {
                    pit = Some((i, j, x, y, g, hd));
                    break 'f;
                }
            }
        }
    }
    let rain = SteadyRain(rec * 1000.0 / (365.25 * 86400.0));
    let (gdt, lsec, ticks, dig_at) = (120.0, 1.0, 600usize, 240usize);
    let mut s_out = Vec::new();
    let mut s_pit = Vec::new();
    let mut pit_cells: Vec<[usize; 3]> = Vec::new();
    let mut pumped = 0i64;
    let mut from_ground = vec![0i64; nx * ny];
    let mut prev = (0i64, 0.0f64);
    let mut pit_window = (0i64, 0.0f64);
    for n in 0..ticks {
        if n == dig_at
            && let Some((i, j, _, _, g, _)) = pit
        {
            let top = ((g - region.z0) / h).floor() as usize;
            for k in (top.saturating_sub(2)..=top.min(nz - 1)).rev() {
                if w.dig([i, j, k]).is_some() {
                    pit_cells.push([i, j, k]);
                }
            }
        }
        w.tick(gdt, lsec, Some(&rain));
        for f in &w.last_flows {
            if f.grams > 0 && !pit_cells.iter().any(|c| c[0] == f.cell[0] && c[1] == f.cell[1]) {
                from_ground[f.cell[1] * nx + f.cell[0]] += f.grams;
            }
        }
        // pump the pit dry (its own ledger line)
        let mut p = 0i64;
        for c in &pit_cells {
            let (wg, _) = w.l.grams(c[0], c[1], c[2]);
            if wg > 0 {
                p += w.l.pump(c[0], c[1], c[2], wg);
            }
        }
        pumped += p;
        if n >= ticks - 30 {
            pit_window.0 += p;
            pit_window.1 += gdt;
        }
        if n % 30 == 29 {
            let g = w.books().ground_to_liquid_g;
            let rate = (g - prev.0) as f64 / 1e3 / (w.time_s - prev.1);
            prev = (g, w.time_s);
            s_out.push((w.time_s / 3600.0, rate));
            if n > dig_at {
                s_pit.push((w.time_s / 3600.0, p as f64 / 1e3 / gdt));
            }
        }
    }
    let last: Vec<f64> = s_out.iter().rev().take(4).map(|x| x.1).collect();
    let out_ls = last.iter().sum::<f64>() / last.len().max(1) as f64;
    let rain_ls = rec * (nx as f64 * h) * (ny as f64 * h) / 31_557.6;
    let share_ls = q_pt / 31_557.6 * (nx as f64 * h) / 1000.0;
    let cols_out = from_ground.iter().filter(|&&g| g > 0).count();
    log.push_str(&format!(
        "{:.1} h: the ground gives the liquid {out_ls:.2} L/s (the mean of the last 4 h, net of what soaked back), out of {cols_out} of the {} columns (where the table meets the ground); the rain on the box {rain_ls:.3} L/s\nTHE COMPARISON: WATER TABLE v2's link brings {:.1} L/s to its 1 km side, {share_ls:.2} L/s over the box's 128 m of it: the box gives {:.2} times that\n",
        w.time_s / 3600.0,
        nx * ny,
        q_pt / 31_557.6,
        out_ls / share_ls
    ));
    eprintln!("WIRE3 spring {out_ls:.3} L/s against WT2's {share_ls:.3} L/s over the box: {:.2}x (far_m {far_m})", out_ls / share_ls);
    if let Some((i, j, x, y, g, hd)) = pit {
        let depth = pit_cells.len() as f64 * h;
        let r_w = h / std::f64::consts::PI.sqrt();
        let q = pit_window.0 as f64 / 1e6 / pit_window.1.max(1.0) * 86_400.0;
        let wy = mk.well_at(x, y, depth, r_w);
        // the same well under the sub-cell table (the one the region holds)
        let ci = mk.column_of(x, y).unwrap();
        let mut mg = MeanGround::default();
        mg.fill(vox, x - 10.0, y - 10.0, x + 10.0, y + 10.0);
        let sub = mk.table_sub(vox, &mg, ci, x, y, g).map(|t| t.depth_m).unwrap_or(f64::NAN);
        let wsub = mk.aquifer(ci).map(|aq| crate::world::makeup::aquifer::well_yield(aq, sub, depth, r_w, rec, mk.chem.ground.g_m_s2));
        // WIRE v3: the same pit as a partly penetrating well in the whole fresh thickness, anisotropic (Hantush's steady f_s, `well_yield_pp`)
        let salt = mk.table_sub(vox, &mg, ci, x, y, g).map(|t| t.salt_below_m).unwrap_or(f64::INFINITY);
        let bot = salt.min(crate::world::makeup::aquifer::D_MAX_M);
        let wpp = mk.aquifer(ci).map(|aq| crate::world::makeup::aquifer::well_yield_pp(aq, sub, depth, bot, r_w, rec, mk.chem.ground.g_m_s2, crate::world::makeup::aquifer::KV_OVER_KH));
        let fs = crate::world::makeup::aquifer::partial_penetration_fs(depth - sub, bot - sub, r_w, crate::world::makeup::aquifer::KV_OVER_KH);
        let fmt = |y: &crate::world::makeup::aquifer::WellYield| format!("{:.2} m3/day (wall {:.2}, bottom {:.2}, limit {}, drawdown {:.2} m, radius of influence {:.0} m, K {:.3} m/day)", y.q_m3_d, y.wall_m3_d, y.bottom_m3_d, y.limit, y.drawdown_m, y.radius_of_influence_m, y.k_m_d);
        log.push_str(&format!(
            "the pit at cell ({i}, {j}) ({x:.0}, {y:.0}): ground {g:.1} m, the table {hd:.2} m ({:.2} m down); dug {depth} m ({} cells, {h} m square: the well radius of its area {r_w:.2} m) at {:.0} h, pumped dry every tick ({:.3} t in all, the liquid's `pumped_g` line); over the last hour it fills at {q:.2} m3/day\nTHE PIT AGAINST `well_at`: the makeup's `well_at` (the realm's 1 km table, {:.2} m down there) {}; the same well under the sub-cell table ({sub:.2} m down: `well_yield` on the column's layers) {}; the pit / sub-cell well {:.2}\n",
            g - hd,
            pit_cells.len(),
            dig_at as f64 * gdt / 3600.0,
            pumped as f64 / 1e6,
            mk.table_at(x, y).map_or(f64::NAN, |t| t.depth_m),
            wy.as_ref().map(fmt).unwrap_or("none".into()),
            wsub.as_ref().map(fmt).unwrap_or("none".into()),
            q / wsub.as_ref().map_or(f64::NAN, |y| y.q_m3_d)
        ));
        log.push_str(&format!(
            "THE PIT AGAINST A PARTLY PENETRATING WELL (WIRE v3): the cut {:.2} m of a fresh thickness {:.0} m (to the salt water or 10 km), K_v/K_h {:.4}: Hantush's steady f_s at the wall {fs:.2} (Reed 1980 eq. 11, W -> 2 K0); `well_yield_pp` {}; the pit / it {:.2}\n",
            depth - sub,
            bot - sub,
            crate::world::makeup::aquifer::KV_OVER_KH,
            wpp.as_ref().map(fmt).unwrap_or("none".into()),
            q / wpp.as_ref().map_or(f64::NAN, |y| y.q_m3_d)
        ));
        eprintln!("WIRE3 pit {q:.3} m3/d, well_yield {:.3}, well_yield_pp {:.3}, fs {fs:.2}, far_m {far_m}", wsub.as_ref().map_or(f64::NAN, |y| y.q_m3_d), wpp.as_ref().map_or(f64::NAN, |y| y.q_m3_d));
    } else {
        log.push_str("no column near the middle has its table 1-4 m under the ground: no pit\n");
    }
    log.push_str(&wire_books_text(&w));
    let sfx = format!("{}{}", if use_base { "" } else { "-nobase" }, std::env::var("WIRE_FAR_M").map_or(String::new(), |v| format!("-far{v}")));
    wire_section(&w, ny / 2, &format!("spring-section{sfx}.png"), "SEED 22 SPRING (WT2 POINT): X-Z THROUGH ITS MIDDLE, 20 H", &pit_cells);
    // the plan: the ground's shade, where water stands, where the ground gives it (orange: the seepage faces' columns, brighter the more)
    {
        use super::png::{text, Img};
        let sc = 10;
        let mut img = Img::new(nx * sc, ny * sc + 56, [18, 18, 22]);
        let gmx = from_ground.iter().copied().max().unwrap_or(1).max(1) as f64;
        for j in 0..ny {
            for i in 0..nx {
                let wet: i64 = (0..nz).map(|k| w.l.grams(i, j, k).0).sum();
                let g = vox.ground_m(region.x0 + (i as f64 + 0.5) * h, region.y0 + (j as f64 + 0.5) * h);
                let shade = ((g - gmin) / (gmax - gmin).max(1e-9) * 90.0) as u8;
                let fg = from_ground[j * nx + i];
                let c = if pit_cells.iter().any(|c| c[0] == i && c[1] == j) {
                    [190, 70, 60]
                } else if fg > 0 {
                    let f = (fg as f64 / gmx).powf(0.35);
                    [(150.0 + 100.0 * f) as u8, (90.0 + 80.0 * f) as u8, 40]
                } else if wet > 0 {
                    let d = (wet as f64 / 1e6 / (h * h)).clamp(0.0, 1.0);
                    [(30.0 + 20.0 * (1.0 - d)) as u8, (70.0 + 30.0 * (1.0 - d)) as u8, (120.0 + 60.0 * d) as u8]
                } else {
                    [50 + shade, 48 + shade, 44 + shade]
                };
                img.block(i, ny - 1 - j, sc, c);
            }
        }
        text(&mut img, 4, ny * sc + 6, 2, [200, 200, 190], "SEED 22 SPRING AT A WT2 POINT FROM ABOVE, 20 H");
        text(&mut img, 4, ny * sc + 22, 2, [220, 170, 90], "ORANGE: WHERE THE GROUND GIVES WATER (BRIGHTER MORE)");
        text(&mut img, 4, ny * sc + 38, 2, [160, 160, 150], "BLUE: WATER STANDING; GREY: GROUND (PALER HIGHER); RED: THE PIT");
        img.save(std::path::Path::new(&format!("{WIRE_OUT}/spring-plan{sfx}.png"))).unwrap();
    }
    wire_chart(&format!("spring-flow{sfx}.png"), "SEED 22 SPRING: THE GROUND TO THE LIQUID (L/S) AND THE PIT FILLING (L/S), BY HOUR", &[("GROUND TO LIQUID L/S", [90, 140, 200], s_out), ("PIT INFLOW L/S", [200, 150, 80], s_pit)], Some((dig_at as f64 * gdt / 3600.0, "THE DIG, H")));
    let (gms, lms, rms) = w.costs.per_tick_ms();
    log.push_str(&format!("cost per tick ({} ticks): ground {gms:.1} ms ({gdt} s), liquid {lms:.1} ms ({lsec} s), chemistry {rms:.1} ms\ndigest {:016x} ({threads} threads)\nwall {:.0} s\n", w.costs.ticks, w.digest(), wall.elapsed().as_secs_f64()));
    wire_note(&format!("spring{sfx}.txt"), &log);
}

fn wire_lava_scene(vox: &Arc<crate::world::voxel::Voxels>, mk: &Arc<Makeup>, threads: usize) {
    use crate::world::liquid::ground::Ground as GroundWater;
    use crate::world::liquid::{props::Ambient, Kind as LKind, Liquids, Region, Source};
    let wall = std::time::Instant::now();
    let s = crate::world::settings::Settings::of(22);
    // the react demo's entry (`demo_lava_into_sea`): the shore west of the film's vent
    let y = 39_975.0;
    let mut shore = None;
    let mut x = 94_250.0;
    while x > 93_400.0 {
        if vox.ground_m(x, y) < 0.0 {
            shore = Some(x);
            break;
        }
        x -= 1.0;
    }
    let shore = shore.expect("a shore west of the vent");
    let region = Region { x0: (shore - 40.0).floor(), y0: y - 24.0, z0: -16.0, h: 1.0, n: [72, 48, 40] };
    let (melt, flow, mname) = melt_at(mk, shore + 12.0, y);
    let amb = Ambient::of_world(&s, true);
    let mut l = Liquids::from_world(vox, region, amb, melt);
    l.flow_comp = flow;
    let g = vox.ground_m(shore + 12.0, y);
    let kg_s = 1.5 * l.melt.density;
    l.sources.push(Source { at: [shore + 12.0, y, g + 1.5], kind: LKind::Lava, kg_s, t_k: 1150.0 + 273.15, from_s: 0.0, to_s: 1.0e9 });
    let seed = mk.seed_water(vox, &region);
    let gr = GroundWater::seed(&l, &seed);
    let sea = mk.chem.sea.clone().expect("sea");
    let mut air = Air::of_world(&s, Some(&sea));
    air.wind_m_s = 3.0; // judgment: the film's sea breeze (as the react demo)
    let mut r = React::new(Cfg { h: 1.0, grain_m: 1.0e-3 }, air, Arc::new(Overlay::over(mk.clone())));
    let cp = super::hook::Coupler::new(mk.clone(), world_fn(vox.clone(), mk.clone()));
    r.heat.props = Some(cp.heat_props(region));
    let mut w = super::wire::Wire::new(l, gr, r, cp, mk.clone());
    w.liquid_chunk_s = 1.0 / 60.0;
    let mut log = format!(
        "LAVA INTO THE OPEN SEA WITH THE GROUND'S WATER, seed 22 (WIRE v2)\nshore at x {shore:.0}, y {y:.0}; region {:?} at ({}, {}, {}); melt {mname}; 1.5 m3/s at 1150 C, 12 m inland (the react demo's staging); the ground's water seeded from the makeup: {:.1} t fresh in {} columns, {:.1} t of sea water standing in the pores; rock the lava makes gets the pores of fresh lava of its kind (`set_lava_pores`); pore water in rock the heat field holds over its boil goes up as steam; {threads} threads\n",
        region.n, region.x0, region.y0, region.z0, w.gr.total_g() as f64 / 1e6, w.gr.book.columns().len(), w.gr.static_g as f64 / 1e6
    );
    let mut steam_series = Vec::new();
    for sec in 0..300 {
        w.tick(1.0, 1.0, None);
        if sec % 10 == 9 {
            steam_series.push((w.time_s, w.books().ground_steam_g as f64 / 1e3));
        }
        if sec % 60 == 59 {
            let (ll, lf, lr) = w.l.lava_total_g();
            let b = w.books();
            let line = format!(
                "t {:4.0} s: lava {:.0} t liquid, {:.0} t set; boiled {:.1} t; bodies {}, walls run {}; ground to the liquid {:.2} t, seepage faces {}; steam out of the pores {:.1} kg (sea water {:.1} kg, fresh {:.1} kg), the rock's heat {} cells; books {}\n",
                w.time_s,
                ll as f64 / 1e6,
                (lf + lr) as f64 / 1e6,
                w.l.ledger.boiled_g as f64 / 1e6,
                w.last_couple.bodies,
                w.r.rocks.len(),
                b.ground_to_liquid_g as f64 / 1e6,
                w.gr.face_count(),
                b.ground_steam_g as f64 / 1e3,
                w.gr.book.static_steam_g as f64 / 1e3,
                w.gr.book.steam_g.values().sum::<i64>() as f64 / 1e3,
                w.r.heat.cells.len(),
                if b.check().is_ok() { "exact".to_string() } else { format!("OFF: {:?}", b.check()) }
            );
            eprint!("{line}");
            log.push_str(&line);
        }
    }
    log.push_str(&format!("the entry, {:.0} s: {:.1} t of sea boiled; {:.1} kg of pore water boiled out of the hot rock as steam; glass Si palagonitised {} mol; sea exchange {:+} mol Si\n", w.time_s, w.l.ledger.boiled_g as f64 / 1e6, w.books().ground_steam_g as f64 / 1e3, w.r.ledger.glass_si_mol, w.r.ledger.sea_in[i_si()]));
    wire_chart("lava-pore-steam.png", "SEED 22 LAVA ENTRY: STEAM OUT OF THE WET ROCK'S PORES (KG, IN ALL), BY SECOND", &[("PORE STEAM KG", [210, 150, 90], steam_series)], None);
    log.push_str(&wire_books_text(&w));
    let settled = w.cp.settle(&mut w.r, &w.l);
    let links = w.cp.last_links.clone();
    let steps = w.r.fast_forward(&links, 1.0, 1.0, 3.0e6);
    log.push_str(&format!("a year on ({steps} chemistry steps; {settled} cells of liquid lava held as crystallising rock): glass Si palagonitised {} mol; H2 {} mol\n", w.r.ledger.glass_si_mol, w.r.ledger.h2_mol));
    log.push_str(&wire_books_text(&w));
    wire_section(&w, region.n[1] / 2, "lava-entry-section.png", "SEED 22 LAVA ENTRY WITH THE GROUND'S WATER, 300 S + 1 YEAR: X-Z AT THE VENT ROW", &[]);
    let mut gs = crate::world::grain::Grain::with_ground(crate::world::grain::RealmGround::new(vox.clone(), mk.clone()));
    let placed = w.commit_to_grain(&mut gs);
    let saved = gs.save_all();
    let (gms, lms, rms) = w.costs.per_tick_ms();
    log.push_str(&format!(
        "grain: {} rock cells the chemistry changed placed as the makeup's made compositions; saved in {} regions ({} bytes)\ncost per tick ({} ticks): ground {gms:.1} ms, liquid {lms:.1} ms (1 s), chemistry {rms:.1} ms\ndigest {:016x} ({threads} threads)\nwall {:.0} s\n",
        placed.len(),
        saved.len(),
        saved.iter().map(|x| x.1.len()).sum::<usize>(),
        w.costs.ticks,
        w.digest(),
        wall.elapsed().as_secs_f64()
    ));
    log.push_str(&wire_books_text(&w));
    wire_note("lava.txt", &log);
}

/// WIRE v3: a body no water holds any more leaves the list: its water's moles go to the air as vapour, what it held dissolved stays in the rock at its
/// lowest cell (`React::pore_salts`), and the chemistry's closed books do not move.
#[test]
fn a_body_that_dries_leaves_the_list_its_water_to_the_air_its_solutes_in_the_rock() {
    let mk = Arc::new(mk22());
    let (mut w, _slab) = wired_cave(mk);
    for _ in 0..40 {
        w.tick(20.0, 0.5, None);
    }
    let live = |w: &super::wire::Wire| w.r.bodies.iter().filter(|b| !b.reservoir).count();
    assert!(live(&w) >= 1, "the cave's water is a body");
    let closed0 = w.r.total_closed();
    let air0 = w.r.ledger.vapour_mol;
    // the cave's water taken away (pumped: the liquid's own ledger line), then the coupling sees no water where the body was
    let [nx, ny, nz] = w.l.region.n;
    for k in 0..nz {
        for j in 0..ny {
            for i in 0..nx {
                let g = w.l.grams(i, j, k).0;
                if g > 0 {
                    w.l.pump(i, j, k, g);
                }
            }
        }
    }
    let rep = w.cp.couple_with(&mut w.r, &mut w.l, 20.0, &[]);
    eprintln!("dried {} bodies (pruned {}); vapour {} -> {} mol; solutes left in the rock at {} cells", rep.dried, rep.pruned, air0, w.r.ledger.vapour_mol, w.r.pore_salts.len());
    assert!(rep.dried >= 1, "the dried body went");
    assert_eq!(live(&w), 0, "no body without water stays on the list");
    assert!(w.r.ledger.vapour_mol > air0, "its water went to the air");
    assert!(!w.r.pore_salts.is_empty(), "what it held dissolved stayed in the rock");
    assert_eq!(w.r.total_closed(), closed0, "the chemistry's books did not move");
}

/// WIRE v3: pore water a dig lets out or a boil leaves behind is booked by its own chemistry: the sea's salts for sea water (`Flow::kind` 2), the
/// column's ground water's for fresh; boiled, its solutes stay in the rock (`React::lay_pore_salts`) with the books closed.
#[test]
fn sea_pore_water_is_booked_as_the_seas_and_boiled_pore_water_leaves_its_salts() {
    use crate::world::matter::El;
    let mk = Arc::new(mk22());
    let mut carry = std::collections::BTreeMap::new();
    let ci = mk.column_of(150_000.0, 150_000.0).unwrap_or(0);
    let sea = super::hook::Coupler::pore_book(&mk, None, &mut carry, u32::MAX, 2, ci, 10_000_000).expect("the sea's water");
    let fresh = super::hook::Coupler::pore_book(&mk, None, &mut carry, ci, 0, ci, 10_000_000).expect("the column's water");
    let fl = mk.fluid_of(ci, crate::world::makeup::Pores::Sea).unwrap();
    let want = fl.el[El::Na as usize] / fl.el[El::Cl as usize] * (super::book::aw(El::Cl) / super::book::aw(El::Na));
    let got = sea.el[El::Na as usize] as f64 / sea.el[El::Cl as usize] as f64;
    eprintln!("10 t of sea pore water: Na {} Cl {} Mg {} S {} mol (Na/Cl {got:.4} against the sea's {want:.4}); of the column's fresh water: Na {} Cl {}", sea.el[El::Na as usize], sea.el[El::Cl as usize], sea.el[El::Mg as usize], sea.el[El::S as usize], fresh.el[El::Na as usize], fresh.el[El::Cl as usize]);
    assert!(sea.el[El::Cl as usize] > 100 * fresh.el[El::Cl as usize].max(1), "sea water carries the sea's chloride");
    assert!((got / want - 1.0).abs() < 1.0e-3, "in the sea's own ratio");
    // with the open sea's own moles (`React::sea`), its ratio
    let sea_el = sea.el;
    let sea2 = super::hook::Coupler::pore_book(&mk, Some(&(sea_el, 10_000.0)), &mut carry, u32::MAX, 2, ci, 5_000_000).unwrap();
    let want_w = (5_000_000.0 / super::book::m_h2o()).round();
    let f = want_w / sea.water_mol() as f64;
    eprintln!("5 t of H2O of the open sea's: water {} mol (want {want_w}), Cl {} = {:.5} of the 10 t's (its water's share {f:.5})", sea2.water_mol(), sea2.el[El::Cl as usize], sea2.el[El::Cl as usize] as f64 / sea_el[El::Cl as usize] as f64);
    assert!((sea2.water_mol() as f64 / want_w - 1.0).abs() < 1.0e-3, "the grams of H2O are the book's water");
    assert!((sea2.el[El::Cl as usize] as f64 / sea_el[El::Cl as usize] as f64 - f).abs() < 1.0e-3, "the sea's moles by its water's share");
    // boiled: the salts stay in the rock, booked in from the ground, the closed books unmoved
    let (mut w, _slab) = wired_cave(mk.clone());
    let closed0 = w.r.total_closed();
    let n = (10_000_000.0 / super::book::m_h2o()).round() as i64;
    let laid = w.r.lay_pore_salts([3, 3, 3], &sea, n, true);
    assert!(laid[El::Cl as usize] == sea.el[El::Cl as usize] && laid[El::Na as usize] > 0, "the salts stay");
    assert_eq!(w.r.total_closed(), closed0, "booked in from the sea: the closed books do not move");
}
