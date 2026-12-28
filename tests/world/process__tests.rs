use super::plan::{plan, Settings};
use super::thermo::{self, T0};
use super::*;
use crate::world::makeup::{bake_path, Bake, Fluid, Haul, Makeup, Mineral, Strata};

const F: f64 = 96.485_332; // kJ per volt per mole of electrons

fn rec(name: &str) -> Recipe {
    recipes().into_iter().find(|r| r.name == name).unwrap_or_else(|| panic!("no recipe `{name}`"))
}

fn m(p: Phase) -> Thing {
    Thing::Mineral(Mineral::Phase(p))
}

fn pr(p: Product) -> Thing {
    Thing::Product(p)
}

/// Seed 22's own minerals, by the beds a player would mine (mass fractions of each bed kind from the baked strata,
/// `target/planet-cache/makeup/strata-v1-22-n8.bin`, 660 columns, 1,770 beds, summed over every column): 1,000 t of basement rock
/// (tremolite 31.8 %, albite 16.5 %, clinochlore 15.4 %, fayalite 13.2 %, grossular 9.9 %, glaucophane 4.5 %, clinozoisite
/// 3.0 %, annite 2.3 %, grunerite 1.7 %), 200 t of olivine cumulate (forsterite 81.3 %, fayalite 18.7 %), 300 t of aragonite
/// limestone (the 271 carbonate beds are half calcite, half aragonite), and 100 t of sea salt; water and air are free.
fn seed22_stock() -> Vec<(Thing, f64)> {
    let t = 1000.0;
    vec![
        (m(Phase::Tremolite), 318.0 * t),
        (m(Phase::Albite), 165.0 * t),
        (m(Phase::Clinochlore), 154.0 * t),
        (m(Phase::Fayalite), 132.0 * t + 37.4 * t),
        (m(Phase::Grossular), 99.0 * t),
        (m(Phase::Forsterite), 162.6 * t),
        (m(Phase::Calcite), 150.0 * t),
        (m(Phase::Aragonite), 150.0 * t),
        (m(Phase::Halite), 100.0 * t),
    ]
}

fn mass_kg(stock: &[(Thing, f64)]) -> f64 {
    mass_kg_in(stock, &Sea::MILLERO)
}

/// The mass of a stock of moles, kg, in a world whose sea is `sea`.
fn mass_kg_in(stock: &[(Thing, f64)], sea: &Sea) -> f64 {
    stock.iter().map(|x| x.1 * x.0.molar_mass_in(sea).unwrap() / 1000.0).sum()
}

fn plan_for(target: Product, kg: f64) -> plan::Plan {
    plan(pr(target), kg, &seed22_stock(), &Settings::default()).unwrap_or_else(|e| panic!("{target:?}: {e:?}"))
}

// ───────────────────────── the recipes ─────────────────────────

#[test]
fn every_recipe_balances_has_data_and_a_works() {
    let all = recipes();
    assert!(all.len() >= 130, "{} recipes", all.len());
    let mut names: Vec<&str> = all.iter().map(|r| r.name).collect();
    names.sort_unstable();
    names.dedup();
    assert_eq!(names.len(), all.len(), "recipe names are unique");
    for r in &all {
        assert!(r.balanced(), "{} balances", r.name);
        for &(t, _) in r.inputs.iter().chain(&r.outputs) {
            assert!(t.formula().is_some() && t.molar_mass().unwrap() > 0.0, "{}: {} has a formula", r.name, t.name());
            assert!(thermo::of(t).is_some(), "{}: {} has thermochemistry", r.name, t.name());
        }
        assert!(r.dh(T0).is_some() && r.dg(T0).is_some(), "{} has energies", r.name);
        assert!((r.kj - r.dh(T0).unwrap()).abs() < 1e-9, "{}: kj is derived", r.name);
        let e = r.energy();
        assert!(e.thermal_kj >= 0.0 && e.electric_kj >= 0.0 && e.heat_out_kj >= 0.0 && e.total_in().is_finite(), "{} energy {:?}", r.name, e);
        let rate = r.rate();
        assert!(rate.extents_per_h > 0.0 && rate.in_kg_h.is_finite() && rate.out_kg_h > 0.0, "{} rate {:?}", r.name, rate);
        assert_eq!(r.electric, r.works_type().electric, "{}: electric follows the works", r.name);
    }
}

#[test]
fn a_planned_mass_balance_holds_for_every_recipe() {
    // every recipe, run once on exactly its inputs, gives back the same mass
    for r in recipes() {
        let mut stock: Vec<(Thing, f64)> = r.inputs.iter().map(|&(t, n)| (t, n as f64)).collect();
        let before = mass_kg(&stock);
        r.run(&mut stock, 1.0).unwrap_or_else(|e| panic!("{e}"));
        assert!((mass_kg(&stock) - before).abs() < 1e-9 * before, "{} conserves mass", r.name);
        assert!(stock.iter().all(|x| r.outputs.iter().any(|o| o.0 == x.0)), "{}: only its outputs are left", r.name);
    }
}

#[test]
fn enthalpies_match_the_known_values() {
    let near = |name: &str, want: f64, tol: f64| {
        let got = rec(name).kj;
        println!("{name}: {got:.1} kJ (known {want})");
        assert!((got - want).abs() <= tol, "{name}: {got:.1} against {want} +- {tol}");
    };
    near("calcine limestone", 178.3, 2.5); // NBS: CaCO3 -1206.9, CaO -635.1, CO2 -393.5
    near("split water (electrolysis)", 571.7, 0.5); // 2 x 285.83
    near("reduce hematite with hydrogen", 98.0, 6.0); // the brief's ~96: +98.7 on NBS, +100.0 on JANAF
    near("reduce magnetite with hydrogen", 151.0, 8.0);
    near("calcine dolomite", 296.0, 10.0);
    near("calcine magnesite", 117.0, 3.0);
    near("slake lime", -65.2, 1.5); // CaO + H2O -> Ca(OH)2
    near("burn hydrogen in oxygen", -483.65, 0.5);
    near("burn hydrogen in chlorine", -184.62, 0.3); // 2 x -92.31
    near("make ammonia (Haber-Bosch)", -91.8, 1.5); // 2 x -45.9
    near("methanate carbon dioxide (Sabatier)", -165.0, 2.0);
    near("reduce quartz with carbon", 689.0, 3.0);
    near("split alumina (Hall-Heroult)", 2170.0, 3.0);
    near("burn cement clinker", 420.0, 12.0);
    near("fire clay", 180.0, 25.0); // kaolinite dehydroxylation 140-190
    near("cook gypsum to plaster", 170.0, 3.0);
    near("disproportionate carbon monoxide (Boudouard)", -172.5, 0.5);
    near("reverse water-gas shift", 41.2, 0.5);
    near("split brine (chlor-alkali)", 543.0, 3.0); // dry caustic soda and salt
}

#[test]
fn the_gibbs_energies_match_the_janaf_tables() {
    // the formation Gibbs energy of CO2 and H2O(g) from the tables' own rows (NIST-JANAF C-095, H-064): 1000 K and 1500 K
    let g = |t: Thing, k: f64| thermo::of(t).unwrap().g(k);
    let dgf = |p: Product, els: &[(Thing, f64)], k: f64| g(pr(p), k) - els.iter().map(|&(e, n)| n * g(e, k)).sum::<f64>();
    let co2 = |k| dgf(Product::CarbonDioxide, &[(pr(Product::Carbon), 1.0), (pr(Product::Oxygen), 1.0)], k);
    let h2o = |k| dgf(Product::Steam, &[(pr(Product::Hydrogen), 1.0), (pr(Product::Oxygen), 0.5)], k);
    assert!((co2(1000.0) + 395.886).abs() < 0.15, "CO2 at 1000 K: {}", co2(1000.0));
    assert!((co2(1500.0) + 396.4).abs() < 0.8, "CO2 at 1500 K: {}", co2(1500.0));
    assert!((h2o(1000.0) + 192.590).abs() < 0.15, "H2O at 1000 K: {}", h2o(1000.0));
    assert!((h2o(1500.0) + 164.376).abs() < 0.8, "H2O at 1500 K: {}", h2o(1500.0));
    // and the reversible voltage of liquid water at 25 C is the textbook 1.229 V
    let e = rec("split water (electrolysis)");
    let v = (e.outputs.iter().map(|&(t, n)| n as f64 * g(t, T0)).sum::<f64>() - e.inputs.iter().map(|&(t, n)| n as f64 * g(t, T0)).sum::<f64>()) / (4.0 * F);
    assert!((v - 1.229).abs() < 0.005, "water splits at {v:.3} V");
}

#[test]
fn the_oxides_follow_the_janaf_ellingham_lines_and_the_silicates_stay_within_a_few_kj() {
    // formation Gibbs energies from the elements (NIST-JANAF rows quoted in thermo-industry.md), at 1000 and 1200 K
    let g = |t: Thing, k: f64| thermo::of(t).unwrap().g(k);
    let form = |oxide: Thing, els: &[(Thing, f64)], k: f64| g(oxide, k) - els.iter().map(|&(e, n)| n * g(e, k)).sum::<f64>();
    let (o2, mg, al, ca, ti, si, fe) = (pr(Product::Oxygen), pr(Product::Magnesium), pr(Product::Aluminium), pr(Product::Calcium), pr(Product::Titanium), pr(Product::Silicon), pr(Product::Iron));
    for (name, oxide, els, rows) in [
        ("MgO", pr(Product::Magnesia), vec![(mg, 1.0), (o2, 0.5)], [(1000.0, -492.952), (1200.0, -469.844)]),
        ("Al2O3", pr(Product::Alumina), vec![(al, 2.0), (o2, 1.5)], [(1000.0, -1361.437), (1200.0, -1295.228)]),
        ("CaO", pr(Product::Lime), vec![(ca, 1.0), (o2, 0.5)], [(1000.0, -530.677), (1200.0, -509.239)]),
        ("TiO2", pr(Product::TitaniumDioxide), vec![(ti, 1.0), (o2, 1.0)], [(1000.0, -762.428), (1200.0, -727.113)]),
        ("SiO2", m(Phase::Quartz), vec![(si, 1.0), (o2, 1.0)], [(1000.0, -730.256), (1200.0, -695.426)]),
        ("Fe2O3", m(Phase::Hematite), vec![(fe, 2.0), (o2, 1.5)], [(1000.0, -561.866), (1200.0, -512.374)]),
        ("Fe3O4", m(Phase::Magnetite), vec![(fe, 3.0), (o2, 2.0)], [(1000.0, -792.602), (1200.0, -732.139)]),
    ] {
        for (k, want) in rows {
            let got = form(oxide, &els, k);
            assert!((got - want).abs() < 0.5, "{name} at {k} K: {got:.3} against JANAF {want}");
        }
    }
    // the ds62 silicates against JANAF's forsterite (Mg-030): formation from the oxides within 5 kJ/mol over 500-1500 K
    for k in [500.0, 1000.0, 1500.0] {
        let fo_ds62 = g(m(Phase::Forsterite), k) - 2.0 * g(pr(Product::Magnesia), k) - g(m(Phase::Quartz), k);
        assert!((-70.0..-50.0).contains(&fo_ds62), "forsterite from its oxides {fo_ds62:.1} at {k} K (JANAF: -63)");
    }
}

#[test]
fn known_feasibility_temperatures_and_cell_voltages() {
    // calcite: CO2 reaches 1 bar at ~1170 K (898 C): the standard Gibbs energy crosses zero there
    let c = rec("calcine limestone");
    let teq = (1100..1250).find(|&t| c.dg(t as f64).unwrap() <= 0.0).unwrap();
    println!("calcite: dG = 0 at {teq} K (known ~1170)");
    assert!((1140..=1190).contains(&teq), "calcite calcines at {teq} K");
    // hydrogen takes hematite's oxygen above ~700 K, and fayalite's only with lime to bind the silica
    let h = rec("reduce hematite with hydrogen");
    assert!(h.dg(500.0).unwrap() > 0.0 && h.dg(900.0).unwrap() < 0.0 && (600.0..800.0).contains(&h.t_feasible().unwrap()), "hematite: dG {:.1} at 500 K, {:.1} at 900 K, feasible from {:?}", h.dg(500.0).unwrap(), h.dg(900.0).unwrap(), h.t_feasible());
    // magnetite is harder: its reduction by hydrogen is feasible only from ~1000 K (Baur-Glaessner: H2O/H2 ~ 0.4 at 800 C)
    let mg = rec("reduce magnetite with hydrogen");
    assert!((950.0..1150.0).contains(&mg.t_feasible().unwrap()), "magnetite feasible from {:?}", mg.t_feasible());
    let ratio = (-mg.dg(1073.15).unwrap() / (4.0 * thermo::R_KJ * 1073.15)).exp(); // pH2O/pH2 at equilibrium
    assert!((0.5..0.75).contains(&ratio), "H2O/H2 {ratio:.2} at 800 C (Baur-Glaessner ~0.6)");
    assert!(rec("reduce fayalite with hydrogen").dg(1000.0).unwrap() > 20.0, "unfluxed fayalite resists hydrogen");
    assert!(rec("reduce fayalite with hydrogen and lime flux").dg(500.0).unwrap() < -50.0, "with lime it goes at 500 K");
    // Boudouard: carbon monoxide disproportionates below ~970 K, Sabatier methanation below ~900 K
    let b = rec("disproportionate carbon monoxide (Boudouard)");
    assert!(b.dg(800.0).unwrap() < 0.0 && b.dg(1100.0).unwrap() > 0.0);
    let s = rec("methanate carbon dioxide (Sabatier)");
    let mut s1 = s.clone();
    s1.p_bar = 1.0;
    assert!(s1.dg(600.0).unwrap() < 0.0 && s1.dg(1000.0).unwrap() > 0.0);
    // Haber: not feasible at 1 bar and 450 C, feasible at the plant's 200 bar
    let hb = rec("make ammonia (Haber-Bosch)");
    let mut hb1 = hb.clone();
    hb1.p_bar = 1.0;
    assert!(hb1.dg(723.15).unwrap() > 40.0 && hb.dg(723.15).unwrap() < 0.0);
    // cell voltages: Hall-Heroult with carbon anodes 1.16-1.25 V, magnesium chloride ~2.5 V, salt ~3.2 V, rutile ~1.9 V
    let volts = |name: &str, n: f64| {
        let v = rec(name).volts(n).unwrap();
        println!("{name}: {v:.3} V at {:.0} C", rec(name).t_c.unwrap());
        v
    };
    println!("hematite + 3 H2: dG = 0 near {} K, feasible (K >= 0.1) from {:.0} K", (500..1000).find(|&t| h.dg(t as f64).unwrap() <= 0.0).unwrap(), h.t_feasible().unwrap());
    println!("magnetite + 4 H2: feasible from {:.0} K, H2O/H2 {ratio:.2} at 800 C", mg.t_feasible().unwrap());
    let v = volts("split alumina (Hall-Heroult)", 12.0);
    assert!((1.10..1.25).contains(&v), "Hall-Heroult {v:.3} V");
    let v = volts("electrolyse molten magnesium chloride", 2.0);
    assert!((2.3..2.7).contains(&v), "MgCl2 {v:.3} V");
    let v = volts("split salt (molten-salt electrolysis)", 2.0);
    assert!((3.0..3.5).contains(&v), "NaCl {v:.3} V");
    let v = volts("electro-deoxidise rutile (molten calcium chloride)", 4.0);
    assert!((1.7..2.1).contains(&v), "TiO2 {v:.3} V");
    let v = volts("split carbon dioxide to carbon (molten-carbonate cell)", 4.0);
    assert!((0.95..1.15).contains(&v), "CO2 -> C {v:.3} V");
}

#[test]
fn thermal_recipes_are_feasible_where_they_run_and_cells_are_not_free() {
    for r in recipes() {
        if r.kj_judgment.is_some() {
            continue;
        }
        let t = r.t_c.unwrap() + 273.15;
        if !r.electric && r.works_type().basis == works::Basis::Enthalpy {
            let tf = r.t_feasible().unwrap_or_else(|| panic!("{} is never feasible", r.name));
            assert!(t >= tf - 1e-6, "{} runs at {t:.0} K, feasible from {tf:.0} K", r.name);
            let limit = thermo::R_KJ * t * (1.0 / thermo::K_MIN).ln() + 1e-6;
            assert!(r.dg(t).unwrap() <= limit, "{}: dG {:.1} at {t:.0} K", r.name, r.dg(t).unwrap());
        }
        if r.electric {
            // the electricity is never less than the reversible work
            assert!(r.energy().electric_kj + 1e-6 >= r.min_work().unwrap(), "{}: {:?} against {:.1}", r.name, r.energy(), r.min_work().unwrap());
        }
    }
}

#[test]
fn the_air_is_not_free_to_take_carbon_dioxide_from() {
    let c = rec("capture carbon dioxide from the air");
    let w = c.dg(T0).unwrap();
    let ideal = 8.314_462_618e-3 * T0 * (1.0 / 281.0e-6_f64).ln();
    println!("CO2 from 281 ppm air: {w:.2} kJ/mol minimum (RT ln 1/y = {ideal:.2}), the plant spends {:.0}", c.energy().electric_kj);
    assert!((w - ideal).abs() < 0.05);
    assert!((c.energy().electric_kj - ideal / 0.08).abs() < 3.0);
    // a tonne of it: 5-6 GJ
    let gj_t = c.energy().electric_kj / 44.01; // kJ a mole over g a mole is GJ a tonne
    assert!((4.5..7.0).contains(&gj_t), "{gj_t} GJ a tonne of CO2");
}

#[test]
fn the_works_cost_what_the_plants_they_are_named_for_cost() {
    // judgment calibrations (works.rs): the order of the real plants' figures, each a range
    let kwh = |kj: f64| kj / 3600.0;
    let per_kg = |name: &str, kg_per_extent: f64| kwh(rec(name).energy().total_in()) / kg_per_extent;
    let h2 = per_kg("split water (electrolysis)", 2.0 * 0.002016); // kWh a kg of hydrogen
    assert!((48.0..60.0).contains(&h2), "alkaline electrolysis {h2:.1} kWh/kg H2");
    let al = per_kg("split alumina (Hall-Heroult)", 4.0 * 0.026982);
    assert!((12.0..15.5).contains(&al), "pot line {al:.1} kWh/kg Al");
    let st = per_kg("alloy mild steel", 5.596);
    assert!((0.38..0.50).contains(&(st)), "arc furnace {st:.3} kWh/kg steel");
    let cl = per_kg("split brine (chlor-alkali)", 0.070906);
    assert!((2.2..3.2).contains(&cl), "chlor-alkali {cl:.2} kWh/kg Cl2");
    let mg = per_kg("electrolyse molten magnesium chloride", 0.024305);
    assert!((11.0..15.0).contains(&mg), "magnesium cell {mg:.1} kWh/kg Mg");
    let si = per_kg("reduce quartz with carbon", 0.028086);
    assert!((9.0..13.0).contains(&si), "silicon arc {si:.1} kWh/kg Si");
    let lime_gj_t = rec("calcine limestone").energy().thermal_kj / 56.077;
    assert!((3.5..5.2).contains(&lime_gj_t), "lime {lime_gj_t:.2} GJ/t");
    let clinker_gj_t = rec("burn cement clinker").energy().thermal_kj / 228.3;
    assert!((3.2..4.4).contains(&clinker_gj_t), "clinker {clinker_gj_t:.2} GJ/t");
    // the electrolyser: ~90 kg of hydrogen an hour at 5 MW
    let rate = rec("split water (electrolysis)").rate();
    let h2_kg_h = rate.extents_per_h * 2.0 * 0.002016;
    assert!((70.0..120.0).contains(&h2_kg_h) && rate.limit == "power", "{h2_kg_h} kg/h");
}

// ───────────────────────── the planner ─────────────────────────

#[test]
fn the_planner_finds_steel_from_seed_22s_own_minerals_water_air_and_electricity() {
    let stock = seed22_stock();
    let p = plan(pr(Product::MildSteel), 1000.0, &stock, &Settings::default()).expect("a plan");
    println!("{p}");
    assert!(p.covered(), "the stock covers it: short {:?}", p.shortfall);
    // iron is out of fayalite (the stock holds no hematite or magnetite), with lime from the limestone for the flux
    assert!(p.steps.iter().any(|s| s.name.contains("fayalite")), "iron from fayalite");
    assert!(p.steps.iter().any(|s| s.name == "alloy mild steel"));
    assert!(p.raw.iter().any(|r| r.0 == m(Phase::Fayalite)), "fayalite is drawn");
    assert!(p.raw.iter().all(|r| matches!(r.0, Thing::Mineral(_))), "only minerals are raw: {:?}", p.raw);
    // the carbon (0.21 %) and the hydrogen's oxygen are the air's and the water's: no organic matter, no free oxygen
    assert!(p.steps.iter().any(|s| s.name.contains("to carbon") || s.name.contains("Boudouard") || s.name.contains("Bosch")), "the carbon is made from carbon dioxide");
    assert!(p.steps.iter().any(|s| s.name.starts_with("split steam") || s.name.starts_with("split water")), "hydrogen is split from water");
    assert!(p.steps.iter().all(|s| !s.name.contains("organic")));
    // the energy: all of it electricity or heat, the order of 15-60 GJ a tonne for a world with no coal
    let gj = p.gj_per_tonne();
    println!("mild steel: {gj:.1} GJ/t, {:.1} GJ electricity, {:.1} GJ external heat", p.energy.electric_kj / 1e6, p.external_heat_kj / 1e6);
    assert!((8.0..80.0).contains(&gj), "{gj} GJ/t");
    // a tonne of steel holds 997.9 kg of iron: at least that much came out of the rock
    let fe_kg: f64 = p.raw.iter().filter(|r| r.0 == m(Phase::Fayalite)).map(|r| r.1 * 111.69 / 203.78).sum();
    assert!(fe_kg > 990.0, "{fe_kg} kg of iron in the fayalite drawn");
    // the slag is the by-product: belite (cement) and oxygen
    assert!(p.by_products.iter().any(|b| b.0 == pr(Product::Belite)) || p.by_products.iter().any(|b| b.0 == m(Phase::Quartz)), "slag: {:?}", p.by_products);
    assert!(p.by_products.iter().any(|b| b.0 == pr(Product::Oxygen)), "oxygen is a by-product of the hydrogen");
}

/// Run a plan on what it draws and see that every element's mass, and the whole mass, comes out as it went in (the air and
/// the water it asked for, and the loops' start-up charge, counted in).
fn assert_conserved(label: &str, p: &plan::Plan) {
    // (the plan's own sea: a unit of sea water is the sea's the plan was made for)
    let sea = &p.sea;
    let mass_kg = |s: &[(Thing, f64)]| mass_kg_in(s, sea);
    let drawn: Vec<(Thing, f64)> = p.raw.iter().map(|&(t, kg)| (t, kg * 1000.0 / t.molar_mass_in(sea).unwrap())).collect();
    let run = p.execute(&p.raw).unwrap_or_else(|e| panic!("{label}: the chain does not run: {e}\n{p}"));
    let before = mass_kg(&drawn) + mass_kg(&run.free) + mass_kg(&run.priming);
    let after = mass_kg(&run.end);
    println!("{label}: in {before:.3} kg (raw + air + water + the loops' charge {:.3}), out {after:.3} kg", mass_kg(&run.priming));
    assert!((before - after).abs() < 2e-5 * before, "{label}: {before} against {after}");
    // the target is in the end stock, and so are the by-products, to the kilogram
    let held = run.end.iter().find(|x| x.0 == p.target).map_or(0.0, |x| x.1 * p.target.molar_mass_in(sea).unwrap() / 1000.0);
    assert!(held >= p.amount_kg * (1.0 - 1e-6), "{label}: made {held} of {}", p.amount_kg);
    for (t, bkg) in &p.by_products {
        let have = run.end.iter().find(|x| x.0 == *t).map_or(0.0, |x| x.1 * t.molar_mass_in(sea).unwrap() / 1000.0);
        assert!(have >= bkg * (1.0 - 1e-5) - 1e-6, "{label}: by-product {} {have} against {bkg}", t.name());
    }
    // and by the elements
    let el_kg = |s: &[(Thing, f64)]| -> [f64; N_EL] {
        let mut v = [0.0; N_EL];
        for &(t, mol) in s {
            for (e, n) in t.formula_in(sea).unwrap() {
                v[e as usize] += mol * n as f64 * phase::atomic_weight(e).unwrap() / 1000.0;
            }
        }
        v
    };
    let mut start = drawn;
    start.extend(run.free.iter().chain(&run.priming).cloned());
    let (a, b) = (el_kg(&start), el_kg(&run.end));
    for i in 0..N_EL {
        assert!((a[i] - b[i]).abs() < 2e-5 * a.iter().sum::<f64>(), "{label}: element {i}: {} against {}", a[i], b[i]);
    }
}

#[test]
fn mass_is_conserved_through_a_planned_chain() {
    let mut stock = seed22_stock();
    stock.push((m(Phase::Ilmenite), 5_000.0));
    for (target, kg) in [(Product::MildSteel, 1000.0), (Product::Aluminium, 500.0), (Product::Magnesium, 200.0), (Product::Glass, 300.0), (Product::Titanium, 50.0)] {
        let p = plan(pr(target), kg, &stock, &Settings::default()).unwrap_or_else(|e| panic!("{target:?}: {e:?}"));
        assert_conserved(&format!("{target:?}"), &p);
    }
}

#[test]
fn the_planner_finds_the_other_chains_of_a_basaltic_world() {
    let stock = seed22_stock();
    // aluminium out of albite: the lime-soda sinter, carbonation, calcination, a pot line; all from the rock and the air
    let al = plan_for(Product::Aluminium, 1000.0);
    println!("{al}");
    assert!(al.covered());
    assert!(al.steps.iter().any(|s| s.name == "sinter albite with lime"));
    assert!(al.steps.iter().any(|s| s.name.contains("Hall-Heroult") || s.name.contains("inert anode")));
    assert!(al.raw.iter().any(|r| r.0 == m(Phase::Albite)));
    assert!((60.0..220.0).contains(&al.gj_per_tonne()), "aluminium {:.0} GJ/t", al.gj_per_tonne());
    // magnesium from olivine: lime, hydrogen chloride from its own chlorine, a magnesium chloride cell
    let mg = plan_for(Product::Magnesium, 500.0);
    println!("{mg}");
    assert!(mg.covered());
    assert!(mg.raw.iter().any(|r| r.0 == m(Phase::Forsterite) || r.0 == m(Phase::Fayalite) || r.0 == m(Phase::Tremolite) || r.0 == m(Phase::Clinochlore) || r.0 == m(Phase::Calcite)));
    // titanium from ilmenite needs the mineral, which this stock lacks: the plan reports the shortfall
    let ti = plan(pr(Product::Titanium), 100.0, &stock, &Settings::default()).unwrap();
    assert!(!ti.covered() && ti.shortfall.iter().any(|s| s.0 == m(Phase::Ilmenite) || s.0 == m(Phase::Rutile) || matches!(s.0, Thing::Mineral(_))), "{:?}", ti.shortfall);
    // with a tonne of ilmenite in hand it is covered
    let mut with = stock.clone();
    with.push((m(Phase::Ilmenite), 1000.0));
    let ti = plan(pr(Product::Titanium), 100.0, &with, &Settings::default()).unwrap();
    println!("{ti}");
    assert!(ti.covered(), "{:?}", ti.shortfall);
    assert!(ti.steps.iter().any(|s| s.name == "reduce ilmenite with hydrogen"));
    // soda-lime glass from sand, limestone and salt: caustic soda by chlor-alkali, soda ash from it and the air's CO2
    let mut with = stock.clone();
    with.push((m(Phase::Quartz), 20_000.0));
    let gl = plan(pr(Product::Glass), 500.0, &with, &Settings::default()).unwrap();
    println!("{gl}");
    assert!(gl.covered());
    assert!(gl.steps.iter().any(|s| s.name == "melt glass") && gl.steps.iter().any(|s| s.name == "split brine (chlor-alkali)"));
    // plaster: gypsum cooked, the gypsum from sulphuric acid and lime or from the sea (the cheaper is taken)
    let mut with = stock.clone();
    with.push((m(Phase::Pyrite), 5_000.0));
    let pl = plan(pr(Product::Plaster), 200.0, &with, &Settings::default()).unwrap();
    println!("{pl}");
    assert!(pl.covered() && pl.steps.iter().any(|s| s.name == "cook gypsum to plaster"));
}

#[test]
fn the_planner_takes_the_cheaper_ore_and_reports_what_it_needs() {
    // iron out of hematite (1.5 hydrogen an iron) or out of fayalite (1 hydrogen an iron, but 1400 C): the planner takes the
    // cheaper under the model, and the plan with both in hand costs what the cheaper alone does
    let hem_only: Vec<(Thing, f64)> = vec![(m(Phase::Hematite), 5_000.0)];
    let fay_only: Vec<(Thing, f64)> = vec![(m(Phase::Fayalite), 5_000.0)];
    let both: Vec<(Thing, f64)> = vec![(m(Phase::Hematite), 5_000.0), (m(Phase::Fayalite), 5_000.0)];
    let set = Settings::default();
    let a = plan(pr(Product::Iron), 1000.0, &hem_only, &set).unwrap();
    let b = plan(pr(Product::Iron), 1000.0, &fay_only, &set).unwrap();
    let c = plan(pr(Product::Iron), 1000.0, &both, &set).unwrap();
    println!("iron: hematite {:.2} GJ/t, fayalite {:.2} GJ/t, both in hand {:.2} GJ/t", a.gj_per_tonne(), b.gj_per_tonne(), c.gj_per_tonne());
    assert!(a.covered() && b.covered() && c.covered());
    assert!((c.total_kj - a.total_kj.min(b.total_kj)).abs() < 1e-6 * a.total_kj, "the cheaper route is taken");
    assert!(a.steps.iter().any(|s| s.name == "reduce hematite with hydrogen") && b.steps.iter().any(|s| s.name.starts_with("reduce fayalite")));
    let mut stock = seed22_stock();
    stock.push((m(Phase::Hematite), 5_000.0));
    let p = plan(pr(Product::Iron), 1000.0, &stock, &set).unwrap();
    println!("{p}");
    assert!(p.covered());
    // ask for more iron than the cheap ore holds: the rest comes from the dearer, and none is short
    let small: Vec<(Thing, f64)> = vec![(m(Phase::Hematite), 1_000.0), (m(Phase::Fayalite), 1_000.0)];
    let p = plan(pr(Product::Iron), 1000.0, &small, &set).unwrap();
    println!("{p}");
    assert!(p.covered() && p.raw.iter().any(|r| r.0 == m(Phase::Hematite)) && p.raw.iter().any(|r| r.0 == m(Phase::Fayalite)), "{:?}", p.raw);
    let fe_kg: f64 = p.raw.iter().map(|r| if r.0 == m(Phase::Fayalite) { r.1 * 111.69 / 203.78 } else { r.1 * 111.69 / 159.69 }).sum();
    assert!((fe_kg - 1000.0).abs() < 1.0, "{fe_kg} kg of iron in the ore drawn");
    // an empty stock: the plan is made, and it says what is missing
    let p = plan(pr(Product::Iron), 1000.0, &[], &Settings::default()).unwrap();
    assert!(!p.covered() && !p.shortfall.is_empty());
    // the same with the stock no limit: the plan lists the raw minerals it takes, and picks the cheap ore
    let unlimited = Settings { unlimited_raw: true, ..Settings::default() };
    let p = plan(pr(Product::Iron), 1000.0, &[], &unlimited).unwrap();
    println!("{p}");
    assert!(p.covered() && p.raw.iter().any(|r| r.0.formula().unwrap().iter().any(|&(e, _)| e == El::Fe)), "an iron mineral is drawn: {:?}", p.raw);
    assert!(p.gj_per_tonne() <= b.gj_per_tonne() + 1e-9, "no dearer than the fayalite plan");
    // heat reuse lowers the bill, never raises it
    let off = Settings { heat_recovery: 0.0, ..Settings::default() };
    let a = plan(pr(Product::Iron), 1000.0, &stock, &off).unwrap();
    let b = plan(pr(Product::Iron), 1000.0, &stock, &Settings::default()).unwrap();
    assert!(b.total_kj <= a.total_kj * (1.0 + 1e-9), "{} against {}", b.total_kj, a.total_kj);
    // the veins: gold refined from a haul's vein element
    let g = plan(pr(Product::Gold), 1.0, &[(Thing::Element(El::Au), 2.0)], &Settings::default()).unwrap();
    assert!(g.covered() && g.steps.len() == 1 && g.steps[0].name == "refine vein gold");
    let g = plan(pr(Product::Gold), 1.0, &[], &Settings::default()).unwrap();
    assert!(!g.covered());
}

#[test]
fn a_hauls_veins_and_waters_become_a_stock() {
    let mut el = [0.0; N_EL];
    el[El::Au as usize] = 0.002;
    el[El::B as usize] = 0.5;
    let h = Haul { minerals: vec![(Mineral::Water, 100.0), (Mineral::Phase(Phase::Aragonite), 50.0), (Mineral::Phase(Phase::Calcite), 10.0), (Mineral::Trace, 0.502), (Mineral::Gas, 3.0)], elements: el };
    let s = stock_of_haul(&h);
    assert!(s.iter().any(|x| x.0 == pr(Product::Water) && (x.1 - 100.0).abs() < 1e-12));
    assert!(s.iter().any(|x| x.0 == m(Phase::Calcite) && (x.1 - 60.0).abs() < 1e-12), "aragonite and calcite are one stock: {s:?}");
    assert!(s.iter().any(|x| x.0 == Thing::Element(El::Au) && (x.1 - 0.002).abs() < 1e-12));
    assert!(s.iter().any(|x| x.0 == Thing::Element(El::B)));
    assert!(s.iter().all(|x| x.0 != Thing::Mineral(Mineral::Trace) && x.0 != Thing::Mineral(Mineral::Gas)));
    // boron refines: the plan takes the haul's element to the product
    let b = plan(pr(Product::Boron), 0.4, &s, &Settings::default()).unwrap();
    assert!(b.covered() && b.steps[0].name == "refine vein boron");
}

#[test]
fn a_chain_runs_on_the_old_interface_too() {
    // limestone to clinker, by way of a stock: the mass in is the mass out (the makeup tests' own check)
    let all = recipes();
    let clinker = all.iter().find(|r| r.name == "burn cement clinker").unwrap();
    let mut stock = vec![(m(Phase::Calcite), 30.0), (m(Phase::Quartz), 10.0)];
    let before = mass_kg(&stock);
    clinker.run(&mut stock, 10.0).expect("enough stock");
    assert!((mass_kg(&stock) - before).abs() < 1e-6 * before);
    assert!(clinker.run(&mut stock, 1.0).is_err());
    let _ = refine_metals(1.0, &[0.0; N_EL]);
}

/// Seed 22's real bake, if it is on this machine: the planner on the rock the chemistry made.
#[test]
fn the_planner_on_the_baked_crust() {
    let Ok(bytes) = std::fs::read("target/planet-cache/makeup/strata-v1-22-n8.bin") else {
        println!("no bake here: skipped");
        return;
    };
    let Some(strata) = crate::world::makeup::Strata::from_bytes(&bytes) else { return };
    // every phase's moles over every column, as a stock of 5,000 t of the realm's rock (mass fractions)
    let mut mol = std::collections::BTreeMap::new();
    for c in &strata.cols {
        for b in &c.beds {
            for &(p, n) in &b.phases {
                *mol.entry(p).or_insert(0.0f64) += n as f64;
            }
        }
    }
    let total: f64 = mol.iter().map(|(&p, &n)| n * m(p).molar_mass().unwrap()).sum();
    let stock: Vec<(Thing, f64)> = mol.iter().map(|(&p, &n)| (m(p), 5.0e6 * n * m(p).molar_mass().unwrap() / total)).collect();
    println!("{} phases, {:.0} kg of rock", stock.len(), stock.iter().map(|x| x.1).sum::<f64>());
    let p = plan(pr(Product::MildSteel), 1000.0, &stock, &Settings::default()).unwrap();
    println!("{p}");
    assert!(p.covered(), "{:?}", p.shortfall);
}

// ───────────────────────── acids and plasters with no pyrite ─────────────────────────

/// Seed 22's common minerals and nothing that holds sulphur or salt: basement rock, olivine cumulate, limestone, and an opal
/// (a volcanic glass's silica). The sea, the air, the water and electricity do the rest.
fn common_stock() -> Vec<(Thing, f64)> {
    let mut s: Vec<(Thing, f64)> = seed22_stock().into_iter().filter(|x| x.0 != m(Phase::Halite)).collect();
    s.push((m(Phase::Opal), 50_000.0));
    s
}

fn names(p: &plan::Plan) -> Vec<&'static str> {
    p.steps.iter().map(|s| s.name).collect()
}

#[test]
fn sulphuric_acid_from_the_sea_with_no_pyrite() {
    let stock = common_stock();
    assert!(stock.iter().all(|x| x.0 != m(Phase::Pyrite)));
    let p = plan(pr(Product::SulfuricAcid), 1000.0, &stock, &Settings::default()).unwrap();
    println!("{p}");
    assert!(p.covered(), "{:?}", p.shortfall);
    assert!(p.raw.iter().all(|r| r.0 != m(Phase::Pyrite)));
    // the sea's sulphate: lime precipitates it as gypsum (with the magnesium as brucite), the gypsum is decomposed to sulphur
    // dioxide and lime (the lime goes back to the sea), the dioxide is oxidised with the cell's oxygen and absorbed
    assert!(p.free.iter().any(|f| f.0 == pr(Product::Seawater)), "sea water is drawn: {:?}", p.free);
    let n = names(&p);
    assert!(n.contains(&"treat sea water with lime (the bittern process)") && n.contains(&"oxidise sulfur dioxide (contact process)") && n.contains(&"absorb sulfur trioxide in water"), "{n:?}");
    assert!(n.iter().any(|s| s.starts_with("decompose anhydrite") || s.starts_with("decompose magnesium sulfate")), "{n:?}");
    // 1,000 kg of acid is 10,196 mol of sulphur: ~364 t of sea water at 28 mol a tonne
    let sea = p.free.iter().find(|f| f.0 == pr(Product::Seawater)).unwrap().1;
    assert!((sea / 1000.0 - 10_196.0 / 28.0).abs() < 8.0, "{} t of sea water", sea / 1000.0);
    // magnesium hydroxide, the sea's other gift, is a by-product
    assert!(p.by_products.iter().any(|b| b.0 == m(Phase::Brucite) || b.0 == pr(Product::Magnesia)), "{:?}", p.by_products);
    println!("sulphuric acid from the sea: {:.1} GJ/t", p.gj_per_tonne());
    assert!((10.0..200.0).contains(&p.gj_per_tonne()));
    assert_conserved("sulphuric acid from the sea", &p);
}

#[test]
fn hydrochloric_acid_from_sea_salt() {
    let stock = common_stock();
    for (target, kg) in [(Product::HydrogenChloride, 1000.0), (Product::HydrochloricAcid, 1000.0)] {
        let p = plan(pr(target), kg, &stock, &Settings::default()).unwrap();
        println!("{p}");
        assert!(p.covered());
        // no halite in the stock: the salt is the sea's, crystallised in a multi-effect still, and split in a chlor-alkali cell
        assert!(p.raw.iter().all(|r| r.0 != m(Phase::Halite)));
        let n = names(&p);
        assert!(n.contains(&"split brine (chlor-alkali)") && n.contains(&"burn hydrogen in chlorine"), "{n:?}");
        assert!(n.iter().any(|s| s.starts_with("evaporate")), "{n:?}");
        println!("{target:?}: {:.1} GJ/t", p.gj_per_tonne());
        assert_conserved(&format!("{target:?}"), &p);
    }
    // the same acid by a second, independent road: the sea's magnesium chloride and steam give magnesia and hydrogen chloride
    // (a coast, no halite, and the chlor-alkali cell shut)
    let bittern = vec![(pr(Product::MagnesiumChloride), 40_000.0)];
    let p = plan(pr(Product::HydrogenChloride), 100.0, &bittern, &Settings { coast: false, ..Settings::default() }).unwrap();
    assert!(p.covered() && names(&p).contains(&"pyrohydrolyse magnesium chloride"), "{:?}", names(&p));
    assert_conserved("HCl by pyrohydrolysis", &p);
}

#[test]
fn plasters_and_binders_from_what_is_common() {
    let stock = common_stock();
    let mut routes = Vec::new();
    for (target, kg, must) in [
        (Product::Plaster, 1000.0, "cook gypsum to plaster"),
        (Product::SlakedLime, 1000.0, "slake lime"),
        (Product::HydraulicLime, 1000.0, "mix hydraulic lime"),
        (Product::SorelCement, 1000.0, "mix magnesia (Sorel) cement"),
        (Product::PozzolanicMortar, 1000.0, "mix lime-pozzolan mortar"),
    ] {
        let p = plan(pr(target), kg, &stock, &Settings::default()).unwrap_or_else(|e| panic!("{target:?}: {e:?}"));
        println!("{p}");
        assert!(p.covered(), "{target:?}: short {:?}", p.shortfall);
        assert!(names(&p).contains(&must), "{target:?}: {:?}", names(&p));
        assert!(p.raw.iter().all(|r| r.0 != m(Phase::Pyrite) && r.0 != m(Phase::Gypsum)), "{target:?}: {:?}", p.raw);
        routes.push((target, p.gj_per_tonne()));
        assert_conserved(&format!("{target:?}"), &p);
    }
    println!("binders: {routes:?}");
    // the gypsum plaster's gypsum is the sea's (lime-bittern, or the evaporation's anhydrite hydrated)
    let pl = plan(pr(Product::Plaster), 1000.0, &stock, &Settings::default()).unwrap();
    assert!(pl.free.iter().any(|f| f.0 == pr(Product::Seawater)), "{:?}", pl.free);
    // lime plaster sets by carbonation in the air: slaked lime + CO2 -> calcite + water, the CO2 the air's
    let cure = rec("cure lime mortar (takes up carbon dioxide)");
    assert!(cure.kj < -100.0 && cure.dg(298.15).unwrap() < -50.0, "{} {:?}", cure.kj, cure.dg(298.15));
    // the setting recipes are exothermic and feasible where they run
    for name in ["set plaster", "set hydraulic lime", "set lime-pozzolan mortar", "mix magnesia (Sorel) cement"] {
        let r = rec(name);
        assert!(r.kj < 0.0 && r.dg(r.t_c.unwrap() + 273.15).unwrap() < 0.0, "{name}: {} {:?}", r.kj, r.dg(r.t_c.unwrap() + 273.15));
    }
    // a clay plaster is clay and sand
    let clay = plan(pr(Product::ClayPlaster), 100.0, &[(m(Phase::Kaolinite), 1000.0), (m(Phase::Quartz), 1000.0)], &Settings::default()).unwrap();
    assert!(clay.covered() && clay.steps.len() == 1, "{clay}");
    assert_conserved("clay plaster", &clay);
}

#[test]
fn every_sulphur_source_reaches_sulphuric_acid_on_its_own() {
    // each source alone, on a coast with no sea (the sea is its own source, above): the planner finds its road
    let no_sea = Settings { coast: false, ..Settings::default() };
    let cases: Vec<(&str, Vec<(Thing, f64)>, &str)> = vec![
        ("pyrite", vec![(m(Phase::Pyrite), 5_000.0)], "roast pyrite"),
        ("anhydrite", vec![(m(Phase::Anhydrite), 5_000.0)], "decompose anhydrite"),
        ("gypsum", vec![(m(Phase::Gypsum), 5_000.0)], "dry gypsum to anhydrite"),
        ("epsomite", vec![(m(Phase::Epsomite), 8_000.0)], "decompose magnesium sulfate"),
        ("thenardite", vec![(Thing::Mineral(Mineral::Salt(crate::world::chem::brine::Salt::Thenardite)), 5_000.0)], "reduce sodium sulfate with hydrogen"),
        ("mirabilite", vec![(Thing::Mineral(Mineral::Salt(crate::world::chem::brine::Salt::Mirabilite)), 12_000.0)], "dry mirabilite to sodium sulfate"),
        ("volcanic sulphur dioxide", vec![(pr(Product::SulfurDioxide), 1_000.0)], "oxidise sulfur dioxide (contact process)"),
        ("volcanic hydrogen sulphide", vec![(pr(Product::HydrogenSulfide), 1_000.0)], "burn hydrogen sulfide to sulfur dioxide"),
        ("fumarole sulphur crust", vec![(pr(Product::Sulfur), 1_000.0)], "burn sulfur"),
        ("the rock's own sulphur", vec![(Thing::Element(El::S), 1_000.0)], "recover sulfur from the rock (crush, roast, wash)"),
    ];
    for (label, stock, must) in cases {
        let p = plan(pr(Product::SulfuricAcid), 1000.0, &stock, &no_sea).unwrap_or_else(|e| panic!("{label}: {e:?}"));
        println!("{label}: {:.1} GJ/t sulphuric acid, {} steps", p.gj_per_tonne(), p.steps.len());
        assert!(p.covered(), "{label}: short {:?}", p.shortfall);
        assert!(names(&p).iter().any(|n| n.starts_with(must)), "{label}: {:?}", names(&p));
        assert!(p.free.iter().all(|f| f.0 != pr(Product::Seawater)), "{label}: no sea");
        assert_conserved(label, &p);
    }
    // sulphate -> hydrogen sulphide -> Claus: the calcium sulphide road, the second way out of anhydrite
    let p = plan(pr(Product::Sulfur), 100.0, &[(m(Phase::Anhydrite), 1_000.0)], &no_sea).unwrap();
    assert!(p.covered());
    let ca_s = rec("reduce anhydrite to calcium sulfide with hydrogen");
    let h2s = rec("free hydrogen sulfide from calcium sulfide with carbon dioxide");
    assert!(ca_s.kj.abs() < 15.0 && h2s.kj < -60.0, "{} {}", ca_s.kj, h2s.kj);
    assert_conserved("sulphur from anhydrite", &p);
}

#[test]
fn acids_that_need_no_sulphur() {
    let no_sea = Settings { coast: false, ..Settings::default() };
    // nitric acid: the air's nitrogen, water's hydrogen, the cell's oxygen: ammonia, Ostwald oxidation, absorption
    let p = plan(pr(Product::NitricAcid), 1000.0, &[], &no_sea).unwrap();
    println!("{p}");
    assert!(p.covered() && p.raw.is_empty(), "nothing from the ground: {:?}", p.raw);
    let n = names(&p);
    for step in ["make ammonia (Haber-Bosch)", "oxidise ammonia to nitric oxide (Ostwald)", "oxidise nitric oxide to nitrogen dioxide", "absorb nitrogen dioxide in water (nitric acid)"] {
        assert!(n.contains(&step), "{step} in {n:?}");
    }
    assert!(p.free.iter().any(|f| f.0 == pr(Product::AirNitrogen)));
    println!("nitric acid (70 %): {:.1} GJ/t", p.gj_per_tonne());
    assert_conserved("nitric acid", &p);
    // phosphoric acid from apatite where a composition holds it: the furnace, the burner, the hydrator
    let p = plan(pr(Product::PhosphoricAcid), 1000.0, &[(m(Phase::Apatite), 20_000.0), (m(Phase::Quartz), 20_000.0)], &no_sea).unwrap();
    println!("{p}");
    assert!(p.covered(), "{:?}", p.shortfall);
    assert!(names(&p).contains(&"reduce apatite with carbon and silica (phosphorus furnace)"));
    assert_conserved("phosphoric acid", &p);
    // boric acid from the boron veins
    let p = plan(pr(Product::BoricAcid), 100.0, &[(Thing::Element(El::B), 100.0)], &no_sea).unwrap();
    assert!(p.covered() && names(&p).contains(&"hydrate boric oxide to boric acid") && names(&p).contains(&"oxidise boron to boric oxide"), "{:?}", names(&p));
    assert_conserved("boric acid", &p);
    // carbonic chemistry: baking soda from soda ash, the air's CO2 and water; soda ash from sea salt
    let p = plan(pr(Product::SodiumBicarbonate), 1000.0, &common_stock(), &Settings::default()).unwrap();
    println!("{p}");
    assert!(p.covered() && names(&p).contains(&"make sodium bicarbonate from soda ash, carbon dioxide and water"));
    assert_conserved("sodium bicarbonate", &p);
}

#[test]
fn a_volcano_and_its_glass_become_stocks() {
    use crate::world::fluids::Fumarole;
    // a magmatic fumarole: 365 thousand tonnes of steam a year, with sulphur gases (judgment: 1 % SO2, 0.3 % H2S by mass of it)
    let f = Fumarole { at: (3, 4), warm: 4000, steam: 365, sulphur: true };
    let s = fumarole_stock(&f);
    let kg = |t: Product| s.iter().find(|x| x.0 == pr(t)).map_or(0.0, |x| x.1);
    assert!((kg(Product::Steam) - 3.65e8).abs() < 1.0 && (kg(Product::SulfurDioxide) - 3.65e6).abs() < 1.0 && kg(Product::HydrogenSulfide) > 1.0e6);
    // a wet vent (ground water boiled by a dike) has steam only
    let w = fumarole_stock(&Fumarole { sulphur: false, ..f });
    assert_eq!(w.len(), 1);
    // its year of gas makes sulphuric acid on an inland works (no pyrite, no sea): the dioxide is oxidised and absorbed
    let p = plan(pr(Product::SulfuricAcid), 100_000.0, &s, &Settings { coast: false, ..Settings::default() }).unwrap();
    assert!(p.covered(), "{:?}", p.shortfall);
    assert!(names(&p).contains(&"oxidise sulfur dioxide (contact process)") && names(&p).contains(&"absorb sulfur trioxide in water"), "{:?}", names(&p));
    // its hydrogen sulphide goes the Claus way when there is no dioxide to oxidise
    let h2s = fumarole_stock(&f).into_iter().filter(|x| x.0 == pr(Product::HydrogenSulfide)).collect::<Vec<_>>();
    let p = plan(pr(Product::SulfuricAcid), 10_000.0, &h2s, &Settings { coast: false, ..Settings::default() }).unwrap();
    assert!(p.covered() && names(&p).contains(&"burn hydrogen sulfide to sulfur dioxide"), "{:?}", names(&p));
    let p = plan(pr(Product::SulfuricAcid), 100_000.0, &s, &Settings { coast: false, ..Settings::default() }).unwrap();
    println!("a fumarole's gas: {:.1} GJ/t of sulphuric acid", p.gj_per_tonne());
    assert_conserved("fumarole gas", &p);
    // a basaltic glass (SiO2 50, Al2O3 14, CaO 11, MgO 7, % by mass): its reactive oxides, opal first
    let w = |e: El| phase::atomic_weight(e).unwrap();
    let mut gl = [0.0; N_EL];
    gl[El::Si as usize] = 0.50 * w(El::Si) / (w(El::Si) + 2.0 * w(El::O));
    gl[El::Al as usize] = 0.14 * 2.0 * w(El::Al) / (2.0 * w(El::Al) + 3.0 * w(El::O));
    gl[El::Ca as usize] = 0.11 * w(El::Ca) / (w(El::Ca) + w(El::O));
    gl[El::Mg as usize] = 0.07 * w(El::Mg) / (w(El::Mg) + w(El::O));
    let st = stock_of_glass(1000.0, &gl);
    let get = |t: Thing| st.iter().find(|x| x.0 == t).map_or(0.0, |x| x.1);
    assert!((get(m(Phase::Opal)) - 500.0).abs() < 0.01 && (get(pr(Product::Alumina)) - 140.0).abs() < 0.01 && (get(pr(Product::Lime)) - 110.0).abs() < 0.01 && (get(pr(Product::Magnesia)) - 70.0).abs() < 0.01, "{st:?}");
    // a pozzolanic mortar from the glass and the limestone: the glass's silica carries the lime
    let mut stock = vec![(m(Phase::Calcite), 100_000.0)];
    stock.extend(st);
    let p = plan(pr(Product::PozzolanicMortar), 1000.0, &stock, &Settings::default()).unwrap();
    assert!(p.covered() && p.raw.iter().any(|r| r.0 == m(Phase::Opal)), "{p}");
    assert_conserved("glass pozzolan", &p);
    // the rock's own sulphur: a haul's sulphur beyond its minerals' formulas
    let mut el = [0.0; N_EL];
    el[El::S as usize] = 18.62 + 5.0; // 100 kg of gypsum holds 18.62 kg of sulphur
    let h = Haul { minerals: vec![(Mineral::Phase(Phase::Gypsum), 100.0)], elements: el };
    let sk = stock_of_haul(&h);
    let s_el = sk.iter().find(|x| x.0 == Thing::Element(El::S)).map_or(0.0, |x| x.1);
    assert!((s_el - 5.0).abs() < 0.02, "{s_el} kg of rock sulphur");
}

#[test]
fn every_product_can_be_planned_and_conserves_mass() {
    // a rich stock (seed 22's rock and what a world with veins, evaporites and a volcano adds) and a coast: every product has a
    // road, the planner finds it without the solver stalling, and each chain runs on what it draws
    let mut stock = common_stock();
    for (p, kg) in [(Phase::Pyrite, 1.0e5), (Phase::Hematite, 1.0e5), (Phase::Ilmenite, 1.0e5), (Phase::Kaolinite, 1.0e5), (Phase::Quartz, 1.0e6), (Phase::Apatite, 1.0e5), (Phase::Dolomite, 1.0e5), (Phase::Halite, 1.0e5)] {
        stock.push((m(p), kg));
    }
    for e in [El::Cu, El::Zn, El::Pb, El::Sn, El::Ag, El::Au, El::Cr, El::B, El::S] {
        stock.push((Thing::Element(e), 1.0e5));
    }
    let mut n = 0;
    for &t in Product::ALL {
        if pr(t).is_free() {
            continue; // the sea, the air and the water are drawn, not made
        }
        let p = match plan(pr(t), 100.0, &stock, &Settings::default()) {
            Ok(p) => p,
            Err(e) => panic!("{t:?}: {e:?}"),
        };
        assert!(p.covered(), "{t:?}: short {:?}", p.shortfall);
        assert!(p.gj_per_tonne().is_finite() && p.gj_per_tonne() >= 0.0, "{t:?}: {} GJ/t", p.gj_per_tonne());
        assert_conserved(&format!("{t:?}"), &p);
        n += 1;
    }
    assert_eq!(n, Product::ALL.len() - 4);
}

#[test]
fn the_seas_formula_is_millero_and_the_salts_map_to_phases() {
    // a tonne of sea water: Millero 2008's reference composition in whole moles, charge balanced, 1,000 kg
    let sea = pr(Product::Seawater);
    let kg = sea.molar_mass().unwrap() / 1000.0;
    assert!((kg - 1000.0).abs() < 1.5, "{kg} kg");
    let f = sea.formula().unwrap();
    let n = |e: El| f.iter().find(|x| x.0 == e).map_or(0, |x| x.1) as f64;
    let ratio = |e: El, mmol_per_kg: f64| n(e) / mmol_per_kg;
    for (e, mmol) in [(El::Na, 468.97), (El::Mg, 52.82), (El::Ca, 10.28), (El::K, 10.21), (El::Cl, 545.87), (El::S, 28.24)] {
        let r = ratio(e, mmol);
        assert!((0.95..1.05).contains(&r), "{e:?}: {} of {mmol} (Millero)", n(e));
    }
    // the cations' charge equals the anions': Na + K + 2 Mg + 2 Ca = Cl + 2 SO4
    assert_eq!(n(El::Na) + n(El::K) + 2.0 * n(El::Mg) + 2.0 * n(El::Ca), n(El::Cl) + 2.0 * n(El::S));
    // every brine salt with a table phase is that phase, with the same formula
    use crate::world::chem::brine::Salt;
    for s in Salt::ALL {
        if let Some(p) = s.phase() {
            let (a, b) = (Thing::Mineral(Mineral::Salt(s)), m(p));
            assert_eq!(a.canon(), b.canon(), "{}", s.name());
            let fa: std::collections::BTreeMap<_, _> = a.formula().unwrap().into_iter().map(|(e, n)| (e as usize, n)).collect();
            let fb: std::collections::BTreeMap<_, _> = b.formula().unwrap().into_iter().map(|(e, n)| (e as usize, n)).collect();
            // (the table may write a salt in its own units: the same elements, in a whole factor)
            assert_eq!(fa.keys().collect::<Vec<_>>(), fb.keys().collect::<Vec<_>>(), "{}: the same elements", s.name());
        }
    }
}

#[test]
fn without_limestone_the_steels_carbon_is_the_airs() {
    let stock: Vec<(Thing, f64)> = seed22_stock().into_iter().filter(|x| !matches!(x.0, Thing::Mineral(Mineral::Phase(Phase::Calcite | Phase::Aragonite)))).collect();
    let p = plan(pr(Product::MildSteel), 1000.0, &stock, &Settings::default()).unwrap();
    println!("{p}");
    assert!(p.covered());
    assert!(p.free.iter().any(|f| f.0 == pr(Product::AirCarbonDioxide)), "carbon from the air's CO2: {:?}", p.free);
    assert!(p.steps.iter().any(|s| s.name == "capture carbon dioxide from the air"));
    // no lime, so the fayalite goes unfluxed (or by its own cell)
    assert!(p.steps.iter().any(|s| s.name == "reduce fayalite with hydrogen" || s.name == "electrolyse molten fayalite"));
    // 178.7 mol of carbon: 7.9 kg of CO2
    let co2 = p.free.iter().find(|f| f.0 == pr(Product::AirCarbonDioxide)).unwrap().1;
    assert!((co2 - 178.68 * 0.04401).abs() < 0.2, "{co2} kg of CO2 from the air");
}

#[test]
fn a_plan_is_the_cheapest_route_not_a_route() {
    // the planner's answer is never dearer than a chain written by hand: iron from fayalite by the hydrogen the cell makes
    let fay = rec("reduce fayalite with hydrogen");
    let cell = rec("split steam (solid-oxide cell)");
    // 1 Fe = half a fayalite = 1 H2 = half a cell: the hand-written chain's energy, kJ per mole of iron
    let by_hand = 0.5 * fay.energy().total_in() + 0.5 * cell.energy().total_in();
    let p = plan(pr(Product::Iron), 1000.0, &[(m(Phase::Fayalite), 5_000.0)], &Settings::default()).unwrap();
    let per_mol = p.total_kj / (1000.0 * 1000.0 / 55.845);
    println!("iron: planner {per_mol:.1} kJ/mol, by hand {by_hand:.1}");
    assert!(per_mol <= by_hand * (1.0 + 1e-6), "{per_mol} against {by_hand}");
    assert!((per_mol - by_hand).abs() < 0.02 * by_hand, "and it is that chain");
    // each of the planned steps names a works that exists, and its hours follow its rate
    for s in &p.steps {
        let r = rec(s.name);
        assert!((s.hours - s.extent / r.rate().extents_per_h).abs() < 1e-9 * s.hours.max(1.0));
        assert!(p.works_hours.iter().any(|w| w.0 == s.works));
    }
}

/// The report the docs quote: run with `--ignored --nocapture`. Each product from seed 22's own minerals (the bed mix of
/// `seed22_stock`, plus a quartz sand), with the one mineral seed 22 lacks that the chain needs added where it is named.
#[test]
#[ignore]
fn industry_report() {
    let base = || {
        let mut s = seed22_stock();
        s.push((m(Phase::Quartz), 200_000.0));
        s
    };
    let with = |extra: &[(Phase, f64)]| {
        let mut s = base();
        for &(p, kg) in extra {
            s.push((m(p), kg));
        }
        s
    };
    let no_limestone = || base().into_iter().filter(|x| !matches!(x.0, Thing::Mineral(Mineral::Phase(Phase::Calcite | Phase::Aragonite)))).collect::<Vec<_>>();
    let cases: Vec<(&str, Product, f64, Vec<(Thing, f64)>)> = vec![
        ("hydrogen", Product::Hydrogen, 1000.0, base()),
        ("oxygen", Product::Oxygen, 1000.0, base()),
        ("carbon dioxide (from limestone)", Product::CarbonDioxide, 1000.0, base()),
        ("carbon dioxide (the air's)", Product::CarbonDioxide, 1000.0, no_limestone()),
        ("carbon (limestone's CO2)", Product::Carbon, 1000.0, base()),
        ("carbon (the air's CO2)", Product::Carbon, 1000.0, no_limestone()),
        ("ammonia", Product::Ammonia, 1000.0, base()),
        ("lime", Product::Lime, 1000.0, base()),
        ("magnesia", Product::Magnesia, 1000.0, base()),
        ("iron (fayalite)", Product::Iron, 1000.0, base()),
        ("iron (hematite)", Product::Iron, 1000.0, vec![(m(Phase::Hematite), 5000.0)]),
        ("mild steel", Product::MildSteel, 1000.0, base()),
        ("mild steel, no limestone", Product::MildSteel, 1000.0, no_limestone()),
        ("tool steel", Product::ToolSteel, 1000.0, base()),
        ("cast iron", Product::CastIron, 1000.0, base()),
        ("silicon", Product::Silicon, 1000.0, base()),
        ("alumina (albite)", Product::Alumina, 1000.0, base()),
        ("alumina (kaolinite)", Product::Alumina, 1000.0, with(&[(Phase::Kaolinite, 20_000.0)])),
        ("aluminium (albite)", Product::Aluminium, 1000.0, base()),
        ("aluminium-magnesium alloy", Product::AluminiumMagnesium, 1000.0, base()),
        ("magnesium", Product::Magnesium, 1000.0, base()),
        ("titanium", Product::Titanium, 1000.0, with(&[(Phase::Ilmenite, 20_000.0)])),
        ("sodium", Product::Sodium, 1000.0, base()),
        ("caustic soda", Product::CausticSoda, 1000.0, base()),
        ("soda ash", Product::SodaAsh, 1000.0, base()),
        ("chlorine", Product::Chlorine, 1000.0, base()),
        ("hydrogen chloride", Product::HydrogenChloride, 1000.0, base()),
        ("sulfuric acid", Product::SulfuricAcid, 1000.0, with(&[(Phase::Pyrite, 20_000.0)])),
        ("calcium", Product::Calcium, 1000.0, base()),
        ("glass", Product::Glass, 1000.0, base()),
        ("water glass", Product::SodiumSilicate, 1000.0, base()),
        ("cement clinker", Product::Clinker, 1000.0, base()),
        ("belite cement (from the iron slag + lime)", Product::Belite, 1000.0, base()),
        ("slaked lime", Product::SlakedLime, 1000.0, base()),
        ("fired clay", Product::FiredClay, 1000.0, with(&[(Phase::Kaolinite, 20_000.0)])),
        ("plaster", Product::Plaster, 1000.0, with(&[(Phase::Pyrite, 20_000.0)])),
        ("methane", Product::Methane, 1000.0, base()),
        ("boric oxide (from vein boron)", Product::BoricOxide, 1000.0, vec![(Thing::Element(El::B), 1000.0)]),
        ("borosilicate glass", Product::Borosilicate, 1000.0, { let mut s = base(); s.push((Thing::Element(El::B), 1000.0)); s }),
        // the no-pyrite routes: common minerals, the sea, the air
        ("sulfuric acid from the sea (no pyrite)", Product::SulfuricAcid, 1000.0, common_stock()),
        ("hydrogen chloride from sea salt", Product::HydrogenChloride, 1000.0, common_stock()),
        ("hydrochloric acid, 34 % (from sea salt)", Product::HydrochloricAcid, 1000.0, common_stock()),
        ("nitric acid, 70 % (air, water)", Product::NitricAcid, 1000.0, vec![]),
        ("phosphoric acid (from apatite)", Product::PhosphoricAcid, 1000.0, vec![(m(Phase::Apatite), 20_000.0), (m(Phase::Quartz), 20_000.0)]),
        ("boric acid (from vein boron)", Product::BoricAcid, 1000.0, vec![(Thing::Element(El::B), 1000.0)]),
        ("sodium bicarbonate", Product::SodiumBicarbonate, 1000.0, common_stock()),
        ("gypsum plaster from the sea", Product::Plaster, 1000.0, common_stock()),
        ("lime plaster (slaked lime)", Product::SlakedLime, 1000.0, common_stock()),
        ("hydraulic lime", Product::HydraulicLime, 1000.0, common_stock()),
        ("lime-pozzolan mortar (opal)", Product::PozzolanicMortar, 1000.0, common_stock()),
        ("Sorel (magnesia) cement", Product::SorelCement, 1000.0, common_stock()),
        ("magnesia from the sea (brucite)", Product::Magnesia, 1000.0, vec![(m(Phase::Calcite), 1.0e6)]),
    ];
    println!();
    for (name, t, kg, stock) in cases {
        match plan(pr(t), kg, &stock, &Settings::default()) {
            Ok(p) => {
                println!("REPORT {name}: {:.2} GJ/t ({:.2} electricity + {:.2} heat) covered={}", p.gj_per_tonne(), p.energy.electric_kj / 1e6, p.external_heat_kj / 1e6, p.covered());
                print!("{p}");
            }
            Err(e) => println!("REPORT {name} {e:?}"),
        }
    }
}

/// The recipe table the docs quote (markdown rows): run with `--ignored --nocapture`.
#[test]
#[ignore]
fn recipe_table() {
    println!();
    for r in recipes() {
        let t = r.t_c.map_or(298.15, |c| c + 273.15);
        let e = r.energy();
        let fmt = |x: &[(Thing, i64)]| x.iter().map(|&(t, n)| if n == 1 { t.name() } else { format!("{n} {}", t.name()) }).collect::<Vec<_>>().join(" + ");
        let en = if e.heat_out_kj > 0.0 { format!("gives {:.0} heat", e.heat_out_kj) } else if e.electric_kj > 0.0 { format!("{:.0} electric", e.electric_kj) } else { format!("{:.0} heat", e.thermal_kj) };
        println!(
            "TABLE| {} | {} -> {} | {} | {:.0} | {:+.0} | {:+.0} | {} |",
            r.name,
            fmt(&r.inputs),
            fmt(&r.outputs),
            r.works,
            r.t_c.unwrap_or(0.0),
            r.kj,
            r.dg(t).unwrap_or(f64::NAN),
            en
        );
    }
}

// ───────────────────────── a world's own sea ─────────────────────────

/// Seed 22's sea at the present (`docs/WORLD-MAKEUP.md`: Na 472.60, Mg 53.23, Ca 10.36, K 10.29, Cl 550.09, SO4 28.45, DIC 2.064
/// mmol/kg) as the fluid the makeup holds: moles in a kilogram of the solution.
fn seed_22_sea_fluid() -> Fluid {
    let mut mol = [0.0; N_EL];
    let mmol = [(El::Na, 472.60), (El::K, 10.29), (El::Mg, 53.23), (El::Ca, 10.36), (El::Cl, 550.09), (El::S, 28.45), (El::C, 2.064)];
    for (e, x) in mmol {
        mol[e as usize] = x / 1000.0;
    }
    // the water is what is left of the kilogram once the ions are in (HCO3 for the carbon)
    let g = |e: El| phase::atomic_weight(e).unwrap();
    let solutes_g: f64 = mmol.iter().map(|&(e, x)| x / 1000.0 * g(e)).sum::<f64>() + 0.028_45 * 4.0 * g(El::O) + 0.002_064 * (g(El::H) + 3.0 * g(El::O));
    let w = (1000.0 - solutes_g) / (2.0 * g(El::H) + g(El::O));
    mol[El::H as usize] = 2.0 * w + 0.002_064;
    mol[El::O as usize] = w + 4.0 * 0.028_45 + 3.0 * 0.002_064;
    Fluid::of_moles("sea water (seed 22's, from the docs)", &mol, w)
}

fn sea_t(p: &plan::Plan) -> f64 {
    p.free.iter().find(|f| f.0 == pr(Product::Seawater)).expect("sea water is drawn").1 / 1000.0
}

/// 1,000 kg of sulphuric acid from the sea at a coast, in a world whose sea is `sea`: the plan, the tonnes of sea water it draws.
fn acid_from(sea: Sea) -> (plan::Plan, f64) {
    let p = plan(pr(Product::SulfuricAcid), 1000.0, &common_stock(), &Settings { sea, ..Settings::default() }).unwrap_or_else(|e| panic!("{sea:?}: {e:?}"));
    assert!(p.covered(), "{:?}", p.shortfall);
    assert!(names(&p).contains(&"treat sea water with lime (the bittern process)") && names(&p).contains(&"absorb sulfur trioxide in water"), "{:?}", names(&p));
    assert_eq!(p.sea, sea);
    let t = sea_t(&p);
    (p, t)
}

#[test]
fn the_millero_sea_is_the_recipes_as_they_were_typed() {
    let m = Sea::MILLERO;
    assert!(m.workable() && m.charge_balanced());
    assert_eq!(m.formula(), Product::Seawater.formula().to_vec(), "the seawater product's formula");
    assert_eq!(m.brine_formula(), Product::SeaBrine.formula().to_vec(), "the brine product's formula");
    assert_eq!((m.ca_brine(), m.mgso4(), m.brine_water()), (33, 18, 53_514));
    for t in [pr(Product::Seawater), pr(Product::SeaBrine)] {
        assert_eq!(t.formula_in(&m), t.formula());
        assert_eq!(t.molar_mass_in(&m), t.molar_mass());
    }
    let (a, b) = (recipes(), recipes_in(&m));
    assert_eq!(a.len(), b.len());
    for (x, y) in a.iter().zip(&b) {
        assert_eq!((x.name, &x.inputs, &x.outputs, x.kj, x.t_c), (y.name, &y.inputs, &y.outputs, y.kj, y.t_c));
    }
    // the three sea recipes as typed before the numbers became names
    let r = rec("treat sea water with lime (the bittern process)");
    assert_eq!(r.inputs, vec![(pr(Product::Seawater), 1), (pr(Product::SlakedLime), 51)]);
    assert_eq!(r.outputs, vec![(m_(Phase::Brucite), 51), (m_(Phase::Gypsum), 28), (pr(Product::SeaBrine), 1)]);
    assert_eq!(r.kj_judgment, Some(5000.0));
    let r = rec("evaporate sea water to dry salts and anhydrite");
    assert_eq!(r.outputs.iter().map(|x| x.1).collect::<Vec<_>>(), vec![53_570, 469, 10, 33, 18, 10]);
    // the thermochemistry written for the Reference sea is the table's rows
    for (brine, key) in [(false, Product::Seawater), (true, Product::SeaBrine)] {
        let (own, row) = (thermo::sea_th(&m, brine).unwrap(), thermo::of(pr(key)).unwrap());
        assert!((own.h298 / row.h298 - 1.0).abs() < 1e-12 && (own.s298 / row.s298 - 1.0).abs() < 1e-12, "{key:?}: {} {} against {} {}", own.h298, own.s298, row.h298, row.s298);
        assert!((own.hs(373.15).0 / row.hs(373.15).0 - 1.0).abs() < 1e-9, "its heat capacity");
    }
}

fn m_(p: Phase) -> Thing {
    m(p)
}

#[test]
fn a_worlds_own_sea_is_its_ions_in_whole_moles_and_writes_its_recipes() {
    let f = seed_22_sea_fluid();
    let sea = Sea::of_fluid(&f, Sea::OWN_TONNES).expect("a sea the recipes can be written for");
    println!("seed 22's sea, {} tonnes: {sea:?}", sea.tonnes);
    assert!(sea.workable() && sea.charge_balanced());
    // its ions a tonne are the realm's to the hundredth of a mole (the chloride by the charge balance: the bicarbonate folded in)
    for (got, want, what) in [(sea.per_tonne(sea.na), 472.60, "Na"), (sea.per_tonne(sea.k), 10.29, "K"), (sea.per_tonne(sea.mg), 53.23, "Mg"), (sea.per_tonne(sea.ca), 10.36, "Ca"), (sea.per_tonne(sea.so4), 28.45, "SO4")] {
        assert!((got - want).abs() < 0.0101, "{what}: {got} against {want} mol/t");
    }
    let cl = sea.per_tonne(sea.cl);
    assert!((cl - 550.09).abs() < 3.5 && cl > 550.09, "Cl by charge: {cl} (the realm's 550.09 and the bicarbonate)");
    // a unit weighs its tonnes (to a part in two thousand)
    assert!((sea.kg() / (1000.0 * sea.tonnes as f64) - 1.0).abs() < 5e-4, "{} kg", sea.kg());
    assert!((Thing::Product(Product::Seawater).molar_mass_in(&sea).unwrap() / 1000.0 - sea.kg()).abs() < 1e-9);
    // and it is not Millero's: the sea is saltier and has more sulphate
    assert!(sea.per_tonne(sea.so4) > 28.2 && sea.per_tonne(sea.mg) > 52.9);
    // the recipes: the same list, every one balanced, only the sea's three differ
    let (own, mil) = (recipes_in(&sea), recipes());
    assert_eq!(own.len(), mil.len());
    let mut differ = vec![];
    for (a, b) in own.iter().zip(&mil) {
        assert_eq!(a.name, b.name, "the same order");
        assert!(a.balanced(), "{} balances in this sea", a.name);
        assert_eq!(a.sea, sea);
        if (&a.inputs, &a.outputs) != (&b.inputs, &b.outputs) {
            differ.push(a.name);
        }
    }
    assert_eq!(differ.len(), 3, "{differ:?}");
    let r = own.iter().find(|r| r.name == "treat sea water with lime (the bittern process)").unwrap();
    assert_eq!(r.inputs, vec![(pr(Product::Seawater), 1), (pr(Product::SlakedLime), sea.mg)]);
    assert_eq!(r.outputs, vec![(m(Phase::Brucite), sea.mg), (m(Phase::Gypsum), sea.so4), (pr(Product::SeaBrine), 1)]);
    // its judged energy is 5 MJ a tonne of the sea, for its 100 tonnes
    assert_eq!(r.kj_judgment, Some(5000.0 * sea.tonnes as f64));
    // the derived energies are per tonne what Millero's were, to the sea's own few percent
    for name in ["evaporate sea water to dry salts and anhydrite", "evaporate the sea's brine to salts"] {
        let (a, b) = (own.iter().find(|r| r.name == name).unwrap(), mil.iter().find(|r| r.name == name).unwrap());
        let per_t = a.kj / sea.tonnes as f64;
        assert!((per_t / b.kj - 1.0).abs() < 0.05, "{name}: {per_t} kJ a tonne against {}", b.kj);
        assert!(a.t_c.is_some());
        assert!(a.rate().extents_per_h > 0.0 && a.rate().in_kg_h.is_finite());
    }
    // a sea the recipes cannot be written for is not made (no sulphate)
    let mut dry = [0.0; N_EL];
    dry[El::Na as usize] = 1.0;
    dry[El::Cl as usize] = 1.0;
    assert_eq!(Sea::of_fluid(&Fluid::of_moles("brine", &dry, 0.0), 100), None);
}

/// The planner and the stock helper, for the world's own sea: sulphuric acid still plans from it and conserves mass, in a unit of
/// 100 tonnes; the sea water drawn a tonne of acid is what its sulphate says.
#[test]
fn sulphuric_acid_from_a_worlds_own_sea_plans_and_conserves_mass() {
    let own = Sea::of_fluid(&seed_22_sea_fluid(), Sea::OWN_TONNES).unwrap();
    let (pm, tm) = acid_from(Sea::MILLERO);
    let (po, to) = acid_from(own);
    println!("{po}");
    // the sulphur of 1,000 kg of acid (10,196 mol) over each sea's sulphate a tonne
    assert!((tm - 10_196.0 / 28.0).abs() < 8.0, "{tm} t of Millero's sea");
    assert!((to - 10_196.0 / own.per_tonne(own.so4)).abs() < 1.0, "{to} t of seed 22's sea against {}", 10_196.0 / own.per_tonne(own.so4));
    assert!(to < tm, "a sea with more sulphate needs less of itself");
    assert_conserved("sulphuric acid from Millero's sea", &pm);
    assert_conserved("sulphuric acid from seed 22's own sea", &po);
    println!("sea water a tonne of sulphuric acid: {tm:.1} t of Millero's (28 mol SO4/t) -> {to:.1} t of seed 22's own ({:.2} mol SO4/t): {:+.2} %; {:.2} -> {:.2} GJ/t", own.per_tonne(own.so4), (to / tm - 1.0) * 100.0, pm.gj_per_tonne(), po.gj_per_tonne());
    assert!((10.0..200.0).contains(&po.gj_per_tonne()) && (po.gj_per_tonne() / pm.gj_per_tonne() - 1.0).abs() < 0.1);
    // the same steps in the same recipe order: a plan's `Step::recipe` indexes the sea's own recipes
    assert_eq!(names(&pm).len(), names(&po).len());
    // the other chains that draw on the sea run in it too
    let stock = common_stock();
    for (target, kg) in [(Product::HydrogenChloride, 1000.0), (Product::Magnesia, 500.0)] {
        let p = plan(pr(target), kg, &stock, &Settings { sea: own, ..Settings::default() }).unwrap_or_else(|e| panic!("{target:?}: {e:?}"));
        assert!(p.covered(), "{target:?}: {:?}", p.shortfall);
        assert_conserved(&format!("{target:?} from seed 22's sea"), &p);
    }
    // inland the sea is a stock, in kilograms of it: the unit's mass is the sea's (100 tonnes), so the plan reads 360 t of seed 22's sea
    // as the sulphate it holds
    let inland = |sea: Sea, t: f64| plan(pr(Product::SulfuricAcid), 1000.0, &[common_stock(), stock_of_sea(t * 1000.0)].concat(), &Settings { sea, coast: false, ..Settings::default() });
    let ok = inland(own, 360.0).expect("360 t of seed 22's sea make a tonne of acid");
    assert!(ok.covered(), "{:?}", ok.shortfall);
    assert!(ok.raw.iter().any(|r| r.0 == pr(Product::Seawater) && (r.1 / 1000.0 - to).abs() < 1.0), "{:?}", ok.raw);
    assert_conserved("inland, from the stock of seed 22's sea", &ok);
    // the same 360 t as Millero's sea is short of the sulphate (364 t are needed)
    let short = inland(Sea::MILLERO, 360.0);
    assert!(short.as_ref().map_or(true, |p| !p.covered()), "360 t of Millero's sea hold too little sulphate: {short:?}");
}

/// Seed 22's own bake (skipped where it is not on this machine): the sea the makeup holds, and a plan made in its world.
#[test]
fn seed_22_makeup_gives_the_planner_its_own_sea() {
    let path = bake_path(22, 8);
    let Some(b) = std::fs::read(&path).ok().and_then(|x| Bake::from_bytes(&x)).filter(|b| b.chem.sea.is_some()) else {
        println!("SKIPPED: no second-format bake of seed 22 at {}", path.display());
        return;
    };
    let mk = Makeup::of_bake(b.clone());
    let sea = Sea::of_makeup(&mk);
    assert_ne!(sea, Sea::MILLERO);
    assert_eq!(Settings::in_world(&mk).sea, sea);
    let row = b.chem.sea.as_ref().unwrap();
    println!("seed 22's sea (the realm's row: Na {:.2} Mg {:.2} Ca {:.2} K {:.2} Cl {:.2} SO4 {:.2} mmol/kg): per tonne Na {:.2} K {:.2} Mg {:.2} Ca {:.2} Cl {:.2} SO4 {:.2}", row.na_mmol, row.mg_mmol, row.ca_mmol, row.k_mmol, row.cl_mmol, row.so4_mmol, sea.per_tonne(sea.na), sea.per_tonne(sea.k), sea.per_tonne(sea.mg), sea.per_tonne(sea.ca), sea.per_tonne(sea.cl), sea.per_tonne(sea.so4));
    for (got, want) in [(sea.per_tonne(sea.na), row.na_mmol), (sea.per_tonne(sea.mg), row.mg_mmol), (sea.per_tonne(sea.ca), row.ca_mmol), (sea.per_tonne(sea.k), row.k_mmol), (sea.per_tonne(sea.so4), row.so4_mmol)] {
        // the fluid's mass fraction of a kilogram of solution, a tonne's moles: the row's mmol/kg, to the rounding and the carbon's share of the mass
        assert!((got / want - 1.0).abs() < 2e-3, "{got} against the realm's {want}");
    }
    let (pm, tm) = acid_from(Sea::MILLERO);
    let (po, to) = acid_from(sea);
    assert_conserved("sulphuric acid from seed 22's sea (the makeup's)", &po);
    println!("seed 22: sea water a tonne of sulphuric acid {tm:.1} t (Millero) -> {to:.1} t (the makeup's own sea), {:.2} -> {:.2} GJ/t", pm.gj_per_tonne(), po.gj_per_tonne());
    // a makeup with no sea of its own is Millero's
    let none = Makeup::new(Strata { seed: 22, grid_n: 8, area_m2: 1.0e6, cols: vec![] });
    assert_eq!(Sea::of_makeup(&none), Sea::MILLERO);
    assert_eq!(Settings::in_world(&none).sea, Sea::MILLERO);
}
