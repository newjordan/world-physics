//! Industry: what the voxels' minerals become. Every recipe is a balanced reaction (the element book closes: the
//! tests check every one), so matter is never made or lost by building: what a mine digs is what a works can make.
//!
//! The next level down from `Mineral`: `Thing`, anything a works holds: a mineral the ground gave, a product a recipe made
//! (each with its formula, so products feed recipes in turn: lime into cement, hydrogen into iron), or an element as a vein
//! carries it. Four layers:
//!
//! 1. `thermo`: every species' formation enthalpy, entropy and heat capacity (ds62, NIST-JANAF, Robie & Hemingway: quoted
//!    in `source notes: thermo-industry.md`); a recipe's enthalpy, Gibbs energy and feasibility temperature are SUMS of
//!    these, nothing in a recipe is typed but its reaction, its works and a working temperature (`recipes.txt`).
//! 2. `works`: the works types that run recipes, each with an efficiency, a heat recovery, a size, and so a rate and an
//!    energy demand (thermal heat or electricity) in kJ per mole of reaction.
//! 3. `plan`: given a target product, an amount and the stock a player holds, the cheapest chain of recipes (a linear
//!    programme over the reachable recipe graph), the raw minerals, the energy and the by-products.
//! 4. `lp`: the simplex under it.
//!
//! A lifeless world has no wood, no coal unless its rocks hold organic carbon, and no free oxygen in its air: so its iron is
//! made with hydrogen split from water by electricity, its oxygen comes from the same cells, and its carbon is taken from
//! the air's carbon dioxide. That is this world's industry (`docs/WORLD-INDUSTRY.md`).
//!
//! Temperatures are the order a works runs at (judgment), raised where the data say the reaction needs more; efficiencies,
//! heat recovery and works sizes are judgments (`works.rs`).

mod data;
pub mod lp;
pub mod plan;
pub mod sea;
pub mod thermo;
pub mod works;

use super::Mineral;
use crate::world::chem::brine::Salt;
use crate::world::chem::phase::{self, Phase, PHASES};
use crate::world::matter::{El, N_EL};
use std::sync::OnceLock;

pub use plan::{plan, Plan, PlanError, Settings, Step};
pub use sea::Sea;
pub use works::{Energy, Rate, Works};

/// A product a recipe makes (and other recipes take).
macro_rules! products {
    ($($(#[$m:meta])* $v:ident $name:literal [$($el:ident $n:literal),+];)+) => {
        #[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
        pub enum Product {
            $($(#[$m])* $v,)+
        }

        impl Product {
            /// Every product.
            pub const ALL: &'static [Product] = &[$(Product::$v,)+];

            /// The short name recipes are written with.
            pub const fn name(self) -> &'static str {
                match self {
                    $(Product::$v => $name,)+
                }
            }

            pub fn formula(self) -> &'static [(El, i64)] {
                match self {
                    $(Product::$v => &[$((El::$el, $n),)+],)+
                }
            }
        }
    };
}

products! {
    Lime "lime" [Ca 1, O 1];
    Magnesia "magnesia" [Mg 1, O 1];
    CarbonDioxide "carbondioxide" [C 1, O 2];
    CarbonMonoxide "carbonmonoxide" [C 1, O 1];
    Carbon "carbon" [C 1];
    Hydrogen "hydrogen" [H 2];
    Oxygen "oxygen" [O 2];
    /// Liquid water (a mine's water is the same thing).
    Water "water" [H 2, O 1];
    /// Water vapour: what a hot works breathes out.
    Steam "steam" [H 2, O 1];
    Nitrogen "nitrogen" [N 2];
    Ammonia "ammonia" [N 1, H 3];
    Methane "methane" [C 1, H 4];
    HydrogenChloride "hydrogenchloride" [H 1, Cl 1];
    Iron "iron" [Fe 1];
    SulfurDioxide "sulfurdioxide" [S 1, O 2];
    SulfurTrioxide "sulfurtrioxide" [S 1, O 3];
    SulfuricAcid "sulfuricacid" [H 2, S 1, O 4];
    Sodium "sodium" [Na 1];
    Chlorine "chlorine" [Cl 2];
    Silicon "silicon" [Si 1];
    Alumina "alumina" [Al 2, O 3];
    Aluminium "aluminium" [Al 1];
    SodaAsh "sodaash" [Na 2, C 1, O 3];
    /// Sodium hydroxide, dry.
    CausticSoda "causticsoda" [Na 1, O 1, H 1];
    /// Water glass, Na2SiO3.
    SodiumSilicate "sodiumsilicate" [Na 2, Si 1, O 3];
    /// NaAlO2, the aluminate of the lime-soda sinter.
    SodiumAluminate "sodiumaluminate" [Na 1, Al 1, O 2];
    CalciumChloride "calciumchloride" [Ca 1, Cl 2];
    MagnesiumChloride "magnesiumchloride" [Mg 1, Cl 2];
    /// Portlandite, Ca(OH)2.
    SlakedLime "slakedlime" [Ca 1, O 2, H 2];
    /// Belite, larnite, Ca2SiO4: iron slag, and the cement of least heat.
    Belite "belite" [Ca 2, Si 1, O 4];
    /// Soda-lime glass, Na2CaSi6O14 (judgment: the classic batch's ideal formula).
    Glass "glass" [Na 2, Ca 1, Si 6, O 14];
    /// A borosilicate glass, Na2B6Si21O52 (judgment: Pyrex-like, 82 % silica, 14 % boric oxide, 4 % soda).
    Borosilicate "borosilicate" [Na 2, B 6, Si 21, O 52];
    /// Alite, Ca3SiO5: cement clinker's main phase.
    Clinker "clinker" [Ca 3, Si 1, O 5];
    /// Metakaolin, Al2Si2O7: fired clay (brick, ceramic).
    FiredClay "firedclay" [Al 2, Si 2, O 7];
    /// Bassanite, CaSO4.0.5H2O (written per two: Ca2S2O9H2): plaster.
    Plaster "plaster" [Ca 2, S 2, O 9, H 2];
    Copper "copper" [Cu 1];
    Zinc "zinc" [Zn 1];
    Lead "lead" [Pb 1];
    Tin "tin" [Sn 1];
    Silver "silver" [Ag 1];
    Gold "gold" [Au 1];
    Boron "boron" [B 1];
    Chromium "chromium" [Cr 1];
    Magnesium "magnesium" [Mg 1];
    /// Magnesium vapour: what a Pidgeon retort breathes out.
    MagnesiumVapour "magnesiumvapour" [Mg 1];
    Calcium "calcium" [Ca 1];
    Titanium "titanium" [Ti 1];
    TitaniumDioxide "titaniumdioxide" [Ti 1, O 2];
    TitaniumTetrachloride "titaniumtetrachloride" [Ti 1, Cl 4];
    BoricOxide "boricoxide" [B 2, O 3];
    /// Mild steel, Fe100C1 (0.21 % carbon).
    MildSteel "mildsteel" [Fe 100, C 1];
    /// A tool steel, Fe20C1 (1.1 % carbon).
    ToolSteel "toolsteel" [Fe 20, C 1];
    /// Cast iron, Fe5C (4.1 % carbon).
    CastIron "castiron" [Fe 5, C 1];
    /// Bronze, Cu9Sn (17 % tin).
    Bronze "bronze" [Cu 9, Sn 1];
    /// Brass, Cu2Zn (34 % zinc).
    Brass "brass" [Cu 2, Zn 1];
    /// An aluminium-magnesium alloy, Al20Mg (4.3 % magnesium).
    AluminiumMagnesium "aluminiummagnesium" [Al 20, Mg 1];
    /// An aluminium-silicon casting alloy, Al8Si (11.5 % silicon).
    AluminiumSilicon "aluminiumsilicon" [Al 8, Si 1];
    /// The air's carbon dioxide, 281 ppm of its molecules: a free source a capture plant concentrates.
    AirCarbonDioxide "air_carbondioxide" [C 1, O 2];
    /// The air's nitrogen.
    AirNitrogen "air_nitrogen" [N 2];
    /// A tonne of the sea (Millero 2008 reference composition, whole moles: 53,570 H2O, 469 Na, 10 K, 51 Mg, 10 Ca, 545 Cl,
    /// 28 SO4; charge balanced): the sea is free to draw at a coast. judgment: the rounding to whole moles. This is the formula
    /// where no world's sea is told (`Sea::MILLERO`); a plan made for a world's own sea (`Settings::sea`, `Sea::of_makeup`)
    /// reads a unit of it as that sea (`Product::formula_in`).
    Seawater "seawater" [H 107140, O 53682, Na 469, K 10, Mg 51, Ca 10, Cl 545, S 28];
    /// What is left of a tonne of sea water when its magnesium and sulphate are taken out as brucite and gypsum and lime's
    /// calcium is put in: sodium, potassium and calcium chloride in 53,514 water (Millero's; `Sea::brine_formula` for another).
    SeaBrine "seabrine" [H 107028, O 53514, Na 469, K 10, Ca 33, Cl 545];
    /// Native sulphur (a fumarole's crust, a Claus plant's).
    Sulfur "sulfur" [S 1];
    HydrogenSulfide "hydrogensulfide" [H 2, S 1];
    /// MgSO4 without its water (what epsomite dries to, and sea salt's bittern holds).
    MagnesiumSulfate "magnesiumsulfate" [Mg 1, S 1, O 4];
    CalciumSulfide "calciumsulfide" [Ca 1, S 1];
    SodiumSulfate "sodiumsulfate" [Na 2, S 1, O 4];
    SodiumSulfide "sodiumsulfide" [Na 2, S 1];
    NitricOxide "nitricoxide" [N 1, O 1];
    NitrogenDioxide "nitrogendioxide" [N 1, O 2];
    /// Nitric acid of 70 % strength, 2 HNO3 . 3 H2O.
    NitricAcid "nitricacid" [H 8, N 2, O 9];
    /// White phosphorus vapour, P4.
    PhosphorusVapour "phosphorus" [P 4];
    /// P4O10.
    PhosphorusPentoxide "phosphoruspentoxide" [P 4, O 10];
    PhosphoricAcid "phosphoricacid" [H 3, P 1, O 4];
    BoricAcid "boricacid" [H 3, B 1, O 3];
    /// Hydrochloric acid of ~34 %, HCl . 4 H2O.
    HydrochloricAcid "hydrochloricacid" [H 9, O 4, Cl 1];
    SodiumBicarbonate "sodiumbicarbonate" [Na 1, H 1, C 1, O 3];
    /// Hydraulic lime paste: belite and slaked lime, Ca2SiO4 . Ca(OH)2 (sets by its free lime's carbonation and its belite's
    /// hydration).
    HydraulicLime "hydrauliclime" [Ca 3, Si 1, O 6, H 2];
    /// Lime-pozzolan mortar paste: slaked lime and reactive (opal) silica.
    PozzolanicMortar "pozzolanicmortar" [Ca 1, Si 1, O 4, H 2];
    /// What the pozzolanic reaction sets to: calcium silicate hydrate, CaO . SiO2 . H2O.
    CalciumSilicateHydrate "calciumsilicatehydrate" [Ca 1, Si 1, O 4, H 2];
    /// Sorel (magnesia) cement, the 5-phase 5Mg(OH)2 . MgCl2 . 8H2O.
    SorelCement "sorelcement" [Mg 6, Cl 2, O 18, H 26];
    /// A clay plaster: kaolinite and two silica sand (a mortar of clay).
    ClayPlaster "clayplaster" [Al 2, Si 4, O 13, H 4];
}

impl Product {
    /// The formula in a world whose sea is `sea`: the sea water and its brine are that sea's, every other product is itself.
    pub fn formula_in(self, sea: &Sea) -> Vec<(El, i64)> {
        match self {
            Product::Seawater => sea.formula(),
            Product::SeaBrine => sea.brine_formula(),
            p => p.formula().to_vec(),
        }
    }
}

/// The elements a vein (or the rock itself, for sulphur) carries, as `Thing::Element`s, with the names recipes use.
const VEIN_ELEMENTS: [(El, &str); 9] = [
    (El::Cu, "copper"),
    (El::Zn, "zinc"),
    (El::Pb, "lead"),
    (El::Sn, "tin"),
    (El::Ag, "silver"),
    (El::Au, "gold"),
    (El::Cr, "chromium"),
    (El::B, "boron"),
    // the sulphur the rock itself carries (glass, sulphide droplets, pore sulphate), not the minerals' formulas'
    (El::S, "sulfur"),
];

/// Anything a works holds.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Thing {
    Mineral(Mineral),
    Product(Product),
    /// An element as the ore record carries it in a vein (`Mineral::Trace`), before refining.
    Element(El),
}

impl Thing {
    /// Its formula, the sea being Millero's.
    pub fn formula(self) -> Option<Vec<(El, i64)>> {
        self.formula_in(&Sea::MILLERO)
    }

    /// Its formula in a world whose sea is `sea` (only the sea water and its brine depend on it).
    pub fn formula_in(self, sea: &Sea) -> Option<Vec<(El, i64)>> {
        match self {
            Thing::Mineral(m) => m.formula(),
            Thing::Product(p) => Some(p.formula_in(sea)),
            Thing::Element(e) => Some(vec![(e, 1)]),
        }
    }

    /// Grams a mole, the sea being Millero's.
    pub fn molar_mass(self) -> Option<f64> {
        self.molar_mass_in(&Sea::MILLERO)
    }

    /// Grams a mole in a world whose sea is `sea`.
    pub fn molar_mass_in(self, sea: &Sea) -> Option<f64> {
        Some(self.formula_in(sea)?.iter().map(|&(e, n)| phase::atomic_weight(e).unwrap_or(0.0) * n as f64).sum())
    }

    pub fn name(self) -> String {
        match self {
            Thing::Mineral(m) => m.name(),
            Thing::Product(p) => p.name().to_string(),
            Thing::Element(e) => format!("{} (vein)", e.name()),
        }
    }

    /// The same thing under one name: a mine's water is the product water, periclase is magnesia, corundum alumina, rutile
    /// titanium dioxide, and aragonite is calcite (the same formula; the planner's recipes are written for calcite); a
    /// basin's salt (`brine::Salt`) is the table phase of its formula, thenardite is sodium sulphate.
    pub fn canon(self) -> Thing {
        match self {
            Thing::Mineral(Mineral::Water) => Thing::Product(Product::Water),
            Thing::Mineral(Mineral::Phase(Phase::Periclase)) => Thing::Product(Product::Magnesia),
            Thing::Mineral(Mineral::Phase(Phase::Corundum)) => Thing::Product(Product::Alumina),
            Thing::Mineral(Mineral::Phase(Phase::Rutile)) => Thing::Product(Product::TitaniumDioxide),
            Thing::Mineral(Mineral::Phase(Phase::Aragonite)) => Thing::Mineral(Mineral::Phase(Phase::Calcite)),
            // a basin's salt is the table phase of the same formula where there is one
            Thing::Mineral(Mineral::Salt(Salt::Thenardite)) => Thing::Product(Product::SodiumSulfate),
            Thing::Mineral(Mineral::Salt(s)) => match s.phase() {
                Some(p) => Thing::Mineral(Mineral::Phase(p)).canon(),
                None => Thing::Mineral(Mineral::Salt(s)),
            },
            t => t,
        }
    }

    /// The thing a recipe line's name stands for: a product's short name, `element_<metal>`, or a mineral's own name.
    pub fn from_name(s: &str) -> Option<Thing> {
        if let Some(p) = Product::ALL.iter().find(|p| p.name() == s) {
            return Some(Thing::Product(*p));
        }
        if let Some(m) = s.strip_prefix("element_") {
            return VEIN_ELEMENTS.iter().find(|v| v.1 == m).map(|v| Thing::Element(v.0));
        }
        if let Some(&p) = PHASES.iter().find(|&&p| phase::name(p) == s) {
            return Some(Thing::Mineral(Mineral::Phase(p)));
        }
        Salt::ALL.iter().find(|x| x.name() == s).map(|&x| Thing::Mineral(Mineral::Salt(x)))
    }

    /// Whether the planner may draw it without limit: water, the air's gases, and the sea.
    pub fn is_free(self) -> bool {
        matches!(self.canon(), Thing::Product(Product::Water | Product::AirCarbonDioxide | Product::AirNitrogen | Product::Seawater))
    }
}

/// A balanced reaction a works runs.
#[derive(Clone, Debug)]
pub struct Recipe {
    pub name: &'static str,
    pub inputs: Vec<(Thing, i64)>,
    pub outputs: Vec<(Thing, i64)>,
    /// Standard enthalpy of reaction at 25 C, kJ per mole as written (positive: the works must supply it), DERIVED from the
    /// species' formation enthalpies (`thermo`).
    pub kj: f64,
    /// The temperature it runs at, C: the order a works needs (judgment), raised to the lowest temperature the data say the
    /// reaction is feasible at (a thermal recipe).
    pub t_c: Option<f64>,
    /// Whether it is driven by electricity (an electrolysis, an arc), from its works.
    pub electric: bool,
    /// The works type that runs it (`works::WORKS`).
    pub works: &'static str,
    /// The reactor's pressure, bar (the gas terms of the Gibbs energy).
    pub p_bar: f64,
    /// A judged energy, kJ per mole as written, for a step the tables cannot reach (a refinery's electrolysis, an air-
    /// separation plant): replaces the derived one.
    pub kj_judgment: Option<f64>,
    /// Heat recovery from the products, 0..1, if it differs from the works' own.
    pub hx: Option<f64>,
    /// The sea its sea water and brine are (Millero's in `recipes()`, a world's in `recipes_in`).
    pub sea: Sea,
}

impl Recipe {
    /// Whether every element is the same on both sides.
    pub fn balanced(&self) -> bool {
        let side = |v: &[(Thing, i64)]| -> Option<[i64; N_EL]> {
            let mut b = [0i64; N_EL];
            for &(t, n) in v {
                for (e, k) in t.formula_in(&self.sea)? {
                    b[e as usize] += k * n;
                }
            }
            Some(b)
        };
        matches!((side(&self.inputs), side(&self.outputs)), (Some(a), Some(b)) if a == b)
    }

    /// How many times the reaction can run on a stock (moles of each thing), and the stock after `times` runs. Returns the
    /// standard enthalpy of the runs, kJ.
    pub fn run(&self, stock: &mut Vec<(Thing, f64)>, times: f64) -> Result<f64, String> {
        for &(t, n) in &self.inputs {
            let have = stock.iter().find(|s| s.0 == t).map_or(0.0, |s| s.1);
            if have + 1e-9 < n as f64 * times {
                return Err(format!("{}: needs {:.3} mol of {}, has {:.3}", self.name, n as f64 * times, t.name(), have));
            }
        }
        for &(t, n) in &self.inputs {
            if let Some(s) = stock.iter_mut().find(|s| s.0 == t) {
                s.1 -= n as f64 * times;
            }
        }
        for &(t, n) in &self.outputs {
            match stock.iter_mut().find(|s| s.0 == t) {
                Some(s) => s.1 += n as f64 * times,
                None => stock.push((t, n as f64 * times)),
            }
        }
        stock.retain(|s| s.1 > 1e-12);
        Ok(self.kj * times)
    }

    /// Kilograms of the inputs per mole as written.
    pub fn in_kg(&self) -> f64 {
        self.inputs.iter().map(|&(t, n)| t.molar_mass_in(&self.sea).unwrap_or(0.0) * n as f64).sum::<f64>() / 1000.0
    }

    /// Kilograms of the outputs per mole as written.
    pub fn out_kg(&self) -> f64 {
        self.outputs.iter().map(|&(t, n)| t.molar_mass_in(&self.sea).unwrap_or(0.0) * n as f64).sum::<f64>() / 1000.0
    }
}

static TEXT: &str = include_str!("process/recipes.txt");

fn side(s: &str, line: &str) -> Vec<(Thing, i64)> {
    s.split('+')
        .map(|term| {
            let term = term.trim();
            let (n, name) = match term.split_once(' ') {
                Some((a, b)) if a.chars().all(|c| c.is_ascii_digit()) => (a.parse::<i64>().expect("a coefficient"), b.trim()),
                _ => (1, term),
            };
            (Thing::from_name(name).unwrap_or_else(|| panic!("recipes.txt: unknown thing `{name}` in `{line}`")), n)
        })
        .collect()
}

/// Every recipe, written for a sea: the reactions that draw on the sea carry its numbers (`{mg}`, `{s}`...: `Sea::write`).
fn load(sea: &Sea) -> Vec<Recipe> {
    let mut v = Vec::new();
    for line in TEXT.lines() {
        let line = line.trim();
        if line.is_empty() || line.starts_with('#') {
            continue;
        }
        let f: Vec<&'static str> = line.split('|').map(|x| x.trim()).collect();
        assert_eq!(f.len(), 5, "recipes.txt: five fields in `{line}`");
        let reaction = sea.write(f[4]);
        let (lhs, rhs) = reaction.split_once("->").unwrap_or_else(|| panic!("recipes.txt: no arrow in `{line}`"));
        let (mut p_bar, mut kj_judgment, mut hx) = (1.0, None, None);
        for kv in f[3].split_whitespace() {
            let (k, x) = kv.split_once('=').expect("an option is key=value");
            let x: f64 = x.parse().expect("a number");
            match k {
                "p" => p_bar = x,
                "kj" => kj_judgment = Some(x),
                // a judged energy per tonne of the sea a unit of it is (the bittern process's pumping and settling)
                "kjt" => kj_judgment = Some(x * sea.tonnes as f64),
                "hx" => hx = Some(x),
                _ => panic!("recipes.txt: unknown option `{k}`"),
            }
        }
        let w = works::works(f[1]).unwrap_or_else(|| panic!("recipes.txt: unknown works `{}`", f[1]));
        let mut r = Recipe {
            name: f[0],
            inputs: side(lhs, line),
            outputs: side(rhs, line),
            kj: 0.0,
            t_c: Some(f[2].parse().expect("a temperature")),
            electric: w.electric,
            works: w.name,
            p_bar,
            kj_judgment,
            hx,
            sea: *sea,
        };
        r.kj = r.dh(thermo::T0).unwrap_or(0.0);
        // raise the working temperature to where the data say the reaction goes (a thermal recipe only)
        if !r.electric && kj_judgment.is_none() {
            if let (Some(tf), Some(t)) = (r.t_feasible(), r.t_c) {
                if tf + 25.0 - 273.15 > t {
                    r.t_c = Some((tf + 25.0 - 273.15).ceil());
                }
            }
        }
        v.push(r);
    }
    v
}

/// The recipes, for the Reference Composition's sea (`Sea::MILLERO`).
pub fn recipes() -> Vec<Recipe> {
    static CACHE: OnceLock<Vec<Recipe>> = OnceLock::new();
    CACHE.get_or_init(|| load(&Sea::MILLERO)).clone()
}

/// The recipes for a world whose sea is `sea`: the same recipes in the same order (a plan's `Step::recipe` indexes either), with
/// the ones that draw on the sea written for its numbers and their energies derived from its thermochemistry. Made once for each
/// sea and kept.
pub fn recipes_in(sea: &Sea) -> Vec<Recipe> {
    if *sea == Sea::MILLERO {
        return recipes();
    }
    static CACHE: OnceLock<std::sync::Mutex<std::collections::HashMap<Sea, Vec<Recipe>>>> = OnceLock::new();
    let cache = CACHE.get_or_init(Default::default);
    if let Some(v) = cache.lock().expect("recipe cache").get(sea) {
        return v.clone();
    }
    let v = load(sea);
    cache.lock().expect("recipe cache").insert(*sea, v.clone());
    v
}

/// Refining a vein's ore metals (`Mineral::Trace`): each metal of the haul's `trace_el` as its product (judgment: an
/// electro-refinery's yield of one; the energy is `recipes()`' "refine vein ..." lines).
pub fn refine_metals(trace_kg: f64, trace_el: &[f64; N_EL]) -> Vec<(Product, f64)> {
    [(El::Cu, Product::Copper), (El::Zn, Product::Zinc), (El::Pb, Product::Lead), (El::Sn, Product::Tin), (El::Ag, Product::Silver), (El::Au, Product::Gold), (El::B, Product::Boron), (El::Cr, Product::Chromium)]
        .iter()
        .map(|&(e, p)| (p, trace_kg * trace_el[e as usize]))
        .filter(|x| x.1 > 0.0)
        .collect()
}

/// What a mine's haul puts in a player's stock, kilograms of each thing: every mineral with a formula, and the vein elements
/// (copper, zinc, lead, tin, silver, gold, chromium, boron) as the ore record carries them, and the rock's own sulphur (what
/// the haul holds beyond the sulphur of its minerals' formulas).
pub fn stock_of_haul(h: &super::Haul) -> Vec<(Thing, f64)> {
    let mut v: Vec<(Thing, f64)> = Vec::new();
    let mut add = |t: Thing, kg: f64| {
        if kg <= 0.0 {
            return;
        }
        let t = t.canon();
        match v.iter_mut().find(|x| x.0 == t) {
            Some(x) => x.1 += kg,
            None => v.push((t, kg)),
        }
    };
    for &(m, kg) in &h.minerals {
        if m.formula().is_some() {
            add(Thing::Mineral(m), kg);
        }
    }
    // the sulphur in the minerals' formulas is theirs; what is left of the haul's sulphur is the rock's own (glass, droplets, pores)
    let s_in_minerals: f64 = h
        .minerals
        .iter()
        .filter_map(|&(m, kg)| {
            let f = m.formula()?;
            let mass: f64 = f.iter().map(|&(e, n)| phase::atomic_weight(e).unwrap_or(0.0) * n as f64).sum();
            let s: f64 = f.iter().filter(|x| x.0 == El::S).map(|&(_, n)| phase::atomic_weight(El::S).unwrap_or(0.0) * n as f64).sum();
            Some(kg * s / mass.max(1e-12))
        })
        .sum();
    for &(e, _) in &VEIN_ELEMENTS {
        let kg = if e == El::S { (h.elements[e as usize] - s_in_minerals).max(0.0) } else { h.elements[e as usize] };
        add(Thing::Element(e), kg);
    }
    v
}

/// What a fumarole breathes out in a year, as a stock (kilograms): its steam (`Fumarole::steam` is thousands of tonnes a year)
/// and, where it is a magmatic vent (`sulphur`), its sulphur gases. judgment: `fluids.rs` gives the steam and whether sulphur
/// crusts round the vent, no analysis of the gas: here sulphur dioxide is 1 % and hydrogen sulphide 0.3 % of the steam by mass,
/// and the crust a thousandth of it (a volcano's gas is a few percent sulphur species; no analysis is read).
pub fn fumarole_stock(f: &crate::world::fluids::Fumarole) -> Vec<(Thing, f64)> {
    let steam_kg = f.steam as f64 * 1.0e6;
    let mut v = vec![(Thing::Product(Product::Steam), steam_kg)];
    if f.sulphur {
        v.push((Thing::Product(Product::SulfurDioxide), 0.010 * steam_kg));
        v.push((Thing::Product(Product::HydrogenSulfide), 0.003 * steam_kg));
        v.push((Thing::Product(Product::Sulfur), 0.001 * steam_kg));
    }
    v
}

/// `kg` kilograms of the sea hauled inland, as a stock: the units of `Product::Seawater` (of the world's own sea, `Sea::of_makeup`,
/// or Millero's) they make, in kilograms (a stock is in kilograms of each thing, whose mass a mole is: `Thing::molar_mass_in`).
/// Where the works stand on a coast the sea is free and needs no stock (`Settings::coast`).
pub fn stock_of_sea(kg: f64) -> Vec<(Thing, f64)> {
    if kg > 0.0 { vec![(Thing::Product(Product::Seawater), kg)] } else { Vec::new() }
}

/// What a volcanic glass is worth as a pozzolan, as a stock (kilograms): `kg` of glass of the given element mass fractions
/// (`Comp::glass_el`) as its reactive oxides: its silica as opal (amorphous silica), its alumina, lime and magnesia as such.
/// judgment: the glass's sodium, potassium, iron and titanium have no product here and stay in the glass (the stock is the
/// reactive part only, so the elements of the stock are a part of the glass's).
pub fn stock_of_glass(kg: f64, glass_el: &[f64; N_EL]) -> Vec<(Thing, f64)> {
    let w = |e: El| phase::atomic_weight(e).unwrap_or(0.0);
    let oxide = |e: El, ox: f64, per: f64| kg * glass_el[e as usize] * (w(e) * per + ox) / (w(e) * per);
    let o = w(El::O);
    vec![
        (Thing::Mineral(Mineral::Phase(Phase::Opal)), oxide(El::Si, 2.0 * o, 1.0)),
        (Thing::Product(Product::Alumina), oxide(El::Al, 3.0 * o, 2.0)),
        (Thing::Product(Product::Lime), oxide(El::Ca, o, 1.0)),
        (Thing::Product(Product::Magnesia), oxide(El::Mg, o, 1.0)),
    ]
    .into_iter()
    .filter(|x| x.1 > 0.0)
    .collect()
}

#[cfg(test)]
#[path = "../../../tests/world/process__tests.rs"]
mod tests;
