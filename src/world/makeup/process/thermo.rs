//! The thermochemistry of a recipe: every energy of the industry is DERIVED here from the species' formation data, never
//! typed. A species is its enthalpy of formation and entropy at 298.15 K and a heat capacity (a ds62 polynomial, or a table
//! read off the NIST-JANAF tables with the phase changes in it); a reaction's enthalpy and Gibbs energy at a temperature are
//! the sums over its species (Kirchhoff: `dH(T) = sum nu (dfH298 + (H(T) - H298))`, `dG = dH - T dS`).
//!
//! Sources (all quoted in `source notes: thermo-industry.md`): NIST-JANAF tables (Chase 1998) for the gases, the metals,
//! the oxides, the chlorides, the alkalis and the sodium silicate and aluminate; the Holland & Powell ds62 records the
//! chemistry already uses (`chem::thermo::record`) for every silicate, carbonate and hydroxide mineral JANAF lacks; Robie &
//! Hemingway 1995 for gibbsite and gypsum; the NIST WebBook for portlandite. What none of them holds is a `judgment:` at its row in `data.rs` or at its line here.
//!
//! Judgments (each also at its line):
//! - Mixtures (alloys, glass, cement phases) are ideal sums of their parts plus a stated excess enthalpy: steels and the
//!   other alloys take none (no heat of solution of carbon in iron), glass +30 kJ/mol over its crystalline silicates (the
//!   vitrification heat that makes a soda-lime batch cost the ~0.45 GJ/t it does), metakaolin +38 (so kaolinite's
//!   dehydroxylation is ~180 kJ/mol, the textbook 140-190), alite -115 from its oxides with the entropy that makes it stable
//!   above 1250 C (cement chemistry).
//! - The air's CO2 and N2 are dilute ideal gases: their entropy is the pure gas's less `R ln y`, so separating them costs
//!   the textbook `-RT ln y` of work, and the plant's efficiency is a separate judgment.
//! - The heat capacity of the ds62 minerals is its polynomial without the Landau excess terms (ilmenite, calcite, titanite;
//!   quartz, magnetite and hematite are JANAF's instead): a few kJ/mol near the transitions.
//! - Above a table's last node the heat capacity is held at its last slope; the ds62 polynomials are used to 2300 K.
//! - A reaction is FEASIBLE at T when its equilibrium constant is at least 0.1 (`dG <= RT ln 10`): a reactor can drive that
//!   to completion by recycling its gas, and no recipe is asked for less.

use super::data::{self, Shape};
use super::sea::{self, Sea};
use super::{Product, Recipe, Thing};
use crate::world::chem::phase::{self, Phase};
use crate::world::chem::thermo as ds62;
use crate::world::makeup::Mineral;
use crate::world::matter::El;

/// The reference temperature, K.
pub const T0: f64 = 298.15;
/// The gas constant, kJ per mole per kelvin.
pub const R_KJ: f64 = 8.314_462_618e-3;
/// A reaction is feasible when its equilibrium constant is at least this (see the module docs).
pub const K_MIN: f64 = 0.1;

/// Alite's entropy excess over its oxides, J/mol/K (judgment: the value that makes alite, Ca3SiO5, stable against belite
/// and lime above ~1250 C, the lower limit of its stability in cement chemistry).
const ALITE_EXCESS_S: f64 = 17.9;

#[derive(Clone, Copy, Debug)]
enum Sh {
    /// Cp = a + bT + c/T^2 + d/sqrt(T), J/K/mol.
    Poly([f64; 4]),
    /// Nodes (T, H - H298 in kJ/mol, S in J/K/mol).
    Table(&'static [data::Node]),
    /// A dilute ideal gas: the base gas at mole fraction y.
    Dilute(Product, f64),
    /// An ideal mixture of parts (kJ/mol of enthalpy excess, J/K/mol of entropy excess).
    Mix(&'static [(Thing, f64)], f64),
}

/// A species' thermochemistry.
#[derive(Clone, Copy, Debug)]
pub struct Th {
    /// Enthalpy of formation at 298.15 K, kJ/mol.
    pub h298: f64,
    /// Entropy at 298.15 K, J/K/mol.
    pub s298: f64,
    /// A gas (its pressure enters a reaction's feasibility).
    pub gas: bool,
    /// Where the numbers are from (`source notes: thermo-industry.md`).
    pub src: &'static str,
    sh: Sh,
}

impl Th {
    /// `(H - H298 in kJ/mol, S in J/K/mol)` at `t` K.
    pub fn hs(&self, t: f64) -> (f64, f64) {
        match self.sh {
            Sh::Poly([a, b, c, d]) => {
                let (st, s0) = (t.sqrt(), T0.sqrt());
                let h = a * (t - T0) + b / 2.0 * (t * t - T0 * T0) - c * (1.0 / t - 1.0 / T0) + 2.0 * d * (st - s0);
                let s = self.s298 + a * (t / T0).ln() + b * (t - T0) - c / 2.0 * (1.0 / (t * t) - 1.0 / (T0 * T0)) - 2.0 * d * (1.0 / st - 1.0 / s0);
                (h / 1000.0, s)
            }
            Sh::Table(n) => {
                let last = n[n.len() - 1];
                if t >= last.0 {
                    // held at the last slope (a constant Cp beyond the table)
                    let p = n[n.len() - 2];
                    let cp = (last.1 - p.1) * 1000.0 / (last.0 - p.0);
                    return (last.1 + cp * (t - last.0) / 1000.0, last.2 + cp * (t / last.0).ln());
                }
                let mut a = n[0];
                for &b in &n[1..] {
                    if b.0 > a.0 && t <= b.0 {
                        let x = (t - a.0) / (b.0 - a.0);
                        return (a.1 + x * (b.1 - a.1), a.2 + x * (b.2 - a.2));
                    }
                    a = b;
                }
                (last.1, last.2)
            }
            Sh::Dilute(base, y) => {
                let b = of(Thing::Product(base)).expect("a dilute gas has a base");
                let (h, s) = b.hs(t);
                (h, s - 8.314_462_618 * y.ln())
            }
            Sh::Mix(parts, xs) => {
                let (mut h, mut s) = (0.0, xs);
                for &(th, k) in parts {
                    let p = of(th).expect("a mixture's parts have data");
                    let (ph, ps) = p.hs(t);
                    h += k * ph;
                    s += k * ps;
                }
                (h, s)
            }
        }
    }

    /// Enthalpy at `t` K, kJ/mol (formation enthalpy plus the sensible heat above 298.15 K).
    pub fn h(&self, t: f64) -> f64 {
        self.h298 + self.hs(t).0
    }

    /// Entropy at `t` K, J/K/mol.
    pub fn s(&self, t: f64) -> f64 {
        self.hs(t).1
    }

    /// `H - T S` at `t` K, kJ/mol (a Gibbs energy up to the elements' own terms, which cancel in any balanced reaction).
    pub fn g(&self, t: f64) -> f64 {
        self.h(t) - t * self.s(t) / 1000.0
    }
}

fn row(key: &str) -> Option<Th> {
    let r = data::ROWS.iter().find(|r| r.key == key)?;
    Some(Th {
        h298: r.h298,
        s298: r.s298,
        gas: r.gas,
        src: r.src,
        sh: match r.shape {
            Shape::Poly(p) => Sh::Poly(p),
            Shape::Table(t) => Sh::Table(t),
        },
    })
}

/// The ds62 record of a phase as a species (kJ to J).
fn rec(p: Phase) -> Option<Th> {
    let r = ds62::record(p)?;
    Some(Th { h298: r.h, s298: r.s * 1000.0, gas: false, src: "Holland & Powell ds62 (chem::thermo)", sh: Sh::Poly([r.a * 1000.0, r.b * 1000.0, r.c * 1000.0, r.d * 1000.0]) })
}

fn mix(parts: &'static [(Thing, f64)], h: f64, s: f64) -> Option<Th> {
    let mut th = Th { h298: h, s298: s, gas: false, src: "judgment: an ideal mixture of its parts plus a stated excess", sh: Sh::Mix(parts, s) };
    for &(t, k) in parts {
        let p = of(t)?;
        th.h298 += k * p.h298;
        th.s298 += k * p.s298;
    }
    Some(th)
}

const fn q() -> Thing {
    Thing::Mineral(Mineral::Phase(Phase::Quartz))
}
const fn pr(p: Product) -> Thing {
    Thing::Product(p)
}

const CLINKER: &[(Thing, f64)] = &[(pr(Product::Lime), 3.0), (q(), 1.0)];
const FIRED_CLAY: &[(Thing, f64)] = &[(pr(Product::Alumina), 1.0), (q(), 2.0)];
const GLASS: &[(Thing, f64)] = &[(pr(Product::SodiumSilicate), 1.0), (Thing::Mineral(Mineral::Phase(Phase::Wollastonite)), 1.0), (q(), 4.0)];
const BOROSILICATE: &[(Thing, f64)] = &[(pr(Product::SodiumSilicate), 1.0), (pr(Product::BoricOxide), 3.0), (q(), 20.0)];
const MILD_STEEL: &[(Thing, f64)] = &[(pr(Product::Iron), 100.0), (pr(Product::Carbon), 1.0)];
const TOOL_STEEL: &[(Thing, f64)] = &[(pr(Product::Iron), 20.0), (pr(Product::Carbon), 1.0)];
const CAST_IRON: &[(Thing, f64)] = &[(pr(Product::Iron), 5.0), (pr(Product::Carbon), 1.0)];
const HYDRAULIC_LIME: &[(Thing, f64)] = &[(pr(Product::Belite), 1.0), (pr(Product::SlakedLime), 1.0)];
const POZZOLANIC: &[(Thing, f64)] = &[(pr(Product::SlakedLime), 1.0), (Thing::Mineral(Mineral::Phase(Phase::Opal)), 1.0)];
const SOREL: &[(Thing, f64)] = &[(Thing::Mineral(Mineral::Phase(Phase::Brucite)), 5.0), (pr(Product::MagnesiumChloride), 1.0), (pr(Product::Water), 8.0)];
const CLAY_PLASTER: &[(Thing, f64)] = &[(Thing::Mineral(Mineral::Phase(Phase::Kaolinite)), 1.0), (q(), 2.0)];
const OPAL: &[(Thing, f64)] = &[(q(), 1.0)];
const BRONZE: &[(Thing, f64)] = &[(pr(Product::Copper), 9.0), (pr(Product::Tin), 1.0)];
const BRASS: &[(Thing, f64)] = &[(pr(Product::Copper), 2.0), (pr(Product::Zinc), 1.0)];
const AL_MG: &[(Thing, f64)] = &[(pr(Product::Aluminium), 20.0), (pr(Product::Magnesium), 1.0)];
const AL_SI: &[(Thing, f64)] = &[(pr(Product::Aluminium), 8.0), (pr(Product::Silicon), 1.0)];

fn product(p: Product) -> Option<Th> {
    use Product as P;
    match p {
        P::Clinker => mix(CLINKER, -115.0, ALITE_EXCESS_S),
        P::FiredClay => mix(FIRED_CLAY, 38.0, 0.0),
        P::Glass => mix(GLASS, 30.0, 0.0),
        P::Borosilicate => mix(BOROSILICATE, 30.0, 0.0),
        // judgment: ideal pastes of their parts (the mixing of a mortar is ~free); a set pozzolanic mortar is 40 kJ a mole of lime
        // lower, the order of the pozzolanic reaction's heat (~500 J a gram of lime)
        P::HydraulicLime => mix(HYDRAULIC_LIME, 0.0, 0.0),
        P::PozzolanicMortar => mix(POZZOLANIC, 0.0, 0.0),
        P::CalciumSilicateHydrate => mix(POZZOLANIC, -40.0, 0.0),
        // judgment: no heat of mixing the brucite, magnesium chloride and water of a Sorel cement (its setting heat is then the
        // five magnesias' hydration to brucite)
        P::SorelCement => mix(SOREL, 0.0, 0.0),
        P::ClayPlaster => mix(CLAY_PLASTER, 0.0, 0.0),
        P::MildSteel => mix(MILD_STEEL, 0.0, 0.0),
        P::ToolSteel => mix(TOOL_STEEL, 0.0, 0.0),
        P::CastIron => mix(CAST_IRON, 0.0, 0.0),
        P::Bronze => mix(BRONZE, 0.0, 0.0),
        P::Brass => mix(BRASS, 0.0, 0.0),
        P::AluminiumMagnesium => mix(AL_MG, 0.0, 0.0),
        P::AluminiumSilicon => mix(AL_SI, 0.0, 0.0),
        P::AirCarbonDioxide => {
            let b = of(pr(P::CarbonDioxide))?;
            // the air's CO2 at 281 ppm of the molecules (the seed's air)
            let y = 281.0e-6;
            Some(Th { h298: b.h298, s298: b.s298 - 8.314_462_618 * f64::ln(y), gas: true, src: "carbon dioxide diluted to 281 ppm", sh: Sh::Dilute(P::CarbonDioxide, y) })
        }
        P::AirNitrogen => {
            let b = of(pr(P::Nitrogen))?;
            // judgment: the air's nitrogen at 0.99 of the molecules (the makeup's air is nitrogen and argon)
            let y = 0.99;
            Some(Th { h298: b.h298, s298: b.s298 - 8.314_462_618 * f64::ln(y), gas: true, src: "judgment: nitrogen diluted to 0.99", sh: Sh::Dilute(P::Nitrogen, y) })
        }
        _ => row(p.name()),
    }
}

/// A sea (or the brine it leaves) as ideal aqueous ions in liquid water: each ion's ds62 enthalpy and entropy, the water's from
/// its JANAF row, a heat capacity of 75.351 J/K per mole of water. `Sea::MILLERO` is the table's own `seawater` and `seabrine` rows.
pub fn sea_th(sea: &Sea, brine: bool) -> Option<Th> {
    let w = row("water")?;
    let (ions, water): (Vec<(i64, (f64, f64))>, i64) = if brine {
        (vec![(sea.na, sea::NA_PLUS), (sea.k, sea::K_PLUS), (sea.ca_brine(), sea::CA_2PLUS), (sea.cl, sea::CL_MINUS)], sea.brine_water())
    } else {
        (vec![(sea.na, sea::NA_PLUS), (sea.k, sea::K_PLUS), (sea.mg, sea::MG_2PLUS), (sea.ca, sea::CA_2PLUS), (sea.cl, sea::CL_MINUS), (sea.so4, sea::SO4_2MINUS)], sea.water)
    };
    let h = ions.iter().map(|&(n, (h, _))| n as f64 * h).sum::<f64>() + water as f64 * w.h298;
    let s = ions.iter().map(|&(n, (_, s))| n as f64 * s).sum::<f64>() + water as f64 * w.s298;
    Some(Th {
        h298: h,
        s298: s,
        gas: false,
        src: "judgment: this world's sea as ideal aqueous ions (ds62 H and S of Na+, K+, Mg++, Ca++, Cl-, SO4--; JANAF liquid water, Cp 75.35 a mole of water)",
        sh: Sh::Poly([water as f64 * 75.351, 0.0, 0.0, 0.0]),
    })
}

/// The thermochemistry of anything a works holds, where the sources have it (the sea being Millero's).
pub fn of(t: Thing) -> Option<Th> {
    of_in(t, &Sea::MILLERO)
}

/// `of` in a world whose sea is `sea`: the sea water and its brine are that sea's (the table's rows where it is Millero's).
pub fn of_in(t: Thing, sea: &Sea) -> Option<Th> {
    match t.canon() {
        Thing::Product(Product::Seawater) if *sea != Sea::MILLERO => sea_th(sea, false),
        Thing::Product(Product::SeaBrine) if *sea != Sea::MILLERO => sea_th(sea, true),
        Thing::Product(p) => product(p),
        // the JANAF row first where there is one (the iron oxides and quartz: ds62's polynomials leave out their Landau
        // terms, which puts magnetite 13 kJ/mol off at 1000 K), else ds62's record, else the other sources
        // judgment: opal is quartz less 7.4 kJ/mol of stability and 5 J/K of entropy (fused silica's dfH is -903.5, quartz's -910.9)
        Thing::Mineral(Mineral::Phase(Phase::Opal)) => mix(OPAL, 7.4, 5.0),
        Thing::Mineral(Mineral::Phase(p)) => row(phase::name(p)).or_else(|| rec(p)),
        Thing::Mineral(Mineral::Salt(s)) => row(s.name()),
        Thing::Mineral(_) => None,
        Thing::Element(e) => {
            let p = match e {
                El::Cu => Product::Copper,
                El::Zn => Product::Zinc,
                El::Pb => Product::Lead,
                El::Sn => Product::Tin,
                El::Ag => Product::Silver,
                El::Au => Product::Gold,
                El::Cr => Product::Chromium,
                El::B => Product::Boron,
                El::S => Product::Sulfur,
                _ => return None,
            };
            product(p)
        }
    }
}

impl Recipe {
    /// Enthalpy of reaction at `t` K, kJ per mole as written.
    pub fn dh(&self, t: f64) -> Option<f64> {
        let side = |v: &[(Thing, i64)]| -> Option<f64> {
            let mut s = 0.0;
            for &(th, n) in v {
                s += n as f64 * of_in(th, &self.sea)?.h(t);
            }
            Some(s)
        };
        Some(side(&self.outputs)? - side(&self.inputs)?)
    }

    /// Gibbs energy of reaction at `t` K and the reactor's pressure (standard states, gases at `p_bar`), kJ per mole as
    /// written. A gas that is made lowers the pressure term, a gas that is taken raises it: `dG = dG0 + dn RT ln p`.
    pub fn dg(&self, t: f64) -> Option<f64> {
        let side = |v: &[(Thing, i64)]| -> Option<(f64, f64)> {
            let (mut g, mut gas) = (0.0, 0.0);
            for &(th, n) in v {
                let s = of_in(th, &self.sea)?;
                g += n as f64 * s.g(t);
                if s.gas {
                    gas += n as f64;
                }
            }
            Some((g, gas))
        };
        let (go, no) = side(&self.outputs)?;
        let (gi, ni) = side(&self.inputs)?;
        Some(go - gi + (no - ni) * R_KJ * t * self.p_bar.ln())
    }

    /// The lowest temperature, K, at which the reaction is feasible (equilibrium constant >= `K_MIN`), if it is within 3000 K.
    pub fn t_feasible(&self) -> Option<f64> {
        let mut t = 250.0;
        while t <= 3000.0 {
            if self.dg(t)? <= R_KJ * t * (1.0 / K_MIN).ln() {
                return Some(t);
            }
            t += 5.0;
        }
        None
    }

    /// The minimum work, kJ per mole as written, an electrolytic recipe must be fed at its temperature: its `dG` there.
    pub fn min_work(&self) -> Option<f64> {
        Some(self.dg(self.t_c? + 273.15)?.max(0.0))
    }

    /// The cell voltage, V, the reaction's Gibbs energy sets for `n` electrons moved per mole as written.
    pub fn volts(&self, n_electrons: f64) -> Option<f64> {
        Some(self.dg(self.t_c? + 273.15)? / (n_electrons * 96.485_332))
    }
}
