//! The works that run recipes: what each costs in energy, and how fast it goes.
//!
//! A recipe's energy is derived (`thermo`), the works only says how much of the energy it is handed reaches the reaction.
//! For a reaction run at `T` on reactants brought in at 25 C, with the hot products giving back a fraction `hx` of their
//! sensible heat to the incoming feed (a counterflow exchanger), the heat the works must supply is
//!
//! ```text
//!   Q = dH298 + (1 - hx) * sum(products' H(T) - H298)           [kJ per mole of reaction as written]
//! ```
//!
//! (the reactants' own heating is inside it: dH(T) = dH298 + products' sensible heat - reactants'), and the energy handed in
//! is `Q / eff`. A negative `Q` is heat the reaction gives out. An electrolysis is the same with electricity: `eff` is the
//! cell's efficiency against that thermoneutral energy (the electrolyser's "HHV efficiency"), and the energy is never less
//! than the reaction's Gibbs energy there (its reversible work). A capture plant is rated against the Gibbs energy alone:
//! `eff` is its second-law efficiency.
//!
//! (An efficiency above one is a gain: the multi-effect evaporator's 6 is the number of times one unit of heat evaporates its water.)
//!
//! Every number in `WORKS` is a JUDGMENT (a game's works, calibrated to the order of the real plants it is named for, from
//! memory, not read): a 5 MW alkaline electrolyser's 72 % is the 50-55 kWh a kilogram of hydrogen of such plants; a pot
//! line's 45 % is its 13-14 kWh a kilogram of aluminium against the 5.6 the reaction's enthalpy asks (57 % for an inert
//! anode: 8.6 asked, ~15 spent); an arc furnace's
//! 0 % heat recovery and 85 % efficiency make a tonne of steel melt in ~440 kWh; a limestone kiln's 85 % and 70 % recovery
//! make a tonne of lime cost ~4.3 GJ (the best shaft kilns 3.3-4.2, rotary kilns 4.5-6).

use super::Recipe;

/// What an efficiency is measured against.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Basis {
    /// The reaction's enthalpy (heat and electrolysis).
    Enthalpy,
    /// The reaction's Gibbs energy: a separation, rated by its second-law efficiency.
    Gibbs,
}

/// A works type.
#[derive(Clone, Copy, Debug)]
pub struct Works {
    pub name: &'static str,
    /// Driven by electricity (else by heat).
    pub electric: bool,
    pub basis: Basis,
    /// The part of the energy handed in that reaches the reaction.
    pub eff: f64,
    /// The part of the products' sensible heat given back to the feed.
    pub hx: f64,
    /// The power it is built for, kW of energy handed in.
    pub power_kw: f64,
    /// The most feed it takes, kg an hour.
    pub max_kg_h: f64,
}

const fn w(name: &'static str, electric: bool, basis: Basis, eff: f64, hx: f64, power_kw: f64, max_kg_h: f64) -> Works {
    Works { name, electric, basis, eff, hx, power_kw, max_kg_h }
}

use Basis::{Enthalpy as H, Gibbs as G};

/// The works types (judgment: sizes, efficiencies and recoveries, see the module docs).
pub static WORKS: &[Works] = &[
    w("alkaline electrolyser", true, H, 0.72, 0.0, 5_000.0, 5_000.0),
    w("solid-oxide cell", true, H, 0.90, 0.5, 2_000.0, 2_000.0),
    w("chlor-alkali cell", true, H, 0.80, 0.0, 10_000.0, 20_000.0),
    w("molten-salt cell", true, H, 0.60, 0.3, 5_000.0, 3_000.0),
    w("oxide cell", true, H, 0.50, 0.3, 10_000.0, 5_000.0),
    w("pot line", true, H, 0.45, 0.3, 20_000.0, 5_000.0),
    w("inert-anode pot line", true, H, 0.57, 0.3, 20_000.0, 5_000.0),
    w("arc furnace", true, H, 0.85, 0.0, 20_000.0, 40_000.0),
    w("refinery", true, H, 1.0, 0.0, 1_000.0, 2_000.0),
    w("air capture plant", true, G, 0.08, 0.0, 2_000.0, 5_000.0),
    w("air separation plant", true, H, 1.0, 0.0, 2_000.0, 20_000.0),
    w("boiler", false, H, 0.90, 0.0, 5_000.0, 50_000.0),
    // a gain output ratio of 6: the vapour of one effect heats the next (a multi-effect still, heat from the sun or the ground)
    w("multi-effect evaporator", false, H, 6.0, 0.0, 20_000.0, 2_000_000.0),
    w("sea water plant", true, H, 1.0, 0.0, 5_000.0, 5_000_000.0),
    w("burner", false, H, 1.0, 0.0, 10_000.0, 20_000.0),
    w("synthesis reactor", false, H, 0.85, 0.7, 10_000.0, 20_000.0),
    w("reactor", false, H, 0.85, 0.6, 10_000.0, 20_000.0),
    w("retort", false, H, 0.55, 0.3, 10_000.0, 5_000.0),
    w("condenser", false, H, 0.90, 0.0, 5_000.0, 3_000.0),
    w("kiln", false, H, 0.85, 0.7, 20_000.0, 50_000.0),
    w("rotary kiln", false, H, 0.75, 0.6, 40_000.0, 100_000.0),
    w("reduction furnace", false, H, 0.85, 0.7, 30_000.0, 100_000.0),
    w("blast furnace", false, H, 0.80, 0.7, 40_000.0, 150_000.0),
    w("glass furnace", false, H, 0.50, 0.5, 10_000.0, 30_000.0),
    w("roaster", false, H, 0.90, 0.6, 5_000.0, 50_000.0),
    w("slaker", false, H, 0.90, 0.0, 1_000.0, 20_000.0),
    w("leach tank", false, H, 0.90, 0.5, 2_000.0, 100_000.0),
    w("absorber", false, H, 0.90, 0.0, 5_000.0, 100_000.0),
];

/// A works type by name.
pub fn works(name: &str) -> Option<&'static Works> {
    WORKS.iter().find(|w| w.name == name)
}

/// What one running of a recipe costs, kJ per mole of reaction as written.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct Energy {
    /// Heat the works must be handed (from the sun, the ground's heat, or electric heating).
    pub thermal_kj: f64,
    /// Electricity.
    pub electric_kj: f64,
    /// Heat the reaction gives out (the reaction's, before any is recovered).
    pub heat_out_kj: f64,
}

impl Energy {
    pub fn total_in(&self) -> f64 {
        self.thermal_kj + self.electric_kj
    }

    pub fn scaled(&self, k: f64) -> Energy {
        Energy { thermal_kj: self.thermal_kj * k, electric_kj: self.electric_kj * k, heat_out_kj: self.heat_out_kj * k }
    }

    pub fn add(&mut self, o: &Energy) {
        self.thermal_kj += o.thermal_kj;
        self.electric_kj += o.electric_kj;
        self.heat_out_kj += o.heat_out_kj;
    }
}

/// How fast a works runs a recipe.
#[derive(Clone, Copy, Debug)]
pub struct Rate {
    /// Moles of reaction as written, an hour.
    pub extents_per_h: f64,
    /// Kilograms in and out an hour.
    pub in_kg_h: f64,
    pub out_kg_h: f64,
    /// What limits it: `"power"` or `"feed"`.
    pub limit: &'static str,
}

impl Recipe {
    /// The works' type.
    pub fn works_type(&self) -> &'static Works {
        works(self.works).expect("every recipe names a works type")
    }

    /// The energy of one running (one mole of the reaction as written), kJ.
    pub fn energy(&self) -> Energy {
        let w = self.works_type();
        let drive = |kj: f64| if w.electric { Energy { electric_kj: kj, ..Energy::default() } } else { Energy { thermal_kj: kj, ..Energy::default() } };
        if let Some(kj) = self.kj_judgment {
            return drive(kj);
        }
        let t = self.t_c.map_or(298.15, |c| c + 273.15);
        let hx = self.hx.unwrap_or(w.hx);
        match w.basis {
            Basis::Gibbs => drive(self.dg(t).unwrap_or(0.0).max(0.0) / w.eff),
            Basis::Enthalpy => {
                let sens: f64 = self.outputs.iter().map(|&(th, n)| n as f64 * super::thermo::of_in(th, &self.sea).map_or(0.0, |s| s.hs(t).0)).sum();
                let q = self.kj + (1.0 - hx) * sens;
                if q < 0.0 {
                    return Energy { heat_out_kj: -q, ..Energy::default() };
                }
                let mut kj = q / w.eff;
                if w.electric {
                    // never less than the reversible work
                    kj = kj.max(self.min_work().unwrap_or(0.0));
                }
                drive(kj)
            }
        }
    }

    /// How fast its works runs it.
    pub fn rate(&self) -> Rate {
        let w = self.works_type();
        let e = self.energy().total_in();
        let by_feed = w.max_kg_h / self.in_kg().max(1e-12);
        if e > 1e-9 {
            let by_power = w.power_kw * 3600.0 / e;
            if by_power < by_feed {
                return Rate { extents_per_h: by_power, in_kg_h: by_power * self.in_kg(), out_kg_h: by_power * self.out_kg(), limit: "power" };
            }
        }
        Rate { extents_per_h: by_feed, in_kg_h: by_feed * self.in_kg(), out_kg_h: by_feed * self.out_kg(), limit: "feed" }
    }
}
