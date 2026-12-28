//! The air the rock and the waters meet: its pressure and warmth, its oxygen and its carbon dioxide, from the world.
//!
//! - Pressure and temperature: `liquid::props::Ambient::of_world` (the world's air mass times its pull; its warmth).
//! - Oxygen: the cosmos makes a world's air of "the nitrogen that came as ice, a tenth of what is bound in its stone, and
//!   the noble gases" (`cosmos.rs`, the `breath` of a home: N, Ne and Ar moles, no oxygen term), and nothing in the realm's
//!   chemistry gives the air oxygen (no life; the chemistry's working vectors give their leftover oxygen to the air only as
//!   CO2's, `chem::island` `settle`). So the partial pressure of O2 is nought: not a rule of this module, the sum of the
//!   world's air's own parts. (The makeup's `air` composition is a judgment: its element fractions N 0.986, Ar 0.0136,
//!   C 1e-4, O 3e-4 leave 3.4e-5 of oxygen beyond the CO2's by rounding; that is not read here.)
//! - Carbon dioxide: the partial pressure the realm's own sea holds at the present (`makeup::SeaRec`: its DIC, alkalinity,
//!   salinity and temperature) through the Guide's carbonate system (`chem::sea::speciate`, `pco2`): the air a sea has
//!   equilibrated with.

use crate::world::chem::sea;
use crate::world::liquid::props::Ambient;
use crate::world::makeup::SeaRec;
use crate::world::settings::Settings;

/// Pascals in one standard atmosphere (the unit of the carbonate constants' pressures).
pub const ATM_PA: f64 = 101_325.0;

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Air {
    pub p_pa: f64,
    pub t_k: f64,
    /// Partial pressures, atm.
    pub p_o2_atm: f64,
    pub p_co2_atm: f64,
    /// Relative humidity (0..1) and wind over a water (m/s): the place's (a cave's air is still).
    pub rh: f64,
    pub wind_m_s: f64,
}

impl Air {
    /// The world's air at the ground: pressure and warmth (`Ambient::of_world`), no oxygen (the cosmos's breath holds none),
    /// CO2 from the realm's own sea (`co2_of_sea`; `None` for a bake without the sea: the CO2 is then the caller's to set).
    /// `rh` and `wind_m_s` are the place's: still, half-saturated air here (judgment, set per place by the caller).
    pub fn of_world(s: &Settings, sea_rec: Option<&SeaRec>) -> Air {
        let a = Ambient::of_world(s, true);
        let p_co2_atm = sea_rec.and_then(co2_of_sea).unwrap_or(0.0);
        Air { p_pa: a.p_pa, t_k: a.t_k, p_o2_atm: 0.0, p_co2_atm, rh: 0.5, wind_m_s: 0.0 }
    }
}

/// The CO2 partial pressure (atm) the realm's sea holds: the Guide's speciation of its DIC and total alkalinity (mol/kg)
/// at its practical salinity and temperature (`chem::sea::speciate`, its `pco2`).
pub fn co2_of_sea(r: &SeaRec) -> Option<f64> {
    sea::speciate(r.dic_mmol / 1000.0, r.ta_mmol / 1000.0, r.t_k, r.salinity).map(|c| c.pco2)
}
