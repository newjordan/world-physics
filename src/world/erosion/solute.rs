//! Dissolution: the lowering of carbonate and evaporite ground by the water that runs over and through it, from the world's own
//! kinetics, and the widening of a cave's walls.
//!
//! CARBONATE SURFACE. The realm lowers a carbonate surface by what its water can dissolve: `E = net runoff x s x ceq(T, pCO2) x
//! V_calcite` (White 1984, 2007 Eq. 2: infiltrating water "assumed to reach equilibrium" at the base of the epikarst;
//! Corbel's equation; `karst-denudation.md` 11; the realm's `one_water` step W4, `chem::realm::Settings::one_water_saturation`),
//! with `ceq` the calcite-saturated water open to CO2 at the soil air's pressure (`chem::karst::ceq_open`, Davies activities and
//! calcite's Ksp from `weather.rs`) and `V_calcite` its molar volume (`karst::V_CALCITE`, ds62). `s` is the share of the water's
//! hunger the surface takes: the realm's default is the kinetic switch of the rate law, 0.9 (`karst::SWITCH_C`, Dreybrodt et al.
//! 2005); the micrometer values on bare rock (Cucchi et al. 1996's 0.5, Gabrovsek 2009's 0.3) are lower and are what `s` can be
//! set to for a bare surface (`karst-denudation.md`'s measured 10-47 mm/ka).
//!
//! EVAPORITES lower by the water drawn to saturation: `E = net runoff x s x c_sat / rho`. judgment: s the same 0.9, c_sat the
//! solubility of the rock (halite 360 kg/m3, CRC) read from `RockInfo`.
//!
//! CAVES. A water-filled conduit's wall retreats by the world's rate law (`chem::karst::Kinetics::dreybrodt()`: linear above
//! 0.1 ceq undersaturation at `k1 = 4e-11 mol cm^-2 s^-1`, 4th order near equilibrium) with `V_calcite`: `cave_retreat_m_yr`.

use crate::world::chem::karst;

/// The share of the water's hunger a carbonate surface takes: the realm's default, `karst::SWITCH_C` (0.9).
pub const S_SURFACE: f64 = karst::SWITCH_C;

/// The equilibrium calcium of water open to CO2 at `p_co2_atm` and `t_k`, mol/m3.
pub fn ceq_mol_m3(t_k: f64, p_co2_atm: f64) -> f64 {
    karst::ceq_open(t_k, p_co2_atm) * 1.0e6
}

/// Calcite's molar volume, m3/mol.
pub fn v_calcite_m3_mol() -> f64 {
    karst::V_CALCITE * 1.0e-6
}

/// A carbonate surface's lowering, m/yr, under `runoff_m_yr` of net water.
pub fn karst_lowering_m_yr(runoff_m_yr: f64, t_k: f64, p_co2_atm: f64, s: f64) -> f64 {
    runoff_m_yr.max(0.0) * s * ceq_mol_m3(t_k, p_co2_atm) * v_calcite_m3_mol()
}

/// Memoised `ceq_mol_m3`. The equilibrium is a 40-step bisection through the activity model, and a patch has only as many distinct
/// (temperature, pCO2) pairs as the world's cells it covers (a few dozen for 8 km): without this a climate step spent 3 s of its
/// 3.7 s on 251,001 nodes recomputing the same dozen numbers (`realm_cost_split`).
#[derive(Default)]
pub struct CeqCache {
    memo: std::cell::RefCell<std::collections::HashMap<(i64, u64), f64>>,
}

impl CeqCache {
    /// The temperature is taken to 0.01 K (the climate's fields are laid between the world's cells, so every node has its own temperature;
    /// 0.005 K moves the equilibrium calcium by under 0.01 %).
    pub fn ceq_mol_m3(&self, t_k: f64, p_co2_atm: f64) -> f64 {
        let tq = (t_k * 100.0).round();
        let key = (tq as i64, p_co2_atm.to_bits());
        if let Some(&c) = self.memo.borrow().get(&key) {
            return c;
        }
        let c = ceq_mol_m3(tq / 100.0, p_co2_atm);
        self.memo.borrow_mut().insert(key, c);
        c
    }

    /// `karst_lowering_m_yr` through the memo.
    pub fn karst_lowering_m_yr(&self, runoff_m_yr: f64, t_k: f64, p_co2_atm: f64, s: f64) -> f64 {
        runoff_m_yr.max(0.0) * s * self.ceq_mol_m3(t_k, p_co2_atm) * v_calcite_m3_mol()
    }
}

/// An evaporite's lowering, m/yr: the water drawn to `c_sat` kg/m3 over the rock's density.
pub fn evaporite_lowering_m_yr(runoff_m_yr: f64, s: f64, c_sat_kg_m3: f64, rho: f64) -> f64 {
    runoff_m_yr.max(0.0) * s * c_sat_kg_m3 / rho
}

/// The retreat of a conduit's wall, m/yr, where the water in it is `u = 1 - c/ceq` undersaturated (the world's rate law at an
/// aperture of `a_cm`, the diffusion cap on the linear branch included).
pub fn cave_retreat_m_yr(t_k: f64, p_co2_atm: f64, u: f64, a_cm: f64) -> f64 {
    let k = karst::Kinetics::dreybrodt();
    let ceq = karst::ceq_open(t_k, p_co2_atm);
    k.retreat_cm_yr(u, a_cm, ceq) * 0.01
}

/// The moles of calcite a lowering of `dz_m` over `area_m2` is, mol (volume over molar volume).
pub fn calcite_moles(dz_m: f64, area_m2: f64) -> f64 {
    dz_m * area_m2 / v_calcite_m3_mol()
}
