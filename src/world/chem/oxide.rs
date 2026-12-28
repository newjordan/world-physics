//! Bulk composition as oxide weight percent: the view geologists report and
//! the input most published laws take (TAS, GRD viscosity, CIA, Katz melts).
//!
//! In the world's state, rock is phases in whole moles (see `phase`); this is
//! a derived view, computed from those moles, or used directly for the
//! literature's measured analyses (benchmarks).

/// Standard atomic weights, g/mol: CIAAW abridged standard atomic weights
/// 2024 (ciaaw.org/abridged-atomic-weights.htm, read 2026-11-24; copy at
/// source notes: atomic-weights.md).
pub mod aw {
    pub const H: f64 = 1.0080;
    pub const C: f64 = 12.011;
    pub const N: f64 = 14.007;
    pub const O: f64 = 15.999;
    pub const NA: f64 = 22.990;
    pub const MG: f64 = 24.305;
    pub const AL: f64 = 26.982;
    pub const SI: f64 = 28.085;
    pub const P: f64 = 30.974;
    pub const S: f64 = 32.06;
    pub const CL: f64 = 35.45;
    pub const AR: f64 = 39.95;
    pub const K: f64 = 39.098;
    pub const CA: f64 = 40.078;
    pub const TI: f64 = 47.867;
    pub const CR: f64 = 51.996;
    pub const MN: f64 = 54.938;
    pub const FE: f64 = 55.845;
    pub const NI: f64 = 58.693;
    pub const TH: f64 = 232.04;
    pub const U: f64 = 238.03;
    // The twelve traces of `matter::El` (CIAAW abridged 2024, read from
    // ciaaw.org/abridged-atomic-weights.htm; source notes: ore-metals.md
    // section 4). Li, B and Pb are intervals in the full table; the abridged
    // value is the single number.
    pub const LI: f64 = 6.94;
    pub const BE: f64 = 9.0122;
    pub const B: f64 = 10.81;
    pub const F: f64 = 18.998;
    pub const CO: f64 = 58.933;
    pub const CU: f64 = 63.546;
    pub const ZN: f64 = 65.38;
    pub const ZR: f64 = 91.222;
    pub const AG: f64 = 107.87;
    pub const SN: f64 = 118.71;
    pub const AU: f64 = 196.97;
    pub const PB: f64 = 207.2;
}

/// The oxide components, in the order analyses are usually printed.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
#[repr(u8)]
pub enum Ox {
    SiO2,
    TiO2,
    Al2O3,
    Fe2O3,
    FeO,
    MnO,
    MgO,
    CaO,
    Na2O,
    K2O,
    P2O5,
    Cr2O3,
    NiO,
    H2O,
    CO2,
    /// Sulphur reported as S (wt%), as analyses of glasses usually give it.
    S,
    /// Chlorine reported as Cl (wt%).
    Cl,
}

pub const N_OX: usize = 17;

pub const OXES: [Ox; N_OX] = [
    Ox::SiO2,
    Ox::TiO2,
    Ox::Al2O3,
    Ox::Fe2O3,
    Ox::FeO,
    Ox::MnO,
    Ox::MgO,
    Ox::CaO,
    Ox::Na2O,
    Ox::K2O,
    Ox::P2O5,
    Ox::Cr2O3,
    Ox::NiO,
    Ox::H2O,
    Ox::CO2,
    Ox::S,
    Ox::Cl,
];

impl Ox {
    pub const fn name(self) -> &'static str {
        match self {
            Ox::SiO2 => "SiO2",
            Ox::TiO2 => "TiO2",
            Ox::Al2O3 => "Al2O3",
            Ox::Fe2O3 => "Fe2O3",
            Ox::FeO => "FeO",
            Ox::MnO => "MnO",
            Ox::MgO => "MgO",
            Ox::CaO => "CaO",
            Ox::Na2O => "Na2O",
            Ox::K2O => "K2O",
            Ox::P2O5 => "P2O5",
            Ox::Cr2O3 => "Cr2O3",
            Ox::NiO => "NiO",
            Ox::H2O => "H2O",
            Ox::CO2 => "CO2",
            Ox::S => "S",
            Ox::Cl => "Cl",
        }
    }

    /// Cations and oxygens in one formula unit (S and Cl: one atom, no O).
    pub const fn cations_oxygens(self) -> (u32, u32) {
        match self {
            Ox::SiO2 | Ox::TiO2 | Ox::CO2 => (1, 2),
            Ox::Al2O3 | Ox::Fe2O3 | Ox::Cr2O3 => (2, 3),
            Ox::FeO | Ox::MnO | Ox::MgO | Ox::CaO | Ox::NiO => (1, 1),
            Ox::Na2O | Ox::K2O | Ox::H2O => (2, 1),
            Ox::P2O5 => (2, 5),
            Ox::S | Ox::Cl => (1, 0),
        }
    }

    /// The cation's atomic weight, g/mol.
    pub const fn cation_weight(self) -> f64 {
        match self {
            Ox::SiO2 => aw::SI,
            Ox::TiO2 => aw::TI,
            Ox::Al2O3 => aw::AL,
            Ox::Fe2O3 | Ox::FeO => aw::FE,
            Ox::MnO => aw::MN,
            Ox::MgO => aw::MG,
            Ox::CaO => aw::CA,
            Ox::Na2O => aw::NA,
            Ox::K2O => aw::K,
            Ox::P2O5 => aw::P,
            Ox::Cr2O3 => aw::CR,
            Ox::NiO => aw::NI,
            Ox::H2O => aw::H,
            Ox::CO2 => aw::C,
            Ox::S => aw::S,
            Ox::Cl => aw::CL,
        }
    }

    /// Molar mass of one formula unit, g/mol.
    pub fn molar_mass(self) -> f64 {
        let (c, o) = self.cations_oxygens();
        c as f64 * self.cation_weight() + o as f64 * aw::O
    }
}

/// An analysis in oxide weight percent, indexed by `Ox as usize`.
#[derive(Clone, Copy, Debug, PartialEq, Default)]
pub struct Oxides(pub [f64; N_OX]);

impl Oxides {
    pub fn from_pairs(pairs: &[(Ox, f64)]) -> Self {
        let mut w = [0.0; N_OX];
        for &(o, v) in pairs {
            w[o as usize] += v;
        }
        Oxides(w)
    }

    pub fn get(&self, o: Ox) -> f64 {
        self.0[o as usize]
    }

    pub fn total(&self) -> f64 {
        self.0.iter().sum()
    }

    /// Total iron as FeO (FeO + 0.8998 Fe2O3: the molar-mass ratio
    /// 2 FeO / Fe2O3 computed from the atomic weights).
    pub fn feo_total(&self) -> f64 {
        self.get(Ox::FeO) + self.get(Ox::Fe2O3) * 2.0 * Ox::FeO.molar_mass() / Ox::Fe2O3.molar_mass()
    }

    /// Volatile-free, iron-as-reported analysis rescaled to 100 wt%
    /// (H2O, CO2, S, Cl removed): the basis TAS (Le Bas et al. 1986) uses.
    pub fn anhydrous(&self) -> Oxides {
        let mut w = self.0;
        for o in [Ox::H2O, Ox::CO2, Ox::S, Ox::Cl] {
            w[o as usize] = 0.0;
        }
        let t: f64 = w.iter().sum();
        if t > 0.0 {
            for v in w.iter_mut() {
                *v *= 100.0 / t;
            }
        }
        Oxides(w)
    }

    /// Mole fractions (summing to 1) of each oxide formula unit.
    pub fn mole_fractions(&self) -> [f64; N_OX] {
        let mut m = [0.0; N_OX];
        for o in OXES {
            m[o as usize] = self.get(o) / o.molar_mass();
        }
        let t: f64 = m.iter().sum();
        if t > 0.0 {
            for v in m.iter_mut() {
                *v /= t;
            }
        }
        m
    }
}

#[cfg(test)]
#[path = "../../../tests/world/chem/oxide__tests.rs"]
mod tests;
