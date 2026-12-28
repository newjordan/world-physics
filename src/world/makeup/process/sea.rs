//! The sea industry draws from: some tonnes of sea water as whole moles of its ions, either Millero's Reference Composition
//! (the fallback: a tonne) or this world's own sea (`Sea::of_makeup`: the realm's sea box as `Makeup::fluids` holds it).
//!
//! `Product::Seawater` and `Product::SeaBrine` are one name for every world; what a unit of them IS (its formula, so its mass, its
//! recipes' coefficients and its thermochemistry) is a `Sea`. A plan is made for one (`Settings::sea`), the recipes that draw
//! on the sea are written for it (`recipes.txt`: `{mg}`, `{s}` ... in their reactions, `kjt` for a judged energy a tonne), and
//! the Millero sea reproduces the recipes as they were typed.
//!
//! The six ions and the water are all a unit holds (judgment: the sea's other solutes, the bicarbonate and borate, bromide and
//! fluoride, strontium, are monovalent or trace anions folded into the chloride by the charge balance, as the Reference
//! Composition itself balances; the realm's sea has a part in a thousand of them). A unit of the world's own sea is
//! `Sea::OWN_TONNES` tonnes so that its whole moles resolve the ions to a hundredth of a mole a tonne (28.45 mol of sulphate
//! a tonne, not 28): the tonnage a plan draws is then the sea's own to a part in two thousand.

use crate::world::chem::phase;
use crate::world::makeup::{Fluid, Makeup};
use crate::world::matter::El;

/// A unit of sea water: whole moles of its water and its six ions in `tonnes` tonnes (charge balanced, `workable`).
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub struct Sea {
    /// How many tonnes of sea water one unit of `Product::Seawater` is.
    pub tonnes: i64,
    pub water: i64,
    pub na: i64,
    pub k: i64,
    pub mg: i64,
    pub ca: i64,
    pub cl: i64,
    /// Sulphate (moles of sulphur).
    pub so4: i64,
}

impl Sea {
    /// Millero et al. 2008's Reference Composition in whole moles of a tonne (469 Na, 10 K, 51 Mg, 10 Ca, 545 Cl, 28 SO4;
    /// 53,570 H2O: 1,000 kg less the 34.9 kg of its salts over 18.015). judgment: the rounding to whole moles.
    pub const MILLERO: Sea = Sea { tonnes: 1, water: 53_570, na: 469, k: 10, mg: 51, ca: 10, cl: 545, so4: 28 };

    /// The tonnes in a unit of this world's own sea (judgment: 100, so that its ions are whole moles to 0.01 mol a tonne).
    pub const OWN_TONNES: i64 = 100;

    /// The cations' charge equals the anions'.
    pub fn charge_balanced(&self) -> bool {
        self.na + self.k + 2 * self.mg + 2 * self.ca == self.cl + 2 * self.so4
    }

    /// The calcium the sea holds once its magnesium has been taken out as brucite and its sulphate as gypsum (lime's calcium
    /// in): the brine's, and the chloride of magnesium a dry-down leaves (the same number, by the charge balance).
    pub fn ca_brine(&self) -> i64 {
        self.ca + self.mg - self.so4
    }

    /// The sulphate a dry-down leaves with magnesium (the rest of it is anhydrite's, as much as the sea has calcium).
    pub fn mgso4(&self) -> i64 {
        self.so4 - self.ca
    }

    /// The water in the brine after the bittern process: each gypsum takes two.
    pub fn brine_water(&self) -> i64 {
        self.water - 2 * self.so4
    }

    /// Whether every recipe that draws on this sea can be written for it (and balances): every ion and the water there,
    /// charge balanced, the brine's calcium and the magnesium sulphate not negative.
    pub fn workable(&self) -> bool {
        self.tonnes > 0
            && [self.water, self.na, self.k, self.mg, self.ca, self.cl, self.so4].iter().all(|&n| n > 0)
            && self.charge_balanced()
            && self.ca_brine() >= 0
            && self.mgso4() >= 0
            && self.brine_water() > 0
    }

    /// The formula of one unit: its water and its ions as elements.
    pub fn formula(&self) -> Vec<(El, i64)> {
        vec![(El::H, 2 * self.water), (El::O, self.water + 4 * self.so4), (El::Na, self.na), (El::K, self.k), (El::Mg, self.mg), (El::Ca, self.ca), (El::Cl, self.cl), (El::S, self.so4)]
    }

    /// The formula of the brine one unit leaves when its magnesium and sulphate are taken out (`Product::SeaBrine`).
    pub fn brine_formula(&self) -> Vec<(El, i64)> {
        let w = self.brine_water();
        vec![(El::H, 2 * w), (El::O, w), (El::Na, self.na), (El::K, self.k), (El::Ca, self.ca_brine()), (El::Cl, self.cl)]
    }

    /// A unit's mass, kg.
    pub fn kg(&self) -> f64 {
        self.formula().iter().map(|&(e, n)| phase::atomic_weight(e).unwrap_or(0.0) * n as f64).sum::<f64>() / 1000.0
    }

    /// Moles of an ion a tonne of the sea holds (`na`, `k`, `mg`, `ca`, `cl`, `so4`, `water`).
    pub fn per_tonne(&self, n: i64) -> f64 {
        n as f64 / self.tonnes as f64
    }

    /// This world's own sea from a fluid (`Makeup::fluids.sea`): each ion's moles in `tonnes` tonnes from its element's mass
    /// fraction, the chloride by the charge balance (the Reference Composition's convention), the water what is left of the
    /// unit's mass. `None` if the recipes cannot be written for it (a sea of no sulphate or no calcium).
    pub fn of_fluid(f: &Fluid, tonnes: i64) -> Option<Sea> {
        let g = tonnes as f64 * 1.0e6;
        let aw = |e: El| phase::atomic_weight(e).filter(|&w| w > 0.0);
        let mol = |e: El| Some((f.el[e as usize] * g / aw(e)?).round() as i64);
        let (na, k, mg, ca, so4) = (mol(El::Na)?, mol(El::K)?, mol(El::Mg)?, mol(El::Ca)?, mol(El::S)?);
        let cl = na + k + 2 * mg + 2 * ca - 2 * so4;
        let salts_g = na as f64 * aw(El::Na)? + k as f64 * aw(El::K)? + mg as f64 * aw(El::Mg)? + ca as f64 * aw(El::Ca)? + cl as f64 * aw(El::Cl)? + so4 as f64 * (aw(El::S)? + 4.0 * aw(El::O)?);
        let water = ((g - salts_g) / (2.0 * aw(El::H)? + aw(El::O)?)).round() as i64;
        let sea = Sea { tonnes, water, na, k, mg, ca, cl, so4 };
        sea.workable().then_some(sea)
    }

    /// The sea of a world: its realm's own sea (`Makeup::fluids`), where the chemistry kept one (`Waters::own_sea`) and the recipes
    /// can be written for it; else Millero's.
    pub fn of_makeup(mk: &Makeup) -> Sea {
        if !mk.fluids.own_sea {
            return Sea::MILLERO;
        }
        Sea::of_fluid(&mk.fluids.sea, Sea::OWN_TONNES).unwrap_or(Sea::MILLERO)
    }

    /// A recipe line's reaction with this sea's numbers put in for the names in braces.
    pub(super) fn write(&self, text: &str) -> String {
        if !text.contains('{') {
            return text.to_string();
        }
        let mut out = text.to_string();
        for (name, n) in [
            ("{w_brine}", self.brine_water()),
            ("{ca_brine}", self.ca_brine()),
            ("{mgso4}", self.mgso4()),
            ("{w}", self.water),
            ("{na}", self.na),
            ("{k}", self.k),
            ("{mg}", self.mg),
            ("{ca}", self.ca),
            ("{s}", self.so4),
        ] {
            out = out.replace(name, &n.to_string());
        }
        out
    }
}

/// The aqueous ions' standard enthalpies of formation (kJ/mol) and entropies (J/K/mol): Holland & Powell's ds62 records
/// (`process/gen_data.py` reads them; quoted in `source notes: thermo-industry.md`).
pub(super) const NA_PLUS: (f64, f64) = (-240.3, 58.40);
pub(super) const K_PLUS: (f64, f64) = (-252.17, 101.04);
pub(super) const CA_2PLUS: (f64, f64) = (-543.3, -56.50);
pub(super) const MG_2PLUS: (f64, f64) = (-465.96, -138.10);
pub(super) const CL_MINUS: (f64, f64) = (-167.08, 56.73);
pub(super) const SO4_2MINUS: (f64, f64) = (-909.6, 18.83);
