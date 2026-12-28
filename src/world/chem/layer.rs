//! The rock-layer record and the world's exact element book.
//!
//! A layer is phases in whole moles (fixed-formula minerals, see `phase`), an
//! optional glass or melt (a whole-mole element vector, because its
//! composition varies), and the pore water with what is dissolved in it. Its
//! element totals are exact integer sums of those moles (design D1 and D2,
//! section 6a of the original design notes);
//! nothing else about its chemistry is stored, so nothing can drift from the
//! moles. Bulk oxide wt%, mass, volume and thickness are derived views.
//!
//! The book (D5) is the same sum over many layers in `i128`, and `Book::same`
//! reports the per-element difference when two books disagree, so a transfer
//! that moves moles between layers is proved by comparing books before and
//! after.
//!
//! Every sum is exact integer arithmetic checked for overflow (an error, never
//! a wrap); the only real-number arithmetic is the final mass, wt% and volume
//! (+, x, / only, so host and wasm agree). A layer built through `add`,
//! `take` and `add_glass` always passes `check`; a layer whose public fields
//! were written by hand is validated by `check`, and every derived view
//! panics with `check`'s message on one that fails it.
//!
//! Sources: formulas, molar masses and volumes are `phase`'s; atomic weights
//! and oxide molar masses are `oxide`'s (CIAAW 2024); oxide names and
//! cation counts are `oxide::Ox`'s. The rest are marked `// judgment:`.

use super::oxide::{Ox, Oxides, N_OX};
use super::phase::{atomic_weight, ferric, formula, molar_volume, Phase};
use crate::world::matter::{El, ELS, N_EL};

/// How a layer came to be (design D2).
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum Origin {
    /// Lava or ash that cooled at the surface.
    Erupted,
    /// Melt chilled against water or ice (pillow, hyaloclastite).
    Quenched,
    /// Melt that froze in the crust (sill, dyke, pluton).
    Intruded,
    /// Grains of older rock, moved and laid down.
    Clastic,
    /// Grown out of solution.
    Precipitated,
    /// Left behind where water evaporated.
    Evaporated,
    /// Made by living things.
    Biogenic,
    /// Older rock changed by fluids, in place.
    Altered,
    /// Older rock recrystallised by heat and pressure.
    Metamorphosed,
    /// What weathering leaves behind (soil, laterite).
    Residual,
}

/// What can go wrong building or summing a layer or a book.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum LayerError {
    /// A mole count below zero; the string says which field.
    Negative(&'static str),
    /// `take` asked for more of a phase than the layer holds.
    Short { phase: Phase, have: i64, want: i64 },
    /// An integer sum left its type; the string says which.
    Overflow(&'static str),
    /// The layer's total of this element does not fit an `i64`.
    ElementOverflow(El),
    /// A glass claims more ferric iron than it has iron (or a negative count).
    Fe3 { fe3: i64, fe: i64 },
    /// Porosity above 1000 permille.
    Porosity(u16),
}

impl std::fmt::Display for LayerError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match *self {
            LayerError::Negative(what) => write!(f, "negative mole count in {what}"),
            LayerError::Short { phase, have, want } => {
                write!(f, "take of {want} mol {phase:?} from a layer holding {have}")
            }
            LayerError::Overflow(what) => write!(f, "integer overflow summing {what}"),
            LayerError::ElementOverflow(e) => {
                write!(f, "integer overflow: the layer's {e:?} total does not fit an i64")
            }
            LayerError::Fe3 { fe3, fe } => write!(f, "glass has {fe3} mol ferric iron but {fe} mol iron"),
            LayerError::Porosity(p) => write!(f, "porosity {p} permille is above 1000"),
        }
    }
}

impl std::error::Error for LayerError {}

fn add_i64(a: i64, b: i64, what: &'static str) -> Result<i64, LayerError> {
    a.checked_add(b).ok_or(LayerError::Overflow(what))
}

/// A variable-composition phase (a glass or a melt) in whole moles of each
/// element, with how many of its iron moles are ferric.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Glass {
    /// Moles of each element, indexed by `El as usize`.
    pub el: [i64; N_EL],
    /// Moles of the iron that are Fe3+ (the rest are Fe2+): `0 <= fe3 <= el[Fe]`.
    pub fe3: i64,
}

impl Default for Glass {
    /// (Not derived: std gives `Default` only to arrays of up to thirty-two.)
    fn default() -> Self {
        Glass { el: [0; N_EL], fe3: 0 }
    }
}

impl Glass {
    /// The element moles and ferric iron of `mol` formula units of a phase
    /// (what melting that much of it gives): formula count x mol, ferric
    /// count x mol.
    pub fn of_phase(p: Phase, mol: i64) -> Result<Glass, LayerError> {
        if mol < 0 {
            return Err(LayerError::Negative("moles of phase melted into glass"));
        }
        let mut g = Glass::default();
        for &(e, n) in formula(p) {
            g.el[e as usize] =
                i64::try_from(mol as i128 * n as i128).map_err(|_| LayerError::Overflow("glass element moles"))?;
        }
        g.fe3 = i64::try_from(mol as i128 * ferric(p) as i128).map_err(|_| LayerError::Overflow("glass ferric moles"))?;
        Ok(g)
    }

    pub fn is_empty(&self) -> bool {
        self.el.iter().all(|&n| n == 0)
    }

    /// No negative moles, and `0 <= fe3 <= el[Fe]`.
    pub fn check(&self) -> Result<(), LayerError> {
        if self.el.iter().any(|&n| n < 0) {
            return Err(LayerError::Negative("glass element moles"));
        }
        let fe = self.el[El::Fe as usize];
        if self.fe3 < 0 || self.fe3 > fe {
            return Err(LayerError::Fe3 { fe3: self.fe3, fe });
        }
        Ok(())
    }

    /// Mix `other` in (moles add, ferric iron adds). Unchanged on error.
    pub fn add(&mut self, other: &Glass) -> Result<(), LayerError> {
        other.check()?;
        let mut m = *self;
        for i in 0..N_EL {
            m.el[i] = add_i64(m.el[i], other.el[i], "glass element moles")?;
        }
        m.fe3 = add_i64(m.fe3, other.fe3, "glass ferric moles")?;
        *self = m;
        Ok(())
    }
}

/// One layer of rock: phases in whole moles, glass, and pore fluid.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Layer {
    /// Crystalline phases and their moles of formula units. `add` and `take`
    /// keep one entry per phase, sorted by `Phase`, none zero.
    pub phases: Vec<(Phase, i64)>,
    /// The glass or melt, if the layer has any.
    pub glass: Option<Glass>,
    /// Pore water, mol H2O.
    pub pore_water: i64,
    /// Moles of each element dissolved in the pore water (on top of the H and
    /// O of the water itself), indexed by `El as usize`.
    pub solutes: [i64; N_EL],
    /// Pore space as a fraction of the bulk volume, permille (0..=1000).
    pub porosity_pm: u16,
    /// log2 of the mean grain diameter in micrometres (0 = 1 um, 10 = 1 mm).
    pub grain_log2_um: i8,
    pub origin: Origin,
    /// Age of the layer, thousands of years.
    pub age_ka: u32,
}

/// Elements `oxides` leaves out because `Ox` has no component for them (N,
/// the noble gases, Th and U, and the twelve traces Li, Be, B, F, Co, Cu, Zn,
/// Zr, Ag, Sn, Au and Pb: a trace in the oxide table would renormalise every
/// analysis). Oxygen is not in the list: it is not read from the O row at all
/// but implied by the cations' oxide formulas.
pub const UNANALYSED: [El; 18] = [
    El::He,
    El::N,
    El::Ne,
    El::Ar,
    El::Th,
    El::U,
    El::Li,
    El::Be,
    El::B,
    El::F,
    El::Co,
    El::Cu,
    El::Zn,
    El::Zr,
    El::Ag,
    El::Sn,
    El::Au,
    El::Pb,
];

/// The oxide each cation is reported as. Fe is handled apart (FeO and Fe2O3
/// by valence). Reporting conventions (judgment where they are conventions
/// and not the read sources'): Mn as MnO and Cr as Cr2O3, as analyses of
/// silicate rocks usually print them; S and Cl as the elements (`Ox::S` and
/// `Ox::Cl` document this); H as H2O and C as CO2.
const OXIDE_OF: [(El, Ox); 15] = [
    (El::Si, Ox::SiO2),
    (El::Ti, Ox::TiO2),
    (El::Al, Ox::Al2O3),
    (El::Mn, Ox::MnO),
    (El::Mg, Ox::MgO),
    (El::Ca, Ox::CaO),
    (El::Na, Ox::Na2O),
    (El::K, Ox::K2O),
    (El::P, Ox::P2O5),
    (El::Cr, Ox::Cr2O3),
    (El::Ni, Ox::NiO),
    (El::H, Ox::H2O),
    (El::C, Ox::CO2),
    (El::S, Ox::S),
    (El::Cl, Ox::Cl),
];

type Wide = [i128; N_EL];

/// Every part of a layer summed once, exactly.
struct Parts {
    /// Phases + glass.
    solid: Wide,
    /// Phases + glass + pore water + solutes.
    total: Wide,
    /// The `Organic` phase's own elements (a part of `solid`).
    organic: Wide,
    /// Ferric iron moles in the phases and the glass.
    fe3: i128,
}

fn put(acc: &mut Wide, i: usize, n: i128) -> Result<(), LayerError> {
    acc[i] = acc[i].checked_add(n).ok_or(LayerError::Overflow("element moles"))?;
    Ok(())
}

/// Mass in grams of the given element moles. Helium and neon have no atomic
/// weight in any read source (`phase::atomic_weight`), so their moles weigh
/// nothing here; `Layer::unweighed_mol` reports them.
fn mass_of(el: &Wide) -> f64 {
    let mut g = 0.0;
    for (i, &n) in el.iter().enumerate() {
        if let Some(w) = atomic_weight(ELS[i]) {
            g += n as f64 * w;
        }
    }
    g
}

impl Layer {
    /// An empty layer: no phases, no glass, no pores, 1 um grains.
    // judgment: porosity 0 and grain 0 (1 um) are placeholders until the
    // caller states a texture with `with_texture`.
    pub fn new(origin: Origin, age_ka: u32) -> Layer {
        Layer {
            phases: Vec::new(),
            glass: None,
            pore_water: 0,
            solutes: [0; N_EL],
            porosity_pm: 0,
            grain_log2_um: 0,
            origin,
            age_ka,
        }
    }

    pub fn with_texture(mut self, porosity_pm: u16, grain_log2_um: i8) -> Layer {
        self.porosity_pm = porosity_pm;
        self.grain_log2_um = grain_log2_um;
        self
    }

    /// Moles of `p` held (the one entry `add` keeps), 0 if none.
    pub fn mol_of(&self, p: Phase) -> i64 {
        self.phases.iter().find(|e| e.0 == p).map_or(0, |e| e.1)
    }

    /// Add `mol` formula units of `p`, merging into the phase's entry.
    /// Negative `mol` is an error (use `take`); unchanged on error.
    pub fn add(&mut self, p: Phase, mol: i64) -> Result<(), LayerError> {
        if mol < 0 {
            return Err(LayerError::Negative("moles added"));
        }
        if mol == 0 {
            return Ok(());
        }
        if let Some(e) = self.phases.iter_mut().find(|e| e.0 == p) {
            e.1 = add_i64(e.1, mol, "phase moles")?;
        } else {
            self.phases.push((p, mol));
            self.phases.sort_by_key(|e| e.0);
        }
        Ok(())
    }

    /// Remove `mol` formula units of `p`; the count never goes below zero (an
    /// entry taken to exactly zero is dropped). Unchanged on error.
    pub fn take(&mut self, p: Phase, mol: i64) -> Result<(), LayerError> {
        if mol < 0 {
            return Err(LayerError::Negative("moles taken"));
        }
        if mol == 0 {
            return Ok(());
        }
        let have = self.mol_of(p);
        if have < mol {
            return Err(LayerError::Short { phase: p, have, want: mol });
        }
        let i = self.phases.iter().position(|e| e.0 == p).expect("have >= mol > 0 means the phase is present");
        if have == mol {
            self.phases.remove(i);
        } else {
            self.phases[i].1 = have - mol;
        }
        Ok(())
    }

    /// Mix a glass into the layer's glass (making one if there is none).
    /// Unchanged on error; an empty glass changes nothing.
    pub fn add_glass(&mut self, g: &Glass) -> Result<(), LayerError> {
        g.check()?;
        if g.is_empty() {
            return Ok(());
        }
        let mut merged = self.glass.unwrap_or_default();
        merged.add(g)?;
        self.glass = Some(merged);
        Ok(())
    }

    /// Whether the public fields hold a legal record: no negative moles,
    /// glass ferric iron within its iron, porosity within 0..=1000 permille.
    pub fn check(&self) -> Result<(), LayerError> {
        if self.phases.iter().any(|e| e.1 < 0) {
            return Err(LayerError::Negative("phase moles"));
        }
        if let Some(g) = &self.glass {
            g.check()?;
        }
        if self.pore_water < 0 {
            return Err(LayerError::Negative("pore water moles"));
        }
        if self.solutes.iter().any(|&n| n < 0) {
            return Err(LayerError::Negative("solute moles"));
        }
        if self.porosity_pm > 1000 {
            return Err(LayerError::Porosity(self.porosity_pm));
        }
        Ok(())
    }

    fn parts(&self) -> Result<Parts, LayerError> {
        self.check()?;
        let mut solid = [0i128; N_EL];
        let mut organic = [0i128; N_EL];
        let mut fluid = [0i128; N_EL];
        let mut fe3 = 0i128;
        for &(p, mol) in &self.phases {
            for &(e, n) in formula(p) {
                // mol < 2^63 and n < 2^32 (a u32): the product fits an i128.
                let t = mol as i128 * n as i128;
                put(&mut solid, e as usize, t)?;
                if p == Phase::Organic {
                    put(&mut organic, e as usize, t)?;
                }
            }
            fe3 = fe3.checked_add(mol as i128 * ferric(p) as i128).ok_or(LayerError::Overflow("ferric moles"))?;
        }
        if let Some(g) = &self.glass {
            for i in 0..N_EL {
                put(&mut solid, i, g.el[i] as i128)?;
            }
            fe3 = fe3.checked_add(g.fe3 as i128).ok_or(LayerError::Overflow("ferric moles"))?;
        }
        // Pore water is H2O: two H and one O a mole.
        put(&mut fluid, El::H as usize, 2 * self.pore_water as i128)?;
        put(&mut fluid, El::O as usize, self.pore_water as i128)?;
        for i in 0..N_EL {
            put(&mut fluid, i, self.solutes[i] as i128)?;
        }
        let mut total = solid;
        for i in 0..N_EL {
            put(&mut total, i, fluid[i])?;
        }
        Ok(Parts { solid, total, organic, fe3 })
    }

    fn parts_or_panic(&self) -> Parts {
        self.parts().unwrap_or_else(|e| panic!("invalid layer: {e}"))
    }

    /// Exact whole-mole element totals in `i128` (what the book sums):
    /// phases x formula counts + glass + pore water as H2O + solutes. Errors
    /// on a layer that fails `check` or on overflow; never wraps.
    pub fn elements_wide(&self) -> Result<[i128; N_EL], LayerError> {
        Ok(self.parts()?.total)
    }

    /// Exact whole-mole element totals, indexed by `El as usize`. The same
    /// sum as `elements_wide`; `ElementOverflow` names the first element
    /// whose total does not fit an `i64`.
    pub fn elements(&self) -> Result<[i64; N_EL], LayerError> {
        let w = self.elements_wide()?;
        let mut out = [0i64; N_EL];
        for (i, &n) in w.iter().enumerate() {
            out[i] = i64::try_from(n).map_err(|_| LayerError::ElementOverflow(ELS[i]))?;
        }
        Ok(out)
    }

    /// Total mass in grams: every element's moles x its atomic weight (CIAAW
    /// 2024), pore water and solutes included. Panics on a layer that fails
    /// `check`.
    pub fn mass_g(&self) -> f64 {
        mass_of(&self.parts_or_panic().total)
    }

    /// Mass in grams of the phases and glass alone (no pore water or solutes):
    /// the denominator of `oxides`.
    pub fn solid_mass_g(&self) -> f64 {
        mass_of(&self.parts_or_panic().solid)
    }

    /// Moles of helium and neon held (in glass or solutes): the amount
    /// `mass_g` cannot weigh.
    pub fn unweighed_mol(&self) -> i128 {
        let t = self.parts_or_panic().total;
        t[El::He as usize] + t[El::Ne as usize]
    }

    /// Moles of organic carbon: the carbon of the `Organic` phase (CH2O). The
    /// only carbon `oxides` leaves out.
    pub fn organic_c_mol(&self) -> i128 {
        self.parts_or_panic().organic[El::C as usize]
    }

    /// The bulk analysis of the rock (phases and glass), in wt% of the rock's
    /// mass (`solid_mass_g`). Pore water and solutes are not rock and are left
    /// out; `oxides_wet` adds them.
    ///
    /// Rules, each a decision (documented, tested):
    /// - Oxygen is never read from the O row. Each cation is reported as its
    ///   oxide (`Ox` formula), which brings its own oxygen. For rock whose
    ///   anions are all oxide, hydroxide or carbonate oxygen the oxide masses
    ///   add up to the rock's mass exactly.
    /// - Structural H is H2O (H / 2). C is CO2 (inorganic carbon, in
    ///   carbonates or glass). The `Organic` phase (C, H and O) is left out
    ///   whole: organic carbon is not CO2, and `organic_c_mol` reports it.
    /// - S and Cl are reported as the elements (`Ox::S`, `Ox::Cl`), so the
    ///   oxygen bound to sulphate sulphur is not in the analysis, and the Na,
    ///   K of halite and sylvite and the Fe of pyrite are still reported as
    ///   oxides (their oxygen is extra). For sulphates, halides and sulphides
    ///   the analysis therefore does not sum to the rock's mass.
    /// - Fe splits into FeO and Fe2O3 by each phase's `ferric()` count and
    ///   the glass's `fe3`. Fe moles with no stated valence (dissolved iron
    ///   in `oxides_wet`) count as Fe2+. // judgment: reduced pore water.
    /// - Mn is MnO and Cr is Cr2O3, as silicate analyses print them.
    ///   // judgment: conventions, not read sources.
    /// - N, He, Ne, Ar, Th, U and the twelve traces (`UNANALYSED`) have no `Ox`
    ///   component and are left out.
    ///
    /// The result is raw: it sums to 100 x (mass represented) / (rock mass),
    /// not to 100. Normalising is `Oxides::anhydrous`. Panics on a layer that
    /// fails `check`.
    pub fn oxides(&self) -> Oxides {
        self.oxides_of(false)
    }

    /// `oxides`, with the pore water (as H2O) and the solutes counted, in wt%
    /// of the whole layer's mass (`mass_g`).
    pub fn oxides_wet(&self) -> Oxides {
        self.oxides_of(true)
    }

    fn oxides_of(&self, wet: bool) -> Oxides {
        let p = self.parts_or_panic();
        // The moles the percentages are of; the analysis reports those minus
        // the organic phase's.
        let whole = if wet { p.total } else { p.solid };
        let mut analysed = whole;
        for i in 0..N_EL {
            analysed[i] -= p.organic[i];
        }
        let mass = mass_of(&whole);
        let mut w = [0.0f64; N_OX];
        if mass <= 0.0 {
            return Oxides(w);
        }
        let mut report = |ox: Ox, cations: i128| {
            // moles of oxide = moles of cation / cations per formula unit.
            let mol_ox = cations as f64 / ox.cations_oxygens().0 as f64;
            w[ox as usize] = mol_ox * ox.molar_mass() / mass * 100.0;
        };
        for &(e, ox) in OXIDE_OF.iter() {
            report(ox, analysed[e as usize]);
        }
        report(Ox::Fe2O3, p.fe3);
        report(Ox::FeO, analysed[El::Fe as usize] - p.fe3);
        Oxides(w)
    }

    /// Volume of the solid in cm3: sum of mol x molar volume (cm3/mol, 298 K
    /// and 1 bar; `phase::molar_volume`) over the crystalline phases. `None`
    /// if any phase present has no read molar volume (opal, smectite, illite,
    /// organic), or if the layer holds glass: glass and melt volume needs a
    /// density model (a partial-molar-volume table for the oxide components,
    /// e.g. Lange & Carmichael 1987) that no read source supplies yet, so no
    /// number is guessed. Pore fluid is not solid. Panics on a layer that
    /// fails `check`.
    pub fn solid_volume_cm3(&self) -> Option<f64> {
        self.check().unwrap_or_else(|e| panic!("invalid layer: {e}"));
        if self.glass.as_ref().is_some_and(|g| !g.is_empty()) {
            return None;
        }
        let mut v = 0.0;
        for &(p, mol) in &self.phases {
            if mol > 0 {
                v += mol as f64 * molar_volume(p)?;
            }
        }
        Some(v)
    }

    /// Thickness in metres of this layer over `area_m2` square metres: bulk
    /// volume / area, bulk volume = solid volume / (1 - porosity) (design D2).
    /// Units: cm3 x 1e-6 = m3 (1 cm = 0.01 m exactly); porosity permille /
    /// 1000; m3 / m2 = m. `None` if the solid volume is `None`, the porosity
    /// is 1000 permille or more, or the area is not a positive finite number.
    /// The pore water is not checked against the pore space.
    pub fn thickness_m(&self, area_m2: f64) -> Option<f64> {
        if !(area_m2 > 0.0 && area_m2.is_finite()) || self.porosity_pm >= 1000 {
            return None;
        }
        let solid_m3 = self.solid_volume_cm3()? * 1e-6;
        let solid_fraction = (1000 - self.porosity_pm) as f64 / 1000.0;
        Some(solid_m3 / solid_fraction / area_m2)
    }
}

/// The world's element book: whole moles of each element, summed over layers
/// (and, later, the reservoirs), in `i128`.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Book {
    pub el: [i128; N_EL],
}

impl Default for Book {
    /// (Not derived: std gives `Default` only to arrays of up to thirty-two.)
    fn default() -> Self {
        Book { el: [0; N_EL] }
    }
}

impl Book {
    /// The book of `layers`.
    pub fn of(layers: &[Layer]) -> Result<Book, LayerError> {
        let mut b = Book::default();
        for l in layers {
            b.add_layer(l)?;
        }
        Ok(b)
    }

    /// Add a layer's element totals. Unchanged on error.
    pub fn add_layer(&mut self, l: &Layer) -> Result<(), LayerError> {
        let w = l.elements_wide()?;
        let mut m = *self;
        for i in 0..N_EL {
            m.el[i] = m.el[i].checked_add(w[i]).ok_or(LayerError::Overflow("book element moles"))?;
        }
        *self = m;
        Ok(())
    }

    /// `Ok` if the two books are identical; else `self - other` per element.
    /// (Books built from layers hold no negative moles, so the subtraction
    /// cannot overflow.)
    pub fn same(&self, other: &Book) -> Result<(), [i128; N_EL]> {
        if self == other {
            return Ok(());
        }
        let mut d = [0i128; N_EL];
        for i in 0..N_EL {
            d[i] = self.el[i] - other.el[i];
        }
        Err(d)
    }
}

#[cfg(test)]
#[path = "../../../tests/world/chem/layer__tests.rs"]
mod tests;
