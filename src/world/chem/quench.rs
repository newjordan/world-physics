//! Lava meets the sea: quench to sideromelane, then palagonitisation as a
//! balanced exchange of elements with seawater.
//!
//! Sources, all read from the extract source notes: palagonite.md (the
//! section letters below are its):
//! - E, UBC glaciovolcanism pages (K. Russell group): "hyaloclastite - a
//!   fragmentary, medium to fine-grained rock, consisting of glass clasts ...
//!   most commonly mm to cm across, formed by quench fragmentation or through
//!   phreatomagmatic eruption (explosive magma-water interaction)"; "pillow
//!   lava - closely-spaced, ellipsoidal, interconnected lava masses which are a
//!   few centimeters to more than a meter in diameter, and form through
//!   effusive subaqueous or submarine eruption". These two definitions are the
//!   quench rule: how the melt meets the water (`Contact`) picks the texture.
//! - B, Prause et al. 2022 (JVGR 429:107581, Surtsey): Table 2 (sideromelane
//!   and palagonitised-glass compositions with relative standard deviations)
//!   and Table 4 (isocon mass change of each oxide in step 1, sideromelane to
//!   gel palagonite, and step 2, maturation of gel to type III), "about 5-6 g
//!   H2O is taken up during palagonitization of 100 g sideromelane", and "TiO2,
//!   FeO, MnO immobile in step 1 but not in aging".
//! - C, Prause et al. 2020: "palagonite does not have a single fixed
//!   composition"; the palagonitisation rate of 1.05 to 42.5 um/yr over 47 to
//!   140 C, which the tests set the model's rate against.
//! - rate.rs `basalt_glass_rate`: Gislason & Oelkers 2003 as quoted by
//!   Aradottir et al. 2013, per geometric area: r = A_A exp(-E_A/RT)
//!   (a_H+^3 / a_Al3+)^(1/3), first order in a_H+ and order -1/3 in a_Al3+.
//! - The free Al3+ that law needs is not a stated number: `Fluid::at_gibbsite_
//!   saturation` computes it from the Al(OH)3 saturation of the water at its
//!   pH and temperature, the LLNL log K `weather.rs` holds the box's Al at
//!   (its `la_al`), so the glass is fed a physical activity.
//! - The near-equilibrium factor (1 - Q/K) of Aradottir et al. 2013 eq. 4
//!   (rate.rs `basalt_glass_rate_affinity`): the glass's reaction and log K(T)
//!   are Aradottir et al. 2012 Tables 3 and 7 (rate.rs). `palagonitize_in`
//!   takes the water's solutes and applies it; `palagonitize` (no solutes)
//!   stays the far-from-equilibrium law. A dissolution front never runs
//!   backwards: where Q > K the rate is zero (`dissolution_rate_at`).
//!   The island's water is built by `sea_glass_solutes` (a judgment, flagged
//!   there): the sea's own Na, K, Mg, Ca, opal-saturated Si, gibbsite-
//!   saturated Al(OH)4-, and Turekian's open-ocean Fe as a floor.
//! - A measured borehole water (`BoreWater`; Surtsey, Kleine et al. 2020
//!   Table 1): the pH brought from the lab's 21 C to the borehole's T by the
//!   water's own alkalinity, the free Al3+ from the measured total Al by the
//!   LLNL hydroxide constants, Q from the measured solutes.
//!
//! - The rind limit (Moore 1966, OPT-IN, off everywhere): the front is the
//!   slower of the surface speed and the rind's diffusion speed C / (2 S).
//!   With C inside Moore's range it cannot reach Prause's band (see "The rind
//!   limit" below), so `palagonitize*` do not apply it; `palagonitize_rind` does.
//!
//! What the model is. Quench keeps the melt's elements whole as a `Glass`
//! (sideromelane: nothing gained or lost). Palagonitisation is two coupled
//! things. How fast the fresh glass dissolves is the Gislason & Oelkers rate
//! on the glass's geometric surface (a sphere of the layer's grain diameter),
//! a first-order law in the fresh glass (every remaining mole keeps its
//! grain size, the convention `weather.rs` uses). What the dissolved glass
//! becomes is Prause's measured exchange: each oxide of the converted glass
//! loses or gains the fraction Table 4 prints ("Delta C / C0"), the lost
//! elements go to the sea, the gained ones come from it, and the gel takes up
//! water. The glass is converted as a whole (Stroncik & Schmincke: "congruent
//! dissolution of glass and contemporaneous precipitation of ... gel-like
//! palagonite"), so the dissolution rate sets how much converts and Table 4
//! sets what it converts to.
//!
//! The altered material is a second glass with its own composition, NOT the
//! `Smectite` phase: Prause's palagonite carries 3.5 to 4 wt% TiO2 and 16 to
//! 19 wt% FeO and about 36 wt% SiO2, where the Palandri & Kharaka smectite
//! formula has no Ti and about 61 wt% SiO2, and Prause 2020 says palagonite
//! "does not have a single fixed composition". A `Layer` has one glass field,
//! so the layer's `glass` holds ALL the glassy material (fresh sideromelane,
//! gel palagonite and matured palagonite together) and a `Rind` beside it says
//! how much of that is gel and how much is matured; the fresh glass is the
//! rest. The layer plus the sea vector is the whole book and it is exact:
//! every move is an integer taken from one vector and put in the other.
//!
//! Where the lost elements go. `palagonitize` and `palagonitize_in` give all of
//! them to the sea. `palagonitize_pores` gives them first to the unit's pore
//! water, which lays in the unit what it is saturated with (smectite, analcime,
//! calcite, opal, gibbsite: the section "Pore precipitation" below, after
//! palagonite.md C's "mobile elements released form clays, zeolites,
//! carbonates"), up to the pore space; only the rest goes to the sea.
//!
//! Not modelled: step 2's rate (no read source gives one; `mature` is driven
//! by an extent the caller states); the pillow's crystalline interior (the
//! whole melt becomes glass, no read source gives the glass fraction); the
//! Fe3+ the gel gains (ferric iron is left as it was); electroneutrality and
//! the acid the dissolution makes (elements only, as `Layer::solutes` is);
//! the solubility limits of the sea outside the pore reactor (a call without
//! `Pores` makes no saturation check on the dissolved silica or aluminium).
//! Transcendentals go through `libm` only.

use super::layer::{Glass, Layer, LayerError, Origin};
use super::oxide::{aw, Ox, Oxides};
use super::phase::{atomic_weight, formula, molar_mass, molar_volume, Phase};
use super::deposit::{mass_kg, read_sea};
use super::rate::{basalt_glass_log_q_over_k, basalt_glass_rate, basalt_glass_rate_affinity, GlassSolutes};
use super::sea;
use super::weather::{dh_a, log_gamma_davies, log_gamma_neutral, log_k_analcime, log_k_montmor_ca, log_kw, pk1, pk2};
use crate::world::matter::{El, ELS, N_EL};

// ---------------------------------------------------------------------------
// Quench
// ---------------------------------------------------------------------------

/// How the melt meets the water.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum Contact {
    /// Lava oozing out under water and chilling in place (a "subaqueous or
    /// submarine" effusive eruption).
    Effusive,
    /// Lava shattered by the water: quench fragmentation, or an explosive
    /// magma-water (phreatomagmatic) eruption.
    Fragmenting,
}

/// What the chilled lava is.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum Texture {
    /// Glass clasts, mm to cm across.
    Hyaloclastite,
    /// Ellipsoidal lava masses, a few cm to over a metre across.
    Pillow,
}

impl Contact {
    /// The texture the definitions give: effusive contact makes pillows,
    /// fragmenting contact makes hyaloclastite (palagonite.md E).
    pub const fn texture(self) -> Texture {
        match self {
            Contact::Effusive => Texture::Pillow,
            Contact::Fragmenting => Texture::Hyaloclastite,
        }
    }
}

/// The grain of a fresh quench layer, log2 of the diameter in um.
// judgment: the geometric middle of each definition's size range, rounded to
// the whole log2 the layer stores. Hyaloclastite clasts "most commonly mm to
// cm": sqrt(1 mm x 1 cm) = 3.2 mm, log2 = 11.6, stored 12 (4.1 mm). Pillows "a
// few centimeters to more than a meter": sqrt(3 cm x 100 cm) = 17 cm, log2 =
// 17.4, stored 17 (13 cm). A pillow's glass is its rind, not the whole mass;
// its whole surface is still what the sea touches, so the sphere area of the
// pillow's size is used.
pub const fn grain_log2_um(t: Texture) -> i8 {
    match t {
        Texture::Hyaloclastite => 12,
        Texture::Pillow => 17,
    }
}

/// The largest grain, log2 um, a layer can have and still read as
/// hyaloclastite: 2^14 um = 1.6 cm, the top of "mm to cm" clasts. Anything
/// coarser is pillow-sized (2^15 um = 3.3 cm is "a few centimeters").
// judgment: the two definitions' size ranges overlap ("several cm" clasts,
// "a few centimeters" pillows); the cut is put between them.
pub const HYALOCLASTITE_MAX_LOG2_UM: i8 = 14;

/// Chill `melt` against water: a layer of `Origin::Quenched` holding the melt
/// whole as glass (sideromelane: the same elements and ferric iron, nothing
/// gained or lost), grained for the texture `how` gives.
///
/// judgment: the whole melt becomes glass, porosity 0 and no pore water. A
/// real pillow crystallises inside and a real tephra has vesicles and pores;
/// no read source gives the glass fraction or the pore space of a fresh quench
/// deposit (Franzson's 7-35 % is for fully altered tuffs).
///
/// Panics if `melt` fails `Glass::check` (a negative mole count, or more ferric
/// iron than iron), as the layer's derived views do on an invalid layer.
pub fn quench(melt: &Glass, how: Contact, age_ka: u32) -> Layer {
    let t = how.texture();
    let mut layer = Layer::new(Origin::Quenched, age_ka).with_texture(0, grain_log2_um(t));
    layer.add_glass(melt).unwrap_or_else(|e| panic!("invalid melt: {e}"));
    layer
}

/// The texture of a quench layer, read back from its grain; `None` for a
/// layer that is not `Origin::Quenched`.
pub fn texture(layer: &Layer) -> Option<Texture> {
    if layer.origin != Origin::Quenched {
        return None;
    }
    Some(if layer.grain_log2_um <= HYALOCLASTITE_MAX_LOG2_UM { Texture::Hyaloclastite } else { Texture::Pillow })
}

// ---------------------------------------------------------------------------
// The exchange table (Prause et al. 2022, Table 4)
// ---------------------------------------------------------------------------

/// One oxide's net change, as a fraction of the amount of that oxide in the
/// material it starts from (Prause's "Delta C / C0" divided by 100).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Change {
    pub ox: Ox,
    pub el: El,
    pub frac: f64,
}

const fn ch(ox: Ox, el: El, frac: f64) -> Change {
    Change { ox, el, frac }
}

/// Step 1, sideromelane to gel palagonite (type I): Table 4 (palagonite.md B),
/// "STEP 1 Delta C / C0 (%)", column "This study": SiO2 -48.4, Al2O3 -55.8,
/// MgO -54.1, CaO -33.5, Na2O -77.5, K2O -65.3.
// judgment: TiO2 (+5.9), FeO (+6.3) and MnO (+4.0) are left out, so these
// three are immobile. The source says they are "immobile in step 1" and
// Stroncik & Schmincke call it "passive enrichment of Ti and Fe"; the printed
// gains are inside the relative standard deviations of Table 2 (TiO2 5.1 % in
// sideromelane, 22.2 % in the palagonitised glass), and seawater holds none of
// the three to give. P2O5 and every other oxide Table 4 does not list are left
// immobile too. K2O: the text prints -63.5 %, Table 4 -65.3 %; the table's is
// used (the discrepancy is in the source; a 0.02 g difference per 100 g).
pub const STEP1: [Change; 6] = [
    ch(Ox::SiO2, El::Si, -0.484),
    ch(Ox::Al2O3, El::Al, -0.558),
    ch(Ox::MgO, El::Mg, -0.541),
    ch(Ox::CaO, El::Ca, -0.335),
    ch(Ox::Na2O, El::Na, -0.775),
    ch(Ox::K2O, El::K, -0.653),
];

/// Step 2, maturation of gel palagonite to the most mature type III: Table 4
/// (palagonite.md B), "STEP 2 Delta C / C0 (%), this study": SiO2 +36.6, TiO2
/// -0.5, Al2O3 +68.1, FeO +35.7, MnO +66.5, MgO +196.8, CaO +0.3, Na2O -21.4,
/// K2O +94.5. All as printed. The gains come out of the sea.
pub const STEP2: [Change; 9] = [
    ch(Ox::SiO2, El::Si, 0.366),
    ch(Ox::TiO2, El::Ti, -0.005),
    ch(Ox::Al2O3, El::Al, 0.681),
    ch(Ox::FeO, El::Fe, 0.357),
    ch(Ox::MnO, El::Mn, 0.665),
    ch(Ox::MgO, El::Mg, 1.968),
    ch(Ox::CaO, El::Ca, 0.003),
    ch(Ox::Na2O, El::Na, -0.214),
    ch(Ox::K2O, El::K, 0.945),
];

/// Water taken up by the gel, g H2O per 100 g of glass converted.
// judgment: the middle of the source's "about 5-6 g H2O is taken up during
// palagonitization of 100 g sideromelane" (palagonite.md B, text s.5). Step 2
// has none: Table 4 prints no water row for it.
pub const WATER_G_PER_100G: f64 = 5.5;

// ---------------------------------------------------------------------------
// Dissolution rate
// ---------------------------------------------------------------------------

/// Density of the glass, g/cm3.
// judgment: 2.8, the sideromelane density Walton et al. 2005 assumed (quoted in
// Prause 2022 Table 4 footnote a, palagonite.md B). Measured vesicle-free
// quenched glass in lava-thermal.md B (Richter & Moore 1966) runs 2.65 to 2.9.
pub const GLASS_DENSITY_G_CM3: f64 = 2.8;

/// Seconds in a year. judgment: the Julian year, 365.25 days.
pub const YEAR_S: f64 = 365.25 * 86400.0;

/// log10 K of gibbsite, Al(OH)3 + 3 H+ = Al+++ + 3 H2O, as the six-term
/// `-analytic` expression A1 + A2 T + A3/T + A4 log10 T + A5/T^2 (A6 = 0).
/// The same numbers as `weather.rs`'s `LLNL_GIBBSITE`, which is private there:
/// `phreeqc3_master_llnl.dat` lines 12582-12588 (log_k 7.756 at 25 C,
/// -delta_H -102.788 kJ/mol), read 11-25 from
/// source notes: raw-J/phreeqc3_master_llnl.dat. The file's range is
/// 0-300 C; the islands run 280 K and Surtsey's rows 81-122 C, inside it.
const LLNL_GIBBSITE: [f64; 5] = [-1.1403e2, -3.6453e-2, 7.7236e3, 4.3134e1, 1.2055e2];

/// log10 K(T) of gibbsite's dissolution to Al+++ (7.756 printed at 25 C; the
/// analytic fit is within the file's own residual of it, about 0.1).
pub fn log_k_gibbsite(t_k: f64) -> f64 {
    let a = &LLNL_GIBBSITE;
    a[0] + a[1] * t_k + a[2] / t_k + a[3] * libm::log10(t_k) + a[4] / (t_k * t_k)
}

/// log10 of the free Al+++ activity of a water held at gibbsite saturation:
/// a_Al+++ = K_gib a_H+^3, so log a_Al+++ = log K_gib(T) - 3 pH, with `ph` the
/// activity pH (-log10 a_H+) as `weather.rs`'s `la_al` has it.
// judgment: gibbsite, not kaolinite. The Al+++ kaolinite holds is
// 0.5 log K_kao - 3 pH - log a(H4SiO4), which needs the silica of the water,
// and a `Fluid` is a pH and a temperature. Gibbsite is the upper bound of the
// two (weather.rs takes the lower, so with silica above the kaolinite-gibbsite
// boundary its glass sees less Al and dissolves faster): a fluid built here
// dissolves the glass no faster than weather.rs's would.
pub fn log_a_al3_gibbsite(ph: f64, t_k: f64) -> f64 {
    log_k_gibbsite(t_k) - 3.0 * ph
}

/// The water the glass dissolves in: its pH and the free Al3+ activity.
// The law is first order in a_H+ and order -1/3 in a_Al3+ (rate.rs), and the
// model has no aqueous speciation of its own, so the Al3+ is the activity at
// which the water is saturated with gibbsite, from the same LLNL log K the
// weathering box holds its Al at (`Fluid::at_gibbsite_saturation`). The
// fields stay public so a test can state an activity directly.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Fluid {
    pub ph: f64,
    /// Activity of free Al3+ (mol/kg scale), above zero.
    pub a_al3: f64,
}

impl Fluid {
    /// The fluid of activity pH `ph` at temperature `t_k` with its free Al3+
    /// at gibbsite saturation (`log_a_al3_gibbsite`). `a_al3` is the activity
    /// at `t_k`: run the dissolution at the same temperature.
    pub fn at_gibbsite_saturation(ph: f64, t_k: f64) -> Fluid {
        Fluid { ph, a_al3: libm::exp10(log_a_al3_gibbsite(ph, t_k)) }
    }

    fn check(&self) -> Result<(), QuenchError> {
        if !(self.ph.is_finite() && self.a_al3 > 0.0 && self.a_al3.is_finite()) {
            return Err(QuenchError::Input("fluid pH and Al3+ activity must be finite, activity above zero"));
        }
        Ok(())
    }
}

/// Steady-state dissolution rate of the glass, mol Si per m2 of geometric
/// surface per second (rate.rs `basalt_glass_rate`).
pub fn dissolution_rate(t_k: f64, fluid: &Fluid) -> f64 {
    basalt_glass_rate(t_k, libm::exp10(-fluid.ph), fluid.a_al3)
}

/// Mass of a glass in grams: its element moles times the atomic weights
/// (helium and neon, which have none, weigh nothing).
pub fn glass_mass_g(g: &Glass) -> f64 {
    let mut m = 0.0;
    for (i, &n) in g.el.iter().enumerate() {
        if let Some(w) = atomic_weight(ELS[i]) {
            m += n as f64 * w;
        }
    }
    m
}

/// How fast the glass surface retreats, m/s: the dissolution rate times the
/// glass mass per mole of silicon, over the density. (The rim of palagonite it
/// leaves behind grows at this speed.) `None` if the glass has no silicon.
pub fn front_m_per_s(glass: &Glass, t_k: f64, fluid: &Fluid) -> Option<f64> {
    let si = glass.el[El::Si as usize];
    if si <= 0 {
        return None;
    }
    let g_per_mol_si = glass_mass_g(glass) / si as f64;
    Some(dissolution_rate(t_k, fluid) * g_per_mol_si / (GLASS_DENSITY_G_CM3 * 1.0e6))
}

/// log10 K(T) of amorphous silica, SiO2(am) = SiO2(aq), LLNL as `weather.rs`'s
/// `LLNL_SIO2_AM` (same numbers; `phreeqc3_master_llnl.dat` lines 15547-15553,
/// log_k -2.7136 at 25 C), A1 + A2 T + A3/T + A4 log10 T + A5/T^2.
const LLNL_SIO2_AM: [f64; 5] = [1.2109, 7.0767e-3, 2.3634e3, -3.4449, -4.8591e5];

/// log10 K(T) of the aluminate, Al+++ + 2 H2O = AlO2- + 4 H+ (LLNL's name for
/// Al(OH)4- less two waters; lines 1788-1795 of the same file: log_k -22.8833,
/// `-analytic` 1.0803e+1 -3.4379e-3 -9.7391e+3, range 0-300 C), read 11-25.
fn log_k_aluminate(t_k: f64) -> f64 {
    1.0803e1 - 3.4379e-3 * t_k - 9.7391e3 / t_k
}

/// log10 K(T) of amorphous silica's dissolution (see `LLNL_SIO2_AM`).
pub fn log_k_silica_am(t_k: f64) -> f64 {
    let a = &LLNL_SIO2_AM;
    a[0] + a[1] * t_k + a[2] / t_k + a[3] * libm::log10(t_k) + a[4] / (t_k * t_k)
}

/// Open-ocean dissolved Fe, Al (mg/kg): the "average seawater" row of Prause
/// et al. 2022 Table 3 (Turekian 1968), palagonite.md B: Fe "<0.005", Al 0.001.
/// SiO2 is 6 there (1.0e-4 mol/kg), not used: see `sea_glass_solutes`.
const TUREKIAN_FE_MG_KG: f64 = 0.005;

/// The solutes of the sea that the glass reaction's Q needs, as activities at
/// activity pH `ph` and temperature `t_k`, from the sea's element vector.
/// `None` if the sea has no mass or no chlorine.
///
/// JUDGMENT, flagged: the sea vector holds Na, K, Mg, Ca, Cl and S but no
/// dissolved Si, Al or Fe at the start (the Reference Composition has none),
/// so those three are not read from it.
/// - Si: the water in the pores of the glass it is dissolving is taken at
///   amorphous-silica saturation, a(SiO2(aq)) = K_SiO2(am)(T) (LLNL as
///   `weather.rs` does for opal). That is the most Si the water can hold short
///   of precipitating opal and so the largest Q: it is a bound, not a
///   measurement. Open-ocean Si (Turekian 6 mg/kg SiO2 = 1.0e-4 mol/kg) is
///   about 10 times lower at 280 K.
/// - Al(OH)4-: the water's gibbsite saturation, a = K_aluminate K_gibbsite / a_H+
///   (LLNL both), the same saturation `Fluid::at_gibbsite_saturation` holds the
///   free Al3+ at.
/// - Fe2+: the sea's own Fe if it holds any, else Turekian's open-ocean bound
///   (`TUREKIAN_FE_MG_KG`).
/// Na, K, Mg, Ca are the sea's moles per kg of its mass, with Davies activity
/// coefficients at the ionic strength 1/2 (Na + K + 4 Mg + 4 Ca + Cl + 4 S) of
/// the same vector (sulfur read as sulfate).
pub fn sea_glass_solutes(sea: &[i64; N_EL], ph: f64, t_k: f64) -> Option<GlassSolutes> {
    let kg = mass_kg(sea);
    if !(kg > 0.0 && kg.is_finite() && t_k > 0.0 && ph.is_finite()) {
        return None;
    }
    let per = |e: El| sea[e as usize] as f64 / kg;
    if !(per(El::Cl) > 0.0) {
        return None;
    }
    let i = 0.5 * (per(El::Na) + per(El::K) + 4.0 * per(El::Mg) + 4.0 * per(El::Ca) + per(El::Cl) + 4.0 * per(El::S));
    let a = dh_a(t_k);
    let act = |m: f64, z: f64| m * libm::exp10(log_gamma_davies(z, i, a));
    let fe = per(El::Fe).max(TUREKIAN_FE_MG_KG / 1000.0 / aw::FE);
    Some(GlassSolutes {
        a_sio2: libm::exp10(log_k_silica_am(t_k)),
        a_aloh4: libm::exp10(log_k_aluminate(t_k) + log_k_gibbsite(t_k) + ph),
        a_fe2: act(fe, 2.0),
        a_mg: act(per(El::Mg), 2.0),
        a_ca: act(per(El::Ca), 2.0),
        a_na: act(per(El::Na), 1.0),
        a_k: act(per(El::K), 1.0),
    })
}

/// log10 (Q/K) of the glass in `fluid`'s water with the solutes `s` at `t_k`
/// (rate.rs `basalt_glass_log_q_over_k`); `None` outside 0 to 300 C.
pub fn glass_log_q_over_k(t_k: f64, fluid: &Fluid, s: &GlassSolutes) -> Option<f64> {
    basalt_glass_log_q_over_k(t_k, fluid.ph, s)
}

/// The dissolution rate of the glass with the near-equilibrium factor, mol Si
/// per m2 per second: `dissolution_rate` times (1 - Q/K) given log10 (Q/K),
/// never below zero (a supersaturated water does not make the front advance).
/// `None` for the log is the far-from-equilibrium law, `dissolution_rate`.
pub fn dissolution_rate_at(t_k: f64, fluid: &Fluid, log_q_over_k: Option<f64>) -> f64 {
    match log_q_over_k {
        None => dissolution_rate(t_k, fluid),
        Some(l) => basalt_glass_rate_affinity(t_k, libm::exp10(-fluid.ph), fluid.a_al3, l).max(0.0),
    }
}

/// `front_m_per_s` with the near-equilibrium factor (`dissolution_rate_at`).
pub fn front_m_per_s_at(glass: &Glass, t_k: f64, fluid: &Fluid, log_q_over_k: Option<f64>) -> Option<f64> {
    let si = glass.el[El::Si as usize];
    if si <= 0 {
        return None;
    }
    let g_per_mol_si = glass_mass_g(glass) / si as f64;
    Some(dissolution_rate_at(t_k, fluid, log_q_over_k) * g_per_mol_si / (GLASS_DENSITY_G_CM3 * 1.0e6))
}

// ---------------------------------------------------------------------------
// The rind limit: palagonite grows as the slower of two speeds (OPT-IN)
// ---------------------------------------------------------------------------
//
// Moore 1966 (USGS Prof. Paper 550-D, read in full; source notes: lab-field-
// rates.md 3a): the palagonite rind on submarine basalt glass thickens as a
// diffusion process, S = sqrt(C T) (S in um, T in kiloyears), "C ranges from 480
// to 2,000 um^2/ky for Hawaiian submarine basalt glass", sea floor 1.5 to 6 C;
// a fresh-water rind (Mount Fuji's 864 AD flow in Lake Motosu, 17 C summer) has
// C = 81. The surface-reaction law (`front_m_per_s_at`) is a retreat speed that
// does not slow as the rind thickens; a rind that water and ions must cross
// cannot grow faster than diffusion lets it. The two limits in series: the
// front moves at the SLOWER of the surface speed v and the rind's diffusion
// speed dS/dt = C / (2 S).
//
// FOUND (test `surtsey_rind_limit_against_the_rate_band`): with C inside Moore's
// range the limit stays OFF by default, because it cannot reach Prause's band.
// After T years the rind is at most S = sqrt(C T), so its mean speed is at most
// sqrt(C / T): 0.10-0.20 um/yr at 50 yr and 0.20-0.41 um/yr at 12 yr, whatever
// the surface speed is, and Prause's lowest rate is 1.05 um/yr. Every Surtsey
// row, the ones in band now as well as the ones above it, lands below the band.
// The band's floor takes C of 13 um^2/yr (12 yr) to 55 um^2/yr (50 yr), 1.3e4
// to 5.5e4 um^2/ky: 7 to 28 times Moore's top. Moore's C is a sea-floor number
// (1.5 to 6 C) and no source read gives C's temperature dependence (Gin et al.
// 2020: the passivated glass has the same E_a as the linear rate, so passivation
// alone gives none), so a C raised for the hot rows would be a tuned number and
// none is used. `palagonitize_rind` is the opt-in: the caller states C and the
// rind already grown (the layer does not track a thickness).

/// Moore 1966's C for Hawaiian submarine basalt glass, um^2 per kiloyear
/// (480 to 2,000; sea floor 1.5 to 6 C): the bounds of every rind-limit run.
pub const MOORE_C_UM2_PER_KY: (f64, f64) = (480.0, 2000.0);

/// Moore 1966's C for the fresh-water rind (Lake Motosu, 17 C summer), um^2/ky.
pub const MOORE_C_FRESH_UM2_PER_KY: f64 = 81.0;

/// A rind-diffusion limit on the front: Moore's C and the rind thickness the
/// layer already carries (the layer does not track it, so the caller states it).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct RindLimit {
    /// Moore's C, um^2 per kiloyear (above zero).
    pub c_um2_per_ky: f64,
    /// Rind thickness at the start of the call, um (zero or more).
    pub s0_um: f64,
}

impl RindLimit {
    fn check(&self) -> Result<(), QuenchError> {
        if !(self.c_um2_per_ky > 0.0 && self.c_um2_per_ky.is_finite() && self.s0_um >= 0.0 && self.s0_um.is_finite()) {
            return Err(QuenchError::Input("rind limit needs C above zero and a rind thickness of zero or more, both finite"));
        }
        Ok(())
    }
}

/// The rind thickness (um) after `years` when the front moves at the slower of
/// the surface speed `v_um_yr` and the diffusion speed C / (2 S), from a rind
/// `s0_um` thick. While the surface speed is the slower the rind grows
/// linearly; from S* = C / (2 v) on it grows parabolically, S^2 = S*^2 + C (t -
/// t*), t* the time to reach S*. Continuous in thickness and in speed at S*.
/// A zero surface speed, a non-positive time or any non-finite input returns
/// `s0_um`.
pub fn rind_grown_um(v_um_yr: f64, c_um2_per_ky: f64, s0_um: f64, years: f64) -> f64 {
    let c = c_um2_per_ky / 1000.0; // um^2 per yr
    if !(v_um_yr > 0.0 && c > 0.0 && years > 0.0 && s0_um >= 0.0 && [v_um_yr, c, years, s0_um].iter().all(|x| x.is_finite())) {
        return s0_um;
    }
    let s_star = c / (2.0 * v_um_yr);
    if s0_um >= s_star {
        return libm::sqrt(s0_um * s0_um + c * years);
    }
    let t_star = (s_star - s0_um) / v_um_yr;
    if years <= t_star {
        s0_um + v_um_yr * years
    } else {
        libm::sqrt(s_star * s_star + c * (years - t_star))
    }
}

/// The mean front speed over `years` with the rind limit, um/yr: the rind grown
/// over the time. Never above `v_um_yr`.
pub fn rind_limited_speed_um_yr(v_um_yr: f64, limit: &RindLimit, years: f64) -> f64 {
    if !(years > 0.0 && years.is_finite()) {
        return v_um_yr;
    }
    (rind_grown_um(v_um_yr, limit.c_um2_per_ky, limit.s0_um, years) - limit.s0_um) / years
}

// ---------------------------------------------------------------------------
// A measured borehole water: in-situ pH, free Al3+ and the glass's Q
// ---------------------------------------------------------------------------
//
// The glass law needs the water's pH and free Al3+ at the temperature of the
// glass, and Q needs its solutes. A borehole sample (Surtsey: Kleine et al.
// 2020 Table 1) gives total concentrations and a pH measured in the lab at 21
// C, not at the borehole's 44 to 138 C. `BoreWater` turns it into the glass's
// fluid:
// - in-situ pH: the water's alkalinity is the invariant. It is computed at the
//   lab pH and lab temperature from the weak acids the analysis measures
//   (carbonic acid from the DIC, boric acid, silicic acid, and the Al
//   hydroxides from the total Al, with OH- and H+), then the pH at the
//   borehole's temperature is the one that gives the same alkalinity with the
//   same totals (a closed water: nothing degasses, precipitates or exchanges
//   on the way up or in the lab). Constants: `weather.rs`'s WATEQ4F pK1, pK2
//   and Kw (0-250 C) and its Davies activity coefficients at the water's own
//   ionic strength; the LLNL log K(T) of B(OH)3, H4SiO4 and the Al hydroxides
//   (`phreeqc3_master_llnl.dat`, the file `weather.rs` and this module read).
//   The same bisection `weather.rs` uses for its carbonate, on the pH.
// - free Al3+: the measured total Al is split over Al3+, AlOH++, Al(OH)2+,
//   Al(OH)3 and Al(OH)4- by the four LLNL hydrolysis constants at the water's
//   T and pH (the conditions of Gislason & Oelkers' Fig. 1: "free of aluminum
//   complexing aqueous species other than OH"). Not gibbsite saturation: the
//   sample's own Al, and its gibbsite saturation index is a result.
// - Q: the measured Si as H4SiO4 (the H3SiO4- share taken out), Fe as Fe2+,
//   Mg, Ca, Na, K as free ions with Davies coefficients, Al(OH)4- from the
//   same split.
// Not in the speciation (judgment, flagged): ion pairs (MgSO4, CaSO4, NaSO4-,
// Mg/Ca/NaHCO3, Al-F, Al-SO4), oxidation state (Fe is all Fe2+), and the
// pH-scale difference between the lab electrode and the Davies activity scale.

/// LLNL `-analytic` A1..A5 of B(OH)3 = BO2- + H+ + H2O (lines 1982-1987 of
/// `phreeqc3_master_llnl.dat`: log_k -9.2449, -delta_H 16.3302 kJ/mol).
const LLNL_BO2: [f64; 5] = [-1.05e2, -3.3447e-2, 1.4706e3, 4.0724e1, 2.2978e1];
/// SiO2 + H2O = HSiO3- + H+, i.e. H4SiO4 = H3SiO4- + H+ (lines 4631-4637,
/// log_k -9.9525), the numbers of `weather.rs`'s `LLNL_HSIO3`.
const LLNL_HSIO3: [f64; 5] = [6.4211e1, -2.4872e-2, -1.2707e4, -1.4681e1, 1.0853e6];
/// Al+3 + n H2O = Al(OH)n + n H+ for n = 1 to 4 (AlOH++, Al(OH)2+, HAlO2 =
/// Al(OH)3 less a water, AlO2- = Al(OH)4- less two), the numbers of
/// `weather.rs`'s `LLNL_ALOH`, `LLNL_AL_OH2`, `LLNL_HALO2`, `LLNL_ALO2` (lines
/// 1796, 1712, 4435, 1788 of the file: log_k -4.9571, -10.5945, -16.4329,
/// -22.8833). The water has unit activity, as everywhere in the model.
const LLNL_AL_HYDROLYSIS: [[f64; 5]; 4] = [
    [-2.6224e-1, 8.8816e-3, -1.8686e3, -4.3195e-1, -2.9158e1],
    [4.4036e1, 2.0168e-2, -5.5455e3, -1.6987e1, -8.6545e1],
    [4.2012e1, 1.998e-2, -7.7847e3, -1.547e1, -1.2149e2],
    [1.0803e1, -3.4379e-3, -9.7391e3, 0.0, 0.0],
];
/// Charge of each Al hydroxide (its Davies coefficient goes as the square).
const AL_HYDROLYSIS_Z: [f64; 4] = [2.0, 1.0, 0.0, 1.0];

/// log10 K(T) of an LLNL `-analytic` A1..A5 expression.
fn llnl_log_k(t_k: f64, a: &[f64; 5]) -> f64 {
    a[0] + a[1] * t_k + a[2] / t_k + a[3] * libm::log10(t_k) + a[4] / (t_k * t_k)
}

/// log10 K of the n-th Al hydrolysis, Al+3 + n H2O = Al(OH)n + n H+ (n = 1..4).
pub fn log_k_al_hydrolysis(n: usize, t_k: f64) -> f64 {
    llnl_log_k(t_k, &LLNL_AL_HYDROLYSIS[n - 1])
}

/// log10 K of B(OH)3 = B(OH)4- (as BO2-) + H+, LLNL (-9.24 at 25 C).
pub fn log_k_boric(t_k: f64) -> f64 {
    llnl_log_k(t_k, &LLNL_BO2)
}

/// log10 K of H4SiO4 = H3SiO4- + H+, LLNL (-9.95 at 25 C).
pub fn log_k_silicic(t_k: f64) -> f64 {
    llnl_log_k(t_k, &LLNL_HSIO3)
}

/// A water as analysed in a borehole, totals in mol/kg of water.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct BoreWater {
    /// Temperature of the water in the ground, K.
    pub t_k: f64,
    /// The pH measured in the lab (activity scale assumed) and its temperature, K.
    pub ph_lab: f64,
    pub t_lab_k: f64,
    pub si: f64,
    pub b: f64,
    pub na: f64,
    pub k: f64,
    pub ca: f64,
    pub mg: f64,
    pub fe: f64,
    pub al: f64,
    pub cl: f64,
    pub so4: f64,
    /// Dissolved inorganic carbon, H2CO3* + HCO3- + CO3--.
    pub dic: f64,
}

/// The water at one pH and temperature, speciated.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Speciation {
    pub ph: f64,
    pub t_k: f64,
    pub ionic_strength: f64,
    /// Alkalinity, eq/kg: HCO3- + 2 CO3-- + B(OH)4- + H3SiO4- + OH- - H+ +
    /// sum_n n [Al(OH)n] (reference Al3+, H4SiO4, B(OH)3, H2CO3*).
    pub alk: f64,
    /// Activity of free Al3+.
    pub a_al3: f64,
    /// Molality of Al3+ and the four hydroxides, n = 1..4, mol/kg.
    pub m_al: [f64; 5],
    /// The glass reaction's solutes as activities at this pH and temperature.
    pub solutes: GlassSolutes,
}

impl BoreWater {
    /// Ionic strength of the measured totals, mol/kg (Na, K, 4 x Ca, Mg, Fe,
    /// Cl, 4 x SO4; the weak acids are 1e-3 of it).
    pub fn ionic_strength(&self) -> f64 {
        0.5 * (self.na + self.k + 4.0 * (self.ca + self.mg + self.fe) + self.cl + 4.0 * self.so4)
    }

    fn check(&self) -> bool {
        let v = [self.t_k, self.ph_lab, self.t_lab_k, self.si, self.b, self.na, self.k, self.ca, self.mg, self.fe, self.al, self.cl, self.so4, self.dic];
        v.iter().all(|x| x.is_finite())
            && self.t_k > 0.0
            && self.t_lab_k > 0.0
            && [self.si, self.b, self.na, self.k, self.ca, self.mg, self.fe, self.al, self.cl, self.so4, self.dic].iter().all(|&x| x >= 0.0)
            && self.al > 0.0
    }

    /// The water at activity pH `ph` and temperature `t_k` (the totals fixed).
    /// `None` if the analysis is not usable (non-finite, negative, no Al).
    pub fn speciate(&self, ph: f64, t_k: f64) -> Option<Speciation> {
        if !(self.check() && ph.is_finite() && t_k > 0.0) {
            return None;
        }
        let i = self.ionic_strength();
        let a_dh = dh_a(t_k);
        let g = |z: f64| libm::exp10(log_gamma_davies(z, i, a_dh));
        let (g1, g2, g3, g0) = (g(1.0), g(2.0), g(3.0), libm::exp10(log_gamma_neutral(i)));
        let a_h = libm::exp10(-ph);
        // Carbonate: a(H2CO3*) from the DIC, then the two ions by pK1, pK2.
        let (k1, k2) = (libm::exp10(-pk1(t_k)), libm::exp10(-pk2(t_k)));
        let a_co2 = self.dic / (1.0 / g0 + k1 / (a_h * g1) + k1 * k2 / (a_h * a_h * g2));
        let hco3 = k1 * a_co2 / (a_h * g1);
        let co3 = k1 * k2 * a_co2 / (a_h * a_h * g2);
        // The weak acids that stay: m(base) / m(acid) = K g(acid) / (a_H g(base)).
        let borate = self.b * (1.0 / (1.0 + a_h * g1 / (libm::exp10(log_k_boric(t_k)) * g0)));
        let silicate_ratio = libm::exp10(log_k_silicic(t_k)) * g0 / (a_h * g1);
        let h4sio4 = self.si / (1.0 + silicate_ratio);
        let h3sio4 = self.si - h4sio4;
        // Al: total = Al3+ + sum of the four hydroxides, each a_n = K_n a_Al3 / a_H^n.
        let mut k_n = [0.0; 4];
        let mut denom = 1.0 / g3;
        for n in 1..=4 {
            let gn = if AL_HYDROLYSIS_Z[n - 1] == 0.0 { g0 } else { g(AL_HYDROLYSIS_Z[n - 1]) };
            k_n[n - 1] = libm::exp10(log_k_al_hydrolysis(n, t_k)) / (libm::pow(a_h, n as f64) * gn);
            denom += k_n[n - 1];
        }
        let a_al3 = self.al / denom;
        let mut m_al = [0.0; 5];
        m_al[0] = a_al3 / g3;
        for n in 1..=4 {
            m_al[n] = k_n[n - 1] * a_al3;
        }
        let al_alk: f64 = (1..=4).map(|n| n as f64 * m_al[n]).sum();
        let oh = libm::exp10(log_kw(t_k)) / (a_h * g1);
        let alk = hco3 + 2.0 * co3 + borate + h3sio4 + al_alk + oh - a_h / g1;
        // Al(OH)4- as the glass reaction writes it: its activity, g1 x its molality.
        let a_aloh4 = g1 * m_al[4];
        let solutes = GlassSolutes {
            a_sio2: g0 * h4sio4,
            a_aloh4,
            a_fe2: g2 * self.fe,
            a_mg: g2 * self.mg,
            a_ca: g2 * self.ca,
            a_na: g1 * self.na,
            a_k: g1 * self.k,
        };
        Some(Speciation { ph, t_k, ionic_strength: i, alk, a_al3, m_al, solutes })
    }

    /// The pH in the ground: the pH at `t_k` whose alkalinity is the lab's
    /// (bisection; the alkalinity rises with pH). `None` if the analysis is
    /// unusable or no pH between 0 and 14 gives the lab's alkalinity.
    pub fn in_situ_ph(&self) -> Option<f64> {
        let target = self.speciate(self.ph_lab, self.t_lab_k)?.alk;
        let (mut lo, mut hi) = (0.0f64, 14.0f64);
        let f = |ph: f64| self.speciate(ph, self.t_k).map(|s| s.alk - target);
        if !(f(lo)? <= 0.0 && f(hi)? >= 0.0) {
            return None;
        }
        for _ in 0..80 {
            let mid = 0.5 * (lo + hi);
            if f(mid)? < 0.0 {
                lo = mid;
            } else {
                hi = mid;
            }
        }
        Some(0.5 * (lo + hi))
    }

    /// The glass's fluid at the in-situ pH: the pH and the free Al3+ the
    /// measured Al leaves, with the speciation (for Q and the report).
    pub fn glass_fluid(&self, ph: f64) -> Option<(Fluid, Speciation)> {
        let s = self.speciate(ph, self.t_k)?;
        let fluid = Fluid { ph, a_al3: s.a_al3 };
        fluid.check().ok()?;
        Some((fluid, s))
    }
}

/// Grain diameter of a layer in metres (log2 um, as `weather::grain_m`).
fn grain_m(layer: &Layer) -> f64 {
    libm::exp2(layer.grain_log2_um as f64) * 1.0e-6
}

// ---------------------------------------------------------------------------
// Pore precipitation
// ---------------------------------------------------------------------------
//
// What the glass loses does not all go to the sea. In a real hyaloclastite pile
// the "mobile elements released form clays, zeolites, carbonates"
// (palagonite.md C, Prause et al. 2020), in the pore space of the very unit
// that released them: Surtsey's cores hold analcime, phillipsite, tobermorite,
// clay and calcite as the pore fillings of the palagonitised tuff (Prause et
// al. 2022, which reproduces them with a kinetic reaction path in which "the
// formation of simple oxides, hydroxides, Mg-Fe(III)-clays, montmorillonite"
// comes first and "alkalinization of the fluid at low water-rock ratios ...
// leading to the formation of zeolite minerals" last). So the solutes a
// palagonitisation call releases are first brought to equilibrium with the
// unit's pore water and precipitate whatever that water is over the saturation
// of, in whole moles of the unit's own, up to the pore space the unit has;
// only the rest, the water's dissolved remainder, goes out to the sea.
//
// The reactor. The water is `Pores::water_kg` of the sea's own composition (the
// pore water of the unit and what passes through it during the call: the
// exchange rule is the caller's), plus the elements the call released.
// Dissolved: Si, Al, Mg, Ca, Na and carbon (K and the spectators Cl and S set
// the ionic strength and nothing else: no K sink, as `weather.rs` has none).
// Five phases can come out, each held at its own saturation:
//  * opal: LLNL SiO2(am), `log_k_silica_am` (the constant `sea_glass_solutes`
//    puts the water's silica at);
//  * the Fe-free smectite `Phase::MontmorCa`, LLNL Montmor-Ca (`weather.rs`'s
//    sink constant, exported as `weather::log_k_montmor_ca`);
//  * the sodium zeolite `Phase::Analcime`, LLNL analcime (`weather.rs`'s
//    `weather::log_k_analcime`), the zeolite palagonite.md C means;
//  * calcite, the stoichiometric K*sp of Mucci 1983 (`sea::ksp_calcite`) with
//    the seawater first and second constants (`sea::constants`), so its
//    saturation is the one the sea's own `omega_calcite` reads;
//  * gibbsite, the Al the clays and the zeolite do not take (the "simple
//    hydroxides" of Prause 2022's first stage), at the LLNL constant
//    `log_k_gibbsite` and `log_k_aluminate`.
// Al is dissolved as Al(OH)4- (LLNL's AlO2-, `log_k_aluminate`): at the water's
// pH (7 and over) it is 90 % or more of the dissolved Al at 280 K, and the
// clay's and zeolite's Al+++ is read from it by that constant. The pH is the
// caller's (`Fluid::ph`): it is held fixed (the sea's), so the pore water's own
// alkalinisation, which the Surtsey leachates do not show (pH 6.95 to 7.6,
// palagonite.md Table 3) and Prause 2022's path model finds at low water-rock
// ratios only, is not modelled. Activity coefficients: Davies at the sea's
// ionic strength (as `sea_glass_solutes`), neutral silica 0.1 I; no sulfate or
// chloride complexes (`weather.rs` leaves them out too).
//
// The solve. Every mass action is a log-linear function of the dissolved
// moles, so the equilibrium is the minimum of the convex function
// G = sum_k xi_k g_k + sum_i n_i (ln a_i - 1) over extents xi_k >= 0 and
// dissolved moles n_i = N_i - sum_k nu_ik xi_k > 0, whose gradient is -ln Omega_k
// (so at the minimum Omega is 1 for a phase that is there and at most 1 for
// one that is not). An active-set Newton step solves it (about ten steps; the
// Hessian is sum_i nu_ik nu_il / n_i). Why not `weather.rs`'s one-phase-at-a-
// time sweeps: with opal and gibbsite each holding the silica and the Al the
// clay needs, a sweep moves almost nothing (a test sweeps 4000 times and leaves
// the clay at ln Omega 15, Omega 4e6, where this solve has it at 1).
// The extents are in LLNL units (a formula unit of `MontmorCa` is 200 of them,
// of `Analcime` 25); the whole moles of formula units are the floors, and the
// elements they hold are taken from the dissolved pool and, past what the call
// released, from the sea (`PoreResult::used`), so the book is exact.
//
// The pore space. The phases fill the free pore volume the caller gives
// (`Pores::free_m3`); if they would not fit they are all cut back in
// proportion (`PoreResult::pore_limited`), the unprecipitated part leaving
// with the water. Molar volumes are `phase.rs`'s, and for the three phases it
// has none for (opal, Montmor-Ca, analcime) the mass over 2.6 g/cm3 as
// `island.rs` weighs them.

/// The phases the pore water can precipitate, in the order of
/// `PoreResult::moles`.
pub const PORE_PHASES: [Phase; 5] = [Phase::Opal, Phase::MontmorCa, Phase::Analcime, Phase::Calcite, Phase::Gibbsite];
const N_PORE: usize = 5;

/// Dissolved species the reactor tracks: Si, Al, Mg, Ca, Na, carbon.
const N_SP: usize = 6;
const SP_EL: [El; N_SP] = [El::Si, El::Al, El::Mg, El::Ca, El::Na, El::C];
const SP_SI: usize = 0;
const SP_AL: usize = 1;
const SP_MG: usize = 2;
const SP_CA: usize = 3;
const SP_NA: usize = 4;

/// Moles of each dissolved species a phase's LLNL unit takes.
const PORE_NU: [[f64; N_SP]; N_PORE] = [
    [1.0, 0.0, 0.0, 0.0, 0.0, 0.0],
    [4.0, 1.67, 0.33, 0.165, 0.0, 0.0],
    [2.04, 0.96, 0.0, 0.0, 0.96, 0.0],
    [0.0, 0.0, 0.0, 1.0, 0.0, 1.0],
    [0.0, 1.0, 0.0, 0.0, 0.0, 0.0],
];

/// LLNL units per formula unit of each phase (`phase.rs`: MontmorCa is 200 of
/// Ca.165 Mg.33 Al1.67 Si4 O10(OH)2, Analcime 25 of Na.96 Al.96 Si2.04 O6:H2O).
const PORE_UNITS: [f64; N_PORE] = [1.0, 200.0, 25.0, 1.0, 1.0];

/// Density of a phase with no molar volume, g/cm3: `island.rs`'s weighing of
/// opal, smectite and the like.
const UNVOLUMED_G_CM3: f64 = 2.6;

/// Volume of `mol` formula units of a phase, cm3.
fn phase_cm3(p: Phase, mol: f64) -> f64 {
    mol * molar_volume(p).unwrap_or_else(|| molar_mass(p) / UNVOLUMED_G_CM3)
}

/// The volume the pore-filling phases already hold in a layer, m3.
pub fn pore_filled_m3(layer: &Layer) -> f64 {
    PORE_PHASES.iter().map(|&p| phase_cm3(p, layer.mol_of(p) as f64)).sum::<f64>() * 1.0e-6
}

/// The pore space of a unit and the water that passes through it during a
/// call, which the caller works out (island.rs `pores_of`).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Pores {
    /// Pore volume still free for precipitates, m3.
    pub free_m3: f64,
    /// Seawater in contact with the released solutes during the call: the
    /// unit's pore water plus what flows through it, kg. At most a quarter of
    /// the sea's mass is used.
    pub water_kg: f64,
}

/// What the pore water precipitated.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct PoreResult {
    /// Whole moles (formula units) of each of `PORE_PHASES` laid in the unit.
    pub moles: [i64; N_PORE],
    /// The element moles those phases hold (their oxygen and hydrogen
    /// included), which came out of what the call released and, past that, out
    /// of the sea.
    pub used: [i64; N_EL],
    /// The equilibrium solve met its tolerance.
    pub converged: bool,
    /// The pore space was too small for the equilibrium's precipitates and they
    /// were cut back in proportion.
    pub pore_limited: bool,
}

impl Default for PoreResult {
    /// (Not derived: std gives `Default` only to arrays of up to thirty-two.)
    fn default() -> Self {
        PoreResult { moles: [0; N_PORE], used: [0; N_EL], converged: false, pore_limited: false }
    }
}

/// One small dense solve, Gaussian elimination with partial pivoting, of the
/// leading `m` x `m` block; false if singular.
fn solve_small(a: &mut [[f64; N_PORE]; N_PORE], b: &mut [f64; N_PORE], m: usize) -> bool {
    for i in 0..m {
        let mut p = i;
        for r in i + 1..m {
            if a[r][i].abs() > a[p][i].abs() {
                p = r;
            }
        }
        if !(a[p][i].abs() > 1.0e-300) {
            return false;
        }
        a.swap(i, p);
        b.swap(i, p);
        for r in i + 1..m {
            let f = a[r][i] / a[i][i];
            for c in i..m {
                a[r][c] -= f * a[i][c];
            }
            b[r] -= f * b[i];
        }
    }
    for i in (0..m).rev() {
        let mut x = b[i];
        for c in i + 1..m {
            x -= a[i][c] * b[c];
        }
        b[i] = x / a[i][i];
    }
    true
}

/// The reactor's mass actions: dissolved totals before any precipitate, the
/// water, ln of the activity coefficients, and each phase's ln constant.
struct PoreEq {
    w: f64,
    n0: [f64; N_SP],
    lng: [f64; N_SP],
    c: [f64; N_PORE],
    on: [bool; N_PORE],
}

impl PoreEq {
    fn dissolved(&self, xi: &[f64; N_PORE]) -> [f64; N_SP] {
        let mut n = self.n0;
        for k in 0..N_PORE {
            for i in 0..N_SP {
                n[i] -= PORE_NU[k][i] * xi[k];
            }
        }
        n
    }

    fn ln_omega(&self, n: &[f64; N_SP]) -> [f64; N_PORE] {
        let mut la = [0.0; N_SP];
        for i in 0..N_SP {
            la[i] = libm::log(n[i].max(1.0e-300) / self.w) + self.lng[i];
        }
        let mut out = [f64::NEG_INFINITY; N_PORE];
        for k in 0..N_PORE {
            if self.on[k] {
                out[k] = self.c[k] + (0..N_SP).map(|i| PORE_NU[k][i] * la[i]).sum::<f64>();
            }
        }
        out
    }

    /// The function the equilibrium minimises, up to a constant. `None` if a
    /// dissolved amount would be below zero.
    fn gibbs(&self, xi: &[f64; N_PORE]) -> Option<f64> {
        let n = self.dissolved(xi);
        let mut g = 0.0;
        for k in 0..N_PORE {
            if self.on[k] {
                g -= self.c[k] * xi[k];
            }
        }
        for i in 0..N_SP {
            if n[i] < 0.0 {
                return None;
            }
            if n[i] > 0.0 {
                g += n[i] * (libm::log(n[i] / self.w) + self.lng[i] - 1.0);
            }
        }
        Some(g)
    }

    /// The equilibrium extents (LLNL units) and whether the tolerance was met.
    fn solve(&self) -> ([f64; N_PORE], bool) {
        const TOL: f64 = 1.0e-6;
        let mut xi = [0.0f64; N_PORE];
        for _ in 0..300 {
            let n = self.dissolved(&xi);
            let lo = self.ln_omega(&n);
            let done = (0..N_PORE).all(|k| !self.on[k] || if xi[k] > 0.0 { lo[k].abs() <= TOL } else { lo[k] <= TOL });
            if done {
                return (xi, true);
            }
            // The phases that are there or want to come, less any the Newton
            // direction would take below nothing.
            let mut act: Vec<usize> = (0..N_PORE).filter(|&k| self.on[k] && (xi[k] > 0.0 || lo[k] > TOL)).collect();
            let mut d = [0.0f64; N_PORE];
            let dir = loop {
                let m = act.len();
                if m == 0 {
                    break false;
                }
                let mut h = [[0.0f64; N_PORE]; N_PORE];
                let mut b = [0.0f64; N_PORE];
                for a in 0..m {
                    for c in 0..m {
                        h[a][c] = (0..N_SP).map(|i| PORE_NU[act[a]][i] * PORE_NU[act[c]][i] / n[i].max(1.0e-300)).sum();
                    }
                    b[a] = lo[act[a]];
                }
                if !solve_small(&mut h, &mut b, m) {
                    act.pop();
                    continue;
                }
                let before = act.len();
                let keep: Vec<usize> = (0..m).filter(|&a| !(xi[act[a]] == 0.0 && b[a] < 0.0)).collect();
                if keep.len() < before {
                    act = keep.into_iter().map(|a| act[a]).collect();
                    continue;
                }
                d = [0.0; N_PORE];
                for a in 0..m {
                    d[act[a]] = b[a];
                }
                break true;
            };
            if !dir {
                return (xi, false);
            }
            // A step that moves no dissolved amount by more than 1e-12 of its
            // total is the end: a water that holds a billionth of the Al in the
            // rock cannot say its saturation better than the rounding of the
            // totals allows (ln Omega is good to about 1e-4 there).
            if (0..N_SP).all(|i| (0..N_PORE).map(|k| PORE_NU[k][i] * d[k]).sum::<f64>().abs() <= 1.0e-12 * self.n0[i]) {
                return (xi, true);
            }
            // The longest step that keeps every extent and every dissolved
            // amount above zero (to 99 % of the way for the dissolved ones).
            let mut t = 1.0f64;
            let mut block: Option<usize> = None;
            for k in 0..N_PORE {
                if d[k] < 0.0 && -xi[k] / d[k] < t {
                    t = -xi[k] / d[k];
                    block = Some(k);
                }
            }
            for i in 0..N_SP {
                let dn: f64 = -(0..N_PORE).map(|k| PORE_NU[k][i] * d[k]).sum::<f64>();
                if dn < 0.0 && 0.99 * n[i] / -dn < t {
                    t = 0.99 * n[i] / -dn;
                    block = None;
                }
            }
            let t_block = t;
            let g0 = self.gibbs(&xi).unwrap_or(f64::INFINITY);
            // Near the minimum the decrease is below what G can show (its
            // terms are as large as the moles): the step is then taken whole.
            let predicted: f64 = 0.5 * (0..N_PORE).map(|k| d[k] * lo[k]).sum::<f64>();
            let tiny = predicted <= 1.0e-11 * (1.0 + g0.abs());
            let mut next;
            loop {
                next = xi;
                for k in 0..N_PORE {
                    next[k] = (xi[k] + t * d[k]).max(0.0);
                }
                // An extent that reached nothing at the full step is nothing
                // (not a rounding crumb the next direction would fight).
                if let Some(b) = block {
                    if t == t_block {
                        next[b] = 0.0;
                    }
                }
                match self.gibbs(&next) {
                    Some(_) if tiny => break,
                    Some(g) if g <= g0 + 1.0e-14 * g0.abs() => break,
                    _ if t < 1.0e-12 => return (xi, false),
                    _ => t *= 0.5,
                }
            }
            xi = next;
        }
        (xi, false)
    }
}

/// Bring the solutes `leach` (the element moles a palagonitisation released)
/// to equilibrium with `pores.water_kg` of the sea's own water at `t_k` and
/// activity pH `ph`, and precipitate what is saturated, in whole moles of
/// formula units, within `pores.free_m3` (see the section above). Nothing is
/// moved here: the caller takes `PoreResult::used` out of the released solutes
/// and the sea and puts `moles` into the unit. A sea that cannot be read (no
/// mass or chlorine), no water, no pore space or nothing released give no
/// precipitate.
pub fn pore_equilibrium(leach: &[i64; N_EL], sea: &[i64; N_EL], t_k: f64, ph: f64, pores: &Pores) -> PoreResult {
    let none = PoreResult { converged: true, ..Default::default() };
    let Some(eq) = pore_reactor(leach, sea, t_k, ph, pores.water_kg) else { return none };
    if !(pores.free_m3 > 0.0) {
        return none;
    }
    let (mut xi, converged) = eq.solve();
    // The pore space: all the precipitates are cut back together if they do
    // not fit.
    let cm3 = |xi: &[f64; N_PORE]| -> f64 { (0..N_PORE).map(|k| phase_cm3(PORE_PHASES[k], xi[k] / PORE_UNITS[k])).sum() };
    let (have, room) = (cm3(&xi), pores.free_m3 * 1.0e6);
    let pore_limited = have > room;
    if pore_limited {
        let f = room / have;
        for x in xi.iter_mut() {
            *x *= f;
        }
    }
    let mut out = PoreResult { converged, pore_limited, ..Default::default() };
    for k in 0..N_PORE {
        let m = libm::floor(xi[k] / PORE_UNITS[k]).max(0.0);
        out.moles[k] = m as i64;
        for &(e, cnt) in formula(PORE_PHASES[k]) {
            out.used[e as usize] += (m * cnt as f64) as i64;
        }
    }
    out
}

/// The reactor's mass actions for the released solutes `leach`, `water_kg` of
/// the sea (at most a quarter of its mass), `t_k` and `ph`; `None` for a sea
/// that cannot be read, no water, nothing released or a bad input.
fn pore_reactor(leach: &[i64; N_EL], sea: &[i64; N_EL], t_k: f64, ph: f64, water_kg: f64) -> Option<PoreEq> {
    let rs = read_sea(sea).ok()?;
    let kg = rs.kg;
    if !(t_k > 0.0 && t_k.is_finite() && ph.is_finite() && water_kg > 0.0 && water_kg.is_finite()) {
        return None;
    }
    if !leach.iter().any(|&x| x > 0) {
        return None;
    }
    let per = |e: El| sea[e as usize] as f64 / kg;
    let w = water_kg.min(0.25 * kg);
    let mut n0 = [0.0f64; N_SP];
    for i in 0..N_SP {
        n0[i] = w * per(SP_EL[i]) + leach[SP_EL[i] as usize].max(0) as f64;
    }
    let ion = 0.5 * (per(El::Na) + per(El::K) + 4.0 * per(El::Mg) + 4.0 * per(El::Ca) + per(El::Cl) + 4.0 * per(El::S));
    let a = dh_a(t_k);
    let lgd = |z: f64| libm::log(10.0) * log_gamma_davies(z, ion, a);
    let mut lng = [0.0f64; N_SP];
    lng[SP_SI] = libm::log(10.0) * 0.1 * ion;
    lng[SP_AL] = lgd(1.0);
    lng[SP_MG] = lgd(2.0);
    lng[SP_CA] = lgd(2.0);
    lng[SP_NA] = lgd(1.0);
    // The constants (log10), each the part of log10 Omega that does not depend
    // on the dissolved moles (the pH, the Al+++ read from Al(OH)4-:
    // a_Al+++ = a_AlO2- a_H+^4 / K_aluminate).
    let lk_alo = log_k_aluminate(t_k);
    let lk_gib = log_k_gibbsite(t_k);
    let al3 = |al: f64| -al * (4.0 * ph + lk_alo);
    let cs = sea::constants(t_k, rs.s);
    let h = libm::exp10(-ph);
    let alpha2 = cs.k1 * cs.k2 / (h * h + cs.k1 * h + cs.k1 * cs.k2);
    let c10 = [
        -log_k_silica_am(t_k),
        6.0 * ph + al3(1.67) - log_k_montmor_ca(t_k),
        3.84 * ph + al3(0.96) - log_k_analcime(t_k),
        libm::log10(alpha2) - libm::log10(sea::ksp_calcite(t_k, rs.s)) - lng[SP_CA] / libm::log(10.0),
        -ph - lk_alo - lk_gib,
    ];
    let mut c = [0.0f64; N_PORE];
    let mut on = [false; N_PORE];
    for k in 0..N_PORE {
        c[k] = libm::log(10.0) * c10[k];
        // A phase needs every species it takes.
        on[k] = (0..N_SP).all(|i| PORE_NU[k][i] == 0.0 || n0[i] > 0.0);
    }
    Some(PoreEq { w, n0, lng, c, on })
}

// ---------------------------------------------------------------------------
// The altered material and the exchange
// ---------------------------------------------------------------------------

/// How the layer's glass divides: `gel` is the part that has become gel
/// palagonite (type I) and `mature` the part matured past it (type III), both
/// element moles held INSIDE `layer.glass`. The fresh sideromelane is
/// `layer.glass - gel - mature`. Nothing here is extra mass: `Book::of` sees
/// the layer alone.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct Rind {
    pub gel: Glass,
    pub mature: Glass,
}

impl Rind {
    /// The fresh sideromelane of `layer`: its glass less the gel and the
    /// matured part. Errors if they claim more than the glass holds.
    pub fn fresh(&self, layer: &Layer) -> Result<Glass, QuenchError> {
        let g = layer.glass.unwrap_or_default();
        combine(&g, 1, &self.gel, -1, &self.mature, -1, &[0; N_EL])
            .map_err(|_| QuenchError::Inconsistent("gel and matured glass exceed the layer's glass"))
    }
}

/// The wt% analysis of a glass (H counted as H2O), as a layer holding only it
/// would report: `Layer::oxides`.
pub fn glass_oxides(g: &Glass) -> Oxides {
    let mut l = Layer::new(Origin::Quenched, 0);
    l.glass = Some(*g);
    l.oxides()
}

/// What one call did.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Exchange {
    /// The fraction of the source glass (fresh glass for `palagonitize`, gel
    /// for `mature`) this call converted.
    pub fraction: f64,
    /// The glass converted, before the exchange.
    pub converted: Glass,
    /// Net element moles the layer's glass took from the sea (negative: gave
    /// to it). The sea moved by exactly the opposite, less what the pore water
    /// kept (`pore.used`: the sea gave that to the layer's new phases too).
    pub from_sea: [i64; N_EL],
    /// Cation moles the table asked of the sea that it did not have, so the
    /// gel took none of them.
    pub short: [i64; N_EL],
    /// What the pore water of the unit precipitated out of the released
    /// solutes (all zero without `Pores`).
    pub pore: PoreResult,
}

/// Why a call refused. Nothing is changed when it does.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum QuenchError {
    /// The layer has no glass.
    NoGlass,
    /// The fresh glass has no silicon to set the dissolution rate by.
    NoSilicon,
    /// A temperature, time, fraction or fluid out of range; the string says
    /// which.
    Input(&'static str),
    /// The sea lacks the hydrogen or oxygen the exchange needs.
    ShortSea(El),
    /// The layer, the rind and the table disagree; the string says how.
    Inconsistent(&'static str),
    /// A mole count would leave an `i64`.
    Overflow,
    Layer(LayerError),
}

impl std::fmt::Display for QuenchError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match *self {
            QuenchError::NoGlass => write!(f, "the layer has no glass"),
            QuenchError::NoSilicon => write!(f, "the fresh glass has no silicon"),
            QuenchError::Input(s) => write!(f, "{s}"),
            QuenchError::ShortSea(e) => write!(f, "the sea lacks the {e:?} the exchange needs"),
            QuenchError::Inconsistent(s) => write!(f, "{s}"),
            QuenchError::Overflow => write!(f, "integer overflow in the exchange"),
            QuenchError::Layer(e) => write!(f, "invalid layer: {e}"),
        }
    }
}

impl std::error::Error for QuenchError {}

impl From<LayerError> for QuenchError {
    fn from(e: LayerError) -> Self {
        QuenchError::Layer(e)
    }
}

fn narrow(x: i128) -> Result<i64, QuenchError> {
    i64::try_from(x).map_err(|_| QuenchError::Overflow)
}

/// `a + sb b + sc c + d`, element by element and in ferric iron (d has none),
/// as a legal glass. Errors on a negative mole count, a ferric excess or an
/// overflow.
fn combine(
    a: &Glass,
    sa: i64,
    b: &Glass,
    sb: i64,
    c: &Glass,
    sc: i64,
    d: &[i128; N_EL],
) -> Result<Glass, QuenchError> {
    let mut out = Glass::default();
    for i in 0..N_EL {
        let x = sa as i128 * a.el[i] as i128 + sb as i128 * b.el[i] as i128 + sc as i128 * c.el[i] as i128 + d[i];
        out.el[i] = narrow(x)?;
    }
    let f = sa as i128 * a.fe3 as i128 + sb as i128 * b.fe3 as i128 + sc as i128 * c.fe3 as i128;
    out.fe3 = narrow(f)?;
    out.check()?;
    Ok(out)
}

/// The whole moles of `fraction` of a glass: each element rounded, never more
/// than the glass holds.
fn take_fraction(g: &Glass, fraction: f64) -> Glass {
    let part = |n: i64| -> i64 {
        if fraction >= 1.0 {
            n
        } else {
            (libm::round(n as f64 * fraction) as i64).clamp(0, n)
        }
    };
    let mut out = Glass::default();
    for i in 0..N_EL {
        out.el[i] = part(g.el[i]);
    }
    out.fe3 = part(g.fe3).min(out.el[El::Fe as usize]);
    out
}

/// What the exchange moves for a converted glass `conv`: the net element moles
/// the glass takes (the table's oxides with their oxygen, the water) and the
/// cation moles the sea could not give.
fn plan(
    conv: &Glass,
    table: &[Change],
    water_g_per_100g: f64,
    sea: &[i64; N_EL],
) -> Result<([i128; N_EL], [i64; N_EL]), QuenchError> {
    let mut delta = [0i128; N_EL];
    let mut short = [0i64; N_EL];
    for c in table {
        let (cat, oxy) = c.ox.cations_oxygens();
        let have = conv.el[c.el as usize];
        let mut want = libm::round(have as f64 * c.frac) as i128;
        if want < 0 && -want > have as i128 {
            return Err(QuenchError::Inconsistent("the table takes more of an element than the glass holds"));
        }
        if want > 0 {
            // A gain is limited by what the sea holds of the cation.
            let supply = sea[c.el as usize] as i128;
            if want > supply {
                short[c.el as usize] = narrow(want - supply)?;
                want = supply;
            }
        }
        delta[c.el as usize] += want;
        // The oxide's own oxygen goes with the cation.
        delta[El::O as usize] += libm::round(want as f64 * oxy as f64 / cat as f64) as i128;
    }
    if water_g_per_100g > 0.0 {
        let m_h2o = 2.0 * aw::H + aw::O;
        let w = libm::round(glass_mass_g(conv) * water_g_per_100g / 100.0 / m_h2o) as i128;
        delta[El::H as usize] += 2 * w;
        delta[El::O as usize] += w;
    }
    for e in [El::H, El::O] {
        if (sea[e as usize] as i128) < delta[e as usize] {
            return Err(QuenchError::ShortSea(e));
        }
    }
    Ok((delta, short))
}

#[derive(Clone, Copy, PartialEq, Eq)]
enum Step {
    Gel,
    Mature,
}

/// The pore reactor's inputs for one call: the pore space and its water, the
/// activity pH and the temperature.
#[derive(Clone, Copy)]
struct PoreCtx<'a> {
    pores: &'a Pores,
    ph: f64,
    t_k: f64,
}

fn run(
    layer: &mut Layer,
    rind: &mut Rind,
    sea: &mut [i64; N_EL],
    step: Step,
    fraction: f64,
    pc: Option<PoreCtx>,
) -> Result<Exchange, QuenchError> {
    layer.check()?;
    let glass = layer.glass.ok_or(QuenchError::NoGlass)?;
    let zero = Glass::default();
    let none = [0i128; N_EL];
    let source = match step {
        Step::Gel => rind.fresh(layer)?,
        Step::Mature => rind.gel,
    };
    let conv = take_fraction(&source, fraction);
    let (table, water): (&[Change], f64) = match step {
        Step::Gel => (&STEP1, WATER_G_PER_100G),
        Step::Mature => (&STEP2, 0.0),
    };
    let (delta, short) = plan(&conv, table, water, sea)?;
    // What the glass lost first meets the unit's pore water, which lays what it
    // is saturated with in the unit; only the rest goes to the sea.
    let mut pore = PoreResult { converged: true, ..Default::default() };
    if let (Step::Gel, Some(pc)) = (step, pc) {
        let mut leach = [0i64; N_EL];
        for c in table {
            let d = delta[c.el as usize];
            if d < 0 {
                leach[c.el as usize] = narrow(-d)?;
            }
        }
        pore = pore_equilibrium(&leach, sea, pc.t_k, pc.ph, pc.pores);
    }
    // The new states, all checked before any is written.
    let new_glass = combine(&glass, 1, &zero, 0, &zero, 0, &delta)?;
    let mut new_layer = layer.clone();
    new_layer.glass = Some(new_glass);
    for k in 0..N_PORE {
        if pore.moles[k] > 0 {
            new_layer.add(PORE_PHASES[k], pore.moles[k])?;
        }
    }
    new_layer.check()?;
    let new_rind = match step {
        Step::Gel => Rind { gel: combine(&rind.gel, 1, &conv, 1, &zero, 0, &delta)?, mature: rind.mature },
        Step::Mature => Rind {
            gel: combine(&rind.gel, 1, &conv, -1, &zero, 0, &none)?,
            mature: combine(&rind.mature, 1, &conv, 1, &zero, 0, &delta)?,
        },
    };
    let mut new_sea = [0i64; N_EL];
    let mut from_sea = [0i64; N_EL];
    for i in 0..N_EL {
        new_sea[i] = narrow(sea[i] as i128 - delta[i] - pore.used[i] as i128)?;
        if new_sea[i] < 0 {
            return Err(QuenchError::ShortSea(ELS[i]));
        }
        from_sea[i] = narrow(delta[i])?;
    }
    *layer = new_layer;
    *rind = new_rind;
    *sea = new_sea;
    Ok(Exchange { fraction, converted: conv, from_sea, short, pore })
}

/// Let `years` pass at `t_k` with the fresh glass in `fluid`: part of the
/// fresh glass dissolves at the Gislason & Oelkers rate on its geometric
/// surface and becomes gel palagonite by Prause's step-1 exchange with the sea
/// (`STEP1`, `WATER_G_PER_100G`).
///
/// The fraction converted is 1 - exp(-6 v t / d): v the retreat speed
/// `front_m_per_s`, d the layer's grain diameter. The temperature and the
/// fluid are held fixed for the call; step through a changing history in
/// pieces. The layer's glass takes the exchange's net moles, the gel takes the
/// converted glass plus them, and the sea gives them: the layer's elements
/// plus the sea's are the same sum before and after, exactly.
///
/// Refuses, changing nothing, on a layer with no glass or no fresh silicon, a
/// non-positive temperature, a negative or non-finite time, a bad fluid, or a
/// sea short of hydrogen or oxygen.
pub fn palagonitize(
    layer: &mut Layer,
    rind: &mut Rind,
    sea: &mut [i64; N_EL],
    t_k: f64,
    years: f64,
    fluid: &Fluid,
) -> Result<Exchange, QuenchError> {
    palagonitize_in(layer, rind, sea, t_k, years, fluid, None)
}

/// `palagonitize` with the near-equilibrium factor: given the water's solutes
/// the rate is the far-from-equilibrium rate times (1 - Q/K) (`front_m_per_s_at`,
/// zero where Q > K), the glass's log K at `t_k` from rate.rs. `None` is
/// `palagonitize`. Also refuses a temperature outside the log K table (0 to
/// 300 C) when solutes are given. The solutes and `fluid` are held fixed for
/// the call, like the temperature.
pub fn palagonitize_in(
    layer: &mut Layer,
    rind: &mut Rind,
    sea: &mut [i64; N_EL],
    t_k: f64,
    years: f64,
    fluid: &Fluid,
    solutes: Option<&GlassSolutes>,
) -> Result<Exchange, QuenchError> {
    palagonitize_pores(layer, rind, sea, t_k, years, fluid, solutes, None)
}

/// `palagonitize_in` with the unit's pore water: given `Pores`, the elements
/// the converted glass loses first meet that water and what it is saturated
/// with (`pore_equilibrium`: smectite, analcime, calcite, opal, gibbsite) is
/// laid in the layer, in whole moles, out of those elements and, past them, the
/// sea; only the rest goes to the sea. The sea, the layer and the rind move by
/// exactly what the layer's elements plus the sea's keep: the book is the same
/// sum before and after. `None` is `palagonitize_in`, every lost element to the
/// sea. The pore water is at the fluid's activity pH and the call's temperature.
pub fn palagonitize_pores(
    layer: &mut Layer,
    rind: &mut Rind,
    sea: &mut [i64; N_EL],
    t_k: f64,
    years: f64,
    fluid: &Fluid,
    solutes: Option<&GlassSolutes>,
    pores: Option<&Pores>,
) -> Result<Exchange, QuenchError> {
    palagonitize_rind(layer, rind, sea, t_k, years, fluid, solutes, pores, None)
}

/// `palagonitize_pores` with the rind-diffusion limit (see "The rind limit"):
/// given a `RindLimit` the front moves at the slower of the surface speed and
/// C / (2 S), so the call's fraction converted uses the mean speed
/// `rind_limited_speed_um_yr` over the call, from the rind the limit says is
/// there. `None` is `palagonitize_pores` exactly. OFF in every caller in the
/// crate: with Moore's C it cannot reach Prause's band.
pub fn palagonitize_rind(
    layer: &mut Layer,
    rind: &mut Rind,
    sea: &mut [i64; N_EL],
    t_k: f64,
    years: f64,
    fluid: &Fluid,
    solutes: Option<&GlassSolutes>,
    pores: Option<&Pores>,
    limit: Option<&RindLimit>,
) -> Result<Exchange, QuenchError> {
    if let Some(l) = limit {
        l.check()?;
    }
    if !(t_k > 0.0 && t_k.is_finite()) {
        return Err(QuenchError::Input("temperature must be above zero kelvin"));
    }
    if !(years >= 0.0 && years.is_finite()) {
        return Err(QuenchError::Input("years must be finite and not negative"));
    }
    fluid.check()?;
    let log_q_over_k = match solutes {
        None => None,
        Some(s) => Some(glass_log_q_over_k(t_k, fluid, s).ok_or(QuenchError::Input("temperature outside the glass log K table (0 to 300 C)"))?),
    };
    layer.check()?;
    layer.glass.ok_or(QuenchError::NoGlass)?;
    let fresh = rind.fresh(layer)?;
    let f = if fresh.is_empty() || years == 0.0 {
        0.0
    } else {
        let mut v = front_m_per_s_at(&fresh, t_k, fluid, log_q_over_k).ok_or(QuenchError::NoSilicon)?;
        if let Some(l) = limit {
            let um_yr = YEAR_S * 1.0e6;
            v = rind_limited_speed_um_yr(v * um_yr, l, years) / um_yr;
        }
        let k = 6.0 * v / grain_m(layer);
        -libm::expm1(-k * years * YEAR_S)
    };
    run(layer, rind, sea, Step::Gel, f, pores.map(|pores| PoreCtx { pores, ph: fluid.ph, t_k }))
}

/// Mature `fraction` (0 to 1) of the gel palagonite to type III by Prause's
/// step-2 exchange (`STEP2`): it takes Si, Al, Fe, Mn, Mg and K from the sea
/// and gives Na back. No read source gives step 2 a rate, so the extent is the
/// caller's. A gain is limited by the sea's stock of that element
/// (`Exchange::short` says what was missing) and the gel takes none of the
/// missing part. Refuses, changing nothing, on a fraction outside 0..=1 or a
/// sea short of hydrogen or oxygen.
pub fn mature(
    layer: &mut Layer,
    rind: &mut Rind,
    sea: &mut [i64; N_EL],
    fraction: f64,
) -> Result<Exchange, QuenchError> {
    if !(0.0..=1.0).contains(&fraction) {
        return Err(QuenchError::Input("fraction must be within 0 to 1"));
    }
    run(layer, rind, sea, Step::Mature, fraction, None)
}

#[cfg(test)]
#[path = "../../../tests/world/chem/quench__tests.rs"]
mod tests;
