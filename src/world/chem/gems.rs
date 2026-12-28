//! Gem formation: which gem minerals the late melts and fluids of a crystallising
//! magma saturate, how much of each forms, and where (at what temperature and depth).
//! The melt is `crust::differentiate_melt`'s own residual liquid, step by step, with the
//! trace elements `trace.rs` carried through it.
//!
//! Sources (the extract is source notes: trace-partitioning.md; every number below is
//! in it, with its section and the status of the copy):
//! - zircon (Zr): Boehnke et al. 2013 (Chem. Geol. 351:324), Eq. 2 (`trace::zircon_saturation_zr_ppm`,
//!   calibrated 750-1020 C, M 0.88-2.09, melt SiO2 54-72 wt%, "not for peralkaline melts",
//!   no pressure effect to 25 kbar), with Watson & Harrison 1983 as the same paper quotes it
//!   (Eq. 1, `zircon_saturation_wh83_zr_ppm`, for comparison only). Eq. 2 is Boehnke's OWN recalibration, not Watson & Harrison's:
//!   it is benchmarked against all 41 runs of the paper's Table 3 (gems__tests: unbiased, rms 34 C = 3.7% of the mean run T, 37 of 41 inside the paper's
//!   nominal 5% in T; the four outside include run 15, 800 C, M 1.36: 271 ppm against 155 measured, 1.75x, a below-900 C run);
//! - beryl (Be): Evensen, London & Wendlandt 1999 (Am. Min. 84:733; the paper itself FAILED, read
//!   through the Evensen 2001 dissertation, Ch. 3 Discussion): saturation in a simple peraluminous
//!   haplogranitic melt at about 400 ppmw BeO at 700 C, "strongly T-dependent" (no function given),
//!   "higher BeO needed in B-, F-, P-rich melts" (so the 400 is a floor for those); and the same
//!   dissertation's abstract: beryl pegmatites need a residual melt fraction F <= 0.05; cordierite-free
//!   granites hold 6 ppmw Be on average, evolved apical facies 69 (11-145);
//! - spodumene (Li): Maneta, Baker & Minarik 2014 (GSA abstract): at 500 MPa, 550-750 C, 500 to 3000 ppm Li
//!   in granitic melt at spodumene or petalite saturation, lower at lower T; AND Gardiner et al. 2024
//!   (Earth-Sci. Rev. 258:104947, secondary, quoting London 1984 and Maneta et al. 2015): at least 5000 ppm.
//!   The two CONFLICT and the extract could not settle it: both are kept, the verdict between them is
//!   `Verdict::Disputed` and nothing crystallises;
//! - tourmaline (B): Maner 2017 (dissertation, p. 118 and abstract p. xvii; SECONDARY, restating Wolf &
//!   London 1997, which FAILED): at 750 C tourmaline crystallises from granitic melt with ASI >= 1.2 and more
//!   than 2 wt% B2O3; in Maner's own runs it was not stable above 750 C at 200 MPa H2O;
//! - topaz (F): Dolejs & Baker, GSA 2001 and Goldschmidt 2002 ABSTRACTS (the papers FAILED): fluorine
//!   saturation at 720 C, 100 MPa is 1.7 wt% F in a peraluminous melt (fluorotopaz); in a Ca-rich metaluminous
//!   melt fluorite caps F below 0.2 wt% (no topaz); in a peralkaline melt it is cryolite at 4.2 wt% F. Their second
//!   criterion ("Al2O3 excess x F2O-1 about 9 mol%") has no stated units and is not used;
//! - fluorite (CaF2): Dolejs & Baker 2006 (Chem. Geol. 225:40, the whole paper, a Russian mirror's copy: fluxes.md 1l), module doc 6;
//! - corundum: no threshold in any source; it is whatever `equilibrate` puts in the melt's own assemblage
//!   (module doc 5);
//! - emerald: Zwaan et al. 2005 (Gems & Gemology 41:116, Kafubu, Zambia): emerald only in phlogopite reaction
//!   zones between Be-bearing quartz-tourmaline (pegmatite and hydrothermal) veins, whose Be fluids probably
//!   come from a hidden granitic source, and Cr-bearing metabasite (metamorphosed komatiite): "their high chromium
//!   content provides a necessary component". One district; no threshold.
//!
//! THE MODEL, stated.
//!  1. `saturation(melt, T, P)`: for each of zircon, beryl, spodumene, tourmaline, topaz and corundum, a verdict
//!     from the melt's own oxides (M factor, ASI) and the concentration of the one element that limits the
//!     mineral (Zr, Be, Li, B, F), against the sourced threshold(s): `Saturated` (at or above every
//!     threshold), `Undersaturated` (below every one, or a sourced gate says the mineral cannot form),
//!     `Disputed` (between the conflicting thresholds), `NoSourcedThreshold` (the sources give none for this
//!     melt). A threshold used outside the conditions of its experiments is used and listed (`outside`), not
//!     refused, the same protocol as `trace.rs`. A threshold the sources do not give is never filled in.
//!  2. THE EXCESS in whole moles: the gem's formula units `n` that bring the melt down to the (highest) threshold,
//!     taking its own mass out of the melt: `(N - n k) a / (M - n m_g) = c`, `N` the moles of the key element,
//!     `k` the key element's atoms per formula, `a` its atomic weight, `m_g` the gem's formula mass per
//!     key atom, `M` the melt's mass; `n` rounded DOWN (the melt keeps at most one formula unit over saturation).
//!  2b. THE LOOP (11-26; `crust::MeltPath::gems`, `crystallise_from`). The four gems whose key element is a flux or Be (beryl, spodumene,
//!     tourmaline, topaz: `FLUX_GEMS`) are crystallised INSIDE `crust::differentiate_melt`, at the step where the melt saturates them, so
//!     the next step's melt (and the F, B and Li it passes `thermo::equilibrate` as `EqOpts::fluxes`) has lost them. The step's melt after
//!     its crystals and fluid left (the engine's liquid, the trace ledger's Li, Be, B, F) is tested; a saturated gem takes its `excess_formula_units`
//!     whole formula units (at most what the melt holds of every element of the formula): the key element from the trace ledger, the handled
//!     cations (Al, Si, Na, Fe, H) from the liquid's ledger, and the OXYGEN OF THEIR PLAIN OXIDES with them (Al2O3, SiO2, Na2O, FeO, H2O:
//!     `oxide_o_halves`), not the formula's own. Why: the ledgers carry Li, Be, B, F and Zr as bare atoms with no oxygen of their own (the books of
//!     `anatexis.rs` and `trace.rs`; `thermo` module doc, THE FLUXES), so the oxygen that is in the liquid is the oxides' of its handled cations only;
//!     taking the formula's O (spodumene 6, beryl 18, tourmaline 31, topaz 4) would pull oxygen out of the oxides that stay, or leave topaz's
//!     extra one (two F stand in for an O) as a redox imbalance `thermo::redox_reconcile` cannot place (it takes about six moles). The half
//!     moles an odd count leaves (Na2O, H2O, Al2O3 hold odd halves) are carried exactly (`OxygenCarry`: the liquid's oxygen never differs from its
//!     oxides' by more than half a mole). The crystals' ledger is exactly what left the liquid and the trace ledger, so the books close; the
//!     gem's mass in the record is its formula's. Fe is taken only from the Fe2+ the liquid has (its ferric iron stays: the
//!     bulk's oxygen over the oxides' says how much), with two moles in reserve. Zircon and corundum stay as before (zircon removes only its Zr
//!     after the fact, below; corundum is the engine's own crystal).
//!  3. THE RECORD (`gem_record`): walk the steps of the differentiation, in order. (A differentiation made with `MeltPath::gems` carries the
//!     tests and the takes of the four gems in its steps: the record reads them there and tests only zircon and corundum itself.) The older walk: At each step the melt's key
//!     moles are the engine's own, scaled by what earlier gems took (a Rayleigh partition is linear in the
//!     melt's moles, so removing a share removes the same share of every later step's amount; the melt's mass is
//!     scaled the same way). A `Saturated` gem crystallises its excess, whole moles, out of the melt, and the
//!     event records the step's temperature and pressure (depth by the crust's density: `depth_km`) and the
//!     moles, per kilogram of the input magma. A `Disputed` gem records what each threshold would crystallise and
//!     removes nothing. Corundum is the engine's own crystal (the step's crystal list), recorded, not removed again.
//!     The gem's major elements (Si, Al, O, Na, Fe, H) are not taken from the engine's liquid (the gems' mass is a
//!     small part of it: `GemRecord::mass_share` says how small); only the key element and the melt's mass are.
//!  4. THE FLUID. Cu and Sn (the porphyry-type metals), F and Cl of the exsolved fluid are recorded from
//!     `Differentiation::fluid_traces` (`FluidRecord`). Emerald (`emerald_setting`) is a SETTING, never a
//!     saturation: the sources give no threshold. It is recorded as possible when there is Be in a late melt
//!     or fluid, a free fluid, and a kept cumulate (the crust's own mafic or ultramafic rock: anhydrous SiO2 below
//!     52 wt%, the upper edge of the TAS basalt field, tas1986.md) holding Cr. The Be and the Cr come with their
//!     amounts and ppm. No sourced fluid/melt D exists for Be (`trace.rs` lists it), so the engine's fluid carries
//!     no Be: the Be source is the residual melt that freezes, and the setting says so.
//!  5. CORUNDUM: `corundum_of` runs `equilibrate` on a melt's own elements at (P, T) and reports the moles of
//!     corundum in the assemblage. Corundum is a peraluminous, silica-poor mineral: in a granitic melt the excess
//!     alumina goes into muscovite, kyanite, sillimanite or andalusite first, and the verdict follows the assemblage.
//!
//! Judgments (the sources print none of these): A/CNK (Shand's ASI, Al over Ca + Na + K, mol) as the
//! sources' "ASI" (Wolf & London's index definition is not in the extract; A/CNK is the smaller of the two common
//! forms, so the test is the conservative one); tourmaline is the schorl end-member, NaFe2+3Al6Si6O18(BO3)3(OH)3(OH) (Na Fe3 Al6 B3 Si6 O31 H4: every
//! tourmaline holds 3 B per formula, which is what the key-element count uses), the ideal formula of the IMA nomenclature (Henry, Novak, Hawthorne,
//! Ertl, Dutrow, Uher & Pezzotta 2011, Am. Mineral. 96:895) read as a SECONDARY copy: Wikipedia, "Tourmaline", Chemical composition table (11-26;
//! the paper's own PDF could not be fetched: the MSA link redirects to a landing page, rruff refuses the connection). The same table has elbaite,
//! Na(Li1.5,Al1.5)Al6Si6O18(BO3)3(OH)3OH, not used: its Li would compete with spodumene and the sources give no preference. Schorl because the
//! pegmatite sources have it as the black outer-zone tourmaline (anatexis.md, Cerny 1991: "black schorl (outer zones) to pink-green elbaite (inner
//! zones)"). Topaz is the fluorotopaz of the abstract (Al2SiO4F2); the highest threshold when thresholds conflict
//! is the one the excess is taken to (the least gem); the flat use of a threshold at another T than its
//! experiment (listed, not corrected: the sources give no T function for beryl, tourmaline or topaz).
//!
//!  6. FLUORITE (11-26; `FluoriteMelt`, `MeltPath::f_sinks`; not a gem, the F sink of a Ca-bearing melt). Dolejs & Baker 2006 (Chem. Geol. 225:40, READ in full,
//!     source notes: fluxes.md 1l): fluorite saturation in hydrous haplogranitic melts as `K = 1 / (X(CaO) X(F2O-1)^c)` in anion fractions, `c` and `K`
//!     linear in `Al2O3exc = Al2O3 - Na2O - K2O` (mol per 100 anions), its temperature through the Margules mixing of CaF2 in the melt (Eqs. 8, 20-25), calibrated
//!     800-950 C, 100 MPa, 10 wt% H2O. The signs are the ones the paper's Tables 4-6 give back (the tests print: 40 glasses at 800 C, saturation index rms 0.23
//!     log10, 34 within a factor 2 in CaO; the three joins within x1.3). In the loop the melt is tested after the four gems have taken theirs; a melt over the line
//!     crystallises the whole CaF2 units (1 Ca with the oxygen of its CaO, 2 F) that bring it back to it. Where it is applied (`FluoriteMelt::in_domain`, listed not
//!     hidden): the melt's `Al2O3exc` from -0.83 (Table 4's lowest) to +1.13 (where `c` reaches 0: above it `c < 0`, more F makes a melt less saturated and fluorite takes
//!     every F there is: three of Table 4's own glasses are there), and at least 0.31 wt% F (Table 4's lowest: below it the peraluminous isotherm, nearly independent of
//!     F, would take every F too, and no run constrains it). So a Ca-bearing melt saturates fluorite as soon as its F is 0.31 wt% or more and holds its F there
//!     while it has Ca to give: the paper's own result for Ca-rich suites (it buffers F at 0.5-0.8 wt% at 800 C, lower as T falls), and its other result, that fluorite
//!     does not buffer the F of a Ca-poor peraluminous melt (F >> 2 Ca). Not tested: the temperature range (the path is at 520-830 C against 800-950: listed in `FluoriteMelt::outside`;
//!     the paper itself draws isotherms to 500 C), the pressure (3 kbar against 1: the model has no pressure term), the water (7-9 wt% against 10).
//!
//! Not in the model, on purpose: the pegmatite's own crystallisation sequence (no source here orders it),
//! metamorphic and hydrothermal gems (garnet, ruby from metamorphic corundum, amethyst, opal), kimberlitic diamond,
//! the cryolite F sink (peralkaline melts: the G25 melt cannot be peralkaline), F in lepidolite and the Li-F micas (no D, no saturation law in any source read),
//! a Be, Li or B fluid/melt D (none sourced for Be and Li; B's is `trace.rs`'s), the effect of the gems' own crystallisation on the engine's later D's.
//!
//! Transcendentals go through `libm` only (host and wasm agree).

use super::crust::{Differentiation, MeltStep, Settings, CM_DENSITY};
use super::oxide::Ox;
use super::phase::{atomic_weight, molar_mass, Phase};
use super::quench;
use super::thermo::{self, equilibrate, EqOpts, ThermoError};
use super::trace::{melt_m_factor, ppm, zircon_saturation_zr_ppm};
use crate::world::matter::{El, ELS, N_EL};

// ---------------------------------------------------------------------------
// The thresholds (each with its source)
// ---------------------------------------------------------------------------

/// Evensen et al. 1999 via Evensen 2001 Ch. 3: beryl saturation in a simple peraluminous haplogranitic melt,
/// ppmw BeO, at 700 C.
pub const BERYL_BEO_PPM: f64 = 400.0;
/// The temperature of that value, C.
pub const BERYL_T_C: f64 = 700.0;
/// Evensen 2001 abstract: beryl pegmatites need a residual melt fraction at or below this.
pub const BERYL_PEGMATITE_F: f64 = 0.05;

/// Evensen 2001: the mean Be of cordierite-free granites, and of the evolved apical facies with its range
/// (mean, min, max), ppmw.
pub const GRANITE_BE_PPM: f64 = 6.0;
pub const APICAL_BE_PPM: (f64, f64, f64) = (69.0, 11.0, 145.0);

/// Maneta et al. 2014 (GSA abstract; 500 MPa, 550-750 C): Li at spodumene or petalite saturation, ppm: the ends of
/// the quoted range. Gardiner et al. 2024 (secondary, quoting London 1984 and Maneta et al. 2015): at least 5000.
pub const SPODUMENE_LI_PPM: [(f64, &str); 3] = [
    (500.0, "Maneta, Baker & Minarik 2014 GSA abstract, low end (500 MPa, 550-750 C; lower at lower T)"),
    (3000.0, "Maneta, Baker & Minarik 2014 GSA abstract, high end (500 MPa, 550-750 C)"),
    (5000.0, "Gardiner et al. 2024 Earth-Sci. Rev. 258:104947 Sec. 5.1.3 (secondary: London 1984, Maneta et al. 2015)"),
];

/// Maner 2017 (secondary, restating Wolf & London 1997): tourmaline from granitic melt at 750 C needs this ASI and
/// more than this B2O3 wt%; not stable above this temperature (his runs, 200 MPa H2O).
pub const TOURMALINE_ASI_MIN: f64 = 1.2;
pub const TOURMALINE_B2O3_WT: f64 = 2.0;
pub const TOURMALINE_T_MAX_C: f64 = 750.0;

/// Dolejs & Baker 2001 and 2002 abstracts: F saturation of a peraluminous melt (fluorotopaz), wt% F at 720 C, 100 MPa.
pub const TOPAZ_F_WT: f64 = 1.7;
pub const TOPAZ_T_C: f64 = 720.0;
pub const TOPAZ_P_KBAR: f64 = 1.0;
/// The same abstracts: F at which the other F minerals cap a melt (wt% F): fluorite, Ca-rich metaluminous (below 0.2),
/// cryolite, peralkaline (4.2). Recorded, not used: they are not gems.
pub const FLUORITE_F_WT_CAP: f64 = 0.2;
pub const CRYOLITE_F_WT: f64 = 4.2;

/// Boehnke et al. 2013: the calibration of Eq. 2.
pub const ZIRCON_T_C: (f64, f64) = (750.0, 1020.0);
pub const ZIRCON_M: (f64, f64) = (0.88, 2.09);
pub const ZIRCON_SIO2_WT: (f64, f64) = (54.0, 72.0);
pub const ZIRCON_P_KBAR_MAX: f64 = 25.0;

/// The IUGS TAS basalt field's upper edge, wt% SiO2 (tas1986.md): below it a rock is mafic or ultramafic.
pub const MAFIC_SIO2_MAX: f64 = 52.0;

/// MPa in a kbar (the sources' units are MPa).
const MPA_PER_KBAR: f64 = 100.0;

// ---------------------------------------------------------------------------
// The minerals
// ---------------------------------------------------------------------------

/// The gem minerals of the melt chapter.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum Gem {
    Zircon,
    Beryl,
    Spodumene,
    Tourmaline,
    Topaz,
    Corundum,
    /// Not a gem: the F sink of a Ca-bearing melt (`fluorite_*`, Dolejs & Baker 2006). It is here so that the ledger code
    /// (`crystallise_from`) is shared; it is in neither `GEMS` nor `FLUX_GEMS` (the realm and the tests iterate those).
    Fluorite,
}

/// All of them, in the order `saturation` returns them.
pub const GEMS: [Gem; 6] = [Gem::Zircon, Gem::Beryl, Gem::Spodumene, Gem::Tourmaline, Gem::Topaz, Gem::Corundum];

impl Gem {
    pub fn name(self) -> &'static str {
        match self {
            Gem::Zircon => "zircon",
            Gem::Beryl => "beryl",
            Gem::Spodumene => "spodumene",
            Gem::Tourmaline => "tourmaline",
            Gem::Topaz => "topaz",
            Gem::Corundum => "corundum",
            Gem::Fluorite => "fluorite",
        }
    }

    /// The element whose concentration limits the mineral in a melt.
    pub fn key(self) -> El {
        match self {
            Gem::Zircon => El::Zr,
            Gem::Beryl => El::Be,
            Gem::Spodumene => El::Li,
            Gem::Tourmaline => El::B,
            Gem::Topaz => El::F,
            Gem::Corundum => El::Al,
            Gem::Fluorite => El::F,
        }
    }

    /// The formula: element atoms per formula unit. Tourmaline is the schorl end-member and topaz the
    /// fluorotopaz (module doc, judgments).
    pub fn formula(self) -> &'static [(El, i64)] {
        match self {
            Gem::Zircon => &[(El::Zr, 1), (El::Si, 1), (El::O, 4)],
            Gem::Beryl => &[(El::Be, 3), (El::Al, 2), (El::Si, 6), (El::O, 18)],
            Gem::Spodumene => &[(El::Li, 1), (El::Al, 1), (El::Si, 2), (El::O, 6)],
            Gem::Tourmaline => &[(El::Na, 1), (El::Fe, 3), (El::Al, 6), (El::B, 3), (El::Si, 6), (El::O, 31), (El::H, 4)],
            Gem::Topaz => &[(El::Al, 2), (El::Si, 1), (El::O, 4), (El::F, 2)],
            Gem::Corundum => &[(El::Al, 2), (El::O, 3)],
            Gem::Fluorite => &[(El::Ca, 1), (El::F, 2)],
        }
    }

    /// Atoms of the key element per formula unit.
    pub fn key_per_formula(self) -> i64 {
        self.formula().iter().find(|f| f.0 == self.key()).map_or(1, |f| f.1)
    }

    /// Formula mass, g/mol.
    pub fn molar_mass(self) -> f64 {
        self.formula().iter().map(|&(e, n)| n as f64 * atomic_weight(e).unwrap_or(0.0)).sum()
    }
}

/// What a test of one mineral says.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Verdict {
    /// At or above every sourced threshold.
    Saturated,
    /// Below every one, or a sourced condition says it cannot form here.
    Undersaturated,
    /// Between conflicting thresholds (spodumene).
    Disputed,
    /// The sources give no threshold for this melt.
    NoSourcedThreshold,
}

/// One mineral's test in one melt.
#[derive(Clone, Debug, PartialEq)]
pub struct Saturation {
    pub gem: Gem,
    pub verdict: Verdict,
    /// The melt's concentration of the key element, ppm by weight.
    pub c_ppm: f64,
    /// The sourced thresholds, ppm by weight of the key element, with their sources (empty if none).
    pub thresholds: Vec<(f64, &'static str)>,
    /// The gem's formula units that each threshold would crystallise (whole moles), and the one the record
    /// takes (the highest threshold's; 0 unless `Saturated`).
    pub excess_each: Vec<i64>,
    pub excess_mol: i64,
    /// Conditions where a threshold is used outside its experiments.
    pub outside: Vec<String>,
    /// The verdict in words.
    pub why: String,
}

impl Saturation {
    pub fn saturated(&self) -> bool {
        self.verdict == Verdict::Saturated
    }

    /// The highest sourced threshold, ppm of the key element (`None` without one).
    pub fn highest(&self) -> Option<f64> {
        self.thresholds.iter().map(|t| t.0).fold(None, |m: Option<f64>, x| Some(m.map_or(x, |y| y.max(x))))
    }

    /// The melt's concentration over the highest threshold (`None` without one).
    pub fn ratio(&self) -> Option<f64> {
        self.highest().map(|hi| self.c_ppm / hi)
    }
}

// ---------------------------------------------------------------------------
// The melt
// ---------------------------------------------------------------------------

/// A melt as the tests read it.
#[derive(Clone, Copy, Debug)]
pub struct GemMelt<'a> {
    /// Oxide wt% of the liquid with its water, in `thermo::OXIDE_WT_NAMES` order.
    pub oxide_wt: [f64; 10],
    /// The liquid's mass, g.
    pub mass_g: f64,
    /// The liquid's moles of each element (Li, Be, B, F and Zr are read).
    pub mol: &'a [i64; N_EL],
    /// The moles of corundum `equilibrate` puts in the melt's assemblage at this (P, T) (`corundum_of`).
    pub corundum_mol: i64,
}

impl GemMelt<'_> {
    /// The melt's ppm by weight of `el`.
    pub fn ppm(&self, el: El) -> f64 {
        ppm(el, self.mol[el as usize], self.mass_g)
    }

    fn cations(&self) -> (f64, f64, f64, f64) {
        let w = &self.oxide_wt;
        let m = |o: Ox, i: usize| w[i] / o.molar_mass();
        (m(Ox::Al2O3, 2), m(Ox::CaO, 6), m(Ox::Na2O, 7), m(Ox::K2O, 8))
    }

    /// Shand's A/CNK (the "ASI" of the sources, module doc), moles of oxide.
    pub fn asi(&self) -> f64 {
        let (al, ca, na, k) = self.cations();
        let d = ca + na + k;
        if d > 0.0 { al / d } else { f64::INFINITY }
    }

    /// A/NK: Al2O3 over Na2O + K2O (below 1 the melt is peralkaline).
    pub fn a_nk(&self) -> f64 {
        let (al, _, na, k) = self.cations();
        let d = na + k;
        if d > 0.0 { al / d } else { f64::INFINITY }
    }

    /// The melt's anhydrous SiO2, wt%.
    pub fn sio2_anhydrous(&self) -> f64 {
        100.0 * self.oxide_wt[0] / (100.0 - self.oxide_wt[9]).max(1e-9)
    }

    /// Boehnke's M factor.
    pub fn m_factor(&self) -> f64 {
        melt_m_factor(&self.oxide_wt)
    }
}

/// The moles of corundum `equilibrate` puts in the assemblage of `el` (a melt's element moles, handled
/// elements) at `p_kbar` and `t_c`.
pub fn corundum_of(el: &[i64; N_EL], p_kbar: f64, t_c: f64, opts: &EqOpts) -> Result<i64, ThermoError> {
    Ok(equilibrate(el, p_kbar, t_c, opts)?.moles(Phase::Corundum))
}

// ---------------------------------------------------------------------------
// Zircon, beryl: the equations
// ---------------------------------------------------------------------------

/// Boehnke et al. 2013, Eq. 1 (Watson & Harrison 1983 as the paper quotes it): `ln D_Zr = 12900/T - 0.85 (M - 1) - 3.80`,
/// `D_Zr = 500000 ppm / [Zr]`: the Zr (ppm) a melt holds at saturation. For comparison with Eq. 2.
pub fn zircon_saturation_wh83_zr_ppm(m: f64, t_k: f64) -> f64 {
    500_000.0 / libm::exp(12900.0 / t_k - 0.85 * (m - 1.0) - 3.80)
}

/// The temperature (K) at which a melt of `zr_ppm` and `m` is saturated, Boehnke Eq. 2 inverted:
/// `T = 10108 / (ln(500000/Zr) + 1.16 (M - 1) + 1.48)`.
pub fn zircon_saturation_t_k(zr_ppm: f64, m: f64) -> f64 {
    10108.0 / (libm::log(500_000.0 / zr_ppm) + 1.16 * (m - 1.0) + 1.48)
}

/// ppm Be in a melt at `beo_ppm` of BeO (stoichiometry, the book's atomic weights).
pub fn be_ppm_of_beo(beo_ppm: f64) -> f64 {
    let (be, o) = (atomic_weight(El::Be).unwrap_or(0.0), atomic_weight(El::O).unwrap_or(0.0));
    beo_ppm * be / (be + o)
}

/// ppm B in a melt at `b2o3_wt` wt% B2O3.
pub fn b_ppm_of_b2o3_wt(b2o3_wt: f64) -> f64 {
    let (b, o) = (atomic_weight(El::B).unwrap_or(0.0), atomic_weight(El::O).unwrap_or(0.0));
    b2o3_wt * 1.0e4 * 2.0 * b / (2.0 * b + 3.0 * o)
}


// ---------------------------------------------------------------------------
// Fluorite (CaF2): Dolejs & Baker 2006
// ---------------------------------------------------------------------------

/// Dolejs & Baker 2006 (Chem. Geol. 225:40; read 11-26 in the repository.geologyscience.ru copy, a Russian mirror: provenance flagged; source notes: fluxes.md
/// section 1l): the melt's composition in ANION units on an anhydrous basis (Thompson 1982; F2O-1 is one anion unit: 2 F stand in for one O, so the units of a
/// melt are its oxides' oxygen plus half its fluorine), the fluorite equilibrium CaO + c F2O-1 = CaF2 (+ associates) with `K = a(CaF2) / (X(CaO) X(F2O-1)^c)`
/// (Eq. 6, `a(CaF2) = 1` for the pure crystal), `c = -0.92 Al2O3exc + 1.042` (Eq. 8), `Al2O3exc = Al2O3 - Na2O - K2O` in moles per hundred anions (Eq. 20).
pub const FLUORITE_C_SLOPE: f64 = -0.92;
pub const FLUORITE_C_INTERCEPT: f64 = 1.042;
/// Eq. 9, the 800 C fit of `log K` on `Al2O3exc` (the paper's own temperature procedure re-derives K from Eq. 25: this is used to compare them).
pub const FLUORITE_LOGK_800_SLOPE: f64 = -2.449;
pub const FLUORITE_LOGK_800_INTERCEPT: f64 = 4.902;
/// Eqs. 21, 22: the symmetric Margules parameter of the fluorite-haplogranite binary, kJ/mol, `W = 41.033 - 9.5498 Al2O3exc` (Al2O3exc >= 0) and
/// `W = 41.033 + 6.8895 Al2O3exc` (Al2O3exc <= 0).
pub const FLUORITE_W_KJ: f64 = 41.033;
pub const FLUORITE_W_PERALUMINOUS_SLOPE: f64 = -9.5498;
pub const FLUORITE_W_PERALKALINE_SLOPE: f64 = 6.8895;
/// The fusion of alpha-CaF2, hypothetical and metastable at 800-950 C (the paper's, after Mediaas et al. 2001): J per mole of CaF2, the temperature, K.
pub const CAF2_DH_MELT_J_MOL: f64 = 34551.7;
pub const CAF2_T_MELT_K: f64 = 1645.0;
const R_J_MOL_K: f64 = 8.31447;
/// The melts' aluminosity the law is fitted on: `Al2O3exc` of the 43 glasses of Table 4, moles per hundred anions (-0.83 to +1.49). Beyond it `c` and `K` (linear in
/// `Al2O3exc`) are extrapolations of a haplogranite law to basalt (`Al2O3exc` about +3, `c` negative): the law is not applied (`FluoriteMelt::in_domain`).
pub const FLUORITE_AL2O3_EXC_TABLE4: (f64, f64) = (-0.83, 1.49);
/// The law's own domain: the upper end is where `c` (Eq. 8, linear in `Al2O3exc`) reaches 0, +1.13: above it `c < 0`, more F would make a melt LESS saturated and
/// fluorite would take every F there is (the three sets' means, Table 6, are -0.35, +0.34, +1.08; only three of Table 4's glasses are above 1.13).
pub const FLUORITE_AL2O3_EXC: (f64, f64) = (-0.83, 1.13);
/// The lowest F of Table 4's glasses, wt% of the anhydrous melt (run 360: 0.314 wt% as analysed): under it the isotherm is an extrapolation in F, and for a peraluminous
/// melt (`c` 0.04-0.14: the saturating CaO nearly independent of F) one that would take every F there is. Fluorite takes no F from a melt below it.
pub const FLUORITE_F_WT_MIN: f64 = 0.31;
/// The conditions of the experiments: 800-950 C, 100 MPa, H2O saturation (10 wt% H2O), haplogranitic melts with Al/(Na+K) 0.8-1.25.
pub const FLUORITE_T_C: (f64, f64) = (800.0, 950.0);
pub const FLUORITE_P_MPA: f64 = 100.0;

/// A melt in the anion units of Dolejs & Baker 2006 (Eq. 20): the moles of what the units are made of.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct FluoriteMelt {
    pub ca: f64,
    pub al: f64,
    pub na: f64,
    pub k: f64,
    /// The oxygen of the melt's oxides, anhydrous (moles; the water's own is not in it).
    pub o_anhydrous: f64,
    /// The melt's fluorine (atoms).
    pub f: f64,
    /// The anhydrous melt's mass with its fluorine, g.
    pub mass_g: f64,
}

/// What the equation says of a melt at one temperature.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct FluoriteTest {
    /// `Al2O3exc`, moles per hundred anions; `c` (Eq. 8); the melt's X(CaO) and X(F2O-1) in anion fractions.
    pub al2o3_exc: f64,
    pub c: f64,
    pub x_cao: f64,
    pub x_f2o: f64,
    /// `log10 K` (Eq. 25 at the temperature, from the join's solubility), and the saturation index `log10 (K X(CaO) X(F2O-1)^c)`: 0 at saturation,
    /// above 0 a melt over it.
    pub log_k: f64,
    pub log_q: f64,
    /// The anion fraction of CaO the melt would hold at saturation with the F it has.
    pub x_cao_sat: f64,
    /// The solubility of fluorite on the haplogranite-CaF2 join at this temperature and aluminosity, anion fraction of Ca0.5F (Eq. 23).
    pub x_join: f64,
}

impl FluoriteMelt {
    /// From oxide weight percents (`thermo::OXIDE_WT_NAMES` order, with water) of `mass_g` of liquid and `f_mol` atoms of F.
    pub fn from_wt(oxide_wt: &[f64; 10], mass_g: f64, f_mol: f64) -> FluoriteMelt {
        let n = |o: Ox, i: usize| oxide_wt[i] / 100.0 * mass_g / o.molar_mass();
        let ox = [Ox::SiO2, Ox::TiO2, Ox::Al2O3, Ox::Fe2O3, Ox::FeO, Ox::MgO, Ox::CaO, Ox::Na2O, Ox::K2O];
        let o: f64 = ox.iter().enumerate().map(|(i, &x)| n(x, i) * x.cations_oxygens().1 as f64).sum();
        let anhydrous_g: f64 = (0..9).map(|i| oxide_wt[i] / 100.0 * mass_g).sum();
        FluoriteMelt {
            ca: n(Ox::CaO, 6),
            al: 2.0 * n(Ox::Al2O3, 2),
            na: 2.0 * n(Ox::Na2O, 7),
            k: 2.0 * n(Ox::K2O, 8),
            o_anhydrous: o,
            f: f_mol,
            mass_g: anhydrous_g + f_mol * atomic_weight(El::F).unwrap_or(0.0),
        }
    }

    /// From the loop's ledger (the liquid's handled elements and the F of the trace ledger): the oxygen the liquid has over its water's.
    pub fn from_ledger(liq: &[i64; N_EL], u: &[i64; N_EL]) -> FluoriteMelt {
        let g = |e: El| liq[e as usize] as f64;
        let o_anh = g(El::O) - 0.5 * g(El::H);
        let cations: f64 = ELS.iter().filter(|&&e| e != El::O && e != El::H).map(|&e| g(e) * atomic_weight(e).unwrap_or(0.0)).sum();
        let f = u[El::F as usize] as f64;
        FluoriteMelt {
            ca: g(El::Ca),
            al: g(El::Al),
            na: g(El::Na),
            k: g(El::K),
            o_anhydrous: o_anh,
            f,
            mass_g: cations + o_anh * atomic_weight(El::O).unwrap_or(0.0) + f * atomic_weight(El::F).unwrap_or(0.0),
        }
    }

    /// The melt's F, wt% of the anhydrous melt with its fluorine.
    pub fn f_wt(&self) -> f64 {
        100.0 * self.f * atomic_weight(El::F).unwrap_or(0.0) / self.mass_g.max(1e-300)
    }

    /// The anion units, moles: the oxides' oxygen and half the fluorine.
    pub fn anions(&self) -> f64 {
        self.o_anhydrous + 0.5 * self.f
    }

    /// The same melt after `n` formula units of CaF2 left it (1 Ca, 2 F, with the oxygen of the CaO: the oxide's oxygen goes with its cation).
    pub fn less(&self, n: f64) -> FluoriteMelt {
        let (ca, o, f) = (atomic_weight(El::Ca).unwrap_or(0.0), atomic_weight(El::O).unwrap_or(0.0), atomic_weight(El::F).unwrap_or(0.0));
        FluoriteMelt { ca: self.ca - n, o_anhydrous: self.o_anhydrous - n, f: self.f - 2.0 * n, mass_g: self.mass_g - n * (ca + o + 2.0 * f), ..*self }
    }

    /// `Al2O3exc` (Eq. 20), moles per hundred anions.
    pub fn al2o3_exc(&self) -> f64 {
        100.0 * (0.5 * (self.al - self.na - self.k)) / self.anions()
    }

    /// Eq. 21/22.
    pub fn w_kj(&self) -> f64 {
        let e = self.al2o3_exc();
        FLUORITE_W_KJ + if e >= 0.0 { FLUORITE_W_PERALUMINOUS_SLOPE * e } else { FLUORITE_W_PERALKALINE_SLOPE * e }
    }

    /// The melt is where the law is applied: inside the aluminosity it is fitted on (`FLUORITE_AL2O3_EXC`, up to where `c` reaches 0) and holding at least the F
    /// of its lowest glass (`FLUORITE_F_WT_MIN`).
    pub fn in_domain(&self) -> bool {
        let e = self.al2o3_exc();
        self.anions() > 0.0 && e >= FLUORITE_AL2O3_EXC.0 && e <= FLUORITE_AL2O3_EXC.1 && self.f_wt() >= FLUORITE_F_WT_MIN
    }

    /// The conditions of this melt that are outside Dolejs & Baker's experiments (listed, not refused): T, P, the melt's aluminosity against the three sets'
    /// (`FLUORITE_AL2O3_EXC`) and its water against the 10 wt% of every run. (Not listed: the peraluminous runs hold 0.7 to 6 wt% F and the isotherm there is nearly independent of F,
    /// c 0.05-0.14: the melts of the pegmatite path hold 0.02-0.3 wt% F, under the lowest.)
    pub fn outside(&self, t_c: f64, p_kbar: f64, h2o_wt: f64) -> Vec<String> {
        let mut v = Vec::new();
        at_range(&mut v, "T", t_c, FLUORITE_T_C.0, FLUORITE_T_C.1, "C");
        at_point(&mut v, "P", p_kbar * MPA_PER_KBAR, FLUORITE_P_MPA, "MPa");
        at_point(&mut v, "H2O", h2o_wt, 10.0, "wt%");
        at_range(&mut v, "Al2O3exc", self.al2o3_exc(), FLUORITE_AL2O3_EXC.0, FLUORITE_AL2O3_EXC.1, "mol/100 anions");
        v
    }

    /// The test at `t_k` (the module's procedure: Eqs. 8, 20-25).
    pub fn test(&self, t_k: f64) -> FluoriteTest {
        let n = self.anions().max(1e-300);
        let e = self.al2o3_exc();
        let c = FLUORITE_C_SLOPE * e + FLUORITE_C_INTERCEPT;
        let x_join = fluorite_join_x(t_k, self.w_kj() * 1.0e3);
        let log_k = -(c + 1.0) * libm::log10(0.5 * x_join);
        let x_cao = (self.ca / n).max(1e-300);
        let x_f2o = (0.5 * self.f / n).max(1e-300);
        let log_q = log_k + libm::log10(x_cao) + c * libm::log10(x_f2o);
        let x_cao_sat = libm::pow(10.0, -c * libm::log10(x_f2o) - log_k);
        FluoriteTest { al2o3_exc: e, c, x_cao, x_f2o, log_k, log_q, x_cao_sat, x_join }
    }

    /// The whole formula units of CaF2 that bring the melt down to its saturation at `t_k` (the melt keeps at most one unit over it), at most what
    /// the melt's Ca and F hold. Each unit changes the anion count and the aluminosity, so the test is repeated with the melt less `n`.
    pub fn excess_units(&self, t_k: f64) -> i64 {
        let cap = libm::floor(self.ca.min(0.5 * self.f)).max(0.0) as i64;
        // (the melt after the take must still be where the law is applied: fluorite takes no F below `FLUORITE_F_WT_MIN`)
        let ok = |m: &FluoriteMelt| m.in_domain() && m.test(t_k).log_q >= 0.0;
        if cap <= 0 || !ok(self) {
            return 0;
        }
        let (mut lo, mut hi) = (0i64, cap);
        // the largest n whose melt is still at or over the line (and inside the law's domain)
        while lo < hi {
            let mid = lo + (hi - lo + 1) / 2;
            if ok(&self.less(mid as f64)) {
                lo = mid;
            } else {
                hi = mid - 1;
            }
        }
        lo
    }
}

/// Eq. 23: the anion fraction `x` of Ca0.5F at which fluorite is saturated on the haplogranite-CaF2 join at `t_k` for the Margules parameter `w_j` (J):
/// `0 = DHm (1 - T/Tm) + R T ln x + (1 - x)^2 W`, the dilute root (the other roots are the fluoride-silicate immiscibility). DHm is for Ca0.5F, half of CaF2's.
pub fn fluorite_join_x(t_k: f64, w_j: f64) -> f64 {
    let dh = 0.5 * CAF2_DH_MELT_J_MOL;
    let f = |x: f64| dh * (1.0 - t_k / CAF2_T_MELT_K) + R_J_MOL_K * t_k * libm::log(x) + (1.0 - x) * (1.0 - x) * w_j;
    // scan up from the dilute side in log steps for the first sign change, then bisect it
    let mut x: f64 = 1.0e-14;
    while x < 0.999 {
        let nx = (x * 1.05).min(0.999);
        if f(nx) >= 0.0 {
            let (mut a, mut b) = (x, nx);
            for _ in 0..80 {
                let m = 0.5 * (a + b);
                if f(m) >= 0.0 { b = m } else { a = m }
            }
            return 0.5 * (a + b);
        }
        x = nx;
    }
    x
}

// ---------------------------------------------------------------------------
// The excess and the tests
// ---------------------------------------------------------------------------

/// The whole formula units of `gem` that bring a melt of `mass_g` with `n_key` moles of its key element down to `c_ppm`
/// of it (module doc 2).
pub fn excess_formula_units(gem: Gem, n_key: i64, mass_g: f64, c_ppm: f64) -> i64 {
    let a = atomic_weight(gem.key()).unwrap_or(0.0);
    let k = gem.key_per_formula() as f64;
    let c = c_ppm * 1.0e-6;
    let denom = a - c * gem.molar_mass() / k;
    if n_key <= 0 || a <= 0.0 || denom <= 0.0 {
        return 0;
    }
    let r = (n_key as f64 * a - c * mass_g) / denom;
    if !(r >= k) {
        return 0;
    }
    (libm::floor(r / k) as i64).clamp(0, n_key / gem.key_per_formula())
}

fn verdict_of(c: f64, thr: &[(f64, &'static str)]) -> Verdict {
    let hi = thr.iter().map(|t| t.0).fold(f64::NEG_INFINITY, f64::max);
    let lo = thr.iter().map(|t| t.0).fold(f64::INFINITY, f64::min);
    if c >= hi {
        Verdict::Saturated
    } else if c < lo {
        Verdict::Undersaturated
    } else {
        Verdict::Disputed
    }
}

/// A condition the source holds at one value, against the melt's.
fn at_point(out: &mut Vec<String>, what: &str, have: f64, src: f64, unit: &str) {
    if (have - src).abs() > 1e-9 {
        out.push(format!("{what} {have:.1} {unit} against the source's {src:.1} {unit}"));
    }
}

fn at_range(out: &mut Vec<String>, what: &str, have: f64, lo: f64, hi: f64, unit: &str) {
    if have < lo || have > hi {
        out.push(format!("{what} {have:.2} {unit} outside the source's {lo}-{hi} {unit}"));
    }
}

/// Which minerals the melt has saturated at `t_c` and `p_kbar` (module doc 1), in `GEMS` order.
pub fn saturation(m: &GemMelt, t_c: f64, p_kbar: f64) -> Vec<Saturation> {
    let t_k = t_c + 273.15;
    let (asi, a_nk) = (m.asi(), m.a_nk());
    let mut v = Vec::with_capacity(GEMS.len());
    for gem in GEMS {
        let key = gem.key();
        let c = if gem == Gem::Corundum { 0.0 } else { m.ppm(key) };
        let mut outside = Vec::new();
        let mut thr: Vec<(f64, &'static str)> = Vec::new();
        let mut gate: Option<(Verdict, String)> = None;
        match gem {
            Gem::Zircon => {
                let mf = m.m_factor();
                thr.push((zircon_saturation_zr_ppm(mf, t_k), "Boehnke et al. 2013 Chem. Geol. 351:324, Eq. 2"));
                at_range(&mut outside, "T", t_c, ZIRCON_T_C.0, ZIRCON_T_C.1, "C");
                at_range(&mut outside, "M", mf, ZIRCON_M.0, ZIRCON_M.1, "");
                at_range(&mut outside, "melt SiO2", m.sio2_anhydrous(), ZIRCON_SIO2_WT.0, ZIRCON_SIO2_WT.1, "wt%");
                if a_nk < 1.0 {
                    outside.push(format!("peralkaline melt (A/NK {a_nk:.2}); the equation is not for them"));
                }
                if p_kbar > ZIRCON_P_KBAR_MAX {
                    outside.push(format!("P {p_kbar:.1} kbar above the 25 kbar of the runs"));
                }
            }
            Gem::Beryl => {
                thr.push((
                    be_ppm_of_beo(BERYL_BEO_PPM),
                    "Evensen et al. 1999 via Evensen 2001 Ch. 3: about 400 ppmw BeO at 700 C, simple peraluminous haplogranitic melt",
                ));
                at_point(&mut outside, "T", t_c, BERYL_T_C, "C");
                if (t_c - BERYL_T_C).abs() > 1e-9 {
                    outside.push("the source says beryl saturation is strongly T-dependent and gives no function".to_string());
                }
                if asi < 1.0 {
                    outside.push(format!("metaluminous melt (A/CNK {asi:.2}); the source's is peraluminous"));
                }
            }
            Gem::Spodumene => {
                thr.extend(SPODUMENE_LI_PPM.iter().copied());
                at_range(&mut outside, "T", t_c, 550.0, 750.0, "C");
                at_point(&mut outside, "P", p_kbar * MPA_PER_KBAR, 500.0, "MPa");
            }
            Gem::Tourmaline => {
                thr.push((b_ppm_of_b2o3_wt(TOURMALINE_B2O3_WT), "Maner 2017 p. 118 (secondary, Wolf & London 1997): more than 2 wt% B2O3 at 750 C"));
                if t_c > TOURMALINE_T_MAX_C {
                    gate = Some((Verdict::Undersaturated, format!("T {t_c:.0} C above {TOURMALINE_T_MAX_C:.0} C, where Maner's tourmaline was not stable")));
                } else if asi < TOURMALINE_ASI_MIN {
                    gate = Some((Verdict::Undersaturated, format!("A/CNK {asi:.2} below the {TOURMALINE_ASI_MIN} the source needs")));
                }
                at_point(&mut outside, "T", t_c, TOURMALINE_T_MAX_C, "C");
                at_point(&mut outside, "P", p_kbar * MPA_PER_KBAR, 200.0, "MPa");
            }
            Gem::Topaz => {
                if asi >= 1.0 {
                    thr.push((TOPAZ_F_WT * 1.0e4, "Dolejs & Baker 2001/2002 abstracts: 1.7 wt% F, peraluminous melt, 720 C, 100 MPa"));
                } else if a_nk < 1.0 {
                    gate = Some((Verdict::NoSourcedThreshold, format!("peralkaline (A/NK {a_nk:.2}): the abstract's F sink is cryolite at {CRYOLITE_F_WT} wt% F, not topaz")));
                } else {
                    gate = Some((Verdict::NoSourcedThreshold, format!("metaluminous (A/CNK {asi:.2}): the abstract's F sink is fluorite (below {FLUORITE_F_WT_CAP} wt% F in a Ca-rich melt), no topaz threshold")));
                }
                at_point(&mut outside, "T", t_c, TOPAZ_T_C, "C");
                at_point(&mut outside, "P", p_kbar * MPA_PER_KBAR, TOPAZ_P_KBAR * MPA_PER_KBAR, "MPa");
            }
            Gem::Corundum => {
                let (verdict, why) = if m.corundum_mol > 0 {
                    (Verdict::Saturated, format!("equilibrate puts {} mol corundum in the assemblage (A/CNK {asi:.2})", m.corundum_mol))
                } else {
                    (Verdict::Undersaturated, format!("no corundum in the equilibrate assemblage (A/CNK {asi:.2}): the excess alumina is in other phases"))
                };
                v.push(Saturation { gem, verdict, c_ppm: 0.0, thresholds: Vec::new(), excess_each: Vec::new(), excess_mol: m.corundum_mol.max(0), outside, why });
                continue;
            }
            // (never in `GEMS`: fluorite is the F sink of `fluorite_*`, tested in the loop, not here)
            Gem::Fluorite => continue,
        }
        let n_key = m.mol[key as usize];
        let excess_each: Vec<i64> = thr.iter().map(|t| excess_formula_units(gem, n_key, m.mass_g, t.0)).collect();
        let (verdict, why) = match gate {
            Some(g) => g,
            None => {
                let vd = verdict_of(c, &thr);
                let shown: Vec<String> = thr.iter().map(|t| format!("{:.4}", t.0)).collect();
                (vd, format!("{} {c:.4} ppm against {} ppm", key.sign(), shown.join(" / ")))
            }
        };
        let hi_i = thr.iter().enumerate().max_by(|a, b| a.1.0.partial_cmp(&b.1.0).unwrap_or(std::cmp::Ordering::Equal)).map(|x| x.0);
        let excess_mol = if verdict == Verdict::Saturated { hi_i.map_or(0, |i| excess_each[i]) } else { 0 };
        v.push(Saturation { gem, verdict, c_ppm: c, thresholds: thr, excess_each, excess_mol, outside, why });
    }
    v
}

/// The residual fraction (of the melt as it is now) at which a melt of `c_ppm` reaches `sat_ppm` if it keeps
/// crystallising with the bulk partition coefficient `d` (Rayleigh, `C/C0 = F^(D-1)`): `Some(1)` if it already has;
/// `None` if the element is not incompatible (D >= 1: it never gets there).
pub fn further_fractionation(c_ppm: f64, sat_ppm: f64, d: f64) -> Option<f64> {
    if c_ppm >= sat_ppm {
        return Some(1.0);
    }
    if c_ppm <= 0.0 || d >= 1.0 {
        return None;
    }
    Some(libm::pow(c_ppm / sat_ppm, 1.0 / (1.0 - d)))
}

// ---------------------------------------------------------------------------
// The gems taken out of the melt, in the loop
// ---------------------------------------------------------------------------

/// The gems whose key element is a flux or Be, crystallised inside `crust::differentiate_melt` (module doc 2b).
pub const FLUX_GEMS: [Gem; 4] = [Gem::Beryl, Gem::Spodumene, Gem::Tourmaline, Gem::Topaz];

/// The mass the flux elements (F, B, Li: bare atoms in the ledgers) add to a melt's own, g.
pub fn flux_g(u: &[i64; N_EL]) -> f64 {
    [El::F, El::B, El::Li].iter().map(|&e| u[e as usize] as f64 * atomic_weight(e).unwrap_or(0.0)).sum()
}

/// The oxygen of the plain oxide of one mole of `e`, in halves of a mole (H2O 1, Na2O 1, FeO 2, Al2O3 3, SiO2 4: the table
/// `thermo::redox_reconcile` reads), and 0 for an element the liquid's ledger carries with no oxygen of its own.
pub fn oxide_o_halves(e: El) -> i64 {
    match e {
        El::H | El::Na | El::K => 1,
        El::Mg | El::Ca | El::Fe => 2,
        El::Al => 3,
        El::C | El::Si | El::Ti => 4,
        _ => 0,
    }
}

impl Gem {
    /// The oxygen, in halves of a mole, of the plain oxides of the handled cations of one formula unit: what leaves the liquid's ledger with them
    /// (module doc 2b).
    pub fn oxide_o_halves(self) -> i64 {
        self.formula().iter().filter(|f| f.0 != El::O).map(|&(e, k)| oxide_o_halves(e) * k).sum()
    }
}

/// The half moles of oxygen the gems took so far, carried exactly: the oxygen taken is always the nearest whole mole to the plain oxides' own, so
/// the liquid's oxygen never drifts from its oxides' by more than half a mole however many gems leave.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct OxygenCarry {
    /// What the plain oxides of everything taken hold, halves of a mole.
    pub halves: i64,
    /// The oxygen taken, moles.
    pub taken: i64,
}

/// What a gem took out of the melt's ledgers in one step, whole moles.
#[derive(Clone, Debug, PartialEq)]
pub struct Crystallised {
    pub gem: Gem,
    /// Formula units.
    pub mol: i64,
    /// Everything that left the ledgers: the key element (and the formula's other trace elements) from the trace ledger, the handled cations and
    /// the oxygen of their plain oxides from the liquid's.
    pub elements: [i64; N_EL],
}

impl Crystallised {
    /// The gem's mass by its formula, g (the elements' own mass is that of `elements`).
    pub fn mass_g(&self) -> f64 {
        self.mol as f64 * self.gem.molar_mass()
    }
}

/// The most formula units of `gem` (up to `want`) the ledgers hold the elements of: the handled cations in `liq`, the others in `u`, Fe from
/// `fe_free` (the Fe2+ the liquid has to give).
fn units_available(gem: Gem, want: i64, liq: &[i64; N_EL], u: &[i64; N_EL], fe_free: i64) -> i64 {
    let mut n = want;
    for &(e, k) in gem.formula() {
        if e == El::O {
            continue;
        }
        let have = if e == El::Fe {
            fe_free
        } else if thermo::handled(e) {
            liq[e as usize]
        } else {
            u[e as usize]
        };
        n = n.min(have.max(0) / k);
    }
    n.max(0)
}

impl Gem {
    /// The A/CNK below which the sources say the mineral is not stable (topaz: the peraluminous melt of the abstracts, 1.0; tourmaline: Maner 2017's
    /// 1.2); `None` for the others (beryl's and spodumene's sources give none). A gem may not take the melt under it (`crystallise_from`).
    pub fn asi_floor(self) -> Option<f64> {
        match self {
            Gem::Topaz => Some(1.0),
            Gem::Tourmaline => Some(TOURMALINE_ASI_MIN),
            _ => None,
        }
    }
}

/// The most formula units of `gem` that leave the liquid `liq` with its alumina floors kept (module doc 2b): every formula has Al (and some Na)
/// and takes it from the melt's excess alumina, so (1) the liquid keeps Al at least its Na + K (the G25 melt has no peralkaline composition:
/// `thermo` could not solve it, `Infeasible`), with a few moles in hand, and (2) A/CNK, in moles of oxides, stays at or above `Gem::asi_floor`.
fn units_within_alumina(gem: Gem, liq: &[i64; N_EL]) -> i64 {
    let g = |e: El| liq[e as usize] as f64;
    let k = |e: El| gem.formula().iter().find(|f| f.0 == e).map_or(0.0, |f| f.1 as f64);
    let (al, na, kk, ca) = (g(El::Al), g(El::Na), g(El::K), g(El::Ca));
    let (a, nn) = (k(El::Al), k(El::Na));
    let mut n = f64::INFINITY;
    let margin = (2.0f64).max(1.0e-5 * al);
    if a - nn > 0.0 {
        n = n.min((al - na - kk - margin) / (a - nn));
    } else if (a > 0.0 || nn > 0.0) && al - na - kk - margin < 0.0 {
        // (a formula with no Al and no Na, fluorite, takes none of the alumina: no floor)
        n = n.min(0.0);
    }
    if let Some(floor) = gem.asi_floor() {
        let slack = 0.5 * al - floor * (ca + 0.5 * (na + kk));
        let per = 0.5 * a - floor * 0.5 * nn;
        if per > 0.0 {
            n = n.min(slack / per);
        } else if slack < 0.0 {
            n = n.min(0.0);
        }
    }
    if n.is_finite() { libm::floor(n.max(0.0)) as i64 } else { i64::MAX }
}

/// Crystallise up to `want` formula units of `gem` out of the melt: the key element and the formula's other bare atoms from `u`, the handled
/// cations from `liq` with the oxygen of their plain oxides (module doc 2b), whole moles. `None` if the ledgers hold the elements of no unit, or
/// the alumina floors (`units_within_alumina`) leave none.
/// The liquid's Fe2+ is the Fe over what its oxygen says is ferric (`thermo::redox_reconcile`'s own rule: the bulk's oxygen over its oxides'),
/// less two moles in reserve.
pub fn crystallise_from(gem: Gem, want: i64, liq: &mut [i64; N_EL], u: &mut [i64; N_EL], carry: &mut OxygenCarry) -> Option<Crystallised> {
    let (o, fe) = (El::O as usize, El::Fe as usize);
    let h_sum: i128 = ELS.iter().map(|&e| oxide_o_halves(e) as i128 * liq[e as usize] as i128).sum();
    let d_h = 2 * liq[o] as i128 - h_sum;
    let ferric = if d_h > 0 { (d_h + 1) / 2 } else { 0 };
    let fe_free = (liq[fe] as i128 - ferric - 2).max(0) as i64;
    let n = units_available(gem, want, liq, u, fe_free).min(units_within_alumina(gem, liq));
    if n <= 0 {
        return None;
    }
    let mut el = [0i64; N_EL];
    for &(e, k) in gem.formula() {
        if e != El::O {
            el[e as usize] = n * k;
        }
    }
    carry.halves += gem.oxide_o_halves() * n;
    let o_take = ((carry.halves + 1) / 2 - carry.taken).clamp(0, liq[o]);
    carry.taken += o_take;
    el[o] = o_take;
    for e in 0..N_EL {
        if thermo::handled(ELS[e]) {
            liq[e] -= el[e];
        } else {
            u[e] -= el[e];
        }
    }
    Some(Crystallised { gem, mol: n, elements: el })
}

// ---------------------------------------------------------------------------
// Depth, the record
// ---------------------------------------------------------------------------

/// Depth, km, of `p_kbar` in a crust of `CM_DENSITY` on the planet of `set` (the inverse of `Settings::moho_p_kbar`).
pub fn depth_km(p_kbar: f64, set: &Settings) -> f64 {
    p_kbar * 1.0e8 / (CM_DENSITY * set.gravity_m_s2) / 1.0e3
}

/// The trace elements the record tracks: the key element of each gem it removes.
pub const TRACKED: [El; 5] = [El::Zr, El::Be, El::Li, El::B, El::F];

/// A gem that crystallised (or, `Disputed`, would have) at one step.
#[derive(Clone, Debug, PartialEq)]
pub struct GemEvent {
    pub gem: Gem,
    /// The step (index into `Differentiation::steps`), its temperature, pressure and depth.
    pub step: usize,
    pub t_c: f64,
    pub p_kbar: f64,
    pub depth_km: f64,
    /// `Saturated` (crystallised: `mol` formula units left the melt, or, corundum, are the engine's own crystals) or
    /// `Disputed` (nothing left: `would_mol` is what each threshold would take).
    pub verdict: Verdict,
    pub mol: i64,
    pub would_mol: Vec<i64>,
    pub mass_g: f64,
    /// The melt's concentration of the key element before the step's gem, ppm, and the highest threshold.
    pub c_ppm: f64,
    pub sat_ppm: f64,
    pub outside: Vec<String>,
}

/// What the walk down the melt's path found.
#[derive(Clone, Debug, PartialEq)]
pub struct GemRecord {
    /// Every event, in step order.
    pub events: Vec<GemEvent>,
    /// The full test at every step.
    pub per_step: Vec<Vec<Saturation>>,
    /// The key moles each tracked element lost to gems, and what the melt's last step holds of it after that.
    pub taken: [i64; N_EL],
    pub melt_left: [i64; N_EL],
    /// What the F sinks that are not gems (fluorite: `MeltStep::sinks`) took, moles of each element (not in `taken`, which is the gems').
    pub sunk: [i64; N_EL],
    /// The input magma's mass, g.
    pub input_g: f64,
}

impl GemRecord {
    /// Whole formula units of `gem` that crystallised.
    pub fn moles(&self, gem: Gem) -> i64 {
        self.events.iter().filter(|e| e.gem == gem && e.verdict == Verdict::Saturated).map(|e| e.mol).sum()
    }

    /// Mass of `gem` that crystallised, g.
    pub fn mass_g(&self, gem: Gem) -> f64 {
        self.events.iter().filter(|e| e.gem == gem && e.verdict == Verdict::Saturated).map(|e| e.mass_g).sum()
    }

    /// Moles of `gem` per kilogram of the input magma.
    pub fn mol_per_kg(&self, gem: Gem) -> f64 {
        if self.input_g > 0.0 { self.moles(gem) as f64 / (self.input_g / 1000.0) } else { 0.0 }
    }

    /// The gems' mass as a share of the input magma.
    pub fn mass_share(&self) -> f64 {
        if self.input_g > 0.0 { GEMS.iter().map(|&g| self.mass_g(g)).sum::<f64>() / self.input_g } else { 0.0 }
    }

    /// The event of `gem` at the hottest step it formed (the first).
    pub fn first(&self, gem: Gem) -> Option<&GemEvent> {
        self.events.iter().find(|e| e.gem == gem && e.verdict == Verdict::Saturated)
    }

    /// How close `gem` came: the largest melt concentration over the highest threshold on the path, and the step.
    pub fn closest(&self, gem: Gem) -> Option<(f64, usize)> {
        let mut best: Option<(f64, usize)> = None;
        for (i, st) in self.per_step.iter().enumerate() {
            if let Some(r) = st.iter().find(|s| s.gem == gem).and_then(|s| s.ratio()) {
                if best.is_none_or(|b| r > b.0) {
                    best = Some((r, i));
                }
            }
        }
        best
    }
}

/// The moles of corundum in a step's crystals (the engine's own: the crystal list's mass share).
fn corundum_in_step(s: &MeltStep, input_g: f64) -> i64 {
    let pct = s.crystals.iter().find(|c| c.0 == "Corundum").map_or(0.0, |c| c.1);
    libm::round(pct / 100.0 * s.crystal_frac * input_g / molar_mass(Phase::Corundum)) as i64
}

/// Walk the steps of `d` (module doc 3): test every gem in the residual liquid, crystallise the saturated ones
/// out of it in whole moles, record where. The four gems of `FLUX_GEMS` were already crystallised in the loop if the differentiation was made with
/// `MeltPath::gems` (its steps carry their tests and takes): the record reads them there; zircon and corundum are tested here either way.
pub fn gem_record(d: &Differentiation, planet: &Settings) -> GemRecord {
    let input_g = quench::glass_mass_g(&d.input);
    let mut scale = [1.0f64; N_EL];
    let mut mass_scale = 1.0f64;
    let mut taken = [0i64; N_EL];
    let mut sunk = [0i64; N_EL];
    let mut events = Vec::new();
    let mut per_step = Vec::with_capacity(d.steps.len());
    let mut melt_left = [0i64; N_EL];
    for (i, s) in d.steps.iter().enumerate() {
        if s.liquid_mass_g <= 0.0 {
            per_step.push(Vec::new());
            continue;
        }
        let looped = !s.gem_tests.is_empty();
        let mut mol = [0i64; N_EL];
        for e in TRACKED {
            mol[e as usize] = libm::round(s.trace.melt_mol[e as usize] as f64 * scale[e as usize]) as i64;
        }
        let mut mass = s.liquid_mass_g * mass_scale;
        let mut tests = saturation(&GemMelt { oxide_wt: s.liquid_wt, mass_g: mass, mol: &mol, corundum_mol: corundum_in_step(s, input_g) }, s.t_c, s.p_kbar);
        if looped {
            // the four gems were tested (on the melt before they left) and crystallised in the loop
            for t in tests.iter_mut().filter(|t| FLUX_GEMS.contains(&t.gem)) {
                if let Some(l) = s.gem_tests.iter().find(|x| x.gem == t.gem) {
                    *t = l.clone();
                }
            }
            for c in &s.gems {
                for e in TRACKED {
                    if c.gem.key() == e {
                        taken[e as usize] += c.mol * c.gem.key_per_formula();
                    }
                }
            }
        }
        // the F sinks that are not gems (fluorite): events of what the loop took; `c_ppm` is the melt's F before the step's take
        for c in &s.sinks {
            for e in 0..N_EL {
                sunk[e] += c.elements[e];
            }
            events.push(GemEvent {
                gem: c.gem,
                step: i,
                t_c: s.t_c,
                p_kbar: s.p_kbar,
                depth_km: depth_km(s.p_kbar, planet),
                verdict: Verdict::Saturated,
                mol: c.mol,
                would_mol: Vec::new(),
                mass_g: c.mass_g(),
                c_ppm: ppm(El::F, s.trace.melt_mol[El::F as usize] + c.elements[El::F as usize], s.liquid_mass_g),
                sat_ppm: 0.0,
                outside: Vec::new(),
            });
        }
        for t in tests.iter() {
            let ev = |mol: i64, would: Vec<i64>, mass_g: f64| GemEvent {
                gem: t.gem,
                step: i,
                t_c: s.t_c,
                p_kbar: s.p_kbar,
                depth_km: depth_km(s.p_kbar, planet),
                verdict: t.verdict,
                mol,
                would_mol: would,
                mass_g,
                c_ppm: t.c_ppm,
                sat_ppm: t.highest().unwrap_or(0.0),
                outside: t.outside.clone(),
            };
            let in_loop = looped && FLUX_GEMS.contains(&t.gem);
            match (t.gem, t.verdict) {
                (Gem::Corundum, Verdict::Saturated) => events.push(ev(t.excess_mol, Vec::new(), t.excess_mol as f64 * t.gem.molar_mass())),
                (_, Verdict::Disputed) => events.push(ev(0, t.excess_each.clone(), 0.0)),
                (g, Verdict::Saturated) if in_loop => {
                    // what the loop took (it may be less than the test's excess: an element of the formula ran out)
                    let mol_taken: i64 = s.gems.iter().filter(|c| c.gem == g).map(|c| c.mol).sum();
                    if mol_taken > 0 {
                        events.push(ev(mol_taken, Vec::new(), mol_taken as f64 * g.molar_mass()));
                    }
                }
                (g, Verdict::Saturated) if t.excess_mol > 0 => {
                    let k = g.key() as usize;
                    let key_mol = t.excess_mol * g.key_per_formula();
                    let gem_mass = t.excess_mol as f64 * g.molar_mass();
                    if mol[k] > 0 {
                        scale[k] *= (mol[k] - key_mol) as f64 / mol[k] as f64;
                    }
                    mol[k] -= key_mol;
                    taken[k] += key_mol;
                    mass_scale *= (mass - gem_mass) / mass;
                    mass -= gem_mass;
                    events.push(ev(t.excess_mol, Vec::new(), gem_mass));
                }
                _ => {}
            }
        }
        melt_left = mol;
        per_step.push(tests);
    }
    GemRecord { events, per_step, taken, melt_left, sunk, input_g }
}

// ---------------------------------------------------------------------------
// The fluid and the emerald setting
// ---------------------------------------------------------------------------

/// The exsolved fluid's metals and halogens (`Differentiation::fluid_traces`), each as (moles, ppm of the fluid).
#[derive(Clone, Debug, PartialEq)]
pub struct FluidRecord {
    pub fluid_g: f64,
    pub cl_mol_kg: Option<f64>,
    /// Cu and Sn (the porphyry-type metals), F and Cl.
    pub cu: (i64, f64),
    pub sn: (i64, f64),
    pub f: (i64, f64),
    pub cl: (i64, f64),
}

/// An emerald setting (Zwaan et al. 2005): Be from a late granitic melt or fluid meeting Cr in a mafic or
/// ultramafic host. Recorded with its sources; there is no threshold behind it.
#[derive(Clone, Debug, PartialEq)]
pub struct EmeraldSetting {
    pub possible: bool,
    /// The Be source: the residual liquid that froze (moles, ppm of it) and the fluid's own (none sourced).
    pub be_residual: (i64, f64),
    pub be_fluid_mol: i64,
    pub be_fluid_has_sourced_d: bool,
    /// The Cr host: the kept cumulates (moles, ppm of them), their anhydrous SiO2 wt%, and whether they are mafic or
    /// ultramafic (below `MAFIC_SIO2_MAX`). The foundered cumulates' Cr (in the mantle, out of reach) is listed.
    pub cr_host: (i64, f64),
    pub host_sio2_wt: f64,
    pub host_mafic: bool,
    pub cr_foundered_mol: i64,
    pub fluid: FluidRecord,
    pub why: String,
}

/// The fluid's record of `d`.
pub fn fluid_record(d: &Differentiation) -> FluidRecord {
    let fluid_g = d.gases.mass_g();
    let at = |e: El| {
        let n = d.fluid_traces[e as usize];
        (n, if fluid_g > 0.0 { n as f64 * atomic_weight(e).unwrap_or(0.0) / fluid_g * 1.0e6 } else { 0.0 })
    };
    FluidRecord { fluid_g, cl_mol_kg: d.fluid_cl_freeze_mol_kg, cu: at(El::Cu), sn: at(El::Sn), f: at(El::F), cl: at(El::Cl) }
}

/// The emerald setting of `d` (module doc 4).
pub fn emerald_setting(d: &Differentiation) -> EmeraldSetting {
    let fluid = fluid_record(d);
    let liq_g = quench::glass_mass_g(&d.liquid);
    let kept_g = quench::glass_mass_g(&d.cumulates_kept);
    let be_res = d.liquid.el[El::Be as usize];
    let cr_host = d.cumulates_kept.el[El::Cr as usize];
    let host_sio2 = if kept_g > 0.0 { quench::glass_oxides(&d.cumulates_kept).anhydrous().get(Ox::SiO2) } else { 0.0 };
    let host_mafic = kept_g > 0.0 && host_sio2 < MAFIC_SIO2_MAX;
    let be_unsourced = d.trace_notes.unpartitioned.contains(&(El::Be, "fluid".to_string()));
    let possible = be_res + d.fluid_traces[El::Be as usize] > 0 && fluid.fluid_g > 0.0 && host_mafic && cr_host > 0;
    let why = format!(
        "Be {} mol in the residual liquid ({:.2} ppm), {} mol in the fluid{}; Cr {} mol in the kept cumulates (SiO2 {:.1} wt%: {}); a fluid of {:.3e} g",
        be_res,
        ppm(El::Be, be_res, liq_g),
        d.fluid_traces[El::Be as usize],
        if be_unsourced { " (no sourced fluid/melt D for Be: the engine's fluid carries none)" } else { "" },
        cr_host,
        host_sio2,
        if host_mafic { "mafic or ultramafic" } else { "not mafic" },
        fluid.fluid_g
    );
    EmeraldSetting {
        possible,
        be_residual: (be_res, ppm(El::Be, be_res, liq_g)),
        be_fluid_mol: d.fluid_traces[El::Be as usize],
        be_fluid_has_sourced_d: !be_unsourced,
        cr_host: (cr_host, ppm(El::Cr, cr_host, kept_g)),
        host_sio2_wt: host_sio2,
        host_mafic,
        cr_foundered_mol: d.cumulates_foundered.el[El::Cr as usize],
        fluid,
        why,
    }
}

#[cfg(test)]
#[path = "../../../tests/world/chem/gems__tests.rs"]
mod tests;
