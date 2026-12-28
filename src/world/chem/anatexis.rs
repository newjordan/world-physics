//! Crustal melting (anatexis): a buried sediment or crustal layer heated past mica
//! breakdown partially melts; the melt separates and rises as granite, carrying its
//! traces; that granite then crystallises toward pegmatite (the realistic source of
//! beryl, tourmaline and spodumene gems).
//!
//! Sources (the extract is source notes: anatexis.md; every number below is in it,
//! with its section and the status of the copy; the raw copies are in
//! source notes: raw-anatexis/):
//! - the reactions and temperatures: Weinberg & Hasalova 2015 (Lithos 212-215:158; extract sec.
//!   1.1): muscovite breakdown 650-750 C, biotite breakdown 750-850 C, amphibole 850-900 C, all
//!   mildly P-dependent; melt yields: muscovite up to about 15%, biotite below 5% at amphibolite
//!   grade and above 10% only well into granulite grade; their quote of Hasalova et al. 2008 (an
//!   Ms-Bt granite, no added H2O, 9 kbar: first melt 670 C, 1% at 700 C, about 7.5% at 800 C);
//! - the melt-escape threshold: Morris et al. 2026 (Commun. Earth Environ.; author manuscript
//!   lines 61-84): melt is extracted at 7 vol.% (the melt-connectivity threshold), at 8 kbar, from
//!   an average Precambrian greywacke (fluid-saturated solidus 668 C, biotite exhausted 840 C,
//!   extraction steps at 803, 829, 836 C);
//! - the source rock: Qiu 2011 (PhD, Univ. Maryland) Tables 5-2 to 5-4 (the Ivrea-Verbano
//!   metapelites "kinzigites", their leucosomes and the residual "stronalites": majors, Li, Be, Zr
//!   from Bea & Montero 1999 and Qiu's own Li); Rudnick & Gao 2003 Table 3 (the upper continental
//!   crust: Li 24, Be 2.1, B 17, F 557, Sn 2.1 ppm), the stand-in where a rock's own traces are
//!   not known;
//! - Li partition into the residue's minerals: Morris et al. 2026 lines 24-37 (published
//!   mineral/melt D ranges: quartz 0.05-0.45, plagioclase 0.02-0.50, alkali feldspar 0.01-0.14,
//!   muscovite 0.50-1.12, cordierite 0.14-4.0, biotite 0.8-32.8; biotite static 1.67 and their
//!   composition- and T-dependent model 0.29-0.37 for ordinary metasedimentary biotite); every other
//!   D is `trace.rs`'s (Be in biotite, K-feldspar, quartz, muscovite, plagioclase An 0.21-0.41, from
//!   Evensen 2001; Li in garnet, amphibole, the pyroxenes);
//! - zircon saturation: Boehnke et al. 2013 Eq. 2 (`trace::zircon_saturation_zr_ppm`): the melt model
//!   has no zircon, so the melt holds at most the saturation Zr and the rest stays in the residue;
//! - the pegmatite stage: Cerny 1991 (Geoscience Canada 18; Part II Table 1: the composition of
//!   typical fertile granites), Bradley & McCauley 2013 (USGS OF 2013-1008: LCT pegmatites are the last,
//!   most fractionated parts of S-type granites, formed at about 3 kbar), Evensen 2001 (beryl: 400 ppmw
//!   BeO at 700 C; pegmatites need a residual melt fraction at or below 0.05), Morris et al. 2026
//!   (spodumene-grade Li needs 85-93 vol.% fractionation of a 100 ppm Li source), and the thresholds of
//!   `gems.rs` (Maneta et al. 2014 against Gardiner et al. 2024 for spodumene, Maner 2017 for tourmaline,
//!   Dolejs & Baker for topaz).
//!
//! THE MODEL, stated.
//!  1. `melt_layer`: the layer's handled elements (`crust::handled_part`) go to `thermo::equilibrate`
//!     (the G25 melt and the igneous solid solutions: biotite, one ternary feldspar, garnet,
//!     orthopyroxene, ilmenite, amphibole, spinel; muscovite, paragonite, kyanite, sillimanite, quartz,
//!     rutile as pure end-members). The liquid's elements are the melt, the crystals the residue. The
//!     traces (`trace::ENGINE_ELS`) are split by batch equilibrium, `C_L = C_0 / (D + F (1 - D))`, F the
//!     melt's mass share of the layer, D the residue's mass-weighted bulk D; an element with no sourced D
//!     in a phase is not taken up by that phase ("not known", listed in the notes: the upper bound of the
//!     sourced phases alone, as `trace.rs` has it). Mn, P, Ni, S ... follow the mass (D = 1). The solve is `equilibrate`'s own:
//!     it tests the converged state for stability and so returns the global minimum of the whole solution set (no solve
//!     with a solution left out is lower: `the_full_solve_is_never_above_a_leave_one_out_solve_over_the_anatexis_grid`).
//!  2. THE ESCAPE: the melt leaves the layer when its VOLUME fraction reaches `MELT_ESCAPE_VOL` (melt
//!     density by `magma::melt_density`, the crystals' by `crust::crystals_mass_volume`). The whole melt
//!     leaves (the source gives no trapped fraction). `anatexis_path` heats the layer in steps, takes the
//!     melt out each time it reaches the threshold and goes on with the drier residue; the granite is the
//!     sum of the extractions.
//!  3. `granite_to_pegmatite`: the granite melt crystallises at upper-crust pressure by
//!     `crust::differentiate_melt` (fractional, G25 melt; foundering is evaluated at the emplacement depth),
//!     its traces by `trace.rs`'s D's with Li by this file's D's as well (`MeltPath::li_d`), and the melt carries its own F, B and Li into the
//!     melt model at every step (`MeltPath::fluxes`; `thermo` module doc, THE FLUXES), so that it does not freeze at the flux-free
//!     minimum, about 670 C with 70% of it left, but goes on to its last 2% at about 520 C. `gems.rs` tests the melt at every step and
//!     beryl, spodumene, tourmaline and topaz crystallise IN THE LOOP where it saturates them, taking their elements (key element,
//!     cations, the oxygen of their oxides) out of the melt, so the flux budget the next step is given has dropped by them
//!     (`MeltPath::gems`). How far each gem needs the melt to crystallise is read two ways: where the equilibrium path saturates it,
//!     and, past where the path ends, the Rayleigh extrapolation with the path's own bulk D (`gems::further_fractionation`).
//!
//! Judgments (the sources print none of these):
//! - the rock's water is its structural water: the loss on ignition where a source gives one (Qiu's
//!   kinzigites, 0.99 wt%: it includes CO2 and graphite's loss, so it is an upper bound of the water),
//!   else the most H2O the rock holds with no free fluid at 550 C (`fluid_absent_h2o_wt`): fluid-absent
//!   melting, the case of Weinberg & Hasalova's yields;
//! - all iron is FeO (the G25 model puts the ferric iron where the equilibrium wants it);
//! - the anatectic melt's B, F and Sn are UPPER bounds: no source gives their D's into mica, garnet or the
//!   oxides (Wolf et al. 2018: mica, titanite and rutile hold the Sn of low-T melts back, no number);
//! - the biotite D of Li is Morris et al.'s static 1.67 unless asked otherwise (`LiBiotite`); the ternary
//!   feldspar of a step's phase list is read as plagioclase for Li (the step list carries no composition:
//!   the Li D's of plagioclase and K-feldspar are both well below 1);
//! - the foundering of the pegmatite path is evaluated at the emplacement depth (no foundering of granite);
//! - THE LAST MELT'S FLUORINE (11-26): with topaz the only F sink (`PegmatiteOpts::f_sinks` off) the flux-bearing granite melt (kinzigite 2538 ppm F, R&G 2378) ends at 2% of
//!   itself carrying 8-9 wt% F, the sources' pegmatite melts 1.7-4.2 (`gems.rs`: topaz and cryolite saturation); topaz is Al-limited (it takes 2 Al per 2 F out of the
//!   melt's EXCESS alumina, `gems::units_within_alumina`: A/CNK stays at or above 1; the kinzigite granite starts at 1.04, R&G's at 0.98, which has none). The sinks added
//!   11-26, each with its source (`fluxes.md` 1l, 1m): (1) the exsolved fluid, which was already wired (the melt is water-saturated from 660 C on: 6.6-9.2 wt% H2O at
//!   3 kbar) and takes F by Cassidy et al. 2022's D (1.7, or 0.8 above 63 wt% SiO2) into `fluid_traces`: D is about 1 and the fluid is 1-10% of the melt's mass, so it carries
//!   6-8% of the F with fluorite and 19% without (its D, and the books, are checked step by step in `the_exsolved_fluid_takes_the_fluorine_by_its_d_...`); (2) the micas,
//!   biotite D_F 1.5-7.2 (Icenhower & London 1997, abstract, geometric mean 3.3) and muscovite 2.2 (Price 2007, abstract): the first steps of an anatectic granite are 90%
//!   biotite, and they take 17-20% of the F; (3) FLUORITE, Dolejs & Baker 2006, which this melt (CaO 1.5 wt% at the start) saturates once it holds 0.31 wt% F, the lowest
//!   of the paper's own glasses (`gems.rs` module doc 6): it takes 56-68% of the F, holds it there while the melt shrinks, and drains the melt's Ca (CaO 1.5 -> 0.01 wt%)
//!   until the melt is Ca-poor and its F rises again (F >> 2 Ca: the paper's own point that fluorite then does not buffer F). The last melt carries 1.25 wt% F (kinzigite) and
//!   2.08 wt% (R&G upper crust), the sources' 1.7-4.2 being those of Ca-poor topaz-saturated melts; the Ca-poor melt is then peraluminous enough for topaz (R&G, 625 C) and
//!   beryl, and the kinzigite granite's topaz goes (its F was the Ca-bearing melt's). Not in the model: F in lepidolite and the Li-F micas, cryolite, apatite;
//! - the size of the basis, 1e11 g, and 20 C steps, are arbitrary.
//!
//! Not in the model, on purpose: cordierite (no `Phase`, no a-x in the sets: the low-pressure pelite's
//! Be sink, Evensen's cordierite-bearing granites that never reach beryl saturation: the model's Be is
//! therefore that of a garnet-bearing, cordierite-free source); white-mica solid solutions (the only
//! sourced a-x for them, White et al. 2014's in the metapelite set, is written for ds62 and its own melt,
//! not for the G25 melt and ds636 the rest of this chapter runs on: an unpublished pairing, so muscovite
//! is the pure end-member here, its field too small and the first melt of a muscovite-rich pelite early);
//! Rb and Cs (the element book has neither); direct low-degree anatexis to pegmatite (Shaw et al. 2016:
//! the sources disagree with Cerny's fractionation and give no numbers to decide); fluid/melt D's of Li,
//! Be, B at granite conditions (none sourced).
//!
//! Transcendentals go through `libm` only (host and wasm agree).

use super::arc::{arc_parcel, ArcParcel, Wedge, DMM_HACKER, NICARAGUA_LOSS_80_100};
use super::crust::{crystals_mass_volume, differentiate_melt, handled_part, CrustError, Differentiation, LiD, MeltPath, Volatiles};
use super::gems::{self, Gem, GemRecord};
use super::layer::{Glass, Layer, LayerError};
use super::magma;
use super::oxide::{Ox, Oxides};
use super::phase::atomic_weight;
use super::primary;
use super::quench;
use super::thermo::{equilibrate, oxide_weights, EqOpts, Equilibrium, ThermoError};
use super::trace::{self, Crystal, DInfo, Kind, TraceNotes};
use crate::world::matter::{El, ELS, N_EL};

const KELVIN: f64 = 273.15;

// ---------------------------------------------------------------------------
// Sourced numbers
// ---------------------------------------------------------------------------

/// Weinberg & Hasalova 2015 p. 162: muscovite-dehydration melting, C.
pub const MS_BREAKDOWN_T_C: (f64, f64) = (650.0, 750.0);
/// The same: biotite-dehydration melting of quartzo-feldspathic rocks, C.
pub const BT_BREAKDOWN_T_C: (f64, f64) = (750.0, 850.0);
/// The same: amphibole-dehydration melting, C.
pub const AMPH_BREAKDOWN_T_C: (f64, f64) = (850.0, 900.0);
/// Weinberg & Hasalova 2015 p. 169: muscovite breakdown "may reach up to ~15% melt"; biotite breakdown gives
/// "<5%" at amphibolite grade and more than 10% only "well into granulite facies".
pub const MS_YIELD_MAX: f64 = 0.15;
pub const BT_YIELD_AMPHIBOLITE_MAX: f64 = 0.05;
pub const BT_YIELD_GRANULITE_MIN: f64 = 0.10;
/// Hasalova et al. 2008 as Weinberg & Hasalova 2015 p. 169 quote it (Ms-Bt granite, no added H2O, 9 kbar): (T, melt fraction) at
/// 700 C and 800 C, and where melting starts, C.
pub const HASALOVA_NO_H2O: [(f64, f64); 2] = [(700.0, 0.01), (800.0, 0.075)];
pub const HASALOVA_SOLIDUS_C: f64 = 670.0;
/// Vielzeuf & Holloway 1988 as Webb, Powell & McLaren quote it (SECONDARY): the melt fraction of the Cabo Ortegal metapelite goes
/// from 0.10 to 0.60 over 850-900 C (the biotite-out step).
pub const VH88_STEP: ((f64, f64), (f64, f64)) = ((850.0, 0.10), (900.0, 0.60));
/// Morris et al. 2026 (8 kbar, average Precambrian greywacke): the temperature biotite is exhausted at, C.
pub const MORRIS_BT_OUT_C: f64 = 840.0;
/// Morris et al. 2026 lines 61-84: the melt-connectivity threshold at which the melt is extracted, volume fraction.
pub const MELT_ESCAPE_VOL: f64 = 0.07;
/// Qiu 2011 Table 5-4 (mean Li, ppm): kinzigites (the source), leucosomes, stronalites (the residue; Schnetger 1994's 14 and Sighinolfi
/// & Gorgoni 1977's 15 as well).
pub const QIU_LI: [(&str, f64); 5] = [("kinzigites", 79.0), ("leucosomes", 7.0), ("stronalites", 8.0), ("stronalites (Schnetger)", 14.0), ("stronalites (Sighinolfi)", 15.0)];
/// Evensen 2001 abstract via `gems.rs`: beryl pegmatites need the residual melt fraction at or below this.
pub const BERYL_F_MAX: f64 = gems::BERYL_PEGMATITE_F;
/// Morris et al. 2026 (lines 152-157): the fractionation, vol.%, to reach the Cornubian G1-G4 granites' Li ("before 90", sometimes before
/// the 75 vol.% particle-locking threshold) and the G5 / aplite Li (85-93) from a 100 ppm Li source.
pub const MORRIS_FRACTIONATION_VOL: (f64, f64) = (75.0, 93.0);
/// Cerny 1991 Part II Table 1 (read off the page image): the composition of typical fertile granites (Li, Be, Sn ppm; F wt%).
#[derive(Clone, Copy, Debug)]
pub struct FertileGranite {
    pub name: &'static str,
    pub li: f64,
    pub be: f64,
    pub sn: f64,
    pub f_wt: f64,
    pub a_cnk: f64,
}
/// Osis Lake [LCT, peraluminous]: biotite granite, coarse-grained leucogranite, pegmatitic leucogranite; Lac du Bonnet [NYF,
/// metaluminous] leucogranite (its pegmatitic leucogranite has no Li or Be in the table: left out).
pub const CERNY_FERTILE: [FertileGranite; 4] = [
    FertileGranite { name: "Osis Lake biotite granite", li: 71.0, be: 0.7, sn: 4.8, f_wt: 0.02, a_cnk: 1.16 },
    FertileGranite { name: "Osis Lake coarse leucogranite", li: 63.0, be: 0.8, sn: 13.0, f_wt: 0.04, a_cnk: 1.29 },
    FertileGranite { name: "Osis Lake pegmatitic leucogranite", li: 10.0, be: 0.8, sn: 20.0, f_wt: 0.02, a_cnk: 1.18 },
    FertileGranite { name: "Lac du Bonnet leucogranite", li: 28.0, be: 2.9, sn: 7.9, f_wt: 0.01, a_cnk: 1.02 },
];
/// Cerny 1991 Part II p. 70 and Bradley & McCauley 2013 p. 5: the complex pegmatites are under 2% of any group.
pub const COMPLEX_PEGMATITE_SHARE_MAX: f64 = 0.02;
/// Bradley & McCauley 2013 p. 3 (London 2008): LCT pegmatites form at about this pressure, kbar.
pub const PEGMATITE_P_KBAR: f64 = 3.0;
/// The layer's mass in the sources' bulk (judgment: arbitrary; the whole-mole rounding is below 1e-6 of a ppm of any trace at it).
pub const BASIS_G: f64 = 1.0e11;

// ---------------------------------------------------------------------------
// The source rocks
// ---------------------------------------------------------------------------

/// A source rock: oxides (wt%, anhydrous, all iron as FeO), water and traces.
#[derive(Clone, Debug)]
pub struct Source {
    pub name: &'static str,
    pub oxides: Oxides,
    /// H2O, wt% of the whole rock; `None`: the most it holds with no free fluid (`fluid_absent_h2o_wt`).
    pub h2o_wt: Option<f64>,
    /// ppm by weight of the rock.
    pub traces: Vec<(El, f64)>,
    pub note: &'static str,
}

/// Qiu 2011 Table 5-2 (Bea & Montero 1999's data): the five Ivrea-Verbano kinzigites P1-P5, the mean of their majors (all iron as FeO),
/// the loss on ignition as the water (0.71-1.40 wt%, mean 0.99), the mean of their Li (120, 58, 60, 113, 46: 79.4, Table 5-4's 79), Be
/// (1.7, 1.9, 1.3, 3.9, 2.9) and Zr (339, 136, 211, 255, 204). The table gives no B, F or Sn: those are Rudnick & Gao's upper crust
/// (Table 3: 17, 557, 2.1 ppm), a stand-in.
pub fn kinzigite() -> Source {
    Source {
        name: "Ivrea kinzigite (Qiu 2011 Table 5-2, mean of P1-P5)",
        oxides: Oxides::from_pairs(&[
            (Ox::SiO2, 67.58),
            (Ox::TiO2, 0.87),
            (Ox::Al2O3, 15.86),
            (Ox::FeO, 5.526),
            (Ox::MnO, 0.082),
            (Ox::MgO, 3.148),
            (Ox::CaO, 1.492),
            (Ox::Na2O, 1.352),
            (Ox::K2O, 2.676),
        ]),
        h2o_wt: Some(0.99),
        traces: vec![(El::Li, 79.4), (El::Be, 2.34), (El::Zr, 229.0), (El::B, 17.0), (El::F, 557.0), (El::Sn, 2.1)],
        note: "B, F, Sn are Rudnick & Gao 2003's upper crust (not in Qiu's table)",
    }
}

/// Rudnick & Gao 2003 Table 3, the upper continental crust (continental-crust.md; P2O5 left out): SiO2 66.62 ... K2O 2.80; traces Li 24,
/// Be 2.1, B 17, F 557, Sn 2.1 (anatexis.md sec. 2.1; no Zr in the extract). `with_li(63.0)` is PAAS's Li (Qiu 2011 p. 42 after Teng et al. 2004).
pub fn rg_upper_crust() -> Source {
    Source {
        name: "Rudnick & Gao 2003 upper continental crust",
        oxides: Oxides::from_pairs(&[
            (Ox::SiO2, 66.62),
            (Ox::TiO2, 0.64),
            (Ox::Al2O3, 15.40),
            (Ox::FeO, 5.04),
            (Ox::MnO, 0.10),
            (Ox::MgO, 2.48),
            (Ox::CaO, 3.59),
            (Ox::Na2O, 3.27),
            (Ox::K2O, 2.80),
        ]),
        h2o_wt: None,
        traces: vec![(El::Li, 24.0), (El::Be, 2.1), (El::B, 17.0), (El::F, 557.0), (El::Sn, 2.1)],
        note: "a greywacke-like bulk (A/CNK about 1.0), not a mica-rich pelite; water: fluid-absent",
    }
}

impl Source {
    /// The same rock with another Li (ppm), e.g. PAAS's 63.
    pub fn with_li(mut self, ppm: f64) -> Source {
        for t in self.traces.iter_mut() {
            if t.0 == El::Li {
                t.1 = ppm;
            }
        }
        self
    }

    /// The same rock with another water content (wt%).
    pub fn with_h2o(mut self, wt: f64) -> Source {
        self.h2o_wt = Some(wt);
        self
    }

    /// `mass_g` grams of the rock as element moles, whole: the oxides' cations and oxygen as `primary::element_moles` has them, the water, the
    /// traces. A rock whose `h2o_wt` is `None` gets the water of `fluid_absent_h2o_wt` at `p_kbar`.
    pub fn bulk(&self, mass_g: f64, p_kbar: f64, opts: &AnatexisOpts) -> Result<[i64; N_EL], AnatexisError> {
        let h2o_wt = match self.h2o_wt {
            Some(w) => w,
            None => fluid_absent_h2o_wt(self, p_kbar, opts)?,
        };
        Ok(self.bulk_with_water(mass_g, h2o_wt))
    }

    fn bulk_with_water(&self, mass_g: f64, h2o_wt: f64) -> [i64; N_EL] {
        let dry_g = mass_g * (1.0 - h2o_wt / 100.0);
        let mut el = primary::element_moles(&primary::source_vector(&self.oxides), dry_g);
        let h2o = libm::round(mass_g * h2o_wt / 100.0 / Ox::H2O.molar_mass()) as i64;
        el[El::H as usize] += 2 * h2o;
        el[El::O as usize] += h2o;
        for &(e, ppm) in &self.traces {
            el[e as usize] += moles_of_ppm(e, ppm, mass_g);
        }
        el
    }
}

/// Whole moles of `el` in `mass_g` grams at `ppm` by weight.
pub fn moles_of_ppm(el: El, ppm: f64, mass_g: f64) -> i64 {
    libm::round(ppm * 1.0e-6 * mass_g / atomic_weight(el).unwrap_or(f64::INFINITY)) as i64
}

/// The most water (wt% of the rock) the rock holds with no free fluid at `p_kbar` and 550 C (below every solidus here): the water of
/// fluid-absent melting. Bisection over `equilibrate`'s free H2O (judgment: the reference temperature is 550 C).
pub fn fluid_absent_h2o_wt(src: &Source, p_kbar: f64, opts: &AnatexisOpts) -> Result<f64, AnatexisError> {
    let free = |w: f64| -> Result<i64, AnatexisError> {
        let el = src.bulk_with_water(1.0e9, w);
        let h = handled_part(&Glass { el, fe3: 0 });
        Ok(equilibrate(&h, p_kbar, 550.0, &opts.eq)?.fluid_h2o)
    };
    let (mut lo, mut hi) = (0.0, 6.0);
    if free(hi)? == 0 {
        return Ok(hi);
    }
    for _ in 0..12 {
        let mid = 0.5 * (lo + hi);
        if free(mid)? == 0 { lo = mid } else { hi = mid }
    }
    Ok(lo)
}

// ---------------------------------------------------------------------------
// Options and errors
// ---------------------------------------------------------------------------

/// Which D of Li for biotite (Morris et al. 2026 lines 24-37).
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum LiBiotite {
    /// The static 1.67 (their reference 11).
    Static,
    /// Their composition- and T-dependent model for ordinary metasedimentary biotite: 0.29-0.37 (geometric mean).
    Model,
    /// The geometric mean of the whole published range 0.8-32.8 (F-rich biotite at the top).
    RangeMean,
}

#[derive(Clone, Debug)]
pub struct AnatexisOpts {
    pub eq: EqOpts,
    /// The melt's volume fraction at which it leaves the layer.
    pub escape_vol: f64,
    pub li_biotite: LiBiotite,
    /// Cap the melt's Zr at zircon saturation (Boehnke 2013 Eq. 2): the rest stays in the residue.
    pub zircon_cap: bool,
}

impl Default for AnatexisOpts {
    fn default() -> AnatexisOpts {
        AnatexisOpts { eq: EqOpts::default(), escape_vol: MELT_ESCAPE_VOL, li_biotite: LiBiotite::Static, zircon_cap: true }
    }
}

#[derive(Clone, Debug, PartialEq)]
pub enum AnatexisError {
    Thermo(ThermoError),
    Crust(CrustError),
    Layer(LayerError),
    /// The element book does not close (a bug: the element).
    Closure(El),
}

impl From<ThermoError> for AnatexisError {
    fn from(e: ThermoError) -> AnatexisError {
        AnatexisError::Thermo(e)
    }
}

impl From<CrustError> for AnatexisError {
    fn from(e: CrustError) -> AnatexisError {
        AnatexisError::Crust(e)
    }
}

impl From<LayerError> for AnatexisError {
    fn from(e: LayerError) -> AnatexisError {
        AnatexisError::Layer(e)
    }
}

// ---------------------------------------------------------------------------
// The D's this file adds to trace.rs's
// ---------------------------------------------------------------------------

const MORRIS_SRC: &str = "Morris et al. 2026 lines 24-37 (published mineral/melt D's of Li)";

/// Morris et al. 2026 lines 24-26: the published mineral/melt D ranges of Li (the geometric mean is used, as `trace.rs` uses a quoted range).
fn li_d_range(kind: Kind) -> Option<(f64, f64)> {
    match kind {
        Kind::Quartz => Some((0.05, 0.45)),
        Kind::Plagioclase => Some((0.02, 0.50)),
        Kind::AlkaliFeldspar => Some((0.01, 0.14)),
        Kind::Muscovite => Some((0.50, 1.12)),
        Kind::Cordierite => Some((0.14, 4.0)),
        _ => None,
    }
}

/// The mineral/melt D of `el` for `c`: `trace.rs`'s where it has one, else (Li only) Morris et al. 2026's.
pub fn d_of(el: El, c: &Crystal, p_gpa: f64, t_c: f64, li_bt: LiBiotite) -> Option<DInfo> {
    if let Some(i) = trace::d_mineral_melt_info(el, c, p_gpa, t_c) {
        return Some(i);
    }
    if el != El::Li {
        return None;
    }
    if c.kind == Kind::Biotite {
        let d = match li_bt {
            LiBiotite::Static => 1.67,
            LiBiotite::Model => libm::sqrt(0.29 * 0.37),
            LiBiotite::RangeMean => libm::sqrt(0.8 * 32.8),
        };
        return Some(DInfo { d, src: MORRIS_SRC, in_range: true });
    }
    li_d_range(c.kind).map(|(lo, hi)| DInfo { d: libm::sqrt(lo * hi), src: MORRIS_SRC, in_range: true })
}

// ---------------------------------------------------------------------------
// The melt of a layer
// ---------------------------------------------------------------------------

/// What `melt_layer` found: the layer at one (P, T), melt and residue in whole moles that add up (with the free fluid) to the layer's.
#[derive(Clone, Debug)]
pub struct Anatexis {
    pub p_kbar: f64,
    pub t_c: f64,
    /// The melt: the liquid's elements with the traces and Mn, P ... it takes, and the oxygen of those.
    pub melt: [i64; N_EL],
    /// The crystals' elements with the rest of the traces.
    pub residue: [i64; N_EL],
    /// The free fluid (H2O and CO2): none for a fluid-absent rock.
    pub fluid: [i64; N_EL],
    /// The layer's mass, the melt's, and the melt's share by mass and by volume.
    pub mass_g: f64,
    pub melt_mass_g: f64,
    pub melt_fraction: f64,
    pub melt_vol_fraction: f64,
    /// The melt leaves (`melt_vol_fraction` at or above `AnatexisOpts::escape_vol`).
    pub segregated: bool,
    /// The melt's oxides, wt% with its water (`thermo::OXIDE_WT_NAMES`), and its A/CNK.
    pub melt_oxide_wt: [f64; 10],
    pub melt_a_cnk: f64,
    /// The residue's phases, mass %, largest first.
    pub residue_phases: Vec<(String, f64)>,
    /// The residue's bulk D of each element (0 where no phase has a D).
    pub d_bulk: [f64; N_EL],
    /// Zr held back as zircon by the cap, mol.
    pub zircon_mol: i64,
    pub notes: TraceNotes,
}

impl Anatexis {
    /// The melt's concentration of `el`, ppm by weight.
    pub fn melt_ppm(&self, el: El) -> f64 {
        trace::ppm(el, self.melt[el as usize], self.melt_mass_g)
    }

    /// The residue's, ppm by the residue's mass.
    pub fn residue_ppm(&self, el: El) -> f64 {
        trace::ppm(el, self.residue[el as usize], el_mass_g(&self.residue))
    }

    /// Whether `phase` (its name in `residue_phases`) is in the residue.
    pub fn has(&self, phase: &str) -> bool {
        self.residue_phases.iter().any(|p| p.0 == phase && p.1 > 0.0)
    }
}

/// Mass of an element vector, g.
fn el_mass_g(el: &[i64; N_EL]) -> f64 {
    quench::glass_mass_g(&Glass { el: *el, fe3: 0 })
}

/// Oxygen per cation of the oxide an unhandled non-trace element is carried as (`layer::OXIDE_OF`; the same as `crust.rs`).
fn oxide_o_per_cation(e: El) -> f64 {
    match e {
        El::Mn | El::Ni => 1.0,
        El::Cr => 1.5,
        El::P => 2.5,
        _ => 0.0,
    }
}

/// The element moles the crystals of an equilibrium hold.
fn crystal_elements(eq: &Equilibrium) -> [i64; N_EL] {
    let mut c = [0i64; N_EL];
    for &(p, n) in &eq.phases {
        for &(e, k) in super::phase::formula(p) {
            c[e as usize] += n * k as i64;
        }
    }
    for s in &eq.solutions {
        for e in 0..N_EL {
            c[e] += s.elements[e];
        }
    }
    c
}

/// The oxygen the cations' plain oxides hold, in halves of a mole (H2O, Na2O, K2O 1; MgO, CaO, FeO 2; Al2O3 3; SiO2, TiO2, CO2 4); the
/// same table `thermo::redox_reconcile` reads.
fn oxide_o_halves_of(el: &[i64; N_EL]) -> i128 {
    let h = |e: El| -> i128 {
        match e {
            El::H | El::Na | El::K => 1,
            El::Mg | El::Ca | El::Fe => 2,
            El::Al => 3,
            El::C | El::Si | El::Ti => 4,
            _ => 0,
        }
    };
    ELS.iter().map(|&e| h(e) * el[e as usize] as i128).sum()
}

/// Put the melt's oxygen where its own ferric iron says it is (the liquid's `fe3_ratio` of its Fe is Fe3+): the all-ferrous floor of its cations
/// plus half a mole per Fe3+. The whole-mole floors of the crystals leave the liquid a few moles of oxygen off that (never more than rounding: a
/// larger gap is chemistry, a crystal's own ferric iron, and is left alone), and `thermo::redox_reconcile` takes only about six moles of it: the
/// accumulated granite would not equilibrate again. The few moles are moved between the melt and the residue, the layer's book unchanged.
fn settle_oxygen(melt: &mut [i64; N_EL], fe3_ratio: f64, fe_layer: i64) {
    let fe = melt[El::Fe as usize];
    let fe3 = libm::round(fe3_ratio * fe as f64) as i128;
    let target = (oxide_o_halves_of(melt) + fe3 + 1) / 2;
    let delta = target - melt[El::O as usize] as i128;
    if delta.abs() as f64 <= 50.0 + 1.0e-5 * fe_layer as f64 {
        melt[El::O as usize] = target as i64;
    }
}

/// Shand's A/CNK of oxide wt% (`OXIDE_WT_NAMES` order).
pub fn a_cnk_of(w: &[f64; 10]) -> f64 {
    let m = |o: Ox, i: usize| w[i] / o.molar_mass();
    let d = m(Ox::CaO, 6) + m(Ox::Na2O, 7) + m(Ox::K2O, 8);
    if d > 0.0 { m(Ox::Al2O3, 2) / d } else { f64::INFINITY }
}

/// The oxide wt% (with the water, `OXIDE_WT_NAMES` order) of the handled elements of an element vector.
pub fn oxide_wt_of(el: &[i64; N_EL]) -> [f64; 10] {
    let h = handled_part(&Glass { el: *el, fe3: 0 });
    let mut f = [0.0; N_EL];
    for e in 0..N_EL {
        f[e] = h[e] as f64;
    }
    oxide_weights(&f)
}

/// The partial melt of the layer `bulk` (element moles, traces included) at `p_kbar` and `t_c`: the melt, the residue, the melt's share, and
/// whether it leaves (module doc 1 and 2).
pub fn melt_layer(bulk: &[i64; N_EL], p_kbar: f64, t_c: f64, opts: &AnatexisOpts) -> Result<Anatexis, AnatexisError> {
    let t_k = t_c + KELVIN;
    let handled = handled_part(&Glass { el: *bulk, fe3: 0 });
    let eq = equilibrate(&handled, p_kbar, t_c, &opts.eq)?;
    let cry = crystal_elements(&eq);
    let mut fluid = [0i64; N_EL];
    fluid[El::H as usize] = 2 * eq.fluid_h2o;
    fluid[El::O as usize] = eq.fluid_h2o + 2 * eq.fluid_co2;
    fluid[El::C as usize] = eq.fluid_co2;
    let mut melt = [0i64; N_EL];
    if eq.liquid.is_some() {
        for e in 0..N_EL {
            melt[e] = handled[e] - cry[e] - fluid[e];
            if melt[e] < 0 {
                return Err(AnatexisError::Closure(ELS[e]));
            }
        }
    }
    if let Some(l) = &eq.liquid {
        settle_oxygen(&mut melt, l.fe3_ratio, handled[El::Fe as usize]);
    }
    let mass_g = el_mass_g(bulk);
    let melt_handled_g = el_mass_g(&melt);
    let f_mass = if mass_g > 0.0 { melt_handled_g / mass_g } else { 0.0 };

    // THE TRACES AND THE UNHANDLED: batch equilibrium with the residue.
    let crystals = trace::crystals_of(&eq, p_kbar, t_k);
    let m_res: f64 = crystals.iter().map(|c| c.2).sum();
    let mut notes = TraceNotes::default();
    let mut d_bulk = [0.0; N_EL];
    let mut zircon_mol = 0i64;
    let mut o_extra = 0.0;
    let oxide_wt = eq.liquid.as_ref().map_or([0.0; 10], |l| l.oxide_wt);
    for e in 0..N_EL {
        let el = ELS[e];
        let rest = bulk[e] - handled[e];
        if rest <= 0 || el == El::O {
            continue;
        }
        let share = if eq.liquid.is_none() {
            0
        } else if trace::is_engine(el) {
            let mut d = 0.0;
            for (label, c, m) in &crystals {
                match d_of(el, c, p_kbar * 0.1, t_c, opts.li_biotite) {
                    Some(i) => {
                        d += m / m_res.max(1e-300) * i.d;
                        if !i.in_range {
                            notes.extrapolated.push((el, label.clone(), i.src));
                        }
                    }
                    None => notes.unpartitioned.push((el, label.clone())),
                }
            }
            d_bulk[e] = d;
            let c0 = rest as f64 * atomic_weight(el).unwrap_or(0.0) / mass_g;
            let c_l = c0 / (d + f_mass * (1.0 - d));
            let mut mol = libm::round(c_l * melt_handled_g / atomic_weight(el).unwrap_or(f64::INFINITY)) as i64;
            if opts.zircon_cap && el == El::Zr {
                let cap = trace::zircon_saturation_zr_ppm(trace::melt_m_factor(&oxide_wt), t_k);
                let cap_mol = libm::floor(cap * 1.0e-6 * melt_handled_g / atomic_weight(El::Zr).unwrap_or(f64::INFINITY)) as i64;
                if mol > cap_mol {
                    zircon_mol = mol - cap_mol;
                    mol = cap_mol;
                }
            }
            mol.clamp(0, rest)
        } else {
            // Mn, P, Ni, S ...: with the mass (D = 1).
            libm::round(rest as f64 * f_mass) as i64
        };
        melt[e] += share;
        o_extra += oxide_o_per_cation(el) * share as f64;
    }
    melt[El::O as usize] += libm::round(o_extra) as i64;
    let mut residue = [0i64; N_EL];
    for e in 0..N_EL {
        residue[e] = bulk[e] - melt[e] - fluid[e];
        if residue[e] < 0 {
            return Err(AnatexisError::Closure(ELS[e]));
        }
    }
    notes.tidy();

    // THE VOLUME of the melt and of the crystals.
    let (mut vol_frac, mut melt_mass) = (0.0, 0.0);
    if let Some(l) = &eq.liquid {
        melt_mass = el_mass_g(&melt);
        let fe3 = libm::round(l.fe3_ratio * l.elements[El::Fe as usize] as f64) as i64;
        let ox = quench::glass_oxides(&Glass { el: l.elements, fe3 });
        let rho = magma::melt_density(&ox, t_k, p_kbar * 1.0e3);
        let v_melt = if rho > 0.0 { l.mass_g / rho * 1.0e3 } else { 0.0 };
        if let Some((_, v_s)) = crystals_mass_volume(&eq, p_kbar, t_k) {
            vol_frac = if v_melt + v_s > 0.0 { v_melt / (v_melt + v_s) } else { 0.0 };
        }
    }
    let mut phases: Vec<(String, f64)> = crystals.iter().map(|c| (c.0.clone(), c.2 / m_res.max(1e-300) * 100.0)).collect();
    phases.sort_by(|a, b| b.1.partial_cmp(&a.1).unwrap_or(std::cmp::Ordering::Equal).then(a.0.cmp(&b.0)));
    Ok(Anatexis {
        p_kbar,
        t_c,
        melt,
        residue,
        fluid,
        mass_g,
        melt_mass_g: melt_mass,
        melt_fraction: if mass_g > 0.0 { melt_mass / mass_g } else { 0.0 },
        melt_vol_fraction: vol_frac,
        segregated: vol_frac >= opts.escape_vol,
        melt_oxide_wt: oxide_wt,
        melt_a_cnk: if eq.liquid.is_some() { a_cnk_of(&oxide_wt) } else { 0.0 },
        residue_phases: phases,
        d_bulk,
        zircon_mol,
        notes,
    })
}

/// `melt_layer` of a `Layer` (its element totals: phases, glass, pore water and solutes).
pub fn melt_of_layer(layer: &Layer, p_kbar: f64, t_c: f64, opts: &AnatexisOpts) -> Result<Anatexis, AnatexisError> {
    let el = layer.elements()?;
    melt_layer(&el, p_kbar, t_c, opts)
}

// ---------------------------------------------------------------------------
// The heating path
// ---------------------------------------------------------------------------

/// The traces the steps and records report.
pub const REPORT_ELS: [El; 6] = [El::Li, El::Be, El::B, El::F, El::Sn, El::Zr];

/// One temperature of the heating.
#[derive(Clone, Debug)]
pub struct HeatStep {
    pub t_c: f64,
    /// The layer's melt at this T as a share of the layer as it now is, by mass and by volume.
    pub melt_fraction: f64,
    pub melt_vol_fraction: f64,
    /// The melt left the layer at this step, and its mass, g.
    pub extracted: bool,
    pub extracted_g: f64,
    /// The share of the ORIGINAL layer's mass that has left so far.
    pub extracted_total: f64,
    /// Residue phases (mass %), the melt's oxides and its ppm of `REPORT_ELS`.
    pub phases: Vec<(String, f64)>,
    pub melt_oxide_wt: [f64; 10],
    pub melt_ppm: [f64; 6],
}

/// A layer heated through a temperature range at one pressure, its melt taken out whenever it reaches the threshold.
#[derive(Clone, Debug)]
pub struct HeatRun {
    pub p_kbar: f64,
    pub steps: Vec<HeatStep>,
    /// The sum of the melts that left (the granite), and the residue they left.
    pub granite: [i64; N_EL],
    pub residue: [i64; N_EL],
    pub granite_mass_g: f64,
    pub mass_g: f64,
    /// The extractions: (temperature, mass of melt g).
    pub extractions: Vec<(f64, f64)>,
    /// The granite's oxides (wt% with water), its A/CNK.
    pub granite_oxide_wt: [f64; 10],
    pub granite_a_cnk: f64,
    pub notes: TraceNotes,
}

impl HeatRun {
    /// The granite's ppm of `el`.
    pub fn granite_ppm(&self, el: El) -> f64 {
        trace::ppm(el, self.granite[el as usize], self.granite_mass_g)
    }

    /// The residue's, ppm by the residue's mass.
    pub fn residue_ppm(&self, el: El) -> f64 {
        trace::ppm(el, self.residue[el as usize], el_mass_g(&self.residue))
    }

    /// The granite as a share of the original layer's mass.
    pub fn granite_share(&self) -> f64 {
        if self.mass_g > 0.0 { self.granite_mass_g / self.mass_g } else { 0.0 }
    }

    /// The melt fraction (of the layer as it was at that step) at the step nearest `t_c`.
    pub fn melt_fraction_at(&self, t_c: f64) -> Option<f64> {
        self.steps.iter().min_by(|a, b| (a.t_c - t_c).abs().partial_cmp(&(b.t_c - t_c).abs()).unwrap_or(std::cmp::Ordering::Equal)).map(|s| s.melt_fraction)
    }
}

/// Heat the layer `bulk` from `t_from_c` to `t_to_c` in steps of `dt_c` at `p_kbar`: at each temperature the layer's melt is found; when it
/// reaches `opts.escape_vol` it leaves, and the heating goes on with the residue (module doc 2).
pub fn anatexis_path(bulk: &[i64; N_EL], p_kbar: f64, t_from_c: f64, t_to_c: f64, dt_c: f64, opts: &AnatexisOpts) -> Result<HeatRun, AnatexisError> {
    let mut layer = *bulk;
    let mut granite = [0i64; N_EL];
    let mut steps = Vec::new();
    let mut extractions = Vec::new();
    let mut notes = TraceNotes::default();
    let mass0 = el_mass_g(bulk);
    let mut out_g = 0.0;
    let mut t = t_from_c;
    while t <= t_to_c + 1e-9 {
        let a = melt_layer(&layer, p_kbar, t, opts)?;
        notes.absorb(a.notes.clone());
        let mut ppm = [0.0; 6];
        for (i, &e) in REPORT_ELS.iter().enumerate() {
            ppm[i] = a.melt_ppm(e);
        }
        let mut extracted_g = 0.0;
        if a.segregated {
            for e in 0..N_EL {
                granite[e] += a.melt[e];
                layer[e] -= a.melt[e] + a.fluid[e];
            }
            extracted_g = a.melt_mass_g;
            out_g += extracted_g;
            extractions.push((t, extracted_g));
        }
        steps.push(HeatStep {
            t_c: t,
            melt_fraction: a.melt_fraction,
            melt_vol_fraction: a.melt_vol_fraction,
            extracted: a.segregated,
            extracted_g,
            extracted_total: if mass0 > 0.0 { out_g / mass0 } else { 0.0 },
            phases: a.residue_phases.clone(),
            melt_oxide_wt: a.melt_oxide_wt,
            melt_ppm: ppm,
        });
        t += dt_c;
    }
    for e in 0..N_EL {
        if layer[e] < 0 {
            return Err(AnatexisError::Closure(ELS[e]));
        }
    }
    let gw = oxide_wt_of(&granite);
    Ok(HeatRun {
        p_kbar,
        steps,
        granite,
        residue: layer,
        granite_mass_g: el_mass_g(&granite),
        mass_g: mass0,
        extractions,
        granite_oxide_wt: gw,
        granite_a_cnk: a_cnk_of(&gw),
        notes,
    })
}

// ---------------------------------------------------------------------------
// The pegmatite
// ---------------------------------------------------------------------------

#[derive(Clone, Debug)]
pub struct PegmatiteOpts {
    pub p_kbar: f64,
    /// The floor of the equilibrium path, C: the G25 melt is not asked below it (400: with its fluxes the melt reaches its last 2% at 470-540 C
    /// and the sources' flux-rich melts freeze at 450 C, Macusani glass; the G25 melt is outside its calibration there, listed in the tests).
    pub t_floor_c: f64,
    pub dt_c: f64,
    pub f_stop: f64,
    /// Fe3+/Fe of the granite melt on its way up (judgment: 0.10; the path's oxygen book needs some ferric slack above the all-ferrous floor, and
    /// the S-type granites of reduced, graphitic sources are reduced ones: well below the 0.18 of an arc basalt).
    pub fe3_over_fe: f64,
    pub li_biotite: LiBiotite,
    /// Crystallise fluorite in the loop where the melt saturates it (`MeltPath::f_sinks`; Dolejs & Baker 2006): the F sink of a Ca-bearing melt. `false` leaves
    /// the F to topaz (Al-limited) and the fluid, the earlier chapter's melt (the topaz and spodumene scenario the loop's tests drive).
    pub f_sinks: bool,
    /// The planet's gravity in thousandths of Earth's (for the depth of a pressure and the book's `Settings`); 1000 is the Earth.
    pub g_milli: f64,
    pub eq: EqOpts,
}

impl Default for PegmatiteOpts {
    fn default() -> PegmatiteOpts {
        PegmatiteOpts { p_kbar: PEGMATITE_P_KBAR, t_floor_c: 400.0, dt_c: 10.0, f_stop: 0.02, fe3_over_fe: 0.10, li_biotite: LiBiotite::Static, f_sinks: true, g_milli: 1000.0, eq: EqOpts::default() }
    }
}

/// How far a gem needs the granite melt to crystallise.
#[derive(Clone, Debug)]
pub struct Need {
    pub gem: Gem,
    /// The key element's concentration in the granite melt, ppm, and the thresholds the gem is tested against (ppm, source).
    pub c0_ppm: f64,
    pub thresholds: Vec<(f64, &'static str)>,
    /// The bulk D of the key element over the path (`1 + ln(C_end/C_0)/ln F_end`; 0 where nothing takes it).
    pub d_path: f64,
    /// The residual melt fraction (of the granite melt) and temperature at which the equilibrium path first saturates it, if it does.
    pub f_path: Option<f64>,
    pub t_path_c: Option<f64>,
    /// Rayleigh extrapolation with `d_path`: the residual melt fraction at which each threshold is reached (`None` if never, D >= 1).
    /// Crystallised % = 100 (1 - F).
    pub f_needed: Vec<Option<f64>>,
}

/// The granite and the pegmatite it gives.
#[derive(Clone, Debug)]
pub struct Pegmatite {
    pub p_kbar: f64,
    /// The granite melt's ppm of `REPORT_ELS`.
    pub granite_ppm: [(El, f64); 6],
    /// The path (crust.rs): the melt carries its own F, B and Li into every step's equilibrium (`MeltPath::fluxes`), Li is partitioned with
    /// this file's D's as well (quartz, feldspars, micas: `MeltPath::li_d`), and beryl, spodumene, tourmaline and topaz crystallise in the
    /// loop where it saturates them, taking their elements out of the melt (`MeltPath::gems`).
    pub d: Differentiation,
    /// The gems along the path (`gems::gem_record` of `d`): what crystallised, where (T, P, depth) and how much, whole formula units per the
    /// granite's mass (`GemRecord::mol_per_kg`).
    pub gems: GemRecord,
    /// The liquid's Li after each step, ppm (of its oxides and water: `MeltStep::melt_ppm`).
    pub li_ppm_steps: Vec<f64>,
    /// The residual melt fraction at the last step with a liquid, its temperature, and its ppm of `REPORT_ELS`.
    pub f_end: f64,
    pub t_end_c: f64,
    pub end_ppm: [(El, f64); 6],
    pub needs: Vec<Need>,
}

impl Pegmatite {
    pub fn need(&self, gem: Gem) -> Option<&Need> {
        self.needs.iter().find(|n| n.gem == gem)
    }
}

/// The template parcel `differentiate_melt` is given: the Earth's wedge (the mantle `crust::found_steps` compares the cumulates with), its melt
/// replaced by the granite.
fn template_parcel(granite: &[i64; N_EL]) -> ArcParcel {
    let src = Oxides::from_pairs(&DMM_HACKER);
    let mut ap = arc_parcel(1350.0, NICARAGUA_LOSS_80_100, &src, &Wedge::default(), 1.0e12);
    ap.melt = Glass { el: *granite, fe3: 0 };
    ap
}

/// The parcel and the path `granite_to_pegmatite` runs (module doc 3): the granite melt as the arc parcel `differentiate_melt` is given, and the
/// path: isobaric at `opts.p_kbar`, down to `opts.t_floor_c` or `opts.f_stop` of the melt, with the melt's own F, B and Li going to the melt model at
/// every step (`MeltPath::fluxes`), Li partitioned with this file's D's (`MeltPath::li_d`) and the four flux gems crystallised in the loop
/// (`MeltPath::gems`). Public so that a test can change one thing of it (the tests switch the gems off to see what they take).
pub fn pegmatite_path(granite: &[i64; N_EL], opts: &PegmatiteOpts) -> (ArcParcel, MeltPath) {
    let ap = template_parcel(granite);
    let li_bt = opts.li_biotite;
    let mut path = MeltPath {
        stop_at_quartz: false,
        f_stop: opts.f_stop,
        t_floor_c: opts.t_floor_c,
        dt_c: opts.dt_c,
        max_steps: 120,
        fe3_over_fe: opts.fe3_over_fe,
        volatiles: Volatiles { co2_ppm: 0.0, s_ppm: 0.0 },
        eq: opts.eq.clone(),
        fluxes: true,
        gems: true,
        f_sinks: opts.f_sinks,
        li_d: Some(LiD::new(move |c, p_gpa, t_c| d_of(El::Li, c, p_gpa, t_c, li_bt).map(|i| i.d))),
        ..MeltPath::default().isobaric(opts.p_kbar)
    };
    // the granite is emplaced at this depth: the founding test is made there (a granite does not found).
    path.planet = path.planet.on_gravity(opts.g_milli);
    path.planet.moho_km = gems::depth_km(opts.p_kbar, &path.planet);
    (ap, path)
}

/// The granite melt taken down the upper crust (module doc 3).
pub fn granite_to_pegmatite(granite: &[i64; N_EL], opts: &PegmatiteOpts) -> Result<Pegmatite, AnatexisError> {
    let (ap, path) = pegmatite_path(granite, opts);
    let d = differentiate_melt(&ap, &path)?;
    let gems = gems::gem_record(&d, &path.planet);
    let mass_in = quench::glass_mass_g(&d.input);
    let li_ppm_steps: Vec<f64> = d.steps.iter().map(|s| s.melt_ppm(El::Li)).collect();
    // the last step that still has a liquid (the path ends at `f_stop`, the floor, or when the liquid is gone)
    let last_i = d.steps.iter().rposition(|s| s.liquid_mass_g > 0.0);
    let last = last_i.map(|i| &d.steps[i]);
    let f_end = last.map_or(1.0, |s| s.f_liquid);
    let t_end_c = last.map_or(d.liquidus_c, |s| s.t_c);
    let mut granite_ppm = [(El::Li, 0.0); 6];
    let mut end_ppm = [(El::Li, 0.0); 6];
    for (i, &e) in REPORT_ELS.iter().enumerate() {
        granite_ppm[i] = (e, trace::ppm(e, d.input.el[e as usize], mass_in));
        end_ppm[i] = (e, last.map_or(0.0, |s| s.melt_ppm(e)));
    }
    let mut needs = Vec::new();
    for gem in [Gem::Beryl, Gem::Spodumene, Gem::Tourmaline, Gem::Topaz] {
        let key = gem.key();
        let c0 = granite_ppm.iter().find(|x| x.0 == key).map_or(0.0, |x| x.1);
        let c_end = end_ppm.iter().find(|x| x.0 == key).map_or(0.0, |x| x.1);
        // (with the gem crystallising in the loop the melt's end concentration is held at saturation: where the path saturated it, `d_path` is
        // the bulk D of the crystals AND the gem)
        let d_path = if f_end < 1.0 && f_end > 0.0 && c0 > 0.0 && c_end > 0.0 { 1.0 + libm::log(c_end / c0) / libm::log(f_end) } else { 0.0 };
        // (the last step at which the sources give the gem a threshold: topaz has none in a melt that is not peraluminous)
        let thresholds = gems.per_step.iter().rev().find_map(|v| v.iter().find(|s| s.gem == gem && !s.thresholds.is_empty())).map(|s| s.thresholds.clone()).unwrap_or_default();
        let ev = gems.first(gem).map(|e| (e.step, e.t_c));
        let f_path = ev.map(|(st, _)| d.steps[st].f_liquid);
        let f_needed = thresholds.iter().map(|t| gems::further_fractionation(c0, t.0, d_path)).collect();
        needs.push(Need { gem, c0_ppm: c0, thresholds, d_path, f_path, t_path_c: ev.map(|x| x.1), f_needed });
    }
    Ok(Pegmatite { p_kbar: opts.p_kbar, granite_ppm, d, gems, li_ppm_steps, f_end, t_end_c, end_ppm, needs })
}

#[cfg(test)]
#[path = "../../../tests/world/chem/anatexis__tests.rs"]
mod tests;
