//! Lava tubes: the dry, walkable caves a basaltic eruption leaves. A lava tube is a void in a lava layer: the roofed
//! stream a sustained pahoehoe eruption ran through, left open when the supply stopped and the stream drained.
//!
//! Sources (read; quotes and locations in `source notes: lava-tubes.md`, raw files in `source notes: raw-tube/`):
//!  * WHEN: tubes need "moderate rates of effusion, durations greater than one or two days, and effusion of fluid lava
//!    (for example, pahoehoe) that has not been greatly degassed" (Greeley 1987, abstract). Pahoehoe forms below, aa above a
//!    volumetric flow rate of "5-10 m3/s" for Hawaiian tholeiite (Rowland & Walker 1990, abstract; Kauahikaua et al. 2003
//!    p. 75); the transition is a relation between viscosity and shear strain rate, inverse (Peterson & Tilling 1980 as
//!    reported by Kauahikaua et al. 2003 p. 75 and Hon et al. 2003 p. 93-98), with a Bingham/yield-strength onset at 25-30 %
//!    crystals (Cashman et al. 1999 p. 316).
//!  * HOW BIG: a stream "1-2 m deep flowing within a tube that here was typically 5 m high and 3 m wide" on steep ground
//!    (4-10 deg), "completely filled, typically 1-2 m high, and several tens of meters wide" on the coastal plain (< 1 deg),
//!    "as much as 20 m high and 10-25 m wide" within a kilometre of the vent (Kauahikaua et al. 1998, abstract); the floor
//!    "downcut ... a rate of 10 cm/d was measured at one skylight for nearly 2 months" (same). Kazumura, the longest
//!    terrestrial tube: width 10.5 m (s 4.7), height 8.1 m (s 3.4), 69 m2 mean cross-section, 1102 m of fall, length 41.8
//!    (65.6) km (Sauro et al. 2020 Tables 3-4).
//!  * HOW FAR: a tube is "remarkable insulators": 6-16 C over 14 km or more, under 1 C/km (Kauahikaua et al. 2003 p. 68);
//!    at least 0.6 C/km (7 C over 12 km, multiphase) in the Kupaianaha tubes, 2.4 times that where only olivine grows; the
//!    lava gives up 176 J/C per 100 g and 0.1 wt % crystals a degree while only olivine crystallises, 418 J/C per 100 g and 0.8
//!    wt % a degree on the three-phase cotectic (Helz et al. 2003 p. 105, 111-112, 117). The tube runs while the lava has
//!    heat to give before it is too crystalline to flow: here to the Bingham onset (0.25-0.30, Cashman et al. 1999).
//!  * WHAT BECOMES OF THEM: later flows enter old tubes by their skylights and "block or fill" them (Greeley 1987 p. 1596);
//!    Kazumura has 29 skylights and 53 collapses on 32 km (Sauro et al. 2020 Table 3); the roof is eroded away. Tubes
//!    below the sea (littoral tubes, Peterson 1976 via Greeley 1987) and tubes sunk under the water table are flooded.
//!
//! What the model is.
//!  1. THE LAVA. The melt's viscosity is `lava::grd_vft` (Giordano, Russell & Dingwell 2008) at the eruption temperature
//!     Helz & Thornber's glass geothermometer gives from its MgO (`vent_t_c`: 20.1 MgO + 1014; to the v7 it was Beattie's
//!     olivine liquidus `935 + 33 MgO - 0.37 MgO^2` under that name: `Set::helz_thornber` off), times
//!     the Roscoe-Einstein factor of its crystals (`(1 - phi / 0.6)^-2.5`, Cashman et al. 1999 Eq. 4).
//!  2. PAHOEHOE OR AA. Rowland & Walker's threshold is one lava on one slope. The scaling to another lava and slope is the
//!     one Peterson & Tilling's inverse relation gives for a stream of Newtonian lava in a channel: the aa transition is a
//!     critical STRESS (viscosity x strain rate), the basal stress is rho g h sin(theta), so the critical depth is fixed
//!     and the critical flow Q = rho g sin(theta) w h^3 / (3 eta) goes as 1 / (eta sin^2 theta): a more viscous lava, or
//!     a steeper slope, goes aa at a lower flow. `q_crit` is Rowland & Walker's 7.5 m3/s (the middle of 5-10) for Kilauea
//!     1959 vent lava (`reference`) on the Kilauea rift's 3 degree, scaled by that law (judgment: the scaling; the
//!     reference slope).
//!  3. THE TUBE. The stream is the laminar channel flow of that lava (depth d from Q and the slope, width twice it:
//!     Kauahikaua et al. 1998), roofed over with headspace that grows from none on the flat to 3.3 times the stream's depth
//!     on a steep slope; the floor downcuts at 10 cm/d for the 2 months observed. Where the ground is under 1 degree the
//!     tube stays full and freezes: no cave (Kauahikaua et al. 1998).
//!  4. HOW LONG. The wall loses a constant flux (calibrated on the Kupaianaha tube at 5 m3/s, 0.6 C/km: 2.44 kJ/kg/km,
//!     Helz et al. 2003), so the heat lost per kg a kilometre goes as the tube's perimeter over the flow (as Q^-3/4), and
//!     the tube runs until the lava has given up the enthalpy between its vent state and the Bingham onset (stage 1 and
//!     stage 2 of Helz et al., from the lava's own MgO), or the front has run for the eruption's length (6 m/h: Rowland &
//!     Walker 1990), or the ground ends (the flow path to the sea).
//!  5. HOW MANY. An eruption of Q for `eruption_days` is Q x D of lava; the lava a column holds is that many eruptions.
//!  6. WHAT SURVIVES. A tube is filled by the lava laid over it (the flow units are `flow_unit_m` thick and a younger one
//!     enters a skylight with the chance of covering it: survival exp(-cover / flow unit)), unroofed when its roof is
//!     eroded away, drowned (flooded) when the water table stands over it (the island's sinking, the realm's base level).
//!     The realm's tubes are born through the whole 20 Myr epoch (`birth_survival`) except in the present's window (`clock.rs`: the last epoch's
//!     last `edifice_years`, when a shield stands on land at the end of the history): there they are born uniform in the shield's life and lose
//!     themselves to its lava and its E alone (`birth_window`, which also names the oldest tube that can be alive at the end).
//!
//! The book. A tube is a void: it holds no moles, the lava around it keeps all of its own, and `Book::same` is not touched by
//! this module. Not modelled (named, not hidden): tube-wall minerals (the sulphates and the silica a tube lays: Kauahikaua
//! 2003 p. 68, Thornber 1999), the vertical stacking of tubes, thermal erosion past the observed 2 months, roof collapse,
//! the branching of a tube system, and the length of a drained tube that stays lava-filled in its sags.
//!
//! Every constant cites a read source or is marked `judgment:`.

use super::lava;
use super::oxide::{Ox, Oxides};
use super::speleo;
use super::weather;
use libm::{atan, exp, pow, sin, sqrt, tan};

/// Seconds in a year (Julian), days.
pub const YEAR_S: f64 = 365.25 * 86_400.0;
pub const DAY_S: f64 = 86_400.0;

/// The settings of the tubes; every field is a sourced number or a `judgment:`.
#[derive(Clone, Copy, Debug)]
pub struct Set {
    /// Whether the tubes are run.
    // judgment: on.
    pub on: bool,
    /// The flow that separates pahoehoe from aa for the reference lava on the reference slope, m3/s.
    /// Rowland & Walker 1990 (abstract): "aa ... forms when lava flows at a high volumetric rate (> 5-10 m3/s) ... pahoehoe ...
    /// at a low volumetric rate (< 5-10 m3/s)"; Kauahikaua et al. 2003 p. 75: "the threshold at about 5 to 10 m3/s in Hawai'i".
    pub q_crit_ref_m3_s: f64,
    /// The slope of the ground the reference threshold was seen on, degrees.
    // judgment: 3 degrees, the middle of "slopes are typically 1-5 deg" in the upper flow field where the tube-fed pahoehoe
    // and the aa of Pu'u 'O'o-Kupaianaha ran (Kauahikaua et al. 2003 p. 64).
    pub slope_ref_deg: f64,
    /// The least flow of a sustained eruption that feeds a tube, m3/s: a volcano whose supply is less erupts less often, not more
    /// slowly. Rowland & Walker 1990 Table 1: the least flow of any pahoehoe eruption, Kilauea 1919-20, 2 m3/s (3.4-5 m3/s the
    /// others of Kilauea).
    // judgment: 2 m3/s (the table lists the major eruptions; no source gives a smallest flow that keeps a roofed channel open).
    pub q_min_m3_s: f64,
    /// A tube shorter than this is a pit, not a cave, m.
    // judgment: 100 m.
    pub min_length_m: f64,
    /// A passage this high or higher can be walked, m.
    // judgment: 1.5 m (Hawaiian tubes are explored from skylights at 1-2 m: Kauahikaua et al. 1998 abstract's coastal-plain tubes
    // "typically 1-2 m high" are crawlways).
    pub walkable_m: f64,
    /// An eruption shorter than this makes no tube, days: Greeley 1987 p. 1601: "short duration eruptions (that is, less than
    /// one or two days) seldom produce lava tubes".
    pub min_days: f64,
    /// How long one tube-forming eruption runs, days.
    // judgment: 280 days, the Mauna Loa eruption of 1880-81 that fed a 40-km tube system (Greeley 1987 p. 1596: "for 280 days";
    // Rowland & Walker 1990 p. 618 assume 255 days for 88e6 m3, 4 m3/s); Kupaianaha ran 6 years, Mauna Ulu 4.7. Longer
    // eruptions mean fewer tubes for the same lava.
    pub eruption_days: f64,
    /// The speed of the front of a tube-fed pahoehoe flow, m/h: Rowland & Walker 1990 p. 616: Kupaianaha's "advanced 11 km
    /// from the vent to the coast at an average velocity of 4-8 m/h" (Table 1: pahoehoe 1-10 m/h).
    pub front_m_h: f64,
    /// The reference tube: the Kupaianaha tube, its flow (Rowland & Walker 1990 Table 1: 5 m3/s, measured) and what its lava
    /// lost: "the temperature decrease of 0.6 C/km over the 12-km tube system" (Helz et al. 2003 p. 105, 111) at 418 J/C per
    /// 100 g, 2.44 kJ/kg a kilometre (their table: 240 J/km per 100 g at -7 C, -2930 J over the 12 km).
    pub ref_q_m3_s: f64,
    pub ref_heat_j_kg_km: f64,
    /// The lava's enthalpy and crystals against temperature, Helz et al. 2003 p. 112: stage 1 (olivine only) -176 J/C per
    /// 100 g and 0.1 wt % a degree; stage 2 (olivine + augite + plagioclase) -418 J/C per 100 g and 0.8 wt % a degree.
    pub stage1_j_kg_k: f64,
    pub stage1_phi_per_k: f64,
    pub stage2_j_kg_k: f64,
    pub stage2_phi_per_k: f64,
    /// The melt's MgO at which plagioclase comes in, wt %: Helz et al. 2003 p. 112: "plagioclase-in is at 7.00 to 7.12 weight
    /// percent MgO (T = 1,155-1,157 C)". Stage 2 starts there.
    // judgment: the same MgO for any basalt (Kilauea's; the glass geothermometer is the lava's own).
    pub plag_in_mgo_wt: f64,
    /// Crystals the lava carries as it starts down the tube (volume fraction): Cashman et al. 1999 (abstract) "lava is typically
    /// microlite poor on eruption"; their conclusions: "a channel overflow 1 km from the vent had a crystallinity of 7 % and
    /// developed a smooth pahoehoe surface".
    // judgment: 7 %, a measurement 1 km down a channel taken for the vent.
    pub phi_vent: f64,
    /// The crystallinity at which the lava no longer runs as a tube's fluid: where "basaltic crystal-melt suspensions start
    /// to exhibit non-Newtonian (Bingham) behavior at minimum crystallinities of 0.25-0.30" (Cashman et al. 1999 p. 316).
    pub phi_stall: f64,
    /// The Roscoe-Einstein law (Cashman et al. 1999 Eq. 4): `(1 - phi / phi_m)^-2.5`, phi_m = 0.6.
    pub phi_max: f64,
    pub roscoe_exp: f64,
    /// The width of the stream over its depth: Kauahikaua et al. 1998: "lava streams were typically 1-2 m deep flowing within a
    /// tube that here was typically 5 m high and 3 m wide" (3 m over 1.5 m).
    pub aspect: f64,
    /// The tube's height over the stream's depth on a steep slope: 5 m over 1.5 m (Kauahikaua et al. 1998), 3.3; the tube is
    /// full (1) where the ground is under `fill_deg`, and the headspace grows linearly between that and `steep_deg`.
    pub headspace: f64,
    pub fill_deg: f64,
    pub steep_deg: f64,
    /// The lava's density in the tube, kg/m3: Richter & Moore 1966 p. B10-B11, the melt of Kilauea Iki, 2.66 g/cm3.
    pub rho_kg_m3: f64,
    /// The floor's downcutting where the tube has headspace, m/d, and for how long, days: Kauahikaua et al. 1998 (abstract): "a
    /// rate of 10 cm/d was measured at one skylight for nearly 2 months".
    // judgment: the rate does not go on past the 2 months observed (no source gives how long it can).
    pub downcut_m_d: f64,
    pub downcut_days: f64,
    /// The rock over a tube's roof when it forms, m.
    // judgment: 2 m (Hon et al. 1994 abstract: the inflated sheets "ranged from 1 to 5 m in thickness", the crust growing as the
    // square root of time). Measured roofs (Cooper & Kauahikaua 1992, USGS OFR 92-352, 177 extinct Kilauea tubes, mostly small: voids 8-160 cm
    // high): 4-110 cm, mean 21 cm, with 0-8 m (mean 1.27 m) of overburden; no open source read gives the roof of a walkable tube (Kauahikaua et
    // al. 1998's 5 x 3 m: abstract only; Kazumura's survey: Allred & Allred 1997 not open). `roof_benchmarks` prints where 2 m stands against them.
    pub roof_m: f64,
    /// The thickness of a flow unit, m: the lava over a tube covers it by a flow unit at a time and enters its skylights.
    // judgment: 5 m, the top of Hon et al. 1994's 1-5 m (abstract).
    pub flow_unit_m: f64,
    /// A tube whose lava stays in it (the ground under `fill_deg`) is no cave; of one that drains, the share of its length that
    /// is open.
    // judgment: 1 (no source says how much of a drained tube stays lava-filled in its sags: Greeley 1987 p. 1591 only that "many
    // of the tubes formed by this mechanism ... may drain incompletely (or not at all)").
    pub drained_share: f64,
    /// The share of the pahoehoe lava that goes through tubes: Greeley 1987 (abstract): "at least 30 percent of the flows (by area) on
    /// Mauna Loa, 58 percent of the flows on Kilauea ... were at least partly emplaced via tubes".
    // judgment: 0.58 (Kilauea's, a lower bound: "uncollapsed tubes could not be seen on aerial photographs").
    pub fed_share: f64,
    /// The life of a hot-spot edifice, years, over which its lava is erupted: the supply of the realm's volcano.
    // judgment: 1 Myr ("the bulk of subsidence occurred in about 1 m.y.", Moore 1987 as quoted at `island::Settings::shield_years`).
    pub edifice_years: f64,
    /// Where the water table stands over the sea, m: `caves::Set::table_m`, the island chain's `water_table_above_sea_m`.
    // judgment: 5 m.
    pub table_m: f64,
    /// The most a tube's length may be set by the flow path to the sea when the caller knows none, m (0: no limit).
    pub max_length_m: f64,
    /// MANTLE PLUMES v8 (4): the vent's temperature is Helz & Thornber's glass geothermometer (`vent_t_c`), the one this
    /// module's own Helz et al. 2003 stages are measured on and the island's lava path uses; off: the anhydrous olivine
    /// liquidus of Beattie 1993 as Herzberg et al. 2007 simplify it (`vent_t_c_beattie`), which the module used to the v7.
    pub helz_thornber: bool,
    /// MANTLE PLUMES v9 (6): the realm's degassing of its extrusive melt (`chem::realm`, the water the air or the sea cannot
    /// hold) reads its eruption temperature from this module's vent thermometer (`vent_t_c_of`: Helz & Thornber with
    /// `helz_thornber`) instead of its own copy of the Beattie liquidus; off: the Beattie line it used to the v8.
    pub realm_degas: bool,
}

impl Default for Set {
    fn default() -> Set {
        Set {
            on: true,
            q_crit_ref_m3_s: 7.5,
            slope_ref_deg: 3.0,
            q_min_m3_s: 2.0,
            min_length_m: 100.0,
            walkable_m: 1.5,
            min_days: 2.0,
            eruption_days: 280.0,
            front_m_h: 6.0,
            ref_q_m3_s: 5.0,
            ref_heat_j_kg_km: 2440.0,
            stage1_j_kg_k: 1760.0,
            stage1_phi_per_k: 0.001,
            stage2_j_kg_k: 4180.0,
            stage2_phi_per_k: 0.008,
            plag_in_mgo_wt: 7.06,
            phi_vent: 0.07,
            phi_stall: 0.30,
            phi_max: 0.6,
            roscoe_exp: 2.5,
            aspect: 2.0,
            headspace: 3.3,
            fill_deg: 1.0,
            steep_deg: 4.0,
            rho_kg_m3: 2660.0,
            downcut_m_d: 0.10,
            downcut_days: 60.0,
            roof_m: 2.0,
            flow_unit_m: 5.0,
            drained_share: 1.0,
            fed_share: 0.58,
            edifice_years: 1.0e6,
            table_m: 5.0,
            max_length_m: 0.0,
            helz_thornber: true,
            realm_degas: true,
        }
    }
}

/// The eruption temperature of a basalt melt from its MgO (wt %), C: Helz & Thornber 1987's glass geothermometer, T = 20.1 MgO
/// + 1014 (Gerlach 1993 p. 806 Eqn. 3 and Fabbrizio & Spillar 2020 Eq. 1 quoting it; "calibrated over a temperature range of
/// 1060° C to 1260° C, giving an uncertainty ... of ±10° C": `source notes: plumes7.md` A1), the thermometer Helz et al.
/// 2003's two cooling stages are read on (their plagioclase-in at "7.00 to 7.12 weight percent MgO (T = 1,155-1,157 C)" is it
/// to the degree: 20.1 x 7.06 + 1014 = 1155.9 C) and the island's lava path uses (`island::Settings::mgo_by_path`). Its range
/// is Kilauea's olivine-controlled lavas, up to (1260 - 1014) / 20.1 = 12.2 wt% MgO; above it the line is extrapolated.
pub fn vent_t_c(mgo_wt: f64) -> f64 {
    20.1 * mgo_wt + 1014.0
}

/// The anhydrous olivine liquidus of a melt of `mgo_wt` (Beattie 1993 as simplified by Herzberg et al. 2007, `target/planet-cache/
/// sources/tp-vs-heat.md`: "T(C) = 935 + 33 MgO - 0.37 MgO^2"), C: what this module's vent temperature was to the v7 (its doc
/// then named Helz & Thornber); `Set::helz_thornber` off.
pub fn vent_t_c_beattie(mgo_wt: f64) -> f64 {
    935.0 + 33.0 * mgo_wt - 0.37 * mgo_wt * mgo_wt
}

/// The vent's temperature as `set` takes it (`Set::helz_thornber`), C.
pub fn vent_t_c_of(set: &Set, mgo_wt: f64) -> f64 {
    if set.helz_thornber { vent_t_c(mgo_wt) } else { vent_t_c_beattie(mgo_wt) }
}

/// Kilauea Iki's vent spatter of 1959 (Murata & Richter 1966 Table 1, p. A5, sample S-1; `source notes: hawaii-tholeiite.md`
/// A), the reference lava of the Hawaiian threshold. wt %.
pub fn reference_oxides() -> Oxides {
    Oxides::from_pairs(&[
        (Ox::SiO2, 49.91),
        (Ox::TiO2, 2.62),
        (Ox::Al2O3, 12.69),
        (Ox::Fe2O3, 2.56),
        (Ox::FeO, 8.86),
        (Ox::MnO, 0.17),
        (Ox::MgO, 8.08),
        (Ox::CaO, 11.92),
        (Ox::Na2O, 2.13),
        (Ox::K2O, 0.55),
        (Ox::P2O5, 0.25),
        (Ox::H2O, 0.11),
    ])
}

/// A lava as the tubes read it.
#[derive(Clone, Copy, Debug)]
pub struct Lava {
    pub mgo_wt: f64,
    /// Eruption temperature, C.
    pub t_c: f64,
    /// log10 of the melt's GRD viscosity (Pa s) and of the apparent viscosity with the vent's crystals.
    pub log10_eta_melt: f64,
    pub eta_app_pa_s: f64,
    /// The melt's VFT law (GRD), to read its viscosity at any temperature.
    pub vft: lava::Vft,
    /// Whether the GRD model's own range holds the melt (`lava::in_grd_range`).
    pub in_range: bool,
}

/// The Roscoe-Einstein factor of `phi` crystals (`inf` at the packing limit).
pub fn roscoe(set: &Set, phi: f64) -> f64 {
    let x = phi / set.phi_max;
    if x >= 1.0 {
        f64::INFINITY
    } else {
        pow(1.0 - x, -set.roscoe_exp)
    }
}

/// The lava of a melt composition (wt %; its volatile-free part is what GRD reads, as the island's rows do) erupting at the
/// temperature its own MgO gives. `None` if the composition has no model (no MgO, or no anhydrous oxides).
pub fn lava_of(set: &Set, ox: &Oxides) -> Option<Lava> {
    let an = ox.anhydrous();
    let mgo = an.get(Ox::MgO);
    if !(an.total() > 0.0) || !(mgo > 0.0) {
        return None;
    }
    let t_c = vent_t_c_of(set, mgo);
    let t_k = t_c + 273.15;
    let vft = lava::grd_vft(&an);
    if !(t_k > vft.c) {
        return None;
    }
    let log_eta = vft.log10_viscosity(t_k);
    let eta_app = pow(10.0, log_eta) * roscoe(set, set.phi_vent);
    Some(Lava { mgo_wt: mgo, t_c, log10_eta_melt: log_eta, eta_app_pa_s: eta_app, vft, in_range: lava::in_grd_range(&an, t_k) })
}

/// The reference lava (`reference_oxides`).
pub fn reference_lava(set: &Set) -> Lava {
    lava_of(set, &reference_oxides()).expect("the reference lava has a model")
}

/// The flow above which `lava` goes aa on this slope, m3/s (module doc, 2): Rowland & Walker's threshold scaled by the
/// inverse of the viscosity and of the square of the slope's sine.
pub fn q_crit(set: &Set, lava: &Lava, slope_deg: f64) -> f64 {
    let r = reference_lava(set);
    let s = sin(slope_deg.max(0.05).to_radians());
    let s0 = sin(set.slope_ref_deg.to_radians());
    set.q_crit_ref_m3_s * (r.eta_app_pa_s / lava.eta_app_pa_s) * (s0 / s) * (s0 / s)
}

/// The shape of a tube's section for a flow `q` m3/s of apparent viscosity `eta` Pa s on a slope (degrees), g m/s2.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct Section {
    /// The stream's depth and width, m, and its mean speed, m/s.
    pub depth_m: f64,
    pub stream_width_m: f64,
    pub speed_m_s: f64,
    /// The cavity's typical height (headspace included, the downcut not), width and cross-section (an ellipse), m, m, m2, and its
    /// perimeter, m, and the height where the floor has downcut (`downcut_m` lower).
    pub height_m: f64,
    pub max_height_m: f64,
    pub width_m: f64,
    pub area_m2: f64,
    pub perimeter_m: f64,
    /// The floor's downcut, m.
    pub downcut_m: f64,
}

/// The headspace weight of a slope: 0 under `fill_deg`, 1 over `steep_deg`, linear between.
pub fn headspace_weight(set: &Set, slope_deg: f64) -> f64 {
    ((slope_deg - set.fill_deg) / (set.steep_deg - set.fill_deg)).clamp(0.0, 1.0)
}

/// Perimeter of an ellipse of full width `w` and height `h` (Ramanujan's approximation), m.
fn ellipse_perimeter(w: f64, h: f64) -> f64 {
    let (a, b) = (0.5 * w, 0.5 * h);
    std::f64::consts::PI * (3.0 * (a + b) - sqrt((3.0 * a + b) * (a + 3.0 * b)))
}

/// The section of the tube a flow makes: the stream is the laminar channel flow `q = rho g sin(theta) w d^3 / (3 eta)` with
/// `w = aspect d`; the cavity is the stream with headspace, and where the floor has downcut the tube is that much taller (module doc, 3). `days` is how long the
/// tube ran (the downcut stops at `downcut_days`).
pub fn section(set: &Set, q_m3_s: f64, eta_pa_s: f64, slope_deg: f64, g: f64, days: f64) -> Section {
    let s = sin(slope_deg.max(0.05).to_radians());
    let d = pow(3.0 * eta_pa_s * q_m3_s / (set.rho_kg_m3 * g * s * set.aspect), 0.25);
    let w = set.aspect * d;
    let wt = headspace_weight(set, slope_deg);
    let dc = wt * set.downcut_m_d * set.downcut_days.min(days.max(0.0));
    let h = d * (1.0 + wt * (set.headspace - 1.0));
    let area = std::f64::consts::FRAC_PI_4 * w * h;
    Section { depth_m: d, stream_width_m: w, speed_m_s: q_m3_s / (w * d), height_m: h, max_height_m: h + dc, width_m: w, area_m2: area, perimeter_m: ellipse_perimeter(w, h), downcut_m: dc }
}

/// The heat the lava has to give between its vent state and the Bingham onset, J/kg (module doc, 4): stage 1 from the vent to
/// the plagioclase's temperature (olivine only), then stage 2 until the crystals reach `phi_stall`. Also the temperature drop.
/// A lava already at the onset at the vent has none.
pub fn enthalpy_to_stall(set: &Set, lava: &Lava) -> (f64, f64) {
    if !(set.phi_vent < set.phi_stall) {
        return (0.0, 0.0);
    }
    let t_s2 = vent_t_c_of(set, set.plag_in_mgo_wt);
    // (stage 1 ends at the onset if the olivine alone gets the crystals there)
    let dt1 = (lava.t_c - t_s2).max(0.0).min((set.phi_stall - set.phi_vent) / set.stage1_phi_per_k);
    let phi1 = set.phi_vent + set.stage1_phi_per_k * dt1;
    let dphi2 = (set.phi_stall - phi1).max(0.0);
    let dt2 = dphi2 / set.stage2_phi_per_k;
    (set.stage1_j_kg_k * dt1 + set.stage2_j_kg_k * dt2, dt1 + dt2)
}

/// The apparent viscosity of the lava in the tube, Pa s: its melt at the temperature half way down its heat budget and with
/// the crystals half way to the Bingham onset (a stream's mean state along the tube).
pub fn eta_tube(set: &Set, lava: &Lava) -> f64 {
    let (_, dt) = enthalpy_to_stall(set, lava);
    let t_k = lava.t_c - 0.5 * dt + 273.15;
    let phi = 0.5 * (set.phi_vent + set.phi_stall.max(set.phi_vent));
    if !(t_k > lava.vft.c) {
        return f64::INFINITY;
    }
    pow(10.0, lava.vft.log10_viscosity(t_k)) * roscoe(set, phi)
}

/// The flow of a sustained eruption of a volcano whose supply is `supply_m3_s`: the supply, or the least flow that feeds a tube.
pub fn vent_q(set: &Set, supply_m3_s: f64) -> f64 {
    supply_m3_s.max(set.q_min_m3_s)
}

/// What a sustained eruption of `q` m3/s of this lava on this slope made.
#[derive(Clone, Debug, PartialEq)]
pub struct Formed {
    /// The flow, the flow above which the lava goes aa on this slope, m3/s; pahoehoe when under.
    pub q_m3_s: f64,
    pub q_crit_m3_s: f64,
    pub pahoehoe: bool,
    /// Why there is no tube, if there is none.
    pub no_tube: Option<&'static str>,
    pub section: Section,
    /// The tube's length, m: the shortest of the heat's, the front's and the ground's; and which it was.
    pub length_m: f64,
    pub length_by: &'static str,
    pub length_heat_m: f64,
    pub length_front_m: f64,
    /// The lava's cooling along the tube, C/km at the vent's stage, and the heat lost, J/kg/km.
    pub cooling_c_km: f64,
    pub heat_j_kg_km: f64,
    /// The volume of one eruption, m3.
    pub eruption_m3: f64,
    /// Whether the tube drains (the ground is at least `fill_deg`): a cave.
    pub drains: bool,
}

/// The tube a sustained eruption of `q_m3_s` of `lava` makes on a slope of `slope_deg` degrees, where the flow path to the
/// sea is `path_m` long (`f64::INFINITY`: no limit), g m/s2 (module doc, 2-4).
pub fn form(set: &Set, lava: &Lava, q_m3_s: f64, slope_deg: f64, path_m: f64, g: f64) -> Formed {
    let q_c = q_crit(set, lava, slope_deg);
    let days = set.eruption_days;
    let mut f = Formed {
        q_m3_s,
        q_crit_m3_s: q_c,
        pahoehoe: q_m3_s < q_c,
        no_tube: None,
        section: Section::default(),
        length_m: 0.0,
        length_by: "",
        length_heat_m: 0.0,
        length_front_m: 0.0,
        cooling_c_km: 0.0,
        heat_j_kg_km: 0.0,
        eruption_m3: q_m3_s * days * DAY_S,
        drains: slope_deg >= set.fill_deg,
    };
    if !(q_m3_s > 0.0) {
        f.no_tube = Some("no flow");
        return f;
    }
    if !f.pahoehoe {
        f.no_tube = Some("aa: the flow is over the pahoehoe-aa threshold");
        return f;
    }
    if days < set.min_days {
        f.no_tube = Some("the eruption is shorter than a tube takes to form");
        return f;
    }
    let sec = section(set, q_m3_s, eta_tube(set, lava), slope_deg, g, days);
    f.section = sec;
    // the reference tube's section sets the wall's flux
    let r = reference_lava(set);
    let sec_ref = section(set, set.ref_q_m3_s, eta_tube(set, &r), set.slope_ref_deg, g, set.eruption_days);
    let heat = set.ref_heat_j_kg_km * (sec.perimeter_m / sec_ref.perimeter_m) * (set.ref_q_m3_s / q_m3_s);
    f.heat_j_kg_km = heat;
    let (dh, _dt) = enthalpy_to_stall(set, lava);
    f.length_heat_m = if heat > 0.0 { dh / heat * 1000.0 } else { f64::INFINITY };
    f.length_front_m = set.front_m_h * 24.0 * days;
    let c_eff = if lava.t_c > vent_t_c_of(set, set.plag_in_mgo_wt) { set.stage1_j_kg_k } else { set.stage2_j_kg_k };
    f.cooling_c_km = heat / c_eff;
    let mut len = f.length_heat_m;
    let mut by = "heat";
    if f.length_front_m < len {
        len = f.length_front_m;
        by = "front";
    }
    let cap = if set.max_length_m > 0.0 { path_m.min(set.max_length_m) } else { path_m };
    if cap < len {
        len = cap;
        by = "ground";
    }
    f.length_m = len;
    f.length_by = by;
    if !f.drains {
        f.no_tube = Some("the ground is too flat to drain: the tube stays full and freezes");
    } else if f.length_m < set.min_length_m {
        f.no_tube = Some("the tube is a pit: shorter than the least length");
    }
    f
}

// ---------------------------------------------------------------------------
// The tubes a place holds
// ---------------------------------------------------------------------------

/// Where the water table stands against a tube.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum State {
    /// The whole floor is over the table.
    Dry,
    /// Part of it is under the table.
    Partly,
    /// The roof is under the table all along.
    Flooded,
}

impl State {
    pub fn label(self) -> &'static str {
        match self {
            State::Dry => "dry",
            State::Partly => "partly flooded",
            State::Flooded => "flooded",
        }
    }
}

/// A family of tubes: `count` (an expectation, a real number) alike tubes made by eruptions of one epoch or step in one place.
#[derive(Clone, Debug, PartialEq)]
pub struct Tube {
    /// The epoch (realm) or step (island) they were made in, and the bed of lava that holds them: the epoch it was laid and its
    /// number among that epoch's flow beds (the realm; the island's is its unit's index).
    pub born: usize,
    pub host: (usize, u8),
    /// How many tubes (expectation).
    pub count: f64,
    /// One tube: its length, the cavity's width and height, the slope, the flow that made it, the lava's cooling, the downcut, m.
    pub length_m: f64,
    pub width_m: f64,
    pub height_m: f64,
    pub slope_deg: f64,
    pub q_m3_s: f64,
    pub cooling_c_km: f64,
    pub downcut_m: f64,
    /// The floor's height over the host's bottom (the rock's frame), m, and over the sea at the last update, at the vent end.
    pub y_floor_m: f64,
    pub z_floor_m: f64,
    /// The rock over the roof, m.
    pub roof_m: f64,
    /// Where the water table stands now: the length of one tube dry, at the water table, flooded, m, and the state.
    pub dry_m: f64,
    pub wt_m: f64,
    pub flooded_m: f64,
    pub state: State,
    /// Tubes of this family lost to the lava laid over them and to the erosion of their roofs, and the years since the history began
    /// at which they were made.
    pub filled: f64,
    pub unroofed: f64,
    pub born_yr: f64,
    /// Years the tube has stood open and dry (all of it), and the history's year at which it last became dry.
    pub dry_years: f64,
}

impl Tube {
    /// The cross-section of one tube, m2.
    pub fn area_m2(&self) -> f64 {
        std::f64::consts::FRAC_PI_4 * self.width_m * self.height_m
    }

    /// Whether a person can walk it (`Set::walkable_m`).
    pub fn walkable(&self, set: &Set) -> bool {
        self.height_m >= set.walkable_m
    }

    /// The void of the family, m3.
    pub fn void_m3(&self) -> f64 {
        self.count * self.area_m2() * self.length_m
    }

    /// The cave a tube's wall speleothems grow in (`speleo::grow`, the tube-wall minerals): the room is the tube's height, the water that
    /// seeps through the lava over the roof (`roof_m`, the column the caller builds from the flow beds above) comes down at `recharge_m_yr`
    /// over `area_m2` with `sites` drip points, and a share `evap_frac` of what is left evaporates from the walls, which is what lays
    /// the gypsum, opal and calcite crusts of the Hawaiian tubes (Mulder et al. 2023, `speleo.rs`).
    // judgment: the evaporating share is the caller's (no source read gives a tube's), 0.5 in the tests.
    pub fn speleo_cave(&self, t_k: f64, p_soil_atm: f64, p_air_atm: f64, recharge_m_yr: f64, area_m2: f64, sites: f64, evap_frac: f64) -> speleo::Cave {
        self.speleo_cave_with(t_k, p_soil_atm, p_air_atm, recharge_m_yr, area_m2, sites, evap_frac, false)
    }

    /// `speleo_cave`, and with `roof_front` (`island::Settings::rock_front`, default off) the lava over the tube is coherent rock to the weathering
    /// (R2, `weather::Front`): the water wets its joints and not its every grain. A tube runs in pahoehoe, so the roof has the joints of a column
    /// field (`weather::Front::pahoehoe`: 0.5 m columns, both walls wet) and no clinker, at the cave's own temperature `t_k`.
    #[allow(clippy::too_many_arguments)]
    pub fn speleo_cave_with(&self, t_k: f64, p_soil_atm: f64, p_air_atm: f64, recharge_m_yr: f64, area_m2: f64, sites: f64, evap_frac: f64, roof_front: bool) -> speleo::Cave {
        self.speleo_cave_with_air(t_k, p_soil_atm, p_air_atm, recharge_m_yr, area_m2, sites, evap_frac, roof_front, None)
    }

    /// `speleo_cave_with`, and with `roof_gas` (`island::Settings::rock_air`, default off; `island::Settings::roof_gas` builds it) the lava over the tube holds
    /// its own air (R3, `weather::Gas`): its water is open to the CO2 the rock's gas carries down from the surface, not closed to CO2 below `soil_zone_m`. The
    /// roof's rock is the caller's (`Gas::perm_m2`); this tube's roof is unsaturated all the way (a dry tube: `table_depth_m` None) unless the caller says otherwise.
    #[allow(clippy::too_many_arguments)]
    pub fn speleo_cave_with_air(
        &self,
        t_k: f64,
        p_soil_atm: f64,
        p_air_atm: f64,
        recharge_m_yr: f64,
        area_m2: f64,
        sites: f64,
        evap_frac: f64,
        roof_front: bool,
        roof_gas: Option<weather::Gas>,
    ) -> speleo::Cave {
        let mut c = speleo::Cave::new(t_k, p_soil_atm, p_air_atm, recharge_m_yr, area_m2, sites);
        c.height_cm = self.height_m * 100.0;
        c.evap_frac = evap_frac;
        if roof_front {
            c.front = Some(weather::Front::pahoehoe(t_k));
        }
        c.gas = roof_gas;
        c
    }
}

/// The lengths of a tube whose vent-end floor is `z_floor_m` over the sea and that falls at `slope_deg`, `length_m` long and
/// `height_m` high, against a water table at `table_z_m`: (dry, at the water table, flooded), m.
pub fn hydro_lengths(z_floor_m: f64, slope_deg: f64, length_m: f64, height_m: f64, table_z_m: f64) -> (f64, f64, f64) {
    let t = tan(slope_deg.max(0.05).to_radians());
    // the floor at distance s is z - s t: dry where over the table, flooded where its roof is under it
    let s_dry = ((z_floor_m - table_z_m) / t).clamp(0.0, length_m);
    let s_wet = ((z_floor_m + height_m - table_z_m) / t).clamp(0.0, length_m);
    (s_dry, s_wet - s_dry, length_m - s_wet)
}

/// The state from the lengths: dry when 95 % or more of the length is over the table, flooded when 5 % or less.
// judgment: 95 % and 5 %: a tube whose lowest metres meet the sea is a dry tube.
pub fn state_of(dry: f64, wt: f64, flooded: f64) -> State {
    let total = dry + wt + flooded;
    if !(total > 0.0) || dry >= 0.95 * total {
        State::Dry
    } else if dry <= 0.05 * total {
        State::Flooded
    } else {
        State::Partly
    }
}

/// Read a tube's state against the table at `table_z_m`, with its vent-end floor at `z_floor_m`.
pub fn set_state(t: &mut Tube, z_floor_m: f64, table_z_m: f64) {
    t.z_floor_m = z_floor_m;
    let (d, w, f) = hydro_lengths(z_floor_m, t.slope_deg, t.length_m, t.height_m, table_z_m);
    t.dry_m = d;
    t.wt_m = w;
    t.flooded_m = f;
    t.state = state_of(d, w, f);
}

/// What the lava laid over a family of tubes and the erosion of the rock over them did, expectations: tubes filled, tubes
/// unroofed. `cover_m` is the lava laid over them since the last call, `erosion_m` the rock taken off the top, m. A flow unit of
/// `flow_unit_m` covers a tube with the chance of the lava laid over it: the survivors are `exp(-cover / flow_unit)` of them.
pub fn settle(set: &Set, t: &mut Tube, cover_m: f64, erosion_m: f64) -> (f64, f64) {
    let before = t.count;
    let mut filled = 0.0;
    if cover_m > 0.0 {
        let s = exp(-cover_m / set.flow_unit_m);
        filled = t.count * (1.0 - s);
        t.count -= filled;
    }
    t.roof_m += cover_m - erosion_m;
    let mut unroofed = 0.0;
    if t.roof_m <= 0.0 {
        unroofed = t.count;
        t.count = 0.0;
    }
    t.filled += filled;
    t.unroofed += unroofed;
    let _ = before;
    (filled, unroofed)
}

/// The share of the tubes an epoch (or step) of lava makes that are alive at its end, when the tubes are made uniformly through
/// it, `cover_m` of lava is laid over its length `years` uniformly and the rock is eroded at `erosion_m_yr` (module doc, 6): the
/// tube made `a` years before the end has `roof + cover a / years - erosion a` over it and survives the cover with `exp(-cover
/// a / (years flow_unit))`.
pub fn birth_survival(set: &Set, cover_m: f64, years: f64, erosion_m_yr: f64) -> f64 {
    birth_window(set, cover_m, years, erosion_m_yr).0
}

/// `birth_survival` and the age of the oldest tube that can be alive at the end of the window, years (the age at which the roof is
/// gone: `years` where the lava over it outpaces the erosion): the window of births is the epoch's (the old clock) or the last
/// `years` of it (the present's: `clock`, tubes born while a shield erupts).
pub fn birth_window(set: &Set, cover_m: f64, years: f64, erosion_m_yr: f64) -> (f64, f64) {
    if !(years > 0.0) {
        return (1.0, 0.0);
    }
    let lam = cover_m / (years * set.flow_unit_m);
    let net = erosion_m_yr - cover_m / years;
    // the age beyond which the roof is gone (when erosion beats the lava), else none
    let a_max = if net > 0.0 { (set.roof_m / net).min(years) } else { years };
    // the mean over a uniform in [0, years] of `exp(-lam a)` up to `a_max`
    let s = if lam > 0.0 { (1.0 - exp(-lam * a_max)) / (lam * years) } else { a_max / years };
    (s.clamp(0.0, 1.0), a_max)
}

// ---------------------------------------------------------------------------
// The benchmarks (printed, never asserted)
// ---------------------------------------------------------------------------

/// One printed comparison.
#[derive(Clone, Debug)]
pub struct Bench {
    pub label: String,
    pub model: f64,
    pub low: f64,
    pub high: f64,
    pub unit: &'static str,
    pub source: &'static str,
    pub inside: bool,
}

fn bench(label: &str, model: f64, low: f64, high: f64, unit: &'static str, source: &'static str) -> Bench {
    Bench { label: label.to_string(), model, low, high, unit, source, inside: model >= low && model <= high }
}

/// The observed eruptions of Rowland & Walker 1990 Table 1 with a volumetric flow rate and a flow type: (volcano and year, m3/s
/// (the lower of a range), pahoehoe). Mauna Loa and Kilauea; the lines with no flow rate recorded are left out.
pub const RW_TABLE_1: [(&str, f64, bool); 41] = [
    ("Mauna Loa 1843", 39.0, false),
    ("Mauna Loa 1843", 19.0, true),
    ("Mauna Loa 1852", 105.0, false),
    ("Mauna Loa 1859", 208.0, false),
    ("Mauna Loa 1859", 5.0, true),
    ("Mauna Loa 1868", 95.0, false),
    ("Mauna Loa 1880-81 Ka'u", 19.0, false),
    ("Mauna Loa 1880-81 NE", 19.0, false),
    ("Mauna Loa 1880-81", 4.0, true),
    ("Mauna Loa 1887", 212.0, false),
    ("Mauna Loa 1907", 47.0, false),
    ("Mauna Loa 1907", 47.0, false),
    ("Mauna Loa 1916", 30.0, false),
    ("Mauna Loa 1919 Alika", 56.0, false),
    ("Mauna Loa 1926 Honomalino", 100.0, false),
    ("Mauna Loa 1926 (2nd)", 100.0, false),
    ("Mauna Loa 1926 (3rd)", 100.0, false),
    ("Mauna Loa 1935-36", 101.0, false),
    ("Mauna Loa 1935-36", 14.0, true),
    ("Mauna Loa 1942", 157.0, false),
    ("Mauna Loa 1950 W flank", 97.0, false),
    ("Mauna Loa 1950 Ho'okena", 1044.0, false),
    ("Mauna Loa 1950 Magoon Ranch", 325.0, false),
    ("Mauna Loa 1950 Ohi'a Lodge", 213.0, false),
    ("Mauna Loa 1950 Kahuku", 32.0, false),
    ("Mauna Loa 1950 Punalu'u", 133.0, false),
    ("Mauna Loa 1984", 110.0, false),
    ("Kilauea 1840", 94.0, false),
    ("Kilauea 1919-20", 2.0, true),
    ("Kilauea 1955 Ki'i", 28.0, false),
    ("Kilauea 1955 Kaueleau", 33.0, false),
    ("Kilauea 1955 Ke'eke'e", 33.0, false),
    ("Kilauea 1955 Kehena", 28.0, false),
    ("Kilauea 1969-71 phase 1 (140-400)", 140.0, false),
    ("Kilauea 1969-71 phase 3", 4.0, true),
    ("Kilauea 1972-74 phase 1", 3.4, true),
    ("Kilauea 1972-74 phase 5", 7.0, false),
    ("Kilauea 1977 (29-56)", 29.0, false),
    ("Kilauea 1983-90 Pu'u 'O'o (20-300)", 20.0, false),
    ("Kilauea 1983-90 Pu'u 'O'o 35B", 3.4, true),
    ("Kilauea 1986-92 Kupaianaha", 5.0, true),
];

/// The model's benchmarks against the sources (module doc): printed by the tests, no miss asserted.
pub fn benchmarks(set: &Set, g: f64) -> Vec<Bench> {
    let mut b: Vec<Bench> = Vec::new();
    let r = reference_lava(set);
    // 1. the cooling of the Kupaianaha tube
    let k = form(set, &r, set.ref_q_m3_s, set.slope_ref_deg, f64::INFINITY, g);
    // the reference lava is hotter than the Kupaianaha vent's (plagioclase-in at 1155-1157 C): the multiphase rate is the tube's
    let multi = k.heat_j_kg_km / set.stage2_j_kg_k;
    b.push(bench("tube cooling per km, three-phase lava at the reference tube", multi, 0.55, 0.9, "C/km", "Helz et al. 2003 p. 105, 112: 0.6-0.9 C/km (7-11 C over 12 km, multiphase)"));
    b.push(bench("tube cooling per km, olivine-only lava at the reference tube", k.cooling_c_km, 1.44, 2.16, "C/km", "Helz et al. 2003 p. 117: 1.44-2.16 C/km for olivine-only lava at the same heat loss"));
    b.push(bench("tube cooling per km, all the lava's states", multi.min(k.cooling_c_km), 0.35, 2.0, "C/km", "Kauahikaua 2003 p. 68 (< 1 C/km), Greeley 1987 p. 1596 (Swanson 1973: 1-2 C/km), 'Ailaau 0.35 C/km (Clague 1999 via Helz p. 117)"));
    // 2. the sections (the section of the Kupaianaha flow on the ground the observation was made on: `section` itself, the
    //    flow's own threshold on a steep slope is lower than 5 m3/s)
    let eta = eta_tube(set, &r);
    let steep = section(set, set.ref_q_m3_s, eta, 7.0, g, set.eruption_days);
    b.push(bench("tube height, steep ground (7 deg), Kupaianaha flow", steep.height_m, 3.0, 20.0, "m", "Kauahikaua et al. 1998: 5 m typical, up to 20 m within a kilometre of the vent"));
    b.push(bench("tube height with the floor downcut", steep.max_height_m, 3.0, 20.0, "m", "Kauahikaua et al. 1998: as much as 20 m high within a kilometre of the vent"));
    b.push(bench("tube width, steep ground (7 deg), Kupaianaha flow", steep.width_m, 3.0, 25.0, "m", "Kauahikaua et al. 1998: 3 m typical, 10-25 m near the vent"));
    b.push(bench("stream depth, steep ground", steep.depth_m, 1.0, 2.0, "m", "Kauahikaua et al. 1998: lava streams typically 1-2 m deep"));
    b.push(bench("stream speed, steep ground", steep.speed_m_s, 0.3, 3.0, "m/s", "judgment of the range (velocities of the Kupaianaha tubes were not read); Lipman & Banks 1987 in channels 1-3 m/s 1 km from the vent, Kauahikaua et al. 2003 p. 65"));
    b.push(bench("tube cross-section, steep ground", steep.area_m2, 5.0, 69.0, "m2", "Kauahikaua et al. 1998 (5 x 3 m, 12 m2 as an ellipse) to Kazumura's mean 69 m2 (Sauro et al. 2020 Table 4)"));
    b.push(bench("Kazumura's mean width (the flow of the Kupaianaha tube)", section(set, set.ref_q_m3_s, eta, set.slope_ref_deg, g, set.eruption_days).width_m, 10.5 - 4.7, 10.5 + 4.7, "m", "Sauro et al. 2020 Table 4: 10.5 m (s 4.7)"));
    let flat = section(set, set.ref_q_m3_s, eta, 0.5, g, set.eruption_days);
    b.push(bench("tube height, coastal plain (0.5 deg)", flat.height_m, 1.0, 2.5, "m", "Kauahikaua et al. 1998: completely filled, typically 1-2 m high"));
    b.push(bench("tube width, coastal plain (0.5 deg)", flat.width_m, 3.0, 60.0, "m", "Kauahikaua et al. 1998: several tens of metres wide (here the channel law's width)"));
    b.push(bench("downcut of the floor", steep.downcut_m, 5.9, 6.1, "m", "Kauahikaua et al. 1998: 10 cm/d for nearly 2 months (the rate and the time are the inputs: not a test)"));
    // 3. the longest tube
    let mut long = *set;
    long.eruption_days = set.eruption_days;
    let kz = form(&long, &r, set.ref_q_m3_s, set.slope_ref_deg, f64::INFINITY, g);
    b.push(bench("tube length, heat-limited, Kupaianaha flow", kz.length_heat_m * 1.0e-3, 41.8, 65.6, "km", "Kazumura, the longest tube: 41.8 (65.6) km (Sauro et al. 2020 Table 4)"));
    b.push(bench("tube length, 280-day eruption (front-limited; the front's speed is from these eruptions, so not independent)", kz.length_m * 1.0e-3, 40.0, 52.0, "km", "Mauna Loa 1880-81: a 40-km tube system in 280 days; 1859: flow of 52 km in 7 months (Greeley 1987 p. 1596)"));
    // 4. pahoehoe or aa
    let (mut ok, mut n) = (0usize, 0usize);
    for &(_, q, pahoehoe) in RW_TABLE_1.iter() {
        n += 1;
        if (q < q_crit(set, &r, set.slope_ref_deg)) == pahoehoe {
            ok += 1;
        }
    }
    b.push(bench("share of observed Hawaiian eruptions the pahoehoe-aa threshold sorts right", ok as f64 / n as f64, 0.9, 1.0, "share", "Rowland & Walker 1990 Table 1 (41 entries as typed here; the lower end of a range)"));
    b
}

/// The tube roof against what has been measured (printed, never asserted; `source notes: young-lava-erosion.md` 13): `e_roof_m_myr` is the lowering
/// the roof is exposed to (the ground between channels, measured at 5-18 m/Myr: young-lava-erosion.md 4, 5, 1), `e_column_m_myr` the column's mean denudation.
/// The measured roofs are those of 177 small extinct tubes (mean void 0.4 m high), not of the walkable tubes of Kauahikaua et al. 1998 (5 x 3 m, whose
/// roof thickness no open source read gives): the comparison says where the 2 m judgment stands, not that it is right.
pub fn roof_benchmarks(set: &Set, e_roof_m_myr: f64, e_column_m_myr: f64) -> Vec<Bench> {
    let mut b: Vec<Bench> = Vec::new();
    b.push(bench("roof of the modelled tube", set.roof_m, 0.04, 1.10, "m", "Cooper & Kauahikaua 1992 (USGS OFR 92-352): 177 extinct Kilauea tubes in road cuts, roofs 4-110 cm thick (small tubes: voids 8-160 cm high)"));
    b.push(bench("roof of the modelled tube against the mean measured roof (21 cm)", set.roof_m / 0.21, 0.19, 5.2, "x", "Cooper & Kauahikaua 1992: roof average 21 cm, SD 13 cm (log-average 17.8 cm); the range is the 4-110 cm over the mean"));
    b.push(bench("rock over the void: the modelled roof, against the ceilings of Lava Beds tubes", set.roof_m, 1.0, 10.0, "m", "TubeX GPR project, Lava Beds NM (AGU abstract 2017, SECONDARY: search-result summary): ceilings 1-10 m below the surface, roof plus overburden"));
    b.push(bench("rock over the void: roof plus the mean overburden (0.21 + 1.27 m)", 0.21 + 1.27, 0.04, 9.1, "m", "Cooper & Kauahikaua 1992: roof 4-110 cm and overburden 0-8 m (mean 127 cm)"));
    if e_roof_m_myr > 0.0 {
        b.push(bench("life of the modelled roof at the ground between channels' lowering", set.roof_m / e_roof_m_myr, 0.19, f64::INFINITY, "Myr", "Undara: a system of tubes (more than 60 caves) still stands in lava 190 ka old (Atkinson 2014; Atkinson, Griffin & Stephenson 1975): a roof lasts at least that"));
    }
    if e_column_m_myr > 0.0 {
        b.push(bench("life of the modelled roof at the column's mean denudation", set.roof_m / e_column_m_myr, 0.19, f64::INFINITY, "Myr", "Undara, as above (the column's mean includes the channels)"));
    }
    b
}

/// The Hawaiian eruptions of Rowland & Walker's table sorted by the model on the reference slope, as printed lines.
pub fn split_lines(set: &Set) -> Vec<String> {
    let r = reference_lava(set);
    let qc = q_crit(set, &r, set.slope_ref_deg);
    let mut v = Vec::new();
    let (mut ok, mut n) = (0usize, 0usize);
    for &(name, q, pahoehoe) in RW_TABLE_1.iter() {
        let model = q < qc;
        n += 1;
        ok += usize::from(model == pahoehoe);
        v.push(format!("  {name:<34} {q:7.1} m3/s  observed {:<9} model {:<9} {}", if pahoehoe { "pahoehoe" } else { "aa" }, if model { "pahoehoe" } else { "aa" }, if model == pahoehoe { "ok" } else { "MISS" }));
    }
    v.push(format!("  threshold for the reference lava on {:.1} deg: {qc:.2} m3/s; {ok} of {n} sorted as observed", set.slope_ref_deg));
    v
}

/// The flow path from a vent at `drop_m` over the sea along a slope of `slope_deg`, m.
pub fn path_m(drop_m: f64, slope_deg: f64) -> f64 {
    drop_m.max(0.0) / tan(slope_deg.max(0.05).to_radians())
}

/// The slope, degrees, of a column whose window has `relief_m` of relief over `span_m` of ground.
pub fn slope_of(relief_m: f64, span_m: f64) -> f64 {
    if !(span_m > 0.0) {
        return 0.0;
    }
    atan(relief_m / span_m).to_degrees()
}

#[cfg(test)]
#[path = "../../../tests/world/chem/tube__tests.rs"]
mod tests;
