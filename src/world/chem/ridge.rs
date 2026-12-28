//! Mid-ocean-ridge magmatism: ambient mantle rising under a spreading ridge
//! melts by decompression; the melt is the ocean crust (MORB), and its
//! thickness and composition are set by the mantle's temperature.
//!
//! The chain, each step a module already in the tree:
//!  1. Column. Mantle at potential temperature T_P rises along Katz's
//!     isentrope (`melt::rise`, Katz et al. 2003 with the 2023 errata) from
//!     deep to the surface, melting from the (water-lowered) solidus. The
//!     path is F(P), the melt fraction held back with its residue.
//!  2. Regime and crust. The flow is passive (plate-driven corner flow; no
//!     buoyant upwelling, no plume): the melting regime is the triangle with
//!     its apex at the axis at the base of the crust (pressure P_top) and its
//!     base at the solidus (P_0), half-width x0. Mantle crosses the base at a
//!     speed W, one streamline per x; the streamline at x rises until it
//!     meets the slanted side, at the pressure P_f(x) running linearly from
//!     P_top (x = 0) to P_0 (x = x0), where plate cooling turns it sideways.
//!     Mass conservation fixes the rest. The mantle that enters through the
//!     base (2 x0 W) leaves sideways through the two vertical planes at
//!     +/- x0 as plate (2 U H_0, U the half spreading rate, H_0 the height of
//!     the column from P_0 to P_top): W x0 = U H_0. The melt that leaves the
//!     triangle is 2 rho_m W integral_0^x0 F(P_f(x)) dx = 2 rho_m U H_0 Fbar,
//!     with Fbar the mean of F over the column's pressure (every streamline
//!     carries the same mass, and P_f is linear in x), and it makes crust at
//!     the rate 2 U h_c rho_c:
//!         h_c = (rho_m / rho_c) H_0 Fbar,   H_0 = (P_0 - P_top) / (rho_m g)
//!             = integral_{P_top}^{P_0} F dP / (rho_c g),
//!     so rho_m cancels, the geometry (x0, W) cancels, and the thickness is
//!     the same as the one-dimensional column's. The pooled melt is not: the
//!     increment made at P is carried by the streamlines that rose through
//!     P, the fraction (P - P_top)/(P_0 - P_top) of them, so the deep, small
//!     melts count more than they do in a single column.
//!     SOURCE STATUS (flag): this is derived here from mass conservation, not
//!     read. The open sources give only its ends: Su & Buck 1993 p. 12191
//!     ("the average degree of partial melting of the mantle is about 10%",
//!     "melting begins at a depth greater than 60 km", crust 6-7 km), and
//!     Langmuir & Forsyth 2007 (the melting regime as a cartoon, Fig. 1;
//!     ridge-crust.md section 3). Plank & Langmuir 1992's regime formulas,
//!     which would print the weighting, are not open and were not read; the
//!     result here (the triangle's crust equals the column's; its mean melt
//!     is the pressure average) is what I recall of theirs, so treat the
//!     agreement as unverified. The triangle's half-width (45 degrees or any
//!     other) drops out.
//!     judgment: P_top is the base of the crust itself, rho_c g h_c, so h_c
//!     is solved with it (one bisection on the stored path).
//!  3. Primary melt. The streamline that ends at P_f has melted F(P_f) of its
//!     mantle and pooled the increments from P_0 down to P_f
//!     (`primary::pooled_melt`: accumulated fractional melting, spinel and
//!     garnet facies D's by pressure, `primary::bulk_d`). The crust's primary
//!     melt is the streamlines' pools mixed by their melt mass. Water follows
//!     the same march with Katz's bulk D = 0.01.
//!  4. Low-pressure fractionation. Olivine alone (`primary::olivine_fractionate`)
//!     from the primary melt down to the MgO where plagioclase joins it.
//!     That MgO is 8.5 wt%: Kelley et al. 2010 (J. Petrology 51: 1711,
//!     Mariana Trough back-arc, electronic Appendix 5, arc-basalts.md
//!     section 2), "<1.0 wt.% H2O 8.5", for a nearly dry melt. Plagioclase
//!     and clinopyroxene are NOT modelled, so this MORB is the primitive end
//!     of the sea-floor glass (the open data's MgO >= 8 wt% row, mean 8.59),
//!     not the all-glass mean (7.5 wt% MgO), whose Al2O3 and CaO the cotectic
//!     crystals lower. judgment: a back-arc's plagioclase-in MgO applied to a
//!     ridge.
//!
//! WHOLE MOLES. `parcel` melts a mass of mantle in whole moles: source =
//! residue + morb + cumulate (the olivine left at the Moho), element by
//! element, exactly (`Glass`), as `primary::melt_parcel` does for a column.
//!
//! TRACE ELEMENTS (11-26). `parcel_traced` also carries the mantle's Li, Be, B,
//! F, Co, Cu, Zn, Zr, Ag, Sn, Au, Pb into the primary melt and the MORB: each
//! streamline's pooled melt takes them by the residue's mineral D's
//! (`primary::pooled_melt_traces`, `trace.rs`'s sourced D's), pooled over the
//! streamlines as the oxides are, and the olivine that leaves the primary melt
//! takes them by Rayleigh with olivine's D (an element with no D in olivine
//! stays in the MORB: "not known"). Whole moles, the residue and the cumulate
//! the integer differences. Cr stays the oxides'. Not in the model: the Cr that cpx and
//! spinel take from a MORB after the olivine, and any sulphide saturation after
//! the primary melt (olivine takes no S, so the MORB's S is the primary melt's over
//! 1 - olivine).
//!
//! SULPHIDE (11-26). Given the mantle's S (an `(El::S, ppm)` entry in `parcel_traced`'s
//! `source_ppm`) the melting holds it as residual sulphide: each increment dissolves S up
//! to its SCSS (`primary::scss_ppm`, Smythe, Wood & Kiseeva 2017), the chalcophiles (Cu, Ag, Au, Pb,
//! Co) partition into the sulphide by Kiseeva et al.'s D's until it is exhausted
//! (`primary::pooled_melt_sulphide`), and the S itself is tracked into the melt. Without an S
//! (the primitive mantle's traces of the older tests) there is no sulphide and Cu, Ag and Au
//! come out high, as they did.
//!
//! WHAT IS MEASURED (tests): the crust against McKenzie et al. 2005 and
//! Asimow et al. 2004 (ridge-crust.md), the MORB oxides against the means
//! computed from the open EarthChem tables (morb-mean.md; DERIVED by that
//! file's author from the Jenner & O'Neill 2012 and Gale et al. 2011 data
//! tables, not the printed means of Gale et al. 2013, which were not
//! obtained), the TAS name, and seed 22's own ridge.
//!
//! Transcendentals go through `libm` only.

use super::layer::Glass;
use super::melt::{self, katz, Step};
use super::oxide::{aw, Ox, Oxides};
use super::primary::{self, TraceTable, TraceVec, N_PRIMARY, N_TR};
use crate::world::matter::{El, N_EL};
use libm::{pow, round};

/// Mantle density, kg m^-3: Katz et al. 2003 Table 2 rho_s (3300), the
/// density their entropy balance uses; Turcotte & Schubert's 3300 too
/// (flexure.md).
pub const RHO_MANTLE: f64 = katz::RHO_S;

/// Oceanic crust density, kg m^-3: Turcotte & Schubert's rho_c = 2800
/// (flexure.md, section A1 and B; MacGregor et al. 2023 use 2800 too). The
/// thickness is inversely proportional to it.
pub const RHO_CRUST: f64 = 2800.0;

/// Standard gravity, m s^-2 (the 1901 CGPM definition).
pub const G_STD: f64 = 9.80665;

/// Ambient (ridge) mantle potential temperature of the reference world, C:
/// the 1350 C Korenaga 2006 integrates back from "(Langmuir et al., 1992)"
/// (tp-vs-heat.md B), and Katz et al. 2003's own MOR example, "a potential
/// temperature for the mantle of about 1350 C" (katz2003.md, Fig. 11 text).
pub const T_AMBIENT_EARTH_C: f64 = 1350.0;

/// Korenaga 2006 Fig. 1 caption, E = 300 kJ/mol: convective heat loss
/// Q ~ T_i^6.52 (T_i in C), calibrated "to yield Q of 36 TW at Ti of 1350 C"
/// (tp-vs-heat.md B). judgment: a world's heat (the cosmos chapter's "fire
/// for each part of its surface, thousandths of ours") stands for Q/Q_earth,
/// as `island.rs` takes it.
pub const HEAT_EXPONENT: f64 = 6.52;

/// Ambient mantle's water, ppm by mass: Katz et al. 2003 [45] quotes Hirth &
/// Kohlstedt 1996, "ambient water content in the mantle is about 125 +/- 75
/// wt ppm" (katz2003.md).
pub const H2O_MOR_PPM: f64 = 125.0;

/// Modal cpx of the MOR column: Katz et al. 2003 Fig. 11 caption, "modal cpx
/// 10 wt%" (katz2003.md).
pub const M_CPX_MOR: f64 = 0.10;

/// MgO (wt%) at which plagioclase joins olivine in a nearly dry basalt:
/// Kelley et al. 2010 Appendix 5 as above, "<1.0 wt.% H2O 8.5".
/// judgment: a back-arc number for a ridge.
pub const MGO_PLAG_IN: f64 = 8.5;

const M_H2O: f64 = 2.0 * aw::H + aw::O;

/// The ambient mantle's potential temperature (C) from a world's heat
/// (thousandths of the reference world's): T = 1350 C x heat^(1/6.52).
/// Korenaga 2006 as above. judgment: the heat law is for the whole mantle,
/// not a ridge's own; no plume excess (a ridge is ambient mantle).
pub fn ambient_t_p_c(heat_milli: f64) -> f64 {
    T_AMBIENT_EARTH_C * pow(heat_milli / 1000.0, 1.0 / HEAT_EXPONENT)
}

/// The melting regime's shape, which sets how the melt increments are pooled
/// (the crust's thickness is the same for both, module doc item 2).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Regime {
    /// One column: every increment pooled with equal weight (the axis
    /// streamline alone). A diagnostic for the composition; a parcel's melt
    /// mass is still `mean_f` of it, as the crust counts it.
    Column,
    /// The triangular corner-flow regime: increments weighted by the share of
    /// streamlines that rose through them.
    Triangle,
}

/// What the ridge takes that no module owns.
#[derive(Clone, Debug)]
pub struct Settings {
    /// Modal cpx of the source (mass fraction): `M_CPX_MOR`.
    pub m_cpx: f64,
    /// Gravity, m s^-2: pressure and depth trade through it.
    pub gravity: f64,
    /// Crust density, kg m^-3.
    pub rho_crust: f64,
    /// Where the rise starts, GPa. judgment: 8 GPa, deeper than Katz's
    /// solidus meets the isentrope for any T_P in the tests' range;
    /// `Ridge::p_onset_gpa` shows whether the column was cut short.
    pub p_deep_gpa: f64,
    /// Pressure step of the rise, GPa. judgment: 0.01 (0.3 km); halving it
    /// moves the 7 km crust by 0.0002 km (a test).
    pub dp_gpa: f64,
    /// The regime.
    pub regime: Regime,
    /// Which anchor sets feed the partition coefficients (`primary::Sets`).
    pub sets: primary::Sets,
    /// Streamlines of the triangle, evenly spaced in P_f (midpoints).
    /// judgment: 32; the weighting is a ramp and the error is O(1/N).
    pub streamlines: usize,
    /// Fe2+/Fe of the melt in olivine's Fe-Mg exchange: PRIMELT3's 0.9
    /// (`primary::olivine_fractionate`, primary-melt.md (d), cell F5).
    pub fe2_fraction: f64,
    /// MgO (wt%) the olivine fractionation stops at: `MGO_PLAG_IN`.
    pub morb_mgo_wt: f64,
    /// Olivine removed per fractionation step, fraction of the melt.
    /// judgment: 1e-4, the island chain's step.
    pub olivine_step: f64,
}

impl Default for Settings {
    fn default() -> Self {
        Settings {
            m_cpx: M_CPX_MOR,
            gravity: G_STD,
            rho_crust: RHO_CRUST,
            p_deep_gpa: 8.0,
            dp_gpa: 0.01,
            regime: Regime::Triangle,
            sets: primary::Sets::DEFAULT,
            streamlines: 32,
            fe2_fraction: 0.9,
            morb_mgo_wt: MGO_PLAG_IN,
            olivine_step: 1.0e-4,
        }
    }
}

impl Settings {
    /// These settings on a world whose surface gravity is `g_milli`
    /// thousandths of the standard (`Home::gravity`).
    pub fn on_gravity(mut self, g_milli: f64) -> Self {
        self.gravity = G_STD * g_milli / 1000.0;
        self
    }
}

/// One ridge's melting and its crust.
#[derive(Clone, Debug, PartialEq)]
pub struct Ridge {
    pub t_p_c: f64,
    pub water_ppm: f64,
    /// False if the mantle never crosses its solidus (no crust).
    pub melts: bool,
    /// Pressure (GPa) where the rise meets the solidus; the column is cut
    /// short if this is `Settings::p_deep_gpa`.
    pub p_onset_gpa: f64,
    /// Pressure at the base of the crust, rho_c g h_c, GPa.
    pub p_top_gpa: f64,
    /// Height of the melting column, km: (P_0 - P_top)/(rho_m g).
    pub column_km: f64,
    /// Melt fraction at the base of the crust (the axis streamline's).
    pub f_max: f64,
    /// Mean melt fraction of the column over pressure (the mean of the
    /// streamlines' final F): the crust is `mean_f` of the column's mantle.
    pub mean_f: f64,
    /// Thickness of the igneous crust (the melt, cumulates included), km.
    pub crust_km: f64,
    /// The pooled primary melt: ten oxides, rescaled to 100 wt%, iron as FeO
    /// (the anhydrous basis; `primary::OXP`).
    pub primary: Oxides,
    /// Its water, wt% of the hydrous melt.
    pub primary_h2o_wt: f64,
    /// Olivine removed from the primary melt, fraction of its mass.
    pub olivine: f64,
    /// Forsterite (mole fraction Mg/(Mg+Fe)) of the first and last olivine.
    pub fo_first: f64,
    pub fo_last: f64,
    /// The MORB after the olivine: ten oxides rescaled to 100 wt%.
    pub morb: Oxides,
    /// Its water, wt% of the hydrous melt.
    pub morb_h2o_wt: f64,
}

impl Ridge {
    fn none(t_p_c: f64, water_ppm: f64) -> Ridge {
        Ridge {
            t_p_c,
            water_ppm,
            melts: false,
            p_onset_gpa: 0.0,
            p_top_gpa: 0.0,
            column_km: 0.0,
            f_max: 0.0,
            mean_f: 0.0,
            crust_km: 0.0,
            primary: Oxides::default(),
            primary_h2o_wt: 0.0,
            olivine: 0.0,
            fo_first: 0.0,
            fo_last: 0.0,
            morb: Oxides::default(),
            morb_h2o_wt: 0.0,
        }
    }
}

/// The Katz rise at this T_P and water, from `p_deep_gpa` to the surface.
fn the_rise(t_p_c: f64, water_ppm: f64, set: &Settings) -> melt::Rise {
    melt::rise(t_p_c, water_ppm * 1.0e-6, set.m_cpx, set.p_deep_gpa, 0.0, set.dp_gpa)
}

/// Integral of F dP (GPa) from `p_top` up the column from the onset, F
/// linear between steps.
fn int_f(path: &[Step], p_top: f64) -> f64 {
    let mut s = 0.0;
    for w in path.windows(2) {
        let (a, b) = (w[0], w[1]);
        if a.p <= p_top {
            continue;
        }
        let lo = b.p.max(p_top);
        let f_lo = b.f + (a.f - b.f) * (lo - b.p) / (a.p - b.p);
        s += 0.5 * (a.f + f_lo) * (a.p - lo);
    }
    s
}

/// F at pressure `p` on the path (linear between steps).
fn f_at(path: &[Step], p: f64) -> f64 {
    for w in path.windows(2) {
        let (a, b) = (w[0], w[1]);
        if p <= a.p && p >= b.p {
            return b.f + (a.f - b.f) * (p - b.p) / (a.p - b.p);
        }
    }
    0.0
}

/// The melting of one rise: base of the crust, mean F and thickness.
struct Melting {
    p_top: f64,
    f_max: f64,
    mean_f: f64,
    crust_km: f64,
}

fn melting(rise: &melt::Rise, set: &Settings) -> Option<Melting> {
    let p0 = rise.p_onset?;
    let rg = set.rho_crust * set.gravity;
    // Pressure (GPa) of a crust h km thick, and the crust the column makes
    // when its melting stops at P_top: h = integral F dP / (rho_c g).
    let to_p = |h_km: f64| rg * h_km * 1.0e3 * 1.0e-9;
    let h_of = |p_top: f64| int_f(&rise.path, p_top) * 1.0e9 / rg * 1.0e-3;
    let (mut lo, mut hi) = (0.0f64, p0 * 1.0e9 / rg * 1.0e-3);
    for _ in 0..80 {
        let mid = 0.5 * (lo + hi);
        if h_of(to_p(mid)) > mid {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    let h = 0.5 * (lo + hi);
    let p_top = to_p(h);
    if !(p0 > p_top) || !(h > 1.0e-9) {
        return None;
    }
    let mean_f = int_f(&rise.path, p_top) / (p0 - p_top);
    Some(Melting { p_top, f_max: f_at(&rise.path, p_top), mean_f, crust_km: h })
}

/// The crust (km) a mantle of potential temperature `t_p_c` and `water_ppm`
/// makes at a passive ridge: no composition, so cheap enough to scan.
pub fn crust_km(t_p_c: f64, water_ppm: f64, set: &Settings) -> f64 {
    melting(&the_rise(t_p_c, water_ppm, set), set).map_or(0.0, |m| m.crust_km)
}

/// The potential temperature (C) whose crust is `km` thick, by bisection on
/// [1000, 1900] C (the crust rises with T_P).
pub fn t_p_for_crust(km: f64, water_ppm: f64, set: &Settings) -> f64 {
    let (mut lo, mut hi) = (1000.0f64, 1900.0f64);
    for _ in 0..50 {
        let mid = 0.5 * (lo + hi);
        if crust_km(mid, water_ppm, set) < km {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    0.5 * (lo + hi)
}

/// The path from the onset down to `p_end` as (P, F, T in C) triples, the last point
/// interpolated onto `p_end`.
fn prefix_t(path: &[Step], p_end: f64) -> Vec<(f64, f64, f64)> {
    let mut v: Vec<(f64, f64, f64)> = Vec::new();
    for w in path.windows(2) {
        let (a, b) = (w[0], w[1]);
        if v.is_empty() {
            v.push((a.p, a.f, a.t));
        }
        if b.p >= p_end {
            v.push((b.p, b.f, b.t));
        } else {
            let t = (a.p - p_end) / (a.p - b.p);
            v.push((p_end, a.f + t * (b.f - a.f), a.t + t * (b.t - a.t)));
            return v;
        }
    }
    v
}

/// Water pooled along a path as `primary::pooled_melt` pools an oxide:
/// accumulated fractional melting, residue water X, step x = dF/(1 - F),
/// C_inc = X/(D + x (1 - D)) with Katz's bulk D = 0.01. Returns the pooled
/// melt's water as a mass fraction of the melt.
fn pooled_water(x0: f64, path: &[(f64, f64)]) -> f64 {
    let d = katz::D_H2O;
    let (mut res, mut pool, mut done) = (x0, 0.0f64, 0.0f64);
    for w in path.windows(2) {
        let df = w[1].1 - w[0].1;
        if df <= 0.0 || done >= 1.0 {
            continue;
        }
        let x = (df / (1.0 - done)).min(1.0);
        let inc = res / (d + x * (1.0 - d));
        pool += df * inc;
        res = if x < 1.0 { ((res - x * inc) / (1.0 - x)).max(0.0) } else { 0.0 };
        done += df;
    }
    if done > 0.0 { pool / done } else { 0.0 }
}

/// What the streamlines pooled, before any rescale.
struct Pool {
    /// Pooled melt, raw wt% of the ten oxides (`primary::OXP`).
    melt: [f64; N_PRIMARY],
    /// Its water, mass fraction.
    water: f64,
    /// Mean of the streamlines' final F.
    mean_f: f64,
    /// The pooled melt's traces, ppm (`primary::TRACE_ELS` order), pooled by the
    /// streamlines' melt as the oxides are; all 0 when the source has none.
    trace: TraceVec,
    /// The sulphide's book (`None` without a source S).
    sulphide: Option<RidgeSulphide>,
}

/// What the sulphide of a ridge's mantle did (a source with S: `parcel_traced`'s `(El::S, ppm)`).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct RidgeSulphide {
    /// The source's S, ppm by weight.
    pub s_source_ppm: f64,
    /// S in the pooled primary melt, ppm by weight of the melt; in the MORB it is this over
    /// (1 - olivine), olivine taking none.
    pub s_primary_ppm: f64,
    /// The melt fraction at which the melt had taken all the S (the column's: every streamline
    /// that rises through it shares it), `None` if no streamline exhausted the sulphide.
    pub f_exhausted: Option<f64>,
    /// The share of the pooled melt (by mass) that came from streamlines whose sulphide was exhausted.
    pub exhausted_share: f64,
    /// SCSS (ppm) of the first melt increment (the onset's) and of the axis streamline's last one
    /// that still dissolved S (its exhaustion step, or its top if the sulphide was never exhausted).
    pub scss_first_ppm: f64,
    pub scss_axis_last_ppm: f64,
}

fn pool_streamlines(rise: &melt::Rise, m: &Melting, source: &Oxides, water_ppm: f64, set: &Settings, trace_src: Option<&TraceVec>, s_src: Option<f64>) -> Pool {
    let p0 = rise.p_onset.expect("a melting rise has an onset");
    let ends: Vec<f64> = match set.regime {
        Regime::Column => vec![m.p_top],
        Regime::Triangle => {
            let n = set.streamlines.max(1);
            (0..n).map(|i| m.p_top + (i as f64 + 0.5) / n as f64 * (p0 - m.p_top)).collect()
        }
    };
    let mut melt = [0.0f64; N_PRIMARY];
    let mut trace = [0.0f64; N_TR];
    let table = trace_src.map(|_| TraceTable::new(set.sets));
    let (mut water, mut f_sum, mut f_mean) = (0.0f64, 0.0f64, 0.0f64);
    // The sulphide's tallies over the streamlines.
    let (mut s_pool, mut exh_f, mut exh_melt) = (0.0f64, None::<f64>, 0.0f64);
    let (mut scss_first, mut scss_axis_last) = (None::<f64>, 0.0f64);
    for (n, p_end) in ends.iter().enumerate() {
        let (path, temps): (Vec<(f64, f64)>, Vec<f64>) = prefix_t(&rise.path, *p_end).into_iter().map(|(p, f, t)| ((p, f), t)).unzip();
        let pm = match (&table, trace_src, s_src) {
            (Some(t), Some(c0), Some(s)) => {
                // The oxides' march and the traces' together, with the sulphide.
                let (pm, pt, run) = primary::pooled_melt_sulphide(t, source, c0, s, &path, &temps, set.sets);
                for j in 0..N_TR {
                    trace[j] += pt.f * pt.melt[j];
                }
                s_pool += pm.f * run.s_melt_ppm;
                if let Some(fe) = run.f_exhausted {
                    exh_f = Some(exh_f.map_or(fe, |x| x.min(fe)));
                    exh_melt += pm.f;
                }
                scss_first.get_or_insert(run.scss_first_ppm);
                if n == 0 {
                    scss_axis_last = run.scss_last_ppm;
                }
                pm
            }
            _ => {
                let pm = primary::pooled_melt_with(source, &path, set.sets);
                if let (Some(t), Some(c0)) = (&table, trace_src) {
                    let pt = primary::pooled_melt_traces_with(t, c0, &path);
                    for j in 0..N_TR {
                        trace[j] += pt.f * pt.melt[j];
                    }
                }
                pm
            }
        };
        for i in 0..N_PRIMARY {
            melt[i] += pm.f * pm.melt[i];
        }
        water += pm.f * pooled_water(water_ppm * 1.0e-6, &path);
        f_sum += pm.f;
        f_mean += pm.f / ends.len() as f64;
    }
    if f_sum > 0.0 {
        for v in melt.iter_mut() {
            *v /= f_sum;
        }
        for v in trace.iter_mut() {
            *v /= f_sum;
        }
        water /= f_sum;
        s_pool /= f_sum;
        exh_melt /= f_sum;
    }
    let sulphide = s_src.map(|s| RidgeSulphide {
        s_source_ppm: s,
        s_primary_ppm: s_pool,
        f_exhausted: exh_f,
        exhausted_share: exh_melt,
        scss_first_ppm: scss_first.unwrap_or(0.0),
        scss_axis_last_ppm: scss_axis_last,
    });
    Pool { melt, water, mean_f: f_mean, trace, sulphide }
}

fn normalised(c: &[f64; N_PRIMARY]) -> Oxides {
    let t: f64 = c.iter().sum();
    let mut v = *c;
    if t > 0.0 {
        for x in v.iter_mut() {
            *x *= 100.0 / t;
        }
    }
    primary::to_oxides(&v)
}

/// Water of the hydrous melt, wt%, from `w`, the mass of water per mass of
/// melt without it.
fn wt_hydrous(w: f64) -> f64 {
    100.0 * w / (1.0 + w)
}

/// Everything a run keeps that `Ridge` does not: the raw arrays the
/// whole-mole split needs.
struct Run {
    ridge: Ridge,
    primary_raw: [f64; N_PRIMARY],
    morb_raw: [f64; N_PRIMARY],
    olivine: f64,
    water_primary: f64,
    /// The pooled melt's traces, ppm (all 0 without a trace source).
    trace_primary: TraceVec,
    /// The sulphide's book (`None` without a source S).
    sulphide: Option<RidgeSulphide>,
}

fn run(t_p_c: f64, water_ppm: f64, source: &Oxides, set: &Settings, trace_src: Option<&TraceVec>, s_src: Option<f64>) -> Run {
    let rise = the_rise(t_p_c, water_ppm, set);
    let ridge = Ridge::none(t_p_c, water_ppm);
    let none = |ridge: Ridge| Run { ridge, primary_raw: [0.0; N_PRIMARY], morb_raw: [0.0; N_PRIMARY], olivine: 0.0, water_primary: 0.0, trace_primary: [0.0; N_TR], sulphide: None };
    let Some(m) = melting(&rise, set) else { return none(ridge) };
    let mut ridge = ridge;
    let p0 = rise.p_onset.expect("melting has an onset");
    let pool = pool_streamlines(&rise, &m, source, water_ppm, set, trace_src, s_src);
    if !(pool.mean_f > 0.0) {
        return none(ridge);
    }
    let frac = primary::olivine_fractionate(&pool.melt, set.fe2_fraction, primary::KD_OL, set.morb_mgo_wt, set.olivine_step);
    let water_morb = pool.water / (1.0 - frac.olivine);
    ridge.melts = true;
    ridge.p_onset_gpa = p0;
    ridge.p_top_gpa = m.p_top;
    ridge.column_km = (p0 - m.p_top) * 1.0e9 / (RHO_MANTLE * set.gravity) * 1.0e-3;
    ridge.f_max = m.f_max;
    ridge.mean_f = m.mean_f;
    ridge.crust_km = m.crust_km;
    ridge.primary = normalised(&pool.melt);
    ridge.primary_h2o_wt = wt_hydrous(pool.water);
    ridge.olivine = frac.olivine;
    ridge.fo_first = frac.fo_first;
    ridge.fo_last = frac.fo_last;
    ridge.morb = normalised(&frac.melt);
    ridge.morb_h2o_wt = wt_hydrous(water_morb);
    Run { ridge, primary_raw: pool.melt, morb_raw: frac.melt, olivine: frac.olivine, water_primary: pool.water, trace_primary: pool.trace, sulphide: pool.sulphide }
}

/// A ridge on a mantle of potential temperature `t_p_c` (C) with
/// `water_ppm` (mass) of water and the oxides `source` (a peridotite: e.g.
/// `mantle::silicate_oxides` of a world): its crust thickness, mean melt
/// fraction, pooled primary melt and the MORB left after olivine.
pub fn ridge(t_p_c: f64, water_ppm: f64, source: &Oxides, set: &Settings) -> Ridge {
    run(t_p_c, water_ppm, source, set, None, None).ridge
}

/// A mantle parcel melted at a ridge, in whole moles.
///
/// `source` = `residue` + `morb` + `cumulate`, element by element, exactly:
/// the residue and the morb are integer differences, never a second
/// rounding. `primary` = `morb` + `cumulate` (the pooled melt before the
/// olivine left it). Iron is all ferrous (`fe3` 0), as `primary::
/// element_moles` counts it. The parcel is the mass of mantle that crosses
/// the triangle's base for the streamlines it stands for: its melt is
/// `mean_f` of its mass, as the crust's thickness counts it.
#[derive(Clone, Debug, PartialEq)]
pub struct Parcel {
    pub ridge: Ridge,
    pub mass_g: f64,
    pub source: Glass,
    pub residue: Glass,
    pub primary: Glass,
    pub morb: Glass,
    pub cumulate: Glass,
    /// The mantle's sulphide in the melting (`Some` when `parcel_traced` was given an S).
    pub sulphide: Option<RidgeSulphide>,
}

impl Parcel {
    /// True if source = residue + morb + cumulate and primary = morb +
    /// cumulate, in every element, with no negative moles.
    pub fn closes(&self) -> bool {
        (0..N_EL).all(|k| {
            let (s, r, p, m, c) = (self.source.el[k], self.residue.el[k], self.primary.el[k], self.morb.el[k], self.cumulate.el[k]);
            s == r + p && p == m + c && s >= 0 && r >= 0 && m >= 0 && c >= 0
        })
    }
}

/// `mass_g` grams of `source` mantle through the ridge: the whole-mole book
/// of the melt, its olivine cumulate and the depleted residue. The mantle's
/// water (`water_ppm`) is counted: it goes into the melt by the pooled
/// partition and stays in the MORB (olivine holds none). The ten oxides and the
/// water only: `parcel_traced` adds the traces.
pub fn parcel(t_p_c: f64, water_ppm: f64, source: &Oxides, mass_g: f64, set: &Settings) -> Parcel {
    parcel_traced(t_p_c, water_ppm, source, &[], mass_g, set)
}

/// `parcel` with the mantle's trace elements (`source_ppm`: ppm by weight of
/// the twelve, `mantle::silicate_trace_source`) carried into the primary melt,
/// the MORB and the cumulate (the element vectors of every glass then hold El
/// 23-34), in whole moles, exactly:
///  - melting: each streamline's pooled melt takes the traces by the residue's
///    mineral D's (`primary::pooled_melt_traces`), pooled over the streamlines as the
///    oxides are; the source's and the primary melt's moles are rounded and
///    the residue is the integer difference (the melt never takes more than
///    the source holds);
///  - the olivine that leaves the primary melt (`olivine_fractionate`) takes
///    each trace by Rayleigh with olivine's D (`primary::olivine_trace_d`): the MORB
///    keeps `prim x (1 - olivine)^D` moles (rounded once), the cumulate the
///    rest; an element with no D in olivine (F, Zr, Ag, Sn: no source) stays in
///    the MORB, "not known", not "incompatible".
/// Cr is the oxides' (as it was): `olivine_fractionate` gives olivine none. With
/// `source_ppm` empty it is `parcel`, exactly.
///
/// SULPHIDE (11-26). An `(El::S, ppm)` entry in `source_ppm` (the mantle's S; the traces' own
/// reading skips it) turns the mantle's residual sulphide on: each melt increment dissolves S up
/// to `primary::scss_ppm` of itself (Smythe, Wood & Kiseeva 2017) until the sulphide is
/// exhausted, and while it lasts Cu, Ag, Au, Pb, Co (and Zn, nominally) partition between it and
/// the melt by Kiseeva et al.'s D's (`primary::pooled_melt_sulphide`). The S goes into the primary melt
/// and the MORB in whole moles (`El::S` of every glass; olivine takes none, and no later
/// sulphide saturation is modelled), the residue the integer difference; `Parcel::sulphide` has
/// the F of exhaustion. Without an S the traces are `parcel_traced`'s of before, exactly.
pub fn parcel_traced(t_p_c: f64, water_ppm: f64, source: &Oxides, source_ppm: &[(El, f64)], mass_g: f64, set: &Settings) -> Parcel {
    let c0 = if source_ppm.is_empty() { None } else { Some(primary::trace_source(source, source_ppm)) };
    let s_src = primary::source_s_ppm(source_ppm);
    let r = run(t_p_c, water_ppm, source, set, c0.as_ref(), s_src);
    let mut src = primary::element_moles(&primary::source_vector(source), mass_g);
    let n_src_h2o = round(mass_g * water_ppm * 1.0e-6 / M_H2O) as i64;
    src[El::H as usize] += 2 * n_src_h2o;
    src[El::O as usize] += n_src_h2o;
    let s_tr = c0.as_ref().map(|c| primary::trace_moles(c, mass_g));
    if let Some(t) = &s_tr {
        for k in 0..N_EL {
            src[k] += t[k];
        }
    }
    if let Some(s) = s_src {
        src[El::S as usize] += primary::s_moles(s, mass_g);
    }
    let glass = |el: [i64; N_EL]| Glass { el, fe3: 0 };
    let ridge = r.ridge.clone();
    if !ridge.melts {
        return Parcel { ridge, mass_g, source: glass(src), residue: glass(src), primary: glass([0; N_EL]), morb: glass([0; N_EL]), cumulate: glass([0; N_EL]), sulphide: r.sulphide };
    }
    let m_melt = mass_g * ridge.mean_f;
    // The pooled melt, no more of an element than the source holds.
    let mut prim = primary::element_moles(&r.primary_raw, m_melt);
    let n_h2o = round(m_melt * r.water_primary / M_H2O) as i64;
    prim[El::H as usize] += 2 * n_h2o;
    prim[El::O as usize] += n_h2o;
    if let Some(t) = &s_tr {
        let p_tr = primary::trace_moles(&r.trace_primary, m_melt);
        for k in 0..N_EL {
            prim[k] += p_tr[k].min(t[k]);
        }
    }
    if let Some(sp) = &r.sulphide {
        prim[El::S as usize] += primary::s_moles(sp.s_primary_ppm, m_melt);
    }
    for k in 0..N_EL {
        prim[k] = prim[k].min(src[k]);
    }
    let mut res = [0i64; N_EL];
    for k in 0..N_EL {
        res[k] = src[k] - prim[k];
    }
    // The olivine: what the fractionation took, by mass balance on the raw
    // oxides (primary = olivine x ol + morb x (1 - ol)), in whole moles; it
    // holds no more of an element than the melt did.
    let mut cum = [0i64; N_EL];
    if r.olivine > 0.0 {
        let mut ol = [0.0f64; N_PRIMARY];
        for i in 0..N_PRIMARY {
            ol[i] = ((r.primary_raw[i] - (1.0 - r.olivine) * r.morb_raw[i]) / r.olivine).max(0.0);
        }
        cum = primary::element_moles(&ol, m_melt * r.olivine);
        for k in 0..N_EL {
            cum[k] = cum[k].min(prim[k]);
        }
        // The traces: Rayleigh, olivine's D.
        if s_tr.is_some() {
            let d_ol = primary::olivine_trace_d();
            for (j, e) in super::trace::TRACE_ELS.iter().enumerate() {
                if !e.is_trace() {
                    continue;
                }
                let k = *e as usize;
                let kept = match d_ol[j] {
                    Some(d) => (round(prim[k] as f64 * pow(1.0 - r.olivine, d)) as i64).clamp(0, prim[k]),
                    None => prim[k],
                };
                cum[k] = prim[k] - kept;
            }
        }
    }
    let mut morb = [0i64; N_EL];
    for k in 0..N_EL {
        morb[k] = prim[k] - cum[k];
    }
    Parcel { ridge, mass_g, source: glass(src), residue: glass(res), primary: glass(prim), morb: glass(morb), cumulate: glass(cum), sulphide: r.sulphide }
}

/// A MORB analysis as (oxide, wt%) pairs over the ten primary oxides, for
/// tables.
pub fn oxide_rows(ox: &Oxides) -> [(Ox, f64); N_PRIMARY] {
    let mut out = [(Ox::SiO2, 0.0); N_PRIMARY];
    for (i, o) in primary::OXP.iter().enumerate() {
        out[i] = (*o, ox.get(*o));
    }
    out
}

#[cfg(test)]
#[path = "../../../tests/world/chem/ridge__tests.rs"]
mod tests;
