//! Continental crust making on the real melt: the hydrous arc melt cools in
//! steps, crystals separate (fractionally), the dense cumulates founder into the
//! mantle, and the melt releases its gases. What stays is a buoyant, andesitic
//! crust (the paradox of Jagoutz & Kelemen 2015: a primitive basalt flux in,
//! andesitic crust out).
//!
//! Sources (the extracts are source notes: continental-crust.md and
//! source notes: arc-lld.md; every number below is in them, with its page):
//! - the liquid lines of descent that are this file's BENCHMARKS, not its anchors:
//!   Nandedkar, Ulmer & Muntener 2014 (CMP 167:1015; 0.7 GPa, 3.0 wt% H2O, 30 C
//!   steps from 1170 to 700 C), Ulmer, Kaegi & Muntener 2018 (J. Petrol. 59:11;
//!   1.0 GPa, high-Mg basaltic andesite and basalt), Muntener & Ulmer 2018
//!   (Am. J. Sci. 318:64; the liquids and cumulates of both, EA2) and the
//!   cumulate densities of Muntener & Ulmer 2006 (GRL 33:L21308; 2.91-3.50 g/cm3
//!   at 800 C and the run pressure);
//! - Jagoutz & Kelemen 2015 (Annu. Rev. Earth Planet. Sci. 43: 363): Table 1
//!   (Talkeetna and Kohistan arc-section bulks), the mass balance of Fig. 16
//!   (about 55-70% of the original melt mass returns to the mantle as
//!   density-unstable cumulates; cumulate/crust ratio 2.39 for Rudnick &
//!   Gao's crust, 2.04 for Kohistan), the instability depth (garnet-bearing
//!   lower crust denser than the mantle at more than about 1.0-1.2 GPa), and
//!   Fig. 17 (the magmatic arc flow, 12.9 km3/yr, after Jagoutz & Schmidt 2013);
//! - Kelemen & Behn 2016 (Nature Geosci. 9: 197): 25-89% of the melt mass
//!   must be removed; the dense/buoyant cut at pyrolite's density, 3377 kg/m3
//!   at 700 C and 3 GPa;
//! - Rudnick & Gao 2003 (Treatise on Geochemistry 3.01): Table 11 (heat
//!   production of upper, middle, lower crust), the layer thicknesses (15, 11,
//!   17 km) and weights (0.317, 0.296, 0.388);
//! - Christensen & Mooney 1995 (41.1 km, 2830 kg/m3), Korenaga et al. 2017
//!   (Moho about 500 C, mean continental heat flow 60 mW/m2, mantle 3300
//!   kg/m3, the hypsometry of Eq. 3.12), Eakins & Sharman (ETOPO1, mean land
//!   height 797 m);
//! - Fischer et al. 2019 (Sci. Rep. 9:18716; volcanic-co2.md) Table 3: the arc's
//!   passive CO2 flux 49 Tg/yr and SO2 27 Tg/yr.
//!
//! THE MODEL, stated.
//!  1. THE PATH (`differentiate_melt`). The arc melt is the parcel's own, with
//!     its water; the oxygen of its ferric iron (`MeltPath::fe3_over_fe`) and its
//!     dissolved CO2 and S (`Volatiles`) are put on the book (`input`). Its
//!     liquidus is found by `thermo::equilibrate` (the G25 melt of Green et al.
//!     2025 with the solid solutions of the same set: olivine, orthopyroxene,
//!     clinopyroxene, spinel, garnet, feldspar, ilmenite, biotite, amphibole;
//!     the liquidus: down a 25 C grid from `MeltPath::t_top_c` to the first state
//!     with any crystal, then five halvings; for a melt that has none, a second
//!     pass in which only crystals that weigh count, `MeltPath::liquidus_dust`
//!     of the liquid, and the grid may be walked UP to `MeltPath::t_max_c`,
//!     the melt model's own ceiling: the engine leaves specks of stray minerals
//!     in a picrite's liquid far above its olivine liquidus)
//!     and the melt is cooled from it in steps of `MeltPath::dt_c` (30 C, the
//!     experiments' own step) to the first of: the quartz-saturated cotectic
//!     (`stop_at_quartz`, the granite minimum), `f_stop` of the melt left, the
//!     floor temperature, or no liquid at all. The pressure path STARTS AT THE
//!     ARC'S OWN MOHO: the pressure of the arc crust's thickness
//!     (`MeltPath::planet.moho_km` x 2830 kg/m3 x g: the default 41.1 km is
//!     1.14 GPa, Jagoutz & Kelemen's Talkeetna igneous crust "~40 km thick" and
//!     Kohistan's lower crust "denser than the mantle at depths exceeding ~40 km";
//!     their garnet-bearing lower crust is unstable at "more than about 1.0-1.2
//!     GPa", granulites "at pressures >1.0-1.5 GPa", i.e. 40-55 km of crust),
//!     where the early, ultramafic and garnet-bearing cumulates form, and rises
//!     linearly with falling temperature to `p_end_kbar` (0.7 GPa, Nandedkar's
//!     lower crust) at the floor: the magma ponds at the base of the arc and
//!     ascends as it evolves. `MeltPath::arc_crust_km` sets the thickness; the
//!     same Moho is where the pile founders (module doc 2). The melt model
//!     (Green et al. 2025) is valid wet below 2.0 GPa and carries garnet (g_W24);
//!     1.5 GPa is inside it. At each step the
//!     current liquid's bulk is equilibrated; ALL its crystals leave (fractional:
//!     the experiments' own protocol, each step's starting material being the
//!     previous step's liquid) and the liquid stays, so the elements balance
//!     exactly: the liquid after = the bulk less the crystals less the fluids,
//!     in whole moles (`equilibrate` closes mole for mole; the `rounding` it
//!     leaves, a few moles, stays with the liquid). Mn and P, which the melt
//!     model does not handle, leave with the crystals in the share of the step's
//!     crystal mass (D = 1: judgment), each with the oxygen of its oxide. The
//!     TRACE ELEMENTS (`trace::ENGINE_ELS`: Li, Be, B, F, Cl, Cr, Co, Cu, Zn, Zr,
//!     Ag, Sn, Au, Pb; Cr with the oxygen of its Cr2O3) are distributed at each
//!     step among the crystals, the melt and the free fluid by their sourced D's
//!     (`trace::partition_step`, fractional, whole moles: crystals + fluid + melt =
//!     before, exactly): the cumulates take their traces with them (the layers'
//!     bulks hold them and founder with the rest), the fluid carries its own out
//!     (`Differentiation::fluid_traces`, a separate account for the ore chapter),
//!     and a phase with no sourced D takes none of the element and is listed
//!     (`Differentiation::trace_notes`). `MeltPath::traces = false` is the old rule
//!     (D = 1 by crystal mass).
//!  2. THE FOUNDERING. Every step's crystals are a layer of the cumulate pile,
//!     the first formed at the bottom (the deepest, as they sink to the floor
//!     of the chamber). The pile sits at the Moho's P and T (41 km, 500 C:
//!     `Settings`) for geological time, so each layer is the rock its elements
//!     make THERE (`rock_eq`: `equilibrate` again with the same solid solutions,
//!     where garnet appears at the Moho's pressure and the plagioclase goes: the
//!     garnet granulites and garnetites of Jagoutz & Kelemen); its density is its
//!     mass over the sum of its phases' volumes: the pure phases' ds62 molar
//!     volumes (`molar_volume_pt`, the Tait equation of state of the record) and
//!     the solid solutions' (`solution_unit_pt`, V = dG/dP of the a-x model at the
//!     solution's own composition). The mantle is the parcel's own source by the
//!     same route at the same P and T. THE COLUMN RULE: the pile is a column of
//!     layers; a layer that is denser than the mantle founders (a dense layer
//!     over lighter rock is Rayleigh-Taylor unstable and sinks through to the
//!     mantle, as Jagoutz & Kelemen's dense lower arc crust and Muntener & Ulmer's
//!     cumulates heavier than "upper mantle values"), a lighter one stays as the
//!     lower crust (`cumulates_kept`). The stricter alternative, that the pile
//!     founds as one coherent unit (the longest bottom-up run whose MEAN density
//!     beats the mantle's, a light base holding the rest up), is
//!     `Differentiation::foundered_unit_fraction`, printed beside it.
//!     `MeltStep::rho_moho` is the density of the magmatic assemblage unchanged
//!     (frozen) and `MeltStep::rho_mu06` Muntener & Ulmer's own convention (the
//!     magmatic assemblage at 800 C and the run pressure) for their 2.91-3.50.
//!  3. THE GASES. The free H2O fluid that `equilibrate` returns at a step leaves
//!     with the step (the melt's H2O rises as the crystals leave, and at its
//!     saturation the rest exsolves). The melt's dissolved CO2 is held to
//!     `magma::co2_solubility_ppm` (Dixon 1997 as VolatileCalc has it, Newman &
//!     Lowenstern 2002) at the step's P and T and the liquid's mass; what exceeds
//!     it leaves as CO2. That model is the BASALT one (SiO2 held to 49 wt% inside
//!     magma.rs) and its fugacity table ends at 2 kbar (`magma::solubility_in_range`
//!     is false at these pressures): judgment: it is the only CO2 law in the
//!     sources, extended on its own continuation, and it keeps more CO2 dissolved
//!     in a silicic melt than a rhyolite would. H2O and CO2 are independent
//!     (Newman & Lowenstern: their solubilities do not depend on each other),
//!     pure-fluid. THERE IS NO SULPHUR SOLUBILITY IN magma.rs or in the sources:
//!     the sulphur stays dissolved and follows the liquid, the same as an
//!     incompatible element, and leaves only when the liquid does not exist any
//!     more. When the path ends, the residual liquid freezes in place
//!     (`MeltPath::freeze_residual`): a granitic melt holds no volatiles in its
//!     crystals (the hydrous minerals that took water did so at the last step), so
//!     its remaining H2O, CO2 and S exsolve (second boiling) and leave too.
//!     `Differentiation::gases_on_path` is what left before that.
//!     The gas goes to the book's air (`Gases::air_account`): H2O as H and O,
//!     CO2 as C and O, S as S (its species, SO2 or H2S, is not modelled).
//!  4. THE LAYERS (`column`). The crust is cut into upper, middle and lower
//!     by Rudnick & Gao's thicknesses (15, 11, 17 km, scaled to the Moho
//!     depth). The three layers are the SAME bulk (no intracrustal
//!     differentiation is built here: Rapp & Watson's and Sisson & Kelemen's
//!     melting routes are not run); they differ by the assemblage that P and
//!     T give each. The geotherm is `heat::solve_slabs` with Rudnick & Gao's
//!     heat production per layer, the layers' own conductivity
//!     (`heat::conductivity`) and the mean continental surface heat flow. A
//!     layer's density is its solid assemblage's mass over its ds62 volumes
//!     at the layer's mid-depth P and T; the column's is the
//!     thickness-weighted mean.
//!  5. THE FREEBOARD (`freeboard`). Airy: a column of crust `h` and density
//!     `rho_c` stands `h (1 - rho_c / rho_m)` above the mantle level it
//!     displaces. The ocean basin and the continental lithosphere are not
//!     modelled, so the height above sea level is the Earth's reference column
//!     (41.1 km at 2830 kg/m3, which stands at ETOPO1's mean land height,
//!     797 m) shifted by the difference of the two columns' Airy heights.
//!  6. THE FLUXES AND THE GEMS IN THE LOOP (11-26; `MeltPath::fluxes`, `MeltPath::gems`, `MeltPath::li_d`). The trace ledger holds the melt's F, B and
//!     Li (bare atoms, no oxygen of their own); at every step, and in the liquidus search, they are passed to `thermo::equilibrate` as
//!     `EqOpts::fluxes` in whole moles (the liquid's own calls only, never the rocks `found_steps` re-equilibrates at the Moho): the melt model
//!     carries them (Burnham & Nekvasil's F and B species, Li an ideal solute: `thermo` module doc, THE FLUXES), so a flux-bearing granite melt
//!     goes on crystallising where the flux-free one froze. What the step's crystals, its fluid and its gems take out of the ledger is not in the
//!     next step's fluxes. The gems whose key element is a flux or Be (beryl, spodumene, tourmaline, topaz: `gems::FLUX_GEMS`) crystallise at the
//!     step where the melt, after the step's crystals and fluid left, saturates them (`gems::saturation`, melt mass with its fluxes): the excess
//!     over the highest sourced threshold, in whole formula units, with the key element out of the trace ledger and the cations and the oxygen of
//!     their oxides out of the liquid's (`gems::crystallise_from`, `gems` module doc 2b). Their elements are in the step's cumulate (the
//!     founding is evaluated on the equilibrium's crystals alone), so the book closes as ever. `MeltPath::li_d` is a source's D of Li for the
//!     crystals `trace.rs` has none for (`anatexis::d_of`); without it Li is only taken by the garnet, amphibole, pyroxene D's of `trace.rs`.
//!  6b. THE F SINKS THAT ARE NOT GEMS (11-26; `MeltPath::f_sinks`, `MeltStep::sinks`, `MeltStep::fluorite`). After the four gems have taken what they take, the melt is
//!     tested for fluorite by Dolejs & Baker 2006 (`gems::FluoriteMelt`, `gems` module doc 6): the Ca (with the oxygen of its CaO) out of the liquid's ledger, the F out of
//!     the trace ledger, whole CaF2 units down to the isotherm, never below the law's domain. The next step's fluxes have lost them. The exsolved fluid takes F by
//!     Cassidy et al. 2022's D (step 3 of `partition_step`) and the micas by their D's (`trace.rs`); neither is new here. `found_steps` trims a layer's oxygen that is at most
//!     `1e-3` of its Fe moles over the all-ferric ceiling (`trim_ferric_rounding`): a layer that took all of a melt's last Fe2+ held the whole-mole elements of its
//!     solutions a few moles over it, which `thermo::redox_reconcile` does not allow for and then no assemblage exists (`Infeasible`).
//!
//! Judgments (each also at its line; the sources print none of these):
//! - the end of the pressure path, 0.7 GPa, its linearity in T, and the 30 C step (the tests run 15 C);
//! - the ferric iron of the melt, Fe3+/Fe = 0.18 (Nandedkar's NNO starting
//!   material; arc glasses 0.15-0.30): arc.rs keeps all iron as FeO, and a
//!   reduced melt crystallises no magnetite and follows the tholeiitic trend;
//! - the initial CO2 and S of the primary melt are what the observed arc flux
//!   (Fischer et al. 2019: CO2 49, SO2 27 Tg/yr) over the arc's magma flux
//!   (12.9 km3/yr, Jagoutz & Kelemen Fig. 17, at 2700 kg/m3) says a kilogram of
//!   arc magma carries, 1407 ppm CO2 and 388 ppm S (the totals are therefore
//!   consistent by construction: what the tests compare is WHERE the gas
//!   leaves, and the H2O, for which there is no flux source here);
//! - unhandled Mn and P follow the crystal mass share (D = 1); the trace elements (Cr
//!   among them) follow `trace.rs`'s sourced D's, whose own judgments are listed there;
//! - a layer founders by its own re-equilibrated density, not as a coherent unit (above);
//! - the column is dry: the crust that `column` is given has had its fluid
//!   taken out (`MeltPath::freeze_residual`), its structural water is in its
//!   hydrous minerals.
//!
//! Not in the model, on purpose: the experimental liquid lines are not fitted
//! to; the potassium of the slab fluid (the arc melt has little, so the crust's
//! K2O is low by construction), the lithospheric mantle and the ocean basin (the
//! absolute elevation), a sulphur solubility, fluid-melt partitioning of any
//! element but the trace elements of `trace.rs`.
//!
//! Transcendentals go through `libm` only (host and wasm agree).

use super::arc::ArcParcel;
use super::flex::{G_STD, T_SURFACE_C};
use super::heat;
use super::layer::{Glass, Layer, Origin};
use super::magma;
use super::oxide::Ox;
use super::phase::{atomic_weight, formula, molar_mass, Phase};
use super::quench;
use super::thermo::{self, equilibrate, ss_defs, EqOpts, Equilibrium, Fluxes, SolidSolution, SsCtx, ThermoError, SS_NE};
use super::gems;
use super::trace;
use crate::world::matter::{El, ELS, N_EL};

/// Kelvin from Celsius (the same 273.15 `melt.rs` uses).
const KELVIN: f64 = 273.15;

// ---------------------------------------------------------------------------
// Sourced numbers
// ---------------------------------------------------------------------------

/// Rudnick & Gao 2003, Table 9 footnote (continental-crust.md 1a): the
/// weights of the upper, middle and lower crust in the bulk (thickness shares
/// of the global crust: not the 15 : 11 : 17 km of their 40 km example, which
/// give 0.349 / 0.256 / 0.395; the column below uses the thicknesses).
pub const RG_WEIGHTS: [f64; 3] = [0.317, 0.296, 0.388];

/// Rudnick & Gao 2003 p. 21 (continental-crust.md 1a): the thicknesses of the
/// upper (about 15), middle (11) and lower (17) crust of a 40 km crust, km.
pub const RG_THICKNESS_KM: [f64; 3] = [15.0, 11.0, 17.0];

/// Rudnick & Gao 2003, Table 11 (continental-crust.md 1a; unit uW/m3, the
/// text layer prints "mW m23" and Hacker et al. 2015 Table 4 lists the upper
/// crust at 1.58 uW/m3): the heat production of the upper, middle and lower
/// crust.
pub const RG_HEAT_UW_M3: [f64; 3] = [1.65, 1.00, 0.19];

/// Christensen & Mooney 1995 (abstract; continental-crust.md 1c): the
/// weighted mean crustal thickness, km, and mean density, kg/m3.
pub const CM_THICKNESS_KM: f64 = 41.1;
pub const CM_DENSITY: f64 = 2830.0;

/// Korenaga et al. 2017 section 3(c) (continental-crust.md 4a): the density
/// they adopt for the continental crust, kg/m3 (2800-2900 is the range they
/// give), and the mantle's at the ambient potential temperature.
pub const KORENAGA_RHO_CC: f64 = 2880.0;
pub const RHO_MANTLE: f64 = 3300.0;

/// Korenaga et al. 2017 section 3(c): the Moho of the present continents is
/// about 500 C and the mean continental heat flow about 60 mW/m2.
pub const KORENAGA_MOHO_C: f64 = 500.0;
pub const Q_CONTINENT_W_M2: f64 = 0.060;

/// Kelemen & Behn 2016, "Mass balance for relamination versus delamination"
/// (continental-crust.md 2d): the share of the arc melt's mass that must be
/// removed, 25-89%.
pub const PHI_KB: (f64, f64) = (0.25, 0.89);

/// Jagoutz & Kelemen 2015 p. 390, Fig. 16b caption (continental-crust.md 2a):
/// "~55-70% of the original melt mass is returned to the upper mantle".
pub const PHI_JK: (f64, f64) = (0.55, 0.70);

/// Jagoutz & Kelemen 2015 Fig. 16b: the cumulate/crust mass ratio, 2.04 for
/// Kohistan and 2.39 for Rudnick & Gao's bulk crust.
pub const RATIO_JK: (f64, f64) = (2.04, 2.39);

/// Eakins & Sharman, ETOPO1 hypsographic curve (continental-crust.md 4b):
/// the mean land height, km.
pub const ETOPO1_LAND_KM: f64 = 0.797;

/// The oxides compared with the section bulks, in the order of `JK_BULK`:
/// SiO2, TiO2, Al2O3, FeOT, MnO, MgO, CaO, Na2O, K2O (P2O5 is left out: the
/// arc melt has none and the ten oxides of `primary` hold Cr2O3 in its place).
pub const FIT_OXIDES: [Ox; 9] = [Ox::SiO2, Ox::TiO2, Ox::Al2O3, Ox::FeO, Ox::MnO, Ox::MgO, Ox::CaO, Ox::Na2O, Ox::K2O];

/// Jagoutz & Kelemen 2015 Table 1 (p. 378; continental-crust.md 2a): the
/// bulk of each arc section, wt%, in the order of `FIT_OXIDES`. Talkeetna
/// bulk A, B, C, D (four estimates; C, SiO2 about 56 and Mg# 0.52, is the
/// authors' intermediate one) and Kohistan bulk 1, 2, 3.
pub const JK_BULK: [(&str, [f64; 9]); 7] = [
    ("Talkeetna A", [61.7, 0.63, 16.4, 6.38, 0.15, 3.43, 6.91, 3.64, 0.62]),
    ("Talkeetna B", [61.1, 0.59, 16.4, 6.33, 0.14, 3.85, 7.22, 3.54, 0.62]),
    ("Talkeetna C", [55.8, 0.64, 17.4, 7.84, 0.16, 5.42, 9.23, 2.88, 0.47]),
    ("Talkeetna D", [50.4, 0.68, 18.4, 9.39, 0.18, 7.03, 11.31, 2.20, 0.31]),
    ("Kohistan 1", [59.3, 0.68, 17.0, 6.26, 0.13, 4.32, 7.21, 3.42, 1.52]),
    ("Kohistan 2", [56.6, 0.73, 17.6, 7.44, 0.15, 4.93, 8.26, 3.08, 1.13]),
    ("Kohistan 3", [57.5, 0.73, 17.4, 7.34, 0.15, 4.37, 7.94, 3.12, 1.28]),
];

/// The mean of the seven section bulks, wt%, in the order of `FIT_OXIDES`:
/// what the tests set the stayed crust beside (it is not fitted to).
pub fn section_target() -> [f64; 9] {
    let mut t = [0.0; 9];
    for (_, b) in JK_BULK.iter() {
        for i in 0..9 {
            t[i] += b[i] / JK_BULK.len() as f64;
        }
    }
    t
}

/// Korenaga et al. 2017 Eq. (3.12) (continental-crust.md 4a; the image of the
/// equation read, the coefficients and break points from the text): the
/// present hypsometry, height z (km; sea level is where z = 0, x = 0.725) at
/// the cumulative fraction `x` of the Earth's surface area, lowest first.
/// Pieces: x1 <= x < x2 (slope), x2 <= x < x3 (shelf), x3 <= x <= 1 (land).
/// `None` below x1 (the ocean floor is not part of the continental fit).
pub fn korenaga_z_km(x: f64) -> Option<f64> {
    const X: [f64; 3] = [0.575, 0.657, 0.725];
    const A: [f64; 8] = [-18.18, 27.36, -2.127, 2.932, -2.642, 3.642, 4.5, 52.03];
    if !(X[0]..=1.0).contains(&x) {
        return None;
    }
    Some(if x < X[1] {
        A[0] + A[1] * x
    } else if x < X[2] {
        A[2] + A[3] * x
    } else {
        A[4] + A[5] * x + A[6] * libm::exp(A[7] * (x - 1.0))
    })
}

/// The mean height of the land (x3..1) by Eq. (3.12), km; the extract's own
/// integral is 0.814 km (agreeing with 797-835 m of ETOPO1 and Whitehead &
/// Clift). Midpoint rule over 20000 steps.
pub fn korenaga_land_mean_km() -> f64 {
    const X3: f64 = 0.725;
    let n = 20_000;
    let dx = (1.0 - X3) / n as f64;
    let mut s = 0.0;
    for i in 0..n {
        s += korenaga_z_km(X3 + (i as f64 + 0.5) * dx).unwrap_or(0.0);
    }
    s / n as f64
}

/// Muntener & Ulmer 2006, Fig. 2 / Fig. 3 (arc-lld.md section 4.1): the density
/// of the experimental cumulates after cooling to 800 C at the run pressure,
/// g/cm3: the least (a hornblende-plagioclase gabbro at 0.8 GPa, 2.91) and the
/// greatest (a clinopyroxene-spinel-websterite of the 1.0 GPa fractional series,
/// 3.50; a garnetite plots near 3.8 and a 1.2 GPa garnet-hornblendite 3.59-3.81).
pub const MU06_DENSITY_G_CM3: (f64, f64) = (2.91, 3.50);

/// The temperature at which Muntener & Ulmer 2006 evaluate the cumulate
/// densities (800 C for all but their 1.5 GPa runs), C.
pub const MU06_T_C: f64 = 800.0;

/// Fischer et al. 2019, Table 3 (volcanic-co2.md): the arc's passive CO2 and SO2
/// fluxes, Tg/yr.
pub const ARC_CO2_TG_YR: f64 = 49.0;
pub const ARC_SO2_TG_YR: f64 = 27.0;

/// Jagoutz & Kelemen 2015, Fig. 17 (continental-crust.md, after Jagoutz &
/// Schmidt 2013): the magmatic arc flow, km3/yr.
pub const ARC_MAGMA_KM3_YR: f64 = 12.9;

/// Density of the arc magma that flux is a volume of, kg/m3. judgment: 2700,
/// the order of a hydrous basaltic andesite melt and of the crust it makes.
pub const ARC_MAGMA_KG_M3: f64 = 2700.0;

/// The CO2 (ppm by weight) one kilogram of arc magma carries if the arc's CO2
/// flux is all of the magma's: `ARC_CO2_TG_YR` over `ARC_MAGMA_KM3_YR`.
pub const ARC_CO2_PPM: f64 = ARC_CO2_TG_YR * 1.0e9 / (ARC_MAGMA_KM3_YR * 1.0e9 * ARC_MAGMA_KG_M3) * 1.0e6;

/// The same for sulphur: the SO2 flux is 32.06/64.06 sulphur by mass.
pub const ARC_S_PPM: f64 = ARC_SO2_TG_YR * (32.06 / 64.06) * 1.0e9 / (ARC_MAGMA_KM3_YR * 1.0e9 * ARC_MAGMA_KG_M3) * 1.0e6;

// ---------------------------------------------------------------------------
// Settings
// ---------------------------------------------------------------------------

/// The continental column's own numbers (`column`, `freeboard`) and the Moho
/// conditions the cumulates found at.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Settings {
    /// Gravity, m/s2 (the planet's).
    pub gravity_m_s2: f64,
    /// Depth of the Moho, km (Christensen & Mooney), and its temperature, C
    /// (Korenaga et al.).
    pub moho_km: f64,
    pub moho_t_c: f64,
    /// Mean surface heat flow of the continental geotherm, W/m2.
    pub q_surface_w_m2: f64,
    /// The column keeps the crust's water (false: it is taken out). The crust
    /// of `differentiate_melt` has had its fluid taken out already, so a column
    /// of it is `keep_water: true` (its structural water is in its minerals).
    pub keep_water: bool,
}

impl Default for Settings {
    fn default() -> Settings {
        Settings { gravity_m_s2: G_STD, moho_km: CM_THICKNESS_KM, moho_t_c: KORENAGA_MOHO_C, q_surface_w_m2: Q_CONTINENT_W_M2, keep_water: false }
    }
}

impl Settings {
    /// The same on a planet of `g_milli` thousandths of Earth's gravity.
    pub fn on_gravity(mut self, g_milli: f64) -> Settings {
        self.gravity_m_s2 = G_STD * g_milli / 1000.0;
        self
    }

    /// Pressure at the Moho, kbar: a crust of Christensen & Mooney's mean
    /// density over `moho_km` (1 kbar = 1e8 Pa).
    pub fn moho_p_kbar(&self) -> f64 {
        self.moho_km * 1.0e3 * CM_DENSITY * self.gravity_m_s2 / 1.0e8
    }
}

/// What the primary arc melt carries beyond its water: dissolved CO2 and
/// sulphur, ppm by weight of the melt (`ARC_CO2_PPM`, `ARC_S_PPM`).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Volatiles {
    pub co2_ppm: f64,
    pub s_ppm: f64,
}

impl Default for Volatiles {
    fn default() -> Volatiles {
        Volatiles { co2_ppm: ARC_CO2_PPM, s_ppm: ARC_S_PPM }
    }
}

/// A mineral/melt D of Li as a function of the crystal, the pressure (GPa) and the temperature (C): `None` where the source has none.
#[derive(Clone)]
pub struct LiD(pub std::sync::Arc<dyn Fn(&trace::Crystal, f64, f64) -> Option<f64> + Send + Sync>);

impl LiD {
    pub fn new(f: impl Fn(&trace::Crystal, f64, f64) -> Option<f64> + Send + Sync + 'static) -> LiD {
        LiD(std::sync::Arc::new(f))
    }
}

impl std::fmt::Debug for LiD {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str("LiD(..)")
    }
}

/// The path the melt is taken down: what `differentiate_melt` runs on.
#[derive(Clone, Debug)]
pub struct MeltPath {
    /// Pressure at the liquidus, kbar; `None` is the arc's Moho (`planet`'s
    /// `moho_km`, the arc crust's own thickness). Linear in T to `p_end_kbar` at
    /// `t_floor_c`.
    pub p_start_kbar: Option<f64>,
    /// Pressure at `t_floor_c`, kbar: 7 (Nandedkar's 0.7 GPa, the lower crust the
    /// magma has ascended to). judgment.
    pub p_end_kbar: f64,
    /// The cooling step, C: 30 (the experiments' own step, 50 at the lowest T).
    pub dt_c: f64,
    /// The top of the liquidus search (the first pass, below) and the floor of the path, C.
    pub t_top_c: f64,
    pub t_floor_c: f64,
    /// The liquidus search's second pass (below) walks up to this, C, when it finds crystals at `t_top_c`: 1935. The top of the melt model's own
    /// validity: Green et al.'s melt is fitted and meant "from 650 C to the peridotite liquidus" (Holland, Green & Powell 2018 abstract, whose
    /// melt Green et al. 2025 correct; Perple_X's header for it: "923 K < T < peridotite liquidus"), and the hottest liquidus among the
    /// constraints it is fitted to is the KLB-1 peridotite's at 28 kbar, 1900-1935 C (H18 appendix, constraint 8; `source notes: melt-model.md`
    /// section 8). A crustal melt's liquidus is far below a peridotite's, so any melt the model can describe has its liquidus below this.
    /// `t_max_c == t_top_c` is no walk up.
    pub t_max_c: f64,
    /// The liquidus search's second pass, which runs only for a melt the first (any crystal counts, `t_top_c` the top) finds no liquidus for:
    /// there a crystal counts only if the crystals weigh more than this share of the liquid. 1e-6, judgment, read off the engine: the picritic
    /// melt of seed 22's arc template 0 (14.6 wt% MgO) returns specks of 1 to 5 stray minerals (FeTalc, Periclase, Goethite, Nepheline, quartz ...)
    /// weighing at most 2.4e-8 of the liquid at EVERY probe from 1300 to 1650 C at 9.1, 10.1 and 10.7 kbar (a speck at 1450 C is what made the first
    /// pass say `NoLiquidus`), and its olivine, the real liquidus at 1290-1300 C, weighs 3.7e-3 or more at the first probe and grows smoothly after.
    /// 0 is no second pass.
    pub liquidus_dust: f64,
    /// Stop when the liquid is this share of the input melt's mass (Ulmer
    /// 2018, p. 53: 16-20% liquid at the end of the series; Nandedkar 14.2%).
    pub f_stop: f64,
    /// Stop when quartz has joined the crystals: the liquid is on the
    /// quartz-feldspar cotectic, the granite minimum.
    pub stop_at_quartz: bool,
    pub max_steps: usize,
    /// Fe3+/Fe of the melt (see the module doc).
    pub fe3_over_fe: f64,
    pub volatiles: Volatiles,
    /// The residual liquid freezes in place at the end of the path and its
    /// dissolved volatiles leave; `false` keeps them in the crust.
    pub freeze_residual: bool,
    /// Distribute the trace elements (`trace::ENGINE_ELS`) among the crystals, the melt
    /// and the fluid by their sourced D's; `false` keeps the old rule (they follow the
    /// crystals by mass, D = 1, and the fluid carries none).
    pub traces: bool,
    /// The residual liquid's own F, B and Li (the trace ledger's whole moles after every step) go to `equilibrate` as `EqOpts::fluxes` at every
    /// step and in the liquidus search (module doc 6): the melt carries them and they lower its solidus. They go to the liquid's calls only, not to
    /// the rocks `found_steps` re-equilibrates at the Moho. `false` is the flux-free melt of the earlier chapter. With it on, `eq.fluxes` is ignored.
    pub fluxes: bool,
    /// Crystallise the gems whose key element is a flux or Be (`gems::FLUX_GEMS`) in the loop, at the step where the melt saturates them: they take
    /// their elements (the key element, the cations and the oxygen of their oxides: `gems` module doc 2b) out of the melt, so the next step's
    /// fluxes have dropped by them, and the steps carry the tests and the takes (`MeltStep::gem_tests`, `MeltStep::gems`). Needs `traces`
    /// (the ledger the keys are in).
    pub gems: bool,
    /// Crystallise the F sinks that are not gems in the loop (`gems::Gem::Fluorite`: CaF2 at Dolejs & Baker's 2006 saturation; module doc 6b), taking
    /// their Ca (with its oxide's oxygen) out of the liquid's ledger and their F out of the trace ledger, as the gems do. Needs `traces`. Fluorite
    /// is tested after the four gems have taken what they take.
    pub f_sinks: bool,
    /// A source's mineral/melt D of Li for the crystals `trace.rs` has none for (quartz, the feldspars, the micas: `anatexis::d_of`): when set,
    /// Li is partitioned with it (Rayleigh over the step's crystals, `lost = crystals + fluid`) instead of `trace::partition_step`'s own D's.
    pub li_d: Option<LiD>,
    /// The temperature at which the pile and the mantle are compared for
    /// foundering, C. judgment: 800 (Muntener & Ulmer 2006's own: "to account for
    /// post-magmatic cooling", the hot Moho of an arc; the 500 C of Korenaga's
    /// old continental Moho is `planet.moho_t_c`, for the column).
    pub founder_t_c: f64,
    /// The Moho (depth and pressure), the column, the planet's gravity.
    pub planet: Settings,
    /// The melt and the solid solutions `equilibrate` runs on.
    pub eq: EqOpts,
}

impl Default for MeltPath {
    fn default() -> MeltPath {
        MeltPath {
            p_start_kbar: None,
            p_end_kbar: 7.0,
            dt_c: 30.0,
            t_top_c: 1450.0,
            t_max_c: 1935.0,
            t_floor_c: 650.0,
            liquidus_dust: 1.0e-6,
            f_stop: 0.15,
            stop_at_quartz: true,
            max_steps: 40,
            fe3_over_fe: 0.18,
            volatiles: Volatiles::default(),
            freeze_residual: true,
            traces: true,
            fluxes: true,
            gems: true,
            f_sinks: true,
            li_d: None,
            founder_t_c: MU06_T_C,
            planet: Settings::default(),
            eq: EqOpts::default(),
        }
    }
}

impl MeltPath {
    /// The same on a planet of `g_milli` thousandths of Earth's gravity.
    pub fn on_gravity(mut self, g_milli: f64) -> MeltPath {
        self.planet = self.planet.on_gravity(g_milli);
        self
    }

    /// An isobaric path at `p_kbar` (the experiments').
    pub fn isobaric(mut self, p_kbar: f64) -> MeltPath {
        self.p_start_kbar = Some(p_kbar);
        self.p_end_kbar = p_kbar;
        self
    }

    /// The same for an arc crust `km` thick: the path starts at its Moho pressure
    /// and the pile founders there.
    pub fn arc_crust_km(mut self, km: f64) -> MeltPath {
        self.planet.moho_km = km;
        self
    }

    /// Pressure at the liquidus, kbar.
    pub fn p_start(&self) -> f64 {
        self.p_start_kbar.unwrap_or_else(|| self.planet.moho_p_kbar())
    }
}

// ---------------------------------------------------------------------------
// Density at P and T
// ---------------------------------------------------------------------------

/// The molar volume of a ds62 end-member at `p_kbar` and `t_k`, cm3/mol: the
/// pressure derivative of its Gibbs energy (the record's Tait equation of
/// state with thermal pressure, `thermo::g_endmember`), V = dG/dP, central
/// difference over +-0.05 kbar (one-sided at P = 0). 1 kJ/kbar is 1 J/bar is
/// 10 cm3. `None` for a phase with no ds62 record.
pub fn molar_volume_pt(p: Phase, p_kbar: f64, t_k: f64) -> Option<f64> {
    thermo::record(p)?;
    let h = 0.05;
    let (lo, hi) = ((p_kbar - h).max(0.0), p_kbar + h);
    Some((thermo::g_endmember(p, hi, t_k) - thermo::g_endmember(p, lo, t_k)) / (hi - lo) * 10.0)
}

/// The density of an assemblage of phases (whole moles) at `p_kbar` and
/// `t_k`, kg/m3: its mass (molar masses) over its volume (`molar_volume_pt`).
/// `None` if a phase has no ds62 record or the assemblage is empty.
pub fn density_pt(phases: &[(Phase, i64)], p_kbar: f64, t_k: f64) -> Option<f64> {
    let (mut g, mut cm3) = (0.0, 0.0);
    for &(p, n) in phases {
        g += n as f64 * molar_mass(p);
        cm3 += n as f64 * molar_volume_pt(p, p_kbar, t_k)?;
    }
    if cm3 > 0.0 { Some(g / cm3 * 1.0e3) } else { None }
}

/// A glass's rock at `p_kbar` and `t_k`: its ds62 assemblage and that
/// assemblage's density, kg/m3 (the solid phases only: free water and the
/// elements the minimiser does not handle are not part of the density).
pub fn rock_at(g: &Glass, p_kbar: f64, t_k: f64) -> Result<(Vec<(Phase, i64)>, f64), ThermoError> {
    let mut l = Layer::new(Origin::Intruded, 0);
    l.glass = Some(*g);
    let m = thermo::metamorphose(&mut l, p_kbar, t_k)?;
    let rho = density_pt(&m.phases, p_kbar, t_k).ok_or(ThermoError::Infeasible)?;
    Ok((m.phases, rho))
}


// ---------------------------------------------------------------------------
// The density of what crystallises
// ---------------------------------------------------------------------------

/// Mass (g) and volume (cm3) of one mixing unit of a solid solution at its
/// composition `sol.proportions`, at `p_kbar` and `t_k`: the mass from the
/// end-members' formulae, the volume V = dG/dP of the a-x model's own Gibbs
/// energy (central difference over +-0.05 kbar, 1 kJ/kbar = 10 cm3), the same
/// way `molar_volume_pt` has it for a ds62 end-member. `None` if the composition
/// has no Gibbs energy there (a site fraction outside 0..1).
pub fn solution_unit_pt(sol: &SolidSolution, p_kbar: f64, t_k: f64) -> Option<(f64, f64)> {
    let def = ss_defs(sol.set).iter().find(|d| d.short == sol.short)?;
    let h = 0.05;
    let (lo, hi) = ((p_kbar - h).max(0.0), p_kbar + h);
    let (c_lo, c_hi) = (SsCtx::new(sol.set, def, lo, t_k), SsCtx::new(sol.set, def, hi, t_k));
    let mut p = [0.0; SS_NE];
    for i in 0..c_hi.n {
        let name = c_hi.em_name(i);
        p[i] = sol.proportions.iter().find(|e| e.0 == name).map_or(0.0, |e| e.1);
    }
    let (g_lo, g_hi) = (c_lo.g_of(&p), c_hi.g_of(&p));
    if !(g_lo.is_finite() && g_hi.is_finite()) {
        return None;
    }
    let el = c_hi.elements(&p);
    let mass: f64 = (0..N_EL).map(|e| el[e] * atomic_weight(ELS[e]).unwrap_or(0.0)).sum();
    let v = (g_hi - g_lo) / (hi - lo) * 10.0;
    if mass > 0.0 && v > 0.0 { Some((mass, v)) } else { None }
}

/// Mass (g) and volume (cm3) of the crystals of an equilibrium (its pure
/// minerals by ds62 molar volumes, its solid solutions by `solution_unit_pt`,
/// scaled to the whole moles of the elements each holds) at `p_kbar` and `t_k`.
/// `None` if a phase has no volume there.
pub fn crystals_mass_volume(eq: &Equilibrium, p_kbar: f64, t_k: f64) -> Option<(f64, f64)> {
    let (mut g, mut cm3) = (0.0, 0.0);
    for &(p, n) in &eq.phases {
        g += n as f64 * molar_mass(p);
        cm3 += n as f64 * molar_volume_pt(p, p_kbar, t_k)?;
    }
    for s in &eq.solutions {
        let (m1, v1) = solution_unit_pt(s, p_kbar, t_k)?;
        g += s.mass_g;
        cm3 += s.mass_g / m1 * v1;
    }
    Some((g, cm3))
}

/// The element moles of `g` the melt model handles, with the oxygen of the
/// unhandled ones (Mn, Cr, P ...: `oxide_o_per_cation`) taken out with them.
pub fn handled_part(g: &Glass) -> [i64; N_EL] {
    let mut el = g.el;
    let mut o = 0.0;
    for e in ELS.iter().copied().filter(|&e| e != El::O && !thermo::handled(e)) {
        o += oxide_o_per_cation(e) * el[e as usize] as f64;
        el[e as usize] = 0;
    }
    el[El::O as usize] -= libm::round(o) as i64;
    el
}

/// The rock of `el` (handled elements only) at `p_kbar` and `t_c` by the same melt
/// model and solid solutions as the path (`equilibrate`): (the equilibrium, its
/// density, its mass g, its volume cm3). The solids by `crystals_mass_volume`, a
/// liquid (a partial melt at a hot Moho) by `magma::melt_density` (DensityX) of its
/// oxides; a free fluid is not part of it (it leaves).
pub fn rock_eq(el: &[i64; N_EL], p_kbar: f64, t_c: f64, opts: &EqOpts) -> Result<(Equilibrium, f64, f64, f64), ThermoError> {
    let eq = equilibrate(el, p_kbar, t_c, opts)?;
    let t_k = t_c + KELVIN;
    let (mut g, mut v) = crystals_mass_volume(&eq, p_kbar, t_k).ok_or(ThermoError::Infeasible)?;
    if let Some(l) = &eq.liquid {
        let fe3 = libm::round(l.fe3_ratio * l.elements[El::Fe as usize] as f64) as i64;
        let ox = quench::glass_oxides(&Glass { el: l.elements, fe3 });
        let rho = magma::melt_density(&ox, t_k, p_kbar * 1.0e3);
        if !(rho > 0.0) {
            return Err(ThermoError::Infeasible);
        }
        g += l.mass_g;
        v += l.mass_g / rho * 1.0e3;
    }
    Ok((eq, g / v * 1.0e3, g, v))
}

// ---------------------------------------------------------------------------
// The differentiation
// ---------------------------------------------------------------------------

/// What can go wrong.
#[derive(Clone, Debug, PartialEq)]
pub enum CrustError {
    /// The parcel has no melt.
    NoMelt,
    /// The melt still has crystals at the very top of the liquidus search
    /// (`MeltPath::t_max_c`), or none of the temperatures down to `t_floor_c` is
    /// free of them: there is no liquidus to start from.
    NoLiquidus,
    /// The books do not close (a bug: reported with the element).
    Closure(El),
    Thermo(ThermoError),
}

impl From<ThermoError> for CrustError {
    fn from(e: ThermoError) -> CrustError {
        CrustError::Thermo(e)
    }
}

/// Oxygen per cation of the oxide an element the melt model does not handle is
/// carried as (`layer::OXIDE_OF`: MnO, Cr2O3, P2O5, NiO), moles of O per mole
/// of the element; the same the layer's `glass_o_halves` keeps with it.
fn oxide_o_per_cation(e: El) -> f64 {
    match e {
        El::Mn | El::Ni => 1.0,
        El::Cr => 1.5,
        El::P => 2.5,
        _ => 0.0,
    }
}

/// An element the melt model does not handle and that follows the crystals
/// (oxygen, carbon and sulphur are books of their own here).
fn follows_crystals(e: El) -> bool {
    e != El::O && e != El::C && e != El::S && !thermo::handled(e)
}

/// Why the path ended.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum StopReason {
    /// Quartz joined the crystals: the granite (quartz-feldspar) cotectic.
    GraniteMinimum,
    /// `MeltPath::f_stop` of the melt was left.
    MeltFraction,
    /// The floor temperature.
    Floor,
    /// There was no liquid: it solidified.
    Solidified,
    /// The melt model refused the melt with its fluxes (`ThermoError::Infeasible`: F or B beyond the Na, Al and Si that can complex them, or a
    /// peralkaline liquid, which the G25 melt cannot represent): the path ends at the last step that solved, and the liquid freezes there.
    FluxLimit,
    /// `max_steps`.
    MaxSteps,
}

/// What left a magma (or the book's air receives), whole moles.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct Gases {
    pub h2o_mol: i64,
    pub co2_mol: i64,
    /// Sulphur, moles of S (the species, SO2 or H2S, is not modelled).
    pub s_mol: i64,
}

impl Gases {
    /// The elements the gas holds: H2O as H and O, CO2 as C and O, S as S.
    pub fn elements(&self) -> [i64; N_EL] {
        let mut e = [0i64; N_EL];
        e[El::H as usize] = 2 * self.h2o_mol;
        e[El::O as usize] = self.h2o_mol + 2 * self.co2_mol;
        e[El::C as usize] = self.co2_mol;
        e[El::S as usize] = self.s_mol;
        e
    }

    /// The element moles the book's air account takes in (`Realm::air` is a
    /// signed `[i128; N_EL]` account of the same elements).
    pub fn air_account(&self) -> [i128; N_EL] {
        self.elements().map(|n| n as i128)
    }

    /// Mass, g.
    pub fn mass_g(&self) -> f64 {
        self.h2o_mol as f64 * Ox::H2O.molar_mass() + self.co2_mol as f64 * Ox::CO2.molar_mass() + self.s_mol as f64 * atomic_weight(El::S).unwrap_or(32.06)
    }

    fn add(&mut self, o: &Gases) {
        self.h2o_mol += o.h2o_mol;
        self.co2_mol += o.co2_mol;
        self.s_mol += o.s_mol;
    }
}

/// One step of the cooling.
#[derive(Clone, Debug, PartialEq)]
pub struct MeltStep {
    pub t_c: f64,
    pub p_kbar: f64,
    /// The liquid left after the step's crystals went, as a share of the
    /// melt's own mass (its oxides and water; not the CO2 and S it carries).
    pub f_liquid: f64,
    /// The liquid's oxides, wt% of the liquid with its water
    /// (`thermo::OXIDE_WT_NAMES`: SiO2, TiO2, Al2O3, Fe2O3, FeO, MgO, CaO,
    /// Na2O, K2O, H2O); zero if there is no liquid.
    pub liquid_wt: [f64; 10],
    /// The crystals of the step, mass %, largest first (pure phases by name,
    /// the solutions by their a-x short name).
    pub crystals: Vec<(String, f64)>,
    /// The step's crystals as a share of the input melt's mass.
    pub crystal_frac: f64,
    /// The element moles of the crystals (the handled elements): the layer's bulk.
    pub crystal_el: [i64; N_EL],
    /// Their density as crystallised (the magmatic assemblage) at the Moho's P and
    /// T, kg/m3; re-equilibrated there (`rock_eq`: the rock the layer is once it
    /// has sat at the Moho), kg/m3; and as crystallised at Muntener & Ulmer 2006's
    /// own conditions (800 C, this step's pressure), kg/m3. 0 if there are none.
    pub rho_moho: f64,
    pub rho_equil: f64,
    pub rho_mu06: f64,
    /// Denser than the mantle at the Moho once re-equilibrated: the layer founders
    /// (`found_steps`).
    pub founders: bool,
    /// H2O (mol) and CO2 (mol) that left at the step; the CO2 the liquid
    /// carries after it and the most it can hold there, ppm.
    pub h2o_out_mol: i64,
    pub co2_out_mol: i64,
    pub co2_ppm: f64,
    pub co2_capacity_ppm: f64,
    /// Quartz is among the crystals.
    pub quartz: bool,
    /// The liquid's mass after the step, g (its oxides and water), less what the step's gems took out of it (`MeltPath::gems`).
    pub liquid_mass_g: f64,
    /// What the step did to the trace elements.
    pub trace: TraceStep,
    /// The F, B and Li the liquid carried into the step's equilibrium (`MeltPath::fluxes`; zero if off).
    pub fluxes: Fluxes,
    /// The melt's whole mass after the step and its gems, g: `liquid_mass_g` and its F, B and Li (bare atoms on top of the oxides). The mass
    /// the sources' wt% of F, B2O3 and Li are over.
    pub melt_total_g: f64,
    /// The gem tests of the step's melt, on the melt after the step's crystals and fluid left and before its gems (`MeltPath::gems`; empty
    /// if off), in `gems::GEMS` order.
    pub gem_tests: Vec<gems::Saturation>,
    /// What the step's gems took out of the melt.
    pub gems: Vec<gems::Crystallised>,
    /// The fluorite test of the step's melt (after the gems took theirs; Dolejs & Baker 2006: `gems::FluoriteMelt::test`), and what the F sinks that
    /// are not gems took (`MeltPath::f_sinks`; fluorite).
    pub fluorite: Option<gems::FluoriteTest>,
    pub sinks: Vec<gems::Crystallised>,
}

/// What a step did to the trace elements (`trace::partition_step`), whole moles.
#[derive(Clone, Debug, PartialEq)]
pub struct TraceStep {
    /// The liquid's trace moles after the step.
    pub melt_mol: [i64; N_EL],
    /// What went into the step's crystals (the layer) and into the fluid that left.
    pub to_crystals: [i64; N_EL],
    pub to_fluid: [i64; N_EL],
    /// The mass-weighted mean D of what left, by element.
    pub d_eff: [f64; N_EL],
    /// The liquid's mass after over before (the Rayleigh `F` of the step), and the mass
    /// of the fluid that left, g.
    pub mass_ratio: f64,
    pub fluid_g: f64,
    /// The fluid's Cl, mol/kg, if it had any.
    pub fluid_cl_mol_kg: Option<f64>,
}

impl MeltStep {
    /// The liquid's concentration of `el` after the step, ppm by weight of its oxides and water.
    pub fn melt_ppm(&self, el: El) -> f64 {
        trace::ppm(el, self.trace.melt_mol[el as usize], self.liquid_mass_g)
    }

    /// The same as wt% of the whole melt, F, B and Li included (the sources' convention for a flux: wt% F of the melt).
    pub fn melt_wt(&self, el: El) -> f64 {
        trace::ppm(el, self.trace.melt_mol[el as usize], self.melt_total_g) * 1.0e-4
    }

    /// Formula units of `gem` the step's gems took.
    pub fn gem_mol(&self, gem: gems::Gem) -> i64 {
        self.gems.iter().filter(|c| c.gem == gem).map(|c| c.mol).sum()
    }
}

impl MeltStep {
    /// The liquid's anhydrous oxides, wt%, in `FIT_OXIDES`' order except that
    /// FeO is all iron as FeO and MnO is not in the melt model (0): SiO2, TiO2,
    /// Al2O3, FeO(total), MgO, CaO, Na2O, K2O, renormalised without the water.
    pub fn liquid_anhydrous(&self) -> [f64; 8] {
        let w = &self.liquid_wt;
        let fe = w[4] + w[3] * 2.0 * Ox::FeO.molar_mass() / Ox::Fe2O3.molar_mass();
        let v = [w[0], w[1], w[2], fe, w[5], w[6], w[7], w[8]];
        let t: f64 = v.iter().sum();
        if t > 0.0 { v.map(|x| x / t * 100.0) } else { [0.0; 8] }
    }
}

/// What the arc melt became.
#[derive(Clone, Debug, PartialEq)]
pub struct Differentiation {
    /// What went in: the parcel's melt, the oxygen of its ferric iron, its
    /// dissolved CO2 and S. `input = crust + cumulates_foundered + gases`, element
    /// by element, in whole moles.
    pub input: Glass,
    /// What stays: the residual liquid (frozen) and the cumulates that were kept.
    pub crust: Glass,
    /// The residual liquid alone (frozen, its volatiles out if
    /// `freeze_residual`), and the crystals that were lighter than the mantle.
    pub liquid: Glass,
    pub cumulates_kept: Glass,
    /// What founded.
    pub cumulates_foundered: Glass,
    /// Everything that left as gas, and the part of it that left on the path (the
    /// rest left as the residual liquid froze).
    pub gases: Gases,
    pub gases_on_path: Gases,
    /// The trace elements the fluids carried out (whole moles; the oxygen of a fluid-borne
    /// element that has an oxide's, none now), on the path and with the freezing
    /// residual's second boiling: a separate account from `gases`, for the ore chapter.
    /// `input = crust + cumulates_foundered + gases + fluid_traces`, element by element.
    pub fluid_traces: [i64; N_EL],
    pub fluid_traces_on_path: [i64; N_EL],
    /// The fluid's Cl at the freezing, mol/kg, if it had any.
    pub fluid_cl_freeze_mol_kg: Option<f64>,
    /// The (element, phase) pairs with no sourced D and the D's used outside their
    /// experiments' range (`trace::TraceNotes`).
    pub trace_notes: trace::TraceNotes,
    pub steps: Vec<MeltStep>,
    /// The liquidus of the input melt at the path's first pressure, C.
    pub liquidus_c: f64,
    pub stop: StopReason,
    /// Mass shares of the input melt (its mass with the CO2 and S it carried):
    /// foundered, kept cumulates, residual liquid, gas.
    pub foundered_fraction: f64,
    pub kept_fraction: f64,
    pub liquid_fraction: f64,
    pub gas_fraction: f64,
    /// All crystals (foundered + kept) as a share of the input melt's mass.
    pub crystallised_fraction: f64,
    /// The foundered share if the pile founded as one coherent unit (the longest
    /// bottom-up run of layers whose mean density beats the mantle's).
    pub foundered_unit_fraction: f64,
    /// The foundered layers' mean density and the kept ones' at the Moho's P and
    /// T, re-equilibrated (0 if empty), and the mantle's there, kg/m3.
    pub rho_foundered: f64,
    pub rho_kept: f64,
    pub rho_mantle: f64,
    /// The Moho's pressure (kbar), temperature (C).
    pub moho: (f64, f64),
}

impl Differentiation {
    /// The foundered pile is heavier than the mantle.
    pub fn founders(&self) -> bool {
        self.foundered_fraction > 0.0 && self.rho_foundered > self.rho_mantle
    }

    /// Everything the fluids took out, element by element: the gases and the trace
    /// elements they carried (`input = crust + cumulates_foundered + fluid_elements()`).
    pub fn fluid_elements(&self) -> [i64; N_EL] {
        let mut e = self.gases.elements();
        for k in 0..N_EL {
            e[k] += self.fluid_traces[k];
        }
        e
    }

    /// The last step's liquid, ppm of `el` (0 if there are no steps).
    pub fn residual_ppm(&self, el: El) -> f64 {
        self.steps.last().map_or(0.0, |s| s.melt_ppm(el))
    }

    /// Gas released per kilogram of input melt: (H2O, CO2, S) in grams.
    pub fn gas_g_per_kg(&self) -> (f64, f64, f64) {
        let m = quench::glass_mass_g(&self.input) / 1000.0;
        (self.gases.h2o_mol as f64 * Ox::H2O.molar_mass() / m, self.gases.co2_mol as f64 * Ox::CO2.molar_mass() / m, self.gases.s_mol as f64 * atomic_weight(El::S).unwrap_or(32.06) / m)
    }
}

/// A layer of the cumulate pile: one step's crystals, with its share of Mn, Cr, P.
struct Pile {
    step: usize,
    el: [i64; N_EL],
}

/// What `found_steps` says of one layer.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct LayerFound {
    /// The re-equilibrated layer's density (`rock_eq`), kg/m3, its mass (g) and its
    /// volume (cm3).
    pub rho: f64,
    pub mass_g: f64,
    pub cm3: f64,
    /// Denser than the mantle.
    pub founders: bool,
}

/// The founding of a pile at one Moho (module doc 2).
#[derive(Clone, Debug, PartialEq)]
pub struct Founding {
    /// The mantle's density there, kg/m3.
    pub rho_mantle: f64,
    /// By step (None for a step with no crystals).
    pub layers: Vec<Option<LayerFound>>,
    /// How many of the pile's layers (from the bottom, steps with crystals only)
    /// the coherent-unit rule founders.
    pub unit_layers: usize,
}

impl Founding {
    /// The foundered share of the input melt's mass (layer rule), from the steps'
    /// crystal masses.
    pub fn fraction(&self, steps: &[MeltStep]) -> f64 {
        steps.iter().zip(&self.layers).filter(|(_, l)| l.is_some_and(|l| l.founders)).map(|(s, _)| s.crystal_frac).sum()
    }

    /// The same if the pile founded as one coherent unit (the longest bottom-up run
    /// whose mean density beats the mantle's).
    pub fn unit_fraction(&self, steps: &[MeltStep]) -> f64 {
        steps.iter().zip(&self.layers).filter(|(_, l)| l.is_some()).take(self.unit_layers).map(|(s, _)| s.crystal_frac).sum()
    }

    /// The foundered layers' mean density, kg/m3 (0 if none).
    pub fn rho_foundered(&self) -> f64 {
        let (m, v) = self.layers.iter().flatten().filter(|l| l.founders).fold((0.0, 0.0), |a, l| (a.0 + l.mass_g, a.1 + l.cm3));
        if v > 0.0 { m / v * 1.0e3 } else { 0.0 }
    }
}

/// A layer's oxygen over its plain oxides is at most half a mole per Fe (all the iron ferric: `thermo::redox_reconcile`), and a layer that took
/// all the melt's ferric iron (the last crystals of a melt whose Fe2+ the earlier ones used up) can hold the whole-mole elements of its solutions
/// (each rounded to a mole) a few moles over that ceiling, more than the few `redox_reconcile` allows for its own rounding, and then no
/// assemblage "exists" (`Infeasible`). Up to `1e-3` of the layer's Fe in moles over the ceiling is rounding (the solutions' amounts are millions
/// of moles); that much oxygen is taken off the layer's O (judgment: the one general repair, for a bulk the engine's own crystals made; a bigger
/// excess is left as it is and is chemistry).
fn trim_ferric_rounding(el: &[i64; N_EL]) -> [i64; N_EL] {
    let mut out = *el;
    let d_h: i128 = 2 * el[El::O as usize] as i128 - ELS.iter().map(|&e| gems::oxide_o_halves(e) as i128 * el[e as usize] as i128).sum::<i128>();
    let fe = el[El::Fe as usize] as i128;
    if d_h > fe {
        let k = (d_h - fe + 1) / 2;
        if k <= 1 + fe / 1000 {
            out[El::O as usize] -= k as i64;
        }
    }
    out
}

/// The founding of the layers of `steps` at `p_kbar` and `t_c`: the mantle of `source`
/// (the parcel's own, by `rock_eq`) and every layer re-equilibrated there (`rock_eq`
/// of its crystals' elements); a layer denser than the mantle founders. The
/// coherent-unit rule is evaluated beside it. Separable from the path so that the
/// Moho can be varied (the tests do: Jagoutz & Kelemen's 1.0-1.2 GPa).
pub fn found_steps(steps: &[MeltStep], source: &Glass, p_kbar: f64, t_c: f64, eq: &EqOpts) -> Result<Founding, CrustError> {
    let rho_mantle = rock_eq(&handled_part(source), p_kbar, t_c, eq)?.1;
    let mut layers = Vec::with_capacity(steps.len());
    let (mut unit_layers, mut n, mut m_tot, mut v_tot) = (0usize, 0usize, 0.0, 0.0);
    for st in steps {
        if st.crystal_el.iter().all(|&x| x == 0) {
            layers.push(None);
            continue;
        }
        let (_, rho, g, v) = rock_eq(&trim_ferric_rounding(&st.crystal_el), p_kbar, t_c, eq)?;
        layers.push(Some(LayerFound { rho, mass_g: g, cm3: v, founders: rho > rho_mantle }));
        n += 1;
        m_tot += g;
        v_tot += v;
        if m_tot / v_tot * 1.0e3 > rho_mantle {
            unit_layers = n;
        }
    }
    Ok(Founding { rho_mantle, layers, unit_layers })
}

fn has_solid(eq: &Equilibrium) -> bool {
    !eq.phases.is_empty() || !eq.solutions.is_empty()
}

/// The pressure of the path at `t_c`.
fn path_p(path: &MeltPath, t_liq: f64, t_c: f64) -> f64 {
    let span = t_liq - path.t_floor_c;
    if span <= 0.0 {
        return path.p_start();
    }
    let x = ((t_liq - t_c) / span).clamp(0.0, 1.0);
    path.p_start() + (path.p_end_kbar - path.p_start()) * x
}

/// The element moles a step's crystals hold (pure minerals and the solutions'
/// whole-mole elements).
fn crystal_elements(eq: &Equilibrium) -> [i64; N_EL] {
    let mut c = [0i64; N_EL];
    for &(p, n) in &eq.phases {
        for &(e, k) in formula(p) {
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

/// Mass of an element vector, g.
fn el_mass_g(el: &[i64; N_EL]) -> f64 {
    quench::glass_mass_g(&Glass { el: *el, fe3: 0 })
}

/// The arc melt of `parcel` taken down `path`: the crystals leave step by step,
/// the dense pile founders, the gases go. See the module doc for the method and
/// its judgments.
pub fn differentiate_melt(parcel: &ArcParcel, path: &MeltPath) -> Result<Differentiation, CrustError> {
    let melt = parcel.melt;
    if melt.is_empty() {
        return Err(CrustError::NoMelt);
    }
    // THE BOOK. The melt, the oxygen its ferric iron has over FeO, the CO2 and
    // S it carries (the carbon and sulphur it already has are part of them).
    let fe = melt.el[El::Fe as usize];
    let fe3_target = libm::round(path.fe3_over_fe * fe as f64) as i64;
    let extra_o = ((fe3_target - melt.fe3).max(0) + 1) / 2;
    let mass_melt = quench::glass_mass_g(&melt);
    let add_co2 = libm::round(path.volatiles.co2_ppm * 1.0e-6 * mass_melt / Ox::CO2.molar_mass()) as i64;
    let add_s = libm::round(path.volatiles.s_ppm * 1.0e-6 * mass_melt / atomic_weight(El::S).unwrap_or(32.06)) as i64;
    let mut input = melt;
    input.fe3 = fe3_target.clamp(melt.fe3, fe.max(melt.fe3));
    input.el[El::O as usize] += extra_o + 2 * add_co2;
    input.el[El::C as usize] += add_co2;
    input.el[El::S as usize] += add_s;
    let mass_in = quench::glass_mass_g(&input);

    // THE LEDGERS. `liq`: the handled elements of the liquid (less C, in `co2`).
    // `u`: Mn, Cr, P ... that follow the crystals, and the oxygen held with them.
    let mut co2 = input.el[El::C as usize];
    let mut sulphur = input.el[El::S as usize];
    let mut liq = [0i64; N_EL];
    let mut u = [0i64; N_EL];
    for e in ELS.iter().copied() {
        let k = e as usize;
        if follows_crystals(e) {
            u[k] = input.el[k];
        } else if e != El::C && e != El::S {
            liq[k] = input.el[k];
        }
    }
    let o_of = |u: &[i64; N_EL]| -> i64 { libm::round(ELS.iter().filter(|&&e| follows_crystals(e)).map(|&e| oxide_o_per_cation(e) * u[e as usize] as f64).sum::<f64>()) as i64 };
    let mut u_o = o_of(&u);
    liq[El::O as usize] -= u_o + 2 * co2;
    let mass_liq0 = el_mass_g(&liq);

    let (p_moho, t_moho) = (path.planet.moho_p_kbar(), path.founder_t_c + KELVIN);
    // THE LIQUIDUS: from the top of the search down by 25 C to the first
    // crystals, then five halvings (about 1 C); for a melt with none, the second
    // pass (below).
    let p0 = path.p_start();
    // The liquid's calls carry its own fluxes (module doc 6): the F, B and Li of the trace ledger `u` (whole moles).
    let eq_of = |u: &[i64; N_EL]| -> EqOpts {
        if path.fluxes {
            EqOpts { fluxes: Fluxes { f: u[El::F as usize], b: u[El::B as usize], li: u[El::Li as usize] }, ..path.eq.clone() }
        } else {
            path.eq.clone()
        }
    };
    let eq0 = eq_of(&u);
    let probe = |t_c: f64| -> Result<bool, CrustError> { Ok(has_solid(&equilibrate(&liq, p0, t_c, &eq0)?)) };
    // The same call, the crystals counted only when they weigh more than `MeltPath::liquidus_dust` of the liquid (the second pass, below).
    let dust_g = path.liquidus_dust * mass_liq0;
    let probe_real = |t_c: f64| -> Result<bool, CrustError> {
        let eq = equilibrate(&liq, p0, t_c, &eq0)?;
        Ok(has_solid(&eq) && el_mass_g(&crystal_elements(&eq)) > dust_g)
    };
    // The bracket (liquid-only `hot`, crystals `cold`) of the liquidus on the 25 C grid from `t_top_c`. With no crystals at the top, down to the
    // first that has them (to `t_floor_c`). With crystals at the top, up to the first state without them (to `t_max_c`) if `extend`, else none.
    let bracket = |solid: &dyn Fn(f64) -> Result<bool, CrustError>, extend: bool| -> Result<Option<(f64, f64)>, CrustError> {
        let (mut hot, mut cold) = (path.t_top_c, path.t_top_c);
        if solid(path.t_top_c)? {
            if !extend {
                return Ok(None);
            }
            while cold < path.t_max_c {
                hot = (cold + 25.0).min(path.t_max_c);
                if !solid(hot)? {
                    return Ok(Some((hot, cold)));
                }
                cold = hot;
            }
            return Ok(None);
        }
        while cold > path.t_floor_c {
            hot = cold;
            cold -= 25.0;
            if solid(cold)? {
                return Ok(Some((hot, cold)));
            }
        }
        Ok(None)
    };
    // The first pass is the search as it always was (any crystal counts, the window ends at `t_top_c`): every melt it finds a liquidus for gets
    // the same one as before. Only a melt it finds none for gets the second: crystals count when they weigh more than the dust, and the search
    // may walk up to `t_max_c`.
    let (mut hot, mut cold, real) = match bracket(&probe, false)? {
        Some((h, c)) => (h, c, false),
        None if path.liquidus_dust > 0.0 => match bracket(&probe_real, true)? {
            Some((h, c)) => (h, c, true),
            None => return Err(CrustError::NoLiquidus),
        },
        None => return Err(CrustError::NoLiquidus),
    };
    for _ in 0..5 {
        let mid = 0.5 * (hot + cold);
        let solid = if real { probe_real(mid)? } else { probe(mid)? };
        if solid { cold = mid } else { hot = mid }
    }
    let t_liq = hot;

    // THE STEPS.
    let mut steps: Vec<MeltStep> = Vec::new();
    let mut piles: Vec<Pile> = Vec::new();
    let mut on_path = Gases::default();
    let mut fluid_on_path = [0i64; N_EL];
    let mut trace_notes = trace::TraceNotes::default();
    let mut gem_o = gems::OxygenCarry::default();
    let mut gem_only = [0i64; N_EL];
    let mut stop = StopReason::MaxSteps;
    for k in 1..=path.max_steps {
        let t_c = t_liq - k as f64 * path.dt_c;
        if t_c < path.t_floor_c {
            stop = StopReason::Floor;
            break;
        }
        let p = path_p(path, t_liq, t_c);
        let t_k = t_c + KELVIN;
        let fluxes_in = eq_of(&u).fluxes;
        let eq = match equilibrate(&liq, p, t_c, &EqOpts { fluxes: fluxes_in, ..path.eq.clone() }) {
            Ok(e) => e,
            Err(ThermoError::Infeasible) if !fluxes_in.is_none() && !steps.is_empty() => {
                stop = StopReason::FluxLimit;
                break;
            }
            Err(e) => return Err(e.into()),
        };
        let cry = crystal_elements(&eq);
        let fl = {
            let mut f = [0i64; N_EL];
            f[El::H as usize] = 2 * eq.fluid_h2o;
            f[El::O as usize] = eq.fluid_h2o + 2 * eq.fluid_co2;
            f[El::C as usize] = eq.fluid_co2;
            f
        };
        // The liquid after: the bulk less crystals and fluids, in whole moles
        // (equilibrate's own identity: its liquid plus its rounding).
        let mut next = [0i64; N_EL];
        for e in 0..N_EL {
            next[e] = liq[e] - cry[e] - fl[e];
            let have = eq.liquid.as_ref().map_or(0, |l| l.elements[e]) + eq.rounding[e];
            if next[e] != have || next[e] < 0 {
                return Err(CrustError::Closure(ELS[e]));
            }
        }
        let m_cry = el_mass_g(&cry);
        let m_next = el_mass_g(&next);
        let m_before = el_mass_g(&liq);
        // The gases of the step.
        let mut out = Gases { h2o_mol: eq.fluid_h2o, co2_mol: eq.fluid_co2, s_mol: 0 };
        let (mut co2_ppm, mut cap_ppm) = (0.0, 0.0);
        let liquid_mass = eq.liquid.as_ref().map_or(0.0, |l| l.mass_g);
        match &eq.liquid {
            Some(l) => {
                // CO2 above what the liquid dissolves leaves (magma.rs; module doc 3).
                cap_ppm = magma::co2_solubility_ppm(p * 1.0e3, t_k, l.oxide_wt[0]);
                let cap_mol = libm::floor(cap_ppm * 1.0e-6 * l.mass_g / Ox::CO2.molar_mass()) as i64;
                let over = (co2 - cap_mol).max(0);
                out.co2_mol += over;
                co2 -= over;
                co2_ppm = co2 as f64 * Ox::CO2.molar_mass() / l.mass_g * 1.0e6;
            }
            None => {
                // No liquid to hold anything: the CO2 and S go, with the step.
                out.co2_mol += co2;
                out.s_mol += sulphur;
                co2 = 0;
                sulphur = 0;
            }
        }
        on_path.add(&out);
        // The crystals' share of Mn, P ... (D = 1, by mass); the trace elements are
        // distributed by their D's below (`trace::partition_step`).
        let x = if m_cry + m_next > 0.0 { m_cry / (m_cry + m_next) } else { 0.0 };
        let mut moved = [0i64; N_EL];
        for e in ELS.iter().copied().filter(|&e| follows_crystals(e) && !(path.traces && trace::is_engine(e))) {
            moved[e as usize] = libm::floor(x * u[e as usize] as f64) as i64;
        }
        // THE TRACE ELEMENTS: among the step's crystals, the melt and the fluid that left.
        let mut trace_fluid = [0i64; N_EL];
        let mut d_eff = [0.0; N_EL];
        let mut fluid_cl = None;
        let fluid_g = Gases { h2o_mol: out.h2o_mol, co2_mol: out.co2_mol, s_mol: 0 }.mass_g();
        if path.traces {
            let crystals = trace::crystals_of(&eq, p, t_k);
            let sio2 = eq.liquid.as_ref().map_or(0.0, |l| 100.0 * l.oxide_wt[0] / (100.0 - l.oxide_wt[9]).max(1e-9));
            let step = trace::partition_step(&trace::StepIn { n: &u, m_before_g: m_before, m_after_g: m_next, crystals: &crystals, fluid_g, p_gpa: p * 0.1, t_c, melt_sio2_wt: sio2 });
            for e in trace::ENGINE_ELS {
                moved[e as usize] = step.to_crystals[e as usize];
                trace_fluid[e as usize] = step.to_fluid[e as usize];
            }
            d_eff = step.d_eff;
            fluid_cl = step.fluid_cl_mol_kg;
            trace_notes.absorb(step.notes);
            // Li by a source's D's where `trace.rs` has none (quartz, the feldspars, the micas): Rayleigh over the step's crystals, as
            // `partition_step` does for the others; the fluid takes none (no Li fluid/melt D is sourced) and only dilutes.
            if let Some(li_d) = &path.li_d {
                let k = El::Li as usize;
                let lost = crystals.iter().map(|c| c.2).sum::<f64>() + fluid_g;
                if u[k] > 0 && lost > 0.0 {
                    let w: f64 = crystals.iter().filter(|c| c.2 > 0.0).filter_map(|(_, c, m)| (li_d.0)(c, p * 0.1, t_c).map(|d| m * d)).sum();
                    let d = w / lost;
                    let xm = if m_before > 0.0 { (m_next / m_before).clamp(0.0, 1.0) } else { 1.0 };
                    let keep = if xm <= 0.0 { if d > 0.0 { 0.0 } else { 1.0 } } else { libm::pow(xm, d) };
                    let kept = libm::round(u[k] as f64 * keep.clamp(0.0, 1.0)) as i64;
                    moved[k] = (u[k] - kept).clamp(0, u[k]);
                    trace_fluid[k] = 0;
                    d_eff[k] = d;
                }
            }
        }
        let mut u_after = u;
        let mut u_cry = u;
        for e in 0..N_EL {
            u_cry[e] -= moved[e];
            u_after[e] -= moved[e] + trace_fluid[e];
        }
        let o_mid = o_of(&u_cry);
        let moved_o = u_o - o_mid;
        let o_after = o_of(&u_after);
        // (the oxygen of a fluid-borne oxide element: none of the sourced fluid D's is one)
        trace_fluid[El::O as usize] += o_mid - o_after;
        for e in 0..N_EL {
            fluid_on_path[e] += trace_fluid[e];
        }
        // THE GEMS (module doc 6; `gems` module doc 2b): the step's melt (the liquid after its crystals and fluid left, with the trace ledger after
        // the partition) is tested, and each of beryl, spodumene, tourmaline and topaz that it has saturated crystallises its excess out of both
        // ledgers, so the next step's fluxes have lost it.
        let mut gem_tests: Vec<gems::Saturation> = Vec::new();
        let mut gem_takes: Vec<gems::Crystallised> = Vec::new();
        let mut gem_el = [0i64; N_EL];
        let mut gem_liq_g = 0.0;
        if path.gems && path.traces {
            if let Some(l) = &eq.liquid {
                let mut mass = l.mass_g + gems::flux_g(&u_after);
                let tests = gems::saturation(&gems::GemMelt { oxide_wt: l.oxide_wt, mass_g: mass, mol: &u_after, corundum_mol: eq.moles(Phase::Corundum) }, t_c, p);
                for t in tests.iter().filter(|t| gems::FLUX_GEMS.contains(&t.gem) && t.saturated()) {
                    let want = gems::excess_formula_units(t.gem, u_after[t.gem.key() as usize], mass, t.highest().unwrap_or(f64::INFINITY));
                    if let Some(c) = gems::crystallise_from(t.gem, want, &mut next, &mut u_after, &mut gem_o) {
                        mass -= el_mass_g(&c.elements);
                        gem_liq_g += c.elements.iter().enumerate().filter(|&(e, _)| thermo::handled(ELS[e])).map(|(e, &n)| n as f64 * atomic_weight(ELS[e]).unwrap_or(0.0)).sum::<f64>();
                        for e in 0..N_EL {
                            gem_el[e] += c.elements[e];
                        }
                        gem_takes.push(c);
                    }
                }
                gem_tests = tests;
            }
        }
        // THE F SINKS THAT ARE NOT GEMS (module doc 6b): fluorite, on the melt the gems left, from its own ledgers (the Ca and the oxygen of the liquid's
        // oxides, the F of the trace ledger), at the step's temperature.
        let mut fluorite_test: Option<gems::FluoriteTest> = None;
        let mut sink_takes: Vec<gems::Crystallised> = Vec::new();
        if path.f_sinks && path.traces && eq.liquid.is_some() {
            let melt = gems::FluoriteMelt::from_ledger(&next, &u_after);
            // (only inside the aluminosity the law is fitted on: a basalt's `Al2O3exc` is far beyond it)
            if melt.in_domain() {
                let test = melt.test(t_k);
                if test.log_q >= 0.0 {
                    let want = melt.excess_units(t_k);
                    if let Some(c) = gems::crystallise_from(gems::Gem::Fluorite, want, &mut next, &mut u_after, &mut gem_o) {
                        gem_liq_g += c.elements.iter().enumerate().filter(|&(e, _)| thermo::handled(ELS[e])).map(|(e, &n)| n as f64 * atomic_weight(ELS[e]).unwrap_or(0.0)).sum::<f64>();
                        for e in 0..N_EL {
                            gem_el[e] += c.elements[e];
                        }
                        sink_takes.push(c);
                    }
                }
                fluorite_test = Some(test);
            }
        }
        // The step's cumulate, with its share of them.
        let mut layer_el = cry;
        for e in 0..N_EL {
            layer_el[e] += moved[e];
        }
        layer_el[El::O as usize] += moved_o;
        // The crystals' density as crystallised, at the Moho's P and T and at
        // Muntener & Ulmer's (800 C, this step's P); the founding (the layer
        // re-equilibrated at the Moho) comes after the path (`found_steps`).
        let (rho_moho, rho_mu06, names) = if has_solid(&eq) {
            let (g, v) = crystals_mass_volume(&eq, p_moho, t_moho).ok_or(ThermoError::Infeasible)?;
            let (g8, v8) = crystals_mass_volume(&eq, p, MU06_T_C + KELVIN).ok_or(ThermoError::Infeasible)?;
            let mut names: Vec<(String, f64)> = eq.phases.iter().map(|&(ph, n)| (format!("{ph:?}"), n as f64 * molar_mass(ph))).collect();
            names.extend(eq.solutions.iter().map(|s| (s.short.to_string(), s.mass_g)));
            names.sort_by(|a, b| b.1.partial_cmp(&a.1).unwrap_or(std::cmp::Ordering::Equal).then(a.0.cmp(&b.0)));
            let tot: f64 = names.iter().map(|n| n.1).sum();
            let names: Vec<(String, f64)> = names.into_iter().map(|(n, m)| (n, m / tot * 100.0)).collect();
            (g / v * 1.0e3, g8 / v8 * 1.0e3, names)
        } else {
            (0.0, 0.0, Vec::new())
        };
        if has_solid(&eq) {
            for e in 0..N_EL {
                layer_el[e] += gem_el[e];
            }
            piles.push(Pile { step: steps.len(), el: layer_el });
        } else if layer_el.iter().any(|&n| n != 0) {
            // (no crystals but some unhandled share: cannot happen: x = 0)
            return Err(CrustError::Closure(El::O));
        } else {
            // gems alone: no cumulate layer to carry them (no density to found by): they stay as kept crust
            for e in 0..N_EL {
                gem_only[e] += gem_el[e];
            }
        }
        let quartz = eq.has(Phase::Quartz);
        liq = next;
        u = u_after;
        u_o = o_after;
        // (the liquid after the step's gems: its mass, and with its fluxes)
        let liquid_mass = (liquid_mass - gem_liq_g).max(0.0);
        steps.push(MeltStep {
            t_c,
            p_kbar: p,
            f_liquid: liquid_mass / mass_liq0,
            liquid_wt: eq.liquid.as_ref().map_or([0.0; 10], |l| l.oxide_wt),
            crystals: names,
            crystal_frac: m_cry / mass_in,
            crystal_el: cry,
            rho_moho,
            rho_equil: 0.0,
            rho_mu06,
            founders: false,
            h2o_out_mol: out.h2o_mol,
            co2_out_mol: out.co2_mol,
            co2_ppm,
            co2_capacity_ppm: cap_ppm,
            quartz,
            liquid_mass_g: liquid_mass,
            trace: TraceStep {
                melt_mol: {
                    let mut m = [0i64; N_EL];
                    for e in trace::ENGINE_ELS {
                        m[e as usize] = u_after[e as usize];
                    }
                    m
                },
                to_crystals: {
                    let mut m = [0i64; N_EL];
                    for e in trace::ENGINE_ELS {
                        m[e as usize] = moved[e as usize];
                    }
                    m
                },
                to_fluid: trace_fluid,
                d_eff,
                mass_ratio: if m_before > 0.0 { m_next / m_before } else { 1.0 },
                fluid_g,
                fluid_cl_mol_kg: fluid_cl,
            },
            fluxes: fluxes_in,
            melt_total_g: liquid_mass + gems::flux_g(&u),
            gem_tests,
            gems: gem_takes,
            fluorite: fluorite_test,
            sinks: sink_takes,
        });
        // Liquid that did not hold its elements (a liquid-free bulk): the end.
        if eq.liquid.is_none() {
            stop = StopReason::Solidified;
            break;
        }
        if path.stop_at_quartz && quartz {
            stop = StopReason::GraniteMinimum;
            break;
        }
        if liquid_mass / mass_liq0 <= path.f_stop {
            stop = StopReason::MeltFraction;
            break;
        }
    }

    // THE FOUNDERING (module doc 2) at the Moho of the path's planet.
    let fd = found_steps(&steps, &parcel.source, p_moho, path.founder_t_c, &path.eq)?;
    let rho_mantle = fd.rho_mantle;
    for (st, f) in steps.iter_mut().zip(&fd.layers) {
        if let Some(l) = f {
            st.rho_equil = l.rho;
            st.founders = l.founders;
        }
    }
    let mut foundered = [0i64; N_EL];
    let mut kept = [0i64; N_EL];
    let mut unit = [0i64; N_EL];
    let (mut fm, mut fv, mut km, mut kv) = (0.0, 0.0, 0.0, 0.0);
    for (i, l) in piles.iter().enumerate() {
        let f = fd.layers[l.step].expect("a pile layer has crystals");
        let (tgt, m, v) = if f.founders { (&mut foundered, &mut fm, &mut fv) } else { (&mut kept, &mut km, &mut kv) };
        for e in 0..N_EL {
            tgt[e] += l.el[e];
        }
        *m += f.mass_g;
        *v += f.cm3;
        if i < fd.unit_layers {
            for e in 0..N_EL {
                unit[e] += l.el[e];
            }
        }
    }

    // THE FREEZING: the residual liquid solidifies in place; its water, CO2 and S leave.
    let mut gases = on_path;
    let mut fluid_traces = fluid_on_path;
    let mut fluid_cl_freeze = None;
    if path.freeze_residual && path.traces {
        // Second boiling: the melt and its fluid equilibrate once (batch), the rest of the
        // traces freeze with the rock (`trace::freeze_split`).
        let f = Gases { h2o_mol: liq[El::H as usize] / 2, co2_mol: co2, s_mol: sulphur };
        let melt_g = el_mass_g(&liq) + co2 as f64 * Ox::CO2.molar_mass() + sulphur as f64 * atomic_weight(El::S).unwrap_or(32.06);
        let (p_gpa, t_c, sio2) = steps.last().map_or((p0 * 0.1, t_liq, 0.0), |s| (s.p_kbar * 0.1, s.t_c, 100.0 * s.liquid_wt[0] / (100.0 - s.liquid_wt[9]).max(1e-9)));
        let (to_f, cl_m, notes) = trace::freeze_split(&u, melt_g, f.mass_g(), p_gpa, t_c, sio2);
        for e in 0..N_EL {
            u[e] -= to_f[e];
            fluid_traces[e] += to_f[e];
        }
        let o_new = o_of(&u);
        fluid_traces[El::O as usize] += u_o - o_new;
        u_o = o_new;
        fluid_cl_freeze = cl_m;
        trace_notes.absorb(notes);
    }
    let mut liquid = [0i64; N_EL];
    for e in 0..N_EL {
        liquid[e] = liq[e] + u[e];
    }
    liquid[El::O as usize] += u_o;
    if path.freeze_residual {
        let h2o = liq[El::H as usize] / 2;
        let f = Gases { h2o_mol: h2o, co2_mol: co2, s_mol: sulphur };
        liquid[El::H as usize] -= 2 * h2o;
        liquid[El::O as usize] -= h2o;
        gases.add(&f);
    } else {
        liquid[El::C as usize] += co2;
        liquid[El::O as usize] += 2 * co2;
        liquid[El::S as usize] += sulphur;
    }
    for e in 0..N_EL {
        kept[e] += gem_only[e];
    }
    let mut crust = liquid;
    for e in 0..N_EL {
        crust[e] += kept[e];
    }
    let g = |el: [i64; N_EL]| Glass { el, fe3: 0 };
    let out = Differentiation {
        input,
        crust: g(crust),
        liquid: g(liquid),
        cumulates_kept: g(kept),
        cumulates_foundered: g(foundered),
        gases,
        gases_on_path: on_path,
        fluid_traces,
        fluid_traces_on_path: fluid_on_path,
        fluid_cl_freeze_mol_kg: fluid_cl_freeze,
        trace_notes,
        steps,
        liquidus_c: t_liq,
        stop,
        foundered_fraction: el_mass_g(&foundered) / mass_in,
        kept_fraction: el_mass_g(&kept) / mass_in,
        liquid_fraction: el_mass_g(&liquid) / mass_in,
        gas_fraction: gases.mass_g() / mass_in,
        crystallised_fraction: (el_mass_g(&foundered) + el_mass_g(&kept)) / mass_in,
        foundered_unit_fraction: el_mass_g(&unit) / mass_in,
        rho_foundered: if fv > 0.0 { fm / fv * 1.0e3 } else { 0.0 },
        rho_kept: if kv > 0.0 { km / kv * 1.0e3 } else { 0.0 },
        rho_mantle,
        moho: (p_moho, path.founder_t_c),
    };
    // The books close, element by element.
    for e in 0..N_EL {
        let sum = out.crust.el[e] + out.cumulates_foundered.el[e] + out.gases.elements()[e] + out.fluid_traces[e];
        if sum != out.input.el[e] || out.crust.el[e] < 0 || out.cumulates_foundered.el[e] < 0 {
            return Err(CrustError::Closure(ELS[e]));
        }
    }
    Ok(out)
}

// ---------------------------------------------------------------------------
// The layers
// ---------------------------------------------------------------------------

/// Conductivity of a layer none of whose phases has a sourced one, W/m/K.
/// judgment: 2.8, the order of Rudnick & Gao's crust; it is used only where
/// `heat::conductivity` has nothing (and the tests say it is not used).
pub const K_FALLBACK_W_M_K: f64 = 2.8;

/// One layer of the column.
#[derive(Clone, Debug, PartialEq)]
pub struct Row {
    pub name: &'static str,
    pub top_km: f64,
    pub bottom_km: f64,
    /// Pressure (kbar) and temperature (C) at the layer's middle.
    pub p_kbar: f64,
    pub t_c: f64,
    /// The layer's solid density at its middle, kg/m3.
    pub rho: f64,
    /// The layer's conductivity, W/m/K, and the heat production used, uW/m3.
    pub k_w_m_k: f64,
    pub a_uw_m3: f64,
    /// Whether `k_w_m_k` is the fallback.
    pub k_fallback: bool,
    /// The assemblage (mass %), largest first.
    pub phases: Vec<(Phase, f64)>,
}

/// The crust as a column.
#[derive(Clone, Debug, PartialEq)]
pub struct Column {
    pub rows: Vec<Row>,
    /// Mean density of the column (thickness-weighted), kg/m3.
    pub rho_mean: f64,
    /// Pressure (kbar) and temperature (C) at the Moho.
    pub moho_p_kbar: f64,
    pub moho_t_c: f64,
    pub moho_km: f64,
}

/// The column of `crust` (a `Split::crust`): upper, middle and lower layers
/// of Rudnick & Gao's thickness ratios over `set.moho_km`, each the whole
/// crust's bulk at its own P and T. Iterated (pressure from the densities,
/// the geotherm from the layers' conductivity and Rudnick & Gao's heat
/// production, the densities from the assemblages at that P and T) until the
/// densities move less than 0.1 kg/m3 or 8 passes.
pub fn column(crust: &Glass, set: &Settings) -> Result<Column, ThermoError> {
    let mut crust = *crust;
    if !set.keep_water {
        // The water out: its H and the O that goes with it.
        let h = crust.el[El::H as usize];
        crust.el[El::O as usize] -= h / 2;
        crust.el[El::H as usize] = 0;
    }
    let crust = &crust;
    let total: f64 = RG_THICKNESS_KM.iter().sum();
    let h_km: Vec<f64> = RG_THICKNESS_KM.iter().map(|t| t / total * set.moho_km).collect();
    let names = ["upper", "middle", "lower"];
    let mut rho = vec![CM_DENSITY; 3];
    let mut k = vec![K_FALLBACK_W_M_K; 3];
    let mut rows: Vec<Row> = Vec::new();
    let mut moho = (set.moho_p_kbar(), set.moho_t_c);
    for _ in 0..8 {
        // The geotherm of the conductivities so far.
        let slabs: Vec<heat::Slab> = (0..3)
            .map(|i| heat::Slab { thickness_m: h_km[i] * 1.0e3, k_w_m_k: k[i], a_w_m3: RG_HEAT_UW_M3[i] * 1.0e-6 })
            .collect();
        let g = heat::solve_slabs(&slabs, heat::Boundary::SurfaceFlux(set.q_surface_w_m2), T_SURFACE_C + KELVIN)
            .ok_or(ThermoError::Conditions)?;
        let mut next: Vec<Row> = Vec::new();
        let (mut z0, mut p_top) = (0.0, 0.0);
        let mut moved = 0.0f64;
        for i in 0..3 {
            let p_mid = p_top + rho[i] * set.gravity_m_s2 * 0.5 * h_km[i] * 1.0e3 / 1.0e8;
            let t_mid = g.temperature_k((z0 + 0.5 * h_km[i]) * 1.0e3);
            let mut l = Layer::new(Origin::Intruded, 0);
            l.glass = Some(*crust);
            let m = thermo::metamorphose(&mut l, p_mid, t_mid)?;
            let r = density_pt(&m.phases, p_mid, t_mid).ok_or(ThermoError::Infeasible)?;
            let (kk, fb) = match heat::conductivity(&l, t_mid) {
                Some(c) => (c.k_w_m_k, false),
                None => (K_FALLBACK_W_M_K, true),
            };
            let mass: f64 = m.phases.iter().map(|&(p, n)| n as f64 * molar_mass(p)).sum();
            let mut ph: Vec<(Phase, f64)> = m.phases.iter().map(|&(p, n)| (p, n as f64 * molar_mass(p) / mass * 100.0)).collect();
            ph.sort_by(|a, b| b.1.partial_cmp(&a.1).unwrap_or(std::cmp::Ordering::Equal).then(a.0.cmp(&b.0)));
            moved = moved.max((r - rho[i]).abs());
            next.push(Row {
                name: names[i],
                top_km: z0,
                bottom_km: z0 + h_km[i],
                p_kbar: p_mid,
                t_c: t_mid - KELVIN,
                rho: r,
                k_w_m_k: kk,
                a_uw_m3: RG_HEAT_UW_M3[i],
                k_fallback: fb,
                phases: ph,
            });
            p_top += rho[i] * set.gravity_m_s2 * h_km[i] * 1.0e3 / 1.0e8;
            z0 += h_km[i];
            rho[i] = r;
            k[i] = kk;
        }
        moho = (p_top, g.temperature_k(set.moho_km * 1.0e3) - KELVIN);
        rows = next;
        if moved < 0.1 {
            break;
        }
    }
    let rho_mean = rows.iter().map(|r| r.rho * (r.bottom_km - r.top_km)).sum::<f64>() / set.moho_km;
    Ok(Column { rows, rho_mean, moho_p_kbar: moho.0, moho_t_c: moho.1, moho_km: set.moho_km })
}

// ---------------------------------------------------------------------------
// Freeboard
// ---------------------------------------------------------------------------

/// A column's standing height.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Freeboard {
    /// Airy: `h (1 - rho_c / rho_m)`, km above the mantle level the crust
    /// displaces.
    pub airy_km: f64,
    /// The same for the Earth's reference column (`CM_THICKNESS_KM` of
    /// `CM_DENSITY`), km.
    pub earth_airy_km: f64,
    /// Height above sea level, km: ETOPO1's mean land height plus the
    /// difference of the two Airy heights (module doc, 4).
    pub height_km: f64,
}

/// The freeboard of a column of `h_km` of crust of density `rho_c` over a
/// mantle of `rho_m` (kg/m3).
pub fn freeboard(h_km: f64, rho_c: f64, rho_m: f64) -> Freeboard {
    let airy_km = h_km * (1.0 - rho_c / rho_m);
    let earth_airy_km = CM_THICKNESS_KM * (1.0 - CM_DENSITY / rho_m);
    Freeboard { airy_km, earth_airy_km, height_km: ETOPO1_LAND_KM + airy_km - earth_airy_km }
}
#[cfg(test)]
#[path = "../../../tests/world/chem/crust__tests.rs"]
mod tests;
