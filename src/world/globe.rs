//! The whole world: its crust on the sphere, carried by plates through the realm's
//! history, opened at ridges, taken down at trenches, piled where continents meet,
//! worn down where it stands high, and drowned to the level its own water reaches.
//!
//! The realm (`super::settings`, 240 x 176 km) is one patch of this; until this module
//! the simulation had no ground beyond that map. This is the planet's ground at the
//! scale of its plates (a cell is about 60-80 km on an Earth-sized world), and the
//! frame the voxel planet (`super::voxel_planet`) stands the realm in. The design and
//! its measured misses are in `docs/WORLD-GLOBE.md`.
//!
//! WHAT IT IS. The crust is a set of PARCELS, each standing for one grid cell's area
//! when it was made: oceanic (made at a ridge, at a time) or continental (a volume of
//! crust, whole cubic metres), each with a sediment volume on it. Each parcel also
//! carries where its crust and sediment came from (the arc-made part of each, whole
//! m3), so its composition follows its history (`Globe::column_at`, `Chem`). Each plate
//! turns rigidly about its Euler pole, so a parcel moves exactly and never blurs. After
//! each step:
//!  * WHERE PLATES MEET, a parcel that lies inside another plate's parcels (two or more
//!    of them within its own spacing; at a plate edge that does not close there are
//!    fewer than two) goes under that plate if that plate overrides it: continental
//!    crust overrides oceanic, between two sea floors the plate whose floor along their
//!    whole boundary is the younger (older floor is the denser; it is the one that sinks;
//!    one side for a whole trench, `contact_ages`), and between two continents the plate
//!    with more continent overrides. A continental parcel is too buoyant to go down: its
//!    crust thickens the overriding continent over an orogen's width (`OROGEN_M`).
//!    Two parcels of ONE plate closer than 0.71 spacing are the
//!    same ground twice (a subduction cut off by a plate redrawing): the one the other
//!    would override goes under or joins it the same way.
//!  * AT A TRENCH (Clift, Vannucchi & Phipps Morgan 2009 Table 1, 31 margins, 40,225 km;
//!    `source notes: globe-v2.md`), per area of plate taken down: its sediment goes
//!    down but for the share the margins' wedges keep (`ACCRETED_SHARE`, laid on the
//!    overriding parcel); the overriding forearc loses `FOREARC_M` of its crust to
//!    subduction erosion; and the arc raises `arc_per_area_m` of crust on the side that
//!    stays (Clift's arc output less the net of the sinks and sources this globe does
//!    not carry, Table 8). Every flux is kept in `Ledger` and printed per km of trench
//!    against Clift's.
//!  * SUBDUCTION STARTS AT OLD PASSIVE MARGINS: where floor older than the world's own
//!    maximum floor age (`Tectonics::tau_m_myr`, the triangle's end in the world's heat
//!    law; Parsons 1982: "consumption is uniformly distributed with age", so no floor
//!    outlives it) touches a continent of its own plate along at least 500 km (Stern's
//!    minimum weak zone, `WEAK_ZONE_KM`), the plate breaks along that margin: the
//!    continent becomes a plate of its own, under which the old floor's pull takes it
//!    (`Globe::initiate`). Old floor deep inside plates still survives (docs, sections 14, 19).
//!  * WHERE PLATES PART, a grid cell farther from every parcel than 0.8 of that
//!    parcel's spacing gets a new oceanic parcel of the plate whose parcel is nearest
//!    (a square lattice of spacing L leaves no point farther than 0.71 L from it, so a
//!    rigid plate never trips this; a parting of about 1.6 L does).
//!  * THE GROUND STANDS by isostasy, in one frame for both crusts: a continental
//!    column of crust h stands (h - 35 km)(rho_m - rho_c)/rho_m above Earth's sea level
//!    when dry (Whitehead & Clift 2009, `continental-crust.md` 4d: "crust now at sea
//!    level averages 35 km thickness", rho_c 2800, rho_m 3300, T&S's textbook values);
//!    the sea floor stands at GDH1's depth for its age (`flex::seafloor_depth_m`, Stein
//!    & Stein 1992) under Earth's sea, unloaded of that water to the same dry frame.
//!    Sediment raises a column by its thickness times (rho_m - rho_s)/rho_m.
//!  * MARGINS (version 6, `docs/WORLD-GLOBE.md` 21-25). Where plates part with continent on both sides of the gap
//!    (a continent breaking up), the first new cell against each side is that continent stretched, not new floor: it
//!    shares the nearest unstretched continental parcel's crust at one thickness, so both carry beta ~2 (T&S 2.6-2.8,
//!    McKenzie 1978; `Parcel::beta`, `stretched_at`), and the stretched lithosphere's heat lifts them by T&S 4.232's
//!    term, which decays as it cools (`rift_uplift_m`). A river's load fills the sea under its coast to the shelf's mean
//!    depth (`SHELF_FILL_M`, half Gross's 140 m break) before it goes farther out over its plate's sea, so the shelf
//!    builds out as far as its supply reaches over the margin's subsidence. Each cell is land, shelf, slope or deep
//!    floor (`Margin`, `Globe::margins_of`, `Column::margin`). The first continents are laid at Christensen & Mooney's
//!    41.1 km (`CM_CRUST_M`) on the area Cogley's volume covers at that thickness; their margins come from rifting.
//!  * THE SEA is the world's own water: its level is solved so the water standing on
//!    every column below it (each flooded column sinking under its water's load,
//!    rho_m/(rho_m - rho_w) of the dry depth) is the world's volume.
//!  * LAND WEARS DOWN at Ahnert's rate (`denudation.md` 3.2, Fig. 3: d = 0.0001535 h
//!    per kyr, h the mean relief; judgment: a cell's relief is its height over its lowest
//!    neighbour, or over the sea where a neighbour is sea) times the long-term share of a
//!    modern river load (`long_term_share`: Clift 2009's Cenozoic 1.77 km3/yr over Milliman's
//!    modern 6.5), first its sediment, then its crust; what is worn off is
//!    laid on the nearest parcel that is under the sea (multi-source breadth-first walk
//!    over the grid). Whole cubic metres move; the continental book (crust + sediment
//!    on every parcel + sediment taken down + forearc crust taken down - arc crust made)
//!    is exact every step.
//!
//! THE PLATES. `PLATES` plates (judgment: 12; Bird 2003 counts 52 including small
//! ones) are the Voronoi cells of seeded points; every `REORG_MYR` (judgment) the
//! plates are drawn again and every parcel joins the plate of its nearest new point,
//! but each continent goes whole to one plate (a redraw never cuts a continent; version 3's
//! redraw rift, `RIFT_SHARE`, was a timer and never broke a supercontinent: `DIAGNOSIS-v3.md`).
//! Every step every plate is one connected piece (`Globe::plates_whole`). Each plate turns as
//! the pull of the floor it sends down at its edges, which grows with that floor's age
//! (`Globe::drive`, Turcotte & Schubert 6-22), and the push of a warm mantle under a continent,
//! against the resistance on its slabs (Forsyth & Uyeda 1975's terminal velocity) and a weaker
//! drag on its base, five and a half times stronger under continent (`CONT_DRAG`); every step the
//! rates are scaled together so the ridges open as fast as the world's heat asks: Labrosse &
//! Jaupart's triangle losing the epoch's oceanic heat through this globe's own oceanic area
//! (`Globe::heat_asks_m2_myr`; on Earth's facts 3.4 km2/yr against Bird's 3.0). The plates'
//! RMS speed is then printed against NNR-MORVEL56's 43.9 mm/yr (Argus, Gordon & DeMets 2011,
//! `tectonic-fluxes.md` 3a); it set the scale in version 1, which made 4.9 km2/yr of floor (a
//! quarter of it lattices meshing at transforms, now `HEAD_ON`). Plates close or open only
//! within `HEAD_ON` of head-on. The ridge's crust is `Tectonics::crust_km` (the world's own mantle
//! melted at its T_P). The oldest floor, its ages and the land's share EMERGE and are printed
//! against the measured triangle, the 180 Myr oldest floor and NOAA's hypsometry, not tuned
//! to them.
//!
//! BREAKUP (version 4). The mantle under each connected continent warms toward Coltice et al.
//! 2007's 100 K at 30 % cover, linear in its cover (Coltice 2009), with a 72 Myr time
//! (`Globe::warm`, `mantle_k`): the warming of a supercontinent's mantle is its own state, not a
//! timer. Where that mantle passes 75 K (Coltice 2009: the geotherm crosses the solidus) the
//! continent rifts near the shortest great circle through the warm mantle's middle that leaves a
//! plate's worth of continent on each side (`Globe::rift`; version 5 runs the cut along weak cells); the warm layer's buoyancy pushes the
//! plates away from it (Turcotte & Schubert 5-170 on a layer 100-267 km deep, in the units of 6-405's
//! ridge push: `dome_myr`). A rift stands only where its halves then part head-on along half its
//! cut. Ocean-ocean polarity is read from the floor along a pair's closing and transform contacts,
//! not its ridges (Stern's B2: old floor goes under younger).
//!
//! COHESION (version 5, `DIAGNOSIS-v4.md`). A plate smaller than Bird 2003's microplates (`MICRO_M2`)
//! turns as its neighbours drag its edges (Schouten et al. 1993, `Globe::edge_driven`), and no plate's
//! fastest parcel passes the fastest measured plate motion (`TERMINAL_MM_YR`, PB2002's Pacific-Tonga);
//! the step follows the fastest parcel. Spreading crust stays on its own plate. After an ocean closed
//! between two plates, a continental front of `WEAK_ZONE_KM` welds the lower continent to the upper
//! plate (collision stops subduction; `Globe::weld`), and its cells lie on a SUTURE (`Parcel::suture`).
//! Floor caught at the front, sea patches under `PIECE_M2` shut in by one plate's continent and sea
//! parcels their own plate's continent surrounds are obducted: the continent closes over them
//! (`Globe::close_basins`, `obduct`). A redraw keeps two touching continents that part on two plates.
//! A rift's cut is a watershed over the continent through the weakest cells (warm mantle, doubled
//! on a suture: Wilson's cycle), near the great circle where nothing is weak.
//!
//! ARCS. An oceanic parcel whose arc crust reaches 15 km counts as continent
//! (judgment). Crust past 70 km spreads its excess onto its lowest neighbour (judgment
//! against Oncken 2012's Altiplano column).
//!
//! SPEED AND THE BAKE. The per-cell and per-parcel passes run on up to 12 threads
//! (`threads`, `GLOBE_THREADS`); every result is the same for any thread count (each
//! item is computed alone and sums are taken in a fixed order). `Globe::of_seed` keeps
//! each run in `target/planet-cache/planet-bake/` keyed by the seed, n, `MODEL_VERSION` and a
//! digest of the world's facts (`Globe::cache_path`); `GLOBE_CACHE=0` turns it off.
//!
//! WHAT IS NOT HERE (said, not hidden): no plumes, hotspot islands or oceanic plateaus;
//! no lower-crust delamination, no passive-margin crust lost in collisions and no
//! dissolved load (Clift's other sinks and sources, netted out of the arc instead; GLOBE LAND v3's `Land` switches,
//! off by default, take the colliding margins down as parcels, let erosion eat the forearc's area, split the trenches
//! into erosive and accretionary, cap the wedge at its taper and stand backarcs on their heat: section 29; GLOBE LAND
//! v4's stand each continental column on its own thermal history, founder hot roots past the eclogite depth, map each
//! parcel over the cells it covers and make arcs continent at a continental arc's crust: section 30; GLOBE LAND v5's
//! lay an arc's crust across its arc and backarc, drive the plates by Forsyth & Uyeda's inverted forces and plane coasts
//! inside the sea's glacial swing into shelves: section 31; GLOBE LAND v6's give each trench a slab that must grow
//! before it pulls and before its arc erupts, stand an arc's root below the Moho's pressure at its own density and read
//! each coast cell as a taper across the continental margin's width: section 32); the
//! start's continental crust is a judgment (Cogley 1984's 7.2e9 km3 per Earth area,
//! `continental-crust.md` 4e, as even caps at Christensen & Mooney's 41.1 km on 0.345 of the surface); no oceanic
//! plateaus, seamounts or pelagic sediment to shallow the deep floor; a stretched margin is one grid cell; the 70 km
//! ceiling stands in for gravitational spreading; no flexure; no climate (erosion does
//! not know rain); the plates' layout and speeds are seeded judgment, not mantle
//! convection. The history is spun up for `SPINUP_MYR` before the realm's epoch 0 so
//! the sea floor's ages are the history's own.

use std::collections::HashMap;
use std::collections::VecDeque;
use std::path::PathBuf;

use super::chem::arc as arc_chem;
use super::chem::flex::{seafloor_depth_m, DepthModel};
use super::chem::oxide::Oxides;
use super::chem::planet::{self, Spec as PlanetSpec, Tectonics};
use super::chem::ridge;
use super::cosmos::{Cosmos, Disc};
use super::geology::EPOCHS;

/// Earth's mean radius, m (the 6371 km `chem/realm.rs` takes for Earth's surface).
pub const EARTH_RADIUS_M: f64 = 6.371e6;
/// Earth's ocean, m3: Eakins & Sharman (NOAA), ETOPO1 "Total" row, 1,335,000,000 km3
/// (`continental-crust.md` 4b). The cosmos's "ours" (`Home::seas` 2700 m) is this water.
pub const EARTH_OCEAN_M3: f64 = 1.335e18;
pub const COSMOS_OUR_SEAS_M: f64 = 2700.0;
/// Isostasy (`continental-crust.md` 4d, Whitehead & Clift 2009 after T&S): crust and
/// mantle densities, the sea water's (Korenaga et al. 2017 eq. 3.1, rho_w 1030), and the
/// continental crust that stands at the sea.
pub const RHO_C: f64 = 2800.0;
pub const RHO_M: f64 = 3300.0;
pub const RHO_W: f64 = 1030.0;
pub const SEA_LEVEL_CRUST_M: f64 = 35_000.0;
/// judgment: sediment on the globe, compacted, 2400 kg/m3 (no source read for a mean).
pub const RHO_S: f64 = 2400.0;
/// GDH1's reference crust: McKenzie, Jackson & Priestley 2005, 7.1 +/- 0.8 km observed
/// (`ridge-crust.md`); judgment: the 7.0 km their T_P 1315 C makes is GDH1's crust.
pub const GDH1_CRUST_M: f64 = 7_000.0;
/// NNR-MORVEL56's RMS speed of the whole lithosphere, mm/yr (Argus et al. 2011).
pub const EARTH_RMS_MM_YR: f64 = 43.9;
/// Ahnert 1970 Fig. 3: denudation per unit relief, per Myr (0.0001535 per kyr).
pub const AHNERT_PER_MYR: f64 = 0.1535;
/// Clift et al. 2009 p. 88-89 (`globe-v2.md`): rivers' sediment to the oceans averaged over the Cenozoic, "ca. 1.77
/// km3/a", against "the modern 6.5 km3/a estimated by Milliman (1997)" ("there are reasons to believe that this is not a
/// representative average rate for long periods of geologic time"). Ahnert's law is a law of modern river loads (Corbel
/// 1959 and others, `denudation.md` 3.2); judgment: over the globe's steps (Myr) the land wears at the long-term share of
/// it, 1.77 / 6.5 = 0.27.
pub const CLIFT_LONG_TERM_KM3_YR: f64 = 1.77;
pub const MILLIMAN_MODERN_KM3_YR: f64 = 6.5;
pub fn long_term_share() -> f64 {
    CLIFT_LONG_TERM_KM3_YR / MILLIMAN_MODERN_KM3_YR
}
/// Cogley 1984: continental crust 7.2e9 km3 over 210.4e6 km2 of 510e6 (41 %).
pub const COGLEY_CONT_M3: f64 = 7.2e18;
pub const COGLEY_CONT_SHARE: f64 = 210.4 / 510.0;
/// The first continents' crust: Christensen & Mooney 1995's weighted mean continental crust, 41.1 km (abstract, USGS
/// record; `continental-crust.md` 1c). Cogley's 41 % at 34.2 km counts the submerged margins (30.6 % of his continental
/// area, `continental-crust.md` 4e); the start lays his volume at the thickness of the continents themselves, on the
/// area that volume covers (0.345 of the surface), and the margins come from rifting (`Globe::part`; version 6).
pub const CM_CRUST_M: f64 = 41_100.0;
/// The shelf break: "located at a remarkably uniform depth of roughly 140 m" (Gross 1972 p. 43, as quoted by Wikipedia's
/// "Continental shelf"; `globe-v6.md` 2). A sea cell no deeper is shelf (`Margin::Shelf`).
pub const SHELF_BREAK_M: f64 = 140.0;
/// judgment: a river's sediment fills the sea under its coast to the shelf's mean depth before it goes farther out
/// (`Globe::wear`): half the break, a shelf sloping evenly from the shore to the break (ETOPO1's 0..-140 m band averages
/// 51 m, its 0..-200 m band 65 m; my sample, `globe-v6.md` 1).
pub const SHELF_FILL_M: f64 = SHELF_BREAK_M / 2.0;
/// The stretched lithosphere's heat (Turcotte & Schubert 2002 eq. 4.232, McKenzie 1978's model; `globe-v6.md` 3a): the
/// lithosphere 150 km thick before stretching, alpha_v 3e-5 /K, T1 - T0 1300 K, kappa 1 mm2/s (T&S's own numbers there).
const LITH_M: f64 = 150.0e3;
const LITH_ALPHA: f64 = 3.0e-5;
const LITH_DT_K: f64 = 1300.0;
const LITH_KAPPA: f64 = 1.0e-6;
/// T&S eq. 4.126: the thickened lithosphere yL = TS_THICKEN sqrt(kappa t), the 90 % isotherm (erf(eta) = 0.9).
const TS_THICKEN: f64 = 2.32;
/// How much a stretched continental column's heat lifts it in the dry frame, m, `age_myr` after it was stretched by
/// `beta`: T&S eq. 4.232's second term with nothing on the column, yL0 alpha_v (T1 - T0) / (1.16 sqrt pi) x (1 -
/// sqrt(1/beta^2 + 2.32^2 kappa t / yL0^2)), 2,845 m x (1 - 1/beta) at rifting and nothing once the lithosphere has
/// thickened back (beta 2: 99 Myr). The crust's own thinning is in the column's Airy height. The coefficient is 2.32
/// SQUARED (eq. 4.126, yL = 2.32 sqrt(kappa t), the 90 % isotherm: erf(eta) = 0.9, 2 eta = 2.326; the printed "2.322" is
/// the exponent run into the number); v13 fixed it from 2.322 (the book's Fig. 4.53 at 50 Myr, beta 2: 8.45 km; the
/// formula 8.50 with 2.32^2, 6.74 with 2.322; `source notes: globeland13.md`).
pub fn rift_uplift_m(beta: f64, age_myr: f64) -> f64 {
    if beta <= 1.0 || !age_myr.is_finite() {
        return 0.0;
    }
    let t = age_myr.max(0.0) * 1.0e6 * planet::YEAR_S;
    let c = LITH_M * LITH_ALPHA * LITH_DT_K / (1.16 * std::f64::consts::PI.sqrt());
    (c * (1.0 - (1.0 / (beta * beta) + TS_THICKEN * TS_THICKEN * LITH_KAPPA * t / (LITH_M * LITH_M)).sqrt())).max(0.0)
}

/// Clift, Vannucchi & Phipps Morgan 2009 (Earth-Sci. Rev. 97:80-104), Table 1, summed over its 31 margins
/// (`source notes: globe-v2.md`; my sums of the printed rows): trench length, km (printed total 40,225); length x
/// convergence, km2/Myr (the plate taken down); length x magmatic productivity, km3/Myr (the arc; 3.78 km3/yr, their
/// 3.8); sediment delivered to the trenches, km3/Myr (row sum; the printed total is 1,768,761, which the rows do not
/// add to); sediment subducted, km3/Myr (printed 1,648,091); forearc crust taken down by subduction erosion, km3/Myr
/// (printed 1,331,600).
pub const CLIFT_TRENCH_KM: f64 = 40_225.0;
pub const CLIFT_DOWN_KM2_MYR: f64 = 2_889_050.0;
pub const CLIFT_ARC_KM3_MYR: f64 = 3_778_700.0;
pub const CLIFT_SED_IN_KM3_MYR: f64 = 1_926_202.0;
pub const CLIFT_SED_DOWN_KM3_MYR: f64 = 1_648_091.0;
pub const CLIFT_FOREARC_KM3_MYR: f64 = 1_331_600.0;
/// Clift 2009 Table 8 (km3/yr): the sinks this globe does not carry (passive margins in collisions 0.43, continental
/// delamination 1.1, weathering 0.4) less the sources it does not carry (oceanic plateaus 1.1, continental LIPs 0.03).
pub const CLIFT_OTHER_NET_KM3_YR: f64 = 0.43 + 1.1 + 0.4 - 1.1 - 0.03;

/// The share of the sediment that reaches a trench that its wedge keeps (accretes): Table 1's rows, 1 - subducted /
/// delivered = 0.144 (Clift's abstract: "Accretion of sediment to active continental margins ... ca. 0.3 km3/a").
pub fn accreted_share() -> f64 {
    1.0 - CLIFT_SED_DOWN_KM3_MYR / CLIFT_SED_IN_KM3_MYR
}
/// Forearc crust taken down by subduction erosion per area of plate taken down, m: Table 1's 1,331,600 km3/Myr over
/// its 2,889,050 km2/Myr = 461 m. judgment: applied at every trench (Clift's total is a mean over erosive and
/// accreting margins alike; Clift & Vannucchi 2004 tie the erosive ones to thin trench sediment, not modelled).
pub fn forearc_m() -> f64 {
    CLIFT_FOREARC_KM3_MYR / CLIFT_DOWN_KM2_MYR * 1000.0
}
/// Arc crust added over a trench per area of plate taken down, m: Table 1's arc (3,778,700 km3/Myr; its productivity
/// column is ~1.41 km x the convergence row by row) less Table 8's net of the other sinks and sources (0.80 km3/yr),
/// over the 2,889,050 km2/Myr taken down: 1031 m. With the two losses above this is Clift's balance: what the arcs
/// make equals what the trenches take.
pub fn arc_per_area_m() -> f64 {
    (CLIFT_ARC_KM3_MYR - CLIFT_OTHER_NET_KM3_YR * 1.0e6) / CLIFT_DOWN_KM2_MYR * 1000.0
}
/// Clift's fluxes per km of trench per Myr (km3/km/Myr): sediment subducted 41.0, forearc eroded 33.1, arc 93.9.
pub fn clift_per_km() -> (f64, f64, f64) {
    (CLIFT_SED_DOWN_KM3_MYR / CLIFT_TRENCH_KM, CLIFT_FOREARC_KM3_MYR / CLIFT_TRENCH_KM, CLIFT_ARC_KM3_MYR / CLIFT_TRENCH_KM)
}
/// judgment: an arc whose own crust is 15 km thick is too buoyant to go down and counts as continent.
pub const ARC_IS_CONTINENT_M: f64 = 15_000.0;
/// judgment: crust thicker than 70 km spreads its excess onto its lowest neighbour (the thickest orogens: Oncken et al.
/// 2012's Altiplano column is 63 km for 4 km of height, `orogeny.md` 2d; 70 km stands 4.8 km there).
pub const THICKEST_M: f64 = 70_000.0;
/// judgment: twelve plates; a new layout every 60 Myr.
pub const PLATES: usize = 12;
pub const REORG_MYR: f64 = 60.0;
/// judgment: spun up 240 Myr before the realm's epoch 0 (Earth's oldest floor is 180).
pub const SPINUP_MYR: f64 = 240.0;
/// The realm's epoch, Myr (`geology::EPOCHS` of 20 Myr).
pub const EPOCH_MYR: f64 = 20.0;
/// judgment: a step moves no parcel more than a quarter of its spacing.
const STEP_SHARE: f64 = 0.25;
/// Two parcels of one plate nearer than this many spacings are the same ground twice: a square lattice of spacing L
/// leaves no point farther than L / sqrt 2 = 0.71 L from it (the same bound `part` uses), so a parcel that near another
/// of its plate lies on ground that plate already covers. A rigid plate's own lattice keeps its parcels a spacing apart
/// (`one_plate_turning_makes_and_takes_nothing`). Version 2 first used half a spacing (judgment): it left 23 % of seed
/// 22's sea floor parcels (n = 64) crowding another of their plate between 0.5 and 0.8 spacing, a third of those pairs
/// over 250 Myr apart in age, which kept old floor alive under young.
const SAME_GROUND: f64 = std::f64::consts::FRAC_1_SQRT_2;
/// judgment: plates close (a trench takes floor) or open (a ridge makes it) only where their relative motion is within
/// 60 degrees of head-on (cos 60 = 0.5); more oblique, they slide past (a transform makes and takes nothing). Without
/// it, two square lattices sliding past at an angle make and take floor as they mesh: a 40,030 km transform at 50
/// mm/yr made 0.42-0.51 km2/yr at n = 32 and 64, a quarter of a ridge's.
const HEAD_ON: f64 = 0.5;
/// Stern, "Subduction Initiation", Encyclopedia of Geology 2nd ed. (`globe-v2.md` 4): "the only way that SI can start is
/// along a lithospheric weakness such as a transform fault or fracture zone ... The minimum length of this weakness is
/// 500-1000 km". The lower end: subduction starts along at least 500 km of old edge.
const WEAK_ZONE_KM: f64 = 500.0;
/// judgment: two parcels are linked (one piece of crust) within 1.5 of the nearer's spacing: a lattice's edge and corner
/// neighbours are 1.0 and 1.41 spacings away.
const LINK: f64 = 1.5;
/// judgment: a plate's worth of ground: `WEAK_ZONE_KM` squared (a piece narrower than Stern's minimum weakness cannot
/// break away along one). Subduction starts at an old margin only if the continent and the floor it leaves are each at
/// least this (`initiate`).
const PIECE_M2: f64 = WEAK_ZONE_KM * 1.0e3 * WEAK_ZONE_KM * 1.0e3;
/// The fastest relative motion measured between two plates, mm/yr: Bird 2003's PB2002 steps file, step 1576, Pacific -
/// Tonga, 263.3 mm/a (`globe-v5.md` 3; the next 59 steps over 150 mm/a are all at Tonga, Manus and the Bismarck
/// plates). A plate's parcels move no faster (`drive`).
pub const TERMINAL_MM_YR: f64 = 263.3;
/// A microplate's largest size: Bird 2003 sec. 5.15 ("a plate of 100-500 km dimensions"), 500 km square
/// (`globe-v5.md` 1; `edge_driven`).
pub const MICRO_M2: f64 = 500.0e3 * 500.0e3;
/// The mantle under a continent warms: Coltice et al. 2007 (Geology 35:391, `globe-v4.md` 1): "the formation of a
/// supercontinent causes the enlargement of flow wavelength and a subcontinental increase in temperature as large as 100
/// °C" for continents "covering a total of 30% of the surface"; Coltice et al. 2009 (Gondwana Res. 15:254, `globe-v4.md`
/// 2): the excess over dispersed continents is "5% ... for small continental cover (10% of the Earth's surface), 10% for
/// intermediate continental cover (20%) and up to 15% for present-day continental cover", linear in the cover. judgment:
/// under a connected continent covering a share s of the surface the mantle tends to 100 K x s / 0.30 (8 continents of
/// 3.75 % against 2 of 15 % then differ by 38 K: Coltice 2007's Fig. 2 has them "within 40 °C"); off continents to 0
/// ("subcontinental warming is compensated by cooling outside the continental domain").
pub const COLTICE_EXCESS_K: f64 = 100.0;
pub const COLTICE_COVER: f64 = 0.30;
/// Coltice et al. 2007: "100 m.y. after continental aggregation ... the temperature has already increased by 75 °C" of
/// the 100: an approach 1 - exp(-t / tau) reaches 0.75 at 100 Myr for tau = 100 / ln 4 = 72 Myr ("does not reach its
/// final value until 300 m.y. after continental assembly": 0.985 at 300).
pub fn warm_tau_myr() -> f64 {
    100.0 / 4.0f64.ln()
}
/// The excess at which the mantle under a continent starts to melt: Coltice et al. 2009: "a 5% temperature increase
/// would equate to a warming of 75 K ... Such warming is significant enough for the geotherm to cross the mantle
/// solidus"; Coltice 2007: such an anomaly "would be sufficient to trigger partial melting of the subcontinental
/// mantle". Melt weakens the lid so the plates' forces can rift it (Gurnis 1988: "the mantle overheats and fragments the
/// continent under tension"; magma-assisted rifting, `globe-v4.md` 3). The continent rifts where its mantle is past this.
pub const MELT_EXCESS_K: f64 = 75.0;
/// The warm mantle's push. T&S eq. 5-170: the horizontal body force on the lithosphere is the gravitational potential
/// of its column, so a mantle layer from depth a to b warmer by dT pushes the plate above it away from it with g rho_m
/// alpha dT (b^2 - a^2) / 2 per length, in the same units as `drive`'s pull (T&S 6-405: g rho_m alpha (T1 - T0) (1 + 2
/// rho_m alpha (T1 - T0) / (pi (rho_m - rho_w))) kappa t of floor of age t; g, rho_m and alpha cancel). a: the lid,
/// Coltice 2007's continental boundary layer (their models' "Outer surface is at 100 km depth"). b - a: judgment, the
/// layer whose warming by Coltice's 100 K lifts a continent by the African superswell's excess over other cratons
/// (Lithgow-Bertelloni & Silver 1998, `globe-v4.md` 4: southern Africa "more than 1,000 meters ... above average sea
/// level", other cratons "no higher than 400 or 500 meters"): 500 m / (3e-5 x 100 K) = 167 km. T&S 6-22's numbers: T1
/// - T0 1200 K, kappa 1 mm2/s, rho_m 3300, rho_w 1000, alpha 3e-5.
const DOME_TOP_M: f64 = 100.0e3;
const DOME_BOTTOM_M: f64 = DOME_TOP_M + 500.0 / (3.0e-5 * COLTICE_EXCESS_K);
/// The warm mantle's push per length, in Myr of floor age pulling at a trench (`drive`'s unit).
pub fn dome_myr(excess_k: f64) -> f64 {
    let (dt, kappa, rho_m, rho_w, alpha) = (1200.0, 1.0e-6, 3300.0, 1000.0, 3.0e-5);
    let per_myr = dt * kappa * planet::YEAR_S * 1.0e6 * (1.0 + 2.0 * rho_m * alpha * dt / (std::f64::consts::PI * (rho_m - rho_w)));
    excess_k * (DOME_BOTTOM_M * DOME_BOTTOM_M - DOME_TOP_M * DOME_TOP_M) / 2.0 / per_myr
}
/// judgment: a rift is tried along great circles through the middle of the melting mantle every 15 degrees, and takes
/// the one that breaks the least continent (the shortest cut) leaving at least `PIECE_M2` of continent on each side.
const RIFT_TRIES: usize = 12;
/// Where continents collide the crust of the one that joins the other thickens the other's continent across an
/// orogen's width: the Central Andes at 20-22 S, "largest width (> 650 km) ... thickest crust (70-80 km)" (Habel et al.
/// 2023, `orogeny.md` 1a). judgment: spread evenly per area over the overriding continent's parcels within 650 km of
/// where it joins. Version 2 stacked it all on the one nearest parcel, a one-cell ridge of 70 km crust.
const OROGEN_M: f64 = 650.0e3;
/// judgment: the base's drag per area (per radian of the unit sphere's area, against the slab's per radian of edge): a
/// tenth of the slabs' on a plate of the mean size (4 pi / `PLATES`) with the mean share of Clift's 40,225 km of trench
/// (Forsyth & Uyeda's "order of magnitude"): 0.1 x (40,225 / 6371 / 12) / (4 pi / 12) = 0.050.
const BASAL_PER_RAD: f64 = 0.1 * (CLIFT_TRENCH_KM * 1.0e3 / EARTH_RADIUS_M) / (4.0 * std::f64::consts::PI);
/// Under a continent the base drags harder: Forsyth & Uyeda 1975 ("The drag on the bottom of the plates which resist
/// motion is stronger under the continents than under the oceans", no ratio in the abstract); Froidevaux, Schubert &
/// Yuen 1976 (NASA CR-148599, `globe-v4.md` 5) compute the shear stress under the plates "4.9 and 27.2 bars for the
/// oceanic and continental cases" (10.7 and 124 for their other activation volume), "about an order of magnitude
/// larger", and say it compares "favorably with those of Forsyth and Uyeda (1975)". The lower ratio, 27.2 / 4.9.
const CONT_DRAG: f64 = 27.2 / 4.9;
/// The model's version: any change to what a run makes bumps it (the bake's key).
pub const MODEL_VERSION: u32 = 7;
/// Where runs are kept (`Globe::of_seed`).
pub const BAKE_DIR: &str = "target/planet-cache/planet-bake";
/// The most threads a run takes (the box is shared).
pub const MAX_THREADS: usize = 12;

static THREADS_SET: std::sync::atomic::AtomicUsize = std::sync::atomic::AtomicUsize::new(0);
/// Set the threads every run in this process uses (0: back to `threads`' own choice).
pub fn set_threads(n: usize) {
    THREADS_SET.store(n, std::sync::atomic::Ordering::Relaxed);
}

/// The threads a run uses: `set_threads` if set, else `GLOBE_THREADS` if set, else the machine's, never more than `MAX_THREADS`.
pub fn threads() -> usize {
    let o = THREADS_SET.load(std::sync::atomic::Ordering::Relaxed);
    if o > 0 {
        return o.clamp(1, MAX_THREADS);
    }
    std::env::var("GLOBE_THREADS").ok().and_then(|s| s.parse().ok()).unwrap_or_else(|| std::thread::available_parallelism().map(|n| n.get()).unwrap_or(4)).clamp(1, MAX_THREADS)
}

/// The fewest items a thread of `par_map` takes (`set_min_per_thread` changes it, for tests that want small passes
/// split).
const MIN_PER_THREAD: usize = 4096;
static MIN_SET: std::sync::atomic::AtomicUsize = std::sync::atomic::AtomicUsize::new(0);
pub fn set_min_per_thread(n: usize) {
    MIN_SET.store(n, std::sync::atomic::Ordering::Relaxed);
}

/// `f(i)` for every i in 0..n, in order, on up to `threads()` threads. Each item is computed alone, so the result does
/// not depend on the thread count.
pub fn par_map<T: Send>(n: usize, f: impl Fn(usize) -> T + Sync) -> Vec<T> {
    // judgment (speed only): a thread is started per call, so a pass shorter than `MIN_PER_THREAD` items a thread
    // runs on fewer threads; on a loaded machine 512 made seed 5 at n = 16 3.6x slower on 12 threads than on one
    let min = match MIN_SET.load(std::sync::atomic::Ordering::Relaxed) {
        0 => MIN_PER_THREAD,
        m => m,
    };
    let th = threads().min(n.div_ceil(min)).max(1);
    if th == 1 {
        return (0..n).map(f).collect();
    }
    let chunk = n.div_ceil(th);
    let f = &f;
    std::thread::scope(|s| {
        let hs: Vec<_> = (0..th).map(|t| s.spawn(move || (t * chunk..((t + 1) * chunk).min(n)).map(f).collect::<Vec<T>>())).collect();
        hs.into_iter().flat_map(|h| h.join().expect("a globe thread panicked")).collect()
    })
}

/// The six faces of the cube: normal, u axis, v axis.
const FACES: [([f64; 3], [f64; 3], [f64; 3]); 6] = [
    ([1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]),
    ([-1.0, 0.0, 0.0], [0.0, -1.0, 0.0], [0.0, 0.0, 1.0]),
    ([0.0, 1.0, 0.0], [-1.0, 0.0, 0.0], [0.0, 0.0, 1.0]),
    ([0.0, -1.0, 0.0], [1.0, 0.0, 0.0], [0.0, 0.0, 1.0]),
    ([0.0, 0.0, 1.0], [0.0, 1.0, 0.0], [-1.0, 0.0, 0.0]),
    ([0.0, 0.0, -1.0], [0.0, 1.0, 0.0], [1.0, 0.0, 0.0]),
];

pub type V3 = [f64; 3];

pub fn dot(a: V3, b: V3) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}
pub fn cross(a: V3, b: V3) -> V3 {
    [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]]
}
pub fn norm(a: V3) -> V3 {
    let l = dot(a, a).sqrt();
    [a[0] / l, a[1] / l, a[2] / l]
}
fn add(a: V3, b: V3, s: f64) -> V3 {
    [a[0] + s * b[0], a[1] + s * b[1], a[2] + s * b[2]]
}
/// The angle between two unit vectors, radians.
pub fn angle(a: V3, b: V3) -> f64 {
    let c = cross(a, b);
    dot(c, c).sqrt().atan2(dot(a, b))
}
/// Rodrigues: `p` turned by `theta` about the unit axis `k`.
pub fn rotate(p: V3, k: V3, theta: f64) -> V3 {
    let (s, c) = theta.sin_cos();
    let kxp = cross(k, p);
    let kdp = dot(k, p);
    norm([
        p[0] * c + kxp[0] * s + k[0] * kdp * (1.0 - c),
        p[1] * c + kxp[1] * s + k[1] * kdp * (1.0 - c),
        p[2] * c + kxp[2] * s + k[2] * kdp * (1.0 - c),
    ])
}
/// Solve the 3 x 3 system m x = b (Cramer); a singular m gives zero.
fn solve3(m: [[f64; 3]; 3], b: V3) -> V3 {
    let det = |a: [[f64; 3]; 3]| a[0][0] * (a[1][1] * a[2][2] - a[1][2] * a[2][1]) - a[0][1] * (a[1][0] * a[2][2] - a[1][2] * a[2][0]) + a[0][2] * (a[1][0] * a[2][1] - a[1][1] * a[2][0]);
    let d = det(m);
    if d.abs() < 1e-300 {
        return [0.0; 3];
    }
    let mut x = [0.0; 3];
    for (k, xk) in x.iter_mut().enumerate() {
        let mut a = m;
        for i in 0..3 {
            a[i][k] = b[i];
        }
        *xk = det(a) / d;
    }
    x
}

/// Latitude and longitude of a unit vector, degrees (z north).
pub fn lat_lon(p: V3) -> (f64, f64) {
    (p[2].clamp(-1.0, 1.0).asin().to_degrees(), p[1].atan2(p[0]).to_degrees())
}

/// A seeded hash to [0, 1).
fn h01(a: u64, b: u64, seed: u32) -> f64 {
    let mut x = a.wrapping_mul(0x9e37_79b9_7f4a_7c15) ^ b.wrapping_mul(0xc2b2_ae3d_27d4_eb4f) ^ u64::from(seed).wrapping_mul(0x1656_67b1_9e37_79f9);
    x ^= x >> 31;
    x = x.wrapping_mul(0xbf58_476d_1ce4_e5b9);
    x ^= x >> 27;
    x = x.wrapping_mul(0x94d0_49bb_1331_11eb);
    x ^= x >> 31;
    (x >> 11) as f64 / (1u64 << 53) as f64
}
/// A seeded point uniform on the sphere.
fn sphere_point(a: u64, b: u64, seed: u32) -> V3 {
    let z = 2.0 * h01(a, b, seed) - 1.0;
    let t = 2.0 * std::f64::consts::PI * h01(a, b ^ 0x5555, seed);
    let r = (1.0 - z * z).max(0.0).sqrt();
    [r * t.cos(), r * t.sin(), z]
}

/// The equal-angle cube-sphere grid.
#[derive(Clone, Debug)]
pub struct Grid {
    pub n: usize,
    pub centre: Vec<V3>,
    /// Solid angle of each cell, sr (they sum to 4 pi).
    pub sr: Vec<f64>,
    /// Up to eight neighbours of each cell (shared edge or corner, across faces too).
    pub near: Vec<Vec<u32>>,
    /// Each cell, its neighbours and theirs (the search ring of the parcel index).
    pub ring2: Vec<Vec<u32>>,
}

fn face_point(f: usize, s: f64, t: f64) -> V3 {
    let (nn, u, v) = FACES[f];
    let (a, b) = ((s * std::f64::consts::FRAC_PI_4).tan(), (t * std::f64::consts::FRAC_PI_4).tan());
    norm(add(add(nn, u, a), v, b))
}

/// Solid angle of the spherical triangle a b c (Van Oosterom & Strackee 1983).
fn tri_sr(a: V3, b: V3, c: V3) -> f64 {
    let num = dot(a, cross(b, c)).abs();
    let den = 1.0 + dot(a, b) + dot(b, c) + dot(c, a);
    2.0 * num.atan2(den)
}

impl Grid {
    pub fn new(n: usize) -> Grid {
        let mut centre = Vec::with_capacity(6 * n * n);
        let mut sr = Vec::with_capacity(6 * n * n);
        let d = 2.0 / n as f64;
        for f in 0..6 {
            for j in 0..n {
                for i in 0..n {
                    let (s0, t0) = (-1.0 + i as f64 * d, -1.0 + j as f64 * d);
                    centre.push(face_point(f, s0 + 0.5 * d, t0 + 0.5 * d));
                    let (p00, p10, p01, p11) = (face_point(f, s0, t0), face_point(f, s0 + d, t0), face_point(f, s0, t0 + d), face_point(f, s0 + d, t0 + d));
                    sr.push(tri_sr(p00, p10, p11) + tri_sr(p00, p11, p01));
                }
            }
        }
        let mut g = Grid { n, centre, sr, near: Vec::new(), ring2: Vec::new() };
        // neighbours: the nearest eight within 1.75 of the cell's own side (the edge and corner cells; across faces too)
        let hash = Hash::of(&g.centre, 2.0 * g.spacing());
        g.near = (0..g.centre.len())
            .map(|c| {
                // judgment: the diagonal cell is 1.41 of a cell's own side away; 1.75 of it takes all eight and no more
                let lim = 1.75 * g.sr[c].sqrt();
                let mut v: Vec<(f64, u32)> = hash.within(&g.centre, g.centre[c], lim).into_iter().filter(|&k| k as usize != c).map(|k| (angle(g.centre[c], g.centre[k as usize]), k)).collect();
                v.sort_by(|a, b| a.0.total_cmp(&b.0).then(a.1.cmp(&b.1)));
                v.truncate(8);
                v.into_iter().map(|x| x.1).collect()
            })
            .collect();
        g.ring2 = (0..g.centre.len())
            .map(|c| {
                let mut v: Vec<u32> = vec![c as u32];
                for &a in &g.near[c] {
                    v.push(a);
                    v.extend(g.near[a as usize].iter().copied());
                }
                v.sort();
                v.dedup();
                v
            })
            .collect();
        g
    }

    /// The mean spacing of the cells, radians.
    pub fn spacing(&self) -> f64 {
        (4.0 * std::f64::consts::PI / (6 * self.n * self.n) as f64).sqrt()
    }

    /// The cell a unit vector lies in.
    pub fn cell_of(&self, p: V3) -> usize {
        let mut best = (0usize, f64::MIN);
        for (f, (nn, _, _)) in FACES.iter().enumerate() {
            let d = dot(p, *nn);
            if d > best.1 {
                best = (f, d);
            }
        }
        let (f, d) = best;
        let (_, u, v) = FACES[f];
        let s = (dot(p, u) / d).atan() / std::f64::consts::FRAC_PI_4;
        let t = (dot(p, v) / d).atan() / std::f64::consts::FRAC_PI_4;
        let n = self.n as f64;
        let i = (((s + 1.0) * 0.5 * n).floor() as i64).clamp(0, self.n as i64 - 1) as usize;
        let j = (((t + 1.0) * 0.5 * n).floor() as i64).clamp(0, self.n as i64 - 1) as usize;
        (f * self.n + j) * self.n + i
    }
}

/// A bucket hash of unit vectors in 3D, for "what lies within an angle of this".
pub struct Hash {
    size: f64,
    map: HashMap<(i32, i32, i32), Vec<u32>>,
}

impl Hash {
    pub fn of(pts: &[V3], radius: f64) -> Hash {
        let size = radius.max(1e-6);
        let mut map: HashMap<(i32, i32, i32), Vec<u32>> = HashMap::new();
        for (k, p) in pts.iter().enumerate() {
            map.entry(Hash::key(size, *p)).or_default().push(k as u32);
        }
        Hash { size, map }
    }
    fn key(size: f64, p: V3) -> (i32, i32, i32) {
        ((p[0] / size).floor() as i32, (p[1] / size).floor() as i32, (p[2] / size).floor() as i32)
    }
    /// Every point within `lim` radians of `q` (`lim` no more than a few bucket sizes).
    pub fn within(&self, pts: &[V3], q: V3, lim: f64) -> Vec<u32> {
        let (kx, ky, kz) = Hash::key(self.size, q);
        let r = (lim / self.size).ceil() as i32;
        let cl = lim.cos();
        let mut out = Vec::new();
        for dx in -r..=r {
            for dy in -r..=r {
                for dz in -r..=r {
                    if let Some(v) = self.map.get(&(kx + dx, ky + dy, kz + dz)) {
                        out.extend(v.iter().copied().filter(|&k| dot(pts[k as usize], q) >= cl));
                    }
                }
            }
        }
        out
    }
    /// The nearest point within `lim`, ties to the lower index.
    pub fn nearest(&self, pts: &[V3], q: V3, lim: f64) -> Option<u32> {
        self.within(pts, q, lim).into_iter().map(|k| (angle(pts[k as usize], q), k)).min_by(|a, b| a.0.total_cmp(&b.0).then(a.1.cmp(&b.1))).map(|x| x.1)
    }
}

/// Parcels by the grid cell they lie in; a query searches the cell's ring of two (at least two spacings).
pub struct Index {
    cells: Vec<Vec<u32>>,
}

impl Index {
    pub fn of(grid: &Grid, pts: &[V3]) -> Index {
        let mut cells = vec![Vec::new(); grid.centre.len()];
        for (k, &p) in pts.iter().enumerate() {
            cells[grid.cell_of(p)].push(k as u32);
        }
        Index { cells }
    }
    /// Every point within `lim` radians of `q` (`lim` no more than about two spacings).
    pub fn within(&self, grid: &Grid, pts: &[V3], q: V3, lim: f64) -> Vec<u32> {
        let cl = lim.cos();
        let mut out = Vec::new();
        for &c in &grid.ring2[grid.cell_of(q)] {
            out.extend(self.cells[c as usize].iter().copied().filter(|&k| dot(pts[k as usize], q) >= cl));
        }
        out
    }
    /// The nearest point in the ring of two, ties to the lower index.
    pub fn nearest(&self, grid: &Grid, pts: &[V3], q: V3) -> Option<u32> {
        let mut best: Option<(f64, u32)> = None;
        for &c in &grid.ring2[grid.cell_of(q)] {
            for &k in &self.cells[c as usize] {
                let a = angle(pts[k as usize], q);
                if best.is_none_or(|b| (a, k) < b) {
                    best = Some((a, k));
                }
            }
        }
        best.map(|b| b.1)
    }
    /// The nearest point anywhere, searching outward ring by ring (for a wide opening).
    pub fn nearest_far(&self, grid: &Grid, pts: &[V3], q: V3) -> Option<u32> {
        if let Some(k) = self.nearest(grid, pts, q) {
            return Some(k);
        }
        let mut seen = vec![false; grid.centre.len()];
        let mut front = vec![grid.cell_of(q) as u32];
        seen[front[0] as usize] = true;
        while !front.is_empty() {
            let mut next = Vec::new();
            let mut best: Option<(f64, u32)> = None;
            for &c in &front {
                for &k in &self.cells[c as usize] {
                    let a = angle(pts[k as usize], q);
                    if best.is_none_or(|b| (a, k) < b) {
                        best = Some((a, k));
                    }
                }
                for &n in &grid.near[c as usize] {
                    if !seen[n as usize] {
                        seen[n as usize] = true;
                        next.push(n);
                    }
                }
            }
            if best.is_some() {
                return best.map(|b| b.1);
            }
            front = next;
        }
        None
    }
}


#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Kind {
    Ocean,
    Continent,
}

/// One parcel of crust.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Parcel {
    pub id: u32,
    pub p: V3,
    pub plate: u16,
    pub kind: Kind,
    /// The area it stood for when made, m2 (its spacing is its square root).
    pub area_m2: f64,
    /// Oceanic: the sea floor's own crust, m. `cont_m3` is continental crust (on an oceanic parcel: arc crust built on it).
    pub crust_m: f64,
    pub cont_m3: i64,
    /// Sediment on it, m3.
    pub sed_m3: i64,
    /// When it was made, Myr against today (negative: ago).
    pub born: f64,
    /// Of `cont_m3`, the crust an arc made (the rest is the first continents' crust), m3.
    pub arc_m3: i64,
    /// Of `sed_m3`, the sediment worn off arc-made crust, m3.
    pub sed_arc_m3: i64,
    /// Whether it lies on a suture: where continents collided and welded, or a basin closed between them (`Globe::weld`,
    /// `Globe::close_basins`). A rift prefers to run along sutures (`Globe::rift`).
    pub suture: bool,
    /// Its crust's stretching factor where a rift's first floor was made against it (T&S 2.6-2.8: the crust thins to
    /// 1/beta), 1 if never stretched, and when (Myr; minus infinity if never): a stretched margin (`Globe::part`).
    pub beta: f64,
    pub stretched_at: f64,
}

/// `v` of `total` with its `part` taken in proportion, whole m3 (never more than `part`).
fn share_of(v: i64, part: i64, total: i64) -> i64 {
    if total <= 0 || v <= 0 {
        return 0;
    }
    ((i128::from(v) * i128::from(part) / i128::from(total)) as i64).clamp(0, part)
}

impl Parcel {
    /// Its continental crust's thickness, m (0 for oceanic).
    pub fn thick_m(&self) -> f64 {
        self.cont_m3 as f64 / self.area_m2
    }
    pub fn sed_m(&self) -> f64 {
        self.sed_m3 as f64 / self.area_m2
    }
    /// Its surface's height in the dry frame (no water on it), m against Earth's sea.
    pub fn dry_m(&self, now: f64) -> f64 {
        self.dry_m_with(now, &Land::standard())
    }
    /// `dry_m` under the GLOBE LAND switches (`Land`): off, the same number to the bit.
    pub fn dry_m_with(&self, now: f64, land: &Land) -> f64 {
        let sed = if land.porous_sed { porous_sed_dry_m(self.sed_m()) } else { self.sed_m() * (RHO_M - RHO_S) / RHO_M };
        match self.kind {
            Kind::Continent => (self.thick_m() - SEA_LEVEL_CRUST_M) * (RHO_M - RHO_C) / RHO_M + sed + rift_uplift_m(self.beta, now - self.stretched_at),
            Kind::Ocean => {
                let wet = if land.featureless_floor { -featureless_depth_m(now - self.born) } else { -seafloor_depth_m(DepthModel::Gdh1, now - self.born) };
                wet * (RHO_M - RHO_W) / RHO_M + (self.crust_m - GDH1_CRUST_M) * (RHO_M - ridge::RHO_CRUST) / RHO_M + self.thick_m() * (RHO_M - RHO_C) / RHO_M + sed
            }
        }
    }
    /// Take `v` m3 of crust off it; returns the arc-made part of what left.
    fn take_crust(&mut self, v: i64) -> i64 {
        let a = share_of(v, self.arc_m3, self.cont_m3);
        self.cont_m3 -= v;
        self.arc_m3 -= a;
        a
    }
    /// Take `v` m3 of sediment off it; returns the arc-derived part of what left.
    fn take_sed(&mut self, v: i64) -> i64 {
        let a = share_of(v, self.sed_arc_m3, self.sed_m3);
        self.sed_m3 -= v;
        self.sed_arc_m3 -= a;
        a
    }
}

/// A plate: its Euler pole (unit) and turning rate, radians per Myr.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Plate {
    pub seed_at: V3,
    pub pole: V3,
    pub omega: f64,
}

/// The world's facts the globe needs.
#[derive(Clone, Debug)]
pub struct Facts {
    pub radius_m: f64,
    /// The world's water, m3.
    pub water_m3: f64,
    /// The continental crust, m3.
    pub cont_m3: f64,
    /// Per epoch: the tectonic state (rates, ridge crust).
    pub tect: Vec<Tectonics>,
    /// Earth's mean full spreading rate under the same law, mm/yr.
    pub earth_rate: f64,
}

impl Facts {
    /// The realm's world of a seed (Sossi disc, as the chem realm).
    pub fn of_seed(seed: u32) -> Facts {
        let c = Cosmos::of_with(seed, Disc::Sossi2022);
        Facts::of_cosmos(&c)
    }
    pub fn of_cosmos(c: &Cosmos) -> Facts {
        let spec = PlanetSpec::of_cosmos(c);
        let hist = planet::history_of(c, EPOCHS);
        let r = EARTH_RADIUS_M * c.home.radius as f64 / 1000.0;
        let area_rel = (r / EARTH_RADIUS_M).powi(2);
        Facts {
            radius_m: r,
            water_m3: EARTH_OCEAN_M3 * area_rel * c.home.seas as f64 / COSMOS_OUR_SEAS_M,
            // judgment (module doc): Earth's continental crust per area
            cont_m3: COGLEY_CONT_M3 * area_rel,
            tect: hist.iter().map(|&(_, heat, _)| Tectonics::new(&spec, heat)).collect(),
            earth_rate: planet::earth_full_rate_mm_yr(),
        }
    }
    /// Our Earth now, every epoch at today's heat: the benchmark world.
    pub fn earth() -> Facts {
        let spec = PlanetSpec::earth();
        let t = Tectonics::new(&spec, 1.0);
        Facts { radius_m: EARTH_RADIUS_M, water_m3: EARTH_OCEAN_M3, cont_m3: COGLEY_CONT_M3, tect: vec![t; EPOCHS], earth_rate: planet::earth_full_rate_mm_yr() }
    }
    /// A digest of every number a run reads from the facts (the bake's key: a change upstream makes a new run).
    pub fn digest(&self) -> u64 {
        let mut h: u64 = 0xcbf2_9ce4_8422_2325;
        let mut eat = |v: f64| {
            for b in v.to_bits().to_le_bytes() {
                h ^= u64::from(b);
                h = h.wrapping_mul(0x0100_0000_01b3);
            }
        };
        for v in [self.radius_m, self.water_m3, self.cont_m3, self.earth_rate] {
            eat(v);
        }
        for t in &self.tect {
            for v in [t.heat, t.t_p_c, t.full_rate_mm_yr, t.area_km2_yr, t.crust_km, t.tau_m_myr] {
                eat(v);
            }
        }
        h
    }
}

/// The globe's crust book's flows, cumulative from the start: whole m3 and their areas and lengths.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct Ledger {
    /// Land worn to the sea.
    pub worn_m3: i128,
    /// Sediment that reached a trench and went down, and the part its wedge kept.
    pub sed_down_m3: i128,
    pub accreted_m3: i128,
    /// Forearc crust taken down by subduction erosion.
    pub forearc_m3: i128,
    /// Arc crust made.
    pub arc_m3: i128,
    /// Plate taken down, m2, and its age x area (for the mean age it went down at), Myr m2.
    pub area_down_m2: f64,
    pub age_down_m2: f64,
    /// Trench length x time, km Myr (convergent edges where oceanic floor meets a plate that overrides it).
    pub trench_km_myr: f64,
    /// The same trench as a line on the raster, km Myr: every cell edge between two plates closing within `HEAD_ON` of
    /// head-on with sea floor on at least one side, weighed by how square it lies to the boundary (a staircase of edges
    /// along a slanted line sums to the line's length), times the step.
    pub trench_line_km_myr: f64,
    /// Passive margins where subduction started (`Globe::initiate`), and parcels that were the same ground twice.
    pub initiations: u64,
    pub doubles: u64,
    /// Continents rifted by the warm mantle under them (`Globe::rift`).
    pub rifts: u64,
    /// Plates welded where their continents collided (`Globe::weld`), and the sea floor taken down where a basin closed
    /// inside one plate's continent (`Globe::close_basins`), m2.
    pub welds: u64,
    pub closed_m2: f64,
    /// Continental margin stretched where a rift opened against a continent (`Globe::part`), m2 of new margin.
    pub stretched_m2: f64,
    /// GLOBE LAND: worn load laid over the deep floor (`Globe::deep_rain`), m3 (0 with the switch off).
    pub rained_m3: i128,
    /// GLOBE LAND v3 (all 0 with the switches off): stretched margin crust taken into the mantle where it met a trench or
    /// a collision (`Land::margin_subducts`), m3, and its area, m2; continental parcels a trench ate through by subduction
    /// erosion (`Land::forearc_retreat`), count and area, m2, and their crust sent landward with the arc, m3; plate taken
    /// down at erosive margins (`Land::trench_regime`), m2; wedge sediment past its critical taper sent down
    /// (`Land::wedge_taper`), m3.
    pub margin_m3: i128,
    pub margin_m2: f64,
    pub retreats: u64,
    pub retreat_m2: f64,
    pub retreat_moved_m3: i128,
    pub erosive_m2: f64,
    pub wedge_down_m3: i128,
    /// GLOBE LAND v5 (`Land::shelf`): coast land planed to the shelf across the sea's swings, m3 (0 with it off; not in
    /// `worn_m3`).
    pub planed_m3: i128,
}

/// One epoch's record.
#[derive(Clone, Debug, PartialEq)]
pub struct Row {
    pub epoch: usize,
    pub time_myr: f64,
    pub sea_m: f64,
    pub land_share: f64,
    pub mean_ocean_depth_m: f64,
    pub mean_land_m: f64,
    /// The oldest sea floor (every oceanic parcel) and the median and 99th percentile of the floor by area, Myr.
    pub oldest_floor_myr: f64,
    pub median_floor_myr: f64,
    pub p99_floor_myr: f64,
    /// Sea floor made over the epoch, km2/yr.
    pub made_km2_yr: f64,
    pub thickest_m: f64,
    pub parcels: usize,
    /// Continental crust now, km3 (arc crust on the sea floor included), its arc-made share, and the area of the
    /// continental parcels' cells over the whole.
    pub cont_km3: f64,
    pub cont_arc_share: f64,
    pub cont_area_share: f64,
    /// The epoch's flows, km3/yr: worn off the land, sediment down at trenches, kept in wedges, forearc crust down, arc
    /// crust made; plate taken down, km2/yr, at a mean age (Myr); the mean trench length, km.
    pub worn_km3_yr: f64,
    pub sed_down_km3_yr: f64,
    pub accreted_km3_yr: f64,
    pub forearc_km3_yr: f64,
    pub arc_km3_yr: f64,
    pub down_km2_yr: f64,
    pub down_age_myr: f64,
    pub trench_km: f64,
    /// The trench as a line on the raster (`Ledger::trench_line_km_myr`), mean over the epoch, km; and the plates at the
    /// epoch's end.
    pub trench_line_km: f64,
    pub plates: usize,
    pub initiations: u64,
    /// Continents rifted over the epoch, and the warmest mantle under a continent at its end, K.
    pub rifts: u64,
    pub warmest_k: f64,
    /// The lithosphere's area-weighted RMS speed at the epoch's end, mm/yr (NNR-MORVEL56: 43.9).
    pub rms_mm_yr: f64,
    /// Version 6's hypsometry at the epoch's end: the shelf's share of the surface (`Margin::Shelf`), the share of the
    /// continental area that stands dry (Cogley 1984: 30.6 % of it is under the sea), and the continents' mean height
    /// against the sea, submerged margins included (the freeboard), m.
    pub shelf_share: f64,
    pub cont_dry_share: f64,
    pub mean_cont_m: f64,
}

/// What a cell's ground is (version 6): land; shelf (under the sea no deeper than `SHELF_BREAK_M`); slope (deeper, beside
/// land or shelf: the continental slope and rise falling from the break to the deep floor, one cell wide at this scale);
/// the deep sea floor (with any sunken arc or continental scrap out in it).
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum Margin {
    Land,
    Shelf,
    Slope,
    Deep,
}

/// The planet's crust through the history.
pub struct Globe {
    pub seed: u32,
    pub grid: Grid,
    pub facts: Facts,
    pub parcels: Vec<Parcel>,
    pub plates: Vec<Plate>,
    /// Now, Myr (0 = the realm's present).
    pub now: f64,
    /// The sea's level in the dry frame, m against Earth's sea.
    pub sea_m: f64,
    /// Sediment taken down at trenches, m3, forearc crust taken down, m3, and arc crust made, m3 (the continental
    /// book's other parts).
    pub down_m3: i128,
    pub eroded_m3: i128,
    pub arc_m3: i128,
    pub book0: i128,
    pub rows: Vec<Row>,
    /// Each epoch's end (and the start): every continental parcel's place, by id.
    pub snaps: Vec<(f64, HashMap<u32, V3>)>,
    next_id: u32,
    made_m2: f64,
    reorgs: u64,
    /// Per grid cell, now: the parcel standing in it.
    pub owner: Vec<u32>,
    /// Whether the plates turn by their own pull (`drive`) each step; off, they keep the rates they are given.
    pub driven: bool,
    /// Whether old passive margins start subducting (`initiate`); off is the first version's globe.
    pub initiating: bool,
    pub ledger: Ledger,
    /// The ledger at the epoch's start (for the rows' rates).
    epoch_ledger: Ledger,
    /// The last step's subductions: (the plate that went under, the plate over it), one per parcel (not kept in the
    /// bake; for the trench's polarity check).
    pub last_down: Vec<(u16, u16)>,
    /// Per grid cell (the mantle's frame), the mantle's excess temperature under it, K (`Globe::warm`).
    pub mantle_k: Vec<f64>,
    /// Counters of what each step did (diagnostics only; not baked, not read by the run).
    pub trace: Trace,
    /// Per plate pair (lower, higher), when sea floor last went down between them (`meet`, `weld`); cleared at each
    /// redraw. Not baked (a bake is read back only at the run's end).
    pub pair_down: HashMap<(u16, u16), f64>,
    /// GLOBE LAND v19: the continental parcels a weld moved onto the other plate, by id, and when (`Land::induced_init`: a collision forces
    /// the initiation on the margin of the continent it made). Not baked.
    pub welded_at: HashMap<u32, f64>,
    /// The plate pairs a rift made since the last redraw (parent, child): they do not weld again (`weld`). Not baked.
    pub rifted: Vec<(u16, u16)>,
    /// ONE HISTORY: a parcel whose wear is booked (`Globe::spot`): its id, and the sediment and crust worn off it and the
    /// sediment laid on it since it was set, m3. Not baked; None leaves the run as it was.
    pub watch: Option<u32>,
    pub watched: [i64; 3],
    /// MANTLE PLUMES v2: per grid cell, dynamic support of the surface by buoyant mantle under the plate (a plume's
    /// swell), m in the dry frame; not rock, not baked. Empty (the default): every column stands as before.
    pub support_m: Vec<f64>,
    /// GLOBE LAND (12-03): the land budget's switches, all off by default (`Land::off`): off, every run is as before to
    /// the bit. Not baked.
    pub land: Land,
    /// GLOBE LAND v3: continental crust (and its sediment) the v3 losses took into the mantle, m3: subducted margins and
    /// what a retreating trench left with no continent behind it. Part of the book (0 with the switches off). Not baked.
    pub lost_m3: i128,
    /// GLOBE LAND v3 (`Land::forearc_retreat`): per continental parcel id, the area its forearc's subduction erosion has
    /// eaten, m2 (eroded volume over the column's thickness). Not baked.
    pub eaten: HashMap<u32, f64>,
    /// GLOBE LAND v3 (`Land::hot_backarc`): per continental parcel id, when it last stood in an active backarc, Myr.
    /// Not baked.
    pub hot: HashMap<u32, f64>,
    /// GLOBE LAND v4 (`Land::thermal`): per continental parcel id, when its lithosphere last took a thermal event (an arc
    /// over a trench, a collision's thickening, an arc promoted to continent), Myr. Not baked.
    pub heat_at: HashMap<u32, f64>,
    /// GLOBE LAND v4 (`Land::founder`): continental crust that foundered from under the eclogite depth, m3 (in
    /// `lost_m3` too; diagnostics). Not baked.
    pub foundered_m3: i128,
    /// GLOBE LAND v4 (`Land::raster_cover`): per parcel id, the area of the map's cells it stands for now, m2 (set by
    /// `raster`). Not baked.
    pub cover: HashMap<u32, f64>,
    /// GLOBE LAND v6 (`Land::slab_life`): per overriding parcel id, the slab hanging under its trench (`Slab`). Not baked.
    pub slab: HashMap<u32, Slab>,
    /// GLOBE LAND v6: the step's length, Myr (set by `step` before the parcels meet; read only by `Land::slab_life`).
    pub step_dt: f64,
    /// GLOBE LAND v6 (diagnostics): the factor the heat last scaled the plates' turns by (`scale_speeds`). Not baked.
    pub speed_scale: f64,
    /// GLOBE LAND v7 (`Land::margin_flex`): per grid cell, how far an elastic plate holds its column's sediment up against
    /// the column's own (local) compensation, m in the dry frame (`Globe::flex`): positive under a load, negative around
    /// it. Empty when the switch is off. Not baked.
    pub flex_m: Vec<f64>,
    /// GLOBE LAND v8 (`Land::area_remap`): per grid cell, the parcels whose content it holds and the share of each parcel's
    /// content (crust, sediment) it holds (`Globe::remap`); every parcel's shares sum to one. Empty when the switch is off.
    /// Not baked.
    pub remap_w: Vec<Vec<(u32, f64)>>,
    /// GLOBE LAND v10 (`Land::column_anchor`): per first-continent parcel id, how much higher its column stands in the dry
    /// frame for its own compensation below the crust at the start, m (negative under crust laid thicker than the mean);
    /// it thins with the column's stretching (`Globe::anchor_m`). Empty when the switch is off. Not baked.
    pub anchor: HashMap<u32, f64>,
    /// GLOBE LAND v10 (`Land::slow_rift`): the continental rifts in their slow phase or after it (`RiftPhase`). Empty when
    /// the switch is off. Not baked.
    pub rifts_slow: Vec<RiftPhase>,
}

/// GLOBE LAND v10 (`Land::slow_rift`): one continental rift between two plates: when it began, and whether its plates
/// have broken up (new floor opened between their continents).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct RiftPhase {
    /// A continental parcel on each side when the rift began (the sides' plates are theirs now: plates are renumbered).
    pub side_a: u32,
    pub side_b: u32,
    /// When it began, Myr; how long its slow phase lasts (`SLOW_RIFT_MYR`), Myr; when it first opened as floor (NaN until).
    pub t0: f64,
    pub slow_myr: f64,
    pub broken_at: f64,
    /// Its fastest opening across its continental edges at its last slow step, mm/yr (full rate; after the slow phase,
    /// the rate when it ended).
    pub rate_mm_yr: f64,
}

/// What the steps did, counted from the start (diagnostics only: `Globe::trace`; a harness reads and resets it).
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Trace {
    /// Whether the costlier counters (the overlaps) are kept.
    pub on: bool,
    /// Continental parcels that joined another plate's continent in a collision: count and area, m2.
    pub joins: u64,
    pub joined_m2: f64,
    /// Of that area: between a rift's two plates, between plates that took sea floor down between them within an epoch
    /// (an ocean closed), m2.
    pub joined_rift_m2: f64,
    /// Rifts tried (a cut chosen) and undone (the sides did not part).
    pub rift_tried: u64,
    pub rift_undone: u64,
    /// Sea area closed by `close_basins` (enclosed patches, surrounded parcels) and at weld fronts, m2.
    pub closed_patch_m2: f64,
    pub closed_ring_m2: f64,
    pub closed_front_m2: f64,
    pub joined_closed_m2: f64,
    /// Continental parcels that were the same ground twice on one plate: count and area, m2.
    pub doubles_cont: u64,
    pub doubles_cont_m2: f64,
    /// Continental parcels lying inside another plate's continent (two or more of its continental parcels within the
    /// parcel's spacing), parcel-steps: closing head-on (a collision), closing obliquely, opening or sliding.
    pub overlap_head: u64,
    pub overlap_oblique: u64,
    pub overlap_open: u64,
    /// New floor made in a cell with five or more of its eight neighbours continental (a gap opening inside a
    /// continent), cells.
    pub made_in_cont: u64,
    /// Of those, between a rift's two plates, and between an initiation's two plates.
    pub made_in_cont_rift: u64,
    pub made_in_cont_init: u64,
    /// Oceanic parcels promoted to continent (their arc crust past `ARC_IS_CONTINENT_M`); thick crust spread onto an
    /// oceanic parcel, and onto another plate's parcel (count).
    pub promoted: u64,
    pub spread_to_ocean: u64,
    pub spread_other_plate: u64,
    /// The plate pairs rifts and initiations made (parent, child).
    pub rift_pairs: Vec<(u16, u16)>,
    pub init_pairs: Vec<(u16, u16)>,
    /// GLOBE LAND v4 (diagnostics): plate taken down at trenches, m2, by how fast it closed (mm/yr: under 20, 20-40, 40-60,
    /// 60-80, 80 and more), and of each, the area whose floor carried under 1 km of (porous) sediment.
    pub down_by_v_m2: [f64; 5],
    pub down_thin_by_v_m2: [f64; 5],
    /// GLOBE LAND v8 (diagnostics): the land's load as the shelf walk laid it (`wear`), m3: on continental parcels, on
    /// oceanic parcels, and of those within two cells of another plate (a trench or ridge side), and what the walk left
    /// where it ended (its plate's sea full); sediment that went down at trenches on continental margins (`Land::
    /// margin_subducts`) and on oceanic parcels, m3.
    pub laid_cont_m3: f64,
    /// GLOBE LAND v12 (`Land::graded_plain`): worn load laid on the land along its river, m3.
    pub laid_graded_m3: f64,
    /// GLOBE LAND v15 (diagnostics, the load trace): the worn volume taken off sediment and off crystalline crust, m3; the
    /// load laid on the land by distance from the river's mouth (under 100, 100-300, 300-1,000, 1,000-2,000, over 2,000 km),
    /// m3; and the load that reached the coast (what the plain left, plus the planed coast), m3.
    pub wear_sed_m3: f64,
    pub wear_crust_m3: f64,
    pub graded_by_km: [f64; 5],
    pub coast_load_m3: f64,
    /// GLOBE LAND v14 (diagnostics): crust moved by `Globe::collapse`, m3; the area of stretched-margin parcels taken down
    /// under sea floor and under a continent (`meet`), m2; what the plain's graded profile would take at most, m3.
    pub collapsed_m3: f64,
    pub margin_under_ocean_m2: f64,
    pub margin_under_cont_m2: f64,
    pub laid_ocean_m3: f64,
    pub laid_edge_m3: f64,
    pub laid_end_m3: f64,
    pub down_cont_sed_m3: f64,
    pub down_ocean_sed_m3: f64,
    /// GLOBE LAND v16 (diagnostics): plate taken down at trenches by what overrides it (continental / oceanic parcel), m2; the
    /// forearc crust taken off a continental / other overriding parcel, m3; the crust `Land::trench_loss` sent to the mantle, m3.
    pub v16_down_cont_m2: f64,
    pub v16_down_ocean_m2: f64,
    pub v16_fore_cont_m3: f64,
    pub v16_fore_other_m3: f64,
    pub v16_loss_m3: f64,
    /// GLOBE LAND v17 (the retreat's book, m2): progress booked, parcel area retreated (the progress it consumed), progress carried
    /// to a surviving parcel (a dying parcel's, a retreated one's excess), progress dropped with no parcel to take it. With
    /// `Land::eaten_heir`: booked = realised + dropped + the live stock in `Globe::eaten`.
    pub v17_booked_m2: f64,
    pub v17_realised_m2: f64,
    pub v17_moved_m2: f64,
    pub v17_dropped_m2: f64,
    /// GLOBE LAND v17 (diagnostics): area booked on stretched (beta over 1) overriding parcels, m2; area of stretched parcels retreated;
    /// when each continental parcel last lay over an erosive trench (id -> Myr).
    pub v17_booked_stretched_m2: f64,
    pub v17_retreated_stretched_m2: f64,
    pub v17_erosive_at: HashMap<u32, f64>,
    /// GLOBE LAND v17 (diagnostics): basins closed by shortening: sea area, area of the coast parcels moved onto it, seas with no coast
    /// to move (closed as v14 did), m2.
    pub v17_short_sea_m2: f64,
    pub v17_short_moved_m2: f64,
    pub v17_short_nocoast_m2: f64,
    /// GLOBE LAND v9 (diagnostics): gap cells `part` filled, cells: all, at a breakup (continent across the gap), of
    /// those stretched into continent (a donor found) and broken up (the rift zone at its breakup thickness, new floor).
    pub gap_cells: u64,
    pub gap_breakup: u64,
    pub gap_stretched: u64,
    pub gap_broken: u64,
    /// GLOBE LAND v9 (profile, kept only with `on`): wall seconds in `step`, `raster` (with the remap), `remap`, `flex`,
    /// `wear`, `drive`.
    pub prof_s: [f64; 6],
    /// GLOBE LAND v9 (diagnostics): steps in which plates merged across a dead boundary (`Land::plate_merge`).
    pub merges: u64,
    /// GLOBE LAND v10 (`Land::keep_slabs`): plates kept whole across redraws.
    pub kept_plates: u64,
    /// GLOBE LAND v19 (diagnostics, the graded plain's cost to the shelf): per `wear` step, the shelf area (h in -200..0) before the plain's
    /// deposits, the part of it the deposits lifted above the sea, every sea cell they lifted at all (m2), and the plain's deposits on land
    /// under 150 m (the coastal band), m3.
    pub v19_shelf_m2: f64,
    pub v19_flip_m2: f64,
    pub v19_raise_m2: f64,
    pub v19_gp_coastal_m3: f64,
    /// GLOBE LAND v19 (diagnostics, initiation): continents `initiate` would break by B1 (old floor on the plate's own continent over a weak
    /// zone of 500 km), those the induced rule lets go, by a plate boundary that closes on the margin / by a collision this epoch.
    pub v19_init_b1: u64,
    pub v19_init_boundary: u64,
    pub v19_init_collision: u64,
    pub v19_init_both: u64,
    /// GLOBE LAND v19 (`Land::plain_fix`): load the plain would have kept that the fix sent on to the coast, m3.
    pub v19_fix_sent_m3: f64,
}

/// What one grid cell stands for, now: the column's pieces, thickness in metres, and where each came from.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Column {
    pub kind: Kind,
    /// Age of the parcel's crust: an oceanic one since its ridge made it; a continental one since the history began
    /// (the first continents) or since its arc crust made it continent, Myr.
    pub age_myr: f64,
    /// The epoch whose ridge made the floor (`Chem::morb`), 0 for the spin-up.
    pub floor_epoch: usize,
    pub sed_m: f64,
    /// Of the sediment, the share worn off arc-made crust (the rest off the first continents' crust).
    pub sed_arc_share: f64,
    /// Continental or arc crust, m, and the arc-made share of it.
    pub crust_m: f64,
    pub crust_arc_share: f64,
    /// The sea floor's own (ridge) crust, m (0 under a continent).
    pub floor_m: f64,
    /// Version 6: what its ground is (land, shelf, slope, deep floor), and its crust's stretching factor (1: never
    /// stretched; a rifted margin's is about 2).
    pub margin: Margin,
    pub beta: f64,
}

impl Globe {
    /// The seed's world, run from the spin-up to the present on an `n`-cell face: from the bake if a run with the
    /// same key is kept there, else run now and kept (`GLOBE_CACHE=0`: always run, keep nothing).
    pub fn of_seed(seed: u32, n: usize) -> Globe {
        let facts = Facts::of_seed(seed);
        let cache = std::env::var("GLOBE_CACHE").map(|v| v != "0").unwrap_or(true);
        let path = Globe::cache_path(seed, n, &facts);
        if cache {
            if let Some(g) = std::fs::read(&path).ok().and_then(|b| Globe::from_bytes(&b, facts.clone())) {
                return g;
            }
        }
        let mut g = Globe::start(seed, n, facts);
        g.run();
        if cache {
            if let Some(dir) = path.parent() {
                let _ = std::fs::create_dir_all(dir);
            }
            let tmp = path.with_extension("part");
            if std::fs::write(&tmp, g.to_bytes()).is_ok() {
                let _ = std::fs::rename(&tmp, &path);
            }
        }
        g
    }

    /// Where a run is kept: `BAKE_DIR`/globe-v<MODEL_VERSION>-<seed>-n<n>-<facts digest>.bin.
    pub fn cache_path(seed: u32, n: usize, facts: &Facts) -> PathBuf {
        let dir = std::env::var("GLOBE_CACHE_DIR").unwrap_or_else(|_| BAKE_DIR.to_string());
        PathBuf::from(dir).join(format!("globe-v{MODEL_VERSION}-{seed}-n{n}-{:016x}.bin", facts.digest()))
    }

    /// The first state: the sea floor all new, the continents as seeded caps.
    pub fn start(seed: u32, n: usize, facts: Facts) -> Globe {
        Globe::start_with(seed, n, facts, Land::standard())
    }

    /// `start` under the GLOBE LAND switches (`Land`); with `Land::off()` the same globe to the bit. Only
    /// `Land::earth_start` changes the first state (the continents laid as Earth's hypsometry, `earth_start_m`).
    pub fn start_with(seed: u32, n: usize, facts: Facts, land: Land) -> Globe {
        let grid = Grid::new(n);
        let r2 = facts.radius_m * facts.radius_m;
        let t0 = -(EPOCHS as f64) * EPOCH_MYR - SPINUP_MYR;
        // the continents: the cells whose seeded field is highest, until their area is Cogley's share (judgment)
        let caps: Vec<(V3, f64)> = (0..7).map(|k| (sphere_point(k, 11, seed), 0.35 + 0.65 * h01(k, 12, seed))).collect();
        let field: Vec<f64> = grid
            .centre
            .iter()
            .map(|&p| {
                let mut f = 0.0f64;
                for &(c, w) in &caps {
                    f = f.max(w * (1.0 - angle(p, c) / 1.2));
                }
                // judgment: a ragged edge, one wave of three per sphere
                f + 0.08 * ((p[0] * 7.0 + seed as f64).sin() * (p[1] * 5.0).cos() + (p[2] * 6.0 - p[0] * 3.0).sin())
            })
            .collect();
        let mut order: Vec<usize> = (0..grid.centre.len()).collect();
        order.sort_by(|&a, &b| field[b].total_cmp(&field[a]).then(a.cmp(&b)));
        let total_sr: f64 = grid.sr.iter().sum();
        let mut is_cont = vec![false; grid.centre.len()];
        // GLOBE LAND v2 (`Land::earth_start`): each continental cell's own crust, m3, from the top of the field down
        let mut laid: Vec<i64> = Vec::new();
        if land.earth_start {
            laid = vec![0; grid.centre.len()];
            let (mut acc, mut placed) = (0.0, 0i128);
            let want = facts.cont_m3.round() as i128;
            // `Land::earth_area`: the curve's top to Cogley's share, every cell lowered by one thickness so the
            // world's crust fills it exactly
            let mut lower = 0.0;
            let mut upto = usize::MAX;
            if land.earth_area {
                let (mut a0, mut sum_a, mut sum_v) = (0.0, 0.0, 0.0);
                for (i, &c) in order.iter().enumerate() {
                    let x = (a0 + 0.5 * grid.sr[c]) / total_sr;
                    if x > COGLEY_CONT_SHARE {
                        upto = i;
                        break;
                    }
                    sum_a += grid.sr[c] * r2;
                    sum_v += earth_start_m(x) * grid.sr[c] * r2;
                    a0 += grid.sr[c];
                }
                lower = (sum_v - facts.cont_m3) / sum_a;
            }
            for (i, &c) in order.iter().enumerate() {
                if placed >= want {
                    break;
                }
                let a = grid.sr[c] * r2;
                let x = (acc + 0.5 * grid.sr[c]) / total_sr;
                let t = (earth_start_m(x) - lower).max(0.0);
                let v = if i + 1 == upto { want - placed } else { ((t * a).round() as i128).min(want - placed) };
                is_cont[c] = true;
                laid[c] = v as i64;
                placed += v;
                acc += grid.sr[c];
            }
        }
        let mut acc = 0.0;
        // the area the world's continental crust covers at Christensen & Mooney's thickness (version 5: Cogley's 41 %)
        let share = (facts.cont_m3 / CM_CRUST_M / (total_sr * r2)).min(1.0);
        // GLOBE LAND v8 (`Land::start_inland`): the caps grown until the world's crust, laid with v7's margins, stands their
        // interior at CRUST1.0's inland thickness (`NECK_INLAND_M`): the share whose cap and two outer rings, weighted by
        // the margin profile, cover the volume over that thickness (bisection; the weighted area grows with the share)
        let share = if land.start_inland && land.start_margins && !land.earth_start {
            let nc = grid.centre.len();
            let want = facts.cont_m3 / NECK_INLAND_M;
            let weighted = |s: f64| -> f64 {
                let mut cont = vec![false; nc];
                let mut acc = 0.0;
                for &c in &order {
                    if acc >= s * total_sr {
                        break;
                    }
                    cont[c] = true;
                    acc += grid.sr[c];
                }
                let mut ring = vec![u8::MAX; nc];
                for c in 0..nc {
                    if cont[c] && grid.near[c].iter().take(4).any(|&n| !cont[n as usize]) {
                        ring[c] = 0;
                    }
                }
                for r in 1..3u8 {
                    let next: Vec<usize> = (0..nc).filter(|&c| !cont[c] && ring[c] == u8::MAX && grid.near[c].iter().take(4).any(|&n| ring[n as usize] == r - 1)).collect();
                    for c in next {
                        ring[c] = r;
                        cont[c] = true;
                    }
                }
                (0..nc).filter(|&c| cont[c]).map(|c| grid.sr[c] * r2 * if ring[c] != u8::MAX { NECK_CRUST_M[ring[c] as usize] / NECK_INLAND_M } else { 1.0 }).sum()
            };
            let (mut lo, mut hi) = (0.0f64, share);
            if weighted(hi) < want {
                hi = 1.0;
            }
            for _ in 0..40 {
                let mid = 0.5 * (lo + hi);
                if weighted(mid) < want {
                    lo = mid;
                } else {
                    hi = mid;
                }
            }
            hi
        } else {
            share
        };
        for &c in &order {
            if land.earth_start || acc >= share * total_sr {
                break;
            }
            is_cont[c] = true;
            acc += grid.sr[c];
        }
        // GLOBE LAND v7 (`Land::start_margins`): the first continents with Earth's rifted margins at their edges: the cap's
        // edge cells are the hinge, the two rings of cells outside it the margin's first and second sea cells, each at its
        // share of the interior's crust (`NECK_CRUST_M` over `NECK_INLAND_M`), stretched by its inverse at the start
        let mut wgt = vec![1.0f64; grid.centre.len()];
        if land.start_margins && !land.earth_start {
            let nc = grid.centre.len();
            let mut ring = vec![u8::MAX; nc];
            for c in 0..nc {
                if is_cont[c] && grid.near[c].iter().take(4).any(|&n| !is_cont[n as usize]) {
                    ring[c] = 0;
                }
            }
            for r in 1..3u8 {
                let next: Vec<usize> = (0..nc).filter(|&c| !is_cont[c] && ring[c] == u8::MAX && grid.near[c].iter().take(4).any(|&n| ring[n as usize] == r - 1)).collect();
                for c in next {
                    ring[c] = r;
                    is_cont[c] = true;
                }
            }
            for c in 0..nc {
                if ring[c] != u8::MAX {
                    wgt[c] = NECK_CRUST_M[ring[c] as usize] / NECK_INLAND_M;
                }
            }
        }
        let cont_area: f64 = (0..grid.centre.len()).filter(|&c| is_cont[c]).map(|c| grid.sr[c] * r2 * wgt[c]).sum();
        let thick = facts.cont_m3 / cont_area;
        // GLOBE LAND v10 (`Land::column_anchor`): each interior cell's crust off the mean (Earth's cratons' spread in a
        // seeded field with their correlation), its area-weighted mean taken out so the world's crust is laid as before
        let spread: Vec<f64> = if land.column_anchor && !land.earth_start {
            let interior: Vec<usize> = (0..grid.centre.len()).filter(|&c| is_cont[c] && wgt[c] >= 1.0).collect();
            let d = craton_spread(&grid, &interior, seed, facts.radius_m);
            let mut v = vec![0.0f64; grid.centre.len()];
            let (sa, sd): (f64, f64) = interior.iter().zip(&d).fold((0.0, 0.0), |a, (&c, &x)| (a.0 + grid.sr[c], a.1 + grid.sr[c] * x));
            for (&c, &x) in interior.iter().zip(&d) {
                v[c] = x - sd / sa;
            }
            v
        } else {
            Vec::new()
        };
        let mut anchor: HashMap<u32, f64> = HashMap::new();
        let crust0 = facts.tect[0].crust_km * 1000.0;
        let mut parcels = Vec::with_capacity(grid.centre.len());
        let mut placed: i128 = 0;
        let last_cont = (0..grid.centre.len()).filter(|&c| is_cont[c]).next_back();
        for c in 0..grid.centre.len() {
            let a = grid.sr[c] * r2;
            let mut q = Parcel { id: c as u32, p: grid.centre[c], plate: 0, kind: Kind::Ocean, area_m2: a, crust_m: crust0, cont_m3: 0, sed_m3: 0, born: t0, arc_m3: 0, sed_arc_m3: 0, suture: false, beta: 1.0, stretched_at: f64::NEG_INFINITY };
            if is_cont[c] {
                q.kind = Kind::Continent;
                if !spread.is_empty() && spread[c] != 0.0 {
                    // GLOBE LAND v10: the column off the mean by its spread, standing only `CRATON_HEIGHT_SHARE` of it
                    anchor.insert(c as u32, -(1.0 - CRATON_HEIGHT_SHARE) * spread[c] * (RHO_M - RHO_C) / RHO_M);
                }
                q.cont_m3 = if land.earth_start {
                    laid[c]
                } else if Some(c) == last_cont {
                    (facts.cont_m3.round() as i128 - placed) as i64
                } else if !spread.is_empty() && spread[c] != 0.0 {
                    ((thick * wgt[c] + spread[c]) * a).round() as i64
                } else {
                    (thick * wgt[c] * a).round() as i64
                };
                if wgt[c] < 1.0 {
                    q.beta = 1.0 / wgt[c];
                    // the oceanward cell is the margin's transition (as a rift's new cell, born as it is stretched: v3's
                    // `Globe::sinks` takes it down at a trench); the hinge and the first margin cell are the continent's
                    // own thinned edge, stretched a moment before the start, which stay
                    q.stretched_at = if wgt[c] <= NECK_CRUST_M[2] / NECK_INLAND_M { t0 } else { t0 - 1.0e-6 };
                }
                placed += i128::from(q.cont_m3);
            }
            parcels.push(q);
        }
        let next_id = parcels.len() as u32;
        let mut g = Globe {
            seed,
            grid,
            facts,
            parcels,
            plates: Vec::new(),
            now: t0,
            sea_m: 0.0,
            down_m3: 0,
            eroded_m3: 0,
            arc_m3: 0,
            book0: 0,
            rows: Vec::new(),
            snaps: Vec::new(),
            next_id,
            made_m2: 0.0,
            reorgs: 0,
            owner: Vec::new(),
            driven: true,
            initiating: true,
            ledger: Ledger::default(),
            epoch_ledger: Ledger::default(),
            last_down: Vec::new(),
            mantle_k: Vec::new(),
            trace: Trace::default(),
            pair_down: HashMap::new(),
            welded_at: HashMap::new(),
            rifted: Vec::new(),
            watch: None,
            watched: [0; 3],
            support_m: Vec::new(),
            land,
            lost_m3: 0,
            eaten: HashMap::new(),
            hot: HashMap::new(),
            heat_at: HashMap::new(),
            foundered_m3: 0,
            cover: HashMap::new(),
            slab: HashMap::new(),
            step_dt: 0.0,
            speed_scale: 0.0,
            flex_m: Vec::new(),
            remap_w: Vec::new(),
            anchor,
            rifts_slow: Vec::new(),
        };
        g.mantle_k = vec![0.0; g.grid.centre.len()];
        g.book0 = g.book();
        g.reorganise();
        g.raster();
        g.sea_m = g.solve_sea();
        g
    }

    /// The continental book: crust + sediment on every parcel + sediment and forearc crust taken down + crust the v3
    /// losses took into the mantle (`lost_m3`) - arc crust made, m3 (constant).
    pub fn book(&self) -> i128 {
        self.parcels.iter().map(|q| i128::from(q.cont_m3) + i128::from(q.sed_m3)).sum::<i128>() + self.down_m3 + self.eroded_m3 + self.lost_m3 - self.arc_m3
    }

    /// The epoch a time falls in (spin-up counts as epoch 0).
    pub fn epoch_of(&self, t: f64) -> usize {
        let e = ((t + EPOCHS as f64 * EPOCH_MYR) / EPOCH_MYR).floor();
        (e.max(0.0) as usize).min(EPOCHS - 1)
    }

    /// Draw the plates again: new seeded points; every parcel joins its nearest point's plate, but a continent goes whole
    /// to the plate that holds most of it; every plate is then one piece (`plates_whole`), and turns by its pull. Two
    /// plates' continents count as one continent only where the plates close (a collision); two that touch but part or
    /// slide stay on two plates (a rift the warm mantle opened, `rift`, stays open across a redraw); version 3 rifted a supercontinent along the redraw's own line
    /// instead, which is a timer, and kept it only where the sides then parted, which on Earth's facts at n = 64 they never
    /// did.
    pub fn reorganise(&mut self) {
        // the continents, read with the old plates' motions
        let conts = if self.plates.is_empty() {
            self.groups(|q| q.kind == Kind::Continent, |_, _| true)
        } else {
            self.groups(
                |q| q.kind == Kind::Continent,
                |a, b| {
                    if a.plate == b.plate {
                        return true;
                    }
                    // two plates' continents count as one where they close (a collision); where they part or slide
                    // they stay two, and so do the two sides of a rift made since the last redraw (a rift that has not
                    // yet cleared its two continents is not shut by the redraw)
                    let rifted = self.rifted.iter().any(|&(x, y)| (x == a.plate && y == b.plate) || (x == b.plate && y == a.plate));
                    !rifted && self.closing(a.plate, b.plate, a.p, b.p).0 > 0.0
                },
            )
        };
        // the continents as they touch, to keep two that part on two plates
        let touch = if self.plates.is_empty() { Vec::new() } else { self.groups(|q| q.kind == Kind::Continent, |_, _| true) };
        // GLOBE LAND v10 (`Land::keep_slabs`): the plates whose slabs pull them now (read before the redraw)
        let kept: Vec<bool> = if self.land.keep_slabs && !self.plates.is_empty() && self.owner.len() == self.grid.centre.len() { self.slab_plates() } else { Vec::new() };
        let old_plate: Vec<u16> = if kept.is_empty() { Vec::new() } else { self.parcels.iter().map(|q| q.plate).collect() };
        let k = self.reorgs;
        self.reorgs += 1;
        self.trace.rift_pairs.clear();
        self.trace.init_pairs.clear();
        self.pair_down.clear();
        self.welded_at.clear();
        self.rifted.clear();
        let pts: Vec<V3> = (0..PLATES as u64).map(|i| sphere_point(1000 + k, i, self.seed)).collect();
        self.plates = (0..PLATES as u64).map(|i| Plate { seed_at: pts[i as usize], pole: [0.0, 0.0, 1.0], omega: 0.0 }).collect();
        let plates = &self.plates;
        let new: Vec<u16> = par_map(self.parcels.len(), |i| {
            let p = self.parcels[i].p;
            let mut best = (0u16, f64::MAX);
            for (k, pl) in plates.iter().enumerate() {
                let a = angle(p, pl.seed_at);
                if a < best.1 {
                    best = (k as u16, a);
                }
            }
            best.0
        });
        for (q, pl) in self.parcels.iter_mut().zip(new) {
            q.plate = pl;
        }
        // GLOBE LAND v10 (`Land::keep_slabs`): a plate a live slab pulls stays as it was (a plate of its own after the
        // new ones), so its trenches stay boundaries and their slabs keep pulling; the redraw draws the rest
        if kept.iter().any(|&x| x) {
            let mut id_of: std::collections::BTreeMap<u16, u16> = std::collections::BTreeMap::new();
            for (i, &op) in old_plate.iter().enumerate() {
                if !kept[op as usize] {
                    continue;
                }
                let next = (self.plates.len() + id_of.len()) as u16;
                let id = *id_of.entry(op).or_insert(next);
                self.parcels[i].plate = id;
            }
            let mut by_id: Vec<(u16, u16)> = id_of.iter().map(|(&op, &id)| (id, op)).collect();
            by_id.sort();
            for (id, op) in by_id {
                let at = old_plate.iter().enumerate().filter(|&(_, &p)| p == op).fold([0.0; 3], |a, (i, _)| add(a, self.parcels[i].p, 1.0));
                debug_assert_eq!(id as usize, self.plates.len());
                self.plates.push(Plate { seed_at: norm(at), pole: [0.0, 0.0, 1.0], omega: 0.0 });
            }
            self.trace.kept_plates += id_of.len() as u64;
        }
        for g in &conts {
            self.all_to_most(g);
        }
        // two continents that touch but part (or slide) and went to one plate: the smaller goes to a plate of its own,
        // so a rift that has opened only in part is not shut by the redraw. Version 4 linked them unless they parted
        // head-on, and the redraw froze the young floor of half-open rifts inside one plate's continent: 70-85 % of the
        // sea holes on Earth n = 32 lay on their continent's own plate
        let mut first: HashMap<usize, usize> = HashMap::new();
        for (k, g) in conts.iter().enumerate() {
            first.insert(g[0], k);
        }
        for t in &touch {
            let mut subs: Vec<(usize, f64)> = t.iter().filter_map(|i| first.get(i).copied()).map(|k| (k, conts[k].iter().map(|&i| self.parcels[i].area_m2).sum())).collect();
            if subs.len() < 2 {
                continue;
            }
            subs.sort_by(|a, b| b.1.total_cmp(&a.1).then(a.0.cmp(&b.0)));
            let mut taken: Vec<u16> = Vec::new();
            for &(k, _) in &subs {
                let pl = self.parcels[conts[k][0]].plate;
                if taken.contains(&pl) {
                    let id = self.plates.len() as u16;
                    let at = conts[k].iter().fold([0.0; 3], |a, &i| {
                        let p = self.parcels[i].p;
                        [a[0] + p[0], a[1] + p[1], a[2] + p[2]]
                    });
                    self.plates.push(Plate { seed_at: norm(at), pole: [0.0, 0.0, 1.0], omega: 0.0 });
                    for &i in &conts[k] {
                        self.parcels[i].plate = id;
                    }
                    taken.push(id);
                } else {
                    taken.push(pl);
                }
            }
        }
        self.raster();
        self.plates_whole();
        self.drive();
    }

    /// Every parcel of the group joins the plate that holds the most of its area (ties to the lower plate).
    fn all_to_most(&mut self, g: &[usize]) {
        let mut by: Vec<(u16, f64)> = Vec::new();
        for &i in g {
            let q = &self.parcels[i];
            match by.iter_mut().find(|x| x.0 == q.plate) {
                Some(x) => x.1 += q.area_m2,
                None => by.push((q.plate, q.area_m2)),
            }
        }
        if let Some(&(pl, _)) = by.iter().max_by(|a, b| a.1.total_cmp(&b.1).then(b.0.cmp(&a.0))) {
            for &i in g {
                self.parcels[i].plate = pl;
            }
        }
    }

    /// The connected groups of the parcels `member` takes: two are linked when within `LINK` of the smaller one's spacing
    /// and `link` says so. Each group's parcels ascending, the groups in the order of their first parcel.
    fn groups(&self, member: impl Fn(&Parcel) -> bool + Sync, link: impl Fn(&Parcel, &Parcel) -> bool + Sync) -> Vec<Vec<usize>> {
        let pts: Vec<V3> = self.parcels.iter().map(|q| q.p).collect();
        let idx = Index::of(&self.grid, &pts);
        let r = self.facts.radius_m;
        let parcels = &self.parcels;
        let grid = &self.grid;
        let links: Vec<Vec<u32>> = par_map(parcels.len(), |i| {
            let a = &parcels[i];
            if !member(a) {
                return Vec::new();
            }
            let la = a.area_m2.sqrt() / r;
            idx.within(grid, &pts, a.p, LINK * la)
                .into_iter()
                .filter(|&k| {
                    let b = &parcels[k as usize];
                    k as usize > i && member(b) && link(a, b) && angle(a.p, b.p) <= LINK * la.min(b.area_m2.sqrt() / r)
                })
                .collect()
        });
        let mut up: Vec<u32> = (0..parcels.len() as u32).collect();
        fn root(up: &mut [u32], mut x: u32) -> u32 {
            while up[x as usize] != x {
                up[x as usize] = up[up[x as usize] as usize];
                x = up[x as usize];
            }
            x
        }
        for (i, ls) in links.iter().enumerate() {
            for &k in ls {
                let (a, b) = (root(&mut up, i as u32), root(&mut up, k));
                if a != b {
                    up[a.max(b) as usize] = a.min(b);
                }
            }
        }
        let mut at: HashMap<u32, usize> = HashMap::new();
        let mut out: Vec<Vec<usize>> = Vec::new();
        for i in 0..parcels.len() {
            if !member(&parcels[i]) {
                continue;
            }
            let g = root(&mut up, i as u32);
            let k = *at.entry(g).or_insert_with(|| {
                out.push(Vec::new());
                out.len() - 1
            });
            out[k].push(i);
        }
        out
    }

    /// Every plate one piece: of a plate's connected pieces (`groups` over its own parcels) the largest by area keeps it;
    /// every other piece joins the plate whose parcels lie most about it (a piece cut off cannot turn on its own pole; made
    /// a plate of its own, any piece over `PIECE_M2` fed old floor back to the continents `initiate` broke off and plates
    /// multiplied to 60-90). Returns whether any parcel changed plate.
    pub fn plates_whole(&mut self) -> bool {
        let pieces = self.groups(|_| true, |a, b| a.plate == b.plate);
        let np = self.plates.len();
        let areas: Vec<f64> = pieces.iter().map(|g| g.iter().map(|&i| self.parcels[i].area_m2).sum()).collect();
        let mut largest = vec![(usize::MAX, 0.0f64); np];
        for (k, g) in pieces.iter().enumerate() {
            let pl = self.parcels[g[0]].plate as usize;
            if largest[pl].0 == usize::MAX || areas[k] > largest[pl].1 {
                largest[pl] = (k, areas[k]);
            }
        }
        let strays: Vec<usize> = (0..pieces.len()).filter(|&k| largest[self.parcels[pieces[k][0]].plate as usize].0 != k).collect();
        if strays.is_empty() {
            return false;
        }
        let pts: Vec<V3> = self.parcels.iter().map(|q| q.p).collect();
        let idx = Index::of(&self.grid, &pts);
        let r = self.facts.radius_m;
        let mut to: Vec<(usize, u16)> = Vec::new();
        for &k in &strays {
            let g = &pieces[k];
            let own = self.parcels[g[0]].plate;
            let mut count: Vec<(u16, usize)> = Vec::new();
            for &i in g {
                let a = &self.parcels[i];
                for n in idx.within(&self.grid, &pts, a.p, LINK * a.area_m2.sqrt() / r) {
                    let pl = self.parcels[n as usize].plate;
                    if pl != own {
                        match count.iter_mut().find(|x| x.0 == pl) {
                            Some(x) => x.1 += 1,
                            None => count.push((pl, 1)),
                        }
                    }
                }
            }
            if let Some(&(pl, _)) = count.iter().max_by(|a, b| a.1.cmp(&b.1).then(b.0.cmp(&a.0))) {
                to.push((k, pl));
            }
        }
        for &(k, pl) in &to {
            for &i in &pieces[k] {
                self.parcels[i].plate = pl;
            }
        }
        !to.is_empty()
    }

    /// Along each boundary between two plates' sea floors: the mean age of each side's floor on the boundary's cells,
    /// Myr, keyed by (lower plate, higher plate) and in that order. Only where the two do not open head-on (a ridge has no
    /// trench, and floor of age ~0 lies on both its sides): the floor that meets at a trench or slides past at a transform
    /// (Stern's B2, "a lateral buoyancy contrast between adjacent plates") sets which side sinks. Version 3 took the whole
    /// boundary, ridges with it.
    fn contact_ages(&self) -> HashMap<(u16, u16), (f64, f64)> {
        let mut acc: HashMap<(u16, u16), [f64; 4]> = HashMap::new();
        for c in 0..self.grid.centre.len() {
            let a = &self.parcels[self.owner[c] as usize];
            if a.kind != Kind::Ocean {
                continue;
            }
            let mut seen: Vec<u16> = Vec::new();
            for &n in &self.grid.near[c] {
                let b = &self.parcels[self.owner[n as usize] as usize];
                if b.plate == a.plate || b.kind != Kind::Ocean || seen.contains(&b.plate) {
                    continue;
                }
                let (v, head) = self.closing(a.plate, b.plate, self.grid.centre[c], self.grid.centre[n as usize]);
                if v < 0.0 && head {
                    continue;
                }
                seen.push(b.plate);
                let key = (a.plate.min(b.plate), a.plate.max(b.plate));
                let e = acc.entry(key).or_insert([0.0; 4]);
                let k = if a.plate == key.0 { 0 } else { 2 };
                e[k] += self.now - a.born;
                e[k + 1] += 1.0;
            }
        }
        acc.into_iter().filter(|(_, e)| e[1] > 0.0 && e[3] > 0.0).map(|(k, e)| (k, (e[0] / e[1], e[2] / e[3]))).collect()
    }

    /// Whether parcel `b` overrides parcel `a` of another plate: continent over ocean, the bigger continent over the
    /// smaller, and between two sea floors the plate whose floor along their whole boundary is the younger (`contact_ages`:
    /// one trench, one side; version 2 compared the two parcels' own ages, which put the trench now on one side, now on the
    /// other, parcel by parcel; ties to the lower plate; with no boundary on the raster yet, the parcels' own ages).
    fn overrides_at(&self, b: &Parcel, a: &Parcel, cont: &[f64], pairs: &HashMap<(u16, u16), (f64, f64)>) -> bool {
        // GLOBE LAND v3 (`Land::margin_subducts`): a stretched margin is overridden by anything but another such margin
        // and overrides nothing else
        if self.land.margin_subducts {
            match (self.sinks(a), self.sinks(b)) {
                // GLOBE LAND v14 (`Land::margin_polarity`): sea floor does not override a stretched margin, and a margin
                // overrides sea floor like any continent; the old rule is for another continent's overriding only
                (true, false) if !(self.land.margin_polarity && b.kind == Kind::Ocean) => return true,
                (false, true) if !(self.land.margin_polarity && a.kind == Kind::Ocean) => return false,
                _ => {}
            }
        }
        match (b.kind, a.kind) {
            (Kind::Ocean, Kind::Ocean) => {
                let (sa, sb) = match pairs.get(&(a.plate.min(b.plate), a.plate.max(b.plate))) {
                    Some(&(lo, hi)) => if a.plate < b.plate { (lo, hi) } else { (hi, lo) },
                    None => (self.now - a.born, self.now - b.born),
                };
                (sb, b.plate) < (sa, a.plate)
            }
            _ => Globe::overrides(b, a, cont),
        }
    }

    /// The trench now as a line on the raster, km: every cell edge between two plates that close within `HEAD_ON` of
    /// head-on across it (the way from one plate's cells round it to the other's, as `opening_m2_myr`) with sea floor on
    /// at least one side, weighed by |the edge's normal . the boundary's|.
    pub fn trench_line_km(&self) -> f64 {
        let r = self.facts.radius_m;
        let plate_of = |c: usize| self.parcels[self.owner[c] as usize].plate;
        let kind_of = |c: usize| self.parcels[self.owner[c] as usize].kind;
        let per: Vec<f64> = par_map(self.grid.centre.len(), |c| {
            let (a, p) = (plate_of(c), self.grid.centre[c]);
            let mut o = 0.0;
            for &n in self.grid.near[c].iter().take(4) {
                let n = n as usize;
                let b = plate_of(n);
                if n < c || b == a || (kind_of(c) != Kind::Ocean && kind_of(n) != Kind::Ocean) {
                    continue;
                }
                let (mut ma, mut mb) = ([0.0f64; 3], [0.0f64; 3]);
                for &k in &self.grid.ring2[c] {
                    let k = k as usize;
                    let pk = plate_of(k);
                    if pk == a {
                        ma = add(ma, self.grid.centre[k], 1.0);
                    } else if pk == b {
                        mb = add(mb, self.grid.centre[k], 1.0);
                    }
                }
                let (ma, mb) = (norm(ma), norm(mb));
                let (v, head) = self.closing(a, b, ma, mb);
                if v > 0.0 && head {
                    let q = self.grid.centre[n];
                    let d = add(q, p, -dot(p, q));
                    let w = add(mb, ma, -dot(ma, mb));
                    let (ld, lw) = (dot(d, d).sqrt(), dot(w, w).sqrt());
                    if ld > 0.0 && lw > 0.0 {
                        o += (dot(d, w) / (ld * lw)).abs() * self.grid.sr[c].sqrt() * r * 1.0e-3;
                    }
                }
            }
            o
        });
        per.iter().sum()
    }

    /// Each plate turns as its pull at the edges where it goes under, against the resistance on its slabs and a drag on
    /// its base. The pull per length of edge grows as the age of the floor that goes under: Turcotte & Schubert (2002) eq.
    /// 6-405 put ridge push on floor of age t as g rho_m alpha dT (1 + 2 rho_m alpha dT / (pi (rho_m - rho_w))) kappa t,
    /// and say "The net force at the trench is probably comparable to ridge push" (section 6-22, `raw-isostasy/ts.txt`
    /// 20034-20061). Forsyth & Uyeda 1975 (`globe-v3.md` 1): "all the oceanic plates attached to substantial amounts of
    /// downgoing slabs move with a 'terminal velocity'", "the gravitational body force pulling the slabs downward is
    /// nearly balanced with the resistance acting on the slab", and the slab forces "are an order of magnitude stronger
    /// than any other force". So each edge going under resists as much per length as it pulls per unit of age, and the
    /// base drags at `BASAL_PER_RAD` (judgment, below) per area; a plate's spin is the inverse of the sum's moment times
    /// its torque, and the forces' constant factor cancels in the speed scaling. Version 2 had the base's drag alone,
    /// which spun small plates with long trenches at up to 370 mm/yr (800 with version 3's plates before this). A plate
    /// with no edge going under does not move.
    pub fn drive(&mut self) {
        if self.land.plate_drive {
            // GLOBE LAND v5: Forsyth & Uyeda's forces
            self.drive_fu();
            return;
        }
        let np = self.plates.len();
        let cont = self.plate_cont();
        let pairs = self.contact_ages();
        // per block of cells (a fixed size, so the sums' order is the same for any thread count): each plate's moment
        // and torque
        const BLOCK: usize = 2048;
        let nc = self.grid.centre.len();
        // the warm mantle's push per length at each cell (`dome_myr`), in the slabs' unit
        let warm = self.mantle_k.len() == nc && self.mantle_k.iter().any(|&t| t > 0.0);
        let phi: Vec<f64> = if warm { self.mantle_k.iter().map(|&t| dome_myr(t)).collect() } else { Vec::new() };
        let parts: Vec<(Vec<[[f64; 3]; 3]>, Vec<V3>)> = par_map(nc.div_ceil(BLOCK), |b| {
            let mut tau = vec![[0.0f64; 3]; np];
            let mut mom = vec![[[0.0f64; 3]; 3]; np];
            for c in b * BLOCK..((b + 1) * BLOCK).min(nc) {
                let a = &self.parcels[self.owner[c] as usize];
                let p = self.grid.centre[c];
                let pl = a.plate as usize;
                let w = BASAL_PER_RAD * self.grid.sr[c] * if a.kind == Kind::Continent { CONT_DRAG } else { 1.0 };
                for i in 0..3 {
                    for j in 0..3 {
                        mom[pl][i][j] += w * (if i == j { 1.0 } else { 0.0 } - p[i] * p[j]);
                    }
                }
                if warm {
                    // the body force -grad(phi) times the cell's area; the gradient from the four edge neighbours (half
                    // the sum of the differences over their distances, a central difference on the lattice)
                    let mut gr = [0.0f64; 3];
                    for &n in self.grid.near[c].iter().take(4) {
                        let q = self.grid.centre[n as usize];
                        let d = add(q, p, -dot(p, q));
                        let l = dot(d, d).sqrt();
                        let ang = angle(p, q);
                        if l > 0.0 && ang > 0.0 {
                            gr = add(gr, d, 0.5 * (phi[n as usize] - phi[c]) / (l * ang));
                        }
                    }
                    let t = cross(p, [-gr[0] * self.grid.sr[c], -gr[1] * self.grid.sr[c], -gr[2] * self.grid.sr[c]]);
                    for i in 0..3 {
                        tau[pl][i] += t[i];
                    }
                }
                if a.kind != Kind::Ocean {
                    continue;
                }
                let age = (self.now - a.born).max(0.0);
                for &n in &self.grid.near[c] {
                    let b = &self.parcels[self.owner[n as usize] as usize];
                    if b.plate == a.plate || !self.overrides_at(b, a, &cont, &pairs) {
                        continue;
                    }
                    let q = self.grid.centre[n as usize];
                    let d = add(q, p, -dot(p, q));
                    let l = dot(d, d).sqrt();
                    if l <= 0.0 {
                        continue;
                    }
                    let f = age * self.grid.spacing();
                    let t = cross(p, [d[0] / l * f, d[1] / l * f, d[2] / l * f]);
                    let s = self.grid.spacing();
                    for i in 0..3 {
                        tau[pl][i] += t[i];
                        for j in 0..3 {
                            mom[pl][i][j] += s * (if i == j { 1.0 } else { 0.0 } - p[i] * p[j]);
                        }
                    }
                }
            }
            (mom, tau)
        });
        let mut tau = vec![[0.0f64; 3]; np];
        let mut mom = vec![[[0.0f64; 3]; 3]; np];
        for (m, t) in parts {
            for k in 0..np {
                for i in 0..3 {
                    tau[k][i] += t[k][i];
                    for j in 0..3 {
                        mom[k][i][j] += m[k][i][j];
                    }
                }
            }
        }
        let mut oms: Vec<V3> = (0..np).map(|k| solve3(mom[k], tau[k])).collect();
        self.edge_driven(&mut oms);
        for (k, om) in oms.into_iter().enumerate() {
            let len = dot(om, om).sqrt();
            self.plates[k].pole = if len > 0.0 { [om[0] / len, om[1] / len, om[2] / len] } else { [0.0, 0.0, 1.0] };
            self.plates[k].omega = len;
        }
        self.scale_speeds();
        self.scale_with_slow_rifts();
        // no slab pulls a plate faster than the fastest motion measured between two plates (`TERMINAL_MM_YR`): Forsyth &
        // Uyeda's plates "attached to substantial amounts of downgoing slabs move with a 'terminal velocity'"; a plate
        // whose own parcels would move faster turns at the rate that moves its fastest parcel at that
        let top = self.top_speeds();
        let cap = TERMINAL_MM_YR * 1.0e3 / self.facts.radius_m;
        for (pl, &v) in self.plates.iter_mut().zip(&top) {
            if v > cap {
                pl.omega *= cap / v;
            }
        }
        // GLOBE LAND v10 (`Land::slow_rift`): continental rifts open slowly (after the cap: a rift's two plates turn
        // between their own rotations, so neither passes it)
        self.slow_rifts();
    }

    /// Each plate's fastest parcel now, radians per Myr (0 for a plate with no parcel).
    pub fn top_speeds(&self) -> Vec<f64> {
        let mut top = vec![0.0f64; self.plates.len()];
        for q in &self.parcels {
            let pl = &self.plates[q.plate as usize];
            let v = cross(pl.pole, q.p);
            let s = dot(v, v).sqrt() * pl.omega.abs();
            if s > top[q.plate as usize] {
                top[q.plate as usize] = s;
            }
        }
        top
    }

    /// Microplates move as their neighbours drag their edges. Bird 2003 (sec. 5.15, `globe-v5.md` 1, 2): a microplate is
    /// "a plate of 100-500 km dimensions" that "rotates rapidly with respect to its neighboring plates", and Schouten,
    /// Klitgord & Gallo 1993's edge-driven models (cited there) have its rotation "driven by the drag of the Nazca and
    /// Pacific plates on the microplate's edges rather than by a shear flow of mantle underneath". So a plate smaller
    /// than `MICRO_M2` (500 km square, Bird's upper dimension) has no forces of its own: its rotation is the one that
    /// best matches, in least squares, the velocities of the larger plates along its edge (each edge cell's neighbour of
    /// another, larger plate counts once). Version 4 drove such scraps by their own slabs, and 1-4-cell plates reached
    /// 1,400-4,100 mm/yr and set the step. A microplate with no larger neighbour keeps its own drive.
    fn edge_driven(&self, oms: &mut [V3]) {
        let np = oms.len();
        let nc = self.grid.centre.len();
        let r2 = self.facts.radius_m * self.facts.radius_m;
        let plate: Vec<u16> = self.owner.iter().map(|&k| self.parcels[k as usize].plate).collect();
        if plate.len() != nc {
            return;
        }
        // judgment: counted in cells of the grid's mean size (a 500 km square is 3.0 cells at n = 32, 12.1 at n = 64;
        // the equal-angle cells differ by up to 1.3 in area, and a three-cell plate at n = 32 measured 2.3-2.6e5 km2)
        let mut cells = vec![0usize; np];
        for c in 0..nc {
            cells[plate[c] as usize] += 1;
        }
        let mean_cell = 4.0 * std::f64::consts::PI * r2 / nc as f64;
        let micro: Vec<bool> = cells.iter().map(|&k| k > 0 && (k as f64) < (MICRO_M2 / mean_cell).ceil()).collect();
        if !micro.iter().any(|&m| m) {
            return;
        }
        let mut mom = vec![[[0.0f64; 3]; 3]; np];
        let mut tau = vec![[0.0f64; 3]; np];
        let mut edges = vec![0usize; np];
        for c in 0..nc {
            let k = plate[c] as usize;
            if !micro[k] {
                continue;
            }
            let p = self.grid.centre[c];
            for &n in &self.grid.near[c] {
                let b = plate[n as usize] as usize;
                if b == k || micro[b] {
                    continue;
                }
                // at the edge's middle m: the neighbour's velocity v = om_b x m, to be matched by om x m (the normal
                // equations: sum (I - m m^T) om = sum m x v)
                let m = norm(add(p, self.grid.centre[n as usize], 1.0));
                let v = cross(oms[b], m);
                let t = cross(m, v);
                for i in 0..3 {
                    tau[k][i] += t[i];
                    for j in 0..3 {
                        mom[k][i][j] += if i == j { 1.0 } else { 0.0 } - m[i] * m[j];
                    }
                }
                edges[k] += 1;
            }
        }
        for k in 0..np {
            if micro[k] && edges[k] > 0 {
                // a vanishing spin about the plate's own middle where its edge points cannot fix it (one cell)
                for i in 0..3 {
                    mom[k][i][i] += 1.0e-9 * edges[k] as f64;
                }
                oms[k] = solve3(mom[k], tau[k]);
            }
        }
    }

    /// The lithosphere's area-weighted RMS speed now, mm/yr.
    pub fn rms_mm_yr(&self) -> f64 {
        let (mut s2, mut a) = (0.0, 0.0);
        for q in &self.parcels {
            let pl = &self.plates[q.plate as usize];
            let v = cross(pl.pole, q.p);
            s2 += q.area_m2 * dot(v, v) * pl.omega * pl.omega;
            a += q.area_m2;
        }
        // speed, m/Myr = omega (rad/Myr) x radius; mm/yr = m/Myr x 1e-3
        (s2 / a).sqrt() * self.facts.radius_m * 1.0e-3
    }

    /// How fast the plates open their ridges now, m2/Myr: over every edge between two cells of different plates, the
    /// edge's length times the speed the two part across it, where the boundary there (from one plate's cells round
    /// it to the other's) opens within `HEAD_ON` of head-on. Along a straight ridge the staircase of edges sums to the
    /// ridge's length times its opening speed.
    pub fn opening_m2_myr(&self) -> f64 {
        let r = self.facts.radius_m;
        let plate_of = |c: usize| self.parcels[self.owner[c] as usize].plate;
        let per: Vec<f64> = par_map(self.grid.centre.len(), |c| {
            let (a, p) = (plate_of(c), self.grid.centre[c]);
            let mut o = 0.0;
            for &n in self.grid.near[c].iter().take(4) {
                let n = n as usize;
                let b = plate_of(n);
                if n < c || b == a {
                    continue;
                }
                let (mut ma, mut mb) = ([0.0f64; 3], [0.0f64; 3]);
                for &k in &self.grid.ring2[c] {
                    let k = k as usize;
                    let pk = plate_of(k);
                    if pk == a {
                        ma = add(ma, self.grid.centre[k], 1.0);
                    } else if pk == b {
                        mb = add(mb, self.grid.centre[k], 1.0);
                    }
                }
                let (v, head) = self.closing(a, b, norm(ma), norm(mb));
                if v < 0.0 && head {
                    let (va, vb) = (self.vel(a, p), self.vel(b, p));
                    let q = self.grid.centre[n];
                    let d = add(q, p, -dot(p, q));
                    let ld = dot(d, d).sqrt();
                    let part = -dot([va[0] - vb[0], va[1] - vb[1], va[2] - vb[2]], d) / ld * r;
                    o += part.max(0.0) * self.grid.sr[c].sqrt() * r;
                }
            }
            o
        });
        per.iter().sum()
    }

    /// The floor the world's heat asks to be made, m2/Myr: Labrosse & Jaupart's triangle (eqs 4-5, `planet::
    /// plate_production_m2_s`) losing the epoch's oceanic heat (`Tectonics::ocean_heat_tw`) through THIS globe's own
    /// oceanic area over the epoch's mantle temperature.
    pub fn heat_asks_m2_myr(&self) -> f64 {
        let t = &self.facts.tect[self.epoch_of(self.now)];
        let r2 = self.facts.radius_m * self.facts.radius_m;
        let ocean: f64 = self.owner.iter().enumerate().filter(|(_, k)| self.parcels[**k as usize].kind == Kind::Ocean).map(|(c, _)| self.grid.sr[c] * r2).sum();
        if ocean <= 0.0 {
            return 0.0;
        }
        planet::plate_production_m2_s(t.ocean_heat_tw * 1.0e12, ocean, t.t_m_c) * planet::YEAR_S * 1.0e6
    }

    /// Scale every plate's rate together so the ridges open as fast as the world's heat asks (`heat_asks_m2_myr`): the
    /// plates' layout and their pulls set the shape of the motion, the heat its size. With no ridge open, the RMS speed
    /// is NNR-MORVEL56's 43.9 mm/yr times this world's rate over Earth's.
    fn scale_speeds(&mut self) {
        let open = self.opening_m2_myr();
        let k = if open > 0.0 {
            self.heat_asks_m2_myr() / open
        } else {
            let e = self.epoch_of(self.now);
            let want_mm_yr = EARTH_RMS_MM_YR * self.facts.tect[e].full_rate_mm_yr / self.facts.earth_rate;
            let rms = self.rms_mm_yr();
            if rms > 0.0 { want_mm_yr / rms } else { 0.0 }
        };
        for pl in self.plates.iter_mut() {
            pl.omega *= k;
        }
        self.speed_scale = k;
    }

    /// Run from now to the present, keeping a snapshot at the realm's start and a row and a snapshot at each epoch's end.
    pub fn run(&mut self) {
        self.run_with(|_| {});
    }

    /// The same, calling `each` after every step.
    pub fn run_with(&mut self, mut each: impl FnMut(&Globe)) {
        let t_end = 0.0;
        let mut next_reorg = self.now + REORG_MYR;
        let mut next_epoch = -(EPOCHS as f64) * EPOCH_MYR;
        while next_epoch < self.now - 1e-9 {
            next_epoch += EPOCH_MYR;
        }
        let spacing_m = self.grid.spacing() * self.facts.radius_m;
        let mut epoch_made_from = (self.now, self.made_m2);
        self.epoch_ledger = self.ledger;
        while self.now < t_end - 1e-9 {
            // the fastest parcel (version 4 took the fastest plate's turn at its equator, which a small plate spinning
            // about its own middle never reaches)
            let vmax = self.top_speeds().into_iter().fold(0.0, f64::max) * self.facts.radius_m; // m/Myr
            let mut dt = if vmax > 0.0 { STEP_SHARE * spacing_m / vmax } else { 1.0 };
            dt = dt.min(next_reorg - self.now).min(next_epoch - self.now).min(t_end - self.now).max(1e-6);
            self.step(dt);
            if self.now >= next_reorg - 1e-9 {
                // GLOBE LAND v6 (`Land::plate_life`): no redraw
                if !self.land.plate_life {
                    self.reorganise();
                }
                next_reorg += REORG_MYR;
            }
            each(self);
            if self.now >= next_epoch - 1e-9 {
                let span = (self.now - epoch_made_from.0).max(1e-9);
                let made = (self.made_m2 - epoch_made_from.1) / (span * 1.0e6) * 1.0e-6;
                // the realm's start is a snapshot only; each epoch's end is a row and a snapshot
                if next_epoch > -(EPOCHS as f64) * EPOCH_MYR + 1e-9 {
                    self.record(made, span);
                }
                epoch_made_from = (self.now, self.made_m2);
                self.epoch_ledger = self.ledger;
                self.snap();
                next_epoch += EPOCH_MYR;
            }
        }
    }

    fn snap(&mut self) {
        let m: HashMap<u32, V3> = self.parcels.iter().filter(|q| q.kind == Kind::Continent).map(|q| (q.id, q.p)).collect();
        self.snaps.push((self.now, m));
    }

    /// One step: move, meet, part, make every plate one piece, start subduction at old margins, wear, stand.
    pub fn step(&mut self, dt: f64) {
        let t = self.trace.on.then(std::time::Instant::now);
        self.step_inner(dt);
        if let Some(t) = t {
            self.trace.prof_s[0] += t.elapsed().as_secs_f64();
        }
    }

    fn step_inner(&mut self, dt: f64) {
        // move
        let plates = self.plates.clone();
        let moved: Vec<V3> = par_map(self.parcels.len(), |i| {
            let q = &self.parcels[i];
            let pl = &plates[q.plate as usize];
            rotate(q.p, pl.pole, pl.omega * dt)
        });
        for (q, p) in self.parcels.iter_mut().zip(moved) {
            q.p = p;
        }
        self.now += dt;
        self.step_dt = dt;
        self.acct_mark("0 move");
        self.meet();
        self.acct_mark("1 meet");
        self.part();
        self.acct_mark("2 part");
        self.raster();
        self.acct_mark("3 raster");
        if self.trace.on {
            let now = self.now;
            let cont = |c: usize| self.parcels[self.owner[c] as usize].kind == Kind::Continent;
            let made: Vec<usize> = (0..self.grid.centre.len())
                .filter(|&c| {
                    let q = &self.parcels[self.owner[c] as usize];
                    q.kind == Kind::Ocean && q.born == now && self.grid.near[c].iter().filter(|&&n| cont(n as usize)).count() >= 5
                })
                .collect();
            let (mut rift, mut init) = (0, 0);
            for &c in &made {
                let a = self.parcels[self.owner[c] as usize].plate;
                let others: Vec<u16> = self.grid.near[c].iter().map(|&n| self.parcels[self.owner[n as usize] as usize].plate).filter(|&b| b != a).collect();
                let is = |v: &[(u16, u16)]| others.iter().any(|&b| v.contains(&(a, b)) || v.contains(&(b, a)));
                if is(&self.trace.rift_pairs) {
                    rift += 1;
                } else if is(&self.trace.init_pairs) {
                    init += 1;
                }
            }
            self.trace.made_in_cont += made.len() as u64;
            self.trace.made_in_cont_rift += rift;
            self.trace.made_in_cont_init += init;
        }
        // continents that collide along a front weld their plates; basins shut inside one plate's continent close
        let welded = self.driven && self.weld();
        self.acct_mark("4 weld");
        if self.driven {
            self.close_basins();
        }
        self.acct_mark("5 close_basins");
        // every plate one piece; then old margins break
        let whole = self.plates_whole() || welded;
        let started = self.initiating && self.initiate();
        self.acct_mark("6 initiate");
        if started {
            self.plates_whole();
        }
        // the mantle under the continents warms; where it melts, the continent rifts
        self.warm(dt);
        let rifted = self.driven && self.rift();
        self.acct_mark("7 rift");
        if !rifted && (started || (whole && self.driven)) {
            // the new plates turn by their own pull from this step on
            self.drive();
        }
        self.ledger.trench_line_km_myr += self.trench_line_km() * dt;
        self.spread();
        self.acct_mark("8 spread");
        if self.land.founder {
            // GLOBE LAND v4: roots past the eclogite depth founder
            self.founder_roots(dt);
        }
        self.acct_mark("9 founder");
        if self.land.collapse {
            // GLOBE LAND v14: hot thickened crust spreads back by lower-crustal flow
            self.collapse(dt);
        }
        let tp = self.trace.on.then(std::time::Instant::now);
        self.flex();
        self.sea_m = self.solve_sea();
        let tw = self.trace.on.then(std::time::Instant::now);
        if !self.land.no_wear {
            self.wear(dt);
        }
        self.acct_mark("a wear");
        let tf = self.trace.on.then(std::time::Instant::now);
        self.flex();
        self.sea_m = self.solve_sea();
        let td = self.trace.on.then(std::time::Instant::now);
        if self.driven {
            self.drive();
            // GLOBE LAND v9 (`Land::plate_merge`): plates across a dead boundary are one
            if self.land.plate_merge && self.merge_dead() {
                self.drive();
            }
        }
        self.acct_mark("b end");
        if let (Some(tp), Some(tw), Some(tf), Some(td)) = (tp, tw, tf, td) {
            self.trace.prof_s[3] += (tw - tp).as_secs_f64() + (td - tf).as_secs_f64();
            self.trace.prof_s[4] += (tf - tw).as_secs_f64();
            self.trace.prof_s[5] += td.elapsed().as_secs_f64();
        }
    }

    /// A plate's velocity at a point of the unit sphere, radians per Myr (times the radius: m/Myr).
    pub fn vel(&self, plate: u16, p: V3) -> V3 {
        let pl = &self.plates[plate as usize];
        let v = cross(pl.pole, p);
        [v[0] * pl.omega, v[1] * pl.omega, v[2] * pl.omega]
    }

    /// The way across the boundary of plates `a` and `b` near `q`: the middles of each plate's parcels within `lim`
    /// (None if either has none).
    fn across(&self, idx: &Index, pts: &[V3], q: V3, a: u16, b: u16, lim: f64) -> Option<(V3, V3)> {
        let (mut ma, mut mb) = ([0.0f64; 3], [0.0f64; 3]);
        let (mut na, mut nb) = (0, 0);
        for k in idx.within(&self.grid, pts, q, lim) {
            let pl = self.parcels[k as usize].plate;
            if pl == a {
                ma = add(ma, pts[k as usize], 1.0);
                na += 1;
            } else if pl == b {
                mb = add(mb, pts[k as usize], 1.0);
                nb += 1;
            }
        }
        (na > 0 && nb > 0).then(|| (norm(ma), norm(mb)))
    }

    /// How fast plate `a` closes on plate `b` at `p` along the way from `p` toward `q` (m/Myr; negative: they open), and
    /// whether that is within `HEAD_ON` of head-on (else the plates slide past: a transform, which neither makes nor
    /// takes floor).
    fn closing(&self, a: u16, b: u16, p: V3, q: V3) -> (f64, bool) {
        let (va, vb) = (self.vel(a, p), self.vel(b, p));
        let rel = [va[0] - vb[0], va[1] - vb[1], va[2] - vb[2]];
        let d = add(q, p, -dot(p, q));
        let (lr, ld) = (dot(rel, rel).sqrt(), dot(d, d).sqrt());
        if lr <= 0.0 || ld <= 0.0 {
            return (0.0, false);
        }
        let c = dot(rel, d) / ld;
        (c * self.facts.radius_m, c.abs() >= HEAD_ON * lr)
    }

    /// Crust thicker than `THICKEST_M` gives its excess to the parcel of its lowest neighbouring cell.
    fn spread(&mut self) {
        let h = self.heights();
        let mut moves: Vec<(usize, usize, i64)> = Vec::new();
        let mut done = vec![false; self.parcels.len()];
        for c in 0..self.grid.centre.len() {
            let k = self.owner[c] as usize;
            let q = &self.parcels[k];
            if done[k] || q.thick_m() <= THICKEST_M {
                continue;
            }
            done[k] = true;
            // onto its own plate only: an orogen spreads over its own forelands (version 4 spread onto the lowest
            // neighbour of any plate, which was mostly the other plate's sea floor across the collision: 2,681 times
            // on Earth n = 32, building arc crust there that was promoted to continent and carried away as shreds)
            let low = self.grid.near[c].iter().copied().filter(|&x| self.parcels[self.owner[x as usize] as usize].plate == q.plate).min_by(|&x, &y| h[x as usize].total_cmp(&h[y as usize]).then(x.cmp(&y)));
            if let Some(n) = low {
                let to = self.owner[n as usize] as usize;
                if to != k {
                    let excess = q.cont_m3 - (THICKEST_M * q.area_m2) as i64;
                    moves.push((k, to, excess.max(0)));
                }
            }
        }
        for (k, to, v) in moves {
            if self.parcels[to].kind == Kind::Ocean {
                self.trace.spread_to_ocean += 1;
            }
            if self.parcels[to].plate != self.parcels[k].plate {
                self.trace.spread_other_plate += 1;
            }
            let v = v.min(self.parcels[k].cont_m3);
            let a = self.parcels[k].take_crust(v);
            self.parcels[to].cont_m3 += v;
            self.parcels[to].arc_m3 += a;
        }
        self.promote();
    }

    /// An oceanic parcel whose arc crust has grown past `ARC_IS_CONTINENT_M` is continent from now on.
    fn promote(&mut self) {
        let mut born: Vec<u32> = Vec::new();
        // GLOBE LAND v4 (`Land::arc_thick`): an arc counts as continent at Christensen & Mooney's continental arcs' crust
        let at = if self.land.arc_thick { CM_ARC_CRUST_M } else { ARC_IS_CONTINENT_M };
        for q in self.parcels.iter_mut() {
            if q.kind == Kind::Ocean && q.thick_m() >= at {
                q.kind = Kind::Continent;
                self.trace.promoted += 1;
                born.push(q.id);
            }
        }
        // GLOBE LAND v4 (`Land::thermal`): an arc made continent is a hot column
        if self.land.thermal {
            for id in born {
                self.heat_at.insert(id, self.now);
            }
        }
    }

    /// The plates' continental areas, for who overrides in a collision.
    fn plate_cont(&self) -> Vec<f64> {
        let mut v = vec![0.0; self.plates.len()];
        for q in &self.parcels {
            if q.kind == Kind::Continent {
                v[q.plate as usize] += q.area_m2;
            }
        }
        v
    }

    /// Whether parcel `b` overrides parcel `a` (they are on different plates).
    fn overrides(b: &Parcel, a: &Parcel, cont: &[f64]) -> bool {
        match (b.kind, a.kind) {
            (Kind::Continent, Kind::Ocean) => true,
            (Kind::Ocean, Kind::Continent) => false,
            (Kind::Ocean, Kind::Ocean) => (b.born, std::cmp::Reverse(b.plate)) > (a.born, std::cmp::Reverse(a.plate)),
            (Kind::Continent, Kind::Continent) => (cont[b.plate as usize], std::cmp::Reverse(b.plate)) > (cont[a.plate as usize], std::cmp::Reverse(a.plate)),
        }
    }

    /// Whether parcel `b` overrides parcel `a` of its own plate where they are the same ground twice: continent over
    /// ocean, younger floor over older, the bigger continent over the smaller (ties to the higher id).
    fn overrides_own(b: &Parcel, a: &Parcel) -> bool {
        match (b.kind, a.kind) {
            (Kind::Continent, Kind::Ocean) => true,
            (Kind::Ocean, Kind::Continent) => false,
            (Kind::Ocean, Kind::Ocean) => (b.born, b.id) > (a.born, a.id),
            (Kind::Continent, Kind::Continent) => (b.cont_m3, b.id) > (a.cont_m3, a.id),
        }
    }

    /// Where plates close: a parcel inside an overriding plate goes under it (oceanic: its sediment goes down but the
    /// wedge's share, the overriding side's forearc loses crust and gains arc crust for its area) or joins it
    /// (continental); a parcel that is another of its own plate's ground twice goes the same way.
    fn meet(&mut self) {
        #[derive(Clone, Copy, PartialEq)]
        enum Fate {
            Keep,
            Under(usize),
            Join(usize),
        }
        let pts: Vec<V3> = self.parcels.iter().map(|q| q.p).collect();
        let r = self.facts.radius_m;
        let idx = Index::of(&self.grid, &pts);
        let cont = self.plate_cont();
        let pairs = self.contact_ages();
        let this: &Globe = self;
        let parcels = &self.parcels;
        let grid = &self.grid;
        // (fate, the same ground twice, how fast it closed on what it went under, m/Myr)
        let fates: Vec<(Fate, bool, f64)> = par_map(parcels.len(), |ia| {
            let a = &parcels[ia];
            let la = a.area_m2.sqrt() / r;
            let near = idx.within(grid, &pts, a.p, la);
            let mut others: Vec<(u16, usize)> = near.iter().map(|&k| k as usize).filter(|&k| parcels[k].plate != a.plate).map(|k| (parcels[k].plate, k)).collect();
            others.sort();
            let mut i = 0;
            while i < others.len() {
                let pl = others[i].0;
                let mut j = i;
                while j < others.len() && others[j].0 == pl {
                    j += 1;
                }
                if j - i >= 2 {
                    let mut ov: Vec<usize> = others[i..j].iter().map(|x| x.1).filter(|&k| this.overrides_at(&parcels[k], a, &cont, &pairs)).collect();
                    // across the boundary: from its own plate's parcels round it to the other plate's; the plates must
                    // close that way, near head-on
                    let (v, head) = match this.across(&idx, &pts, a.p, a.plate, pl, 2.0 * la) {
                        Some((p0, p1)) => this.closing(a.plate, pl, p0, p1),
                        None => (0.0, false),
                    };
                    if !ov.is_empty() && v > 0.0 && head {
                        ov.sort_by(|&x, &y| angle(pts[x], a.p).total_cmp(&angle(pts[y], a.p)).then(x.cmp(&y)));
                        return match a.kind {
                            Kind::Ocean => (Fate::Under(ov[0]), false, v),
                            // GLOBE LAND v3: a stretched margin goes down as the floor does (`Land::margin_subducts`)
                            Kind::Continent if this.sinks(a) => (Fate::Under(ov[0]), false, v),
                            Kind::Continent => match ov.iter().copied().find(|&k| parcels[k].kind == Kind::Continent) {
                                Some(k) => (Fate::Join(k), false, v),
                                None => (Fate::Keep, false, 0.0),
                            },
                        };
                    }
                }
                i = j;
            }
            // the same ground twice on one plate
            let own = near
                .iter()
                .map(|&k| k as usize)
                .filter(|&k| k != ia && parcels[k].plate == a.plate && angle(pts[k], a.p) < SAME_GROUND * la && Globe::overrides_own(&parcels[k], a))
                .min_by(|&x, &y| angle(pts[x], a.p).total_cmp(&angle(pts[y], a.p)).then(x.cmp(&y)));
            match (own, a.kind) {
                (Some(k), Kind::Ocean) => (Fate::Under(k), true, 0.0),
                (Some(k), Kind::Continent) if parcels[k].kind == Kind::Continent => (Fate::Join(k), true, 0.0),
                _ => (Fate::Keep, false, 0.0),
            }
        });
        if self.trace.on {
            // diagnostics: continental parcels inside another plate's continent, by how the plates move there
            let cls: Vec<u8> = par_map(parcels.len(), |ia| {
                let a = &parcels[ia];
                if a.kind != Kind::Continent {
                    return 0;
                }
                let la = a.area_m2.sqrt() / r;
                let mut others: Vec<u16> = idx.within(grid, &pts, a.p, la).into_iter().map(|k| &parcels[k as usize]).filter(|b| b.plate != a.plate && b.kind == Kind::Continent).map(|b| b.plate).collect();
                others.sort();
                let mut best = 0u8;
                let mut i = 0;
                while i < others.len() {
                    let mut j = i;
                    while j < others.len() && others[j] == others[i] {
                        j += 1;
                    }
                    if j - i >= 2 {
                        let (v, head) = match this.across(&idx, &pts, a.p, a.plate, others[i], 2.0 * la) {
                            Some((p0, p1)) => this.closing(a.plate, others[i], p0, p1),
                            None => (0.0, false),
                        };
                        let c = if v > 0.0 && head { 1 } else if v > 0.0 { 2 } else { 3 };
                        if best == 0 || c < best {
                            best = c;
                        }
                    }
                    i = j;
                }
                best
            });
            for c in cls {
                match c {
                    1 => self.trace.overlap_head += 1,
                    2 => self.trace.overlap_oblique += 1,
                    3 => self.trace.overlap_open += 1,
                    _ => {}
                }
            }
        }
        let mut fate: Vec<Fate> = fates.iter().map(|f| f.0).collect();
        self.last_down.clear();
        // where a parcel's gains land: follow goes-under and joins to a parcel that stays (the order is strict, so it ends)
        let land = |mut k: usize, fate: &[Fate]| -> Option<usize> {
            for _ in 0..64 {
                match fate[k] {
                    Fate::Keep => return Some(k),
                    Fate::Under(n) | Fate::Join(n) => k = n,
                }
            }
            None
        };
        // GLOBE LAND v17 (`Land::eaten_heir`): the parcel that takes a going parcel's retreat progress: the parcel its gains land on if that
        // is continental, else the nearest continental parcel of that plate that stays within two spacings
        let heir_of = |g: &Globe, a: &Parcel, t: usize, fate: &[Fate]| -> Option<usize> {
            if g.parcels[t].kind == Kind::Continent {
                return Some(t);
            }
            let la = g.parcels[t].area_m2.sqrt() / r;
            idx.within(&g.grid, &pts, a.p, 2.0 * la)
                .into_iter()
                .map(|j| j as usize)
                .filter(|&j| fate[j] == Fate::Keep && g.parcels[j].plate == g.parcels[t].plate && g.parcels[j].kind == Kind::Continent)
                .min_by(|&x, &y| angle(pts[x], a.p).total_cmp(&angle(pts[y], a.p)).then(x.cmp(&y)))
        };
        // GLOBE LAND v3: with `margin_subducts` the arc no longer nets out Clift's passive margins lost in collisions
        // (they now go down as parcels); with `trench_regime` each trench is erosive or accretionary by Clift &
        // Vannucchi's rule and takes or keeps at that kind's own rate (`regime_of`)
        let arc = if self.land.arc_sourced { arc_sourced_m() } else if self.land.founder { arc_per_area_v4_m(&self.land) } else if self.land.margin_subducts { arc_per_area_margins_m() } else { arc_per_area_m() };
        let fore = forearc_m();
        let acc_share = accreted_share();
        // the parcels a trench took floor under this step (for the wedge's taper and the backarc's heat)
        let mut trench_over: Vec<usize> = Vec::new();
        // (to, crust, its arc part, sediment, its arc part, forearc crust to take)
        let mut gains: Vec<(usize, i64, i64, i64, i64, i64)> = Vec::new();
        // collisions: (the parcel it joins, crust, its arc part)
        let mut belts: Vec<(usize, i64, i64)> = Vec::new();
        // GLOBE LAND v5 (`Land::arc_spread`): the arc crust each trench parcel's arc makes, laid across its arc and backarc
        let mut arcs: Vec<(usize, i64)> = Vec::new();
        // GLOBE LAND v4 (`Land::thermal`): the continental parcels a collision thickened this step (ids)
        let mut thickened: Vec<u32> = Vec::new();
        // GLOBE LAND v6 (`Land::slab_life`): each trench parcel's slab before this step (taken on from the trench's last
        // overriding parcel where this one has none), and the area that goes under it now
        let slab_prev: HashMap<usize, f64> = if self.land.slab_life {
            let mut ts: Vec<usize> = (0..self.parcels.len())
                .filter_map(|ia| match fate[ia] {
                    Fate::Under(b) if !fates[ia].1 => land(b, &fate),
                    _ => None,
                })
                .collect();
            ts.sort_unstable();
            ts.dedup();
            self.slabs_before(&ts)
        } else {
            HashMap::new()
        };
        let mut slab_fed: Vec<(usize, f64)> = Vec::new();
        for ia in 0..self.parcels.len() {
            let a = self.parcels[ia];
            match fate[ia] {
                Fate::Keep => {}
                Fate::Under(b) => match land(b, &fate) {
                    Some(t) => {
                        if self.land.eaten_heir && a.kind == Kind::Continent {
                            if let Some(p) = self.eaten.remove(&a.id) {
                                match heir_of(&*self, &a, t, &fate) {
                                    Some(j) => {
                                        *self.eaten.entry(self.parcels[j].id).or_insert(0.0) += p;
                                        self.trace.v17_moved_m2 += p;
                                    }
                                    None => self.trace.v17_dropped_m2 += p,
                                }
                            }
                        }
                        if fates[ia].1 {
                            // the same ground twice is no plate taken down: what it carries joins the parcel that covers
                            // its ground, with no trench, arc or forearc
                            self.ledger.doubles += 1;
                            gains.push((t, a.cont_m3, a.arc_m3, a.sed_m3, a.sed_arc_m3, 0));
                            continue;
                        }
                        self.last_down.push((a.plate, self.parcels[b].plate));
                        let (x, y) = (a.plate, self.parcels[b].plate);
                        self.pair_down.insert((x.min(y), x.max(y)), self.now);
                        if self.trace.on && fates[ia].2 > 0.0 {
                            let i = ((fates[ia].2 / 20.0e3).floor() as usize).min(4);
                            self.trace.down_by_v_m2[i] += a.area_m2;
                            if porous_sed_bulk_m(a.sed_m()) < CV_SED_M {
                                self.trace.down_thin_by_v_m2[i] += a.area_m2;
                            }
                        }
                        if fates[ia].2 > 0.0 {
                            // a trench L long closing at v takes L v dt: this parcel stands for area / v of it (km Myr)
                            self.ledger.trench_km_myr += a.area_m2 / fates[ia].2 * 1.0e-3;
                        }
                        // the wedge keeps its share of the sediment; the rest goes down
                        let (acc_share, fore) = if self.land.trench_regime {
                            let erosive = regime_erosive(fates[ia].2, a.sed_m(), &self.land);
                            if erosive {
                                self.ledger.erosive_m2 += a.area_m2;
                            }
                            if erosive { (0.0, erosive_forearc_m()) } else { (accretionary_share(), 0.0) }
                        } else {
                            (acc_share, fore)
                        };
                        trench_over.push(t);
                        let acc = (a.sed_m3 as f64 * acc_share).round() as i64;
                        let acc_arc = share_of(acc, a.sed_arc_m3, a.sed_m3);
                        self.down_m3 += i128::from(a.sed_m3 - acc);
                        self.ledger.sed_down_m3 += i128::from(a.sed_m3 - acc);
                        if self.trace.on {
                            // GLOBE LAND v8 (diagnostics): whose sediment went down
                            if a.kind == Kind::Continent {
                                self.trace.down_cont_sed_m3 += (a.sed_m3 - acc) as f64;
                            } else {
                                self.trace.down_ocean_sed_m3 += (a.sed_m3 - acc) as f64;
                            }
                        }
                        self.ledger.accreted_m3 += i128::from(acc);
                        // arc crust rises on the side that stays; its forearc is worn from below
                        // GLOBE LAND v6 (`Land::slab_life`): not until the slab has reached the arc's depth
                        let v = if self.land.slab_life {
                            slab_fed.push((t, a.area_m2));
                            if slab_prev.get(&t).copied().unwrap_or(0.0) < SLAB_ARC_M { 0 } else { (arc * a.area_m2).round() as i64 }
                        } else {
                            (arc * a.area_m2).round() as i64
                        };
                        self.arc_m3 += i128::from(v);
                        self.ledger.arc_m3 += i128::from(v);
                        self.ledger.area_down_m2 += a.area_m2;
                        self.ledger.age_down_m2 += a.area_m2 * (self.now - a.born).max(0.0);
                        let mut e = (fore * a.area_m2).round() as i64;
                        // GLOBE LAND v16 (`Land::trench_loss`): a continent over an erosive trench loses its forearc column at the measured retreat
                        if self.land.trench_loss && self.land.trench_regime && fore > 0.0 && fates[ia].2 > 0.0 && self.parcels[t].kind == Kind::Continent && !(self.land.erosive_active && self.parcels[t].beta > 1.0) {
                            let th = self.parcels[t].thick_m();
                            let old = e;
                            e = (TRENCH_RETREAT_M_MYR / fates[ia].2 * a.area_m2 * th).round() as i64;
                            self.trace.v16_loss_m3 += (e - old) as f64;
                        }
                        if self.trace.on {
                            if self.parcels[t].kind == Kind::Continent {
                                self.trace.v16_down_cont_m2 += a.area_m2;
                                self.trace.v16_fore_cont_m3 += (e.min(self.parcels[t].cont_m3).max(0)) as f64;
                            } else {
                                self.trace.v16_down_ocean_m2 += a.area_m2;
                                self.trace.v16_fore_other_m3 += (e.min(self.parcels[t].cont_m3).max(0)) as f64;
                            }
                        }
                        if a.kind == Kind::Continent {
                            // GLOBE LAND v3: a stretched margin's crystalline crust goes into the mantle (Clift et al.
                            // 2009 sec. 5.1: "all the margin crystalline crust oceanwards of normal unrifted crust may be
                            // subducted and recycled")
                            self.lost_m3 += i128::from(a.cont_m3);
                            self.ledger.margin_m3 += i128::from(a.cont_m3);
                            self.ledger.margin_m2 += a.area_m2;
                            if self.parcels[t].kind == Kind::Ocean {
                                self.trace.margin_under_ocean_m2 += a.area_m2;
                            } else {
                                self.trace.margin_under_cont_m2 += a.area_m2;
                            }
                            if self.land.arc_spread {
                                arcs.push((t, v));
                                gains.push((t, 0, 0, acc, acc_arc, e));
                            } else {
                                gains.push((t, v, v, acc, acc_arc, e));
                            }
                            continue;
                        }
                        // any arc or continental crust it carried is too light to go: it is scraped onto the same side
                        if self.land.arc_spread {
                            arcs.push((t, v));
                            gains.push((t, a.cont_m3, a.arc_m3, acc, acc_arc, e));
                        } else {
                            gains.push((t, v + a.cont_m3, v + a.arc_m3, acc, acc_arc, e));
                        }
                    }
                    None => fate[ia] = Fate::Keep,
                },
                Fate::Join(b) => match land(b, &fate) {
                    Some(t) => {
                        if self.land.eaten_heir && a.kind == Kind::Continent {
                            if let Some(p) = self.eaten.remove(&a.id) {
                                match heir_of(&*self, &a, t, &fate) {
                                    Some(j) => {
                                        *self.eaten.entry(self.parcels[j].id).or_insert(0.0) += p;
                                        self.trace.v17_moved_m2 += p;
                                    }
                                    None => self.trace.v17_dropped_m2 += p,
                                }
                            }
                        }
                        if fates[ia].1 {
                            self.trace.doubles_cont += 1;
                            self.trace.doubles_cont_m2 += a.area_m2;
                        } else {
                            self.trace.joins += 1;
                            self.trace.joined_m2 += a.area_m2;
                            let (x, y) = (a.plate, self.parcels[b].plate);
                            if self.trace.rift_pairs.contains(&(x, y)) || self.trace.rift_pairs.contains(&(y, x)) {
                                self.trace.joined_rift_m2 += a.area_m2;
                            } else if self.pair_down.get(&(x.min(y), x.max(y))).is_some_and(|&t| self.now - t <= EPOCH_MYR) {
                                self.trace.joined_closed_m2 += a.area_m2;
                            }
                        }
                        if fates[ia].1 {
                            self.ledger.doubles += 1;
                            gains.push((t, a.cont_m3, a.arc_m3, a.sed_m3, a.sed_arc_m3, 0));
                        } else {
                            // a collision: the crust thickens across the orogen's width, the sediment on its front
                            gains.push((t, 0, 0, a.sed_m3, a.sed_arc_m3, 0));
                            belts.push((t, a.cont_m3, a.arc_m3));
                        }
                    }
                    None => fate[ia] = Fate::Keep,
                },
            }
        }
        if !belts.is_empty() {
            let hash = Hash::of(&pts, OROGEN_M / r);
            for &(t, _, _) in &belts {
                // the parcel the collision reached lies on the suture between the two continents
                self.parcels[t].suture = true;
            }
            for &(t, c, ca) in &belts {
                let (pl, at) = (self.parcels[t].plate, pts[t]);
                let mut on: Vec<usize> = hash
                    .within(&pts, at, OROGEN_M / r)
                    .into_iter()
                    .map(|k| k as usize)
                    .filter(|&k| fate[k] == Fate::Keep && self.parcels[k].plate == pl && self.parcels[k].kind == Kind::Continent)
                    .collect();
                on.sort();
                if on.is_empty() {
                    on.push(t);
                }
                let area: f64 = on.iter().map(|&k| self.parcels[k].area_m2).sum();
                if self.land.thermal {
                    thickened.extend(on.iter().map(|&k| self.parcels[k].id));
                }
                let (mut left, mut left_a) = (c, ca);
                for (j, &k) in on.iter().enumerate() {
                    let (v, va) = if j + 1 == on.len() {
                        (left, left_a)
                    } else {
                        let v = ((c as f64 * self.parcels[k].area_m2 / area) as i64).clamp(0, left);
                        (v, share_of(v, ca, c).min(left_a))
                    };
                    self.parcels[k].cont_m3 += v;
                    self.parcels[k].arc_m3 += va;
                    left -= v;
                    left_a -= va;
                }
            }
        }
        // GLOBE LAND v5 (`Land::arc_spread`): each arc's crust across its arc and backarc
        let mut arc_hit: Vec<u32> = Vec::new();
        if !arcs.is_empty() {
            let hash = Hash::of(&pts, ARC_SPREAD_M / r);
            // one spread per trench parcel this step (the sum of what went under it)
            arcs.sort_unstable();
            let mut i = 0;
            while i < arcs.len() {
                let t = arcs[i].0;
                let mut v = 0i64;
                while i < arcs.len() && arcs[i].0 == t {
                    v += arcs[i].1;
                    i += 1;
                }
                let (pl, at) = (self.parcels[t].plate, pts[t]);
                let mut on: Vec<usize> = hash
                    .within(&pts, at, ARC_SPREAD_M / r)
                    .into_iter()
                    .map(|k| k as usize)
                    .filter(|&k| fate[k] == Fate::Keep && self.parcels[k].plate == pl)
                    .collect();
                on.sort_unstable();
                if on.is_empty() {
                    on.push(t);
                }
                let area: f64 = on.iter().map(|&k| self.parcels[k].area_m2).sum();
                let mut left = v;
                for (j, &k) in on.iter().enumerate() {
                    let x = if j + 1 == on.len() { left } else { ((v as f64 * self.parcels[k].area_m2 / area) as i64).clamp(0, left) };
                    self.parcels[k].cont_m3 += x;
                    self.parcels[k].arc_m3 += x;
                    left -= x;
                }
                if self.land.thermal {
                    arc_hit.extend(on.iter().filter(|&&k| self.parcels[k].kind == Kind::Continent).map(|&k| self.parcels[k].id));
                }
            }
        }
        for &(t, c, ca, s, sa, _) in &gains {
            let q = &mut self.parcels[t];
            q.cont_m3 += c;
            q.arc_m3 += ca;
            q.sed_m3 += s;
            q.sed_arc_m3 += sa;
        }
        // subduction erosion: the forearc loses crust from below, as much as it has
        for &(t, _, _, _, _, e) in &gains {
            let e = e.min(self.parcels[t].cont_m3).max(0);
            if e > 0 {
                let th = self.parcels[t].thick_m();
                self.parcels[t].take_crust(e);
                self.eroded_m3 += i128::from(e);
                self.ledger.forearc_m3 += i128::from(e);
                // GLOBE LAND v3 (`Land::forearc_retreat`): the erosion eats the forearc's whole column, so its area
                if self.land.forearc_retreat && self.parcels[t].kind == Kind::Continent && th > 0.0 {
                    *self.eaten.entry(self.parcels[t].id).or_insert(0.0) += e as f64 / th;
                    self.trace.v17_booked_m2 += e as f64 / th;
                    if self.parcels[t].beta > 1.0 {
                        self.trace.v17_booked_stretched_m2 += e as f64 / th;
                    }
                    if self.trace.on {
                        self.trace.v17_erosive_at.insert(self.parcels[t].id, self.now);
                    }
                }
            }
        }
        // GLOBE LAND v3 (`Land::wedge_taper`): a trench's wedge holds no more sediment than its critical taper
        if self.land.wedge_taper {
            trench_over.sort_unstable();
            trench_over.dedup();
            for &t in &trench_over {
                let cap = (WEDGE_XS_M2 * self.parcels[t].area_m2.sqrt()) as i64;
                let over = self.parcels[t].sed_m3 - cap;
                if over > 0 {
                    self.parcels[t].take_sed(over);
                    self.down_m3 += i128::from(over);
                    self.ledger.sed_down_m3 += i128::from(over);
                    self.ledger.wedge_down_m3 += i128::from(over);
                }
            }
        }
        if self.land.slab_life {
            self.feed_slabs(&slab_prev, &slab_fed);
        }
        let mut gone = vec![false; self.parcels.len()];
        if self.land.forearc_retreat {
            let keep: Vec<bool> = fate.iter().map(|f| *f == Fate::Keep).collect();
            self.retreat(&keep, &mut gone, &pts, &idx);
        }
        let hot_at: Vec<(V3, u16)> = if self.land.hot_backarc || (self.land.thermal && self.land.thermal_backarc) {
            trench_over.iter().filter(|&&t| self.parcels[t].kind == Kind::Continent && !gone[t]).map(|&t| (self.parcels[t].p, self.parcels[t].plate)).collect()
        } else {
            Vec::new()
        };
        if self.land.thermal {
            // GLOBE LAND v4: the arc's parcel and every parcel a collision thickened take a thermal event now
            let now = self.now;
            for &t in &trench_over {
                if self.parcels[t].kind == Kind::Continent && !gone[t] {
                    self.heat_at.insert(self.parcels[t].id, now);
                }
            }
            for id in thickened {
                self.heat_at.insert(id, now);
            }
            // GLOBE LAND v5: the parcels an arc's crust reached (`Land::arc_spread`), continental ones as the arc's own
            for id in arc_hit {
                self.heat_at.insert(id, now);
            }
        }
        let mut k = 0;
        self.parcels.retain(|_| {
            let keep = fate[k] == Fate::Keep && !gone[k];
            k += 1;
            keep
        });
        if !hot_at.is_empty() {
            self.backarc_heat(&hot_at);
        }
    }

    /// Subduction starts where old floor can sink: Stern & Gerya's spontaneous initiation (Stern, Encyclopedia of Geology
    /// 2nd ed., `globe-v2.md` 4): "(B1) ... passive margin collapse, (B2) gravitational collapse along an oceanic transform
    /// fault or fracture zone caused by a lateral buoyancy contrast between adjacent plates". Where floor older than the
    /// world's maximum floor age (its heat law's triangle end, `Tectonics::tau_m_myr`: 2 x the ocean's area over the floor
    /// made a year; Parsons 1982 reads the triangle as consumption spread evenly over ages, `plate-cooling.md` 2a) touches
    /// a continent of its own plate (B1), along a weakness at least `WEAK_ZONE_KM` long, the plate breaks there: that
    /// continent (its connected continental cells of the plate) becomes a plate of its own, and the old floor's pull takes
    /// it under the continent. Version 2 made the plate's connected SEA FLOOR the new plate instead, which left the parent
    /// as its scattered continents turning as one: 232 starts on Earth's facts made 20-40 plates in 70-156 pieces and
    /// tripled the boundaries (`docs/WORLD-GLOBE.md` 1). Returns whether any plate broke. B2 (old floor against another
    /// plate's younger floor) was tried in version 2 and dropped: on Earth's facts it broke plates 270,454 times in 460
    /// Myr (7x the steps, 10 min at n = 32) and still left floor 570 Myr old.
    pub fn initiate(&mut self) -> bool {
        let tau = self.facts.tect[self.epoch_of(self.now)].tau_m_myr;
        let nc = self.grid.centre.len();
        let parcels = &self.parcels;
        let owner = &self.owner;
        let grid = &self.grid;
        let now = self.now;
        let seed: Vec<bool> = par_map(nc, |c| {
            let a = &parcels[owner[c] as usize];
            a.kind == Kind::Ocean
                && now - a.born > tau
                && grid.near[c].iter().any(|&n| {
                    let b = &parcels[owner[n as usize] as usize];
                    b.plate == a.plate && b.kind == Kind::Continent
                })
        });
        if !seed.iter().any(|&s| s) {
            return false;
        }
        let cell_km = self.grid.spacing() * self.facts.radius_m * 1.0e-3;
        let at = |c: usize| &self.parcels[self.owner[c] as usize];
        // the continents the old floor touches: connected continental cells of one plate
        let mut comp = vec![u32::MAX; nc];
        let mut comps: Vec<(u16, Vec<usize>)> = Vec::new();
        for c0 in 0..nc {
            if !seed[c0] {
                continue;
            }
            let pl = at(c0).plate;
            for &n0 in &self.grid.near[c0] {
                let n0 = n0 as usize;
                if comp[n0] != u32::MAX || at(n0).plate != pl || at(n0).kind != Kind::Continent {
                    continue;
                }
                let id = comps.len() as u32;
                comp[n0] = id;
                let mut q = VecDeque::from([n0]);
                let mut cells = vec![n0];
                while let Some(c) = q.pop_front() {
                    for &n in &self.grid.near[c] {
                        let n = n as usize;
                        if comp[n] == u32::MAX && at(n).plate == pl && at(n).kind == Kind::Continent {
                            comp[n] = id;
                            q.push_back(n);
                            cells.push(n);
                        }
                    }
                }
                comps.push((pl, cells));
            }
        }
        // each continent's old edge: the old floor's cells along it, each a cell wide
        let mut weak = vec![0usize; comps.len()];
        // GLOBE LAND v19 (`Land::induced_init`): the same count over the cells a force acts on: a plate boundary within two cells that closes
        // on the old floor (induced by the far field, Stern & Gerya 2018 A1), or a continent that a collision joined within the epoch
        // (transference / trench jump, A1). `weak` stays the B1 count (the diagnostic, and v2-v18's rule).
        let mut weak_bnd = vec![0usize; comps.len()];
        let mut weak_col = vec![0usize; comps.len()];
        let collided: Vec<bool> = comps
            .iter()
            .map(|(_, cells)| cells.iter().any(|&c| self.welded_at.get(&self.parcels[self.owner[c] as usize].id).is_some_and(|&t| self.now - t <= EPOCH_MYR)))
            .collect();
        for c in 0..nc {
            if !seed[c] {
                continue;
            }
            let mut touched: Vec<u32> = self.grid.near[c].iter().map(|&n| comp[n as usize]).filter(|&k| k != u32::MAX).collect();
            touched.sort();
            touched.dedup();
            let bnd = self.land.induced_init && {
                let pl = at(c).plate;
                self.grid.near[c].iter().chain(self.grid.ring2[c].iter()).any(|&n| {
                    let b = at(n as usize).plate;
                    b != pl && self.closing(pl, b, self.grid.centre[c], self.grid.centre[n as usize]).0 > 0.0
                })
            };
            for k in touched {
                weak[k as usize] += 1;
                if bnd {
                    weak_bnd[k as usize] += 1;
                }
                if collided[k as usize] {
                    weak_col[k as usize] += 1;
                }
            }
        }
        let mut new_of = vec![u16::MAX; comps.len()];
        let r2 = self.facts.radius_m * self.facts.radius_m;
        // each plate's sea floor, m2
        let mut sea = vec![0.0f64; self.plates.len()];
        for c in 0..nc {
            if at(c).kind == Kind::Ocean {
                sea[at(c).plate as usize] += self.grid.sr[c] * r2;
            }
        }
        for (k, (pl, cells)) in comps.iter().enumerate() {
            // judgment: the continent and the floor it leaves must each be at least `PIECE_M2` (500 km square), one
            // plate's worth (`plates_whole`); else a scrap of old floor merged into a continent's plate would break it off
            // again and again
            let area: f64 = cells.iter().map(|&c| self.grid.sr[c] * r2).sum();
            let b1 = weak[k] as f64 * cell_km >= WEAK_ZONE_KM && area >= PIECE_M2 && sea[*pl as usize] >= PIECE_M2;
            let (by_bnd, by_col) = (weak_bnd[k] as f64 * cell_km >= WEAK_ZONE_KM, collided[k] && weak_col[k] as f64 * cell_km >= WEAK_ZONE_KM);
            if b1 {
                self.trace.v19_init_b1 += 1;
                self.trace.v19_init_boundary += (self.land.induced_init && by_bnd) as u64;
                self.trace.v19_init_collision += (self.land.induced_init && by_col) as u64;
                self.trace.v19_init_both += (self.land.induced_init && by_bnd && by_col) as u64;
            }
            if b1 && (!self.land.induced_init || by_bnd || by_col) {
                new_of[k] = self.plates.len() as u16;
                self.trace.init_pairs.push((*pl, new_of[k]));
                self.plates.push(Plate { seed_at: self.grid.centre[cells[0]], pole: [0.0, 0.0, 1.0], omega: 0.0 });
                self.ledger.initiations += 1;
            }
        }
        if new_of.iter().all(|&v| v == u16::MAX) {
            return false;
        }
        // the continent's parcels (those standing in its cells, and continental ones of its plate lying in them) go
        for i in 0..self.parcels.len() {
            let c = self.grid.cell_of(self.parcels[i].p);
            let k = comp[c];
            if k == u32::MAX || new_of[k as usize] == u16::MAX {
                continue;
            }
            let q = &mut self.parcels[i];
            if q.plate == comps[k as usize].0 && (q.kind == Kind::Continent || self.owner[c] as usize == i) {
                q.plate = new_of[k as usize];
            }
        }
        // the plate breaks along the old margin only: of what the parent has left, the pieces holding the old floor
        // stay it; any other piece (floor beyond the continent, cut off from the old floor by it) goes with the continent
        for (k, &id) in new_of.iter().enumerate() {
            if id == u16::MAX {
                continue;
            }
            let pl = comps[k].0;
            let old: Vec<usize> = (0..nc).filter(|&c| seed[c] && self.grid.near[c].iter().any(|&n| comp[n as usize] == k as u32)).map(|c| self.owner[c] as usize).collect();
            let pieces = self.groups(|q| q.plate == pl, |_, _| true);
            for g in pieces {
                if !g.iter().any(|i| old.binary_search(i).is_ok() || old.contains(i)) {
                    for i in g {
                        self.parcels[i].plate = id;
                    }
                }
            }
        }
        true
    }

    /// Continents that collide weld: where two plates' continental cells meet edge to edge and the plates close there
    /// (within `HEAD_ON` of head-on) over a front of at least `WEAK_ZONE_KM`, after sea floor went down between the two plates within the
    /// last `EPOCH_MYR` (an ocean closed between them), the continent of the plate with less continent (the lower plate,
    /// as in `meet`) leaves its plate and joins the other's: its connected continental cells reached from the front, with
    /// every parcel in them. The front's cells lie on a suture. "When continents collide, the arrival of positively
    /// buoyant continental crust slows down subduction", which "may ultimately stop" ("Quantifying continental collision
    /// dynamics for Alpine-style orogens", Frontiers in Earth Science 10:916189, 2022, `globe-v5.md` 4; Adria closes on
    /// Europe at 2-5 mm/yr now); the lower plate's own sea floor goes on with its own pull, and meets the joined continent
    /// as a new margin. judgment: the front is a plate's edge's worth, Stern's 500 km, and the ocean closed within an
    /// epoch; two plates a rift made since the last redraw do not weld. Version 4 had no end to a collision: the lower continent went on joining the upper one parcel by parcel
    /// (3.1e6 km2 of continent per 20 Myr on Earth n = 32, up to 2.8e7 at n = 64), and continents that met obliquely
    /// passed through each other, interleaving their cells. Welding whole plates was tried: a continent welded to an
    /// oceanic plate met that plate's old floor and broke off again (1,398 initiations against 83 on Earth n = 32). The
    /// two halves of a rift that turn about a pole on their own cut close along part of it with no ocean between: welding
    /// those undid 120 rifts on Earth n = 32. Returns whether any continent joined another plate.
    pub fn weld(&mut self) -> bool {
        let nc = self.grid.centre.len();
        let r = self.facts.radius_m;
        let plate: Vec<u16> = self.owner.iter().map(|&k| self.parcels[k as usize].plate).collect();
        let cont: Vec<bool> = self.owner.iter().map(|&k| self.parcels[k as usize].kind == Kind::Continent).collect();
        let mut len: HashMap<(u16, u16), f64> = HashMap::new();
        let mut front: Vec<(u16, u16, usize, usize)> = Vec::new();
        for c in 0..nc {
            if !cont[c] {
                continue;
            }
            for &n in self.grid.near[c].iter().take(4) {
                let n = n as usize;
                if n < c || !cont[n] || plate[n] == plate[c] {
                    continue;
                }
                let (v, head) = self.closing(plate[c], plate[n], self.grid.centre[c], self.grid.centre[n]);
                if v > 0.0 && head {
                    let key = (plate[c].min(plate[n]), plate[c].max(plate[n]));
                    *len.entry(key).or_insert(0.0) += self.grid.sr[c].sqrt() * r;
                    front.push((key.0, key.1, c, n));
                }
            }
        }
        let recent = |k: &(u16, u16)| self.pair_down.get(k).is_some_and(|&t| self.now - t <= EPOCH_MYR) && !self.rifted.iter().any(|&(a, b)| (a.min(b), a.max(b)) == *k);
        let mut pairs: Vec<((u16, u16), f64)> = len.into_iter().filter(|x| x.1 >= WEAK_ZONE_KM * 1.0e3 && recent(&x.0)).collect();
        if pairs.is_empty() {
            return false;
        }
        pairs.sort_by(|a, b| b.1.total_cmp(&a.1).then(a.0.cmp(&b.0)));
        let pc = self.plate_cont();
        let mut moved = vec![false; nc];
        let mut to_plate: Vec<u16> = plate.clone();
        let mut any = false;
        let mut welded: Vec<(u16, u16)> = Vec::new();
        for &((a, b), _) in &pairs {
            let (upper, lower) = if (pc[a as usize], std::cmp::Reverse(a)) >= (pc[b as usize], std::cmp::Reverse(b)) { (a, b) } else { (b, a) };
            // the lower plate's continent reached from the front (cells not already moved this step)
            let mut st: Vec<usize> = Vec::new();
            for &(x, y, c, n) in &front {
                if (x, y) != (a, b) {
                    continue;
                }
                for k in [c, n] {
                    if plate[k] == lower && !moved[k] {
                        moved[k] = true;
                        st.push(k);
                    }
                }
                let (i, j) = (self.owner[c] as usize, self.owner[n] as usize);
                self.parcels[i].suture = true;
                self.parcels[j].suture = true;
            }
            if st.is_empty() {
                continue;
            }
            while let Some(c) = st.pop() {
                to_plate[c] = upper;
                for &n in &self.grid.near[c] {
                    let n = n as usize;
                    if !moved[n] && cont[n] && plate[n] == lower {
                        moved[n] = true;
                        st.push(n);
                    }
                }
            }
            self.ledger.welds += 1;
            welded.push((a, b));
            any = true;
        }
        if !any {
            return false;
        }
        // every parcel of the lower plate standing in a moved cell (owners and the continental parcels lying there) goes
        let tos: Vec<Option<u16>> = par_map(self.parcels.len(), |i| {
            let q = &self.parcels[i];
            let c = self.grid.cell_of(q.p);
            (moved[c] && to_plate[c] != plate[c] && q.plate == plate[c] && (q.kind == Kind::Continent || self.owner[c] as usize == i)).then_some(to_plate[c])
        });
        for (q, t) in self.parcels.iter_mut().zip(tos) {
            if let Some(t) = t {
                q.plate = t;
                self.welded_at.insert(q.id, self.now);
            }
        }
        self.raster();
        // the last of the ocean between them: a sea cell within two cells of a front with five or more of its eight
        // neighbours continent of the welded plate is floor caught between the continents, and the continent closes over
        // it (`obduct`). judgment: two cells and five of eight (the holes' own count)
        let cont: Vec<bool> = self.owner.iter().map(|&k| self.parcels[k as usize].kind == Kind::Continent).collect();
        let now_plate: Vec<u16> = self.owner.iter().map(|&k| self.parcels[k as usize].plate).collect();
        let mut seen = vec![false; nc];
        let mut shut: Vec<(u16, Vec<usize>)> = Vec::new();
        for &(x, y, c0, n0) in &front {
            if !welded.contains(&(x, y)) {
                continue;
            }
            for f in [c0, n0] {
                for &a in &self.grid.near[f] {
                    for &b in self.grid.near[a as usize].iter().chain(std::iter::once(&a)) {
                        let c = b as usize;
                        if seen[c] || cont[c] {
                            continue;
                        }
                        seen[c] = true;
                        let pl = now_plate[f];
                        if self.grid.near[c].iter().filter(|&&n| cont[n as usize] && now_plate[n as usize] == pl).count() >= 5 {
                            shut.push((pl, vec![c]));
                        }
                    }
                }
            }
        }
        if !shut.is_empty() {
            if self.trace.on {
                self.trace.closed_front_m2 += shut.iter().map(|x| self.parcels[self.owner[x.1[0]] as usize].area_m2).sum::<f64>();
            }
            self.obduct(&shut);
        }
        true
    }

    /// A sea shut inside one plate's continent closes: a connected patch of sea floor (edge neighbours) smaller than
    /// `PIECE_M2` whose every neighbouring cell is continent of one plate is the last of an ocean caught between
    /// continents that welded (inside one rigid plate it can never meet a trench again). The continent closes over it
    /// (obduction: its floor is thrust under the margins pushed together over it). judgment: `PIECE_M2`, as small as a plate's worth of ground; larger
    /// enclosed seas (the Black Sea's 4.2e5 km2) stay. And a finger: a sea cell with six or more of its eight neighbours
    /// continent of its own plate, an inlet one cell wide that no relative motion can close, closes the same way.
    /// Version 4 kept both: 11-35 such seas and 79-123 such cells on Earth n = 32 each epoch.
    pub fn close_basins(&mut self) -> bool {
        let nc = self.grid.centre.len();
        let r2 = self.facts.radius_m * self.facts.radius_m;
        let plate: Vec<u16> = self.owner.iter().map(|&k| self.parcels[k as usize].plate).collect();
        let cont: Vec<bool> = self.owner.iter().map(|&k| self.parcels[k as usize].kind == Kind::Continent).collect();
        let mut reg = vec![u32::MAX; nc];
        let mut shut: Vec<(u16, Vec<usize>)> = Vec::new();
        let mut next = 0u32;
        for c0 in 0..nc {
            if cont[c0] || reg[c0] != u32::MAX {
                continue;
            }
            let id = next;
            next += 1;
            reg[c0] = id;
            let mut st = vec![c0];
            let mut cells = Vec::new();
            let mut area = 0.0;
            while let Some(c) = st.pop() {
                cells.push(c);
                area += self.grid.sr[c] * r2;
                for &n in self.grid.near[c].iter().take(4) {
                    let n = n as usize;
                    if !cont[n] && reg[n] == u32::MAX {
                        reg[n] = id;
                        st.push(n);
                    }
                }
            }
            if area >= PIECE_M2 {
                continue;
            }
            // the plate of the continent round it: every neighbour of the patch is continent of that one plate
            let Some(pl) = cells.iter().flat_map(|&c| self.grid.near[c].iter()).map(|&n| n as usize).find(|&n| reg[n] != id).map(|n| plate[n]) else { continue };
            let enclosed = cells.iter().all(|&c| self.grid.near[c].iter().all(|&n| reg[n as usize] == id || (cont[n as usize] && plate[n as usize] == pl)));
            if enclosed {
                cells.sort();
                shut.push((pl, cells));
            }
        }
        // and a sea parcel its own plate's continent surrounds: its plate's continental parcels within 1.3 of its spacing
        // lie all round it (no gap between their bearings wider than 135 degrees). A coast, a notch or a channel to the
        // open sea leaves a gap of 180 degrees or more, so only floor shut in by its own continent closes. judgment: 1.3
        // spacings (the diagonal neighbours), 135 degrees
        let r = self.facts.radius_m;
        let pts: Vec<V3> = self.parcels.iter().map(|q| q.p).collect();
        let idx = Index::of(&self.grid, &pts);
        let parcels = &self.parcels;
        let grid = &self.grid;
        let ring: Vec<bool> = par_map(parcels.len(), |k| {
            let a = &parcels[k];
            if a.kind != Kind::Ocean {
                return false;
            }
            let la = a.area_m2.sqrt() / r;
            let e1 = norm(cross(a.p, if a.p[0].abs() < 0.9 { [1.0, 0.0, 0.0] } else { [0.0, 1.0, 0.0] }));
            let e2 = cross(a.p, e1);
            let mut bear: Vec<f64> = idx
                .within(grid, &pts, a.p, 1.3 * la)
                .into_iter()
                .map(|j| &parcels[j as usize])
                .filter(|b| b.kind == Kind::Continent && b.plate == a.plate)
                .map(|b| {
                    let d = [b.p[0] - a.p[0], b.p[1] - a.p[1], b.p[2] - a.p[2]];
                    dot(d, e2).atan2(dot(d, e1))
                })
                .collect();
            if bear.len() < 3 {
                return false;
            }
            bear.sort_by(f64::total_cmp);
            let wrap = bear[0] + std::f64::consts::TAU - bear[bear.len() - 1];
            let gap = bear.windows(2).map(|w| w[1] - w[0]).fold(wrap, f64::max);
            gap < 0.75 * std::f64::consts::PI
        });
        let mut ks: Vec<(usize, u16)> = shut.iter().flat_map(|(pl, cells)| cells.iter().map(|&c| (self.owner[c] as usize, *pl))).collect();
        if self.trace.on {
            self.trace.closed_patch_m2 += ks.iter().map(|x| self.parcels[x.0].area_m2).sum::<f64>();
            self.trace.closed_ring_m2 += ring.iter().enumerate().filter(|x| *x.1).map(|(k, _)| self.parcels[k].area_m2).sum::<f64>();
        }
        ks.extend(ring.iter().enumerate().filter(|x| *x.1).map(|(k, _)| (k, self.parcels[k].plate)));
        if ks.is_empty() {
            return false;
        }
        self.obduct_parcels(&ks);
        true
    }

    /// The continent closes over sea cells (each with the plate whose continent closes over it): each sea parcel standing in the patch becomes continent as thick as the plate's
    /// continent within `OROGEN_M` of it, whose parcels give that crust in proportion to theirs (the margins pushed
    /// together over the shut sea); its sediment stays on it. Removing the floor instead left gaps the ridges
    /// filled with new floor that closed again: 2.1e9 km2 closed over Earth n = 32's run.
    fn obduct(&mut self, shut: &[(u16, Vec<usize>)]) {
        let ks: Vec<(usize, u16)> = shut.iter().flat_map(|(pl, cells)| cells.iter().map(|&c| (self.owner[c] as usize, *pl))).collect();
        self.obduct_parcels(&ks);
    }

    /// `obduct` for sea parcels (each with the plate whose continent closes over it).
    fn obduct_parcels(&mut self, ks: &[(usize, u16)]) {
        // GLOBE LAND v17 (`Land::basin_shorten`): the seas that can close by shortening do; the rest close as before
        let mut dead: Vec<bool> = Vec::new();
        let rest: Vec<(usize, u16)>;
        let ks: &[(usize, u16)] = if self.land.basin_shorten {
            let (r, d) = self.shorten_parcels(ks);
            rest = r;
            dead = d;
            &rest
        } else {
            ks
        };
        let pts: Vec<V3> = self.parcels.iter().map(|q| q.p).collect();
        let hash = Hash::of(&pts, OROGEN_M / self.facts.radius_m);
        let mut done = vec![false; self.parcels.len()];
        {
            for &(k, pl) in ks {
                if done[k] || self.parcels[k].kind != Kind::Ocean {
                    continue;
                }
                done[k] = true;
                let mut donors: Vec<usize> = hash
                    .within(&pts, pts[k], OROGEN_M / self.facts.radius_m)
                    .into_iter()
                    .map(|j| j as usize)
                    .filter(|&j| self.parcels[j].kind == Kind::Continent && self.parcels[j].plate == pl && !done[j])
                    .collect();
                donors.sort();
                let (vol, area): (i64, f64) = donors.iter().fold((0, 0.0), |a, &j| (a.0 + self.parcels[j].cont_m3, a.1 + self.parcels[j].area_m2));
                if donors.is_empty() || area <= 0.0 {
                    continue;
                }
                let want = ((vol as f64 / area * self.parcels[k].area_m2) as i64 - self.parcels[k].cont_m3).clamp(0, vol / 2);
                let (mut got, mut got_arc) = (0i64, 0i64);
                for (i, &j) in donors.iter().enumerate() {
                    let v = if i + 1 == donors.len() { (want - got).min(self.parcels[j].cont_m3) } else { share_of(want, self.parcels[j].cont_m3, vol) };
                    if v > 0 {
                        got_arc += self.parcels[j].take_crust(v);
                        got += v;
                    }
                }
                let q = &mut self.parcels[k];
                q.cont_m3 += got;
                q.arc_m3 += got_arc;
                q.kind = Kind::Continent;
                q.plate = pl;
                q.suture = true;
                self.ledger.closed_m2 += q.area_m2;
            }
        }
        if dead.iter().any(|&d| d) {
            let mut k = 0;
            self.parcels.retain(|_| {
                let keep = !dead[k];
                k += 1;
                keep
            });
        }
        self.raster();
    }

    /// GLOBE LAND v17 (`Land::basin_shorten`): a sea shut inside its plate's continent closes by shortening. Continental crust is
    /// conserved in volume and the continent keeps its area (a collision shortens and thickens the crust; it does not make map): the
    /// plate's continental parcel nearest the shut sea that stands on open sea (an ocean parcel that is not itself shutting within 1.3 of
    /// its spacing, the coast the shortened orogen's far side has) moves onto the sea's place with its own crust and sediment, and the
    /// sea parcel's crust (a stretched margin's) and sediment go with it; the sea parcel goes. Returns the seas with no such coast within
    /// `OROGEN_M` (they close as v14 did) and which parcels are to go (the caller removes them after it has closed the rest).
    fn shorten_parcels(&mut self, ks: &[(usize, u16)]) -> (Vec<(usize, u16)>, Vec<bool>) {
        let r = self.facts.radius_m;
        let mut pts: Vec<V3> = self.parcels.iter().map(|q| q.p).collect();
        let hash = Hash::of(&pts, OROGEN_M / r);
        let n = self.parcels.len();
        let mut shut = vec![false; n];
        for &(k, _) in ks {
            if self.parcels[k].kind == Kind::Ocean {
                shut[k] = true;
            }
        }
        let mut done = vec![false; n];
        let mut dead = vec![false; n];
        let mut rest: Vec<(usize, u16)> = Vec::new();
        let mut order: Vec<(usize, u16)> = ks.to_vec();
        order.sort_unstable();
        for &(k, pl) in &order {
            if done[k] || self.parcels[k].kind != Kind::Ocean {
                continue;
            }
            done[k] = true;
            let mut cand: Vec<usize> = hash
                .within(&pts, pts[k], OROGEN_M / r)
                .into_iter()
                .map(|j| j as usize)
                .filter(|&j| self.parcels[j].kind == Kind::Continent && self.parcels[j].plate == pl && !done[j])
                .filter(|&j| {
                    let la = self.parcels[j].area_m2.sqrt() / r;
                    hash.within(&pts, pts[j], 1.3 * la).into_iter().map(|m| m as usize).any(|m| self.parcels[m].kind == Kind::Ocean && !shut[m] && !dead[m])
                })
                .collect();
            cand.sort_by(|&x, &y| angle(pts[x], pts[k]).total_cmp(&angle(pts[y], pts[k])).then(x.cmp(&y)));
            let Some(&j) = cand.first() else {
                self.trace.v17_short_nocoast_m2 += self.parcels[k].area_m2;
                rest.push((k, pl));
                continue;
            };
            done[j] = true;
            dead[k] = true;
            let sea = self.parcels[k];
            self.trace.v17_short_sea_m2 += sea.area_m2;
            self.trace.v17_short_moved_m2 += self.parcels[j].area_m2;
            let q = &mut self.parcels[j];
            q.p = sea.p;
            q.cont_m3 += sea.cont_m3;
            q.arc_m3 += sea.arc_m3;
            q.sed_m3 += sea.sed_m3;
            q.sed_arc_m3 += sea.sed_arc_m3;
            q.suture = true;
            pts[j] = sea.p;
        }
        (rest, dead)
    }

    /// The connected continental cells now (any plate; edge and corner neighbours): each cell's group (u32::MAX: not
    /// continental) and each group's solid angle, sr.
    fn continent_groups(&self) -> (Vec<u32>, Vec<f64>) {
        let nc = self.grid.centre.len();
        let cont: Vec<bool> = self.owner.iter().map(|&k| self.parcels[k as usize].kind == Kind::Continent).collect();
        let mut grp = vec![u32::MAX; nc];
        let mut area: Vec<f64> = Vec::new();
        for c0 in 0..nc {
            if !cont[c0] || grp[c0] != u32::MAX {
                continue;
            }
            let id = area.len() as u32;
            grp[c0] = id;
            let mut st = vec![c0];
            let mut a = 0.0;
            while let Some(c) = st.pop() {
                a += self.grid.sr[c];
                for &n in &self.grid.near[c] {
                    let n = n as usize;
                    if cont[n] && grp[n] == u32::MAX {
                        grp[n] = id;
                        st.push(n);
                    }
                }
            }
            area.push(a);
        }
        (grp, area)
    }

    /// The mantle under the continents warms over `dt` Myr (Coltice et al. 2007, 2009; `COLTICE_EXCESS_K`,
    /// `warm_tau_myr`): each grid cell's excess tends to 100 K x (the share of the surface its continent covers) / 0.30
    /// under a continent and to 0 elsewhere. The mantle is the grid's frame: a continent that moves off leaves its warm
    /// mantle behind, and that cools.
    pub fn warm(&mut self, dt: f64) {
        let (grp, area) = self.continent_groups();
        let k = 1.0 - (-dt / warm_tau_myr()).exp();
        let whole = 4.0 * std::f64::consts::PI;
        for (c, t) in self.mantle_k.iter_mut().enumerate() {
            let eq = if grp[c] == u32::MAX { 0.0 } else { COLTICE_EXCESS_K * area[grp[c] as usize] / whole / COLTICE_COVER };
            *t += (eq - *t) * k;
        }
    }

    /// A continent whose mantle has warmed past melting rifts (Gurnis 1988: "Continental plates aggregate over cold
    /// downwellings and inhibit subduction and mantle cooling; the mantle overheats and fragments the continent under
    /// tension"; `MELT_EXCESS_K`). The continent's plate breaks near the great circle through the middle of the melting
    /// mantle that cuts the least continent (`RIFT_TRIES`), along its weakest cells (warm mantle, sutures), where the melting mantle under it covers at least `PIECE_M2`
    /// and each side keeps at least `PIECE_M2` of continent; the side with less continent becomes a new plate. A rift
    /// stands only where the two sides then part within `HEAD_ON` of head-on along at least half of its cut (the warm
    /// mantle's push, `drive`, parts them); a continent already parting from another plate's continent does not rift again
    /// until they are apart. Returns whether any continent rifted.
    pub fn rift(&mut self) -> bool {
        let nc = self.grid.centre.len();
        let r = self.facts.radius_m;
        let r2 = r * r;
        let plate: Vec<u16> = self.owner.iter().map(|&k| self.parcels[k as usize].plate).collect();
        let cont: Vec<bool> = self.owner.iter().map(|&k| self.parcels[k as usize].kind == Kind::Continent).collect();
        if !(0..nc).any(|c| cont[c] && self.mantle_k[c] >= MELT_EXCESS_K) {
            return false;
        }
        // each plate's continents: connected continental cells of one plate
        let mut comp = vec![u32::MAX; nc];
        let mut comps: Vec<(u16, Vec<usize>)> = Vec::new();
        for c0 in 0..nc {
            if !cont[c0] || comp[c0] != u32::MAX {
                continue;
            }
            let id = comps.len() as u32;
            comp[c0] = id;
            let mut st = vec![c0];
            let mut cells = Vec::new();
            while let Some(c) = st.pop() {
                cells.push(c);
                for &n in &self.grid.near[c] {
                    let n = n as usize;
                    if cont[n] && comp[n] == u32::MAX && plate[n] == plate[c0] {
                        comp[n] = id;
                        st.push(n);
                    }
                }
            }
            cells.sort();
            comps.push((plate[c0], cells));
        }
        let mut cuts: Vec<(usize, V3)> = Vec::new();
        'each: for (k, (pl, cells)) in comps.iter().enumerate() {
            let hot: Vec<usize> = cells.iter().copied().filter(|&c| self.mantle_k[c] >= MELT_EXCESS_K).collect();
            if hot.iter().map(|&c| self.grid.sr[c] * r2).sum::<f64>() < PIECE_M2 {
                continue;
            }
            // already parting from another plate's continent: the rift is open
            for &c in cells {
                for &n in &self.grid.near[c] {
                    let n = n as usize;
                    if cont[n] && plate[n] != *pl {
                        let (v, head) = self.closing(*pl, plate[n], self.grid.centre[c], self.grid.centre[n]);
                        if v < 0.0 && head {
                            continue 'each;
                        }
                    }
                }
            }
            let mut h = [0.0f64; 3];
            for &c in &hot {
                h = add(h, self.grid.centre[c], self.grid.sr[c] * self.mantle_k[c]);
            }
            let h = norm(h);
            let e1 = norm(cross(h, if h[2].abs() < 0.9 { [0.0, 0.0, 1.0] } else { [1.0, 0.0, 0.0] }));
            let e2 = cross(h, e1);
            let mut best: Option<(f64, V3)> = None;
            for t in 0..RIFT_TRIES {
                let phi = t as f64 * std::f64::consts::PI / RIFT_TRIES as f64;
                let nrm = add([e1[0] * phi.cos(), e1[1] * phi.cos(), e1[2] * phi.cos()], e2, phi.sin());
                let side = |c: usize| dot(self.grid.centre[c], nrm) >= 0.0;
                let (mut a0, mut a1, mut cut) = (0.0, 0.0, 0.0);
                for &c in cells {
                    if side(c) {
                        a0 += self.grid.sr[c] * r2;
                    } else {
                        a1 += self.grid.sr[c] * r2;
                    }
                    for &n in self.grid.near[c].iter().take(4) {
                        let n = n as usize;
                        if n > c && comp[n] == k as u32 && side(n) != side(c) {
                            cut += self.grid.sr[c].sqrt() * r;
                        }
                    }
                }
                if a0 < PIECE_M2 || a1 < PIECE_M2 || cut < WEAK_ZONE_KM * 1.0e3 {
                    continue;
                }
                if best.is_none_or(|b| cut < b.0) {
                    best = Some((cut, if a0 >= a1 { nrm } else { [-nrm[0], -nrm[1], -nrm[2]] }));
                }
            }
            if let Some((_, nrm)) = best {
                cuts.push((k, nrm));
            }
        }
        if cuts.is_empty() {
            return false;
        }
        // the plate breaks along the weakest line near that great circle: a watershed over the continent's cells from
        // the far halves of its two sides, where a cell's weakness is its mantle's excess over melting's excess, doubled
        // on a suture (Wilson's cycle: "the present-day Atlantic Ocean mainly opened along a former suture", Buiter &
        // Torsvik 2013, `globe-v5.md` 5; a suture weakens only where the mantle under it is warm), plus a quarter for
        // lying on the great circle (so that where nothing is weak the cut stays near it). The two sides grow into the
        // continent weakest-last and meet along the weakest cells. judgment: the doubling, the quarter, the far halves. The plate's other cells go with the side of the
        // continent nearest them (breadth first over the plate). The side with less continent is the new plate.
        // Version 4 cut along the great circle itself: straight rift edges across whole continents
        let mut news: Vec<(usize, u16, u16)> = Vec::new();
        for &(k, nrm) in &cuts {
            let pl = comps[k].0;
            if news.iter().any(|x| x.1 == pl) {
                continue;
            }
            let cells = &comps[k].1;
            let far = cells.iter().map(|&c| dot(self.grid.centre[c], nrm).abs()).fold(0.0f64, f64::max).max(1e-9);
            let (far0, far1) = cells.iter().fold((0.0f64, 0.0f64), |a, &c| {
                let d = dot(self.grid.centre[c], nrm);
                if d >= 0.0 { (a.0.max(d), a.1) } else { (a.0, a.1.max(-d)) }
            });
            let weak = |c: usize| -> f64 {
                let q = &self.parcels[self.owner[c] as usize];
                let h = self.mantle_k[c].max(0.0) / MELT_EXCESS_K;
                h * if q.suture { 2.0 } else { 1.0 } + 0.25 * (1.0 - dot(self.grid.centre[c], nrm).abs() / far)
            };
            // side of each cell of the plate: 0 the side `nrm` faces (more continent), 1 the other, 2 none yet
            let mut side = vec![2u8; nc];
            let mut heap: std::collections::BinaryHeap<std::cmp::Reverse<(u64, usize)>> = std::collections::BinaryHeap::new();
            let key = |w: f64| (w * 1.0e9) as u64;
            for &c in cells {
                let d = dot(self.grid.centre[c], nrm);
                if d >= 0.5 * far0 && d > 0.0 {
                    side[c] = 0;
                } else if -d >= 0.5 * far1 && d < 0.0 {
                    side[c] = 1;
                } else {
                    continue;
                }
                heap.push(std::cmp::Reverse((key(weak(c)), c)));
            }
            while let Some(std::cmp::Reverse((_, c))) = heap.pop() {
                for &n in self.grid.near[c].iter().take(4) {
                    let n = n as usize;
                    if comp[n] == k as u32 && side[n] == 2 {
                        side[n] = side[c];
                        heap.push(std::cmp::Reverse((key(weak(n)), n)));
                    }
                }
            }
            // the rest of the plate: breadth first from the continent
            let mut q: VecDeque<usize> = cells.iter().copied().filter(|&c| side[c] != 2).collect();
            while let Some(c) = q.pop_front() {
                for &n in self.grid.near[c].iter().take(4) {
                    let n = n as usize;
                    if side[n] == 2 && plate[n] == pl {
                        side[n] = side[c];
                        q.push_back(n);
                    }
                }
            }
            let id = self.plates.len() as u16;
            self.plates.push(Plate { seed_at: [-nrm[0], -nrm[1], -nrm[2]], pole: [0.0, 0.0, 1.0], omega: 0.0 });
            let grid = &self.grid;
            let to: Vec<bool> = par_map(self.parcels.len(), |i| {
                let q = &self.parcels[i];
                if q.plate != pl {
                    return false;
                }
                let c = grid.cell_of(q.p);
                match side[c] {
                    1 => true,
                    0 => false,
                    _ => dot(q.p, nrm) < 0.0,
                }
            });
            for (q, t) in self.parcels.iter_mut().zip(to) {
                if t {
                    q.plate = id;
                }
            }
            news.push((k, pl, id));
        }
        self.raster();
        self.plates_whole();
        self.drive();
        // keep each rift only where its sides part
        let plate: Vec<u16> = self.owner.iter().map(|&k| self.parcels[k as usize].plate).collect();
        let mut undone = false;
        let mut stood = false;
        for &(k, pl, id) in &news {
            let (mut open, mut cut) = (0usize, 0usize);
            for &c in &comps[k].1 {
                for &n in self.grid.near[c].iter().take(4) {
                    let n = n as usize;
                    let (a, b) = (plate[c], plate[n]);
                    if comp[n] == k as u32 && a != b && (a == pl || a == id) && (b == pl || b == id) {
                        cut += 1;
                        let (v, head) = self.closing(a, b, self.grid.centre[c], self.grid.centre[n]);
                        if v < 0.0 && head {
                            open += 1;
                        }
                    }
                }
            }
            self.trace.rift_tried += 1;
            if cut == 0 || 2 * open < cut {
                self.trace.rift_undone += 1;
                for q in self.parcels.iter_mut() {
                    if q.plate == id {
                        q.plate = pl;
                    }
                }
                undone = true;
            } else {
                self.ledger.rifts += 1;
                self.trace.rift_pairs.push((pl, id));
                self.rifted.push((pl, id));
                stood = true;
            }
        }
        if undone {
            self.raster();
            self.plates_whole();
            self.drive();
        }
        stood
    }

    /// Where plates part: a grid cell far from every parcel gets new sea floor.
    fn part(&mut self) {
        let pts: Vec<V3> = self.parcels.iter().map(|q| q.p).collect();
        let r = self.facts.radius_m;
        let idx = Index::of(&self.grid, &pts);
        let e = self.epoch_of(self.now);
        let crust = self.facts.tect[e].crust_km * 1000.0;
        let this: &Globe = self;
        let parcels = &self.parcels;
        let grid = &self.grid;
        let gaps: Vec<Option<u16>> = par_map(grid.centre.len(), |c| {
            let p = grid.centre[c];
            let Some(k) = idx.nearest(grid, &pts, p) else {
                // nothing within two cells: a wide opening
                return Some(idx.nearest_far(grid, &pts, p).map(|k| parcels[k as usize].plate).unwrap_or(0));
            };
            let a = &parcels[k as usize];
            let la = a.area_m2.sqrt() / r;
            if angle(pts[k as usize], p) <= 0.8 * la {
                return None;
            }
            // a gap: new floor only where the plates open near head-on (a ridge); a gap between lattices sliding past
            // (a transform) or inside one plate is left to its nearest parcel
            let other = idx
                .within(grid, &pts, p, 2.0 * la)
                .into_iter()
                .filter(|&q| parcels[q as usize].plate != a.plate)
                .min_by(|&x, &y| angle(pts[x as usize], p).total_cmp(&angle(pts[y as usize], p)).then(x.cmp(&y)))?;
            let (v, head) = match this.across(&idx, &pts, p, a.plate, parcels[other as usize].plate, 2.0 * la) {
                Some((p0, p1)) => this.closing(a.plate, parcels[other as usize].plate, p0, p1),
                None => (0.0, false),
            };
            (v < 0.0 && head).then_some(a.plate)
        });
        for (c, gap) in gaps.into_iter().enumerate() {
            if let Some(plate) = gap {
                let a = self.grid.sr[c] * r * r;
                let mut q = Parcel { id: self.next_id, p: self.grid.centre[c], plate, kind: Kind::Ocean, area_m2: a, crust_m: crust, cont_m3: 0, sed_m3: 0, born: self.now, arc_m3: 0, sed_arc_m3: 0, suture: false, beta: 1.0, stretched_at: f64::NEG_INFINITY };
                self.next_id += 1;
                // a rift's first opening against a continent of its own plate is that continent stretched, not new floor:
                // the nearest unstretched continental parcel of the plate within `LINK` spacings and the new cell share
                // its crust at one thickness (T&S 2.7-2.8: wb hcb = w0 hcc), both now a stretched margin with beta =
                // the donor's thickness over the shared one (about 2 for cells of one size). judgment: one donor, one
                // cell (144-288 km at n = 64-32; Watts & Steckler 1981: oceanic basement 100-300 km seaward of the hinge)
                let la = a.sqrt() / r;
                // only where continent lies on the gap's other side too (a continent breaking up; a ridge that opens
                // against one coast with ocean across it is an ocean already open, whose margin was made when it broke)
                let breakup = idx.within(&self.grid, &pts, q.p, 2.0 * la).into_iter().any(|j| {
                    let d = &self.parcels[j as usize];
                    d.plate != plate && d.kind == Kind::Continent
                });
                self.trace.gap_cells += 1;
                if breakup {
                    self.trace.gap_breakup += 1;
                }
                // GLOBE LAND v9 (`Land::rift_zone`): at a breakup the rift zone's own crust fills the gap until breakup
                if self.land.rift_zone {
                    // GLOBE LAND v10 (`Land::slow_rift`): the continents across the gap (the rift's other side)
                    let across: Vec<u16> = if breakup && self.land.slow_rift {
                        let mut v: Vec<u16> = idx.within(&self.grid, &pts, q.p, 2.0 * la).into_iter().map(|j| &self.parcels[j as usize]).filter(|d| d.plate != plate && d.kind == Kind::Continent).map(|d| d.plate).collect();
                        v.sort_unstable();
                        v.dedup();
                        v
                    } else {
                        Vec::new()
                    };
                    if breakup && self.stretch_zone(&idx, &pts, &mut q, &across).is_some() {
                        self.trace.gap_stretched += 1;
                        self.ledger.stretched_m2 += a;
                    } else {
                        if breakup {
                            self.trace.gap_broken += 1;
                            // GLOBE LAND v10 (`Land::slow_rift`): the rift between this plate and the continent across broke
                            if !self.rifts_slow.is_empty() {
                                let other: Vec<u16> = idx.within(&self.grid, &pts, q.p, 2.0 * la).into_iter().map(|j| &self.parcels[j as usize]).filter(|d| d.plate != plate && d.kind == Kind::Continent).map(|d| d.plate).collect();
                                self.rift_broke(plate, &other);
                            }
                        }
                        self.made_m2 += a;
                    }
                    self.parcels.push(q);
                    continue;
                }
                let donor = if !breakup { None } else { idx
                    .within(&self.grid, &pts, q.p, LINK * la)
                    .into_iter()
                    .map(|j| j as usize)
                    .filter(|&j| {
                        let d = &self.parcels[j];
                        d.plate == plate && d.kind == Kind::Continent && d.beta <= 1.0 && d.cont_m3 > 0
                    })
                    .min_by(|&x, &y| angle(pts[x], q.p).total_cmp(&angle(pts[y], q.p)).then(x.cmp(&y))) };
                // GLOBE LAND v7 (`Land::rift_neck`): the rift stretches across the margin's width: the donor's landward
                // neighbour (the hinge) shares too, the three columns at Earth's rifted-margin profile (`NECK_CRUST_M`)
                let hinge = if !self.land.rift_neck { None } else { donor.and_then(|j| {
                    let dj = self.parcels[j].p;
                    let lj = self.parcels[j].area_m2.sqrt() / r;
                    idx.within(&self.grid, &pts, dj, LINK * lj)
                        .into_iter()
                        .map(|i| i as usize)
                        .filter(|&i| {
                            let h = &self.parcels[i];
                            i != j && h.plate == plate && h.kind == Kind::Continent && h.beta <= 1.0 && h.cont_m3 > 0 && angle(pts[i], q.p) > angle(dj, q.p)
                        })
                        .min_by(|&x, &y| angle(pts[x], dj).total_cmp(&angle(pts[y], dj)).then(x.cmp(&y)))
                }) };
                if let (Some(j), Some(i)) = (donor, hinge) {
                    let (hh0, hd0) = (self.parcels[i].thick_m(), self.parcels[j].thick_m());
                    let (ah, ad) = (self.parcels[i].area_m2, self.parcels[j].area_m2);
                    let vh = self.parcels[i].cont_m3;
                    let vd = self.parcels[j].cont_m3;
                    let arc_h = self.parcels[i].take_crust(vh);
                    let arc_d = self.parcels[j].take_crust(vd);
                    let (vol, arc) = (vh + vd, arc_h + arc_d);
                    // thicknesses in Earth's proportions, the pooled crust kept: s x (w_h a_h + w_d a_d + w_q a_q) = vol
                    let s = vol as f64 / (NECK_CRUST_M[0] * ah + NECK_CRUST_M[1] * ad + NECK_CRUST_M[2] * a);
                    let give_h = ((s * NECK_CRUST_M[0] * ah).round() as i64).clamp(0, vol);
                    let give_d = ((s * NECK_CRUST_M[1] * ad).round() as i64).clamp(0, vol - give_h);
                    let give_q = vol - give_h - give_d;
                    let arc_hh = share_of(give_h, arc, vol);
                    let arc_dd = share_of(give_d, arc - arc_hh, vol - give_h);
                    for (k, v, av, h0) in [(i, give_h, arc_hh, hh0), (j, give_d, arc_dd, hd0)] {
                        let pk = &mut self.parcels[k];
                        pk.cont_m3 = v;
                        pk.arc_m3 = av;
                        pk.beta = if v > 0 { (h0 / pk.thick_m()).max(1.0) } else { 1.0 };
                        pk.stretched_at = self.now;
                    }
                    q.kind = Kind::Continent;
                    q.cont_m3 = give_q;
                    q.arc_m3 = arc - arc_hh - arc_dd;
                    q.beta = if give_q > 0 { (hd0 / (give_q as f64 / a)).max(1.0) } else { 1.0 };
                    q.stretched_at = self.now;
                    self.ledger.stretched_m2 += a;
                    self.trace.gap_stretched += 1;
                } else if let Some(j) = donor {
                    // GLOBE LAND v10 (`Land::column_anchor`): the cell's crust and its compensation are the donor's
                    if let Some(&an) = self.anchor.get(&self.parcels[j].id) {
                        self.anchor.insert(q.id, an);
                    }
                    let d = &mut self.parcels[j];
                    let h0 = d.thick_m();
                    let h = d.cont_m3 as f64 / (d.area_m2 + a);
                    let give = (d.cont_m3 - (h * d.area_m2).round() as i64).clamp(0, d.cont_m3);
                    let arc = d.take_crust(give);
                    let beta = if h > 0.0 { h0 / h } else { 1.0 };
                    d.beta = beta;
                    d.stretched_at = self.now;
                    q.kind = Kind::Continent;
                    q.cont_m3 = give;
                    q.arc_m3 = arc;
                    q.beta = beta;
                    q.stretched_at = self.now;
                    self.ledger.stretched_m2 += a;
                    self.trace.gap_stretched += 1;
                } else {
                    self.made_m2 += a;
                }
                self.parcels.push(q);
            }
        }
    }

    /// Each grid cell's parcel: the nearest one.
    pub fn raster(&mut self) {
        let t = self.trace.on.then(std::time::Instant::now);
        self.raster_inner();
        if let Some(t) = t {
            self.trace.prof_s[1] += t.elapsed().as_secs_f64();
        }
    }

    fn raster_inner(&mut self) {
        let pts: Vec<V3> = self.parcels.iter().map(|q| q.p).collect();
        let idx = Index::of(&self.grid, &pts);
        let grid = &self.grid;
        self.owner = par_map(grid.centre.len(), |c| idx.nearest_far(grid, &pts, grid.centre[c]).unwrap_or(0));
        if self.land.cover_match {
            // GLOBE LAND v7: one parcel per cell where the lattice allows (`match_cover`)
            self.match_cover(&pts);
        }
        if self.land.raster_cover {
            // GLOBE LAND v4: the area each parcel covers on the map now
            let r2 = self.facts.radius_m * self.facts.radius_m;
            let mut cov: HashMap<u32, f64> = HashMap::new();
            for c in 0..self.owner.len() {
                *cov.entry(self.parcels[self.owner[c] as usize].id).or_insert(0.0) += self.grid.sr[c] * r2;
            }
            self.cover = cov;
        }
        if self.land.area_remap {
            // GLOBE LAND v8: the parcels' content remapped onto the cells by area (`remap`)
            let t = self.trace.on.then(std::time::Instant::now);
            self.remap(&pts);
            if let Some(t) = t {
                self.trace.prof_s[2] += t.elapsed().as_secs_f64();
            }
        }
    }

    /// Each cell's column height in the dry frame, m.
    fn dries(&self) -> Vec<f64> {
        let d = self.dries_local();
        if self.flex_m.len() == d.len() {
            // GLOBE LAND v7 (`Land::margin_flex`): the plate's flexure of its sediment loads
            return d.iter().zip(&self.flex_m).map(|(a, b)| a + b).collect();
        }
        d
    }

    /// Each cell's column height in the dry frame, every column compensated on its own (Airy), m.
    fn dries_local(&self) -> Vec<f64> {
        let land = &self.land;
        if self.remap_w.len() == self.owner.len() {
            // GLOBE LAND v8 (`Land::area_remap`): each cell's own remapped column
            let sup = self.support_m.len() == self.owner.len();
            return par_map(self.owner.len(), |c| self.cell_dry(c) + if sup { self.support_m[c] } else { 0.0 });
        }
        if land.hot_backarc || land.thermal || land.raster_cover || land.arc_root {
            if self.support_m.len() == self.owner.len() {
                return par_map(self.owner.len(), |c| self.dry_of(&self.parcels[self.owner[c] as usize]) + self.support_m[c]);
            }
            return par_map(self.owner.len(), |c| self.dry_of(&self.parcels[self.owner[c] as usize]));
        }
        if self.support_m.len() == self.owner.len() {
            return par_map(self.owner.len(), |c| self.parcels[self.owner[c] as usize].dry_m_with(self.now, land) + self.support_m[c]);
        }
        par_map(self.owner.len(), |c| self.parcels[self.owner[c] as usize].dry_m_with(self.now, land))
    }

    /// The sea's level: the water on every column under it is the world's. The columns sorted by height, the water
    /// under a level s is rho_m/(rho_m - rho_w) x (s x the area under s - the sum of area x height under s), which is
    /// exact between two columns' heights: the level is solved there.
    pub fn solve_sea(&self) -> f64 {
        let r2 = self.facts.radius_m * self.facts.radius_m;
        let mut cols: Vec<(f64, f64)> = if self.land.margin_taper {
            // GLOBE LAND v6: the margins' tapers hold the sea too
            self.sea_columns()
        } else {
            let dry = self.dries();
            dry.iter().enumerate().map(|(c, &z)| (z, self.grid.sr[c] * r2)).collect()
        };
        cols.sort_by(|a, b| a.0.total_cmp(&b.0).then(a.1.total_cmp(&b.1)));
        let want = self.facts.water_m3 * (RHO_M - RHO_W) / RHO_M;
        let (mut sa, mut sz) = (0.0, 0.0);
        for j in 0..cols.len() {
            sa += cols[j].1;
            sz += cols[j].1 * cols[j].0;
            let s = (want + sz) / sa;
            if j + 1 == cols.len() || s <= cols[j + 1].0 {
                return s;
            }
        }
        0.0
    }

    /// The water standing on the columns under the sea's level, m3 (the sea's check).
    pub fn sea_water_m3(&self) -> f64 {
        let r2 = self.facts.radius_m * self.facts.radius_m;
        if self.land.margin_taper {
            return self.sea_columns().iter().map(|&(z, a)| if z < self.sea_m { a * RHO_M * (self.sea_m - z) / (RHO_M - RHO_W) } else { 0.0 }).sum();
        }
        self.dries().iter().enumerate().map(|(c, &z)| if z < self.sea_m { self.grid.sr[c] * r2 * RHO_M * (self.sea_m - z) / (RHO_M - RHO_W) } else { 0.0 }).sum()
    }

    /// The height of a dry-frame column against the sea, m (under the sea: the loaded floor's depth, negative).
    pub fn height_of(&self, dry: f64) -> f64 {
        if dry >= self.sea_m { dry - self.sea_m } else { -RHO_M * (self.sea_m - dry) / (RHO_M - RHO_W) }
    }

    /// The height of each grid cell against the sea, m.
    pub fn heights(&self) -> Vec<f64> {
        self.dries().into_iter().map(|d| self.height_of(d)).collect()
    }

    /// The land wears down; what it loses is laid under the nearest sea.
    fn wear(&mut self, dt: f64) {
        let h = self.heights();
        let nc = self.grid.centre.len();
        // the nearest sea cell of every cell, first over its own plate (judgment: a river lays its load on its own plate's
        // margin, which does not go down; only a plate with no sea of its own sends it to the nearest sea of any plate)
        let plate_of: Vec<u16> = self.owner.iter().map(|&k| self.parcels[k as usize].plate).collect();
        let bfs = |same: bool| {
            let mut sea_of = vec![u32::MAX; nc];
            let mut q = VecDeque::new();
            for c in 0..nc {
                if h[c] < 0.0 {
                    sea_of[c] = c as u32;
                    q.push_back(c);
                }
            }
            while let Some(c) = q.pop_front() {
                for &n in &self.grid.near[c] {
                    if sea_of[n as usize] == u32::MAX && (!same || plate_of[n as usize] == plate_of[c]) {
                        sea_of[n as usize] = sea_of[c];
                        q.push_back(n as usize);
                    }
                }
            }
            sea_of
        };
        let mut tree: Option<(Vec<u32>, Vec<f64>)> = None;
        let mut zgrade: Option<Vec<f64>> = None;
        let sea_of: Vec<u32> = if self.land.graded_plain {
            let (m, d, x) = self.river_tree(&h);
            if self.land.concave_plain {
                zgrade = Some(self.concave_profile(&d, &x, &h));
            }
            tree = Some((d, x));
            if self.land.plain_fix {
                // GLOBE LAND v19 (`Land::plain_fix`): the plain is laid along the river (the tree), but the load that reaches the coast is spread along it,
                // to the nearest sea of the cell's own plate as before v7, not stacked on the one cell the river's flood entered by
                let own = bfs(true);
                let any = bfs(false);
                (0..nc).map(|c| if own[c] != u32::MAX { own[c] } else { any[c] }).collect()
            } else {
                m
            }
        } else if self.land.river_route {
            // GLOBE LAND v7 (`Land::river_route`): each land cell's load goes where its water goes (`river_mouths`)
            self.river_mouths(&h)
        } else {
            let own = bfs(true);
            let any = bfs(false);
            (0..nc).map(|c| if own[c] != u32::MAX { own[c] } else { any[c] }).collect()
        };
        // each land cell's parcel loses Ahnert's share of its height (once per parcel, however many cells it owns)
        let mut done = vec![false; self.parcels.len()];
        let mut moves: Vec<(usize, usize, i64)> = Vec::new();
        let mut srcs: Vec<usize> = Vec::new();
        let mut planes: Vec<(usize, usize, i64)> = Vec::new();
        for c in 0..nc {
            let k = self.owner[c] as usize;
            if h[c] <= 0.0 || done[k] || sea_of[c] == u32::MAX {
                continue;
            }
            done[k] = true;
            let q = &self.parcels[k];
            // judgment: a cell's relief is its height over the lowest of its neighbours (the sea's level where one is sea)
            // GLOBE LAND v2 (`Land::relief_by_height`): Earth's own 20-km relief for a cell of its height, with
            // Montgomery & Brandon's threshold (`wear_relief_m`)
            let relief = if self.land.relief_by_height {
                wear_relief_m(h[c])
            } else {
                let low = self.grid.near[c].iter().map(|&n| h[n as usize].max(0.0)).fold(f64::MAX, f64::min);
                (h[c] - low).max(0.0)
            };
            // metres of rock off its top this step
            let d = if self.land.ahnert_intercept {
                // GLOBE LAND v2: Ahnert's printed fit with its intercept (`AHNERT_INTERCEPT_M_MYR`)
                (AHNERT_PER_MYR * relief - AHNERT_INTERCEPT_M_MYR).max(0.0) * long_term_share() * dt
            } else {
                AHNERT_PER_MYR * long_term_share() * relief * dt
            };
            let vol = ((d * self.area_of(q)).round() as i64).min(q.cont_m3 + q.sed_m3).max(0);
            let to = self.owner[sea_of[c] as usize] as usize;
            if vol > 0 && to != k {
                moves.push((k, sea_of[c] as usize, vol));
                srcs.push(c);
            }
            // GLOBE LAND v5 (`Land::shelf`): a coast cell within the sea's swing is planed toward the shelf
            if self.land.shelf && h[c] < SWING_M && self.grid.near[c].iter().take(4).any(|&n| h[n as usize] < 0.0) && to != k {
                let a = self.area_of(q);
                let fill_dry = self.sea_m - SHELF_FILL_M * (RHO_M - RHO_W) / RHO_M;
                let z = self.dry_flex(q, c) - d * (RHO_M - RHO_C) / RHO_M;
                let share = (PLANE_M_MYR * dt / a.sqrt()).min(1.0);
                let left = q.cont_m3 + q.sed_m3 - vol;
                let p = ((share * (z - fill_dry).max(0.0) * RHO_M / (RHO_M - RHO_C) * a).round() as i64).clamp(0, left.max(0));
                if p > 0 {
                    planes.push((k, sea_of[c] as usize, p));
                }
            }
        }
        // the planed land joins its coast's load (`ledger.planed_m3`, not `worn_m3`)
        let planed: i64 = planes.iter().map(|x| x.2).sum();
        // the load leaves the land; each coast's sea cell gathers what its rivers bring (sea cell, volume, arc-made part)
        let mut load: std::collections::BTreeMap<u32, (i64, i64)> = std::collections::BTreeMap::new();
        for (mi, (k, c, vol)) in moves.into_iter().enumerate() {
            let vol = vol.min(self.parcels[k].cont_m3 + self.parcels[k].sed_m3);
            let from_sed = vol.min(self.parcels[k].sed_m3);
            let mut arc = self.parcels[k].take_sed(from_sed);
            if self.watch == Some(self.parcels[k].id) {
                self.watched[0] += from_sed;
                self.watched[1] += vol - from_sed;
            }
            arc += self.parcels[k].take_crust(vol - from_sed);
            self.trace.wear_sed_m3 += from_sed as f64;
            self.trace.wear_crust_m3 += (vol - from_sed) as f64;
            self.acct_gross("wear out crust", self.parcels[k].id, vol - from_sed);
            self.acct_gross("wear out sed", self.parcels[k].id, from_sed);
            // GLOBE LAND v12 (`Land::graded_plain`): the river lays its load on the land it crosses up to the graded profile
            let (mut dep, mut dep_arc) = (0i64, 0i64);
            // GLOBE LAND v19 (`Land::plain_fix`): a river's plain keeps no more than `plain_keep()` of its load; the rest goes on to the coast
            let cap = if self.land.plain_fix { (vol as f64 * self.land.keep()).round() as i64 } else { vol };
            if let Some((down, dist)) = &tree {
                let mut n = down[srcs[mi]] as usize;
                while dep < cap && n < nc && h[n] >= 0.0 && down[n] as usize != n {
                    let kk = self.owner[n] as usize;
                    if self.parcels[kk].kind == Kind::Continent {
                        let area = self.area_of(&self.parcels[kk]);
                        let z = self.dry_flex(&self.parcels[kk], n);
                        let fill_dry = self.sea_m + zgrade.as_ref().map(|z| z[n]).unwrap_or(PLAIN_SLOPE * dist[n]);
                        let room = if self.land.porous_sed {
                            let s0 = self.parcels[kk].sed_m3 as f64 / area;
                            let base = z - porous_sed_dry_m(s0);
                            if fill_dry > z { ((porous_sed_of_dry(fill_dry - base) - s0) * area).max(0.0) as i64 } else { 0 }
                        } else {
                            ((fill_dry - z) / ((RHO_M - RHO_S) / RHO_M) * area).max(0.0) as i64
                        };
                        let v = room.min(cap - dep);
                        if v > 0 {
                            let a = share_of(v, arc - dep_arc, vol - dep);
                            self.parcels[kk].sed_m3 += v;
                            self.parcels[kk].sed_arc_m3 += a;
                            dep += v;
                            dep_arc += a;
                            self.trace.laid_graded_m3 += v as f64;
                            if h[n] < 150.0 {
                                self.trace.v19_gp_coastal_m3 += v as f64;
                            }
                            let km = dist[n] * 1.0e-3;
                            self.trace.graded_by_km[if km < 100.0 { 0 } else if km < 300.0 { 1 } else if km < 1000.0 { 2 } else if km < 2000.0 { 3 } else { 4 }] += v as f64;
                        }
                    }
                    n = down[n] as usize;
                }
            }
            if self.land.plain_fix && dep >= cap && cap < vol {
                self.trace.v19_fix_sent_m3 += (vol - cap) as f64;
            }
            let e = load.entry(c as u32).or_insert((0, 0));
            e.0 += vol - dep;
            e.1 += arc - dep_arc;
            self.trace.coast_load_m3 += (vol - dep) as f64;
            self.ledger.worn_m3 += i128::from(vol);
        }
        // GLOBE LAND v19 (diagnostics): what the plain's deposits did to the shelf (cells at -200..0 m before them)
        if self.trace.on && tree.is_some() {
            let h2 = self.heights();
            let r2 = self.facts.radius_m * self.facts.radius_m;
            for c in 0..nc {
                let a = self.grid.sr[c] * r2;
                if h[c] < 0.0 && h[c] >= -200.0 {
                    self.trace.v19_shelf_m2 += a;
                    if h2[c] >= 0.0 {
                        self.trace.v19_flip_m2 += a;
                    }
                }
                if h[c] < 0.0 && h2[c] > h[c] + 0.5 {
                    self.trace.v19_raise_m2 += a;
                }
            }
        }
        for (k, c, vol) in planes {
            let vol = vol.min(self.parcels[k].cont_m3 + self.parcels[k].sed_m3);
            let from_sed = vol.min(self.parcels[k].sed_m3);
            let mut arc = self.parcels[k].take_sed(from_sed);
            arc += self.parcels[k].take_crust(vol - from_sed);
            let e = load.entry(c as u32).or_insert((0, 0));
            e.0 += vol;
            e.1 += arc;
            self.ledger.planed_m3 += i128::from(vol);
        }
        let _ = planed;
        // version 6: the load fills the sea under the coast to the shelf's mean depth (`SHELF_FILL_M`) and only then goes
        // farther out, cell by cell from the coast over its plate's sea (the shelf builds out as far as its supply
        // reaches: T&S 2.10's basin "covered with sediments ... to sea level"). Version 5 laid it all on the one nearest
        // sea parcel, which piled it without limit. In the dry frame a sediment column of s stands s (rho_m - rho_s) /
        // rho_m, and the fill level is the sea's less the fill depth unloaded of its water.
        // GLOBE LAND: the share of each coast's load that bypasses its shelf and settles on the deep floor
        // (`Land::deep_rain`, `deep_rain`), taken off before the shelf is filled
        if self.land.deep_rain && !load.is_empty() {
            let mut deep = (0i64, 0i64);
            for (vol, arc) in load.values_mut() {
                // GLOBE LAND v8 (`Land::deep_flux`): the measured flux share
                let d = (*vol as f64 * if self.land.deep_flux { DEEP_FLUX_SHARE } else { DEEP_SHARE }).round() as i64;
                let a = share_of(d, *arc, *vol);
                *vol -= d;
                *arc -= a;
                deep.0 += d;
                deep.1 += a;
            }
            self.deep_rain(&h, deep.0, deep.1);
        }
        let fill_dry = self.sea_m - SHELF_FILL_M * (RHO_M - RHO_W) / RHO_M;
        let per_m3 = (RHO_M - RHO_S) / RHO_M;
        let mut dry: HashMap<usize, f64> = HashMap::new();
        let mut seen = vec![u32::MAX; nc];
        for (stamp, (&c0, &(vol, arc))) in load.iter().enumerate() {
            let pl = plate_of[c0 as usize];
            let (mut left, mut arc_left) = (vol, arc);
            let mut q = VecDeque::from([c0 as usize]);
            seen[c0 as usize] = stamp as u32;
            let mut last = self.owner[c0 as usize] as usize;
            while let Some(c) = q.pop_front() {
                if left <= 0 {
                    break;
                }
                let k = self.owner[c] as usize;
                last = k;
                let z = *dry.entry(k).or_insert_with(|| self.dry_flex(&self.parcels[k], c));
                // GLOBE LAND v7 (`Land::coastal_plain`): the river's own sea cell over continental crust aggrades to its
                // coastal plain's graded level (`plain_m`), a shoreline built out, before the load goes farther out
                let fill_dry = if self.land.coastal_plain && c == c0 as usize && self.parcels[k].kind == Kind::Continent {
                    self.sea_m + plain_m(self.grid.sr[c].sqrt() * self.facts.radius_m)
                } else {
                    fill_dry
                };
                let room = if self.land.porous_sed {
                    // GLOBE LAND: the sediment that brings the column to the fill level under the porous law
                    let s0 = self.parcels[k].sed_m3 as f64 / self.area_of(&self.parcels[k]);
                    let base = z - porous_sed_dry_m(s0);
                    if fill_dry > z { ((porous_sed_of_dry(fill_dry - base) - s0) * self.area_of(&self.parcels[k])).max(0.0) as i64 } else { 0 }
                } else {
                    ((fill_dry - z) / per_m3 * self.area_of(&self.parcels[k])).max(0.0) as i64
                };
                let v = room.min(left);
                if v > 0 {
                    let a = share_of(v, arc_left, left);
                    if self.trace.on {
                        // GLOBE LAND v8 (diagnostics): where the load is laid
                        if self.parcels[k].kind == Kind::Continent {
                            self.trace.laid_cont_m3 += v as f64;
                        } else {
                            self.trace.laid_ocean_m3 += v as f64;
                            let pl = self.parcels[k].plate;
                            if self.grid.ring2[c].iter().any(|&n| plate_of[n as usize] != pl) {
                                self.trace.laid_edge_m3 += v as f64;
                            }
                        }
                    }
                    self.parcels[k].sed_m3 += v;
                    if self.watch == Some(self.parcels[k].id) {
                        self.watched[2] += v;
                    }
                    self.parcels[k].sed_arc_m3 += a;
                    let dz = if self.land.porous_sed {
                        let s0 = (self.parcels[k].sed_m3 as f64 / self.area_of(&self.parcels[k])) - v as f64 / self.area_of(&self.parcels[k]);
                        porous_sed_dry_m(self.parcels[k].sed_m3 as f64 / self.area_of(&self.parcels[k])) - porous_sed_dry_m(s0)
                    } else {
                        v as f64 / self.area_of(&self.parcels[k]) * per_m3
                    };
                    dry.insert(k, z + dz);
                    left -= v;
                    arc_left -= a;
                }
                for &n in &self.grid.near[c] {
                    let n = n as usize;
                    if seen[n] != stamp as u32 && h[n] < 0.0 && plate_of[n] == pl {
                        seen[n] = stamp as u32;
                        q.push_back(n);
                    }
                }
            }
            // the plate's whole sea is full to the shelf: the rest lies where the walk ended
            if left > 0 {
                if self.trace.on {
                    self.trace.laid_end_m3 += left as f64;
                }
                self.parcels[last].sed_m3 += left;
                if self.watch == Some(self.parcels[last].id) {
                    self.watched[2] += left;
                }
                self.parcels[last].sed_arc_m3 += arc_left;
                dry.insert(last, self.dry_of(&self.parcels[last]));
            }
        }
    }

    /// The sea floor's area by age now: `bins` bins of `width` Myr (the last takes everything older), m2.
    pub fn age_area(&self, width: f64, bins: usize) -> Vec<f64> {
        let r2 = self.facts.radius_m * self.facts.radius_m;
        let mut v = vec![0.0; bins];
        for (c, &k) in self.owner.iter().enumerate() {
            let q = &self.parcels[k as usize];
            if q.kind == Kind::Ocean {
                let b = (((self.now - q.born).max(0.0) / width) as usize).min(bins - 1);
                v[b] += self.grid.sr[c] * r2;
            }
        }
        v
    }

    /// The floor's age at quantiles of its area, Myr.
    pub fn age_quantiles(&self, qs: &[f64]) -> Vec<f64> {
        let mut ages: Vec<(f64, f64)> = self.owner.iter().enumerate().filter_map(|(c, &k)| {
            let q = &self.parcels[k as usize];
            (q.kind == Kind::Ocean).then(|| (self.now - q.born, self.grid.sr[c]))
        }).collect();
        ages.sort_by(|a, b| a.0.total_cmp(&b.0));
        let tot: f64 = ages.iter().map(|a| a.1).sum();
        qs.iter()
            .map(|&q| {
                let mut acc = 0.0;
                for &(t, w) in &ages {
                    acc += w;
                    if acc >= q * tot {
                        return t;
                    }
                }
                ages.last().map(|a| a.0).unwrap_or(0.0)
            })
            .collect()
    }

    fn record(&mut self, made_km2_yr: f64, span_myr: f64) {
        let h = self.heights();
        let r2 = self.facts.radius_m * self.facts.radius_m;
        let (mut land, mut tot, mut dep, mut sea_a, mut lh, mut cont_a) = (0.0, 0.0, 0.0, 0.0, 0.0, 0.0);
        let (mut shelf_a, mut cont_dry, mut cont_h) = (0.0, 0.0, 0.0);
        let margins = self.margins_of(&h);
        for c in 0..h.len() {
            let a = self.grid.sr[c] * r2;
            tot += a;
            if self.parcels[self.owner[c] as usize].kind == Kind::Continent {
                cont_a += a;
                cont_h += a * h[c];
                if h[c] >= 0.0 {
                    cont_dry += a;
                }
            }
            if margins[c] == Margin::Shelf {
                shelf_a += a;
            }
            if h[c] >= 0.0 {
                land += a;
                lh += a * h[c];
            } else {
                sea_a += a;
                dep += a * -h[c];
            }
        }
        let oldest = self.parcels.iter().filter(|q| q.kind == Kind::Ocean).map(|q| self.now - q.born).fold(0.0, f64::max);
        let thickest = self.parcels.iter().filter(|q| q.kind == Kind::Continent).map(|q| q.thick_m()).fold(0.0, f64::max);
        let qs = self.age_quantiles(&[0.5, 0.99]);
        let (cont, arc) = self.parcels.iter().fold((0i128, 0i128), |a, q| (a.0 + i128::from(q.cont_m3), a.1 + i128::from(q.arc_m3)));
        let (l, l0) = (self.ledger, self.epoch_ledger);
        let per_yr = |v: i128| v as f64 * 1.0e-9 / (span_myr * 1.0e6);
        let down = l.area_down_m2 - l0.area_down_m2;
        let e = self.rows.len();
        self.rows.push(Row {
            epoch: e,
            time_myr: self.now,
            sea_m: self.sea_m,
            land_share: land / tot,
            mean_ocean_depth_m: if sea_a > 0.0 { dep / sea_a } else { 0.0 },
            mean_land_m: if land > 0.0 { lh / land } else { 0.0 },
            oldest_floor_myr: oldest,
            median_floor_myr: qs[0],
            p99_floor_myr: qs[1],
            made_km2_yr,
            thickest_m: thickest,
            parcels: self.parcels.len(),
            cont_km3: cont as f64 * 1.0e-9,
            cont_arc_share: if cont > 0 { arc as f64 / cont as f64 } else { 0.0 },
            cont_area_share: cont_a / tot,
            worn_km3_yr: per_yr(l.worn_m3 - l0.worn_m3),
            sed_down_km3_yr: per_yr(l.sed_down_m3 - l0.sed_down_m3),
            accreted_km3_yr: per_yr(l.accreted_m3 - l0.accreted_m3),
            forearc_km3_yr: per_yr(l.forearc_m3 - l0.forearc_m3),
            arc_km3_yr: per_yr(l.arc_m3 - l0.arc_m3),
            down_km2_yr: down * 1.0e-6 / (span_myr * 1.0e6),
            down_age_myr: if down > 0.0 { (l.age_down_m2 - l0.age_down_m2) / down } else { 0.0 },
            trench_km: (l.trench_km_myr - l0.trench_km_myr) / span_myr,
            trench_line_km: (l.trench_line_km_myr - l0.trench_line_km_myr) / span_myr,
            plates: {
                let mut has = vec![false; self.plates.len()];
                for q in &self.parcels {
                    has[q.plate as usize] = true;
                }
                has.iter().filter(|&&h| h).count()
            },
            rms_mm_yr: self.rms_mm_yr(),
            shelf_share: shelf_a / tot,
            cont_dry_share: if cont_a > 0.0 { cont_dry / cont_a } else { 0.0 },
            mean_cont_m: if cont_a > 0.0 { cont_h / cont_a } else { 0.0 },
            initiations: l.initiations - l0.initiations,
            rifts: l.rifts - l0.rifts,
            warmest_k: (0..self.owner.len()).filter(|&c| self.parcels[self.owner[c] as usize].kind == Kind::Continent).map(|c| self.mantle_k[c]).fold(0.0, f64::max),
        });
    }

    /// Each cell's `Margin`, from the cells' heights (`heights`).
    pub fn margins_of(&self, h: &[f64]) -> Vec<Margin> {
        (0..h.len()).map(|c| self.margin_with(c, |k| h[k])).collect()
    }

    /// A cell's `Margin` now.
    pub fn margin(&self, c: usize) -> Margin {
        self.margin_with(c, |k| self.height_of(self.dry_of(&self.parcels[self.owner[k] as usize])))
    }

    fn margin_with(&self, c: usize, h: impl Fn(usize) -> f64) -> Margin {
        let z = h(c);
        if z >= 0.0 {
            Margin::Land
        } else if z >= -SHELF_BREAK_M {
            Margin::Shelf
        } else if self.grid.near[c].iter().any(|&n| h(n as usize) >= -SHELF_BREAK_M) {
            Margin::Slope
        } else {
            Margin::Deep
        }
    }

    /// The parcel standing at a point now.
    pub fn parcel_at(&self, p: V3) -> &Parcel {
        &self.parcels[self.owner[self.grid.cell_of(p)] as usize]
    }

    /// A continental parcel's place at a recorded time (the snapshots), if it existed then.
    pub fn place_then(&self, id: u32, snap: usize) -> Option<V3> {
        self.snaps.get(snap).and_then(|s| s.1.get(&id).copied())
    }

    /// Height against the sea at any point, m: the cells' heights weighed by nearness (smooth across faces).
    pub fn height_at(&self, heights: &[f64], hash: &Hash, p: V3) -> f64 {
        let s = self.grid.spacing();
        let (mut num, mut den) = (0.0, 0.0);
        for k in hash.within(&self.grid.centre, p, 1.5 * s) {
            let d = angle(self.grid.centre[k as usize], p) / (1.5 * s);
            let w = (1.0 - d * d).max(0.0).powi(2);
            num += w * heights[k as usize];
            den += w;
        }
        if den > 0.0 { num / den } else { heights[self.grid.cell_of(p)] }
    }

    /// A grid cell's column now: its kind, age, layers and where each came from (the coarse composition `Chem` turns
    /// into oxides).
    pub fn column(&self, c: usize) -> Column {
        let q = &self.parcels[self.owner[c] as usize];
        let t0 = -(EPOCHS as f64) * EPOCH_MYR - SPINUP_MYR;
        Column {
            kind: q.kind,
            age_myr: if q.kind == Kind::Ocean || q.born > t0 { self.now - q.born } else { self.now - t0 },
            floor_epoch: self.epoch_of(q.born),
            sed_m: q.sed_m(),
            sed_arc_share: if q.sed_m3 > 0 { q.sed_arc_m3 as f64 / q.sed_m3 as f64 } else { 0.0 },
            crust_m: q.thick_m(),
            crust_arc_share: if q.cont_m3 > 0 { q.arc_m3 as f64 / q.cont_m3 as f64 } else { 0.0 },
            floor_m: if q.kind == Kind::Ocean { q.crust_m } else { 0.0 },
            margin: self.margin(c),
            beta: q.beta,
        }
    }

    /// The column at a point now (its grid cell's).
    pub fn column_at(&self, p: V3) -> Column {
        self.column(self.grid.cell_of(p))
    }

    // ───────────────────────── the bake ─────────────────────────

    /// The run as bytes (`from_bytes` reads them back with the same facts).
    pub fn to_bytes(&self) -> Vec<u8> {
        let mut b = Vec::with_capacity(self.parcels.len() * 96 + (1 << 16));
        b.extend_from_slice(b"GLOBEV06");
        let u = |b: &mut Vec<u8>, v: u64| b.extend_from_slice(&v.to_le_bytes());
        let f = |b: &mut Vec<u8>, v: f64| b.extend_from_slice(&v.to_le_bytes());
        let i = |b: &mut Vec<u8>, v: i128| b.extend_from_slice(&v.to_le_bytes());
        u(&mut b, u64::from(MODEL_VERSION));
        u(&mut b, u64::from(self.seed));
        u(&mut b, self.grid.n as u64);
        u(&mut b, self.facts.digest());
        f(&mut b, self.now);
        f(&mut b, self.sea_m);
        for v in [self.down_m3, self.eroded_m3, self.arc_m3, self.book0, self.lost_m3] {
            i(&mut b, v);
        }
        u(&mut b, u64::from(self.next_id));
        f(&mut b, self.made_m2);
        u(&mut b, self.reorgs);
        u(&mut b, u64::from(self.driven) | u64::from(self.initiating) << 1);
        for l in [&self.ledger, &self.epoch_ledger] {
            for v in [l.worn_m3, l.sed_down_m3, l.accreted_m3, l.forearc_m3, l.arc_m3] {
                i(&mut b, v);
            }
            for v in [l.area_down_m2, l.age_down_m2, l.trench_km_myr, l.trench_line_km_myr] {
                f(&mut b, v);
            }
            u(&mut b, l.initiations);
            u(&mut b, l.doubles);
            u(&mut b, l.rifts);
            u(&mut b, l.welds);
            f(&mut b, l.closed_m2);
            f(&mut b, l.stretched_m2);
        }
        u(&mut b, self.plates.len() as u64);
        for p in &self.plates {
            for v in p.seed_at.iter().chain(&p.pole) {
                f(&mut b, *v);
            }
            f(&mut b, p.omega);
        }
        u(&mut b, self.parcels.len() as u64);
        for q in &self.parcels {
            u(&mut b, u64::from(q.id) | u64::from(q.plate) << 32 | u64::from(q.kind == Kind::Continent) << 48 | u64::from(q.suture) << 49);
            for v in q.p {
                f(&mut b, v);
            }
            for v in [q.area_m2, q.crust_m, q.born, q.beta, q.stretched_at] {
                f(&mut b, v);
            }
            for v in [q.cont_m3, q.sed_m3, q.arc_m3, q.sed_arc_m3] {
                u(&mut b, v as u64);
            }
        }
        u(&mut b, self.rows.len() as u64);
        for r in &self.rows {
            u(&mut b, r.epoch as u64);
            u(&mut b, r.parcels as u64);
            u(&mut b, r.initiations);
            u(&mut b, r.plates as u64);
            u(&mut b, r.rifts);
            for v in [
                r.time_myr, r.sea_m, r.land_share, r.mean_ocean_depth_m, r.mean_land_m, r.oldest_floor_myr, r.median_floor_myr, r.p99_floor_myr, r.made_km2_yr, r.thickest_m, r.cont_km3, r.cont_arc_share, r.cont_area_share, r.worn_km3_yr, r.sed_down_km3_yr, r.accreted_km3_yr, r.forearc_km3_yr, r.arc_km3_yr, r.down_km2_yr, r.down_age_myr, r.trench_km, r.rms_mm_yr, r.trench_line_km, r.warmest_k, r.shelf_share, r.cont_dry_share, r.mean_cont_m,
            ] {
                f(&mut b, v);
            }
        }
        u(&mut b, self.mantle_k.len() as u64);
        for &t in &self.mantle_k {
            f(&mut b, t);
        }
        u(&mut b, self.snaps.len() as u64);
        for (t, m) in &self.snaps {
            f(&mut b, *t);
            let mut ids: Vec<(&u32, &V3)> = m.iter().collect();
            ids.sort_by_key(|x| *x.0);
            u(&mut b, ids.len() as u64);
            for (id, p) in ids {
                u(&mut b, u64::from(*id));
                for v in p {
                    f(&mut b, *v);
                }
            }
        }
        // GLOBE LAND v18: the per-parcel state the land switches read (the first continents' compensation, the columns' heat, the backarcs' warmth,
        // the forearc's progress): a baked globe's heights and book are the run's
        for m in [&self.eaten, &self.hot, &self.heat_at, &self.anchor] {
            let mut kv: Vec<(&u32, &f64)> = m.iter().collect();
            kv.sort_by_key(|x| *x.0);
            u(&mut b, kv.len() as u64);
            for (k, v) in kv {
                u(&mut b, u64::from(*k));
                f(&mut b, *v);
            }
        }
        b
    }

    /// A run read back from `to_bytes`, if it is this model's and these facts' (else None).
    pub fn from_bytes(b: &[u8], facts: Facts) -> Option<Globe> {
        let mut at = 0usize;
        let mut take = |k: usize| -> Option<&[u8]> {
            let s = b.get(at..at + k)?;
            at += k;
            Some(s)
        };
        if take(8)? != b"GLOBEV06" {
            return None;
        }
        macro_rules! u {
            () => {
                u64::from_le_bytes(take(8)?.try_into().ok()?)
            };
        }
        macro_rules! f {
            () => {
                f64::from_le_bytes(take(8)?.try_into().ok()?)
            };
        }
        macro_rules! i {
            () => {
                i128::from_le_bytes(take(16)?.try_into().ok()?)
            };
        }
        if u!() != u64::from(MODEL_VERSION) {
            return None;
        }
        let seed = u!() as u32;
        let n = u!() as usize;
        if u!() != facts.digest() {
            return None;
        }
        let now = f!();
        let sea_m = f!();
        let (down_m3, eroded_m3, arc_m3, book0, lost_m3) = (i!(), i!(), i!(), i!(), i!());
        let next_id = u!() as u32;
        let made_m2 = f!();
        let reorgs = u!();
        let flags = u!();
        let mut ledgers = [Ledger::default(); 2];
        for l in ledgers.iter_mut() {
            l.worn_m3 = i!();
            l.sed_down_m3 = i!();
            l.accreted_m3 = i!();
            l.forearc_m3 = i!();
            l.arc_m3 = i!();
            l.area_down_m2 = f!();
            l.age_down_m2 = f!();
            l.trench_km_myr = f!();
            l.trench_line_km_myr = f!();
            l.initiations = u!();
            l.doubles = u!();
            l.rifts = u!();
            l.welds = u!();
            l.closed_m2 = f!();
            l.stretched_m2 = f!();
        }
        let np = u!() as usize;
        let mut plates = Vec::with_capacity(np);
        for _ in 0..np {
            let seed_at = [f!(), f!(), f!()];
            let pole = [f!(), f!(), f!()];
            plates.push(Plate { seed_at, pole, omega: f!() });
        }
        let nq = u!() as usize;
        let mut parcels = Vec::with_capacity(nq);
        for _ in 0..nq {
            let w = u!();
            let p = [f!(), f!(), f!()];
            let (area_m2, crust_m, born, beta, stretched_at) = (f!(), f!(), f!(), f!(), f!());
            let (cont_m3, sed_m3, arc_m3, sed_arc_m3) = (u!() as i64, u!() as i64, u!() as i64, u!() as i64);
            let kind = if (w >> 48) & 1 == 1 { Kind::Continent } else { Kind::Ocean };
            parcels.push(Parcel { id: w as u32, p, plate: (w >> 32) as u16, kind, area_m2, crust_m, cont_m3, sed_m3, born, arc_m3, sed_arc_m3, suture: (w >> 49) & 1 == 1, beta, stretched_at });
        }
        let nr = u!() as usize;
        let mut rows = Vec::with_capacity(nr);
        for _ in 0..nr {
            let (epoch, np, initiations, plates, rifts) = (u!() as usize, u!() as usize, u!(), u!() as usize, u!());
            let mut v = [0.0f64; 27];
            for x in v.iter_mut() {
                *x = f!();
            }
            rows.push(Row {
                epoch,
                time_myr: v[0],
                sea_m: v[1],
                land_share: v[2],
                mean_ocean_depth_m: v[3],
                mean_land_m: v[4],
                oldest_floor_myr: v[5],
                median_floor_myr: v[6],
                p99_floor_myr: v[7],
                made_km2_yr: v[8],
                thickest_m: v[9],
                parcels: np,
                cont_km3: v[10],
                cont_arc_share: v[11],
                cont_area_share: v[12],
                worn_km3_yr: v[13],
                sed_down_km3_yr: v[14],
                accreted_km3_yr: v[15],
                forearc_km3_yr: v[16],
                arc_km3_yr: v[17],
                down_km2_yr: v[18],
                down_age_myr: v[19],
                trench_km: v[20],
                rms_mm_yr: v[21],
                trench_line_km: v[22],
                warmest_k: v[23],
                shelf_share: v[24],
                cont_dry_share: v[25],
                mean_cont_m: v[26],
                plates,
                initiations,
                rifts,
            });
        }
        let nm = u!() as usize;
        let mut mantle_k = Vec::with_capacity(nm);
        for _ in 0..nm {
            mantle_k.push(f!());
        }
        let ns = u!() as usize;
        let mut snaps = Vec::with_capacity(ns);
        for _ in 0..ns {
            let t = f!();
            let k = u!() as usize;
            let mut m = HashMap::with_capacity(k);
            for _ in 0..k {
                let id = u!() as u32;
                m.insert(id, [f!(), f!(), f!()]);
            }
            snaps.push((t, m));
        }
        let mut maps: Vec<HashMap<u32, f64>> = Vec::new();
        for _ in 0..4 {
            let k = u!() as usize;
            let mut m = HashMap::with_capacity(k);
            for _ in 0..k {
                let id = u!() as u32;
                m.insert(id, f!());
            }
            maps.push(m);
        }
        let (anchor, heat_at, hot, eaten) = (maps.pop()?, maps.pop()?, maps.pop()?, maps.pop()?);
        let mut g = Globe {
            seed,
            grid: Grid::new(n),
            facts,
            parcels,
            plates,
            now,
            sea_m,
            down_m3,
            eroded_m3,
            arc_m3,
            book0,
            rows,
            snaps,
            next_id,
            made_m2,
            reorgs,
            owner: Vec::new(),
            driven: flags & 1 == 1,
            initiating: flags & 2 == 2,
            ledger: ledgers[0],
            epoch_ledger: ledgers[1],
            last_down: Vec::new(),
            mantle_k,
            trace: Trace::default(),
            pair_down: HashMap::new(),
            welded_at: HashMap::new(),
            rifted: Vec::new(),
            watch: None,
            watched: [0; 3],
            support_m: Vec::new(),
            land: Land::standard(),
            lost_m3,
            eaten,
            hot,
            heat_at,
            foundered_m3: 0,
            cover: HashMap::new(),
            slab: HashMap::new(),
            step_dt: 0.0,
            speed_scale: 0.0,
            flex_m: Vec::new(),
            remap_w: Vec::new(),
            anchor,
            rifts_slow: Vec::new(),
        };
        g.raster();
        g.flex();
        Some(g)
    }
}

/// The globe's rocks as oxides, per epoch of the history, from the world's own mantle (`Globe::column` says which
/// epoch's and how much of each).
#[derive(Clone, Debug)]
pub struct Chem {
    /// The ridge's MORB (`chem::ridge::ridge` at the epoch's T_P on the world's mantle, after olivine; ten oxides, 100
    /// wt%, iron as FeO) and its water, wt%.
    pub morb: Vec<Oxides>,
    pub morb_h2o_wt: Vec<f64>,
    /// The arc's primary melt (`chem::arc::arc` at the epoch's T_P, Abers' Nicaragua slab water flux and the default
    /// wedge, on the world's mantle: as the chem realm makes its arcs), oxides with its H2O.
    pub arc: Vec<Oxides>,
}

impl Chem {
    /// The chemistry of a seed's world (the realm's cosmos, Sossi disc).
    pub fn of_seed(seed: u32) -> Chem {
        Chem::of_cosmos(&Cosmos::of_with(seed, Disc::Sossi2022))
    }
    pub fn of_cosmos(c: &Cosmos) -> Chem {
        let spec = PlanetSpec::of_cosmos(c);
        let hist = planet::history_of(c, EPOCHS);
        Chem::of_spec(&spec, &hist.iter().map(|&(_, heat, _)| Tectonics::new(&spec, heat).t_p_c).collect::<Vec<f64>>())
    }
    /// Our Earth now (the benchmark world), every epoch at today's heat.
    pub fn earth() -> Chem {
        let spec = PlanetSpec::earth();
        Chem::of_spec(&spec, &vec![Tectonics::new(&spec, 1.0).t_p_c; EPOCHS])
    }
    fn of_spec(spec: &PlanetSpec, t_p: &[f64]) -> Chem {
        let set = ridge::Settings::default().on_gravity(spec.planet.gravity * 1000.0);
        let wedge = arc_chem::Wedge::default();
        // epochs of the same T_P share one melting (each is a full Katz rise)
        let mut memo: Vec<(f64, ridge::Ridge, arc_chem::Arc)> = Vec::new();
        let (mut morb, mut morb_h2o_wt, mut arc) = (Vec::new(), Vec::new(), Vec::new());
        for &t in t_p {
            let k = match memo.iter().position(|m| m.0 == t) {
                Some(k) => k,
                None => {
                    memo.push((t, ridge::ridge(t, ridge::H2O_MOR_PPM, &spec.mantle, &set), arc_chem::arc(t, arc_chem::NICARAGUA_LOSS_80_100, &spec.mantle, &wedge)));
                    memo.len() - 1
                }
            };
            morb.push(memo[k].1.morb.clone());
            morb_h2o_wt.push(memo[k].1.morb_h2o_wt);
            arc.push(memo[k].2.primary.clone());
        }
        Chem { morb, morb_h2o_wt, arc }
    }
}

// ───────────────────────── ONE HISTORY: the globe's record at the realm ─────────────────────────

/// The kinds of plate boundary a place reads off the globe (`Globe::spot`): a ridge (plates part, sea floor on both
/// sides); a rift (plates part with continent on a side: a continent breaking up, or its young margin); a trench whose
/// overriding plate is the place's own (`Arc`: the place is on the arc's side), whose down-going plate is the place's own
/// (`Down`), or between two other plates (`Trench`); a collision (two continents closing); a transform (plates meeting
/// or parting more than `HEAD_ON` off head-on). The globe has no plumes: no hot spot is read.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Bound {
    Ridge = 0,
    Rift = 1,
    Arc = 2,
    Down = 3,
    Trench = 4,
    Collision = 5,
    Transform = 6,
}

pub const BOUNDS: [Bound; 7] = [Bound::Ridge, Bound::Rift, Bound::Arc, Bound::Down, Bound::Trench, Bound::Collision, Bound::Transform];

impl Bound {
    pub fn name(self) -> &'static str {
        ["ridge", "rift", "arc", "down", "trench", "collision", "transform"][self as usize]
    }
}

/// The nearest boundary of a kind: its distance from the place along the grid (cell centres to the edge's middle), km;
/// its bearing from the place, degrees clockwise from north; how fast the plates close (positive) or part across it,
/// mm/yr.
#[derive(Clone, Copy, Debug, PartialEq, Default)]
pub struct Near {
    pub km: f64,
    pub bearing_deg: f64,
    pub rate_mm_yr: f64,
}

/// The globe's state at one place (a parcel, followed as its plate carries it) at one moment: `Globe::spot`.
#[derive(Clone, Debug, PartialEq)]
pub struct Spot {
    /// Myr against the present; whether the parcel existed then (if not, the rest is the default).
    pub time_myr: f64,
    pub found: bool,
    pub lat_deg: f64,
    pub lon_deg: f64,
    pub plate: u16,
    pub continent: bool,
    /// The parcel's continental (or arc) crust and sediment, m; the arc-made share of its crust; its stretching factor
    /// and the time since it was stretched (Myr; infinite if never); whether it lies on a suture.
    pub crust_m: f64,
    pub sed_m: f64,
    pub arc_share: f64,
    pub beta: f64,
    pub rift_age_myr: f64,
    pub suture: bool,
    /// Its surface in the dry frame and against the sea, m; the sea's level in the dry frame, m (`Globe::sea_m`); its
    /// cell's margin class; the mantle's excess under it, K.
    pub dry_m: f64,
    pub height_m: f64,
    pub sea_m: f64,
    pub margin: Margin,
    pub mantle_k: f64,
    /// Over the realm's footprint (240 x 176 km about the place, east and north): the share of 63 points on land, their
    /// mean height against the sea, and the mean height of those on continental crust (NaN if none), m.
    pub foot_land: f64,
    pub foot_m: f64,
    pub foot_cont_m: f64,
    /// The nearest boundary of each kind (`BOUNDS` order) within `SPOT_REACH_KM`.
    pub near: [Option<Near>; 7],
    /// The nearest suture cell, the nearest sea cell of the place's own plate and of another plate, km.
    pub suture_km: Option<f64>,
    pub own_sea_km: Option<f64>,
    pub other_sea_km: Option<f64>,
    /// The mean age of the other plates' sea floor in the place's cell and its two rings, Myr.
    pub floor_age_myr: Option<f64>,
    /// The watched parcel's wear since the run began (`Globe::watched`), m over its area: sediment and crust worn off,
    /// sediment laid on.
    pub worn_sed_m: f64,
    pub worn_crust_m: f64,
    pub got_sed_m: f64,
}

impl Globe {
    /// GLOBE LAND v10 (`Land::slow_rift`, the realm's inheritance): the rift the parcel `id`'s plate takes part in,
    /// nearest it now (`rift_profile`), as the realm reads it. None with the switch off, none registered, or none with
    /// continent across it now. (Beside `spot`, not in `Spot`: `Spot` is built outside this file too.)
    pub fn rift_note(&self, id: u32) -> Option<RiftNote> {
        let (x, km, cols) = self.rift_profile(id)?;
        Some(RiftNote {
            start_myr: x.t0,
            slow_until_myr: x.t0 + x.slow_myr,
            broken_myr: (!x.broken_at.is_nan()).then_some(x.broken_at),
            rate_mm_yr: x.rate_mm_yr,
            strain_rate_s: x.rate_mm_yr * 1.0e-3 / (2.0 * RIFT_ZONE_M) / (365.25 * 86400.0),
            km,
            beta_by_km: cols,
        })
    }

    /// GLOBE LAND v10 (`Land::slow_rift`): `rift_note` of the parcel `id` at each epoch end from the realm's start to
    /// the present (`history_at_with`'s times, one entry each; None where it has none).
    pub fn rift_history_at_with(seed: u32, n: usize, id: u32, land: Land) -> Vec<Option<RiftNote>> {
        let mut g = Globe::start_with(seed, n, Facts::of_seed(seed), land);
        let t0 = -(EPOCHS as f64) * EPOCH_MYR;
        let mut out = Vec::new();
        if g.now >= t0 - 1e-9 {
            out.push(g.rift_note(id));
        }
        g.run_with(|g| {
            let k = ((g.now - t0) / EPOCH_MYR).round();
            if k >= 0.0 && (g.now - (t0 + k * EPOCH_MYR)).abs() < 1e-6 && out.len() as f64 == k {
                out.push(g.rift_note(id));
            }
        });
        out
    }
}

/// GLOBE LAND v10 (`Land::slow_rift`): what the globe knows of a continental rift, for a realm that stretches its own
/// window: when it began, how long it opened slowly and at what rate, when it broke up, the strain rate across its zone,
/// the place's distance from it, and the stretching of the columns about it now.
#[derive(Clone, Debug, PartialEq)]
pub struct RiftNote {
    /// When the rift began and its slow phase ends, Myr (against the present); when it first opened as floor (None: not
    /// yet).
    pub start_myr: f64,
    pub slow_until_myr: f64,
    pub broken_myr: Option<f64>,
    /// Its full opening rate in the slow phase (or at its last slow step), mm/yr; the strain rate that is across the two
    /// sides' zones (2 x `RIFT_ZONE_M`), 1/s.
    pub rate_mm_yr: f64,
    pub strain_rate_s: f64,
    /// The place's distance from the rift's nearest continental edge now, km.
    pub km: f64,
    /// The continental columns within 2 x `RIFT_ZONE_M` of the rift's continental edges now: (km from the edge, beta,
    /// crust m, side: 0 the rift's first side, 1 the other), ascending by distance.
    pub beta_by_km: Vec<(f64, f64, f64, u8)>,
}

/// How far `Globe::spot` looks for boundaries, km (judgment: an orogen's width and more; the realm's settings read
/// nothing past a few hundred km).
pub const SPOT_REACH_KM: f64 = 3000.0;

/// The realm's map, km east-west and north-south (`voxel::W`, `voxel::H` cells of a km).
pub const FOOT_KM: (f64, f64) = (240.0, 176.0);

impl Globe {
    /// The globe's state now at the parcel `id` (`Spot`); `found` false if no parcel has that id now.
    pub fn spot(&self, id: u32) -> Spot {
        let mut s = Spot {
            time_myr: self.now,
            found: false,
            lat_deg: 0.0,
            lon_deg: 0.0,
            plate: 0,
            continent: false,
            crust_m: 0.0,
            sed_m: 0.0,
            arc_share: 0.0,
            beta: 1.0,
            rift_age_myr: f64::INFINITY,
            suture: false,
            dry_m: 0.0,
            height_m: 0.0,
            sea_m: self.sea_m,
            margin: Margin::Deep,
            mantle_k: 0.0,
            foot_land: 0.0,
            foot_m: 0.0,
            foot_cont_m: f64::NAN,
            near: [None; 7],
            suture_km: None,
            own_sea_km: None,
            other_sea_km: None,
            floor_age_myr: None,
            worn_sed_m: 0.0,
            worn_crust_m: 0.0,
            got_sed_m: 0.0,
        };
        let Some(q) = self.parcels.iter().find(|q| q.id == id).copied() else { return s };
        let r = self.facts.radius_m;
        let h = self.heights();
        let c0 = self.grid.cell_of(q.p);
        let (lat, lon) = lat_lon(q.p);
        s.found = true;
        s.lat_deg = lat;
        s.lon_deg = lon;
        s.plate = q.plate;
        s.continent = q.kind == Kind::Continent;
        s.crust_m = q.thick_m();
        s.sed_m = q.sed_m();
        s.arc_share = if q.cont_m3 > 0 { q.arc_m3 as f64 / q.cont_m3 as f64 } else { 0.0 };
        s.beta = q.beta;
        s.rift_age_myr = self.now - q.stretched_at;
        s.suture = q.suture;
        s.dry_m = self.dry_of(&q);
        s.height_m = self.height_of(s.dry_m);
        s.margin = self.margin_with(c0, |k| h[k]);
        s.mantle_k = self.mantle_k.get(c0).copied().unwrap_or(0.0);
        s.worn_sed_m = self.watched[0] as f64 / q.area_m2;
        s.worn_crust_m = self.watched[1] as f64 / q.area_m2;
        s.got_sed_m = self.watched[2] as f64 / q.area_m2;
        // east and north at the place
        let z = [0.0, 0.0, 1.0];
        let e = cross(z, q.p);
        let east = if dot(e, e) > 1e-12 { norm(e) } else { [1.0, 0.0, 0.0] };
        let north = cross(q.p, east);
        let bearing = |p: V3| {
            let t = add(p, q.p, -dot(p, q.p));
            dot(t, east).atan2(dot(t, north)).to_degrees().rem_euclid(360.0)
        };
        // the footprint: 9 x 7 points over the map, by the azimuthal equidistant projection (as the planet lays it)
        let hash = Hash::of(&self.grid.centre, 2.0 * self.grid.spacing());
        let (mut land, mut sum, mut cont_sum, mut cont_n, mut n) = (0usize, 0.0f64, 0.0f64, 0usize, 0usize);
        for j in 0..7 {
            for i in 0..9 {
                let ew = (f64::from(i) / 8.0 - 0.5) * FOOT_KM.0 * 1000.0;
                let ns = (f64::from(j) / 6.0 - 0.5) * FOOT_KM.1 * 1000.0;
                let dist = (ew * ew + ns * ns).sqrt();
                let p = if dist < 1e-9 {
                    q.p
                } else {
                    let th = dist / r;
                    let t = norm(add(add([0.0; 3], east, ew), north, ns));
                    norm(add(q.p, t, th.tan()))
                };
                let z = self.height_at(&h, &hash, p);
                n += 1;
                sum += z;
                if z >= 0.0 {
                    land += 1;
                }
                if self.parcel_at(p).kind == Kind::Continent {
                    cont_sum += z;
                    cont_n += 1;
                }
            }
        }
        s.foot_land = land as f64 / n as f64;
        s.foot_m = sum / n as f64;
        if cont_n > 0 {
            s.foot_cont_m = cont_sum / cont_n as f64;
        }
        // the other plates' floor round the place
        let (mut age, mut na) = (0.0, 0usize);
        for &k in &self.grid.ring2[c0] {
            let p = &self.parcels[self.owner[k as usize] as usize];
            if p.kind == Kind::Ocean && p.plate != q.plate {
                age += self.now - p.born;
                na += 1;
            }
        }
        if na > 0 {
            s.floor_age_myr = Some(age / na as f64);
        }
        // the nearest boundaries: Dijkstra over the grid from the place's cell, each cell edge between two plates read
        // as `trench_line_km` reads it (from each plate's cells round it, `closing`)
        let cont = self.plate_cont();
        let pairs = self.contact_ages();
        let nc = self.grid.centre.len();
        let mut dist = vec![f64::INFINITY; nc];
        let mut heap = std::collections::BinaryHeap::new();
        let key = |d: f64| std::cmp::Reverse((d * 1.0e3) as u64);
        dist[c0] = 0.0;
        heap.push((key(0.0), c0));
        let reach = SPOT_REACH_KM / (r * 1.0e-3);
        while let Some((_, x)) = heap.pop() {
            let dx = dist[x];
            if dx > reach {
                break;
            }
            let px = &self.parcels[self.owner[x] as usize];
            let km = |d: f64| d * r * 1.0e-3;
            if px.suture && s.suture_km.is_none() {
                s.suture_km = Some(km(dx));
            }
            if h[x] < 0.0 {
                if px.plate == q.plate && s.own_sea_km.is_none() {
                    s.own_sea_km = Some(km(dx));
                } else if px.plate != q.plate && s.other_sea_km.is_none() {
                    s.other_sea_km = Some(km(dx));
                }
            }
            for (j, &y) in self.grid.near[x].iter().enumerate() {
                let y = y as usize;
                let step = angle(self.grid.centre[x], self.grid.centre[y]);
                let py = &self.parcels[self.owner[y] as usize];
                if j < 4 && py.plate != px.plate {
                    let (ma, mb) = {
                        let (mut ma, mut mb) = ([0.0f64; 3], [0.0f64; 3]);
                        for &k in &self.grid.ring2[x] {
                            let pk = self.parcels[self.owner[k as usize] as usize].plate;
                            if pk == px.plate {
                                ma = add(ma, self.grid.centre[k as usize], 1.0);
                            } else if pk == py.plate {
                                mb = add(mb, self.grid.centre[k as usize], 1.0);
                            }
                        }
                        (norm(ma), norm(mb))
                    };
                    let (v, head) = self.closing(px.plate, py.plate, ma, mb);
                    let kind = if !head || v == 0.0 {
                        Bound::Transform
                    } else if v > 0.0 {
                        if px.kind == Kind::Continent && py.kind == Kind::Continent {
                            Bound::Collision
                        } else {
                            let (over, under) = if self.overrides_at(py, px, &cont, &pairs) { (py.plate, px.plate) } else { (px.plate, py.plate) };
                            if over == q.plate {
                                Bound::Arc
                            } else if under == q.plate {
                                Bound::Down
                            } else {
                                Bound::Trench
                            }
                        }
                    } else if px.kind == Kind::Continent || py.kind == Kind::Continent {
                        Bound::Rift
                    } else {
                        Bound::Ridge
                    };
                    let d = dx + 0.5 * step;
                    let slot = &mut s.near[kind as usize];
                    if slot.is_none_or(|o| km(d) < o.km) {
                        let mid = norm(add(self.grid.centre[x], self.grid.centre[y], 1.0));
                        *slot = Some(Near { km: km(d), bearing_deg: bearing(mid), rate_mm_yr: v * 1.0e-3 });
                    }
                }
                if dx + step < dist[y] {
                    dist[y] = dx + step;
                    heap.push((key(dx + step), y));
                }
            }
        }
        s
    }

    /// The globe's record at the parcel `id` (ONE HISTORY): the seed's globe run again from its start on an `n`-cell
    /// face, the parcel's wear watched, and its `Spot` taken at the realm's start and at every epoch's end (25 spots,
    /// the first at -480 Myr, the last now). The same run as `Globe::of_seed` (every result is thread-count
    /// independent), so the parcel is the one the planet chose.
    pub fn history_at(seed: u32, n: usize, id: u32) -> Vec<Spot> {
        Globe::history_at_with(seed, n, id, Land::standard())
    }

    /// `history_at` under the GLOBE LAND switches (`Land::off()`: the spots of the world before GLOBE LAND v18's flip).
    pub fn history_at_with(seed: u32, n: usize, id: u32, land: Land) -> Vec<Spot> {
        let mut g = Globe::start_with(seed, n, Facts::of_seed(seed), land);
        g.watch = Some(id);
        let t0 = -(EPOCHS as f64) * EPOCH_MYR;
        let mut out = Vec::new();
        if g.now >= t0 - 1e-9 {
            out.push(g.spot(id));
        }
        g.run_with(|g| {
            let k = ((g.now - t0) / EPOCH_MYR).round();
            if k >= 0.0 && (g.now - (t0 + k * EPOCH_MYR)).abs() < 1e-6 && out.len() as f64 == k {
                out.push(g.spot(id));
            }
        });
        out
    }
}

#[cfg(test)]
#[path = "../../tests/world/globe__tests.rs"]
mod tests;

// MANTLE PLUMES (12-03), an append-only hook: `world::plumes` drives the globe's plumes through it. Nothing above reads
// it; a run that does not call it is the globe as it was.
impl Globe {
    /// `run_with`, line for line, but `each` is handed the globe mutably and the step's length (Myr) after every step
    /// (and after a redraw that falls on it), before an epoch's end is recorded: what it changes is in that epoch's row.
    pub fn run_each_mut(&mut self, mut each: impl FnMut(&mut Globe, f64)) {
        let t_end = 0.0;
        let mut next_reorg = self.now + REORG_MYR;
        let mut next_epoch = -(EPOCHS as f64) * EPOCH_MYR;
        while next_epoch < self.now - 1e-9 {
            next_epoch += EPOCH_MYR;
        }
        let spacing_m = self.grid.spacing() * self.facts.radius_m;
        let mut epoch_made_from = (self.now, self.made_m2);
        self.epoch_ledger = self.ledger;
        while self.now < t_end - 1e-9 {
            let vmax = self.top_speeds().into_iter().fold(0.0, f64::max) * self.facts.radius_m;
            let mut dt = if vmax > 0.0 { STEP_SHARE * spacing_m / vmax } else { 1.0 };
            dt = dt.min(next_reorg - self.now).min(next_epoch - self.now).min(t_end - self.now).max(1e-6);
            self.step(dt);
            if self.now >= next_reorg - 1e-9 {
                // GLOBE LAND v6 (`Land::plate_life`): no redraw
                if !self.land.plate_life {
                    self.reorganise();
                }
                next_reorg += REORG_MYR;
            }
            each(self, dt);
            if self.now >= next_epoch - 1e-9 {
                let span = (self.now - epoch_made_from.0).max(1e-9);
                let made = (self.made_m2 - epoch_made_from.1) / (span * 1.0e6) * 1.0e-6;
                if next_epoch > -(EPOCHS as f64) * EPOCH_MYR + 1e-9 {
                    self.record(made, span);
                }
                epoch_made_from = (self.now, self.made_m2);
                self.epoch_ledger = self.ledger;
                self.snap();
                next_epoch += EPOCH_MYR;
            }
        }
    }
}

// GLOBE LAND (12-03): why the plain globe stands too much land, and the switches that fix what the physics says is
// wrong. Diagnosis and numbers: docs/WORLD-GLOBE.md section 27; sources source notes: globeland.md.

/// The land budget's switches. `Land::off()` is the globe as it was (every number the same to the bit).
#[derive(Clone, Copy, Debug, PartialEq, Default)]
pub struct Land {
    /// Sediment is porous and its pores hold water (`porous_sed_dry_m`): a column of it stands as Crosby, McKenzie &
    /// Sclater 2006's sediment correction (eq. 1) with their burial density law, not as rock of `RHO_S`.
    pub porous_sed: bool,
    /// A share of the land's worn load (`DEEP_SHARE`) passes its shelf and settles over the whole deep floor, by area
    /// (`Globe::deep_rain`), instead of all of it filling the shelf first.
    pub deep_rain: bool,
    /// The floor subsides as Hillier & Watts 2005's North Pacific with its seamounts, plateaus and swells removed
    /// (`featureless_depth_m`), not as GDH1, which was fit to depths that keep them. For a globe whose plumes build those
    /// features themselves (`world::plumes`); not in `Land::on` (see docs/WORLD-GLOBE.md section 27).
    pub featureless_floor: bool,
    /// GLOBE LAND v2: a land cell wears at Ahnert's rate on the relief Earth's land has inside 20 km squares at that
    /// cell's mean height (`RELIEF_BY_HEIGHT`, measured on ETOPO1), with Montgomery & Brandon 2002's threshold at high
    /// relief (`wear_relief_m`), not on its height over its neighbours 144 km away (which a flat interior never has).
    pub relief_by_height: bool,
    /// GLOBE LAND v2: the first continents are laid as Earth's hypsometry stands at the anchor (`earth_start_m`, ETOPO1's
    /// top of the curve) on the area the world's continental crust fills that way, not as a flat cap at 41.1 km.
    pub earth_start: bool,
    /// With `earth_start`: lay the curve's top on Cogley's continental share (0.4125) instead, every cell's crust
    /// lowered by one thickness so the world's crust fills it (ETOPO1's top 0.4125 at the anchor holds 7.95e18 m3,
    /// Cogley 7.2e18: 3.6 km less crust, 540 m lower). Not in `Land::v2`.
    pub earth_area: bool,
    /// GLOBE LAND v2: the wear is Ahnert's printed regression with its intercept, d = 0.1535 h - 10.88 mm/kyr (zero
    /// under 71 m of relief), not the line through the origin (`AHNERT_INTERCEPT_M_MYR`). Not in `Land::v2`.
    pub ahnert_intercept: bool,
    /// GLOBE LAND v3: a stretched margin (`Parcel::beta` > 1, crust thinner than the crust that stands at the sea) that
    /// meets a trench or a collision goes down as the floor does and its crust into the mantle (Clift et al. 2009 sec.
    /// 5.1), and the arc stops netting Clift's 0.43 km3/yr of it out (`arc_per_area_margins_m`).
    pub margin_subducts: bool,
    /// GLOBE LAND v3: subduction erosion eats a continental forearc's whole column, so the trench steps landward a cell
    /// once the eroded volume over the column's thickness reaches its area (Clift & Vannucchi 2004 sec. 7: "for each
    /// kilometer of landward advance of the trench a matching kilometer of normal thickness crust ... must be lost");
    /// the arc's crust left on it moves to the continent behind (`Globe::retreat`).
    pub forearc_retreat: bool,
    /// GLOBE LAND v3: each trench is erosive (closing faster than 60 mm/yr over less than 1 km of sediment) or
    /// accretionary, by Clift & Vannucchi 2004's rule, and takes forearc or keeps sediment at that kind's own rate from
    /// Clift et al. 2009's Table 1 (`regime_erosive`), not every trench at the mean of both.
    pub trench_regime: bool,
    /// GLOBE LAND v3: the parcel over a trench holds no more sediment than an accretionary wedge at its critical taper
    /// holds per length of trench (`WEDGE_XS_M2`); the rest is subducted.
    pub wedge_taper: bool,
    /// GLOBE LAND v3: continent in an active or recent backarc stands on its hot, thin lithosphere (Hyndman et al.
    /// 2005; Currie & Hyndman 2006; `hot_uplift_m`), and the frame's 35 km at the sea is read as Earth's mix of hot and
    /// cold continent.
    pub hot_backarc: bool,
    /// GLOBE LAND v4: the continental lithosphere's heat is its own history (`Globe::heat_at`): each column stands on
    /// the heat its last thermal event left (an arc over a trench, a collision's thickening, an arc promoted to
    /// continent), cooling as a conducting lid thickening from a backarc's to a craton's (`thermal_share`), not on a band
    /// behind every trench (`hot_backarc`, which it replaces when both are set).
    pub thermal: bool,
    /// GLOBE LAND v4, with `thermal`: an arc's thermal event reaches its whole backarc (`BACKARC_M` from the trench's
    /// overriding parcel), not only the parcel the arc stands on.
    pub thermal_backarc: bool,
    /// GLOBE LAND v4: continental crust deeper than the eclogite depth founders into the mantle (`founder_depth_m`), and
    /// the arc stops netting Clift's continental delamination out (`arc_per_area_v4_m`).
    pub founder: bool,
    /// GLOBE LAND v4: a parcel's crust and sediment stand spread over the cells it covers on the map (`Globe::cover`),
    /// not at the thickness of the area it was made for, so the map holds exactly the book's crust (a continent's
    /// parcels come to cover the cells the floor they override leaves: 1-4 % more than their area on Earth seeds).
    pub raster_cover: bool,
    /// GLOBE LAND v4: an oceanic arc counts as continent once its crust is as thick as Christensen & Mooney's continental
    /// arcs (`CM_ARC_CRUST_M`, 38.7 km), not at 15 km (`ARC_IS_CONTINENT_M`, judgment); a thinner arc's crust reaches a
    /// continent as the floor it rides goes under (scraped onto the overriding side), not as new continental area.
    pub arc_thick: bool,
    /// GLOBE LAND v5: an arc's new crust is laid across its arc and backarc (`ARC_SPREAD_M` from the trench's
    /// overriding parcel, on its plate, evenly by area), as arcs grow by intrusion and underplating across their width,
    /// not all on the one parcel over the trench; with `thermal` every parcel it reaches takes the thermal event.
    pub arc_spread: bool,
    /// GLOBE LAND v5: each plate turns as Forsyth & Uyeda 1975's inverted forces move it (`FU_*`, their Table 6): slab
    /// pull and the slab's resistance on its downgoing edges, trench suction on its overriding edges, ridge push on its
    /// ridges, and a mantle drag on its base nearly eight times stronger under continent (`Globe::drive_fu`); the world's
    /// heat still sets the size of the motion (`scale_speeds`).
    pub plate_drive: bool,
    /// GLOBE LAND v5: a coast cell's land standing within the sea's glacial swing (`SWING_M`) is planed toward the
    /// shelf's fill level at a wave-cut platform's width per swing (`PLANE_M_MYR`), its load going to the coast's sea as
    /// the worn load does (Dietz 1963: the shelf "a drowned and relict surface, developed by oscillation of sea level").
    pub shelf: bool,
    /// GLOBE LAND v6: an arc's crust deeper than the pressure where arc lower crust turns denser than the mantle
    /// (`ARC_ROOT_GPA`) stands at that density (`ARC_ROOT_DRHO` over the mantle's), not at the anchor's crust density
    /// (`arc_root_m`): the garnet granulites, garnetites and pyroxenite cumulates of arc roots (Jagoutz & Kelemen 2015).
    pub arc_root: bool,
    /// GLOBE LAND v6: each trench carries its slab (`Globe::slab`, grown by the convergence it took): the slab pulls in
    /// proportion to its length in the upper mantle (`SLAB_FULL_M`), and the arc makes crust only once the slab has
    /// reached the depth under volcanic arcs (`SLAB_ARC_M`); a new convergent boundary has no slab, so it resists closing
    /// with nothing pulling it (subduction initiation: Gurnis et al. 2004, Stern 2004).
    pub slab_life: bool,
    /// GLOBE LAND v6: the continental crust thins across the continent-ocean boundary over a measured width
    /// (`MARGIN_W_M`) instead of stepping at a cell's edge: the sea's volume and the hypsometry read each cell as its own
    /// column with a linear taper toward each neighbour of the other kind (`Globe::sub_columns`).
    pub margin_taper: bool,
    /// GLOBE LAND v6 (experiment, not in `Land::v6`): the plates are not drawn again every `REORG_MYR` (judgment); after
    /// the first layout they change only by what breaks and joins them (`initiate`, `rift`, `weld`, `plates_whole`).
    /// Measured: without a rule that joins plates whose boundary has died, they only multiply (n32 Earth seed 3: 39
    /// plates on average, 23-62, the slab edge 0.43 of the boundary against 0.37 with the redraw); kept as the test of
    /// that, not as a model.
    pub plate_life: bool,
    /// GLOBE LAND v7: the map takes one parcel per cell where the lattice allows (`Globe::match_cover`), not the nearest
    /// parcel's moire against the grid (one continental parcel in ten off the map, one in ten spread over two cells at
    /// half its thickness).
    pub cover_match: bool,
    /// GLOBE LAND v7: a continent breaking up stretches across its margin's width: the new cell, its donor and the donor's
    /// landward neighbour (the hinge) share their crust at Earth's rifted-margin profile (`NECK_CRUST_M`), each stretched
    /// by its own factor and subsiding by it (`rift_uplift_m`), not the new cell and its donor at one thickness.
    pub rift_neck: bool,
    /// GLOBE LAND v7: the sediment on the margins (and everywhere) is carried by an elastic plate (`Globe::flex`,
    /// `FLEX_TE_M`) instead of each column alone: a loaded column stands higher than its own compensation and its
    /// neighbours are pulled down (Watts & Steckler: sediment loading "amplify[s] and otherwise modif[ies] the
    /// subsidence").
    pub margin_flex: bool,
    /// GLOBE LAND v7: the first continents are laid with Earth's rifted margins at their edges (the hinge and two margin
    /// cells at `NECK_CRUST_M`'s shares of the interior's crust, stretched by the inverse at the start), the crust's
    /// volume kept: Cogley 1984 counts 30.6 % of the continental area as submerged margin, which a cap laid at one
    /// thickness does not have and the globe's few breakups do not make. A start (as `earth_start`): set it before the
    /// globe runs.
    pub start_margins: bool,
    /// GLOBE LAND v7: a river's load first builds its coast out: its own sea cell, where that is continental crust (a
    /// shelf over the margin), aggrades to the coastal plain's graded level (`plain_m`) instead of the shelf's fill
    /// level; the rest goes out over the shelf as before (Pitman 1978 via Angevine et al. 1990: "A graded slope a is
    /// maintained on the shelf and coastal plain").
    pub coastal_plain: bool,
    /// GLOBE LAND v7: the land's load goes to the sea where its water reaches it, down the land's own slopes (a
    /// priority flood from the coast: `Globe::river_mouths`), not to the nearest sea cell of its plate; a high arc's
    /// backslope drains away from its trench, as Earth's great rivers drain to passive margins.
    pub river_route: bool,
    /// GLOBE LAND v8: the map's columns are the parcels' crust and sediment remapped onto the cells by area (`Globe::remap`):
    /// a transport plan between the parcels' own areas and the cells' areas over each cell's near parcels of its own kind
    /// (Sinkhorn's balancing of a Gaussian kernel), every parcel's content shared out whole, so a cell stands on the crust
    /// per area the parcels near it hold, not on one parcel spread over the cells it happens to be nearest (a parcel over
    /// two cells at half its thickness, one over none off the map).
    pub area_remap: bool,
    /// GLOBE LAND v8, with `area_remap`: the transport crosses the continent-ocean boundary: a cell takes the parcels near
    /// it of both kinds, and stands as its continental and oceanic parts side by side (each compensated on its own, by
    /// their areas), as Earth's 144 km cells across a margin hold the thinned continent's edge and the first ocean floor
    /// (the boundary lies under the slope and rise, inside the cell, not at a cell's edge).
    pub straddle: bool,
    /// GLOBE LAND v8, with `plate_drive`: each trench's pull is its slab's own excess mass: Forsyth & Uyeda's mean pull
    /// times the subducting floor's thermal thickness against the mean of the floor going down (sqrt of age; the half-space
    /// lithosphere's density excess times its thickness), not one pull per km for every slab.
    pub slab_mass: bool,
    /// GLOBE LAND v8, with `plate_drive`: the extra drag under continents is the drag of their cold keels: Forsyth &
    /// Uyeda's continental drag times the column's cold share (1 - `thermal_share` of its last event) over Earth's cold
    /// share of continent (1 - `HOT_SHARE_EARTH`); a hot mobile belt drags as ocean.
    pub keel_drag: bool,
    /// GLOBE LAND v8, with `thermal`: the continental column's heat stands it between Earth's own end members measured
    /// under the globe's column law (`THERMAL_COLD_M`, `THERMAL_HOT_M`: CRUST1.0's cratons and its arcs and rifts against
    /// ETOPO1), by the share of its last event's heat left, not Hyndman's Cordillera-over-craton contrast (2,561 m) about
    /// a quarter-hot mix (a never-heated column 640 m under the anchor, a fresh arc 1,921 m over it).
    pub thermal_earth: bool,
    /// GLOBE LAND v8, with `plate_drive`: a ridge pushes its plate by the plate's own floor's thickening (T&S 6-405, the
    /// push grows with the age of the lithosphere it acts on, linear in it), Forsyth & Uyeda's push at the plate's oldest
    /// floor's age over `FU_RIDGE_PUSH_MYR` (at most one), not one push per km for every plate: a small young plate
    /// ringed by ridges is no longer driven faster than any slab drives a plate.
    pub ridge_age: bool,
    /// GLOBE LAND v8, with `deep_rain`: the share of a coast's load that passes its shelf to the deep floor is a measured
    /// flux share (`DEEP_FLUX_SHARE`), not GlobSed's standing share of the deep floor's stock (`DEEP_SHARE`).
    pub deep_flux: bool,
    /// GLOBE LAND v8, with `plate_drive`: a plate that overrides more trench than it subducts at is drawn toward its
    /// trenches at most `OVER_SHARE` of the rate the slabs under it come in (Conrad & Lithgow-Bertelloni 2002: overriding
    /// plates "move at one-fourth to one-third the rate of subducting plates"), not by Forsyth & Uyeda's suction per km
    /// against the drag under its area alone, which drives a small oceanic plate ringed by trenches past any slab.
    pub suction_cap: bool,
    /// GLOBE LAND v8, with `start_margins`: the first continents' interiors stand at CRUST1.0's inland thickness
    /// (`NECK_INLAND_M`, 37.8 km) and the caps grow until the world's crust is laid with its margins, instead of the caps
    /// keeping Christensen & Mooney's area and the interior thinning (to 35.8 km at the run's end on Earth seed 3) to pay
    /// for margin rings laid outside them.
    pub start_inland: bool,
    /// GLOBE LAND v9: a continent breaking up stretches across its rift zone until breakup: every gap that opens against
    /// continent across it (`Globe::part`) is filled by the zone's own crust, pooled from the plate's continental parcels
    /// within `RIFT_ZONE_M` of the gap and laid again thinning toward the gap (pure shear, thinning only), until the gap's
    /// edge would be thinner than `RIFT_BREAK_M`; only then does new floor open. Replaces `rift_neck`'s one-shot three
    /// cells when both are set.
    pub rift_zone: bool,
    /// GLOBE LAND v9: two plates whose whole shared boundary moves slower than `DEAD_MM_YR` (relative motion, RMS over
    /// its raster edges) are one plate: the lower index takes the other's parcels (`Globe::merge_dead`), each step.
    pub plate_merge: bool,
    /// GLOBE LAND v10 (diagnostic, never in a preset): the land does not wear (`Globe::wear` skipped), to measure what
    /// wear does to the continental crust's thickness.
    pub no_wear: bool,
    /// GLOBE LAND v10: each first-continent column carries its own compensation below the crust (`Globe::anchor`): the
    /// interiors are laid with the spread of Earth's untouched interiors' crust (CRUST1.0's cratons and platforms,
    /// `CRATON_CRUST_SD_M`, in a seeded field with their spatial correlation, `CRATON_CORR_M`), and each column stands
    /// only the share of its crust's Airy anomaly that Earth's cratons show in their heights (`CRATON_HEIGHT_SHARE`): its
    /// denser or lighter lower crust and mantle carry the rest (Zoback & Mooney 2003: crust at 0-200 m "vary between 25
    /// and 55 km"). Off, every column is compensated on the one 35 km anchor.
    pub column_anchor: bool,
    /// GLOBE LAND v10: a continental rift opens slowly before it breaks up: a plate pair that rifts (`Globe::rift`, or
    /// any gap that opens between two plates' continents) is held to `SLOW_RIFT_MM_YR` of opening across its rift for
    /// `SLOW_RIFT_MYR` (Brune et al. 2016's slow phase), while its zone stretches in place (`Land::rift_zone`); then it
    /// opens at the plates' speed until the zone is thin enough to break (`RIFT_BREAK_M`). Implies `rift_zone`.
    pub slow_rift: bool,
    /// GLOBE LAND v10: a redraw keeps the world's live slabs: a trench whose slab has reached the arc's depth stays a
    /// boundary across the redraw (the parcels on its subducting side keep a plate apart from its overriding side), so
    /// the slab keeps pulling (`Globe::reorganise`); with `Land::slab_life`.
    pub keep_slabs: bool,
    /// GLOBE LAND v11: a never-heated column stands on its keel's chemical buoyancy that Hyndman's cold end leaves out:
    /// the cold end is `THERMAL_COLD_M` (Earth's measured cratons, CRUST1.0 against ETOPO1) over the heat law's cold
    /// column, `KEEL_M` (+267 m), fading with the heat's share as a thermal event replaces the lid (`keel_m`). Needs
    /// `Land::thermal`.
    pub keel: bool,
    /// GLOBE LAND v12: a river's load aggrades the land it crosses to the graded profile of its plain (`PLAIN_SLOPE` rising
    /// from the river's mouth) before what is left goes on to the sea (`Globe::wear`, `Globe::river_tree`): the coastal
    /// plain's rule (`Land::coastal_plain`) along the whole river; it routes by `Globe::river_tree` (the priority flood of `river_route`).
    pub graded_plain: bool,
    /// GLOBE LAND v14: hot thickened continental crust spreads back to its neighbours by lower-crustal channel flow
    /// (Clark & Royden 2000 eq. 4; `Globe::collapse`, `collapse_d_m2_myr`): crust moved, never made.
    pub collapse: bool,
    /// GLOBE LAND v14: a stretched margin (the continent-ocean transition) is no more overridden by sea floor than any
    /// continent is: only another continent overrides it (`Globe::overrides_at`), so a passive margin that meets a trench
    /// keeps its drowned crust on the upper plate.
    pub margin_polarity: bool,
    /// GLOBE LAND v14: the graded plain's profile is concave: its slope falls with the river's drainage area (Flint's
    /// law, `GRADE_THETA`), from `PLAIN_SLOPE` at one cell's area, not `PLAIN_SLOPE` along the whole river.
    pub concave_plain: bool,
    /// GLOBE LAND v16: where a continent overrides an erosive trench, its forearc retreats at the rate Clift & Vannucchi 2004's
    /// Table 2 measures on erosive margins (`TRENCH_RETREAT_M_MYR`), the whole crustal column going down with each km: the
    /// crust taken off the overriding parcel is the area the trench steps (retreat / closing speed of the plate's area down)
    /// times that parcel's thickness, not Clift et al. 2009's 662 m of crust per area down (`erosive_forearc_m`). Booked as
    /// the forearc's own loss (`Ledger::forearc_m3`, `eroded_m3`, into the mantle). Needs `trench_regime` and `forearc_retreat`.
    pub trench_loss: bool,
    /// GLOBE LAND v17: the forearc-retreat progress (`Globe::eaten`) of a continental parcel that goes under or joins another
    /// (`Fate::Under`/`Join`, the doubles too) passes to the parcel that takes it (or the nearest continental parcel of that plate),
    /// and the excess of a parcel retreated past its area passes to the parcel its crust moves to: the retreat booked is the retreat
    /// realised (v16 left 40 % of it on parcel ids that no longer existed). Needs `forearc_retreat`.
    pub eaten_heir: bool,
    /// GLOBE LAND v17: the arc makes `ARC_SOURCED_KM3_YR` (Scholl & von Huene 2009: 2.7 km3/yr of arc magmatic additions) over
    /// `EARTH_DOWN_KM2_YR` (Becker et al. 2009: 3.12 km2/yr of floor made and taken down) of plate taken down: `arc_sourced_m`, 865 m,
    /// not Clift et al. 2009's 1412-1561 m over Clift's own 2.889 km2/yr (which the globe's 3.5-3.9 overshoots to 5.1-5.4 km3/yr).
    pub arc_sourced: bool,
    /// GLOBE LAND v17: a sea shut inside one plate's continent (`close_basins`) closes by shortening: the plate's nearest open-coast
    /// continental parcel moves onto the shut sea's place with its own crust, the sea parcel's sediment and crust going with it, so the
    /// continent's area and its crust's volume are conserved (v14 turned the sea into continent: 0.0020-0.0025 of the globe per epoch).
    pub basin_shorten: bool,
    /// GLOBE LAND v17: `trench_loss`'s measured retreat (Clift & Vannucchi 2004 Table 2: 2.70 km/Myr on ACTIVE erosive margins' forearcs)
    /// acts on an unstretched overriding parcel only; a stretched passive margin (`beta` over 1: the shelf's crust) that a trench has come
    /// to lies under keeps Clift et al. 2009's per-area forearc rate (v16 put 45 % of its retreat on stretched parcels and realised 54 % of
    /// its retreated area from them).
    pub erosive_active: bool,
    /// GLOBE LAND v19: subduction starts only where it is forced (Stern 2004; Stern & Gerya 2018, `globeland19.md`): at a weak zone that an
    /// existing plate boundary closes on (induced, A1), or on the margin of a continent a collision joined this epoch (transference, A1).
    /// v2-v18 broke every old passive margin by B1 (spontaneous: sediment loading at the continent-ocean transition).
    pub induced_init: bool,
    /// GLOBE LAND v19: with `graded_plain`, the load that passes the plain reaches the coast where the land's nearest sea cell is (spread along the coast),
    /// not at the one cell the river tree's flood entered by (which stacked it, filled the deep cells beside the mouth first and left the shelf thin).
    pub plain_fix: bool,
    /// GLOBE LAND v19: the share of a river's load its plain may keep under `plain_fix`; the rest goes on to the coast. `PLAIN_KEEP`
    /// is a judgment (scanned, docs/WORLD-GLOBE.md s45): no floodplain-trapped share was read (`source notes: globeland19.md` 2).
    /// `GLOBE_PLAIN_KEEP` overrides it for the scan only; unset, the default world does not read the environment.
    pub plain_keep: f64,
}

impl Land {
    /// GLOBE LAND v19: the keep a run uses: this preset's, or `GLOBE_PLAIN_KEEP` where the scan sets it (a share in 0..=1).
    pub fn keep(&self) -> f64 {
        std::env::var("GLOBE_PLAIN_KEEP").ok().and_then(|s| s.parse::<f64>().ok()).filter(|k| (0.0..=1.0).contains(k)).unwrap_or(self.plain_keep)
    }
    pub fn off() -> Land {
        Land::default()
    }
    /// Every switch this lane recommends.
    pub fn on() -> Land {
        Land { porous_sed: true, deep_rain: true, ..Land::default() }
    }
    /// GLOBE LAND v2: `on` with the continents worn by Earth's relief for their height (docs/WORLD-GLOBE.md section 28;
    /// `earth_start`, `earth_area` and `ahnert_intercept` are measured there and left out).
    pub fn v2() -> Land {
        Land { relief_by_height: true, ..Land::on() }
    }
    /// GLOBE LAND v3: `v2` with every v3 switch (docs/WORLD-GLOBE.md section 29).
    pub fn v3() -> Land {
        Land { margin_subducts: true, forearc_retreat: true, trench_regime: true, wedge_taper: true, hot_backarc: true, ..Land::v2() }
    }
    /// GLOBE LAND v4: `v3` with the lithosphere's heat from its own history instead of v3's backarc band, hot roots past
    /// the eclogite depth foundering, the map standing each parcel's crust over the area it covers, and arcs counting as
    /// continent at a continental arc's crust (docs/WORLD-GLOBE.md section 30).
    pub fn v4() -> Land {
        Land { hot_backarc: false, thermal: true, founder: true, raster_cover: true, arc_thick: true, ..Land::v3() }
    }
    /// GLOBE LAND v5: `v4` with arcs grown across their arc and backarc, plates driven by Forsyth & Uyeda's forces and
    /// shelves planed across the sea's swings (docs/WORLD-GLOBE.md section 31).
    pub fn v5() -> Land {
        Land { arc_spread: true, plate_drive: true, shelf: true, ..Land::v4() }
    }
    /// GLOBE LAND v6: `v5` with arc roots standing at their own density, trenches carrying their slabs and continental
    /// margins tapering across their width (docs/WORLD-GLOBE.md section 32).
    pub fn v6() -> Land {
        Land { arc_root: true, slab_life: true, margin_taper: true, ..Land::v5() }
    }
    /// GLOBE LAND v7: `v6` with the map's one parcel per cell, rifted margins across their width and laid at the start,
    /// sediment on an elastic plate and coasts built out to their coastal plains, and without v5's `shelf`: once the map's
    /// holes are gone, its planing cuts every low coast to a platform under the sea (docs/WORLD-GLOBE.md section 33).
    pub fn v7() -> Land {
        Land { cover_match: true, rift_neck: true, margin_flex: true, start_margins: true, coastal_plain: true, shelf: false, ..Land::v6() }
    }
    /// GLOBE LAND v8: `v7` with the map remapped by area across the cells that straddle the continent-ocean boundary
    /// (without v6's `margin_taper`, whose strips the straddling cells replace), the first continents' interiors at
    /// CRUST1.0's thickness, ridges pushing by their floor's age, overriding plates drawn no faster than their slabs
    /// allow, and the deep sea's share of the load at the Ganga-Brahmaputra's (docs/WORLD-GLOBE.md section 34).
    /// `thermal_earth`, `slab_mass` and `keel_drag` are measured and kept off.
    pub fn v8() -> Land {
        Land {
            area_remap: true,
            straddle: true,
            margin_taper: false,
            start_inland: true,
            ridge_age: true,
            suction_cap: true,
            deep_flux: true,
            ..Land::v7()
        }
    }
    /// GLOBE LAND v9: `v8` with continents stretched across their rift zones until breakup (docs/WORLD-GLOBE.md section
    /// 35). `plate_merge` and `thermal_earth` are measured and kept off.
    pub fn v9() -> Land {
        Land { rift_zone: true, ..Land::v8() }
    }
    /// GLOBE LAND v10: `v9` with each first continent's columns carrying their own compensation below the crust, laid
    /// with the spread of Earth's untouched interiors (docs/WORLD-GLOBE.md section 36). `slow_rift` and `keep_slabs`
    /// are measured and kept off.
    pub fn v10() -> Land {
        Land { column_anchor: true, ..Land::v9() }
    }
    /// GLOBE LAND v11: `v10` with the craton keel's buoyancy (docs/WORLD-GLOBE.md section 37).
    pub fn v11() -> Land {
        Land { keel: true, ..Land::v10() }
    }
    /// GLOBE LAND v12: `v10` with the graded plain along the whole river (docs/WORLD-GLOBE.md section 38); no keel.
    pub fn v12() -> Land {
        Land { river_route: true, graded_plain: true, ..Land::v10() }
    }
    /// GLOBE LAND v14: `v12` with crustal collapse and the margin's polarity (docs/WORLD-GLOBE.md s40). `concave_plain` is
    /// measured and kept off: it drains the interiors (far-end height 206 m against v12's 432 and Earth's 877).
    pub fn v14() -> Land {
        Land { collapse: true, margin_polarity: true, ..Land::v12() }
    }
    /// GLOBE LAND v16: `v14` with the continental forearc retreating at Clift & Vannucchi 2004's measured rate (docs/WORLD-GLOBE.md s42).
    pub fn v16() -> Land {
        Land { trench_loss: true, ..Land::v14() }
    }
    /// GLOBE LAND v17: `v16` with the retreat's progress carried to the parcels that survive, the arc at its sourced rate and the shut
    /// seas closed by shortening (docs/WORLD-GLOBE.md s43).
    pub fn v17() -> Land {
        Land { eaten_heir: true, arc_sourced: true, basin_shorten: true, ..Land::v16() }
    }
    /// GLOBE LAND v18: the ablation's pick (docs/WORLD-GLOBE.md s44): `v10` with collapse, the margin's polarity, and the continental forearc's
    /// retreat at its measured rate with the retreat's progress carried to the parcels that survive (`trench_loss`, `eaten_heir`). Without
    /// v12's graded plain (it costs the shelf rows: coast on shelf 0.29 -> 0.21, shelf share 0.075 -> 0.033 on the four-seed mean), without v17's
    /// arc at its sourced rate (the rule: 7 rows won, 3 tied, 2 lost against 9 won) and without v17's shortening of shut seas (it buys nothing
    /// back: the area is held by the retreat).
    pub fn v18() -> Land {
        Land { collapse: true, margin_polarity: true, trench_loss: true, eaten_heir: true, ..Land::v10() }
    }
    /// GLOBE LAND v19: `v18` with subduction initiation only where it is forced (`induced_init`: Stern 2004; Stern & Gerya 2018 A1).
    /// This is the globe's default since GLOBE LAND v19 (docs/WORLD-GLOBE.md s45): on six seeds (four of the scan, two held out) it is
    /// better than v18 on 8 rows and worse on 4, none of the losses a row v18 won (coast land 944 -> 889 m, coast sea -1187 -> -1064 m,
    /// coast on shelf 0.287 -> 0.295, shelf share 0.078 -> 0.082, wear 2.91 -> 2.77 km3/yr, crust TV 0.150 -> 0.129), and under v18 every
    /// initiation was spontaneous (83-95 a run, none forced) where the source calls that class rare.
    pub fn v19() -> Land {
        Land { induced_init: true, ..Land::v18() }
    }
    /// GLOBE LAND v19, the plain set (NOT the default; `GLOBE_LAND=v19p`): `v19` with v12's graded plain back, the load that passes the
    /// plain delivered to the coast spread along it (`plain_fix`) and a third of it kept in the plain (`PLAIN_KEEP`). It beat v18 on 9 rows
    /// of the four-seed scan, but on two seeds held out the shelf rows did not recover (coast on shelf 0.274 -> 0.264, shelf share
    /// 0.083 -> 0.078, each split by seed); only the interior height held (273 -> 293 m, both seeds). docs/WORLD-GLOBE.md s45.
    pub fn v19p() -> Land {
        Land { graded_plain: true, river_route: true, plain_fix: true, plain_keep: PLAIN_KEEP, ..Land::v19() }
    }
    /// The land the world is made with by default: `v19` (`Land::v19`, since GLOBE LAND v19). `Land::v18()` is the default before it
    /// (every number the same to the bit as its id, 8cc47033) and `Land::off()` the world before v18 (ecc9b1c2); both stay reachable:
    /// `Globe::start_with(.., Land::v18())`, `Globe::start(..).with_land(Land::off())`, `GLOBE_LAND=v18` / `off`.
    pub fn standard() -> Land {
        Land::v19()
    }
    /// For diagnostics: `GLOBE_LAND` = "on", "off" or a comma list of switch names ("porous").
    pub fn from_env() -> Land {
        let v = std::env::var("GLOBE_LAND").unwrap_or_default();
        match v.as_str() {
            "on" => Land::on(),
            "v2" => Land::v2(),
            "v2start" => Land { earth_start: true, ..Land::v2() },
            "v3" => Land::v3(),
            "v4" => Land::v4(),
            "v5" => Land::v5(),
            "v6" => Land::v6(),
            "v7" => Land::v7(),
            "v8" => Land::v8(),
            "v9" => Land::v9(),
            "v10" => Land::v10(),
            "v11" => Land::v11(),
            "v12" => Land::v12(),
            "v14" => Land::v14(),
            "v16" => Land::v16(),
            "v17" => Land::v17(),
            "v18" => Land::v18(),
            "v19" => Land::v19(),
            "v19p" => Land::v19p(),
            "" => Land::standard(),
            "off" => Land::off(),
            list => {
                let has = |w: &str| list.split(',').any(|x| x == w);
                // GLOBE LAND v6: a preset word in a list is the preset with the named switches added (v6, v5)
                let base = if has("v19") { Land::v19() } else if has("v18") { Land::v18() } else if has("v17") { Land::v17() } else if has("v16") { Land::v16() } else if has("v14") { Land::v14() } else if has("v12") { Land::v12() } else if has("v11") { Land::v11() } else if has("v10") { Land::v10() } else if has("v9") { Land::v9() } else if has("v8") { Land::v8() } else if has("v7") { Land::v7() } else if has("v6") { Land::v6() } else if has("v5") { Land::v5() } else { Land::off() };
                Land {
                    porous_sed: base.porous_sed || list.split(',').any(|w| w == "porous" || w == "on" || w == "v2" || w == "v3" || w == "v4"),
                    deep_rain: base.deep_rain || list.split(',').any(|w| w == "rain" || w == "on" || w == "v2" || w == "v3" || w == "v4"),
                    featureless_floor: base.featureless_floor || list.split(',').any(|w| w == "featureless"),
                    relief_by_height: base.relief_by_height || list.split(',').any(|w| w == "relief" || w == "v2" || w == "v3" || w == "v4"),
                    earth_start: base.earth_start || list.split(',').any(|w| w == "earthstart" || w == "eartharea"),
                    earth_area: base.earth_area || list.split(',').any(|w| w == "eartharea"),
                    ahnert_intercept: base.ahnert_intercept || list.split(',').any(|w| w == "intercept"),
                    margin_subducts: base.margin_subducts || list.split(',').any(|w| w == "margins" || w == "v3" || w == "v4"),
                    forearc_retreat: base.forearc_retreat || list.split(',').any(|w| w == "retreat" || w == "v3" || w == "v4"),
                    trench_regime: base.trench_regime || list.split(',').any(|w| w == "regime" || w == "v3" || w == "v4"),
                    wedge_taper: base.wedge_taper || list.split(',').any(|w| w == "taper" || w == "v3" || w == "v4"),
                    hot_backarc: base.hot_backarc || list.split(',').any(|w| w == "hot" || w == "v3"),
                    thermal: base.thermal || list.split(',').any(|w| w == "thermal" || w == "v4"),
                    thermal_backarc: base.thermal_backarc || list.split(',').any(|w| w == "backarc"),
                    founder: base.founder || list.split(',').any(|w| w == "founder" || w == "v4"),
                    raster_cover: base.raster_cover || list.split(',').any(|w| w == "cover" || w == "v4"),
                    arc_thick: base.arc_thick || list.split(',').any(|w| w == "arcthick" || w == "v4"),
                    arc_spread: base.arc_spread || list.split(',').any(|w| w == "arcspread"),
                    plate_drive: base.plate_drive || list.split(',').any(|w| w == "drive"),
                    // GLOBE LAND v7 (diagnostics): "noshelf" takes the preset's `shelf` off
                    shelf: (base.shelf || list.split(',').any(|w| w == "shelf")) && !has("noshelf"),
                    arc_root: base.arc_root || has("arcroot"),
                    slab_life: base.slab_life || has("slab"),
                    margin_taper: (base.margin_taper || has("taper6")) && !has("notaper"),
                    plate_life: base.plate_life || has("life"),
                    cover_match: base.cover_match || has("match"),
                    rift_neck: base.rift_neck || has("neck"),
                    margin_flex: base.margin_flex || has("flex"),
                    start_margins: base.start_margins || has("startmargins"),
                    coastal_plain: base.coastal_plain || has("plain"),
                    river_route: (base.river_route || has("rivers")) && !has("norivers"),
                    area_remap: base.area_remap || has("remap") || has("straddle"),
                    straddle: base.straddle || has("straddle"),
                    slab_mass: base.slab_mass || has("slabmass"),
                    keel_drag: base.keel_drag || has("keel"),
                    thermal_earth: base.thermal_earth || has("thermearth"),
                    ridge_age: base.ridge_age || has("ridgeage"),
                    deep_flux: base.deep_flux || has("deepflux"),
                    suction_cap: base.suction_cap || has("suction"),
                    // GLOBE LAND v10 (diagnostics): "nostartinland" takes the preset's `start_inland` off
                    start_inland: (base.start_inland || has("startinland")) && !has("nostartinland"),
                    rift_zone: base.rift_zone || has("riftzone") || has("slowrift") || base.slow_rift,
                    plate_merge: base.plate_merge || has("merge"),
                    no_wear: has("nowear"),
                    column_anchor: base.column_anchor || has("anchor"),
                    keel: base.keel || has("keel"),
                    graded_plain: (base.graded_plain || has("graded")) && !has("nographed"),
                    slow_rift: base.slow_rift || has("slowrift"),
                    keep_slabs: base.keep_slabs || has("keepslabs"),
                    // GLOBE LAND v14 (diagnostics): "nocollapse" etc. take the preset's switch off
                    collapse: (base.collapse || has("collapse")) && !has("nocollapse"),
                    margin_polarity: (base.margin_polarity || has("polarity")) && !has("nopolarity"),
                    concave_plain: (base.concave_plain || has("concave")) && !has("noconcave"),
                    // GLOBE LAND v16 (diagnostics): "notrenchloss" takes the preset's switch off
                    trench_loss: (base.trench_loss || has("trenchloss")) && !has("notrenchloss"),
                    // GLOBE LAND v17 (diagnostics): "noeatenheir" etc. take the preset's switch off
                    eaten_heir: (base.eaten_heir || has("eatenheir")) && !has("noeatenheir"),
                    arc_sourced: (base.arc_sourced || has("arcsourced")) && !has("noarcsourced"),
                    basin_shorten: (base.basin_shorten || has("shorten")) && !has("noshorten"),
                    erosive_active: (base.erosive_active || has("erosiveactive")) && !has("noerosiveactive"),
                    induced_init: (base.induced_init || has("inducedinit")) && !has("noinducedinit"),
                    plain_fix: (base.plain_fix || has("plainfix")) && !has("noplainfix"),
                    // GLOBE LAND v19 (diagnostics): "keep=0.3" sets the share in a list
                    plain_keep: list.split(',').find_map(|w| w.strip_prefix("keep=")).and_then(|k| k.parse::<f64>().ok()).filter(|k| (0.0..=1.0).contains(k)).unwrap_or(base.plain_keep),
                }
            }
        }
    }
}

impl Globe {
    /// Set the land switches and solve the sea again under them. `Land::earth_start` changes the first state: a globe
    /// still at its start is laid again (`start_with`); one that has run cannot take it (panics).
    pub fn with_land(mut self, land: Land) -> Globe {
        if land.earth_start != self.land.earth_start || land.earth_area != self.land.earth_area || land.start_margins != self.land.start_margins || land.start_inland != self.land.start_inland || land.column_anchor != self.land.column_anchor {
            assert!(self.rows.is_empty() && self.snaps.is_empty() && self.ledger == Ledger::default(), "earth_start is a start: set it before the globe runs");
            return Globe::start_with(self.seed, self.grid.n, self.facts.clone(), land);
        }
        self.land = land;
        if land.raster_cover {
            self.raster();
        }
        self.flex();
        self.sea_m = self.solve_sea();
        self
    }
}

/// Crosby, McKenzie & Sclater 2006 (GJI 166:553, sec. 3.4; `globeland.md` 1c): their burial density of sea-floor
/// sediment, "1.75 Mg m-3 at a depth of 250 m and ... 2.0 Mg m-3 at a depth of 700 m, with the added constraint that
/// the sediment density cannot exceed 2.8 Mg m-3", linear in depth: rho(z) = SED_RHO0 + SED_RHO_PER_M z.
pub const SED_RHO_PER_M: f64 = (2000.0 - 1750.0) / (700.0 - 250.0);
pub const SED_RHO0: f64 = 1750.0 - SED_RHO_PER_M * 250.0;
pub const SED_RHO_MAX: f64 = 2800.0;

/// The burial depth where the law reaches 2.8 Mg/m3, m (2140 m).
fn sed_full_m() -> f64 {
    (SED_RHO_MAX - SED_RHO0) / SED_RHO_PER_M
}

/// GLOBE LAND: how high a column's sediment stands in the dry frame, m, for `book_m` of it (the book's whole m3 over
/// the area: crust worn off at `RHO_C`). judgment: the grains are the crust they were worn from (`RHO_C` = 2800, so the
/// book's volume is the grains' volume and the 2.8 Mg/m3 cap is no pores left), and the pores are full of water
/// (under the sea, and on land below the water table). Under the sea the column of bulk thickness T and mass q per
/// area raises the floor by Crosby's eq. (1), (rho_m T - q) / (rho_m - rho_w); with q = rho_w T + (rho_g - rho_w) T_s
/// that is, in the dry frame, (T (rho_m - rho_w) - (rho_g - rho_w) T_s) / rho_m, where T_s = book_m is the grains'
/// thickness and T solves T_s = Int_0^T (rho(z) - rho_w) / (rho_g - rho_w) dz. The pores' water is not the sea's (the
/// sea is the world's free water). Version 6's law, book_m (rho_m - RHO_S) / rho_m, is the pore-free case at 2400.
pub fn porous_sed_dry_m(book_m: f64) -> f64 {
    if book_m <= 0.0 {
        return 0.0;
    }
    let (rg, rw) = (SED_RHO_MAX, RHO_W);
    let b = SED_RHO0 - rw;
    let k = SED_RHO_PER_M;
    let zc = sed_full_m();
    let fc = b * zc + 0.5 * k * zc * zc;
    let f = book_m * (rg - rw);
    let t = if f <= fc { (-b + (b * b + 2.0 * k * f).sqrt()) / k } else { zc + (f - fc) / (rg - rw) };
    (t * (RHO_M - rw) - (rg - rw) * book_m) / RHO_M
}

/// The inverse of `porous_sed_dry_m`: the book's sediment thickness, m, that stands `dry` m in the dry frame.
pub fn porous_sed_of_dry(dry: f64) -> f64 {
    if dry <= 0.0 {
        return 0.0;
    }
    let (rg, rw, rm) = (SED_RHO_MAX, RHO_W, RHO_M);
    let b = SED_RHO0 - rw;
    let k = SED_RHO_PER_M;
    let zc = sed_full_m();
    // over the law's depth: dry rho_m = T (rho_m - rho_w) - (b T + k T^2 / 2), a quadratic in T
    let a1 = (rm - rw) - b;
    let dc = (a1 * zc - 0.5 * k * zc * zc) / rm;
    let t = if dry <= dc { (a1 - (a1 * a1 - 2.0 * k * dry * rm).sqrt()) / k } else { zc + (dry - dc) * rm / (rm - rg) };
    let f = if t <= zc { b * t + 0.5 * k * t * t } else { b * zc + 0.5 * k * zc * zc + (t - zc) * (rg - rw) };
    f / (rg - rw)
}

/// GLOBE LAND: Straume et al. 2019 (GlobSed; `globeland.md` 3a, Table 3): of the ~3.37e8 km3 of sediment in the oceans,
/// ~1.13e8 km3 lies on the "deep ocean", oceanic floor more than 200 km from the continent-ocean boundary (mean 404 m),
/// the rest on the margins and the floor near them. judgment: the share of a coast's worn load that bypasses its shelf
/// and settles over the deep floor is that standing share, 1.13 / 3.37 = 0.335 (a stock is not a flux: the deep floor's
/// sediment is subducted with it while margins keep theirs; and Earth's deep-sea stock holds biogenic ooze a lifeless
/// world does not make).
pub const DEEP_SHARE: f64 = 1.13 / 3.37;

impl Globe {
    /// GLOBE LAND: lay `vol` m3 of fine load (`arc` of it worn off arc-made crust) over the deep floor, every deep cell
    /// (`Margin::Deep`: deeper than the shelf break and beside no land or shelf) taking its area's share, whole m3, on
    /// the parcel standing in it; the last cell takes what rounding leaves. judgment: the fine fraction (suspension and
    /// wind) spreads over the whole ocean, not one plate's.
    fn deep_rain(&mut self, h: &[f64], vol: i64, arc: i64) {
        if vol <= 0 {
            return;
        }
        let r2 = self.facts.radius_m * self.facts.radius_m;
        let deep: Vec<usize> = (0..h.len()).filter(|&c| self.margin_with(c, |k| h[k]) == Margin::Deep).collect();
        let total: f64 = deep.iter().map(|&c| self.grid.sr[c] * r2).sum();
        let Some(&last) = deep.last() else {
            return;
        };
        let (mut left, mut arc_left) = (vol, arc);
        for &c in &deep {
            let v = if c == last { left } else { ((vol as f64 * self.grid.sr[c] * r2 / total).floor() as i64).min(left) };
            if v <= 0 {
                continue;
            }
            let a = if c == last { arc_left } else { share_of(v, arc_left, left) };
            let k = self.owner[c] as usize;
            self.parcels[k].sed_m3 += v;
            self.parcels[k].sed_arc_m3 += a;
            if self.watch == Some(self.parcels[k].id) {
                self.watched[2] += v;
            }
            left -= v;
            arc_left -= a;
        }
        self.ledger.rained_m3 += i128::from(vol);
    }
}

/// GLOBE LAND: Hillier & Watts 2005 (JGR 110 B02405, [83]-[84]; `globeland.md` 2): North Pacific depths with seamounts,
/// islands, plateaus and swells removed and corrected for sediment loading, "z = 3010 + 307 sqrt(t) for t <= 85 Ma and z
/// = 6120 - 3010 exp(-0.026 t) for t > 85 Ma", m below the sea. Stein & Stein's GDH1 "was fit to the bathymetry ...
/// without removing anomalously shallow regions such as hotspot islands and oceanic plateaus" (Korenaga et al., in
/// `seafloor-depth.md` 3); Hillier & Watts: such curves are "considerably (500 m) shallower for t > 80 Ma".
pub fn featureless_depth_m(age_myr: f64) -> f64 {
    let t = age_myr.max(0.0);
    if t <= 85.0 { 3010.0 + 307.0 * t.sqrt() } else { 6120.0 - 3010.0 * (-0.026 * t).exp() }
}

// GLOBE LAND v2 (12-04): the continents wear down where they stand, not only at their edges, and start as Earth's.
// Diagnosis and numbers: docs/WORLD-GLOBE.md section 28; sources source notes: globeland2.md.

/// Earth's land relief by height (my measure on ETOPO1, NOAA NGDC 1' Ice Surface via ERDDAP `etopo180`, the full grid;
/// `globeland2.md` 1): the whole land outside the ice sheets cut into cells of the n64 globe's size (144 km), and in each
/// cell at least 90 % land the mean over its whole 20 x 20 km squares of (highest - lowest), Ahnert 1970's "mean relief"
/// (`denudation.md` 3.2); the area-weighted mean of that relief in bins of the cell's mean height: (mean height of the
/// bin's cells, mean relief), m. 5,578 cells, 116e6 km2. The scatter within a bin is wide (the 25-75 % range at 900 m
/// is 199-766 m); the mean is what a cell's wear sums. Above the last bin (Tibet's plateau, the highest ground Earth
/// has at this cell size) the relief keeps that bin's ratio to height (judgment: no Earth cell to measure; it keeps a
/// pile past Earth's heights, such as a trench wedge's sediment stacked on one parcel, wearing back as the old
/// neighbour relief did).
pub const RELIEF_BY_HEIGHT: [(f64, f64); 16] = [
    (0.0, 0.0),
    (64.0, 58.0),
    (150.0, 108.0),
    (250.0, 155.0),
    (347.0, 185.0),
    (447.0, 219.0),
    (545.0, 287.0),
    (695.0, 400.0),
    (900.0, 510.0),
    (1115.0, 481.0),
    (1358.0, 592.0),
    (1713.0, 858.0),
    (2200.0, 1027.0),
    (2727.0, 1437.0),
    (3567.0, 1391.0),
    (4676.0, 1058.0),
];

/// Montgomery & Brandon 2002 (EPSL 201:481, eq. 2, Fig. 4; `denudation.md` 3.1): erosion runs away as the mean local
/// relief nears Rc = 1500 m, E = E0 + K Rz / (1 - (Rz/Rc)^2), their Rz the relief within 10 km circles. On the same
/// ETOPO1 cells the 20 km squares' relief is 1.677 x the 10 km squares' (my measure, `globeland2.md` 1): Rc in Ahnert's
/// relief is 1500 x 1.677 = 2515 m.
pub const MB_RC_M: f64 = 1500.0;
/// Ahnert 1970 Fig. 3 (`denudation.md` 3.2): d = 0.0001535 h - 0.01088 m per 1000 yr, r = 0.98; the intercept, m/Myr
/// (`Land::ahnert_intercept`). On ETOPO1's land with the table and the threshold it wears 1.52 km3/yr (1.89 without).
pub const AHNERT_INTERCEPT_M_MYR: f64 = 10.88;
pub const R20_PER_R10: f64 = 1.677;

/// Earth's mean 20-km relief for a land cell `h` m high (`RELIEF_BY_HEIGHT`, linear between bins), m.
pub fn relief_of_height_m(h: f64) -> f64 {
    let t = &RELIEF_BY_HEIGHT;
    if h <= 0.0 {
        return 0.0;
    }
    for w in t.windows(2) {
        let ((x0, y0), (x1, y1)) = (w[0], w[1]);
        if h <= x1 {
            return y0 + (y1 - y0) * (h - x0) / (x1 - x0);
        }
    }
    let (xl, yl) = t[t.len() - 1];
    yl * h / xl
}

/// The relief Ahnert's law wears a land cell of height `h` by, m: Earth's relief for that height raised by Montgomery
/// & Brandon's threshold, R / (1 - (R / Rc)^2) with Rc in Ahnert's relief (`MB_RC_M` x `R20_PER_R10`). On ETOPO1's land
/// this law with `AHNERT_PER_MYR` x `long_term_share` wears 1.89 km3/yr (1.73 without the threshold) against Clift
/// 2009's long-term 1.77 (`globeland2.md` 1): the law and the land's relief close the world's sediment book.
pub fn wear_relief_m(h: f64) -> f64 {
    let r = relief_of_height_m(h);
    let x = (r / (MB_RC_M * R20_PER_R10)).min(0.9);
    r / (1.0 - x * x)
}

/// ETOPO1 (the same grid, my measure; `globeland2.md` 2): the height against the sea, m, at each share of the surface
/// counted from the top, at 0.0005 and then every 0.01 to 0.45 (the Antarctic and Greenland ice surfaces included).
pub const ETOPO1_TOP_M: [f64; 46] = [
    5313.0, 3377.0, 2632.0, 2069.0, 1657.0, 1387.0, 1203.0, 1064.0, 935.0, 811.0, 705.0, 618.0, 549.0, 491.0, 443.0, 401.0, 363.0, 327.0, 294.0, 261.0, 227.0,
    196.0, 167.0, 142.0, 117.0, 92.0, 67.0, 44.0, 19.0, 1.0, -15.0, -35.0, -59.0, -99.0, -167.0, -299.0, -516.0, -855.0, -1237.0, -1573.0, -1866.0, -2119.0,
    -2338.0, -2525.0, -2684.0, -2813.0,
];

/// GLOBE LAND v2 (`Land::earth_start`): the continental crust a first-continent cell `x` of the way down the surface
/// (its share counted from the highest cell) is laid with, m: the thickness that stands at ETOPO1's height there under
/// the globe's isostasy (a submerged height unloaded of its water to the dry frame), at most `THICKEST_M`. Laid from
/// the top of the seeded field down until the world's continental crust is used, it covers 0.36 of an Earth-sized
/// surface: ETOPO1's top 0.353 at the anchor holds 7.06e18 m3 and the top 0.4125 (Cogley's area) 7.95e18, against
/// Cogley's 7.2e18 (`globeland2.md` 2). judgment: the highest ground goes where the seeded field is highest (the caps'
/// middles).
pub fn earth_start_m(x: f64) -> f64 {
    let t = &ETOPO1_TOP_M;
    let z = if x <= 0.0005 {
        t[0]
    } else {
        let f = x / 0.01;
        let i = (f.floor() as usize).min(t.len() - 2);
        let x0 = if i == 0 { 0.0005 } else { i as f64 * 0.01 };
        let x1 = (i + 1) as f64 * 0.01;
        if x >= 0.45 { t[t.len() - 1] } else { t[i] + (t[i + 1] - t[i]) * (x - x0) / (x1 - x0) }
    };
    let dry = if z >= 0.0 { z } else { z * (RHO_M - RHO_W) / RHO_M };
    (SEA_LEVEL_CRUST_M + dry * RHO_M / (RHO_M - RHO_C)).min(THICKEST_M)
}

// GLOBE LAND v3 (12-04): the continents lose crust and area where Earth's do, the trench's sediment holds its taper, and
// backarcs stand on their heat. Diagnosis and numbers: docs/WORLD-GLOBE.md section 29; sources
// source notes: globeland3.md.

/// Clift, Vannucchi & Phipps Morgan 2009 Table 8 (`globe-v2.md` 1c): "Passive margins in collisions 0.43" km3/yr, one of
/// the sinks `CLIFT_OTHER_NET_KM3_YR` nets out of the arc.
pub const CLIFT_MARGINS_KM3_YR: f64 = 0.43;

/// Arc crust added per area of plate taken down when `Land::margin_subducts` takes the subducted margins down as parcels,
/// m: Clift's arc less the other sinks and sources but for the margins, 1180 m (`arc_per_area_m` nets them too: 1031).
pub fn arc_per_area_margins_m() -> f64 {
    (CLIFT_ARC_KM3_MYR - (CLIFT_OTHER_NET_KM3_YR - CLIFT_MARGINS_KM3_YR) * 1.0e6) / CLIFT_DOWN_KM2_MYR * 1000.0
}

/// Clift & Vannucchi 2004 (Rev. Geophys. 42 RG2001, abstract; `globeland3.md` 1): "Tectonic erosion is favored in
/// regions where convergence rates exceed 6 +/- 0.1 cm yr-1 and where the sedimentary cover is <1 km. Accretion
/// preferentially occurs in regions of slow convergence (<7.6 cm yr-1) and/or trench sediment thicknesses >1 km."
/// judgment: erosive where both erosion conditions hold (the 6-7.6 cm/yr overlap goes to the sediment). In m/Myr and m.
pub const CV_EROSIVE_M_MYR: f64 = 60.0e3;
/// Clift & Vannucchi 2004 Table 2 (`globeland3.md` 1e, my length-weighted mean over its 19 erosive margins, 22,925 km): the trench
/// retreats 2.70 km/Myr, and "for each kilometer of landward advance of the trench a matching kilometer of normal thickness
/// crust, on which the arc is built, must be lost" (sec. 7). Their volume is 1.98 km3/yr; Clift et al. 2009 Table 1 books 1.33.
pub const TRENCH_RETREAT_M_MYR: f64 = 2700.0;

/// GLOBE LAND v17: Scholl & von Huene 2009 (Geol. Soc. London Spec. Publ. 318:105-125, abstract read: `globeland4.md` 3B-a): "The
/// average long-term rate of arc magmatic additions extracted from modern OMSZs and older CSSZs is thus evaluated at 2.7 AU" (1 AU =
/// 1 km3/yr: intra-oceanic arcs 1.5, continental margins 1.0, collision zones 0.2), km3/yr.
pub const ARC_SOURCED_KM3_YR: f64 = 2.7;
/// Becker, Conrad & Lithgow-Bertelloni 2009's fit to the age grid, "C0' = 3.12 +/- 0.07 km^2/yr" (`plate-cooling.md` 2a; Rowley 2002's
/// 2.7 +/- 0.2 in `globeland.md` 1c): the floor Earth makes and takes down each year, km2/yr.
pub const EARTH_DOWN_KM2_YR: f64 = 3.12;
/// The arc's crust per area of plate taken down under `Land::arc_sourced`, m: 2.7 km3/yr over 3.12 km2/yr, 865 m.
pub fn arc_sourced_m() -> f64 {
    ARC_SOURCED_KM3_YR / EARTH_DOWN_KM2_YR * 1000.0
}
pub const CV_SED_M: f64 = 1000.0;

/// Clift et al. 2009 Table 1's 19 erosive margins (the rows with forearc eroded; 22,925 km, 57 % of the length, Clift &
/// Vannucchi's "57% of the global active margins"): their L x convergence, km2/Myr (my sum; `globeland3.md` 2).
pub const CLIFT_EROSIVE_DOWN_KM2_MYR: f64 = 2_010_250.0;
/// The 13 accretionary rows: sediment delivered and subducted, km3/Myr (my sums).
pub const CLIFT_ACC_SED_IN_KM3_MYR: f64 = 1_456_584.0;
pub const CLIFT_ACC_SED_DOWN_KM3_MYR: f64 = 1_178_474.0;

/// Forearc crust an erosive trench takes per area of plate it takes down, m: Table 1's forearc over its erosive rows'
/// L x convergence, 662 m (`forearc_m`, every trench at the mean: 461).
pub fn erosive_forearc_m() -> f64 {
    CLIFT_FOREARC_KM3_MYR / CLIFT_EROSIVE_DOWN_KM2_MYR * 1000.0
}
/// The share of the sediment reaching an accretionary trench that its wedge keeps: 1 - subducted / delivered over
/// Table 1's accretionary rows, 0.191 (Clift & Vannucchi 2004 Table 1's accretion efficiencies: 7-37 %).
pub fn accretionary_share() -> f64 {
    1.0 - CLIFT_ACC_SED_DOWN_KM3_MYR / CLIFT_ACC_SED_IN_KM3_MYR
}
/// Whether a trench closing at `v` m/Myr on floor carrying `sed_book_m` of sediment (the book's grains) is erosive
/// (`CV_EROSIVE_M_MYR`, `CV_SED_M`): the sediment's standing thickness is its porous column under `Land::porous_sed`
/// (`porous_sed_bulk_m`), else the book's.
pub fn regime_erosive(v: f64, sed_book_m: f64, land: &Land) -> bool {
    let t = if land.porous_sed { porous_sed_bulk_m(sed_book_m) } else { sed_book_m };
    v > CV_EROSIVE_M_MYR && t < CV_SED_M
}
/// The bulk thickness, m, of a porous sediment column holding `book_m` of grains (`porous_sed_dry_m`'s T).
pub fn porous_sed_bulk_m(book_m: f64) -> f64 {
    if book_m <= 0.0 {
        return 0.0;
    }
    let (rg, rw) = (SED_RHO_MAX, RHO_W);
    let b = SED_RHO0 - rw;
    let k = SED_RHO_PER_M;
    let zc = sed_full_m();
    let fc = b * zc + 0.5 * k * zc * zc;
    let f = book_m * (rg - rw);
    if f <= fc { (-b + (b * b + 2.0 * k * f).sqrt()) / k } else { zc + (f - fc) / (rg - rw) }
}

/// An accretionary wedge's cross-section at its critical taper, m2 per m of trench: Clift & Vannucchi 2004 Table 1's 13
/// accretionary margins, each W^2 tan(taper) / 2 (wedge width W from the trench to the backstop, the taper angle as
/// printed), weighed by length: 770 km2 (135 South Chile to 3,383 Nankai; my sums, `globeland3.md` 3). Davis, Suppe &
/// Dahlen 1983: a wedge grows self-similarly at its critical taper, so what it is fed past that it passes on; here, down
/// the trench. judgment: the wedge's grains are its bulk (a buried wedge is compacted).
pub const WEDGE_XS_M2: f64 = 770.3e6;

/// Currie & Hyndman 2006 (JGR 111 B08404, sec. 2 [24], [33]; `globeland3.md` 4): "the North America craton has generally
/// low elevation (<500 m) and average crustal thickness (40 km)", the Cordillera "high elevations (1.5-2 km) and thin
/// crust (32-35 km)"; Cascadia's backarc "1500-2000 m, whereas the crust is thin, averaging 33 km". The heat a backarc's
/// lithosphere holds over a craton's, as height in the dry frame: the elevation difference with the crust's own
/// difference (7 km at the globe's Airy 0.1515) put back, (1750 - 250) + 7000 x (rho_m - rho_c) / rho_m = 2561 m
/// (judgment: the ranges' middles). Hyndman et al. 2005 (GSA Today 15(2) p. 5): "a 200 C average temperature
/// difference to a depth of 150 km and a coefficient of thermal expansion of 3.5 x 10-5 per C will approximately
/// balance an elevation difference of 1 km"; 2561 m is ~510 C on that scale (Moho 800-900 C under backarcs against
/// 400-500 C under cratons, p. 4).
pub const HOT_BACKARC_M: f64 = 1500.0 + 7000.0 * (RHO_M - RHO_C) / RHO_M;
/// Hyndman et al. 2005 p. 4: "Current mobile belts are up to 1000 km wide and cover nearly a quarter of the continents".
/// judgment: the globe's anchor (35 km at the sea, Whitehead & Clift) is Earth's mix, so a cold column stands
/// HOT_BACKARC_M x 0.25 = 640 m under it and a hot one 1921 m over it.
pub const HOT_SHARE_EARTH: f64 = 0.25;
/// Currie & Hyndman 2006 Table 1: backarc widths 500, >400, 400, >250, >800, >900, >700, >600, >800, 600 km; judgment:
/// the middle of the printed numbers, 600 km from the trench's overriding cell.
pub const BACKARC_M: f64 = 600.0e3;
/// Hyndman et al. 2005 p. 6: after subduction stops, "a simple conductive model with an initial ~50-km-thick backarc
/// lithosphere and ... abrupt termination of convection to a depth of 250 km"; "most of the rapid decrease in heat flow
/// appears to be in the several hundred m.y. following the last thermotectonic event". judgment: the heat decays as the
/// first mode of a 250 km plate cooling, exp(-t / tau), tau = L^2 / (pi^2 kappa) = 201 Myr (kappa `LITH_KAPPA`).
pub const BACKARC_COOL_M: f64 = 250.0e3;
pub fn backarc_tau_myr() -> f64 {
    BACKARC_COOL_M * BACKARC_COOL_M / (std::f64::consts::PI * std::f64::consts::PI * LITH_KAPPA) / (1.0e6 * planet::YEAR_S)
}
/// How high a continental column stands on its lithosphere's heat over the anchor's mix, m: `age` Myr since it last
/// stood in an active backarc (None: never).
pub fn hot_uplift_m(age: Option<f64>) -> f64 {
    let f = age.map(|a| (-a.max(0.0) / backarc_tau_myr()).exp()).unwrap_or(0.0);
    HOT_BACKARC_M * (f - HOT_SHARE_EARTH)
}

impl Globe {
    /// GLOBE LAND v3 (`Land::margin_subducts`): whether a parcel is a stretched margin thin enough to go down: the
    /// margin's oceanward cell (made from the gap when the rift opened, `Globe::part`: born when it was stretched), still
    /// thinner than the crust that stands at the sea. Clift et al. 2009 sec. 5.1: "all the margin crystalline crust
    /// oceanwards of normal unrifted crust", their colliding margins 18 km thick over a 50-150 km continent-ocean
    /// transition. judgment: the oceanward cell (144 km at n = 64) is that transition; the landward cell that shared its
    /// crust is the continent's own thinned edge and stays, so a collision takes back the area its rift made. (Both
    /// stretched cells going down took 1.5-2.8 km3/yr on Earth n = 64, 3-6 x Clift's 0.43, and shrank the continents.)
    pub fn sinks(&self, a: &Parcel) -> bool {
        self.land.margin_subducts && a.kind == Kind::Continent && a.beta > 1.0 && a.born == a.stretched_at && a.thick_m() < SEA_LEVEL_CRUST_M
    }

    /// A parcel's column height in the dry frame, m, with the backarc's heat (`Land::hot_backarc`); without it,
    /// `Parcel::dry_m_with` to the bit.
    pub fn dry_of(&self, q: &Parcel) -> f64 {
        if self.land.raster_cover {
            // GLOBE LAND v4: the column's crust and sediment spread over the area it covers on the map
            let mut c = *q;
            c.area_m2 = self.area_of(q);
            return self.dry_of_heat(&c);
        }
        self.dry_of_heat(q)
    }

    /// `dry_of` on the parcel's own area.
    fn dry_of_heat(&self, q: &Parcel) -> f64 {
        let d = self.dry_of_heat_own(q);
        if self.anchor.is_empty() || q.kind != Kind::Continent {
            return d;
        }
        d + self.anchor_m(q)
    }

    /// GLOBE LAND v10 (`Land::column_anchor`): how much higher a continental column stands for its own compensation, m:
    /// its start's (`Globe::anchor`) thinned by its stretching since (the compensating layer thins with the crust).
    pub fn anchor_m(&self, q: &Parcel) -> f64 {
        self.anchor.get(&q.id).map(|&a| a / q.beta.max(1.0)).unwrap_or(0.0)
    }

    /// `dry_of_heat` without the column's own compensation (`anchor_m`).
    fn dry_of_heat_own(&self, q: &Parcel) -> f64 {
        let d = q.dry_m_with(self.now, &self.land);
        // GLOBE LAND v6 (`Land::arc_root`): the arc's root below the density crossover stands at its own density
        let d = if self.land.arc_root && q.kind == Kind::Continent { d + arc_root_m(q.thick_m(), q.arc_m3 as f64 / q.area_m2) } else { d };
        if self.land.thermal && q.kind == Kind::Continent {
            // GLOBE LAND v4: the column's own thermal history
            let age = self.heat_at.get(&q.id).map(|&t| self.now - t);
            if self.land.thermal_earth {
                // GLOBE LAND v8: between Earth's measured end members
                return d + thermal_earth_m(age);
            }
            if self.land.keel {
                // GLOBE LAND v11: the cold end's keel buoyancy
                return d + thermal_uplift_m(age) + keel_m(age);
            }
            return d + thermal_uplift_m(age);
        }
        if !self.land.hot_backarc || q.kind != Kind::Continent {
            return d;
        }
        d + hot_uplift_m(self.hot.get(&q.id).map(|&t| self.now - t))
    }

    /// GLOBE LAND v3 (`Land::forearc_retreat`): every continental parcel the erosion has eaten through (`eaten` past its
    /// area) goes: the trench steps landward. What crust and sediment it still carries (the arc's, built on it as it was
    /// eaten) moves to the nearest continental parcel of its plate within two spacings that stays (the arc migrates
    /// landward); with none, it goes down with the forearc (`lost_m3`, sediment to `down_m3`).
    fn retreat(&mut self, keep: &[bool], gone: &mut [bool], pts: &[V3], idx: &Index) {
        let r = self.facts.radius_m;
        let mut eat: Vec<usize> = (0..self.parcels.len())
            .filter(|&k| keep[k] && self.parcels[k].kind == Kind::Continent && self.eaten.get(&self.parcels[k].id).is_some_and(|&e| e >= self.parcels[k].area_m2))
            .collect();
        eat.sort_unstable();
        for &k in &eat {
            gone[k] = true;
        }
        for &k in &eat {
            let q = self.parcels[k];
            let prog = self.eaten.remove(&q.id).unwrap_or(0.0);
            self.trace.v17_realised_m2 += prog.min(q.area_m2);
            if q.beta > 1.0 {
                self.trace.v17_retreated_stretched_m2 += q.area_m2;
            }
            let excess = (prog - q.area_m2).max(0.0);
            let la = q.area_m2.sqrt() / r;
            let to = idx
                .within(&self.grid, pts, q.p, 2.0 * la)
                .into_iter()
                .map(|j| j as usize)
                .filter(|&j| j != k && keep[j] && !gone[j] && self.parcels[j].plate == q.plate && self.parcels[j].kind == Kind::Continent)
                .min_by(|&x, &y| angle(pts[x], q.p).total_cmp(&angle(pts[y], q.p)).then(x.cmp(&y)));
            match to {
                Some(j) => {
                    let d = &mut self.parcels[j];
                    d.cont_m3 += q.cont_m3;
                    d.arc_m3 += q.arc_m3;
                    d.sed_m3 += q.sed_m3;
                    d.sed_arc_m3 += q.sed_arc_m3;
                    self.ledger.retreat_moved_m3 += i128::from(q.cont_m3);
                    // GLOBE LAND v17 (`Land::eaten_heir`): the progress past the parcel's area goes on to the parcel its crust moved to
                    if self.land.eaten_heir && excess > 0.0 {
                        let id = self.parcels[j].id;
                        *self.eaten.entry(id).or_insert(0.0) += excess;
                        self.trace.v17_moved_m2 += excess;
                    } else {
                        self.trace.v17_dropped_m2 += excess;
                    }
                }
                None => {
                    self.trace.v17_dropped_m2 += excess;
                    self.lost_m3 += i128::from(q.cont_m3);
                    self.down_m3 += i128::from(q.sed_m3);
                    self.ledger.sed_down_m3 += i128::from(q.sed_m3);
                }
            }
            self.ledger.retreats += 1;
            self.ledger.retreat_m2 += q.area_m2;
        }
    }

    /// GLOBE LAND v3 (`Land::hot_backarc`): the continent of each overriding plate within `BACKARC_M` of a trench taking
    /// floor under it now stands in an active backarc.
    fn backarc_heat(&mut self, at: &[(V3, u16)]) {
        let r = self.facts.radius_m;
        let pts: Vec<V3> = self.parcels.iter().map(|q| q.p).collect();
        let hash = Hash::of(&pts, BACKARC_M / r);
        let now = self.now;
        let mut hit: Vec<usize> = Vec::new();
        for &(p, pl) in at {
            hit.extend(hash.within(&pts, p, BACKARC_M / r).into_iter().map(|k| k as usize).filter(|&k| self.parcels[k].plate == pl && self.parcels[k].kind == Kind::Continent));
        }
        for k in hit {
            if self.land.hot_backarc {
                self.hot.insert(self.parcels[k].id, now);
            }
            if self.land.thermal && self.land.thermal_backarc {
                self.heat_at.insert(self.parcels[k].id, now);
            }
        }
    }
}

// GLOBE LAND v4 (12-04): the continental lithosphere's thermal state from its own history, and the diagnostics that
// found why thick cold crust never survives. Diagnosis and numbers: docs/WORLD-GLOBE.md section 30; sources
// source notes: globeland4.md.

/// The trench line now (`Globe::trench_census`), km: by closing speed (under 20, 20-40, 40-60, 60-80, 80 and more mm/yr),
/// split into floor going under floor and floor going under (or against) continent; and of each speed bin, the length
/// whose sea-floor side carries under 1 km of sediment (`CV_SED_M`, porous column).
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct TrenchCensus {
    pub ocean_km: [f64; 5],
    pub cont_km: [f64; 5],
    pub thin_km: [f64; 5],
    /// GLOBE LAND v6: of the line (ocean and continent), what lies at a trench whose slab has reached the arc's depth
    /// (`SLAB_ARC_M`; all of it with `Land::slab_life` off): Bird's subduction zones, the rest his slow oceanic
    /// convergent boundaries.
    pub live_km: [f64; 5],
}

impl Globe {
    /// GLOBE LAND v4 (diagnostics): `trench_line_km`'s edges, binned by how fast the plates close across them, by what
    /// stands on the two sides and by the sediment on the floor side.
    pub fn trench_census(&self) -> TrenchCensus {
        let r = self.facts.radius_m;
        let plate_of = |c: usize| self.parcels[self.owner[c] as usize].plate;
        let kind_of = |c: usize| self.parcels[self.owner[c] as usize].kind;
        let slab = self.slab_cells();
        let per: Vec<[f64; 20]> = par_map(self.grid.centre.len(), |c| {
            let (a, p) = (plate_of(c), self.grid.centre[c]);
            let mut o = [0.0; 20];
            for &n in self.grid.near[c].iter().take(4) {
                let n = n as usize;
                let b = plate_of(n);
                if n < c || b == a || (kind_of(c) != Kind::Ocean && kind_of(n) != Kind::Ocean) {
                    continue;
                }
                let (mut ma, mut mb) = ([0.0f64; 3], [0.0f64; 3]);
                for &k in &self.grid.ring2[c] {
                    let k = k as usize;
                    let pk = plate_of(k);
                    if pk == a {
                        ma = add(ma, self.grid.centre[k], 1.0);
                    } else if pk == b {
                        mb = add(mb, self.grid.centre[k], 1.0);
                    }
                }
                let (ma, mb) = (norm(ma), norm(mb));
                let (v, head) = self.closing(a, b, ma, mb);
                if v > 0.0 && head {
                    let q = self.grid.centre[n];
                    let d = add(q, p, -dot(p, q));
                    let w = add(mb, ma, -dot(ma, mb));
                    let (ld, lw) = (dot(d, d).sqrt(), dot(w, w).sqrt());
                    if ld > 0.0 && lw > 0.0 {
                        let km = (dot(d, w) / (ld * lw)).abs() * self.grid.sr[c].sqrt() * r * 1.0e-3;
                        let i = ((v / 20.0e3).floor() as usize).min(4);
                        let cont = kind_of(c) == Kind::Continent || kind_of(n) == Kind::Continent;
                        o[if cont { 5 + i } else { i }] += km;
                        // the floor side's sediment (the thinner where both sides are floor)
                        let sed = [c, n]
                            .iter()
                            .filter(|&&x| kind_of(x) == Kind::Ocean)
                            .map(|&x| porous_sed_bulk_m(self.parcels[self.owner[x] as usize].sed_m()))
                            .fold(f64::MAX, f64::min);
                        if sed < CV_SED_M {
                            o[10 + i] += km;
                        }
                        if slab.as_ref().map(|v| v[c].max(v[n]) >= SLAB_ARC_M).unwrap_or(true) {
                            o[15 + i] += km;
                        }
                    }
                }
            }
            o
        });
        let mut t = TrenchCensus::default();
        for o in &per {
            for i in 0..5 {
                t.ocean_km[i] += o[i];
                t.cont_km[i] += o[5 + i];
                t.thin_km[i] += o[10 + i];
                t.live_km[i] += o[15 + i];
            }
        }
        t
    }
}

/// Hyndman, Currie & Mazzotti 2005 (GSA Today 15(2) p. 6; `globeland3.md` 3c): a backarc cools after its subduction
/// stops as "a simple conductive model with an initial ~50-km-thick backarc lithosphere and an underlying adiabatic
/// asthenosphere ... the limiting case of abrupt termination of convection to a depth of 250 km (approximate thickness of
/// craton lithosphere)". The lid a thermal event leaves, and the craton's lid it cools toward, m.
pub const THERMAL_LID0_M: f64 = 50.0e3;
pub const THERMAL_LID_M: f64 = 250.0e3;

/// The share of a thermal event's heat a continental column still holds `age` Myr after it (1 at the event, 0 as a
/// craton): Hyndman's conductive model solved exactly. The lid's excess temperature over the craton's linear geotherm,
/// theta(z, 0) = T_m (z / L0 - z / L) above L0 and T_m (1 - z / L) below, held at 0 at the surface and at L (the
/// adiabat), is sum b_n sin(n pi z / L) with b_n = 2 T_m L sin(n pi L0 / L) / (L0 (n pi)^2) (my integration), each mode
/// decaying as exp(-n^2 t / tau), tau = L^2 / (pi^2 kappa) (201 Myr; kappa `LITH_KAPPA`). The column stands on the
/// integral of theta (thermal expansion): the odd modes, b_n 2 L / (n pi); at t = 0 their sum is T_m (L - L0) / 2.
pub fn thermal_share(age_myr: f64) -> f64 {
    let (l0, l) = (THERMAL_LID0_M, THERMAL_LID_M);
    let tau = l * l / (std::f64::consts::PI * std::f64::consts::PI * LITH_KAPPA) / (1.0e6 * planet::YEAR_S);
    let t = age_myr.max(0.0);
    let mut sum = 0.0;
    for n in (1..400).step_by(2) {
        let k = n as f64 * std::f64::consts::PI;
        sum += (k * l0 / l).sin() / (k * k * k) * (-(n * n) as f64 * t / tau).exp();
    }
    // the integral, T_m 4 L^2 / L0 x sum, over its start T_m (L - L0) / 2
    (sum * 4.0 * l * l / l0 / ((l - l0) / 2.0)).clamp(0.0, 1.0)
}

/// How high a continental column stands on its lithosphere's heat over the anchor's mix, m (`Land::thermal`): `age`
/// Myr since its last thermal event (None: never; the first continents are cold). Currie & Hyndman's backarc-over-craton
/// height (`HOT_BACKARC_M`, 2561 m) times the share of the event's heat left, against Earth's mix (`HOT_SHARE_EARTH`).
pub fn thermal_uplift_m(age: Option<f64>) -> f64 {
    HOT_BACKARC_M * (age.map(thermal_share).unwrap_or(0.0) - HOT_SHARE_EARTH)
}

/// GLOBE LAND v11 (`Land::keel`): what a never-heated column stands higher than Hyndman's cold end (`thermal_uplift_m`:
/// -0.25 x `HOT_BACKARC_M`, -640 m) puts it: CRUST1.0's Archean and Proterozoic cratons stand `THERMAL_COLD_M` = -373 m
/// from the Airy-and-sediment law (0.54 of the land, `globeland8.md` 1; all craton settings -403 m, `globeland10.md` 7a),
/// not -640. Cold lithosphere's thermal density excess is largely met by a depleted keel's chemical buoyancy (Jordan
/// 1978's isopycnic keels: "negative thermal buoyancy ... compensated by positive chemical buoyancy", Kelly et al. 2003
/// summarising; `globeland11.md` 3), which the heat law, a conducting lid's expansion alone, does not carry. judgment:
/// the whole gap is the keel's (the interior's sediment and dynamic support are not modelled); the keel fades as the
/// column's heat share rises (a thermal event replaces the lid) and returns as it cools.
pub const KEEL_M: f64 = THERMAL_COLD_M + HOT_BACKARC_M * HOT_SHARE_EARTH;
pub fn keel_m(age: Option<f64>) -> f64 {
    KEEL_M * (1.0 - age.map(thermal_share).unwrap_or(0.0))
}

/// Hacker, Kelemen & Behn 2015 (Annu. Rev. Earth Planet. Sci. 43, p. 194; `continental-crust.md` 1d): median granulite
/// xenoliths and many lower-crust rocks of two arc sections "are unstable when equilibrated at pressures >1.0-1.5 GPa".
/// judgment: the upper end, 1.5 GPa, under the column's own crust (`RHO_C`, g 9.81): 54.6 km.
pub const FOUNDER_GPA: f64 = 1.5;
pub fn founder_depth_m() -> f64 {
    FOUNDER_GPA * 1.0e9 / (RHO_C * 9.81)
}

/// Jull & Kelemen 2001 (JGR, abstract; `globeland4.md` 7A): dense lower crust founders as a Rayleigh-Taylor instability,
/// but "high temperatures (>700 C, or >500 C with a background strain rate) are required for this process to occur on a
/// timescale of 10 Myr"; "restricted to arcs, volcanic rifted margins, and continental regions that are undergoing
/// extension ...". judgment: a root past the eclogite depth founders with an e-folding time of 10 Myr where the Moho is
/// past 700 C, and not at all where it is colder.
pub const FOUNDER_MOHO_C: f64 = 700.0;
pub const FOUNDER_MYR: f64 = 10.0;
/// Hyndman et al. 2005 (p. 4; `globeland3.md` 3a): "Moho temperatures are 800-900 C ... compared to 400-500 C for
/// cratons". judgment: a column's Moho at the ranges' middles, linear in the share of its last thermal event's heat it
/// still holds (`thermal_share`): 450 C + 400 C x share (past 700 C while it holds over 0.625 of it).
pub fn moho_c(share: f64) -> f64 {
    450.0 + 400.0 * share.clamp(0.0, 1.0)
}

/// Christensen & Mooney 1995 (JGR 100:9761, Table 3; `globeland4.md` 5C): "Continental Arcs" crustal thickness 38.7 +/-
/// 9.6 km (6 % of the continents by area).
pub const CM_ARC_CRUST_M: f64 = 38_700.0;

/// Clift et al. 2009 Table 8 (`globe-v2.md` 1c): "continental delamination 1.1" km3/yr, one of the sinks
/// `CLIFT_OTHER_NET_KM3_YR` nets out of the arc.
pub const CLIFT_DELAMINATION_KM3_YR: f64 = 1.1;

/// Arc crust per area of plate taken down when `Land::founder` takes the roots down as a process, m: Clift's arc less
/// the other sinks and sources but for delamination (and for the margins, with `Land::margin_subducts`): 1412 m (1561 m
/// with the margins).
pub fn arc_per_area_v4_m(land: &Land) -> f64 {
    let margins = if land.margin_subducts { CLIFT_MARGINS_KM3_YR } else { 0.0 };
    (CLIFT_ARC_KM3_MYR - (CLIFT_OTHER_NET_KM3_YR - CLIFT_DELAMINATION_KM3_YR - margins) * 1.0e6) / CLIFT_DOWN_KM2_MYR * 1000.0
}

impl Globe {
    /// GLOBE LAND v4 (`Land::founder`): the crust of a hot continental column deeper than `founder_depth_m` founders into
    /// the mantle (`lost_m3`, `foundered_m3`) with an e-folding time of `FOUNDER_MYR`, whole m3, its arc-made part in
    /// proportion. Hot: its Moho past `FOUNDER_MOHO_C` (`moho_c`, from the heat its last thermal event left: the
    /// `thermal` field, else v3's backarcs); a cold column's root stays (Durrheim & Mooney 1994: the cratonic keel "not
    /// susceptible to delamination").
    fn founder_roots(&mut self, dt: f64) {
        let z = founder_depth_m();
        let take = 1.0 - (-dt / FOUNDER_MYR).exp();
        let mut lost = 0i128;
        let now = self.now;
        let (thermal, hot) = (self.land.thermal, self.land.hot_backarc);
        for k in 0..self.parcels.len() {
            let q = &self.parcels[k];
            if q.kind != Kind::Continent || q.thick_m() <= z {
                continue;
            }
            let t = if thermal { self.heat_at.get(&q.id) } else if hot { self.hot.get(&q.id) } else { None };
            let f = t.map(|&t| if thermal { thermal_share(now - t) } else { (-(now - t).max(0.0) / backarc_tau_myr()).exp() }).unwrap_or(0.0);
            if moho_c(f) <= FOUNDER_MOHO_C {
                continue;
            }
            let v = (((q.cont_m3 as f64) - z * q.area_m2) * take) as i64;
            if v > 0 {
                self.parcels[k].take_crust(v);
                lost += i128::from(v);
            }
        }
        self.lost_m3 += lost;
        self.foundered_m3 += lost;
    }
}

/// GLOBE LAND v14 (`Land::collapse`): Clark & Royden 2000 (Geology 28:703, eq. 4; `globeland14.md` 1): a lower-crustal
/// channel of thickness h and viscosity mu flows by the pressure gradient the topography makes, and (Airy) the crust's
/// thickness c obeys dc/dt = d/dx (D dc/dx), D = rho_c g (1 - rho_c/rho_m) h^3 / (12 mu). Their 15-km channel at 10^18 Pa s
/// fits the low-gradient plateau margin; "10^21" is the strong crust that holds a steep margin (Sichuan, Tarim): cold crust
/// does not flow, so only a column whose Moho is past `FOUNDER_MOHO_C` (Hyndman et al. 2005, the same hot test as
/// `founder_roots`) is a source, and a stretched margin (cold, strong; `Parcel::beta` > 1) takes none.
pub const COLLAPSE_CHANNEL_M: f64 = 15.0e3;
pub const COLLAPSE_MU_PA_S: f64 = 1.0e18;
/// The channel's diffusivity, m2 per Myr (3.7e10 here).
pub fn collapse_d_m2_myr() -> f64 {
    RHO_C * 9.81 * (1.0 - RHO_C / RHO_M) * COLLAPSE_CHANNEL_M.powi(3) / (12.0 * COLLAPSE_MU_PA_S) * (1.0e6 * planet::YEAR_S)
}

impl Globe {
    /// GLOBE LAND v14 (`Land::collapse`): every hot continental parcel passes crust to each lower neighbour of its own plate
    /// across their shared cell edges, `D dt` x the thickness step per edge (m3: width over distance is one for the map's
    /// cells), whole m3 with the arc-made part in proportion; a source gives up at most half the step between its thickness
    /// and its receivers' mean (the explicit step never overshoots). Crust is moved, never made (`book` is unchanged).
    fn collapse(&mut self, dt: f64) {
        let d = collapse_d_m2_myr() * dt;
        let now = self.now;
        let nc = self.grid.centre.len();
        let thermal = self.land.thermal;
        let hot: Vec<bool> = self
            .parcels
            .iter()
            .map(|q| {
                q.kind == Kind::Continent && {
                    let t = if thermal { self.heat_at.get(&q.id) } else { self.hot.get(&q.id) };
                    let f = t.map(|&t| if thermal { thermal_share(now - t) } else { (-(now - t).max(0.0) / backarc_tau_myr()).exp() }).unwrap_or(0.0);
                    moho_c(f) > FOUNDER_MOHO_C
                }
            })
            .collect();
        let th: Vec<f64> = self.parcels.iter().map(|q| q.thick_m()).collect();
        let mut edges: std::collections::BTreeMap<(usize, usize), u32> = std::collections::BTreeMap::new();
        for c in 0..nc {
            let k = self.owner[c] as usize;
            if !hot[k] {
                continue;
            }
            let (qk, bk) = (&self.parcels[k], th[k]);
            for &x in &self.grid.near[c] {
                let j = self.owner[x as usize] as usize;
                let qj = &self.parcels[j];
                if j != k && qj.kind == Kind::Continent && qj.plate == qk.plate && qj.beta <= 1.0 && bk > th[j] {
                    *edges.entry((k, j)).or_insert(0) += 1;
                }
            }
        }
        // per source: the volume it would pass and its receivers' mean thickness
        let mut give: std::collections::BTreeMap<usize, (f64, f64, f64)> = std::collections::BTreeMap::new();
        for (&(k, j), &e) in &edges {
            let (bk, bj) = (th[k], th[j]);
            let g = give.entry(k).or_insert((0.0, 0.0, 0.0));
            g.0 += d * (bk - bj) * e as f64;
            g.1 += bj * e as f64;
            g.2 += e as f64;
        }
        let mut moved = 0i128;
        for (&(k, j), &e) in &edges {
            let (bk, bj) = (th[k], th[j]);
            let g = give[&k];
            let cap = 0.5 * (bk - g.1 / g.2) * self.parcels[k].area_m2;
            let scale = if g.0 > cap { (cap / g.0).max(0.0) } else { 1.0 };
            let v = ((d * (bk - bj) * e as f64 * scale) as i64).clamp(0, self.parcels[k].cont_m3);
            if v > 0 {
                let a = self.parcels[k].take_crust(v);
                self.parcels[j].cont_m3 += v;
                self.parcels[j].arc_m3 += a;
                moved += i128::from(v);
            }
        }
        self.trace.collapsed_m3 += moved as f64;
    }
}

impl Globe {
    /// The area a parcel's column stands spread over, m2: the cells it covers on the map with `Land::raster_cover` (its
    /// own area if it covers none), else the area it was made for.
    pub fn area_of(&self, q: &Parcel) -> f64 {
        if self.land.raster_cover {
            if let Some(&a) = self.cover.get(&q.id) {
                if a > 0.0 {
                    return a;
                }
            }
        }
        q.area_m2
    }
}

// GLOBE LAND v5 (12-04): arcs that grow across their arc and backarc, plates driven as Forsyth & Uyeda measured, and
// shelves planed by waves. Diagnosis and numbers: docs/WORLD-GLOBE.md section 31; sources source notes: globeland5*.md.

/// One plate now (`Globe::plate_census`, diagnostics): its area and continental area, m2; its area-weighted RMS speed,
/// mm/yr; its edge, km: the whole boundary, the part where its own floor goes under another plate (Forsyth & Uyeda's
/// "connected to a downgoing slab"), where it overrides another's floor, and where it opens head-on (a ridge).
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct PlateCensus {
    pub area_m2: f64,
    pub cont_m2: f64,
    pub rms_mm_yr: f64,
    pub edge_km: f64,
    pub slab_km: f64,
    pub over_km: f64,
    pub ridge_km: f64,
    /// GLOBE LAND v6: of `slab_km`, the edge whose slab has reached the arc's depth (`SLAB_ARC_M`; all of it with
    /// `Land::slab_life` off).
    pub slab_live_km: f64,
}

impl Globe {
    /// GLOBE LAND v5 (diagnostics): every plate's size, speed and edge by kind, on the raster's cell edges (each edge
    /// between two plates' cells counts its cell's side, `trench_line_km`'s way from one plate's cells round it to the
    /// other's for the closing).
    pub fn plate_census(&self) -> Vec<PlateCensus> {
        let np = self.plates.len();
        let r = self.facts.radius_m;
        let r2 = r * r;
        let cont = self.plate_cont();
        let pairs = self.contact_ages();
        let mut out = vec![PlateCensus::default(); np];
        let mut s2 = vec![0.0f64; np];
        for q in &self.parcels {
            let pl = &self.plates[q.plate as usize];
            let v = cross(pl.pole, q.p);
            s2[q.plate as usize] += q.area_m2 * dot(v, v) * pl.omega * pl.omega;
        }
        let plate_of = |c: usize| self.parcels[self.owner[c] as usize].plate;
        let slab = self.slab_cells();
        for c in 0..self.grid.centre.len() {
            let a = plate_of(c);
            let pa = &self.parcels[self.owner[c] as usize];
            out[a as usize].area_m2 += self.grid.sr[c] * r2;
            if pa.kind == Kind::Continent {
                out[a as usize].cont_m2 += self.grid.sr[c] * r2;
            }
            for &n in self.grid.near[c].iter().take(4) {
                let n = n as usize;
                let b = plate_of(n);
                if b == a {
                    continue;
                }
                let pb = &self.parcels[self.owner[n] as usize];
                let km = self.grid.sr[c].sqrt() * r * 1.0e-3;
                out[a as usize].edge_km += km;
                let (mut ma, mut mb) = ([0.0f64; 3], [0.0f64; 3]);
                for &k in &self.grid.ring2[c] {
                    let k = k as usize;
                    let pk = plate_of(k);
                    if pk == a {
                        ma = add(ma, self.grid.centre[k], 1.0);
                    } else if pk == b {
                        mb = add(mb, self.grid.centre[k], 1.0);
                    }
                }
                let (v, head) = self.closing(a, b, norm(ma), norm(mb));
                if !head {
                    continue;
                }
                if v < 0.0 {
                    out[a as usize].ridge_km += km;
                } else if v > 0.0 {
                    if pa.kind == Kind::Ocean && self.overrides_at(pb, pa, &cont, &pairs) {
                        out[a as usize].slab_km += km;
                        if slab.as_ref().map(|v| v[n] >= SLAB_ARC_M).unwrap_or(true) {
                            out[a as usize].slab_live_km += km;
                        }
                    } else if pb.kind == Kind::Ocean && self.overrides_at(pa, pb, &cont, &pairs) {
                        out[a as usize].over_km += km;
                    }
                }
            }
        }
        for k in 0..np {
            let a: f64 = self.parcels.iter().filter(|q| q.plate as usize == k).map(|q| q.area_m2).sum();
            out[k].rms_mm_yr = if a > 0.0 { (s2[k] / a).sqrt() * r * 1.0e-3 } else { 0.0 };
        }
        out
    }
}

/// GLOBE LAND v5 (`Land::arc_spread`): how far from the trench's overriding parcel an arc's new crust is laid, m. Scholl &
/// Stern 2014 (GSA abstract, `globeland5-arcshelf.md` 2a): subduction builds "a consequent magmatic massif 200-250-km wide
/// and 20-30-km thick"; Stern 2010 (p. 7, item 3): trench, forearc, arc and back-arc occupy "a >=200 km zone", the
/// volcanic front "c. 200 km from the trench"; Izu's 15-20 km arc crust runs ~140 km from the rear arc to the volcanic
/// front (Li et al. 2023, item 4a). judgment: the massif's upper width, every parcel of the overriding plate within it
/// (the trench parcel is the forearc, the 144 km cell behind it the arc; along the trench the neighbours' own arcs).
pub const ARC_SPREAD_M: f64 = 250.0e3;

/// Forsyth & Uyeda 1975 (GJI 43:163, Table 6 p. 190, `globeland5-plates.md` 1): the inverted forces' relative strengths.
/// Per km of boundary: slab pull 6.43, trench suction 0.50 (on the overriding plate), ridge push 0.36 (on both plates);
/// per km and cm/yr of motion normal to the trench: slab resistance 0.89; per km2 and cm/yr of motion over the mantle:
/// the drag under every plate 0.82e-5 and the extra drag under continents 5.65e-5 ("Drag under the continents, FCD +
/// FDF, is approximately eight times as strong as the mantle drag under the oceanic portion"). Terminal velocity of a
/// slab, pull over resistance: 7.2 cm/yr (printed "7.0"). Not carried: their colliding (0.16) and transform (0.36)
/// resistances (their importance 0.040 and 0.063 against the slab's 0.745 and 0.652).
pub const FU_SLAB_PULL: f64 = 6.43;
pub const FU_SUCTION: f64 = 0.50;
pub const FU_RIDGE_PUSH: f64 = 0.36;
pub const FU_SLAB_RESIST: f64 = 0.89;
pub const FU_DRAG: f64 = 0.82e-5;
pub const FU_CONT_DRAG: f64 = 5.65e-5;
/// Turcotte & Schubert 6-22 (p. 520-521, `globeland5-plates.md` 7): "the total ridge push on 100 Myr old oceanic
/// lithosphere is 3.9 x 10^12 N m-1", with the constants `dome_myr` uses. judgment: Forsyth & Uyeda's ridge push (0.36 per
/// km) is that force, so the warm mantle's push (`dome_myr`, in Myr of floor whose ridge push it equals) enters as
/// FU_RIDGE_PUSH x its Myr / 100 per km.
pub const FU_RIDGE_PUSH_MYR: f64 = 100.0;

impl Globe {
    /// GLOBE LAND v5 (`Land::plate_drive`): each plate's turn from Forsyth & Uyeda's forces. Every raster edge between two
    /// plates (each cell's four edge neighbours, its side long, the direction from one plate's cells round it to the
    /// other's as `opening_m2_myr`) that closes head-on is a trench: the plate whose floor goes under (`overrides_at`)
    /// is pulled toward it (`FU_SLAB_PULL`) and resisted in proportion to its motion across it (`FU_SLAB_RESIST`); the
    /// overriding plate is drawn toward it (`FU_SUCTION`). One that opens head-on is a ridge, pushing each plate away
    /// from it (`FU_RIDGE_PUSH`). Every cell's area drags its plate's motion (`FU_DRAG`, plus `FU_CONT_DRAG` under
    /// continent). Each plate's spin solves torque = moment x spin in cm/yr at the unit sphere; microplates move with
    /// their neighbours (`edge_driven`) and the heat scales them all (`scale_speeds`), with the terminal cap as `drive`.
    fn drive_fu(&mut self) {
        let np = self.plates.len();
        let cont = self.plate_cont();
        let pairs = self.contact_ages();
        let nc = self.grid.centre.len();
        let r = self.facts.radius_m;
        let r_km = r * 1.0e-3;
        let warm = self.mantle_k.len() == nc && self.mantle_k.iter().any(|&t| t > 0.0);
        let phi: Vec<f64> = if warm { self.mantle_k.iter().map(|&t| dome_myr(t)).collect() } else { Vec::new() };
        // GLOBE LAND v6 (`Land::slab_life`): each trench pulls (and draws its overriding plate) as far as its slab reaches
        let slab = self.slab_cells();
        let share = |c: usize| slab.as_ref().map(|v| slab_pull_share(v[c])).unwrap_or(1.0);
        const BLOCK: usize = 2048;
        let plate_of = |c: usize| self.parcels[self.owner[c] as usize].plate;
        // GLOBE LAND v8 (`Land::keel_drag`): the continental drag of the column's cold keel over Earth's cold share
        let keel = |q: &Parcel| -> f64 {
            if !self.land.keel_drag {
                return 1.0;
            }
            let hot = if self.land.thermal { self.heat_at.get(&q.id).map(|&t| thermal_share(self.now - t)).unwrap_or(0.0) } else { 0.0 };
            (1.0 - hot) / (1.0 - HOT_SHARE_EARTH)
        };
        // GLOBE LAND v8 (`Land::slab_mass`): the pull of a slab by its floor's thermal thickness against the mean floor down
        let age_down = if self.ledger.area_down_m2 > 0.0 { self.ledger.age_down_m2 / self.ledger.area_down_m2 } else { 0.0 };
        let mass = |q: &Parcel| -> f64 {
            if !self.land.slab_mass || age_down <= 0.0 || q.kind != Kind::Ocean {
                return 1.0;
            }
            ((self.now - q.born).max(0.0) / age_down).sqrt()
        };
        // GLOBE LAND v8 (`Land::ridge_age`): each plate's ridge push by its oldest floor's age over F&U's 100 Myr
        let push_of: Vec<f64> = if self.land.ridge_age {
            let mut old = vec![0.0f64; np];
            for q in &self.parcels {
                if q.kind == Kind::Ocean {
                    let o = &mut old[q.plate as usize];
                    *o = o.max(self.now - q.born);
                }
            }
            old.iter().map(|&t| ridge_push_share(t)).collect()
        } else {
            Vec::new()
        };
        let push = |pl: u16| if push_of.is_empty() { 1.0 } else { push_of[pl as usize] };
        let parts: Vec<(Vec<[[f64; 3]; 3]>, Vec<V3>)> = par_map(nc.div_ceil(BLOCK), |b| {
            let mut tau = vec![[0.0f64; 3]; np];
            let mut mom = vec![[[0.0f64; 3]; 3]; np];
            for c in b * BLOCK..((b + 1) * BLOCK).min(nc) {
                let pa = &self.parcels[self.owner[c] as usize];
                let a = pa.plate;
                let pl = a as usize;
                let p = self.grid.centre[c];
                let area_km2 = self.grid.sr[c] * r_km * r_km;
                let w = area_km2 * (FU_DRAG + if pa.kind == Kind::Continent { FU_CONT_DRAG * keel(pa) } else { 0.0 });
                for i in 0..3 {
                    for j in 0..3 {
                        mom[pl][i][j] += w * (if i == j { 1.0 } else { 0.0 } - p[i] * p[j]);
                    }
                }
                if warm {
                    let mut gr = [0.0f64; 3];
                    for &n in self.grid.near[c].iter().take(4) {
                        let q = self.grid.centre[n as usize];
                        let d = add(q, p, -dot(p, q));
                        let l = dot(d, d).sqrt();
                        let ang = angle(p, q);
                        if l > 0.0 && ang > 0.0 {
                            gr = add(gr, d, 0.5 * (phi[n as usize] - phi[c]) / (l * ang));
                        }
                    }
                    // Myr per radian times the cell's area (sr): Myr x radian of edge; in Forsyth & Uyeda's units per km
                    let k = FU_RIDGE_PUSH / FU_RIDGE_PUSH_MYR * self.grid.sr[c] * r_km;
                    let t = cross(p, [-gr[0] * k, -gr[1] * k, -gr[2] * k]);
                    for i in 0..3 {
                        tau[pl][i] += t[i];
                    }
                }
                for &n in self.grid.near[c].iter().take(4) {
                    let n = n as usize;
                    let bp = plate_of(n);
                    if bp == a {
                        continue;
                    }
                    let pb = &self.parcels[self.owner[n] as usize];
                    let (mut ma, mut mb) = ([0.0f64; 3], [0.0f64; 3]);
                    for &k in &self.grid.ring2[c] {
                        let k = k as usize;
                        let pk = plate_of(k);
                        if pk == a {
                            ma = add(ma, self.grid.centre[k], 1.0);
                        } else if pk == bp {
                            mb = add(mb, self.grid.centre[k], 1.0);
                        }
                    }
                    let (v, head) = self.closing(a, bp, norm(ma), norm(mb));
                    if !head || v == 0.0 {
                        continue;
                    }
                    let q = self.grid.centre[n];
                    let d = add(q, p, -dot(p, q));
                    let l = dot(d, d).sqrt();
                    if l <= 0.0 {
                        continue;
                    }
                    let dh = [d[0] / l, d[1] / l, d[2] / l];
                    let km = self.grid.sr[c].sqrt() * r_km;
                    // the force on plate a along the edge's normal toward b, per km
                    let f = if v < 0.0 {
                        -FU_RIDGE_PUSH * push(a)
                    } else if (pa.kind == Kind::Ocean || self.sinks(pa)) && self.overrides_at(pb, pa, &cont, &pairs) {
                        // a's slab: its resistance to motion across the trench, moment km x resist x m m^T, m = p x d
                        let m = cross(p, dh);
                        for i in 0..3 {
                            for j in 0..3 {
                                mom[pl][i][j] += km * FU_SLAB_RESIST * m[i] * m[j];
                            }
                        }
                        FU_SLAB_PULL * share(n) * mass(pa)
                    } else if (pb.kind == Kind::Ocean || self.sinks(pb)) && self.overrides_at(pa, pb, &cont, &pairs) {
                        FU_SUCTION * share(c)
                    } else {
                        0.0
                    };
                    if f != 0.0 {
                        let t = cross(p, [dh[0] * f * km, dh[1] * f * km, dh[2] * f * km]);
                        for i in 0..3 {
                            tau[pl][i] += t[i];
                        }
                    }
                }
            }
            (mom, tau)
        });
        let mut tau = vec![[0.0f64; 3]; np];
        let mut mom = vec![[[0.0f64; 3]; 3]; np];
        for (m, t) in parts {
            for k in 0..np {
                for i in 0..3 {
                    tau[k][i] += t[k][i];
                    for j in 0..3 {
                        mom[k][i][j] += m[k][i][j];
                    }
                }
            }
        }
        // cm/yr at the unit sphere -> radians per Myr (1 cm/yr = 1e4 m/Myr)
        let mut oms: Vec<V3> = (0..np)
            .map(|k| {
                let o = solve3(mom[k], tau[k]);
                [o[0] * 1.0e4 / r, o[1] * 1.0e4 / r, o[2] * 1.0e4 / r]
            })
            .collect();
        if self.land.suction_cap {
            // GLOBE LAND v8 (`Land::suction_cap`): a plate drawn mostly by suction moves toward its trenches at most
            // `OVER_SHARE` of the rate its slabs come in
            self.cap_suction(&mut oms, &cont, &pairs);
        }
        self.edge_driven(&mut oms);
        for (k, om) in oms.into_iter().enumerate() {
            let len = dot(om, om).sqrt();
            self.plates[k].pole = if len > 0.0 { [om[0] / len, om[1] / len, om[2] / len] } else { [0.0, 0.0, 1.0] };
            self.plates[k].omega = len;
        }
        self.scale_speeds();
        self.scale_with_slow_rifts();
        let top = self.top_speeds();
        let cap = TERMINAL_MM_YR * 1.0e3 / self.facts.radius_m;
        for (pl, &v) in self.plates.iter_mut().zip(&top) {
            if v > cap {
                pl.omega *= cap / v;
            }
        }
        // GLOBE LAND v10 (`Land::slow_rift`): continental rifts open slowly (after the cap: a rift's two plates turn
        // between their own rotations, so neither passes it)
        self.slow_rifts();
    }
}

/// GLOBE LAND v5 (`Land::shelf`): the sea's glacial swing, m. Buhrig et al. 2022 (Earth-Sci. Rev. 233:104150, PDF p. 32,
/// `globeland5-arcshelf.md` 9): "the eustatic fall during the LGM [has] been variably placed between ca. 120 m to 135 m
/// bsl"; judgment: the middle. A coast cell standing lower than this has been shore at a lowstand.
pub const SWING_M: f64 = 127.5;
/// GLOBE LAND v5 (`Land::shelf`): how fast a coast within the swing is planed, m of width per Myr. Bradley 1958 (GSA
/// Bull. 69:967, abstract, `globeland5-arcshelf.md` 7): "If sea level is stationary, marine planation may produce a
/// wave-cut platform up to about one-third of a mile wide; a wider platform can be cut only during slow submergence"
/// (0.54 km); Wikipedia, "100,000-year problem" (read 12-04): "periodicity of ice ages at roughly 100,000 years for the
/// past million years". judgment: one such platform per swing, 536 m per 0.1 Myr.
pub const PLANE_M_MYR: f64 = 1609.344 / 3.0 / 0.1;

// GLOBE LAND v6 (12-04): arc roots at their own density, trenches that carry their slabs, continental margins that
// taper across their width, and plates that live instead of being drawn again. Diagnosis and numbers:
// docs/WORLD-GLOBE.md section 32; sources source notes: globeland6*.md.

/// GLOBE LAND v6 (`Land::arc_root`): Jagoutz & Kelemen 2015 (Annu. Rev. Earth Planet. Sci. 43, p. 389; `continental-crust.md`
/// 2a): "Mafic garnet gabbro/granulites, hornblendite/garnetites, and pyroxenites in the Kohistan and Talkeetna lower crust
/// become density unstable at >~1.0-1.2 GPa, which correlates well with the depth of the continental Moho". judgment: the
/// middle, 1.1 GPa, under the column's own crust (`RHO_C`, g 9.81): 40.0 km.
pub const ARC_ROOT_GPA: f64 = 1.1;
/// The same page: "The density difference between Kohistan and Talkeetna ultramafic cumulates and garnet granulites on the
/// one hand and upper mantle peridotites on the other is delta-rho = rho_crust - rho_mantle = 40-280 kg/m3"; Behn &
/// Kelemen 2006 (JGR 111 B11207, sec. 6.1, `globeland6-arcs.md` a): primitive gabbronorites crystallise "a larger garnet
/// mode resulting in a negatively buoyant (rho_crust - rho_mantle ~ 100 kg/m3) mineral assemblage", and plagioclase-free
/// pyroxenite is "50 to 70 kg/m3 denser than residual peridotite" (sec. 2.3). judgment: Behn & Kelemen's 100 kg/m3 (inside
/// Jagoutz & Kelemen's range) over the frame's mantle (`RHO_M`).
pub const ARC_ROOT_DRHO: f64 = 100.0;
/// The thickest dense layer an arc keeps before it founders. Jagoutz & Kelemen 2015 (p. 389, `jk_raw.txt` 4023-4035,
/// `globeland6-arcs.md` d): Jagoutz & Behn 2013 "calculated that the periodicity of instability development ranged from
/// <0.5 to ~5 Ma for unstable layers <1 to ~15 km thick", and "the model predicts layer thicknesses of ~10-12 km for
/// Kohistan and <1 km for Talkeetna, consistent with the observed thickness of the preserved dense layers (~12 km in
/// Kohistan and ~100 m in Talkeetna)". judgment: Kohistan's 12 km, the thickest preserved, as the cap (a hotter base keeps
/// less: not carried).
pub const ARC_ROOT_MAX_M: f64 = 12.0e3;
pub fn arc_root_depth_m() -> f64 {
    ARC_ROOT_GPA * 1.0e9 / (RHO_C * 9.81)
}
/// How much lower a continental column stands for its arc root, m in the dry frame (0 or negative): of `thick_m` of crust
/// whose `arc_m` was made by arcs, the arc-made part below `arc_root_depth_m` (judgment: an arc's crust lies at the column's
/// base, where its cumulates crystallise and its magmas underplate: Jagoutz & Kelemen's dense layers are the lowermost
/// crust) stands at `RHO_M` + `ARC_ROOT_DRHO` instead of `RHO_C`, at most `ARC_ROOT_MAX_M` of it (the rest has foundered
/// in Jagoutz & Behn's periods, which the globe's founder at Clift's rate does not resolve).
pub fn arc_root_m(thick_m: f64, arc_m: f64) -> f64 {
    let d = arc_m.max(0.0).min((thick_m - arc_root_depth_m()).max(0.0)).min(ARC_ROOT_MAX_M);
    -d * (RHO_M + ARC_ROOT_DRHO - RHO_C) / RHO_M
}

/// GLOBE LAND v6 (`Land::slab_life`): the slab under one trench's overriding parcel: its length down the dip, m (the
/// convergence the trench took there: area gone under over the parcel's width along the trench), when it was last fed
/// (Myr), and where the parcel was then (for the trench's next overriding parcel to take it on).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Slab {
    pub len_m: f64,
    pub fed_at: f64,
    pub p: V3,
    pub plate: u16,
}

/// judgment: a slab no longer fed for this long has detached (its trench has died); longer than a 144 km parcel takes to
/// pass under a trench closing at 7 mm/yr, so a slow live trench keeps its slab between the parcels it takes.
pub const SLAB_DETACH_MYR: f64 = 20.0;
/// The slab's length that pulls fully: a slab through the upper mantle. Conrad & Lithgow-Bertelloni 2002 (Science 298,
/// p. 207, `globeland5-plates.md` 2a): "Observed plate motions are best predicted if slabs in the upper mantle are
/// attached to plates and generate slab pull forces"; Gurnis, Hall & Lavier 2004 (G-cubed 5 Q07001, sec. 2 [12],
/// `globeland6-plates.md` b) judge subduction self-sustaining by "A total slab length (including Benioff zone and any
/// aseismic portion) that extends through the upper mantle"; the upper mantle ends at PREM's 670 (`prem.md`).
/// judgment: the slab's length down the dip taken as its depth (a steep slab), and the pull grows linearly to it.
pub const SLAB_FULL_M: f64 = 670.0e3;
/// The slab's length under which the arc does not yet erupt. Syracuse & Abers 2006 (G-cubed 7 Q05017, abstract,
/// `globeland6-plates.md` g): the slab's top under the volcanic front "ranges from 72 to 173 km with a global average of
/// 105 km"; Stern 2004 (EPSL 226, abstract, `globeland6-plates.md` a): arcs stand 100-200 km from their trench. DERIVED:
/// a straight slab reaching 105 km depth under a front 150 km (Stern's middle) from the trench is sqrt(150^2 + 105^2)
/// = 183 km long. Gurnis et al. 2004 (abstract) find 100-150 km of forced underthrusting before subduction sustains
/// itself, the same order.
pub const SLAB_ARC_M: f64 = 183.0e3;

impl Slab {
    /// Its length now: whole while fed within `SLAB_DETACH_MYR`, else gone.
    pub fn len_at(&self, now: f64) -> f64 {
        if now - self.fed_at <= SLAB_DETACH_MYR { self.len_m } else { 0.0 }
    }
}

/// The share of Forsyth & Uyeda's full slab pull a slab of `len_m` gives (`SLAB_FULL_M`).
pub fn slab_pull_share(len_m: f64) -> f64 {
    (len_m / SLAB_FULL_M).clamp(0.0, 1.0)
}

/// GLOBE LAND v6 (`Land::margin_taper`): the width over which continental crust thins to the ocean's across the
/// continent-ocean boundary. Watts & Steckler 1981 (Oceanologica Acta SP, p. 143-153; `globe-v6.md` 3b): "Acoustic
/// basement, which has been identified as the upper surface of oceanic layer 2, occurs at distances as far as 100 to 300
/// km seaward of the hinge zone", across which "a large increase in the amount of crustal thinning occurs"; Brune et al.
/// 2014 (`globeland4.md` 6A): hyper-extended crust "between 70 km offshore Iberia and 200 km off Angola". judgment: Watts
/// & Steckler's middle, 200 km, half on each side of the cells' shared edge.
pub const MARGIN_W_M: f64 = 200.0e3;
/// judgment: each side's half of the taper is drawn as this many equal bands.
pub const MARGIN_BANDS: usize = 8;

impl Globe {
    /// GLOBE LAND v6 (`Land::slab_life`): per cell, the slab under the trench there, m: the longest of its own parcel's and
    /// its four edge neighbours' of its plate (the trench's overriding parcel is the one nearest what went under). None when
    /// the switch is off or no slab has been laid yet (the start: every trench pulls fully).
    pub fn slab_cells(&self) -> Option<Vec<f64>> {
        if !self.land.slab_life || (self.slab.is_empty() && self.ledger.area_down_m2 == 0.0) {
            return None;
        }
        let now = self.now;
        let own: Vec<f64> = self.owner.iter().map(|&k| self.slab.get(&self.parcels[k as usize].id).map(|s| s.len_at(now)).unwrap_or(0.0)).collect();
        Some(
            (0..own.len())
                .map(|c| {
                    let pl = self.parcels[self.owner[c] as usize].plate;
                    self.grid.near[c].iter().take(4).filter(|&&n| self.parcels[self.owner[n as usize] as usize].plate == pl).map(|&n| own[n as usize]).fold(own[c], f64::max)
                })
                .collect(),
        )
    }

    /// GLOBE LAND v6 (`Land::margin_taper`): every cell as columns in the dry frame, (dry m, area m2, cell): toward each
    /// edge neighbour whose crust is of the other kind (continent against ocean) a strip of `MARGIN_W_M` / 2 runs from
    /// halfway between the two cells' heights at their shared edge back to the cell's own (`MARGIN_BANDS` bands), the
    /// rest of the cell at its own height. A cell's strips take at most all of it. The pair's two strips mirror each other,
    /// so the taper moves rock from the higher side's strip to the lower's and keeps it.
    pub fn sub_columns(&self, dry: &[f64]) -> Vec<(f64, f64, u32)> {
        let r = self.facts.radius_m;
        let r2 = r * r;
        let kind = |c: usize| self.parcels[self.owner[c] as usize].kind;
        let per: Vec<Vec<(f64, f64, u32)>> = par_map(dry.len(), |c| {
            let a = self.grid.sr[c] * r2;
            let strips: Vec<usize> = self.grid.near[c].iter().take(4).map(|&n| n as usize).filter(|&n| kind(n) != kind(c)).collect();
            if strips.is_empty() {
                return vec![(dry[c], a, c as u32)];
            }
            let f = (0.5 * MARGIN_W_M / (self.grid.sr[c].sqrt() * r)).min(0.5);
            let tot = (f * strips.len() as f64).min(1.0);
            let each = tot / strips.len() as f64 / MARGIN_BANDS as f64 * a;
            let mut v = Vec::with_capacity(strips.len() * MARGIN_BANDS + 1);
            for &n in &strips {
                for j in 0..MARGIN_BANDS {
                    let u = (j as f64 + 0.5) / MARGIN_BANDS as f64;
                    v.push((dry[c] + 0.5 * (dry[n] - dry[c]) * (1.0 - u), each, c as u32));
                }
            }
            if tot < 1.0 {
                v.push((dry[c], (1.0 - tot) * a, c as u32));
            }
            v
        });
        per.into_iter().flatten().collect()
    }

    /// The columns the sea stands on, (dry m, area m2): each cell whole, or with `Land::margin_taper` its sub-columns.
    fn sea_columns(&self) -> Vec<(f64, f64)> {
        let dry = self.dries();
        if self.land.margin_taper {
            return self.sub_columns(&dry).into_iter().map(|x| (x.0, x.1)).collect();
        }
        let r2 = self.facts.radius_m * self.facts.radius_m;
        dry.iter().enumerate().map(|(c, &z)| (z, self.grid.sr[c] * r2)).collect()
    }
}

impl Globe {
    /// GLOBE LAND v6 (`Land::slab_life`): the slab each of this step's trench parcels (`ts`, parcel indices) has before
    /// the step, m: its own, or, where that is shorter, the longest slab within two of its spacings on its plate whose
    /// parcel takes nothing this step (the trench's overriding parcel changed: eaten, or the trench stepped). The first
    /// step of a run seeds every trench with a full slab (the spin-up starts from moving plates whose trenches have them).
    fn slabs_before(&mut self, ts: &[usize]) -> HashMap<usize, f64> {
        let now = self.now;
        let seeding = self.slab.is_empty() && self.ledger.area_down_m2 == 0.0;
        // the slabs' parcels where they are now
        for q in &self.parcels {
            if let Some(s) = self.slab.get_mut(&q.id) {
                s.p = q.p;
                s.plate = q.plate;
            }
        }
        let fed: std::collections::HashSet<u32> = ts.iter().map(|&t| self.parcels[t].id).collect();
        let mut free: Vec<(V3, u16, f64)> = self.slab.iter().filter(|(id, _)| !fed.contains(id)).map(|(_, s)| (s.p, s.plate, s.len_at(now))).filter(|x| x.2 > 0.0).collect();
        // a fixed order (the map's own is not), so the run repeats to the bit
        free.sort_by(|a, b| a.2.total_cmp(&b.2).then(a.1.cmp(&b.1)).then(a.0[0].total_cmp(&b.0[0])).then(a.0[1].total_cmp(&b.0[1])).then(a.0[2].total_cmp(&b.0[2])));
        let r = self.facts.radius_m;
        let pts: Vec<V3> = free.iter().map(|x| x.0).collect();
        let lim = 2.0 * self.grid.spacing() * 1.5;
        let hash = Hash::of(&pts, lim);
        let mut out = HashMap::new();
        for &t in ts {
            let q = &self.parcels[t];
            if seeding {
                out.insert(t, SLAB_FULL_M);
                continue;
            }
            let own = self.slab.get(&q.id).map(|s| s.len_at(now)).unwrap_or(0.0);
            let la = 2.0 * q.area_m2.sqrt() / r;
            let near = hash.within(&pts, q.p, la).into_iter().map(|k| k as usize).filter(|&k| free[k].1 == q.plate && angle(pts[k], q.p) <= la).map(|k| free[k].2).fold(0.0, f64::max);
            out.insert(t, own.max(near));
        }
        out
    }

    /// GLOBE LAND v6 (`Land::slab_life`): each trench parcel's slab grows by the convergence it took this step (the area
    /// that went under it over its width along the trench); slabs dead past `SLAB_DETACH_MYR` are dropped.
    fn feed_slabs(&mut self, prev: &HashMap<usize, f64>, fed: &[(usize, f64)]) {
        let now = self.now;
        let mut grow: std::collections::BTreeMap<usize, f64> = std::collections::BTreeMap::new();
        for &(t, a) in fed {
            *grow.entry(t).or_insert(0.0) += a;
        }
        for (&t, &a) in &grow {
            let q = &self.parcels[t];
            let len = prev.get(&t).copied().unwrap_or(0.0) + a / q.area_m2.sqrt();
            self.slab.insert(q.id, Slab { len_m: len, fed_at: now, p: q.p, plate: q.plate });
        }
        self.slab.retain(|_, s| now - s.fed_at <= SLAB_DETACH_MYR);
    }
}

impl Globe {
    /// GLOBE LAND v6 (diagnostics): the surface as the sea stands on it, (height against the sea m, area m2) per column,
    /// and each cell's mean height over its columns (with `Land::margin_taper` its tapered strips; else its one height).
    pub fn surface(&self) -> (Vec<(f64, f64)>, Vec<f64>) {
        let dry = self.dries();
        let r2 = self.facts.radius_m * self.facts.radius_m;
        let cols: Vec<(f64, f64, u32)> = if self.land.margin_taper { self.sub_columns(&dry) } else { dry.iter().enumerate().map(|(c, &z)| (z, self.grid.sr[c] * r2, c as u32)).collect() };
        let mut sum = vec![(0.0f64, 0.0f64); dry.len()];
        let out: Vec<(f64, f64)> = cols
            .iter()
            .map(|&(z, a, c)| {
                let h = self.height_of(z);
                sum[c as usize].0 += h * a;
                sum[c as usize].1 += a;
                (h, a)
            })
            .collect();
        (out, sum.iter().map(|&(ha, a)| if a > 0.0 { ha / a } else { 0.0 }).collect())
    }
}

// GLOBE LAND v7 (12-04): the map without the lattice's moire, passive margins that subside by their own rifting and
// cooling and fill with the land's load, and coasts worn to their base level. Diagnosis and numbers: docs/WORLD-GLOBE.md
// section 33; sources source notes: globeland7*.md.

impl Globe {
    /// GLOBE LAND v7 (`Land::cover_match`): the nearest-parcel map aliases a plate's moved lattice against the grid (a
    /// moire): about one parcel in ten stands nearest no cell (its crust off the map) while its neighbour stands nearest
    /// two (with `Land::raster_cover`, its crust spread to half its thickness: a hole in the continent at the depth of a
    /// stretched margin). Each parcel that owns no cell takes, of the cell it lies in and that cell's neighbours within
    /// `MATCH_REACH` spacings, the cell nearest it whose owner has two or more (its owner keeps the rest); failing that, it
    /// takes such a cell through one step (it takes a cell next to it whose owner owns one, and that owner takes in turn a
    /// cell next to itself from an owner of two or more). Parcels in index order, ties to the nearer cell then the lower
    /// index: the map repeats to the bit. Parcels that still own nothing stay off the map as before (Earth seed 3 n64:
    /// ~340 continental parcels, crowded at convergent edges, against ~840 before; ~450 continental parcels still stand
    /// over two cells, at oblique openings the rift does not fill).
    fn match_cover(&mut self, pts: &[V3]) {
        let nc = self.owner.len();
        let mut count = vec![0u32; pts.len()];
        for &k in &self.owner {
            count[k as usize] += 1;
        }
        let grid = &self.grid;
        // the cell a parcel lies in and its neighbours, nearest first
        let cands = |k: usize| -> Vec<usize> {
            let c0 = grid.cell_of(pts[k]);
            let mut v: Vec<usize> = std::iter::once(c0).chain(grid.near[c0].iter().map(|&n| n as usize)).collect();
            v.sort_by(|&a, &b| angle(pts[k], grid.centre[a]).total_cmp(&angle(pts[k], grid.centre[b])).then(a.cmp(&b)));
            v
        };
        let lim = MATCH_REACH * grid.spacing();
        for k in 0..pts.len() {
            if count[k] > 0 {
                continue;
            }
            let cs: Vec<usize> = cands(k).into_iter().filter(|&c| angle(pts[k], grid.centre[c]) <= lim).collect();
            // one step: a cell whose owner owns two or more
            if let Some(&c) = cs.iter().find(|&&c| count[self.owner[c] as usize] >= 2) {
                count[self.owner[c] as usize] -= 1;
                self.owner[c] = k as u32;
                count[k] = 1;
                continue;
            }
            // two steps: a cell whose owner owns one, which takes a cell next to it from an owner of two or more
            'outer: for &c in &cs {
                let o = self.owner[c] as usize;
                if count[o] != 1 {
                    continue;
                }
                for c2 in cands(o) {
                    if c2 == c || angle(pts[o], grid.centre[c2]) > lim {
                        continue;
                    }
                    let o2 = self.owner[c2] as usize;
                    if o2 != k && count[o2] >= 2 {
                        count[o2] -= 1;
                        self.owner[c2] = o as u32;
                        self.owner[c] = k as u32;
                        count[k] = 1;
                        break 'outer;
                    }
                }
            }
        }
        debug_assert!(self.owner.len() == nc);
    }
}

/// GLOBE LAND v7 (`Land::rift_neck`): Earth's continental crust across its coasts, m: the crystalline crust (CRUST1.0,
/// Laske et al. 2013, 1 x 1 degree; top of the upper crust to the Moho) averaged by area over every coast within 66
/// degrees of the equator, on the land cell at the coast, the first and the second sea cell
/// (`target/planet-cache/globeland7/scripts/crust1_xsec.py`; `globeland7.md` 1): 31.9, 25.2 and 17.9 km against 37.3-38.3 km inland.
/// judgment: all coasts (CRUST1.0 carries no plate boundaries; the arcs among them are a fifth of Earth's coast) stand for
/// the rifted margin's profile; Watts & Steckler 1981: "a large increase in the amount of crustal thinning occurs across
/// the hinge zone", oceanic basement "100 to 300 km seaward of the hinge zone".
pub const NECK_CRUST_M: [f64; 3] = [31_870.0, 25_198.0, 17_891.0];
/// GLOBE LAND v7: CRUST1.0's crystalline crust inland of the same coasts, m: the mean of the third to seventh land cells
/// from the coast (37.3, 37.7, 37.7, 37.8, 38.3 km; `crust1_xsec.py`).
pub const NECK_INLAND_M: f64 = 37_789.0;

/// GLOBE LAND v7 (`Land::margin_flex`): the elastic plate under the margins. Angevine, Heller & Paola 1990 ch. 5
/// (`globeland7.md` 4a): D = E Te^3 / (12 (1 - nu^2)), E = 7e10 N/m2, nu = 0.25, the flexural parameter alpha = [4 D /
/// ((rho_m - rho_infill) g)]^(1/4) (eq. 5.10). Te at rifted margins: Close, Watts & Stagg 2009, about 5 km (Baltimore
/// Canyon, Valencia) to 40-60 km (West Greenland, Labrador), Wilkes Land about 30, southern Australia about 15, "Te
/// generally follows the depth of the 450 C isotherm"; White & McKenzie 1988, under 5 km after rifting. judgment: one
/// plate of 20 km everywhere (inside Close et al.'s range; alpha 50 km in the dry frame, a third of a cell at n = 64).
pub const FLEX_TE_M: f64 = 20.0e3;
pub const FLEX_E: f64 = 7.0e10;
pub const FLEX_NU: f64 = 0.25;
/// Gravity, m/s2 (the plate equation's g; it cancels in alpha's ratio to the cell, kept for the formula as printed).
pub const FLEX_G: f64 = 9.81;

/// The flexural parameter of `FLEX_TE_M` in the dry frame (nothing infills the bend but mantle's own restoring), m.
pub fn flex_alpha_m() -> f64 {
    let d = FLEX_E * FLEX_TE_M.powi(3) / (12.0 * (1.0 - FLEX_NU * FLEX_NU));
    (4.0 * d / (RHO_M * FLEX_G)).powf(0.25)
}

impl Globe {
    /// GLOBE LAND v7: the plate's flexure at cell `c` (`flex_m`), 0 with `Land::margin_flex` off.
    pub fn flex_at(&self, c: usize) -> f64 {
        self.flex_m.get(c).copied().unwrap_or(0.0)
    }

    /// `dry_of` of the parcel standing in cell `c`, with the plate's flexure there when `Land::margin_flex` has laid it
    /// (off: `dry_of` to the bit).
    fn dry_flex(&self, q: &Parcel, c: usize) -> f64 {
        if self.remap_w.len() == self.owner.len() {
            // GLOBE LAND v8 (`Land::area_remap`): the cell's remapped column (`q` is the cell's owner at every call)
            return self.cell_dry(c) + self.flex_at(c);
        }
        match self.flex_m.get(c) {
            Some(f) => self.dry_of(q) + f,
            None => self.dry_of(q),
        }
    }

    /// GLOBE LAND v7 (`Land::margin_flex`): each cell's sediment compensated by the plate (`flex_m`). A column's own
    /// (Airy) compensation of its sediment is the sediment's bulk thickness less the height it stands in the dry frame
    /// (`porous_sed_bulk_m` - `porous_sed_dry_m`; the pore-free law without `Land::porous_sed`); the plate's deflection w
    /// under the same loads solves D lap^2 w + rho_m g w = rho_m g w_airy, i.e. (1 + alpha^4/4 lap^2) w = w_airy, on the
    /// grid (lap over each cell's four edge neighbours at their centres' distance; conjugate gradients, symmetric). The
    /// cell's column then stands w_airy - w higher. The total over the sphere is unchanged to the solve's tolerance (the
    /// plate moves compensation, it does not make it).
    pub fn flex(&mut self) {
        if !self.land.margin_flex {
            return;
        }
        let nc = self.owner.len();
        let r = self.facts.radius_m;
        let remapped = self.remap_w.len() == nc;
        let wa: Vec<f64> = par_map(nc, |c| {
            let q = &self.parcels[self.owner[c] as usize];
            // GLOBE LAND v8 (`Land::area_remap`): the cell's own remapped sediment
            let b = if remapped { self.cell_mix(c).1 } else { q.sed_m3 as f64 / self.area_of(q) };
            if self.land.porous_sed { porous_sed_bulk_m(b) - porous_sed_dry_m(b) } else { b.max(0.0) * RHO_S / RHO_M }
        });
        let k = flex_alpha_m().powi(4) / 4.0;
        // the edge weights 1/d^2
        let nb: Vec<[(u32, f64); 4]> = (0..nc)
            .map(|c| {
                let mut e = [(c as u32, 0.0); 4];
                for (i, &n) in self.grid.near[c].iter().take(4).enumerate() {
                    let d = angle(self.grid.centre[c], self.grid.centre[n as usize]) * r;
                    e[i] = (n, 1.0 / (d * d));
                }
                e
            })
            .collect();
        let lap = |w: &[f64]| -> Vec<f64> { (0..nc).map(|c| nb[c].iter().map(|&(n, g)| g * (w[n as usize] - w[c])).sum()).collect() };
        let apply = |w: &[f64]| -> Vec<f64> {
            let l2 = lap(&lap(w));
            w.iter().zip(&l2).map(|(a, b)| a + k * b).collect()
        };
        let dotv = |a: &[f64], b: &[f64]| -> f64 { a.iter().zip(b).map(|(x, y)| x * y).sum() };
        // conjugate gradients from w = w_airy
        let mut w = wa.clone();
        let aw = apply(&w);
        let mut res: Vec<f64> = wa.iter().zip(&aw).map(|(a, b)| a - b).collect();
        let mut p = res.clone();
        let mut rr = dotv(&res, &res);
        let tol = 1.0e-12 * dotv(&wa, &wa).max(1.0);
        for _ in 0..200 {
            if rr <= tol {
                break;
            }
            let ap = apply(&p);
            let al = rr / dotv(&p, &ap);
            for c in 0..nc {
                w[c] += al * p[c];
                res[c] -= al * ap[c];
            }
            let rn = dotv(&res, &res);
            let be = rn / rr;
            for c in 0..nc {
                p[c] = res[c] + be * p[c];
            }
            rr = rn;
        }
        self.flex_m = wa.iter().zip(&w).map(|(a, b)| a - b).collect();
    }
}

/// GLOBE LAND v7 (`Land::coastal_plain`): the coastal plain's graded slope, m per m. Pitman 1978 (Angevine et al. 1990
/// ch. 8, `globeland7.md` 5f): "Pitman ... uses a = 1 to 0.1 m/km"; the Virginia Coastal Plain (Radford Univ.,
/// `globeland7.md` 8): the Fall Line at 200-500 ft over a plain about 100 miles wide, 0.4-0.9 m/km (DERIVED); the US
/// Atlantic Plain under 90 m over 50-100 km. judgment: 0.5 m/km.
pub const PLAIN_SLOPE: f64 = 0.5e-3;

/// GLOBE LAND v19 (`Land::plain_fix`): the share of a river's load its plain may keep. judgment (scanned, `docs/WORLD-GLOBE.md` s45): v12's plain
/// kept 1.2-1.8 km3/yr, 40-55 % of the worn volume; no floodplain-trapped share was read (`source notes: globeland19.md` 2). The scan
/// (four seeds): keep 0.15 holds the shelf but leaves the interiors at 211 m; 0.30 gives interiors 266 m with the shelf rows at v18's own
/// (shelf share 0.079 against 0.075, coast on shelf 0.301 against 0.293); 0.50 lifts the interiors to 328 m but spends the coast and shelf
/// rows again (0.251, 0.061).
pub const PLAIN_KEEP: f64 = 0.30;

/// The mean height of a coastal plain cell `side_m` wide rising from the shore at `PLAIN_SLOPE`, m (its middle's height).
pub fn plain_m(side_m: f64) -> f64 {
    PLAIN_SLOPE * 0.5 * side_m
}

/// GLOBE LAND v14 (`Land::concave_plain`): the concavity of a graded river's profile, S = S0 (A / A0)^-theta (Flint's law;
/// `globeland14.md` 2: theta 0.3-0.7, "often assumed 0.4-0.6"). judgment: 0.45, S0 = `PLAIN_SLOPE` at one cell's area.
pub const GRADE_THETA: f64 = 0.45;

impl Globe {
    /// GLOBE LAND v14 (`Land::concave_plain`): the graded profile's height over the sea of every land cell, m, from the river
    /// tree (`river_tree`'s down pointers and distances): each cell's slope falls with the drainage area above it (accumulated
    /// down the tree), the profile built up from the mouth.
    fn concave_profile(&self, down: &[u32], dist: &[f64], h: &[f64]) -> Vec<f64> {
        let nc = h.len();
        let r2 = self.facts.radius_m * self.facts.radius_m;
        let cell_a = 4.0 * std::f64::consts::PI * r2 / nc as f64;
        let mut acc: Vec<f64> = (0..nc).map(|c| self.grid.sr[c] * r2).collect();
        let mut order: Vec<usize> = (0..nc).filter(|&c| h[c] >= 0.0 && down[c] != u32::MAX && down[c] as usize != c).collect();
        order.sort_by(|&a, &b| dist[b].total_cmp(&dist[a]).then(a.cmp(&b)));
        for &n in &order {
            let dn = down[n] as usize;
            acc[dn] += acc[n];
        }
        let mut z = vec![0.0f64; nc];
        for &n in order.iter().rev() {
            let dn = down[n] as usize;
            let len = (dist[n] - dist[dn]).max(0.0);
            z[n] = z[dn] + PLAIN_SLOPE * (acc[n] / cell_a).powf(-GRADE_THETA) * len;
        }
        z
    }

    /// GLOBE LAND v7 (`Land::river_route`): per cell, the sea cell its water reaches (itself for a sea cell; u32::MAX for
    /// land with no sea). A priority flood from every sea cell inward over the land (Barnes, Lehman & Mulla 2014's
    /// priority-flood; the depression-filling order of drainage): the land is entered lowest spill first, each land cell
    /// draining to the cell it was entered from, so water runs downhill and a closed basin spills over its lowest rim.
    /// Ties by height then cell index: the routing repeats to the bit.
    pub fn river_tree(&self, h: &[f64]) -> (Vec<u32>, Vec<u32>, Vec<f64>) {
        use std::cmp::Reverse;
        use std::collections::BinaryHeap;
        #[derive(PartialEq)]
        struct Key(f64);
        impl Eq for Key {}
        impl PartialOrd for Key {
            fn partial_cmp(&self, o: &Self) -> Option<std::cmp::Ordering> {
                Some(self.cmp(o))
            }
        }
        impl Ord for Key {
            fn cmp(&self, o: &Self) -> std::cmp::Ordering {
                self.0.total_cmp(&o.0)
            }
        }
        let nc = h.len();
        let r = self.facts.radius_m;
        let mut mouth = vec![u32::MAX; nc];
        let mut down = vec![u32::MAX; nc];
        let mut dist = vec![0.0f64; nc];
        let mut heap = BinaryHeap::new();
        for c in 0..nc {
            if h[c] < 0.0 {
                mouth[c] = c as u32;
                down[c] = c as u32;
                if self.grid.near[c].iter().any(|&n| h[n as usize] >= 0.0) {
                    heap.push(Reverse((Key(h[c].max(0.0)), c)));
                }
            }
        }
        while let Some(Reverse((Key(z), c))) = heap.pop() {
            for &n in &self.grid.near[c] {
                let n = n as usize;
                if mouth[n] == u32::MAX {
                    mouth[n] = mouth[c];
                    down[n] = c as u32;
                    dist[n] = dist[c] + angle(self.grid.centre[n], self.grid.centre[c]) * r;
                    heap.push(Reverse((Key(h[n].max(z)), n)));
                }
            }
        }
        (mouth, down, dist)
    }

    pub fn river_mouths(&self, h: &[f64]) -> Vec<u32> {
        use std::cmp::Reverse;
        use std::collections::BinaryHeap;
        #[derive(PartialEq)]
        struct Key(f64);
        impl Eq for Key {}
        impl PartialOrd for Key {
            fn partial_cmp(&self, o: &Self) -> Option<std::cmp::Ordering> {
                Some(self.cmp(o))
            }
        }
        impl Ord for Key {
            fn cmp(&self, o: &Self) -> std::cmp::Ordering {
                self.0.total_cmp(&o.0)
            }
        }
        let nc = h.len();
        let mut mouth = vec![u32::MAX; nc];
        let mut heap = BinaryHeap::new();
        for c in 0..nc {
            if h[c] < 0.0 {
                mouth[c] = c as u32;
                if self.grid.near[c].iter().any(|&n| h[n as usize] >= 0.0) {
                    heap.push(Reverse((Key(h[c].max(0.0)), c)));
                }
            }
        }
        while let Some(Reverse((Key(z), c))) = heap.pop() {
            for &n in &self.grid.near[c] {
                let n = n as usize;
                if mouth[n] == u32::MAX {
                    mouth[n] = mouth[c];
                    heap.push(Reverse((Key(h[n].max(z)), n)));
                }
            }
        }
        mouth
    }
}

/// GLOBE LAND v7 (`Land::cover_match`): how far, in cell spacings, a parcel that owns no cell (or the owner it displaces)
/// takes a cell: judgment, its own cell's neighbours. Measured: 2.5 spacings (two rings) let parcels stand on cells two
/// spacings from them and the continents spread over the map (Earth seed 3 n64: 0.39 -> 0.62 of the surface).
pub const MATCH_REACH: f64 = 1.5;

// GLOBE LAND v8 (12-04): the map by area, margins across the cells that straddle them, slabs that pull by their own mass
// and keels that drag. Diagnosis and numbers: docs/WORLD-GLOBE.md section 34; sources source notes: globeland8*.md.

/// GLOBE LAND v8 (`Land::area_remap`): the remap's kernel. Each cell takes the parcels within `REMAP_REACH` cell spacings
/// of its centre (its own and its neighbours' parcels: the lattice's moire moves a parcel by at most a spacing), weighted
/// by a Gaussian of their distance of width `REMAP_SIGMA` spacings. judgment: half a spacing, so a parcel's content falls
/// mostly on the cell it lies in (the kernel's share past one spacing is exp(-4), under 2 %), and the transport, not the
/// kernel, decides how a parcel over a gap shares out.
pub const REMAP_REACH: f64 = 1.5;
pub const REMAP_SIGMA: f64 = 0.5;
/// Sinkhorn's balancing rounds (cells, then parcels); judgment: 40. The last round is the parcels', so every parcel is
/// shared out whole to rounding whatever the count (`the_v8_switches_keep_the_books`); the cells' sums are left where
/// 40 rounds reach (not asserted).
pub const REMAP_ROUNDS: usize = 40;

impl Globe {
    /// GLOBE LAND v8 (`Land::area_remap`): the plan that carries each parcel's content onto the cells (`remap_w`). Between
    /// the parcels' own areas (`Parcel::area_m2`, scaled by kind to the area their kind's cells hold) and the cells' areas,
    /// over the Gaussian kernel of each cell's near parcels of the cell's own kind (both kinds with `Land::straddle`),
    /// Sinkhorn's alternating scalings: P = u_c K v_k with the cells' sums the cells' areas and the parcels' sums their
    /// areas (the last round is the parcels', so every parcel's content is shared out whole: the crust on the map is the
    /// book's to rounding). A parcel no cell takes (an orphan off every cell's reach) gives its content to the cell it
    /// lies in. Fixed orders throughout: the map repeats to the bit.
    fn remap(&mut self, pts: &[V3]) {
        let nc = self.owner.len();
        let np = pts.len();
        let r2 = self.facts.radius_m * self.facts.radius_m;
        let grid = &self.grid;
        let sp = grid.spacing();
        let idx = Index::of(grid, pts);
        let (lim, sig) = (REMAP_REACH * sp, REMAP_SIGMA * sp);
        let parcels = &self.parcels;
        let owner = &self.owner;
        let straddle = self.land.straddle;
        // per cell: (parcel, kernel)
        let mut cells: Vec<Vec<(u32, f64)>> = par_map(nc, |c| {
            let o = owner[c];
            let kind = parcels[o as usize].kind;
            let mut v: Vec<(u32, f64)> = idx
                .within(grid, pts, grid.centre[c], lim)
                .into_iter()
                .filter(|&k| straddle || parcels[k as usize].kind == kind)
                .map(|k| {
                    let d = angle(pts[k as usize], grid.centre[c]) / sig;
                    (k, (-d * d).exp())
                })
                .collect();
            if !v.iter().any(|x| x.0 == o) {
                let d = angle(pts[o as usize], grid.centre[c]) / sig;
                v.push((o, (-d * d).exp().max(1.0e-12)));
            }
            v.sort_by(|a, b| a.0.cmp(&b.0));
            v
        });
        // the transpose: per parcel, (cell, slot)
        let mut of: Vec<Vec<(u32, u32)>> = vec![Vec::new(); np];
        for (c, v) in cells.iter().enumerate() {
            for (j, &(k, _)) in v.iter().enumerate() {
                of[k as usize].push((c as u32, j as u32));
            }
        }
        // orphans: the cell they lie in, with a unit kernel
        for k in 0..np {
            if of[k].is_empty() {
                let c = grid.cell_of(pts[k]);
                cells[c].push((k as u32, 1.0));
                of[k].push((c as u32, (cells[c].len() - 1) as u32));
            }
        }
        let a_c: Vec<f64> = (0..nc).map(|c| grid.sr[c] * r2).collect();
        // the parcels' areas, scaled by kind to the area their kind's cells hold (one scale with `straddle`)
        let kind_of = |k: usize| if parcels[k].kind == Kind::Continent { 1usize } else { 0 };
        let (mut cell_a, mut own_a) = ([0.0f64; 2], [0.0f64; 2]);
        for c in 0..nc {
            cell_a[if straddle { 0 } else { kind_of(owner[c] as usize) }] += a_c[c];
        }
        for k in 0..np {
            own_a[if straddle { 0 } else { kind_of(k) }] += parcels[k].area_m2;
        }
        let a_k: Vec<f64> = (0..np)
            .map(|k| {
                let i = if straddle { 0 } else { kind_of(k) };
                parcels[k].area_m2 * if own_a[i] > 0.0 { cell_a[i] / own_a[i] } else { 1.0 }
            })
            .collect();
        let mut u = vec![1.0f64; nc];
        let mut v = vec![1.0f64; np];
        let parcel_round = |u: &[f64]| -> Vec<f64> {
            par_map(np, |k| {
                let s: f64 = of[k].iter().map(|&(c, j)| u[c as usize] * cells[c as usize][j as usize].1).sum();
                if s > 0.0 { a_k[k] / s } else { 0.0 }
            })
        };
        for _ in 0..REMAP_ROUNDS {
            v = parcel_round(&u);
            u = par_map(nc, |c| {
                let s: f64 = cells[c].iter().map(|&(k, w)| v[k as usize] * w).sum();
                if s > 0.0 { a_c[c] / s } else { 1.0 }
            });
        }
        v = parcel_round(&u);
        // each parcel's share to each cell: P / the parcel's sum (exactly one per parcel)
        let tot: Vec<f64> = par_map(np, |k| of[k].iter().map(|&(c, j)| u[c as usize] * cells[c as usize][j as usize].1 * v[k]).sum());
        self.remap_w = (0..nc)
            .map(|c| cells[c].iter().map(|&(k, w)| (k, if tot[k as usize] > 0.0 { u[c] * w * v[k as usize] / tot[k as usize] } else { 0.0 })).collect())
            .collect();
    }

    /// GLOBE LAND v8 (`Land::area_remap`): a cell's remapped column: (continental crust m, sediment m, continental share
    /// of the cell's area) over the cell's area; the crust counts arc crust on oceanic parcels too, as `Parcel::thick_m`.
    pub fn cell_mix(&self, c: usize) -> (f64, f64, f64) {
        let a = self.grid.sr[c] * self.facts.radius_m * self.facts.radius_m;
        let (mut cr, mut sd, mut ca, mut all) = (0.0, 0.0, 0.0, 0.0);
        for &(k, f) in &self.remap_w[c] {
            let q = &self.parcels[k as usize];
            cr += f * q.cont_m3 as f64;
            sd += f * q.sed_m3 as f64;
            all += f * q.area_m2;
            if q.kind == Kind::Continent {
                ca += f * q.area_m2;
            }
        }
        (cr / a, sd / a, if all > 0.0 { ca / all } else { 0.0 })
    }

    /// GLOBE LAND v8 (`Land::area_remap`): a cell's column height in the dry frame. Its parcels' content over its area,
    /// on the column of its owner (kind, floor age and crust, stretching, heat); with `Land::straddle` its continental and
    /// oceanic parts each on their own column (the owner of that kind, or the part's largest parcel), side by side by
    /// their areas.
    fn cell_dry(&self, c: usize) -> f64 {
        let a = self.grid.sr[c] * self.facts.radius_m * self.facts.radius_m;
        let o = self.owner[c] as usize;
        // per kind: (crust m3, sediment m3, arc m3, area-weight, the largest share's parcel)
        let mut part = [(0.0f64, 0.0f64, 0.0f64, 0.0f64, usize::MAX, -1.0f64); 2];
        // GLOBE LAND v10 (`Land::column_anchor`): the continental part's own compensation, crust-weighted
        let anchored = !self.anchor.is_empty();
        let mut anc = 0.0f64;
        for &(k, f) in &self.remap_w[c] {
            let q = &self.parcels[k as usize];
            let i = if q.kind == Kind::Continent { 1 } else { 0 };
            if anchored && i == 1 {
                anc += f * q.cont_m3 as f64 * self.anchor_m(q);
            }
            let p = &mut part[i];
            p.0 += f * q.cont_m3 as f64;
            p.1 += f * q.sed_m3 as f64;
            p.2 += f * q.arc_m3 as f64;
            let w = f * q.area_m2;
            p.3 += w;
            let w = if k as usize == o { f64::INFINITY } else { w };
            if w > p.5 || (w == p.5 && (k as usize) < p.4) {
                p.4 = k as usize;
                p.5 = w;
            }
        }
        let all = part[0].3 + part[1].3;
        if !self.land.straddle {
            // one column on the owner's (an orphan of the other kind laid here counts as its content too)
            let mut q = self.parcels[o];
            q.area_m2 = a;
            q.cont_m3 = (part[0].0 + part[1].0).round() as i64;
            q.sed_m3 = (part[0].1 + part[1].1).round() as i64;
            q.arc_m3 = ((part[0].2 + part[1].2).round() as i64).min(q.cont_m3);
            if anchored && q.kind == Kind::Continent {
                return self.dry_of_heat_own(&q) + if part[1].0 > 0.0 { anc / part[1].0 } else { 0.0 };
            }
            return self.dry_of_heat(&q);
        }
        let mut z = 0.0;
        for p in &part {
            if p.4 == usize::MAX || p.3 <= 0.0 {
                continue;
            }
            let share = p.3 / all;
            // the part's column: its content over its share of the cell
            let mut q = self.parcels[p.4];
            let area = share * a;
            q.area_m2 = area;
            q.cont_m3 = p.0.round() as i64;
            q.sed_m3 = p.1.round() as i64;
            q.arc_m3 = (p.2.round() as i64).min(q.cont_m3);
            if anchored && q.kind == Kind::Continent {
                z += share * (self.dry_of_heat_own(&q) + if p.0 > 0.0 { anc / p.0 } else { 0.0 });
                continue;
            }
            z += share * self.dry_of_heat(&q);
        }
        z
    }
}

/// GLOBE LAND v8 (`Land::thermal_earth`): Earth's continental columns under the globe's own law (the crystalline crust's
/// Airy height on the 35 km anchor plus the porous sediment column, `porous_sed_dry_m`), against their height: CRUST1.0
/// (Laske et al. 2013, 1 x 1 degree, land within 60 degrees of the equator) grouped by its crustal type file (the CRUST1.0
/// add-on's types, "aligned with the crustal age map of Artemieva and Mooney"; `globeland8.md` 1), residual = top - Airy
/// - sediment, area-weighted (`target/planet-cache/globeland8/scripts/crust1_residual8.py`, DERIVED): Archean and Proterozoic
/// cratons -373 m (0.54 of the land), arcs and forearcs +471 m, extended crust and rifts +900 m, the two +693 m together;
/// orogens -69 m, all land -181 m. judgment: a never-heated column is a craton (`THERMAL_COLD_M`), a column at its event
/// stands as Earth's arcs and rifts (`THERMAL_HOT_M`), and the heat left (`thermal_share`) carries it between them.
pub const THERMAL_COLD_M: f64 = -373.0;
pub const THERMAL_HOT_M: f64 = 693.0;
pub fn thermal_earth_m(age: Option<f64>) -> f64 {
    THERMAL_COLD_M + (THERMAL_HOT_M - THERMAL_COLD_M) * age.map(thermal_share).unwrap_or(0.0)
}

/// GLOBE LAND v8 (`Land::ridge_age`): the share of Forsyth & Uyeda's ridge push (`FU_RIDGE_PUSH`, taken as T&S 6-22's
/// push on 100 Myr old lithosphere, `FU_RIDGE_PUSH_MYR`) a plate whose oldest floor is `age_myr` old feels: T&S eq. 6-405,
/// F_rp = g rho_m alpha (T1 - T0) (1 + 2 rho_m alpha (T1 - T0) / (pi (rho_m - rho_w))) kappa t, linear in the age t of the
/// lithosphere it acts on. judgment: at most the 100 Myr push (the floor stops deepening by about then: Hillier & Watts'
/// curve turns at 85 Myr, `featureless_depth_m`), and the plate's oldest floor is where its push is summed to.
pub fn ridge_push_share(age_myr: f64) -> f64 {
    (age_myr / FU_RIDGE_PUSH_MYR).clamp(0.0, 1.0)
}

/// GLOBE LAND v8 (`Land::deep_flux`): the share of a coast's load that passes its shelf to the deep sea. Chakrapani 2005
/// (Current Science 88(4), `globeland8.md` 2c): of the Ganga-Brahmaputra's 1.1 billion t/yr "55% ... is retained by
/// their delta, with 36% reaching the shelf and 9% reaching the deep sea"; of the Amazon's, "20% ... is retained by its
/// delta; the remaining 80% is deposited on the continental shelf and coast" (none to the deep sea). judgment: the
/// larger measured split, 0.09 (no global per-sink split was found: Milliman & Syvitski 1992, "we don't know"). The
/// standing stock `DEEP_SHARE` reads (GlobSed's deep floor, a third of the ocean's sediment) is a stock of a floor that
/// is subducted with its cover while margins keep theirs, and holds the biogenic ooze a lifeless world does not make:
/// Milliman & Droxler 1995's deep-sea CaCO3 accumulation, 11e12 mol/yr (`pelagic.md`), is 0.39 km3/yr of grains.
pub const DEEP_FLUX_SHARE: f64 = 0.09;

/// GLOBE LAND v8 (`Land::suction_cap`): Conrad & Lithgow-Bertelloni 2002 (Science 298, p. 208, `globeland5-plates.md` 2a):
/// "observed plate motions ... in which overriding plates move at one-fourth to one-third the rate of subducting plates".
/// judgment: the upper end, one third.
pub const OVER_SHARE: f64 = 1.0 / 3.0;

impl Globe {
    /// GLOBE LAND v8 (`Land::suction_cap`): every plate with more overriding edge than slab edge (`plate_census`'s classes
    /// on the raster's cell edges, the closings as `drive_fu` read them) whose motion toward its trenches, averaged over
    /// its overriding edges, exceeds `OVER_SHARE` of the subducting plates' motion toward it there, turns slower by the
    /// ratio (its pole kept). Plates in index order; the subducting plates' spins are the solve's, uncapped.
    fn cap_suction(&self, oms: &mut [V3], cont: &[f64], pairs: &HashMap<(u16, u16), (f64, f64)>) {
        let np = oms.len();
        let nc = self.grid.centre.len();
        let plate_of = |c: usize| self.parcels[self.owner[c] as usize].plate;
        // per plate: (own motion toward the trench, the slab's toward it, overriding km, slab km)
        let mut acc = vec![[0.0f64; 4]; np];
        for c in 0..nc {
            let a = plate_of(c);
            let pa = &self.parcels[self.owner[c] as usize];
            let p = self.grid.centre[c];
            for &n in self.grid.near[c].iter().take(4) {
                let n = n as usize;
                let bp = plate_of(n);
                if bp == a {
                    continue;
                }
                let pb = &self.parcels[self.owner[n] as usize];
                let (mut ma, mut mb) = ([0.0f64; 3], [0.0f64; 3]);
                for &k in &self.grid.ring2[c] {
                    let k = k as usize;
                    let pk = plate_of(k);
                    if pk == a {
                        ma = add(ma, self.grid.centre[k], 1.0);
                    } else if pk == bp {
                        mb = add(mb, self.grid.centre[k], 1.0);
                    }
                }
                let (v, head) = self.closing(a, bp, norm(ma), norm(mb));
                if !head || v <= 0.0 {
                    continue;
                }
                let q = self.grid.centre[n];
                let d = add(q, p, -dot(p, q));
                let l = dot(d, d).sqrt();
                if l <= 0.0 {
                    continue;
                }
                let dh = [d[0] / l, d[1] / l, d[2] / l];
                if (pa.kind == Kind::Ocean || self.sinks(pa)) && self.overrides_at(pb, pa, cont, pairs) {
                    acc[a as usize][3] += 1.0;
                } else if (pb.kind == Kind::Ocean || self.sinks(pb)) && self.overrides_at(pa, pb, cont, pairs) {
                    let e = &mut acc[a as usize];
                    e[0] += dot(cross(oms[a as usize], p), dh);
                    e[1] -= dot(cross(oms[bp as usize], p), dh);
                    e[2] += 1.0;
                }
            }
        }
        let cap: Vec<f64> = acc
            .iter()
            .map(|e| if e[2] > e[3] && e[1] > 0.0 && e[0] > OVER_SHARE * e[1] { OVER_SHARE * e[1] / e[0] } else { 1.0 })
            .collect();
        for (om, k) in oms.iter_mut().zip(cap) {
            *om = [om[0] * k, om[1] * k, om[2] * k];
        }
    }
}

// GLOBE LAND v9 (12-05): continents stretched across their rift zones until breakup. Diagnosis and numbers:
// docs/WORLD-GLOBE.md section 35; sources source notes: globeland9.md.

/// GLOBE LAND v10 (`Land::slow_rift`): the full rate a continental rift opens at in its slow phase, mm/yr. Brune et al.
/// 2016 (Nature 536:201, `globeland9.md` 3b): "rifted margins feature an initial, slow rift phase (< 10 mm/yr, full
/// rate)"; their Gulf of California reconstruction "proceeded at an average of 7.7 mm/yr from ~30-18 Myr ago, and 8.3
/// mm/yr from ~18-12 Myr ago". judgment: 8 mm/yr, the Gulf's two averages' middle, under Brune's bound.
pub const SLOW_RIFT_MM_YR: f64 = 8.0;
/// GLOBE LAND v10 (`Land::slow_rift`): how long a rift's slow phase lasts, Myr: one of Brune et al. 2016's five margins
/// (`globeland9.md` 3b, DERIVED as onset minus speed-up): South Atlantic ~25, central North Atlantic ~40, North
/// America-Iberia ~55, Australia-Antarctica ~55-65, North America-Greenland ~60-70 (ranges at their middles). Each rift
/// draws one by a seeded hash (judgment: Earth's five, equally likely). After it the rift opens at its plates' own speed
/// ("the fast rift phase starts ~10 Myr before inception of break-up").
pub const SLOW_RIFT_MYR: [f64; 5] = [25.0, 40.0, 55.0, 60.0, 65.0];

impl Globe {
    /// GLOBE LAND v10 (`Land::slow_rift`): a pair of plates opening head-on (within `HEAD_ON`) across an edge with
    /// continent on both sides is a continental rift (registered once, `rifts_slow`); while in its slow phase the plates
    /// its slow rifts link are drawn together about their area-weighted mean rotation until the fastest continental edge
    /// of any of them opens at `SLOW_RIFT_MM_YR` (the group's mean rotation, and so its momentum against the mantle, kept).
    /// `scale_with_slow_rifts` alternates it with `scale_speeds`: the rest of the world opens what the heat asks, the
    /// rifts their own rate.
    fn slow_rifts(&mut self) {
        if !self.land.slow_rift || self.owner.len() != self.grid.centre.len() {
            return;
        }
        let r = self.facts.radius_m;
        let nc = self.grid.centre.len();
        let at: HashMap<u32, usize> = self.parcels.iter().enumerate().map(|(i, q)| (q.id, i)).collect();
        let plate_of = |c: usize| self.parcels[self.owner[c] as usize].plate;
        let is_cont = |c: usize| self.parcels[self.owner[c] as usize].kind == Kind::Continent;
        let pair_of = |x: &RiftPhase| -> Option<(u16, u16)> {
            let (a, b) = (self.parcels[*at.get(&x.side_a)?].plate, self.parcels[*at.get(&x.side_b)?].plate);
            (a != b).then_some((a.min(b), a.max(b)))
        };
        // the opening edges with continent on both sides, by plate pair: (pair, first edge's two parcel ids)
        let mut found: std::collections::BTreeMap<(u16, u16), (u32, u32)> = std::collections::BTreeMap::new();
        for c in 0..nc {
            if !is_cont(c) {
                continue;
            }
            let a = plate_of(c);
            for &n in self.grid.near[c].iter().take(4) {
                let n = n as usize;
                let b = plate_of(n);
                if b == a || !is_cont(n) {
                    continue;
                }
                let key = (a.min(b), a.max(b));
                if found.contains_key(&key) {
                    continue;
                }
                let (mut ma, mut mb) = ([0.0f64; 3], [0.0f64; 3]);
                for &k in &self.grid.ring2[c] {
                    let k = k as usize;
                    let pk = plate_of(k);
                    if pk == a {
                        ma = add(ma, self.grid.centre[k], 1.0);
                    } else if pk == b {
                        mb = add(mb, self.grid.centre[k], 1.0);
                    }
                }
                let (v, head) = self.closing(a, b, norm(ma), norm(mb));
                if v < 0.0 && head {
                    found.insert(key, (self.parcels[self.owner[c] as usize].id, self.parcels[self.owner[n] as usize].id));
                }
            }
        }
        let known: Vec<(u16, u16)> = self.rifts_slow.iter().filter_map(|x| pair_of(x)).collect();
        for (key, (ia, ib)) in found {
            if known.contains(&key) {
                continue;
            }
            let k = (h01(u64::from(ia), u64::from(ib) ^ self.now.to_bits(), self.seed) * SLOW_RIFT_MYR.len() as f64) as usize;
            self.rifts_slow.push(RiftPhase { side_a: ia, side_b: ib, t0: self.now, slow_myr: SLOW_RIFT_MYR[k.min(SLOW_RIFT_MYR.len() - 1)], broken_at: f64::NAN, rate_mm_yr: 0.0 });
        }
        // each plate's area (the weights of the pair's mean rotation)
        let mut area = vec![0.0f64; self.plates.len()];
        for q in &self.parcels {
            area[q.plate as usize] += q.area_m2;
        }
        let lim = SLOW_RIFT_MM_YR * 1.0e3; // m/Myr
        // the plates in slow rifts, linked into groups by their rifts: a group turns about its area-weighted mean rotation
        // with every relative rotation in it scaled by one factor, the largest that holds every slow rift in it at `lim`
        // (one factor scales every opening across the group's rifts alike, so one step holds them all; judgment: two
        // plates linked only through a third's slow rifts are slowed with them)
        let np = self.plates.len();
        let mut up: Vec<usize> = (0..np).collect();
        fn root(up: &mut [usize], mut x: usize) -> usize {
            while up[x] != x {
                up[x] = up[up[x]];
                x = up[x];
            }
            x
        }
        let slow: Vec<(usize, u16, u16)> = self.rifts_slow.iter().enumerate().filter(|(_, x)| self.now - x.t0 < x.slow_myr).filter_map(|(i, x)| pair_of(x).map(|(a, b)| (i, a, b))).collect();
        for &(_, a, b) in &slow {
            let (ra, rb) = (root(&mut up, a as usize), root(&mut up, b as usize));
            if ra != rb {
                up[ra.max(rb)] = ra.min(rb);
            }
        }
        // each slow rift's fastest opening across its continental edges now, m/Myr
        let opening = |a: u16, b: u16| -> f64 {
            let mut vmax = 0.0f64;
            for c in 0..nc {
                if plate_of(c) != a || !is_cont(c) {
                    continue;
                }
                let p = self.grid.centre[c];
                for &n in self.grid.near[c].iter().take(4) {
                    let n = n as usize;
                    if plate_of(n) != b || !is_cont(n) {
                        continue;
                    }
                    let q = self.grid.centre[n];
                    let d = add(q, p, -dot(p, q));
                    let ld = dot(d, d).sqrt();
                    if ld <= 0.0 {
                        continue;
                    }
                    let (va, vb) = (self.vel(a, p), self.vel(b, p));
                    vmax = vmax.max(-dot([va[0] - vb[0], va[1] - vb[1], va[2] - vb[2]], d) / ld * r);
                }
            }
            vmax
        };
        let open: Vec<f64> = slow.iter().map(|&(_, a, b)| opening(a, b)).collect();
        let mut fac: std::collections::BTreeMap<usize, f64> = std::collections::BTreeMap::new();
        for (k, &(i, a, _)) in slow.iter().enumerate() {
            let g = root(&mut up, a as usize);
            let f = fac.entry(g).or_insert(1.0);
            if open[k] > lim {
                *f = f.min(lim / open[k]);
            }
            self.rifts_slow[i].rate_mm_yr = open[k] * 1.0e-3;
        }
        for (&g, &f) in &fac {
            if f >= 1.0 {
                continue;
            }
            let members: Vec<usize> = (0..np).filter(|&k| root(&mut up, k) == g).collect();
            let w = |k: usize| {
                let pl = &self.plates[k];
                [pl.pole[0] * pl.omega, pl.pole[1] * pl.omega, pl.pole[2] * pl.omega]
            };
            let at: f64 = members.iter().map(|&k| area[k]).sum();
            if at <= 0.0 {
                continue;
            }
            let wm = members.iter().fold([0.0f64; 3], |s, &k| add(s, w(k), area[k] / at));
            let ws: Vec<V3> = members.iter().map(|&k| w(k)).collect();
            for (&k, &wk) in members.iter().zip(&ws) {
                let o = add(wm, add(wk, wm, -1.0), f);
                let len = dot(o, o).sqrt();
                let pl = &mut self.plates[k];
                pl.pole = if len > 0.0 { [o[0] / len, o[1] / len, o[2] / len] } else { [0.0, 0.0, 1.0] };
                pl.omega = len;
            }
            for (k, &(i, a, _)) in slow.iter().enumerate() {
                if root(&mut up, a as usize) == g {
                    self.rifts_slow[i].rate_mm_yr = open[k] * f * 1.0e-3;
                }
            }
        }
    }

    /// GLOBE LAND v10 (`Land::slow_rift`): the slow rifts held, and the world's heat still met: the rifts' groups slowed
    /// (`slow_rifts`) and every plate scaled again to the heat's opening (`scale_speeds`), in turn (judgment: four turns;
    /// `drive` holds the rifts once more after the terminal cap).
    fn scale_with_slow_rifts(&mut self) {
        if !self.land.slow_rift {
            return;
        }
        for _ in 0..4 {
            self.slow_rifts();
            self.scale_speeds();
        }
    }

    /// GLOBE LAND v10 (`Land::slow_rift`): new floor opened between `plate` and a continent of one of `others`: the rift
    /// between them has broken up (its first breakup kept).
    fn rift_broke(&mut self, plate: u16, others: &[u16]) {
        let at: HashMap<u32, usize> = self.parcels.iter().enumerate().map(|(i, q)| (q.id, i)).collect();
        let now = self.now;
        for x in self.rifts_slow.iter_mut() {
            if !x.broken_at.is_nan() {
                continue;
            }
            let (Some(&ia), Some(&ib)) = (at.get(&x.side_a), at.get(&x.side_b)) else { continue };
            let (a, b) = (self.parcels[ia].plate, self.parcels[ib].plate);
            if (a == plate && others.contains(&b)) || (b == plate && others.contains(&a)) {
                x.broken_at = now;
            }
        }
    }

    /// GLOBE LAND v10 (`Land::slow_rift`, the realm's inheritance): the rift nearest the parcel `id` now among those
    /// its plate takes part in, with the continental columns of the two sides within `2 RIFT_ZONE_M` of their shared
    /// continental edges: (rift, km, [(km from the nearest such edge, beta, crust m, side 0/1)]), the columns ascending by
    /// distance; and the parcel's own distance from those edges, km. None if the parcel's plate is in no registered rift
    /// or the rift has no continental edge now.
    pub fn rift_profile(&self, id: u32) -> Option<(RiftPhase, f64, Vec<(f64, f64, f64, u8)>)> {
        if self.rifts_slow.is_empty() {
            return None;
        }
        let at: HashMap<u32, usize> = self.parcels.iter().enumerate().map(|(i, q)| (q.id, i)).collect();
        let me = &self.parcels[*at.get(&id)?];
        let r = self.facts.radius_m;
        let nc = self.grid.centre.len();
        if self.owner.len() != nc {
            return None;
        }
        let plate_of = |c: usize| self.parcels[self.owner[c] as usize].plate;
        let is_cont = |c: usize| self.parcels[self.owner[c] as usize].kind == Kind::Continent;
        let mut best: Option<(f64, RiftPhase, Vec<V3>, (u16, u16))> = None;
        for x in &self.rifts_slow {
            let (Some(&ia), Some(&ib)) = (at.get(&x.side_a), at.get(&x.side_b)) else { continue };
            let (a, b) = (self.parcels[ia].plate, self.parcels[ib].plate);
            if a == b || (me.plate != a && me.plate != b) {
                continue;
            }
            let mut edges = Vec::new();
            for c in 0..nc {
                if plate_of(c) != a || !is_cont(c) {
                    continue;
                }
                for &n in self.grid.near[c].iter().take(4) {
                    let n = n as usize;
                    if plate_of(n) == b && is_cont(n) {
                        edges.push(norm(add(self.grid.centre[c], self.grid.centre[n], 1.0)));
                    }
                }
            }
            let d = edges.iter().map(|&e| angle(e, me.p)).fold(f64::INFINITY, f64::min);
            if d.is_finite() && best.as_ref().is_none_or(|bb| d < bb.0) {
                best = Some((d, *x, edges, (a, b)));
            }
        }
        let (d_me, x, edges, (a, b)) = best?;
        let lim = 2.0 * RIFT_ZONE_M / r;
        let mut out: Vec<(f64, f64, f64, u8)> = self
            .parcels
            .iter()
            .filter(|q| q.kind == Kind::Continent && (q.plate == a || q.plate == b))
            .filter_map(|q| {
                let d = edges.iter().map(|&e| angle(e, q.p)).fold(f64::INFINITY, f64::min);
                (d <= lim).then(|| (d * r * 1.0e-3, q.beta, q.thick_m(), (q.plate == b) as u8))
            })
            .collect();
        out.sort_by(|p, q| p.0.total_cmp(&q.0).then(p.3.cmp(&q.3)).then(p.1.total_cmp(&q.1)));
        Some((x, d_me * r * 1.0e-3, out))
    }

    /// GLOBE LAND v10 (`Land::keep_slabs`): the plates that carry a live slab: oceanic (or sinking) cells under a trench
    /// whose overriding cell's slab (`slab_cells`) has reached `SLAB_ARC_M`, the length at which its arc erupts.
    fn slab_plates(&self) -> Vec<bool> {
        let np = self.plates.len();
        let mut out = vec![false; np];
        let Some(slab) = self.slab_cells() else { return out };
        let cont = self.plate_cont();
        let pairs = self.contact_ages();
        for c in 0..self.grid.centre.len() {
            let pa = &self.parcels[self.owner[c] as usize];
            if out[pa.plate as usize] || !(pa.kind == Kind::Ocean || self.sinks(pa)) {
                continue;
            }
            for &n in self.grid.near[c].iter().take(4) {
                let pb = &self.parcels[self.owner[n as usize] as usize];
                if pb.plate != pa.plate && slab[n as usize] >= SLAB_ARC_M && self.overrides_at(pb, pa, &cont, &pairs) {
                    out[pa.plate as usize] = true;
                    break;
                }
            }
        }
        out
    }
}

/// GLOBE LAND v10 (`Land::column_anchor`): Earth's untouched interiors' crust about its mean, m, at the quantiles
/// (i + 0.5) / 40. DERIVED (`target/planet-cache/globeland10/scripts/crust1_anchor_consts.py`) from CRUST1.0 (Laske et al. 2013,
/// `globeland3`; crust = the crystalline layers, the top of the upper crust to the Moho) over its Archean, Proterozoic
/// and platform cells on land within 60 degrees of the equator (cos-latitude weights; 6,935 cells): mean 37.87 km,
/// sd 4.64 km. Zoback & Mooney 2003 (`globeland8.md`): crust at or near sea level "vary between 25 and 55 km".
pub const CRATON_CRUST_Q_M: [f64; 40] = [
    -13053.0, -8866.0, -7366.0, -6291.0, -5556.0, -4766.0, -4066.0, -3485.0, -2966.0, -2566.0, -2166.0, -1876.0, -1766.0, -1366.0, -1066.0, -866.0, -666.0, -366.0, -66.0, 134.0,
    364.0, 674.0, 934.0, 1124.0, 1204.0, 1624.0, 1914.0, 2134.0, 2414.0, 2734.0, 3034.0, 3204.0, 3634.0, 4134.0, 4669.0, 5091.0, 5624.0, 6523.0, 7786.0, 10254.0,
];

/// GLOBE LAND v10 (`Land::column_anchor`): the share of a craton column's crust anomaly that shows in its height. DERIVED
/// (same script, same cells; ETOPO heights as CRUST1.0 carries them): Earth's interiors stand 0.0133 m higher per m of
/// crust (correlation 0.18), against the Airy anchor's (RHO_M - RHO_C) / RHO_M = 0.1515: 0.088. The rest is carried by
/// the column below the crust (its lower crust's and mantle lid's density).
pub const CRATON_HEIGHT_SHARE: f64 = 0.088;

/// GLOBE LAND v10 (`Land::column_anchor`): the spatial correlation of that crust: Gaussian-smoothed white fields of these
/// widths (m) summed with these variance shares (the rest uncorrelated from cell to cell) give exp(-d / 450 km) within
/// 0.012, and CRUST1.0's craton crust correlates +0.81, +0.55, +0.49, +0.40, +0.31, +0.24, +0.18, +0.13 at 114, 214,
/// 315, 402, 528, 708, 901, 1150 km (DERIVED, same script; exp(-d/450 km): 0.78, 0.62, 0.50, 0.41, 0.31, 0.21, 0.14,
/// 0.08; non-negative least squares over 0-1500 km).
pub const CRATON_CORR: [(f64, f64); 4] = [(100.0e3, 0.314), (200.0e3, 0.200), (400.0e3, 0.348), (800.0e3, 0.054)];

/// GLOBE LAND v10 (`Land::column_anchor`): each of the `cells`' crust off the mean, m: a seeded field with
/// `CRATON_CORR`'s correlation, mapped by rank onto `CRATON_CRUST_Q_M` (so the cells hold Earth's spread exactly as a
/// distribution; at a cell's own scale and up).
fn craton_spread(grid: &Grid, cells: &[usize], seed: u32, radius_m: f64) -> Vec<f64> {
    if cells.is_empty() {
        return Vec::new();
    }
    let nc = grid.centre.len();
    // the white field over the whole sphere (so no edge shapes the interior's field)
    let white = |k: u64| -> Vec<f64> {
        (0..nc)
            .map(|c| {
                // a normal deviate (Box-Muller) per cell
                let (u1, u2) = (h01(c as u64, 0xa11c_0000 + k, seed).max(1.0e-300), h01(c as u64, 0xa11d_0000 + k, seed));
                (-2.0 * u1.ln()).sqrt() * (2.0 * std::f64::consts::PI * u2).cos()
            })
            .collect()
    };
    let mut field = vec![0.0f64; cells.len()];
    let nugget = 1.0 - CRATON_CORR.iter().map(|x| x.1).sum::<f64>();
    let unit = |v: Vec<f64>| -> Vec<f64> {
        let m = v.iter().sum::<f64>() / v.len() as f64;
        let sd = (v.iter().map(|x| (x - m) * (x - m)).sum::<f64>() / v.len() as f64).sqrt().max(1.0e-12);
        v.into_iter().map(|x| (x - m) / sd).collect()
    };
    for (k, &(width, share)) in CRATON_CORR.iter().enumerate() {
        let wn = white(k as u64);
        let s = width / radius_m;
        let cut = (3.0 * s).cos();
        let sm: Vec<f64> = par_map(cells.len(), |i| {
            let p = grid.centre[cells[i]];
            let mut t = 0.0;
            for (c, &x) in wn.iter().enumerate() {
                let d = dot(p, grid.centre[c]);
                if d < cut {
                    continue;
                }
                let a = d.clamp(-1.0, 1.0).acos();
                t += x * grid.sr[c] * (-0.5 * a * a / (s * s)).exp();
            }
            t
        });
        for (f, x) in field.iter_mut().zip(unit(sm)) {
            *f += share.sqrt() * x;
        }
    }
    let wn = white(99);
    for (f, &c) in field.iter_mut().zip(cells) {
        *f += nugget.max(0.0).sqrt() * wn[c];
    }
    // by rank onto Earth's quantiles (ties by cell)
    let mut order: Vec<usize> = (0..cells.len()).collect();
    order.sort_by(|&x, &y| field[x].total_cmp(&field[y]).then(cells[x].cmp(&cells[y])));
    let n = cells.len() as f64;
    let q = &CRATON_CRUST_Q_M;
    let mut out = vec![0.0f64; cells.len()];
    for (rank, &i) in order.iter().enumerate() {
        let u = (rank as f64 + 0.5) / n * 40.0 - 0.5;
        out[i] = if u <= 0.0 {
            q[0]
        } else if u >= 39.0 {
            q[39]
        } else {
            let j = u.floor() as usize;
            q[j] + (q[j + 1] - q[j]) * (u - j as f64)
        };
    }
    out
}

/// GLOBE LAND v9 (`Land::rift_zone`): the width of a rift zone on one side of the gap, m: how far from the gap the
/// plate's continent thins to fill it. Tugend et al. 2024 (`globeland9.md` 1a): necking domains "∼25 km" to "∼100 km",
/// loosely defined ones "up to ∼200 km and in some cases more than 300 km wide", plus a COT of ~20-250 km; Christeson et
/// al. 2014 (5d): the eastern Gulf of Mexico's crust "thins from 25 km to 6–7 km" over "225 km". judgment: 300 km, the
/// wide end of the necking-plus-COT span, because a gap opens one 64-grid cell (~150 km) at a time and a zone narrower
/// than two cells holds no taper.
pub const RIFT_ZONE_M: f64 = 300.0e3;
/// GLOBE LAND v9 (`Land::rift_zone`): the crust at the gap's edge at breakup, m: Whitmarsh, Manatschal & Minshull 2001
/// (`globeland8.md` 4): the Iberia margin's crust "already thinned over a broad region by symmetric lithospheric-scale
/// pure shear from about 30-35 km to about 7 km" before the mantle was exhumed.
pub const RIFT_BREAK_M: f64 = 7_000.0;

impl Globe {
    /// Every point of `pts` (through `idx`) within `lim` radians of `p`, any reach: the grid's cells breadth first from
    /// `p`'s cell while their centres lie within `lim` and two spacings. Ascending.
    fn within_far(&self, idx: &Index, pts: &[V3], p: V3, lim: f64) -> Vec<u32> {
        if lim <= 1.9 * self.grid.spacing() {
            let mut v = idx.within(&self.grid, pts, p, lim);
            v.sort_unstable();
            return v;
        }
        let reach = lim + 2.0 * self.grid.spacing();
        let c0 = self.grid.cell_of(p);
        let mut seen: HashMap<u32, ()> = HashMap::new();
        seen.insert(c0 as u32, ());
        let mut front = vec![c0 as u32];
        let mut out = Vec::new();
        let cl = lim.cos();
        while !front.is_empty() {
            let mut next = Vec::new();
            for &c in &front {
                out.extend(idx.cells[c as usize].iter().copied().filter(|&k| dot(pts[k as usize], p) >= cl));
                for &n in &self.grid.near[c as usize] {
                    if !seen.contains_key(&n) && angle(self.grid.centre[n as usize], p) <= reach {
                        seen.insert(n, ());
                        next.push(n);
                    }
                }
            }
            front = next;
        }
        out.sort_unstable();
        out
    }

    /// GLOBE LAND v9 (`Land::rift_zone`): fill the gap `q` (a new cell at a breakup, on `q.plate`) with its rift zone's
    /// crust. The zone: the plate's continental parcels within `RIFT_ZONE_M` of the gap. Their crust and the gap's share
    /// one profile thinning toward the gap, h(x) = h_e + (h_top - h_e) x / W at distance x (h_top: the zone's thickest
    /// column), each column no thicker than it was (pure shear thins, it never thickens); h_e solves the pooled volume
    /// (bisection). If h_e would be under `RIFT_BREAK_M` the continent has broken up here: None, and the gap opens as
    /// floor. Otherwise each column takes its share (whole m3, the pool kept exactly; arc crust in proportion), each that
    /// thinned is stretched by its own factor more (`beta` multiplies; `stretched_at` now), and `q` is continent.
    /// GLOBE LAND v10 (`Land::slow_rift`): the zone takes in the continents of the plates `across` the gap too (a rift
    /// zone straddles its boundary: both sides thin; Brune et al. 2014/2016's necking zones span the rift).
    fn stretch_zone(&mut self, idx: &Index, pts: &[V3], q: &mut Parcel, across: &[u16]) -> Option<()> {
        let r = self.facts.radius_m;
        let w = RIFT_ZONE_M / r;
        let zone: Vec<usize> = self
            .within_far(idx, pts, q.p, w)
            .into_iter()
            .map(|j| j as usize)
            .filter(|&j| {
                let d = &self.parcels[j];
                (d.plate == q.plate || across.contains(&d.plate)) && d.kind == Kind::Continent && d.cont_m3 > 0
            })
            .collect();
        if zone.is_empty() {
            return None;
        }
        let x: Vec<f64> = zone.iter().map(|&j| (angle(pts[j], q.p) / w).min(1.0)).collect();
        let h0: Vec<f64> = zone.iter().map(|&j| self.parcels[j].thick_m()).collect();
        let a: Vec<f64> = zone.iter().map(|&j| self.parcels[j].area_m2).collect();
        let vol: i64 = zone.iter().map(|&j| self.parcels[j].cont_m3).sum();
        let arc: i64 = zone.iter().map(|&j| self.parcels[j].arc_m3).sum();
        let top = h0.iter().copied().fold(0.0f64, f64::max);
        let laid = |he: f64| -> f64 { (0..zone.len()).map(|i| a[i] * (he + (top - he) * x[i]).min(h0[i])).sum::<f64>() + q.area_m2 * he };
        // laid() rises with h_e; the pool fits at some h_e in [0, top]
        if laid(RIFT_BREAK_M) > vol as f64 {
            return None;
        }
        let (mut lo, mut hi) = (RIFT_BREAK_M, top);
        for _ in 0..60 {
            let mid = 0.5 * (lo + hi);
            if laid(mid) > vol as f64 {
                hi = mid;
            } else {
                lo = mid;
            }
        }
        let he = lo;
        // the columns' new volumes, whole m3; the gap takes the rest (the pool exactly)
        let mut left = vol;
        let mut arc_left = arc;
        for (i, &j) in zone.iter().enumerate() {
            let h = (he + (top - he) * x[i]).min(h0[i]);
            let v = ((h * a[i]).round() as i64).clamp(0, self.parcels[j].cont_m3).min(left);
            let p = &mut self.parcels[j];
            let take = p.cont_m3 - v;
            if take <= 0 {
                continue;
            }
            let ta = p.take_crust(take);
            let _ = ta;
            if p.cont_m3 > 0 {
                p.beta = p.beta.max(1.0) * (h0[i] / p.thick_m()).max(1.0);
            }
            // a gap-made column (born as stretched: the margin's transition, `Globe::sinks`) stays one as it thins
            if p.born == p.stretched_at {
                p.born = self.now;
            }
            p.stretched_at = self.now;
        }
        for &j in &zone {
            left -= self.parcels[j].cont_m3;
            arc_left -= self.parcels[j].arc_m3;
        }
        q.kind = Kind::Continent;
        q.cont_m3 = left.max(0);
        q.arc_m3 = arc_left.clamp(0, q.cont_m3);
        q.beta = if q.cont_m3 > 0 { (top / q.thick_m()).max(1.0) } else { 1.0 };
        q.stretched_at = self.now;
        // GLOBE LAND v10 (`Land::column_anchor`): the gap's crust came from the zone; so did its compensation (the zone's
        // start anchors, weighed by the crust each held before it stretched)
        if !self.anchor.is_empty() && vol > 0 {
            let an: f64 = zone.iter().enumerate().map(|(i, &j)| h0[i] * a[i] * self.anchor.get(&self.parcels[j].id).copied().unwrap_or(0.0)).sum::<f64>() / vol as f64;
            self.anchor.insert(q.id, an);
        }
        Some(())
    }
}

impl Globe {
    /// GLOBE LAND v9 (diagnostics): the ridges' length now, km: the raster edges `opening_m2_myr` counts (opening within
    /// `HEAD_ON` of head-on), each its cell's side.
    pub fn ridge_line_km(&self) -> f64 {
        let r = self.facts.radius_m;
        let plate_of = |c: usize| self.parcels[self.owner[c] as usize].plate;
        let per: Vec<f64> = par_map(self.grid.centre.len(), |c| {
            let (a, p) = (plate_of(c), self.grid.centre[c]);
            let mut o = 0.0;
            for &n in self.grid.near[c].iter().take(4) {
                let n = n as usize;
                let b = plate_of(n);
                if n < c || b == a {
                    continue;
                }
                let (mut ma, mut mb) = ([0.0f64; 3], [0.0f64; 3]);
                for &k in &self.grid.ring2[c] {
                    let k = k as usize;
                    let pk = plate_of(k);
                    if pk == a {
                        ma = add(ma, self.grid.centre[k], 1.0);
                    } else if pk == b {
                        mb = add(mb, self.grid.centre[k], 1.0);
                    }
                }
                let (v, head) = self.closing(a, b, norm(ma), norm(mb));
                let _ = p;
                if v < 0.0 && head {
                    o += self.grid.sr[c].sqrt() * r * 1.0e-3;
                }
            }
            o
        });
        per.iter().sum()
    }

    /// GLOBE LAND v10 (diagnostics): the ridges as a line, km, `trench_line_km`'s way (each opening edge weighed by |its
    /// normal . the boundary's|, so a staircase along a slanted ridge sums to the ridge's length; `ridge_line_km` counts
    /// every edge whole): [all, opening within 30 degrees of head-on, with continent on both sides (a continental rift),
    /// of plates whose relative motion there is over `TERMINAL_MM_YR` / 4, and the opening, km2/yr].
    pub fn ridge_census(&self) -> [f64; 5] {
        let r = self.facts.radius_m;
        let plate_of = |c: usize| self.parcels[self.owner[c] as usize].plate;
        let kind_of = |c: usize| self.parcels[self.owner[c] as usize].kind;
        let per: Vec<[f64; 5]> = par_map(self.grid.centre.len(), |c| {
            let (a, p) = (plate_of(c), self.grid.centre[c]);
            let mut o = [0.0f64; 5];
            for &n in self.grid.near[c].iter().take(4) {
                let n = n as usize;
                let b = plate_of(n);
                if n < c || b == a {
                    continue;
                }
                let (mut ma, mut mb) = ([0.0f64; 3], [0.0f64; 3]);
                for &k in &self.grid.ring2[c] {
                    let k = k as usize;
                    let pk = plate_of(k);
                    if pk == a {
                        ma = add(ma, self.grid.centre[k], 1.0);
                    } else if pk == b {
                        mb = add(mb, self.grid.centre[k], 1.0);
                    }
                }
                let (ma, mb) = (norm(ma), norm(mb));
                let (v, head) = self.closing(a, b, ma, mb);
                if !(v < 0.0 && head) {
                    continue;
                }
                let q = self.grid.centre[n];
                let d = add(q, p, -dot(p, q));
                let w = add(mb, ma, -dot(ma, mb));
                let (ld, lw) = (dot(d, d).sqrt(), dot(w, w).sqrt());
                if ld <= 0.0 || lw <= 0.0 {
                    continue;
                }
                let km = (dot(d, w) / (ld * lw)).abs() * self.grid.sr[c].sqrt() * r * 1.0e-3;
                let (va, vb) = (self.vel(a, p), self.vel(b, p));
                let rel = [va[0] - vb[0], va[1] - vb[1], va[2] - vb[2]];
                let lr = dot(rel, rel).sqrt();
                o[0] += km;
                if lr > 0.0 && (-v / r) >= (std::f64::consts::PI / 6.0).cos() * lr {
                    o[1] += km;
                }
                if kind_of(c) == Kind::Continent && kind_of(n) == Kind::Continent {
                    o[2] += km;
                }
                if lr * r * 1.0e-3 > TERMINAL_MM_YR / 4.0 {
                    o[3] += km;
                }
                let part = -dot(rel, d) / ld * r;
                o[4] += part.max(0.0) * self.grid.sr[c].sqrt() * r * 1.0e-12;
            }
            o
        });
        let mut t = [0.0f64; 5];
        for x in per {
            for i in 0..5 {
                t[i] += x[i];
            }
        }
        t
    }
}

/// GLOBE LAND v9 (`Land::plate_merge`): a boundary slower than this is dead, mm/yr. Brune et al. 2016 (`globeland9.md`):
/// rifts that kept extending after their fast phase did so at "1-2 mm/yr"; judgment: the lower end, so a boundary moving
/// as slowly as Earth's slowest measured extension still counts as one.
pub const DEAD_MM_YR: f64 = 1.0;

impl Globe {
    /// GLOBE LAND v9 (`Land::plate_merge`): every pair of plates whose shared raster edges move past each other at an RMS
    /// relative speed under `DEAD_MM_YR` joins (union by the lower index, pairs in index order); returns whether any did.
    fn merge_dead(&mut self) -> bool {
        let nc = self.grid.centre.len();
        let r = self.facts.radius_m;
        let plate_of: Vec<u16> = self.owner.iter().map(|&k| self.parcels[k as usize].plate).collect();
        let mut acc: std::collections::BTreeMap<(u16, u16), (f64, f64)> = std::collections::BTreeMap::new();
        for c in 0..nc {
            let a = plate_of[c];
            let p = self.grid.centre[c];
            for &n in self.grid.near[c].iter().take(4) {
                let b = plate_of[n as usize];
                if b <= a {
                    continue;
                }
                let (va, vb) = (self.vel(a, p), self.vel(b, p));
                let d = [va[0] - vb[0], va[1] - vb[1], va[2] - vb[2]];
                // m/Myr -> mm/yr: x 1e-3
                let v2 = dot(d, d) * r * r * 1.0e-6;
                let e = acc.entry((a, b)).or_insert((0.0, 0.0));
                e.0 += v2;
                e.1 += 1.0;
            }
        }
        let mut up: Vec<u16> = (0..self.plates.len() as u16).collect();
        fn root(up: &mut [u16], mut x: u16) -> u16 {
            while up[x as usize] != x {
                up[x as usize] = up[up[x as usize] as usize];
                x = up[x as usize];
            }
            x
        }
        let mut any = false;
        for (&(a, b), &(s, n)) in &acc {
            if n > 0.0 && (s / n).sqrt() < DEAD_MM_YR {
                let (ra, rb) = (root(&mut up, a), root(&mut up, b));
                if ra != rb {
                    let (lo, hi) = if ra < rb { (ra, rb) } else { (rb, ra) };
                    up[hi as usize] = lo;
                    any = true;
                }
            }
        }
        if any {
            for i in 0..self.parcels.len() {
                let pl = self.parcels[i].plate;
                self.parcels[i].plate = root(&mut up, pl);
            }
            self.trace.merges += 1;
        }
        any
    }
}

// GLOBE LAND v12 (diagnostics, off unless `Globe::acct_start` is called; reads the parcels, never writes): the crust and
// sediment of chosen cohorts of parcels (by id), and every step phase's net change to each, in exact m3.
thread_local! {
    static ACCT: std::cell::RefCell<Option<Acct>> = const { std::cell::RefCell::new(None) };
}

#[derive(Default, Clone, Debug)]
pub struct Acct {
    /// Per cohort: the parcel ids in it (indexed by id).
    pub sets: Vec<Vec<bool>>,
    /// Per cohort: crust and sediment at the last mark, m3.
    pub last: Vec<(i128, i128)>,
    /// (cohort, phase) -> net change in crust and sediment since the last drain, m3.
    pub net: std::collections::BTreeMap<(usize, &'static str), (i128, i128)>,
    /// (cohort, name) -> a gross flow out of the cohort since the last drain, m3.
    pub gross: std::collections::BTreeMap<(usize, &'static str), i128>,
    /// GLOBE LAND v15: the cohorts are the parcels of each kind NOW (0: continental, 1: oceanic), not a fixed set of ids.
    pub by_kind: bool,
}

impl Globe {
    /// Start the cohorts' accounting (each a list of parcel ids); the marks that follow net against this moment.
    pub fn acct_start(&self, cohorts: &[Vec<u32>]) {
        let n = self.parcels.iter().map(|q| q.id as usize).max().unwrap_or(0) + 1;
        let mut a = Acct::default();
        for ids in cohorts {
            let mut v = vec![false; n.max(ids.iter().map(|&i| i as usize + 1).max().unwrap_or(0))];
            for &i in ids {
                v[i as usize] = true;
            }
            a.sets.push(v);
        }
        a.last = (0..cohorts.len()).map(|i| Self::acct_sum(&a.sets[i], &self.parcels)).collect();
        ACCT.with(|c| *c.borrow_mut() = Some(a));
    }

    /// GLOBE LAND v15: start the accounting by kind: cohort 0 is every continental parcel, cohort 1 every oceanic one, as
    /// they stand at each mark (parcels made and taken between marks show in that phase's net).
    pub fn acct_start_kinds(&self) {
        let mut a = Acct { by_kind: true, sets: vec![Vec::new(), Vec::new()], ..Acct::default() };
        a.last = vec![Self::acct_kind_sum(&self.parcels, Kind::Continent), Self::acct_kind_sum(&self.parcels, Kind::Ocean)];
        ACCT.with(|c| *c.borrow_mut() = Some(a));
    }

    fn acct_kind_sum(parcels: &[Parcel], kind: Kind) -> (i128, i128) {
        let mut t = (0i128, 0i128);
        for q in parcels {
            if q.kind == kind {
                t.0 += i128::from(q.cont_m3);
                t.1 += i128::from(q.sed_m3);
            }
        }
        t
    }

    fn acct_sum(set: &[bool], parcels: &[Parcel]) -> (i128, i128) {
        let mut t = (0i128, 0i128);
        for q in parcels {
            if (q.id as usize) < set.len() && set[q.id as usize] {
                t.0 += i128::from(q.cont_m3);
                t.1 += i128::from(q.sed_m3);
            }
        }
        t
    }

    /// Attribute everything that changed since the last mark to `phase`.
    pub fn acct_mark(&self, phase: &'static str) {
        ACCT.with(|c| {
            if let Some(a) = c.borrow_mut().as_mut() {
                for i in 0..a.sets.len() {
                    let now = if a.by_kind {
                        Self::acct_kind_sum(&self.parcels, if i == 0 { Kind::Continent } else { Kind::Ocean })
                    } else {
                        Self::acct_sum(&a.sets[i], &self.parcels)
                    };
                    let d = (now.0 - a.last[i].0, now.1 - a.last[i].1);
                    a.last[i] = now;
                    let e = a.net.entry((i, phase)).or_insert((0, 0));
                    e.0 += d.0;
                    e.1 += d.1;
                }
            }
        });
    }

    /// A gross flow out of the cohorts that hold the parcel `id`.
    pub fn acct_gross(&self, name: &'static str, id: u32, v: i64) {
        ACCT.with(|c| {
            if let Some(a) = c.borrow_mut().as_mut() {
                for i in 0..a.sets.len() {
                    if (id as usize) < a.sets[i].len() && a.sets[i][id as usize] {
                        *a.gross.entry((i, name)).or_insert(0) += i128::from(v);
                    }
                }
            }
        });
    }

    /// The accounting since the last drain (the cohorts' crust and sediment now, the phase nets, the gross flows).
    pub fn acct_drain(&self) -> Option<(Vec<(i128, i128)>, Acct)> {
        ACCT.with(|c| {
            c.borrow_mut().as_mut().map(|a| {
                let out = a.clone();
                a.net.clear();
                a.gross.clear();
                (out.last.clone(), out)
            })
        })
    }
}
