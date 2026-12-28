//! The island chain: one time-stepped world on a seed, joining the chemistry
//! modules with ONE exact element book.
//!
//! The chain (plan: the original design notes
//! section 6b), each step of `dt` years:
//!  1. Mantle: `mantle::silicate_oxides` of the seed's own world on the Sossi
//!     et al. 2022 disc (`Cosmos::of_with(seed, Disc::Sossi2022)`).
//!  2. Plume: `melt::rise` at the plume's T_P, `primary::pooled_melt`,
//!     `primary::melt_parcel` (whole moles). T_P: Korenaga 2006's heat-flow
//!     scaling for the ambient mantle (Q ~ T^6.52 anchored at 36 TW and
//!     1350 C, Fig. 1 caption, E = 300 kJ/mol) plus Herzberg et al. 2007's
//!     plume excess (200 C, [39]: "typically about 200-300 C"; Hawaii 1550 C
//!     over the 1350 C anchor). source notes: tp-vs-heat.md.
//!  3. Ascent: `primary::olivine_fractionate` to the lava's MgO; the olivine
//!     is an intrusive cumulate (a Layer), the melt keeps the volatiles
//!     (Tucker et al. 2019 mantle CO2; H2O from Herzberg 2007 [37]:
//!     plume-volatiles.md) and loses what the vent's pressure cannot hold
//!     (`magma` solubility): CO2 to the sea (submarine) or the air (land),
//!     H2O to the sea.
//!  4. Eruption: the share below sea level is `quench`ed against the sea
//!     (and `vent_exchange`d while hot, then `palagonitize`d against the sea
//!     vector); the share on land is `norm::norm_layer` (minerals). What the
//!     glass loses meets the unit's pore water first, which lays clay, opal,
//!     calcite and Al hydroxide (and analcime where it is saturated) in the
//!     unit up to its pore space (`quench::pore_equilibrium`,
//!     `Settings::quench_porosity_pm`, `pore_water_rock_per_kyr`); only the
//!     rest goes to the sea.
//!  5. Rain: the top of the land flows is `weather_column_with(DEEP)` at the
//!     thermostat's T and pCO2; the rivers go to the sea.
//!  6. Sea: `deposit::precipitate_carbonate` on the shelf, a closed lagoon
//!     `brine::evaporate`s.
//!  7. Sea level falls: the shelf limestone is exposed, inverts to calcite, a
//!     `karst` fracture grows while the water table is above it, then the
//!     table falls, the cave is dry and `karst` lays speleothems.
//!  7a. Tubes: the lava on land is pahoehoe or aa (GRD viscosity, the flank's slope, the volcano's supply): pahoehoe makes lava tubes
//!     (`tube.rs`), left open when the supply stops, filled by the lava laid over them, unroofed by erosion, drowned by the island's sinking.
//!     A tube is a void: it holds no moles. `Island::tubes`, `Row::tube`.
//!  7b. Burial: the island column is heated by the plate and its own weight and
//!     the wet rock it carries past 100 C or 1 kbar (the dry, 250 C) is
//!     recrystallised (THE BURIAL below); the fluid it gives up goes to the sea
//!     and the air.
//!  8. Thermostat: the island's net CO2 with the air (eruption in, weathering
//!     out, carbonate burial) enters `climate::Thermostat`; its T and pCO2
//!     are the next step's rain.
//!
//! THE SINKING (flex.rs). The island's top is no longer the erupted pile: it
//! is `flex::subside`'s top, the pile less the plate's flexure under the
//! load and the sea floor's thermal subsidence. The start: the sea floor of
//! the plate's age (`flex::seafloor_depth_m`, GDH1, Stein & Stein 1992) under
//! an older edifice whose top is `summit_depth_m` down; each step's load is
//! its erupted volume at the density of its own layers (`flex::
//! layer_density_kg_m3` of the lava as land rock and as sea-floor glass,
//! weighted by the share that lay under the sea). The sea the island sees is
//! the eustatic history (`sea_level_at`) plus the island's own sinking: the
//! relative sea level. The share of the lava under the sea, the emergence and
//! the rain all read the sunk top.
//!
//! THE REEF (flex.rs `reef`). The shelf's carbonate is a reef: its top, its
//! growth and its stage (none, fringing, barrier, atoll, or drowned) are
//! `flex::reef`'s on the coast's sinking (rim flexure + thermal + swell); the
//! carbonate itself is laid in whole moles from the sea by deposit.rs's
//! kinetics, up to what the reef's geometry allows (it cannot be laid above
//! the reef's top, nor while the reef is drowned or exposed), the sea relaxing
//! to the open ocean between sub-steps so the regional sea can supply a reef
//! that keeps up with a sinking island (the exchange goes to `world`, as
//! `mix_sea`'s). The lagoon behind a barrier or an atoll evaporates when it
//! is closed (a window of the run, or the reef's crest standing above a low
//! sea).
//!
//! THE ORE (ore.rs `ore_from_vents`). While the volcano is submarine, and for
//! `ore_after_years` after it emerges, the share of each submarine flow's vent
//! water that goes through a chimney (`vent_ore_share`, 1 - the source's plume
//! loss) lays a sulphide mound on the flank: anhydrite, pyrrhotite,
//! chalcopyrite and sphalerite. The mound's Fe, S, Ca and O are in the main
//! book; Cu and Zn are in a trace ledger (`ore.rs` explains why) that is
//! exact every step: what the vent fluid took from the rock is in the mound or
//! the plume. The anhydrite dissolves when the vents die (it is stable only
//! hot), leaving the sulphides the grades are quoted on.
//!
//! THE BURIAL (heat.rs, thermo.rs). Each step the island column (every unit of
//! the island's own column, top first) is heated and loaded: `Island::burial`
//! solves the steady geotherm of its layers (each slab's conductivity at its own
//! temperature, `heat::conductivity`; a glass with no sourced conductivity
//! takes that of its norm; heat production from the layer's own K, Th and U,
//! `heat::layer_heat_w_per_m3`), from the surface (the thermostat's T; the sea
//! floor's where the top is under the sea) down to the plate: the column's foot
//! is the top of an oceanic half-space of the plate's age (the plate's age at
//! the start plus the run's elapsed time; `heat::oceanic_*`, Sandwell 2001), and
//! the flux up through the pile is the one that matches the half-space's own
//! (`plate_geotherm`), so the pile insulates the plate a little (the older
//! edifice under the pile and the intrusive cumulate are not slabs of it: the
//! pile is the island's own extrusive units). The pressure
//! is the sea above the top and the layers' own bulk densities above each
//! layer's mid-depth. A WET unit (`meta_wet_h2o_wt`: palagonitised glass,
//! hyaloclastite) whose mid-depth reaches `meta_min_t_c` or `meta_min_p_kbar`
//! is recrystallised by `thermo::metamorphose_without` at its (P, T); a DRY
//! crystalline one (a lava flow, a regolith with no water) only from
//! `meta_dry_min_t_c`, at any pressure. Wollastonite is held out of the
//! assemblage below `meta_wo_min_t_c` and jadeite below `meta_jd_min_p_kbar`
//! (the dataset has no low-T Ca-Si hydrate or smectite to hold the Ca and Na).
//! A unit is recrystallised again only when its (P, T) bucket
//! (`meta_bucket_kbar`, `meta_bucket_k`) has risen: the free H2O the new
//! assemblage cannot hold goes to the sea, the free CO2 to the sea (submarine)
//! or the air (emerged), whole moles, so the book stays exact. The strata name
//! it by its new assemblage.
//!
//! THE BOOK. One exact element book, in `i128`, over: the plume's mantle
//! store, the deep rock store (the melt's residue), the cumulate, every
//! layer of the three columns, the regional sea (an element vector, as every
//! module holds it) and `world`, the net element moles the island has traded
//! with the world's air (CO2, O2) through the thermostat. `Island::step`
//! sums them after every step and asserts `Book::same` against the start.
//!
//! The air. The thermostat is the world's air and ocean carbon (`climate.rs`:
//! four stocks of carbon, the air's CO2 pressure from them, the temperature
//! from Caldeira & Kasting); it is far larger than the island, so the
//! island's air is not a closed regional box but an open exchange: whatever
//! the island's air gains or loses is a transfer with `world`, mirrored into
//! the thermostat's carbon stocks in whole moles (`chains` identical island
//! chains at once; the thermostat's own book then moves by exactly
//! `chains x world[C]`, which `Row::th_book_ok` asserts). The regional sea
//! relaxes its CO2 to the thermostat's pCO2 by the same exchange, at fixed
//! alkalinity. The rest of the world keeps its own volcanism and weathering
//! (the thermostat's heat-scaled outgassing and Walker's weathering law): the
//! island is one part of the planet, not all of it. Nothing here makes the
//! island's weathering and outgassing balance by themselves (Hawaii emits
//! about 12 times what its own rock takes up: Tucker et al. 2019's 3.8e12 g
//! CO2/yr is 8.6e10 mol/yr, Dessert et al. 2003's 0.66e6 mol/km2/yr over the
//! Big Island's 10,433 km2 is 6.9e9; the rest of the world takes the
//! difference), so the planet's carbon cycle stays the thermostat's, and the
//! island's actual fluxes enter it as the exchange (`Ledger::totals` says
//! what they were).
//!
//! THE TWO FRAMES. The island is held in two frames that carry the same lava. (1) The COLUMN frame is the book: the layers stacked
//! on `island_km2` (a layer's thickness is its volume over that area), the rain and weathering window, the burial, the flexure's top
//! (`Row::top_m`, `Island::top_m`), the emergence tests (`top_m > sea level`): the column's top is a stack's thickness, a bookkeeping
//! number, not a summit. (2) The LANDFORM frame is the emerged volcano: the lava the column holds over the sea, `(top - sea level) x
//! island_km2`, piled as a Hawaiian shield by the measured profile (`Settings::shield_slope_deg`...; `shield_volume_m3` inverted by
//! `shield_of_volume`): `Row::shield` has its volume, summit height, shore radius and area. The two agree on whether land stands
//! (no lava over the sea, no shield), so no gate moves; the shield is what the tubes read (`tubes_step`: the vent's height, the
//! flank's slope, the flow path to the sea, the area the step's lava spreads over). The shield widens as it rises, so its flank stays
//! at the slope Hawaii's does where a fixed footprint steepens without a limit. Not in the landform frame (deliberately: they are
//! the book's, in moles of the column's rock): the weathering and rain (water on the column's area against the column's rock), the
//! share of the lava that goes under the sea (`coast_share`), the burial, the reef.
//!
//! Judgments are in `Settings`, each marked `// judgment:` with its value in
//! that one place.

use super::brine;
use super::climate::{Planet, Thermostat, P0_BAR};
use super::deposit::{self, Polymorph};
use super::heat;
use super::karst::{self, Air, Cave, Conduit, Drip, Drive, Kinetics, Water};
use super::layer::{Book, Glass, Layer, Origin};
use super::lava;
use super::magma;
use super::mantle;
use super::melt;
use super::name;
use super::norm;
use super::ore::{self, Precip};
use super::oxide::{Ox, Oxides};
use super::flex::{self, FlexSettings, ReefRow, ReefSettings, Site, Stage};
use super::phase::{atomic_weight, molar_volume, Phase};
use super::primary;
use super::quench::{self, Contact, Fluid, Rind};
use super::reaction::Aq;
use super::sea;
use super::thermo;
use super::ground;
use super::tube;
use super::weather::{self, ColumnModel};
use crate::world::cosmos::{Cosmos, Disc};
use crate::world::matter::{El, ELS, N_EL};
use libm::{floor, pow, round, sqrt};
use std::fmt::Write as _;

type R<T> = Result<T, String>;

/// A step erupting less than this share of the full rate is quiet: the plume
/// has gone and the volcano only sinks.
const QUIET_SHARE: f64 = 1.0e-6;

fn err<E: std::fmt::Display>(ctx: &'static str) -> impl Fn(E) -> String {
    move |e| format!("{ctx}: {e}")
}

fn el(e: El) -> usize {
    e as usize
}

// ---------------------------------------------------------------------------
// Settings
// ---------------------------------------------------------------------------

/// Everything the chain takes that no module owns: sourced where a source
/// gives it, else a `judgment:` with the value here and nowhere else.
#[derive(Clone, Debug)]
pub struct Settings {
    // --- the plume ---
    /// Ambient mantle T_P of the reference world, C: Korenaga 2006 anchor
    /// (1350 C at 36 TW), tp-vs-heat.md B.
    pub t_ambient_earth_c: f64,
    /// Korenaga 2006 Fig. 1, E = 300 kJ/mol: Q ~ T_i^6.52 (T_i in C).
    pub heat_exponent: f64,
    /// Plume excess over the ambient mantle, C: Herzberg et al. 2007 [39]
    /// ("typically about 200-300 C"), the low end = Hawaii 1550 - 1350.
    pub plume_excess_c: f64,
    /// Use this T_P (C) instead of the heat law (Herzberg & Asimow 2015's
    /// Mauna Kea T_P is 1526 C, the value the mantle tests use).
    pub t_p_override_c: Option<f64>,
    /// The Katz rise: cpx mode, deepest and shallowest pressure (GPa), step.
    // judgment: the values the mantle and primary tests use (Katz 2003's
    // lherzolite 0.15 cpx; the melting stops at the lithosphere lid, 3.3 GPa,
    // Herzberg & Asimow's Mauna Kea final melting 3.1-3.5 GPa).
    pub m_cpx: f64,
    pub p_deep_gpa: f64,
    pub p_top_gpa: f64,
    pub dp_gpa: f64,
    /// The plume source's CO2, ppm by mass: Tucker et al. 2019 Table 1, the
    /// Kilauea mantle (440 +/- 80; Loihi 480, Mauna Loa 380).
    pub source_co2_ppm: f64,
    /// The plume source's H2O, ppm by mass: Herzberg et al. 2007 [37] puts
    /// 0.35 wt% in a 19 wt% MgO primary magma, and Herzberg & Asimow's melt
    /// fraction for that magma is 0.163: 3500 x 0.163 = 570. (It enters the
    /// Katz rise as the bulk water.)
    pub source_h2o_ppm: f64,
    /// MgO of the lava the olivine fractionation stops at, wt%: the Mauna Kea
    /// lava of Herzberg & Asimow (8.05, the primary tests' benchmark).
    pub lava_mgo_wt: f64,
    /// Fe2+/Fe of the melt in the olivine's Fe-Mg exchange: PRIMELT3 (0.9).
    pub fe2_fraction: f64,
    // --- the island ---
    /// Magma volume (dense rock) erupted per year, km3.
    // judgment: Hawaii's magma supply, 0.2 km3/yr (Poland et al. 2014, quoted
    // by Tucker et al. 2019 p. 168), spread over the Big Island's 10,433 km2
    // and taken for the island's footprint; the erupting flow must also stay
    // inside a layer's i64 moles (about 100 km3).
    pub erupt_km3_per_yr: f64,
    /// Footprint of the island's COLUMN, km2: the unit area of the BOOK, the column frame (THE TWO FRAMES in the module doc): a
    /// layer's thickness is its volume over this, the rain and the weathering window, the burial and the thickness the lava piles at
    /// (`erupt_km3_per_yr` is a thickness rate on it) are stated on it. It is the bookkeeping frame, not the landform: the emerged
    /// volcano is the shield the column's lava over the sea makes (`shield_of_volume`), which widens as it rises.
    // judgment: a mid-size island.
    pub island_km2: f64,
    /// THE SHAPE LAW of the emerged shield (`shield_radius_m`, `shield_volume_m3`; a sourced input of the landform frame, not a result):
    /// the slope the lava builds a Hawaiian tholeiitic shield at, and where it steepens. The flank is gentle because fluid lava flows
    /// far, and it does not steepen as the volcano grows: the volcano widens.
    /// Mark & Moore 1987 (USGS PP 1350 ch. 3, p. 102, 105): "The average subaerial slope from the shoreline of Kilauea and Mauna Loa
    /// up to about 2,000-m elevation is about 4 deg" (4 deg at 200 m); "The steepest average slope is 8 deg and occurs at 3,300-m
    /// elevation" on Mauna Loa (p. 101: "most ... 3 deg to 6 deg"). `shield_slope_deg` 4 up to `shield_steep_from_m` (2000 m),
    /// `shield_steep_deg` 8 at `shield_steep_to_m` (3300 m), and held at that above (no read source gives the slope over 3,300 m;
    /// p. 101 says near the summit it is "rarely steeper than 11 deg").
    // judgment: the straight line between 2,000 and 3,300 m (their Fig. 3.4's curve is not read to a number), and the 8 deg held
    // above 3,300 m. What the law is checked against is its VOLUME for a height: Bargar & Jackson 1974's subaerial volumes of the
    // Hawaiian shields (printed by the tests).
    pub shield_slope_deg: f64,
    pub shield_steep_from_m: f64,
    pub shield_steep_to_m: f64,
    pub shield_steep_deg: f64,
    /// Depth of the seamount's top under the sea at the start, m.
    // judgment: an older edifice the plume builds on.
    pub summit_depth_m: f64,
    /// Share of the lava of the subaerial stage that runs into the sea (the
    /// coastal hyaloclastite delta).
    // judgment: a quarter.
    pub coast_share: f64,
    /// A submarine eruption shallower than this fragments (hyaloclastite),
    /// deeper it is effusive (pillows).
    // judgment: 200 m (Surtsey erupted in 130 m; pillows dominate the deep sea).
    pub fragment_depth_m: f64,
    /// Porosity (permille) and grain (log2 um) of a land lava.
    // judgment: vesicular flows 10 %; 1 mm crystals (the weathering tests'
    // 1.024 mm).
    pub lava_porosity_pm: u16,
    pub lava_grain_log2_um: i8,
    /// Seawater circulated through each submarine flow while hot, as a mass
    /// ratio to the rock, and its temperature, K.
    // judgment: water/rock 1; 623 K (Von Damm's end-members 273-355 C, past
    // deposit.rs's 150 C gate).
    pub vent_water_rock: f64,
    pub vent_t_k: f64,
    /// The pore space of a submarine unit, permille of its framework: what the
    /// glass's lost elements can precipitate into (`quench::pore_equilibrium`).
    /// The quench layer's own `porosity_pm` stays 0 (the unit's thickness is
    /// the glass's, as `quench` states), so the pore space is this setting, not
    /// the layer's: 0 turns the pores off and every lost element goes to the
    /// sea, as before.
    // judgment: 200 permille. Franzson et al. 2011 (palagonite.md D) measure
    // 7-35 % micro-porosity in FULLY altered hyaloclastite tuffs (pores already
    // part-filled), and random packing of clasts is 36 %; the vesicular flows
    // of this chain are 10 % (`lava_porosity_pm`). 200 sits between them. The
    // framework is the unit's glass and its non-pore phases as they stand.
    pub quench_porosity_pm: u16,
    /// Seawater passing through a submarine unit's pores, kg per kg of rock per
    /// kyr: the water the palagonitised glass's solutes meet in a step, over
    /// and above the unit's own pore water, which is exchanged with the sea at
    /// this flux (the dissolved remainder leaves with it).
    // judgment: 0.1 (a step of 10 kyr passes 1 kg of sea per kg of rock, the
    // chain's own hot-circulation ratio `vent_water_rock`). No source gives a
    // flux for a young pile; Fisher & Wheat's low-temperature flank flux of
    // 1e15-1e16 kg/yr (hydrothermal.md C, second-hand) through ~1.4e6 kg of
    // rock per m2 of 2e14 m2 of flank crust is 4-36 kg per kg per Myr averaged
    // over 500 m of basement (my arithmetic), and Prause et al. 2022's Fig. 1.1C
    // (after Fisher 1998) draws the physical ratios per Myr larger in the top of
    // the crust (the values are not in the text read): 100 per Myr is the top
    // of the flank figure.
    pub pore_water_rock_per_kyr: f64,
    /// The sea floor's temperature for palagonitisation, K. (The free Al3+
    /// activity the glass dissolution law needs is not a setting: it is the
    /// water's gibbsite saturation at the sea's pH and this temperature,
    /// `quench::Fluid::at_gibbsite_saturation`; nor are the solutes of its
    /// near-equilibrium factor, `quench::sea_glass_solutes`, which applies
    /// only inside the glass log K table's 0 to 300 C.)
    // judgment: 280 K (the deep sea).
    pub seafloor_k: f64,
    // --- the sea ---
    /// The regional sea the island's chemistry touches: its area, km2 (its
    /// depth is the realm's `Home::seas`, the world's water spread over it).
    // judgment: 10,000 km2 (its elements must fit an i64).
    pub sea_km2: f64,
    /// Salinity of the sea (practical). judgment: 35, as climate.rs.
    pub salinity: f64,
    /// The regional sea trades water with the open ocean on this time scale,
    /// years: what the island adds is carried off and the box relaxes to the
    /// reference seawater.
    // judgment: 1000 yr, the order of the ocean's overturning.
    pub sea_mix_years: f64,
    // --- the rain ---
    /// Runoff, m/yr: Dessert et al. 2003 Table 1, Hawaii (1612 mm/yr).
    pub runoff_m_per_yr: f64,
    /// THE AIR WITHOUT OXYGEN (`weather::ColumnModel::anoxic`, the realm's `Settings::anoxic`): the rain carries no O2 and the island's land
    /// weathers as under an air without it (its Fe++ to the sea, siderite and greenalite where the water is over them).
    // judgment: false (off: every number as it was).
    pub anoxic: bool,
    /// Whether the world has life. Its soil air then carries a biosphere's CO2 (`soil_excess_living_atm`); without it the soil air is the free
    /// air (physics before life; the realm's `soil_excess_atm` is 0 for the same reason, and `caves::Set::drip_p_soil_atm`: "none in a world
    /// before life"). Read through `soil_excess_atm()`.
    // judgment: false. Until 11-27 the chain gave every world a Hawaiian biosphere's soil CO2, 2.6e-3 atm, which nothing in a lifeless world makes.
    pub life: bool,
    /// The norm places the feldspathoids of a silica-deficient melt (nepheline, leucite) as the phases `Phase::Nepheline` and `Phase::Leucite`,
    /// not as glass (`norm::norm_moles_with`): a mineral is not glass, and the weathering dissolves each by its own law (`weather.rs`). The
    /// lava's flexure load density (`flex::layer_density_kg_m3`) and its land layers are made by the same rule. Off: the norm as it was.
    // judgment: off, until the lead has the numbers (R1 of the water-in-the-rock design: every pinned number moves with it on).
    pub feldspathoids: bool,
    /// ROCK IS NOT SOIL (R2, `weather::Front`): the lava over a tube is coherent rock to the water that seeps through it, so that water wets its
    /// joints (a 0.5 m column field, both walls: pahoehoe, `weather::Front::pahoehoe`, at the cave's temperature) and not the 4128 m2 per m3 of
    /// its every 1 mm grain at the laboratory's rate. Read by the cave a tube's roof makes (`tube::Tube::speleo_cave_with`). The rain's own
    /// window (`rain`: the top `weather_depth_m`) is the flow's rubble and its soil and stays the kinetic column. Off: the weathering as it was.
    // judgment: off (R2 is behind a switch until the lead has the numbers).
    pub rock_front: bool,
    /// THE AIR IN THE ROCK (R3, `weather::Gas`): the lava over a tube holds its own CO2 above the water table and the water that seeps through it is open to
    /// THAT, supplied from the surface by diffusion and the weather's pumping of the rock's fractures (the rock's air permeability is the ground water's for the
    /// lava's age: `Settings::roof_gas`), and consumed by the weathering; it is not closed to CO2 below `weather::SOIL_ZONE_M`. Read by the cave a tube's roof makes
    /// (`tube::Tube::speleo_cave_with_air`). Like `rock_front` it does not reach the rain's own window (`rain`). No life effect: the only CO2 is the air's.
    // judgment: off (R3 is behind a switch until the lead has the numbers).
    pub rock_air: bool,
    /// Soil air's CO2 above the free air's in a world with life, atm.
    // judgment: 2.6e-3, Perez-Fodich & Derry 2019's Hawaiian soil air (3000
    // ppmv, weathering-profiles.md) less a 400 ppmv air. The chain's
    // benchmarks are Hawaii's, and speleothems need a soil that is richer in
    // CO2 than the cave's air; it is the one place this model takes a
    // biosphere's CO2 as given (as a source of CO2 only), and only when `life`.
    pub soil_excess_living_atm: f64,
    /// Depth of rock the rain weathers, m, and the slice the column is cut
    /// into (Maher 2010: metres to tens of metres).
    // judgment: 3 m, 1 m slices.
    pub weather_depth_m: f64,
    pub slice_m: f64,
    /// The box step of the weathering model, years. judgment: 2500 (the
    /// slices flush in a fraction of a year, so any step above that is
    /// quasi-steady; the river changes by under 10% from 500 to 2500).
    pub weather_dt_years: f64,
    // --- the shelf and the lagoon ---
    /// The shelf the carbonate grows on, km2, its water depth at the start, m,
    /// and its seed surface per area of floor.
    // judgment: 60 km2 at 20 m; rugosity 1 (the seed surface is the floor's
    // own area: no framework).
    pub shelf_km2: f64,
    pub shelf_depth_m: f64,
    pub shelf_roughness: f64,
    /// Porosity of the shelf carbonate, permille. judgment: 400 (Enos 1991
    /// quotes 40-75 %).
    pub shelf_porosity_pm: u16,
    /// Lagoon area (km2), depth (m), refills per thousand years, the share of
    /// the water it evaporates, and when it is closed (share of the run).
    // judgment: all of it.
    pub lagoon_km2: f64,
    pub lagoon_depth_m: f64,
    pub lagoon_fills_per_ka: f64,
    pub lagoon_evaporated: f64,
    pub lagoon_from: f64,
    pub lagoon_to: f64,
    // --- the sea level ---
    /// Sea level falls by this many metres, linearly, between these shares of
    /// the run.
    // judgment: 120 m, the last glacial maximum's fall (a conventional value,
    // not read from a source file); the run's last 35%.
    pub sea_fall_m: f64,
    pub sea_fall_from: f64,
    pub sea_fall_to: f64,
    // --- the cave ---
    /// The fracture is the book's standard one (Dreybrodt et al. 2005 Table
    /// 3.1: a0 0.02 cm, L 1e5 cm, width 100 cm, head 5000 cm); its floor lies
    /// this far under the limestone's top, m, and the water table stands this
    /// far above the sea, m.
    // judgment: 8 m under the top, 5 m over the sea.
    pub cave_depth_m: f64,
    pub water_table_above_sea_m: f64,
    /// Longest step of the fracture, years. judgment: 100.
    pub cave_dt_years: f64,
    /// How saturated the drip water is on arrival (Palmer: 0.75-0.95; it
    /// dissolved its calcium open to the soil's CO2) and drip sites per metre
    /// of passage.
    // judgment: 0.85; one a 10 m.
    pub drip_saturation: f64,
    pub drip_sites_per_m: f64,
    // --- the world ---
    /// Identical island chains the thermostat feels at once. judgment: 1.
    pub chains: i64,
    /// Scale on the mantle store beyond what the run melts. judgment: 2 %.
    pub mantle_margin: f64,
    // --- the plate under the volcano (flex.rs) ---
    /// Age of the sea floor when the volcano starts to load it, Myr: Watts et
    /// al. 2025, "constant at ~90 Ma" along the Hawaiian Ridge (flexure.md F5,
    /// `flex::HAWAII_PLATE_AGE_MA`). With the GDH1 depth-age law (Stein & Stein
    /// 1992) it sets the starting sea-floor depth (5448 m) and, through the
    /// 450 C isotherm, Te (27 km).
    pub plate_age_myr: f64,
    /// Footprint of the volcano's load on the plate, km2. The island's 150 km2
    /// column is a piece of a volcano: the load is spread over this, at the
    /// column's own thickness rate, so the plate feels `erupt_km3_per_yr x
    /// load_km2 / island_km2`.
    // judgment: the island's own footprint (as `flex::IslandInput::
    // from_island`): the plate carries a 150 km2 load and the short run sinks
    // a few per cent of its pile. `Settings::long_run` takes the Big Island's
    // 10,433 km2 (the figure `erupt_km3_per_yr` is scaled from), whose load
    // flexes the plate as Moore 1987 measured.
    pub load_km2: f64,
    /// Subsidence of the hot-spot swell the island rides off, mm/yr, added to
    /// the plate's thermal subsidence: Huppert et al. 2020's Pacific plate
    /// average 0.37 (`flex::SWELL_MM_YR_PACIFIC`, hawaii-subsidence.md 3).
    // judgment: 0 for the short run (it is a million-year process); the long
    // run sets the sourced value.
    pub swell_mm_yr: f64,
    // --- the eruption's history ---
    /// The plume feeds the volcano at `erupt_km3_per_yr` for this long, then
    /// the rate wanes exponentially with this e-fold (years): the island is
    /// carried off the plume. Infinity: it never wanes (the short run).
    // judgment: no source file gives a shield-stage duration. The nearest:
    // Moore 1987 p. 97 (hawaii-subsidence.md 1f), "the bulk of subsidence
    // occurred in about 1 m.y.", and Moore & Clague 1992 via Rooney et al.
    // 2008 p. 35 (flexure.md), the deformation "takes place during the
    // extended shield-building phase": the shield and its load last of the
    // order of a million years for a volcano the size of the Big Island.
    // `Settings::long_run` builds a far smaller one (see there).
    pub shield_years: f64,
    pub wane_years: f64,
    // --- the reef (flex.rs) ---
    /// Whose coral the reef is: Grigg 1982's Table 14.4 sites (Rooney et al.
    /// 2008), reef-growth.md 1b. judgment: Hawaii, the chain's own.
    pub reef_site: Site,
    /// Whether the regional sea trades with the open ocean between the reef's
    /// 20 sub-steps of a step (see `Island::open_sea`).
    // judgment: off in the default short run (the sea is a closed box through
    // a step, and rivers' alkalinity stays in it, as the chain's page was
    // made); on in the long run, whose steps are tens of turnovers of the
    // regional sea (`sea_mix_years`): a reef that keeps up with a sinking
    // island draws more calcium than the box holds.
    pub reef_open_sea: bool,
    /// With the open sea: the time the open ocean takes to flush the water
    /// round the reef (years), and the length of a sub-step of the reef's
    /// carbonate (years; 0: the fixed twenty a step has when the sea is closed).
    // judgment: 200 and 250. The regional sea's 1000-yr relaxation
    // (`sea_mix_years`) caps what it can give a reef at the calcium and
    // alkalinity of the box per 1000 yr, about 5 mm/yr of reef; a reef is
    // washed by the ocean outside it far faster (this is only the carbonate
    // supply: the sea's chemistry for everything else still relaxes in
    // `sea_mix_years`). With these the supply (~15 mm/yr) is above Hawaii's
    // coral accretion (10.6 mm/yr), so the carbonate keeps up with the reef's
    // top (a test holds the two together).
    pub reef_flush_years: f64,
    pub reef_substep_years: f64,
    // --- the vent ore (ore.rs) ---
    /// Share of a submarine flow's vent water that passes a chimney wall and
    /// lays ore; 0 turns the ore off. USGS SIR 2010-5070-C p. 211 (vms.md):
    /// ">95 percent of the entrained metals are lost from the immediate site
    /// of venting" in a buoyant plume, `ore::PLUME_LOSS`: the share kept is
    /// one minus that.
    // judgment: 0 in the default short run (its all-submarine 30 kyr test
    // wants no ore, and the page of seed 22 shows the chain without it);
    // `Settings::long_run` turns it on at `1 - ore::PLUME_LOSS`.
    pub vent_ore_share: f64,
    /// The vents stay hot this long after the volcano reaches the sea
    /// surface, years.
    // judgment: 40 kyr; none of the source files gives how long a volcano's
    // hydrothermal cell outlives its emergence.
    pub ore_after_years: f64,
    /// Steps of the mixing line the vent fluid takes to cool in the sea (ore.rs
    /// `ratio_path` from 0.005 to 40 kg of sea per kg of fluid).
    // judgment: 6 (`ore::default_ratios` has 48). The copper, zinc and
    // pyrrhotite the line lays down are the same to 5 digits at 6, 8 and 48
    // steps (they come out of the hot end of the line); the anhydrite, which
    // dissolves again when the vents die, is 65 % of the 48-step figure at 6
    // and 90 % at 8. Each step of the line costs 0.4 s.
    pub ore_ratio_steps: usize,
    /// The mound's footprint on the flank, km2, and its porosity (permille):
    /// they only turn its volume into a thickness.
    // judgment: 0.05 km2, a mound about 250 m across (vms.md names the TAG
    // mound's tonnage, not its size); 20 % open.
    pub mound_km2: f64,
    pub mound_porosity_pm: u16,
    // --- the burial (heat.rs, thermo.rs) ---
    /// Whether the island column is heated and its buried rock recrystallised
    /// (`Island::metamorphose_buried`); off keeps the chain as it was.
    pub burial: bool,
    /// A unit is recrystallised once its mid-depth reaches this temperature,
    /// C, or this pressure, kbar.
    // judgment: 100 C and 1 kbar. metamorphic-facies.md (Wikipedia's "Zeolite
    // facies"): the lowest grade "is considered to start with temperatures of
    // approximately 50 - 150 C and some burial is required, usually 1 - 5 km";
    // palagonite.md (Prause et al. 2020): glass alters at 47-140 C in the
    // Surtsey cores. 100 C is the middle of the first range, below the 150 C
    // the task asked as the most it may be; the 1 kbar is the task's own.
    pub meta_min_t_c: f64,
    pub meta_min_p_kbar: f64,
    /// A recrystallised unit is recrystallised again only when its (P, T) has
    /// risen into a higher bucket of this width: kbar, K.
    // judgment: 0.25 kbar (a kilometre of pile is 0.27) and 25 K (a few
    // hundred metres of the pile's own gradient): a change below either does
    // not change a facies, and the LP is not run for it.
    pub meta_bucket_kbar: f64,
    pub meta_bucket_k: f64,
    /// Which units the low threshold above is for: those holding at least this
    /// much water (H as H2O, wt% of the unit: palagonitised glass, hyaloclastite,
    /// a regolith with pore water). A drier unit (a crystalline flow, a regolith
    /// with no water) is recrystallised only from `meta_dry_min_t_c`, and
    /// whatever the pressure.
    // judgment: 1 wt% water. palagonite.md (Stroncik & Schmincke 2002 via
    // Franzson et al. 2011): palagonitisation hydrates the glass by 10-40 wt%,
    // and the altered tuffs bind ~12 % water in smectite and zeolites; a
    // crystalline flow here holds 0.1 % (the glass's dissolved water).
    pub meta_wet_h2o_wt: f64,
    /// A dry crystalline unit is recrystallised from this temperature, C.
    // 250 C: the lowest temperature metamorphic-facies.md gives above the
    // zeolite facies (section 2: prehnite-pumpellyite, "a metamorphic grade
    // transitional between zeolite facies and greenschist facies representing a
    // temperature range of 250 to 350 C"; greenschist "typically 300-450 C").
    // Dry crystalline basalt does not recrystallise below it on these time
    // scales: judgment, flagged (no read source gives a kinetic bound).
    pub meta_dry_min_t_c: f64,
    /// Wollastonite is held out of the assemblage below this temperature, C,
    /// and jadeite below this pressure, kbar.
    // 350 C: metamorphic-facies.md section 3 (Stewart et al. 2019): "at 0.2 GPa
    // the reaction [calcite + quartz = wollastonite + CO2] occurs at ~350 C
    // when XCO2 = 0.001 and ~700 C when XCO2 = 1.0": the lowest the source
    // puts wollastonite, at 2 kbar and a fluid that is almost all water. 10
    // kbar: section 2 (Wikipedia, "Blueschist"): "jadeite + quartz -
    // diagnostic of pressures ~> 10 kbar"; section 3: albite = jadeite +
    // quartz at 16-18 kbar at 600-680 C (Mirwald 2005, and ds62's own
    // 15.85 kbar at 600 C). ds62 has no Ca-Si hydrate (tobermorite, xonotlite)
    // nor smectite, so wollastonite and jadeite stand in for what a low-T
    // glass holds its Ca and Na in; the minimisation puts them in a
    // silica-poor bulk at 1 kbar and 80 C.
    pub meta_wo_min_t_c: f64,
    pub meta_jd_min_p_kbar: f64,
    // --- the lava tubes (tube.rs) ---
    /// The tubes the subaerial lava makes (`tube::Set`; off: none). A tube is a void in a flow: it holds no moles.
    pub tubes: tube::Set,
    /// How fast the island's surface is eroded, m/Myr: what unroofs a tube. Ferrier et al. 2013 (erosion-climate.md; abstract only
    /// read): Kaua'i's million-year erosion rates 8 to 335 t/km2/yr, 0.003 to 0.13 mm/yr, 3 to 130 m/Myr at 2.6 g/cm3.
    // judgment: 30 m/Myr, in that range (the chain's own weathering strips no rock).
    pub erosion_m_myr: f64,
    /// THE GROUND WATER (`ground.rs`): the tubes are read against the shield's freshwater lens, not a table 5 m over the sea. Off: `tubes.table_m`.
    pub ground: ground::Set,
    /// MANTLE PLUMES v6: the volcano's supply from its plume, piece by piece (`plumes::Plumes::volcano_supply`, set by
    /// `realm_globe::RealmPlume::take_supply`): (from, to: years since the run's start; the rate as a share of
    /// `erupt_km3_per_yr`; the melt's T_P on Katz's scale, C; the top of its melting, GPa). The rate, the melt and so the
    /// lava's temperature and composition follow it step by step (each step takes the pieces' melt-weighted T_P and top, on
    /// a lattice of `SUPPLY_DT_K` and `SUPPLY_DP_GPA`). Empty (the default): the fixed rate, the shield and wane schedule
    /// and the one melt of `t_p_override_c` / `p_top_gpa`, as before.
    pub supply: Vec<(f64, f64, f64, f64, f64)>,
    /// MANTLE PLUMES v7 (2): the rejuvenated part of the supply, melted from the primary's RESIDUE (`plumes::Plumes::
    /// rejuvenation`): (from, to, rate share as `supply`'s; the residue's Katz T_P, C; the top it rises to, GPa; the top its
    /// primary melting stopped at, its depletion, GPa; its gain in F over that depletion). A step whose residue share passes
    /// its primary share erupts the residue's melt: the source melted to its primary top along the plume's rise, then the
    /// residue on to the new top by its gain (the residue's water what fractional melting left it, Katz's D_H2O: x0 (1 -
    /// F1)^(1/D)); the melt is the difference, taken from the deep store
    /// (the residue the island's primary melting left) and, past it, the mantle store (the residue of the arch's other
    /// columns). Empty (the default): none, as before.
    pub supply_res: Vec<(f64, f64, f64, f64, f64, f64, f64)>,
    /// MANTLE PLUMES v7 (3): THE LAVA'S MgO FOLLOWS ITS PATH (with a supply). Clague 1987 (abstract): "During the earliest and
    /// latest stages, no magma storage zone exists, and mantle xenoliths of lherzolite are carried to the surface in
    /// primitive alkalic lava. During the tholeiitic second stage, magma storage reservoirs develop and persist both at the
    /// base of the ocean crust and 3-7 km below the caldera"; Clague & Sherrod 2014 p. 97: "Shallow magma reservoirs (1-7-km
    /// depth) of the shield-stage volcanoes cannot be sustained as magma supply lessens, but smaller reservoirs at 20-30-km
    /// depth persist." So a supplied step takes one of three paths: (a) while the volcano's supply (its own, the island's
    /// rate over its share of the Big Island, `BIG_ISLAND_KM2`) is at least `reservoir_min_km3_yr`, the shallow reservoir:
    /// the lava erupts at `lava_mgo_wt` (Kilauea's buffered summit reservoir: whole rock "7.0-8.8" wt% MgO, Helz et al. 2014
    /// p. 243); (b) under it after a shallow reservoir has stood, the deep reservoir (post-shield): olivine out to the
    /// plagioclase-in `deep_mgo_wt` (the island fractionates olivine only, so the clinopyroxene fractionation of the
    /// post-shield hawaiites, Frey et al. 1990, is not made); (c) before any shallow reservoir (the pre-shield stage) and
    /// for the residue's melt (the rejuvenated stage), no storage: olivine out only to `primitive_mgo_wt`, or none if the
    /// primary has less. The eruption's temperature is then Helz & Thornber 1987's glass geothermometer, T = 20.1 MgO +
    /// 1014 C (Gerlach 1993 p. 806; Fabbrizio & Spillar 2020: "calibrated over a temperature range of 1060 C to 1260 C"),
    /// which gives Clague et al. 1991's picritic glasses (15.0 wt%, "~1,316 C") their temperature. Off: every melt to
    /// `lava_mgo_wt` at the Beattie/Herzberg liquidus, as before.
    pub mgo_by_path: bool,
    /// The least supply (km3/yr) that holds a shallow reservoir. judgment: a tenth of Kilauea's (Poland et al. 2014 p. 179:
    /// "averages about 0.1 km3/yr"): Clague & Sherrod 2014 p. 97 "The rate of extrusion diminishes by a factor of 10 late in
    /// the shield stage", when the shallow reservoirs freeze; Kilauea's 1918-24 "about 0.024 km3/yr" (Wright & Klein 2014)
    /// still held its summit lake, so the bound is under that.
    pub reservoir_min_km3_yr: f64,
    /// The deep reservoir's lava MgO, wt%: the plagioclase-in of Helz et al. 2003 p. 112 ("7.00 to 7.12 weight percent MgO"),
    /// `tube::Set::plag_in_mgo_wt`'s 7.06.
    pub deep_mgo_wt: f64,
    /// The unstored lava's MgO, wt%: Garcia et al. 2010 p. 1517 "the composition of most Koloa lavas with MgO of 13-15 wt % is
    /// probably indicative of their near primary magma composition". judgment: 14, the middle.
    pub primitive_mgo_wt: f64,
}

/// MANTLE PLUMES v7: the part a mantle store past an i64 of moles is counted in, g (judgment: 1e20 g, its oxygen ~3e18 mol).
pub const STORE_PART_G: f64 = 1.0e20;

/// MANTLE PLUMES v7 (3): the Big Island's area, km2, the share `erupt_km3_per_yr` is spread over (its doc).
pub const BIG_ISLAND_KM2: f64 = 10_433.0;

/// MANTLE PLUMES v6: the lattice a supplied step's melt is taken on (judgment: the plumes' own melting lattice, 5 K and
/// 0.05 GPa, `plumes::F_DT`, `F_DP`).
pub const SUPPLY_DT_K: f64 = 5.0;
pub const SUPPLY_DP_GPA: f64 = 0.05;

impl Default for Settings {
    fn default() -> Settings {
        Settings {
            t_ambient_earth_c: 1350.0,
            heat_exponent: 6.52,
            plume_excess_c: 200.0,
            t_p_override_c: None,
            m_cpx: 0.15,
            p_deep_gpa: 8.0,
            p_top_gpa: 3.3,
            dp_gpa: 0.002,
            source_co2_ppm: 440.0,
            source_h2o_ppm: 570.0,
            lava_mgo_wt: 8.05,
            fe2_fraction: 0.9,
            erupt_km3_per_yr: 0.2 * 150.0 / 10_433.0,
            island_km2: 150.0,
            shield_slope_deg: 4.0,
            shield_steep_from_m: 2000.0,
            shield_steep_to_m: 3300.0,
            shield_steep_deg: 8.0,
            summit_depth_m: 800.0,
            coast_share: 0.25,
            fragment_depth_m: 200.0,
            lava_porosity_pm: 100,
            lava_grain_log2_um: 10,
            vent_water_rock: 1.0,
            vent_t_k: 623.15,
            quench_porosity_pm: 200,
            pore_water_rock_per_kyr: 0.1,
            seafloor_k: 280.0,
            sea_km2: 10_000.0,
            salinity: 35.0,
            sea_mix_years: 1000.0,
            runoff_m_per_yr: 1.612,
            anoxic: false,
            life: false,
            feldspathoids: false,
            rock_front: false,
            rock_air: false,
            soil_excess_living_atm: 2.6e-3,
            weather_depth_m: 3.0,
            slice_m: 1.0,
            weather_dt_years: 2500.0,
            shelf_km2: 60.0,
            shelf_depth_m: 20.0,
            shelf_roughness: 1.0,
            shelf_porosity_pm: 400,
            lagoon_km2: 20.0,
            lagoon_depth_m: 5.0,
            lagoon_fills_per_ka: 10.0,
            lagoon_evaporated: 0.95,
            lagoon_from: 0.35,
            lagoon_to: 0.55,
            sea_fall_m: 120.0,
            sea_fall_from: 0.65,
            sea_fall_to: 1.0,
            cave_depth_m: 8.0,
            water_table_above_sea_m: 5.0,
            cave_dt_years: 100.0,
            drip_saturation: 0.85,
            drip_sites_per_m: 0.1,
            chains: 1,
            mantle_margin: 1.02,
            plate_age_myr: flex::HAWAII_PLATE_AGE_MA,
            load_km2: 150.0,
            swell_mm_yr: 0.0,
            shield_years: f64::INFINITY,
            wane_years: 0.0,
            reef_site: Site::Hawaii,
            reef_open_sea: false,
            reef_flush_years: 1000.0,
            reef_substep_years: 0.0,
            vent_ore_share: 0.0,
            ore_after_years: 40_000.0,
            ore_ratio_steps: 6,
            mound_km2: 0.05,
            mound_porosity_pm: 200,
            burial: true,
            meta_min_t_c: 100.0,
            meta_min_p_kbar: 1.0,
            meta_bucket_kbar: 0.25,
            meta_bucket_k: 25.0,
            meta_wet_h2o_wt: 1.0,
            meta_dry_min_t_c: 250.0,
            meta_wo_min_t_c: 350.0,
            meta_jd_min_p_kbar: 10.0,
            tubes: tube::Set::default(),
            supply: Vec::new(),
            supply_res: Vec::new(),
            mgo_by_path: false,
            reservoir_min_km3_yr: 0.01,
            deep_mgo_wt: 7.06,
            primitive_mgo_wt: 14.0,
            erosion_m_myr: 30.0,
            ground: ground::Set::default(),
        }
    }
}

impl Settings {
    /// The air in the lava over a tube (R3): with `rock_air` on, `weather::Gas::lava` of a lava `age_yr` old under the ground water's own laws (`self.ground`:
    /// `basalt_log_k` for the age and the depth law), the air at `p_total_pa`, `table_depth_m` of it unsaturated (`None`: all the roof, a dry tube); `None` with the
    /// switch off.
    pub fn roof_gas(&self, age_yr: f64, p_total_pa: f64, table_depth_m: Option<f64>) -> Option<weather::Gas> {
        self.rock_air.then(|| weather::Gas::lava(&self.ground, age_yr, p_total_pa, table_depth_m))
    }

    /// The soil air's CO2 over the free air's, atm: the living soil's if the world has life, none before it.
    pub fn soil_excess_atm(&self) -> f64 {
        if self.life {
            self.soil_excess_living_atm
        } else {
            0.0
        }
    }

    /// The water table over the sea at the middle of a tube on a shield of shore radius `shield_r_m`, m: the lens of a round island of that radius,
    /// Dupuit-Ghyben-Herzberg radial (`h^2 = N (R^2 - r^2) / (2 K (1 + delta))`, the strip's `lens_head_m` with the disc's factor 2), at `r` = half the
    /// tube's length from the vent. K is that of the lava the tube is in (`ground::Set::basalt_log_k` at its age, the depth law at the tube's depth under the
    /// ground `z_over_sea_m`: the vent end's height over the sea), N the island's runoff less what its surface sheds (`ground::Set::runoff_share`).
    pub fn lens_head_at(&self, t: &tube::Tube, shield_r_m: f64, now_yr: f64, depth_m: f64, gravity: f64) -> f64 {
        let g = &self.ground;
        if !(shield_r_m > 0.0) {
            return 0.0;
        }
        let age = (now_yr - t.born_yr).max(1.0);
        let k0 = g.k_m_yr(g.basalt_log_k(age), gravity);
        let k_surface = k0 * g.depth.f(0.0);
        let n = self.runoff_m_per_yr * (1.0 - g.runoff_share(k_surface));
        let k = k0 * g.depth.f(depth_m.max(0.0));
        let delta = ground::delta_of(g.rho_w, RHO_SEA);
        let r = (0.5 * t.length_m).min(shield_r_m);
        // (a table cannot stand over the ground: the tube's roof is under it at most)
        ground::lens_head_m(r, shield_r_m, n, 2.0 * k, delta).min(depth_m.max(0.0) + t.height_m + t.roof_m)
    }
    /// The long history: a small volcano on the Hawaiian plate that builds
    /// its shield, is carried off the plume, sinks under its own weight and
    /// the plate's cooling and the swell, and grows its reef up into an atoll
    /// (see `LONG_SCHEDULE`, `run_long`).
    pub fn long_run() -> Settings {
        let mut s = Settings::default();
        // The load is the Big Island's footprint (10,433 km2, the area the
        // column's rate is scaled from), so the plate flexes as Moore 1987's
        // Hawaii does; the swell's sourced 0.37 mm/yr is on.
        s.load_km2 = 10_433.0;
        s.swell_mm_yr = flex::SWELL_MM_YR_PACIFIC;
        // The shield lasts 100 kyr at the full rate, then the rate wanes with
        // a 30 kyr e-fold. judgment, flagged: both numbers. The sources give
        // no shield duration (see `Settings::shield_years`), and a Big-Island-
        // sized volcano (a shield of a million years at 0.2 km3/yr) stands
        // 10.5 km above the sea when its load stops (flex.rs's own history of
        // it, a test here holds the number): with no erosion modelled (flex.rs: no sourced rate) and a
        // sinking after the load of 0.38 mm/yr (GDH1 thermal + the swell) it
        // would take 29 Myr to reach the sea, not 3 (about the age of Midway,
        // the chain's first atoll, ~28 Myr). This volcano stops while
        // its top is 0.74 km up, so the sourced sinking takes it under inside
        // the run; a taller one goes through the same sequence on a longer
        // clock.
        s.shield_years = 100_000.0;
        s.wane_years = 30_000.0;
        // The sea falls 120 m in the run's last 100 kyr (the glacial maximum's
        // fall, as the default's 120 m): the reef's crest stands above it and
        // closes the lagoon, which is what dries it (no window of the run).
        s.sea_fall_from = 1.0 - 100_000.0 / LONG_YEARS;
        s.sea_fall_to = 1.0;
        s.lagoon_from = 0.0;
        s.lagoon_to = 0.0;
        // The vent ore is on, at the share a chimney keeps.
        s.vent_ore_share = 1.0 - ore::PLUME_LOSS;
        // The reef's seed surface is 500 times the floor's: a framework's
        // calcifying surface. judgment, set so the sea's kinetics, at the open
        // ocean's saturation (Omega_aragonite 2.8, where the planar rate is
        // 0.027 m/kyr), lay a little more than Hawaii's coral accretion
        // (10.6 mm/yr); the reef's carbonate is then capped by its geometry.
        s.reef_open_sea = true;
        s.reef_flush_years = 200.0;
        s.reef_substep_years = 250.0;
        s.shelf_roughness = 500.0;
        s
    }

    /// Mean of the eruption's rate over `[t0, t0 + dt]`, as a share of
    /// `erupt_km3_per_yr`: 1 through the shield stage, then waning.
    pub fn erupt_factor(&self, t0: f64, dt: f64) -> f64 {
        if !(dt > 0.0) {
            return 0.0;
        }
        if !self.supply.is_empty() || !self.supply_res.is_empty() {
            // MANTLE PLUMES v6: the plume's supply over the step (v7: and its residue's)
            let b = t0 + dt;
            let w: f64 = self.supply.iter().map(|&(a0, a1, f, ..)| f * (a1.min(b) - a0.max(t0)).max(0.0)).sum();
            let wr: f64 = self.supply_res.iter().map(|&(a0, a1, f, ..)| f * (a1.min(b) - a0.max(t0)).max(0.0)).sum();
            return ((w + wr) / dt).max(0.0);
        }
        let (a, b) = (t0, t0 + dt);
        let shield = self.shield_years;
        if b <= shield {
            return 1.0;
        }
        let steady = (shield.min(b) - a).max(0.0);
        // The waning part: the integral of e^(-(t - shield)/tau) over [max(a,
        // shield), b], tau years (a zero e-fold is an abrupt stop).
        let tau = self.wane_years;
        let waning = if tau > 0.0 {
            let (u0, u1) = ((a.max(shield) - shield) / tau, (b - shield) / tau);
            tau * (libm::exp(-u0) - libm::exp(-u1))
        } else {
            0.0
        };
        ((steady + waning) / dt).clamp(0.0, 1.0)
    }
}

impl Settings {
    /// MANTLE PLUMES v6: the melt a supplied step takes: the melt-weighted T_P (C) and top (GPa) of the supply's pieces over
    /// `[t0, t0 + dt]`, on the lattice (`SUPPLY_DT_K`, `SUPPLY_DP_GPA`, as whole lattice numbers); None without a supply or
    /// with none in the step.
    pub fn supply_key(&self, t0: f64, dt: f64) -> Option<(i64, i64)> {
        if self.supply.is_empty() || !(dt > 0.0) {
            return None;
        }
        let b = t0 + dt;
        let (mut w, mut wt, mut wp) = (0.0, 0.0, 0.0);
        for &(a0, a1, f, t, p) in &self.supply {
            let c = f * (a1.min(b) - a0.max(t0)).max(0.0);
            w += c;
            wt += c * t;
            wp += c * p;
        }
        (w > 0.0).then(|| ((wt / w / SUPPLY_DT_K).round() as i64, (wp / w / SUPPLY_DP_GPA).round() as i64))
    }

    /// MANTLE PLUMES v6: the supply's key at its largest piece (the shield's melt), for the run's opening melt.
    pub fn supply_peak_key(&self) -> Option<(i64, i64)> {
        let (a0, a1, ..) = *self.supply.iter().max_by(|x, y| x.2.total_cmp(&y.2))?;
        self.supply_key(a0, a1 - a0)
    }

    /// MANTLE PLUMES v7: a supplied step's melt key (`MeltKey`) and whether a shallow reservoir stands after it: the primary
    /// pieces' (or, where the residue's share passes theirs, the residue's) melt-weighted T_P and tops on the lattice, and
    /// the path its lava takes (`mgo_by_path`; `had` whether a shallow reservoir stood before the step). With neither
    /// `supply_res` nor `mgo_by_path` it is `supply_key`'s, path 0.
    pub fn melt_key(&self, t0: f64, dt: f64, had: bool) -> Option<(MeltKey, bool)> {
        if (self.supply.is_empty() && self.supply_res.is_empty()) || !(dt > 0.0) {
            return None;
        }
        let b = t0 + dt;
        let (mut w, mut wt, mut wp) = (0.0, 0.0, 0.0);
        for &(a0, a1, f, t, p) in &self.supply {
            let c = f * (a1.min(b) - a0.max(t0)).max(0.0);
            w += c;
            wt += c * t;
            wp += c * p;
        }
        let (mut wr, mut rt, mut rp, mut rp1, mut rg) = (0.0, 0.0, 0.0, 0.0, 0.0);
        for &(a0, a1, f, t, p, p1, gain) in &self.supply_res {
            let c = f * (a1.min(b) - a0.max(t0)).max(0.0);
            wr += c;
            rt += c * t;
            rp += c * p;
            rp1 += c * p1;
            rg += c * gain;
        }
        if !(w > 0.0) && !(wr > 0.0) {
            return None;
        }
        let residue = wr > w;
        let (t, p, p1, gain) = if residue { (rt / wr, rp / wr, rp1 / wr, rg / wr) } else { (wt / w, wp / w, 0.0, 0.0) };
        let (path, now) = if !self.mgo_by_path {
            (PATH_FIXED, had)
        } else if residue {
            (PATH_UNSTORED, had)
        } else {
            let q = w / dt * self.erupt_km3_per_yr * BIG_ISLAND_KM2 / self.island_km2.max(1e-9);
            if q >= self.reservoir_min_km3_yr {
                (PATH_SHALLOW, true)
            } else if had {
                (PATH_DEEP, true)
            } else {
                (PATH_UNSTORED, false)
            }
        };
        let key = MeltKey {
            t: (t / SUPPLY_DT_K).round() as i64,
            p: (p / SUPPLY_DP_GPA).round() as i64,
            p1: if residue { ((p1 / SUPPLY_DP_GPA).round() as i64).max(1) } else { 0 },
            gain: if residue { ((gain / SUPPLY_DF).round() as i64).max(1) } else { 0 },
            path,
        };
        Some((key, now))
    }

    /// MANTLE PLUMES v7: the key of the supply's largest primary piece (the shield's melt), for the run's opening melt.
    pub fn melt_peak_key(&self) -> Option<MeltKey> {
        let (a0, a1, ..) = *self.supply.iter().max_by(|x, y| x.2.total_cmp(&y.2))?;
        self.melt_key(a0, a1 - a0, false).map(|k| k.0)
    }

    /// MANTLE PLUMES v7 (3): the lava's MgO (wt%) on a path (`PATH_*`) from a primary of `primary_mgo`.
    pub fn path_mgo(&self, path: u8, primary_mgo: f64) -> f64 {
        match path {
            PATH_SHALLOW => self.lava_mgo_wt,
            PATH_DEEP => self.deep_mgo_wt,
            PATH_UNSTORED => self.primitive_mgo_wt.min(primary_mgo),
            _ => self.lava_mgo_wt,
        }
    }
}

/// MANTLE PLUMES v7: a supplied melt's key: its Katz T_P and top on the lattice (`SUPPLY_DT_K`, `SUPPLY_DP_GPA`), the top
/// its primary melting stopped at for a residue's melt (0: a primary melt), and the path its lava takes (`PATH_*`).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct MeltKey {
    pub t: i64,
    pub p: i64,
    pub p1: i64,
    /// A residue's gain in F on the lattice of `SUPPLY_DF` (0: a primary melt).
    pub gain: i64,
    pub path: u8,
}
/// v7 (2): the lattice of a residue's gain in F (judgment: 1e-4, a tenth of the Hawaii bench's mean gain).
pub const SUPPLY_DF: f64 = 1.0e-4;
/// The paths (`Settings::mgo_by_path`): all to `lava_mgo_wt` (off), the shallow reservoir, the deep one, none.
pub const PATH_FIXED: u8 = 0;
pub const PATH_SHALLOW: u8 = 1;
pub const PATH_DEEP: u8 = 2;
pub const PATH_UNSTORED: u8 = 3;

/// MANTLE PLUMES v6: one melt of a supplied island: what `Island::new_scheduled` derives from a T_P and a top.
#[derive(Clone, Debug)]
struct PlumeMelt {
    t_p_c: f64,
    path: Vec<(f64, f64)>,
    pooled: primary::Pooled,
    frac: primary::Fractionated,
    lava_ox: Oxides,
    primary_name: &'static str,
    lava_name: &'static str,
    t_erupt_c: f64,
    src_g_per_year: f64,
    /// v7 (2): a residue's melt: the path of the primary melting it continues (to its primary top) and the residue's water
    /// (mass fraction of the source); `path` then runs on to the new top and `pooled` is the increment's.
    res: Option<(Vec<(f64, f64)>, f64)>,
}

/// MANTLE PLUMES v6: the melt of `ox` at a T_P (C) stopped at a top (GPa), the rest of the chain's settings as they are:
/// the same steps as `Island::new_scheduled`'s own (the rise, the pooled melt, the olivine, the eruption's temperature,
/// the source melted a year at the full rate). v7: of a key (`MeltKey`; `tp` overrides its T_P and top). A residue's melt
/// (p1 > 0): the source's primary path to p1 (F1), the residue's water x0 (1 - F1)^(1/D_H2O) (accumulated fractional
/// melting with Katz's D_H2O), its gain from p1 to p2 the supply's (`plumes::Plumes::rejuvenation`'s melt-weighted gain of
/// its rings), the path extended by it, the increment's pooled melt the difference of the two pooled melts.
fn plume_melt_keyed(ox: &Oxides, set: &Settings, key: MeltKey, tp: Option<(f64, f64)>) -> R<PlumeMelt> {
    let (t_p, p_top) = tp.unwrap_or((key.t as f64 * SUPPLY_DT_K, key.p as f64 * SUPPLY_DP_GPA));
    let x0 = set.source_h2o_ppm * 1e-6;
    let rise = melt::rise(t_p, x0, set.m_cpx, set.p_deep_gpa, if key.p1 > 0 { key.p1 as f64 * SUPPLY_DP_GPA } else { p_top }, set.dp_gpa);
    let mut path: Vec<(f64, f64)> = rise.path.iter().map(|s| (s.p, s.f)).collect();
    let mut pooled = primary::pooled_melt(ox, &path);
    let mut res = None;
    if key.p1 > 0 {
        let p1 = key.p1 as f64 * SUPPLY_DP_GPA;
        let f1 = path.last().map_or(0.0, |x| x.1);
        let x_res = x0 * (1.0 - f1).max(0.0).powf(1.0 / melt::katz::D_H2O);
        let gain = key.gain as f64 * SUPPLY_DF;
        if !(gain > 0.0) {
            return Err(format!("the residue at {t_p:.0} C melts nothing from {p1:.2} to {p_top:.2} GPa"));
        }
        let path1 = path.clone();
        // the arch lifts the residue by less than the lattice's step: its path ends one rise step over its primary top
        path.push((p_top.min(p1 - set.dp_gpa), f1 + gain));
        let full = primary::pooled_melt(ox, &path);
        let f = full.f - pooled.f;
        let mut inc = [0.0; primary::N_PRIMARY];
        for i in 0..primary::N_PRIMARY {
            inc[i] = ((full.melt[i] * full.f - pooled.melt[i] * pooled.f) / f).max(0.0);
        }
        pooled = primary::Pooled { f, melt: inc, residue: full.residue };
        res = Some((path1, x_res));
    }
    if !(pooled.f > 0.0) {
        return Err(format!("the plume at {t_p:.0} C melts nothing to {p_top:.2} GPa"));
    }
    let primary_mgo = pooled.melt_oxides().get(Ox::MgO);
    let target = if key.path == PATH_FIXED { set.lava_mgo_wt } else { set.path_mgo(key.path, primary_mgo) };
    let frac = primary::olivine_fractionate(&pooled.melt, set.fe2_fraction, primary::KD_OL, target, 1e-4);
    let lava_ox = primary::to_oxides(&frac.melt);
    let primary_name = ox_name(&pooled.melt_oxides());
    let lava_name = ox_name(&lava_ox);
    let mgo = lava_ox.anhydrous().get(Ox::MgO);
    // MANTLE PLUMES v8 (4): the fixed path's temperature is the tubes' vent thermometer (`tube::vent_t_c_of`: Helz & Thornber
    // unless `tube::Set::helz_thornber` is off), one thing with the paths' own
    let t_erupt_c = if key.path == PATH_FIXED { tube::vent_t_c_of(&set.tubes, mgo) } else { 20.1 * mgo + 1014.0 };
    let rho_melt = magma::melt_density(&lava_ox, t_erupt_c + 273.15, 1.0);
    let erupt_g = set.erupt_km3_per_yr * 1.0e9 * rho_melt * 1000.0;
    let src_g_per_year = erupt_g / (1.0 - frac.olivine) / pooled.f;
    Ok(PlumeMelt { t_p_c: t_p, path, pooled, frac, lava_ox, primary_name, lava_name, t_erupt_c, src_g_per_year, res })
}

/// The long history's schedule, years and step: fine steps while the volcano
/// builds and breaks the surface, coarse once it only sinks. judgment.
pub const LONG_SCHEDULE: [(f64, f64); 2] = [(400_000.0, 20_000.0), (2_600_000.0, 100_000.0)];
/// Its length, years (3 Myr).
pub const LONG_YEARS: f64 = 3.0e6;

// ---------------------------------------------------------------------------
// The burial: heat, pressure, recrystallisation
// ---------------------------------------------------------------------------

/// Sea water's density, kg/m3 (the sea's mass elsewhere in this file is made
/// with 1030).
const RHO_SEA: f64 = 1030.0;

/// Conductivity of a layer with no sourced mineral at all, W/m/K, after its
/// norm has failed too: Robertson 1988's solid basalt, `K_S` = 3.60 CU of the
/// mafic igneous row (conductivity.md: "basalt solid air 1.51").
const K_BASALT_W_M_K: f64 = 3.60 * heat::CU_W_M_K;

/// The layer as the minerals of its norm, for its conductivity only: a glass
/// has no sourced conductivity (`heat::conductivity` leaves it out of the
/// mix), so a layer of nothing else takes the conductivity of the crystalline
/// rock of the same composition. judgment: Robertson 1988 says only that "rock
/// glass" conductivities "increase slightly with temperature"; no value.
fn norm_twin(l: &Layer) -> Option<Layer> {
    let el = l.elements().ok()?;
    let mut t = norm::norm_layer(&Glass { el, fe3: 0 }, Origin::Erupted, 0);
    t.porosity_pm = l.porosity_pm;
    Some(t)
}

/// The column over an oceanic half-space: the geotherm of `slabs` (top
/// first) from `t_surface_k` down, whose foot is the top of a half-space of
/// the plate's age (Sandwell 2001 Eq. 23, 29: the plate's own flux is
/// `k (Tm - T) / sqrt(pi kappa t)` at the temperature `T` of its top). The
/// column's flux is the one at which the flux out of the plate equals the flux
/// into the foot, which is linear: with no flux at the top the foot is at
/// `t_foot0` and the pile's own heat `qp` leaves through the top, and each
/// unit of surface flux adds the slabs' resistance `r` to the foot's
/// temperature. `None` for a slab with no conductivity.
fn plate_geotherm(slabs: &[heat::Slab], t_surface_k: f64, plate_age_myr: f64) -> Option<heat::Geotherm> {
    let g0 = heat::solve_slabs(slabs, heat::Boundary::SurfaceFlux(0.0), t_surface_k)?;
    let (t_foot0, qp) = (g0.foot.1, -g0.foot.2);
    let r: f64 = slabs.iter().map(|s| s.thickness_m / s.k_w_m_k).sum();
    let t = plate_age_myr * flex::MYR_S;
    let g_plate = heat::OCEAN_K_W_M_K / sqrt(std::f64::consts::PI * heat::OCEAN_KAPPA_M2_S * t);
    let q0 = (qp + g_plate * (heat::OCEAN_T_MANTLE_K - t_foot0)) / (1.0 + g_plate * r);
    heat::solve_slabs(slabs, heat::Boundary::SurfaceFlux(q0), t_surface_k)
}

/// One island layer in the burial.
#[derive(Clone, Copy, Debug)]
pub struct Buried {
    /// Index into `Island::units`.
    pub unit: usize,
    /// Depth of the layer's middle and of its base under the pile's top, m.
    pub mid_m: f64,
    pub base_m: f64,
    /// Pressure (kbar) and temperature (K) at its middle.
    pub p_kbar: f64,
    pub t_k: f64,
}

/// The island column's thermal state at a time: every island layer, top
/// first, with the heat flowing through the column.
#[derive(Clone, Debug)]
pub struct Burial {
    pub layers: Vec<Buried>,
    pub surface_k: f64,
    pub plate_age_myr: f64,
    pub pile_m: f64,
    /// Heat flow, W/m2, out of the top and into the foot of the pile; and the
    /// temperature at the foot, K.
    pub q_surface_w_m2: f64,
    pub q_foot_w_m2: f64,
    pub t_foot_k: f64,
}

/// The water a layer holds, wt%: all its hydrogen as H2O over its mass (the
/// pore water, the hydrous minerals, the glass's dissolved and palagonite water).
fn water_wt(l: &Layer) -> f64 {
    let g = l.mass_g();
    match l.elements() {
        Ok(e) if g > 0.0 => 100.0 * (e[el(El::H)] as f64 / 2.0) * M_H2O / g,
        _ => 0.0,
    }
}

/// What a volcanic unit was, as the strata name it before burial changes it:
/// "hawaiite pillow lava", "hawaiite lava flow", "hawaiite regolith".
fn protolith(layer: &Layer, kind: Kind, parent: &str) -> String {
    let rock = if parent.is_empty() { ox_name(&layer.oxides().anhydrous()) } else { parent };
    match kind {
        Kind::Submarine => {
            let tex = quench::texture(layer).map_or("", |t| match t {
                quench::Texture::Pillow => "pillow lava",
                quench::Texture::Hyaloclastite => "hyaloclastite",
            });
            format!("{rock} {tex}").trim_end().to_string()
        }
        Kind::Land => format!("{rock} lava flow"),
        _ => format!("{rock} regolith"),
    }
}

/// The metamorphic facies an assemblage is, by its index minerals (the
/// assemblages metamorphic-facies.md section 2 quotes from Wikipedia's
/// "Metamorphic facies": zeolite: heulandite + analcite + quartz, laumontite +
/// albite + quartz; prehnite-pumpellyite: prehnite + pumpellyite + chlorite +
/// albite + quartz; greenschist: chlorite + albite + epidote +- actinolite;
/// amphibolite: hornblende + plagioclase; granulite: orthopyroxene +
/// clinopyroxene + plagioclase; blueschist: glaucophane + lawsonite; eclogite:
/// omphacite + garnet), and the index minerals found, largest first. A phase
/// counts when it is 1 % of the layer's volume. A facies is named only where
/// (`p_kbar`, `t_c`) is inside its window (`facies_window`): the minimisation
/// has no solid solutions, so a sodic amphibole or a jadeite can appear at
/// 1 kbar from a bulk whose Na has nowhere else to go, and calling that
/// blueschist or eclogite would contradict every source. The first facies
/// (highest grade first) that has its minerals and its window is the name; none
/// is "metabasite": recrystallised, no facies named. judgment: ds62 has no
/// hornblende or omphacite, so the amphibolite's is pargasite or tschermakite
/// and the eclogite's is jadeite with a garnet; actinolite is tremolite or
/// ferro-actinolite; and a rule needs only the minerals that cannot be
/// anything else (greenschist: chlorite with epidote or actinolite).
pub fn facies_of(layer: &Layer, p_kbar: f64, t_c: f64) -> (&'static str, Vec<Phase>) {
    use Phase::*;
    let vol = |p: Phase, n: i64| -> f64 {
        match molar_volume(p) {
            Some(v) => n as f64 * v,
            None => n as f64 * super::phase::molar_mass(p) / UNVOLUMED_G_CM3,
        }
    };
    let total: f64 = layer.phases.iter().map(|&(p, n)| vol(p, n)).sum::<f64>().max(1.0e-9);
    let found = |set: &[Phase]| -> Vec<Phase> {
        let mut v: Vec<(Phase, f64)> = layer.phases.iter().filter(|(p, _)| set.contains(p)).map(|&(p, n)| (p, vol(p, n) / total)).filter(|x| x.1 >= 0.01).collect();
        v.sort_by(|a, b| b.1.partial_cmp(&a.1).unwrap_or(std::cmp::Ordering::Equal));
        v.into_iter().map(|x| x.0).collect()
    };
    let chlorite = found(&[Clinochlore, Daphnite, Amesite, Sudoite]);
    let epidote = found(&[Epidote, Clinozoisite, Zoisite, FerricEpidote]);
    let actinolite = found(&[Tremolite, FerroActinolite]);
    let albite = found(&[Albite, AlbiteHigh]);
    let garnet = found(&[Pyrope, Almandine, Grossular, Andradite]);
    let jadeite = found(&[Jadeite]);
    let blue = found(&[Glaucophane, FerroGlaucophane, Riebeckite, Lawsonite]);
    let opx = found(&[Enstatite, Ferrosilite]);
    let cpx = found(&[Diopside, Hedenbergite]);
    let plag = found(&[Anorthite, Albite, AlbiteHigh]);
    let hornblende = found(&[Pargasite, Tschermakite]);
    let pp = found(&[Prehnite, FerricPrehnite, Pumpellyite, FePumpellyite]);
    let zeolite = found(&[Laumontite, Heulandite, Stilbite, Wairakite, Analcite]);
    let hydrous = !(chlorite.is_empty() && epidote.is_empty() && actinolite.is_empty() && hornblende.is_empty() && pp.is_empty() && zeolite.is_empty());
    let cat = |a: &[&Vec<Phase>]| -> Vec<Phase> { a.iter().flat_map(|v| v.iter().copied()).collect() };
    let mut candidates: Vec<(&'static str, Vec<Phase>)> = Vec::new();
    if !jadeite.is_empty() && !garnet.is_empty() {
        candidates.push(("eclogite", cat(&[&jadeite, &garnet])));
    }
    if !blue.is_empty() {
        candidates.push(("blueschist", blue.clone()));
    }
    if !opx.is_empty() && !cpx.is_empty() && !plag.is_empty() && !hydrous {
        candidates.push(("granulite", cat(&[&opx, &cpx, &plag])));
    }
    if !hornblende.is_empty() {
        candidates.push(("amphibolite", cat(&[&hornblende, &plag])));
    }
    if !chlorite.is_empty() && (!epidote.is_empty() || !actinolite.is_empty()) {
        candidates.push(("greenschist", cat(&[&chlorite, &albite, &epidote, &actinolite])));
    }
    if !pp.is_empty() {
        candidates.push(("prehnite-pumpellyite", cat(&[&pp, &chlorite, &albite])));
    }
    if !zeolite.is_empty() {
        candidates.push(("zeolite", cat(&[&zeolite, &chlorite, &albite])));
    }
    candidates.into_iter().find(|(f, _)| facies_window(f, p_kbar, t_c)).unwrap_or(("metabasite", Vec::new()))
}

/// Where a facies can be named: the published ranges (`facies_by_range`)
/// widened by 100 C and 2 kbar, since the sources call them approximate and
/// gradational (metamorphic-facies.md: "The boundaries between facies ... are
/// wide because they are gradational and approximate"). judgment: the margin.
fn facies_window(facies: &str, p_kbar: f64, t_c: f64) -> bool {
    match facies {
        "zeolite" => (50.0..=300.0).contains(&t_c) && p_kbar <= 6.0,
        "prehnite-pumpellyite" => (150.0..=450.0).contains(&t_c) && p_kbar <= 9.0,
        "greenschist" => (200.0..=550.0).contains(&t_c) && p_kbar <= 12.0,
        "amphibolite" => t_c >= 400.0 && p_kbar <= 14.0,
        "granulite" => t_c >= 600.0 && p_kbar <= 17.0,
        "blueschist" => (100.0..=600.0).contains(&t_c) && p_kbar >= 4.0,
        "eclogite" => t_c >= 300.0 && p_kbar >= 10.0,
        _ => true,
    }
}

/// The three phases that name an assemblage: its index minerals first, then
/// the most abundant by volume, joined with " + ".
fn assemblage_label(layer: &Layer, index: &[Phase]) -> String {
    let vol = |p: Phase, n: i64| -> f64 {
        match molar_volume(p) {
            Some(v) => n as f64 * v,
            None => n as f64 * super::phase::molar_mass(p) / UNVOLUMED_G_CM3,
        }
    };
    let mut by_vol: Vec<(Phase, f64)> = layer.phases.iter().map(|&(p, n)| (p, vol(p, n))).collect();
    by_vol.sort_by(|a, b| b.1.partial_cmp(&a.1).unwrap_or(std::cmp::Ordering::Equal));
    let mut names: Vec<Phase> = Vec::new();
    for &p in index.iter().chain(by_vol.iter().map(|x| &x.0)) {
        if names.len() < 3 && !names.contains(&p) {
            names.push(p);
        }
    }
    names.iter().map(|&p| super::phase::name(p)).collect::<Vec<_>>().join(" + ")
}

/// What the published ranges make a rock at (P kbar, T C): metamorphic-
/// facies.md section 2, Wikipedia's per-facies statements (approximate,
/// unreferenced there, and overlapping: the prehnite-pumpellyite's 250-350 C
/// and the greenschist's "typically 300-450 C"; this takes the first to 350 C
/// and the second to 500 C): zeolite starts at "approximately 50 - 150 C"
/// (taken from 50 C to the 250 C where the next begins), prehnite-pumpellyite
/// "250 to 350 C ... two to seven kilobars", greenschist "300-450 C and 2-10
/// kilobars", amphibolite "in excess of 500 C", granulite from "700 +- 50 C",
/// blueschist "200-500 C" above 6 kbar ("pressures of >0.6 GPa"), eclogite at
/// "or over 12kbar". For a comparison printed beside the assemblage's own
/// facies, not a rule the chain uses.
pub fn facies_by_range(p_kbar: f64, t_c: f64) -> &'static str {
    if t_c < 50.0 {
        "diagenesis"
    } else if p_kbar >= 12.0 {
        "eclogite"
    } else if p_kbar >= 6.0 && (200.0..=500.0).contains(&t_c) {
        "blueschist"
    } else if t_c >= 700.0 {
        "granulite"
    } else if t_c > 500.0 {
        "amphibolite"
    } else if t_c >= 350.0 {
        "greenschist"
    } else if t_c >= 250.0 {
        "prehnite-pumpellyite"
    } else {
        "zeolite"
    }
}

// ---------------------------------------------------------------------------
// Units: the layers of the three columns
// ---------------------------------------------------------------------------

/// What a unit of the strata is.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Kind {
    /// Olivine settled out of the melt, in the volcano's core (intrusive).
    Cumulate,
    /// Lava chilled in the sea: pillows or hyaloclastite.
    Submarine,
    /// Lava that cooled in the air.
    Land,
    /// A flow's weathered top.
    Regolith,
    /// The shelf's carbonate.
    Limestone,
    /// Calcite laid by drips in a dry cave.
    Speleothem,
    /// Salts laid where the lagoon dried.
    Evaporite,
    /// The sulphide mound of the vents.
    Ore,
}

impl Kind {
    pub fn label(self) -> &'static str {
        match self {
            Kind::Cumulate => "cumulate",
            Kind::Submarine => "submarine",
            Kind::Land => "land flow",
            Kind::Regolith => "regolith",
            Kind::Limestone => "shelf limestone",
            Kind::Speleothem => "speleothem",
            Kind::Evaporite => "evaporite",
            Kind::Ore => "massive sulphide",
        }
    }
}

/// Which of the three columns a unit stands in.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Column {
    Island,
    Shelf,
    Lagoon,
}

impl Column {
    pub fn label(self) -> &'static str {
        match self {
            Column::Island => "island",
            Column::Shelf => "shelf",
            Column::Lagoon => "lagoon",
        }
    }
}

/// One layer of a column, with how it was made.
#[derive(Clone, Debug)]
pub struct Unit {
    pub layer: Layer,
    /// The palagonite rind of a submarine unit (its moles are inside the
    /// layer's glass).
    pub rind: Rind,
    pub kind: Kind,
    pub column: Column,
    /// The step it began in.
    pub step: usize,
    /// The TAS name of the melt a volcanic unit came from.
    pub parent: &'static str,
    /// What burial made of it, once it was recrystallised.
    pub meta: Option<Meta>,
    /// The (P, T) bucket at which the minimisation found no assemblage of the
    /// candidates (a bulk the dataset cannot make), so it is not asked again
    /// there.
    pub no_assemblage: Option<(i64, i64)>,
    /// The pore space a submarine unit was laid with, m3 (`Settings::
    /// quench_porosity_pm` of its glass as chilled; 0 for any other unit): the
    /// room the secondary minerals the glass's lost elements make have to fill
    /// (`quench::pore_filled_m3` is what they already do). Fixed at the
    /// unit's making: the glass shrinks as it loses mass, the rock's pores do
    /// not (palagonitisation is nearly isovolumetric, Franzson et al. 2011).
    pub pore_m3: f64,
}

/// What burial made of a unit: where it was last cooked and what it was.
#[derive(Clone, Debug)]
pub struct Meta {
    /// Pressure (kbar), temperature (K) and mid-depth (m under the pile's
    /// top) at the last recrystallisation: the unit's peak, as it is only
    /// recrystallised again when it goes up a bucket.
    pub p_kbar: f64,
    pub t_k: f64,
    pub depth_m: f64,
    /// The (pressure, temperature) bucket of that peak.
    pub bucket: (i64, i64),
    /// The step of the last recrystallisation, and how many there were.
    pub step: usize,
    pub runs: u32,
    /// Whether it was wet (`Settings::meta_wet_h2o_wt`) when first cooked: its
    /// class for the threshold, kept as it loses its water.
    pub wet: bool,
    /// What the unit was called before ("hawaiite pillow lava"), and its
    /// index of alteration before (`weather::cia` reads phases, and a
    /// recrystallised assemblage has put the carbonate's calcium into
    /// silicates: the weathering it recorded is the protolith's).
    pub protolith: String,
    pub cia0: Option<f64>,
    /// Free H2O and CO2 it gave up, whole moles, summed over its runs.
    pub h2o_released_mol: i64,
    pub co2_released_mol: i64,
}

/// Density used for any glass and for a phase with no molar volume, g/cm3.
// judgment: 2.8 is `quench::GLASS_DENSITY_G_CM3`; 2.6 for a phase with no
// molar volume (opal, smectite, illite, organic).
const GLASS_G_CM3: f64 = quench::GLASS_DENSITY_G_CM3;
const UNVOLUMED_G_CM3: f64 = 2.6;

/// Bulk volume of a layer, m3: the phases by molar volume, glass and any
/// phase without a volume by mass over a density, over (1 - porosity).
pub fn bulk_volume_m3(l: &Layer) -> f64 {
    let mut cm3 = 0.0;
    for &(p, n) in &l.phases {
        cm3 += match molar_volume(p) {
            Some(v) => n as f64 * v,
            None => n as f64 * super::phase::molar_mass(p) / UNVOLUMED_G_CM3,
        };
    }
    if let Some(g) = &l.glass {
        cm3 += quench::glass_mass_g(g) / GLASS_G_CM3;
    }
    cm3 * 1.0e-6 / ((1000 - l.porosity_pm.min(999)) as f64 / 1000.0)
}

pub fn thickness_m(l: &Layer, area_m2: f64) -> f64 {
    bulk_volume_m3(l) / area_m2
}

/// Take `f` of a layer (each phase, the glass, the pore water and the
/// solutes, rounded down to whole moles) into a new layer of the same kind of
/// rock. Together the two layers hold exactly what the one did.
fn carve(l: &mut Layer, f: f64) -> Layer {
    let f = f.clamp(0.0, 1.0);
    let part = |n: i64| -> i64 { if f >= 1.0 { n } else { floor(n as f64 * f) as i64 } };
    let mut out = Layer::new(l.origin, l.age_ka).with_texture(l.porosity_pm, l.grain_log2_um);
    for (p, n) in l.phases.clone() {
        let k = part(n);
        l.take(p, k).expect("a part of what is there");
        out.add(p, k).expect("whole moles");
    }
    if let Some(g) = l.glass {
        let mut o = Glass::default();
        let mut rest = g;
        for i in 0..N_EL {
            o.el[i] = part(g.el[i]);
            rest.el[i] = g.el[i] - o.el[i];
        }
        o.fe3 = part(g.fe3).min(o.el[el(El::Fe)]);
        rest.fe3 = g.fe3 - o.fe3;
        // Each half must be legal: the ferric iron stays where the iron is.
        if rest.fe3 > rest.el[el(El::Fe)] {
            let back = rest.fe3 - rest.el[el(El::Fe)];
            rest.fe3 -= back;
            o.fe3 += back;
        }
        l.glass = if rest.is_empty() { None } else { Some(rest) };
        if !o.is_empty() {
            out.glass = Some(o);
        }
    }
    let w = part(l.pore_water);
    l.pore_water -= w;
    out.pore_water = w;
    for i in 0..N_EL {
        let s = part(l.solutes[i]);
        l.solutes[i] -= s;
        out.solutes[i] = s;
    }
    out
}

// ---------------------------------------------------------------------------
// The ledger
// ---------------------------------------------------------------------------

/// The sea at a step, per kg of seawater.
#[derive(Clone, Copy, Debug, Default)]
pub struct SeaRow {
    pub kg: f64,
    pub na_mmol: f64,
    pub mg_mmol: f64,
    pub ca_mmol: f64,
    pub k_mmol: f64,
    pub cl_mmol: f64,
    pub so4_mmol: f64,
    pub si_umol: f64,
    pub fe_umol: f64,
    pub dic_mmol: f64,
    pub ta_mmol: f64,
    pub ph: f64,
    pub omega_calcite: f64,
    pub omega_aragonite: f64,
    pub salinity: f64,
}

/// The rain on the land at a step.
#[derive(Clone, Copy, Debug, Default)]
pub struct River {
    pub years: f64,
    pub runoff_m_per_yr: f64,
    pub water_kg: f64,
    pub ph_mean: f64,
    /// Concentrations in the exported water, mg/L (1 kg per litre), alkalinity
    /// as mg/L CaCO3 (HCO3 equivalents).
    pub ca_mg_l: f64,
    pub mg_mg_l: f64,
    pub na_mg_l: f64,
    pub k_mg_l: f64,
    pub sio2_mg_l: f64,
    pub alk_mg_l_caco3: f64,
    /// HCO3 in umol/L, the cations' total dissolved solids (mg/L).
    pub hco3_umol_l: f64,
    pub tds_cat_mg_l: f64,
    /// Carbon dioxide the rock took from the air, mol (net), and per km2 per
    /// year.
    pub co2_used_mol: f64,
    pub co2_mol_km2_yr: f64,
    pub slices: usize,
    pub refused: bool,
}

/// The cave at a step.
#[derive(Clone, Copy, Debug, Default)]
pub struct CaveRow {
    /// The state the cave held LONGEST during the step ("flooded", "water
    /// table" or "dry"; the earlier of a tie), not the state of the step's
    /// last sub-step: a step is 10 kyr, the cave steps in 100 yr, and the
    /// last of them says little of the 100 before it (it once reported "dry"
    /// for a step that was flooded 9.4 kyr of its 10).
    pub hydro: &'static str,
    /// Years the cave held each state in the step: flooded, water table, dry
    /// (they add to the step). `hydro` is the largest.
    pub held_years: [f64; 3],
    /// The cave was flooded at some time in the step.
    pub flooded: bool,
    pub max_aperture_cm: f64,
    pub dissolved_mol: f64,
    pub dry_years: f64,
    pub stalagmite_cm: f64,
    pub deposited_mol: f64,
}

/// The emerged volcano as a LANDFORM (the second of the island's two frames: see THE TWO FRAMES in the module doc): a Hawaiian shield of
/// the volume of lava the column holds over the sea, its height and radius from the measured profile (`shield_radius_m`).
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct Shield {
    /// The lava over the sea, m3 (the column's: `(top - sea level) x island_km2`).
    pub volume_m3: f64,
    /// The summit's height over the sea, m, and the radius of the shore, m. Both 0 where no land stands.
    pub height_m: f64,
    pub radius_m: f64,
}

impl Shield {
    /// The emerged area, km2.
    pub fn area_km2(&self) -> f64 {
        std::f64::consts::PI * self.radius_m * self.radius_m * 1.0e-6
    }
    /// The flank's mean slope, summit to shore, degrees.
    pub fn slope_deg(&self) -> f64 {
        tube::slope_of(self.height_m, self.radius_m)
    }
}

/// The profile's numbers as the settings give them: the heights the slope changes at (`z1 <= z2`) and the slopes (radians), or `None`
/// where a slope is not positive.
fn shield_profile(set: &Settings) -> Option<(f64, f64, f64, f64)> {
    let (z1, z2) = (set.shield_steep_from_m.max(0.0), set.shield_steep_to_m.max(set.shield_steep_from_m.max(0.0)));
    let (s0, s1) = (set.shield_slope_deg.to_radians(), set.shield_steep_deg.to_radians());
    (s0 > 0.0 && s1 > 0.0).then_some((z1, z2, s0, s1))
}

/// The radius, m, of the emerged shield whose summit stands `drop_m` over the sea, from the profile of a Hawaiian tholeiitic shield
/// (`Settings::shield_slope_deg` and its steepening: Mark & Moore 1987, USGS PP 1350 ch. 3 p. 101-105): the flank is `slope(z)` at
/// the height `z` over the sea, so the ground that lies between the shore and the summit is `integral dz / tan(slope(z))`. The
/// slope is `shield_slope_deg` up to `shield_steep_from_m`, runs straight to `shield_steep_deg` at `shield_steep_to_m`, and is held
/// above. The shield WIDENS as it rises (a fixed footprint under a rising top steepens without a limit, to 14 deg at 1.7 km of 6.9 km
/// of radius, where Hawaii's flanks stay at 3-6 deg), and its flank is the mean slope `atan(drop / radius)`.
pub fn shield_radius_m(set: &Settings, drop_m: f64) -> f64 {
    let h = drop_m.max(0.0);
    let Some((z1, z2, s0, s1)) = shield_profile(set) else { return 0.0 };
    let mut r = h.min(z1) / libm::tan(s0);
    if h > z1 && z2 > z1 {
        let zb = h.min(z2);
        let sb = s0 + (s1 - s0) * (zb - z1) / (z2 - z1);
        r += if (s1 - s0).abs() < 1.0e-9 { (zb - z1) / libm::tan(s0) } else { (z2 - z1) / (s1 - s0) * libm::log(libm::sin(sb) / libm::sin(s0)) };
    }
    if h > z2 {
        r += (h - z2.max(z1)) / libm::tan(s1);
    }
    r
}

/// The volume, m3, of the shield whose summit stands `drop_m` over the sea: the solid of revolution of the profile,
/// `integral pi r(z)^2 dz` (the cone's closed form under `shield_steep_from_m`, Simpson's rule over the steepening, the closed form
/// of the straight flank above it).
pub fn shield_volume_m3(set: &Settings, drop_m: f64) -> f64 {
    let h = drop_m.max(0.0);
    let Some((z1, z2, s0, s1)) = shield_profile(set) else { return 0.0 };
    let pi = std::f64::consts::PI;
    let (t0, t1) = (libm::tan(s0), libm::tan(s1));
    let ha = h.min(z1);
    let mut v = pi * ha * ha * ha / (3.0 * t0 * t0);
    if h > z1 && z2 > z1 {
        let zb = h.min(z2);
        let n = 200;
        let dz = (zb - z1) / n as f64;
        let f = |z: f64| -> f64 {
            let r = shield_radius_m(set, z);
            r * r
        };
        let mut sum = f(z1) + f(zb);
        for i in 1..n {
            sum += f(z1 + i as f64 * dz) * if i % 2 == 1 { 4.0 } else { 2.0 };
        }
        v += pi * sum * dz / 3.0;
    }
    if h > z2 {
        let (u, r2) = (h - z2, shield_radius_m(set, z2));
        v += pi * (r2 * r2 * u + r2 * u * u / t1 + u * u * u / (3.0 * t1 * t1));
    }
    v
}

/// The shield that holds `volume_m3` of lava over the sea: its height from the inverse of `shield_volume_m3` (bisected: the volume
/// grows with the height), its radius from `shield_radius_m` at that height. No volume, no shield.
pub fn shield_of_volume(set: &Settings, volume_m3: f64) -> Shield {
    if !(volume_m3 > 0.0) || shield_profile(set).is_none() {
        return Shield::default();
    }
    let mut hi = 1.0;
    while shield_volume_m3(set, hi) < volume_m3 && hi < 1.0e5 {
        hi *= 2.0;
    }
    let mut lo = 0.0;
    for _ in 0..100 {
        let mid = 0.5 * (lo + hi);
        if shield_volume_m3(set, mid) < volume_m3 {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    let h = 0.5 * (lo + hi);
    Shield { volume_m3, height_m: h, radius_m: shield_radius_m(set, h) }
}

/// The lava tubes at a step (tube.rs): what the step's eruption made and what the island holds at the step's end. Counts are
/// expectations (a tube is a family of alike tubes made by many eruptions).
#[derive(Clone, Copy, Debug, Default)]
pub struct TubeRow {
    /// Whether an eruption on land was read this step.
    pub erupted: bool,
    /// The flow of the sustained eruption (the volcano's supply, or the least flow that feeds a tube), the flow over which its lava goes aa on the island's slope, the
    /// slope of the island's flank, degrees, and whether the lava is pahoehoe.
    pub q_m3_s: f64,
    pub q_crit_m3_s: f64,
    pub slope_deg: f64,
    pub pahoehoe: bool,
    /// The emerged shield's summit height over the sea (m) and its radius (m: `Row::shield`) the flank's slope and the flow path to
    /// the sea were read from; 0 where no land stands.
    pub drop_m: f64,
    pub radius_m: f64,
    /// Why no tube was made, if none was.
    pub no_tube: Option<&'static str>,
    /// What one tube is: length, cavity width and height (m), the lava's cooling along it (C/km), and which limit set the length.
    pub length_m: f64,
    pub width_m: f64,
    pub height_m: f64,
    pub cooling_c_km: f64,
    pub length_by: &'static str,
    /// Tubes the step's eruptions made (before the lava of the step covered any), and the tubes lost this step to the lava laid over
    /// them and to the roofs' erosion: what the island holds is the sum of the made less the sum of the lost.
    pub made: f64,
    pub filled: f64,
    pub unroofed: f64,
    /// Tubes the island holds at the step's end, by state, and the length of them all, km, dry, at the water table and flooded.
    pub count: f64,
    pub dry: f64,
    pub partly: f64,
    pub flooded: f64,
    pub length_km: f64,
    pub dry_km: f64,
    pub wt_km: f64,
    pub flooded_km: f64,
    /// The tubes a person can walk (`tube::Set::walkable_m`) and their length, km, of which dry.
    pub walkable: f64,
    pub walkable_km: f64,
    pub walkable_dry_km: f64,
    /// The void of all the tubes, m3.
    pub void_m3: f64,
}

/// The vent ore at a step.
#[derive(Clone, Copy, Debug, Default)]
pub struct OreRow {
    /// Whether the vents laid ore this step.
    pub active: bool,
    /// Vent water that went through a chimney this step, kg.
    pub fluid_kg: f64,
    /// Moles laid this step: anhydrite, pyrrhotite, sphalerite, chalcopyrite.
    pub laid_mol: [i64; ore::N_PRECIP],
    /// The mound so far: its mass (all of it, tonnes), the mass of its
    /// sulphides alone, and their Cu and Zn grades, wt% (the anhydrite taken
    /// out, as vms.md's grades are quoted).
    pub mound_t: f64,
    pub sulphide_t: f64,
    pub cu_wt: f64,
    pub zn_wt: f64,
    pub thickness_m: f64,
    /// Cu and Zn, whole moles, summed over the run (the trace ledger): what
    /// the vent fluid took from the rock, what left in the plume, what is in
    /// the mound. `cu_rock == cu_plume + cu_mound`, exactly, every step.
    pub cu_rock: i128,
    pub cu_plume: i128,
    pub cu_mound: i128,
    pub zn_rock: i128,
    pub zn_plume: i128,
    pub zn_mound: i128,
    pub ledger_ok: bool,
}

/// The island column's heat and burial at a step's end.
#[derive(Clone, Copy, Debug, Default)]
pub struct BurialRow {
    /// Whether the burial ran (`Settings::burial`) and had a column to heat.
    pub on: bool,
    /// Temperature at the pile's top, K (the sea floor's where it is under the
    /// sea), the plate's age under it, Myr, and the island units in the column.
    pub surface_k: f64,
    pub plate_age_myr: f64,
    pub layers: usize,
    /// The pile's thickness, m (the deepest layer's base).
    pub pile_m: f64,
    /// Heat flow out of the surface and into the foot of the pile, mW/m2, and
    /// the temperature at the foot, C.
    pub q_surface_mw_m2: f64,
    pub q_foot_mw_m2: f64,
    pub t_foot_c: f64,
    /// The deepest layer's mid-depth (m under the pile's top), its pressure
    /// (kbar) and temperature (C): the most any layer was buried this step.
    pub max_depth_m: f64,
    pub max_p_kbar: f64,
    pub max_t_c: f64,
    /// Layers over the recrystallisation threshold of their class now (wet:
    /// `meta_min_t_c` or `meta_min_p_kbar`; dry: `meta_dry_min_t_c`), units that have
    /// been recrystallised (so far), and the `thermo::metamorphose` runs made
    /// this step.
    pub hot_layers: usize,
    pub metamorphosed: usize,
    pub runs: usize,
    /// Hot layers whose bulk has no assemblage among the candidates (left as
    /// they were), this step.
    pub no_assemblage: usize,
    /// What this step's runs gave up: free H2O to the sea, free CO2 to the sea
    /// or the air, mol.
    pub h2o_to_sea_mol: i128,
    pub co2_released_mol: i128,
}

/// One step of the chain.
#[derive(Clone, Debug, Default)]
pub struct Row {
    pub step: usize,
    pub t_years: f64,
    /// The step's length, years.
    pub dt_years: f64,
    /// Share of the plume's full rate this step erupted.
    pub erupt_share: f64,
    /// MANTLE PLUMES v6, with a supply: the T_P (C, Katz's scale) and the melt fraction of the step's melt (0 without).
    pub t_p_c: f64,
    pub f_melt: f64,
    // climate
    pub p_co2_ppm: f64,
    pub t_k: f64,
    // geometry
    /// The eustatic sea level at the step's end (m from the start's), the
    /// island's top (m above the same datum, after the sinking) and whether it
    /// stands above the sea.
    pub sea_level_m: f64,
    /// The sea level averaged over the step (the middle of its fall): what the
    /// step's chemistry, rain and load saw.
    pub sea_level_mean_m: f64,
    pub top_m: f64,
    pub emerged: bool,
    /// The emerged volcano as a landform: the shield of the lava the column holds over the sea (`shield_of_volume`). `top_m` is the
    /// column's top (the book's frame), not the summit of this.
    pub shield: Shield,
    // the sinking (flex.rs)
    /// Sinking of the coast since the start (rim flexure + thermal + swell),
    /// m: the reef's foundation. The relative sea level the coast feels is the
    /// eustatic sea level plus this.
    pub subsidence_m: f64,
    pub relative_sea_level_m: f64,
    /// Flexure under the island's centre, m, and the sinking rate there this
    /// step (flexure + thermal + swell), mm/yr; the same at the coast.
    pub sag_centre_m: f64,
    pub centre_rate_mm_yr: f64,
    pub coast_rate_mm_yr: f64,
    /// The erupted pile's bulk thickness so far, m, and the depth of the old
    /// sea floor under the centre, m.
    pub built_m: f64,
    pub base_depth_m: f64,
    /// Share of the load under the sea, by flex.rs's geometry.
    pub load_sea_share: f64,
    /// The density of the lava of this step as laid, kg/m3.
    pub rho_kg_m3: f64,
    // the reef (flex.rs)
    pub reef_stage: Option<Stage>,
    /// Elevation of the reef's top, m (the reef module's), its depth under the
    /// sea, the lagoon's depth (the foundation's drop since the reef began), m.
    pub reef_top_m: f64,
    pub reef_depth_m: f64,
    pub reef_lagoon_m: f64,
    pub reef_growth_mm_yr: f64,
    /// The carbonate laid so far reaches this high, m (it lags the reef's top
    /// where the sea cannot supply what the reef's geometry asks).
    pub reef_carbonate_top_m: f64,
    // the vent ore (ore.rs)
    pub ore: OreRow,
    // the burial (heat.rs, thermo.rs)
    pub burial: BurialRow,
    // eruption
    pub erupted_km3: f64,
    pub lava: &'static str,
    pub t_erupt_c: f64,
    pub log10_eta_pa_s: f64,
    pub sea_share: f64,
    pub co2_erupted_mol: i128,
    pub co2_to_air_mol: i128,
    pub h2o_to_sea_mol: i128,
    pub cumulate_mol: i64,
    pub palagonite_gel_share: f64,
    // chemistry
    pub river: Option<River>,
    pub sea: SeaRow,
    pub shelf_laid_mol: i64,
    pub shelf_thick_m: f64,
    pub shelf_omega_start: f64,
    pub evaporites: Vec<(Phase, i64)>,
    pub cave: Option<CaveRow>,
    // the lava tubes (tube.rs)
    pub tube: TubeRow,
    // books
    pub book_total_mol: i128,
    pub book_ok: bool,
    pub th_book_ok: bool,
    /// Moles in each reservoir: mantle, deep rock, layers (with the
    /// cumulate), sea, world's air (signed).
    pub reservoirs: [i128; 5],
    pub world_c_mol: i128,
}

/// A stratigraphic unit as the page reads it.
#[derive(Clone, Debug)]
pub struct UnitReport {
    pub column: &'static str,
    pub kind: &'static str,
    pub name: String,
    pub origin: &'static str,
    pub step: usize,
    pub age_ka: u32,
    pub thickness_m: f64,
    pub mass_t: f64,
    pub oxides: Vec<(&'static str, f64)>,
    pub phases: Vec<(&'static str, f64)>,
    pub cia: Option<f64>,
    pub palagonite_share: Option<f64>,
    /// An ore's Cu and Zn, wt% of its sulphides.
    pub grade: Option<(f64, f64)>,
    /// An island unit's burial at the end of the run: mid-depth (m under the
    /// pile's top), pressure (kbar), temperature (C).
    pub burial: Option<(f64, f64, f64)>,
    /// A recrystallised unit's peak and what it became.
    pub metamorphic: Option<MetaReport>,
    /// Every phase the unit holds (`phases` keeps the six most abundant).
    pub minerals: Vec<&'static str>,
    /// Water the unit holds, wt% (all its H as H2O).
    pub h2o_wt: f64,
}

/// A recrystallised unit, as the page reads it.
#[derive(Clone, Debug)]
pub struct MetaReport {
    pub p_kbar: f64,
    pub t_c: f64,
    pub depth_m: f64,
    /// The facies its assemblage is (`facies_of`), the index minerals first.
    pub facies: &'static str,
    pub protolith: String,
    pub wet: bool,
    pub runs: u32,
    pub step: usize,
    pub h2o_released_mol: i64,
    pub co2_released_mol: i64,
}

/// A benchmark: the model's number against a source's.
#[derive(Clone, Debug)]
pub struct Bench {
    pub label: String,
    pub model: f64,
    pub low: f64,
    pub high: f64,
    pub unit: &'static str,
    pub source: &'static str,
    /// Whether the model falls in [low, high].
    pub inside: bool,
}

/// What a run leaves.
#[derive(Clone, Debug)]
pub struct Ledger {
    pub seed: u32,
    pub years: f64,
    pub dt_years: f64,
    pub settings: Settings,
    pub t_p_c: f64,
    pub f_melt: f64,
    pub primary: &'static str,
    pub primary_oxides: Vec<(&'static str, f64)>,
    pub lava_oxides: Vec<(&'static str, f64)>,
    pub rows: Vec<Row>,
    /// Depth of the sea floor under the volcano when it began to load it, m
    /// (GDH1 at the plate's age), and the plate's elastic thickness, m.
    pub floor_depth0_m: f64,
    pub te_m: f64,
    pub book0: [i128; N_EL],
    pub book1: [i128; N_EL],
    pub units: Vec<UnitReport>,
    pub sea0: SeaRow,
    pub sea1: SeaRow,
    pub steady_p_ppm: f64,
    pub steady_t_k: f64,
    pub bench: Vec<Bench>,
    /// Whole-run sums: what went through the carbon cycle and the rock.
    pub totals: Vec<(&'static str, f64)>,
    /// The tubes the island holds at the end of the run, and what the run made, filled and unroofed (expectations).
    pub tubes: Vec<tube::Tube>,
    pub tubes_made: f64,
    pub tubes_filled: f64,
    pub tubes_unroofed: f64,
    /// The tubes the island held when it held the most of them, and that step (the families as that step ended).
    pub tubes_peak: Vec<tube::Tube>,
    pub tubes_peak_step: usize,
    /// Set when the run stopped early.
    pub error: Option<String>,
}

// ---------------------------------------------------------------------------
// The island
// ---------------------------------------------------------------------------

/// Joins the modules; see the module doc.
pub struct Island {
    pub seed: u32,
    pub set: Settings,
    years_total: f64,
    // the plume
    ox: Oxides,
    path: Vec<(f64, f64)>,
    pooled: primary::Pooled,
    frac: primary::Fractionated,
    pub t_p_c: f64,
    pub f_melt: f64,
    lava_ox: Oxides,
    pub primary_name: &'static str,
    pub lava_name: &'static str,
    t_erupt_c: f64,
    src_g_per_year: f64,
    /// MANTLE PLUMES v6: the supplied melts made so far (by their lattice key) and the one erupting now.
    melts: Vec<(MeltKey, PlumeMelt)>,
    melt_key: Option<MeltKey>,
    /// v7: the residue's melt erupting now (its primary path and water; None: a primary melt), and whether a shallow
    /// reservoir has stood (`Settings::mgo_by_path`).
    res_melt: Option<(Vec<(f64, f64)>, f64)>,
    pub had_reservoir: bool,
    gravity: f64,
    // reservoirs
    pub mantle: [i128; N_EL],
    pub deep: [i128; N_EL],
    pub cumulate: Layer,
    pub units: Vec<Unit>,
    pub sea: [i64; N_EL],
    sea_ref: [i64; N_EL],
    pub world: [i128; N_EL],
    pub th: Thermostat,
    // state
    pub t_years: f64,
    pub step_no: usize,
    pub top_m: f64,
    pub sea_level_m: f64,
    pub shelf: Layer,
    shelf_inverted: bool,
    pub speleothem: Layer,
    cave: Option<Cave>,
    stalagmite_m: f64,
    kin: Kinetics,
    book0: Book,
    th_c0: i128,
    emerged_at: Option<usize>,
    world_c_sent: i128,
    // the sinking and the reef (flex.rs)
    fs: FlexSettings,
    rs: ReefSettings,
    sub_steps: Vec<flex::Step>,
    sub_rows: Vec<flex::Sub>,
    /// The reef's base step, years: every step is a whole number of them.
    unit_dt: f64,
    reef_forcing: Vec<flex::Forcing>,
    reef_rows: Vec<ReefRow>,
    /// Thickness the reef's geometry has built, m: the shelf depth the first
    /// carbonate must fill, plus every growth of the reef module.
    reef_target_m: f64,
    /// The sea-floor depth under the volcano at the start, m.
    pub floor_depth0_m: f64,
    f_sea_prev: f64,
    // the vent ore
    pub mound: Layer,
    mound_cp: i64,
    mound_sph: i64,
    mound_step: Option<usize>,
    cu_rock: i128,
    zn_rock: i128,
    cu_plume: i128,
    zn_plume: i128,
    emerged_t: Option<f64>,
    cave_s0: f64,
    // the lava tubes (tube.rs)
    pub tubes: Vec<tube::Tube>,
    pub tubes_made: f64,
    pub tubes_filled: f64,
    pub tubes_unroofed: f64,
}

fn add_to(a: &mut [i64; N_EL], i: usize, n: i128) -> R<()> {
    let v = a[i] as i128 + n;
    if v < 0 {
        return Err(format!("{:?} would go below zero ({} + {})", ELS[i], a[i], n));
    }
    a[i] = i64::try_from(v).map_err(|_| format!("{:?} overflows an i64", ELS[i]))?;
    Ok(())
}

fn add_vec(a: &mut [i64; N_EL], b: &[i64; N_EL]) -> R<()> {
    for i in 0..N_EL {
        add_to(a, i, b[i] as i128)?;
    }
    Ok(())
}

fn sub_vec(a: &mut [i64; N_EL], b: &[i64; N_EL]) -> R<()> {
    for i in 0..N_EL {
        add_to(a, i, -(b[i] as i128))?;
    }
    Ok(())
}

fn oxide_table(ox: &Oxides) -> Vec<(&'static str, f64)> {
    let a = ox.anhydrous();
    let mut v = Vec::new();
    for o in super::oxide::OXES {
        let w = a.get(o);
        if w > 0.005 {
            v.push((o.name(), w));
        }
    }
    v
}

fn ox_name(ox: &Oxides) -> &'static str {
    name::tas(ox).name()
}

const M_H2O: f64 = 2.0 * super::oxide::aw::H + super::oxide::aw::O;
const M_CO2: f64 = super::oxide::aw::C + 2.0 * super::oxide::aw::O;

impl Island {
    /// Build the world of `seed`: the mantle, the plume's melt, the sea, the
    /// thermostat. `years` is the run's length (it sizes the mantle store).
    pub fn new(seed: u32, years: f64, set: &Settings) -> R<Island> {
        Island::new_scheduled(seed, &[years], set)
    }

    /// Build the world for a run of steps of these lengths (years): the
    /// mantle store is sized to what the eruption history will melt, and the
    /// reef's base step is the shortest.
    pub fn new_scheduled(seed: u32, dts: &[f64], set: &Settings) -> R<Island> {
        let years: f64 = dts.iter().sum();
        let unit_dt = dts.iter().cloned().fold(f64::INFINITY, f64::min);
        if !(years > 0.0 && unit_dt > 0.0 && unit_dt.is_finite()) {
            return Err("a run needs steps of a positive length".to_string());
        }
        for d in dts {
            let m = d / unit_dt;
            if (m - round(m)).abs() > 1.0e-6 {
                return Err(format!("step {d} yr is not a whole number of the base step {unit_dt} yr"));
            }
        }
        // What the eruption history will melt, in years of the full rate.
        let mut eff_years = 0.0;
        let mut t = 0.0;
        for d in dts {
            eff_years += set.erupt_factor(t, *d) * d;
            t += d;
        }
        let cosmos = Cosmos::of_with(seed, Disc::Sossi2022);
        let home = cosmos.home;
        let body = &cosmos.bodies[home.index];
        let ox = mantle::silicate_oxides(body);
        // 2. The plume's temperature from the world's heat.
        let heat = home.heat as f64 / 1000.0;
        let t_amb = set.t_ambient_earth_c * pow(heat, 1.0 / set.heat_exponent);
        let mut t_p = set.t_p_override_c.unwrap_or(t_amb + set.plume_excess_c);
        let rise = melt::rise(t_p, set.source_h2o_ppm * 1e-6, set.m_cpx, set.p_deep_gpa, set.p_top_gpa, set.dp_gpa);
        let mut path: Vec<(f64, f64)> = rise.path.iter().map(|s| (s.p, s.f)).collect();
        let mut pooled = primary::pooled_melt(&ox, &path);
        if !(pooled.f > 0.0) {
            return Err(format!("the plume at {t_p:.0} C melts nothing"));
        }
        let mut frac = primary::olivine_fractionate(&pooled.melt, set.fe2_fraction, primary::KD_OL, set.lava_mgo_wt, 1e-4);
        let mut lava_ox = primary::to_oxides(&frac.melt);
        let mut primary_name = ox_name(&pooled.melt_oxides());
        let mut lava_name = ox_name(&lava_ox);
        // The eruption's temperature: Helz & Thornber's glass thermometer as the tubes read it (MANTLE PLUMES v8 (4); with
        // `tube::Set::helz_thornber` off the anhydrous olivine liquidus of the lava, Beattie 1993 as simplified by Herzberg
        // et al. 2007 Fig. 5, as to the v7).
        let mgo = lava_ox.anhydrous().get(Ox::MgO);
        let mut t_erupt_c = tube::vent_t_c_of(&set.tubes, mgo);
        let rho_melt = magma::melt_density(&lava_ox, t_erupt_c + 273.15, 1.0);
        // Mass of the mantle melted a year: the erupted magma over what the
        // olivine left of the primary melt, over the melt fraction.
        let erupt_g = set.erupt_km3_per_yr * 1.0e9 * rho_melt * 1000.0;
        let mut src_g_per_year = erupt_g / (1.0 - frac.olivine) / pooled.f;
        // The mantle store: what the run will melt and a margin.
        let mut store_g = src_g_per_year * eff_years * set.mantle_margin;
        // MANTLE PLUMES v6: with a supply each step melts its own melt; the store is what they all melt, and the run opens
        // on the shield's melt
        let mut melts: Vec<(MeltKey, PlumeMelt)> = Vec::new();
        let mut melt_key = None;
        let mut res_melt = None;
        if !set.supply.is_empty() || !set.supply_res.is_empty() {
            let keyed = |key: MeltKey, melts: &mut Vec<(MeltKey, PlumeMelt)>| -> R<usize> {
                if let Some(i) = melts.iter().position(|m| m.0 == key) {
                    return Ok(i);
                }
                melts.push((key, plume_melt_keyed(&ox, set, key, None)?));
                Ok(melts.len() - 1)
            };
            let mut g = 0.0;
            let mut t = 0.0;
            let mut had = false;
            for d in dts {
                if let Some((key, now)) = set.melt_key(t, *d, had) {
                    let i = keyed(key, &mut melts)?;
                    // a residue's melt takes its source from the deep store and, past it, the mantle store: the store
                    // holds it as it holds a primary's
                    g += melts[i].1.src_g_per_year * set.erupt_factor(t, *d) * d;
                    had = now;
                }
                t += d;
            }
            store_g = g * set.mantle_margin;
            if let Some(key) = set.melt_peak_key() {
                let i = keyed(key, &mut melts)?;
                let m = melts[i].1.clone();
                t_p = m.t_p_c;
                path = m.path;
                pooled = m.pooled;
                frac = m.frac;
                lava_ox = m.lava_ox;
                primary_name = m.primary_name;
                lava_name = m.lava_name;
                t_erupt_c = m.t_erupt_c;
                src_g_per_year = m.src_g_per_year;
                res_melt = m.res;
                melt_key = Some(key);
            }
        }
        let mut mantle_v = [0i128; N_EL];
        // MANTLE PLUMES v7: a store past an i64 of moles (a long-lived plume volcano's: its oxygen passes 9.2e18 mol past
        // ~3e20 g) is counted in parts of `STORE_PART_G`; one part (every store before) is the store as it was
        let parts = (store_g / STORE_PART_G).ceil().max(1.0);
        let part_g = store_g / parts;
        for _ in 0..parts as usize {
            let st = primary::element_moles(&primary::source_vector(&ox), part_g);
            for i in 0..N_EL {
                mantle_v[i] += st[i] as i128;
            }
        }
        let n_co2 = round(store_g * set.source_co2_ppm * 1e-6 / M_CO2) as i128;
        let n_h2o = round(store_g * set.source_h2o_ppm * 1e-6 / M_H2O) as i128;
        mantle_v[el(El::C)] += n_co2;
        mantle_v[el(El::O)] += 2 * n_co2 + n_h2o;
        mantle_v[el(El::H)] += 2 * n_h2o;
        // The world's air and ocean carbon.
        let planet = Planet::of(&cosmos);
        let th = Thermostat::new(planet, P0_BAR);
        // The regional sea: the reference seawater at the thermostat's DIC.
        let n = sea::composition(set.salinity);
        let ta = n[sea::Sol::HCO3 as usize] + 2.0 * n[sea::Sol::CO3 as usize] + n[sea::Sol::BOH4 as usize] + n[sea::Sol::OH as usize];
        let sea_kg = set.sea_km2 * 1.0e6 * home.seas as f64 * 1030.0;
        let sea_v = deposit::seawater_vector(sea_kg, set.salinity, th.dic_mol_kg(), ta);
        let gravity = 9.80665 * home.gravity as f64 / 1000.0;
        // The plate under the volcano: GDH1's sea floor at the plate's age, an
        // older edifice at `summit_depth_m`, the load's footprint and the pile's
        // porosity (flex.rs `IslandInput::from_island`'s choices).
        let fs = FlexSettings {
            age_myr: set.plate_age_myr,
            area_m2: set.load_km2 * 1.0e6,
            porosity: set.lava_porosity_pm as f64 / 1000.0,
            top0_m: Some(-set.summit_depth_m),
            swell_mm_yr: set.swell_mm_yr,
            ..FlexSettings::default()
        };
        let floor_depth0_m = flex::seafloor_depth_m(fs.depth, fs.age_myr);
        let mut isl = Island {
            seed,
            set: set.clone(),
            years_total: years,
            ox,
            path,
            f_melt: pooled.f,
            pooled,
            frac,
            t_p_c: t_p,
            lava_ox,
            primary_name,
            lava_name,
            t_erupt_c,
            src_g_per_year,
            melts,
            melt_key,
            res_melt,
            had_reservoir: false,
            gravity,
            mantle: mantle_v,
            deep: [0; N_EL],
            cumulate: Layer::new(Origin::Intruded, 0),
            units: Vec::new(),
            sea: sea_v,
            sea_ref: sea_v,
            world: [0; N_EL],
            th,
            t_years: 0.0,
            step_no: 0,
            top_m: -set.summit_depth_m,
            sea_level_m: 0.0,
            shelf: Layer::new(Origin::Precipitated, 0).with_texture(set.shelf_porosity_pm, 8),
            shelf_inverted: false,
            speleothem: Layer::new(Origin::Precipitated, 0).with_texture(50, 8),
            cave: None,
            stalagmite_m: 0.0,
            kin: Kinetics::dreybrodt(),
            book0: Book::default(),
            th_c0: 0,
            emerged_at: None,
            world_c_sent: 0,
            fs,
            rs: ReefSettings::site(set.reef_site),
            sub_steps: Vec::new(),
            sub_rows: Vec::new(),
            unit_dt,
            reef_forcing: Vec::new(),
            reef_rows: Vec::new(),
            reef_target_m: set.shelf_depth_m,
            floor_depth0_m,
            f_sea_prev: 1.0,
            mound: Layer::new(Origin::Precipitated, 0).with_texture(set.mound_porosity_pm, 6),
            mound_cp: 0,
            mound_sph: 0,
            mound_step: None,
            cu_rock: 0,
            zn_rock: 0,
            cu_plume: 0,
            zn_plume: 0,
            emerged_t: None,
            cave_s0: 0.0,
            tubes: Vec::new(),
            tubes_made: 0.0,
            tubes_filled: 0.0,
            tubes_unroofed: 0.0,
        };
        isl.book0 = isl.book()?;
        isl.th_c0 = isl.th.book();
        Ok(isl)
    }

    /// The whole book: mantle store, deep rock, the cumulate, every unit, the
    /// shelf and the speleothems, the sea, and the world's account.
    pub fn book(&self) -> R<Book> {
        let mut b = Book::default();
        for i in 0..N_EL {
            b.el[i] = self.mantle[i] + self.deep[i] + self.sea[i] as i128 + self.world[i];
        }
        let mut layers: Vec<&Layer> = vec![&self.cumulate, &self.shelf, &self.speleothem, &self.mound];
        layers.extend(self.units.iter().map(|u| &u.layer));
        for l in layers {
            let w = l.elements_wide().map_err(err("layer"))?;
            for i in 0..N_EL {
                b.el[i] += w[i];
            }
        }
        // The mound's chalcopyrite and sphalerite are not phases: their Fe and
        // S are in the book here, their Cu and Zn in the trace ledger.
        let m = self.mound_book_el();
        for i in 0..N_EL {
            b.el[i] += m[i];
        }
        Ok(b)
    }

    /// The Fe and S of the mound's chalcopyrite and sphalerite, in `El` order.
    fn mound_book_el(&self) -> [i128; N_EL] {
        let mut v = [0i128; N_EL];
        for (p, n) in [(Precip::Chalcopyrite, self.mound_cp), (Precip::Sphalerite, self.mound_sph)] {
            for &(e, k) in p.book_formula() {
                v[e as usize] += n as i128 * k as i128;
            }
        }
        v
    }

    fn age_ka(&self) -> u32 {
        ((self.years_total - self.t_years).max(0.0) / 1000.0) as u32
    }

    fn area_m2(&self, c: Column) -> f64 {
        1.0e6
            * match c {
                Column::Island => self.set.island_km2,
                Column::Shelf => self.set.shelf_km2,
                Column::Lagoon => self.set.lagoon_km2,
            }
    }

    /// Sea level at time `t`, m.
    fn sea_level_at(&self, t: f64) -> f64 {
        let (a, b) = (self.set.sea_fall_from * self.years_total, self.set.sea_fall_to * self.years_total);
        if t <= a {
            0.0
        } else if t >= b {
            -self.set.sea_fall_m
        } else {
            -self.set.sea_fall_m * (t - a) / (b - a)
        }
    }

    /// The reef carbonate's top, m above the datum: the reef's own top (flex.rs
    /// `reef`) less what the sea has not yet supplied of the thickness the
    /// reef's geometry asks. Before the reef begins, the shelf floor.
    fn shelf_top_m(&self) -> f64 {
        match self.reef_rows.last() {
            Some(rr) if rr.stage != Stage::NoReef => {
                let lag = (self.reef_target_m - thickness_m(&self.shelf, self.area_m2(Column::Shelf))).max(0.0);
                rr.top_m - lag
            }
            _ => -self.set.shelf_depth_m,
        }
    }

    /// The sinking of the coast since the start, m (rim flexure + thermal +
    /// swell): the reef's foundation and the water table's rise on it.
    fn coast_subsidence_m(&self) -> f64 {
        self.sub_rows.last().map_or(0.0, |r| r.flex_rim_m + r.thermal_m)
    }

    /// The regional sea trades water with the open ocean for `dt` years of
    /// relaxation to the reference seawater (every element but carbon, which
    /// follows the air): what it gains or loses is the world's account. The
    /// reef's sub-steps use it so the sea can supply a reef that keeps up with
    /// a sinking island (relaxing in `tau` years); `mix_sea` does the same
    /// for a whole step's lumped changes.
    fn open_sea(&mut self, dt: f64, tau: f64) -> R<()> {
        let e = libm::exp(-dt / tau);
        for i in 0..N_EL {
            if i == el(El::C) {
                continue;
            }
            let (r, now) = (self.sea_ref[i] as f64, self.sea[i] as f64);
            let new = round(r + (now - r) * e).max(0.0) as i64;
            self.world[i] += self.sea[i] as i128 - new as i128;
            self.sea[i] = new;
        }
        self.relax_sea()
    }

    /// Give a working vector's remainder back: the carbon that balances its
    /// cations as bicarbonate, its water and everything dissolved go to the
    /// sea; the other carbon and the oxygen left (air: CO2, O2) go to the
    /// world's air.
    fn settle(&mut self, v: &[i64; N_EL]) -> R<()> {
        let g = |e: El| v[el(e)] as i128;
        let charge = g(El::Na) + g(El::K) + 2 * g(El::Mg) + 2 * g(El::Ca);
        let hco3 = g(El::C).min(charge).max(0);
        // H of the vector: water and the bicarbonate's.
        let w = ((g(El::H) - hco3) / 2).max(0).min((g(El::O) - 3 * hco3).max(0));
        let mut to_sea = *v;
        let sea_o = w + 3 * hco3;
        to_sea[el(El::C)] = hco3 as i64;
        to_sea[el(El::O)] = sea_o as i64;
        add_vec(&mut self.sea, &to_sea)?;
        self.world[el(El::C)] += g(El::C) - hco3;
        self.world[el(El::O)] += g(El::O) - sea_o;
        Ok(())
    }

    /// A working vector of `water` mol H2O from the sea, `co2` mol CO2 and
    /// `o2` mol O2 from the world's air.
    fn rain_vector(&mut self, water: i64, co2: i64, o2: i64) -> R<[i64; N_EL]> {
        let mut v = [0i64; N_EL];
        v[el(El::H)] = 2 * water;
        v[el(El::O)] = water + 2 * co2 + 2 * o2;
        v[el(El::C)] = co2;
        add_to(&mut self.sea, el(El::H), -2 * water as i128)?;
        add_to(&mut self.sea, el(El::O), -(water as i128))?;
        self.world[el(El::C)] -= co2 as i128;
        self.world[el(El::O)] -= 2 * co2 as i128 + 2 * o2 as i128;
        Ok(v)
    }

    /// Read the sea.
    pub fn sea_row(&self) -> SeaRow {
        let w = match deposit::read_sea(&self.sea) {
            Ok(w) => w,
            Err(_) => return SeaRow::default(),
        };
        let per = |e: El| self.sea[el(e)] as f64 / w.kg * 1000.0;
        let t = self.th.surface_k();
        let c = sea::speciate(w.dic, w.ta, t, w.s);
        let ca = deposit::omega_of(&w, Polymorph::Calcite, t).unwrap_or(f64::NAN);
        let ar = deposit::omega_of(&w, Polymorph::Aragonite, t).unwrap_or(f64::NAN);
        SeaRow {
            kg: w.kg,
            na_mmol: per(El::Na),
            mg_mmol: per(El::Mg),
            ca_mmol: per(El::Ca),
            k_mmol: per(El::K),
            cl_mmol: per(El::Cl),
            so4_mmol: per(El::S),
            si_umol: per(El::Si) * 1000.0,
            fe_umol: per(El::Fe) * 1000.0,
            dic_mmol: w.dic * 1000.0,
            ta_mmol: w.ta * 1000.0,
            ph: c.map_or(f64::NAN, |c| c.ph),
            omega_calcite: ca,
            omega_aragonite: ar,
            salinity: w.s,
        }
    }

    /// The regional sea trades water with the open ocean: of a step's lumped
    /// changes the box keeps the share a continuous inflow would leave after
    /// `sea_mix_years` of relaxation to the reference seawater, g = tau/dt (1 -
    /// e^(-dt/tau)); what it had at the start relaxes by e^(-dt/tau). The
    /// difference goes to the world's account, every element but carbon (carbon
    /// follows the air, `relax_sea`).
    fn mix_sea(&mut self, dt: f64, start: &[i64; N_EL]) {
        let tau = self.set.sea_mix_years;
        let e = libm::exp(-dt / tau);
        let g = tau / dt * (1.0 - e);
        for i in 0..N_EL {
            if i == el(El::C) {
                continue;
            }
            let (r, s0, now) = (self.sea_ref[i] as f64, start[i] as f64, self.sea[i] as f64);
            let new = round(r + (s0 - r) * e + (now - s0) * g).max(0.0) as i64;
            self.world[i] += self.sea[i] as i128 - new as i128;
            self.sea[i] = new;
        }
    }

    /// CO2 of the sea relaxed to the air's pressure at fixed alkalinity, by
    /// trading CO2 with the world's air.
    fn relax_sea(&mut self) -> R<()> {
        let w = deposit::read_sea(&self.sea).map_err(err("read the sea"))?;
        let t = self.th.surface_k();
        let p_target = self.th.p_co2_bar() / 1.01325;
        let pco2 = |dic: f64| sea::speciate(dic, w.ta, t, w.s).map_or(f64::MAX, |c| c.pco2);
        let (mut lo, mut hi) = (0.0f64, 0.02f64);
        for _ in 0..80 {
            let mid = 0.5 * (lo + hi);
            if pco2(mid) < p_target {
                lo = mid;
            } else {
                hi = mid;
            }
        }
        let dic = 0.5 * (lo + hi);
        let d = round((dic - w.dic) * w.kg) as i128;
        add_to(&mut self.sea, el(El::C), d)?;
        add_to(&mut self.sea, el(El::O), 2 * d)?;
        self.world[el(El::C)] -= d;
        self.world[el(El::O)] -= 2 * d;
        Ok(())
    }

    /// Hand what the island traded with the air since the last time to the
    /// thermostat, in whole moles of carbon.
    fn sync_thermostat(&mut self) {
        let sent = self.world[el(El::C)];
        let d = (sent - self.world_c_sent) * self.set.chains as i128;
        self.world_c_sent = sent;
        // Into the air's stock (a negative stock, for the moment a step takes
        // more than the air holds, is the surface carbon's deficit:
        // `set_light` shares the sum between air and ocean again).
        self.th.air_co2_mol += d;
        let s = self.th.solar;
        self.th.set_light(s);
    }

    /// One step of the chain: `dt` years.
    pub fn step(&mut self, dt: f64) -> R<Row> {
        let n = self.step_no;
        let mut row = Row { step: n, dt_years: dt, ..Default::default() };
        let t_start = self.t_years;
        self.sea_level_m = self.sea_level_at(t_start + 0.5 * dt);
        let sea_start = self.sea;
        // 1-4. The plume melts, the melt rises and erupts (or, past the shield
        // and the waning, the volcano is quiet and only sinks).
        let factor = self.set.erupt_factor(t_start, dt);
        row.erupt_share = factor;
        // MANTLE PLUMES v6: a supplied step erupts its own melt (v7: the residue's, on its path)
        if let Some((key, now)) = self.set.melt_key(t_start, dt, self.had_reservoir) {
            self.had_reservoir = now;
            if self.melt_key != Some(key) {
                let i = match self.melts.iter().position(|m| m.0 == key) {
                    Some(i) => i,
                    None => {
                        let m = plume_melt_keyed(&self.ox, &self.set, key, None)?;
                        self.melts.push((key, m));
                        self.melts.len() - 1
                    }
                };
                let m = self.melts[i].1.clone();
                self.t_p_c = m.t_p_c;
                self.f_melt = m.pooled.f;
                self.path = m.path;
                self.pooled = m.pooled;
                self.frac = m.frac;
                self.lava_ox = m.lava_ox;
                self.primary_name = m.primary_name;
                self.lava_name = m.lava_name;
                self.t_erupt_c = m.t_erupt_c;
                self.src_g_per_year = m.src_g_per_year;
                self.res_melt = m.res;
                self.melt_key = Some(key);
            }
            row.t_p_c = self.t_p_c;
            row.f_melt = self.f_melt;
        }
        if factor >= QUIET_SHARE {
            self.erupt(dt, factor, &mut row)?;
        } else {
            let _ = self.sink(dt, 0.0, 0.0, 0.0)?;
        }
        // 4a. The landform: the shield the lava over the sea makes. Then the lava on land makes tubes on it, and the lava laid over the
        // old ones fills them.
        row.shield = self.shield_now(dt);
        self.tubes_step(dt, &mut row);
        // 4b. The sea works on the submarine glass.
        self.palagonitise(dt, &mut row)?;
        // The vents die: the mound's anhydrite goes back to the sea.
        if self.set.vent_ore_share > 0.0 && !self.ore_active(t_start + dt) {
            self.dissolve_anhydrite()?;
        }
        // 5. Rain on the land.
        self.rain(dt, &mut row)?;
        // 6. The reef and the lagoon.
        self.shelf_step(dt, &mut row)?;
        self.lagoon_step(dt, &mut row)?;
        // 7. The limestone is exposed, a cave grows, then dries.
        self.karst_step(dt, &mut row)?;
        // The reef's thickness is the carbonate's as it stands after the cave
        // (aragonite inverted to calcite, and what the water took): the same
        // number the strata report.
        row.shelf_thick_m = thickness_m(&self.shelf, self.area_m2(Column::Shelf));
        // 7b. The island's rock is heated by the plate and its own weight and
        // cooked where that matters; the volatiles it gives up go to the sea
        // (and the air) before the sea trades with the open ocean.
        self.metamorphose_buried(t_start + dt, &mut row)?;
        // 8. The sea trades with the open ocean, the air with the world.
        self.mix_sea(dt, &sea_start);
        self.relax_sea()?;
        self.sync_thermostat();
        self.th.step(dt);
        self.relax_sea()?;
        self.sync_thermostat();
        self.t_years = t_start + dt;
        self.step_no += 1;
        // The books.
        let b = self.book()?;
        row.book_total_mol = b.el.iter().sum();
        row.book_ok = b.same(&self.book0).is_ok();
        row.th_book_ok = self.th.book() - self.th_c0 == self.set.chains as i128 * self.world[el(El::C)];
        let mut layers_mol = 0i128;
        let all: Vec<&Layer> = [&self.cumulate, &self.shelf, &self.speleothem, &self.mound].into_iter().chain(self.units.iter().map(|u| &u.layer)).collect();
        for l in all {
            layers_mol += l.elements_wide().map_err(err("layer"))?.iter().sum::<i128>();
        }
        layers_mol += self.mound_book_el().iter().sum::<i128>();
        row.reservoirs = [
            self.mantle.iter().sum(),
            self.deep.iter().sum(),
            layers_mol,
            self.sea.iter().map(|&x| x as i128).sum(),
            self.world.iter().sum(),
        ];
        row.world_c_mol = self.world[el(El::C)];
        row.t_years = self.t_years;
        row.p_co2_ppm = self.th.p_co2_bar() / P0_BAR * 320.0;
        row.t_k = self.th.surface_k();
        // The row is the state at the step's end (`t_years`): the eustatic sea
        // level at that time; the step's own mean (what its chemistry, rain and
        // load saw) is `sea_level_mean_m`.
        row.sea_level_mean_m = self.sea_level_m;
        row.sea_level_m = self.sea_level_at(self.t_years);
        row.top_m = self.top_m;
        row.emerged = self.top_m > row.sea_level_m;
        row.sea = self.sea_row();
        self.fill_sinking(dt, &mut row);
        let ore = self.mound_numbers();
        row.ore = OreRow { active: row.ore.active, fluid_kg: row.ore.fluid_kg, laid_mol: row.ore.laid_mol, ..ore };
        if !row.book_ok {
            let d = b.same(&self.book0).err().unwrap_or([0; N_EL]);
            return Err(format!("the book broke at step {n}: {d:?}"));
        }
        if !row.ore.ledger_ok {
            return Err(format!("the Cu/Zn ledger broke at step {n}"));
        }
        Ok(row)
    }

    /// The sinking and the reef, as the row reads them.
    fn fill_sinking(&self, dt: f64, row: &mut Row) {
        let k = self.sub_rows.len() - 1;
        let r = self.sub_rows[k];
        let prev = if k == 0 { None } else { Some(self.sub_rows[k - 1]) };
        let (p_rim, p_th) = prev.map_or((0.0, 0.0), |p| (p.flex_rim_m, p.thermal_m));
        row.subsidence_m = r.flex_rim_m + r.thermal_m;
        row.relative_sea_level_m = row.sea_level_m + row.subsidence_m;
        row.sag_centre_m = r.flex_center_m;
        row.centre_rate_mm_yr = r.rate_mm_yr;
        row.coast_rate_mm_yr = ((r.flex_rim_m - p_rim) + (r.thermal_m - p_th)) / dt * 1.0e3;
        row.built_m = r.built_m;
        row.base_depth_m = -r.base_m;
        row.load_sea_share = r.sea_share;
        row.rho_kg_m3 = if row.erupted_km3 > 0.0 { self.sub_steps[k].density_kg_m3 } else { 0.0 };
        if let Some(rr) = self.reef_rows.last() {
            row.reef_stage = Some(rr.stage);
            row.reef_top_m = rr.top_m;
            row.reef_depth_m = rr.depth_m;
            row.reef_lagoon_m = rr.lagoon_m;
            let m = round(dt / self.unit_dt).max(1.0) as usize;
            let n = self.reef_rows.len();
            row.reef_growth_mm_yr = self.reef_rows[n - m..].iter().map(|x| x.growth_mm_yr).sum::<f64>() / m as f64;
        }
        row.reef_carbonate_top_m = self.shelf_top_m();
    }

    // -----------------------------------------------------------------------
    // 1-4: the plume, the melt, the eruption
    // -----------------------------------------------------------------------

    fn erupt(&mut self, dt: f64, factor: f64, row: &mut Row) -> R<()> {
        let set = self.set.clone();
        let m_src_g = self.src_g_per_year * dt * factor;
        let melt10 = if let Some((path1, x_res)) = self.res_melt.clone() {
            // MANTLE PLUMES v7 (2): the residue melts on: the melt is what the path past its primary top adds, taken from the
            // deep store (the island's own primary residue) and, past it, from the mantle store; its water (what fractional
            // melting left the residue) from the mantle store; no carbon (judgment: carbon is more incompatible still)
            let (_, full, _) = primary::melt_parcel(&self.ox, m_src_g, &self.path);
            let (_, first, _) = primary::melt_parcel(&self.ox, m_src_g, &path1);
            let n_h2o = round(m_src_g * x_res / M_H2O) as i128;
            let mut melt = Glass::default();
            for i in 0..N_EL {
                let need = (full.el[i] - first.el[i]).max(0) as i128;
                let from_deep = need.min(self.deep[i].max(0));
                let mut from_mantle = need - from_deep;
                let mut vol = 0i128;
                if i == el(El::H) {
                    vol = 2 * n_h2o;
                } else if i == el(El::O) {
                    vol = n_h2o;
                }
                from_mantle += vol;
                if self.mantle[i] < from_mantle {
                    return Err(format!("the mantle store ran out of {:?} for the residue's melt", ELS[i]));
                }
                self.deep[i] -= from_deep;
                self.mantle[i] -= from_mantle;
                melt.el[i] = i64::try_from(need + vol).map_err(|_| "a residue's melt past i64".to_string())?;
            }
            melt
        } else {
            let (src, melt10, res) = primary::melt_parcel(&self.ox, m_src_g, &self.path);
            // The source's volatiles, all of them into the melt (bulk D ~ 0).
            let n_co2 = round(m_src_g * set.source_co2_ppm * 1e-6 / M_CO2) as i64;
            let n_h2o = round(m_src_g * set.source_h2o_ppm * 1e-6 / M_H2O) as i64;
            let mut vol = [0i64; N_EL];
            vol[el(El::C)] = n_co2;
            vol[el(El::H)] = 2 * n_h2o;
            vol[el(El::O)] = 2 * n_co2 + n_h2o;
            for i in 0..N_EL {
                let take = src.el[i] as i128 + vol[i] as i128;
                if self.mantle[i] < take {
                    return Err(format!("the mantle store ran out of {:?} (holds {} mol, the step takes {} mol)", ELS[i], self.mantle[i], take));
                }
                self.mantle[i] -= take;
                self.deep[i] += res.el[i] as i128;
            }
            let mut m = melt10;
            for i in 0..N_EL {
                m.el[i] += vol[i];
            }
            m
        };
        let mut melt = melt10;
        // 3. Olivine out, to the oxide mass balance of the f64 fractionation.
        let m_prim = m_src_g * self.f_melt;
        let start: f64 = self.pooled.melt.iter().sum();
        let ol_mass = |o: Ox| -> f64 {
            let i = primary::OXP.iter().position(|x| *x == o).expect("a primary oxide");
            m_prim * (self.pooled.melt[i] - (1.0 - self.frac.olivine) * self.frac.melt[i]) / start
        };
        let n_mg = ol_mass(Ox::MgO) / Ox::MgO.molar_mass();
        let n_fe = ol_mass(Ox::FeO) / Ox::FeO.molar_mass();
        let n_fo = (round(n_mg / 2.0).max(0.0) as i64).min(melt.el[el(El::Mg)] / 2);
        let n_fa = (round(n_fe / 2.0).max(0.0) as i64).min(melt.el[el(El::Fe)] / 2);
        let n_ol = n_fo + n_fa;
        melt.el[el(El::Mg)] -= 2 * n_fo;
        melt.el[el(El::Fe)] -= 2 * n_fa;
        melt.el[el(El::Si)] -= n_ol;
        melt.el[el(El::O)] -= 4 * n_ol;
        melt.check().map_err(err("the fractionated melt"))?;
        self.cumulate.add(Phase::Forsterite, n_fo).map_err(err("cumulate"))?;
        self.cumulate.add(Phase::Fayalite, n_fa).map_err(err("cumulate"))?;
        self.cumulate.age_ka = self.age_ka();
        row.cumulate_mol = n_ol;
        // The lava as it will be named.
        let lava_ox = quench::glass_oxides(&melt);
        let parent = name::tas(&lava_ox).name();
        row.lava = parent;
        row.t_erupt_c = self.t_erupt_c;
        row.log10_eta_pa_s = lava::grd_log10_viscosity(&lava_ox.anhydrous(), self.t_erupt_c + 273.15);
        // 4. Where it goes: the geometry of this step. The load goes on the
        // plate at the density of the lava as rock the two ways it can cool
        // (the layers `norm_layer` and `quench` make of this melt), the pile
        // sinks, and the share that lay under the sea is read off the sunk top.
        let dre_km3 = set.erupt_km3_per_yr * dt * factor;
        row.erupted_km3 = dre_km3;
        let age_trial = self.age_ka();
        let rho_land = flex::layer_density_kg_m3(&norm::norm_layer_with(&melt, Origin::Erupted, age_trial, set.feldspathoids));
        let rho_sea = flex::layer_density_kg_m3(&quench::quench(&melt, Contact::Effusive, age_trial));
        let (top0, f_sea) = self.sink(dt, dre_km3, rho_land, rho_sea)?;
        let (top1, sl) = (self.top_m, self.sea_level_m);
        row.sea_share = f_sea;
        // The shares, whole moles.
        let mut sea_part = Glass::default();
        let mut land_part = melt;
        for i in 0..N_EL {
            sea_part.el[i] = round(melt.el[i] as f64 * f_sea) as i64;
            land_part.el[i] = melt.el[i] - sea_part.el[i];
        }
        // Mean depth of the submarine vent and its pressure, bar.
        let depth = (sl - 0.5 * (top0 + top1.min(sl))).max(0.0);
        let p_sea = 1.01325 + 1030.0 * self.gravity * depth / 1.0e5;
        let sio2 = lava_ox.anhydrous().get(Ox::SiO2);
        let t_k = self.t_erupt_c + 273.15;
        for (part, p_bar, to_sea) in [(&mut sea_part, p_sea, true), (&mut land_part, 1.01325, false)] {
            let mass_g = quench::glass_mass_g(part);
            let sol_co2 = magma::co2_solubility_ppm(p_bar, t_k, sio2);
            let sol_h2o = magma::h2o_solubility_wt(p_bar, t_k, sio2);
            let keep_c = floor(sol_co2 * 1e-6 * mass_g / M_CO2) as i64;
            let keep_h = floor(sol_h2o / 100.0 * mass_g / M_H2O) as i64;
            let ex_c = (part.el[el(El::C)] - keep_c).max(0);
            let ex_h = (part.el[el(El::H)] / 2 - keep_h).max(0);
            part.el[el(El::C)] -= ex_c;
            part.el[el(El::O)] -= 2 * ex_c + ex_h;
            part.el[el(El::H)] -= 2 * ex_h;
            part.check().map_err(err("a degassed melt"))?;
            row.co2_erupted_mol += ex_c as i128;
            row.h2o_to_sea_mol += ex_h as i128;
            // The water condenses to the sea; the CO2 goes to the sea where the
            // vent is under it, else to the air.
            add_to(&mut self.sea, el(El::H), 2 * ex_h as i128)?;
            add_to(&mut self.sea, el(El::O), ex_h as i128)?;
            if to_sea {
                add_to(&mut self.sea, el(El::C), ex_c as i128)?;
                add_to(&mut self.sea, el(El::O), 2 * ex_c as i128)?;
            } else {
                self.world[el(El::C)] += ex_c as i128;
                self.world[el(El::O)] += 2 * ex_c as i128;
                row.co2_to_air_mol += ex_c as i128;
            }
        }
        let age = self.age_ka();
        // Submarine share: quench, then the hot sea water works on it.
        if !sea_part.is_empty() {
            let how = if depth >= set.fragment_depth_m { Contact::Effusive } else { Contact::Fragmenting };
            let mut layer = quench::quench(&sea_part, how, age);
            // The pore space the chilled glass is laid with (see `Unit::pore_m3`).
            let phi = set.quench_porosity_pm as f64 / 1000.0;
            let pore_m3 = if phi > 0.0 && phi < 1.0 { phi / (1.0 - phi) * bulk_volume_m3(&layer) } else { 0.0 };
            let fluid_kg = set.vent_water_rock * layer.mass_g() / 1000.0;
            let kg = deposit::mass_kg(&self.sea);
            // The vent water that goes through a chimney lays ore; the rest
            // circulates through the flow as before.
            let ore_kg = if self.ore_active(self.t_years) {
                (set.vent_ore_share * fluid_kg).min(0.45 * kg / (1.0 + 40.0))
            } else {
                0.0
            };
            deposit::vent_exchange(&mut self.sea, &mut layer, (fluid_kg - ore_kg).min(0.5 * kg), set.vent_t_k).map_err(err("vent exchange"))?;
            if ore_kg > 0.0 {
                self.lay_ore(&mut layer, ore_kg, row)?;
            }
            self.units.push(Unit { layer, rind: Rind::default(), kind: Kind::Submarine, column: Column::Island, step: self.step_no, parent, meta: None, no_assemblage: None, pore_m3 });
        }
        // Land share: the minerals of its norm.
        if !land_part.is_empty() {
            let mut layer = norm::norm_layer_with(&land_part, Origin::Erupted, age, set.feldspathoids);
            layer.porosity_pm = set.lava_porosity_pm;
            layer.grain_log2_um = set.lava_grain_log2_um;
            self.units.push(Unit { layer, rind: Rind::default(), kind: Kind::Land, column: Column::Island, step: self.step_no, parent, meta: None, no_assemblage: None, pore_m3: 0.0 });
        }
        Ok(())
    }

    /// The emerged shield at the step's end: the lava the column holds over the sea (`(top - sea level) x island_km2`) as a Hawaiian
    /// shield (`shield_of_volume`). The sea level is the one the row reads at the step's end.
    fn shield_now(&self, dt: f64) -> Shield {
        let sl = self.sea_level_at(self.t_years + dt);
        shield_of_volume(&self.set, (self.top_m - sl).max(0.0) * self.area_m2(Column::Island))
    }

    /// THE LAVA TUBES of the step (tube.rs). The volcano erupts at its supply (`erupt_km3_per_yr` of the load's footprint, a sustained
    /// eruption: judgment `tube::Set::eruption_days`) on the flank of the emerged shield (`Row::shield`: the lava the column holds over
    /// the sea piled as a Hawaiian shield, so it widens as it rises and its flank stays at the 4-8 deg Mark & Moore 1987 measured, not
    /// the steepening of a fixed footprint): the summit is the vent's height, the radius the flow path to the sea. The tubes are in the
    /// LANDFORM frame (module doc, THE TWO FRAMES): the lava a step lays on land covers the shield's emerged area, not the column's.
    /// The tubes that lava makes (`tube::form`: pahoehoe or aa from GRD and the slope, the section, the length from the lava's heat)
    /// are as many as the step's lava on land is eruptions, `tube::Set::fed_share` of them through tubes, the share alive at the step's
    /// end (`tube::birth_survival`). The tubes of the steps before are filled by the lava laid on the shield since (`tube::settle`),
    /// unroofed by its erosion, and read against the water table at the step's end: their floors ride on the old sea floor's
    /// sinking (the rock's frame: `Sub::base_m`). A tube is a void: the book is not touched.
    fn tubes_step(&mut self, dt: f64, row: &mut Row) {
        let set = self.set.tubes;
        if !set.on {
            return;
        }
        let Some(sub) = self.sub_rows.last().copied() else { return };
        let sl = self.sea_level_at(self.t_years + dt);
        let table_z = sl + set.table_m;
        let (lens_r_m, lens_on) = (row.shield.radius_m, self.set.ground.on);
        let v_land = row.erupted_km3 * 1.0e9 * (1.0 - row.sea_share);
        // The emerged shield at the step's end: the vent's height over the sea, the flow path to it, the flank's mean slope.
        let (drop, r_m) = (row.shield.height_m, row.shield.radius_m);
        // The lava a step lays on land spreads over the shield's emerged area: the thickness over a tube. (Where the step's lava is
        // on land but the island has sunk under the sea by its end, no landform is left to spread it: the column's thickness.)
        let h_land = if r_m > 0.0 { v_land / (std::f64::consts::PI * r_m * r_m) } else { v_land / (self.set.island_km2 * 1.0e6) };
        let ero_m_yr = self.set.erosion_m_myr * 1.0e-6;
        let mut tr = TubeRow { erupted: v_land > 0.0, ..TubeRow::default() };
        // the tubes of the steps before
        for t in self.tubes.iter_mut() {
            let (f, u) = tube::settle(&set, t, h_land, ero_m_yr * dt);
            tr.filled += f;
            tr.unroofed += u;
        }
        // this step's
        let slope = tube::slope_of(drop, r_m);
        tr.slope_deg = slope;
        tr.drop_m = drop;
        tr.radius_m = r_m;
        if v_land > 0.0 && drop > 0.0 {
            if let Some(lava) = tube::lava_of(&set, &self.lava_ox) {
                let supply = self.set.erupt_km3_per_yr * row.erupt_share * (self.set.load_km2 / self.set.island_km2) * 1.0e9 / tube::YEAR_S;
                let q = tube::vent_q(&set, supply);
                let f = tube::form(&set, &lava, q, slope, r_m, self.gravity);
                tr.q_m3_s = q;
                tr.q_crit_m3_s = f.q_crit_m3_s;
                tr.pahoehoe = f.pahoehoe;
                tr.no_tube = f.no_tube;
                tr.length_by = f.length_by;
                if f.no_tube.is_none() && f.eruption_m3 > 0.0 {
                    let s_birth = tube::birth_survival(&set, h_land, dt, ero_m_yr);
                    let made_all = v_land / f.eruption_m3 * set.fed_share;
                    let count = made_all * s_birth;
                    tr.filled += made_all - count;
                    let length_m = f.length_m * set.drained_share;
                    let z_floor = sl + drop - set.roof_m - f.section.height_m;
                    tr.length_m = length_m;
                    tr.width_m = f.section.width_m;
                    tr.height_m = f.section.height_m;
                    tr.cooling_c_km = f.cooling_c_km;
                    tr.made = made_all;
                    if count > 0.0 && length_m > 0.0 {
                        self.tubes.push(tube::Tube {
                            born: self.step_no,
                            host: (self.step_no, 0),
                            count,
                            length_m,
                            width_m: f.section.width_m,
                            height_m: f.section.height_m,
                            slope_deg: slope,
                            q_m3_s: q,
                            cooling_c_km: f.cooling_c_km,
                            downcut_m: f.section.downcut_m,
                            y_floor_m: z_floor - sub.base_m,
                            z_floor_m: z_floor,
                            roof_m: set.roof_m,
                            dry_m: 0.0,
                            wt_m: 0.0,
                            flooded_m: 0.0,
                            state: tube::State::Dry,
                            filled: made_all - count,
                            unroofed: 0.0,
                            born_yr: self.t_years,
                            dry_years: 0.0,
                        });
                    }
                }
            }
        }
        // the state of all of them at the step's end
        self.tubes.retain(|t| t.count > 0.0);
        for t in self.tubes.iter_mut() {
            let z = sub.base_m + t.y_floor_m;
            // THE GROUND WATER: the table at the middle of the tube is the shield's freshwater lens (`lens_head_m`), not a constant 5 m
            let table = if lens_on { sl + self.set.lens_head_at(t, lens_r_m, self.t_years + dt, z - sl, self.gravity) } else { table_z };
            tube::set_state(t, z, table);
            if t.state == tube::State::Dry {
                t.dry_years += dt;
            }
            tr.count += t.count;
            match t.state {
                tube::State::Dry => tr.dry += t.count,
                tube::State::Partly => tr.partly += t.count,
                tube::State::Flooded => tr.flooded += t.count,
            }
            tr.length_km += t.count * t.length_m * 1.0e-3;
            tr.dry_km += t.count * t.dry_m * 1.0e-3;
            tr.wt_km += t.count * t.wt_m * 1.0e-3;
            tr.flooded_km += t.count * t.flooded_m * 1.0e-3;
            tr.void_m3 += t.void_m3();
            if t.walkable(&set) {
                tr.walkable += t.count;
                tr.walkable_km += t.count * t.length_m * 1.0e-3;
                tr.walkable_dry_km += t.count * t.dry_m * 1.0e-3;
            }
        }
        self.tubes_made += tr.made;
        self.tubes_filled += tr.filled;
        self.tubes_unroofed += tr.unroofed;
        row.tube = tr;
    }

    /// Lay this step's load on the plate and read the island sink: `dre_km3`
    /// of dense lava (a column of the island's footprint, spread over the
    /// load's) at the density of its two ways of cooling. The share of the
    /// lava under the sea and the density it is laid at depend on each other
    /// through the sunk top (flexure is partly buoyed by the water the lava
    /// displaces), so they are iterated together. Returns the top before the
    /// step and the share of the lava that went into the sea (the coastal
    /// delta of the subaerial stage included); the top is now the sunk one.
    fn sink(&mut self, dt: f64, dre_km3: f64, rho_land: f64, rho_sea: f64) -> R<(f64, f64)> {
        let (sl, top0) = (self.sea_level_m, self.top_m);
        let coast = self.set.coast_share;
        let vol_m3 = dre_km3 * 1.0e9 * self.set.load_km2 / self.set.island_km2;
        let share_of = |top1: f64| -> f64 {
            if top1 <= sl {
                1.0
            } else if top0 >= sl {
                coast
            } else {
                let below = (sl - top0) / (top1 - top0);
                below + (1.0 - below) * coast
            }
        };
        let rho_of = |f: f64| -> f64 {
            if vol_m3 > 0.0 && rho_land > 0.0 && rho_sea > 0.0 {
                // Volumes add: the mean density of rock that is `f` sea-floor
                // glass and the rest land minerals.
                1.0 / (f / rho_sea + (1.0 - f) / rho_land)
            } else {
                2900.0
            }
        };
        let mut f = self.f_sea_prev;
        let mut steps = self.sub_steps.clone();
        for _ in 0..24 {
            steps.push(flex::Step { dt_years: dt, volume_m3: vol_m3, density_kg_m3: rho_of(f), sea_level_m: sl });
            let run = flex::subside(&self.fs, &steps)?;
            steps.pop();
            let top1 = run.rows.last().ok_or("no sinking row")?.top_m;
            let fnew = share_of(top1);
            let done = (fnew - f).abs() < 1.0e-9;
            f = fnew;
            if done {
                break;
            }
        }
        self.sub_steps.push(flex::Step { dt_years: dt, volume_m3: vol_m3, density_kg_m3: rho_of(f), sea_level_m: sl });
        let run = flex::subside(&self.fs, &self.sub_steps)?;
        self.sub_rows = run.rows;
        let r = *self.sub_rows.last().ok_or("no sinking row")?;
        self.top_m = r.top_m;
        self.f_sea_prev = f;
        if self.emerged_at.is_none() && r.top_m > sl {
            self.emerged_at = Some(self.step_no);
            self.emerged_t = Some(self.t_years + dt);
        }
        self.reef_update(dt);
        Ok((top0, f))
    }

    /// Hand the step's sinking to the reef (flex.rs `reef`): its forcing is
    /// the sea level, the coast's sinking and the volcano's top, in the base
    /// step; a longer step is that many equal ones.
    fn reef_update(&mut self, dt: f64) {
        let k = self.sub_rows.len() - 1;
        let r = self.sub_rows[k];
        let (p_rim, p_th, p_top) = if k == 0 {
            (0.0, 0.0, -self.set.summit_depth_m)
        } else {
            let p = &self.sub_rows[k - 1];
            (p.flex_rim_m, p.thermal_m, p.top_m)
        };
        let m = round(dt / self.unit_dt).max(1.0) as usize;
        for j in 1..=m {
            // The sea level at the end of the block, as the summit and the
            // sinking are: the module's row is the state at the block's end.
            let tend = self.t_years + j as f64 * self.unit_dt;
            self.reef_forcing.push(flex::Forcing {
                sea_level_m: self.sea_level_at(tend),
                subsidence_m: ((r.flex_rim_m - p_rim) + (r.thermal_m - p_th)) / m as f64,
                summit_m: p_top + (r.top_m - p_top) * j as f64 / m as f64,
            });
        }
        self.reef_rows = flex::reef(&self.rs, self.unit_dt, self.sea_level_at(0.0), &self.reef_forcing);
        let grown: f64 = self.reef_rows.iter().map(|x| x.growth_mm_yr * 1.0e-3 * self.unit_dt).sum();
        self.reef_target_m = self.set.shelf_depth_m + grown;
    }

    /// Whether the vents lay ore in the step that starts at `t`.
    fn ore_active(&self, t: f64) -> bool {
        self.set.vent_ore_share > 0.0 && self.emerged_t.map_or(true, |te| t < te + self.set.ore_after_years)
    }

    /// Circulate `fluid_kg` of the vent water through this flow's chimney
    /// (ore.rs `ore_from_vents`: the 21 N end-member mixed with the sea along
    /// the default ratio path) and add what it lays to the mound.
    fn lay_ore(&mut self, layer: &mut Layer, fluid_kg: f64, row: &mut Row) -> R<()> {
        let ratios = ore::ratio_path(0.005, 40.0, self.set.ore_ratio_steps);
        let site = ore::ore_from_vents(&mut self.sea, layer, fluid_kg, self.set.vent_t_k, self.set.seafloor_k, &ratios).map_err(err("vent ore"))?;
        if !site.exchange.hot {
            return Ok(());
        }
        let d = &site.deposit;
        for &(p, n) in &d.layer.phases {
            self.mound.add(p, n).map_err(err("the mound"))?;
        }
        self.mound.age_ka = self.age_ka();
        self.mound_cp += d.chalcopyrite;
        self.mound_sph += d.sphalerite;
        self.mound_step.get_or_insert(self.step_no);
        self.cu_rock += site.cu_from_rock as i128;
        self.zn_rock += site.zn_from_rock as i128;
        self.cu_plume += site.plume_cu as i128;
        self.zn_plume += site.plume_zn as i128;
        row.ore.active = true;
        row.ore.fluid_kg += fluid_kg;
        for (i, m) in ore::PRECIPS.iter().enumerate() {
            row.ore.laid_mol[i] += d.mol(*m);
        }
        Ok(())
    }

    /// The vents are dead: the mound's anhydrite, stable only hot, dissolves
    /// back into the sea (whole moles of CaSO4).
    fn dissolve_anhydrite(&mut self) -> R<()> {
        let n = self.mound.mol_of(Phase::Anhydrite);
        if n > 0 {
            self.mound.take(Phase::Anhydrite, n).map_err(err("the mound's anhydrite"))?;
            add_to(&mut self.sea, el(El::Ca), n as i128)?;
            add_to(&mut self.sea, el(El::S), n as i128)?;
            add_to(&mut self.sea, el(El::O), 4 * n as i128)?;
        }
        Ok(())
    }

    /// The mound as it stands: moles of each precipitate, mass, grades.
    fn mound_numbers(&self) -> OreRow {
        let mol = |m: Precip| -> i64 {
            match m {
                Precip::Anhydrite => self.mound.mol_of(Phase::Anhydrite),
                Precip::Pyrrhotite => self.mound.mol_of(Phase::Pyrrhotite),
                Precip::Sphalerite => self.mound_sph,
                Precip::Chalcopyrite => self.mound_cp,
            }
        };
        let mass: f64 = ore::PRECIPS.iter().map(|&m| mol(m) as f64 * m.molar_mass()).sum();
        let anh = mol(Precip::Anhydrite) as f64 * Precip::Anhydrite.molar_mass();
        let sulphide = mass - anh;
        let vol_cm3: f64 = ore::PRECIPS.iter().map(|&m| mol(m) as f64 * m.molar_volume()).sum();
        let area = self.set.mound_km2 * 1.0e6;
        let pm = self.set.mound_porosity_pm as f64 / 1000.0;
        let w = |n: i64, aw: f64| if sulphide > 0.0 { 100.0 * n as f64 * aw / sulphide } else { 0.0 };
        OreRow {
            mound_t: mass / 1.0e6,
            sulphide_t: sulphide / 1.0e6,
            cu_wt: w(self.mound_cp, ore::AW_CU),
            zn_wt: w(self.mound_sph, ore::AW_ZN),
            thickness_m: vol_cm3 * 1.0e-6 / (area * (1.0 - pm)),
            cu_rock: self.cu_rock,
            cu_plume: self.cu_plume,
            cu_mound: self.mound_cp as i128,
            zn_rock: self.zn_rock,
            zn_plume: self.zn_plume,
            zn_mound: self.mound_sph as i128,
            ledger_ok: self.cu_rock == self.cu_plume + self.mound_cp as i128 && self.zn_rock == self.zn_plume + self.mound_sph as i128,
            ..Default::default()
        }
    }

    /// The pore space of a submarine unit and the sea water that meets its
    /// glass's lost elements in `years`: the free pore volume (`Unit::pore_m3`
    /// less what the secondary phases already fill) and the water in it plus
    /// the flux through the rock (`pore_water_rock_per_kyr`). `None` with the
    /// pores off.
    fn pores_of(&self, idx: usize, years: f64) -> Option<quench::Pores> {
        let u = &self.units[idx];
        if !(u.pore_m3 > 0.0) {
            return None;
        }
        let free = (u.pore_m3 - quench::pore_filled_m3(&u.layer)).max(0.0);
        let flux_kg = self.set.pore_water_rock_per_kyr * years / 1000.0 * u.layer.mass_g() / 1000.0;
        Some(quench::Pores { free_m3: free, water_kg: RHO_SEA * free + flux_kg })
    }

    /// Let the sea work on every submarine unit's fresh glass for this step.
    fn palagonitise(&mut self, dt: f64, row: &mut Row) -> R<()> {
        let t = self.th.surface_k();
        let ph = deposit::read_sea(&self.sea).ok().and_then(|w| sea::speciate(w.dic, w.ta, t, w.s)).map_or(8.0, |c| c.ph);
        let fluid = Fluid::at_gibbsite_saturation(ph, self.set.seafloor_k);
        let cur = self.step_no;
        let (mut gel, mut all) = (0.0f64, 0.0f64);
        for idx in 0..self.units.len() {
            // (a recrystallised unit has no glass for the sea to work on)
            if self.units[idx].kind != Kind::Submarine || self.units[idx].meta.is_some() {
                continue;
            }
            // A flow of this step lay in the sea for half of it.
            let years = if self.units[idx].step == cur { 0.5 * dt } else { dt };
            let (mut layer, mut rind) = (self.units[idx].layer.clone(), self.units[idx].rind);
            // The near-equilibrium factor (1 - Q/K) with the sea's own solutes
            // (`quench::sea_glass_solutes`: opal-saturated Si, gibbsite-
            // saturated Al, a judgment flagged there). A sea that cannot be
            // read (no mass or chlorine), or a sea floor outside the glass log K
            // table's 0 to 300 C, leaves the far-from-equilibrium law.
            let solutes = quench::sea_glass_solutes(&self.sea, ph, self.set.seafloor_k)
                .filter(|_| (273.15..=573.15).contains(&self.set.seafloor_k));
            // What the glass loses first meets the unit's pore water, which
            // lays the secondary minerals it is saturated with in the unit
            // (`quench::pore_equilibrium`); only the rest goes to the sea.
            let pores = self.pores_of(idx, years);
            match quench::palagonitize_pores(&mut layer, &mut rind, &mut self.sea, self.set.seafloor_k, years, &fluid, solutes.as_ref(), pores.as_ref()) {
                Ok(_) => {}
                Err(quench::QuenchError::NoSilicon) | Err(quench::QuenchError::NoGlass) => {}
                Err(e) => return Err(format!("palagonitize: {e}")),
            }
            self.units[idx].layer = layer;
            self.units[idx].rind = rind;
            let g = self.units[idx].layer.glass.map_or(0, |g| g.el[el(El::Si)]);
            gel += (rind.gel.el[el(El::Si)] + rind.mature.el[el(El::Si)]) as f64;
            all += g as f64;
        }
        row.palagonite_gel_share = if all > 0.0 { gel / all } else { 0.0 };
        Ok(())
    }

    // -----------------------------------------------------------------------
    // 5: rain
    // -----------------------------------------------------------------------

    /// The weathering window: the top `weather_depth_m` of the land flows and
    /// their regolith, carved into slices.
    fn rain(&mut self, dt: f64, row: &mut Row) -> R<()> {
        let set = self.set.clone();
        if !(self.top_m > self.sea_level_m) {
            return Ok(());
        }
        let area = self.area_m2(Column::Island);
        // Carve slices off the top of the stack while it is rock the rain
        // reaches (top first).
        let mut slices: Vec<Unit> = Vec::new();
        let mut left = set.weather_depth_m;
        while left > 1e-6 {
            let Some(top) = self.units.last_mut() else { break };
            if !matches!(top.kind, Kind::Land | Kind::Regolith) {
                break;
            }
            let h = thickness_m(&top.layer, area);
            if h <= 0.0 {
                self.units.pop();
                continue;
            }
            let take = set.slice_m.min(left).min(h);
            let mut s = if take >= h * 0.999 {
                self.units.pop().expect("the top unit")
            } else {
                let u = self.units.last_mut().expect("the top unit");
                let layer = carve(&mut u.layer, take / h);
                Unit { layer, rind: Rind::default(), kind: u.kind, column: u.column, step: u.step, parent: u.parent, meta: None, no_assemblage: None, pore_m3: 0.0 }
            };
            s.kind = Kind::Regolith;
            left -= take;
            slices.push(s);
        }
        if slices.is_empty() {
            return Ok(());
        }
        // The working column: the slices without their glass (a glass is not
        // weathered; it goes back unchanged).
        let mut glasses: Vec<Option<Glass>> = Vec::new();
        let mut col: Vec<Layer> = Vec::new();
        for s in &slices {
            let mut l = s.layer.clone();
            glasses.push(l.glass.take());
            col.push(l);
        }
        let years = 0.5 * dt;
        let t_k = self.th.surface_k();
        let p_air = self.th.p_co2_bar() / 1.01325;
        let setting = weather::Setting {
            t_k,
            runoff_m_per_yr: set.runoff_m_per_yr,
            p_co2_atm: p_air + set.soil_excess_atm(),
            area_m2: area,
            dt_years: set.weather_dt_years,
        };
        // The water from the sea; the CO2 and O2 headroom from the air.
        let sol = weather::feed(&setting, years);
        let n_w = sol[el(El::H)] / 2;
        let c = sol[el(El::C)];
        // THE AIR WITHOUT OXYGEN: the rain holds none, and none is drawn from the world's air
        let o2 = if set.anoxic { 0 } else { ((sol[el(El::O)] - n_w - 2 * c) / 2).max(0) };
        let v = self.rain_vector(n_w, c, o2)?;
        // (R2, `Settings::rock_front`, does NOT reach the rain: the window the rain weathers is the lava's top `weather_depth_m`, its rubble and the
        // soil it turns into, not the jointed interior of a flow. The front is for water that goes down through coherent rock to a cave.)
        let ex = weather::weather_column_with(&mut col, v, &setting, years, &ColumnModel { anoxic: set.anoxic, ..ColumnModel::DEEP });
        let mut rv = River { years, runoff_m_per_yr: set.runoff_m_per_yr, slices: col.len(), refused: ex.refused.is_some(), ..Default::default() };
        // The rivers and what was left over go back.
        add_vec(&mut self.sea, &ex.out)?;
        self.settle(&ex.unspent)?;
        // Write the slices back, deepest first.
        let m = slices.len();
        for (k, s) in slices.iter_mut().enumerate() {
            let mut l = std::mem::replace(&mut col[k], Layer::new(Origin::Residual, 0));
            l.glass = glasses[k];
            l.origin = Origin::Residual;
            s.layer = l;
            s.layer.check().map_err(err("a weathered slice"))?;
        }
        for s in slices.into_iter().rev() {
            self.units.push(s);
        }
        let _ = m;
        // The river's numbers.
        if ex.water_mol > 0 {
            let kg = ex.water_mol as f64 * M_H2O / 1000.0;
            let mg = |a: Aq, e: El| ex.load[a as usize] as f64 * atomic_weight(e).unwrap() * 1000.0 / kg;
            rv.water_kg = kg;
            rv.ph_mean = ex.ph_mean;
            rv.ca_mg_l = mg(Aq::Ca, El::Ca);
            rv.mg_mg_l = mg(Aq::Mg, El::Mg);
            rv.na_mg_l = mg(Aq::Na, El::Na);
            rv.k_mg_l = mg(Aq::K, El::K);
            let m_sio2 = atomic_weight(El::Si).unwrap() + 2.0 * atomic_weight(El::O).unwrap();
            rv.sio2_mg_l = ex.load[Aq::H4SiO4 as usize] as f64 * m_sio2 * 1000.0 / kg;
            let hco3 = ex.load[Aq::HCO3 as usize] as f64;
            rv.hco3_umol_l = hco3 * 1.0e6 / kg;
            rv.alk_mg_l_caco3 = hco3 * 0.5 * 100.0869 * 1000.0 / kg;
            rv.tds_cat_mg_l = ex.cation_mass_g() * 1000.0 / kg;
            rv.co2_used_mol = ex.co2_consumed as f64;
            rv.co2_mol_km2_yr = ex.co2_consumed as f64 / (area / 1.0e6) / years;
        }
        row.river = Some(rv);
        Ok(())
    }

    // -----------------------------------------------------------------------
    // 6: the shelf's carbonate and the lagoon's salt
    // -----------------------------------------------------------------------

    /// Grow aragonite on the reef for `years`, taking no more than `cap` whole
    /// moles: deposit.rs's kinetics on a copy of the sea and the reef, then,
    /// if they would lay more than the reef's geometry allows, the time that
    /// lays what it does (bisection on the years; the laid moles only grow
    /// with them).
    fn lay_carbonate(&mut self, years: f64, cap: i64, t_k: f64, seed_area: f64, row: &mut Row) -> R<i64> {
        let run = |sea: &[i64; N_EL], shelf: &Layer, y: f64| -> R<([i64; N_EL], Layer, deposit::Precipitated)> {
            let (mut s1, mut l1) = (*sea, shelf.clone());
            let r = deposit::precipitate_carbonate(&mut s1, &mut l1, Polymorph::Aragonite, t_k, seed_area, y).map_err(err("reef carbonate"))?;
            Ok((s1, l1, r))
        };
        let (s1, l1, r1) = run(&self.sea, &self.shelf, years)?;
        if row.shelf_omega_start == 0.0 {
            row.shelf_omega_start = r1.omega_start;
        }
        if r1.mol <= cap {
            self.sea = s1;
            self.shelf = l1;
            return Ok(r1.mol);
        }
        let (mut lo, mut hi) = (0.0f64, years);
        for _ in 0..14 {
            let mid = 0.5 * (lo + hi);
            if run(&self.sea, &self.shelf, mid)?.2.mol <= cap {
                lo = mid;
            } else {
                hi = mid;
            }
        }
        let (s2, l2, r2) = run(&self.sea, &self.shelf, lo)?;
        self.sea = s2;
        self.shelf = l2;
        Ok(r2.mol)
    }

    /// The reef's carbonate (flex.rs `reef` says where its top is and whether
    /// it grows; deposit.rs's kinetics lay it, in whole moles from the sea).
    /// The reef grows while it is alive (its top within the drowning depth of
    /// the sea and not above it) up to the thickness its geometry has built
    /// (`reef_target_m`: the shelf depth the first carbonate fills, plus every
    /// growth of the reef); a reef that is drowned or exposed lays nothing.
    fn shelf_step(&mut self, dt: f64, row: &mut Row) -> R<()> {
        let set = self.set.clone();
        let Some(rr) = self.reef_rows.last().copied() else { return Ok(()) };
        if rr.stage == Stage::NoReef {
            return Ok(());
        }
        let area = self.area_m2(Column::Shelf);
        let seed_area = area * set.shelf_roughness;
        let t_k = self.th.surface_k();
        let before = self.shelf.mol_of(Phase::Aragonite);
        let alive = matches!(rr.mode, flex::Mode::KeepUp | flex::Mode::CatchUp);
        // Moles of aragonite in a metre of the reef.
        let per_m = area * (1.0 - set.shelf_porosity_pm as f64 / 1000.0) / (molar_volume(Phase::Aragonite).unwrap_or(34.15) * 1.0e-6);
        let n_sub = if set.reef_open_sea && set.reef_substep_years > 0.0 { (floor(dt / set.reef_substep_years + 0.999) as usize).max(20) } else { 20 };
        let dts = dt / n_sub as f64;
        for _ in 0..n_sub {
            if !alive {
                break;
            }
            let want = (self.reef_target_m - thickness_m(&self.shelf, area)) * per_m;
            if !(want >= 1.0) {
                break;
            }
            let laid = self.lay_carbonate(dts, floor(want) as i64, t_k, seed_area, row)?;
            // The sea trades with the open ocean between sub-steps.
            if laid > 0 && set.reef_open_sea {
                self.open_sea(dts, set.reef_flush_years)?;
            }
        }
        self.shelf.age_ka = self.age_ka();
        row.shelf_laid_mol = self.shelf.mol_of(Phase::Aragonite) - before;
        row.shelf_thick_m = thickness_m(&self.shelf, area);
        Ok(())
    }

    fn lagoon_step(&mut self, dt: f64, row: &mut Row) -> R<()> {
        let set = self.set.clone();
        let f = self.t_years / self.years_total.max(1.0);
        // A lagoon is what a barrier reef or an atoll encloses; it is closed
        // (and can dry) in a window of the run, or while the reef's crest
        // stands above a low sea.
        let Some(rr) = self.reef_rows.last().copied() else { return Ok(()) };
        if !matches!(rr.stage, Stage::Barrier | Stage::Atoll) {
            return Ok(());
        }
        // The share of the step the crest stood above the sea (the reef's own
        // sub-steps say), or all of it inside the window.
        let m = round(dt / self.unit_dt).max(1.0) as usize;
        let n = self.reef_rows.len();
        let crest = self.reef_rows[n - m..].iter().filter(|r| r.mode == flex::Mode::Exposed).count() as f64 / m as f64;
        let closed = if f >= set.lagoon_from && f < set.lagoon_to { 1.0 } else { crest };
        if !(closed > 0.0) {
            return Ok(());
        }
        // The lagoon's refills: a share of the sea, element by element.
        let kg = set.lagoon_km2 * 1.0e6 * set.lagoon_depth_m * 1030.0 * set.lagoon_fills_per_ka * closed * dt / 1000.0;
        let share = kg / deposit::mass_kg(&self.sea);
        if !(share > 0.0 && share < 0.5) {
            return Ok(());
        }
        let mut part = [0i64; N_EL];
        for i in 0..N_EL {
            part[i] = round(self.sea[i] as f64 * share) as i64;
        }
        sub_vec(&mut self.sea, &part)?;
        // Its water, and the brine's own H and O.
        let strong = part[el(El::Na)] as i128 + part[el(El::K)] as i128 + 2 * part[el(El::Mg)] as i128 + 2 * part[el(El::Ca)] as i128
            - part[el(El::Cl)] as i128
            - 2 * part[el(El::S)] as i128;
        let h_solute = (2 * part[el(El::C)] as i128 - strong).max(0) as i64;
        let mut water = ((part[el(El::H)] - h_solute) / 2).min(part[el(El::O)]);
        if water < 2 {
            return add_vec(&mut self.sea, &part);
        }
        let mut brine_v = part;
        brine_v[el(El::H)] -= 2 * water;
        brine_v[el(El::O)] -= water;
        let ev = brine::evaporate_salts(&mut brine_v, &mut water, set.lagoon_evaporated, &brine::TABLE_SALTS, false);
        // The salts, in a layer of their own (their hydration water is in the
        // salt: `evaporate_salts`' book is brine + water + salts + the vapour).
        let mut layer = Layer::new(Origin::Evaporated, self.age_ka()).with_texture(100, 8);
        let mut laid: Vec<(Phase, i64)> = Vec::new();
        for &(s, n) in &ev.laid {
            let p = s.phase().ok_or_else(|| format!("{} has no phase", s.name()))?;
            layer.add(p, n).map_err(err("evaporite"))?;
            laid.push((p, n));
        }
        // Back to the sea: the bittern with its water, and the vapour as rain.
        let mut back = brine_v;
        back[el(El::H)] += 2 * (water + ev.water_removed);
        back[el(El::O)] += water + ev.water_removed;
        add_vec(&mut self.sea, &back)?;
        row.evaporites = laid;
        if !layer.phases.is_empty() {
            self.units.push(Unit { layer, rind: Rind::default(), kind: Kind::Evaporite, column: Column::Lagoon, step: self.step_no, parent: "", meta: None, no_assemblage: None, pore_m3: 0.0 });
        }
        Ok(())
    }

    // -----------------------------------------------------------------------
    // 7: karst and the dry cave
    // -----------------------------------------------------------------------

    fn karst_step(&mut self, dt: f64, row: &mut Row) -> R<()> {
        let set = self.set.clone();
        if self.shelf.mol_of(Phase::Aragonite) + self.shelf.mol_of(Phase::Calcite) == 0 {
            return Ok(());
        }
        // NOTE (a quirk, left as it is): `top` is read BEFORE the aragonite
        // is turned to calcite just below, so on the step of the inversion the
        // cave's roof is placed from the aragonite's thickness (calcite's molar
        // volume is 8 % larger, 36.89 against 34.15 cm3/mol) and the exposure
        // test uses it too.
        let top = self.shelf_top_m();
        if !(top > self.sea_level_m) {
            return Ok(());
        }
        // Exposed: meteoric water turns the aragonite to calcite.
        if !self.shelf_inverted {
            let n = self.shelf.mol_of(Phase::Aragonite);
            self.shelf.take(Phase::Aragonite, n).map_err(err("invert"))?;
            self.shelf.add(Phase::Calcite, n).map_err(err("invert"))?;
            self.shelf_inverted = true;
        }
        let t_k = self.th.surface_k();
        let p_air = self.th.p_co2_bar() / 1.01325;
        let p_soil = p_air + set.soil_excess_atm();
        if self.cave.is_none() {
            let thick = thickness_m(&self.shelf, self.area_m2(Column::Shelf));
            if thick < set.cave_depth_m + 1.0 {
                return Ok(());
            }
            let conduit = Conduit::new(1.0e5, 0.02, 100.0, 141, 1.05);
            self.cave = Some(Cave::new(conduit, (top - set.cave_depth_m) * 100.0));
            self.cave_s0 = self.coast_subsidence_m();
        }
        let drip = Drip {
            ca: karst::drip_ca(t_k, p_soil, false, set.drip_saturation),
            v_drop_cm3: 0.1,
            interval_s: 30.0,
            film_cm: karst::FILM_CM,
            sites: set.drip_sites_per_m * 1.0e3,
        };
        let air = Air { t_k, p_co2_atm: p_air };
        let w = Water::closed(t_k, p_soil, 0.0);
        let mut cave = self.cave.take().expect("the cave");
        // Every state the step held, in years (the row reports them, not just
        // the last sub-step's).
        let mut held = [0.0f64; 3];
        let mut left = dt;
        while left > 1e-9 {
            let d = left.min(set.cave_dt_years);
            let sl = self.sea_level_at(self.t_years + (dt - left) + 0.5 * d);
            // The island sinks under its cave: the water table stands higher on
            // it by what the coast has sunk since the cave began.
            let wt_cm = (sl + set.water_table_above_sea_m + self.coast_subsidence_m() - self.cave_s0) * 100.0;
            let h = cave.step(&self.kin, &w, Drive::Head(5000.0), &drip, &air, wt_cm, d);
            held[match h {
                karst::Hydro::Flooded => 0,
                karst::Hydro::WaterTable => 1,
                karst::Hydro::Dry => 2,
            }] += d;
            left -= d;
        }
        let longest = if held[0] >= held[1] && held[0] >= held[2] {
            0
        } else if held[1] >= held[2] {
            1
        } else {
            2
        };
        let n_diss = cave.conduit.take_moles();
        let n_dep = cave.take_deposit_moles();
        // Move the calcite: from the limestone into the water (CO2 from the
        // air, water from the sea), and the drips' calcite on to the floor.
        let mut shelf = std::mem::replace(&mut self.shelf, Layer::new(Origin::Precipitated, 0));
        let mut spel = std::mem::replace(&mut self.speleothem, Layer::new(Origin::Precipitated, 0));
        let res = (|| -> R<()> {
            let take = (n_diss.max(0) + n_dep.max(0)).min(shelf.mol_of(Phase::Calcite));
            if take > 0 {
                let n_dis = n_diss.max(0).min(take);
                let n_dp = (take - n_dis).max(0).min(n_dep.max(0));
                // CO2(aq) + H2O + CaCO3 = Ca++ + 2 HCO3-
                let mut v = self.rain_vector(2 * take, take, 0)?;
                karst::move_calcite(&mut shelf, &mut v, take).map_err(err("dissolve calcite"))?;
                if n_dp > 0 {
                    // The drip lays n_dp of it again on the floor.
                    karst::move_calcite(&mut spel, &mut v, -n_dp).map_err(err("lay a speleothem"))?;
                }
                self.settle(&v)?;
            }
            if n_dep < 0 {
                let want = (-n_dep).min(spel.mol_of(Phase::Calcite));
                if want > 0 {
                    let mut v = self.rain_vector(2 * want, want, 0)?;
                    karst::move_calcite(&mut spel, &mut v, want).map_err(err("dissolve a speleothem"))?;
                    self.settle(&v)?;
                }
            }
            Ok(())
        })();
        self.shelf = shelf;
        self.speleothem = spel;
        self.speleothem.age_ka = self.age_ka();
        res?;
        row.cave = Some(CaveRow {
            hydro: ["flooded", "water table", "dry"][longest],
            held_years: held,
            flooded: held[0] > 0.0,
            max_aperture_cm: cave.conduit.a_cm.iter().cloned().fold(0.0, f64::max),
            dissolved_mol: cave.conduit.dissolved_mol,
            dry_years: cave.dry_years,
            stalagmite_cm: cave.stalagmite_cm,
            deposited_mol: cave.deposited_mol,
        });
        self.stalagmite_m = cave.stalagmite_cm / 100.0;
        self.cave = Some(cave);
        Ok(())
    }

    // -----------------------------------------------------------------------
    // The burial: the island column's heat and what it cooks
    // -----------------------------------------------------------------------

    /// The heat and pressure of the island column at `t_end` years: see the
    /// module doc, THE BURIAL. `None` with no island unit.
    pub fn burial(&self, t_end: f64) -> Option<Burial> {
        let area = self.area_m2(Column::Island);
        // Top first.
        let idx: Vec<usize> = (0..self.units.len()).rev().filter(|&i| self.units[i].column == Column::Island).collect();
        if idx.is_empty() {
            return None;
        }
        let water_m = (self.sea_level_at(t_end) - self.top_m).max(0.0);
        // judgment: no lapse rate (the column is the island's, not a summit's):
        // the thermostat's surface temperature; the sea floor's where the top
        // is under the sea (the deep sea's, or the air's if that is colder).
        let surface_k = if water_m > 0.0 { self.set.seafloor_k.min(self.th.surface_k()) } else { self.th.surface_k() };
        // The plate has aged since the volcano began to load it.
        let age_myr = self.set.plate_age_myr + t_end / 1.0e6;
        let n = idx.len();
        let layers: Vec<&Layer> = idx.iter().map(|&i| &self.units[i].layer).collect();
        let h: Vec<f64> = layers.iter().map(|l| thickness_m(l, area)).collect();
        let rho: Vec<f64> = layers.iter().map(|l| heat::bulk_density_kg_m3(l)).collect();
        // judgment: heat production as of now (0 Gyr): the island is the
        // world's present, and the run is millions of years.
        let a: Vec<f64> = layers.iter().map(|l| heat::layer_heat_w_per_m3(l, 0.0)).collect();
        let twins: Vec<Option<Layer>> = layers.iter().map(|l| if heat::conductivity(l, heat::T_REF_K).is_some() { None } else { norm_twin(l) }).collect();
        let k_of = |i: usize, t_k: f64| -> f64 {
            heat::conductivity(layers[i], t_k)
                .or_else(|| twins[i].as_ref().and_then(|t| heat::conductivity(t, t_k)))
                .map_or(K_BASALT_W_M_K, |c| c.k_w_m_k)
        };
        // Each layer's k at its own mean temperature, found by iterating as
        // `heat::geotherm_of` does (halved steps from 300 K).
        let mut temps = vec![heat::T_REF_K; n];
        let mut geo = None;
        for _ in 0..60 {
            let slabs: Vec<heat::Slab> = (0..n).map(|i| heat::Slab { thickness_m: h[i], k_w_m_k: k_of(i, temps[i]), a_w_m3: a[i] }).collect();
            let g = plate_geotherm(&slabs, surface_k, age_myr)?;
            let (mut moved, mut z) = (0.0f64, 0.0);
            for i in 0..n {
                let mean = 0.5 * (g.temperature_k(z) + g.temperature_k(z + h[i]));
                let next = 0.5 * (temps[i] + mean);
                moved = moved.max((next - temps[i]).abs());
                temps[i] = next;
                z += h[i];
            }
            geo = Some(g);
            if moved < 0.01 {
                break;
            }
        }
        let g = geo?;
        // The sea over the top, then the layers' own weight to each middle.
        let mut p_pa = RHO_SEA * self.gravity * water_m;
        let mut z = 0.0;
        let mut out = Vec::with_capacity(n);
        for i in 0..n {
            let mid = z + 0.5 * h[i];
            out.push(Buried { unit: idx[i], mid_m: mid, base_m: z + h[i], p_kbar: (p_pa + 0.5 * rho[i] * self.gravity * h[i]) / 1.0e8, t_k: g.temperature_k(mid) });
            p_pa += rho[i] * self.gravity * h[i];
            z += h[i];
        }
        Some(Burial { layers: out, surface_k, plate_age_myr: age_myr, pile_m: z, q_surface_w_m2: g.q_surface(), q_foot_w_m2: g.foot.2, t_foot_k: g.foot.1 })
    }

    /// Heat the island column and recrystallise the units its heat has
    /// carried past the threshold (`Settings::meta_min_t_c`, `meta_min_p_kbar`),
    /// and past their last recrystallisation by a (P, T) bucket. The free H2O
    /// and CO2 a new assemblage cannot hold leave the layer into the book's
    /// own reservoirs (`cook`).
    fn metamorphose_buried(&mut self, t_end: f64, row: &mut Row) -> R<()> {
        if !self.set.burial {
            return Ok(());
        }
        let Some(b) = self.burial(t_end) else { return Ok(()) };
        let fold = |f: &dyn Fn(&Buried) -> f64| b.layers.iter().map(f).fold(f64::NEG_INFINITY, f64::max);
        row.burial = BurialRow {
            on: true,
            surface_k: b.surface_k,
            plate_age_myr: b.plate_age_myr,
            layers: b.layers.len(),
            pile_m: b.pile_m,
            q_surface_mw_m2: b.q_surface_w_m2 * 1.0e3,
            q_foot_mw_m2: b.q_foot_w_m2 * 1.0e3,
            t_foot_c: b.t_foot_k - 273.15,
            max_depth_m: fold(&|l| l.mid_m),
            max_p_kbar: fold(&|l| l.p_kbar),
            max_t_c: fold(&|l| l.t_k - 273.15),
            ..Default::default()
        };
        let emerged = self.top_m > self.sea_level_at(t_end);
        let (dp, dt) = (self.set.meta_bucket_kbar, self.set.meta_bucket_k);
        for lay in &b.layers {
            let t_c = lay.t_k - 273.15;
            // A wet unit (palagonitised glass, hyaloclastite) from the low
            // threshold; a dry crystalline one only from `meta_dry_min_t_c`, at
            // any pressure. Its class is the one it was first cooked in.
            let u = &self.units[lay.unit];
            let wet = u.meta.as_ref().map_or_else(|| water_wt(&u.layer) >= self.set.meta_wet_h2o_wt, |m| m.wet);
            let hot = if wet { t_c >= self.set.meta_min_t_c || lay.p_kbar >= self.set.meta_min_p_kbar } else { t_c >= self.set.meta_dry_min_t_c };
            if !hot {
                continue;
            }
            row.burial.hot_layers += 1;
            let bucket = (floor(lay.p_kbar / dp) as i64, floor(lay.t_k / dt) as i64);
            let risen = |last: Option<(i64, i64)>| last.map_or(true, |b0| bucket.0 > b0.0 || bucket.1 > b0.1);
            if risen(u.meta.as_ref().map(|m| m.bucket)) && risen(u.no_assemblage) {
                self.cook(lay, bucket, wet, emerged, row)?;
            }
        }
        row.burial.metamorphosed = self.units.iter().filter(|u| u.meta.is_some()).count();
        Ok(())
    }

    /// Recrystallise one unit at its (P, T) (`thermo::metamorphose`). What
    /// the assemblage cannot hold of H2O goes to the sea (the water leaves
    /// upward through the pile); of CO2, to the sea while the island is
    /// submarine, else to the world's air: whole moles each, so the book is
    /// exact. judgment: closed to everything else (no seawater or meteoric
    /// water is fed to the rock: it reacts with the volatiles it holds).
    fn cook(&mut self, lay: &Buried, bucket: (i64, i64), wet: bool, emerged: bool, row: &mut Row) -> R<()> {
        let step = self.step_no;
        let (proto, cia0, prev) = {
            let u = &self.units[lay.unit];
            match &u.meta {
                Some(m) => (m.protolith.clone(), m.cia0, (m.runs, m.h2o_released_mol, m.co2_released_mol)),
                None => (protolith(&u.layer, u.kind, u.parent), weather::cia(&u.layer), (0, 0, 0)),
            }
        };
        let mut layer = self.units[lay.unit].layer.clone();
        // Held out below their published fields (see `Settings::meta_wo_min_t_c`).
        let mut held_out: Vec<Phase> = Vec::new();
        if lay.t_k - 273.15 < self.set.meta_wo_min_t_c {
            held_out.push(Phase::Wollastonite);
        }
        if lay.p_kbar < self.set.meta_jd_min_p_kbar {
            held_out.push(Phase::Jadeite);
        }
        let m = match thermo::metamorphose_without(&mut layer, lay.p_kbar, lay.t_k, &held_out) {
            Ok(m) => m,
            Err(thermo::ThermoError::Infeasible) => {
                // The dataset has no assemblage for this bulk without them (a
                // silica-poor dry flow: ds62's nepheline, larnite and gehlenite
                // are not candidates): the unit stays as it was.
                self.units[lay.unit].no_assemblage = Some(bucket);
                row.burial.no_assemblage += 1;
                return Ok(());
            }
            Err(e) => return Err(format!("metamorphose: {e}")),
        };
        let (w, c) = (m.fluid_h2o, m.fluid_co2);
        debug_assert_eq!(layer.pore_water, w);
        layer.pore_water = 0;
        layer.solutes[el(El::C)] -= c;
        layer.solutes[el(El::O)] -= 2 * c;
        layer.check().map_err(err("a recrystallised unit"))?;
        add_to(&mut self.sea, el(El::H), 2 * w as i128)?;
        add_to(&mut self.sea, el(El::O), w as i128)?;
        if c > 0 {
            if emerged {
                self.world[el(El::C)] += c as i128;
                self.world[el(El::O)] += 2 * c as i128;
            } else {
                add_to(&mut self.sea, el(El::C), c as i128)?;
                add_to(&mut self.sea, el(El::O), 2 * c as i128)?;
            }
        }
        let u = &mut self.units[lay.unit];
        u.layer = layer;
        u.rind = Rind::default();
        u.meta = Some(Meta {
            p_kbar: lay.p_kbar,
            t_k: lay.t_k,
            depth_m: lay.mid_m,
            bucket,
            step,
            runs: prev.0 + 1,
            wet,
            protolith: proto,
            cia0,
            h2o_released_mol: prev.1 + w,
            co2_released_mol: prev.2 + c,
        });
        row.burial.runs += 1;
        row.burial.h2o_to_sea_mol += w as i128;
        row.burial.co2_released_mol += c as i128;
        Ok(())
    }

    // -----------------------------------------------------------------------
    // Reports
    // -----------------------------------------------------------------------

    fn report_unit(&self, layer: &Layer, rind: Option<&Rind>, kind: Kind, column: Column, step: usize, parent: &str, meta: Option<&Meta>) -> UnitReport {
        let area = self.area_m2(column);
        // Volcanic rock is analysed anhydrous (as TAS wants it); a carbonate or
        // a salt keeps its CO2 and H2O, normalised to 100.
        let sediment = matches!(kind, Kind::Limestone | Kind::Speleothem | Kind::Evaporite);
        let ox = if sediment {
            let raw = layer.oxides();
            let t = raw.total();
            let mut o = raw;
            if t > 0.0 {
                for v in o.0.iter_mut() {
                    *v *= 100.0 / t;
                }
            }
            o
        } else {
            layer.oxides().anhydrous()
        };
        let mut oxides: Vec<(&'static str, f64)> = Vec::new();
        for o in super::oxide::OXES {
            let w = ox.get(o);
            if w > 0.05 {
                oxides.push((o.name(), w));
            }
        }
        let total_mol: f64 = layer.phases.iter().map(|p| p.1 as f64).sum();
        let mut phases: Vec<(&'static str, f64)> =
            layer.phases.iter().map(|&(p, n)| (super::phase::name(p), n as f64 / total_mol.max(1.0) * 100.0)).collect();
        phases.sort_by(|a, b| b.1.partial_cmp(&a.1).unwrap_or(std::cmp::Ordering::Equal));
        phases.truncate(6);
        // A recrystallised unit has no glass for a rind: its protolith's.
        let rind = if meta.is_some() { None } else { rind };
        let gel_share = rind.and_then(|r| {
            let g = layer.glass?;
            let si = g.el[el(El::Si)] as f64;
            if si > 0.0 { Some((r.gel.el[el(El::Si)] + r.mature.el[el(El::Si)]) as f64 / si) } else { None }
        });
        let facies = meta.map(|m| facies_of(layer, m.p_kbar, m.t_k - 273.15));
        let nm = if let (Some(m), Some((f, index))) = (meta, &facies) {
            // "greenschist (clinochlore + albite + epidote) after hawaiite pillow lava"
            format!("{f} ({}) after {}", assemblage_label(layer, index), m.protolith)
        } else {
        match kind {
            Kind::Cumulate => {
                let fo = layer.mol_of(Phase::Forsterite) as f64;
                let fa = layer.mol_of(Phase::Fayalite) as f64;
                // IUGS: more than 90% olivine is dunite.
                let all: f64 = layer.phases.iter().map(|p| p.1 as f64).sum::<f64>().max(1.0);
                let rock = if (fo + fa) / all > 0.9 { "dunite" } else { "olivine cumulate" };
                format!("olivine cumulate ({rock}), Fo{:.0}", 100.0 * fo / (fo + fa).max(1.0))
            }
            Kind::Submarine => {
                let rock = if parent.is_empty() { ox_name(&ox) } else { parent };
                let tex = quench::texture(layer).map_or("", |t| match t {
                    quench::Texture::Pillow => "pillow lava",
                    quench::Texture::Hyaloclastite => "hyaloclastite",
                });
                match gel_share {
                    Some(s) if s > 0.005 => format!("{rock} {tex}, palagonitised {:.0}%", 100.0 * s),
                    _ => format!("{rock} {tex}"),
                }
            }
            Kind::Land => format!("{} lava flow", if parent.is_empty() { ox_name(&ox) } else { parent }),
            Kind::Regolith => {
                let rock = if parent.is_empty() { ox_name(&ox) } else { parent };
                match weather::cia(layer) {
                    Some(c) => format!("{rock} regolith (CIA {c:.0})"),
                    None => "regolith".to_string(),
                }
            }
            Kind::Limestone => {
                let rock = if layer.mol_of(Phase::Calcite) >= layer.mol_of(Phase::Aragonite) { "limestone (calcite)" } else { "aragonite reef limestone" };
                match self.reef_rows.last().map(|r| r.stage) {
                    Some(st) if st != Stage::NoReef => format!("{rock}, {}", st.label()),
                    _ => rock.to_string(),
                }
            }
            Kind::Ore => "massive sulphide".to_string(),
            Kind::Speleothem => "speleothem (calcite)".to_string(),
            Kind::Evaporite => {
                let names: Vec<&str> = phases.iter().take(3).map(|p| p.0).collect();
                format!("evaporite ({})", names.join(" + "))
            }
        }
        };
        let metamorphic = meta.zip(facies).map(|(m, (f, _))| MetaReport {
            p_kbar: m.p_kbar,
            t_c: m.t_k - 273.15,
            depth_m: m.depth_m,
            facies: f,
            protolith: m.protolith.clone(),
            wet: m.wet,
            runs: m.runs,
            step: m.step,
            h2o_released_mol: m.h2o_released_mol,
            co2_released_mol: m.co2_released_mol,
        });
        UnitReport {
            column: column.label(),
            kind: kind.label(),
            name: nm,
            origin: origin_label(layer.origin),
            step,
            age_ka: layer.age_ka,
            thickness_m: thickness_m(layer, area),
            mass_t: layer.mass_g() / 1.0e6,
            oxides,
            phases,
            cia: meta.map_or_else(|| weather::cia(layer), |m| m.cia0),
            palagonite_share: gel_share,
            grade: None,
            burial: None,
            metamorphic,
            minerals: layer.phases.iter().filter(|p| p.1 > 0).map(|&(p, _)| super::phase::name(p)).collect(),
            h2o_wt: water_wt(layer),
        }
    }

    /// The sulphide mound as a stratum, named from the minerals that make up
    /// more than 2 % of its mass.
    fn report_mound(&self) -> UnitReport {
        let o = self.mound_numbers();
        let mol = |m: Precip| -> i64 {
            match m {
                Precip::Anhydrite => self.mound.mol_of(Phase::Anhydrite),
                Precip::Pyrrhotite => self.mound.mol_of(Phase::Pyrrhotite),
                Precip::Sphalerite => self.mound_sph,
                Precip::Chalcopyrite => self.mound_cp,
            }
        };
        let total_mass: f64 = ore::PRECIPS.iter().map(|&m| mol(m) as f64 * m.molar_mass()).sum();
        let total_mol: f64 = ore::PRECIPS.iter().map(|&m| mol(m) as f64).sum();
        let mut by_mass: Vec<(Precip, f64)> = ore::PRECIPS.iter().map(|&m| (m, mol(m) as f64 * m.molar_mass() / total_mass.max(1.0))).collect();
        by_mass.sort_by(|a, b| b.1.partial_cmp(&a.1).unwrap_or(std::cmp::Ordering::Equal));
        let names: Vec<&str> = by_mass.iter().filter(|(_, w)| *w > 0.02).map(|(m, _)| m.name()).collect();
        let phases: Vec<(&'static str, f64)> = by_mass.iter().filter(|(m, _)| mol(*m) > 0).map(|(m, _)| (m.name(), mol(*m) as f64 / total_mol.max(1.0) * 100.0)).collect();
        let wt = |n: f64, aw: f64| 100.0 * n * aw / total_mass.max(1.0);
        let fe = (mol(Precip::Pyrrhotite) + mol(Precip::Chalcopyrite)) as f64;
        let s = (mol(Precip::Pyrrhotite) + mol(Precip::Sphalerite) + 2 * mol(Precip::Chalcopyrite) + mol(Precip::Anhydrite)) as f64;
        let elements = vec![
            ("Fe", wt(fe, super::oxide::aw::FE)),
            ("S", wt(s, super::oxide::aw::S)),
            ("Zn", wt(mol(Precip::Sphalerite) as f64, ore::AW_ZN)),
            ("Cu", wt(mol(Precip::Chalcopyrite) as f64, ore::AW_CU)),
            ("Ca", wt(mol(Precip::Anhydrite) as f64, super::oxide::aw::CA)),
        ];
        UnitReport {
            column: Column::Island.label(),
            kind: Kind::Ore.label(),
            name: format!("massive sulphide ({})", names.join(" + ")),
            origin: origin_label(self.mound.origin),
            step: self.mound_step.unwrap_or(0),
            age_ka: self.mound.age_ka,
            thickness_m: o.thickness_m,
            mass_t: o.mound_t,
            oxides: elements.into_iter().filter(|e| e.1 > 0.0).collect(),
            phases,
            cia: None,
            palagonite_share: None,
            grade: Some((o.cu_wt, o.zn_wt)),
            burial: None,
            metamorphic: None,
            minerals: ore::PRECIPS.iter().filter(|&&m| mol(m) > 0).map(|m| m.name()).collect(),
            h2o_wt: 0.0,
        }
    }

    /// The strata as they stand, bottom first in each column. Adjacent units
    /// of one kind laid in the same step (a flow's weathered slices) are one
    /// unit here, their moles added.
    pub fn strata(&self) -> Vec<UnitReport> {
        let mut v = Vec::new();
        if !self.cumulate.phases.is_empty() {
            v.push(self.report_unit(&self.cumulate, None, Kind::Cumulate, Column::Island, 0, "", None));
        }
        let burial = if self.set.burial { self.burial(self.t_years) } else { None };
        let mut k = 0;
        while k < self.units.len() {
            let u = &self.units[k];
            let mut layer = u.layer.clone();
            let mut j = k + 1;
            while j < self.units.len()
                && self.units[j].kind == u.kind
                && self.units[j].column == u.column
                && self.units[j].step == u.step
                && u.kind == Kind::Regolith
                && self.units[j].meta.is_some() == u.meta.is_some()
            {
                let o = &self.units[j].layer;
                for &(p, n) in &o.phases {
                    layer.add(p, n).expect("whole moles");
                }
                if let Some(g) = &o.glass {
                    layer.add_glass(g).expect("a legal glass");
                }
                layer.pore_water += o.pore_water;
                for i in 0..N_EL {
                    layer.solutes[i] += o.solutes[i];
                }
                j += 1;
            }
            let mut r = self.report_unit(&layer, Some(&u.rind), u.kind, u.column, u.step, u.parent, u.meta.as_ref());
            // Where the unit lies now: the first of a merged run of slices.
            r.burial = burial.as_ref().and_then(|b| b.layers.iter().find(|l| l.unit == k)).map(|l| (l.mid_m, l.p_kbar, l.t_k - 273.15));
            v.push(r);
            k = j;
        }
        if self.mound_step.is_some() {
            v.push(self.report_mound());
        }
        if !self.shelf.phases.is_empty() {
            v.push(self.report_unit(&self.shelf, None, Kind::Limestone, Column::Shelf, 0, "", None));
        }
        if !self.speleothem.phases.is_empty() {
            // A speleothem is a few stalagmites, not a sheet: its thickness is the
            // height of one at a drip site.
            let mut r = self.report_unit(&self.speleothem, None, Kind::Speleothem, Column::Shelf, 0, "", None);
            r.thickness_m = self.stalagmite_m;
            v.push(r);
        }
        v
    }
}

fn origin_label(o: Origin) -> &'static str {
    match o {
        Origin::Erupted => "erupted",
        Origin::Quenched => "quenched",
        Origin::Intruded => "intruded",
        Origin::Clastic => "clastic",
        Origin::Precipitated => "precipitated",
        Origin::Evaporated => "evaporated",
        Origin::Biogenic => "biogenic",
        Origin::Altered => "altered",
        Origin::Metamorphosed => "metamorphosed",
        Origin::Residual => "residual",
    }
}

// ---------------------------------------------------------------------------
// The run
// ---------------------------------------------------------------------------

/// Run the chain on `seed` for `years` in steps of `dt_years`.
pub fn run(seed: u32, years: f64, dt_years: f64, set: &Settings) -> Ledger {
    let n = floor(years / dt_years + 0.5).max(1.0) as usize;
    let dt = years / n as f64;
    run_steps(seed, &vec![dt; n], set)
}

/// Run the chain through a schedule of `(years, step)` stretches: each stretch
/// is cut into a whole number of equal steps near `step`; every step must be
/// a whole number of the shortest.
pub fn run_schedule(seed: u32, schedule: &[(f64, f64)], set: &Settings) -> Ledger {
    let mut dts: Vec<f64> = Vec::new();
    for &(years, step) in schedule {
        let n = floor(years / step + 0.5).max(1.0) as usize;
        dts.extend(std::iter::repeat(years / n as f64).take(n));
    }
    run_steps(seed, &dts, set)
}

/// The long history of `seed` (`Settings::long_run`, `LONG_SCHEDULE`): the
/// volcano builds its shield, is carried off the plume, sinks, and its reef
/// grows into an atoll.
pub fn run_long(seed: u32) -> Ledger {
    run_schedule(seed, &LONG_SCHEDULE, &Settings::long_run())
}

fn run_steps(seed: u32, dts: &[f64], set: &Settings) -> Ledger {
    let years: f64 = dts.iter().sum();
    let mut led = Ledger {
        seed,
        years,
        dt_years: dts.first().copied().unwrap_or(0.0),
        settings: set.clone(),
        t_p_c: 0.0,
        f_melt: 0.0,
        primary: "",
        primary_oxides: Vec::new(),
        lava_oxides: Vec::new(),
        rows: Vec::new(),
        floor_depth0_m: 0.0,
        te_m: 0.0,
        book0: [0; N_EL],
        book1: [0; N_EL],
        units: Vec::new(),
        sea0: SeaRow::default(),
        sea1: SeaRow::default(),
        steady_p_ppm: f64::NAN,
        steady_t_k: f64::NAN,
        bench: Vec::new(),
        totals: Vec::new(),
        tubes: Vec::new(),
        tubes_made: 0.0,
        tubes_filled: 0.0,
        tubes_unroofed: 0.0,
        tubes_peak: Vec::new(),
        tubes_peak_step: 0,
        error: None,
    };
    let mut isl = match Island::new_scheduled(seed, dts, set) {
        Ok(i) => i,
        Err(e) => {
            led.error = Some(e);
            return led;
        }
    };
    led.t_p_c = isl.t_p_c;
    led.f_melt = isl.f_melt;
    led.primary = isl.primary_name;
    led.lava_oxides = oxide_table(&isl.lava_ox);
    led.primary_oxides = oxide_table(&isl.pooled.melt_oxides());
    led.floor_depth0_m = isl.floor_depth0_m;
    led.te_m = flex::elastic_thickness_m(isl.fs.cooling, isl.fs.age_myr);
    led.book0 = isl.book0.el;
    led.sea0 = isl.sea_row();
    if let Some(s) = isl.th.steady_state() {
        led.steady_p_ppm = s.p_co2_bar / P0_BAR * 320.0;
        led.steady_t_k = s.t_k;
    }
    let mut peak = 0.0f64;
    for &dt in dts {
        match isl.step(dt) {
            Ok(r) => {
                let held: f64 = isl.tubes.iter().map(|t| t.count).sum();
                if held > peak {
                    peak = held;
                    led.tubes_peak = isl.tubes.clone();
                    led.tubes_peak_step = r.step;
                }
                led.rows.push(r)
            }
            Err(e) => {
                led.error = Some(e);
                break;
            }
        }
    }
    led.book1 = isl.book().map_or([0; N_EL], |b| b.el);
    led.sea1 = isl.sea_row();
    led.units = isl.strata();
    led.tubes = isl.tubes.clone();
    led.tubes_made = isl.tubes_made;
    led.tubes_filled = isl.tubes_filled;
    led.tubes_unroofed = isl.tubes_unroofed;
    benchmarks(&isl, &mut led);
    totals(&isl, &mut led);
    led
}

/// Sums over the run: the carbon the island moved, and what it laid.
fn totals(isl: &Island, led: &mut Ledger) {
    let sum = |f: &dyn Fn(&Row) -> f64| led.rows.iter().map(f).sum::<f64>();
    let erupted = sum(&|r| r.co2_erupted_mol as f64);
    let to_air = sum(&|r| r.co2_to_air_mol as f64);
    let weathering = sum(&|r| r.river.map_or(0.0, |v| v.co2_used_mol));
    let shelf = sum(&|r| r.shelf_laid_mol as f64);
    let erupted_km3 = sum(&|r| r.erupted_km3);
    let spel = led.rows.last().and_then(|r| r.cave).map_or(0.0, |c| c.deposited_mol);
    let net_c = led.rows.last().map_or(0.0, |r| r.world_c_mol as f64);
    let t = vec![
        ("erupted_km3", erupted_km3),
        ("co2_degassed_mol", erupted),
        ("co2_to_air_mol", to_air),
        ("weathering_co2_uptake_mol", weathering),
        ("shelf_caco3_mol", shelf),
        ("speleothem_caco3_mol", spel),
        ("net_carbon_to_world_air_mol", net_c),
        ("thermostat_surface_carbon_mol", isl.th.surface_c_mol() as f64),
        ("top_peak_m", led.rows.iter().map(|r| r.top_m).fold(f64::NEG_INFINITY, f64::max)),
        ("top_end_m", led.rows.last().map_or(0.0, |r| r.top_m)),
        ("coast_subsidence_m", led.rows.last().map_or(0.0, |r| r.subsidence_m)),
        ("centre_sag_m", led.rows.last().map_or(0.0, |r| r.sag_centre_m)),
        ("mound_t", led.rows.last().map_or(0.0, |r| r.ore.mound_t)),
        ("cu_from_rock_mol", isl.cu_rock as f64),
        ("cu_to_plume_mol", isl.cu_plume as f64),
        ("cu_in_mound_mol", isl.mound_cp as f64),
        ("zn_from_rock_mol", isl.zn_rock as f64),
        ("zn_to_plume_mol", isl.zn_plume as f64),
        ("zn_in_mound_mol", isl.mound_sph as f64),
    ];
    led.totals = t;
}

fn push_bench(led: &mut Ledger, label: &str, model: f64, low: f64, high: f64, unit: &'static str, source: &'static str) {
    led.bench.push(Bench { label: label.to_string(), model, low, high, unit, source, inside: model >= low && model <= high });
}

/// The chain's benchmarks, each against what its source prints.
fn benchmarks(isl: &Island, led: &mut Ledger) {
    // River chemistry vs Oahu (USGS WDR HI-97-1, Dec/Jan/Jun grabs at eight
    // stations) and Hawaii's mean (Dessert 2003 Table 1).
    let rivers: Vec<River> = led.rows.iter().filter_map(|r| r.river).filter(|r| !r.refused && r.water_kg > 0.0).collect();
    if !rivers.is_empty() {
        let mean = |f: &dyn Fn(&River) -> f64| rivers.iter().map(f).sum::<f64>() / rivers.len() as f64;
        push_bench(led, "river Ca", mean(&|r| r.ca_mg_l), 8.1, 31.0, "mg/L", "USGS WDR HI-97-1, 8 Oahu stations");
        push_bench(led, "river Mg", mean(&|r| r.mg_mg_l), 5.3, 22.0, "mg/L", "USGS WDR HI-97-1, 8 Oahu stations");
        push_bench(led, "river Na", mean(&|r| r.na_mg_l), 11.0, 48.0, "mg/L", "USGS WDR HI-97-1 (includes sea salt)");
        push_bench(led, "river K", mean(&|r| r.k_mg_l), 0.8, 2.0, "mg/L", "USGS WDR HI-97-1, 8 Oahu stations");
        push_bench(led, "river SiO2", mean(&|r| r.sio2_mg_l), 17.0, 30.0, "mg/L", "USGS WDR HI-97-1, 8 Oahu stations");
        push_bench(led, "river alkalinity", mean(&|r| r.alk_mg_l_caco3), 47.0, 104.0, "mg/L CaCO3", "USGS WDR HI-97-1, 8 Oahu stations");
        push_bench(led, "river HCO3", mean(&|r| r.hco3_umol_l), 100.0, 1500.0, "umol/L", "Dessert 2003 Table 1: Hawaii 407 (x0.25 to x3.7)");
        push_bench(led, "river CO2 uptake", mean(&|r| r.co2_mol_km2_yr), 0.2e6, 2.0e6, "mol/km2/yr", "Dessert 2003 Table 1: Hawaii 0.66e6 (x0.3 to x3)");
    }
    // Shelf carbonate vs Milliman & Droxler 1995 Table 1 and the platform
    // rates of the SEPM Strata page (carbonate-accumulation.md 1, 6).
    let growing = led.rows.iter().filter(|r| r.shelf_laid_mol > 0).count() as f64;
    let laid: f64 = led.rows.iter().map(|r| r.shelf_laid_mol as f64).sum();
    if growing > 0.0 {
        let years = growing * led.dt_years;
        let mol_m2_yr = laid / (isl.set.shelf_km2 * 1.0e6) / years;
        push_bench(
            led,
            "shelf CaCO3 accumulation",
            mol_m2_yr * 100.0869,
            20.0,
            1500.0,
            "g/m2/yr",
            "Milliman & Droxler 1995 Table 1: carbonate shelves 20-100, banks/bays 500, reefs 1500",
        );
        let v_m3_per_mol = molar_volume(Phase::Aragonite).unwrap_or(34.15) * 1.0e-6;
        let m_per_kyr = mol_m2_yr * v_m3_per_mol / (1.0 - isl.set.shelf_porosity_pm as f64 / 1000.0) * 1000.0;
        push_bench(led, "shelf thickness rate", m_per_kyr, 0.2, 6.0, "m/kyr", "SEPM Strata: lagoon 0.2-0.4, modern platform 0.5-1.5, reef front to 6");
    }
    // The climate vs the thermostat's own steady state for this world.
    if let Some(last) = led.rows.last() {
        let (p, t) = (last.p_co2_ppm, last.t_k);
        let (sp, st) = (led.steady_p_ppm, led.steady_t_k);
        push_bench(led, "air CO2 at the end", p, 0.85 * sp, 1.15 * sp, "ppm", "climate.rs thermostat steady state, +-15%");
        push_bench(led, "surface T at the end", t, st - 2.0, st + 2.0, "K", "climate.rs thermostat steady state, +-2 K");
    }
    // The plume: its T_P and melt fraction vs Herzberg's Hawaii.
    push_bench(led, "plume T_P", led.t_p_c, 1526.0, 1550.0, "C", "Herzberg & Asimow Mauna Kea 1526 C (AFM) to Herzberg et al. 2007 Hawaii 1550 C");
    push_bench(led, "melt fraction F", led.f_melt, 0.137, 0.167, "", "primary-melt.md: Katz isentrope at Herzberg's T_P gives 0.137-0.167; Herzberg's F 0.163");
    // The first named lava.
    let first = led.rows.iter().find(|r| r.erupted_km3 > 0.0).map_or("", |r| r.lava);
    let ok = matches!(first, "basalt" | "hawaiite");
    led.bench.push(Bench {
        label: format!("first named lava: {first}"),
        model: if ok { 1.0 } else { 0.0 },
        low: 1.0,
        high: 1.0,
        unit: "basalt or hawaiite",
        source: "mantle__tests: seed 22 on the Sossi disc, T_P 1526 C: primary basalt, lava hawaiite",
        inside: ok,
    });
    sinking_benchmarks(isl, led);
    ore_benchmarks(led);
    burial_benchmarks(led);
    tube_benchmarks(isl, led);
}

/// The lava tubes' benchmarks (tube.rs: each against what its source prints; printed, a miss is not asserted), and the chain's own:
/// the tubes the island holds, dry and flooded.
fn tube_benchmarks(isl: &Island, led: &mut Ledger) {
    if !isl.set.tubes.on {
        return;
    }
    for b in tube::benchmarks(&isl.set.tubes, isl.gravity) {
        led.bench.push(Bench { label: format!("tube: {}", b.label), model: b.model, low: b.low, high: b.high, unit: b.unit, source: b.source, inside: b.inside });
    }
}

/// The deepest island layer's temperature against the zeolite facies' onset
/// (metamorphic-facies.md, Wikipedia's "Zeolite facies": "approximately 50 -
/// 150 C and some burial is required, usually 1 - 5 km"): only for a layer
/// buried 1-5 km. No source read gives an ocean-island pile's sequence with
/// depth (Surtsey's cores are 47-140 C glass alteration in palagonite.md; no
/// zeolite-to-greenschist depth sequence), so that sequence is printed by the
/// tests, not benchmarked.
fn burial_benchmarks(led: &mut Ledger) {
    let deepest = led.units.iter().filter(|u| u.column == "island").filter_map(|u| u.burial).max_by(|a, b| a.0.partial_cmp(&b.0).unwrap_or(std::cmp::Ordering::Equal));
    if let Some((depth, _p, t_c)) = deepest {
        if (1000.0..=5000.0).contains(&depth) {
            push_bench(
                led,
                "burial T at the deepest layer",
                t_c,
                50.0,
                150.0,
                "C",
                "metamorphic-facies.md (Wikipedia 'Zeolite facies'): starts at about 50-150 C with 1-5 km of burial; the layer lies 1-5 km down",
            );
        }
    }
}

/// The sinking and the reef against Moore 1987 (hawaii-subsidence.md 1f) and
/// the Hawaiian chain's reefs (reef-growth.md 1a).
fn sinking_benchmarks(isl: &Island, led: &mut Ledger) {
    // Rates at the centre while the volcano is loaded: submarine (the load all
    // under the sea) and subaerial (all above). Moore p. 99: 4 and 12 mm/yr
    // from the slope of the M-discontinuity at the volcanic front.
    let mean_rate = |rows: &[&Row]| -> Option<f64> {
        let years: f64 = rows.iter().map(|r| r.dt_years).sum();
        (years > 0.0).then(|| rows.iter().map(|r| r.centre_rate_mm_yr * r.dt_years).sum::<f64>() / years)
    };
    let loaded: Vec<&Row> = led.rows.iter().filter(|r| r.erupted_km3 > 0.0 && r.erupt_share >= 0.5).collect();
    let sub: Vec<&Row> = loaded.iter().copied().filter(|r| r.load_sea_share >= 0.99).collect();
    let air: Vec<&Row> = loaded.iter().copied().filter(|r| r.load_sea_share <= 0.01).collect();
    let (v_sub, v_air) = (mean_rate(&sub), mean_rate(&air));
    if let Some(v) = v_sub {
        push_bench(led, "subsidence rate, submarine load", v, 2.0, 6.0, "mm/yr", "Moore 1987 p. 99: 4 mm/yr (band is x0.5 to x1.5, this chain's)");
    }
    if let Some(v) = v_air {
        push_bench(led, "subsidence rate, subaerial load", v, 6.0, 18.0, "mm/yr", "Moore 1987 p. 99: 12 mm/yr (band x0.5 to x1.5, this chain's)");
    }
    // The pile the sinking offsets: Moore's one-half to two-thirds, p. 99.
    if let Some(top) = led.rows.iter().max_by(|a, b| a.top_m.partial_cmp(&b.top_m).unwrap_or(std::cmp::Ordering::Equal)) {
        if top.built_m > 0.0 {
            push_bench(led, "upbuilding offset by sinking", top.sag_centre_m / top.built_m, 0.5, 2.0 / 3.0, "share", "Moore 1987 pp. 88, 99: one-half to two-thirds of the upbuilding");
        }
    }
    // The sinking since the volcano reached the sea: Moore's 2-4 km (p. 99).
    if let Some(e) = led.rows.iter().position(|r| r.emerged) {
        let at = led.rows[e].sag_centre_m;
        let max = led.rows.iter().map(|r| r.sag_centre_m).fold(0.0, f64::max);
        push_bench(led, "sinking since reaching the sea", (max - at) / 1000.0, 2.0, 4.0, "km", "Moore 1987 p. 99: volcanoes have subsided 2-4 km since reaching the sea surface");
    }
    // Whether and when an atoll forms: the chain's French Frigate Shoals (the
    // youngest true barrier reef, 11.7 +- 0.4 Myr) to Midway (almost 28 Myr),
    // Grigg 1983 p. 8 (reef-growth.md 1a).
    let atoll = led.rows.iter().find(|r| r.reef_stage == Some(Stage::Atoll)).map(|r| r.t_years / 1.0e6);
    push_bench(led, "atoll forms after", atoll.unwrap_or(f64::NAN), 11.3, 28.0, "Myr", "Grigg 1983 p. 8: barrier reef at French Frigate Shoals 11.7 Myr, atoll at Midway ~28 Myr (4 km volcanoes, eroded); a Big-Island shield of 1 Myr here gives 29 Myr");
    // The reef's own accretion, peak step: Grigg 1982's Table 14.4 (Rooney et
    // al. 2008, reef-growth.md 1b): Kure 0.3 to Hawaii 15 kg CaCO3/m2/yr.
    let area = isl.set.shelf_km2 * 1.0e6;
    let peak = led.rows.iter().map(|r| r.shelf_laid_mol as f64 * 100.0869 / area / r.dt_years).fold(0.0, f64::max);
    if peak > 0.0 {
        push_bench(led, "reef CaCO3 accretion, peak step", peak, 300.0, 15_500.0, "g/m2/yr", "Grigg 1982 Table 14.4 via Rooney et al. 2008: reef accretion Kure 0.3 to Hawaii 15 kg/m2/yr (two digits: to 15.5)");
    }
    let drowned = led.rows.iter().any(|r| r.reef_stage == Some(Stage::Drowned));
    led.bench.push(Bench {
        label: format!("reef drowned: {}", if drowned { "yes" } else { "no" }),
        model: if drowned { 1.0 } else { 0.0 },
        low: 0.0,
        high: 0.0,
        unit: "1 = drowned",
        source: "Hawaii's coral-only accretion (10.6 mm/yr, Grigg 1982 via Rooney 2008) outruns a sinking of a few mm/yr: reefs there drown only northward of the Darwin Point (29 N)",
        inside: !drowned,
    });
}

/// The mound's grades against the VMS deposits the USGS model quotes
/// (vms.md): Cu 1.0-6.0 wt% (Kizilkaya, Boliden, Tsuchihata 1.0-1.4; TAG 2;
/// Undu 6), Zn 1.5-7 wt% (Kizilkaya 1.5, Undu 7).
fn ore_benchmarks(led: &mut Ledger) {
    let Some(&OreRow { sulphide_t, cu_wt, zn_wt, .. }) = led.rows.last().map(|r| &r.ore) else { return };
    if sulphide_t > 0.0 {
        push_bench(led, "ore grade Cu", cu_wt, 1.0, 6.0, "wt%", "vms.md: USGS SIR 2010-5070-C Table 14-1, Cu 1.0-6.0% (sulphide basis)");
        push_bench(led, "ore grade Zn", zn_wt, 1.5, 7.0, "wt%", "vms.md: USGS SIR 2010-5070-C Table 14-1, Zn 1.5-7% (sulphide basis)");
    }
}

// ---------------------------------------------------------------------------
// JSON
// ---------------------------------------------------------------------------

fn js(s: &str) -> String {
    let mut o = String::with_capacity(s.len() + 2);
    o.push('"');
    for c in s.chars() {
        match c {
            '"' => o.push_str("\\\""),
            '\\' => o.push_str("\\\\"),
            '\n' => o.push_str("\\n"),
            c if (c as u32) < 0x20 => {
                let _ = write!(o, "\\u{:04x}", c as u32);
            }
            c => o.push(c),
        }
    }
    o.push('"');
    o
}

fn jn(x: f64) -> String {
    if !x.is_finite() {
        "null".to_string()
    } else if x == floor(x) && x.abs() < 1.0e15 {
        format!("{}", x as i64)
    } else {
        format!("{x:.6e}")
    }
}

fn jpairs(v: &[(&'static str, f64)]) -> String {
    let parts: Vec<String> = v.iter().map(|(k, x)| format!("{}:{}", js(k), jn(*x))).collect();
    format!("{{{}}}", parts.join(","))
}

fn jsea(s: &SeaRow) -> String {
    format!(
        "{{\"kg\":{},\"na_mmol_kg\":{},\"mg_mmol_kg\":{},\"ca_mmol_kg\":{},\"k_mmol_kg\":{},\"cl_mmol_kg\":{},\"so4_mmol_kg\":{},\"si_umol_kg\":{},\"fe_umol_kg\":{},\"dic_mmol_kg\":{},\"ta_mmol_kg\":{},\"ph\":{},\"omega_calcite\":{},\"omega_aragonite\":{},\"salinity\":{}}}",
        jn(s.kg), jn(s.na_mmol), jn(s.mg_mmol), jn(s.ca_mmol), jn(s.k_mmol), jn(s.cl_mmol), jn(s.so4_mmol), jn(s.si_umol), jn(s.fe_umol),
        jn(s.dic_mmol), jn(s.ta_mmol), jn(s.ph), jn(s.omega_calcite), jn(s.omega_aragonite), jn(s.salinity)
    )
}

/// The ledger as JSON, written by hand (no serde), for a page panel: the
/// settings that matter, the per-step rows (air CO2 and T, sea ions, river,
/// shelf, books), the strata by column with each layer's name and oxides, and
/// the benchmarks.
pub fn to_json(l: &Ledger) -> String {
    let mut o = String::with_capacity(32 * 1024);
    let s = &l.settings;
    let _ = write!(
        o,
        "{{\"seed\":{},\"years\":{},\"dt_years\":{},\"t_p_c\":{},\"f_melt\":{},\"primary\":{},\"primary_oxides\":{},\"lava_oxides\":{},",
        l.seed, jn(l.years), jn(l.dt_years), jn(l.t_p_c), jn(l.f_melt), js(l.primary), jpairs(&l.primary_oxides), jpairs(&l.lava_oxides)
    );
    let _ = write!(
        o,
        "\"settings\":{{\"island_km2\":{},\"erupt_km3_per_yr\":{},\"summit_depth_m\":{},\"shelf_km2\":{},\"lagoon_km2\":{},\"sea_km2\":{},\"runoff_m_per_yr\":{},\"sea_fall_m\":{},\"chains\":{},\"plate_age_myr\":{},\"floor_depth0_m\":{},\"te_km\":{},\"load_km2\":{},\"swell_mm_yr\":{},\"shield_years\":{},\"wane_years\":{},\"reef_site\":{},\"vent_ore_share\":{},\"burial\":{},\"meta_min_t_c\":{},\"meta_min_p_kbar\":{},\"meta_bucket_kbar\":{},\"meta_bucket_k\":{},\"meta_wet_h2o_wt\":{},\"meta_dry_min_t_c\":{},\"meta_wo_min_t_c\":{},\"meta_jd_min_p_kbar\":{}}},",
        jn(s.island_km2), jn(s.erupt_km3_per_yr), jn(s.summit_depth_m), jn(s.shelf_km2), jn(s.lagoon_km2), jn(s.sea_km2), jn(s.runoff_m_per_yr), jn(s.sea_fall_m), s.chains,
        jn(s.plate_age_myr), jn(l.floor_depth0_m), jn(l.te_m / 1000.0), jn(s.load_km2), jn(s.swell_mm_yr), jn(s.shield_years), jn(s.wane_years), js(&format!("{:?}", s.reef_site)), jn(s.vent_ore_share),
        s.burial, jn(s.meta_min_t_c), jn(s.meta_min_p_kbar), jn(s.meta_bucket_kbar), jn(s.meta_bucket_k),
        jn(s.meta_wet_h2o_wt), jn(s.meta_dry_min_t_c), jn(s.meta_wo_min_t_c), jn(s.meta_jd_min_p_kbar)
    );
    let _ = write!(o, "\"steady\":{{\"p_co2_ppm\":{},\"t_k\":{}}},", jn(l.steady_p_ppm), jn(l.steady_t_k));
    let _ = write!(o, "\"totals\":{},", jpairs(&l.totals));
    let _ = write!(o, "\"error\":{},", l.error.as_ref().map_or("null".to_string(), |e| js(e)));
    // the book
    let book: Vec<String> = ELS.iter().enumerate().map(|(i, e)| format!("{}:{}", js(e.sign()), l.book0[i])).collect();
    let _ = write!(o, "\"book\":{{{}}},\"book_end_equal\":{},", book.join(","), l.book0 == l.book1);
    let _ = write!(o, "\"sea_start\":{},\"sea_end\":{},", jsea(&l.sea0), jsea(&l.sea1));
    // rows
    o.push_str("\"rows\":[");
    for (k, r) in l.rows.iter().enumerate() {
        if k > 0 {
            o.push(',');
        }
        let river = match &r.river {
            Some(v) => format!(
                "{{\"years\":{},\"water_kg\":{},\"ph\":{},\"ca_mg_l\":{},\"mg_mg_l\":{},\"na_mg_l\":{},\"k_mg_l\":{},\"sio2_mg_l\":{},\"alk_mg_l_caco3\":{},\"hco3_umol_l\":{},\"co2_mol_km2_yr\":{},\"slices\":{}}}",
                jn(v.years), jn(v.water_kg), jn(v.ph_mean), jn(v.ca_mg_l), jn(v.mg_mg_l), jn(v.na_mg_l), jn(v.k_mg_l), jn(v.sio2_mg_l), jn(v.alk_mg_l_caco3), jn(v.hco3_umol_l), jn(v.co2_mol_km2_yr), v.slices
            ),
            None => "null".to_string(),
        };
        let cave = match &r.cave {
            Some(c) => format!(
                "{{\"hydro\":{},\"flooded\":{},\"held_years\":{{\"flooded\":{},\"water_table\":{},\"dry\":{}}},\"max_aperture_cm\":{},\"dissolved_mol\":{},\"dry_years\":{},\"stalagmite_cm\":{},\"deposited_mol\":{}}}",
                js(c.hydro), c.flooded, jn(c.held_years[0]), jn(c.held_years[1]), jn(c.held_years[2]), jn(c.max_aperture_cm), jn(c.dissolved_mol), jn(c.dry_years), jn(c.stalagmite_cm), jn(c.deposited_mol)
            ),
            None => "null".to_string(),
        };
        let evap: Vec<String> = r.evaporites.iter().map(|(p, n)| format!("{}:{}", js(super::phase::name(*p)), n)).collect();
        let _ = write!(
            o,
            "{{\"step\":{},\"t_ka\":{},\"p_co2_ppm\":{},\"t_k\":{},\"sea_level_m\":{},\"top_m\":{},\"emerged\":{},\"erupted_km3\":{},\"lava\":{},\"t_erupt_c\":{},\"log10_eta\":{},\"sea_share\":{},\"co2_erupted_mol\":{},\"co2_to_air_mol\":{},\"palagonite_share\":{},\"river\":{},\"sea\":{},\"shelf_laid_mol\":{},\"shelf_thick_m\":{},\"evaporites\":{{{}}},\"cave\":{},\"book_ok\":{},\"th_book_ok\":{},\"reservoir_mol\":{{\"mantle\":{},\"rock_store\":{},\"layers\":{},\"sea\":{},\"air\":{}}}",
            r.step, jn(r.t_years / 1000.0), jn(r.p_co2_ppm), jn(r.t_k), jn(r.sea_level_m), jn(r.top_m), r.emerged, jn(r.erupted_km3), js(r.lava), jn(r.t_erupt_c), jn(r.log10_eta_pa_s), jn(r.sea_share),
            r.co2_erupted_mol, r.co2_to_air_mol, jn(r.palagonite_gel_share), river, jsea(&r.sea), r.shelf_laid_mol, jn(r.shelf_thick_m), evap.join(","), cave, r.book_ok, r.th_book_ok,
            r.reservoirs[0], r.reservoirs[1], r.reservoirs[2], r.reservoirs[3], r.reservoirs[4]
        );
        let q = &r.ore;
        let _ = write!(
            o,
            ",\"dt_years\":{},\"sea_level_mean_m\":{},\"erupt_share\":{},\"subsidence_m\":{},\"relative_sea_level_m\":{},\"sag_centre_m\":{},\"centre_rate_mm_yr\":{},\"coast_rate_mm_yr\":{},\"built_m\":{},\"base_depth_m\":{},\"load_sea_share\":{},\"rho_kg_m3\":{},\"reef_stage\":{},\"reef_top_m\":{},\"reef_depth_m\":{},\"reef_lagoon_m\":{},\"reef_growth_mm_yr\":{},\"reef_carbonate_top_m\":{},",
            jn(r.dt_years), jn(r.sea_level_mean_m), jn(r.erupt_share), jn(r.subsidence_m), jn(r.relative_sea_level_m), jn(r.sag_centre_m), jn(r.centre_rate_mm_yr), jn(r.coast_rate_mm_yr), jn(r.built_m), jn(r.base_depth_m),
            jn(r.load_sea_share), jn(r.rho_kg_m3), js(r.reef_stage.map_or("none", |s| s.label())), jn(r.reef_top_m), jn(r.reef_depth_m), jn(r.reef_lagoon_m), jn(r.reef_growth_mm_yr), jn(r.reef_carbonate_top_m)
        );
        let _ = write!(
            o,
            "\"ore\":{{\"active\":{},\"fluid_t\":{},\"laid_mol\":{{\"anhydrite\":{},\"pyrrhotite\":{},\"sphalerite\":{},\"chalcopyrite\":{}}},\"mound_t\":{},\"sulphide_t\":{},\"cu_wt\":{},\"zn_wt\":{},\"thickness_m\":{},\"cu_mol\":{{\"rock\":{},\"plume\":{},\"mound\":{}}},\"zn_mol\":{{\"rock\":{},\"plume\":{},\"mound\":{}}},\"ledger_ok\":{}}}",
            q.active, jn(q.fluid_kg / 1000.0), q.laid_mol[0], q.laid_mol[1], q.laid_mol[2], q.laid_mol[3], jn(q.mound_t), jn(q.sulphide_t), jn(q.cu_wt), jn(q.zn_wt), jn(q.thickness_m),
            q.cu_rock, q.cu_plume, q.cu_mound, q.zn_rock, q.zn_plume, q.zn_mound, q.ledger_ok
        );
        let tb = &r.tube;
        let _ = write!(
            o,
            ",\"tubes\":{{\"erupted\":{},\"q_m3_s\":{},\"q_crit_m3_s\":{},\"slope_deg\":{},\"pahoehoe\":{},\"no_tube\":{},\"length_m\":{},\"width_m\":{},\"height_m\":{},\"cooling_c_km\":{},\"length_by\":{},\"made\":{},\"filled\":{},\"unroofed\":{},\"count\":{},\"dry\":{},\"partly\":{},\"flooded\":{},\"length_km\":{},\"dry_km\":{},\"wt_km\":{},\"flooded_km\":{},\"walkable\":{},\"walkable_km\":{},\"walkable_dry_km\":{},\"void_m3\":{},\"drop_m\":{},\"radius_m\":{}}}",
            tb.erupted, jn(tb.q_m3_s), jn(tb.q_crit_m3_s), jn(tb.slope_deg), tb.pahoehoe, tb.no_tube.map_or("null".to_string(), js), jn(tb.length_m), jn(tb.width_m), jn(tb.height_m), jn(tb.cooling_c_km), js(tb.length_by),
            jn(tb.made), jn(tb.filled), jn(tb.unroofed), jn(tb.count), jn(tb.dry), jn(tb.partly), jn(tb.flooded), jn(tb.length_km), jn(tb.dry_km), jn(tb.wt_km), jn(tb.flooded_km), jn(tb.walkable), jn(tb.walkable_km), jn(tb.walkable_dry_km), jn(tb.void_m3), jn(tb.drop_m), jn(tb.radius_m)
        );
        let _ = write!(
            o,
            ",\"shield\":{{\"volume_km3\":{},\"height_m\":{},\"radius_m\":{},\"area_km2\":{},\"slope_deg\":{}}}",
            jn(r.shield.volume_m3 * 1.0e-9), jn(r.shield.height_m), jn(r.shield.radius_m), jn(r.shield.area_km2()), jn(r.shield.slope_deg())
        );
        let b = &r.burial;
        let _ = write!(
            o,
            ",\"burial\":{{\"on\":{},\"surface_k\":{},\"plate_age_myr\":{},\"layers\":{},\"pile_m\":{},\"q_surface_mw_m2\":{},\"q_foot_mw_m2\":{},\"t_foot_c\":{},\"max_depth_m\":{},\"max_p_kbar\":{},\"max_t_c\":{},\"hot_layers\":{},\"metamorphosed\":{},\"runs\":{},\"no_assemblage\":{},\"h2o_to_sea_mol\":{},\"co2_released_mol\":{}}}}}",
            b.on, jn(b.surface_k), jn(b.plate_age_myr), b.layers, jn(b.pile_m), jn(b.q_surface_mw_m2), jn(b.q_foot_mw_m2), jn(b.t_foot_c), jn(b.max_depth_m), jn(b.max_p_kbar), jn(b.max_t_c),
            b.hot_layers, b.metamorphosed, b.runs, b.no_assemblage, b.h2o_to_sea_mol, b.co2_released_mol
        );
    }
    o.push_str("],");
    // strata
    o.push_str("\"strata\":[");
    for (k, u) in l.units.iter().enumerate() {
        if k > 0 {
            o.push(',');
        }
        let _ = write!(
            o,
            "{{\"column\":{},\"kind\":{},\"name\":{},\"origin\":{},\"step\":{},\"age_ka\":{},\"thickness_m\":{},\"mass_t\":{},\"oxides_wt\":{},\"phases_mol_pct\":{},\"cia\":{},\"palagonite_share\":{},\"grade_wt\":{},\"burial\":{},\"h2o_wt\":{},\"metamorphic\":{}}}",
            js(u.column), js(u.kind), js(&u.name), js(u.origin), u.step, u.age_ka, jn(u.thickness_m), jn(u.mass_t), jpairs(&u.oxides), jpairs(&u.phases),
            u.cia.map_or("null".to_string(), jn), u.palagonite_share.map_or("null".to_string(), jn),
            u.grade.map_or("null".to_string(), |(cu, zn)| format!("{{\"cu\":{},\"zn\":{}}}", jn(cu), jn(zn))),
            u.burial.map_or("null".to_string(), |(d, p, t)| format!("{{\"depth_m\":{},\"p_kbar\":{},\"t_c\":{}}}", jn(d), jn(p), jn(t))),
            jn(u.h2o_wt),
            u.metamorphic.as_ref().map_or("null".to_string(), |m| format!(
                "{{\"facies\":{},\"protolith\":{},\"wet\":{},\"p_kbar\":{},\"t_c\":{},\"depth_m\":{},\"runs\":{},\"step\":{},\"h2o_released_mol\":{},\"co2_released_mol\":{}}}",
                js(m.facies), js(&m.protolith), m.wet, jn(m.p_kbar), jn(m.t_c), jn(m.depth_m), m.runs, m.step, m.h2o_released_mol, m.co2_released_mol
            ))
        );
    }
    o.push_str("],");
    o.push_str("\"tubes\":[");
    for (k, t) in l.tubes.iter().enumerate() {
        if k > 0 {
            o.push(',');
        }
        let _ = write!(
            o,
            "{{\"step\":{},\"born_ka\":{},\"count\":{},\"length_m\":{},\"width_m\":{},\"height_m\":{},\"slope_deg\":{},\"q_m3_s\":{},\"cooling_c_km\":{},\"downcut_m\":{},\"z_floor_m\":{},\"roof_m\":{},\"state\":{},\"dry_m\":{},\"wt_m\":{},\"flooded_m\":{},\"filled\":{},\"unroofed\":{},\"dry_ka\":{}}}",
            t.born, jn(t.born_yr / 1000.0), jn(t.count), jn(t.length_m), jn(t.width_m), jn(t.height_m), jn(t.slope_deg), jn(t.q_m3_s), jn(t.cooling_c_km), jn(t.downcut_m), jn(t.z_floor_m), jn(t.roof_m),
            js(t.state.label()), jn(t.dry_m), jn(t.wt_m), jn(t.flooded_m), jn(t.filled), jn(t.unroofed), jn(t.dry_years / 1000.0)
        );
    }
    o.push_str("],\"tubes_peak\":[");
    for (k, t) in l.tubes_peak.iter().enumerate() {
        if k > 0 {
            o.push(',');
        }
        let _ = write!(
            o,
            "{{\"step\":{},\"born_ka\":{},\"count\":{},\"length_m\":{},\"width_m\":{},\"height_m\":{},\"slope_deg\":{},\"q_m3_s\":{},\"cooling_c_km\":{},\"downcut_m\":{},\"z_floor_m\":{},\"roof_m\":{},\"state\":{},\"dry_m\":{},\"wt_m\":{},\"flooded_m\":{}}}",
            t.born, jn(t.born_yr / 1000.0), jn(t.count), jn(t.length_m), jn(t.width_m), jn(t.height_m), jn(t.slope_deg), jn(t.q_m3_s), jn(t.cooling_c_km), jn(t.downcut_m), jn(t.z_floor_m), jn(t.roof_m),
            js(t.state.label()), jn(t.dry_m), jn(t.wt_m), jn(t.flooded_m)
        );
    }
    let _ = write!(o, "],\"tubes_peak_step\":{},\"tubes_made\":{},\"tubes_filled\":{},\"tubes_unroofed\":{},", l.tubes_peak_step, jn(l.tubes_made), jn(l.tubes_filled), jn(l.tubes_unroofed));
    o.push_str("\"bench\":[");
    for (k, b) in l.bench.iter().enumerate() {
        if k > 0 {
            o.push(',');
        }
        let _ = write!(
            o,
            "{{\"label\":{},\"model\":{},\"low\":{},\"high\":{},\"unit\":{},\"source\":{},\"inside\":{}}}",
            js(&b.label), jn(b.model), jn(b.low), jn(b.high), js(b.unit), js(b.source), b.inside
        );
    }
    o.push_str("]}");
    o
}

#[cfg(test)]
#[path = "../../../tests/world/chem/island__tests.rs"]
mod tests;
