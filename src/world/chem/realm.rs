//! The realm, v1.6: the chemistry run across the whole map of a seed, driven by
//! its plates, under the planet's climate, with ONE exact element book. v1.2
//! gave the land a drainage network (THE DRAINAGE) and coupled the erosion to
//! the climate (THE RELIEF); v1.3 turns the solutes a closed basin keeps into
//! evaporite rock (THE PAN); v1.4 gives the pans the soda-lake chemistry (a Mg
//! silicate and the sodium carbonates, the brine held with the air's CO2) and the
//! sea's salt that the rain carries inland (RAIN SALT); v1.5 moves the ocean floor
//! and subducts it (THE FLOOR); v1.6 gives the realm its own topography (THE GROUND):
//! the elevation of every column, every epoch, from the isostasy of its own pile; v1.7
//! raises mountains (THE OROGEN): the converging seams shorten and thicken the continental
//! plates over them, and the erosion and the isostasy wear them down.
//!
//! What it does, per epoch (an epoch is twenty million years, geology.rs
//! `young_islands`), on every Nth cell of the map (`Settings::grid_n`; each
//! sampled cell is one column of `column_km2`, a sample of its N x N block):
//!
//!  0. THE PLANET. `planet::Spec::of_cosmos` and `planet::Tectonics::new` give
//!     each epoch's world: its ambient mantle T_P (McKenzie-anchored, 1315 C x
//!     heat^(1/6.52)), the spreading rate its heat loss makes (the half-space
//!     law, `plate_production_m2_s`), the crust a ridge makes at that T_P, the
//!     arc magma per km of trench. `planet::Carbon` is the planet's carbon
//!     (mantle, slab, surface) with the thermostat on top; it is stepped once
//!     an epoch and it, not the realm, sets the climate.
//!  1. SETTING. `classify` reads the plates (`geology::Tectonics`, the plates
//!     the realm's own geology was rolled on) and says what each cell is in
//!     each epoch: a RIDGE (on sea-floor crust within a rift's floor of a
//!     diverging seam), an ARC (on the overriding plate of a converging seam
//!     whose other side goes under, within the range plates.rs's own heave
//!     builds there), a PLUME (within a hot-spot volcano's shield, geology.rs
//!     `plume`), or INTERIOR (everything else: continent, basin, old sea
//!     floor), and, for ridge and arc cells, how far from the seam it is.
//!  2. MELT, AS A FLUX THROUGH THE MAP. The mantle is the seed's own
//!     (`mantle::silicate_oxides`, Sossi et al. 2022 disc). A ridge makes
//!     MORB (`ridge::parcel` at the epoch's planet T_P: an olivine cumulate,
//!     a gabbro, a quenched top); an arc makes arc basalt (`arc::arc_parcel`
//!     on the mantle the ridge has depleted); a plume makes the island chain's
//!     lava (`melt::rise`, `primary::pooled_melt`); all in whole moles taken
//!     from one mantle store, the CO2 of every melt to the sea (submarine) or
//!     the air (land), the water of an extrusive part beyond its solubility
//!     (`magma`) to the sea. See THE FLUX below.
//!  3. LAND, ON ONE CLOCK. Every column above the epoch's sea level is
//!     denuded over the WHOLE epoch (`denude::denude_at_rate`, in windows of
//!     the epoch, see THE RELIEF): the relief of the map's own ground gives
//!     the denudation (Montgomery & Brandon) and, as the land is stripped,
//!     isostasy lowers it (the relief decays, so does the denudation), the
//!     soil production (Heimsath) gives the soil, the kinetic column
//!     (`weather.rs`) the moles the rock gives up in the soil for as long as
//!     it sits there, glass included. The solutes go to the sea; the stripped
//!     residue goes DOWN THE COLUMN'S RIVER, see THE DRAINAGE: to the sea
//!     column nearest the river's mouth that is not a ridge and has room
//!     (`sea_pile_max_m`; the part a full column cannot hold goes on to the
//!     next nearest the mouth, and what no column holds leaves for the planet's
//!     store), as clastic beds; a river that leaves the map over its edge takes
//!     its debris to the planet's store; a river that ends in a closed basin
//!     keeps its debris and its solutes there. The CO2 and O2 the reactions
//!     took out of the air account, all in exact moles (`Denuded::closes`).
//!     What the denudation takes is the column's OWN deeper crust, see
//!     EXHUMATION.
//!  4. SEA. The regional sea (`ocean_m_per_land_column` of water per sampled
//!     land column, reference seawater at the planet's DIC) trades with the
//!     open ocean on `sea_mix_years` (`island`'s `mix_sea`, taken over the
//!     epoch, so what is kept is the steady state of the epoch's inflow), and
//!     its CO2 follows the air. A sea column under less than `shelf_depth_m`
//!     of water grows aragonite on the epoch's clock, see THE SHELF.
//!  5. BURIAL. Each column's geotherm (`heat::solve_slabs`) and overburden
//!     pressure cook the beds that reach the island chain's thresholds
//!     (`thermo::metamorphose_without`); the water and CO2 they give up go to
//!     the sea and the air.
//!  6. CLIMATE. The planet reads the realm. `planet::Carbon::step` plays the
//!     epoch under the planet's own fluxes (`planet::fluxes`) and weathering
//!     (`planet::walker_weathering`), then the realm's measured fluxes
//!     (its CO2 out of the melts, the slab and the cooked beds, and its CO2
//!     taken by the rain), at the scale of the whole map, REPLACE the realm's
//!     share of the planet's (realm area over planet area times what the
//!     planet moved): the difference is moved between the planet's stocks in
//!     whole moles (`Carbon::same` stays exact). The realm's share is a few
//!     parts in 1e5, so it cannot drive the planet's climate by itself; the
//!     realm reads T and pCO2 from the planet at the start of every epoch.
//!
//! THE FLUX. The realm is 240 km across; a ridge at 5 cm/yr makes about
//! 1000 km of crust in an epoch. Ridge crust is therefore a flux THROUGH the
//! map. For a ridge cell at distance d from the axis:
//!   * the crust over it was made d / u_h years ago (u_h, the half rate, is
//!     the planet's divergent spreading rate over two, `Tectonics::
//!     full_rate_mm_yr` x `planet::divergent_share`): its AGE is d / u_h;
//!   * over the epoch the ridge makes u_h x T_e of crust on that side per km
//!     of axis, and a cell stands for 1 / `ridge_reach` km of axis (a side's
//!     strip is `ridge_reach` cells wide), so the mantle melted at the cell
//!     is that much crust (thickness h_c x u_h x T_e / reach) over its area;
//!   * the cell keeps ONE crust column (h_c), the crust that is over it now;
//!     the rest left the map in the epoch and goes to the planet's store
//!     (`Realm::gone`), the book keeps it, element by element;
//!   * the column's earlier crust and its cover left too (the plate moved on
//!     by hundreds of km), so a ridge cell's pile is only its new crust, and
//!     the epoch's sediment is routed past it.
//! Arcs are the same: the planet's arc magma per km of trench
//! (`arc_km3_yr / trench_km`) over the zone's width gives the melt through an
//! arc cell, the column keeps `arc_total_m` shared over its arc epochs (v0's
//! judgment), the rest goes to the planet's store; the CO2 the slab gives up
//! at the arc (`planet::fluxes` `arc_slab` per km of trench) is drawn from the
//! planet's slab store (`Realm::slab`, a signed account like `air`). The CO2
//! of the mantle's melt is the planet's: `Spec::c_src_mol_kg` times the share
//! of the mantle's carbon left, so the realm's ridge CO2 per km of axis is the
//! planet's per km of ridge.
//!
//! THE DRAINAGE. Every epoch the full 240 x 176 map is drained (`drain_map`:
//! Priority-Flood from the sea and the map's edge, then D8 steepest descent;
//! the old geology floods the same way, `geology/surface.rs` `drain`): every
//! land cell has a way down to the sea, off the map, or into a lake that does
//! not spill (a closed basin: the runoff of its catchment is less than the
//! lake's evaporation, `lake_evap_m_yr`). The upstream area of every cell is
//! accumulated (km2, a tile is a km2); a sampled column takes the river of its
//! own cell (`Route`: the river's mouth, the sea cell it enters, its area). The
//! runoff is still the epoch's sky (every column the same: no rain map). A
//! column's load follows its river:
//!  * to the SEA: the clastic residue is laid on the sea column nearest the
//!    mouth's sea cell (squared distance from the cell to the column's, the
//!    lower column first among equals), the delta; a column that has no room
//!    left (`sea_pile_max_m`) spills the rest to the next nearest the mouth,
//!    coast and offshore alike (`Realm::mouth_order`); what no column has room
//!    for bypasses to the planet's store (`bypass_m`);
//!  * OFF THE MAP over its edge by land: the realm is a window, the river goes
//!    on to a sea it does not hold, and its debris leaves for the planet's store
//!    (`offmap_m`); its solutes still go to the regional sea, as ever;
//!  * into a CLOSED BASIN: the debris is laid over the basin's own columns (those
//!    whose river ends in it), in equal shares (a column is a km2 of the
//!    basin's ground, so an equal thickness over its area; `closed_m`; the next
//!    epoch's denudation strips it like any land's; laid on the nearest column
//!    alone it made an 11 km pile in an epoch, which the burial cooked to
//!    blueschist that the denudation then showed at the surface), and the
//!    positive solutes, in exact moles, in the basin's lake (`Column::pan`,
//!    `closed_solute_mol`: they are in the book, and THE PAN makes rock of them
//!    in the same epoch); a solute that is negative (taken from the water) is
//!    the sea's as ever. Nothing leaves a closed basin while it stays closed.
//! Solutes go to the one regional sea box (it has no places); everything the
//! rivers carry is in the book.
//!
//! THE PAN (v1.3). What a closed basin kept (`Column::pan`: element moles) is evaporated in
//! the epoch it came, `Realm::evaporate_pans`. The pans of all the columns that hold one in a
//! basin (this epoch's load and the bittern of the epochs before) are one brine; the basin's
//! whole epoch is one batch: the rain its sampled columns carried (the epoch's runoff over
//! them over 20 Myr, at most `pan_water_max_mol`, the integer book of `brine`) holds the pan's
//! eight Pitzer components (Na, K, Mg, Ca, Cl, S, C, Si; the O and H as `brine::dress` writes
//! them) and `brine::evaporate_salts_gas`' fractional crystallisation of `LAKE_SALTS`, held with
//! the air's CO2 (v1.4: Hardie & Eugster's soda-lake pathway, calcite, sepiolite(d), amorphous
//! silica, trona, ...), takes the
//! water away along the Pitzer sequence (Harvie-Moller-Weare, `pitzer.dat`) to the ionic
//! strength where its data end or the water is gone, stepping coarser where nothing new
//! saturates (`evaporate_pan`; each salt's onset is resolved at the module's own 0.25 %).
//! What saturates is laid as one bed of each salt, in the order first laid, on the `k`
//! columns of the basin nearest the lake's lowest cell (`k`: the lake at its balance, runoff x
//! catchment over `lake_evap_m_yr`, in sampled columns, at least one; whole moles in equal
//! shares), a `Kind::Carbonate` (lacustrine limestone) for calcite and aragonite and a
//! `Kind::Evaporite` for the rest. What does not saturate (the bittern, the silica, whatever
//! `brine` has no salt for: dolomite, magnesite) stays in the
//! pan of the lowest column, to be evaporated again with the next epoch's load while the basin
//! is closed; a pan on a column whose river no longer ends in a closed lake goes down its
//! river to the sea, element by element. A salt `phase::Phase` has no entry for (trona, natron,
//! nahcolite, burkeite, sepiolite, the sodium and potassium sulphates...) is held by its formula
//! on the column (`Column::minerals`, in the book). The book is exact: the pan loses what the salts gain
//! less their water of crystallisation, which the sea gives (as it gives the weathering's
//! water), and plus the CO2 the brine took from the air; the rain and the vapour are the water
//! cycle's. RAIN SALT (v1.4): the rain carries the sea's salt over the land, chloride by the
//! two-exponential fit to distance from the sea (`Settings::rain_cl_*`, source notes: rain.md)
//! and every ion in the sea store's proportions; it is taken from the sea store, runs off
//! with the column's water and goes where the river goes (to the sea, which gets it back, or
//! into the closed basin's pan, which keeps it), so the pans of seed 22 hold chloride and
//! sulphate and lay halite and the potash salts as well as calcite and a Mg silicate. The soluble
//! evaporites of a land column (`Kind::Evaporite` beds within the epoch's stripping depth,
//! `Column::minerals`) are dissolved by the next epoch's rain before its denudation
//! (`dissolve_evaporites`) and go to the pan (closed basin) or the sea. judgment: `brine`'s Pitzer data is 25 C (`T_REF`), whatever the
//! epoch's temperature (reported as `PanRow::t_k`); the lake's water is the epoch's rain on
//! the basin's sampled columns (no rain on the lake, no seepage, no groundwater).
//!
//! THE FLOOR (v1.5). The FRAME: the map is fixed to the continents (the craton and terrane
//! plates; their columns never turn over) and the ocean plates move through it. At the planet's
//! spreading rate (50-70 mm/yr, `planet::Tectonics`) one epoch of 20 Myr carries 1000 km or more of
//! sea floor through a map 240 km across, so EVERY oceanic column's crust is new each epoch. The
//! rules, in the order `step` plays them:
//!  * WHICH COLUMNS (`floor_state`): oceanic crust (the plate's) that is the ridge strip, or open
//!    floor: under the sea (the geology's height), not an arc or a plume this epoch and never one
//!    before (judgment: the hot spot's track and the arcs are in the map's coordinates, so a
//!    column that has been one keeps its edifice).
//!  * THE OLD PILE LEAVES (`send_pile`): on a plate that goes under at a converging seam of the map
//!    (`World::goes_under`: plates.rs `under`) the column's whole pile SUBDUCTS: every element of
//!    every bed goes to the planet's slab store, `Realm::slab`; on any other plate it passes off the
//!    map to the planet's store, `Realm::gone`. Exact: the book keeps both. Carbonate C and the
//!    water (pore water and the minerals' H / 2) of what subducted are logged (`FloorRow`), the
//!    carbon replaces the realm's share of the planet's flux into its slab (`delta_in_mol`:
//!    altered crust + sediment + outer rise, `planet::fluxes`; `Carbon::same` stays exact), and the
//!    arcs draw their CO2 and their water from the same account (`slab`: negative where they draw
//!    more than the floors took down, the planet's slab giving the rest).
//!  * THE NEW FLOOR: the ridge strip's age is its distance from the axis over the half rate
//!    (v1.0). So is the age of every other column of a plate whose ridge is ON the map (`World::
//!    ridge_far`: the distance to the nearest diverging seam of its plate): the plate spreads away from
//!    its ridge, so the floor is as old as the distance over the half rate (capped at tau_m). Only the
//!    floor of a plate whose ridge is OFF the map came from an off-map ridge: its age at the epoch's end is a
//!    deterministic draw (a hash of the seed, the column and the epoch, `drawn_age_myr`) from the
//!    planet's triangular age distribution, dA/dtau = S (1 - tau/tau_m) on 0..tau_m (plate-cooling.md;
//!    tau_m is `Tectonics::tau_m_myr` of the epoch: 169 to 215 Myr on seed 22), so a floor is more
//!    likely young than old and its mean age is tau_m / 3. Its water is GDH1's depth at that age (Stein
//!    & Stein 1992, `flex::seafloor_depth_m`, 2.6 km at the ridge to 5.65 km). Its crust is a ridge
//!    parcel at the epoch's T_P (`Template` of the epoch), made at the ridge axis's depth (the lava
//!    quenches at 2.6 km, `Event::axis_m`), carrying none of the source's CO2 (the planet's ridge
//!    made that off the map) and paid from the mantle store.
//!  * ITS SEDIMENT (`bring_sediment`): the floor has lain on the sea bed for its age; this epoch's own
//!    sediment (the rivers' debris, the shelf's carbonate) is laid by the epoch, so what the floor
//!    carried onto the map is its age less the epoch. The rate is the realm's own for the column
//!    (where it lies against the coast and the river mouths): what the epoch laid on it per Myr, held
//!    over the floor's life before it, so the column carries the epoch's deposit times (age - 20 Myr) /
//!    20 Myr, in the same beds, under the epoch's, as whole moles of the planet's account
//!    (`Realm::brought`: the land beyond the map), the pile capped at `sea_pile_max_m`. A column no
//!    river reached carries none: a world before life has no pelagic ooze.
//!  * THE FLUX (`subduct_flux`): the columns are a snapshot, the trench takes a flux. Subduction in
//!    an epoch is the area trench length x the planet's convergence rate x 20 Myr (the plate's trench on
//!    the map, `World::trenches`) at the pile per area of the floor that reaches the trench. The plate's
//!    columns are the first part of that area (their old piles went under at the start); the rest arrives
//!    from the planet beyond the map and goes into the slab in the epoch (`brought` to `slab`, exact): the
//!    epoch's ridge crust per area, and the sediment the epoch's deposit on the plate's open floor makes
//!    over the age the floor has at the trench (`bring_sediment`'s rule, tau_m / 3, the mean of the triangle), capped at
//!    `sea_pile_max_m`, where the plate's ridge is off the map; where it is on the map the floor at the trench is the map's own and
//!    its cover is the riders (THE RIDER), so only its crust arrives.
//!  * THE RIDER (`ride_with_plate`): the epoch's whole delivery of debris is laid on a turnover column, but the floor under it
//!    at the epoch's end has been there only its age: the column keeps `min(age, epoch) / epoch` of the deposit, and the rest
//!    landed on floor that has since moved on: it rides with the plate, to the slab where the plate subducts (with the subducted
//!    sediment) else off the map to the planet's store, in whole moles. A floor of 20 Myr or more keeps all it was given, and so
//!    does a continental column. (So a floor 0.5 Myr old holds a few tens of m of a delivery that was kilometres, not a pile that
//!    the near-ridge geotherm cooks to amphibolite.)
//!  * THE ALTERED CRUST (`alter_crust`, `Settings::hydrate_crust`, `altered`; 11-26): ocean crust takes up sea water as it ages. The new
//!    crust of a floor column (the ridge strip's, aged by its distance from the axis; an off-map floor's, aged by its draw; the history's
//!    start floor, `ocean_age_myr` old) holds, by layer (volcanics, dikes, gabbro), the bound water and the carbonate veins the sourced
//!    contents give at its age (`altered`: Hole 1256D's lavas, dikes and gabbros; Gillis & Coogan's CO2 of the upper volcanics against
//!    age; Alt 2003's 10-15 Myr for the flank alteration to be complete): less what its beds hold already, into the column's `alt`
//!    account (H, O, and Ca, C, O of calcite), paid by the sea exactly (`sea_pays`: the sea's share of it as `shelf_carbonate` pays, the
//!    world's account the rest, the carbon from the air). The floor that arrives at the trench from beyond the map takes up the same by
//!    the age it has there (`subduct_flux`, paid by the sea as well). The pile that leaves carries its `alt` with it (`send_pile`): to the
//!    slab where it subducts, so the slab holds the altered crust's water and carbon with the sediment's, and the arcs draw on both.
//!    (The water and carbonate sit in the column's account, not in its beds: the burial's cooking does not dehydrate them, and the crust's
//!    thickness and weight are the melt's.)
//!  * THE ARC'S SLAB (`arc_feed_for`, `Settings::arc_slab_fed`): the arcs run on what the realm's own trench took
//!    down the epoch before (the slab takes a few Myr to reach the arc's 110 km, the epoch is 20: the one-epoch lag is
//!    the order of an epoch's play). The slab gives the wedge Abers' share of its water (10.1 of 27.5 Tg/Myr/m,
//!    `ARC_WATER_SHARE`) and the arc the planet's share of its carbon (`planet::ARC_SLAB_SHARE`); the wedge's bulk
//!    water is that flux over the mantle that passes the slab (`arc::bulk_water`: the descent rate, the planet's
//!    convergence, times the fluxed layer), the melt is Katz's wet melt at it (`arc::arc_parcel`; more water, more melt;
//!    no water, no melt: no arc), and the arc's crust is that melt of the mantle the wedge passes over the epoch, a column
//!    1 / zone of a km of trench: the crust follows from the melt, not from the planet's average arc magma per km of trench.
//!    The water and the CO2 are drawn from the slab account (`Realm::slab`), each limited to what it holds: there is
//!    no top-up from the planet's slab. (The basement of a continent, made from the same template, is not made at a trench: its
//!    water is the mantle's, v1.4.) Off: v1.5's arcs on the planet's ledger, the slab account going negative.
//!  * THE DEPTH: the water over a turned-over column is GDH1's (the burial's water load and the
//!    shelf read it); the geology's heights still say what is land, where the rivers run and where
//!    they enter the sea.
//!
//! THE GROUND (v1.6). Until v1.5 the realm read each epoch's land, sea and relief from the old geology's map
//! (`World::above`); it now makes its own by default (`Settings::topo`, `Topo::Physics`, with THE OROGEN: v1.7), and
//! `Settings::map()` is the old map's ground (`Topo::Map`: nothing below changes anything), kept as the comparison. Without
//! the orogen the realm makes no buoyant continental crust and thickens none at a convergent margin, so on its own ground
//! its continents erode and drown (seed 22 N = 8: land 0.88 of the map at the seed, 0.16 at the end). With `Topo::Physics`,
//! from the second epoch the ground is the realm's
//! own: `ground_next` makes, at the end of
//! every epoch, the elevation of every sampled column from what the column holds, the 240 x 176 km map by
//! laying the columns' elevations over its 1 km cells, and from that map everything the next epoch reads: the
//! land and the sea, the relief of the denudation, the drainage and its closed basins, the sea columns the
//! rivers lay debris on, the floor and the shelf. `World::above` is now the seed of epoch 0 (`Column::seed_m`:
//! the old map at each column's cell) and the thing the maps are compared with (`GroundRow`, printed per epoch).
//!  * THE ISOSTASY (`isostasy`). Archimedes (Turcotte & Schubert 2002 Eq. 2.2-2.3, `isostasy.md`): a column floats
//!    on the mantle; the surface of a pile of thickness H and weight M (per m2) stands at H - M / rho_m above the
//!    reference's, so a crust h thick of density rho stands h (1 - rho / rho_m) above the mantle it displaces.
//!    The pile's H is its beds' bulk volumes (the phases by ds62 molar volumes, `island::thickness_m`) and its M
//!    their masses (`Layer::mass_g`, pore water and solutes included; glass at `quench`'s density; the phases
//!    with no molar volume at `island`'s): the density is the layers' own, a mafic crust's 3.0 g/cm3 against a
//!    mantle of 3.30 (`rho_mantle_at`: Katz's 3300 at McKenzie's 1315 C, less GDH1's alpha for the epoch's T_P).
//!    A column stands at its REFERENCE plus the response to what has changed since: a continental column's
//!    reference is the geology's elevation of epoch 0 at its cell (the seed: a continent has no ridge to date
//!    its crust by, and the realm carries only the top 10 km of it), the pile as the first burial leaves it (the
//!    old crust cooked and gave up its water in the realm's first epoch, an artefact that would lift it 400 m
//!    and is not the ground's), the epoch-0 erosion counted; an oceanic column's is GDH1's depth for its age
//!    (Stein & Stein 1992, the thermal isostasy of the cooling plate: the depth of the bare crust), the sediment
//!    and edifice on it the response. A floor that turns over in the next epoch arrives bare. The water over a
//!    sea column is part of its load (a metre of sea sinks a sea floor 0.44 m).
//!  * WHAT FLOATS WHERE. The crust the melts make inside a column (cumulate, intrusive, basement beds) floats at
//!    its own Moho, and so does the old crust the rain strips (the relief law of THE RELIEF is the local Airy one:
//!    the column's lowering is its stripped rock's `1 - rho / rho_m`, its own layers'). What lies on the surface (lava
//!    flows and pillows, debris, carbonate, salt, regolith; and the unloading when the rain takes them off again)
//!    is a load on the plate and the plate carries it: the thin elastic plate of `flex.rs`, Te the depth of the
//!    450 C isotherm (the sea floor's by its age in GDH1's half-space, a continent's of its conductive geotherm
//!    at its setting's heat flow), the point-load deflection `kei` of each column's weight at its own Te
//!    (the load's own block the equal disc), summed over the window and renormalised at every receiving column to
//!    one, so a load alike everywhere is the Airy answer to the metre and the flexure only carries the
//!    difference. The grid holds wavelengths of two blocks and up; a plate whose flexural parameter is under half
//!    a block is local. A load narrower than the parameter (a shield 14 km across on a Te of 25 km) stands nearly
//!    its own thickness and bends a moat round it; a wide one is Airy.
//!  * THE HEAT. A continental column's lithosphere is denser than the asthenosphere over its depth by
//!    rho_m alpha (T_P - T), and stands lower for a colder geotherm (`thermal_ground_m`: a conductive plate that
//!    carries the heat flow of its setting, Blackwell's provinces, to T_P); it adjusts to a new setting (an arc's)
//!    on the plate model's e-fold, 1 / 0.0278 = 36 Myr (GDH1). Only the change is the ground's.
//!  * THE SEA. The level is the datum, Earth's reference column's (T&S 2.2: a continent 35 km thick of density 2750
//!    stands at the sea). judgment: the planet's own ocean volume does not fix it (`sea_by_volume`, off): the
//!    window's ocean is 12 % of its cells, and the volume of so small a sample moved the sea a kilometre an epoch.
//!  * THE MAP. The ground between the columns (8 km apart at N = 8) is the straight line between them; the
//!    relief the denudation reads is the window's highest less lowest ground within 5 km of the resolved ground,
//!    and a column takes the share of the relief-driven denudation that its height above the window's base level
//!    gives it (`Realm::base_frac`: the valley floor sits at its base level, the ridge's lowering is the relief's
//!    decay). Debris laid on a sea column stops at the sea: its pile can rise no higher than the water it fills
//!    (Airy: `d (rho_m - rho_w) / (rho_m - rho)`), the rest goes on to the next column (`Landing::x_left`).
//!  * NOT IN IT. The sub-column relief of the old map is not resolved; no flexure at a trench; no dynamic topography over a
//!    plume; the crust the recrystallisation densifies after it is laid is in the pile as it stands (its volume and weight)
//!    but not tracked as a process; no felsic continental crust (the realm's is the arc melt: 3.0-3.2 g/cm3 against T&S's
//!    2.75 and Korenaga's 2.83-2.88, so it has no freeboard: `crust.rs` is to make it).
//!
//! THE OROGEN (v1.7, `Topo::Physics`; `Settings::orogeny`). A converging seam shortens the continental plate that overrides it
//! (a collision of two lands, both plates) and the crust thickens, so the ground rises (Airy + flexure on the thickened
//! columns, THE GROUND) and the erosion wears it down (THE RELIEF, from the ground's own relief). `Realm::orogen`, at the end
//! of every epoch, after the burial:
//!  * WHERE. The belt is plates.rs's own range (`World::belt_far`): continental columns of the shortened plate within `12 + force
//!    / 8` tiles of the seam over a trench, `14 + force / 6` for two lands (`heave_of`'s reaches: where the geology raises its own).
//!  * HOW FAST. A share `shorten_share` = 1/8 of the planet's convergence rate (`Tectonics::convergence_mm_yr`, the rate the
//!    floor subducts at; Habel et al. 2023: ~1 of ~8 cm/yr at 20 S goes into the upper plate's shortening, the megathrust takes
//!    the rest; Oncken et al. 2012's 4-14 mm/a is the check, `orogeny.md`): seed 22's 50-64 km/Myr gives 6.3-8.0 mm/a, S = 126-161
//!    km over an epoch. A pure shear takes S out of the belt's width B, so its crust thickens by B / (B - S) (the cross-section
//!    kept in the narrower belt); S is 4 to 7 times the belts' B (22-34 km), so the factor is infinite and the CAP binds (a
//!    belt reaches it in B (1 - crust / cap) over the rate, about 2 Myr, a tenth of an epoch).
//!  * THE CAP. The crust grows no thicker than `crust_cap_km` = 75 km, the middle of the 70-80 km Habel et al. measured under the
//!    Central Andes (the 70 km limit of Dewey 1988 is not verified in `orogeny.md`: not used). A column already at it takes no
//!    more (the rest of the shortening is the megathrust's and the plateau's own spreading: not modelled). With `belt_taper` the
//!    crust a column may reach falls linearly across the belt, from the cap at the seam to the crust it had at the seed at the
//!    belt's edge (the old geology's own range is linear in the distance from the seam, `heave_of`): the shortening is more than
//!    the belt can take, so what the belt holds is the profile, and each epoch's shortening puts back what the rain stripped. A column's crust
//!    at the seed is `crust_km` = 35 (T&S 2.2, Cohen & Morgan's s0) plus the Airy root of its seed elevation (T&S 5.146), and
//!    afterwards that plus what the melts made inside it and the shortening added, less the old crust the rain stripped.
//!  * THE ROCK. The crust is thickened in two parts by one strain e (the factor less one): the crust beds of the column's stack
//!    (cumulate, intrusive, basement: the crust the realm carries; the cover on it, flows, debris, carbonate and salt, rides
//!    unscaled) and the crust below them (the 25 km the realm does not carry). Every crust bed is scaled by e in WHOLE MOLES
//!    (each phase, the glass, the pore water and the solutes rounded down: `scaled`) and poured back into itself; the moles
//!    it gained are debited from `Realm::interior`, a signed account in the book (the plate beyond the belt advances by the
//!    shortening and gives the rock; the belt's neighbours all thicken with it, so none of them could pay), and the book is
//!    exact every epoch. The crust below the stack is isostasy only (not in the book): it thickens by e of itself, `root_m`, at
//!    the density of the crust beds that took the strain (`root_kg_m2`), as `top_up` takes rock from below the stack: so what the
//!    rain strips off the stack and what the shortening puts back weigh the same (a root at the datum's 2750 against a stripped
//!    stack of 3000-3200 made a column that gained mass with every cycle: 36 km of ground in 24 epochs).
//!  * THE GROUND. The crust the stack's crust beds gained floats at its own Moho with what is made inside the column
//!    (`int_h_m`), and so does the root (locally compensated: the belt is wider than the plate's flexural half-wavelength). Uplift is then
//!    dT (1 - rho / rho_m) of the rock at its own density: dT / 6 for T&S's 2750 over 3300 (Molnar & England 1990), dT / 25 for
//!    the realm's 3100-3200 arc crust. The crust a column holds is printed per epoch (`Realm::crust_hist`).
//!  * NOT IN IT. No gravitational spreading of the thick crust, no lower-crustal flow, no eclogite or foundering of the thick
//!    root (Jagoutz & Kelemen), no lithospheric mantle lid under the thickened crust (Zoback & Mooney: the lid is why the
//!    crustal buoyancy overshoots the observed elevation by 1.73 +/- 0.95 km), no strain taper across the belt, no Keep (the
//!    old geology's stiff heart) exemption, and the epoch is one step (the shortening is applied at its end, then the next
//!    epoch's erosion works on the new relief).
//!
//! THE RELIEF. Montgomery & Brandon's relief is the mean local relief in a
//! 10-km-diameter window (denudation.md 3.1). Here the relief of a column at
//! the START of an epoch is the highest minus the lowest ground (the epoch's
//! heights above sea, `World::above`) over the cells within `relief_radius_km`
//! of it (5 km), the lowest not below sea level (the base level of a coast).
//! (v1.0-v1.5: THE COUPLING WITH THE GEOLOGY: that map relief was the TECTONIC
//! INPUT of the epoch, what the geology's own uplift held up at its start, every
//! epoch starting again from the map's relief as if the old geology's uplift had
//! put back what the last epoch took. From v1.6 the map is the realm's own, THE
//! GROUND: what an epoch strips lowers the ground the next epoch reads, and nothing
//! puts it back but the melts and the sediments the realm makes.) Inside the epoch
//! the relief DECAYS (`relief_path`):
//! a column's denudation E(R) is Montgomery & Brandon's law of the relief R it
//! has now, scaled in the climate (`denude::denudation_in_climate_m_yr`: the
//! relief term times (runoff / 0.25 m/yr)^m, m = 0.59, Kauai's basalt; v1.1 ran
//! the relief law alone), the rock stripped lowers the surface by the isostatic share (the
//! `Airy` law, EXHUMATION), so dR/dt = -(1 - rho_c / rho_m) E(R) (judgment:
//! the whole of the lowering is taken by the relief, the valley floors sitting
//! at their base level), integrated in `iso_steps` fourth-order steps, and
//! the chemistry runs on up to `iso_max_windows` windows of the epoch, cut
//! where E has fallen by `iso_window_ratio` (the soil of each is the steady
//! one of its E: its relaxation time, h0 / E, is a few kyr to tens of kyr, far
//! under a window), each at the mean E of its window (the stripped depth of
//! the window over its time, so the total is the integral of E, exactly).
//! (From v1.6 the start of every epoch's relief is the realm's own ground's, THE GROUND.)
//!
//! EXHUMATION. Isostasy: removing a thickness d of crust from a column raises
//! it by d x rho_c / rho_m (Archimedes, Turcotte & Schubert 2002 Eq. 2.2-2.3,
//! `isostasy.md`: rho_c 2750, rho_m 3300 kg/m3), so the surface falls by only
//! d x (1 - rho_c / rho_m) = d / 6: to lower a relief by 1 km the column
//! loses 6 km of its own rock from the top. That rock is the column's own
//! deeper crust: its stack, which the denudation strips from the top (nothing
//! comes up from the mantle store to replace it; the rock below the stripped
//! slab is simply the surface now, with whatever burial cooked it to). Only
//! where the stack runs out does rock come from below (`top_up`): the realm
//! carries 10 km of a continent's crust (`basement_m`; T&S 2.2's continent is
//! 35 km thick) as basement, so the crust under it is the same arc-melt basement
//! as in epoch 0, taken from the mantle store (judgment: lower crust of the
//! composition of the upper; no CO2 to the air) as the stack needs it, and
//! counted in `EpochRow::below_m`. Past the 25 km a 35 km continent has below
//! the realm's stack it stands for the thickening the geology's tectonic uplift
//! does (not modelled).
//!
//! THE SHELF (carbonate on the epoch's clock). A sea column under less than
//! `shelf_depth_m` of water and not a ridge accumulates aragonite for the
//! WHOLE epoch (v0 and v1.0 grew it for a 2500-year window and called that the
//! epoch). Each such column wants the least of
//!  * the rate x the epoch: `carbonate_rate_m_myr`, the median of Simo 1989
//!    Table 1's sixteen Cenozoic and Mesozoic platforms (20 to 600 m/Myr,
//!    median 130, `carbonate-accumulation.md` s.5), a Myr-scale accumulation
//!    rate as an epoch is, not the Holocene's kyr-scale ones (Milliman &
//!    Droxler 1995 Table 1: carbonate shelves 0.3 mol/m2/yr, banks and bays 2.5,
//!    the reef complex 11.7; the RADReef median 2.9 mm/yr, `reef-growth.md`);
//!  * the room the water has: its depth d, and the sinking the carbonate's own
//!    weight makes of the crust under it. Airy (T&S 2.2's hydrostatics): the
//!    column sinks z with z (rho_m - rho_s) = d (rho_s - rho_w), so the
//!    carbonate (rho_s the bulk density of the aragonite and its water, 2170
//!    kg/m3) fills d + z = d (rho_m - rho_w) / (rho_m - rho_s), about 2 d (the
//!    geology's ground of the epoch is the sea floor the carbonate builds on;
//!    its own sinking is not the realm's);
//! and all the shelf's columns together take no more than the ALKALINITY there
//! is, in exact moles. The regional sea feels only the share g = tau / dt (1 -
//! e^(-dt/tau)) of what is put into it or taken from it over an epoch (`mix_sea`;
//! the open ocean makes up the rest, `sea_mix_years` = 1000 yr, dt / tau =
//! 20 000 renewals), so it can lose CaCO3 until its own Omega of aragonite is 1
//! over g: the most the shelf can take is the sea's excess over saturation
//! (`saturation_excess_mol`) over g. That excess is made of the open ocean's
//! share of alkalinity (the reference sea's, renewed) and of what the realm's
//! weathering delivered (its HCO3, already in the box: `mix_sea` kept g of it);
//! `EpochRow::carbonate_rivers_mol` prints the rivers' alone (half their HCO3,
//! one CaCO3 per two). Each CaCO3 is 1 Ca, 1 C and 3 O out of the sea and the
//! world's account (`air`); the sea keeps its g of it; the book stays exact.
//!
//! THE TRACES (11-26, `Settings::traces`). The mantle source is the planet's: its twelve trace elements (`mantle::silicate_trace_source`) and its
//! sulphur (the S of the mantle's oxides, 852 ppm on seed 22) in ppm of the mass its oxides count (`RealmPlanet::traces`). A ridge parcel is
//! `ridge::parcel_traced`, an arc's `arc::arc_parcel_traced` on the wedge the ridge left (`source_ppm_of` its residue), a plume's
//! `plume_parcel` (`primary::melt_parcel` with the traces by the residue's D's, the olivine's by Rayleigh, and the sulphide by
//! `primary::pooled_melt_sulphide` at the plume's own temperatures): every glass of every template holds El 23-34 and S in whole moles,
//! the mantle store is planned from the templates' sources, the layers carry the traces (a crystalline bed in its pore fluid, `crystalline`; a
//! glass in the glass), and the book sums all thirty-five elements, exact every epoch. (The ridge strips F, Zr, Ag and Sn from its residue:
//! they have no spinel-field D, so the arcs' wedge has none of them: `primary.rs`'s flag.)
//!
//! THE ARC MAGMA (11-26, `Settings::arc_magma`). The arcs' melts go down their liquid line of descent (`crust::differentiate_melt`; `Realm::melt`):
//! the path starts at the arc column's own Moho (`arc_moho_m`: a continent's crust or an island arc's ridge crust under what its melts have
//! made, 25 to 54 km, to the metre); the dense cumulates that found return to the MANTLE STORE; the kept cumulates and the frozen liquid are
//! the column's crust beds; the gases leave (H2O to the sea; CO2 to the sea under water, else the air; S to the air); the traces the fluids carried
//! are the column's ORE record (`Column::ore`, in the book, leaving with the column's pile); the gems the melt saturated are the column's
//! `finds` and how close it came to each is `gem_close`. The ferric oxygen of the melt (Fe3+/Fe 0.18) is paid by the mantle store. What
//! REPLACED what: the arcs' fixed source CO2 (`co2_ppm`, the planet's `c_src_mol_kg` per kg of mantle, which a ridge still carries) is
//! replaced by the CO2 the differentiated melt exsolves (`crust::ARC_CO2_PPM` of its mass, Fischer 2019, paid by the mantle store,
//! all of it out at the freeze), and `EpochRow::co2_by_setting[1]` is that gas ledger's CO2 exactly (the thermostat replaces its share of the
//! planet's arc flux by it as before); the melt's S is the wedge's sulphide's (`crust::Volatiles::s_ppm` is 0: no S is added a second time). The
//! cost is cached (`Memo`): a path is a function of its key (the melt's oxides and traces and the wedge to 1e-8, the Moho to the metre, the gravity), the
//! canonical melt is made from the key, the entry is the SHARES of each element that founded, stayed and left, and an event takes them
//! of its own melt in whole moles (`arc_split`), the frozen liquid the integer remainder: the same on any thread, in any order.
//!
//! THE ANATEXIS (11-26, `Settings::anatexis`). Any crustal layer whose burial passes `anatexis_min_t_c` (650 C, the muscovite breakdown; not a
//! limestone, a salt or a cumulate: an ultramafic rock under 45 wt% SiO2 is no granite's source) is melted (`anatexis::melt_layer` at its own
//! pressure and temperature, cached by those exact numbers (`AnKey`: the rock's own moles and the bits of its P and T, so a cache entry is a repeat, never a
//! neighbour's), `AnDiff`: the equilibrium finds the melt, the dehydration melting of a metabasite included); a
//! melt that reaches the escape threshold segregates in exact moles, rises as granite to an intrusive bed at the pressure of the pegmatites (the
//! bed at or above the source nearest `anatexis::PEGMATITE_P_KBAR`), its free fluid goes to the sea and the air, the bed is the residue (cooked
//! again by the next burial), and `anatexis::granite_to_pegmatite` (its own entry by the granite's composition, `PEG_MEMO`) gives the column its
//! gem records. (THE CACHES ARE EXACT, 11-26: the anatexis key was 2 kbar by 50 C bins of a rock rounded to 0.5-1 wt%, and a slab at 18.7 kbar and 684 C, 16 K
//! under its solidus, was melted as 18 kbar and 700 C: seed 22's first granite, and its corundum and beryl, were that rounding. The arc key rounded the Moho to
//! 5 km bins' middles (up to 2.5 km, 0.7 kbar off the column's own) and the melt to 0.1-0.5 wt%. Every key is now the numbers of the call, to a part in 1e8
//! (the arc melt, which the events of one epoch share to a part in 1e12) or exactly (the anatexis and the pegmatite path); `the_whole_realm_at_n8_writes_its_json_and_its_map`
//! runs the exact evaluation beside every call and fails on a flip.) THE DEEP CRUST (`deep_hots`): the realm's stack is the top of the crust, and seed 22's beds never pass about 250 C in a
//! basin, so the crust below the stack of a column 40 km thick or more (the belts' 70 km) is tested on the geotherm of the WHOLE crust (Rudnick & Gao's
//! heat production, the plate's heat flow, `q_craton` or `q_terrane`): the slab from where it passes the threshold to the Moho (or 20 kbar, the
//! melt model's top), of the composition of the column's crust beds (intrusive and basement) at its mid pressure and temperature. A granite
//! from it is paid by `lower_crust`, the plate's crust beyond the window (an account of its own in the book beside `interior`, the plate that pays the belts' thickening), and its mass leaves the root for the stack
//! (`root_m`, `int_m`), so the column's weight and Moho stay. On seed 22's terrane (66 mW/m2) the Moho under 70 km of crust is 840-860 C at
//! 25.5 kbar (printed per epoch: `MagmaRow::moho_max_t_c`); the root is not tracked, so what is melted is not depleted: each epoch's slab is
//! the plate's crust that the shortening has fed in. AT ITS EXACT CONDITIONS THE SLAB NEVER MELTS on seed 22 (N=8: 0 of 2448 calls, the most any melts is
//! nothing: the slab between the 650 C isotherm and 20 kbar sits at about 18.7 kbar and 684 C, under its solidus): the realm has no granite, and no granite's
//! corundum or beryl, from it. The 26 kbar, 850 C Moho would melt about 14 %, but it is beyond the G25 melt's wet validity (20 kbar, `ANATEXIS_P_MAX_KBAR`) and
//! stays untested.
//!
//! THE BEDS (`push_bed`): a bed laid in an epoch pours into a bed laid in the same epoch of its kind and texture even when it is not the top
//! (the debris of one epoch arrives from many columns in no order that means anything; alternating textures had made a closed basin's pile
//! thousands of beds a millimetre thick, each a slab for the soils and a cooking for the burial).
//!
//! THE BOOK. One `Book` (i128) over the mantle store, the residue the melts
//! leave, every bed of every column, the sea, the air (the net moles the
//! realm has traded with the world's air), the planet's store (`gone`) and
//! the planet's slab (`slab`) and, from v1.7, the plate interior (`interior`). `Realm::step` sums it after every epoch and
//! refuses (an error) if `Book::same` against the start fails. The planet's
//! carbon has its own exact book (`Carbon::same`). The two are joined at the
//! planet's stocks: every mole the realm trades with the world is in the
//! realm's `air`/`ocean`/`gone`/`slab`/`interior` accounts (`EpochRow::reservoirs`, per epoch, the
//! last signed; its world's account is `air` and `ocean` summed), every mole the planet is handed is moved between its stocks.
//! REALM RIFT (12-05, `realm_rift.rs`; every part a switch, off by default). `Settings::base_level`: Powell's base level (the land's erosion
//! stops at the sea it drains to, `iso_path_cut`) for the whole realm, not only under `anoxic4`: seed 22 at N = 32, the default realm's 121
//! land/sea changes among its 30 continental columns (E0 strips near-sea land to 10-50 m under the sea) go to none. `Settings::rift_stretch`:
//! where the globe's record (`globe: true`) says the parcel was stretched (seed 22: beta 2.13 at -56 Ma, 52.6 -> 23.3 km), each continental
//! column takes its own beta from GLOBE LAND v9's taper and the globe's own T&S 4.232 reference height, as its departure from the window's mean
//! (no mole moves: the window's mean is the globe's, held as before). `Settings::rift_shift`: a labelled probe (the record read earlier).
//! REALM IRON (12-05, `realm_rift.rs`; diagnostics and one switch). `Realm::iron_trace` (`rift::FeTrace`, None = off, reads only): the Fe of every
//! precipitated bed per column and birth epoch at every `mark!` path, the changes kept exact (i128 mol; their sum is what the beds hold at the end).
//! Seed 22 at N = 32, anoxic4 + globe + rift_stretch + base level: of the Fe the iron sea laid at epochs 4 and 6 (4.75e13 mol) NONE is left; 46.6 % goes
//! with the ocean floor that turns over (`floor_off`: the plate carries its pile off at the next epoch's start) and 53.4 % is cut by the land step of the
//! next epoch (the continental columns it lay on, just under the sea, stand above it once the globe's footprint mean rises by 250 and 700 m from one
//! ground to the next: Spot::foot_cont_m 198 -> 447 and 182 -> 878 m); the beds kept at the end were laid at epochs 22-23, in the window the rift
//! stretched (laid 1.7e12 mol, 75 % kept). The globe's record holds no stretching, rift or thermal subsidence of the parcel before epoch 22 (beta 1,
//! the parcel rising: crust 38 -> 52 km, its footprint 0.2 -> 3.3 km over grounds 4-10). T&S 4.232's coefficient is 2.32^2 (read
//! against the book's own Figure 4.53; the globe coded 2.322 and decayed 2.32 x too slowly: `source notes: realm-iron.md`); GLOBE LAND v13 fixed it
//! at its source, and REALM IRON v2 removed `Settings::rift_ts` (the globe's `rift_uplift_m` is the book's bit for bit).
//! REALM IRON v2 (12-05; two switches, off by default): `Settings::foot_epoch_mean` (the window is held to the epoch's mean footprint, not one ground's
//! scatter) and `Settings::pin_load` (the window's mean sags by the plate's deflection under its own precipitates). Where the results are is in the
//! tests' printouts (`target/planet-cache/realmiron2/PROGRESS.md`).
//! REALM IRON v3/v4 (12-06): the realm follows the default globe. The kept record (`realm_globe/seed22-n64.txt`) and `Drive::live` are the default globe's
//! (GLOBE LAND v18, `Land::standard()`); the old kept record is the fixture `tests/world/chem/fixtures/seed22-n64-old-globe.txt` (`World::of_seed_on`), read by
//! the tests of stretching, rift and footprint. On the v18 record the realm's parcel (89692) is born at -380 Myr (spots 0-4 stand in as the first found one),
//! is ocean floor until -260 Myr (no continental footprint: grounds 1-11 are not held, `Spot::foot_cont_m` NaN), then a 43-52 km orogen standing 3-4 km high.
//! Seed 22, N = 32, anoxic4 + globe + stretch + base level, all four arms (base, pin_load, foot_epoch_mean, both): the iron sea lays 4.7e13 mol Fe in epochs
//! 0-8 and 13 and 0 % of it is held at the end (78 % goes with the floor that turns over, 22 % is cut from the land); on the v14 record the same arms held 6.8, 46.5,
//! 13.6 and 79.4 % (REALM IRON v3). `foot_epoch_mean` is NOT flipped (its rule: it flips with the globe if "both" keeps iron as well as on v14). The floor
//! turns over in 9 of 24 epochs on v18 (the v14 record had none: no boundary within the window), so the ocean columns end with 3.7-7.9 km of pile, not 12 km.
//! The Fe in a bed is set by which phases the sea's equilibrium (`iron_sea_eq`) precipitates: greenalite alone (Fe3Si2O5(OH)4, 45.1 wt % Fe by its formula)
//! where the sea's silica is under amorphous silica's saturation (v14's surviving beds, 43-44 %), siderite with opal (32-41 %) where it is over; the whole
//! window's precipitate is 33 % Fe on v14 and 16 % on v18.
//! REALM BOOKS (12-04): `air` is the planet's air (the CO2, the O2 the weathering takes, the arcs' SO2), `ocean` the planet's open
//! ocean beyond the regional sea (what `mix_sea` and `sea_pays` trade, the ground water's pores): until 12-04 they were one account,
//! `air`, whose hydrogen (the open ocean's water) read as negative air. `Realm::keep_books` books every reservoir of every element by
//! the path of the step that moved it (`PathBook`, `book_faults`). THE AIR WITHOUT OXYGEN (12-04, `Settings::anoxic`, off by default):
//! the planet's air holds no O2 (climate.rs), yet the land's weathering oxidised every Fe++ the rock gave up to goethite "by O2" and drew
//! that O2 from `air` (1.77e14 mol at seed 22 N=16). With the switch the soils weather as they do under an air without O2
//! (`weather::ColumnModel::anoxic`): the ferrous iron leaves in the water as Fe++ (to the sea, or a closed basin's lake, with the other
//! solutes) or stays as siderite where the water is over its saturation, nothing is oxidised, and the books keep the air's O at its CO2's
//! at every path (`Realm::keep_books`). ANOXIC v2 (12-04, the same switch): the soils hold greenalite as well as siderite
//! (`weather::S_GREENALITE`), the caves' roofs and the island's rivers weather the same air (`Cave::anoxic`, `island::Settings::anoxic`),
//! and THE IRON SEA (`Realm::iron_sea`): the open ocean's Fe and Si, which until then stayed dissolved for ever, precipitate each epoch to
//! the sea's own saturation (siderite, the greenalite precursor, chert; `iron_sea_eq`) onto the sea floor. `interior` stands
//! for the one store the others do not: the continental plate beyond the window, the off-map
//! plate interior that advances into a belt by the shortening and gives it the rock (negative:
//! it has given); `gone` is the crust the plates carry off the window, `slab` what goes down
//! with it.
//!
//! THE PLATES. The plates are `Geology::tect`, the ones the realm's own
//! geology was rolled on (seed 22's first roll left the Keep under water, so
//! the geology re-rolled). plates.rs has no plumes; they are geology.rs's
//! (`Geology::plumes`, each epoch's `track`).
//!
//! THE GLASS. A melt that freezes in the crust is a crystalline rock: its
//! layers (`Origin::Intruded`: cumulate, intrusive, basement) have NO glass,
//! what the norm cannot place (water, the unplaced elements) is pore fluid
//! (`crystalline`). A melt that meets the sea is quenched whole to glass
//! (`quench`, pillows and hyaloclastite); a lava flow on land is
//! `flow_glass_share` glass (Baynton basalt's 28 modal %, `weathering-
//! profiles.md`) and the rest minerals. Those glasses are real element
//! vectors, and `ColumnModel::DEEP` weathers them (Gislason & Oelkers' law,
//! `weather.rs`) in the soil of the denudation. A trace of glass (a rounding
//! remainder of a norm or a cooking, under `trace_glass_share` of its layer)
//! is not a glass and is held as pore fluid too, or the denudation's step
//! control, which watches the glass's silicon, chatters on a few moles of it.
//!
//! What v1.5 still does not do: the columns' floor is a snapshot of one column of sea floor per
//! epoch (only the subduction is integrated, as a flux; the off-map passage is not), the crust
//! is not altered by sea water (no hydrothermal carbonate or water: the carbon it carries down
//! is the sediment's), debris
//! stops at a river's mouth (the pile limit and the bypass stand in for the
//! plate carrying sediment off; the sea has no currents), the elevation of
//! the ground is the geology's (the lowering is of the relief, within an
//! epoch), the carbonate's accommodation is the epoch's depth (not the
//! geology's subsidence), the planet's land fraction is Earth's (`land_rel`),
//! and the realm's weathering follows the planet's own law of the climate
//! inside an epoch, scaled to what the realm measured at the climate the
//! epoch started with.
//!
//! THE CAVES (v1.8, `caves.rs`; `Settings::karst`, `Realm::karst_epoch`). After an epoch's ground is made, every land column whose
//! limestone (a `Kind::Carbonate` bed of calcite and aragonite; marble, a recrystallised one, where `Set::marble`) stands above
//! the column's base level (the lowest ground of its window, or the sea) has the water table's straight path between the epoch's
//! two grounds read in each bed's own frame (the bed's bottom, which the stripping above does not move): the head is the column's
//! relief over base level, the rain is the epoch's runoff, the Ca the soil water already carries is the soil weathering's own load
//! per water, T and pCO2 the zones' and the planet's. `karst`'s conduit runs to capture of the column's water and widens; the
//! table's stands are the cave levels (height over the sea, age of drying kept in `Column::caves`); a table that falls leaves them
//! dry and they decorate (a drip needs a soil richer in CO2 than the air: `Set::drip_p_soil_atm`); the calcite every passage
//! dissolves goes from its bed to the sea (to the pan of a closed basin) and the speleothem's from the water back to the bed, in whole
//! moles of the realm's one book (`karst_move`). The realm's denudation is relief-driven and blind to lithology (at least E0,
//! 10 m/Myr, 200 m an epoch), so the shelf limestone a land column gets is stripped within the epoch it emerges: seed 22 holds
//! a trace of limestone above base level at every epoch's end (`KarstRow::start_cols`, `trace_cols`), and caves where a thick one is laid
//! (`n32_with_a_thick_limestone_...`).
//!
//! THE LAVA TUBES (v1.9, `tube.rs`; `Settings::tubes`, `Realm::tube_epoch`). The lava a land column was laid in the epoch (a flow bed: the
//! thickness is recorded when it is laid, before the rain strips it) is the supply of its edifice (the connected columns laid lava that
//! epoch: their lava over `tube::Set::edifice_years`, a sustained eruption of at least `q_min_m3_s`). Its melt (GRD viscosity at the glass
//! geothermometer's temperature) on the column's slope (the relief of its window over the window's span) is pahoehoe or aa by Rowland &
//! Walker's threshold scaled with the viscosity and the slope (`tube::q_crit`); a pahoehoe flow on ground steep enough to drain makes tubes
//! (`tube::form`: section, length from the heat the lava has to give, the ground's path to the base level), as many as the lava is
//! eruptions, a share (`fed_share`) through tubes, and the share of them alive at the epoch's end (`tube::birth_survival`: the lava laid
//! over them fills them, the epoch's denudation unroofs them). Tubes that stand sit in the epoch's top flow bed in the rock's frame (as
//! `caves` levels do) and are read every later epoch: filled by the lava laid over them, unroofed where the beds above have gone, dry,
//! partly flooded or flooded against the column's base level (`Set::table_m` over it). A tube is a void: it holds no moles and the book is
//! not touched. What it finds on seed 22 at N = 8 (11-27, `tube_summary`): 150 column-epochs of land lava (plume 20, arc 130), 61 m of
//! it a column an epoch against 232 m/Myr of denudation; the 130 arc lavas are aa (the threshold over their viscosity is under the least flow
//! that feeds a tube); the 20 plume lavas are pahoehoe, 15 of them on ground that drains, and make 22 tubes (expectation) of 5-17 km; the
//! lava laid over them in the same epoch (60-200 m, flow units of 5 m) fills all but a thousandth and the denudation strips the epoch's flow
//! bed before its end, so no tube stands at an epoch's end (a flow must be younger than its roof's life, 40 kyr at 50 m/Myr, in an epoch of
//! 20 Myr). The hand-made thick flow of `a_thick_pahoehoe_flow_makes_tubes...` runs the held path.
//! The chain of one island (`island.rs`, 10-kyr steps) is the scale tubes live at.
//!
//! THE PRESENT'S CLOCK (11-27, `clock.rs`; `Settings::clock`). The last epoch ends now, and what an epoch made used to be put at its start and
//! aged by all of it. In the last epoch (every epoch only under `clock.every_epoch`) the lava a plume lays on land is the shield's, and the geology
//! puts epoch t's shield where the plate is over the plume at the END of the epoch (`geology.rs` `plume`): it is laid in the epoch's last
//! `tube::Set::edifice_years` (1 Myr). `step` holds the beds of such an event out of the stack (`late_beds`; `lay_to`), the land step of the
//! column is cut at the window's start (`iso_path_cut`: the same strip, one more window edge) and `land_job` lays the beds there, so the older
//! rock takes the epoch's strip up to the window and the lava the window's own E (`land_finish` puts what is left back on the stack). The tubes
//! made are born in that window and lose themselves to its lava and its E alone (`tube::birth_window`). The epoch's water table is run in two
//! pieces of the straight path, the second the last `clock.window_years` (`karst_epoch`; `caves::advance` twice). Epochs 0..22 do not enter any
//! of it: their rows are bit-identical to the realm without the clock (`n8_seed_22_the_clock_off_and_on`, `clock_scan_a_land_plume_world`).
//!
//! THE GROUND WATER (v1.10, `ground.rs` and `realm_water.rs`; `Settings::ground`, `Realm::ground_epoch`). After an epoch's end ground is made, the water table
//! is solved on the whole 240 x 176 map (steady Dupuit-Forchheimer flow, the head held at the ground where it would stand over it, the sea a fixed head, the
//! freshwater lens under the Ghyben-Herzberg interface) from the recharge (the climate's net water P - E less what the surface cannot take, Horton) and
//! each column's rock (Gleeson's permeability classes, Saar & Manga's fall with depth, young lava's fall with age). The water in the pores is in the
//! book (`Column::ground_mol`, paid by the open ocean). The caves read the head of the epoch's two grounds and the recharge through their rock
//! (`caves::Site::recharge_m_yr`), the tubes the head at their column, the island chain's tubes the shield's lens; the rivers read the overland runoff
//! (`Realm::runoff_split`). Off: the old realm, bit for bit.
//!
//! THE ROCK'S WATER IN THE CAVES AND THE TUBES (11-28, `realm_drip.rs`; `Settings::rock_water`, default on; `Realm::drips`). The play computes no drip: the drip of a dry
//! tube or cave is made, on the finished realm, by `speleo::grow` on the rock over the passage: the old column, or with the switch the cured one (the rock front, the air in
//! the rock at the host bed's own ground-water permeability, the converging solver, the carried quantum, the pool's debts) with the roof cut by the rule for callers. The
//! switch changes nothing the play computes.
//!
//! ONE WATER (`Settings::one_water`, `realm_water.rs`; HANDOFF-FIRST-PRINCIPLES.md "ONE WATER DESIGN" and its W4 amendment). The erosion reads the water that is
//! really in the streams. `Realm::water_start` solves the ground water once more an epoch, on the ground the epoch STARTS on with its own sky, after its melts
//! are laid (a flux state: the book and the pores are not touched), and keeps per map cell the stream runoff q_s = overland + springs (`StartWater`). Then: W2
//! the relief law's runoff is the column's block mean of q_s (`iso_path_one_water`; E0 and the base level's share as before); W3 the rivers sum q_s down the D8
//! tree (`river_runoff_map`); W4 a carbonate top bed's background is E_sol = net x s x ceq x V_calcite (`Settings::one_water_saturation`, the switch of the caves'
//! rate law) in place of E0; W5 a column that holds plume lava for the present's window reads that lava's own overland share from the step the window starts.
//! Needs the ground water (`Realm::new` says so). Off: the old realm, bit for bit.
//!
//! Every judgment is in `Settings`, marked `// judgment:` with its value in
//! that one place; the rest cite the read source they are taken from.

use super::anatexis;
use super::arc;
use super::brine::{self, Salt};
use super::caves;
use super::clock;
use super::climate::P0_BAR;
use super::crust;
use super::denude::{self, Climate, DenudeError, Denuded};
use super::deposit::{self, Polymorph};
use super::flex;
use super::ground;
use super::gems::{self, Gem};
use super::heat;
use super::island;
use super::karst;
use super::layer::{Book, Glass, Layer, Origin};
use super::magma;
use super::melt;
use super::name;
use super::norm;
use super::oxide::{Ox, Oxides};
use super::phase::{atomic_weight, molar_volume, Phase};
use super::planet;
use super::primary;
use super::quench::{self, Contact};
use super::realm_globe;
use super::ridge;
use super::river;
use super::sea;
use super::thermo;
use super::trace;
use super::tube;
use super::weather::{self, ColumnModel};
use super::zones;
use crate::world::cosmos::{Cosmos, Disc};
use crate::world::geology::{Crust, Geology, Regime, Sky, Tectonics, EPOCHS, H, N, W};
use crate::world::matter::{El, PerEl, ELS, N_EL, N_MAJOR};
use libm::{exp, floor, round, sqrt};

/// ANOXIC v4: the burial temperature under which the iron sea's beds make no grunerite (C; `bury_col`, Miyano 1976's maximum).
const IRON4_GRUNERITE_MIN_C: f64 = 230.0;
/// ANOXIC v4: Bekker et al. 2010's higher-grade iron-formation minerals the realm has phases for ("At higher grades, cummingtonite,
/// grunerite, pyroxene, garnet, and fayalite can occur"; `anoxic4-strata-mn.md` F).
const IRON4_HIGH_GRADE: [Phase; 5] = [Phase::Grunerite, Phase::Fayalite, Phase::Ferrosilite, Phase::Hedenbergite, Phase::Almandine];

/// Grams per mole of chlorine (atomic weight, `atomic-weights.md`).
const CL_G_MOL: f64 = 35.453;
use std::cmp::Reverse;
use std::collections::{BTreeMap, BinaryHeap};
use std::fmt::Write as _;
use std::cell::Cell;
use std::sync::atomic::{AtomicUsize, Ordering};
use std::sync::{Arc, Mutex, OnceLock};

type R<T> = Result<T, String>;

fn err<E: std::fmt::Display>(ctx: &'static str) -> impl Fn(E) -> String {
    move |e| format!("{ctx}: {e}")
}

fn el(e: El) -> usize {
    e as usize
}

const M_H2O: f64 = 2.0 * super::oxide::aw::H + super::oxide::aw::O;
const M_CO2: f64 = super::oxide::aw::C + 2.0 * super::oxide::aw::O;

/// Earth's surface, km2 (4 pi r2 at the mean radius 6371 km).
const EARTH_KM2: f64 = 5.1006e8;

/// Density of sea water, kg/m3 (the book's: `bar_at_depth`, the burial's
/// water load).
const RHO_SEA: f64 = 1030.0;


// ---------------------------------------------------------------------------
// Settings
// ---------------------------------------------------------------------------

/// Everything the realm takes that no module owns. Sourced where a source
/// gives it, else a `judgment:` with the value here and nowhere else.
#[derive(Clone, Debug)]
pub struct Settings {
    // --- the grid ---
    /// Every Nth cell of the map is a column.
    // judgment: 8 (30 x 22 = 660 columns of the 240 x 176 map).
    pub grid_n: i32,
    /// Area one column stands for in the chemistry, km2 (a tile is a
    /// kilometre, geology.rs/plates.rs: the map is 240 x 176 km).
    // judgment: 1 km2: the column is a sample of its N x N block, not the
    // block, so the realm's totals are the map's area over the sample's
    // times the sample's (`Realm::map_scale`, N x N).
    pub column_km2: f64,
    /// Length of an epoch, years: "An epoch is twenty million years"
    /// (geology.rs, `young_islands`; planet.rs `EPOCH_YEARS`).
    pub epoch_years: f64,
    // --- the setting of a cell (plates.rs, geology.rs geometry) ---
    /// A ridge: a cell on sea-floor crust this close to a diverging seam,
    /// tiles. plates.rs `heave_of`: a rift's floor drops where `d < 4`. Also
    /// the number of cells across a side's ridge strip, so how much axis a
    /// ridge cell stands for (1 / reach km).
    pub ridge_reach: i32,
    /// An arc: on the overriding plate of a converging seam whose other plate
    /// goes under, between this share of the range's reach and its whole
    /// reach. The reach is plates.rs `heave_of`'s: `12 + force / 8`.
    // judgment: the inner third of the range is the fore-arc (over the slab
    // shallower than the melting): no melt.
    pub arc_inner_share: f64,
    /// A plume's shield, tiles: sea floor `r = 7`, under a continent `r = 12`
    /// (geology.rs `plume`).
    pub plume_reach_ocean: i32,
    pub plume_reach_land: i32,
    // --- what a setting lays ---
    /// Plume excess over the ambient mantle, C: Herzberg et al. 2007 [39]
    /// ("typically about 200-300 C"; `island::Settings::plume_excess_c`).
    pub plume_excess_c: f64,
    /// Share of a ridge's crust that is the quenched extrusive top.
    // judgment: a quarter (pillows and dykes over a gabbro: no read source
    // splits the crust by layer).
    pub ridge_extrusive_share: f64,
    /// Total thickness of arc crust a column keeps over all the epochs it is
    /// an arc, m, shared out over them; and its intrusive share. The rest of
    /// what the arc melts leaves for the planet's store.
    // judgment: 20 km (a mature island arc's crust, the order of Izu-Bonin-
    // Mariana's; no source file read gives it); 3 parts in 4 intrusive (the
    // intrusive:extrusive ratio of arcs is several to one; not read).
    pub arc_total_m: f64,
    pub arc_intrusive_share: f64,
    /// A continental plate's basement, laid in epoch 0 from the arc melt, m.
    // judgment: 10 km of old arc crust stands for the continent (no
    // continental crust composition is a read source; the arc melt is, and
    // Schmidt & Jagoutz 2017 build the crust from arcs). The denudation takes
    // it from the top; where it runs out the same crust comes from below
    // (EXHUMATION, `top_up`).
    pub basement_m: f64,
    /// Density of the new crust and lava (kg/m3): `ridge::RHO_CRUST`.
    pub rho_crust: f64,
    /// CO2 of the plume's mantle source, ppm by mass: 440 (Tucker et al. 2019
    /// Table 1, the Kilauea mantle, `island::Settings::source_co2_ppm`). The
    /// ridge's and the wedge's is the planet's (`Spec::c_src_mol_kg`).
    pub plume_co2_ppm: f64,
    /// H2O of the plume source, ppm: Herzberg et al. 2007 [37] via
    /// `island::Settings::source_h2o_ppm` (570).
    pub plume_h2o_ppm: f64,
    /// Slab water for the wedge, Tg/Myr/m: Abers et al. 2020 Table 1,
    /// Nicaragua (`arc::NICARAGUA_LOSS_80_100`).
    pub slab_water_flux: f64,
    /// All the melt's CO2 degasses (to the sea if submarine, else the air).
    // judgment: yes; CO2 is far less soluble than the melt carries (`magma::
    // co2_solubility_ppm` is tens to hundreds of ppm at the seafloor, the
    // melt holds thousands).
    pub co2_degasses: bool,
    // --- the land ---
    /// Runoff by sky, m/yr: [Humid, Arid, Mild].
    // judgment: Humid is Dessert et al. 2003's Hawaii 1.612 (`island`); Mild
    // 0.3 (the order of the world's land runoff, not read); Arid 0.05.
    pub runoff_m_per_yr: [f64; 3],
    /// Soil air's CO2 above the free air's, atm: none in a world before life
    /// (the island chain's 2.6e-3 is a Hawaiian biosphere's).
    // judgment: 0.
    pub soil_excess_atm: f64,
    /// THE ZONES (`zones.rs`): the planet's global mean temperature spread over
    /// latitude and season by an energy-balance model, and the land weathered
    /// on the year of the realm's latitude (the share of it above freezing, at
    /// the warm season's mean, and what the frozen part carries); off, the land
    /// reads the one global mean as one steady temperature (`Climate::steady`:
    /// below 273.15 K a year frozen from end to end, which weathers only the
    /// frozen part's share, 0.04 or less; at or above, wet all year: the cliff
    /// the zones replace, with its floor).
    pub zones: bool,
    /// The realm's latitude, degrees north. `None`: where the model's annual
    /// zonal mean is the planet's global mean (35.3 deg for a two-mode profile,
    /// 37 for the Earth with its land), the climate the one-number thermostat
    /// stood for.
    // judgment: the map is 240 km, so one latitude; neither the cosmos nor the
    // geology gives the realm a latitude (the geology's own comment: "the map is
    // too small for its latitude to matter"), and its climate band (`Sky`) is
    // the epoch's wet and dry, not a place.
    pub zone_latitude_deg: Option<f64>,
    /// The radius of the window the relief is measured in, km: Montgomery &
    /// Brandon's "10-km-diameter window" (denudation.md 3.1).
    pub relief_radius_km: f64,
    /// The denudation's own settings (relief law, step sizes, the weathering
    /// column).
    // judgment: the column is `ColumnModel::DEEP` WITH its glass law (v0 and
    // v1.0 switched it off: the glass of an intrusion was water and a few
    // dozen moles of Si, which `denude`'s step control chattered on). Now only
    // quenched and erupted layers carry glass (THE GLASS), and it is real.
    // Two numerical judgments of the soil's run, each measured on this realm
    // (seed 22, all 24 epochs, `profile_steps`) and both for time, the land
    // being all of the realm's seconds. (1) At most 10 % of a phase's initial
    // moles in a step (`denude` runs 5 %): N = 32, 5 / 10 / 20 % give CO2
    // consumed 1.926e15, 1.936e15, 1.951e15 mol in 35, 22, 15 s; N = 8, 5 % ->
    // 10 % gives 3.9412e16 -> 3.9617e16 mol (+0.5 %), the loads of Ca, Mg, Na, K,
    // Si and HCO3 within 0.5 %, the mean depletion 0.1190 -> 0.1194, 104 -> 75
    // s. (2) At most 150 steps to a soil (`denude` 600): the soils that
    // reach the cap are those at E 10 to 16 m/Myr (a residence of 100 kyr and
    // more), whose reactions are over long before: N = 8 at 20 %, 600 -> 150
    // steps gives CO2 consumed 3.9946e16 -> 3.9947e16 mol, every load the same
    // to five figures, in 142 -> 55 s.
    pub denude: denude::Settings,
    /// The densities of the isostasy: the crust's and the mantle's, kg/m3.
    /// Turcotte & Schubert 2002 Section 2.2 (p. 130: "say rho_c = 2750 kg m-3
    /// ... say rho_m = 3300 kg m-3"; `isostasy.md`). Removing d of crust raises
    /// the column by d rho_c / rho_m and lowers the surface by d (1 - rho_c /
    /// rho_m).
    pub rho_continent: f64,
    pub rho_mantle: f64,
    /// Steps of the relief's integration per epoch (fourth-order), the most
    /// windows of the epoch the chemistry is run in, and how far E falls
    /// before a window ends.
    // judgment: 400 steps (50 kyr; the relief's own time scale is a Myr at its
    // fastest, E = 2.7 mm/yr at the cap), 3 windows at most, a window ends where
    // E has fallen to a quarter. The cost of the land is the number of soils
    // and every window is a soil per slab (a soil's run is as long for a
    // 5-Myr window as for the epoch: its length is the rock's residence, h /
    // E), so a factor 2 window (two windows for most columns) made the land
    // 2.5 times as dear; the weathering is a weak function of E (West et al.
    // 2005 alpha 0.37: a factor of two in E is a factor 1.3 in the flux) and
    // each window's E is the exact mean of its window.
    pub iso_steps: usize,
    pub iso_max_windows: usize,
    pub iso_window_ratio: f64,
    /// A land lava flow's glass, share of its melt's moles: Baynton basalt's
    /// 28 modal % glass (`weathering-profiles.md`, p. 744 of the paper), the
    /// one read figure for a flow's glass; and the share of its layer's mass
    /// under which a glass is only the rounding of a norm or a cooking.
    // judgment: the modal share taken for a mole share (glass 2.8 and the
    // minerals 2.9-3.3 g/cm3 differ by under 15 %); 1e-6 for the trace.
    pub flow_glass_share: f64,
    pub trace_glass_share: f64,
    /// The thickest pile a sea column takes, m: the clastic debris the land
    /// sheds goes to the nearest sea column with room under this, on to the
    /// next when it fills, and what no column has room for leaves for the
    /// planet's store (it bypasses the realm's shelf to the deep sea).
    // judgment: 10 km, a thick sedimentary basin (not read; v1.0 had 15 km, the
    // order of the deepest on Earth). The ground is not lowered by the
    // denudation and no basin subsides here, so without a limit the realm's seas
    // would take every metre the land sheds (hundreds of km). At 15 km the
    // bottom of a basin on a craton (39 mW/m2, 10 K/km) was cooked at 4 kbar and
    // over, 140 to 240 C: lawsonite and glaucophane in `thermo`'s minimisation,
    // a blueschist that the exhumation then brought to two surfaces of 660 columns
    // that never subducted; at 10 km the base of a basin is at 2.7 kbar.
    pub sea_pile_max_m: f64,
    /// THE DRAINAGE. Evaporation from a lake's surface, m/yr: a hollow the map
    /// fills is a lake that spills at its lip while the runoff of its catchment
    /// (runoff x catchment area) is at least this x the lake's area, else the
    /// lake is terminal (a closed basin: whatever drains to it stays).
    // judgment: 1.0 m/yr, the order of the open-water evaporation of the world's
    // lakes (not a read source; the Humid sky's 1.6 m/yr always spills, the Mild
    // 0.3 closes a lake over 30 % of its catchment, the Arid 0.05 over 5 %).
    pub lake_evap_m_yr: f64,
    /// A filled hollow is a lake where it is this deep (m) and 8-connected
    /// to this many such cells: the old geology's own (`geology/surface.rs`
    /// `waters`: "deep >= 5", a body under 4 cells "is a pond in a marsh").
    pub lake_min_depth_m: i32,
    pub lake_min_cells: usize,
    /// A river: a catchment of at least this many km2 (the old geology's
    /// `RIVER_KM2`, geology.rs `hollow`, itself a judgment there).
    pub river_km2: u32,
    /// The thickest a bed grows by taking its neighbour's rock, m: a thicker
    /// one starts a new bed, so the burial cooks each at its own depth.
    // judgment: 1 km.
    pub bed_max_m: f64,
    /// The shelf's accumulation rate, m/Myr: the median of the sixteen
    /// platforms of Simo 1989 Table 1 (linear rates 20 to 600 mm/ka =
    /// m/Myr; `carbonate-accumulation.md` s.5), which are the Myr-scale rates
    /// of an epoch (Milliman & Droxler 1995's carbonate shelves, 3.0e12 mol/yr
    /// over 10e6 km2 = 0.3 mol/m2/yr, are 17 m/Myr of 40 % porous aragonite and
    /// the banks and bays' 2.0e12 over 0.8e6 km2 = 140 m/Myr).
    // judgment: the median, 130 m/Myr (their geometric mean is 120).
    pub carbonate_rate_m_myr: f64,
    // --- the sea ---
    pub salinity: f64,
    /// The regional sea the rivers reach, metres of water over each sampled
    /// LAND column of epoch 0 (km3 of sea per km2 of land, times 1000).
    // judgment: 9000, the world's ocean per land area (1.335e9 km3 over
    // 1.49e8 km2; not read): the realm is part of a planet's ocean.
    pub ocean_m_per_land_column: f64,
    /// The regional sea trades with the open ocean on this time scale, years:
    /// `island::Settings::sea_mix_years`.
    // judgment: 1000 yr (the island chain's).
    pub sea_mix_years: f64,
    /// Sea columns grow carbonate in water shallower than this, m.
    // judgment: 200 m (a shelf's edge).
    pub shelf_depth_m: f64,
    /// A submarine eruption shallower than this fragments (hyaloclastite),
    /// deeper it is effusive (pillows): `island::Settings::fragment_depth_m`.
    pub fragment_depth_m: f64,
    /// Porosity (permille) and grain (log2 um) of a land lava, a gabbro and a
    /// shelf carbonate: the island chain's (`island::Settings`).
    pub lava_porosity_pm: u16,
    pub lava_grain_log2_um: i8,
    pub plutonic_grain_log2_um: i8,
    pub shelf_porosity_pm: u16,
    // --- the pan (THE PAN: a closed basin's evaporites) ---
    /// The most water one closed basin's pan starts its evaporation with, mol:
    /// the integer book of `brine` is an i64 (9.2e18 mol), and a basin's whole
    /// epoch of runoff (the sky's m/yr over its columns, over 20 Myr) is more.
    // judgment: 4e18 mol (7e16 kg), under half the i64. Past it the pan's
    // solutes start in this much water, so a wetter basin begins more
    // concentrated than its rivers (the first salt, calcite, is laid at the
    // same brine, only the dilute leg of the path is cut: `PanRow::capped`).
    pub pan_water_max_mol: i64,
    /// The share of the water the pan evaporates: to dryness within the
    /// Pitzer data (`brine::evaporate_salts` stops at its own `I_MAX` first).
    // judgment: 1 - 1e-9.
    pub pan_evaporated: f64,
    /// Porosity (permille) and grain (log2 um) of an evaporite bed: the
    /// island chain's lagoon salt's (`island.rs` `lagoon_step`).
    pub pan_porosity_pm: u16,
    pub pan_grain_log2_um: i8,
    /// Whether the pan's brine is held with the air's CO2 (`brine::evaporate_salts_gas`, Hardie
    /// & Eugster 1970's evaporation in equilibrium with the atmosphere) at the pCO2 the planet's
    /// thermostat gives the epoch; off: the carbonate system closed (v1.3).
    pub pan_gas: bool,
    // --- the cyclic salt (RAIN SALT) ---
    /// Whether the rain carries the sea's salt inland. Off: the pans hold no Cl or S (v1.3).
    pub rain_salt: bool,
    /// The chloride the rain deposits, kg Cl/ha/yr, at distance d km from the sea:
    /// D = A1 exp(-d/L1) + A2 exp(-d/L2), the two-exponential fit to 367 bulk-deposition
    /// observations over Australia (rain.md). The other ions come with it in the sea's own
    /// proportions (the sea store's).
    pub rain_cl_a1_kg_ha_yr: f64,
    pub rain_cl_l1_km: f64,
    pub rain_cl_a2_kg_ha_yr: f64,
    pub rain_cl_l2_km: f64,
    // --- the burial ---
    pub burial: bool,
    /// Heat flow at the surface, W/m2: a craton 0.039 (Western Australia) and
    /// a hot volcanic crust 0.092 (Basin and Range), geotherm.md Blackwell's
    /// province table (Q_S 92 and 39 mW/m2); a younger continent the mean of
    /// the two.
    // judgment: which province stands for which setting; the mean is 0.0655.
    pub q_craton: f64,
    pub q_terrane: f64,
    pub q_volcanic: f64,
    /// Age of sea floor that has no ridge in the history, Myr, when the
    /// history starts.
    // judgment: 60 Myr (the order of the ocean floor's mean age; not read).
    pub ocean_age_myr: f64,
    /// The youngest sea floor the half-space heat flow is taken at, Myr.
    // judgment: 1 Myr (a ridge cell's crust is a fraction of a Myr old and
    // the law's q goes as t^-1/2; v0's floor).
    pub min_heat_age_myr: f64,
    /// Deep-sea floor temperature, K: `island::Settings::seafloor_k`.
    pub seafloor_k: f64,
    /// Threads the denudation runs on (0: all the machine's). The answer is
    /// the same for any number.
    pub threads: usize,
    // --- the planet ---
    /// The planet's land against ours (1 = ours), for its own weathering
    /// closure (`planet::walker_weathering`).
    // judgment: 1 (an Earth's land; the cosmos gives the water as a depth
    // over the whole world, not a hypsometry).
    pub land_rel: f64,
    // --- the ocean floor (THE FLOOR, v1.5) ---
    /// Whether the oceanic columns' crust turns over every epoch (THE FLOOR): the
    /// previous pile leaves (subducts or passes off the map), a floor of a drawn
    /// age arrives. Off: v1.4's sea floor, which never moves.
    // judgment: on.
    pub floor_turnover: bool,
    /// Whether an arriving floor carries the sediment its age laid (the realm's own
    /// rate for the column, integrated over the floor's age before the epoch).
    // judgment: on.
    pub floor_sediment: bool,
    /// Whether the cover an arriving floor brings is PELAGIC (`pelagic_layers`): clay over the floor's whole age, and calcareous ooze
    /// while it lies above the CCD, from the planet's store, instead of the realm's own deposit on the column (rivers' debris near land,
    /// the shelf's carbonate) times the age, which on 60 Myr of floor is a few km of coastal fill. Off: v1.5's cover. Sources and
    /// numbers: source notes: pelagic.md.
    // judgment: on (open-ocean floor collects pelagic sediment).
    pub pelagic_cover: bool,
    /// Red clay's accumulation, m per Myr: 0.1-0.5 cm/kyr (Rothwell 2005 and Huneke & Mulder 2011, via Wikipedia "Pelagic sediment").
    // judgment: 3, the middle of the band.
    pub pelagic_clay_m_myr: f64,
    /// Calcareous ooze's accumulation on floor above the CCD, mol of calcite per km2 per Myr: the deep sea's 11e12 mol/yr (Milliman &
    /// Droxler 1995, Table 1) over the 0.48 of its 290e6 km2 that is ooze (Rothwell 2005).
    // judgment: that quotient (7.9e10): about 0.8 cm/kyr of ooze, inside the sourced 0.3-5 cm/kyr.
    pub pelagic_ooze_mol_km2_myr: f64,
    /// The CCD on Earth, m: the Pacific's 4200-4500 (Wikipedia "Carbonate compensation depth"). It is a pressure surface: on another
    /// planet its depth is this times Earth's gravity over its own.
    // judgment: 4350, and the pressure scaling; the CCD's history is not modelled.
    pub ccd_earth_m: f64,
    /// Pelagic calcifiers: the ooze's rate rises linearly from nothing at the first of these (Ma before the present) to the full rate at
    /// the second (Biogeosciences 16:2501: accumulation rates "increased from the Early Jurassic (~200 Ma) to the Early Cretaceous
    /// (~120 Ma)"). The realm has no life; this is Earth's calendar counted back from the last epoch.
    // judgment: (200, 120), linear.
    pub calcifiers_ma: (f64, f64),
    /// Whether the arcs run on the realm's own slab (THE ARC'S SLAB): the wedge's water and the slab CO2 are what the
    /// trench took down the epoch before (`Realm::supply`), the melt is Katz's wet melt at that water, and the arc's
    /// crust is that melt of the mantle the wedge passes (`arc::Wedge`: the descent rate times the fluxed layer). Off: v1.5's
    /// arcs, fed per km of trench by the planet's ledger (`planet::fluxes`) and making the planet's average arc magma.
    // judgment: on.
    pub arc_slab_fed: bool,
    /// Whether a turnover column keeps only its age's share of the epoch's deposit (THE RIDER); the rest rides with the plate. Off: it
    /// keeps all the epoch laid on it, on a floor that may be a year old.
    // judgment: on.
    pub floor_rider: bool,
    /// Whether the crust of the floor takes up sea water as it ages (THE ALTERED CRUST): bound H2O by layer (lavas, dikes, gabbros) and
    /// carbonate veins (CO2, with the Ca), at the sourced contents of `altered`, drawn from the sea (`Realm::sea_pays`, exactly) into the
    /// column's `alt` account; the floor that subducts carries it into the slab. Off: the crust is fresh (the bound water the melt kept
    /// and no veins), as it was until 11-26.
    // judgment: on (every ocean crust is altered by sea water: Alt 2003).
    pub hydrate_crust: bool,
    // --- the ground (THE GROUND, v1.6) ---
    /// Where the epoch's ground (land and sea, relief, rivers) comes from: `Topo::Map`, the geology's map of the epoch
    /// (`World::above`, v1.0-v1.5; `Settings::map()`), or `Topo::Physics`, the realm's own isostasy of its columns' piles from
    /// the second epoch (v1.6, THE GROUND; with THE OROGEN, v1.7, the default).
    // judgment: Physics (11-26). The geology's map puts ridges above the sea (the map's ridge cells stand tens to 150 m up, where a
    // ridge sits about 2.6 km deep by GDH1 and only a plume ridge like Iceland emerges), so its land is not the planet's; the realm's
    // own ground with the orogen keeps seed 22's land at about 0.56. Without the orogen (v1.6) its continents only erode (0.88 of
    // the map at the seed, 0.16 at the end): `orogeny: false`.
    pub topo: Topo,
    /// THE OROGEN (v1.7, `Topo::Physics` only): whether a converging seam shortens and thickens the continental plate that
    /// overrides it (and both plates of a collision), so mountains rise (Airy + flexure on the thickened columns) and the
    /// erosion wears them down. Off: v1.6's ground, whose continents only erode.
    // judgment: on.
    pub orogeny: bool,
    /// The share of the planet's convergence rate the overriding plate takes up as shortening of its own crust: Habel et al.
    /// 2023 (Solid Earth 14:17): "~ 8 cm yr-1" of Nazca-South America convergence at 20 S, of which "~ 1 cm yr-1" "has
    /// contributed to the deformation of the upper plate" (the megathrust takes the rest): 1 / 8. The check is Oncken et al.
    /// 2012's present Andean shortening rates, 4 to 14 mm/a (`orogeny.md` 1a, 1b).
    pub shorten_share: f64,
    /// The continental crust the realm stands for, km: Turcotte & Schubert 2002 Section 2.2's continent (35 km, density 2750;
    /// the datum's reference column), Cohen & Morgan 1986's s0 and Oncken et al. 2012's initial thickness (`orogeny.md` 1b,
    /// 2a). (Korenaga 2017's global mean is 41 km, `continental-crust.md`.) A column's crust at the seed is this plus the Airy root
    /// of its seed elevation (T&S 5.146: the crust of a land of height h is this + h rho_m / (rho_m - rho_c)).
    pub crust_km: f64,
    /// The thickest the crust grows by shortening, km: the crust Habel et al. 2023 report under the Central Andes' widest part
    /// ("thickest crust (70-80 km)", the mean taken). (Dewey 1988's "~ 70 km" limit is NOT verified, `orogeny.md`: not used.)
    pub crust_cap_km: f64,
    /// Whether the thickening tapers across the belt: the crust the shortening makes stands at its cap at the seam and falls
    /// linearly to the crust it had at the seed at the belt's far edge (the old geology's own range, plates.rs `heave_of`: its
    /// rise is linear in the distance from the seam, `f 3 (r - d) / 2 r`); off: the whole belt is thickened alike, to the cap,
    /// and its edge is a cliff of up to 40 km of crust (5 km of ground in a block or two).
    // judgment: on. A cliff of that height at the belt's edge is stripped at the relief law's greatest rate (Montgomery &
    // Brandon's cap, 2.7 mm/yr) every epoch, which doubled the cost of the epochs (N = 16: 416 -> 780 CPU-s) and made the
    // closed basins at its foot take the debris (a 21 km pile of it on a stiff plate stood 15 km high); the thin sheet's own
    // thickening decays away from the boundary (Cohen & Morgan 1986: thickest at the punch's corner).
    pub belt_taper: bool,
    /// Whether the surface loads (lava, debris, carbonate, salt, and the rock the rain strips) are
    /// supported by the plate's flexure (`flex.rs`, Te from the 450 C isotherm) and not locally. Off:
    /// every column floats alone (local Airy).
    // judgment: on.
    pub flex_ground: bool,
    /// Whether a continental column's lithosphere adjusts to the heat flow of its setting (the
    /// thermal buoyancy of its conductive geotherm), on `thermal_tau_myr`.
    // judgment: on.
    pub thermal_ground: bool,
    /// Whether the sea level is the one that holds the window's epoch-0 volume of water (the window
    /// stands for the planet's sample of ocean); off: the datum, Earth's reference column's (a continent 35 km
    /// thick of density 2750 stands at the sea, T&S 2.2; the geology's sea of epoch 0 is the seed's), for ever.
    // judgment: OFF. On, the window's ocean (12 % of the map's cells at the seed) fixes the sea level by its
    // own volume: every 100 m of mean depth the floors gain or lose moves the sea 800 m (measured: -1 km at
    // epoch 1, -15 km by epoch 5): a sample of a planet's ocean this small does not hold the planet's water.
    pub sea_by_volume: bool,
    /// Thermal expansion of the mantle, 1/K: GDH1's 3.1e-5 (Stein & Stein 1992; Parsons & Sclater
    /// 3.2e-5): the mantle's density at the planet's T_P is Katz's 3300 at McKenzie's 1315 C less
    /// alpha per K.
    pub alpha_mantle: f64,
    /// The time a continental lithosphere takes to adjust to a new heat flow, Myr: the e-folding of
    /// GDH1's plate model, 1 / 0.0278 (`flex::GDH1_EXP_RATE`).
    pub thermal_tau_myr: f64,
    /// Conductivity of the lithosphere's conductive geotherm, W/m/K: Sandwell's 3.3
    /// (`heat::OCEAN_K_W_M_K`).
    pub k_lithosphere: f64,
    // --- the magmas (THE TRACES, THE ARC MAGMA, THE ANATEXIS) ---
    /// THE TRACES: the mantle source carries the planet's twelve trace elements and its sulphur
    /// (`mantle::silicate_trace_source`, the S of the oxides) through every melt: a ridge's
    /// (`ridge::parcel_traced`), an arc's (`arc::arc_parcel_traced`), a plume's (`primary`), so
    /// every layer's element book holds El 23-34 and S. Off: the realm's melts are the ten
    /// oxides and the water, as before 11-26.
    // judgment: on.
    pub traces: bool,
    /// THE ARC MAGMA: an arc's melt goes down its liquid line of descent (`crust::differentiate_melt`, the path from the
    /// arc column's Moho), the dense cumulates found into the mantle store, the kept cumulates and the frozen liquid are
    /// the column's crust, the gases (H2O, CO2, S) leave for the sea and the air, the fluid-borne traces go to the column's ore
    /// record, the gems the melt saturates are recorded. The arc melt carries `crust::ARC_CO2_PPM` of CO2 (paid by the mantle
    /// store) instead of the planet's fixed source CO2. Off: the arc's melt is laid whole (v1.7).
    // judgment: on.
    pub arc_magma: bool,
    /// The deepest and the shallowest Moho an arc melt's path starts from, km (the path's pressure is that crust's
    /// at 2830 kg/m3, `crust::Settings::moho_p_kbar`), and the step that Moho is rounded to (the cache's key: to the nearest, a metre).
    // judgment: 25 km is 0.7 GPa, where `MeltPath`'s path ends (a Moho shallower than that would run the path down); 54 km is
    // 1.5 GPa, the garnet-bearing arc root of Jagoutz & Kelemen, inside the G25 melt's valid range (2.0 GPa wet); the Moho to the metre (a 5 km bin put a path up to 2.5 km, 0.7 kbar, off its column's, and a path's shares are a jagged function of the Moho: a layer founds or not within a km).
    pub arc_moho_km: (f64, f64),
    pub arc_moho_step_km: f64,
    /// THE ANATEXIS: a buried sediment (clastic or regolith bed, cooked or not) whose burial passes the muscovite breakdown
    /// (`anatexis::MS_BREAKDOWN_T_C`, the low end) melts (`anatexis::melt_layer` at the bed's own pressure and temperature); a
    /// melt that reaches the escape threshold segregates, in exact moles, rises as granite to the upper crust (a bed of
    /// intrusive granite where the pressure is `anatexis::PEGMATITE_P_KBAR`), and the granite goes down the pegmatite path
    /// (`anatexis::granite_to_pegmatite`) whose gems are recorded.
    // judgment: on.
    pub anatexis: bool,
    /// The temperature at which a bed's burial is tested for melting, C: `anatexis::MS_BREAKDOWN_T_C` low end, the muscovite
    /// breakdown of Weinberg & Hasalova 2015.
    pub anatexis_min_t_c: f64,
    /// THE CAVES (`caves.rs`): the limestone above its base level, in the zone of the water table, grows passages by
    /// `karst`'s conduit; a base level that falls leaves them dry, and they decorate; the passages are the cave levels
    /// of the column's history. Every number in it is sourced or a `judgment:` there. Off: no caves.
    pub karst: caves::Set,
    /// THE LAVA TUBES (`tube.rs`): the pahoehoe a sustained eruption of fluid basalt makes on a slope runs in a roofed tube that
    /// is left open when the supply stops; the lava laid over it fills it, the rain unroofs it, the water table drowns it. Every
    /// number in it is sourced or a `judgment:` there. Off: no tubes.
    pub tubes: tube::Set,
    /// THE PRESENT'S CLOCK (`clock.rs`): the last epoch ends now, and the last `edifice_years` of it (the plume lava on land, the
    /// tubes made in it) and the last `window_years` of its water table (the cave levels) are run on their own clock, so the
    /// present holds what the last Myr made. Off: the realm of before the clock, bit for bit.
    pub clock: clock::Set,
    /// THE GROUND WATER (`ground.rs`): the water table from the recharge, the rock's permeability and the ground's elevations, in place of the
    /// constant offset from the base level the caves and the tubes read. Off: the old realm, bit for bit.
    pub ground: ground::Set,
    /// THE RIVERS (`river.rs`, `river_realm.rs`): the bed's incision by stream power on the drainage network, with its slot taken from the
    /// column's stack and its depth read by the relief law. Off: the old realm, bit for bit.
    pub river: river::Set,
    /// ONE WATER (`realm_water.rs`, HANDOFF-FIRST-PRINCIPLES.md "ONE WATER DESIGN"): the erosion reads the water that is really in the streams. A
    /// ground-water pass on the ground an epoch STARTS on (with the epoch's sky, after its melts are laid) gives every map cell its stream runoff
    /// q_s = overland + its springs' discharge; the relief law reads the column's block mean of it in place of the sky's one number (W2), the rivers
    /// sum it down the D8 tree (W3), a carbonate top bed's background is what its water dissolves (W4), and the present's young lava sheds its own
    /// overland share only (W5). Needs `ground.on` (`Realm::new` says so if it is off). Off: the realm bit for bit as it was.
    // judgment: on (the lead's decision of 11-28, after the run's numbers: P4 of the design, REPORT BEFORE DEFAULT). Off: the old realm, bit for bit.
    pub one_water: bool,
    /// ONE WATER W4 (AMENDED): the share s of a carbonate top bed's water hunger that the epoch's lowering of the surface takes, E_sol = net x s x ceq(T, soil
    /// air) x V_calcite. The water runs up to the kinetic switch of the rate law quickly and the slow remainder is the conduits': over an epoch the whole
    /// uptake to the foot of the epikarst comes off the column (White 2007 p. 46 Eq. [2], the 1984 law: infiltrating water "assumed to reach equilibrium" at the
    /// base of the epikarst; Gabrovsek 2007 p. 10-11: the lowering of a column is 'maximal' once the removed thickness is over twice the saturation length;
    /// karst-denudation.md 11a, 11b). The default is the switch saturation of the law the caves run: `caves::build` runs `karst::Kinetics::dreybrodt()`
    /// (caves.rs), whose switch is `karst::SWITCH_C` (cs = 0.9 ceq, Dreybrodt, Gabrovsek & Romanov 2005). Cucchi et al.'s 0.5 and Gabrovsek's 0.3 are what a
    /// micrometer on the bare surface reads in years, not the epoch's lowering: printed in B2 only.
    pub one_water_saturation: f64,
    /// A MINERAL IS NOT GLASS (`norm::norm_moles_with`): the feldspathoids of a silica-deficient melt (nepheline, leucite) are the phases
    /// `Phase::Nepheline` and `Phase::Leucite` in the beds the melts make, not glass or pore fluid. Off: the old realm, bit for bit.
    pub feldspathoids: bool,
    /// THE ROCK'S WATER IN THE CAVES AND THE TUBES (`realm_drip.rs`, `Realm::drips`): the water that drips into a lava tube or a limestone cave at the present is made by
    /// the weathering of the rock over it. Off: the old column, as every caller of `speleo::grow` has always run it (the roof's beds as they are, one box a bed, closed
    /// to CO2 under 2 m, every grain bare to the water). On: the cured column of the water-in-the-rock work (the rock front on a lava roof, the air in the rock at the
    /// roof's own permeability from the ground water's law for its rock and age, the solver converging, the sinks' bundles carried, no aluminium spent twice) and the roof
    /// cut by the rule for callers (`speleo::slice_roof`). It reads the finished realm and changes nothing the play computes: every row, bed and book is the same
    /// either way.
    // judgment: ON (the lead's measurement of 11-28, HANDOFF-FIRST-PRINCIPLES.md "THE DRIPS MEASURED AT N=8": the old column's solver is unmet at every step
    // on a limestone roof and its water leaves 7 to 16 m of limestone at SI calcite -4.3; the cured column leaves it at calcite's saturation. It changes nothing
    // the play computes).
    pub rock_water: bool,
    /// ONE HISTORY (`realm_globe.rs`): a seed whose globe record is kept plays its epochs from the globe's history at the realm's place
    /// (setting, sea level, uplift, latitude, rates). Off, or a seed with no record: the realm's own history, bit for bit as before.
    pub globe: bool,
    /// ONE GROUND (`realm_ground.rs`): in the last `one_ground_epochs` grounds of the history the mantle's flow (a dynamic topography held to its
    /// sourced amplitude, wavelength and rate) lifts and lowers the columns toward the sealed settings' 1 km map (`World::ground_target`, which
    /// `World::of_seed` reads from `settings::Settings::of` when this is on); what it cannot reach is reported. Off: the realm's own end ground,
    /// bit for bit as before.
    pub one_ground: bool,
    /// ONE GROUND: how many grounds, counting the end one, the mantle's flow is moved at (evidence-picked 12-03, seed 22 at N = 32: 1, the end
    /// ground only, ends nearest the settings' (the columns' miss rms 1199 m; 2: 1382, 3: 1250, off 1325): a field moved at an earlier ground is
    /// a forecast the last epoch's own change of the ground does not follow).
    pub one_ground_epochs: usize,
    /// ONE GROUND v3 (`realm_ground.rs`, THE GLOBE'S CRUST): the old geology's plates take the globe's present crust kind under the map (a seed with
    /// a kept record), the seams' downgoing plate follows, a plate whose kind changed starts at the globe's height. Off: as before, bit for bit.
    pub globe_crust: bool,
    /// REALM RIFT, THE BASE LEVEL AS A REALM LAW (Powell 1875; `Realm::iso_path_cut`): a land column strips at most what lowers its surface to the sea,
    /// its plate's rise under the unloading counted. ANOXIC v4 built it under `iron4.base_level` (on in `anoxic4()`); this is the same law for the
    /// whole realm, whatever else is on. Off: as before, bit for bit (the near-sea land of the default realm flips land and sea every epoch).
    pub base_level: bool,
    /// REALM RIFT, THE REALM STRETCHES (`realm_rift.rs`): where the globe's record says the realm's parcel was stretched, each continental column of the
    /// window takes its own beta from GLOBE LAND v9's taper and the globe's own McKenzie / T&S 4.232 reference height (the Airy drop of its thinned
    /// crust, then the lithosphere's heat decaying), as its departure from the window's mean (the globe's mean is held as before). Off: as before.
    pub rift_stretch: bool,
    /// REALM RIFT, A PROBE AND NOT A HISTORY (only read under `rift_stretch`; 0 = the record as it stands): read the record's stretching this many
    /// epochs EARLIER than the globe made it (ground `t` takes the record's ground `t + shift`, its age growing on past the record's end), to ask what
    /// a platform that is stretched while the iron sea lays its beds would keep. Seed 22's own rift is -56 Ma (ground 22), 16 epochs after the iron
    /// sea's beds (grounds 4 and 6); the history it plays is not changed.
    pub rift_shift: usize,
    /// REALM IRON v2, THE FOOTPRINT AS THE EPOCH'S MEAN (`realm_rift.rs::foot_at`): the continental height the window is held to during an epoch is the
    /// mean of the globe's footprint at the epoch's two bounding grounds (the trapezoid rule on the parcel's track), not the footprint of the one ground
    /// that starts it: the footprint of one instant is the scatter of a handful of 171 km cells (seed 22, grounds 4-7: 198, 447, 182, 878 m). Off: as before.
    pub foot_epoch_mean: bool,
    /// REALM IRON v2, THE PIN LETS THE WINDOW SAG (`realm_rift.rs::window_sag_m`): the window's continental mean stands at the globe's footprint plus the
    /// plate's deflection under the weight of the window's own precipitates (the iron sea's, the shelf's carbonate, the pans'), which the globe's record does not
    /// carry, by the plate's own Te (the share of the load the plate bears beneath the window, not the Airy whole). Off: the mean is the footprint's, as before.
    pub pin_load: bool,
    /// ANOXIC v3, THE IRON SEA'S TWO WATERS (`IronSea3`; on with `Settings::anoxic`, read only under it).
    pub iron3: IronSea3,
    /// ANOXIC v4, WHERE THE IRON FORMATION LIES (`IronSea4`; on with `Settings::anoxic4`, read only under v3).
    pub iron4: IronSea4,
}

/// Where an epoch's ground comes from (`Settings::topo`).
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum Topo {
    /// The old geology's map of the epoch (`World::above`).
    Map,
    /// The realm's own: the isostasy of every column's pile (THE GROUND).
    Physics,
}

impl Settings {
    /// Whether the realm makes its own ground (`Topo::Physics`).
    pub fn physics(&self) -> bool {
        self.topo == Topo::Physics
    }

    /// The realm on the geology's map (`Topo::Map`: v1.0-v1.5's ground, soils stepping by at most 10 % of a phase's moles), as the
    /// default was until 11-26: the comparison mode.
    pub fn map() -> Settings {
        let d = Settings::default();
        Settings { topo: Topo::Map, denude: denude::Settings { max_step_share: 0.1, ..d.denude.clone() }, ..d }
    }

    /// THE AIR WITHOUT OXYGEN (module doc): these settings with the realm's land weathering (its soils and slabs, `denude` through
    /// `weather::ColumnModel::anoxic`) under the air the planet has, which holds no O2. The switch is `denude.model.anoxic`; off by default.
    pub fn anoxic(mut self) -> Settings {
        self.denude.model.anoxic = true;
        self.iron3.on = true;
        self
    }

    /// ANOXIC v4 (`IronSea4`): v3's two waters with the sea floor's share of the planet's precipitate by area, the shelf's room shared by
    /// what the epoch brings it, the cover's compaction, and the vents' and the sea's manganese. Off by default.
    pub fn anoxic4(mut self) -> Settings {
        self.denude.model.anoxic = true;
        self.iron3.on = true;
        self.iron4.on = true;
        self.iron4.base_level = true;
        self
    }

    /// ANOXIC v2's sea under the anoxic air (one sea box, no vents; `Realm::iron_sea`): for comparison with v3.
    pub fn anoxic_v2(mut self) -> Settings {
        self.denude.model.anoxic = true;
        self.iron3.on = false;
        self
    }

    /// Whether the realm's land weathers under an air without O2 (`Settings::anoxic`).
    pub fn anoxic_on(&self) -> bool {
        self.denude.model.anoxic
    }
}

impl Default for Settings {
    fn default() -> Settings {
        Settings {
            grid_n: 8,
            column_km2: 1.0,
            epoch_years: planet::EPOCH_YEARS,
            ridge_reach: 4,
            arc_inner_share: 1.0 / 3.0,
            plume_reach_ocean: 7,
            plume_reach_land: 12,
            plume_excess_c: 200.0,
            ridge_extrusive_share: 0.25,
            arc_total_m: 20_000.0,
            arc_intrusive_share: 0.75,
            basement_m: 10_000.0,
            rho_crust: ridge::RHO_CRUST,
            plume_co2_ppm: 440.0,
            plume_h2o_ppm: 570.0,
            slab_water_flux: arc::NICARAGUA_LOSS_80_100,
            co2_degasses: true,
            runoff_m_per_yr: [1.612, 0.05, 0.3],
            soil_excess_atm: 0.0,
            zones: true,
            zone_latitude_deg: None,
            relief_radius_km: 5.0,
            sea_pile_max_m: 10_000.0,
            lake_evap_m_yr: 1.0,
            lake_min_depth_m: 5,
            lake_min_cells: 4,
            river_km2: 25,
            bed_max_m: 1_000.0,
            // judgment: the glass law is on (see `Settings::denude`).
            // judgment: the weathering zone under the soil is off (`zone_m` 0): denude.rs's own default
            // (11-25, `ZONE_KAUAI_TYPICAL_M`, 18.3 m) makes every slab's weathering ten to thirty times
            // dearer (a closed layer's steps), which took the realm's N = 8 land from 70 s to many minutes,
            // and it changes the weathering law this realm's v1.1 numbers were made with. Set it to
            // `denude::Settings::default().zone_m` to run the realm with the zone.
            // judgment (the orogeny, 11-25): the soils step by at most 20 % of a phase's moles, not 10 %. The land the orogeny keeps up
            // is 2.3 times the CPU of the map's realm at 10 % (N = 8: 5890 CPU-s against 2558); at 20 % it is 4128 CPU-s with the same land
            // (10994 land column-epochs against 11069), and the coarse step costs what `Settings::denude` measured for N = 32: 5 / 10 / 20 %
            // give CO2 consumed 1.926e15, 1.936e15, 1.951e15 mol (+0.8 % from 10 to 20). `Settings::map()` keeps the 10 %.
            denude: denude::Settings { model: ColumnModel::DEEP, max_step_share: 0.2, max_steps: 150, zone_m: 0.0, ..denude::Settings::default() },
            rho_continent: 2750.0,
            rho_mantle: 3300.0,
            iso_steps: 400,
            iso_max_windows: 3,
            iso_window_ratio: 4.0,
            flow_glass_share: 0.28,
            trace_glass_share: 1.0e-6,
            carbonate_rate_m_myr: 130.0,
            salinity: 35.0,
            ocean_m_per_land_column: 9000.0,
            sea_mix_years: 1000.0,
            shelf_depth_m: 200.0,
            fragment_depth_m: 200.0,
            lava_porosity_pm: 100,
            lava_grain_log2_um: 10,
            plutonic_grain_log2_um: 10,
            shelf_porosity_pm: 400,
            pan_water_max_mol: 4_000_000_000_000_000_000,
            pan_evaporated: 1.0 - 1.0e-9,
            pan_porosity_pm: 100,
            pan_grain_log2_um: 8,
            pan_gas: true,
            rain_salt: true,
            rain_cl_a1_kg_ha_yr: 84.0,
            rain_cl_l1_km: 25.0,
            rain_cl_a2_kg_ha_yr: 17.0,
            rain_cl_l2_km: 279.0,
            burial: true,
            threads: 0,
            q_craton: 0.039,
            q_terrane: 0.0655,
            q_volcanic: 0.092,
            ocean_age_myr: 60.0,
            min_heat_age_myr: 1.0,
            seafloor_k: 280.0,
            land_rel: 1.0,
            floor_turnover: true,
            floor_sediment: true,
            pelagic_cover: true,
            pelagic_clay_m_myr: 3.0,
            pelagic_ooze_mol_km2_myr: 11.0e12 / (0.48 * 290.0e6) * 1.0e6,
            ccd_earth_m: 4350.0,
            calcifiers_ma: (200.0, 120.0),
            arc_slab_fed: true,
            floor_rider: true,
            hydrate_crust: true,
            topo: Topo::Physics,
            orogeny: true,
            shorten_share: 1.0 / 8.0,
            crust_km: 35.0,
            crust_cap_km: 75.0,
            belt_taper: true,
            flex_ground: true,
            thermal_ground: true,
            sea_by_volume: false,
            alpha_mantle: flex::GDH1_ALPHA,
            thermal_tau_myr: 1.0 / flex::GDH1_EXP_RATE,
            k_lithosphere: heat::OCEAN_K_W_M_K,
            traces: true,
            arc_magma: true,
            arc_moho_km: (25.0, 54.0),
            arc_moho_step_km: 0.001,
            anatexis: true,
            anatexis_min_t_c: anatexis::MS_BREAKDOWN_T_C.0,
            karst: caves::Set::default(),
            tubes: tube::Set::default(),
            clock: clock::Set::default(),
            ground: ground::Set::default(),
            river: river::Set::default(),
            one_water: true,
            one_water_saturation: karst::SWITCH_C,
            feldspathoids: false,
            rock_water: true,
            // (12-02 lead: off by default until ONE HISTORY's gate, its before/after maps and the lead's look are in; the rock
            // and crust do not yet follow the globe. Turn on per run with `globe = true`)
            globe: false,
            // (ONE GROUND, 12-02: opt-in until the lead's look)
            one_ground: false,
            one_ground_epochs: 1,
            globe_crust: false,
            base_level: false,
            rift_stretch: false,
            rift_shift: 0,
            foot_epoch_mean: false,
            pin_load: true, // default since 12-06 (lead, on REALM IRON v3: neutral on the old globe, the main iron gain on v14); false gives v2 back
            iron3: IronSea3::default(),
            iron4: IronSea4::default(),
        }
    }
}

// ---------------------------------------------------------------------------
// The setting of a cell
// ---------------------------------------------------------------------------

/// What a cell is in an epoch.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum Site {
    Ridge = 0,
    Arc = 1,
    Plume = 2,
    /// Continent, basin, old sea floor: nowhere the plates make melt.
    Interior = 3,
}

pub const SITES: [Site; 4] = [Site::Ridge, Site::Arc, Site::Plume, Site::Interior];

impl Site {
    pub fn name(self) -> &'static str {
        match self {
            Site::Ridge => "ridge",
            Site::Arc => "arc",
            Site::Plume => "plume",
            Site::Interior => "interior",
        }
    }
    fn of(u: u8) -> Site {
        SITES[usize::from(u).min(3)]
    }
    fn letter(self) -> char {
        match self {
            Site::Ridge => 'R',
            Site::Arc => 'A',
            Site::Plume => 'P',
            Site::Interior => '.',
        }
    }
}

/// One seam as the plates print it: the two plates, the regime and force per
/// age, and the plate that goes under per age.
pub type SeamInfo = (u8, u8, [Regime; 2], [i32; 2], [Option<u8>; 2]);

/// What the plates and plumes of a seed say, over the whole map, per epoch,
/// and what the geology said of the ground (land or sea): everything the
/// realm reads of the geology.
pub struct World {
    pub seed: u32,
    /// Per epoch, per map cell (`geology::at`).
    pub site: Vec<Vec<u8>>,
    /// Metres of lava a plume piles in the epoch at the cell (0 outside one).
    pub plume_m: Vec<Vec<i16>>,
    /// Per epoch, per map cell: the distance in fifths of a tile (km / 5)
    /// from the seam that makes the cell a ridge or an arc (`u16::MAX` for
    /// any other cell), and the width in cells of the strip that cell is in
    /// (a ridge's `ridge_reach`, an arc's reach times its melting share; 0
    /// for any other cell).
    pub far: Vec<Vec<u16>>,
    pub zone: Vec<Vec<u8>>,
    /// Metres above that epoch's sea level (negative: under the sea).
    pub above: Vec<Vec<i16>>,
    pub plate: Vec<u8>,
    pub plate_crust: Vec<Crust>,
    pub skies: Vec<Sky>,
    pub seams: Vec<SeamInfo>,
    /// The plumes: where it rises, sea floor or not, flux (m of rock an epoch).
    pub plumes: Vec<((i32, i32), bool, i32)>,
    /// Per epoch: the length of the map's trenches, km (the converging seams one of whose plates
    /// goes under: their boundary cells, a km each, over two, a seam being a cell wide on both
    /// its sides; a staircase on a diagonal comes out a quarter short).
    pub trench_km: Vec<f64>,
    /// Per age of the plates (`Tectonics::age_of`: 0 for the first epochs, 1 after), per map cell: the
    /// distance in fifths of a tile (km / 5) from the nearest diverging seam of the cell's plate, where
    /// that plate is oceanic and has such a seam on the map (its ridge is ON the map: the floor of the
    /// plate is as old as that distance over the half rate), else `u16::MAX` (its ridge is off the map).
    pub ridge_far: [Vec<u16>; 2],
    /// Per age: the plates that go under at a trench of the map.
    pub trenches: [Vec<Trench>; 2],
    /// THE OROGEN. Per age of the plates, per map cell: for a continental cell whose plate is shortened by a converging seam
    /// (the plate that overrides a trench, or either plate of a collision of two lands) and that lies within the seam's range,
    /// the distance from that seam (fifths of a tile), else `u16::MAX`; and the width of that range in tiles (0 for any other
    /// cell). The range is plates.rs's own (`heave_of`: `12 + force / 8` over a trench, `14 + force / 6` for two lands).
    pub belt_far: [Vec<u16>; 2],
    pub belt_reach: [Vec<u8>; 2],
    /// ONE HISTORY: the globe's drive (`realm_globe::Drive`) when the realm plays the globe's history, and per epoch the plate layout
    /// of the map (the index of the fields above that are per age: `Tectonics::age_of` without a drive).
    pub drive: Option<Arc<realm_globe::Drive>>,
    pub ages: Vec<usize>,
    /// ONE GROUND: the sealed settings' end ground the realm is steered to (`Settings::one_ground`), `None` when off.
    pub ground_target: Option<Arc<one_ground::GroundTarget>>,
}

/// A plate that goes under at a converging seam of the map (plates.rs `under`), for one age of the
/// plates: its trench's length, and how far from its own ridge the floor that reaches the trench is.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Trench {
    pub plate: u8,
    /// Length of the trench, km (`World::trench_km`'s way: boundary cells over two).
    pub km: f64,
    /// The mean distance from the plate's own ridge (on the map) of the cells of the plate within
    /// `TRENCH_ZONE_TILES` of the trench, km; none if the plate's ridge is off the map.
    pub ridge_km: Option<f64>,
}

/// The cells of a down-going plate this close to its trench, tiles, are the floor that reaches it.
const TRENCH_ZONE_TILES: u16 = 3;

/// What `classify` says of the map in one epoch.
pub struct Classified {
    pub site: Vec<u8>,
    pub plume_m: Vec<i16>,
    pub far: Vec<u16>,
    pub zone: Vec<u8>,
}

impl World {
    /// Play the seed's geology once, watching each epoch's ground, and classify
    /// every cell of every epoch from its plates and plumes.
    pub fn of_seed(seed: u32, set: &Settings) -> World {
        World::of_seed_on(seed, set, if set.globe { realm_globe::Drive::kept(seed) } else { None })
    }

    /// `of_seed` on a record given (REALM IRON v4): the globe's drive the realm plays when `Settings::globe` is on, in place of the seed's kept record.
    /// The kept record is the default globe's now (`Land::standard()`), whose parcel for seed 22 stands in the sea until -260 Myr and has no stretching;
    /// the tests of the realm's stretching, rift and footprint read the old globe's record (a continental parcel in every spot, stretched at -56 Ma)
    /// through this, as a fixture.
    pub fn of_seed_on(seed: u32, set: &Settings, drive: Option<Arc<realm_globe::Drive>>) -> World {
        let mut above: Vec<Vec<i16>> = Vec::new();
        let mut g = Geology::watched(seed, |t, g| {
            if t < EPOCHS {
                above.push((0..N).map(|i| (g.height(i) - g.sea).clamp(-30000, 30000) as i16).collect());
            }
        });
        if set.globe_crust {
            one_ground::lay_globe_crust(&mut g, &mut above, seed, set);
        }
        let mut w = World::from_geology(&g, above, set);
        if set.globe {
            if let Some(d) = drive {
                w.on_globe(&g, set, d);
            }
        }
        if set.one_ground {
            w.ground_target = Some(Arc::new(one_ground::GroundTarget::of_settings(&crate::world::settings::Settings::of(seed))));
        }
        w
    }

    /// ONE HISTORY: play the globe's history at the realm's place (`realm_globe.rs`): each epoch's plate layout (the old geology's
    /// age with a converging seam where the globe has a trench or arc in reach, its diverging age where only ridges), the sites of
    /// the kinds the globe does not run there turned to interior, the trench's length zero where none runs, and the continental
    /// cells' heights shifted together so their mean at the start is the globe's continental mean over the footprint.
    pub fn on_globe(&mut self, g: &Geology, set: &Settings, d: Arc<realm_globe::Drive>) {
        let conv_age = (0..2).find(|&a| g.tect.seams.iter().any(|s| s.regime[a] == Regime::Converge && s.under[a].is_some()));
        let div_age = (0..2).find(|&a| g.tect.seams.iter().any(|s| s.regime[a] == Regime::Diverge));
        for t in 0..EPOCHS {
            let e = d.epochs[t];
            let age = if e.trench || e.arc { conv_age } else if e.ridge { div_age } else { None }.unwrap_or(Tectonics::age_of(t));
            self.ages[t] = age;
            let c = classify_as(g, t, age, set);
            let (mut site, mut far, mut zone) = (c.site, c.far, c.zone);
            for i in 0..N {
                let off = match Site::of(site[i]) {
                    Site::Arc => !e.arc,
                    Site::Ridge => !e.ridge,
                    _ => false,
                };
                if off {
                    site[i] = Site::Interior as u8;
                    far[i] = u16::MAX;
                    zone[i] = 0;
                }
            }
            self.site[t] = site;
            self.far[t] = far;
            self.zone[t] = zone;
            self.plume_m[t] = c.plume_m;
            self.trench_km[t] = if e.trench { g.tect.seams.iter().filter(|s| s.regime[age] == Regime::Converge && s.under[age].is_some()).map(|s| f64::from(s.cells) / 2.0).sum::<f64>() } else { 0.0 };
        }
        // each epoch's map's continental heights (the start's is the realm's own ground's seed; `Topo::Map` plays them all):
        // their mean is the globe's continental mean over the footprint at that ground, the old map's relief within it
        let cont: Vec<usize> = (0..N).filter(|&i| self.plate_crust[usize::from(self.plate[i])] != Crust::Ocean).collect();
        for (k, a) in self.above.iter_mut().enumerate() {
            let foot = d.spots[k.min(d.spots.len() - 1)].foot_cont_m;
            if !foot.is_finite() || cont.is_empty() {
                continue;
            }
            let mean = cont.iter().map(|&i| f64::from(a[i])).sum::<f64>() / cont.len() as f64;
            let shift = (foot - mean).round();
            for &i in &cont {
                a[i] = (f64::from(a[i]) + shift).clamp(-30000.0, 30000.0) as i16;
            }
        }
        self.drive = Some(d);
    }

    /// The map's plate layout in epoch `t` (the index of the per-age fields).
    pub fn age(&self, t: usize) -> usize {
        self.ages.get(t).copied().unwrap_or_else(|| Tectonics::age_of(t))
    }

    /// The distance (fifths of a tile) from the nearest diverging seam of the cell's plate in epoch `t` (`ridge_far` of the epoch's
    /// layout), `u16::MAX` where the plate's ridge is off the map or the globe runs no ridge there.
    pub fn ridge_far_at(&self, t: usize, cell: usize) -> u16 {
        if self.globe_epoch(t).is_some_and(|e| !e.ridge) {
            return u16::MAX;
        }
        self.ridge_far[self.age(t)][cell]
    }

    /// The map's trenches in epoch `t` (`trenches` of the epoch's layout; none where the globe runs no trench there).
    pub fn trenches_at(&self, t: usize) -> Vec<Trench> {
        if self.globe_epoch(t).is_some_and(|e| !e.trench) {
            return Vec::new();
        }
        self.trenches[self.age(t)].clone()
    }

    /// The globe's epoch `t`, if the realm plays the globe's history.
    pub fn globe_epoch(&self, t: usize) -> Option<realm_globe::EpochDrive> {
        self.drive.as_ref().and_then(|d| d.epochs.get(t).copied())
    }

    pub fn from_geology(g: &Geology, above: Vec<Vec<i16>>, set: &Settings) -> World {
        let mut site = Vec::new();
        let mut plume_m = Vec::new();
        let mut far = Vec::new();
        let mut zone = Vec::new();
        for t in 0..EPOCHS {
            let c = classify(g, t, set);
            site.push(c.site);
            plume_m.push(c.plume_m);
            far.push(c.far);
            zone.push(c.zone);
        }
        World {
            seed: g.seed,
            site,
            plume_m,
            far,
            zone,
            above,
            plate: g.tect.plate.clone(),
            plate_crust: g.tect.plates.iter().map(|p| p.crust).collect(),
            skies: g.skies.to_vec(),
            seams: g.tect.seams.iter().map(|s| (s.a, s.b, s.regime, s.force, s.under)).collect(),
            plumes: g.plumes.iter().map(|p| (p.at, p.ocean, p.flux)).collect(),
            trench_km: (0..EPOCHS)
                .map(|t| {
                    let age = Tectonics::age_of(t);
                    g.tect.seams.iter().filter(|s| s.regime[age] == Regime::Converge && s.under[age].is_some()).map(|s| f64::from(s.cells) / 2.0).sum::<f64>() + 0.0
                })
                .collect(),
            ridge_far: [ridge_far_of(g, 0), ridge_far_of(g, 1)],
            trenches: [trenches_of(g, 0), trenches_of(g, 1)],
            belt_far: [belts_of(g, 0).0, belts_of(g, 1).0],
            belt_reach: [belts_of(g, 0).1, belts_of(g, 1).1],
            drive: None,
            ages: (0..EPOCHS).map(Tectonics::age_of).collect(),
            ground_target: None,
        }
    }

    /// Whether `plate` goes under another at some seam of the map in epoch `t` (plates.rs `under`:
    /// a converging seam whose oceanic plate goes down): the floor of that plate is carried into a
    /// trench and subducts.
    pub fn goes_under(&self, plate: u8, t: usize) -> bool {
        if self.globe_epoch(t).is_some_and(|e| !e.trench) {
            return false;
        }
        let age = self.age(t);
        self.seams.iter().any(|(a, b, reg, _, under)| (*a == plate || *b == plate) && reg[age] == Regime::Converge && under[age] == Some(plate))
    }

    /// Cells of each setting over the whole map in an epoch.
    pub fn counts(&self, t: usize) -> [u32; 4] {
        let mut c = [0u32; 4];
        for &s in &self.site[t] {
            c[usize::from(s).min(3)] += 1;
        }
        c
    }

    /// Mean local relief of the ground around a cell in an epoch, m: the
    /// highest minus the lowest ground over the cells within `radius_km` of
    /// it, the lowest not below sea level (a coast's base level is the sea).
    /// Montgomery & Brandon's relief is the mean local relief in a
    /// 10-km-diameter window (denudation.md 3.1).
    pub fn relief_m(&self, t: usize, cell: usize, radius_km: f64) -> f64 {
        relief_in(&self.above[t], cell, radius_km)
    }
}

/// `World::relief_m` on any map of metres above the sea (the realm's own ground, `Realm::height`).
pub fn relief_in(above: &[i16], cell: usize, radius_km: f64) -> f64 {
    let (hi, lo) = window_in(above, cell, radius_km);
    if hi == i32::MIN {
        return 0.0;
    }
    f64::from((hi - lo.max(0)).max(0))
}

/// The highest and the lowest ground within `radius_km` of a cell (`i32::MIN` and `i32::MAX` for no cell).
pub fn window_in(above: &[i16], cell: usize, radius_km: f64) -> (i32, i32) {
    let (cx, cy) = ((cell as i32) % W, (cell as i32) / W);
    let r = floor(radius_km) as i32;
    let (mut hi, mut lo) = (i32::MIN, i32::MAX);
    for y in (cy - r).max(0)..=(cy + r).min(H - 1) {
        for x in (cx - r).max(0)..=(cx + r).min(W - 1) {
            let d2 = (x - cx).pow(2) + (y - cy).pow(2);
            if f64::from(d2) > radius_km * radius_km {
                continue;
            }
            let a = i32::from(above[(y * W + x) as usize]);
            hi = hi.max(a);
            lo = lo.min(a);
        }
    }
    (hi, lo)
}

/// Per cell, the distance (fifths of a tile) from the nearest diverging seam of the cell's plate when that
/// plate is oceanic, else `u16::MAX` (`World::ridge_far`).
fn ridge_far_of(g: &Geology, age: usize) -> Vec<u16> {
    let tect = &g.tect;
    let mut out = vec![u16::MAX; N];
    for sm in &tect.seams {
        if sm.regime[age] != Regime::Diverge {
            continue;
        }
        for i in 0..N {
            let p = tect.plate[i];
            if (p == sm.a || p == sm.b) && tect.plates[usize::from(p)].crust == Crust::Ocean {
                out[i] = out[i].min(sm.far[i]);
            }
        }
    }
    out
}

/// The belts of an age of the plates (`World::belt_far`, `World::belt_reach`): every continental cell within the range of a
/// converging seam that shortens its plate. A seam whose one plate goes under (an ocean plate; plates.rs `under`) shortens the
/// other, the plate that overrides it, over `12 + force / 8` tiles of the seam; a seam of two lands shortens both, over
/// `14 + force / 6` (plates.rs `heave_of`'s ranges: where the old geology raises its own). A cell within two belts is the
/// nearer seam's.
fn belts_of(g: &Geology, age: usize) -> (Vec<u16>, Vec<u8>) {
    let tect = &g.tect;
    let mut far = vec![u16::MAX; N];
    let mut reach = vec![0u8; N];
    for sm in &tect.seams {
        if sm.regime[age] != Regime::Converge {
            continue;
        }
        let f = sm.force[age];
        let (shortened, r): (Vec<u8>, i32) = match sm.under[age] {
            Some(u) => (vec![if u == sm.a { sm.b } else { sm.a }], 12 + f / 8),
            None => (vec![sm.a, sm.b], 14 + f / 6),
        };
        for i in 0..N {
            let p = tect.plate[i];
            if !shortened.contains(&p) || tect.plates[usize::from(p)].crust == Crust::Ocean {
                continue;
            }
            if i32::from(sm.far[i]) / 5 < r && sm.far[i] < far[i] {
                far[i] = sm.far[i];
                reach[i] = r.clamp(1, 255) as u8;
            }
        }
    }
    (far, reach)
}

/// The trenches of an age of the plates, one per plate that goes under (`World::trenches`).
fn trenches_of(g: &Geology, age: usize) -> Vec<Trench> {
    let tect = &g.tect;
    let ridge = ridge_far_of(g, age);
    let mut out: Vec<Trench> = Vec::new();
    for p in 0..tect.plates.len() as u8 {
        let seams: Vec<_> = tect.seams.iter().filter(|s| (s.a == p || s.b == p) && s.regime[age] == Regime::Converge && s.under[age] == Some(p)).collect();
        if seams.is_empty() {
            continue;
        }
        let km: f64 = seams.iter().map(|s| f64::from(s.cells) / 2.0).sum();
        let (mut sum, mut n) = (0.0f64, 0u32);
        for i in 0..N {
            if tect.plate[i] != p || ridge[i] == u16::MAX {
                continue;
            }
            if seams.iter().any(|s| s.far[i] / 5 <= TRENCH_ZONE_TILES) {
                sum += f64::from(ridge[i]) / 5.0 + 0.5;
                n += 1;
            }
        }
        out.push(Trench { plate: p, km, ridge_km: (n > 0).then(|| sum / f64::from(n)) });
    }
    out
}

/// Classify every cell of the map in epoch `t`: a plume if it is in the
/// shield of one (geology.rs `plume`: `r = 7` over sea floor, 12 under a
/// continent), else an arc if it is on the overriding plate of a converging
/// seam whose other plate goes under (plates.rs `heave_of`: the range reaches
/// `12 + force / 8` tiles), else a ridge if it is sea-floor crust within a
/// rift's floor of a diverging seam, else interior. Also the metres of lava a
/// plume piles there (geology.rs's shield: `flux (u / r^2)^2` over sea floor,
/// `flux / 4 (r^2 - d^2) / r^2` under a continent; the will's sway of the
/// flux is not applied), and for a ridge or an arc cell its distance from the
/// seam and the width of its strip.
pub fn classify(g: &Geology, t: usize, set: &Settings) -> Classified {
    classify_as(g, t, Tectonics::age_of(t), set)
}

/// `classify` with the plates' layout of age `age` (ONE HISTORY: the globe chooses it, `World::on_globe`).
pub fn classify_as(g: &Geology, t: usize, age: usize, set: &Settings) -> Classified {
    let tect: &Tectonics = &g.tect;
    let mut site = vec![Site::Interior as u8; N];
    let mut pm = vec![0i16; N];
    let mut far = vec![u16::MAX; N];
    let mut zone = vec![0u8; N];
    for i in 0..N {
        let p = tect.plate[i];
        let crust = tect.plates[usize::from(p)].crust;
        let mut s = Site::Interior;
        for sm in &tect.seams {
            if p != sm.a && p != sm.b {
                continue;
            }
            let d = i32::from(sm.far[i]) / 5;
            match sm.regime[age] {
                Regime::Diverge => {
                    if crust == Crust::Ocean && d < set.ridge_reach && (s == Site::Interior || s == Site::Ridge) {
                        // a cell within reach of two diverging seams is as far from the ridge as the nearer
                        // (`World::ridge_far`: the same distance, whatever the cell is)
                        s = Site::Ridge;
                        far[i] = far[i].min(sm.far[i]);
                        zone[i] = set.ridge_reach.clamp(1, 255) as u8;
                    }
                }
                Regime::Converge => {
                    if let Some(u) = sm.under[age] {
                        if u != p {
                            let reach = 12 + sm.force[age] / 8;
                            if (d as f64) >= set.arc_inner_share * reach as f64 && d < reach {
                                s = Site::Arc;
                                far[i] = sm.far[i];
                                zone[i] = round(reach as f64 * (1.0 - set.arc_inner_share)).clamp(1.0, 255.0) as u8;
                            }
                        }
                    }
                }
                _ => {}
            }
        }
        site[i] = s as u8;
    }
    for pl in &g.plumes {
        let Some(Some((cx, cy))) = pl.track.get(t).copied() else { continue };
        let r = if pl.ocean { set.plume_reach_ocean } else { set.plume_reach_land };
        for y in cy - r..=cy + r {
            for x in cx - r..=cx + r {
                let d2 = (x - cx).pow(2) + (y - cy).pow(2);
                if x < 0 || y < 0 || x >= W || y >= H || d2 >= r * r {
                    continue;
                }
                let i = (y * W + x) as usize;
                let u = r * r - d2;
                let thick = if pl.ocean { pl.flux * u / (r * r) * u / (r * r) } else { pl.flux / 4 * u / (r * r) };
                if thick > 0 {
                    site[i] = Site::Plume as u8;
                    far[i] = u16::MAX;
                    zone[i] = 0;
                    pm[i] = pm[i].saturating_add(thick.clamp(0, 30000) as i16);
                }
            }
        }
    }
    Classified { site, plume_m: pm, far, zone }
}

// ---------------------------------------------------------------------------
// Drainage
// ---------------------------------------------------------------------------

/// No cell.
pub const NO_CELL: u32 = u32::MAX;

/// The ground a map cell stands for, km2: a tile is a kilometre (geology.rs,
/// plates.rs: the map is 240 x 176 km).
pub const TILE_KM2: f64 = 1.0;

/// The eight neighbours of a cell: the four sides, then the four diagonals.
const DIRS: [(i32, i32); 8] = [(1, 0), (-1, 0), (0, 1), (0, -1), (1, 1), (-1, 1), (1, -1), (-1, -1)];

/// The in-map neighbours of cell `i` (and whether each is a diagonal one).
fn around(i: usize) -> impl Iterator<Item = (usize, bool)> {
    let (x, y) = ((i as i32) % W, (i as i32) / W);
    DIRS.iter().filter_map(move |&(dx, dy)| {
        let (nx, ny) = (x + dx, y + dy);
        (nx >= 0 && ny >= 0 && nx < W && ny < H).then(|| ((ny * W + nx) as usize, dx != 0 && dy != 0))
    })
}

/// Where the water of a cell ends.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum Fate {
    /// A sea cell: it drains nothing here.
    Sea,
    /// A land cell whose river reaches the sea: `end` is the river's mouth
    /// (the last land cell), `Drainage::down[end]` the sea cell it enters.
    Coast,
    /// A land cell whose water ends in a lake that does not spill (a closed
    /// basin): `end` is the lowest cell of the lake.
    Closed,
    /// A land cell whose water leaves the map over its edge by land: `end` is
    /// the cell at the edge.
    Edge,
}

impl Fate {
    pub fn label(self) -> &'static str {
        match self {
            Fate::Sea => "sea",
            Fate::Coast => "coast",
            Fate::Closed => "closed",
            Fate::Edge => "edge",
        }
    }
}

/// THE COLUMNS OVER THE MAP: the bilinear weights by which the columns' values are laid over the map's 1 km cells (`Realm::datum_map` is this over a field of elevations; the rivers read the
/// lowering of the ground at a river cell from it, `river_realm.rs`). A column stands for the `n` km block round its centre; the value at a cell is the mix of the four columns round it
/// by the cell's distance from their centres, along each axis, and outside the outermost centres the edge column's value is held (the far column's weight along that axis is 0). The map's cells
/// are then a column's own value at the column's own cell, the mean of two columns' halfway between their centres, and the straight line between them in between.
#[derive(Clone, Debug)]
struct DatumGrid {
    /// The columns along x: the grid's width.
    nx: usize,
    /// For each x of the map, then each y: the column on the near side of the cell along that axis, the one on the far side (the same one at the edge) and the weight of the far one.
    ax: Vec<(usize, usize, f64)>,
    ay: Vec<(usize, usize, f64)>,
}

impl DatumGrid {
    /// The weights of the columns of `n` km blocks over the map (`W` x `H`).
    fn new(n: i32) -> Self {
        let n = n.max(1);
        let (nx, ny) = (W / n, H / n);
        let axis = |len: i32, k: i32| -> Vec<(usize, usize, f64)> {
            (0..len)
                .map(|p| {
                    let g = (f64::from(p - n / 2) / f64::from(n)).clamp(0.0, f64::from(k - 1));
                    let i0 = floor(g) as i32;
                    (i0 as usize, (i0 + 1).min(k - 1) as usize, g - f64::from(i0))
                })
                .collect()
        };
        DatumGrid { nx: nx as usize, ax: axis(W, nx), ay: axis(H, ny) }
    }

    /// The per-column field `z` (one value per column, `j * nx + i`) laid over the map at cell (`x`, `y`), in f64. The same arithmetic, in the same order, as the map's own: the
    /// two columns of each row of the four are mixed along x, and the two rows along y.
    fn at(&self, z: &[f64], x: usize, y: usize) -> f64 {
        let ((i0, i1, fx), (j0, j1, fy)) = (self.ax[x], self.ay[y]);
        let at = |i: usize, j: usize| z[j * self.nx + i];
        let top = at(i0, j0) * (1.0 - fx) + at(i1, j0) * fx;
        let bot = at(i0, j1) * (1.0 - fx) + at(i1, j1) * fx;
        top * (1.0 - fy) + bot * fy
    }
}

/// One drainage basin: everything that ends at one outlet.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Basin {
    /// The river's mouth cell, the closed basin's sink, or the edge cell.
    pub end: u32,
    pub fate: Fate,
    /// Cells (km2) draining to the outlet, the outlet's own included.
    pub area_km2: u32,
    /// For a river: the sea cell it enters.
    pub sea_cell: u32,
    /// For a closed basin: the cells its lake stands over when full (0 for a
    /// river); `area_km2` is its catchment.
    pub lake_cells: u32,
}

/// The drainage of the whole map in one epoch (`drain_map`).
#[derive(Clone, Debug)]
pub struct Drainage {
    /// The cell each land cell flows to (`NO_CELL` for a sea cell and for a
    /// land cell at the map's edge).
    pub down: Vec<u32>,
    /// Upstream area of each land cell, cells (km2), its own included; the
    /// flow of a closed lake goes no further than the lake (0 for sea cells).
    pub area: Vec<u32>,
    pub fate: Vec<Fate>,
    /// Where each land cell's water ends (`Basin::end`), `NO_CELL` for a sea cell.
    pub end: Vec<u32>,
    /// Every outlet, the largest basin first.
    pub basins: Vec<Basin>,
    /// Lakes the map's hollows fill (a filled hollow `lake_min_depth_m` deep
    /// and `lake_min_cells` wide) and how many of them are closed.
    pub lakes: u32,
    pub lakes_closed: u32,
    /// Land cells, and of them those that drain to the sea, to a closed basin
    /// and off the map's edge.
    pub land_cells: u32,
    pub coast_cells: u32,
    pub closed_cells: u32,
    pub edge_cells: u32,
}

/// The drainage of the map's ground in one epoch (`above`: metres above that
/// epoch's sea level; a cell at or under it is sea).
///
/// THE METHOD (a standard one: Barnes, Lehman & Mulla 2014, Priority-Flood,
/// then D8 steepest descent; the old geology's own, `geology/surface.rs`
/// `drain`, floods the same way). Flood the land from the sea's edge and the
/// map's edge, lowest cell first (first in, first out among equals, so the
/// water spreads over a flat from its outlet): every cell is reached from a
/// lower-or-equal neighbour, its flooder, and takes the height of the flood
/// that reached it, so a hollow fills to its lip and every cell has a way
/// down to the sea or off the map. A cell that stands on its own ground then
/// goes to the neighbour with the steepest fall over the filled surface (D8:
/// the eight neighbours, a diagonal a root of two longer, the first of equals);
/// a cell in a filled hollow (or on a flat) goes to its flooder, which leads to
/// the lip. The upstream area of each cell is the sum over the cells that
/// drain to it (the flood's order, reversed).
///
/// CLOSED BASINS. A filled hollow with `lake_min_cells` cells `lake_min_depth_m`
/// deep is a lake (the old geology's marsh and pond limits; the lake is all the
/// cells the flood stands over). It is terminal, a closed basin, if the runoff
/// of its catchment is less than the lake's evaporation (runoff x catchment
/// area < `lake_evap_m_yr` x lake area): what drains to it stays. Closing a
/// lake takes its flow from the lakes below it, so the test is repeated until
/// none changes (a lake only ever closes).
pub fn drain_map(above: &[i16], runoff_m_yr: f64, set: &Settings) -> Drainage {
    let sea = |i: usize| above[i] <= 0;
    let hgt = |i: usize| i32::from(above[i]);
    let mut level = vec![0i32; N];
    let mut down = vec![NO_CELL; N];
    let mut seen = vec![false; N];
    let mut edge = vec![false; N];
    let mut order: Vec<u32> = Vec::new();
    let mut heap: BinaryHeap<Reverse<(i32, u32, u32)>> = BinaryHeap::new();
    let mut seq = 0u32;
    for i in 0..N {
        let (x, y) = ((i as i32) % W, (i as i32) / W);
        if sea(i) {
            seen[i] = true;
            if around(i).any(|(n, _)| !sea(n)) {
                heap.push(Reverse((0, seq, i as u32)));
                seq += 1;
            }
        } else if x == 0 || y == 0 || x == W - 1 || y == H - 1 {
            seen[i] = true;
            edge[i] = true;
            level[i] = hgt(i);
            heap.push(Reverse((level[i], seq, i as u32)));
            seq += 1;
        }
    }
    while let Some(Reverse((l, _, i))) = heap.pop() {
        let i = i as usize;
        if !sea(i) {
            order.push(i as u32);
        }
        for (n, _) in around(i) {
            if seen[n] {
                continue;
            }
            seen[n] = true;
            level[n] = hgt(n).max(l);
            down[n] = i as u32;
            heap.push(Reverse((level[n], seq, n as u32)));
            seq += 1;
        }
    }
    // D8 steepest descent for the cells that stand on their own ground
    for &iu in &order {
        let i = iu as usize;
        if edge[i] || level[i] != hgt(i) {
            continue;
        }
        let mut best = (0.0f64, NO_CELL);
        for (n, diag) in around(i) {
            let ln = if sea(n) { 0 } else { level[n] };
            if ln >= level[i] {
                continue;
            }
            let slope = f64::from(level[i] - ln) / if diag { std::f64::consts::SQRT_2 } else { 1.0 };
            if slope > best.0 {
                best = (slope, n as u32);
            }
        }
        if best.1 != NO_CELL {
            down[i] = best.1;
        }
    }
    // the lakes: the 8-connected cells a hollow's flood stands over (`level` over the ground);
    // a body with `lake_min_cells` cells `lake_min_depth_m` deep is a lake that may close
    let mut lake = vec![NO_CELL; N];
    let mut tried = vec![false; N];
    let mut bodies: Vec<(usize, u32)> = Vec::new(); // (cells, sink), the lakes that may close
    for s in 0..N {
        if sea(s) || tried[s] || level[s] <= hgt(s) {
            continue;
        }
        let mut body = vec![s];
        tried[s] = true;
        let mut k = 0;
        while k < body.len() {
            let i = body[k];
            k += 1;
            for (n, _) in around(i) {
                if !sea(n) && !tried[n] && level[n] > hgt(n) {
                    tried[n] = true;
                    body.push(n);
                }
            }
        }
        if body.iter().filter(|&&i| level[i] - hgt(i) >= set.lake_min_depth_m).count() < set.lake_min_cells {
            continue;
        }
        let sink = body.iter().copied().min_by_key(|&i| (hgt(i), i)).expect("a lake has cells");
        let id = bodies.len() as u32;
        for &i in &body {
            lake[i] = id;
        }
        bodies.push((body.len(), sink as u32));
    }
    // the upstream areas, closing the lakes that cannot spill
    let mut closed = vec![false; bodies.len()];
    let mut catch = vec![0u32; bodies.len()];
    let area = loop {
        let mut a: Vec<u32> = (0..N).map(|i| u32::from(!sea(i))).collect();
        for &iu in order.iter().rev() {
            let i = iu as usize;
            let d = down[i];
            if d == NO_CELL || sea(d as usize) {
                continue;
            }
            let l = lake[i];
            if l != NO_CELL && lake[d as usize] != l && closed[l as usize] {
                continue;
            }
            a[d as usize] += a[i];
        }
        catch.iter_mut().for_each(|c| *c = 0);
        for &iu in &order {
            let i = iu as usize;
            let (l, d) = (lake[i], down[i]);
            if l != NO_CELL && d != NO_CELL && lake[d as usize] != l {
                catch[l as usize] += a[i];
            }
        }
        let mut changed = false;
        for k in 0..bodies.len() {
            if !closed[k] && runoff_m_yr * f64::from(catch[k]) < set.lake_evap_m_yr * bodies[k].0 as f64 {
                closed[k] = true;
                changed = true;
            }
        }
        if !changed {
            break a;
        }
    };
    // where each cell's water ends
    let mut fate = vec![Fate::Sea; N];
    let mut end = vec![NO_CELL; N];
    for &iu in &order {
        let i = iu as usize;
        if edge[i] {
            fate[i] = Fate::Edge;
            end[i] = iu;
            continue;
        }
        let d = down[i] as usize;
        let l = lake[i];
        if l != NO_CELL && closed[l as usize] && lake[d] != l {
            fate[i] = Fate::Closed;
            end[i] = bodies[l as usize].1;
        } else if sea(d) {
            fate[i] = Fate::Coast;
            end[i] = iu;
        } else {
            fate[i] = fate[d];
            end[i] = end[d];
        }
    }
    let mut basins: Vec<Basin> = Vec::new();
    for &iu in &order {
        let i = iu as usize;
        if end[i] != iu {
            continue;
        }
        match fate[i] {
            Fate::Coast => basins.push(Basin { end: iu, fate: Fate::Coast, area_km2: area[i], sea_cell: down[i], lake_cells: 0 }),
            Fate::Edge => basins.push(Basin { end: iu, fate: Fate::Edge, area_km2: area[i], sea_cell: NO_CELL, lake_cells: 0 }),
            _ => {}
        }
    }
    let count = |f: Fate| fate.iter().filter(|&&x| x == f).count() as u32;
    let (coast_cells, closed_cells, edge_cells) = (count(Fate::Coast), count(Fate::Closed), count(Fate::Edge));
    for k in 0..bodies.len() {
        if closed[k] {
            basins.push(Basin { end: bodies[k].1, fate: Fate::Closed, area_km2: catch[k], sea_cell: NO_CELL, lake_cells: bodies[k].0 as u32 });
        }
    }
    basins.sort_by(|a, b| b.area_km2.cmp(&a.area_km2).then(a.end.cmp(&b.end)));
    Drainage {
        down,
        area,
        fate,
        end,
        basins,
        lakes: bodies.len() as u32,
        lakes_closed: closed.iter().filter(|&&c| c).count() as u32,
        land_cells: order.len() as u32,
        coast_cells,
        closed_cells,
        edge_cells,
    }
}

/// Where a land column's river takes its load this epoch.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Route {
    pub fate: Fate,
    /// The mouth of its river, the sink of its closed basin, or its edge cell
    /// (`NO_CELL` for a sea column).
    pub end: u32,
    /// Upstream area of the column's own cell, km2 (0 for a sea column).
    pub area_km2: u32,
}

/// One epoch's drainage as the rows print it.
#[derive(Clone, Debug, Default)]
pub struct DrainRow {
    pub land_cells: u32,
    /// Outlets of every size; those with a catchment of `river_km2` or more.
    pub outlets: u32,
    pub rivers: u32,
    pub coast_rivers: u32,
    pub closed_basins: u32,
    pub edge_rivers: u32,
    pub lakes: u32,
    pub lakes_closed: u32,
    pub coast_cells: u32,
    pub closed_cells: u32,
    pub edge_cells: u32,
    /// The largest basins, largest first.
    pub largest: Vec<Basin>,
}

/// A load laid by a river: the land column it came from, its outlet, the sea
/// column it was laid on, how far down the mouth's order of sea columns that
/// was (0: the mouth's own), and the thickness laid, m.
#[derive(Clone, Copy, Debug)]
pub struct Deposit {
    pub t: usize,
    pub from: usize,
    pub end: u32,
    pub to: usize,
    pub rank: usize,
    pub m: f64,
    /// The bulk density of the debris, kg/m3 (what a metre of it raises the column by, `Landing::rise_left`).
    pub rho: f64,
}


// ---------------------------------------------------------------------------
// Whole-mole templates: a mantle parcel, scaled exactly
// ---------------------------------------------------------------------------

/// The grams of mantle every template is built at.
const REF_G: f64 = 1.0e18;
const FIX: u32 = 40;

/// A mantle parcel melted: what the mantle gave, what the sea gave (an arc's
/// slab water), and where it went. `src + water = res + cum + melt`, exactly,
/// element by element.
#[derive(Clone, Debug)]
struct Pit {
    src: Glass,
    water: Glass,
    res: Glass,
    cum: Glass,
    melt: Glass,
}

fn frac_of(x: i64, num: i128) -> i64 {
    ((x as i128 * num) >> FIX) as i64
}

impl Pit {
    /// `f` of the template (floored whole moles, one fraction for all, so
    /// the parts still add up): the residue is the difference.
    fn portion(&self, f: f64) -> Pit {
        let num = round(f * (1u64 << FIX) as f64) as i128;
        let mut p = Pit { src: Glass::default(), water: Glass::default(), res: Glass::default(), cum: Glass::default(), melt: Glass::default() };
        for k in 0..N_EL {
            p.src.el[k] = frac_of(self.src.el[k], num);
            p.water.el[k] = frac_of(self.water.el[k], num);
            p.cum.el[k] = frac_of(self.cum.el[k], num);
            p.melt.el[k] = frac_of(self.melt.el[k], num);
            let mut res = p.src.el[k] + p.water.el[k] - p.cum.el[k] - p.melt.el[k];
            if res < 0 {
                // floors of the parts can sit a mole under the floor of their
                // sum: the mantle pays it.
                p.src.el[k] -= res;
                res = 0;
            }
            p.res.el[k] = res;
        }
        p
    }

    fn times(&self, n: i64) -> [i128; N_EL] {
        let mut v = [0i128; N_EL];
        for k in 0..N_EL {
            v[k] = self.src.el[k] as i128 * n as i128;
        }
        v
    }

    fn water_times(&self, n: i64) -> [i128; N_EL] {
        let mut v = [0i128; N_EL];
        for k in 0..N_EL {
            v[k] = self.water.el[k] as i128 * n as i128;
        }
        v
    }

    fn closes(&self) -> bool {
        (0..N_EL).all(|k| {
            self.src.el[k] + self.water.el[k] == self.res.el[k] + self.cum.el[k] + self.melt.el[k]
                && self.res.el[k] >= 0
                && self.melt.el[k] >= 0
                && self.cum.el[k] >= 0
        })
    }
}

/// A setting's template, with what it needs to turn a thickness of crust into
/// a mass of mantle.
#[derive(Clone, Debug)]
struct Template {
    pit: Pit,
    /// Mass of rock (melt, cumulate included) a gram of mantle makes, g/g.
    crust_per_src: f64,
    /// The template's lava, TAS name.
    lava: &'static str,
    lava_ox: Oxides,
    /// A ridge template's crust thickness, km (`ridge::Ridge::crust_km`).
    km: f64,
}

fn co2_into(mass_g: f64, ppm: f64) -> i64 {
    round(mass_g * ppm * 1.0e-6 / M_CO2) as i64
}

fn h2o_into(mass_g: f64, ppm: f64) -> i64 {
    round(mass_g * ppm * 1.0e-6 / M_H2O) as i64
}

/// Add `co2` mol CO2 to the mantle and to the melt (it all enters the melt).
fn add_co2(pit: &mut Pit, co2: i64) {
    for g in [&mut pit.src, &mut pit.melt] {
        g.el[el(El::C)] += co2;
        g.el[el(El::O)] += 2 * co2;
    }
}

// ---------------------------------------------------------------------------
// Columns
// ---------------------------------------------------------------------------

/// What a bed is, for the strata and the names.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum Kind {
    Cumulate,
    Intrusive,
    Basement,
    Flow,
    Pillow,
    Hyaloclastite,
    /// Weathered rock left where it fell (no sea to carry it to).
    Regolith,
    Clastic,
    Carbonate,
    /// A salt a closed basin's brine laid (THE PAN); its calcite is a
    /// `Carbonate`, a lacustrine limestone.
    Evaporite,
}

impl Kind {
    /// Whether a bed of this kind lies on the surface of the crust it stands on (lava, debris, carbonate, salt,
    /// weathered rock left where it fell): a load the plate carries (THE GROUND), as against the crust made inside it.
    pub fn on_surface(self) -> bool {
        !matches!(self, Kind::Cumulate | Kind::Intrusive | Kind::Basement)
    }

    pub fn label(self) -> &'static str {
        match self {
            Kind::Cumulate => "cumulate",
            Kind::Intrusive => "intrusive",
            Kind::Basement => "basement",
            Kind::Flow => "flow",
            Kind::Pillow => "pillow",
            Kind::Hyaloclastite => "hyaloclastite",
            Kind::Regolith => "regolith",
            Kind::Clastic => "clastic",
            Kind::Carbonate => "carbonate",
            Kind::Evaporite => "evaporite",
        }
    }
}

/// What burial did to a bed.
#[derive(Clone, Debug)]
pub struct Meta {
    pub p_kbar: f64,
    pub t_k: f64,
    pub bucket: (i64, i64),
    pub wet: bool,
    pub runs: u32,
    /// What it was called before.
    pub protolith: String,
}

#[derive(Clone, Debug)]
pub struct Bed {
    pub layer: Layer,
    pub kind: Kind,
    /// The epoch it was laid.
    pub born: usize,
    pub meta: Option<Meta>,
    /// The (P, T) bucket the cooking found no assemblage for.
    pub no_assemblage: Option<(i64, i64)>,
}

/// One sampled cell's pile, oldest bed first.
#[derive(Clone, Debug)]
pub struct Column {
    pub at: (i32, i32),
    pub cell: usize,
    pub crust: Crust,
    pub plate: u8,
    pub beds: Vec<Bed>,
    /// The setting in each epoch.
    pub history: Vec<Site>,
    pub ridge_epochs: usize,
    pub arc_epochs: usize,
    /// The epoch the crust under the column was last made at a ridge and its
    /// age at the end of that epoch, Myr (`None`: it is from before the
    /// history, `Settings::ocean_age_myr` old when the history starts).
    pub formed: Option<(usize, f64)>,
    /// The rock from below the stack the column has been given, m, over the
    /// history (EXHUMATION, `top_up`).
    pub below_m: f64,
    /// What the lake of a closed basin holds of what its rivers dissolved,
    /// element moles, on the basin's lowest column (THE DRAINAGE): the dissolved
    /// load stays in the basin, in the book, as solutes, until THE PAN lays
    /// the salts that saturate as rock (the next epoch's rain dissolves what
    /// is left, the bittern, with the new load); what is left when the basin
    /// opens goes down the river to the sea.
    pub pan: [i128; N_EL],
    /// The evaporite minerals `phase::Phase` has no entry for (trona, natron, nahcolite,
    /// burkeite, the Ca-Na carbonates, sepiolite, the sodium and potassium sulphates...),
    /// held by their formulas (`brine::Salt::elements`) with the beds' share of the book:
    /// whole moles of each salt. A salt of a basin that has opened is dissolved by its
    /// river and goes to the sea; it is not buried or metamorphosed or stripped (judgment:
    /// the stack's layers hold phases of the table only).
    pub minerals: Vec<(Salt, i64)>,
    /// THE ARC MAGMA: what the fluids of the column's arc melts carried out of them (`crust::Differentiation::fluid_traces`: Li, Be, B,
    /// F, Cl, Cr, Co, Cu, Zn, Zr, Ag, Sn, Au, Pb and the oxygen of any oxide among them), whole moles of each element, over the
    /// history: the hydrothermal and ore record of the column. It is in the book and goes with the column's pile when the pile leaves.
    pub ore: [i128; N_EL],
    /// THE ALTERED CRUST: the sea water the column's crust has taken up as it aged (`Realm::alter_crust`): the bound water of its
    /// lavas, dikes and gabbros (H, O) and its carbonate veins (calcite: Ca, C, O), whole moles of each element, drawn from the sea
    /// (`Realm::sea_pays`). It is in the book and goes with the column's pile when the pile leaves (`send_pile`: to the slab if the floor
    /// subducts, else off the map).
    pub alt: [i128; N_EL],
    /// Every gem the column's melts found: from its arcs' melts (`gems::gem_record`) and its granites (`anatexis::granite_to_pegmatite`).
    pub finds: Vec<Find>,
    /// How close the column's melts came to saturating each gem (`gems::GEMS` order): the largest concentration of the gem's key element
    /// over the highest sourced threshold, at any step of any path (an arc's melt or a granite's), 0 for none.
    pub gem_close: [f64; 6],
    // --- THE GROUND (v1.6) ---
    /// The pile's thickness (m) and weight (kg/m2, pore water included) at the column's reference
    /// state: a continental column's after its epoch-0 events (its elevation then is the geology's,
    /// `seed_m`), an oceanic column's the bare crust the plate has (GDH1's depth is that of the crust
    /// alone, `Realm::mark_ref`). The column's elevation is its reference's plus the isostatic response
    /// to what has changed since.
    pub ref_h_m: f64,
    pub ref_kg_m2: f64,
    /// The rock from below the stack the column has been given (`top_up`), its weight (kg/m2): the
    /// rock came up out of the crust the realm does not carry, so it changes nothing of the column's
    /// whole.
    pub below_kg_m2: f64,
    /// The crust the melts have made inside the column since its reference (cumulate, intrusive and
    /// basement beds): thickness (m) and weight (kg/m2). It is made within the crust, and floats at its
    /// own Moho: locally compensated. The rest of the change (lava, debris, carbonate, salt, and the rock
    /// the rain strips) is a load on the plate's surface.
    pub int_h_m: f64,
    pub int_kg_m2: f64,
    /// The elevation the geology gave the column in epoch 0, m (the seed: the old map's value at its
    /// cell), and the thermal state of a continental column's lithosphere now and at the seed, m
    /// (`Realm::thermal_target_m`: the elevation its geotherm's buoyancy gives, relative).
    pub seed_m: f64,
    pub th_m: f64,
    pub th0_m: f64,
    /// What the rain has stripped off the top of the column over the history: thickness (m) and weight
    /// (kg/m2), and what the epoch-0 events laid on a column with a pre-history crust (the lava and the
    /// intrusions of an arc or a plume on sea floor): the seed's reference is the epoch-0 pile after its first
    /// burial (the old crust is taken as already cooked, `Realm::seed_refs`), less these.
    pub strip_h_m: f64,
    pub strip_kg_m2: f64,
    /// Of what the rain has stripped, the part that was a load laid on the surface (lava, debris, carbonate, salt,
    /// regolith: `Kind::on_surface`): it unloads the plate as it loaded it (the rest, the old crust, floats locally).
    pub strip_surf_h_m: f64,
    pub strip_surf_kg_m2: f64,
    pub ev0_h_m: f64,
    pub ev0_kg_m2: f64,
    // --- THE OROGEN (v1.7) ---
    /// The continental crust's thickness at the column's reference, m (0 on sea floor): `Settings::crust_km` and the Airy root
    /// of the seed elevation (T&S 5.146). The realm's stack is the top of it (`basement_m` and what the melts and rivers
    /// make); the rest is the crust the realm does not carry.
    pub crust0_m: f64,
    /// What the shortening has added to the crust the realm does not carry, m, and its weight, kg/m2: it floats at its own Moho
    /// and is not in the book (the stack's share of the thickening is). It is the stack's own rock (the density of the crust
    /// beds that took the strain, as `top_up` takes rock from below the stack: judgment, the lower crust is of the upper's
    /// composition), so what the rain strips off the stack and what the shortening puts back weigh the same.
    pub root_m: f64,
    pub root_kg_m2: f64,
    // --- THE CAVES ---
    /// The passages (cave levels) of the column's limestone, oldest first (`caves::Level`). The calcite they dissolved and the
    /// speleothem they laid are in the beds and the sea (the book); these are the record.
    pub caves: Vec<caves::Level>,
    /// THE LAVA TUBES: the families of tubes the column's lava holds (`tube::Tube`), oldest first. Voids: no moles.
    pub tubes: Vec<tube::Tube>,
    /// THE PRESENT'S CLOCK: of a family of tubes (by the epoch it was made in) made in an epoch's last window, the age of its oldest
    /// tube when the epoch ended, years (the youngest are new).
    pub tube_span_yr: BTreeMap<usize, f64>,
    // --- THE GROUND WATER ---
    /// The water in the pores of the column's saturated rock, whole moles of H2O (`Realm::ground_epoch`): in the book (H 2n, O n), paid by the open
    /// ocean (`air`) as the water table rises and returned to it as it falls.
    pub ground_mol: i128,
}

// ---------------------------------------------------------------------------
// ---------------------------------------------------------------------------
// The rows
// ---------------------------------------------------------------------------

/// What the planet was and moved in an epoch (`planet.rs`), per year of the
/// epoch where it says so.
#[derive(Clone, Debug, Default)]
pub struct PlanetRow {
    pub age_myr: f64,
    pub heat: f64,
    pub light: f64,
    /// The ambient mantle's potential temperature, C (McKenzie-anchored).
    pub t_p_c: f64,
    /// Mean full spreading rate, mm/yr, the divergent half-rate the realm
    /// moves crust at (km/Myr), area of plate made, km2/yr (the law's S),
    /// the sea floor's maximum age, Myr.
    pub full_rate_mm_yr: f64,
    pub half_rate_km_myr: f64,
    pub area_km2_yr: f64,
    pub tau_m_myr: f64,
    pub crust_km: f64,
    pub ridge_km: f64,
    pub trench_km: f64,
    pub arc_km3_yr: f64,
    /// Share of the mantle's own carbon left, and the CO2 of the melting
    /// source the realm used (ppm by mass).
    pub mantle_left: f64,
    pub source_co2_ppm: f64,
    /// What the planet moved in the epoch on its own, mol/yr.
    pub out_mol_yr: f64,
    pub ridge_mol_yr: f64,
    pub plume_mol_yr: f64,
    pub arc_mol_yr: f64,
    pub meta_mol_yr: f64,
    pub weathering_mol_yr: f64,
    /// The planet's carbon book after the epoch, and its stocks (mol C).
    pub carbon_book_ok: bool,
    pub mantle_mol: i128,
    pub slab_mol: i128,
    pub surface_mol: i128,
    /// The planet's climate at the end of the epoch with no realm in it.
    pub alone_t_k_end: f64,
    pub alone_p_co2_ppm_end: f64,
}

/// One salt a closed basin laid in an epoch (THE PAN).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct PanSalt {
    pub salt: Salt,
    /// The table phase of its bed; none: the salt is held by its formula (`Column::minerals`).
    pub phase: Option<Phase>,
    /// Moles laid over the basin's columns (whole moles; the book's).
    pub mol: i64,
    /// Thickness of its bed on the basin's lowest column (the thickest), m.
    pub thickness_m: f64,
    /// The concentration factor (water at the start over water left) at which it was
    /// first laid.
    pub first_cf: f64,
}

/// Why a pan's evaporation stopped (`evaporate_pan`).
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum PanStop {
    /// The brine passed the ionic strength where the Pitzer data end (`brine::I_MAX`), by at most the step
    /// that took it there.
    #[default]
    Data,
    /// The water asked for was evaporated (`Settings::pan_evaporated`) or none is left.
    Dry,
    /// The next step of the module's own lands in a brine the Pitzer model cannot speciate (the carbonate
    /// system is closed, `brine`: the CO2 a calcite lays in a brine short of alkalinity cannot degas); the
    /// evaporation stops before it, at the last brine that could be.
    Unspeciable,
}

impl PanStop {
    pub fn label(self) -> &'static str {
        match self {
            PanStop::Data => "data",
            PanStop::Dry => "dry",
            PanStop::Unspeciable => "unspeciable",
        }
    }
}

/// What one closed basin's pan did in an epoch (THE PAN): the brine it started with, the
/// salts it laid in the order it laid them (the bed at the bottom first), and the bittern it kept.
#[derive(Clone, Debug, Default)]
pub struct PanRow {
    /// The basin's lowest cell, the sampled columns that drain to it, the cells its lake
    /// stands over when full, its catchment (cells), and the columns the evaporites were laid
    /// on (the nearest the lowest cell first).
    pub sink: u32,
    pub members: u32,
    pub lake_cells: u32,
    pub catch_cells: u32,
    pub cols: Vec<usize>,
    /// The temperature of the epoch's air, K (the Pitzer data is 25 C: `brine`).
    pub t_k: f64,
    /// The water the epoch's runoff brought (mol), the water the evaporation started with,
    /// the water it stopped with and its ionic strength (mol/kg) there.
    pub inflow_water_mol: f64,
    pub water_mol: i64,
    pub water_left_mol: i64,
    pub ionic: f64,
    pub stop: PanStop,
    pub capped: bool,
    /// Moles of all elements in the pan before (the bittern of the epochs before and
    /// this epoch's load), and what the salts took of them (hydration water not counted).
    pub pan_mol: i128,
    pub dissolved_mol: i128,
    /// The salts laid, in the order laid; moles of water of crystallisation the sea gave.
    pub salts: Vec<PanSalt>,
    pub hydration_mol: i64,
    /// The CO2 pressure the brine was held at (atm; none: closed) and the CO2 (mol) the brine
    /// took from the air (negative: gave to it) on the way, which the air's account paid.
    pub p_co2_atm: Option<f64>,
    pub co2_in_mol: i64,
    /// The salts' elements by the pH of the end: the brine's pH where it stopped.
    pub ph_end: f64,
    /// The inflow brine as Hardie & Eugster 1970's Table 1 gives their waters (`inflow_mole_pct`): mole % of the cation sum (Ca, Mg, Na + K) and of the anion
    /// sum (HCO3 + CO3, SO4, Cl).
    pub inflow_mole_pct: [f64; 6],
    /// What the pan keeps (moles of each element, none zero): the bittern, with the
    /// dissolved silica and whatever else the Pitzer model has no salt for.
    pub bittern: Vec<(El, i128)>,
}

/// Where an oceanic column's old pile went when the floor under it turned over (THE FLOOR).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Lot {
    /// The column is on the plate that goes under at a converging seam of the map (plates.rs `under`):
    /// the pile went down with it, into the planet's slab store (`Realm::slab`).
    Subducts,
    /// Anywhere else: the plate took the pile off the map, to the planet's store (`Realm::gone`).
    OffMap,
}

/// The sea floor under an oceanic column in an epoch (THE FLOOR): the age of its crust at the end of
/// the epoch, the depth of the water over it (GDH1 at that age), whether the crust was made at the map's
/// own ridge strip (its age the distance from the axis over the half rate) or comes from an off-map ridge
/// (its age drawn from the planet's triangular age distribution), and where the pile it replaced went.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Floor {
    pub age_myr: f64,
    pub depth_m: f64,
    /// At the ridge strip (the map's own ridge, within `ridge_reach` of the axis).
    pub ridge: bool,
    /// The age is a draw from the planet's age distribution: the floor's plate has no ridge on the map.
    /// Else (and not `ridge`) it is the distance to the plate's own ridge over the half rate.
    pub drawn: bool,
    pub lot: Lot,
}

/// What the turnover of the ocean floor did in an epoch (THE FLOOR). Moles are the sample's (the
/// columns'); the map's are times `EpochRow::map_scale`.
#[derive(Clone, Debug, Default)]
pub struct FloorRow {
    /// Oceanic columns whose floor turned over (the ridge strip's included), the ridge ones, and the
    /// ones whose old pile went under and off the map.
    pub cols: u32,
    pub ridge_cols: u32,
    /// Of them, the ones whose age is a draw (their plate has no ridge on the map).
    pub drawn_cols: u32,
    pub subducted_cols: u32,
    pub offmap_cols: u32,
    /// The area of the map those columns stand for, km2 (a column's `column_km2` times `map_scale`), and
    /// the parts of it that subducted and passed off the map.
    pub area_km2: f64,
    pub subducted_area_km2: f64,
    pub offmap_area_km2: f64,
    /// Beds that left and the thickness of the piles that left (m, summed over columns): subducted, off the map.
    pub beds_left: u32,
    pub subducted_m: f64,
    pub offmap_m: f64,
    /// Moles of every element in the piles that left, of carbon, and of water (H / 2: pore water and the
    /// hydroxyl and water of the minerals): subducted (to `Realm::slab`), off the map (to `Realm::gone`).
    pub subducted_mol: i128,
    pub subducted_c_mol: i128,
    pub subducted_h2o_mol: i128,
    pub offmap_mol: i128,
    pub offmap_c_mol: i128,
    pub offmap_h2o_mol: i128,
    /// The same, element by element (the exact moles that went to `Realm::slab` and `Realm::gone`).
    pub subducted_el: PerEl<i128>,
    pub offmap_el: PerEl<i128>,
    /// The sediment the arriving floors brought (the planet's account, `Realm::brought`): beds, thickness
    /// (m, summed), moles of every element, of carbon and of water.
    pub brought_beds: u32,
    pub brought_m: f64,
    pub brought_mol: i128,
    pub brought_c_mol: i128,
    pub brought_h2o_mol: i128,
    /// The ages of the crust at the epoch's end (Myr): the mean and the largest; the mean depth of the
    /// water (m); the planet's maximum age of the floor, tau_m (Myr).
    pub age_mean_myr: f64,
    pub age_max_myr: f64,
    pub depth_mean_m: f64,
    pub tau_m_myr: f64,
    /// The map's trenches, km (`World::trench_km`), and the planet ledger's carbon into the slab over the
    /// epoch scaled to the realm's area (the share of the planet's altered crust, sediment and outer rise;
    /// mol C).
    pub trench_km: f64,
    pub ledger_in_c_mol: f64,
    /// The same ledger flux (the planet's carbon into its slab) at the length of the map's trench instead of
    /// the map's share of the planet's area: the planet's flux per km of its trenches times the map's trench
    /// (mol C). The flux of the trenches (below) is trench-defined, so this is its ledger.
    pub ledger_trench_c_mol: f64,
    /// THE FLUX (`Realm::subduct_flux`): the area of floor the map's trenches take in the epoch, km2 of
    /// the map (trench length x the planet's convergence rate x the epoch), the planet's convergence
    /// rate (km/Myr), the part of that area that comes from the planet's store (not the columns' own old
    /// piles), the age of the floor that reaches the trench (Myr, area-weighted) and the thickness of
    /// the pile per area it carries (m: crust and sediment, and the sediment's part), and the moles
    /// of every element, carbon and water that arrived (the sample's: they are included in the `subducted_*`
    /// and `brought_*` totals above).
    pub flux_area_km2: f64,
    pub convergence_km_myr: f64,
    pub arrived_area_km2: f64,
    pub arrived_age_myr: f64,
    pub arrived_pile_m: f64,
    pub arrived_sediment_m: f64,
    pub arrived_mol: i128,
    /// Of them the planet's cover (sediment): none where the plate's ridge is on the map (the riders are the cover).
    pub arrived_cover_mol: i128,
    pub arrived_c_mol: i128,
    pub arrived_h2o_mol: i128,
    /// THE RIDER (`Realm::ride_with_plate`): the share of the epoch's deposit on the open floor that landed on floor that has
    /// since moved on and went with the plate (under the arc's trench or off the map; included in the `subducted_*` and
    /// `offmap_*` totals above): beds, mol of every element, carbon and water, and the deposit the columns were given and kept
    /// (m summed over the columns).
    /// THE ALTERED CRUST (`Realm::alter_crust`): the sea water (H2O) and the carbonate veins (CO2) the epoch's new floor columns took
    /// up, the columns that did (the sample's mol; they leave with their piles, counted in the `subducted_*` and `offmap_*` totals
    /// the epoch after), and the same for the floor that arrives at the trench from the planet beyond the map (`subduct_flux`: it
    /// is in `subducted_*` but not in `brought_*` or `arrived_*`, which are the planet's account; the sea paid it).
    pub alt_h2o_mol: i128,
    pub alt_c_mol: i128,
    pub alt_cols: u32,
    pub arrived_alt_h2o_mol: i128,
    pub arrived_alt_c_mol: i128,
    /// The altered crust (`Column::alt`) of the floor columns that went under at the epoch's start, carbon and water (the sample's mol; part
    /// of the `subducted_*` totals; with `arrived_alt_*` it is all the altered crust the slab took down).
    pub subducted_alt_c_mol: i128,
    pub subducted_alt_h2o_mol: i128,
    pub rider_mol: i128,
    pub rider_c_mol: i128,
    pub rider_h2o_mol: i128,
    pub rider_subducted_mol: i128,
    pub rider_subducted_c_mol: i128,
    pub rider_subducted_h2o_mol: i128,
    pub delivered_m: f64,
    pub kept_m: f64,
    /// Per open-floor column: (column, the deposit it was given, m; the deposit it kept, m).
    pub cover: Vec<(usize, f64, f64)>,
    /// Every column that turned over: (column, whether its pile subducted).
    pub left: Vec<(usize, bool)>,
}

/// What an epoch's shortening did (THE OROGEN): the belts of the epoch's converging seams.
#[derive(Clone, Debug, Default)]
pub struct OrogenyRow {
    /// The planet's convergence this epoch, km/Myr (mm/yr), the share of it the overriding plates take up (mm/yr), and the
    /// shortening that is over the epoch, km.
    pub convergence_mm_yr: f64,
    pub shortening_mm_yr: f64,
    pub shortening_km: f64,
    /// Continental columns in a belt, those thickened, and those the cap held (already at it, or brought to it).
    pub belt_cols: u32,
    pub thickened_cols: u32,
    pub capped_cols: u32,
    /// The mean width of the belts the thickened columns stand in, km, and the mean strain they took (the crust after over
    /// the crust before, less one).
    pub belt_km_mean: f64,
    pub strain_mean: f64,
    /// The crust the thickened columns have after, m: mean and most; and what was added, m (crust of the stack and the rest),
    /// summed over the columns.
    pub crust_mean_m: f64,
    pub crust_max_m: f64,
    pub added_m: f64,
    pub added_stack_m: f64,
    /// The moles the stacks gained (the plates' interiors gave them, `Realm::interior`), and the account's total after.
    pub moles: i128,
    pub interior_mol: i128,
}

/// THE CAVES of an epoch (`Realm::karst_epoch`), counted at the epoch's end.
#[derive(Clone, Debug, Default)]
pub struct KarstRow {
    /// Land columns holding a karstifiable carbonate bed (calcite limestone, or marble where `Set::marble`) whose top is above
    /// the column's base level, and the beds of them.
    pub limestone_cols: u32,
    pub hosts: u32,
    /// Land columns whose only exposed carbonate is a trace (beds thinner than `Set::host_min_m`: too thin to hold a passage; the
    /// realm's denudation strips what the shelf laid within the epoch it emerges), and the thickness of the exposed hosts, m (total).
    pub trace_cols: u32,
    pub host_m: f64,
    /// At the epoch's START: land columns with limestone beds of `Set::host_min_m` or more above their base level, the beds'
    /// thickness (m, total), and what of it the epoch had taken by its end (the relief-driven denudation, and the passages).
    pub start_cols: u32,
    pub start_m: f64,
    pub lost_m: f64,
    /// Columns that have a passage, and every passage the columns hold now by state: flooded (the table over its roof), at the
    /// water table, dry (the table under its floor).
    pub cave_cols: u32,
    pub levels: u32,
    pub flooded: u32,
    pub water_table: u32,
    pub dry: u32,
    /// Passages that captured in the epoch, stands too short for a capture (left dry), passages the stripping unroofed or whose
    /// bed left.
    pub new_levels: u32,
    pub failed_stands: u32,
    pub destroyed: u32,
    /// Columns that had a drain and the mean years of it, of the epoch's 20 Myr.
    pub drain_cols: u32,
    pub drain_years_mean: f64,
    /// Calcite the passages dissolved from their beds in the epoch (whole moles of the sample), and the speleothem they laid and
    /// the speleothem total in all the passages.
    pub dissolved_mol: i128,
    pub deposited_mol: i128,
    pub speleothem_mol: i128,
    /// The denudation the passages' dissolution makes over the columns that hold limestone above base level, m/Myr (mean), and
    /// over the columns that had a drain.
    pub denudation_m_myr: f64,
    pub denudation_drain_m_myr: f64,
    /// The deepest dry passage under its column's surface, m, and the lowest dry floor over the sea, m.
    pub deepest_dry_m: f64,
    pub lowest_dry_z_m: f64,
    /// The books at the epoch's end (after the caves), templates built and the seconds they and the caves took.
    pub book_ok: bool,
    pub templates: u32,
    pub secs: f64,
}

/// THE CAVES at the end of the history (`Realm::karst_report`): what the finished realm holds.
#[derive(Clone, Debug, Default)]
pub struct KarstReport {
    /// Land columns at the end, and those whose karstifiable limestone (marble where `Set::marble`) stands above the column's base
    /// level, and those of them whose bed is a recrystallised one.
    pub land_cols: u32,
    pub limestone_cols: u32,
    pub marble_cols: u32,
    /// Of the land columns with a karstifiable bed above base level, those whose beds are at least `Set::host_min_m` thick (the
    /// others hold a trace: the realm's denudation strips what the shelf laid within the epoch it emerges), the thickest exposed bed,
    /// m, and the calcite all the exposed beds hold, mol.
    pub thick_cols: u32,
    pub thickest_m: f64,
    pub exposed_mol: i128,
    /// Columns with passages, passages, by state at the end.
    pub cave_cols: u32,
    pub levels: u32,
    pub flooded: u32,
    pub water_table: u32,
    pub dry: u32,
    /// The deepest dry passage under its column's surface, m, the lowest dry floor over the sea, m, and the oldest drying, Myr
    /// before the end of the history.
    pub deepest_dry_m: f64,
    pub lowest_dry_z_m: f64,
    pub oldest_dry_myr: f64,
    /// Speleothem in all the passages, mol (the sample's), and mass, kg.
    pub speleothem_mol: i128,
    pub speleothem_kg: f64,
    /// Calcite the passages dissolved over the history, mol (the sample's) and as a depth over the column-epochs that held
    /// limestone above base level, m/Myr; the epochs' passages of them.
    pub dissolved_mol: i128,
    pub limestone_col_epochs: u32,
    pub denudation_m_myr: f64,
    /// Passages that captured, stands too short for a capture, passages unroofed.
    pub new_levels: u32,
    pub failed_stands: u32,
    pub destroyed: u32,
    /// THE PRESENT'S CLOCK: the passages whose stand began within `young_myr` of the end of the history (and how many of them are dry),
    /// the age of the youngest dry passage's drying (NaN: none), and the age of the youngest passage, Myr.
    pub young_myr: f64,
    pub young: u32,
    pub young_dry: u32,
    pub youngest_dry_myr: f64,
    pub youngest_myr: f64,
}

/// THE LAVA TUBES of an epoch (`Realm::tube_epoch`), counted at the epoch's end. Counts are expectations (a family of alike tubes
/// is a real number of them).
#[derive(Clone, Debug, Default)]
pub struct TubeRow {
    /// Columns that were laid lava on land this epoch, in how many edifices (connected sets of them), the lava's volume, km3.
    pub lava_cols: u32,
    pub edifices: u32,
    pub lava_km3: f64,
    /// Of the lava columns: those whose lava is aa (over the threshold on their slope), those too flat to drain a tube, those with a
    /// lava the GRD model has no melt for, those whose flow path (or flow) is too short for a tube, and those that made tubes.
    pub aa_cols: u32,
    pub flat_cols: u32,
    pub no_lava_cols: u32,
    pub short_cols: u32,
    pub tube_cols: u32,
    /// The lava columns by the setting of the column that epoch: plume, arc, other.
    pub by_setting: [u32; 3],
    pub tube_by_setting: [u32; 3],
    /// The mean thickness of the lava laid on a lava column this epoch, m, the mean denudation of those columns, m/Myr, the mean flow
    /// over which their lava goes aa, m3/s, the columns whose lava is pahoehoe, and the columns whose bed of the epoch's lava the
    /// epoch's rain had stripped (or left too thin for a roof and a tube) at its end.
    pub lava_m_mean: f64,
    pub e_m_myr_mean: f64,
    pub q_crit_mean_m3_s: f64,
    pub pahoehoe_cols: u32,
    pub host_gone: u32,
    /// The mean flow of the epoch's sustained eruptions, m3/s, and the mean length of one tube made, km.
    pub q_mean_m3_s: f64,
    pub length_mean_km: f64,
    /// Tubes the epoch's eruptions made, and the tubes lost this epoch (all columns) to the lava laid over them and to the
    /// unroofing of their roofs.
    pub made: f64,
    pub filled: f64,
    pub unroofed: f64,
    /// Tubes the realm holds at the epoch's end, in how many columns, by state, their length (km, all, dry, at the water table,
    /// flooded) and the walkable ones (`tube::Set::walkable_m`), the void they hold (m3, km3 of the sample).
    pub cave_cols: u32,
    pub count: f64,
    pub dry: f64,
    pub partly: f64,
    pub flooded: f64,
    pub length_km: f64,
    pub dry_km: f64,
    pub wt_km: f64,
    pub flooded_km: f64,
    pub walkable: f64,
    pub walkable_km: f64,
    pub void_m3: f64,
    /// The longest tube any family holds, km, and the lowest dry floor over the sea, m.
    pub longest_km: f64,
    pub lowest_dry_z_m: f64,
    /// THE PRESENT'S CLOCK: the lava columns whose lava was laid in the epoch's last window (a shield's life), and the age of the oldest
    /// tube that could be alive at the epoch's end among the families this epoch made, years.
    pub window_cols: u32,
    pub span_max_yr: f64,
    pub secs: f64,
}

/// THE LAVA TUBES at the end of the history (`Realm::tube_report`): what the finished realm holds, and what it made.
#[derive(Clone, Debug, Default)]
pub struct TubeReport {
    pub cave_cols: u32,
    pub families: u32,
    pub count: f64,
    pub dry: f64,
    pub partly: f64,
    pub flooded: f64,
    pub length_km: f64,
    pub dry_km: f64,
    pub flooded_km: f64,
    pub walkable: f64,
    pub walkable_km: f64,
    pub void_m3: f64,
    pub longest_km: f64,
    /// Over the history: lava columns, those aa, those too flat, those with a lava with no model, those too short, tubes made, filled
    /// by lava, unroofed.
    pub lava_col_epochs: u32,
    pub aa_cols: u32,
    pub flat_cols: u32,
    pub no_lava_cols: u32,
    pub short_cols: u32,
    pub tube_col_epochs: u32,
    pub made: f64,
    pub filled: f64,
    pub unroofed: f64,
    /// Where the lava was laid on land by the setting of the column that epoch: plume, arc, other (lava columns).
    pub by_setting: [u32; 3],
    /// The same for the columns that made tubes.
    pub tube_by_setting: [u32; 3],
    /// Lava columns whose lava is pahoehoe, and those that made tubes whose bed of the epoch's lava was gone at the epoch's end.
    pub pahoehoe_cols: u32,
    pub host_gone: u32,
    /// Means over the lava column-epochs: the lava laid on a column, m, and the denudation of it, m/Myr.
    pub lava_m_mean: f64,
    pub e_m_myr_mean: f64,
    /// THE PRESENT'S CLOCK: the tubes' ages at the end of the history, Myr: the oldest tube any family can hold, the mean over the tubes
    /// held, and the tubes (and how many of them are dry) whose oldest possible age is under `young_myr`.
    pub age_oldest_myr: f64,
    pub age_mean_myr: f64,
    pub young_myr: f64,
    pub young: f64,
    pub young_dry: f64,
}

/// THE IRON SEA (ANOXIC v2, `Settings::anoxic`; module doc): one epoch of the open ocean's iron and silica under an air without O2.
/// Concentrations are mmol per kg of the realm's sea (its share of the planet's ocean, `ocean_m_per_land_column` per land column).
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct IronSea {
    /// The open ocean's Fe(II) and Si before the epoch's precipitation, and after it, mmol/kg.
    pub fe_in_mm: f64,
    pub si_in_mm: f64,
    pub fe_end_mm: f64,
    pub si_end_mm: f64,
    /// The sea's pH (Pitzer, `brine::speciation`) and the saturation it held before the precipitation: log10 Omega of siderite,
    /// greenalite and amorphous silica.
    pub ph: f64,
    pub log_omega: [f64; 3],
    /// The dissolved Fe(II) each Fe phase alone would hold the sea at, mmol/kg (siderite; greenalite at the sea's final Si).
    pub fe_sat_mm: [f64; 2],
    /// Moles precipitated: siderite, greenalite, opal (chert).
    pub sid_mol: i64,
    pub gre_mol: i64,
    pub opal_mol: i64,
    /// Sea columns that took a share, the metres each was given, and the moles (of every element) that found no room and went to the
    /// planet's store (`gone`).
    pub laid_cols: u32,
    pub laid_m: f64,
    pub gone_mol: i128,
    /// ANOXIC v3 (`IronSea3`), zero under v2: THE VENTS (`Realm::iron_sea3`): the planet's axial hydrothermal heat (W) and the water it
    /// drives through the axis (kg/yr), the realm's share of the planet's ocean, and the Fe and Si its vents gave the realm's sea (mol), the
    /// Fe the land's rivers gave it in the epoch (mol: the reservoir's growth less the vents).
    pub axial_w: f64,
    pub axial_kg_yr: f64,
    pub share: f64,
    pub vent_fe_mol: i128,
    pub vent_si_mol: i128,
    pub river_fe_mol: i128,
    pub river_si_mol: i128,
    /// THE TWO WATERS: the deep water's and the shelf's temperature (K), activity pH, and the Fe they end the epoch at (mmol/kg: the
    /// water that sinks from the shelf, and its own saturation in the deep).
    pub t_k: [f64; 2],
    pub ph2: [f64; 2],
    pub fe_steady_mm: [f64; 2],
    pub si_steady_mm: [f64; 2],
    /// Moles precipitated on the SHELF (the upwelled deep water warmed and degassed: siderite, greenalite, opal) and in the DEEP (the water
    /// sinking cold: the same three), and the Fe(II) the UV oxidised in the surface water (goethite) with its H2 (to the planet's store:
    /// it escapes).
    pub shelf: [i64; 3],
    pub deep: [i64; 3],
    pub uv_fe_mol: i64,
    pub uv_h2_mol: i64,
    /// Where it was laid: shelf columns and the metres each took (mean); the slope's (deep columns whose floor did not turn over in the
    /// epoch: the coast's own ground, which keeps its pile); the deep floor's (every deep column, the slope's included); the moles of
    /// every element laid on the realm's share of the floor beyond the window (to the planet's slab: its plates carry it to the
    /// trenches) and of the shelf's that found no room on the window's shelf (they went down the slope).
    pub shelf_cols: u32,
    pub shelf_m: f64,
    pub slope_cols: u32,
    pub slope_m: f64,
    pub deep_cols: u32,
    pub deep_m: f64,
    pub slab_mol: i128,
    pub shelf_spill_mol: i128,
    /// The weight per cent Fe of what the epoch laid on the shelf, the slope and the deep floor (the window's beds of the epoch).
    pub wt_fe: [f64; 3],
    /// ANOXIC v4 (`IronSea4`), zero under v3: the sea vector the two waters read (Na, K, Mg, Ca, Cl, S, C, the open ocean's Si, Fe, and the
    /// water, mol), for the record.
    pub sea_in: [i64; 10],
    /// THE SHARE: the window's shelf and deep floor (km2) against the realm's share of the planet's (km2: `share` of the ocean's area, the
    /// shelf `IronSea4::shelf_share` of it), and the moles (of every atom) the window's floor took beyond its share's precipitate, from the
    /// planet's ocean beyond the window (the planet's store, `gone`, for the Fe, Si and Mn; the air and the ocean's water for the rest).
    pub win_km2: [f64; 2],
    pub share_km2: [f64; 2],
    /// The share of the rivers' part of the precipitate the window's shelf and deep floor take (the planet's rivers per area of its floor:
    /// the window's rivers times the planet's land over the window's, over the planet's shelf or deep floor, times the window's).
    pub river_k: [f64; 2],
    pub drawn_mol: i128,
    /// What the window's floor kept, mol, by phase (siderite, greenalite, opal, goethite, rhodochrosite).
    pub kept: [i64; 5],
    /// THE SHARED ROOM: the epoch's other sediment (the rivers' debris, the shelf's carbonate) the iron sea's share of a column's room
    /// displaced down the slope (m summed over the columns that gave it), the moles of it the slope and the deep floor had no room for (to
    /// the planet's slab), and the mean share of the room the shelf's columns kept for what was there before the iron sea.
    pub displaced_m: f64,
    pub displaced_slab_mol: i128,
    pub shelf_kept_share: f64,
    /// THE COMPACTION: the thickness the cover lost (m, summed over columns) and the pore water it gave the sea (mol H2O).
    pub compact_m: f64,
    pub compact_water_mol: i128,
    /// MANGANESE: the vents' and the rivers' Mn (mol), the Mn the two waters end at (mmol/kg: the deep's and the shelf's), the open ocean's
    /// at the epoch's end, rhodochrosite laid by the shelf and by the deep (mol) and its log10 Omega in the shelf water before.
    pub vent_mn_mol: i128,
    pub river_mn_mol: i128,
    pub mn_steady_mm: [f64; 2],
    pub mn_end_mm: f64,
    pub rhod: [i64; 2],
    pub lo_rhod: f64,
}

/// ANOXIC v3, THE IRON SEA'S TWO WATERS (module doc; `Realm::iron_sea3`). Read only with `Settings::anoxic`; `on` picks v3 over v2's one sea.
#[derive(Clone, Debug, PartialEq)]
pub struct IronSea3 {
    pub on: bool,
    /// THE VENTS. The heat each kg of new crust can give the axis's circulation: its latent heat of crystallisation and its cooling from the
    /// temperature it freezes at to the vent fluid's (J/kg, J/kg/K, C; Gillis & Coogan 2018 sec. 4: "L is the latent heat of
    /// crystallization (420-500 kJ/kg)", "specific heat capacity of the lower crust (1,400-1,600 J kg-1 C-1)", "Tl (1250-1200 C)";
    /// the vent's "350 +- 30 C", Mottl 2003 via Alt 2003 p. 855), the share of it the high-temperature AXIAL circulation takes (Mottl:
    /// "1.8 +- 0.3 TW" at the axis of the "2.83 +- 0.31 TW" the crust's latent heat and its cooling to 350 C hold, Alt 2003 p. 855, Dauphas
    /// et al. 2023 s4.1.1), and the heat each kg of vent water carries out ("1540 +- 200 J/g at 300-600 bars", Mottl via Dauphas s4.1.1).
    /// The ridge FLANK's warm springs carry no Fe ("< 0.1 u" mol/kg, Alt 2003 Table 1; "below the detection limit of 0.05 umol/kg",
    /// Dauphas s4.1.2): the flank is no Fe source and is left out. Sources: `source notes: anoxic3-vents-bif-uv.md` A1-A4.
    // judgment: the middles of the quoted ranges (460 kJ/kg, 1500 J/kg/K, 1225 C).
    pub latent_j_kg: f64,
    pub cp_rock_j_kg_k: f64,
    pub t_crust_c: f64,
    pub t_vent_c: f64,
    pub axial_share: f64,
    pub h_vent_j_kg: f64,
    /// The vent fluid's Fe and Si, mol/kg: "5.8 +- 3.4 mmol/kg" Fe, the global mean above 340 C (Diehl & Bach 2020 via Dauphas s4.1.1);
    /// Si "14.3 - 22 m" mol/kg (Alt 2003 Table 1).
    // judgment: Si the middle of Alt's range, 18 mmol/kg. The modern fluid is kept for the Archean: Kump & Seyfried 2005 argue for more Fe
    // without sea sulphate (1-2 orders, Konhauser 2007 p. 88), Shibuya's experiments for far less (0.002-0.042 mmol/L, Dauphas s4.3).
    pub vent_fe_mol_kg: f64,
    pub vent_si_mol_kg: f64,
    /// THE TWO WATERS. The deep water is the surface's mean temperature less this (K), not below the sea water's freezing point (K).
    // judgment: 13 K, today's: the deep water at 2 C (Tivey 2007 Table 1, `hydrothermal.md`) under a mean surface of about 15 C (not read);
    // the freezing point -1.9 C (not read).
    pub deep_dt_k: f64,
    pub t_freeze_k: f64,
    /// THE UV: the most Fe(II) the light oxidises in the surface water, mol per m2 of sea per year, of the Fe(II) the minerals leave
    /// dissolved (2 Fe++ + 2 H+ + hv -> 2 Fe+++ + H2, Bekker 2010 eq. 4). Default 0: Konhauser et al. 2007 (EPSL 258:87) measured no
    /// Fe(II) loss under UV-A and found "photochemical contribution to solid-phase precipitation would have been negligible" in water
    /// carrying Si and HCO3- (the Fe(II) minerals form first). Francois 1986's "0.5 mol Fe(II) m-2 yr-1" (via Konhauser 2007 p. 89) is
    /// the upper arm (`anoxic3_sea_dump` with ANOXIC3_UV).
    pub uv_fe_mol_m2_yr: f64,
    /// The time the whole sea takes to pass the surface and sink again, years: the epoch is stepped at it (each step the epoch's supply of
    /// that many years comes in, the whole sea passes the shelf and sinks). "The mixing timescale of the modern ocean is around 1 kyr";
    /// Archean "500 to 2,000 years" (Dauphas et al. 2023 s7-8).
    pub mix_years: f64,
}

impl Default for IronSea3 {
    fn default() -> IronSea3 {
        IronSea3 {
            on: false,
            latent_j_kg: 4.6e5,
            cp_rock_j_kg_k: 1500.0,
            t_crust_c: 1225.0,
            t_vent_c: 350.0,
            axial_share: 1.8 / 2.83,
            h_vent_j_kg: 1.54e6,
            vent_fe_mol_kg: 5.8e-3,
            vent_si_mol_kg: 18.0e-3,
            deep_dt_k: 13.0,
            t_freeze_k: 271.25,
            uv_fe_mol_m2_yr: 0.0,
            mix_years: 1000.0,
        }
    }
}

/// ANOXIC v4, WHERE THE IRON FORMATION LIES (module doc; `Realm::iron_lay4`). Read only with `Settings::anoxic` and `IronSea3::on`; `on`
/// turns v4 on over v3.
#[derive(Clone, Debug, PartialEq)]
pub struct IronSea4 {
    pub on: bool,
    /// THE SHARE: the shelf's share of the ocean floor: Harris et al. 2014 (Mar. Geol. 352:4-24) Table 2, "All Oceans (All shelf)
    /// 32,242,540 [km2] 8.91 [%]" of the ocean's area (`source notes: globeland7.md` s.6).
    // judgment: today's shelf share for the planet in every epoch.
    pub shelf_share: f64,
    /// THE COMPACTION (Athy's law, porosity phi0 exp(-c z) at the depth z below the column's top, km): shale for the rivers' debris and
    /// the iron sea's mud, chalk for the carbonate: Sclater & Christie 1980's fits as Wangen 2010 reprints them (phi = phi0 exp(-z / z0):
    /// shale 0.63, z0 1,960 m; chalk 0.70, 1,408 m; `source notes: anoxic4-strata-mn.md` A). The tuples are (phi0, 1 / z0 per km).
    pub athy_shale: (f64, f64),
    pub athy_chalk: (f64, f64),
    /// MANGANESE: the vent fluid's Mn, mol/kg: the vent fluid's Fe (`IronSea3::vent_fe_mol_kg`) times the median Mn/Fe of Von Damm 1990's
    /// Table 2c high-temperature vents (18 paired rows, Mn/Fe 0.12 to 1.15, median 0.36; Tivey 2007 Table 1 ranges Fe 7-18,700 and Mn 59-3,300
    /// umol/kg; `source notes: anoxic4-strata-mn.md` C).
    // judgment: the median ratio (sum Mn / sum Fe is 0.28) on Diehl & Bach's 5.8 mmol/kg Fe: 2.09 mmol/kg.
    pub vent_mn_mol_kg: f64,
    /// THE BASE LEVEL (`Realm::iso_path_cut`): a land column strips at most what lowers it to the sea. Its own switch under `on` (on in
    /// `Settings::anoxic4`), as it moves the land's denudation, not only the sea's beds: off, the window's near-sea columns are the
    /// shelf the background denudation cuts under the sea.
    pub base_level: bool,
}

impl Default for IronSea4 {
    fn default() -> IronSea4 {
        IronSea4 { on: false, shelf_share: 0.0891, athy_shale: (0.63, 1.0 / 1.96), athy_chalk: (0.70, 1.0 / 1.408), vent_mn_mol_kg: 0.36 * 5.8e-3, base_level: false }
    }
}

/// ANOXIC v4, MANGANESE: the sea's Mn(II) held at rhodochrosite's saturation in a water (`iron_sea_water3`'s activities; Mn++ with the LLNL
/// complexes MnHCO3+, MnCO3(aq), MnOH+, `weather::log_k_mn_complexes`, as `iron_sea_eq` holds Fe++). Rhodochrosite shares only the carbonate
/// ion with the Fe phases, which the open system holds: it is its own equilibrium. Returns (Mn left, rhodochrosite mol/kg, log10 Omega
/// before).
// judgment: Mn++ takes Fe++'s activity coefficient (its own Pitzer lines, `iron_sea_water3`), the monovalent complexes Na+'s, as Fe's do.
pub fn mn_sea_eq(iw: &IronWater, t_k: f64, mn: f64) -> (f64, f64, f64) {
    let l = |x: f64| libm::log10(x.max(1.0e-300));
    let e = |x: f64| libm::pow(10.0, x);
    let (g2, g1) = (iw.g2, iw.g1);
    let (a_h, a_hco3) = (e(iw.la_h), e(iw.la_hco3));
    let k = weather::log_k_mn_complexes();
    let sp_mn = 1.0 + e(k[0]) * a_hco3 * g2 / g1 + e(k[1]) * a_hco3 * g2 / a_h + e(k[2]) * e(iw.la_w) * g2 / (a_h * g1);
    let lk = weather::log_ksp_rhodochrosite(t_k);
    let lo = l(mn / sp_mn * g2) + iw.la_co3 - lk;
    if !(mn > 0.0) || lo <= 0.0 {
        return (mn.max(0.0), 0.0, lo);
    }
    let sat = e(lk - iw.la_co3) * sp_mn / g2;
    (sat, mn - sat, lo)
}

/// ANOXIC v3: the activities of a sea water at `t_k` held at the air's CO2 `p_co2_atm` (atm), through THE SEA'S ONE CHEMISTRY
/// (`brine::speciate_sea`: Pitzer, the vector's minor ions and borate, the database's constants at `t_k`), with `si_mol` of silica in it.
/// Fe++ takes its own Pitzer coefficient (pitzer.dat's Fe-Cl and Fe-SO4 lines); the monovalent Fe complexes Na+'s (judgment, as v2).
pub fn iron_sea_water3(sea: &[i64; N_EL], si_mol: i128, t_k: f64, p_co2_atm: f64) -> Option<IronWater> {
    use brine::Sp;
    let water = sea[el(El::H)] / 2;
    if !(water > 0) || !(p_co2_atm > 0.0) {
        return None;
    }
    let mut v = *sea;
    v[el(El::Si)] = i64::try_from(si_mol.max(1)).ok()?;
    let sp = brine::speciate_sea(&v, water, t_k, Some(p_co2_atm));
    let l = |x: f64| libm::log10(x.max(1.0e-300));
    let m = |q: Sp| sp.m[q as usize];
    let la_h = sp.ln_a_h / core::f64::consts::LN_10;
    // the total scale, for the report: the free H+ with the sulphate's (the Guide's KS at the water's salinity, `deposit::read_sea`)
    let w = deposit::read_sea(sea).ok()?;
    let k = sea::constants(t_k, w.s);
    let st = sea::composition(w.s)[sea::Sol::SO4 as usize];
    let h_free = libm::exp(sp.ln_a_h) / sp.gamma(Sp::H);
    let ph_t = -l(h_free * (1.0 + st / k.ks));
    let (m4, m3) = (m(Sp::H4SiO4), m(Sp::H3SiO4));
    Some(IronWater {
        ph_t,
        la_h,
        la_co3: l(m(Sp::CO3) * sp.gamma(Sp::CO3)),
        la_hco3: l(m(Sp::HCO3) * sp.gamma(Sp::HCO3)),
        la_w: sp.ln_aw / core::f64::consts::LN_10,
        g2: sp.gamma(Sp::Fe),
        g1: sp.gamma(Sp::Na),
        g_si: sp.gamma(Sp::H4SiO4),
        f_si: if m4 + m3 > 0.0 { m4 / (m4 + m3) } else { 1.0 },
    })
}

/// THE IRON SEA: the activities of the sea the iron and silica precipitate from (`iron_sea_water`).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct IronWater {
    /// The Guide's total-scale pH (`sea::speciate`, the realm's shelf carbonate's), and the activity pH it gives: log10 a(H+) = log10 ([H+]free
    /// gamma(H+)).
    pub ph_t: f64,
    pub la_h: f64,
    /// log10 a(CO3--), a(HCO3-), a(H2O).
    pub la_co3: f64,
    pub la_hco3: f64,
    pub la_w: f64,
    /// Activity coefficients: a divalent cation's (Fe++, as Mg++) and a monovalent's (the complexes FeHCO3+ and FeOH+, as Na+), and H4SiO4's;
    /// `f_si` the share of the dissolved silica that is H4SiO4.
    pub g2: f64,
    pub g1: f64,
    pub g_si: f64,
    pub f_si: f64,
}

/// THE IRON SEA: the activities of the sea vector `sea` with the open ocean's silica `si_mol` (mol). The carbonate system is the one the realm's
/// shelf carbonate reads, the Dickson Guide's (`sea::speciate`: DIC, alkalinity, salinity and temperature, borate included), so the sea that
/// is at calcite's saturation there is at it here. Its total carbonate ion is made an activity through the calcite it sets: Mucci's
/// stoichiometric Ksp* against the thermodynamic Ksp of the same fit (`sea::ksp_calcite`, `sea::log10_ksp_calcite_pure`) is gamma_T(Ca++)
/// gamma_T(CO3--), and Ca++'s is taken as Pitzer's free-ion one (brine.rs has no Ca-carbonate pair). The free ions' activity coefficients,
/// the water's activity and the silicic acid's split are Pitzer's (`brine::speciation`, at 25 C: brine.rs has no temperature).
// judgment: Pitzer's own carbonate system is not used: brine.rs reads a sea's alkalinity as the charge excess of its strong ions, which leaves
// out the Reference Composition's minor ions (Sr, Br, F: `deposit::Water::ta`) and the borate, and with them corrected it still gives reference
// seawater (DIC 2.0, TA 2.3 mmol/kg) an activity pH of 7.58 against the Guide's 8.00 total-scale (test
// `the_iron_sea_holds_its_fe_at_the_saturation_of_what_it_precipitates`): the realm's sea is the Guide's.
// judgment: concentrations per kg of solution (the Guide's) taken as per kg of water (3.5 % at 35).
pub fn iron_sea_water(sea: &[i64; N_EL], si_mol: i128, t_k: f64) -> Option<IronWater> {
    use brine::Sp;
    let w = deposit::read_sea(sea).ok()?;
    let c = sea::speciate(w.dic, w.ta, t_k, w.s)?;
    let water = sea[el(El::H)] / 2;
    if !(water > 0) {
        return None;
    }
    let mut v = *sea;
    v[el(El::Si)] = i64::try_from(si_mol.max(1)).ok()?;
    let sp = brine::speciation(&v, water);
    let l = |x: f64| libm::log10(x.max(1.0e-300));
    let la_h = l(c.h_free * sp.gamma(Sp::H));
    let la_co3 = sea::log10_ksp_calcite_pure(t_k) - l(sea::ksp_calcite(t_k, w.s)) + l(c.co3) - l(sp.gamma(Sp::Ca));
    let la_hco3 = la_h + la_co3 + weather::pk2(t_k);
    // the silicic acid's split at the Guide's pH: m(H3SiO4-)/m(H4SiO4) goes as 1/a(H+) (brine.rs's K and gammas)
    let (m4, m3) = (sp.m[Sp::H4SiO4 as usize], sp.m[Sp::H3SiO4 as usize]);
    let r = if m4 > 0.0 { m3 / m4 * exp(sp.ln_a_h) / libm::pow(10.0, la_h) } else { 0.0 };
    Some(IronWater {
        ph_t: c.ph,
        la_h,
        la_co3,
        la_hco3,
        la_w: l(sp.a_w()),
        g2: sp.gamma(Sp::Mg),
        g1: sp.gamma(Sp::Na),
        g_si: sp.gamma(Sp::H4SiO4),
        f_si: 1.0 / (1.0 + r),
    })
}

/// THE IRON SEA: the equilibrium of a sea with the three phases an anoxic sea precipitates (siderite FeCO3, greenalite Fe3Si2O5(OH)4 as its
/// amorphous precursor, amorphous silica SiO2), each held at its saturation as the soils' sinks are (`weather::log_ksp_siderite`,
/// `log_k_greenalite_precursor`, `log_k_sio2_am`), at the sea's own activities (`iron_sea_water`), its Fe++ with the LLNL Fe complexes
/// FeHCO3+, FeCO3(aq), FeOH+ (`weather::log_k_fe_complexes`).
// judgment: Fe++ takes Mg++'s Pitzer activity coefficient (pitzer.dat lists Fe++ with Cl- only beside the sulphates: its Cl- B0 0.335925,
// B1 1.53225, C0 -0.00860725, lines 514, 566, 617, against Mg++'s 0.351, 1.65, 0.00651, lines 537, 589, 640, and brine.rs carries no Fe), and
// the monovalent complexes Na+'s.
// The pH and the carbonate are fixed (the sea's carbon follows the air, `relax_sea`); the totals `fe` and `si` (mol/kg) are the open ocean's.
// Returns (Fe left, Si left, moles per kg of siderite, greenalite, opal, the log Omegas before, the Fe each Fe phase alone holds the sea at).
pub fn iron_sea_eq(iw: &IronWater, t_k: f64, fe: f64, si: f64) -> (f64, f64, [f64; 3], [f64; 3], [f64; 2]) {
    let l = |x: f64| libm::log10(x.max(1.0e-300));
    let e = |x: f64| libm::pow(10.0, x);
    let (g2, g1) = (iw.g2, iw.g1);
    let (la_co3, la_w, ph) = (iw.la_co3, iw.la_w, -iw.la_h);
    let (a_h, a_hco3) = (e(iw.la_h), e(iw.la_hco3));
    let k = weather::log_k_fe_complexes();
    // total Fe(II) over free Fe++
    let sp_fe = 1.0 + e(k[0]) * a_hco3 * g2 / g1 + e(k[1]) * a_hco3 * g2 / a_h + e(k[2]) * e(la_w) * g2 / (a_h * g1);
    let (f_si, g_si) = (iw.f_si, iw.g_si);
    let la_fe = |fe: f64| l(fe / sp_fe * g2);
    let la_si = |si: f64| l(si * f_si * g_si);
    let (lk_sid, lk_gre, lk_am) = (weather::log_ksp_siderite(t_k), weather::log_k_greenalite_precursor(t_k), weather::log_k_sio2_am(t_k));
    let lo_sid = |fe: f64| la_fe(fe) + la_co3 - lk_sid;
    let lo_gre = |fe: f64, si: f64| 3.0 * la_fe(fe) + 2.0 * la_si(si) + la_w + 6.0 * ph - lk_gre;
    let lo_am = |si: f64| la_si(si) - lk_am;
    // the totals at each saturation
    let fe_sid = e(lk_sid - la_co3) * sp_fe / g2;
    let si_am = e(lk_am) / (f_si * g_si);
    let fe_gre = |si: f64| e((lk_gre - 2.0 * la_si(si) - la_w - 6.0 * ph) / 3.0) * sp_fe / g2;
    let si_gre = |fe: f64| e((lk_gre - 3.0 * la_fe(fe) - la_w - 6.0 * ph) / 2.0) / (f_si * g_si);
    let before = [lo_sid(fe), lo_gre(fe, si), lo_am(si)];
    const TOL: f64 = 1.0e-9;
    let ok = |fe_f: f64, si_f: f64, n: [f64; 3]| -> bool {
        n.iter().all(|&x| x >= -1.0e-15)
            && fe_f >= 0.0
            && si_f >= 0.0
            && (n[0] > 0.0 || lo_sid(fe_f) <= TOL)
            && (n[1] > 0.0 || lo_gre(fe_f, si_f) <= TOL)
            && (n[2] > 0.0 || lo_am(si_f) <= TOL)
    };
    // the active sets, at most two phases (two components): none, O, S, OS, G, OG, GS
    let mut cands: Vec<(f64, f64, [f64; 3])> = vec![(fe, si, [0.0; 3])];
    cands.push((fe, si_am, [0.0, 0.0, si - si_am]));
    cands.push((fe_sid, si, [fe - fe_sid, 0.0, 0.0]));
    cands.push((fe_sid, si_am, [fe - fe_sid, 0.0, si - si_am]));
    // G: x mol/kg of greenalite to its saturation (Omega falls as x grows)
    let xmax = (fe / 3.0).min(si / 2.0);
    if xmax > 0.0 && lo_gre(fe, si) > 0.0 {
        let (mut lo, mut hi) = (0.0f64, xmax);
        for _ in 0..200 {
            let mid = 0.5 * (lo + hi);
            if lo_gre(fe - 3.0 * mid, si - 2.0 * mid) > 0.0 {
                lo = mid;
            } else {
                hi = mid;
            }
        }
        let x = 0.5 * (lo + hi);
        cands.push((fe - 3.0 * x, si - 2.0 * x, [0.0, x, 0.0]));
    }
    // OG: Si at amorphous silica, Fe at greenalite's there
    {
        let fe_f = fe_gre(si_am);
        let x = (fe - fe_f) / 3.0;
        cands.push((fe_f, si_am, [0.0, x, si - si_am - 2.0 * x]));
    }
    // GS: Fe at siderite's, Si at greenalite's there
    {
        let si_f = si_gre(fe_sid);
        let x = (si - si_f) / 2.0;
        cands.push((fe_sid, si_f, [fe - fe_sid - 3.0 * x, x, 0.0]));
    }
    let (fe_f, si_f, n) = cands.into_iter().find(|&(a, b, n)| ok(a, b, n)).unwrap_or((fe, si, [0.0; 3]));
    let n = [n[0].max(0.0), n[1].max(0.0), n[2].max(0.0)];
    (fe_f, si_f, n, before, [fe_sid, fe_gre(si_f)])
}

#[derive(Clone, Debug, Default)]
pub struct EpochRow {
    pub t: usize,
    pub sky: &'static str,
    /// Cells of each setting over the map, and over the sampled columns.
    pub map_sites: [u32; 4],
    pub col_sites: [u32; 4],
    pub land_cols: u32,
    pub sea_cols: u32,
    /// The climate the epoch's rain saw (the planet's at the start), and the
    /// one the planet left at its end.
    pub t_k: f64,
    pub p_co2_ppm: f64,
    pub t_k_end: f64,
    pub p_co2_ppm_end: f64,
    pub runoff_m_per_yr: f64,
    /// THE ZONES of the epoch (`zones.rs`), at the planet's T at the start: whether
    /// they held, the realm's latitude (deg), its land's annual mean (K), the
    /// share of the year it is above freezing, the mean temperature of that
    /// season and of the frozen one (K), the share of the year its weathering
    /// runs (`Climate::wet_share`), the -10 C isotherm of the annual mean (deg
    /// north; -1 if none), the share of the planet's land above freezing (months
    /// averaged) and the offset of the outgoing radiation the pin took (W/m2).
    pub zone_ok: bool,
    pub zone_lat_deg: f64,
    pub zone_land_annual_k: f64,
    pub zone_warm_frac: f64,
    pub zone_warm_k: f64,
    pub zone_cold_k: f64,
    pub zone_wet_share: f64,
    pub zone_ice_line_deg: f64,
    pub zone_land_above_freezing: f64,
    pub zone_a_offset_w_m2: f64,
    pub planet: PlanetRow,
    /// Realm area over planet area.
    pub share: f64,
    /// Sample-to-map factor (the sampled columns' area into the map's).
    pub map_scale: f64,
    /// CO2 the melts degassed (to sea and air), mol, all of it (the crust
    /// that left the map included), and by setting: ridge, arc, plume. The
    /// CO2 the slab gave up at the arcs (drawn from the planet's slab store),
    /// and what the cooked beds gave.
    pub volcanic_co2_mol: i128,
    pub co2_by_setting: [i128; 3],
    pub slab_co2_mol: i128,
    pub metamorphic_co2_mol: i128,
    pub h2o_degassed_mol: i128,
    /// The H2O the arcs' melts took from the slab account this epoch (mol), and the same by element
    /// (whole moles, as drawn).
    pub slab_water_mol: i128,
    pub slab_water_el: PerEl<i128>,
    pub mantle_melted_g: f64,
    /// Crust the melts made over the sampled columns (m of crust, summed
    /// over columns), what the columns kept and what left for the planet's
    /// store.
    pub crust_made_m: f64,
    pub new_crust_m: f64,
    pub crust_left_m: f64,
    /// Old piles sent to the planet's store by a ridge's drift: beds.
    pub piles_left: u32,
    /// Rain: columns denuded, CO2 the reactions took (mol, the epoch's), the
    /// water through (mol), the exported load (mol: Ca, Mg, Na, K, SiO2,
    /// HCO3), columns whose stack ran short of the denudation.
    pub weathered_cols: u32,
    pub co2_consumed_mol: i128,
    pub water_mol: i128,
    pub load: [i128; 6],
    pub refused: u32,
    /// Denudation: mean over the land columns of the relief at the start of
    /// the epoch (the map's, THE RELIEF) and at its end (m), the denudation
    /// (the epoch's mean, at its start and at its end; m/Myr) and the soil at
    /// the end (m); columns bare of soil; the rock stripped (m, summed over
    /// columns: the epoch's exhumation, from the columns' OWN stacks), the
    /// rock asked for; mean chemical depletion fraction of the weathered
    /// rock. `relief_decay` is the mean relief at 0, 1/16, 1/8, 1/4, 1/2 and
    /// the whole of the epoch.
    pub relief_mean_m: f64,
    pub relief_end_mean_m: f64,
    pub relief_decay: [f64; 6],
    pub denudation_mean_m_myr: f64,
    pub e_start_mean_m_myr: f64,
    pub e_end_mean_m_myr: f64,
    pub windows_mean: f64,
    pub soil_mean_m: f64,
    pub bare_cols: u32,
    pub stripped_m: f64,
    pub wanted_m: f64,
    pub exhumed_m: f64,
    /// Rock from below (EXHUMATION, `top_up`): the basement the stacks that ran
    /// out were given, m summed over columns, and how many columns.
    pub below_m: f64,
    pub below_cols: u32,
    /// Moles of the glass's silicon the soils dissolved.
    pub glass_si_dissolved_mol: i128,
    pub cdf_mean: f64,
    pub clastic_m: f64,
    /// Debris no sea column had room for, m of rock summed over the debris.
    pub bypass_m: f64,
    /// THE DRAINAGE of the epoch (`drain_map`), the land columns whose river
    /// reaches the sea, ends in a closed basin and leaves the map over its
    /// edge, the debris the last two took (m summed over the debris: what left
    /// the map, what the closed basins kept) and the solutes the closed basins
    /// kept (mol, all elements).
    pub drain: DrainRow,
    pub route_cols: [u32; 3],
    pub offmap_m: f64,
    pub closed_m: f64,
    pub closed_solute_mol: i128,
    /// THE PAN: each closed basin's evaporation, the dissolved moles the salts
    /// took out of the pans (all elements, hydration water not counted), the water of
    /// crystallisation the sea gave them (mol H2O), and the pans of columns that are
    /// no longer in a closed basin, which went down their rivers to the sea (mol of all
    /// elements, columns).
    pub pans: Vec<PanRow>,
    pub pan_salt_mol: i128,
    /// The H and O (mol of atoms) the water cycle gave the salts beyond what the pans held of them (a brine whose alkalinity is
    /// more than its carbonate carries: `lay_pans`' `owed`); the sea paid them, they are in `pan_salt_mol` but were never in a pan.
    pub pan_owed_mol: i128,
    pub pan_water_mol: i128,
    pub pan_spilled_mol: i128,
    pub pan_spilled_cols: u32,
    /// The moles (all elements, crystal water included) of the soluble evaporites of land columns the
    /// epoch's rain dissolved before the denudation (`dissolve_evaporites`): to the closed basins'
    /// pans, and to the sea.
    pub evaporite_to_pan_mol: i128,
    pub evaporite_to_sea_mol: i128,
    /// Seconds the pans took.
    pub pan_secs: f64,
    /// RAIN SALT: the chloride (mol) the rain deposited on the sampled land, the part of it that
    /// ran to the sea (by rivers to the coast and over the map's edge: the sea gets back what the
    /// air took) and the part a closed basin kept, and all the moles of every element that went
    /// from the sea store into the pans.
    pub rain_cl_mol: i128,
    pub rain_cl_river_mol: i128,
    pub rain_cl_closed_mol: i128,
    pub rain_salt_closed_mol: i128,
    /// The shelf (THE SHELF): columns under the shelf's water, what the rate
    /// and the room would lay (mol CaCO3), what the alkalinity allows, the
    /// HCO3 of the realm's rivers as CaCO3 (half), what was laid (`carbonate_
    /// mol`), the thickness laid summed over columns and its largest, m, and
    /// the largest rate any column's got, m/Myr.
    pub shelf_cols: u32,
    pub carbonate_demand_mol: i128,
    pub carbonate_supply_mol: i128,
    pub carbonate_rivers_mol: i128,
    pub carbonate_mol: i128,
    pub carbonate_cols: u32,
    pub carbonate_m: f64,
    pub carbonate_max_m_myr: f64,
    pub meta_runs: u32,
    pub meta_no_assemblage: u32,
    pub h2o_released_mol: i128,
    pub co2_released_mol: i128,
    pub sea: island::SeaRow,
    /// THE IRON SEA (`Settings::anoxic` only; default, all zero, with the switch off): the open ocean's Fe and Si and what it laid.
    pub iron_sea: IronSea,
    /// The realm's fluxes at the scale of the whole map, mol/yr over the
    /// epoch (ONE clock): the CO2 the rain took, the CO2 of the melts and the
    /// slab at ridges, arcs and plumes, and of the cooked beds.
    pub weathering_rate: f64,
    pub volcanic_rate: f64,
    pub metamorphic_rate: f64,
    /// What the realm handed the planet's stocks, mol: out of the mantle
    /// (positive: more than its share) and into the rock (weathering).
    pub delta_out_mol: i128,
    pub delta_weathering_mol: i128,
    /// What the realm's own subduction handed the planet's slab stock beyond its share of the planet's
    /// flux into it (mol C, rock to slab; negative: the realm took down less than its share).
    pub delta_in_mol: i128,
    /// THE FLOOR: the turnover of the ocean floor.
    pub floor: FloorRow,
    /// THE ARC'S SLAB: the slab's water into the trench and into the wedge (Tg/Myr/m of trench; the wedge's share is
    /// Abers' loss over input), the wedge's bulk water (wt%), the melt fraction of the arc's melt (0: the wedge did
    /// not melt), the crust the arcs made (m, summed over the sample's columns) and the mantle they processed (g).
    pub arc_slab_in_flux: f64,
    pub arc_wedge_flux: f64,
    pub arc_x_bulk_wt: f64,
    pub arc_melt_f: f64,
    pub arc_crust_m: f64,
    pub arc_mantle_g: f64,
    /// The slab account's carbon and water (H2O) at the end of the epoch, the sample's moles: with the arcs on the realm's
    /// slab it never goes under (no top-up from the planet's slab).
    pub slab_c_mol_end: i128,
    pub slab_h2o_mol_end: i128,
    /// Each ridge cell of the sampled columns: (distance from the axis, km;
    /// crust age, Myr).
    pub ridge_ages: Vec<(f64, f64)>,
    /// THE GROUND: the map the epoch ran on (its start's), against the geology's.
    pub ground: GroundRow,
    /// THE OROGEN: what the epoch's shortening did.
    pub orogeny: OrogenyRow,
    /// THE MAGMAS: what the arcs' differentiating melts and the buried sediments' anatexis did in the epoch (`MagmaRow`).
    pub magma: MagmaRow,
    /// THE CAVES: what the epoch's limestone above its base level did.
    pub karst: KarstRow,
    /// THE GROUND WATER of the epoch (`ground.rs`), counted at the epoch's end.
    pub water: ground::WaterRow,
    /// THE LAVA TUBES: what the epoch's lava on land made and what the realm holds of tubes.
    pub tubes: TubeRow,
    /// THE RIVERS of the epoch (`river.rs`): the bed's incision, its slot, the canyons, the knickpoints.
    pub river: river::Row,
    /// ONE WATER of the epoch (`realm_water.rs`): the stream runoff the erosion read, by rock class; empty (`on` false) with `Settings::one_water` off.
    pub one_water: ground_water::OneWaterRow,
    pub book_ok: bool,
    /// mantle, residue, beds, sea, air, planet store, slab, interior: total moles of every element. The planet store, the slab
    /// and the interior are the realm's three accounts with the world beyond the window (the last is signed: negative, the
    /// off-map plate interior has given rock to the belts).
    pub reservoirs: [i128; 8],
    pub th_book_ok: bool,
    /// Seconds spent on: the melts, the land, the carbonate, the burial, the
    /// planet and the books.
    pub secs: [f64; 6],
}

impl EpochRow {
    /// The CO2 the realm's rain took over the CO2 its volcanoes, slab and
    /// cooked beds gave, both per year of the epoch.
    pub fn weathering_over_outgassing(&self) -> f64 {
        let out = self.volcanic_rate + self.metamorphic_rate;
        if out > 0.0 { self.weathering_rate / out } else { f64::NAN }
    }

    /// The same without the cooked beds.
    pub fn weathering_over_volcanic(&self) -> f64 {
        if self.volcanic_rate > 0.0 { self.weathering_rate / self.volcanic_rate } else { f64::NAN }
    }
}

// ---------------------------------------------------------------------------
// The ground
// ---------------------------------------------------------------------------

/// One column's input to the isostasy (`isostasy`): everything the column's own pile says, against its
/// reference.
#[derive(Clone, Copy, Debug, Default)]
pub struct GroundCol {
    /// Where its block stands on the map, m.
    pub at_m: (f64, f64),
    /// Its reference elevation against the datum, m (a continent's seed and the change of its
    /// thermal state; a sea floor's minus GDH1's depth at its age), and the water over it there, m.
    pub z_ref_m: f64,
    pub water_ref_m: f64,
    /// The crust made inside the column since its reference: thickness (m) and weight (kg/m2).
    pub dh_int_m: f64,
    pub dm_int_kg_m2: f64,
    /// The load on its surface since its reference (lava, debris, carbonate, salt; less the rock the
    /// rain stripped): thickness (m) and weight (kg/m2).
    pub dh_surf_m: f64,
    pub dm_surf_kg_m2: f64,
    /// ONE GROUND (`realm_ground.rs`): the mantle flow's normal stress on the plate's base as a weight, kg/m2 (negative lifts: `-rho_m F`, `F` the
    /// field `Realm::steer_m`); 0 with the switch off. A load the plate carries as it carries the surface's, not rock: nothing of it is in the pile.
    pub dm_dyn_kg_m2: f64,
    /// The plate's elastic thickness there, m (the 450 C isotherm), and the density of what fills the
    /// depression its load makes, kg/m3 (water at sea, the column's own rock on land).
    pub te_m: f64,
    pub rho_infill: f64,
}

/// What the isostasy is done with.
#[derive(Clone, Copy, Debug)]
pub struct GroundSet {
    /// The side of a column's block, m (`grid_n` km): the loads are block means.
    pub block_m: f64,
    /// The mantle's density at the planet's T_P, the sea's, gravity.
    pub rho_m: f64,
    pub rho_w: f64,
    pub g: f64,
    /// The sea level against the datum, m.
    pub sea_m: f64,
    /// Whether the surface loads are carried by the plate (else every column floats alone).
    pub flexure: bool,
}

/// The ground of a pass: the elevation of every column against the datum (flexure on), the same with
/// every column floating alone (local Airy), and the plate's share of what the surface loads weigh
/// that is carried away from the column (kg/m2).
#[derive(Clone, Debug, Default)]
pub struct Ground {
    pub z_m: Vec<f64>,
    pub z_airy_m: Vec<f64>,
    /// Per column, the share of its own surface load's weight the plate bears under the column itself (the
    /// diagonal of the normalised weights: 1 where every column floats alone, a few tenths for a block a plate with
    /// a flexural parameter of tens of km carries): what a metre of load raises the column by depends on it.
    pub self_w: Vec<f64>,
}

/// `-kei(x)`: the unit deflection of the thin plate under a point load, tabled (flex.rs's Kelvin
/// function) every `KEI_STEP` of the flexural parameter out to `KEI_MAX`.
const KEI_STEP: f64 = 0.005;
const KEI_MAX: f64 = 12.0;

fn kei_table() -> &'static [f64] {
    static T: std::sync::OnceLock<Vec<f64>> = std::sync::OnceLock::new();
    T.get_or_init(|| (0..=((KEI_MAX / KEI_STEP) as usize)).map(|k| -flex::kelvin((k as f64 * KEI_STEP).max(1.0e-6)).kei).collect())
}

/// `-kei(x)` by the table, linear between its points (0 past `KEI_MAX`: `kei` has decayed to under
/// 1e-3 of its value at the load).
fn minus_kei(x: f64) -> f64 {
    let t = kei_table();
    let u = x / KEI_STEP;
    let k = floor(u) as usize;
    if k + 1 >= t.len() {
        return 0.0;
    }
    let w = u - k as f64;
    t[k] * (1.0 - w) + t[k + 1] * w
}

/// The isostasy of every column of a window (THE GROUND). Each column floats on the mantle by
/// Archimedes (Turcotte & Schubert 2002 Eq. 2.2-2.3): its surface stands at
///
///   z = z_ref + [dH - dM / rho_m]  (the crust made inside it, which floats at its own Moho)
///           + dh - w               (what lies on its surface and the plate carries)
///
/// where `w` is the plate's deflection under the weight of the surface loads (and of the water that
/// fills a sea over the column, rho_w x its depth less the reference's). Without the plate's rigidity
/// the deflection is the load's weight over rho_m, `dM / rho_m`, column by column (Airy, T&S 2.2: a
/// crust of thickness h and density rho stands h (1 - rho / rho_m) above the mantle it displaces).
/// With it, the weight of a column's load is carried by the plate round it: the share of it each
/// neighbour feels is the thin elastic plate's own, `flex::Plate`'s point-load
/// deflection (`kei`, Johnson & Sandwell / gFlex) at each load's own Te, the load's own block taken as
/// the equal disc `flex::Plate::disc_center` reads, and the weights renormalised at every receiving
/// column to sum to one (so a load spread alike over the window is the Airy answer to the metre, at
/// the window's edges too, and the flexure only carries what differs from place to place). A plate
/// whose flexural parameter is shorter than a block (a hot thin plate, alpha under a block's half
/// side) reduces to the local answer; the shortest wavelength the grid holds is two blocks (T&S 5.13:
/// "topography with a wavelength less than about 100 km is not compensated").
pub fn isostasy(cols: &[GroundCol], set: &GroundSet) -> Ground {
    let n = cols.len();
    if n == 0 {
        return Ground::default();
    }
    let rho_m = set.rho_m;
    // the sea over a column: the water's weight against the reference's
    let water = |c: &GroundCol, z: f64| set.rho_w * ((set.sea_m - z).max(0.0) - c.water_ref_m);
    let base: Vec<f64> = cols.iter().map(|c| c.z_ref_m + c.dh_int_m - c.dm_int_kg_m2 / rho_m + c.dh_surf_m).collect();
    // local Airy: every column alone (a contraction of rho_w / rho_m on the water's share)
    let mut z_airy = base.clone();
    // (ONE GROUND: the mantle's stress weighs with the surface's load; the sum is taken only where it acts, so the switch off is the old answer bit for bit)
    let dm_of = |c: &GroundCol| if c.dm_dyn_kg_m2 != 0.0 { c.dm_surf_kg_m2 + c.dm_dyn_kg_m2 } else { c.dm_surf_kg_m2 };
    for (i, c) in cols.iter().enumerate() {
        let mut z = base[i] - dm_of(c) / rho_m;
        for _ in 0..40 {
            let next = base[i] - (dm_of(c) + water(c, z)) / rho_m;
            let done = (next - z).abs() < 1.0e-9;
            z = next;
            if done {
                break;
            }
        }
        z_airy[i] = z;
    }
    if !set.flexure {
        return Ground { z_m: z_airy.clone(), z_airy_m: z_airy, self_w: vec![1.0; n] };
    }
    let mut raw = plate_weights(cols, set);
    for i in 0..n {
        let row = &mut raw[i * n..(i + 1) * n];
        let sum: f64 = row.iter().sum();
        if sum > 1.0e-12 {
            row.iter_mut().for_each(|x| *x /= sum);
        } else {
            row.iter_mut().for_each(|x| *x = 0.0);
            row[i] = 1.0;
        }
    }
    let mut z = z_airy.clone();
    let mut load = vec![0.0f64; n];
    for _ in 0..40 {
        for j in 0..n {
            load[j] = dm_of(&cols[j]) + water(&cols[j], z[j]);
        }
        let mut worst = 0.0f64;
        for i in 0..n {
            let w: f64 = raw[i * n..(i + 1) * n].iter().zip(&load).map(|(a, l)| a * l).sum::<f64>() / rho_m;
            let next = base[i] - w;
            worst = worst.max((next - z[i]).abs());
            z[i] = next;
        }
        if worst < 1.0e-6 {
            break;
        }
    }
    let self_w = (0..n).map(|i| raw[i * n + i]).collect();
    Ground { z_m: z, z_airy_m: z_airy, self_w }
}

/// The plate's weights, NOT renormalised: row i (the receiver), column j (the load): what share of the load j's weight is borne beneath column i
/// (summed over the whole plane a load's weights are 1; over a window the plate is narrower than, less). The thin elastic plate's point-load
/// deflection (`kei`) at each load's own Te, the load's own block taken as the equal disc. A plate whose flexural parameter is shorter than half a block
/// bears its load at the column itself (1).
pub fn plate_weights(cols: &[GroundCol], set: &GroundSet) -> Vec<f64> {
    let n = cols.len();
    let rho_m = set.rho_m;
    let a_block = set.block_m * set.block_m;
    let a_eq = sqrt(a_block / PI_F);
    let mut raw = vec![0.0f64; n * n];
    for (j, cj) in cols.iter().enumerate() {
        let plate = flex::Plate { te_m: cj.te_m.max(0.0), e_pa: flex::E_PA, nu: flex::NU, rho_mantle: rho_m, rho_infill: cj.rho_infill.min(rho_m - 1.0), g: set.g };
        let alpha = plate.alpha_axi();
        if !(alpha > 0.5 * set.block_m) {
            raw[j * n + j] = 1.0;
            continue;
        }
        let k = a_block / (2.0 * PI_F * alpha * alpha);
        for (i, ci) in cols.iter().enumerate() {
            if i == j {
                // the load's own block: the uniform disc of its area
                raw[i * n + j] = plate.disc_center(1.0, a_eq) * plate.drho() * plate.g;
                continue;
            }
            let r = sqrt((ci.at_m.0 - cj.at_m.0).powi(2) + (ci.at_m.1 - cj.at_m.1).powi(2));
            raw[i * n + j] = k * minus_kei(r / alpha);
        }
    }
    raw
}

const PI_F: f64 = std::f64::consts::PI;

/// The highest relief the mantle store is planned for, m: no column of the window has more than this
/// round it (the store only holds a reserve for the rock a stack that runs out is given from below; what
/// is not drawn stays in it, in the book).
const PLAN_RELIEF_MAX_M: f64 = 8000.0;

/// The elevation of a continent's lithosphere from its conductive geotherm, m, against the
/// asthenosphere at `t_p_c` (relative: only changes matter): a plate that conducts a surface heat
/// flow `q` (W/m2) through a rock of conductivity `k` has T = T_s + (q/k) z, reaches the mantle's T_P at
/// `a = (T_P - T_s) k / q` and is denser than the asthenosphere over its depth by rho_m alpha (T_P - T)
/// (the sea floor's own thermal subsidence, Parsons & Sclater 1977, GDH1): it stands lower by
/// `alpha (T_P - T_s)^2 k / (2 q)`.
pub fn thermal_ground_m(alpha_per_k: f64, t_p_c: f64, t_s_c: f64, k_w_m_k: f64, q_w_m2: f64) -> f64 {
    let dt = (t_p_c - t_s_c).max(0.0);
    -alpha_per_k * dt * dt * k_w_m_k / (2.0 * q_w_m2.max(1.0e-4))
}

/// What one epoch's map of the ground says (`Realm::height`, the map the epoch runs on), and how it
/// differs from the geology's own (`World::above`).
#[derive(Clone, Debug, Default)]
pub struct GroundRow {
    /// The epoch the map is the start of (the last entry, `EPOCHS`, is the end of the history).
    pub t: usize,
    /// The sea level against the datum, m, and the volume of water on the window's cells, m x km2.
    pub sea_m: f64,
    pub water_m_km2: f64,
    /// Cells of the map above the sea (1 km2 each): the land's share of the window, the mean elevation of
    /// the land and the mean depth of the sea (m, positive), the highest and the deepest.
    pub land_frac: f64,
    pub land_mean_m: f64,
    pub ocean_mean_m: f64,
    pub highest_m: f64,
    pub deepest_m: f64,
    /// The sampled columns above the sea.
    pub land_cols: u32,
    /// Against the geology's map of the epoch (`World::above[min(t, EPOCHS - 1)]`): the correlation of the
    /// two maps' cells and the mean of ours less theirs, and the geology's own land share, mean land
    /// elevation and mean sea depth.
    pub corr_old: f64,
    pub mean_diff_old_m: f64,
    pub old_land_frac: f64,
    pub old_land_mean_m: f64,
    pub old_ocean_mean_m: f64,
    /// The columns' elevations: the root-mean-square of what the plate's flexure moved from the local
    /// Airy answer (m), and the largest.
    pub flex_rms_m: f64,
    pub flex_max_m: f64,
    /// Mean relief of the land columns (the window's highest less lowest ground within `relief_radius_km`,
    /// m).
    pub relief_mean_m: f64,
    /// The seam: the sea floor columns' elevation less GDH1's against their age, the largest (m), over the
    /// columns whose floor arrives bare (`Realm::floor_cand`): the flexure of the loads about them only.
    pub floor_dev_max_m: f64,
}

// ---------------------------------------------------------------------------
// The realm
// ---------------------------------------------------------------------------

pub struct Realm {
    pub seed: u32,
    pub set: Settings,
    pub world: Arc<World>,
    pub cols: Vec<Column>,
    pub mantle: [i128; N_EL],
    pub deep: [i128; N_EL],
    pub sea: [i64; N_EL],
    sea_ref: [i64; N_EL],
    /// The planet's air: the net moles of the gases (CO2, the O2 the weathering takes, SO2) the realm has traded with the
    /// air beyond the window, signed (REALM BOOKS, 12-04: until then this one account held the open ocean's trades too, the
    /// water and the salts, and its hydrogen stood at -5.2e15 mol on seed 22 at N=16: that was the open ocean's water,
    /// `ocean`; no path moves hydrogen through the air).
    pub air: [i128; N_EL],
    /// The planet's open ocean beyond the regional sea: the net moles of water and solutes the realm (its sea, `mix_sea` and
    /// `sea_pays`; its pores, the ground water) has traded with it, signed (negative: the open ocean gave). REALM BOOKS.
    pub ocean: [i128; N_EL],
    /// The planet's store: everything that left the map in the drift (the
    /// crust a ridge or an arc carried off, and the piles on it).
    pub gone: [i128; N_EL],
    /// The planet's slab: a signed account of what the realm's floors have taken
    /// down into it (THE FLOOR, whole piles of every element) less what the arcs
    /// have drawn from it (their CO2; negative: more drawn than went down, the
    /// planet's slab gave the rest).
    pub slab: [i128; N_EL],
    /// The planet's account of the sediment the arriving floors carried onto the
    /// map (THE FLOOR): signed, negative (the planet gave it).
    pub brought: [i128; N_EL],
    /// THE OROGEN: the rock the shortened plates' interiors carried into their belts (the stacks' thickening, whole moles, in
    /// the proportions of the beds that took it), signed: negative, the interior gave it. It stands for the OFF-MAP PLATE
    /// INTERIOR: the continental plate beyond the window advances on a belt by the shortening and gives it the rock; the realm
    /// does not carry that plate, and a belt's own neighbours all thicken with it, so none of them could pay. A planet-level
    /// account like `gone` and `slab` (`EpochRow::reservoirs[7]`, in the book every epoch).
    pub interior: [i128; N_EL],
    /// THE DEEP CRUST: the lower crust of the thick columns beyond what the realm carries, which gave the granite that rose from it
    /// (`Realm::anatexis`, `deep_hots`): signed, negative as `interior` is. A planet-level account in the book, apart from `interior` (the
    /// plate that pays the belts' thickening, whose sum the orogeny's rows count).
    pub lower_crust: [i128; N_EL],
    /// ANOXIC v3 (`Realm::iron_sea3`): the Fe and Si the realm's share of the open ocean held dissolved at the last epoch's end (moles; part of
    /// `ocean` and `sea`, not a reservoir of its own): what the reservoir holds beyond it is the epoch's supply.
    pub iron_stock: [i128; 2],
    /// ANOXIC v4: the Mn the realm's share of the open ocean held dissolved at the last epoch's end (as `iron_stock`).
    pub mn_stock: i128,
    arc_feed: Option<ArcFeed>,
    supply: Supply,
    /// The sea floor of every column in every epoch played (`Floor`): the columns
    /// whose floor turned over in it (ridge strip and off-map floors), else none.
    pub floor: Vec<Vec<Option<Floor>>>,
    /// The planet: its spec, its epochs' (age Myr, heat, light), its
    /// tectonics, its carbon with the thermostat on it, and the same planet's
    /// carbon run by itself for comparison.
    pub spec: planet::Spec,
    pub hist: Vec<(f64, f64, f64)>,
    pub tects: Vec<planet::Tectonics>,
    pub carbon: planet::Carbon,
    pub alone: Vec<planet::Row>,
    ridge_t: Vec<Template>,
    arc_t: Vec<Template>,
    plume_t: Vec<Template>,
    /// The mantle's traces and S the templates were built with (`RealmPlanet::traces`; empty with `Settings::traces` off).
    trace_src: Vec<(El, f64)>,
    pub t_p_plume_c: Vec<f64>,
    gravity: f64,
    /// The map's area over the sample's, and the realm's area over the
    /// planet's.
    pub map_scale: f64,
    pub share: f64,
    /// The relief of each column at the START of each epoch, m: the ground's
    /// (THE RELIEF; 0 under the sea). `iso_path` is its decay through the epoch.
    pub relief: Vec<Vec<f32>>,
    /// THE GROUND (v1.6): the map the epoch runs on, per epoch and one more (the end of the history):
    /// per cell of the 240 x 176 map the metres above the sea (`height`), per column the elevation
    /// above the sea (`elev`), the sea level against the datum (`sea_level_m`), and the row that
    /// compares the map with the geology's (`grounds`). The first is the geology's own map sampled at
    /// the columns (the seed), each later one is the isostasy of the columns' own piles.
    pub height: Vec<Vec<i16>>,
    pub elev: Vec<Vec<f64>>,
    pub sea_level_m: Vec<f64>,
    pub grounds: Vec<GroundRow>,
    /// THE OROGEN: per epoch's map (as `height`), the continental crust of every column, m (0 on sea floor), in `Topo::Physics`.
    pub crust_hist: Vec<Vec<f64>>,
    /// THE GROUND: per epoch's map (as `height`; the seed's is all zero), the load the ground put on the surface of every column
    /// (`GroundCol::dh_surf_m`, `dm_surf_kg_m2`): its thickness (m) and weight (kg/m2), nothing for a floor that arrives bare.
    /// What the sea-floor columns' backstripping reads.
    pub loads: Vec<Vec<(f64, f64)>>,
    /// Per epoch, per column: how far up its window's relief the column stands (0 at the lowest ground, the base
    /// level: the sea or the valley floor; 1 at the highest): the share of the window's relief-driven denudation
    /// the column takes (THE GROUND, `iso_path`). 1 where the geology's map is the ground.
    pub base_frac: Vec<Vec<f32>>,
    /// Per epoch, per column: what share of its own load's weight the plate bears under it (`Ground::self_w` of the pass
    /// that made the epoch's ground; 1 for epoch 0 and where the geology's map is the ground).
    pub self_w: Vec<Vec<f64>>,
    /// The water the window holds at the seed, m x km2 (the volume the sea level keeps).
    sea_v0: f64,
    /// ONE HISTORY: the height every continental column's reference has been raised (lowered) by so the continental columns' mean
    /// stands at the globe's continental mean over the footprint (`ground_next`), m.
    pub globe_off_m: f64,
    /// ONE GROUND (`realm_ground.rs`): per column, the mantle flow's field on its plate, m of mantle (the stress over `rho_m g`; all zero with
    /// `Settings::one_ground` off); what each steered ground did, the mantle-flow term of every column among it (`SteerRow::realized_m`).
    pub steer_m: Vec<f64>,
    pub steer_rows: Vec<one_ground::SteerRow>,
    /// REALM RIFT (`Settings::rift_stretch`): per ground the stretching the window took (`realm_rift.rs`), empty when off or the record has none.
    pub rift_rows: Vec<rift::RiftRow>,
    /// REALM IRON (`realm_rift.rs`, `FeTrace`): where the Fe of the beds the precipitation laid goes, path by path (a diagnostic: reads only; None = off).
    pub iron_trace: Option<rift::FeTrace>,
    /// REALM IRON v2 (`Settings::pin_load`, `Settings::foot_epoch_mean`): per ground the footprint the window was held to, the sag its own precipitates keep
    /// it under and the continental mean it stood at (empty when both are off).
    pub pin_rows: Vec<rift::PinRow>,
    /// The river of each column in each epoch played (`drain_map`), and every
    /// load the rivers laid in the sea.
    pub routes: Vec<Vec<Route>>,
    pub deposits: Vec<Deposit>,
    /// The thickness of every column's pile at the start of each epoch's
    /// debris-laying, m (what the sea columns' room is measured from).
    pub pile_start: Vec<Vec<f64>>,
    /// The CO2 of the melting source this epoch, ppm by mass.
    co2_ppm: f64,
    /// THE ARC MAGMA: the Moho (tenths of a km, the path's start) of every arc column in the epoch being played (0: none), and what
    /// the epoch's melts have sent down their paths so far, by column and path (the grams of melt that took it).
    arc_moho: Vec<i32>,
    arc_acc: BTreeMap<(usize, ArcKey), (Arc<Result<ArcDiff, String>>, f64)>,
    book0: Book,
    pub t_next: usize,
    pub rows: Vec<EpochRow>,
    meta: island::Settings,
    /// The home world's orbit and spin (`zones::Orbit::of_home`), and the year
    /// of the realm's latitude in the epoch being played (`None` before the
    /// first epoch, with the zones off, or where the planet is outside the
    /// zones' reach: the land then reads the global mean as one steady
    /// temperature).
    pub orbit: zones::Orbit,
    pub land_zone: Option<zones::Column>,
    /// The epoch's terrigenous debris on the sea columns, poured into one layer, and its thickness on a column, m: the composition of the
    /// pelagic clay (`pelagic_layers`); `None` where the epoch laid none.
    pelagic_ref: Option<(Layer, f64)>,
    /// THE CAVES: the templates run so far, the Ca and the water the soil of each column gave the epoch's rain (moles; what the
    /// water that reaches the limestone below it already carries).
    karst_cache: caves::Cache,
    karst_soil: Vec<(f64, f64)>,
    /// THE CAVES: per column, the Ca the soil box handed the epoch's rain over the caves' own saturation (`c_in / ceq`, before the clamp to 0.95 that the
    /// passages are given: `c_in_frac`), NaN where the column held no limestone to run; the last epoch's.
    pub karst_cin: Vec<f64>,
    /// THE LAVA TUBES: the thickness of land lava laid on each column this epoch, m, and the epoch's denudation of it, m/yr.
    tube_lava_m: Vec<f64>,
    tube_e_m_yr: Vec<f64>,
    /// The composition of the thickest flow laid on each column this epoch (its thickness, m, and oxides): the lava as it erupted.
    tube_lava_ox: Vec<Option<(f64, Oxides)>>,
    /// THE PRESENT'S CLOCK: the beds a plume event on land laid in the epoch's last window, held out of the stack (`late_beds`) until the
    /// land step reaches the window's start; the years of the window the column's lava was laid in (0: at the epoch's start, the old clock) and the
    /// window's own E, m/yr.
    late_beds: Vec<Vec<Bed>>,
    tube_window_yr: Vec<f64>,
    tube_e_late_m_yr: Vec<f64>,
    /// THE RIVERS: per map cell, how far the river bed stands below the ground (m, carried from epoch to epoch), and per column the rock
    /// the epoch's bed slots take over the strip of the relief law (m/yr over the column's block; `iso_path_cut` adds it to E).
    pub river_d: Vec<f32>,
    pub river_extra: Vec<f64>,
    /// THE RIVERS' HISTORY: what the rivers gave each epoch, kept so that every quantity of a past epoch can be recomputed after the play (`river_d` and `river_extra` above
    /// are carried and overwritten, so after the play they are the last epoch's). `river_extra_kept[t]` is `river_extra` of epoch `t` (per column, m/yr over the column's
    /// block): the rock the epoch's bed slots took over the strip of the relief law, which `iso_path_cut` adds to the column's E (`river_extra_at`). The entry of epoch `t` is
    /// made when its river step has run (all zeros with `Settings::river` off), so the vector holds an entry for every epoch played, and until then the epoch reads `river_extra`
    /// as it always did. `river_d_kept[t]` is `river_d` as it stood when the relief of epoch `t` was read (`finish_ground`: the beds' depth of the epoch before's last river step,
    /// all zeros for epoch 0, and for every epoch of a map-mode realm, whose reliefs are all read before the first epoch is played), per map cell, m: the depth that
    /// `river_relief_at` lowers the relief window's floor by. It holds an entry for every epoch whose relief is kept (`relief`).
    pub river_extra_kept: Vec<Vec<f64>>,
    pub river_d_kept: Vec<Vec<f32>>,
    /// THE RIVERS' BED, per map cell: the bed the incision solver left at the end of the last river epoch (`z1` of `river_epoch`: the bed the law cut over the
    /// epoch from the bed it started on), in metres above the sea, as the ground of the epoch's start map stands (the map in `height[t]` of the epoch, not the
    /// ground at its end). It is the river's own bed, in the sea's frame, with the rise of the rock under it through the epoch in it (`river_realm.rs`): it is not `river_d` below
    /// the ground, which is the depth the bed keeps under the ground after the ground's fall at the cell (`(1 - rebound)` of the columns' rock lowering) is taken from it. A land cell of the epoch's network (a cell that drains to the sea or to another cell of the
    /// network; the cells of the sea and of the closed basins are not in it) holds the solver's bed, and a cell the solver did not cut (a headwater under
    /// `river::Set::channel_km2` of catchment) the bed it started the epoch with. Any other cell holds the ground of the epoch's start map. It is NaN everywhere until a river
    /// epoch has run, and with `Settings::river` off. Nothing in the play reads it: it is kept for the reports and the dumps.
    pub river_bed: Vec<f32>,
    /// THE GROUND WATER (`realm_water.rs`): per epoch played, the water of every column at the epoch's end (`ground::ColWater`: the table, the recharge, the
    /// overland runoff); empty with `Settings::ground.on` off. The last pass's head field (the next pass starts from it).
    pub water: Vec<Vec<ground::ColWater>>,
    /// The seconds each epoch's pass took.
    pub water_secs: Vec<f64>,
    water_head: Vec<f64>,
    /// ONE WATER (`Settings::one_water`): per epoch played, the stream runoff the epoch's start ground gave (`ground_water::StartWater`); empty with the flag off.
    pub start_water: Vec<ground_water::StartWater>,
    /// REALM BOOKS (a diagnostic; reads only, moves nothing): with `keep_books` set, every epoch's change of every reservoir
    /// (`BOOK_RES`) of every element by the step's path that made it (`PathBook`), and each reservoir's moles at the epoch's end.
    pub keep_books: bool,
    pub books: Vec<PathBook>,
    pub books_end: Vec<ResBook>,
    /// REALM BOOKS: every fault the books found after a path (`book_faults`): a store below zero, a path that does not close, a planet
    /// account against its sense. Empty is the claim.
    pub books_faults: Vec<String>,
}

/// REALM BOOKS: the reservoirs a realm's moles stand in (`Realm::res_snap`). `air` and `ocean` are the planet's air and open ocean
/// beyond the window (signed: the net the realm has traded with them); `gone`, `slab`, `brought`, `interior` and `lower_crust` are
/// the planet's signed accounts; the rest are stores the realm holds, never below zero.
pub const BOOK_RES: [&str; 17] = ["mantle", "deep", "sea", "air", "ocean", "gone", "slab", "brought", "interior", "lower_crust", "beds", "pan", "ore", "alt", "ground", "minerals", "late"];
/// The reservoirs of `BOOK_RES` that hold matter (a store the realm keeps: never below zero), by index.
pub const BOOK_STORES: [usize; 10] = [0, 1, 2, 10, 11, 12, 13, 14, 15, 16];
pub const N_RES: usize = 17;
pub type ResBook = [[i128; N_EL]; N_RES];

/// REALM BOOKS: what is wrong after path `path` of epoch `t` took the reservoirs from `prev` to `now`: a store below zero (`BOOK_STORES`),
/// an element the path made or lost (the change summed over every reservoir is not zero), and a planet account against its sense: `gone`
/// and `slab` only take (never below zero), `brought`, `interior` and `lower_crust` only give (never above), and no hydrogen in the air.
pub fn book_faults(t: usize, path: &str, prev: &ResBook, now: &ResBook) -> Vec<String> {
    let mut f = Vec::new();
    for i in 0..N_EL {
        for &r in &BOOK_STORES {
            if now[r][i] < 0 {
                f.push(format!("epoch {t} {path}: {} {:?} {} < 0", BOOK_RES[r], ELS[i], now[r][i]));
            }
        }
        let d: i128 = (0..N_RES).map(|r| now[r][i] - prev[r][i]).sum();
        if d != 0 {
            f.push(format!("epoch {t} {path}: {:?} not closed by {d}", ELS[i]));
        }
        for (r, sense) in [(5usize, 1i128), (6, 1), (7, -1), (8, -1), (9, -1)] {
            if now[r][i] * sense < 0 {
                f.push(format!("epoch {t} {path}: {} {:?} {} against its sense", BOOK_RES[r], ELS[i], now[r][i]));
            }
        }
    }
    if now[3][El::H as usize] != 0 {
        f.push(format!("epoch {t} {path}: the air holds {} mol of H", now[3][El::H as usize]));
    }
    f
}

/// REALM BOOKS: one path of one epoch's step, the moles it moved into (+) or out of (-) every reservoir, by element.
#[derive(Clone, Debug)]
pub struct PathBook {
    pub t: usize,
    pub path: &'static str,
    pub d: ResBook,
}

/// `el` with `n` more moles of element `k`.
fn add_el(el: &[i64; N_EL], k: usize, n: i64) -> [i64; N_EL] {
    let mut v = *el;
    v[k] += n;
    v
}

fn glass_g(g: &Glass) -> f64 {
    quench::glass_mass_g(g)
}

/// The realm's path being run (`mark!`), for the books' faults to name: `add_to` is a free function and a reservoir driven under zero
/// is only findable by the path that did it (seed 22's default record, GLOBE LAND v19, drove the air's O under zero with no path named).
thread_local! {
    static ON_PATH: Cell<&'static str> = const { Cell::new("before the first path") };
}

/// The path the realm is on (what `mark!` last named).
pub fn on_path() -> &'static str {
    ON_PATH.with(|p| p.get())
}

fn add_to(a: &mut [i64; N_EL], i: usize, n: i128) -> R<()> {
    let v = a[i] as i128 + n;
    if v < 0 {
        let path = on_path();
        return Err(format!("{:?} would go below zero on the path \"{}\" ({} + {})", ELS[i], path, a[i], n));
    }
    a[i] = i64::try_from(v).map_err(|_| format!("{:?} overflows an i64", ELS[i]))?;
    Ok(())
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

/// Whether a layer holds nothing (no phase, glass, pore water or solute).
fn layer_empty(l: &Layer) -> bool {
    l.phases.is_empty() && l.glass.is_none() && l.pore_water == 0 && l.solutes.iter().all(|&x| x == 0)
}

/// ANOXIC v4: a displaced part of a bed, kept with its kind (`Realm::iron_lay4`).
fn is_th_add(out: &mut Vec<(Layer, Kind)>, part: Layer, kind: Kind) {
    out.push((part, kind));
}

/// A layer `f` times over (every phase, the glass, the pore water and the solutes, rounded down
/// to whole moles), of the same kind of rock, `extra_ka` older: the sediment a floor of an older age
/// carried, in the proportions of what the epoch laid on it (`Realm::bring_sediment`).
/// THE ALTERED CRUST: the elements of `n_w` mol of bound water and `n_c` mol of calcite veins (CaCO3).
fn altered_el(n_w: i128, n_c: i128) -> [i128; N_EL] {
    let mut v = [0i128; N_EL];
    v[el(El::H)] = 2 * n_w;
    v[el(El::O)] = n_w + 3 * n_c;
    v[el(El::C)] = n_c;
    v[el(El::Ca)] = n_c;
    v
}

fn scaled(l: &Layer, f: f64, extra_ka: u32) -> R<Layer> {
    let part = |n: i64| -> i64 { floor(n as f64 * f) as i64 };
    let mut out = Layer::new(l.origin, l.age_ka.saturating_add(extra_ka)).with_texture(l.porosity_pm, l.grain_log2_um);
    for &(p, n) in &l.phases {
        let k = part(n);
        if k > 0 {
            out.add(p, k).map_err(err("a scaled phase"))?;
        }
    }
    if let Some(g) = l.glass {
        let mut o = Glass::default();
        for i in 0..N_EL {
            o.el[i] = part(g.el[i]);
        }
        o.fe3 = part(g.fe3).min(o.el[el(El::Fe)]);
        if !o.is_empty() {
            out.glass = Some(o);
        }
    }
    out.pore_water = part(l.pore_water);
    for i in 0..N_EL {
        out.solutes[i] = part(l.solutes[i]);
    }
    out.check().map_err(err("a scaled layer"))?;
    Ok(out)
}

/// A deterministic uniform number in [0, 1) from the world's seed, a column and an epoch (splitmix64
/// over the three).
fn unit_hash(seed: u32, c: usize, t: usize) -> f64 {
    let mut z = (u64::from(seed) << 32 | t as u64).wrapping_mul(0x9e37_79b9_7f4a_7c15) ^ (c as u64).wrapping_mul(0xd1b5_4a32_d192_ed03);
    z = z.wrapping_add(0x9e37_79b9_7f4a_7c15);
    z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
    z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
    z ^= z >> 31;
    (z >> 11) as f64 / (1u64 << 53) as f64
}

/// Pour `b` into `a`: phases, glass, pore water and solutes add (the texture
/// of `a` stays, the younger age wins).
fn absorb(a: &mut Layer, b: &Layer) -> R<()> {
    for &(p, n) in &b.phases {
        a.add(p, n).map_err(err("absorb phase"))?;
    }
    if let Some(g) = &b.glass {
        a.add_glass(g).map_err(err("absorb glass"))?;
    }
    a.pore_water += b.pore_water;
    for i in 0..N_EL {
        a.solutes[i] += b.solutes[i];
    }
    a.age_ka = a.age_ka.min(b.age_ka);
    a.check().map_err(err("absorbed layer"))
}

fn bed_water_wt(l: &Layer) -> f64 {
    let g = l.mass_g();
    match l.elements() {
        Ok(e) if g > 0.0 => 100.0 * (e[el(El::H)] as f64 / 2.0) * M_H2O / g,
        _ => 0.0,
    }
}

/// Basalt's conductivity when a layer has none of its own: the island
/// chain's (Robertson 1988, `K_BASALT_W_M_K`): 3.60 CU.
const K_BASALT_W_M_K: f64 = 3.60 * heat::CU_W_M_K;

fn ox_name(ox: &Oxides) -> &'static str {
    name::tas(ox).name()
}

/// The share of the water a slab carries into the trench that it gives the wedge at 80 to 100 km: Abers, van Keken
/// & Wilson 2020 Table 1, Nicaragua, the loss over the input, 10.1 of 27.5 Tg/Myr/m (`arc::NICARAGUA_LOSS_80_100`;
/// `arc.rs` quotes the 27.5 input).
const ARC_WATER_SHARE: f64 = arc::NICARAGUA_LOSS_80_100 / 27.5;

/// THE ALTERED CRUST (11-26): the sea water that ocean crust takes up by layer, from the sourced contents. Sources, all in
/// source notes: tectonic-fluxes.md section 6 (raw: source notes: raw-hydr/):
///  * LAYERS: Jarrard's crust model as Hacker 2008 (G3 9, Q03001, para 25) uses it: 0.3 km of upper volcanics, 0.3 km of lower volcanics,
///    1.4 km of dikes, and gabbro (his 5 km; here the rest of the column's crust, so another planet's thicker or thinner crust has the
///    thickness its melt gave it; under 2 km all three layers are scaled alike).
///  * BOUND H2O (wt%): Hole 1256D (Shilobreeva, Martinez, Busigny, Agrinier & Laverne 2011, GCA 75: 2237, Table 3, PANGAEA 783036, CC-BY;
///    crust 15 Ma old), the MEDIAN of the samples of each lithology (Table 1 of the same, PANGAEA 783030, names them): lavas 0.58 (9 samples,
///    0.32-0.83), sheeted and granoblastic dikes 1.65 (9 samples, 0.70-3.00). Gabbro: 0.5, "Carlson [2003] estimated that average oceanic
///    lower crust contains 0.5 wt % H2O" (Hacker 2008 p. 15; the three top gabbros of 1256D are 0.83-0.91, a transition zone's 0.9, so the
///    average of the 5 km is the lower figure). All the measured water is total bound water (magmatic and secondary); the realm's crust
///    already holds what its melt kept, and takes up only the rest (`Realm::alter_crust`).
///  * CO2 (ppm): the same samples' total CO2 by step heating (Table 3 again): the median of the lavas 1594 (the lower volcanics), dikes
///    1158 (9 samples, the 34 254 of a vein sample is an outlier, the median is not moved by it), the three gabbros 676.
///  * CO2 OF THE UPPER VOLCANICS vs AGE (wt%, the upper 300 m): Gillis & Coogan 2011 (EPSL 302: 385, Table 1, PANGAEA 786462, CC-BY), the
///    total CO2 (veins and whole rock, no sediment) of the upper crust at 14 hole rows, 6.8-167 Ma: 0.2 and 0.5 (6.8 Ma), 0.8 (13.6), 1.9
///    (17), 0.4 (28), 2.0 (31), 0.5 (48), 2.1 (81), 2.4 (98), 3.9-4.2 (120), 1.9 (140), 2.6 (167). They scatter (Atlantic holes hold more
///    than Pacific at an age) and the table is an age series of holes, not a law, so the curve here is the MEAN of the holes in four age
///    bins, 0-10, 10-30, 30-100 and over 100 Ma, at the mean age of each bin, joined linearly from zero at age 0 and held after the last.
///    judgment: the bin edges, and the curve's zero at age 0 (the table has no hole under 6.8 Ma).
///  * WHEN: Alt 2003 (C. R. Geoscience 335: 853, p. 860): "Dating of vein minerals indicates that most alteration is complete within about
///    10-15 Ma", and p. 854: axial systems alter "predominantly" the dikes and plutonic section, flank systems the volcanic section.
///    So the dikes' and gabbros' water is taken up at the axis (full at every age), the lavas' water by a linear ramp over `FLANK_MYR`
///    = 15 Myr (judgment: the ramp's shape and its end at the top of the 10-15), and the CO2 of the lower volcanics, dikes and gabbros
///    by the same ramp (judgment: no age series of theirs is open; 1256D's own 15 Ma are the end of it). The upper volcanics' CO2 follows
///    Gillis & Coogan's curve.
pub mod altered {
    pub const UPPER_VOLCANICS_KM: f64 = 0.3;
    pub const LOWER_VOLCANICS_KM: f64 = 0.3;
    pub const DIKES_KM: f64 = 1.4;
    /// The thickness above the gabbro, km.
    pub const ABOVE_GABBRO_KM: f64 = UPPER_VOLCANICS_KM + LOWER_VOLCANICS_KM + DIKES_KM;
    /// Bound H2O, wt%: volcanics, dikes, gabbro.
    pub const H2O_WT: [f64; 3] = [0.58, 1.65, 0.5];
    /// CO2, ppm: lower volcanics, dikes, gabbro.
    pub const CO2_PPM: [f64; 3] = [1594.0, 1158.0, 676.0];
    pub const FLANK_MYR: f64 = 15.0;
    /// The upper volcanics' CO2, wt%, against age (Myr): means of the holes of Gillis & Coogan's Table 1 in the bins 0-10 (6.8 Ma:
    /// 0.2, 0.5), 10-30 (13.6, 17, 28: 0.8, 1.9, 0.4), 30-100 (31, 48, 81, 98: 2.0, 0.5, 2.1, 2.4) and over 100 (120: 4.03 for the three
    /// holes of Sites 417-418, 140: 1.9, 167: 2.6), and zero at the ridge.
    pub const UPPER_CO2_WT: [(f64, f64); 5] = [(0.0, 0.0), (6.8, 0.35), (19.53, 1.0333), (64.5, 1.75), (142.33, 2.8444)];

    /// The upper volcanics' CO2 content at `age_myr`, wt%.
    pub fn upper_co2_wt(age_myr: f64) -> f64 {
        let a = age_myr.max(0.0);
        for w in UPPER_CO2_WT.windows(2) {
            if a <= w[1].0 {
                return w[0].1 + (w[1].1 - w[0].1) * (a - w[0].0) / (w[1].0 - w[0].0);
            }
        }
        UPPER_CO2_WT[UPPER_CO2_WT.len() - 1].1
    }

    /// What a crust of `crust_m` metres and `rho` kg/m3 holds at `age_myr`, kg per m2 of floor, by layer (volcanics, dikes, gabbro).
    #[derive(Clone, Copy, Debug, Default, PartialEq)]
    pub struct Uptake {
        pub h2o_kg_m2: [f64; 3],
        pub co2_kg_m2: [f64; 3],
    }

    impl Uptake {
        pub fn h2o(&self) -> f64 {
            self.h2o_kg_m2.iter().sum()
        }
        pub fn co2(&self) -> f64 {
            self.co2_kg_m2.iter().sum()
        }
    }

    /// The thickness of the layers (m): upper volcanics, lower volcanics, dikes, gabbro.
    pub fn layers_m(crust_m: f64) -> [f64; 4] {
        let s = (crust_m / (1000.0 * ABOVE_GABBRO_KM)).min(1.0);
        [1000.0 * UPPER_VOLCANICS_KM * s, 1000.0 * LOWER_VOLCANICS_KM * s, 1000.0 * DIKES_KM * s, (crust_m - 1000.0 * ABOVE_GABBRO_KM).max(0.0)]
    }

    pub fn uptake(age_myr: f64, crust_m: f64, rho: f64) -> Uptake {
        let m = layers_m(crust_m);
        let flank = (age_myr / FLANK_MYR).clamp(0.0, 1.0);
        let kg = |th: f64, frac: f64| th * rho * frac;
        Uptake {
            h2o_kg_m2: [kg(m[0] + m[1], H2O_WT[0] / 100.0 * flank), kg(m[2], H2O_WT[1] / 100.0), kg(m[3], H2O_WT[2] / 100.0)],
            co2_kg_m2: [
                kg(m[0], upper_co2_wt(age_myr) / 100.0) + kg(m[1], CO2_PPM[0] * 1.0e-6 * flank),
                kg(m[2], CO2_PPM[1] * 1.0e-6 * flank),
                kg(m[3], CO2_PPM[2] * 1.0e-6 * flank),
            ],
        }
    }
}

/// What the arcs of an epoch run on (THE ARC'S SLAB): the melt template at the water the realm's slab gave the wedge,
/// the descent rate, and the CO2 the slab gives up per km of trench (map moles), each limited to what the slab account holds.
#[derive(Clone, Debug)]
struct ArcFeed {
    /// The arcs' melt at this water; none where the slab gave the wedge none (no arc).
    tpl: Option<Template>,
    v_km_myr: f64,
    slab_km_mol: f64,
    /// The slab's water into the trench and into the wedge, Tg/Myr/m; the wedge's bulk water, wt%.
    slab_in_flux: f64,
    wedge_flux: f64,
    x_bulk_wt: f64,
}

/// What the realm's slab took down in an epoch, per km of the map's trench (map moles): the next epoch's arcs run on it.
#[derive(Clone, Copy, Debug, Default)]
struct Supply {
    c_per_km: f64,
    h2o_per_km: f64,
}

/// The most a bed is scaled by in one piece when the floor that arrives is made of it (`subduct_flux`),
/// so no element count of a piece leaves an i64.
const FLUX_CHUNK: f64 = 8.0;

/// The most of a template (grams of mantle over `REF_G`) one lay takes, so
/// no element count of its parts leaves an i64.
const F_CHUNK: f64 = 8.0;

/// The source a parcel of melting mantle is, as the melting models take it (`primary::trace_source`'s, `arc::arc_parcel_traced`'s
/// `source_ppm`): the twelve traces and the S of the moles `g` (a ridge's residue, the WEDGE the arc melts), ppm by weight of the
/// mass the oxides count (the ten oxides' elements and the oxygen and water they hold, the mass `element_moles` is given).
/// Nothing if the parcel carries none (`Settings::traces` off).
fn source_ppm_of(g: &Glass) -> Vec<(El, f64)> {
    let mut ten = *g;
    for e in ELS[N_MAJOR..].iter() {
        ten.el[*e as usize] = 0;
    }
    ten.el[el(El::S)] = 0;
    let mass = quench::glass_mass_g(&ten);
    let mut v = primary::trace_ppm_of(&g.el, mass);
    let s = primary::s_ppm_of(&g.el, mass);
    if v.iter().all(|x| x.1 <= 0.0) && s <= 0.0 {
        return Vec::new();
    }
    if s > 0.0 {
        v.push((El::S, s));
    }
    v
}

/// A plume's mantle parcel of `mass_g` grams melted along `path` (`primary::melt_parcel`) with the source's traces and sulphur
/// carried into the melt, in whole moles: `primary::melt_parcel_traced`'s traces (the residue's mineral D's), and, with an
/// `(El::S, ppm)` entry in `ppm`, the mantle's sulphide dissolved along the path (`primary::pooled_melt_sulphide`, Smythe's
/// SCSS at the path's own temperatures `temps`, Kiseeva's sulphide D's for Cu, Ag, Au, Pb and Co until it is exhausted): the S in
/// the melt is `SulphideRun::s_melt_ppm` of it, never more than the source holds. (`melt_parcel_traced` itself has no
/// temperature, so it leaves an S entry out.) Source, melt and residue add up exactly, element by element.
fn plume_parcel(ox: &Oxides, ppm: &[(El, f64)], mass_g: f64, path: &[(f64, f64)], temps: &[f64]) -> (Glass, Glass, Glass) {
    let (mut src, mut melt, mut res) = primary::melt_parcel(ox, mass_g, path);
    if ppm.is_empty() {
        return (src, melt, res);
    }
    let table = primary::TraceTable::new(primary::Sets::DEFAULT);
    let c0 = primary::trace_source(ox, ppm);
    let (f, melt_tr, s_run) = match primary::source_s_ppm(ppm) {
        Some(s) => {
            let (pm, pt, run) = primary::pooled_melt_sulphide(&table, ox, &c0, s, path, temps, primary::Sets::DEFAULT);
            (pm.f, pt.melt, Some((s, run)))
        }
        None => {
            let pt = primary::pooled_melt_traces_with(&table, &c0, path);
            (pt.f, pt.melt, None)
        }
    };
    let (s_tr, m_tr) = (primary::trace_moles(&c0, mass_g), primary::trace_moles(&melt_tr, mass_g * f));
    for e in trace::TRACE_ELS.iter().filter(|e| e.is_trace()) {
        let k = *e as usize;
        let m = m_tr[k].min(s_tr[k]);
        src.el[k] = s_tr[k];
        melt.el[k] = m;
        res.el[k] = s_tr[k] - m;
    }
    if let Some((s, run)) = s_run {
        let k = el(El::S);
        let n = primary::s_moles(s, mass_g);
        let m = primary::s_moles(run.s_melt_ppm, mass_g * f).clamp(0, n);
        src.el[k] = n;
        melt.el[k] = m;
        res.el[k] = n - m;
    }
    (src, melt, res)
}

/// One epoch's three templates, at the planet's T_P of the epoch: the ridge's
/// MORB (no CO2: the source's carbon is the planet's, added when it is laid),
/// the arc's melt of the mantle the ridge left (the same), and the plume's
/// (the island chain's, its CO2 and water in). `trace_src`: the planet's mantle
/// traces and S (`Settings::traces`; empty: none), carried through all three.
fn build_templates(ox: &Oxides, trace_src: &[(El, f64)], t_p: f64, gravity_milli: f64, set: &Settings, isl: &island::Settings) -> R<(Template, Template, Template)> {
    // --- the ridge template: MORB crust of the ambient mantle ---
    let rs = ridge::Settings::default().on_gravity(gravity_milli);
    let rp = ridge::parcel_traced(t_p, ridge::H2O_MOR_PPM, ox, trace_src, REF_G, &rs);
    if !rp.ridge.melts || !rp.closes() {
        return Err(format!("the ridge at {t_p:.0} C melts nothing or does not close"));
    }
    let ridge_pit = Pit { src: rp.source, water: Glass::default(), res: rp.residue, cum: rp.cumulate, melt: rp.morb };
    if !ridge_pit.closes() {
        return Err("the ridge template does not close".to_string());
    }
    let ridge_t = Template { crust_per_src: rp.ridge.mean_f, lava: ox_name(&rp.ridge.morb), lava_ox: rp.ridge.morb, pit: ridge_pit, km: rp.ridge.crust_km };

    // --- the arc template: the wedge is what the ridge left of the mantle ---
    // (at Abers' Nicaragua water flux, `Settings::slab_water_flux`: the template of the basement and of the
    // mantle store's plan; the arcs' own melts run on the realm's slab, `Realm::arc_feed`)
    let wedge_src = quench::glass_oxides(&ridge_t.pit.res).anhydrous();
    let wedge_ppm = if trace_src.is_empty() { Vec::new() } else { source_ppm_of(&ridge_t.pit.res) };
    let arc_t = arc_template(ox, trace_src, &wedge_src, &wedge_ppm, t_p, set.slab_water_flux, arc::Wedge::default().v_km_myr)?.ok_or_else(|| format!("the wedge at {t_p:.0} C melts nothing"))?;

    // --- the plume template: the island chain's lava ---
    let t_p_plume = t_p + set.plume_excess_c;
    let rise = melt::rise(t_p_plume, set.plume_h2o_ppm * 1e-6, isl.m_cpx, isl.p_deep_gpa, isl.p_top_gpa, isl.dp_gpa);
    let path: Vec<(f64, f64)> = rise.path.iter().map(|s| (s.p, s.f)).collect();
    let temps: Vec<f64> = rise.path.iter().map(|s| s.t).collect();
    let pooled = primary::pooled_melt(ox, &path);
    if !(pooled.f > 0.0) {
        return Err(format!("the plume at {t_p_plume:.0} C melts nothing"));
    }
    let frac = primary::olivine_fractionate(&pooled.melt, isl.fe2_fraction, primary::KD_OL, isl.lava_mgo_wt, 1e-4);
    let lava_ox = primary::to_oxides(&frac.melt);
    let (src, melt10, res) = plume_parcel(ox, trace_src, REF_G, &path, &temps);
    let n_co2 = co2_into(REF_G, set.plume_co2_ppm);
    let n_h2o = h2o_into(REF_G, set.plume_h2o_ppm);
    let mut vol = [0i64; N_EL];
    vol[el(El::C)] = n_co2;
    vol[el(El::H)] = 2 * n_h2o;
    vol[el(El::O)] = 2 * n_co2 + n_h2o;
    let (mut psrc, mut pmelt) = (src, melt10);
    for k in 0..N_EL {
        psrc.el[k] += vol[k];
        pmelt.el[k] += vol[k];
    }
    // Olivine out, to the oxide mass balance of the f64 fractionation.
    let m_prim = REF_G * pooled.f;
    let start: f64 = pooled.melt.iter().sum();
    let ol_mass = |o: Ox| -> f64 {
        let i = primary::OXP.iter().position(|x| *x == o).expect("a primary oxide");
        m_prim * (pooled.melt[i] - (1.0 - frac.olivine) * frac.melt[i]) / start
    };
    let n_mg = ol_mass(Ox::MgO) / Ox::MgO.molar_mass();
    let n_fe = ol_mass(Ox::FeO) / Ox::FeO.molar_mass();
    let n_fo = (round(n_mg / 2.0).max(0.0) as i64).min(pmelt.el[el(El::Mg)] / 2);
    let n_fa = (round(n_fe / 2.0).max(0.0) as i64).min(pmelt.el[el(El::Fe)] / 2);
    let n_ol = n_fo + n_fa;
    let mut cum = Glass::default();
    cum.el[el(El::Mg)] = 2 * n_fo;
    cum.el[el(El::Fe)] = 2 * n_fa;
    cum.el[el(El::Si)] = n_ol;
    cum.el[el(El::O)] = 4 * n_ol;
    // the traces follow the olivine by Rayleigh with its D (`ridge::parcel_traced`'s rule; an element with no D in olivine stays in the melt)
    if !trace_src.is_empty() {
        let d_ol = primary::olivine_trace_d();
        for (j, e) in trace::TRACE_ELS.iter().enumerate() {
            if !e.is_trace() {
                continue;
            }
            let k = *e as usize;
            if let Some(d) = d_ol[j] {
                let kept = (round(pmelt.el[k] as f64 * libm::pow(1.0 - frac.olivine, d)) as i64).clamp(0, pmelt.el[k]);
                cum.el[k] = pmelt.el[k] - kept;
            }
        }
    }
    for k in 0..N_EL {
        pmelt.el[k] -= cum.el[k];
    }
    pmelt.check().map_err(err("the plume's fractionated melt"))?;
    let plume_pit = Pit { src: psrc, water: Glass::default(), res, cum, melt: pmelt };
    if !plume_pit.closes() {
        return Err("the plume template does not close".to_string());
    }
    // rock per mantle: the primary melt, as the pile counts it (the olivine
    // is in the pile as the cumulate).
    let plume_t = Template { crust_per_src: pooled.f, lava: ox_name(&lava_ox), lava_ox, pit: plume_pit, km: 0.0 };
    Ok((ridge_t, arc_t, plume_t))
}

/// The arc's template at a slab water flux into the wedge (Tg per Myr per m of trench, `arc::arc`) and a descent
/// rate (km/Myr): the wedge melts on Katz's wet isentrope; the slab's water is on the book (`Pit::water`) and
/// is paid by the planet's slab store (`Realm::slab`) when the melt is made (THE FLOOR). None if the wedge does
/// not melt (no water: no arc). `wedge_ppm`: the wedge's traces and S (the ridge's residue's, `source_ppm_of`; the whole mantle's,
/// `ox_ppm`, where the depleted wedge does not melt); empty: none.
fn arc_template(ox: &Oxides, ox_ppm: &[(El, f64)], wedge_src: &Oxides, wedge_ppm: &[(El, f64)], t_p: f64, water_flux: f64, v_km_myr: f64) -> R<Option<Template>> {
    let wedge = arc::Wedge { v_km_myr, ..arc::Wedge::default() };
    let mut ap = arc::arc_parcel_traced(t_p, water_flux, wedge_src, wedge_ppm, &wedge, REF_G);
    if !ap.arc.melts() {
        // the depleted mantle does not melt under this slab: the whole mantle does
        ap = arc::arc_parcel_traced(t_p, water_flux, ox, ox_ppm, &wedge, REF_G);
    }
    if !ap.arc.melts() {
        return Ok(None);
    }
    // THE FLOOR (v1.5): the slab's water is the subducted ocean's, so it is paid by the planet's slab
    // store (`Realm::slab`: what the realm's own floors took down, `Realm::send_pile`, the planet's
    // slab giving the rest, a signed account), not by the mantle (v1.4's judgment) and not by the
    // sampled sea (a thin sheet over a few columns).
    let arc_pit = Pit { src: ap.source, water: ap.water, res: ap.residue, cum: Glass::default(), melt: ap.melt };
    if !arc_pit.closes() {
        return Err("the arc template does not close".to_string());
    }
    let arc_lava = quench::glass_oxides(&arc_pit.melt);
    Ok(Some(Template { crust_per_src: ap.arc.f, lava: ox_name(&arc_lava), lava_ox: arc_lava, pit: arc_pit, km: 0.0 }))
}

/// The templates of every epoch, built on all the machine's threads (each is
/// a pure function of the epoch's T_P).
fn build_all_templates(ox: &Oxides, trace_src: &[(El, f64)], t_ps: &[f64], gravity_milli: f64, set: &Settings, isl: &island::Settings) -> R<Vec<(Template, Template, Template)>> {
    let n = t_ps.len();
    let out: Vec<Mutex<Option<R<(Template, Template, Template)>>>> = (0..n).map(|_| Mutex::new(None)).collect();
    let next = AtomicUsize::new(0);
    let run = || loop {
        let i = next.fetch_add(1, Ordering::Relaxed);
        if i >= n {
            break;
        }
        let r = build_templates(ox, trace_src, t_ps[i], gravity_milli, set, isl);
        *out[i].lock().unwrap_or_else(|e| e.into_inner()) = Some(r);
    };
    #[cfg(not(target_arch = "wasm32"))]
    {
        let all = std::thread::available_parallelism().map_or(1, |k| k.get());
        let k = (if set.threads == 0 { all } else { set.threads }).min(n).max(1);
        std::thread::scope(|s| {
            for _ in 0..k {
                s.spawn(run);
            }
        });
    }
    #[cfg(target_arch = "wasm32")]
    run();
    out.into_iter().map(|m| m.into_inner().unwrap_or_else(|e| e.into_inner()).expect("a template was built")).collect()
}

// ---------------------------------------------------------------------------
// THE MAGMAS: the arc melt's liquid line of descent and the crust's anatexis, cached
// ---------------------------------------------------------------------------
//
// An arc's melt goes down `crust::differentiate_melt` and a buried sediment is melted by `anatexis::melt_layer`. Both are
// minutes of `thermo::equilibrate` for one melt, and the realm has thousands of events, so each is run ONCE per key: a
// canonical melt made from the key (the composition and the path's conditions, exact), never from the event, so a cache
// entry is a pure function of its key and the answer is the same on any thread and in any order (the way `denude`'s zone cache is
// keyed). What an entry keeps is not moles but the SHARES of each element of the canonical melt that went to each part
// (the foundered cumulates, the kept cumulates, the fluid-borne traces, the gas); an event takes those shares of its own melt,
// in whole moles, one fixed-point fraction per element (as `Pit::portion` does), and the frozen liquid is the integer remainder,
// so the event's parts add up to its melt exactly, element by element.

/// A table of results by key, one slot per key: the slot is filled once, by whichever thread asks first, from the key alone.
struct Memo<K, V> {
    map: Mutex<BTreeMap<K, Arc<OnceLock<Arc<V>>>>>,
    /// Entries made, and the seconds (summed over threads) they took.
    made: AtomicUsize,
    nanos: std::sync::atomic::AtomicU64,
}

impl<K: Ord + Clone + Send + Sync, V: Send + Sync> Memo<K, V> {
    const fn new() -> Memo<K, V> {
        Memo { map: Mutex::new(BTreeMap::new()), made: AtomicUsize::new(0), nanos: std::sync::atomic::AtomicU64::new(0) }
    }

    fn slot(&self, k: &K) -> Arc<OnceLock<Arc<V>>> {
        self.map.lock().unwrap_or_else(|e| e.into_inner()).entry(k.clone()).or_insert_with(|| Arc::new(OnceLock::new())).clone()
    }

    /// The entry of `k`, made by `make(k)` if no one has.
    fn get(&self, k: &K, make: impl FnOnce(&K) -> V) -> Arc<V> {
        let slot = self.slot(k);
        slot.get_or_init(|| {
            #[cfg(not(target_arch = "wasm32"))]
            let t0 = std::time::Instant::now();
            let v = make(k);
            #[cfg(not(target_arch = "wasm32"))]
            self.nanos.fetch_add(t0.elapsed().as_nanos() as u64, Ordering::Relaxed);
            self.made.fetch_add(1, Ordering::Relaxed);
            Arc::new(v)
        })
        .clone()
    }

    fn has(&self, k: &K) -> bool {
        self.slot(k).get().is_some()
    }

    /// (entries made, seconds spent making them, summed over threads).
    fn stats(&self) -> (usize, f64) {
        (self.made.load(Ordering::Relaxed), self.nanos.load(Ordering::Relaxed) as f64 * 1.0e-9)
    }

    /// Make every key of `keys` not yet made, on `threads` threads (0: the machine's), in no order that matters.
    fn prefetch(&self, keys: &[K], threads: usize, make: &(impl Fn(&K) -> V + Sync)) {
        let mut todo: Vec<&K> = Vec::new();
        for k in keys {
            if !self.has(k) && !todo.iter().any(|t| *t == k) {
                todo.push(k);
            }
        }
        if todo.is_empty() {
            return;
        }
        let next = AtomicUsize::new(0);
        let run = || loop {
            let i = next.fetch_add(1, Ordering::Relaxed);
            if i >= todo.len() {
                break;
            }
            self.get(todo[i], |k| make(k));
        };
        #[cfg(not(target_arch = "wasm32"))]
        {
            let all = std::thread::available_parallelism().map_or(1, |k| k.get());
            let k = (if threads == 0 { all } else { threads }).min(todo.len()).max(1);
            std::thread::scope(|s| {
                for _ in 0..k {
                    s.spawn(run);
                }
            });
        }
        #[cfg(target_arch = "wasm32")]
        {
            let _ = threads;
            run();
        }
    }
}

/// Profile counters, read by the cost probe (`n16_closed_basin_cost_with_and_without_the_magmas`): seconds in `run_land`, jobs, window slabs, ns in `land_finish`, ns in `metamorphose_without`, calls of it.
pub static PROF: [std::sync::atomic::AtomicU64; 6] = [const { std::sync::atomic::AtomicU64::new(0) }; 6];

/// The counters since the last call, zeroed.
pub fn prof_take() -> [f64; 6] {
    let mut v = [0.0; 6];
    for i in 0..6 {
        let x = PROF[i].swap(0, Ordering::Relaxed) as f64;
        v[i] = if i == 1 || i == 2 || i == 5 { x } else { x * 1.0e-9 };
    }
    v
}

/// The grams a canonical melt is made at.
const MAGMA_BASIS_G: f64 = 1.0e12;

/// The oxides a composition is keyed by, with the element each one's cations are (`Ox` order; Fe3+ is not keyed: all iron is FeO).
const KEY_OXIDES: [(Ox, El); 16] = [
    (Ox::SiO2, El::Si),
    (Ox::TiO2, El::Ti),
    (Ox::Al2O3, El::Al),
    (Ox::FeO, El::Fe),
    (Ox::MnO, El::Mn),
    (Ox::MgO, El::Mg),
    (Ox::CaO, El::Ca),
    (Ox::Na2O, El::Na),
    (Ox::K2O, El::K),
    (Ox::P2O5, El::P),
    (Ox::Cr2O3, El::Cr),
    (Ox::NiO, El::Ni),
    (Ox::H2O, El::H),
    (Ox::CO2, El::C),
    (Ox::S, El::S),
    (Ox::Cl, El::Cl),
];

/// A weight percent as a key keeps it: whole millionths of a wt% (`WT_UNIT`). judgment: a key is the composition itself, not a bin of it
/// (11-26: the old keys rounded the melt to 0.1-0.5 wt% and the rock to 0.5-1 wt%, which moved a melt across its solidus: a slab 16 K under its
/// solidus, keyed 16 K hotter, melted, and at its own conditions it never does). The step is only fine enough to swallow the rounding of an
/// event's whole moles (a part of 1e-12), so the events of one melt share one entry; the composition it keeps is exact to 1e-8 of the rock.
const WT_UNIT: f64 = 1.0e6;
fn k_wt(w: f64) -> i64 {
    round(w * WT_UNIT) as i64
}

/// A concentration in ppm as a key keeps it: whole parts per trillion (1e-6 ppm); `i64::MIN` for none.
const PPM_UNIT: f64 = 1.0e6;
fn k_ppm(p: f64) -> i64 {
    if p > 0.0 { round(p * PPM_UNIT) as i64 } else { i64::MIN }
}

/// A melt or a rock, as a cache key sees it: the oxides' weight percent of the whole mass (`k_wt`) and the twelve traces' ppm (`k_ppm`).
#[derive(Clone, Debug, PartialEq, Eq, PartialOrd, Ord)]
struct MeltQ {
    ox: [i64; 16],
    tr: [i64; 12],
}

impl MeltQ {
    fn of(el: &[i64; N_EL]) -> MeltQ {
        let mass = quench::glass_mass_g(&Glass { el: *el, fe3: 0 }).max(1.0);
        let mut ox = [0i64; 16];
        for (i, &(o, e)) in KEY_OXIDES.iter().enumerate() {
            let mol = el[e as usize] as f64 / o.cations_oxygens().0 as f64;
            ox[i] = k_wt(mol * o.molar_mass() / mass * 100.0);
        }
        let mut tr = [i64::MIN; 12];
        for (j, e) in ELS[N_MAJOR..].iter().enumerate() {
            tr[j] = k_ppm(el[*e as usize] as f64 * atomic_weight(*e).unwrap_or(0.0) / mass * 1.0e6);
        }
        MeltQ { ox, tr }
    }

    /// The wt% of SiO2 (the first oxide) the key holds.
    fn sio2_wt(&self) -> f64 {
        self.ox[0] as f64 / WT_UNIT
    }

    /// The canonical melt of `mass_g` grams: each oxide's moles whole, its cations and its oxygen (from the rounded cations, as
    /// `primary::element_moles` does), the traces' moles from their ppm.
    fn bulk(&self, mass_g: f64) -> [i64; N_EL] {
        let mut out = [0i64; N_EL];
        for (i, &(o, e)) in KEY_OXIDES.iter().enumerate() {
            let wt = self.ox[i] as f64 / WT_UNIT;
            let mol_ox = mass_g * wt / 100.0 / o.molar_mass();
            let (cat, oxy) = o.cations_oxygens();
            let cations = round(mol_ox * cat as f64) as i64;
            out[e as usize] += cations;
            out[El::O as usize] += (cations * oxy as i64 + cat as i64 / 2) / cat as i64;
        }
        for (j, e) in ELS[N_MAJOR..].iter().enumerate() {
            if self.tr[j] != i64::MIN {
                let ppm = self.tr[j] as f64 / PPM_UNIT;
                out[*e as usize] = round(ppm * 1.0e-6 * mass_g / atomic_weight(*e).unwrap_or(f64::INFINITY)) as i64;
            }
        }
        out
    }
}

// --- THE ARC MAGMA ---

/// What an arc melt's path is keyed by: the melt (with its CO2 and S), the mantle it floats the cumulates against (its ten oxides, in
/// `WT_UNIT`s), the Moho (metres, `Settings::arc_moho_step_km`: to the metre) the path starts from, and the planet's gravity (thousandths of Earth's).
#[derive(Clone, Debug, PartialEq, Eq, PartialOrd, Ord)]
struct ArcKey {
    melt: MeltQ,
    src: [i64; 10],
    moho_m: i32,
    g_milli: i32,
}

/// The shares of the elements of a canonical arc melt that each part took, and what the path found (`differentiate_melt`). (The path's own
/// numbers, the stop, the liquidus, the densities, are kept for the tests that print them.)
#[derive(Clone, Debug)]
#[allow(dead_code)]
struct ArcDiff {
    /// The canonical melt's mass with the ferric oxygen it was given, g.
    input_g: f64,
    /// Per element: the share of the melt's moles that founded, that stayed as kept cumulates, that left in the fluid (traces).
    founder: [f64; N_EL],
    kept: [f64; N_EL],
    fluid: [f64; N_EL],
    /// The share of the melt's water (H / 2), of its carbon (CO2) and of its sulphur that left as gas.
    h2o: f64,
    co2: f64,
    s: f64,
    /// The gems the melt saturated (`gems::gem_record`: crystallised or disputed) with the canonical input's mass, and whether
    /// an emerald setting stood (`gems::emerald_setting`).
    gems: Vec<gems::GemEvent>,
    /// How close the melt came to each gem (`gems::GEMS` order): the largest concentration of its key element over the highest sourced
    /// threshold on the path (0: no threshold or none of the element).
    closest: [f64; 6],
    emerald: bool,
    /// What the path did: why it stopped, the liquidus (C), the Moho's pressure (kbar), the mass shares (of the input) that
    /// foundered, stayed as kept cumulates, froze as liquid and left as gas, and the founded cumulates' density against the mantle's.
    stop: crust::StopReason,
    liquidus_c: f64,
    moho_kbar: f64,
    shares: [f64; 4],
    rho_foundered: f64,
    rho_mantle: f64,
    steps: usize,
    /// The cooling step the path was made at, C (`ARC_PATH_DT_C`).
    dt_c: f64,
    /// Every step's layer: its crystals' share of the input's mass, its density re-equilibrated at the Moho less the mantle's there (kg/m3), and whether it founders
    /// (`crust::found_steps`: a layer denser than the mantle). For the caches' audit, which reads a layer that founders on one side of a hair and not on the other.
    layers: Vec<(f64, f64, bool)>,
}

/// The ratio of the melt's concentration to the highest sourced threshold, at its closest approach on the path, for each gem.
fn closest_of(rec: &gems::GemRecord) -> [f64; 6] {
    let mut v = [0.0; 6];
    for (i, g) in gems::GEMS.iter().enumerate() {
        v[i] = rec.closest(*g).map_or(0.0, |x| x.0);
    }
    v
}

static ARC_MEMO: Memo<ArcKey, Result<ArcDiff, String>> = Memo::new();
static AN_MEMO: Memo<AnKey, Result<AnDiff, String>> = Memo::new();
static PEG_MEMO: Memo<PegKey, Result<PegDiff, String>> = Memo::new();

/// What a granite's pegmatite path is keyed by: the granite's own moles of every element scaled to `anatexis::BASIS_G` (exact to a part in 1e9: a repeat of
/// the same granite) and the gravity.
#[derive(Clone, Debug, PartialEq, Eq, PartialOrd, Ord)]
struct PegKey {
    granite: [i64; N_EL],
    g_milli: i32,
}

/// The cooling steps a path is tried at, C, in order (`crust::MeltPath::dt_c`: 30, the experiments' own): `thermo::equilibrate` is a global
/// minimisation that is sometimes infeasible at one temperature of one melt, so a path that fails on one grid of temperatures is tried on the
/// next. judgment: the step is a numerical choice (`MeltPath` says the experiments' 30 C), not physics.
const ARC_PATH_DT_C: [f64; 5] = [30.0, 25.0, 35.0, 20.0, 40.0];

/// The path of one arc key through `crust::differentiate_melt` (a pure function of the key: the canonical melt, its source mantle,
/// its Moho): at the first of `ARC_PATH_DT_C` whose path the engine can take; the error of the last if none.
fn arc_diff_of(k: &ArcKey) -> Result<ArcDiff, String> {
    // (a test fails every path of one gravity's keys, to see what the realm does with a melt whose path the engine cannot take)
    #[cfg(test)]
    if audit::FAIL_G.load(Ordering::Relaxed) == k.g_milli {
        return Err("a path forced to fail (a test)".to_string());
    }
    let mut last = Err(String::new());
    for dt in ARC_PATH_DT_C {
        last = arc_diff_at(k, dt);
        if last.is_ok() {
            break;
        }
    }
    last
}

fn arc_diff_at(k: &ArcKey, dt_c: f64) -> Result<ArcDiff, String> {
    let melt_el = k.melt.bulk(MAGMA_BASIS_G);
    let mut ten = [0.0f64; primary::N_PRIMARY];
    for i in 0..primary::N_PRIMARY {
        ten[i] = k.src[i] as f64 / WT_UNIT;
    }
    arc_diff_from(&melt_el, &ten, k.moho_m as f64 / 1000.0, k.g_milli, dt_c)
}

/// The path of a melt (its element moles, with its CO2) off a wedge (its ten oxides, wt%) from a Moho (km, as it is) on a planet (gravity in
/// thousandths of Earth's) at one cooling step: `arc_diff_at` is this at a key's numbers.
fn arc_diff_from(melt_el: &[i64; N_EL], ten: &[f64; primary::N_PRIMARY], moho_km: f64, g_milli: i32, dt_c: f64) -> Result<ArcDiff, String> {
    let melt_el = *melt_el;
    let source = Glass { el: primary::element_moles(ten, MAGMA_BASIS_G), fe3: 0 };
    let parcel = arc::ArcParcel {
        arc: arc::Arc { f: 0.0, primary: Oxides::default(), t_melt_c: 0.0, p_gpa: 0.0, p_onset_gpa: None, x_bulk: 0.0, h2o_wt: 0.0 },
        source,
        water: Glass::default(),
        melt: Glass { el: melt_el, fe3: 0 },
        residue: Glass::default(),
        sulphide: None,
    };
    let mut path = crust::MeltPath::default().on_gravity(g_milli as f64).arc_crust_km(moho_km);
    // the melt carries its own CO2 (the arc's, `crust::ARC_CO2_PPM`, paid by the mantle) and S (the sulphide's), so the path adds none
    path.volatiles = crust::Volatiles { co2_ppm: 0.0, s_ppm: 0.0 };
    path.dt_c = dt_c;
    let d = crust::differentiate_melt(&parcel, &path).map_err(|e| format!("{e:?} (cooling step {dt_c} C)"))?;
    let inp = d.input.el;
    let share = |part: &[i64; N_EL], e: usize| if inp[e] > 0 { part[e] as f64 / inp[e] as f64 } else { 0.0 };
    let (mut founder, mut kept, mut fluid) = ([0.0; N_EL], [0.0; N_EL], [0.0; N_EL]);
    for e in 0..N_EL {
        founder[e] = share(&d.cumulates_foundered.el, e);
        kept[e] = share(&d.cumulates_kept.el, e);
        fluid[e] = share(&d.fluid_traces, e);
    }
    let ratio = |n: i64, whole: i64| if whole > 0 { n as f64 / whole as f64 } else { 0.0 };
    let rec = gems::gem_record(&d, &path.planet);
    let emerald = gems::emerald_setting(&d).possible;
    Ok(ArcDiff {
        input_g: quench::glass_mass_g(&d.input),
        founder,
        kept,
        fluid,
        h2o: ratio(d.gases.h2o_mol, inp[El::H as usize] / 2),
        co2: ratio(d.gases.co2_mol, inp[El::C as usize]),
        s: ratio(d.gases.s_mol, inp[El::S as usize]),
        closest: closest_of(&rec),
        gems: rec.events.into_iter().filter(|e| e.verdict == gems::Verdict::Saturated || e.verdict == gems::Verdict::Disputed).collect(),
        emerald,
        stop: d.stop,
        liquidus_c: d.liquidus_c,
        moho_kbar: d.moho.0,
        shares: [d.foundered_fraction, d.kept_fraction, d.liquid_fraction, d.gas_fraction],
        rho_foundered: d.rho_foundered,
        rho_mantle: d.rho_mantle,
        steps: d.steps.len(),
        dt_c,
        layers: d.steps.iter().map(|st| (st.crystal_frac, if st.crystal_frac > 0.0 { st.rho_equil - d.rho_mantle } else { 0.0 }, st.founders)).collect(),
    })
}

/// The wedge's ten oxides, wt% of their sum (the source of an arc melt, as the path takes it and its key keeps it).
fn wedge_wt(src: &Glass) -> [f64; primary::N_PRIMARY] {
    let mut ten = [0.0f64; primary::N_PRIMARY];
    let mut tot = 0.0;
    for (i, o) in primary::OXP.iter().enumerate() {
        let e = KEY_OXIDES.iter().find(|x| x.0 == *o).map(|x| x.1).unwrap_or(El::Si);
        ten[i] = src.el[e as usize] as f64 / o.cations_oxygens().0 as f64 * o.molar_mass();
        tot += ten[i];
    }
    for x in ten.iter_mut() {
        *x = if tot > 0.0 { *x / tot * 100.0 } else { 0.0 };
    }
    ten
}

/// The fixed-point fraction of an element's moles (`frac_of`'s: 40 bits).
fn frac_share(x: i64, s: f64) -> i64 {
    if s >= 1.0 - 1.0e-12 {
        return x;
    }
    frac_of(x, round(s.clamp(0.0, 1.0) * (1u64 << FIX) as f64) as i128)
}

/// An arc melt's parts: what founded, what stayed as cumulates, what froze as liquid, what left as gas and as fluid-borne traces,
/// whole moles, and the oxygen the melt's ferric iron was given. `melt + extra_o = founder + kept + liquid + fluid + gas`, exactly.
#[derive(Clone, Debug)]
struct ArcSplit {
    founder: Glass,
    kept: Glass,
    liquid: Glass,
    fluid: [i64; N_EL],
    gas: crust::Gases,
    extra_o: i64,
}

/// The parts of `melt` by the shares of a path (`ArcDiff`), at the path's Fe3+/Fe.
fn arc_split(d: &ArcDiff, melt: &Glass, fe3_over_fe: f64) -> ArcSplit {
    let mut input = melt.el;
    let fe = melt.el[El::Fe as usize];
    let fe3 = round(fe3_over_fe * fe as f64) as i64;
    let extra_o = ((fe3 - melt.fe3).max(0) + 1) / 2;
    input[El::O as usize] += extra_o;
    let (mut founder, mut kept, mut fluid) = ([0i64; N_EL], [0i64; N_EL], [0i64; N_EL]);
    let mut rest = input;
    for e in 0..N_EL {
        founder[e] = frac_share(input[e], d.founder[e]).min(rest[e]);
        rest[e] -= founder[e];
        kept[e] = frac_share(input[e], d.kept[e]).min(rest[e]);
        rest[e] -= kept[e];
        fluid[e] = frac_share(input[e], d.fluid[e]).min(rest[e]);
        rest[e] -= fluid[e];
    }
    // the gas, as formulas (H2O, CO2, S) out of what the liquid has left
    let h = el(El::H);
    let (c, o, s) = (el(El::C), el(El::O), el(El::S));
    let h2o = frac_share(input[h] / 2, d.h2o).min(rest[h] / 2).min(rest[o]);
    let co2 = frac_share(input[c], d.co2).min(rest[c]).min((rest[o] - h2o) / 2);
    let sulphur = frac_share(input[s], d.s).min(rest[s]);
    let gas = crust::Gases { h2o_mol: h2o, co2_mol: co2, s_mol: sulphur };
    let ge = gas.elements();
    let mut liquid = rest;
    for e in 0..N_EL {
        liquid[e] -= ge[e];
    }
    // THE OXYGEN of the crust: the shares give each part the oxygen its crystals and liquid had in the engine (ferric oxides, hydrous minerals,
    // the oxygen of Mn, Cr, P) as a share of the whole, and a rock whose oxygen is not its cations' oxides' is not one the norm can place (the kept
    // cumulates held 1.3 to 1.6 % of their mass and the liquid 1.5 to 2 % as cations and oxygen the norm left over, dissolved in the pore water as
    // solutes with no anions: a brine of Mg and Si without carbonate in the closed basins' pans). So the kept cumulates and the frozen liquid are given
    // the oxygen of their cations as oxides at the melt's Fe3+/Fe (`oxide_o`; the Fe3+ is their glass's `fe3`), and the mantle's cumulates, the part that
    // goes back to the mantle store and is never normed, take the difference: the parts still add up to the melt, element by element.
    let (o_kept, o_liq) = (oxide_o(&kept, fe3_over_fe), oxide_o(&liquid, fe3_over_fe));
    let delta = (kept[o] + liquid[o]) - (o_kept + o_liq);
    if founder[o] + delta >= 0 {
        founder[o] += delta;
        kept[o] = o_kept;
        liquid[o] = o_liq;
    }
    let g = |el: [i64; N_EL]| Glass { el, fe3: round(fe3_over_fe * el[El::Fe as usize] as f64) as i64 };
    ArcSplit { founder: Glass { el: founder, fe3: 0 }, kept: g(kept), liquid: g(liquid), fluid, gas, extra_o }
}

/// The oxygen a rock's cations hold as oxides, whole moles: SiO2, TiO2, Al2O3, Cr2O3, FeO (and half a mole more for each Fe3+ at `fe3_over_fe`),
/// MnO, MgO, CaO, NiO, Na2O, K2O, P2O5, the water of its H (H / 2) and the CO2 of its C.
fn oxide_o(g: &[i64; N_EL], fe3_over_fe: f64) -> i64 {
    let n = |e: El| g[e as usize] as f64;
    let fe3 = fe3_over_fe * n(El::Fe);
    round(2.0 * n(El::Si) + 2.0 * n(El::Ti) + 1.5 * n(El::Al) + 1.5 * n(El::Cr) + n(El::Fe) + 0.5 * fe3 + n(El::Mn) + n(El::Mg) + n(El::Ca) + n(El::Ni) + 0.5 * n(El::Na) + 0.5 * n(El::K) + 2.5 * n(El::P) + 0.5 * n(El::H) + 2.0 * n(El::C)) as i64
}

// --- THE ANATEXIS ---

/// What a buried bed's melting is keyed by: the rock (its own moles of every element, scaled to `AN_BASIS_G`: the rock's composition to a part in 1e9
/// and its oxygen as the book has it, not rebuilt from oxides) and the pressure (kbar) and temperature (C) of its burial EXACTLY (the bits of the two
/// numbers): an entry is a repeat of the same rock at the same conditions, never a neighbour's. (Until 11-26 the key was 2 kbar by 50 C bins of a
/// rock rounded to 0.5-1 wt%, which put a slab at 18.7 kbar and 684 C, 16 K under its solidus, at 18 kbar and 700 C, where it melts: the realm's first
/// granite, and its corundum and beryl, were that rounding.)
#[derive(Clone, Debug, PartialEq, Eq, PartialOrd, Ord)]
struct AnKey {
    bulk: [i64; N_EL],
    p_bits: u64,
    t_bits: u64,
    g_milli: i32,
}

/// The grams a rock is melted at: its moles scaled to this mass, each rounded to a whole mole (judgment: `anatexis::BASIS_G` (1e11) with two
/// decades more, so a trace of a part in 1e9 of the rock, gold, is still whole moles).
const AN_BASIS_G: f64 = 1.0e13;

/// An element vector scaled to `basis_g` grams of its own mass (`quench::glass_mass_g`), whole moles: the same composition, the number the engine takes.
fn scaled_to(el: &[i64; N_EL], basis_g: f64) -> [i64; N_EL] {
    let mass = quench::glass_mass_g(&Glass { el: *el, fe3: 0 }).max(1.0);
    let f = basis_g / mass;
    let mut out = [0i64; N_EL];
    for e in 0..N_EL {
        out[e] = round(el[e] as f64 * f) as i64;
    }
    out
}

impl AnKey {
    fn new(total: &[i64; N_EL], p_kbar: f64, t_c: f64, g_milli: i32) -> AnKey {
        AnKey { bulk: scaled_to(total, AN_BASIS_G), p_bits: p_kbar.max(0.0).to_bits(), t_bits: t_c.to_bits(), g_milli }
    }

    fn p_kbar(&self) -> f64 {
        f64::from_bits(self.p_bits)
    }

    fn t_c(&self) -> f64 {
        f64::from_bits(self.t_bits)
    }
}

/// The gems a granite melt saturates on its way to pegmatite (`anatexis::granite_to_pegmatite`) at the canonical granite's mass.
#[derive(Clone, Debug)]
#[allow(dead_code)]
struct PegDiff {
    granite_g: f64,
    granite_ppm: [(El, f64); 6],
    f_end: f64,
    t_end_c: f64,
    gems: Vec<gems::GemEvent>,
    closest: [f64; 6],
    /// For each gem the sources test (beryl, spodumene, tourmaline, topaz): where the path saturates it (the residual melt fraction
    /// and temperature), or None.
    needs: Vec<(Gem, Option<f64>, Option<f64>)>,
    p_kbar: f64,
}

/// A bed's melting at its (P, T): the shares of its elements the melt and the free fluid took, and the granite's pegmatite path.
#[derive(Clone, Debug)]
#[allow(dead_code)]
struct AnDiff {
    /// The melt left the layer (its volume reached the escape threshold).
    segregated: bool,
    melt_fraction: f64,
    melt_vol_fraction: f64,
    a_cnk: f64,
    melt: [f64; N_EL],
    h2o: f64,
    co2: f64,
    peg: Option<Arc<Result<PegDiff, String>>>,
    peg_err: Option<String>,
}

/// The pegmatite path of a canonical granite (the granite melt's own moles, at `anatexis::BASIS_G`): the gems it saturates with the
/// engine's own trace partition and Li recomputed (`anatexis::granite_to_pegmatite`), at the arc paths' own step (30 C, the experiments') and stopped
/// at a twentieth of the granite melt: the default's 10 C steps down to 2 % are a hundred equilibria and as many foundings of a pile a granite does
/// not found.
fn peg_diff_of(k: &PegKey) -> Result<PegDiff, String> {
    let granite = k.granite;
    let opts = anatexis::PegmatiteOpts { g_milli: k.g_milli as f64, dt_c: 30.0, f_stop: 0.05, t_floor_c: 650.0, ..anatexis::PegmatiteOpts::default() };
    let p = anatexis::granite_to_pegmatite(&granite, &opts).map_err(|e| format!("{e:?}"))?;
    let gems_found: Vec<gems::GemEvent> = p.gems.events.iter().filter(|e| e.verdict == gems::Verdict::Saturated || e.verdict == gems::Verdict::Disputed).cloned().collect();
    Ok(PegDiff {
        granite_g: quench::glass_mass_g(&Glass { el: granite, fe3: 0 }),
        granite_ppm: p.granite_ppm,
        f_end: p.f_end,
        t_end_c: p.t_end_c,
        gems: gems_found,
        closest: closest_of(&p.gems),
        needs: p.needs.iter().map(|n| (n.gem, n.f_path, n.t_path_c)).collect(),
        p_kbar: p.p_kbar,
    })
}

fn an_diff_of(k: &AnKey) -> Result<AnDiff, String> {
    let dbg = std::env::var("REALM_KEYS").is_ok();
    let t_dbg = std::time::Instant::now();
    if dbg {
        eprintln!("[an-key] start P {} kbar T {} C", k.p_kbar(), k.t_c());
    }
    let r = an_diff_inner(k);
    if dbg {
        eprintln!("[an-key] done in {:.1} s: {}", t_dbg.elapsed().as_secs_f64(), match &r { Ok(a) => format!("segregated {} melt {:.3} peg {}", a.segregated, a.melt_fraction, a.peg.is_some()), Err(e) => e.clone() });
    }
    r
}

fn an_diff_inner(k: &AnKey) -> Result<AnDiff, String> {
    let bulk = k.bulk;
    let (p, t) = (k.p_kbar(), k.t_c());
    let a = anatexis::melt_layer(&bulk, p, t, &anatexis::AnatexisOpts::default()).map_err(|e| format!("{e:?}"))?;
    let share = |part: &[i64; N_EL], e: usize| if bulk[e] > 0 { part[e] as f64 / bulk[e] as f64 } else { 0.0 };
    let mut melt = [0.0; N_EL];
    for e in 0..N_EL {
        melt[e] = share(&a.melt, e);
    }
    let h2o = if bulk[El::H as usize] > 0 { a.fluid[El::H as usize] as f64 / 2.0 / (bulk[El::H as usize] as f64 / 2.0) } else { 0.0 };
    let co2 = if bulk[El::C as usize] > 0 { a.fluid[El::C as usize] as f64 / bulk[El::C as usize] as f64 } else { 0.0 };
    let (mut peg, mut peg_err) = (None, None);
    if a.segregated {
        // the granite's pegmatite path is its own entry (`PEG_MEMO`, by the granite's composition, exact): the same granite of two beds is
        // made once, and the path is the dear part (20 s of one thread, against 0.1 to 1 s for the melting)
        let gk = PegKey { granite: scaled_to(&a.melt, anatexis::BASIS_G), g_milli: k.g_milli };
        let d = PEG_MEMO.get(&gk, |k| peg_diff_of(k));
        match d.as_ref() {
            Ok(_) => peg = Some(d),
            Err(e) => peg_err = Some(e.clone()),
        }
    }
    Ok(AnDiff { segregated: a.segregated, melt_fraction: a.melt_fraction, melt_vol_fraction: a.melt_vol_fraction, a_cnk: a.melt_a_cnk, melt, h2o, co2, peg, peg_err })
}

/// A gem the realm found: where (the column), when (the epoch), what (the mineral), at what depth and temperature the melt
/// saturated it, and how much (formula units, whole: the canonical path's moles scaled to the melt that took the path).
#[derive(Clone, Debug, PartialEq)]
pub struct Find {
    pub epoch: usize,
    pub gem: Gem,
    /// `Saturated`: it crystallised; `Disputed`: the sources' thresholds disagree and nothing was taken (`mol` is what the lowest would).
    pub verdict: gems::Verdict,
    /// From an arc's differentiating melt (`Arc`) or from a granite on its way to pegmatite (`Granite`).
    pub source: FindSource,
    pub depth_km: f64,
    pub t_c: f64,
    pub p_kbar: f64,
    pub mol: i64,
}

/// The gem events of a path as finds, one per gem and verdict: the moles of every step's crystals summed (each scaled to the melt that
/// took the path), the temperature, pressure and depth those of the hottest step it first formed at. A `Disputed` event's moles are the
/// least any threshold would take.
fn group_finds(events: &[gems::GemEvent], scale: f64, epoch: usize, source: FindSource) -> Vec<Find> {
    let mut out: Vec<Find> = Vec::new();
    for e in events {
        let mol = match e.verdict {
            gems::Verdict::Saturated => e.mol,
            _ => e.would_mol.iter().copied().min().unwrap_or(0),
        };
        let mol = floor(mol as f64 * scale) as i64;
        if mol <= 0 {
            continue;
        }
        match out.iter_mut().find(|f| f.gem == e.gem && f.verdict == e.verdict) {
            Some(f) => f.mol += mol,
            None => out.push(Find { epoch, gem: e.gem, verdict: e.verdict, source, depth_km: e.depth_km, t_c: e.t_c, p_kbar: e.p_kbar, mol }),
        }
    }
    out
}

/// Where a `Find` came from.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum FindSource {
    Arc,
    Granite,
}

/// What the magmas did in an epoch (`EpochRow::magma`), the sample's whole moles and grams.
#[derive(Clone, Debug, Default)]
pub struct MagmaRow {
    /// THE ARC MAGMA: melt events that went down the path, ones that could not (laid whole, as before) and the columns they were in.
    pub arc_events: u32,
    pub arc_fallbacks: u32,
    /// Why the first melt of the epoch that could not go down its path could not (`crust::CrustError`) and what it was.
    pub arc_error: Option<String>,
    pub arc_cols: u32,
    /// The mass of melt (with its CO2 and ferric oxygen) that went down the path, g, and what became of it: founded into the mantle store,
    /// kept as cumulates, froze as liquid, left as gas, g.
    pub arc_input_g: f64,
    pub foundered_g: f64,
    pub kept_g: f64,
    pub liquid_g: f64,
    pub gas_g: f64,
    /// The moles (of all elements) that founded into the mantle store.
    pub foundered_mol: i128,
    /// The gases out, mol of H2O, CO2 and S, and the traces the fluids carried to the columns' ore records (mol of all elements).
    pub gas_mol: [i128; 3],
    pub ore_mol: i128,
    /// The oxygen the melts' ferric iron took from the mantle store, mol.
    pub ferric_o_mol: i128,
    /// The path cache: entries made in the epoch (arc and anatexis), and the seconds they took (summed over threads).
    /// (the cache's state and the wall clock: printed, not in the JSON, which is the same on any number of threads)
    pub arc_keys_made: u32,
    pub arc_secs: f64,
    /// THE ANATEXIS: beds hot enough to test, beds that melted past the escape threshold, the granite made (g, whole moles of all
    /// elements) and the free fluid (mol of H2O and CO2) the beds gave off.
    pub an_beds: u32,
    pub an_melted: u32,
    /// THE DEEP CRUST: thick columns tested (the slab of crust below the stack past `anatexis_min_t_c`) and slabs that melted past the escape
    /// threshold (`an_melted` counts them too); the hottest Moho of the epoch's continental columns on its geotherm, C, with its pressure
    /// (kbar) and the crust's thickness (km).
    pub an_deep: u32,
    pub an_deep_melted: u32,
    pub moho_max_t_c: f64,
    pub moho_max_p_kbar: f64,
    pub moho_max_km: f64,
    pub an_failed: u32,
    pub granite_g: f64,
    pub granite_mol: i128,
    pub an_fluid_mol: [i128; 2],
    pub an_keys_made: u32,
    pub an_secs: f64,
    /// The hottest and deepest a bed was buried this epoch (C, kbar), where it was a sediment.
    pub hot_max_t_c: f64,
    pub hot_max_p_kbar: f64,
    /// Every gem the epoch found.
    pub finds: Vec<(usize, Find)>,
}


/// The planet a realm is played on: what `Realm::new` takes from the seed's cosmos, and nothing else of it. `Realm::on_planet` takes it
/// from the caller, so the same plates can be played on another planet (Earth's, to hold the realm against the global ledgers that
/// describe Earth).
#[derive(Clone, Debug)]
pub struct RealmPlanet {
    /// Its size, heat, air and sea, its mantle and the mantle's carbon.
    pub spec: planet::Spec,
    /// Its epochs' (age Myr, heat per area against its heat now, starlight against Earth's now).
    pub hist: Vec<(f64, f64, f64)>,
    /// Its surface gravity, m/s2.
    pub gravity: f64,
    /// Its orbit and spin (the climate zones').
    pub orbit: zones::Orbit,
    /// Its mantle's twelve trace elements and its sulphur, ppm by weight of the mass its oxides count (`mantle::silicate_trace_source`
    /// and the S of `spec.mantle`): the source every melt carries them from (`Settings::traces`).
    pub traces: Vec<(El, f64)>,
}

/// A planet's mantle traces and S as the melting models take them (`RealmPlanet::traces`): the twelve of `mantle::silicate_trace_source`
/// of its body and the S of the mantle's oxides, in ppm of the mass the oxides count.
fn mantle_traces(b: &crate::world::cosmos::Body, mantle: &Oxides) -> Vec<(El, f64)> {
    let mut v = super::mantle::silicate_trace_source(b);
    let s = mantle.get(Ox::S) * 1.0e4;
    if s > 0.0 {
        v.push((El::S, s));
    }
    v
}

impl RealmPlanet {
    /// The home world of the seed's cosmos (Sossi disc): what the realm has always been played on.
    pub fn of_seed(seed: u32) -> RealmPlanet {
        let cosmos = Cosmos::of_with(seed, Disc::Sossi2022);
        let spec = planet::Spec::of_cosmos(&cosmos);
        let traces = mantle_traces(&cosmos.bodies[cosmos.home.index], &spec.mantle);
        RealmPlanet {
            spec,
            hist: planet::history_of(&cosmos, EPOCHS),
            gravity: 9.80665 * cosmos.home.gravity as f64 / 1000.0,
            orbit: zones::Orbit::of_home(&cosmos.home),
            traces,
        }
    }

    /// Our own Earth: `planet::Spec::earth` (`Planet::EARTH`), standard gravity and Earth's orbit, over the epochs of the 4.6 Gyr of
    /// our own cloud's Sun and rock (`Cosmos::ours_with`): its starlight is `Planet::EARTH`'s light at each age, and its heat the
    /// rock's fire then over the fire now, so both are 1 now.
    pub fn earth() -> RealmPlanet {
        let ours = Cosmos::ours_with(1, Disc::Sossi2022);
        let heat_now = ours.home.heat as f64 / 1000.0;
        let hist = (0..EPOCHS)
            .map(|e| {
                let age = planet::epoch_age_myr(ours.star.age as f64, e, EPOCHS);
                (age, planet::heat_at(&ours, age) / heat_now, super::climate::Planet::EARTH.light_at(age / 1000.0, &ours.star))
            })
            .collect();
        let spec = planet::Spec::earth();
        let traces = mantle_traces(&ours.bodies[ours.home.index], &spec.mantle);
        RealmPlanet { spec, hist, gravity: 9.80665, orbit: zones::Orbit::EARTH, traces }
    }
}

impl Realm {
    /// The realm of a world: the seed's mantle, the three templates of every
    /// epoch, the planet (its tectonics and its carbon), the sea, the columns
    /// empty. `Realm::run` plays the epochs.
    pub fn new(world: Arc<World>, set: &Settings) -> R<Realm> {
        let rp = RealmPlanet::of_seed(world.seed);
        Realm::on_planet(world, set, rp)
    }

    /// `Realm::new` on a planet of the caller's: the world's plates and sites (its map) and the planet's physics (its heat, size,
    /// starlight, mantle, orbit) are separate things, and this joins any two.
    pub fn on_planet(world: Arc<World>, set: &Settings, rp: RealmPlanet) -> R<Realm> {
        if set.one_water && !set.ground.on {
            return Err("Settings::one_water needs Settings::ground.on: the stream runoff comes from the ground-water pass (ground.on is off)".to_string());
        }
        let seed = world.seed;
        let RealmPlanet { spec, hist, gravity, orbit, traces } = rp;
        let trace_src: Vec<(El, f64)> = if set.traces { traces } else { Vec::new() };
        let tects: Vec<planet::Tectonics> = hist.iter().map(|&(_, heat, _)| planet::Tectonics::new(&spec, heat)).collect();
        let walker = planet::walker_weathering(spec.planet, set.land_rel);
        let alone = planet::run_epochs(&spec, &hist, set.epoch_years, &walker)?;
        let isl = island::Settings::default();

        // --- the columns ---
        let n = set.grid_n.max(1);
        let mut cols: Vec<Column> = Vec::new();
        for j in 0..H / n {
            for i in 0..W / n {
                let (x, y) = (i * n + n / 2, j * n + n / 2);
                let cell = (y * W + x) as usize;
                let plate = world.plate[cell];
                let history: Vec<Site> = (0..EPOCHS).map(|t| Site::of(world.site[t][cell])).collect();
                cols.push(Column {
                    at: (x, y),
                    cell,
                    crust: world.plate_crust[usize::from(plate)],
                    plate,
                    beds: Vec::new(),
                    ridge_epochs: history.iter().filter(|&&s| s == Site::Ridge).count(),
                    arc_epochs: history.iter().filter(|&&s| s == Site::Arc).count(),
                    history,
                    formed: None,
                    below_m: 0.0,
                    pan: [0; N_EL],
                    minerals: Vec::new(),
                    ore: [0; N_EL],
                    alt: [0; N_EL],
                    finds: Vec::new(),
                    gem_close: [0.0; 6],
                    ref_h_m: 0.0,
                    ref_kg_m2: 0.0,
                    below_kg_m2: 0.0,
                    int_h_m: 0.0,
                    int_kg_m2: 0.0,
                    seed_m: f64::from(world.above[0][cell]),
                    th_m: 0.0,
                    th0_m: 0.0,
                    strip_h_m: 0.0,
                    strip_kg_m2: 0.0,
                    strip_surf_h_m: 0.0,
                    strip_surf_kg_m2: 0.0,
                    ev0_h_m: 0.0,
                    ev0_kg_m2: 0.0,
                    crust0_m: if world.plate_crust[usize::from(plate)] == Crust::Ocean {
                        0.0
                    } else {
                        // T&S 5.146: the crust of a land of height h stands h above the datum's 35 km and has the Airy root
                        1000.0 * set.crust_km + f64::from(world.above[0][cell]).max(0.0) * set.rho_mantle / (set.rho_mantle - set.rho_continent)
                    },
                    root_m: 0.0,
                    root_kg_m2: 0.0,
                    caves: Vec::new(),
                    tubes: Vec::new(),
                    tube_span_yr: BTreeMap::new(),
                    ground_mol: 0,
                });
            }
        }

        // --- the templates: the planet's ambient T_P in every epoch ---
        let t_ps: Vec<f64> = tects.iter().map(|t| t.t_p_c).collect();
        let built = build_all_templates(&spec.mantle, &trace_src, &t_ps, spec.planet.gravity * 1000.0, set, &isl)?;
        let (mut ridge_t, mut arc_t, mut plume_t) = (Vec::new(), Vec::new(), Vec::new());
        for (r, a, p) in built {
            ridge_t.push(r);
            arc_t.push(a);
            plume_t.push(p);
        }

        // --- the air and the sea ---
        let carbon = planet::Carbon::new(&spec);
        let land0 = cols.iter().filter(|c| world.above[0][c.cell] > 0).count().max(1);
        let sea_m = land0 as f64 * set.ocean_m_per_land_column;
        let nn = sea::composition(set.salinity);
        let ta = nn[sea::Sol::HCO3 as usize] + 2.0 * nn[sea::Sol::CO3 as usize] + nn[sea::Sol::BOH4 as usize] + nn[sea::Sol::OH as usize];
        let sea_kg = sea_m * set.column_km2 * 1.0e6 * 1030.0;
        let sea_v = deposit::seawater_vector(sea_kg, set.salinity, carbon.th.dic_mol_kg(), ta);
        let map_scale = (W * H) as f64 / (cols.len() as f64 * set.column_km2);
        let share = (W * H) as f64 / (EARTH_KM2 * spec.planet.area);

        // --- the relief of every column in every epoch: the ground's, made as the epochs come (THE GROUND) ---
        let relief: Vec<Vec<f32>> = Vec::new();

        let cols_n = cols.len();
        let mut realm = Realm {
            seed,
            set: set.clone(),
            world,
            cols,
            mantle: [0; N_EL],
            deep: [0; N_EL],
            sea: sea_v,
            sea_ref: sea_v,
            air: [0; N_EL],
            ocean: [0; N_EL],
            gone: [0; N_EL],
            slab: [0; N_EL],
            brought: [0; N_EL],
            interior: [0; N_EL],
            lower_crust: [0; N_EL],
            arc_feed: None,
            supply: Supply::default(),
            floor: Vec::new(),
            spec,
            hist,
            tects,
            carbon,
            alone,
            ridge_t,
            arc_t,
            plume_t,
            trace_src,
            t_p_plume_c: t_ps.iter().map(|t| t + set.plume_excess_c).collect(),
            gravity,
            map_scale,
            share,
            relief,
            height: Vec::new(),
            elev: Vec::new(),
            sea_level_m: Vec::new(),
            grounds: Vec::new(),
            crust_hist: Vec::new(),
            loads: vec![vec![(0.0, 0.0); cols_n]],
            base_frac: Vec::new(),
            self_w: vec![vec![1.0; cols_n]],
            sea_v0: 0.0,
            globe_off_m: 0.0,
            steer_m: vec![0.0; cols_n],
            steer_rows: Vec::new(),
            rift_rows: Vec::new(),
            iron_trace: None,
            pin_rows: Vec::new(),
            routes: Vec::new(),
            deposits: Vec::new(),
            pile_start: Vec::new(),
            co2_ppm: 0.0,
            arc_moho: Vec::new(),
            arc_acc: BTreeMap::new(),
            book0: Book::default(),
            t_next: 0,
            rows: Vec::new(),
            meta: isl,
            orbit,
            land_zone: None,
            pelagic_ref: None,
            karst_cache: caves::Cache::new(),
            karst_soil: vec![(0.0, 0.0); cols_n],
            karst_cin: vec![f64::NAN; cols_n],
            tube_lava_m: vec![0.0; cols_n],
            tube_e_m_yr: vec![0.0; cols_n],
            tube_lava_ox: vec![None; cols_n],
            late_beds: vec![Vec::new(); cols_n],
            tube_window_yr: vec![0.0; cols_n],
            tube_e_late_m_yr: vec![0.0; cols_n],
            river_d: vec![0.0; N],
            river_extra: vec![0.0; cols_n],
            river_extra_kept: Vec::new(),
            river_d_kept: Vec::new(),
            river_bed: vec![f32::NAN; N],
            water: Vec::new(),
            water_secs: Vec::new(),
            water_head: Vec::new(),
            start_water: Vec::new(),
            keep_books: false,
            iron_stock: [0; 2],
            mn_stock: 0,
            books: Vec::new(),
            books_end: Vec::new(),
            books_faults: Vec::new(),
        };
        realm.seed_ground();
        // The mantle store: what the whole history will melt, and a margin.
        realm.mantle = realm.plan();
        realm.book0 = realm.book()?;
        Ok(realm)
    }

    // --- what is laid, where, in how much of a template ---

    fn area_m2(&self) -> f64 {
        self.set.column_km2 * 1.0e6
    }

    /// The CO2 of the melting source when `left` of the mantle's carbon is
    /// left, ppm by mass: the planet's `c_src_mol_kg` (mol per kg of mantle).
    fn source_co2_ppm(&self, left: f64) -> f64 {
        self.spec.c_src_mol_kg * left * M_CO2 * 1000.0
    }

    /// The half rate ridge crust moves away from the axis at, km/Myr: the
    /// divergent part of the planet's mean full rate, over two.
    pub fn half_rate_km_myr(&self, t: usize) -> f64 {
        // ONE HISTORY: the globe's own half rate across the ridge or rift nearest the realm
        if let Some(h) = self.world.globe_epoch(t).and_then(|e| e.half_km_myr).filter(|&h| h > 0.0) {
            return h;
        }
        0.5 * self.tects[t].full_rate_mm_yr * planet::divergent_share()
    }

    /// The convergence the realm's trench closes at in epoch `t`, mm/yr: the globe's across the trench nearest the realm (ONE
    /// HISTORY), else the planet's (`Tectonics::convergence_mm_yr`).
    pub fn convergence_mm_yr(&self, t: usize) -> f64 {
        self.world.globe_epoch(t).and_then(|e| e.conv_mm_yr).filter(|&v| v > 0.0).unwrap_or(self.tects[t].convergence_mm_yr)
    }

    /// A land column's relief through an epoch and the rock it strips
    /// (THE RELIEF, EXHUMATION): from the map's relief at the epoch's start,
    /// decaying under isostasy.
    pub fn iso_path(&self, c: usize, t: usize) -> IsoPath {
        self.iso_path_cut(c, t, None)
    }

    /// `iso_path` with a window's edge forced at step `cut` (THE PRESENT'S CLOCK, `relief_path_with_cut`).
    pub fn iso_path_cut(&self, c: usize, t: usize, cut: Option<usize>) -> IsoPath {
        // ONE WATER: the epoch's start pass has made the stream runoff the law reads (`realm_water.rs`, `iso_path_one_water`); off, or before the pass, the
        // sky's one number
        let mut p = match self.start_water.get(t).filter(|_| self.set.one_water) {
            Some(sw) => self.iso_path_one_water(c, t, cut, sw),
            None => {
                let mut p = relief_path_cut(f64::from(self.relief[t][c]), self.set.epoch_years, self.runoff_of(c, t), &self.set, cut);
                // THE GROUND: the relief's decay is the highest ground's lowering (the valley floor sits at its base level, the
                // sea or the lowest ground of the window); a column stands `base_frac` of the way up its window and takes that
                // share of the relief-driven rock the law strips (1 for the window's top, 0 for its base)
                // (the background denudation of flat land, E0, which the relief law keeps at zero relief, is every column's)
                let u = f64::from(self.base_frac[t][c]);
                if u < 1.0 {
                    let bg = denude::denudation_in_climate_m_yr(&self.set.denude, 0.0, self.runoff_of(c, t));
                    p.e_m_yr.iter_mut().for_each(|e| *e = bg + u * (*e - bg).max(0.0));
                    for k in 0..p.years.len() {
                        p.strip_m[k] = bg * p.years[k] + u * (p.strip_m[k] - bg * p.years[k]).max(0.0);
                        p.e_win_m_yr[k] = if p.years[k] > 0.0 { p.strip_m[k] / p.years[k] } else { 0.0 };
                    }
                    p.total_m = p.strip_m.iter().sum();
                }
                p
            }
        };
        // THE RIVERS: the rock the column's bed slots take beyond its own lowering (`river_realm.rs`), a constant rate over the epoch (the epoch's own, `river_extra_at`)
        let x = self.river_extra_at(c, t);
        if x > 0.0 {
            p.e_m_yr.iter_mut().for_each(|e| *e += x);
            for k in 0..p.years.len() {
                p.strip_m[k] += x * p.years[k];
                p.e_win_m_yr[k] = if p.years[k] > 0.0 { p.strip_m[k] / p.years[k] } else { 0.0 };
            }
            p.total_m = p.strip_m.iter().sum();
        }
        // ANOXIC v4 (`IronSea4`), THE BASE LEVEL: the sea is the lower limit of the land's erosion (Powell 1875's base level, "the lower
        // limit for the vertical position of an erosion process"): a land column strips at most what lowers its surface to the sea, its
        // plate's rise under the unloading counted (`rise_per_m`'s Airy share: a metre of rock of density rho taken off lowers the ground
        // 1 - w rho / rho_m). Off, the background denudation (E0, Montgomery & Brandon's 0.01 mm/yr, 200 m an epoch) strips a shelf column
        // that stands 1-5 m over the sea of all its cover and leaves it tens of metres under it: the window's near-sea columns flip between
        // land and sea every epoch and keep no bed (seed 22, N = 32, the default realm: columns 7, 8, 27, 32 from epoch 13 on).
        if ((self.set.iron4.on && self.set.iron4.base_level) || self.set.base_level) && self.cols[c].crust != Crust::Ocean {
            if let Some(h) = self.height.get(t).map(|v| f64::from(v[self.cols[c].cell])).filter(|h| *h >= 0.0) {
                let (rho_m, w) = (self.rho_mantle_at(t), self.self_w_at(t, c));
                let a = self.area_m2();
                let (hc, mc) = self.cols[c].beds.iter().filter(|b| b.kind.on_surface()).fold((0.0f64, 0.0f64), |(h, m), b| {
                    let x = island::thickness_m(&b.layer, a);
                    (h + x, m + x * heat::bulk_density_kg_m3(&b.layer))
                });
                let rho_b = if hc > 0.0 { mc / hc } else { self.set.rho_crust };
                let most = h / (1.0 - w * rho_b / rho_m).max(1.0e-3);
                if p.total_m > most {
                    let q = most / p.total_m;
                    for k in 0..p.years.len() {
                        p.strip_m[k] *= q;
                        p.e_m_yr[k] *= q;
                        p.e_win_m_yr[k] = if p.years[k] > 0.0 { p.strip_m[k] / p.years[k] } else { 0.0 };
                    }
                    p.total_m = p.strip_m.iter().sum();
                }
            }
        }
        p
    }

    /// The mantle store the whole history draws on: every template's share,
    /// 2 % over, plus the CO2 of the melting source (at the full carbon of the
    /// mantle) and the basement from below the stacks that run out will need
    /// (at most what the epoch's denudation strips, 10 % over, every epoch).
    fn plan(&self) -> [i128; N_EL] {
        let mut store = [0i128; N_EL];
        let ppm0 = self.source_co2_ppm(1.0);
        for t in 0..EPOCHS {
            let strip_max_m = if self.set.physics() { relief_path(PLAN_RELIEF_MAX_M, self.set.epoch_years, self.runoff_of(0, t), &self.set).total_m } else { 0.0 };
            let (mut fr, mut fa, mut fp, mut co2) = (0.0f64, 0.0f64, 0.0f64, 0.0f64);
            for c in 0..self.cols.len() {
                for ev in self.events(c, t, 0.0) {
                    match ev.tpl {
                        Tpl::Ridge => fr += ev.f,
                        Tpl::Arc => fa += ev.f,
                        Tpl::Plume => fp += ev.f,
                    }
                    if !ev.pre && matches!(ev.tpl, Tpl::Ridge | Tpl::Arc) {
                        co2 += co2_into(ev.f * REF_G, ppm0) as f64;
                    }
                    // THE ARC MAGMA: an arc's melt carries `crust::ARC_CO2_PPM` of its own mass (the planet's fixed source CO2 above stays
                    // as the provision for a melt that cannot take its path); the melt of the slab-fed wedge is not the static template's, so
                    // the provision is six times what the static melt would carry
                    if self.set.arc_magma && !ev.pre && ev.kind == EvKind::Arc {
                        co2 += 6.0 * (crust::ARC_CO2_PPM * 1.0e-6 * ev.f * REF_G * self.arc_t[t].crust_per_src / M_CO2).ceil();
                    }
                }
                // (the ground of a later epoch is the epochs' to make: every column that can be land is
                // given what the most an epoch can strip needs, `PLAN_RELIEF_MAX_M`'s)
                if !self.set.physics() {
                    // (the geology's map of the epoch says what is land, and its relief what the epoch strips)
                    if self.height[t][self.cols[c].cell] > 0 {
                        fa += crust_f(&self.arc_t[t], 1.1 * self.iso_path(c, t).total_m, self.area_m2(), self.set.rho_crust);
                    }
                } else if self.cols[c].crust != Crust::Ocean || self.cols[c].history.iter().any(|h| matches!(h, Site::Arc | Site::Plume)) {
                    fa += crust_f(&self.arc_t[t], 1.1 * strip_max_m, self.area_m2(), self.set.rho_crust);
                }
            }
            for (tpl, f) in [(&self.ridge_t[t], fr), (&self.arc_t[t], fa), (&self.plume_t[t], fp)] {
                // (src + water: the basement's water is the mantle's)
                let s = tpl.pit.times((f * 1.02).ceil() as i64 + 1);
                let w = tpl.pit.water_times((f * 1.02).ceil() as i64 + 1);
                for k in 0..N_EL {
                    store[k] += w[k];
                }
                for k in 0..N_EL {
                    store[k] += s[k];
                }
            }
            let n = (co2 * 1.02).ceil() as i128 + 1;
            store[el(El::C)] += n;
            store[el(El::O)] += 2 * n;
        }
        store
    }

    /// What the column lays in the epoch: its melt events (a fraction of a
    /// template each). `slab_km_mol`: the CO2 the planet's slab gives up at an
    /// arc per km of trench over the epoch.
    fn events(&self, c: usize, t: usize, slab_km_mol: f64) -> Vec<Event> {
        let col = &self.cols[c];
        let a = self.area_m2();
        let rho = self.set.rho_crust;
        let mut v = Vec::new();
        let ev = |tpl: Tpl, f: f64, kind: EvKind, pre: bool, keep: bool| Event { tpl, f, kind, pre, keep, bottom: false, slab_mol: 0, axis_m: None };
        let floor = self.is_floor(c, t);
        // The crust under the cell in the first epoch: a continental plate's
        // basement, or sea floor from before the history (a ridge cell makes
        // its own; a floor column's is the floor's, below).
        if t == 0 {
            if col.crust == Crust::Ocean {
                if col.history[0] != Site::Ridge && !floor {
                    v.push(ev(Tpl::Ridge, crust_f(&self.ridge_t[0], self.ridge_t[0].km * 1000.0, a, rho), EvKind::Ridge, true, true));
                }
            } else {
                v.push(ev(Tpl::Arc, crust_f(&self.arc_t[0], self.set.basement_m, a, rho), EvKind::Basement, true, true));
            }
        }
        // THE FLOOR: the crust of an oceanic column that is not at the ridge strip came from an
        // off-map ridge, a ridge parcel of this epoch's T_P, made at the depth of the ridge axis (the age
        // it has now, and the depth the water over it has, are `floor_state`'s). It carries no CO2 of its
        // own (`pre`): the CO2 it degassed was the planet's ridge's, off the map.
        if floor {
            let tpl = &self.ridge_t[t];
            let mut e = ev(Tpl::Ridge, crust_f(tpl, tpl.km * 1000.0, a, rho), EvKind::Ridge, true, true);
            e.axis_m = Some(flex::seafloor_depth_m(flex::DepthModel::Gdh1, 0.0));
            v.push(e);
        }
        let t_e_myr = self.set.epoch_years * 1.0e-6;
        let zone = f64::from(self.world.zone[t][col.cell]).max(1.0);
        match col.history[t] {
            Site::Ridge => {
                // The flux through the cell (module doc, THE FLUX): the ridge
                // makes u_h x T_e of crust per km of axis on this side, the cell
                // stands for 1 / zone km of it; it keeps one crust column.
                let tpl = &self.ridge_t[t];
                let h_m = tpl.km * 1000.0;
                // THE FLOOR: crust is made (the lava erupts and quenches) at the ridge axis, GDH1's 2.6 km
                // down, whatever the geology's height of the cell
                let axis = self.set.floor_turnover.then(|| flex::seafloor_depth_m(flex::DepthModel::Gdh1, 0.0));
                let ev = |tpl: Tpl, f: f64, kind: EvKind, pre: bool, keep: bool| Event { axis_m: axis, ..ev(tpl, f, kind, pre, keep) };
                let passing_m = h_m * self.half_rate_km_myr(t) * t_e_myr / zone;
                let kept_m = h_m.min(passing_m);
                v.push(ev(Tpl::Ridge, crust_f(tpl, kept_m, a, rho), EvKind::Ridge, false, true));
                let left = passing_m - kept_m;
                if left > 0.0 {
                    let f = crust_f(tpl, left, a, rho);
                    let k = (f / F_CHUNK).ceil().max(1.0) as usize;
                    for _ in 0..k {
                        v.push(ev(Tpl::Ridge, f / k as f64, EvKind::Ridge, false, false));
                    }
                }
            }
            Site::Arc => {
                let tect = &self.tects[t];
                let share = 1.0 / col.arc_epochs.max(1) as f64;
                // THE ARC'S SLAB: the arc runs on the slab the realm's own trench took down. The mantle the wedge
                // passes in the epoch per km of trench is the descent rate x the fluxed layer (`arc::Wedge`: the
                // layer the water is mixed into) x the epoch, a column standing for 1 / zone km of it; the melt it
                // makes is that mantle times the melt fraction Katz's wet melting gives at the water the slab gave.
                // Off (and before the run, for the mantle store's plan): the planet's average arc magma per km of
                // trench (`planet::Tectonics::arc_km3_yr`).
                let (tpl, passing_m) = match &self.arc_feed {
                    Some(feed) => match &feed.tpl {
                        Some(tpl) => {
                            let mantle_g = feed.v_km_myr * arc::H_FLUXED_KM * t_e_myr / zone * 1.0e9 * arc::RHO_MANTLE * 1000.0;
                            (Some(tpl), mantle_g * tpl.crust_per_src / (a * rho * 1000.0))
                        }
                        None => (None, 0.0),
                    },
                    None => {
                        let q = if tect.trench_km > 0.0 { tect.arc_km3_yr / tect.trench_km } else { 0.0 };
                        (Some(&self.arc_t[t]), q * self.set.epoch_years / zone * 1000.0)
                    }
                };
                if let Some(tpl) = tpl {
                    let kept_m = (self.set.arc_total_m * share).min(passing_m);
                    let mut e = ev(Tpl::Arc, crust_f(tpl, kept_m, a, rho), EvKind::Arc, false, true);
                    if self.arc_feed.as_ref().map_or(tect.trench_km > 0.0, |f| f.slab_km_mol > 0.0) {
                        e.slab_mol = round(slab_km_mol / zone) as i64;
                    }
                    v.push(e);
                    let left = passing_m - kept_m;
                    if left > 0.0 {
                        let f = crust_f(tpl, left, a, rho);
                        let k = (f / F_CHUNK).ceil().max(1.0) as usize;
                        for _ in 0..k {
                            v.push(ev(Tpl::Arc, f / k as f64, EvKind::Arc, false, false));
                        }
                    }
                }
            }
            Site::Plume => {
                let m = f64::from(self.world.plume_m[t][col.cell]);
                if m > 0.0 {
                    v.push(ev(Tpl::Plume, crust_f(&self.plume_t[t], m, a, rho), EvKind::Plume, false, true));
                }
            }
            Site::Interior => {}
        }
        v
    }

    fn bar_at_depth(&self, depth_m: f64) -> f64 {
        1.01325 + 1030.0 * self.gravity * depth_m / 1.0e5
    }

    /// The Moho an arc column's melt takes its path from, in metres (`Settings::arc_moho_km`, in
    /// `arc_moho_step_km`, to the nearest metre): the crust the column has now, a continent's (`crust_m`) or an island arc's (the epoch's
    /// ridge crust under what the melts have made inside it, `Column::int_h_m`).
    fn arc_moho_m(&self, c: usize, t: usize) -> i32 {
        let km = self.arc_moho_km(c, t);
        let (lo, hi) = self.set.arc_moho_km;
        let step = self.set.arc_moho_step_km.max(0.001);
        let n = round((km - lo) / step);
        round((lo + n * step).min(hi) * 1000.0) as i32
    }

    /// The same Moho as it is, km, inside the range the path is valid for (`Settings::arc_moho_km`).
    fn arc_moho_km(&self, c: usize, t: usize) -> f64 {
        let col = &self.cols[c];
        let km = if col.crust == Crust::Ocean { self.ridge_t[t].km + col.int_h_m / 1000.0 } else { self.crust_m(c) / 1000.0 };
        let (lo, hi) = self.set.arc_moho_km;
        km.clamp(lo, hi)
    }

    /// The key of the path of an arc melt `melt` (before the arc's CO2 is put in it, `n_co2` mol) of the wedge `src` in column `c`.
    fn arc_key(&self, c: usize, melt: &Glass, src: &Glass, n_co2: i64) -> ArcKey {
        let m = Self::arc_melt_el(melt, n_co2);
        let ten = wedge_wt(src);
        let mut sk = [0i64; 10];
        for i in 0..10 {
            sk[i] = k_wt(ten[i]);
        }
        ArcKey { melt: MeltQ::of(&m), src: sk, moho_m: self.arc_moho.get(c).copied().unwrap_or(0), g_milli: round(self.spec.planet.gravity * 1000.0) as i32 }
    }

    /// The element moles of an arc melt with its CO2 (`n_co2` mol) put in: what its path starts from.
    fn arc_melt_el(melt: &Glass, n_co2: i64) -> [i64; N_EL] {
        let mut m = melt.el;
        m[el(El::C)] += n_co2;
        m[el(El::O)] += 2 * n_co2;
        m
    }

    /// The arc CO2 of `melt` (`crust::ARC_CO2_PPM` of its mass), whole moles.
    fn arc_co2_mol(melt: &Glass) -> i64 {
        round(crust::ARC_CO2_PPM * 1.0e-6 * quench::glass_mass_g(melt) / M_CO2) as i64
    }

    /// THE ARC MAGMA of the epoch: the Moho of every arc column, and the paths of the epoch's arc melts made on all the threads
    /// (each key once: `ARC_MEMO`), so the melts themselves find them made.
    fn prepare_arcs(&mut self, t: usize, row: &mut EpochRow) {
        self.arc_moho = vec![0; self.cols.len()];
        self.arc_acc.clear();
        if !self.set.arc_magma {
            return;
        }
        let tpl = match &self.arc_feed {
            Some(f) => f.tpl.as_ref(),
            None => Some(&self.arc_t[t]),
        };
        let Some(tpl) = tpl else { return };
        let mut keys: Vec<ArcKey> = Vec::new();
        let mut cols = 0;
        for c in 0..self.cols.len() {
            if self.cols[c].history[t] == Site::Arc {
                self.arc_moho[c] = self.arc_moho_m(c, t);
                #[cfg(test)]
                audit::moho(t, c, self.arc_moho_km(c, t));
                cols += 1;
            }
        }
        for c in 0..self.cols.len() {
            if self.arc_moho[c] > 0 {
                let k = self.arc_key(c, &tpl.pit.melt, &tpl.pit.src, Self::arc_co2_mol(&tpl.pit.melt));
                if !keys.contains(&k) {
                    keys.push(k);
                }
            }
        }
        row.magma.arc_cols = cols;
        // (`REALM_KEYS=1` prints each epoch's arc-path keys and each anatexis key's time: the cache's misses)
        if std::env::var("REALM_KEYS").is_ok() {
            for k in &keys {
                eprintln!("[keys] t{t}: moho {} ox {:?} src {:?} tr {:?}", k.moho_m, k.melt.ox, k.src, k.melt.tr);
            }
        }
        let (n0, s0) = ARC_MEMO.stats();
        #[cfg(not(target_arch = "wasm32"))]
        let t0 = std::time::Instant::now();
        ARC_MEMO.prefetch(&keys, self.set.threads, &|k: &ArcKey| arc_diff_of(k));
        #[cfg(not(target_arch = "wasm32"))]
        {
            row.magma.arc_secs += t0.elapsed().as_secs_f64();
        }
        let _ = s0;
        row.magma.arc_keys_made += (ARC_MEMO.stats().0 - n0) as u32;
    }

    /// Melt one event's share of the mantle: the books (the mantle and the sea
    /// pay, the residue is kept, the CO2 and the water the melt cannot hold go
    /// to the sea or the air) and the three parts of the crust it makes, whole
    /// moles: the cumulate, the intrusive and the extrusive part.
    ///
    /// THE ARC MAGMA (`Settings::arc_magma`): an arc's melt carries `crust::ARC_CO2_PPM` of CO2 (paid by the mantle store: it REPLACES the
    /// planet's fixed source CO2 `co2_ppm`, which a ridge's melt still carries) and its S (the traced wedge's sulphide), and goes down
    /// its path (`ArcDiff` by its key: the column's Moho, the melt, the wedge): the dense cumulates that founder return to the mantle
    /// store, the kept cumulates and the frozen residual liquid are the column's crust, the gases leave (H2O to the sea; CO2 to
    /// the sea under water, else the air; S to the air; the CO2 is the epoch's volcanic CO2, the one the planet's thermostat replaces its share of
    /// by), the traces the fluids carried are the column's ore record, the ferric oxygen of the melt (Fe3+/Fe 0.18, `MeltPath`) is paid by
    /// the mantle store (judgment: in nature the slab's oxidising fluids; the slab account stays the water and the carbon it gave). A
    /// melt whose path the model cannot take (`ArcDiff` an error) is laid whole, as before, with the planet's source CO2.
    fn melt(&mut self, c: usize, t: usize, ev: &Event, row: &mut EpochRow) -> R<Parts> {
        let (mut pit, lava_sio2, lava_mgo, crust_per_src) = {
            let tpl = match ev.tpl {
                Tpl::Ridge => &self.ridge_t[t],
                // the arcs' melts run on the realm's slab (`arc_feed`); the basement's is the static template
                Tpl::Arc => match (&self.arc_feed, ev.kind) {
                    (Some(feed), EvKind::Arc) => feed.tpl.as_ref().unwrap_or(&self.arc_t[t]),
                    _ => &self.arc_t[t],
                },
                Tpl::Plume => &self.plume_t[t],
            };
            (tpl.pit.portion(ev.f), tpl.lava_ox.anhydrous().get(Ox::SiO2), tpl.lava_ox.anhydrous().get(Ox::MgO), tpl.crust_per_src)
        };
        // THE ARC MAGMA: the melt's path
        let mut arc_path: Option<(Arc<Result<ArcDiff, String>>, ArcKey, i64)> = None;
        if self.set.arc_magma && ev.kind == EvKind::Arc && !ev.pre && self.arc_moho.get(c).copied().unwrap_or(0) > 0 {
            let n_co2 = Self::arc_co2_mol(&pit.melt);
            let key = self.arc_key(c, &pit.melt, &pit.src, n_co2);
            let d = ARC_MEMO.get(&key, |k| arc_diff_of(k));
            #[cfg(test)]
            audit::arc(t, c, &Self::arc_melt_el(&pit.melt, n_co2), &wedge_wt(&pit.src), &key, &d);
            match d.as_ref() {
                Ok(_) => arc_path = Some((d, key, n_co2)),
                Err(e) => {
                    row.magma.arc_fallbacks += 1;
                    row.magma.arc_error.get_or_insert_with(|| format!("{e} (Moho {:.3} km, melt {:?})", key.moho_m as f64 / 1000.0, key.melt));
                }
            }
        }
        // The source's carbon: the planet's (a plume's is in its template); an arc that goes down its path carries the arc's own.
        if !ev.pre && matches!(ev.tpl, Tpl::Ridge | Tpl::Arc) {
            match &arc_path {
                Some((_, _, n)) => add_co2(&mut pit, *n),
                None => add_co2(&mut pit, co2_into(ev.f * REF_G, self.co2_ppm)),
            }
        }
        if !ev.pre {
            row.mantle_melted_g += ev.f * REF_G;
        }
        // The water an arc's melt carries is the slab's (the slab account, `Realm::slab`); the basement of a
        // continent (`EvKind::Basement`, the arc template's rock standing for a continent's crust and what the
        // thickening of the land brings up, `top_up`) is not made at a trench: its water is the mantle's (v1.4).
        let basement = ev.kind == EvKind::Basement;
        for k in 0..N_EL {
            let from_mantle = pit.src.el[k] as i128 + if basement { i128::from(pit.water.el[k]) } else { 0 };
            if self.mantle[k] < from_mantle {
                return Err(format!("the mantle store ran out of {:?}", ELS[k]));
            }
            self.mantle[k] -= from_mantle;
            self.deep[k] += pit.res.el[k] as i128;
            if !basement {
                self.slab[k] -= i128::from(pit.water.el[k]);
                row.slab_water_el[k] += i128::from(pit.water.el[k]);
            }
        }
        // the slab's water this melt took from the slab account: H2O moles, exactly (O of the water)
        if !basement {
            row.slab_water_mol += i128::from(pit.water.el[el(El::O)]);
        }
        let above = f64::from(self.height[t][self.cols[c].cell]);
        let (submarine, depth) = match ev.axis_m {
            Some(d) => (true, d),
            None => (above <= 0.0, (-above).max(0.0)),
        };
        let mut melt = pit.melt;
        let mut cum = pit.cum;
        if let Some((d, key, _)) = &arc_path {
            let diff = d.as_ref().as_ref().map_err(|e| e.clone())?;
            let sp = arc_split(diff, &melt, 0.18);
            let mut gas = sp.gas;
            let mut liquid = sp.liquid;
            // the ferric iron's oxygen, from the mantle store
            let eo = i128::from(sp.extra_o);
            if self.mantle[el(El::O)] < eo {
                return Err("the mantle store ran out of O for an arc melt's ferric iron".to_string());
            }
            self.mantle[el(El::O)] -= eo;
            // what founded goes back to the mantle store
            let mut f_mol = 0i128;
            for k in 0..N_EL {
                self.mantle[k] += i128::from(sp.founder.el[k]);
                f_mol += i128::from(sp.founder.el[k]);
            }
            // the fluid's traces: the column's ore record
            let mut ore_mol = 0i128;
            for k in 0..N_EL {
                self.cols[c].ore[k] += i128::from(sp.fluid[k]);
                ore_mol += i128::from(sp.fluid[k]);
            }
            // the gases: H2O to the sea, CO2 to the sea under water and else the air, S to the air
            if !self.set.co2_degasses && gas.co2_mol > 0 {
                liquid.el[el(El::C)] += gas.co2_mol;
                liquid.el[el(El::O)] += 2 * gas.co2_mol;
                gas.co2_mol = 0;
            }
            add_to(&mut self.sea, el(El::H), 2 * gas.h2o_mol as i128)?;
            add_to(&mut self.sea, el(El::O), gas.h2o_mol as i128)?;
            row.h2o_degassed_mol += gas.h2o_mol as i128;
            let n_c = gas.co2_mol;
            row.volcanic_co2_mol += n_c as i128;
            row.co2_by_setting[1] += n_c as i128;
            for (e, n) in [(El::C, n_c), (El::O, 2 * n_c)] {
                if submarine {
                    add_to(&mut self.sea, el(e), n as i128)?;
                } else {
                    self.air[el(e)] += n as i128;
                }
            }
            // the S goes to the air account whatever the water over the vent: the arcs' S of an epoch (the sample's 1e13 mol) is more than the
            // regional sea holds (8e12 mol of S), which the rain would carry inland to the closed basins' pans as sulphate (carbonate laid after
            // gypsum, `check_pans`); the sulphur of the planet's arcs is the planet's, SO2 in its air and rain on its whole ocean
            self.air[el(El::S)] += gas.s_mol as i128;
            let (m_in, aw_o) = (quench::glass_mass_g(&Glass { el: add_el(&melt.el, el(El::O), sp.extra_o), fe3: 0 }), atomic_weight(El::O).unwrap_or(16.0));
            let _ = aw_o;
            let mg = &mut row.magma;
            mg.arc_events += 1;
            mg.arc_input_g += m_in;
            mg.foundered_g += glass_g(&sp.founder);
            mg.kept_g += glass_g(&sp.kept);
            mg.liquid_g += glass_g(&liquid);
            mg.gas_g += sp.gas.mass_g();
            mg.foundered_mol += f_mol;
            mg.gas_mol[0] += gas.h2o_mol as i128;
            mg.gas_mol[1] += n_c as i128;
            mg.gas_mol[2] += gas.s_mol as i128;
            mg.ore_mol += ore_mol;
            mg.ferric_o_mol += eo;
            let e = self.arc_acc.entry((c, key.clone())).or_insert((d.clone(), 0.0));
            e.1 += m_in;
            // the crust is the kept cumulates and the frozen liquid
            for k in 0..N_EL {
                cum.el[k] += sp.kept.el[k];
            }
            cum.fe3 += sp.kept.fe3;
            melt = liquid;
        } else if !ev.pre && self.set.co2_degasses {
            let n_c = melt.el[el(El::C)];
            melt.el[el(El::C)] = 0;
            melt.el[el(El::O)] -= 2 * n_c;
            row.volcanic_co2_mol += n_c as i128;
            row.co2_by_setting[match ev.tpl {
                Tpl::Ridge => 0,
                Tpl::Arc => 1,
                Tpl::Plume => 2,
            }] += n_c as i128;
            if submarine {
                add_to(&mut self.sea, el(El::C), n_c as i128)?;
                add_to(&mut self.sea, el(El::O), 2 * n_c as i128)?;
            } else {
                self.air[el(El::C)] += n_c as i128;
                self.air[el(El::O)] += 2 * n_c as i128;
            }
        }
        // The CO2 the slab gives up at the arc, from the planet's slab.
        if ev.slab_mol > 0 {
            let n = ev.slab_mol as i128;
            self.slab[el(El::C)] -= n;
            self.slab[el(El::O)] -= 2 * n;
            if submarine {
                add_to(&mut self.sea, el(El::C), n)?;
                add_to(&mut self.sea, el(El::O), 2 * n)?;
            } else {
                self.air[el(El::C)] += n;
                self.air[el(El::O)] += 2 * n;
            }
            row.slab_co2_mol += n;
        }
        // The extrusive share, whole moles, one fraction.
        let ex_share = match ev.kind {
            EvKind::Ridge => self.set.ridge_extrusive_share,
            EvKind::Arc => 1.0 - self.set.arc_intrusive_share,
            EvKind::Plume => 1.0,
            EvKind::Basement => 0.0,
        };
        let num = round(ex_share * (1u64 << FIX) as f64) as i128;
        let mut ex = Glass::default();
        let mut inn = melt;
        for k in 0..N_EL {
            ex.el[k] = frac_of(melt.el[k], num);
            inn.el[k] = melt.el[k] - ex.el[k];
        }
        // (the ferric iron of an arc's frozen liquid goes with the iron: the glass's `fe3` of each part is no more than its iron)
        ex.fe3 = frac_of(melt.fe3, num).min(ex.el[el(El::Fe)]);
        inn.fe3 = (melt.fe3 - ex.fe3).min(inn.el[el(El::Fe)]);
        // The extrusive part loses the water the air or the sea's pressure
        // cannot hold.
        if !ex.is_empty() {
            let p_bar = if submarine { self.bar_at_depth(depth) } else { 1.01325 };
            // MANTLE PLUMES v9 (6): the tubes' vent thermometer (`tube::Set::realm_degas`; Helz & Thornber); off the Beattie line
            let t_erupt_k = if self.set.tubes.realm_degas { tube::vent_t_c_of(&self.set.tubes, lava_mgo) + 273.15 } else { 935.0 + 33.0 * lava_mgo - 0.37 * lava_mgo * lava_mgo + 273.15 };
            let mass_g = glass_g(&ex);
            let sol_h2o = magma::h2o_solubility_wt(p_bar, t_erupt_k, lava_sio2);
            let keep_h = floor(sol_h2o / 100.0 * mass_g / M_H2O) as i64;
            let ex_h = (ex.el[el(El::H)] / 2 - keep_h).max(0).min(ex.el[el(El::O)]);
            ex.el[el(El::H)] -= 2 * ex_h;
            ex.el[el(El::O)] -= ex_h;
            add_to(&mut self.sea, el(El::H), 2 * ex_h as i128)?;
            add_to(&mut self.sea, el(El::O), ex_h as i128)?;
            row.h2o_degassed_mol += ex_h as i128;
        }
        ex.check().map_err(err("the extrusive melt"))?;
        inn.check().map_err(err("the intrusive melt"))?;
        let crust_m = ev.f * REF_G * crust_per_src / self.area_m2() / (self.set.rho_crust * 1000.0);
        if !ev.pre {
            if ev.kind == EvKind::Arc {
                row.arc_crust_m += crust_m;
                row.arc_mantle_g += ev.f * REF_G;
            }
            row.crust_made_m += crust_m;
            if ev.keep {
                row.new_crust_m += crust_m;
            } else {
                row.crust_left_m += crust_m;
            }
        }
        Ok(Parts { cum, inn, ex, submarine, depth, crust_m })
    }

    /// Lay one melt event on column `c` in epoch `t`: the beds of what the
    /// column keeps, or, for the crust that passed through, its moles into the
    /// planet's store.
    fn lay(&mut self, c: usize, t: usize, ev: &Event, row: &mut EpochRow) -> R<()> {
        self.lay_to(c, t, ev, row, false)
    }

    /// `lay`, or with `late` (THE PRESENT'S CLOCK) the beds of an eruption on land held out of the stack in `late_beds` (to be laid by the
    /// land step at the start of the epoch's last window); a melt that freezes under water, or a crust that passes through, is laid as ever.
    fn lay_to(&mut self, c: usize, t: usize, ev: &Event, row: &mut EpochRow, late: bool) -> R<()> {
        let p = self.melt(c, t, ev, row)?;
        let late = late && !p.submarine;
        if !ev.keep {
            for k in 0..N_EL {
                self.gone[k] += p.cum.el[k] as i128 + p.inn.el[k] as i128 + p.ex.el[k] as i128;
            }
            return Ok(());
        }
        let age = self.age_ka(t);
        let kind_in = match ev.kind {
            EvKind::Basement => Kind::Basement,
            _ => Kind::Intrusive,
        };
        // The beds, oldest first: cumulate, intrusive, extrusive. A melt that
        // froze in the crust is crystalline: no glass (THE GLASS).
        let mut new: Vec<Bed> = Vec::new();
        if !p.cum.is_empty() {
            let mut l = norm_layer_s(&p.cum, Origin::Intruded, age, self.set.feldspathoids);
            crystalline(&mut l);
            l.porosity_pm = 0;
            l.grain_log2_um = self.set.plutonic_grain_log2_um;
            new.push(Bed { layer: l, kind: Kind::Cumulate, born: t, meta: None, no_assemblage: None });
        }
        if !p.inn.is_empty() {
            let mut l = norm_layer_s(&p.inn, Origin::Intruded, age, self.set.feldspathoids);
            crystalline(&mut l);
            l.porosity_pm = 0;
            l.grain_log2_um = self.set.plutonic_grain_log2_um;
            new.push(Bed { layer: l, kind: kind_in, born: t, meta: None, no_assemblage: None });
        }
        if !p.ex.is_empty() {
            if p.submarine {
                let how = if p.depth >= self.set.fragment_depth_m { Contact::Effusive } else { Contact::Fragmenting };
                let kind = if how == Contact::Effusive { Kind::Pillow } else { Kind::Hyaloclastite };
                new.push(Bed { layer: quench::quench(&p.ex, how, age), kind, born: t, meta: None, no_assemblage: None });
            } else {
                // A flow on land: `flow_glass_share` of the melt is glass (a real
                // element vector, whole moles), the rest crystallises to its norm.
                let (glass, rest) = split_glass(&p.ex, self.set.flow_glass_share);
                let mut l = norm_layer_s(&rest, Origin::Erupted, age, self.set.feldspathoids);
                crystalline(&mut l);
                l.add_glass(&glass).map_err(err("a flow's glass"))?;
                l.porosity_pm = self.set.lava_porosity_pm;
                l.grain_log2_um = self.set.lava_grain_log2_um;
                // (THE LAVA TUBES read the lava a column was laid, before the epoch's rain strips it)
                let th_flow = island::thickness_m(&l, self.area_m2());
                self.tube_lava_m[c] += th_flow;
                if th_flow > self.tube_lava_ox[c].map_or(0.0, |x| x.0) {
                    self.tube_lava_ox[c] = Some((th_flow, l.oxides()));
                }
                new.push(Bed { layer: l, kind: Kind::Flow, born: t, meta: None, no_assemblage: None });
            }
        }
        // THE ALTERED CRUST: the crust of the floor (the ridge strip's, aged by its distance from the axis; an off-map floor's, aged by its
        // draw; the sea floor from before the history, `ocean_age_myr` old) has taken up sea water by its age
        if ev.kind == EvKind::Ridge && self.set.hydrate_crust {
            let age = match self.floor.get(t).and_then(|v| v.get(c)).copied().flatten() {
                Some(f) => Some(f.age_myr),
                None if t == 0 && ev.pre => Some(self.set.ocean_age_myr),
                None => None,
            };
            if let Some(age) = age {
                self.alter_crust(c, age, p.crust_m, &new, row)?;
            }
        }
        // THE GROUND: the crust the melt makes inside the column floats at its own Moho; the rock a top-up
        // brings up from below the stack is the column's own already (`top_up`)
        if !ev.bottom && self.set.physics() {
            let a = self.area_m2();
            for b in new.iter().filter(|b| matches!(b.kind, Kind::Cumulate | Kind::Intrusive | Kind::Basement)) {
                self.cols[c].int_h_m += island::thickness_m(&b.layer, a);
                self.cols[c].int_kg_m2 += b.layer.mass_g() * 1.0e-3 / a;
            }
        }
        for b in new {
            if ev.bottom {
                self.insert_bottom(c, b)?;
            } else if late {
                self.late_beds[c].push(b);
            } else {
                self.push_bed(c, b)?;
            }
        }
        Ok(())
    }

    /// Send a column's whole pile to the planet's store: the plate it stood on
    /// has moved on (a ridge's drift).
    fn send_off(&mut self, c: usize) -> R<u32> {
        let ore = std::mem::replace(&mut self.cols[c].ore, [0; N_EL]);
        let alt = std::mem::replace(&mut self.cols[c].alt, [0; N_EL]);
        for k in 0..N_EL {
            self.gone[k] += ore[k] + alt[k];
        }
        let beds = std::mem::take(&mut self.cols[c].beds);
        let n = beds.len() as u32;
        for b in beds {
            let w = b.layer.elements_wide().map_err(err("a pile sent off"))?;
            for k in 0..N_EL {
                self.gone[k] += w[k];
            }
        }
        Ok(n)
    }

    /// Put a bed on the column, pouring it into the top bed when that is the
    /// same kind of rock, still uncooked, and the two together are no thicker
    /// than `bed_max_m`. The debris of one epoch arrives from many land columns in no order that means anything, and
    /// its layers differ in texture (a crystalline rock's grain and no pores, a lava's, a salt's, a carbonate's): laid
    /// strictly on the top bed they alternate and never merge, and a closed basin's pile became thousands of beds a
    /// millimetre thick (37 250 beds at N = 16 in the epoch after the arcs began, 587 before), every one a slab for the
    /// land's soils and a cooking for the burial (1000 to 1500 CPU-s an epoch against 25). So a bed also pours into
    /// a bed LAID THIS EPOCH (the tail of the pile born in the same epoch, at most `SAME_EPOCH_SCAN` beds down) that
    /// is the same kind, texture and origin, uncooked, and not made too thick by it: within an epoch the order of the
    /// strata is not resolved, and what has been laid before it is untouched.
    ///
    /// THE MIXED BED: the glass of the slabs a bed is poured from was kept only where it was over `trace_glass_share` of its own slab
    /// (`drop_trace_glass` on each eroded slab, `land_finish`); the bed they are poured into has more rock in it than any one slab, so its
    /// share of glass can be under the line though no slab's was, and the glass in it is then only a trace. The rule is applied to the
    /// bed after the pour, `mixed_bed`.
    fn push_bed(&mut self, c: usize, b: Bed) -> R<()> {
        let (area, cap, share) = (self.area_m2(), self.set.bed_max_m, self.set.trace_glass_share);
        let beds = &mut self.cols[c].beds;
        let th_new = island::thickness_m(&b.layer, area);
        let n = beds.len();
        for k in 0..SAME_EPOCH_SCAN.min(n) {
            let top = &mut beds[n - 1 - k];
            if k > 0 && top.born != b.born {
                break;
            }
            if top.kind == b.kind
                && top.meta.is_none()
                && top.no_assemblage.is_none()
                && top.layer.origin == b.layer.origin
                && top.layer.grain_log2_um == b.layer.grain_log2_um
                && top.layer.porosity_pm == b.layer.porosity_pm
                && (k == 0 || top.born == b.born)
                && island::thickness_m(&top.layer, area) + th_new <= cap
            {
                absorb(&mut top.layer, &b.layer)?;
                return mixed_bed(&mut top.layer, share);
            }
        }
        beds.push(b);
        Ok(())
    }

    /// Put a bed at the bottom of the column (rock rising from below), into
    /// the bottom bed under the same conditions.
    fn insert_bottom(&mut self, c: usize, b: Bed) -> R<()> {
        let (area, cap, share) = (self.area_m2(), self.set.bed_max_m, self.set.trace_glass_share);
        let beds = &mut self.cols[c].beds;
        if let Some(bot) = beds.first_mut() {
            if bot.kind == b.kind
                && bot.meta.is_none()
                && bot.no_assemblage.is_none()
                && bot.layer.origin == b.layer.origin
                && bot.layer.grain_log2_um == b.layer.grain_log2_um
                && bot.layer.porosity_pm == b.layer.porosity_pm
                && island::thickness_m(&bot.layer, area) + island::thickness_m(&b.layer, area) <= cap
            {
                absorb(&mut bot.layer, &b.layer)?;
                return mixed_bed(&mut bot.layer, share);
            }
        }
        beds.insert(0, b);
        Ok(())
    }

    /// Age of a bed laid in epoch `t`, thousands of years before the end.
    fn age_ka(&self, t: usize) -> u32 {
        (((EPOCHS - 1 - t.min(EPOCHS - 1)) as f64) * self.set.epoch_years / 1000.0) as u32
    }

    /// Age of the sea floor under a column at the end of epoch `t`, Myr: the
    /// age its crust had when a ridge made it and the time since; else the
    /// history's start age and the time since.
    pub fn crust_age_myr(&self, c: usize, t: usize) -> f64 {
        let t_e = self.set.epoch_years * 1.0e-6;
        match self.cols[c].formed {
            Some((tf, a)) => a + t.saturating_sub(tf) as f64 * t_e,
            None => self.set.ocean_age_myr + t as f64 * t_e,
        }
    }

    // --- THE FLOOR: the moving ocean floor and subduction ---

    /// Whether column `c` is open ocean floor in epoch `t`: oceanic crust (the plate's), under the
    /// sea (the geology's height), at none of the epoch's ridges, arcs or plumes and never one before
    /// (the hot spot's track and the arcs are the map's: a column that has been an arc or a plume
    /// keeps its edifice, judgment). Its crust turns over every epoch (`floor_state`).
    pub fn is_floor(&self, c: usize, t: usize) -> bool {
        // (before the epoch's map is made, as when the mantle store is planned, a candidate is under the sea: it is
        // GDH1's bare crust)
        self.floor_cand(c, t) && self.height.get(t).map_or(true, |h| h[self.cols[c].cell] <= 0)
    }

    /// `is_floor` without the test of the sea: an oceanic column of the open floor's setting, never an arc
    /// or a plume, whose sea floor is the bare crust of its age (GDH1) whenever the epoch starts, so the
    /// ground of the epoch can be made before the sea is known (`ground_next`).
    pub fn floor_cand(&self, c: usize, t: usize) -> bool {
        let col = &self.cols[c];
        self.set.floor_turnover
            && col.crust == Crust::Ocean
            && col.history[t] == Site::Interior
            && !col.history[..t].iter().any(|h| matches!(h, Site::Arc | Site::Plume))
            // ONE HISTORY: on a passive margin the sea floor is the realm's own plate's: it stays
            && self.world.globe_epoch(t).is_none_or(|e| e.turnover)
    }

    /// The age of the floor that arrives at column `c` in epoch `t` (a ridge strip's, aged by distance, or an
    /// off-map floor's, aged by the draw), Myr: `floor_state`'s age.
    pub fn floor_age_myr(&self, c: usize, t: usize) -> f64 {
        if self.cols[c].crust == Crust::Ocean && self.cols[c].history[t] == Site::Ridge {
            self.ridge_age_myr(c, t)
        } else {
            self.plate_ridge_age_myr(c, t).unwrap_or_else(|| self.drawn_age_myr(c, t))
        }
    }

    /// The age at the end of epoch `t` of the crust at a ridge column, Myr: its distance from the axis
    /// over the half rate.
    pub fn ridge_age_myr(&self, c: usize, t: usize) -> f64 {
        let d_km = f64::from(self.world.far[t][self.cols[c].cell]) / 5.0 + 0.5;
        d_km / self.half_rate_km_myr(t)
    }

    /// The age at the end of epoch `t` of the floor of a column whose plate has its ridge ON the map,
    /// Myr: its distance from the plate's nearest diverging seam over the half rate (the ridge strip's
    /// rule, extended over the plate: the plate spreads away from its ridge), never older than the
    /// planet's oldest floor, tau_m. None where the plate's ridge is off the map.
    pub fn plate_ridge_age_myr(&self, c: usize, t: usize) -> Option<f64> {
        let far = self.world.ridge_far_at(t, self.cols[c].cell);
        (far != u16::MAX).then(|| ((f64::from(far) / 5.0 + 0.5) / self.half_rate_km_myr(t)).min(self.tects[t].tau_m_myr))
    }

    /// The age at the end of epoch `t` of the crust of an off-map floor, Myr: a deterministic draw (a
    /// hash of the world's seed, the column and the epoch) from the planet's own age distribution of the
    /// sea floor. That is the triangular one of plate-cooling.md (Labrosse & Jaupart eq 4, Jaupart eq
    /// 43: dA/dtau = S (1 - tau/tau_m), the law `planet.rs` solves for S and tau_m, which sets the
    /// rate and tau_m of the epoch), so the density is 2 (1 - tau/tau_m) / tau_m on 0..tau_m: inverted,
    /// tau = tau_m (1 - sqrt(1 - u)) for a uniform u. (A UNIFORM age would be the rectangular
    /// distribution, the one the file calls a 30% miss in the oceans' heat; the planet's law is the
    /// triangle, whose mean age tau_m / 3 is the sixty-odd Myr of `ocean_age_myr`.)
    pub fn drawn_age_myr(&self, c: usize, t: usize) -> f64 {
        // ONE HISTORY: the floor arriving is as old as the other plates' floor round the realm on the globe
        if let Some(a) = self.world.globe_epoch(t).and_then(|e| e.floor_age_myr) {
            return a.min(self.tects[t].tau_m_myr);
        }
        let u = unit_hash(self.seed, c, t);
        self.tects[t].tau_m_myr * (1.0 - sqrt(1.0 - u))
    }

    /// The sea floor under column `c` in epoch `t` if its floor turns over in it (THE FLOOR): the
    /// ridge strip's crust, aged by distance, or an off-map floor's, aged by the draw; its depth is
    /// GDH1's (Stein & Stein 1992, `flex::seafloor_depth_m`) at that age; the lot of the pile it
    /// replaces is to subduct if the column's plate goes under at a seam of the map, else off the map.
    /// judgment: GDH1 is the depth to the top of the crust with the sediment removed; the water over
    /// the column is that depth, the pile's own load and its thickness are not subtracted.
    pub fn floor_state(&self, c: usize, t: usize) -> Option<Floor> {
        if !self.set.floor_turnover {
            return None;
        }
        let col = &self.cols[c];
        let ridge = col.crust == Crust::Ocean && col.history[t] == Site::Ridge;
        if !ridge && !self.is_floor(c, t) {
            return None;
        }
        let drawn = !ridge && self.plate_ridge_age_myr(c, t).is_none();
        let age_myr = self.floor_age_myr(c, t);
        let lot = if self.world.goes_under(col.plate, t) { Lot::Subducts } else { Lot::OffMap };
        Some(Floor { age_myr, depth_m: flex::seafloor_depth_m(flex::DepthModel::Gdh1, age_myr), ridge, drawn, lot })
    }

    /// The water over column `c` in epoch `t`, m: the sea floor's (GDH1) where the floor has turned
    /// over in the epoch being played, else the geology's depth of the cell.
    pub fn water_depth_m(&self, c: usize, t: usize) -> f64 {
        if let Some(Some(f)) = self.floor.get(t).map(|v| v[c]) {
            return f.depth_m;
        }
        (-f64::from(self.height[t][self.cols[c].cell])).max(0.0)
    }

    /// A column's whole pile leaves: into the planet's slab store if it `subduct`s (every element of
    /// every bed, and of the pan and the salts held by formula, if any: `Realm::slab`), else off the
    /// map into the planet's store (`Realm::gone`). The beds that left and the moles of each element.
    fn send_pile(&mut self, c: usize, subduct: bool) -> R<(u32, [i128; N_EL])> {
        let beds = std::mem::take(&mut self.cols[c].beds);
        let n = beds.len() as u32;
        let mut tot = [0i128; N_EL];
        for b in beds {
            let w = b.layer.elements_wide().map_err(err("a pile sent off"))?;
            for k in 0..N_EL {
                tot[k] += w[k];
            }
        }
        let pan = std::mem::replace(&mut self.cols[c].pan, [0; N_EL]);
        let ore = std::mem::replace(&mut self.cols[c].ore, [0; N_EL]);
        let alt = std::mem::replace(&mut self.cols[c].alt, [0; N_EL]);
        for k in 0..N_EL {
            tot[k] += pan[k] + ore[k] + alt[k];
        }
        for (salt, n) in std::mem::take(&mut self.cols[c].minerals) {
            for (e, k) in salt.elements() {
                tot[el(e)] += i128::from(k) * i128::from(n);
            }
        }
        let to = if subduct { &mut self.slab } else { &mut self.gone };
        for k in 0..N_EL {
            to[k] += tot[k];
        }
        Ok((n, tot))
    }

    /// The sea pays `want` (element, whole moles) to a layer or account of the realm, exactly: the regional sea gives the share `g` of it
    /// that it feels of what a window takes (`mix_sea`, as `shelf_carbonate` does), and the world's account the rest; the carbon follows the
    /// air (`relax_sea`), so the air pays all of it, as CO2 (its two O from the air too); the open ocean (`ocean`) pays the rest.
    fn sea_pays(&mut self, want: &[(El, i128)]) {
        let (dt, tau) = (self.set.epoch_years, self.set.sea_mix_years);
        let g = tau / dt * (1.0 - exp(-dt / tau));
        let c_air: i128 = want.iter().filter(|w| w.0 == El::C).map(|w| w.1).sum();
        for &(e, rem) in want {
            let i = el(e);
            let keep = if e == El::C { 0 } else { (round(rem as f64 * g) as i128).min(i128::from(self.sea[i])).max(0) };
            self.sea[i] -= keep as i64;
            let to_air = match e {
                El::C => keep - rem,
                El::O => -2 * c_air,
                _ => 0,
            };
            self.air[i] += to_air;
            self.ocean[i] += keep - rem - to_air;
        }
    }

    /// THE ALTERED CRUST: the moles of sea water (H2O) and carbonate (CO2) that a crust of `crust_m` metres, `age_myr` old, over
    /// `area_m2`, holds at the sourced contents (`altered::uptake`) beyond the `have_h2o` and `have_co2` mol its beds hold already.
    fn altered_mol(&self, age_myr: f64, crust_m: f64, area_m2: f64, have_h2o: i128, have_co2: i128) -> (i128, i128) {
        let u = altered::uptake(age_myr, crust_m, self.set.rho_crust);
        let m_co2 = atomic_weight(El::C).unwrap_or(12.011) + 2.0 * atomic_weight(El::O).unwrap_or(15.999);
        let h2o = round(u.h2o() * area_m2 * 1000.0 / M_H2O) as i128;
        let co2 = round(u.co2() * area_m2 * 1000.0 / m_co2) as i128;
        ((h2o - have_h2o).max(0), (co2 - have_co2).max(0))
    }

    /// The elements of `n_w` mol of water and `n_c` mol of calcite veins (CaCO3, the carbon and its calcium from the sea): paid by the
    /// sea (`sea_pays`) and returned.
    fn altered_pay(&mut self, n_w: i128, n_c: i128) -> [i128; N_EL] {
        let v = altered_el(n_w, n_c);
        let want: Vec<(El, i128)> = [El::H, El::O, El::C, El::Ca].iter().map(|&e| (e, v[el(e)])).filter(|w| w.1 != 0).collect();
        self.sea_pays(&want);
        v
    }

    /// THE ALTERED CRUST of a column's new crust (`beds`, `crust_m` thick, `age_myr` old at the epoch's end): the sea water its layers
    /// took up, into the column's `alt` account, paid by the sea. What the beds hold already of bound water and carbon is not paid twice.
    fn alter_crust(&mut self, c: usize, age_myr: f64, crust_m: f64, beds: &[Bed], row: &mut EpochRow) -> R<()> {
        let (mut have_h, mut have_c) = (0i128, 0i128);
        for b in beds {
            let w = b.layer.elements_wide().map_err(err("a crust to alter"))?;
            have_h += w[el(El::H)];
            have_c += w[el(El::C)];
        }
        let (n_w, n_c) = self.altered_mol(age_myr, crust_m, self.area_m2(), have_h / 2, have_c);
        if n_w == 0 && n_c == 0 {
            return Ok(());
        }
        let v = self.altered_pay(n_w, n_c);
        for k in 0..N_EL {
            self.cols[c].alt[k] += v[k];
        }
        row.floor.alt_h2o_mol += n_w;
        row.floor.alt_c_mol += n_c;
        row.floor.alt_cols += 1;
        Ok(())
    }

    /// Myr before the present at the middle of epoch `t` (the last epoch ends now).
    fn ma_mid(&self, t: usize) -> f64 {
        ((EPOCHS - 1 - t.min(EPOCHS - 1)) as f64 + 0.5) * self.set.epoch_years * 1.0e-6
    }

    /// The age at which a floor's GDH1 depth reaches the planet's CCD, Myr: 0 where the ridge is already under it, infinity where the floor
    /// never gets there. The CCD is a pressure surface (`Settings::ccd_earth_m` x Earth's gravity over the planet's).
    fn ccd_age_myr(&self) -> f64 {
        let ccd = self.set.ccd_earth_m * 9.80665 / self.gravity;
        let depth = |a: f64| flex::seafloor_depth_m(flex::DepthModel::Gdh1, a);
        if depth(0.0) >= ccd {
            return 0.0;
        }
        if depth(1000.0) < ccd {
            return f64::INFINITY;
        }
        let (mut lo, mut hi) = (0.0f64, 1000.0f64);
        for _ in 0..60 {
            let mid = 0.5 * (lo + hi);
            if depth(mid) < ccd {
                lo = mid;
            } else {
                hi = mid;
            }
        }
        hi
    }

    /// The Myr of full-rate calcareous ooze that a floor of age `age_myr`, reaching the map or the trench in epoch `t`, has laid: its years
    /// above the CCD (GDH1 depth against age), each at the rate of the calcifiers' ramp (`Settings::calcifiers_ma`) at the time it was.
    fn ooze_myr(&self, t: usize, age_myr: f64) -> f64 {
        let top = age_myr.min(self.ccd_age_myr());
        if !(top > 0.0) {
            return 0.0;
        }
        let (from, to) = self.set.calcifiers_ma;
        let born_ma = self.ma_mid(t) + age_myr;
        let n = 64usize;
        let dx = top / n as f64;
        (0..n)
            .map(|i| {
                let ma = born_ma - (i as f64 + 0.5) * dx;
                ((from - ma) / (from - to).max(1.0e-9)).clamp(0.0, 1.0) * dx
            })
            .sum()
    }

    /// The epoch's terrigenous debris on the sea columns (the clastic beds the epoch laid above the crust), poured into one layer with its
    /// thickness on a column: the composition of the pelagic clay. GLOSS is 76 wt% terrigenous and like the upper continental crust
    /// (Plank & Langmuir 1998); the realm's debris is its continents' weathered rock. `None` where the epoch laid none.
    fn pelagic_clay_ref(&self, t: usize, crust_beds: &[usize]) -> R<Option<(Layer, f64)>> {
        let area = self.area_m2();
        let mut acc: Option<Layer> = None;
        for (c, col) in self.cols.iter().enumerate() {
            if col.crust != Crust::Ocean || self.height[t][col.cell] > 0 || col.beds.len() <= crust_beds[c] {
                continue;
            }
            for b in &col.beds[crust_beds[c]..] {
                if b.kind != Kind::Clastic || b.born != t {
                    continue;
                }
                match acc.as_mut() {
                    Some(a) => absorb(a, &b.layer)?,
                    None => acc = Some(b.layer.clone()),
                }
            }
        }
        // THE MIXED BED: the debris of every ocean column poured into one layer, whose composition is every floor column's red clay: its glass is held to the rule of
        // `drop_trace_glass` as the mix now stands (N = 16: 16 sea beds of the last epoch at 4.8e-7 of their mass, under `trace_glass_share`, though no slab's glass was)
        if let Some(a) = acc.as_mut() {
            mixed_bed(a, self.set.trace_glass_share)?;
        }
        Ok(acc.and_then(|l| {
            let th = island::thickness_m(&l, area);
            (th > 0.0).then_some((l, th))
        }))
    }

    /// The PELAGIC cover of a floor of age `age_myr` that reaches the map or the trench in epoch `t`, bottom first, each layer on one column's
    /// area: calcite ooze (the years the floor lay above the CCD at the calcifiers' rate, `ooze_myr`) under red clay (the whole age at
    /// `pelagic_clay_m_myr`, in the epoch's debris composition). The pile of the floor keeps `room_m` of it at most (both layers
    /// scaled alike); a cover under a metre is not a bed. The moles are the planet's, not the realm's: the caller debits `brought`.
    fn pelagic_layers(&self, t: usize, age_myr: f64, room_m: f64) -> R<Vec<(Layer, Kind)>> {
        let area = self.area_m2();
        let mut layers: Vec<(Layer, Kind)> = Vec::new();
        let n_ooze = round(self.set.pelagic_ooze_mol_km2_myr * self.set.column_km2 * self.ooze_myr(t, age_myr)) as i64;
        if n_ooze > 0 {
            let mut l = Layer::new(Origin::Precipitated, self.age_ka(t)).with_texture(self.set.shelf_porosity_pm, 8);
            l.add(Phase::Calcite, n_ooze).map_err(err("pelagic ooze"))?;
            layers.push((l, Kind::Carbonate));
        }
        if let Some((r, r_th)) = &self.pelagic_ref {
            let th = self.set.pelagic_clay_m_myr * age_myr;
            if th > 0.0 {
                layers.push((scaled(r, th / r_th, 0)?, Kind::Clastic));
            }
        }
        let total: f64 = layers.iter().map(|(l, _)| island::thickness_m(l, area)).sum();
        if !(total > 0.0) {
            return Ok(Vec::new());
        }
        let k = (room_m / total).min(1.0);
        if !(total * k >= 1.0) {
            return Ok(Vec::new());
        }
        if k < 1.0 {
            layers = layers.into_iter().map(|(l, kind)| Ok((scaled(&l, k, 0)?, kind))).collect::<R<Vec<_>>>()?;
        }
        Ok(layers)
    }

    /// `bring_sediment` with the pelagic cover: every floor column that is not a ridge carries the pelagic rain of its whole age (the realm
    /// lays none of it itself: its own deposit is the rivers' and the shelf's), under this epoch's deposit.
    fn bring_pelagic(&mut self, t: usize, crust_beds: &[usize], row: &mut EpochRow) -> R<()> {
        let area = self.area_m2();
        let cap = self.set.sea_pile_max_m;
        for c in 0..self.cols.len() {
            let Some(fl) = self.floor[t][c] else { continue };
            if fl.ridge {
                continue;
            }
            let nb0 = crust_beds[c];
            if self.cols[c].beds.len() < nb0 {
                continue;
            }
            let room = (cap - self.pile_m(c)).max(0.0);
            let mut new: Vec<Bed> = Vec::new();
            for (layer, kind) in self.pelagic_layers(t, fl.age_myr, room)? {
                if layer.elements_wide().map_err(err("a floor's pelagic cover"))?.iter().all(|&n| n == 0) {
                    continue;
                }
                new.push(Bed { layer, kind, born: t, meta: None, no_assemblage: None });
            }
            for b in &new {
                let w = b.layer.elements_wide().map_err(err("a floor's pelagic cover"))?;
                for k in 0..N_EL {
                    self.brought[k] -= w[k];
                }
                row.floor.brought_beds += 1;
                row.floor.brought_m += island::thickness_m(&b.layer, area);
                row.floor.brought_mol += w.iter().sum::<i128>();
                row.floor.brought_c_mol += w[el(El::C)];
                row.floor.brought_h2o_mol += w[el(El::H)] / 2;
            }
            self.cols[c].beds.splice(nb0..nb0, new);
        }
        Ok(())
    }

    /// The sediment the arriving floors carried onto the map (THE FLOOR). A floor of age `a` at the end
    /// of the epoch has been on the sea bed `a` Myr; this epoch's own sediment (the debris the rivers laid,
    /// what the shelf grew) is laid on it by the epoch's run, so what it carried before is the
    /// `a - epoch` Myr (none if it is younger). The rate is the realm's own for the column (its setting:
    /// where it lies against the river mouths and the coast): the epoch's deposit on the column
    /// per Myr, taken as the rate of the floor's life before it (steady supply), so the sediment
    /// carried is the epoch's deposit times (a - epoch) / epoch, in the same beds in the same order
    /// (the older under the younger), as whole moles, capped where the pile reaches `sea_pile_max_m`.
    /// A column the epoch's rivers laid nothing on carries none (no ooze: a world before life has no
    /// pelagic rain of shells; the rain of fine debris from the rivers is the clastic beds). The moles come
    /// from the planet's account (`Realm::brought`, the beyond the map), as the debris came from the
    /// land beyond it.
    fn bring_sediment(&mut self, t: usize, crust_beds: &[usize], row: &mut EpochRow) -> R<()> {
        if self.set.pelagic_cover {
            return self.bring_pelagic(t, crust_beds, row);
        }
        let area = self.area_m2();
        let t_e_myr = self.set.epoch_years * 1.0e-6;
        let cap = self.set.sea_pile_max_m;
        for c in 0..self.cols.len() {
            let Some(fl) = self.floor[t][c] else { continue };
            if fl.ridge {
                continue;
            }
            let before_myr = (fl.age_myr - t_e_myr).max(0.0);
            let nb0 = crust_beds[c];
            if before_myr <= 0.0 || self.cols[c].beds.len() <= nb0 {
                continue;
            }
            let th_dep: f64 = self.cols[c].beds[nb0..].iter().map(|b| island::thickness_m(&b.layer, area)).sum();
            if !(th_dep > 0.0) {
                continue;
            }
            let room = (cap - self.pile_m(c)).max(0.0);
            let f = (before_myr / t_e_myr).min(room / th_dep);
            // judgment: a cover under a metre is not a bed: a column at the pile's cap carries none
            if !(f * th_dep >= 1.0) {
                continue;
            }
            let extra_ka = (0.5 * before_myr * 1000.0) as u32;
            let mut new: Vec<Bed> = Vec::new();
            for b in &self.cols[c].beds[nb0..] {
                let l = scaled(&b.layer, f, extra_ka)?;
                if l.elements_wide().map_err(err("a floor's sediment"))?.iter().all(|&n| n == 0) {
                    continue;
                }
                new.push(Bed { layer: l, kind: b.kind, born: t, meta: None, no_assemblage: None });
            }
            for b in &new {
                let w = b.layer.elements_wide().map_err(err("a floor's sediment"))?;
                for k in 0..N_EL {
                    self.brought[k] -= w[k];
                }
                row.floor.brought_beds += 1;
                row.floor.brought_m += island::thickness_m(&b.layer, area);
                row.floor.brought_mol += w.iter().sum::<i128>();
                row.floor.brought_c_mol += w[el(El::C)];
                row.floor.brought_h2o_mol += w[el(El::H)] / 2;
            }
            self.cols[c].beds.splice(nb0..nb0, new);
        }
        Ok(())
    }

    /// What the arcs of epoch `t` run on (THE ARC'S SLAB). The slab took `supply` down per km of the map's trench in the
    /// epoch before (the slab reaches the arc's 110 km in a few Myr, the epoch is 20: the epoch before is the one step
    /// the order of an epoch's play allows); it gives the wedge `ARC_WATER_SHARE` of the water, the arc `ARC_SLAB_SHARE`
    /// of the carbon (`planet::ARC_SLAB_SHARE`, the planet's own); the wedge's bulk water is that flux over the mantle that
    /// passes the slab (`arc::bulk_water`: descent rate x the fluxed layer), the melt is Katz's wet melt at it
    /// (`arc::arc_parcel`; none where it gave no water). Neither takes more than the slab account holds (the
    /// account never goes under: there is no top-up from the planet's slab).
    fn arc_feed_for(&self, t: usize) -> R<ArcFeed> {
        let v = self.convergence_mm_yr(t);
        let t_e_myr = self.set.epoch_years * 1.0e-6;
        let arcs: Vec<usize> = (0..self.cols.len()).filter(|&c| self.cols[c].history[t] == Site::Arc).collect();
        let inv_zone: f64 = arcs.iter().map(|&c| 1.0 / f64::from(self.world.zone[t][self.cols[c].cell]).max(1.0)).sum();
        // the water, Tg/Myr/m of trench: moles per km per epoch -> grams -> Tg, per Myr, per m
        let slab_in = self.supply.h2o_per_km * M_H2O / 1.0e12 / t_e_myr / 1000.0;
        let mut wedge = slab_in * ARC_WATER_SHARE;
        // the arcs' draw of water is the wedge's bulk water over the mantle all the arcs pass (sample moles)
        let mantle_g = v * arc::H_FLUXED_KM * t_e_myr * inv_zone * 1.0e9 * arc::RHO_MANTLE * 1000.0;
        let draw = arc::bulk_water(wedge, v, arc::H_FLUXED_KM) * mantle_g / M_H2O;
        let held_w = (self.slab[el(El::H)] as f64 / 2.0).max(0.0);
        if draw > held_w && draw > 0.0 {
            wedge *= held_w / draw;
        }
        let x_bulk = arc::bulk_water(wedge, v, arc::H_FLUXED_KM);
        let tpl = if wedge > 0.0 && !arcs.is_empty() {
            let t_p = self.tects[t].t_p_c;
            let wedge_src = quench::glass_oxides(&self.ridge_t[t].pit.res).anhydrous();
            let wedge_ppm = if self.trace_src.is_empty() { Vec::new() } else { source_ppm_of(&self.ridge_t[t].pit.res) };
            arc_template(&self.spec.mantle, &self.trace_src, &wedge_src, &wedge_ppm, t_p, wedge, v)?
        } else {
            None
        };
        // the carbon: the arcs' share of what went down, each column 1 / zone km of trench (map moles per km of trench)
        let mut slab_km_mol = planet::ARC_SLAB_SHARE * self.supply.c_per_km;
        let request = slab_km_mol * inv_zone;
        let held_c = (self.slab[el(El::C)] as f64).max(0.0);
        if request > held_c && request > 0.0 {
            slab_km_mol *= held_c / request;
        }
        Ok(ArcFeed { tpl, v_km_myr: v, slab_km_mol, slab_in_flux: slab_in, wedge_flux: wedge, x_bulk_wt: 100.0 * x_bulk })
    }

    /// THE RIDER. The rivers lay the epoch's whole delivery on a turnover column, but the floor under it at the epoch's end has
    /// been there `age` Myr of the epoch's twenty: the rest of the delivery landed on floor that has since moved on. A turnover column
    /// keeps `min(age, epoch) / epoch` of the epoch's deposit (every bed above its crust: clastic, carbonate); the remainder
    /// rides with the plate, whole moles, to the planet's slab where the plate subducts on the map (`Realm::slab`, with the
    /// subducted sediment), else off the map to the planet's store (`Realm::gone`). A floor of 20 Myr or more keeps all of it; the ridge
    /// strip has no cover and the continents' columns are not turnover columns. Call it after `subduct_flux` (the incoming floor's
    /// cover is the realm's rate on the plate: the whole delivery per Myr) and before `bring_sediment` (which adds only to floors older
    /// than the epoch, which have kept all they were given).
    fn ride_with_plate(&mut self, t: usize, crust_beds: &[usize], row: &mut EpochRow) -> R<()> {
        let t_e_myr = self.set.epoch_years * 1.0e-6;
        let area = self.area_m2();
        for c in 0..self.cols.len() {
            let Some(fl) = self.floor[t][c] else { continue };
            let nb0 = crust_beds[c];
            if fl.ridge || self.cols[c].beds.len() <= nb0 || self.height[t][self.cols[c].cell] > 0 {
                continue;
            }
            let share = (fl.age_myr / t_e_myr).min(1.0);
            let delivered: f64 = self.cols[c].beds[nb0..].iter().map(|b| island::thickness_m(&b.layer, area)).sum();
            if share >= 1.0 {
                row.floor.cover.push((c, delivered, delivered));
                row.floor.delivered_m += delivered;
                row.floor.kept_m += delivered;
                continue;
            }
            let mut rider = [0i128; N_EL];
            let mut kept: Vec<Bed> = Vec::new();
            for mut b in self.cols[c].beds.drain(nb0..).collect::<Vec<Bed>>() {
                let part = carve(&mut b.layer, 1.0 - share);
                let w = part.elements_wide().map_err(err("the rider"))?;
                for k in 0..N_EL {
                    rider[k] += w[k];
                }
                if b.layer.elements_wide().map_err(err("the kept cover"))?.iter().any(|&n| n != 0) {
                    kept.push(b);
                }
            }
            let kept_m: f64 = kept.iter().map(|b| island::thickness_m(&b.layer, area)).sum();
            self.cols[c].beds.extend(kept);
            let sub = fl.lot == Lot::Subducts;
            let to = if sub { &mut self.slab } else { &mut self.gone };
            for k in 0..N_EL {
                to[k] += rider[k];
            }
            let fr = &mut row.floor;
            let (all, c_mol, h2o) = (rider.iter().sum::<i128>(), rider[el(El::C)], rider[el(El::H)] / 2);
            for k in 0..N_EL {
                if sub {
                    fr.subducted_el[k] += rider[k];
                } else {
                    fr.offmap_el[k] += rider[k];
                }
            }
            if sub {
                fr.subducted_mol += all;
                fr.subducted_c_mol += c_mol;
                fr.subducted_h2o_mol += h2o;
                fr.rider_subducted_mol += all;
                fr.rider_subducted_c_mol += c_mol;
                fr.rider_subducted_h2o_mol += h2o;
            } else {
                fr.offmap_mol += all;
                fr.offmap_c_mol += c_mol;
                fr.offmap_h2o_mol += h2o;
            }
            fr.rider_mol += all;
            fr.rider_c_mol += c_mol;
            fr.rider_h2o_mol += h2o;
            fr.delivered_m += delivered;
            fr.kept_m += kept_m;
            fr.cover.push((c, delivered, kept_m));
        }
        Ok(())
    }

    /// THE FLUX (v1.5b). Subduction in an epoch is the FLUX through the map's trenches: area = trench
    /// length x the planet's convergence rate (`Tectonics::convergence_mm_yr`, km/Myr) x the epoch, times
    /// the pile per area of the floor that reaches the trench. The columns of the down-going plate are the
    /// first part of it (their old piles went under at the start, `send_pile`); the rest of the area is
    /// floor that arrives from the planet beyond the map and goes into the slab in the epoch: its moles
    /// come from the planet's account (`Realm::brought`, negative) and go to `Realm::slab`, exactly.
    /// The pile of that floor, per area, by `bring_sediment`'s rule:
    ///  * the crust: this epoch's ridge crust (the plate's turned-over columns' crust beds, the ridge
    ///    parcel of the epoch's T_P), per area;
    ///  * the sediment, where the plate's ridge is OFF the map (where it is on the map the floor that reaches the trench is the
    ///    map's own and its cover is the riders, `ride_with_plate`: none is brought): the epoch's own deposit on the plate's open
    ///    floor (what the rivers laid, per area, the
    ///    realm's own rate for the plate) per Myr, over the age the floor has when it reaches the trench:
    ///    deposit x age / epoch (the part of the epoch it is in the map and the part before it), the
    ///    pile capped at `sea_pile_max_m`. That age is the distance of the floor at the trench from the plate's
    ///    own ridge over the half rate where the ridge is on the map (`Trench::ridge_km`), else the mean of
    ///    the planet's triangular distribution, tau_m / 3 (plate-cooling.md: "subduction affects all ages with
    ///    the same probability", so the floor at a trench has the sea floor's own ages).
    /// Call it before `bring_sediment` (the deposit beds are those above `crust_beds`).
    fn subduct_flux(&mut self, t: usize, crust_beds: &[usize], row: &mut EpochRow) -> R<()> {
        let t_e_myr = self.set.epoch_years * 1.0e-6;
        let conv = self.convergence_mm_yr(t);
        row.floor.convergence_km_myr = conv;
        let area = self.area_m2();
        let area_col = area;
        let cap = self.set.sea_pile_max_m;
        let (mut pile_area, mut sed_area, mut age_area) = (0.0f64, 0.0f64, 0.0f64);
        for tr in self.world.trenches_at(t) {
            let a_flux = tr.km * conv * t_e_myr;
            row.floor.flux_area_km2 += a_flux;
            let cols: Vec<usize> = (0..self.cols.len()).filter(|&c| self.floor[t][c].is_some() && self.cols[c].plate == tr.plate).collect();
            if cols.is_empty() {
                continue;
            }
            // what the plate's columns stand for went under at the start of the epoch
            let a_snap = cols.len() as f64 * self.set.column_km2 * self.map_scale;
            let a_new = (a_flux - a_snap).max(0.0);
            if a_new <= 0.0 {
                continue;
            }
            let sample_km2 = a_new / self.map_scale;
            let a_tr = match tr.ridge_km {
                Some(d) => (d / self.half_rate_km_myr(t)).min(self.tects[t].tau_m_myr),
                None => self.tects[t].tau_m_myr / 3.0,
            };
            let thick = |b: &Bed| island::thickness_m(&b.layer, area);
            // the representative floor: the plate's columns under the sea (a ridge column the geology holds above
            // the sea has been denuded, its crust is not a floor's)
            let cols: Vec<usize> = cols.into_iter().filter(|&c| self.height[t][self.cols[c].cell] <= 0 && self.cols[c].beds.len() >= crust_beds[c]).collect();
            if cols.is_empty() {
                continue;
            }
            let n_c = cols.len() as f64;
            let open: Vec<usize> = cols.iter().copied().filter(|&c| !self.floor[t][c].is_some_and(|f| f.ridge)).collect();
            let crust_th = cols.iter().map(|&c| self.cols[c].beds[..crust_beds[c]].iter().map(thick).sum::<f64>()).sum::<f64>() / n_c;
            let dep_th = if open.is_empty() { 0.0 } else { open.iter().map(|&c| self.cols[c].beds[crust_beds[c]..].iter().map(thick).sum::<f64>()).sum::<f64>() / open.len() as f64 };
            // Where the plate's ridge is ON the map the floor that reaches the trench is the floor of the map, and the
            // sediment it carries is what landed on it here: the riders (`ride_with_plate`), already in the slab. The planet
            // brings no cover for it (that would count them twice). Only where the ridge is off the map does the floor
            // arrive with the cover its age laid elsewhere.
            let cover = tr.ridge_km.is_none();
            // The pelagic cover (`pelagic_layers`) of a floor of the age it has at the trench, else v1.5's: the realm's own deposit x age
            let mut pelagic: Vec<(Layer, Kind)> = Vec::new();
            let sed_th = if cover && self.set.pelagic_cover {
                pelagic = self.pelagic_layers(t, a_tr, (cap - crust_th).max(0.0))?;
                pelagic.iter().map(|(l, _)| island::thickness_m(l, area_col)).sum::<f64>()
            } else if cover {
                (dep_th * a_tr / t_e_myr).min((cap - crust_th).max(0.0))
            } else {
                0.0
            };
            let mut parts: Vec<(Layer, f64, bool)> = Vec::new();
            for &c in &cols {
                let f = sample_km2 / (n_c * self.set.column_km2);
                for b in &self.cols[c].beds[..crust_beds[c]] {
                    parts.push((b.layer.clone(), f, false));
                }
            }
            for (l, _) in &pelagic {
                parts.push((l.clone(), sample_km2 / self.set.column_km2, true));
            }
            if !self.set.pelagic_cover && dep_th > 0.0 && sed_th > 0.0 {
                for &c in &open {
                    let f = sample_km2 / (open.len() as f64 * self.set.column_km2) * sed_th / dep_th;
                    for b in &self.cols[c].beds[crust_beds[c]..] {
                        parts.push((b.layer.clone(), f, true));
                    }
                }
            }
            // THE ALTERED CRUST of the arriving floor: what its crust holds of bound water and carbon already (the melt's)
            let (mut have_h, mut have_c) = (0.0f64, 0.0f64);
            if self.set.hydrate_crust {
                for (l, f, is_cover) in &parts {
                    if !*is_cover {
                        let w = l.elements_wide().map_err(err("the arriving crust"))?;
                        have_h += *f * w[el(El::H)] as f64;
                        have_c += *f * w[el(El::C)] as f64;
                    }
                }
            }
            for (l, f, is_cover) in parts {
                let n = (f / FLUX_CHUNK).ceil().max(1.0) as usize;
                for _ in 0..n {
                    let sl = scaled(&l, f / n as f64, 0)?;
                    let w = sl.elements_wide().map_err(err("the arriving floor"))?;
                    let all: i128 = w.iter().sum();
                    for k in 0..N_EL {
                        self.brought[k] -= w[k];
                        self.slab[k] += w[k];
                        row.floor.subducted_el[k] += w[k];
                    }
                    let (fr, c_mol, h2o) = (&mut row.floor, w[el(El::C)], w[el(El::H)] / 2);
                    fr.subducted_mol += all;
                    fr.subducted_c_mol += c_mol;
                    fr.subducted_h2o_mol += h2o;
                    fr.brought_mol += all;
                    fr.brought_c_mol += c_mol;
                    fr.brought_h2o_mol += h2o;
                    fr.arrived_mol += all;
                    fr.arrived_c_mol += c_mol;
                    fr.arrived_h2o_mol += h2o;
                    if is_cover {
                        fr.arrived_cover_mol += all;
                    }
                }
            }
            // ... and the sea water it took up by the age it has at the trench (the sea pays it, not the planet's account)
            if self.set.hydrate_crust {
                let (n_w, n_c) = self.altered_mol(a_tr, crust_th, sample_km2 * 1.0e6, round(have_h / 2.0) as i128, round(have_c) as i128);
                if n_w > 0 || n_c > 0 {
                    let v = self.altered_pay(n_w, n_c);
                    let all: i128 = v.iter().sum();
                    for k in 0..N_EL {
                        self.slab[k] += v[k];
                        row.floor.subducted_el[k] += v[k];
                    }
                    let fr = &mut row.floor;
                    fr.subducted_mol += all;
                    fr.subducted_c_mol += n_c;
                    fr.subducted_h2o_mol += n_w;
                    fr.arrived_alt_h2o_mol += n_w;
                    fr.arrived_alt_c_mol += n_c;
                }
            }
            row.floor.subducted_area_km2 += a_new;
            row.floor.arrived_area_km2 += a_new;
            pile_area += (crust_th + sed_th) * a_new;
            sed_area += sed_th * a_new;
            age_area += a_tr * a_new;
        }
        if row.floor.arrived_area_km2 > 0.0 {
            row.floor.arrived_pile_m = pile_area / row.floor.arrived_area_km2;
            row.floor.arrived_sediment_m = sed_area / row.floor.arrived_area_km2;
            row.floor.arrived_age_myr = age_area / row.floor.arrived_area_km2;
        }
        Ok(())
    }

    // --- the sea and the air ---

    /// The regional sea trades water with the open ocean: of a window's
    /// lumped changes the box keeps the share a continuous inflow would leave
    /// after `sea_mix_years` of relaxation to the reference seawater (`island`'s
    /// `mix_sea`); what it had at the start relaxes by e^(-dt/tau). The
    /// difference goes to the open ocean's account (`ocean`), every element but carbon
    /// (carbon follows the air, `relax_sea`), and but the oxygen that is the carbon's
    /// (`carbon_oxygen`): carried with it, not mixed, so that `relax_sea` sends it to the
    /// air with its CO2. The land's rivers bring the sea three O for every C of bicarbonate;
    /// with the carbon kept for the air and its O mixed away, `relax_sea` paid the CO2's O
    /// from the sea's water, and a realm on land (the v19 record of seed 22: 2.75e14 mol of
    /// carbon in its second epoch) drove the sea's O under zero (12-06, GLOBE LAND v19).
    fn mix_sea(&mut self, dt: f64, start: &[i64; N_EL]) {
        let tau = self.set.sea_mix_years;
        let e = libm::exp(-dt / tau);
        let g = tau / dt * (1.0 - e);
        let (t0, t1) = (Self::carbon_oxygen(start, &self.sea_ref) as f64, Self::carbon_oxygen(&self.sea, &self.sea_ref) as f64);
        for i in 0..N_EL {
            if i == el(El::C) {
                continue;
            }
            let o = if i == el(El::O) { (t0, t1) } else { (0.0, 0.0) };
            let (r, s0, now) = (self.sea_ref[i] as f64, start[i] as f64 - o.0, self.sea[i] as f64 - o.1);
            let new = round(r + (s0 - r) * e + (now - s0) * g).max(0.0) as i64 + o.1 as i64;
            self.ocean[i] += self.sea[i] as i128 - new as i128;
            self.sea[i] = new;
        }
    }

    /// The reference seawater the regional sea relaxes to (`sea_ref`), per element: for the tests
    /// that read the sea's account against it.
    pub fn reference_sea(&self) -> &[i64; N_EL] {
        &self.sea_ref
    }

    /// The sea's oxygen that is its carbon's: twice the sea's carbon over the reference's,
    /// the O of the CO2 `relax_sea` sends to the air.
    fn carbon_oxygen(sea: &[i64; N_EL], sea_ref: &[i64; N_EL]) -> i64 {
        2 * (sea[el(El::C)] - sea_ref[el(El::C)]).max(0)
    }

    /// The sea's CO2 relaxed to the air's pressure at fixed alkalinity, by
    /// trading CO2 with the air.
    fn relax_sea(&mut self) -> R<()> {
        let w = deposit::read_sea(&self.sea).map_err(err("read the sea"))?;
        let t = self.carbon.th.surface_k();
        let p_target = self.carbon.th.p_co2_bar() / 1.01325;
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
        self.air[el(El::C)] -= d;
        self.air[el(El::O)] -= 2 * d;
        Ok(())
    }

    pub fn sea_row(&self) -> island::SeaRow {
        let w = match deposit::read_sea(&self.sea) {
            Ok(w) => w,
            Err(_) => return island::SeaRow::default(),
        };
        let per = |e: El| self.sea[el(e)] as f64 / w.kg * 1000.0;
        let t = self.carbon.th.surface_k();
        let c = sea::speciate(w.dic, w.ta, t, w.s);
        let ca = deposit::omega_of(&w, Polymorph::Calcite, t).unwrap_or(f64::NAN);
        let ar = deposit::omega_of(&w, Polymorph::Aragonite, t).unwrap_or(f64::NAN);
        island::SeaRow {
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

    // --- the book ---

    // --- the book ---

    /// The whole book: mantle store, the residue the melts left, every bed of
    /// every column, the sea, the air's account, the planet's store of what
    /// left the map and the planet's slab account.
    pub fn book(&self) -> R<Book> {
        let mut b = Book::default();
        for i in 0..N_EL {
            b.el[i] = self.mantle[i] + self.deep[i] + self.sea[i] as i128 + self.air[i] + self.ocean[i] + self.gone[i] + self.slab[i] + self.brought[i] + self.interior[i] + self.lower_crust[i];
        }
        for c in &self.cols {
            for i in 0..N_EL {
                b.el[i] += c.pan[i] + c.ore[i] + c.alt[i];
            }
            // the water in the pores of the saturated rock (THE GROUND WATER)
            b.el[el(El::H)] += 2 * c.ground_mol;
            b.el[el(El::O)] += c.ground_mol;
            for &(salt, n) in &c.minerals {
                for (e, k) in salt.elements() {
                    b.el[el(e)] += i128::from(k) * i128::from(n);
                }
            }
            for bed in &c.beds {
                let w = bed.layer.elements_wide().map_err(err("layer"))?;
                for i in 0..N_EL {
                    b.el[i] += w[i];
                }
            }
        }
        Ok(b)
    }

    /// REALM BOOKS: every reservoir's moles of every element (`BOOK_RES`), the book split by where the moles stand (with the beds held
    /// for an epoch's last window, `late`, which the book counts once they are laid).
    pub fn res_snap(&self) -> R<ResBook> {
        let mut s: ResBook = [[0; N_EL]; N_RES];
        for i in 0..N_EL {
            s[0][i] = self.mantle[i];
            s[1][i] = self.deep[i];
            s[2][i] = i128::from(self.sea[i]);
            s[3][i] = self.air[i];
            s[4][i] = self.ocean[i];
            s[5][i] = self.gone[i];
            s[6][i] = self.slab[i];
            s[7][i] = self.brought[i];
            s[8][i] = self.interior[i];
            s[9][i] = self.lower_crust[i];
        }
        for (c, col) in self.cols.iter().enumerate() {
            for i in 0..N_EL {
                s[11][i] += col.pan[i];
                s[12][i] += col.ore[i];
                s[13][i] += col.alt[i];
            }
            s[14][el(El::H)] += 2 * col.ground_mol;
            s[14][el(El::O)] += col.ground_mol;
            for &(salt, n) in &col.minerals {
                for (e, k) in salt.elements() {
                    s[15][el(e)] += i128::from(k) * i128::from(n);
                }
            }
            for bed in &col.beds {
                let w = bed.layer.elements_wide().map_err(err("layer"))?;
                for i in 0..N_EL {
                    s[10][i] += w[i];
                }
            }
            for bed in &self.late_beds[c] {
                let w = bed.layer.elements_wide().map_err(err("layer"))?;
                for i in 0..N_EL {
                    s[16][i] += w[i];
                }
            }
        }
        Ok(s)
    }

    // --- the land ---

    /// The sea columns that can take debris this epoch: those under the sea
    /// that are not a ridge (a ridge's crust has no cover: the plate carries
    /// it off).
    fn sea_cols(&self, t: usize) -> Vec<usize> {
        (0..self.cols.len()).filter(|&c| self.height[t][self.cols[c].cell] <= 0 && self.cols[c].history[t] != Site::Ridge).collect()
    }

    /// The climate the land weathers in: the year of the realm's latitude
    /// (`land_zone`: the share of it above freezing, the mean of that season,
    /// the mean of the frozen one) with the planet's air and the epoch's
    /// runoff; without the zones, the planet's global mean as one steady
    /// temperature.
    fn land_climate(&self, runoff: f64) -> Climate {
        let base = Climate::of_thermostat(&self.carbon.th, runoff, self.set.soil_excess_atm);
        match &self.land_zone {
            Some(c) => Climate::seasonal(c.warm_frac, c.warm_mean_k, c.cold_mean_k, runoff, base.p_co2_atm),
            None => base,
        }
    }

    /// THE ZONES of the epoch: the planet's global mean `t_k` (the thermostat's,
    /// under the epoch's starlight `light`) spread over latitude and season, and
    /// the year of the realm's latitude read from them (land). The realm's land
    /// share of the planet is Earth's (`land_rel`).
    fn set_land_zone(&mut self, light: f64, t_k: f64, row: &mut EpochRow) {
        self.land_zone = None;
        row.zone_ok = false;
        if !self.set.zones {
            return;
        }
        let land = (zones::EARTH_LAND_SHARE * self.set.land_rel).clamp(0.01, 0.99);
        let params = zones::Params { land: zones::Land::Uniform(land), ..zones::Params::default() };
        let Ok(z) = zones::Zones::solve(&self.orbit, light, t_k, &params) else { return };
        // ONE HISTORY: the realm's parcel's latitude on the globe over the epoch
        let lat = match self.world.globe_epoch(row.t) {
            Some(e) => e.lat_deg,
            None => self.set.zone_latitude_deg.unwrap_or_else(|| z.mean_latitude_deg()),
        };
        let c = z.column(lat, zones::Surface::Land);
        let clim = Climate::seasonal(c.warm_frac, c.warm_mean_k, c.cold_mean_k, 1.0, 0.0);
        row.zone_ok = true;
        row.zone_lat_deg = lat;
        row.zone_land_annual_k = c.annual_k;
        row.zone_warm_frac = c.warm_frac;
        row.zone_warm_k = c.warm_mean_k;
        row.zone_cold_k = c.cold_mean_k;
        row.zone_wet_share = clim.wet_share();
        row.zone_ice_line_deg = z.isotherm_deg(zones::ICE_LINE_C, zones::Surface::Mean).unwrap_or(-1.0);
        row.zone_land_above_freezing = z.land_above_freezing();
        row.zone_a_offset_w_m2 = z.a_offset_w_m2;
        self.land_zone = Some(c);
    }

    /// The job of denuding a land column over the epoch: its pile, as the
    /// layers `denude` takes (the top last), under the planet's climate and
    /// the epoch's runoff, down the column's relief path.
    fn land_job(&self, c: usize, t: usize, runoff: f64) -> R<Option<LandJob>> {
        let col = &self.cols[c];
        let late = &self.late_beds[c];
        if col.beds.is_empty() && late.is_empty() {
            return Ok(None);
        }
        // THE PRESENT'S CLOCK: a column whose plume lava is held for the epoch's last window has its land step cut where the window starts,
        // and the held beds are laid on the stack there
        let cut = self.late_cut(c);
        let path = self.iso_path_cut(c, t, cut.filter(|_| !late.is_empty()));
        let mut layers: Vec<Layer> = col.beds.iter().map(|b| b.layer.clone()).collect();
        // The cuts of every window, a dry strip (nothing is weathered; the moles are kept).
        let dry = Climate::steady(0.0, 0.0, 0.0);
        let mut windows = Vec::with_capacity(path.years.len());
        let mut late_at = None;
        let mut cut_slack_m = 0.0;
        for k in 0..path.years.len() {
            if !late.is_empty() && (path.late_from == Some(k) || (path.late_from.is_none() && k == 0)) {
                late_at = Some(layers.len());
                layers.extend(late.iter().map(|b| b.layer.clone()));
            }
            let d = denude::denude_at_rate(&mut layers, self.area_m2(), path.years[k], &dry, path.e_win_m_yr[k], None, &self.set.denude).map_err(err("the cut of a window"))?;
            cut_slack_m += d.cut_slack_m;
            windows.push(d.eroded);
        }
        Ok(Some(LandJob {
            c,
            layers,
            late_at,
            windows,
            cut_slack_m,
            climate: self.land_climate(runoff),
            relief: f64::from(self.relief[t][c]),
            path,
            glass_si0: col.beds.iter().chain(late.iter()).map(|b| glass_si(&b.layer)).sum(),
            out: None,
        }))
    }

    /// The step of the epoch's land step at which the column's held lava is laid (THE PRESENT'S CLOCK): where the window the lava was laid in
    /// starts, `None` for a column that holds none.
    fn late_cut(&self, c: usize) -> Option<usize> {
        let y = self.tube_window_yr[c];
        if !(y > 0.0) {
            return None;
        }
        let n = self.set.iso_steps;
        let k = n.checked_sub(round(y * n as f64 / self.set.epoch_years) as usize)?;
        (k >= 1 && k < n).then_some(k)
    }

    /// Where the stack of a land column runs out: give it the rock the epoch's
    /// denudation will take from below (EXHUMATION), as basement at the bottom
    /// of the pile, from the mantle store, no CO2 to the air, until the pile is
    /// as thick as the epoch strips (and a little over: the pile is measured
    /// by molar volumes and the template's crust by a density).
    fn top_up(&mut self, c: usize, t: usize, need_m: f64, row: &mut EpochRow) -> R<()> {
        let area = self.area_m2();
        let mut laid = 0.0;
        let kg0 = if self.set.physics() { self.pile_hm(c).1 } else { 0.0 };
        for _ in 0..6 {
            let short = need_m - self.pile_m(c);
            if !(short > 0.5) {
                break;
            }
            let ev = Event {
                tpl: Tpl::Arc,
                f: crust_f(&self.arc_t[t], 1.05 * short, area, self.set.rho_crust),
                kind: EvKind::Basement,
                pre: true,
                keep: true,
                bottom: true,
                slab_mol: 0,
                axis_m: None,
            };
            let before = self.pile_m(c);
            self.lay(c, t, &ev, row)?;
            laid += self.pile_m(c) - before;
        }
        if laid > 0.0 {
            row.below_m += laid;
            row.below_cols += 1;
            self.cols[c].below_m += laid;
            if self.set.physics() {
                self.cols[c].below_kg_m2 += self.pile_hm(c).1 - kg0;
            }
        }
        Ok(())
    }

    /// The sea columns in the order a river that enters the sea at `sea_cell`
    /// fills them (THE DRAINAGE): the nearest to its mouth first (the squared
    /// distance of the column's cell from the mouth's sea cell, the lower
    /// column first among equals), a full one spilling its load to the next
    /// nearest, coast and offshore alike.
    pub fn mouth_order(&self, sea_cols: &[usize], sea_cell: u32) -> Vec<usize> {
        let (mx, my) = ((sea_cell as i32) % W, (sea_cell as i32) / W);
        let mut o = sea_cols.to_vec();
        o.sort_by_key(|&s| {
            let (sx, sy) = self.cols[s].at;
            ((sx - mx).pow(2) + (sy - my).pow(2), s)
        });
        o
    }

    /// The runoff a land column sees in epoch `t`, m/yr: the epoch's sky (the
    /// same for every column: v1.2 has no rain map).
    pub fn runoff_of(&self, _c: usize, t: usize) -> f64 {
        self.set.runoff_m_per_yr[match self.world.skies[t] {
            Sky::Humid => 0,
            Sky::Arid => 1,
            Sky::Mild => 2,
        }]
    }

    /// Lay the debris of a river that enters the sea at `sea_cell` (THE
    /// DRAINAGE), the first stripped first: on the sea column nearest the mouth
    /// that has room under `sea_pile_max_m` (`ld.pile` is each column's pile
    /// now), a column that cannot hold a slab taking the part that fits and the
    /// rest going on to the next nearest the mouth; what no sea column holds
    /// goes to the planet's store. Every load is logged (`deposits`) with how
    /// far down the mouth's order of columns it went.
    fn lay_at_mouth(&mut self, ld: &mut Landing, sea_cell: u32, from: usize, end: u32, stripped: Vec<Bed>, t: usize, row: &mut EpochRow) -> R<()> {
        let area = self.area_m2();
        if !ld.orders.contains_key(&sea_cell) {
            let o = self.mouth_order(&ld.sea_cols, sea_cell);
            ld.orders.insert(sea_cell, o);
        }
        let order = &ld.orders[&sea_cell];
        let cap = self.set.sea_pile_max_m;
        let rho_m = self.rho_mantle_at(t);
        for mut rest in stripped {
            loop {
                let th = island::thickness_m(&rest.layer, area);
                let rho_b = heat::bulk_density_kg_m3(&rest.layer);
                let Some(k) = order.iter().position(|&s| ld.pile[s] < cap && ld.rise_left[s] > 1.0e-3) else {
                    let w = rest.layer.elements_wide().map_err(err("debris sent off"))?;
                    for k in 0..N_EL {
                        self.gone[k] += w[k];
                    }
                    row.bypass_m += th;
                    break;
                };
                let s = order[k];
                // what a metre of this debris raises the column by (`Landing::rise_left`)
                let w = self.self_w_at(t, s);
                let per_m = ((1.0 - w * rho_b / rho_m) / (1.0 - w * RHO_SEA / rho_m)).max(1.0e-3);
                let (room_cap, room_x) = (cap - ld.pile[s], ld.rise_left[s] / per_m);
                let room = room_cap.min(room_x);
                if th <= room * (1.0 + 1.0e-9) {
                    ld.pile[s] += th;
                    ld.rise_left[s] -= per_m * th;
                    row.clastic_m += th;
                    self.deposits.push(Deposit { t, from, end, to: s, rank: k, m: th, rho: rho_b });
                    self.push_bed(s, rest)?;
                    break;
                }
                // a column with no more than a millimetre of room is full
                if self.set.physics() && room < 1.0e-3 {
                    if room_x < room_cap {
                        ld.rise_left[s] = 0.0;
                    } else {
                        ld.pile[s] = cap;
                    }
                    continue;
                }
                // the part that fits, and the rest on to the next
                let part = carve(&mut rest.layer, room / th);
                if room_x < room_cap {
                    ld.pile[s] += room;
                    ld.rise_left[s] = 0.0;
                } else {
                    ld.pile[s] = cap;
                    ld.rise_left[s] -= per_m * room;
                }
                row.clastic_m += room;
                self.deposits.push(Deposit { t, from, end, to: s, rank: k, m: room, rho: rho_b });
                self.push_bed(s, Bed { layer: part, kind: rest.kind, born: rest.born, meta: None, no_assemblage: None })?;
            }
        }
        Ok(())
    }

    /// What the epoch of denudation left of a job: the pile with the top
    /// stripped, the solutes to the sea (to the closed basin's lake where the
    /// river ends in one), what the reactions drew from the sea and the
    /// air, the residue along the river to its mouth (THE DRAINAGE), and the
    /// rock raised from below to replace what the denudation took.
    fn land_finish(&mut self, mut j: LandJob, ld: &mut Landing, drain: &Drainage, t: usize, row: &mut EpochRow) -> R<()> {
        let has_sea = !ld.sea_cols.is_empty();
        let area = self.area_m2();
        let c = j.c;
        let route = ld.routes[c];
        let out = j.out.take().expect("the denudation was run");
        let d = match out {
            Ok(d) => d,
            Err(e) => {
                let beds: Vec<String> = self.cols[c].beds.iter().rev().take(4).map(|b| format!("{} {:.0} m", b.kind.label(), island::thickness_m(&b.layer, area))).collect();
                return Err(format!(
                    "denudation of column {:?} in epoch {t}: {e} (relief {:.0} m, E {:.1} m/Myr, {} windows, climate {:?}, top beds {beds:?})",
                    self.cols[c].at,
                    j.relief,
                    1.0e6 * j.path.e_m_yr[0],
                    j.path.ends.len(),
                    j.climate
                ));
            }
        };
        if let Err(diff) = d.closes {
            return Err(format!("denudation of column {:?} does not close: {diff:?}", self.cols[c].at));
        }
        // The glass the soils dissolved: what the stack started with less what
        // is left of it, in the stack and in the eroded rock.
        let glass_dissolved = j.glass_si0 - j.layers.iter().map(glass_si).sum::<i128>() - d.eroded.iter().map(glass_si).sum::<i128>();
        // THE PRESENT'S CLOCK: the beds held for the last window were laid on the stack there (`land_job`): they are the stack's top now, and
        // what is left of them is among the layers `denude` left
        let held = std::mem::take(&mut self.late_beds[c]);
        let (n_old, n_held) = (self.cols[c].beds.len(), held.len());
        self.cols[c].beds.extend(held);
        // The pile: the layers `denude` left are the beds' first k, the last
        // of them possibly cut. (With held beds: the first m beds of the stack the window began on, the older rock the epoch's first
        // windows left, and then the held beds the last window left, the last of each possibly cut.)
        let k = j.layers.len();
        let per_bed: Vec<(bool, f64, f64)> = if !self.set.physics() { Vec::new() } else { self.cols[c].beds.iter().map(|b| (b.kind.on_surface(), island::thickness_m(&b.layer, area), b.layer.mass_g() * 1.0e-3 / area)).collect() };
        // where each bed of the stack there was now stands in the new stack (None: gone)
        let mut place: Vec<Option<usize>> = (0..n_old + n_held).map(|i| (i < k).then_some(i)).collect();
        if n_held == 0 {
            self.cols[c].beds.truncate(k);
            if let Some(last) = j.layers.pop() {
                self.cols[c].beds[k - 1].layer = last;
            }
        } else {
            let m = j.late_at.unwrap_or(n_old).min(n_old);
            let (m_old, q) = if k > m { (m, k - m) } else { (k, 0) };
            let mut stack = std::mem::take(&mut self.cols[c].beds);
            let mut late = stack.split_off(n_old);
            stack.truncate(m_old);
            late.truncate(q);
            // the layers that were cut: the last older one (by the windows before the last), the last held one (by the last)
            let mut layers = std::mem::take(&mut j.layers);
            if q > 0 {
                late[q - 1].layer = layers.pop().expect("a layer");
                if m_old > 0 {
                    stack[m_old - 1].layer = layers[m_old - 1].clone();
                }
            } else if let Some(last) = layers.pop() {
                stack[m_old - 1].layer = last;
            }
            for (i, pl) in place.iter_mut().enumerate() {
                *pl = if i < m_old { Some(i) } else if i >= n_old && i - n_old < q { Some(m_old + i - n_old) } else { None };
            }
            stack.extend(late);
            self.cols[c].beds = stack;
        }
        // THE GROUND: what the rain took off the top, and of it the load that lay on the surface (the beds from the
        // top down: the ones gone whole, and the cut one's share)
        let (mut gone_h, mut gone_kg, mut surf_h, mut surf_kg) = (0.0, 0.0, 0.0, 0.0);
        for (i, &(surf, h, m)) in per_bed.iter().enumerate() {
            let (h_left, m_left) = if let Some(at) = place[i] {
                let b = &self.cols[c].beds[at].layer;
                (island::thickness_m(b, area), b.mass_g() * 1.0e-3 / area)
            } else {
                (0.0, 0.0)
            };
            gone_h += h - h_left;
            gone_kg += m - m_left;
            if surf {
                surf_h += h - h_left;
                surf_kg += m - m_left;
            }
        }
        let col = &mut self.cols[c];
        col.strip_h_m += gone_h;
        col.strip_kg_m2 += gone_kg;
        col.strip_surf_h_m += surf_h;
        col.strip_surf_kg_m2 += surf_kg;
        // The sea and the air: the solutes in; the water and the CO2 and O2
        // the reactions used, out (`Denuded` is net of the runoff's own water).
        // A river that ends in a closed basin keeps what it dissolved (the
        // positive moles) in the basin's lake (`Column::pan`), the rest is the
        // sea's as ever.
        let keeps = route.fate == Fate::Closed;
        let mut kept = [0i64; N_EL];
        for i in 0..N_EL {
            if keeps && d.solute_moles[i] > 0 {
                kept[i] = i64::try_from(d.solute_moles[i]).map_err(|_| "a closed basin's solutes overflow an i64".to_string())?;
            } else {
                add_to(&mut self.sea, i, d.solute_moles[i])?;
            }
        }
        let (h, o, cc) = (d.drawn_moles[el(El::H)], d.drawn_moles[el(El::O)], d.drawn_moles[el(El::C)]);
        let water = h / 2;
        add_to(&mut self.sea, el(El::H), -h)?;
        add_to(&mut self.sea, el(El::O), -water)?;
        self.air[el(El::C)] -= cc;
        self.air[el(El::O)] -= o - water;
        for i in 0..N_EL {
            if ![el(El::H), el(El::O), el(El::C)].contains(&i) && d.drawn_moles[i] != 0 {
                add_to(&mut self.sea, i, -d.drawn_moles[i])?;
            }
        }
        // RAIN SALT. The rain brings the sea's salt over the column: the chloride of the fit at its distance
        // from the sea, and with it every ion in the sea store's own proportions. It comes from the sea (by
        // the air), runs off the column with the water, and goes where the river goes: to the sea (which
        // gets back what it gave: nothing moves in the book), or into a closed basin's lake, which keeps
        // it (the sea's store gives it up, exactly).
        if let Some((dist, per)) = &ld.rain {
            let d_km = f64::from(dist[self.cols[c].cell]);
            let cl_mol = rain_cl_kg_ha_yr(&self.set, d_km) * self.set.column_km2 * 100.0 * self.set.epoch_years * 1000.0 / CL_G_MOL;
            let mut cyc = [0i64; N_EL];
            for e in [El::Na, El::K, El::Mg, El::Ca, El::Cl, El::S, El::C] {
                cyc[el(e)] = round(cl_mol * per[el(e)]) as i64;
            }
            brine::dress(&mut cyc);
            cyc[el(El::H)] = cyc[el(El::H)].max(0);
            row.rain_cl_mol += i128::from(cyc[el(El::Cl)]);
            if keeps {
                for i in 0..N_EL {
                    add_to(&mut self.sea, i, -i128::from(cyc[i]))?;
                    kept[i] = kept[i].checked_add(cyc[i]).ok_or("a closed basin's rain salt overflows an i64")?;
                }
                row.rain_cl_closed_mol += i128::from(cyc[el(El::Cl)]);
                row.rain_salt_closed_mol += cyc.iter().map(|&x| i128::from(x)).sum::<i128>();
            } else {
                row.rain_cl_river_mol += i128::from(cyc[el(El::Cl)]);
            }
        }
        row.weathered_cols += 1;
        row.co2_consumed_mol += d.co2_consumed_mol;
        row.water_mol += d.water_mol;
        self.karst_soil[c] = (d.solute_moles[el(El::Ca)] as f64, d.water_mol as f64);
        self.tube_e_m_yr[c] = d.e_m_yr;
        if let Some(k0) = j.path.late_from {
            // the denudation of the window the lava was laid in: its strip over its years (the roofs of the tubes made in it are lost at this E)
            let (strip, yrs): (f64, f64) = (j.path.strip_m[k0..].iter().sum(), j.path.years[k0..].iter().sum());
            self.tube_e_late_m_yr[c] = if yrs > 0.0 { strip / yrs } else { 0.0 };
        }
        for (n, e) in [El::Ca, El::Mg, El::Na, El::K, El::Si].iter().enumerate() {
            row.load[n] += d.solute_moles[el(*e)];
        }
        row.load[5] += d.hco3_mol;
        row.relief_mean_m += j.relief;
        row.relief_end_mean_m += j.path.relief_m.last().copied().unwrap_or(0.0);
        for (i, f) in [0.0, 1.0 / 16.0, 0.125, 0.25, 0.5, 1.0].iter().enumerate() {
            row.relief_decay[i] += j.path.relief_at(*f);
        }
        row.e_start_mean_m_myr += j.path.e_m_yr[0] * 1.0e6;
        row.e_end_mean_m_myr += j.path.e_m_yr.last().copied().unwrap_or(0.0) * 1.0e6;
        row.windows_mean += j.path.ends.len() as f64;
        row.glass_si_dissolved_mol += glass_dissolved;
        row.denudation_mean_m_myr += d.e_m_yr * 1.0e6;
        row.soil_mean_m += d.soil_end_m;
        if d.soil_end_m <= 0.0 || d.e_m_yr >= denude::SOIL_P0_M_YR {
            row.bare_cols += 1;
        }
        row.stripped_m += d.stripped_m;
        row.wanted_m += d.wanted_m;
        row.cdf_mean += d.cdf();
        // a column is short of rock when it lacks more than whole-mole cutting of its windows' strips can leave (`denude::strip_is_short`)
        if denude::strip_is_short(d.wanted_m, d.stripped_m, j.cut_slack_m) {
            row.refused += 1;
        }
        // The residue follows the river (THE DRAINAGE), top first (the first
        // stripped is the first laid: the unroofing's order). A river that
        // reaches the sea lays it on the sea column nearest its mouth, a full
        // column spilling the rest to the next nearest to the mouth; what no
        // column has room for goes to the planet's store. A river that leaves
        // the map over its edge by land takes it with it (to the planet's
        // store). A closed basin keeps it, spread over its own columns in equal
        // shares, and its solutes in its lake (the sink column's `pan`). With no
        // sea column at all it stays where it fell (the land's own regolith).
        let age = self.age_ka(t);
        let clastic = route.fate != Fate::Coast || has_sea;
        let mut stripped: Vec<Bed> = Vec::with_capacity(d.eroded.len());
        for mut l in d.eroded {
            l.origin = if clastic { Origin::Clastic } else { Origin::Residual };
            l.age_ka = age;
            // what the soil left of a glass, if it is a trace, is pore fluid
            drop_trace_glass(&mut l, self.set.trace_glass_share);
            l.check().map_err(err("an eroded slab"))?;
            stripped.push(Bed { layer: l, kind: if clastic { Kind::Clastic } else { Kind::Regolith }, born: t, meta: None, no_assemblage: None });
        }
        match route.fate {
            Fate::Coast if has_sea => {
                let sea_cell = drain.down[route.end as usize];
                self.lay_at_mouth(ld, sea_cell, c, route.end, stripped, t, row)?;
            }
            Fate::Edge => {
                for rest in stripped {
                    let w = rest.layer.elements_wide().map_err(err("debris leaving the map"))?;
                    for k in 0..N_EL {
                        self.gone[k] += w[k];
                    }
                    row.offmap_m += island::thickness_m(&rest.layer, area);
                }
            }
            Fate::Closed => {
                // the debris is spread over the basin's own columns, equal shares (each column is a
                // km2 of the basin's ground, so an equal thickness over its area); the lake's solutes
                // are kept on the column nearest the lowest cell
                let (members, near) = closed_basin(&self.cols, ld, route.end);
                for mut rest in stripped {
                    row.closed_m += island::thickness_m(&rest.layer, area);
                    let n = members.len();
                    for (k, &col) in members.iter().enumerate() {
                        let piece = if n - k == 1 { rest.layer.clone() } else { carve(&mut rest.layer, 1.0 / (n - k) as f64) };
                        if !nothing(&piece) {
                            ld.pending.push((col, Bed { layer: piece, kind: rest.kind, born: rest.born, meta: None, no_assemblage: None }));
                        }
                    }
                }
                row.closed_solute_mol += kept.iter().map(|&x| i128::from(x)).sum::<i128>();
                ld.pans.push((near, kept));
            }
            _ => {
                for b in stripped.into_iter().rev() {
                    self.push_bed(c, b)?;
                }
            }
        }
        // The rock stripped is the column's own (EXHUMATION): nothing is laid
        // under it; where its stack ran short `top_up` gave it rock before the
        // epoch.
        row.exhumed_m += d.stripped_m;
        Ok(())
    }

    // --- the sea's carbonate, on the epoch's clock (THE SHELF) ---

    /// Bulk density of the shelf's carbonate, kg/m3: aragonite at its molar
    /// mass and volume, the pores (`shelf_porosity_pm`) full of sea water.
    pub fn carbonate_bulk_kg_m3(&self) -> f64 {
        let phi = f64::from(self.set.shelf_porosity_pm) / 1000.0;
        let rho_ar = 1000.0 * super::phase::molar_mass(Phase::Aragonite) / molar_volume(Phase::Aragonite).expect("aragonite has a molar volume");
        (1.0 - phi) * rho_ar + phi * RHO_SEA
    }

    /// The room a shelf column has under `depth_m` of water, m of bulk
    /// carbonate (THE SHELF): the water, filled, and the sinking the carbonate's
    /// weight makes of the crust under it (Airy, T&S 2.2): z (rho_m - rho_s) =
    /// d (rho_s - rho_w), so d + z = d (rho_m - rho_w) / (rho_m - rho_s).
    pub fn shelf_room_m(&self, depth_m: f64) -> f64 {
        depth_m * (self.set.rho_mantle - RHO_SEA) / (self.set.rho_mantle - self.carbonate_bulk_kg_m3())
    }

    /// The room a sea column has left for carbonate under `depth_m` of water in epoch `t`, m of bulk carbonate, after
    /// the debris, salt and weathered rock laid on it in the epoch (`Landing::rise_left`): the water's depth less what
    /// those beds have raised the column, over what a metre of carbonate raises it.
    pub fn accommodation_m(&self, c: usize, t: usize, depth_m: f64) -> f64 {
        let rho_m = self.rho_mantle_at(t);
        let (a, w) = (self.area_m2(), self.self_w_at(t, c));
        let rise = |rho_b: f64| ((1.0 - w * rho_b / rho_m) / (1.0 - w * RHO_SEA / rho_m)).max(1.0e-3);
        let used: f64 = self.cols[c]
            .beds
            .iter()
            .rev()
            .take_while(|b| b.born == t)
            .filter(|b| matches!(b.kind, Kind::Clastic | Kind::Carbonate | Kind::Evaporite | Kind::Regolith))
            .map(|b| rise(heat::bulk_density_kg_m3(&b.layer)) * island::thickness_m(&b.layer, a))
            .sum();
        (depth_m - used).max(0.0) / rise(self.carbonate_bulk_kg_m3())
    }

    /// The moles of CaCO3 the sea could still make before it is saturated
    /// (Omega of aragonite to 1) at fixed salinity, by the removal of 1 Ca, 1
    /// DIC and 2 eq of alkalinity each: bisection on the moles.
    fn saturation_excess_mol(&self, t_k: f64) -> i64 {
        let Ok(w) = deposit::read_sea(&self.sea) else { return 0 };
        let omega = |x: f64| -> f64 {
            let v = deposit::Water { dic: w.dic - x / w.kg, ta: w.ta - 2.0 * x / w.kg, ca: w.ca - x / w.kg, ..w };
            deposit::omega_of(&v, Polymorph::Aragonite, t_k).unwrap_or(0.0)
        };
        if !(omega(0.0) > 1.0) {
            return 0;
        }
        let (mut lo, mut hi) = (0.0f64, 0.99 * w.kg * w.dic.min(w.ca).min(0.5 * w.ta));
        for _ in 0..100 {
            let mid = 0.5 * (lo + hi);
            if omega(mid) > 1.0 {
                lo = mid;
            } else {
                hi = mid;
            }
        }
        floor(lo) as i64
    }

    /// The shelf's carbonate for the whole epoch, exact moles (THE SHELF): each
    /// shelf column wants the accumulation of the rate times the epoch, no more
    /// than its room; all of them together take no more than the alkalinity
    /// there is. The CaCO3 comes out of the sea and the world's account
    /// (`air`) in moles of Ca, C and O, the sea keeping the share `g` of the
    /// removal a regional sea would feel (`mix_sea`'s), so the book is exact.
    fn shelf_carbonate(&mut self, t: usize, row: &mut EpochRow) -> R<()> {
        let area = self.area_m2();
        let phi = f64::from(self.set.shelf_porosity_pm) / 1000.0;
        let v_m3 = molar_volume(Phase::Aragonite).ok_or("aragonite has no molar volume")? * 1.0e-6;
        let t_myr = self.set.epoch_years * 1.0e-6;
        let h_rate = self.set.carbonate_rate_m_myr * t_myr;
        let mut want: Vec<(usize, i64)> = Vec::new();
        for c in 0..self.cols.len() {
            if self.cols[c].history[t] == Site::Ridge {
                continue;
            }
            let depth = self.water_depth_m(c, t);
            let above = f64::from(self.height[t][self.cols[c].cell]);
            if !(above < 0.0 && depth > 0.0 && depth <= self.set.shelf_depth_m) {
                continue;
            }
            // THE GROUND: the debris this epoch's rivers laid on the column has used some of its room (`Landing::x_left`)
            let room = if self.set.physics() { self.shelf_room_m(depth).min(self.accommodation_m(c, t, depth)) } else { self.shelf_room_m(depth) };
            let h = h_rate.min(room);
            let n = floor(h * area * (1.0 - phi) / v_m3) as i64;
            if n > 0 {
                want.push((c, n));
            }
        }
        row.shelf_cols = want.len() as u32;
        let demand: i128 = want.iter().map(|w| i128::from(w.1)).sum();
        row.carbonate_demand_mol = demand;
        row.carbonate_rivers_mol = (row.load[5] / 2).max(0);
        if demand == 0 {
            return Ok(());
        }
        // The alkalinity: the excess of the sea over saturation, renewed by the
        // open ocean epoch / tau times, of which the sea feels the share g of
        // what it takes (`mix_sea`): the shelf may take the excess over g.
        let (dt, tau) = (self.set.epoch_years, self.set.sea_mix_years);
        let g = tau / dt * (1.0 - exp(-dt / tau));
        let excess = self.saturation_excess_mol(self.carbon.th.surface_k());
        let supply = if g > 0.0 { floor(excess as f64 / g) as i128 } else { demand };
        row.carbonate_supply_mol = supply;
        let take = demand.min(supply);
        if take <= 0 {
            return Ok(());
        }
        let share = take as f64 / demand as f64;
        let age = self.age_ka(t);
        let mut total: i128 = 0;
        for (c, n) in want {
            let n = if take == demand { n } else { floor(n as f64 * share) as i64 };
            if n <= 0 {
                continue;
            }
            let mut layer = Layer::new(Origin::Precipitated, age).with_texture(self.set.shelf_porosity_pm, 8);
            layer.add(Polymorph::Aragonite.phase(), n).map_err(err("shelf carbonate"))?;
            let h = island::thickness_m(&layer, area);
            row.carbonate_m += h;
            row.carbonate_max_m_myr = row.carbonate_max_m_myr.max(h / t_myr);
            row.carbonate_cols += 1;
            total += i128::from(n);
            self.push_bed(c, Bed { layer, kind: Kind::Carbonate, born: t, meta: None, no_assemblage: None })?;
        }
        row.carbonate_mol = total;
        // The book: the layers hold `total` CaCO3; the sea gave up its share g
        // of it (Ca and O: the carbon follows the air, `relax_sea`) and the
        // world's account the rest.
        for (e, per) in [(El::Ca, 1i128), (El::C, 1), (El::O, 3)] {
            let (i, rem) = (el(e), total * per);
            let keep = if e == El::C { 0 } else { (round(rem as f64 * g) as i128).min(i128::from(self.sea[i])) };
            self.sea[i] -= i64::try_from(keep).map_err(|_| "sea overflow".to_string())?;
            // (REALM BOOKS: the carbon and its CO2's two O are the air's, the rest the open ocean's)
            let to_air = match e {
                El::C => keep - rem,
                El::O => -2 * total,
                _ => 0,
            };
            self.air[i] += to_air;
            self.ocean[i] += keep - rem - to_air;
        }
        Ok(())
    }

    /// THE IRON SEA (ANOXIC v2, `Settings::anoxic` only; module doc). Under an air without O2 the land's Fe++ reaches the sea and stays
    /// ferrous; until now it passed to the open ocean's account and stayed dissolved there for ever (3e14 mol at seed 22 N=16), as did the
    /// land's silica. The open ocean is a reservoir of both: the realm's share of it is its regional sea's water (`ocean_m_per_land_column`
    /// of sea per land column, the planet's ocean per land area), which holds the Fe and Si the realm's land has sent it (the regional sea's
    /// own and the `ocean` account's, the reference seawater holding none), and the planet's other lands feed the rest of the ocean alike.
    /// Each epoch that water precipitates to its own saturation (`iron_sea_eq`: siderite, greenalite, amorphous silica at the sea's pH,
    /// carbonate and water activity) and the precipitate is laid on the sea floor: an even share on every sea column of the epoch that is not
    /// a ridge, siderite as a carbonate bed and the greenalite and chert as a precipitated mud (`Kind::Clastic`, Origin::Precipitated), up to
    /// the column's `sea_pile_max_m`; what no column holds goes to the planet's store (`gone`), as the rivers' debris does. The elements:
    /// Fe and Si from the open ocean's account first and then the regional sea, the siderite's CO2 from the air (the sea's carbon follows
    /// it), the rest (water, the O of the silicic acid) from the open ocean. Exact moles.
    // judgment: equilibrium precipitation once an epoch (as the shelf's carbonate is held at the sea's saturation, `shelf_carbonate`): an
    // epoch is millions of years and the residence of Fe in a sea at its saturation is far shorter (printed: the supply over the stock).
    // judgment: the sea floor of the realm's share of the ocean is the window's sea columns; all its precipitate lands there (or leaves for
    // the planet's store), as all the realm's river debris does.
    fn iron_sea(&mut self, t: usize, row: &mut EpochRow) -> R<()> {
        let (ife, isi) = (el(El::Fe), el(El::Si));
        let ocean_fe = self.ocean[ife].max(0);
        let ocean_si = self.ocean[isi].max(0);
        let fe_mol = ocean_fe + i128::from(self.sea[ife]);
        let si_mol = ocean_si + i128::from(self.sea[isi]);
        let water = self.sea[el(El::H)] / 2;
        let t_k = self.carbon.th.surface_k();
        // the open ocean's major ions and carbon are the regional sea's (it relaxes to them); its Si is the reservoir's
        let Some(iw) = iron_sea_water(&self.sea, si_mol, t_k) else {
            return Ok(());
        };
        let kg_w = water as f64 / brine::MOL_PER_KG;
        let (fe, si) = (fe_mol as f64 / kg_w, si_mol as f64 / kg_w);
        let (fe_f, si_f, n, lo, sat) = iron_sea_eq(&iw, t_k, fe, si);
        let mut is = IronSea {
            fe_in_mm: fe * 1000.0,
            si_in_mm: si * 1000.0,
            fe_end_mm: fe_f * 1000.0,
            si_end_mm: si_f * 1000.0,
            ph: iw.ph_t,
            log_omega: lo,
            fe_sat_mm: [sat[0] * 1000.0, sat[1] * 1000.0],
            ..IronSea::default()
        };
        // whole moles, no more than the reservoir holds
        let mut sid = floor(n[0] * kg_w) as i64;
        let mut gre = floor(n[1] * kg_w) as i64;
        let mut opal = floor(n[2] * kg_w) as i64;
        let fe_need = i128::from(sid) + 3 * i128::from(gre);
        if fe_need > fe_mol {
            let k = fe_mol as f64 / fe_need as f64;
            sid = floor(sid as f64 * k) as i64;
            gre = floor(gre as f64 * k) as i64;
        }
        let si_need = 2 * i128::from(gre) + i128::from(opal);
        if si_need > si_mol {
            opal = (si_mol - 2 * i128::from(gre)).max(0) as i64;
        }
        if sid == 0 && gre == 0 && opal == 0 {
            row.iron_sea = is;
            return Ok(());
        }
        is.sid_mol = sid;
        is.gre_mol = gre;
        is.opal_mol = opal;
        // the book: Fe and Si from the open ocean's account first, then the regional sea; the siderite's C and two of its O from the air;
        // every other atom (the third O of the siderite, the greenalite's and the chert's O and H) from the open ocean's water
        let (sid_i, gre_i, opal_i) = (i128::from(sid), i128::from(gre), i128::from(opal));
        let take_fe = sid_i + 3 * gre_i;
        let take_si = 2 * gre_i + opal_i;
        let from_ocean_fe = take_fe.min(ocean_fe);
        let from_ocean_si = take_si.min(ocean_si);
        self.ocean[ife] -= from_ocean_fe;
        self.ocean[isi] -= from_ocean_si;
        self.sea[ife] -= i64::try_from(take_fe - from_ocean_fe).map_err(|_| "sea Fe".to_string())?;
        self.sea[isi] -= i64::try_from(take_si - from_ocean_si).map_err(|_| "sea Si".to_string())?;
        self.air[el(El::C)] -= sid_i;
        self.air[el(El::O)] -= 2 * sid_i;
        self.ocean[el(El::O)] -= sid_i + 9 * gre_i + 2 * opal_i;
        self.ocean[el(El::H)] -= 4 * gre_i;
        // the sea floor: an even share on every sea column of the epoch that is not a ridge
        let area = self.area_m2();
        let cap = self.set.sea_pile_max_m;
        let age = self.age_ka(t);
        let cols: Vec<usize> = (0..self.cols.len())
            .filter(|&c| self.cols[c].history[t] != Site::Ridge && f64::from(self.height[t][self.cols[c].cell]) < 0.0 && self.water_depth_m(c, t) > 0.0)
            .collect();
        let k = cols.len() as i64;
        let mut left = [sid, gre, opal];
        if k > 0 {
            let share = [sid / k, gre / k, opal / k];
            for &c in &cols {
                let mut carb = Layer::new(Origin::Precipitated, age).with_texture(self.set.shelf_porosity_pm, 8);
                let mut mud = Layer::new(Origin::Precipitated, age).with_texture(self.set.shelf_porosity_pm, 8);
                if share[0] > 0 {
                    carb.add(Phase::Siderite, share[0]).map_err(err("iron sea siderite"))?;
                }
                if share[1] > 0 {
                    mud.add(Phase::Greenalite, share[1]).map_err(err("iron sea greenalite"))?;
                }
                if share[2] > 0 {
                    mud.add(Phase::Opal, share[2]).map_err(err("iron sea chert"))?;
                }
                let th = island::thickness_m(&carb, area) + island::thickness_m(&mud, area);
                let room = (cap - self.pile_m(c)).max(0.0);
                let f = if th > room { room / th } else { 1.0 };
                let (carb, mud) = if f < 1.0 { (scaled(&carb, f, 0)?, scaled(&mud, f, 0)?) } else { (carb, mud) };
                let put = [carb.mol_of(Phase::Siderite), mud.mol_of(Phase::Greenalite), mud.mol_of(Phase::Opal)];
                if put.iter().all(|&x| x == 0) {
                    continue;
                }
                is.laid_cols += 1;
                is.laid_m += island::thickness_m(&carb, area) + island::thickness_m(&mud, area);
                for j in 0..3 {
                    left[j] -= put[j];
                }
                if put[0] > 0 {
                    self.push_bed(c, Bed { layer: carb, kind: Kind::Carbonate, born: t, meta: None, no_assemblage: None })?;
                }
                if put[1] > 0 || put[2] > 0 {
                    self.push_bed(c, Bed { layer: mud, kind: Kind::Clastic, born: t, meta: None, no_assemblage: None })?;
                }
            }
        }
        if is.laid_cols > 0 {
            is.laid_m /= f64::from(is.laid_cols);
        }
        // what found no room (and the integer remainders of the shares) leaves for the planet's store
        for (j, p) in [Phase::Siderite, Phase::Greenalite, Phase::Opal].into_iter().enumerate() {
            for &(e, cnt) in super::phase::formula(p) {
                let d = i128::from(left[j]) * i128::from(cnt);
                self.gone[el(e)] += d;
                is.gone_mol += d;
            }
        }
        row.iron_sea = is;
        Ok(())
    }


    /// ANOXIC v3, THE IRON SEA'S TWO WATERS (`Settings::anoxic` with `IronSea3::on`; module doc). v2's one sea box, which got no hydrothermal
    /// Fe and laid its whole precipitate on the window's few sea columns (the rest to `gone`), becomes:
    ///  * THE VENTS. The planet's ridges make `tects[t].crust_kg_yr` of crust a year; the axis's high-temperature circulation takes its latent
    ///    heat and its cooling to the vent temperature (`IronSea3`), which drives `heat / h_vent` kg/yr of water through the axis at the vent
    ///    fluid's Fe and Si. The realm's share of it is its share of the planet's ocean (its sea's water over `Planet::sea_kg`). The Fe and Si
    ///    are leached from that crust, which the realm does not carry: the planet's store (`gone`, which holds the crust the plates carried off
    ///    the window) gives them, and takes back one Mg from the open ocean for each Fe (the crust's Mg-for-Fe exchange; charge for charge).
    ///  * THE TWO WATERS. The deep water is the surface's sunk at its cold (`deep_dt_k`, held at the air's CO2 there: more carbon, lower pH);
    ///    the upwelling brings it to the shelf, where it warms and degasses to the air at the surface temperature. Both through THE SEA'S ONE
    ///    CHEMISTRY (`iron_sea_water3`). The exchange is centuries, an epoch is millions of years: each `mix_years` step the epoch's supply
    ///    comes in, the whole sea passes the shelf (precipitating to the shelf's saturation, `iron_sea_eq`) and sinks (precipitating to the
    ///    deep's); the UV oxidises what Fe(II) the surface water keeps, up to `uv_fe_mol_m2_yr` over the share's sea surface, its H2 booked.
    ///  * WHERE IT LIES. The shelf's precipitate on the window's shelf columns (non-ridge, under `shelf_depth_m`), each to its accommodation
    ///    (`accommodation_m`) and the pile cap; what they cannot hold goes down the window's slope (its deep columns, those whose floor
    ///    stays first: the coast's own ground, where the beds are kept, before the sea floor the plates carry off). The deep's (and the
    ///    UV's goethite, which settles everywhere) falls on the share's whole floor (the share of `ocean_area_km2`): the window's deep columns
    ///    take their area's part (to their room); the rest, and what the window cannot hold, falls on the floor beyond the window, which its
    ///    plates carry to the trenches: the planet's `slab`.
    ///    Nothing goes to `gone` but the UV's H2 (it escapes to space).
    // judgment: the deep floor and the shelf beyond the window take no part of the shelf's precipitate (the realm's coast is its share's).
    fn iron_sea3(&mut self, t: usize, row: &mut EpochRow) -> R<()> {
        let set = self.set.iron3.clone();
        let (ife, isi, img) = (el(El::Fe), el(El::Si), el(El::Mg));
        let water = self.sea[el(El::H)] / 2;
        if !(water > 0) {
            return Ok(());
        }
        let kg_w = water as f64 / brine::MOL_PER_KG;
        let years = self.set.epoch_years;
        let t_s = self.carbon.th.surface_k();
        let t_d = (t_s - set.deep_dt_k).max(set.t_freeze_k);
        let p_atm = self.carbon.th.p_co2_bar() / 1.01325;
        let mut is = IronSea { t_k: [t_d, t_s], ..IronSea::default() };
        // THE VENTS
        let tc = self.tects[t].clone();
        let heat_j_kg = set.axial_share * (set.latent_j_kg + set.cp_rock_j_kg_k * (set.t_crust_c - set.t_vent_c));
        let w_kg_yr = tc.crust_kg_yr * heat_j_kg / set.h_vent_j_kg;
        let sea_kg = self.spec.planet.sea_kg();
        let share = if sea_kg > 0.0 { kg_w / sea_kg } else { 0.0 };
        is.axial_w = tc.crust_kg_yr * heat_j_kg / (365.25 * 86400.0);
        is.axial_kg_yr = w_kg_yr;
        is.share = share;
        let w_share = w_kg_yr * share * years;
        let vent_fe = (floor(w_share * set.vent_fe_mol_kg) as i128).min(self.gone[ife].max(0)).min((self.ocean[img] + i128::from(self.sea[img])).max(0));
        let vent_si = (floor(w_share * set.vent_si_mol_kg) as i128).min(self.gone[isi].max(0)).min(self.gone[el(El::O)].max(0) / 2);
        self.gone[ife] -= vent_fe;
        self.gone[img] += vent_fe;
        self.ocean[ife] += vent_fe;
        self.ocean[img] -= vent_fe;
        self.gone[isi] -= vent_si;
        self.gone[el(El::O)] -= 2 * vent_si;
        self.ocean[isi] += vent_si;
        self.ocean[el(El::O)] += 2 * vent_si;
        is.vent_fe_mol = vent_fe;
        is.vent_si_mol = vent_si;
        // ANOXIC v4: the vents' Mn, leached as the Fe is (one Mg back from the open ocean for each Mn)
        let v4 = self.set.iron4.on;
        let imn = el(El::Mn);
        if v4 {
            let vent_mn = (floor(w_share * self.set.iron4.vent_mn_mol_kg) as i128).min(self.gone[imn].max(0)).min((self.ocean[img] + i128::from(self.sea[img])).max(0));
            self.gone[imn] -= vent_mn;
            self.gone[img] += vent_mn;
            self.ocean[imn] += vent_mn;
            self.ocean[img] -= vent_mn;
            is.vent_mn_mol = vent_mn;
        }
        let ocean_mn = self.ocean[imn].max(0);
        let mn_mol = ocean_mn + i128::from(self.sea[imn]);
        let mn0 = self.mn_stock.clamp(0, mn_mol.max(0));
        if v4 {
            is.river_mn_mol = mn_mol - mn0 - is.vent_mn_mol;
        }
        // the reservoir and the epoch's supply
        let ocean_fe = self.ocean[ife].max(0);
        let ocean_si = self.ocean[isi].max(0);
        let fe_mol = ocean_fe + i128::from(self.sea[ife]);
        let si_mol = ocean_si + i128::from(self.sea[isi]);
        let (fe0, si0) = (self.iron_stock[0].clamp(0, fe_mol), self.iron_stock[1].clamp(0, si_mol));
        is.river_fe_mol = fe_mol - fe0 - vent_fe;
        is.river_si_mol = si_mol - si0 - vent_si;
        // ANOXIC v4, THE SHELF'S PH: the water the two waters speciate holds the silica it holds in a step (what the last epoch left dissolved
        // and one mixing time's supply), not the epoch's whole supply at once: v3 put all of it (0.1-0.35 mol/kg, 150-500 times opal's
        // saturation) in the water, and its H3SiO4- took 1.0-2.0 of the sea's 2.4 meq/kg of alkalinity (more of it in the warm water, whose
        // silicic acid is the stronger acid), so the shelf came out 0.04-0.16 more acid than the deep and both 0.13-0.7 under the sea's own
        // pH (seed 22, N = 32: test `anoxic4_shelf_ph_decomposition`, the same vectors at the same air's CO2, alkalinity and Ca).
        let si_w = if v4 {
            let steps = (round(years / set.mix_years.max(1.0)) as i128).max(1);
            si0 + (si_mol - si0) / steps
        } else {
            si_mol
        };
        if v4 {
            let g = |e: El| self.sea[el(e)];
            is.sea_in = [g(El::Na), g(El::K), g(El::Mg), g(El::Ca), g(El::Cl), g(El::S), g(El::C), i64::try_from(si_w).unwrap_or(i64::MAX), g(El::Fe), water];
        }
        let (Some(dw), Some(sw)) = (iron_sea_water3(&self.sea, si_w, t_d, p_atm), iron_sea_water3(&self.sea, si_w, t_s, p_atm)) else {
            row.iron_sea = is;
            return Ok(());
        };
        is.ph2 = [-dw.la_h, -sw.la_h];
        is.ph = sw.ph_t;
        // THE TWO WATERS, `steps` steps (mol/kg of the share's water)
        let n = (round(years / set.mix_years.max(1.0)) as usize).max(1);
        let (sup_fe, sup_si) = ((fe_mol - fe0) as f64 / kg_w / n as f64, (si_mol - si0) as f64 / kg_w / n as f64);
        let (mut fe, mut si) = (fe0 as f64 / kg_w, si0 as f64 / kg_w);
        let sup_mn = if v4 { (mn_mol - mn0).max(0) as f64 / kg_w / n as f64 } else { 0.0 };
        let mut mn = mn0 as f64 / kg_w;
        let mut n_rh = [0.0f64; 2];
        let mut last_mn = [0.0f64; 2];
        let (mut n_sh, mut n_dp, mut n_uv) = ([0.0f64; 3], [0.0f64; 3], 0.0f64);
        let mut last = [0.0f64; 4];
        let area_sea_m2 = share * tc.ocean_area_km2 * 1.0e6;
        let uv_step = set.uv_fe_mol_m2_yr * area_sea_m2 * years / n as f64 / kg_w;
        is.fe_in_mm = (fe + sup_fe * n as f64) * 1000.0;
        is.si_in_mm = (si + sup_si * n as f64) * 1000.0;
        for _ in 0..n {
            fe += sup_fe;
            si += sup_si;
            let (f1, s1, a, lo, _) = iron_sea_eq(&sw, t_s, fe, si);
            if is.log_omega == [0.0; 3] {
                is.log_omega = lo;
            }
            let (f2, s2, b, _, _) = iron_sea_eq(&dw, t_d, f1, s1);
            last = [f2, f1, s2, s1];
            if v4 {
                // MANGANESE: the shelf, then the deep, each to rhodochrosite's saturation
                mn += sup_mn;
                let (m1, r1, lo) = mn_sea_eq(&sw, t_s, mn);
                if is.lo_rhod == 0.0 {
                    is.lo_rhod = lo;
                }
                let (m2, r2, _) = mn_sea_eq(&dw, t_d, m1);
                n_rh[0] += r1;
                n_rh[1] += r2;
                last_mn = [m2, m1];
                mn = m2;
            }
            for k in 0..3 {
                n_sh[k] += a[k];
                n_dp[k] += b[k];
            }
            // the UV on the Fe(II) the minerals leave in the water passing the surface, at most the light's
            let uv = f2.min(uv_step).max(0.0);
            n_uv += uv;
            fe = f2 - uv;
            si = s2;
        }
        let (_, _, _, _, sat_s) = iron_sea_eq(&sw, t_s, fe, si);
        is.fe_sat_mm = [sat_s[0] * 1000.0, sat_s[1] * 1000.0];
        is.fe_steady_mm = [last[0] * 1000.0, last[1] * 1000.0];
        is.si_steady_mm = [last[2] * 1000.0, last[3] * 1000.0];
        // whole moles, no more than the reservoir holds
        let mo = |x: f64| floor(x * kg_w) as i64;
        let mut sh = [mo(n_sh[0]), mo(n_sh[1]), mo(n_sh[2])];
        let mut dp = [mo(n_dp[0]), mo(n_dp[1]), mo(n_dp[2])];
        let mut uv = mo(n_uv) / 2 * 2;
        let fe_need = i128::from(sh[0] + dp[0]) + 3 * i128::from(sh[1] + dp[1]) + i128::from(uv);
        if fe_need > fe_mol {
            let k = fe_mol as f64 / fe_need as f64;
            for v in sh.iter_mut().take(2).chain(dp.iter_mut().take(2)) {
                *v = floor(*v as f64 * k) as i64;
            }
            uv = floor(uv as f64 * k) as i64 / 2 * 2;
        }
        let si_need = 2 * i128::from(sh[1] + dp[1]) + i128::from(sh[2] + dp[2]);
        if si_need > si_mol {
            let k = si_mol as f64 / si_need as f64;
            for v in [&mut sh[2], &mut dp[2]] {
                *v = floor(*v as f64 * k) as i64;
            }
            let si_need = 2 * i128::from(sh[1] + dp[1]) + i128::from(sh[2] + dp[2]);
            if si_need > si_mol {
                return Err(format!("iron sea v3: Si {si_need} > {si_mol}"));
            }
        }
        is.shelf = sh;
        is.deep = dp;
        is.uv_fe_mol = uv;
        is.uv_h2_mol = uv / 2;
        is.sid_mol = sh[0] + dp[0];
        is.gre_mol = sh[1] + dp[1];
        is.opal_mol = sh[2] + dp[2];
        // the book: Fe and Si from the open ocean's account first, then the regional sea; the siderite's C and two of its O from the air; the
        // goethite's O and H from the open ocean's water (2 Fe++ + 4 H2O -> 2 FeOOH + H2 + 4 H+: per Fe 2 O and 2 H, one H to the H2, which
        // escapes to the planet's store, the other in the goethite; the H+ stays in the ocean's water); every other atom from the open ocean
        let (sid_i, gre_i, opal_i, uv_i) = (i128::from(is.sid_mol), i128::from(is.gre_mol), i128::from(is.opal_mol), i128::from(uv));
        let take_fe = sid_i + 3 * gre_i + uv_i;
        let take_si = 2 * gre_i + opal_i;
        let from_ocean_fe = take_fe.min(ocean_fe);
        let from_ocean_si = take_si.min(ocean_si);
        self.ocean[ife] -= from_ocean_fe;
        self.ocean[isi] -= from_ocean_si;
        self.sea[ife] -= i64::try_from(take_fe - from_ocean_fe).map_err(|_| "sea Fe".to_string())?;
        self.sea[isi] -= i64::try_from(take_si - from_ocean_si).map_err(|_| "sea Si".to_string())?;
        self.air[el(El::C)] -= sid_i;
        self.air[el(El::O)] -= 2 * sid_i;
        self.ocean[el(El::O)] -= sid_i + 9 * gre_i + 2 * opal_i + 2 * uv_i;
        self.ocean[el(El::H)] -= 4 * gre_i + 2 * uv_i;
        self.gone[el(El::H)] += uv_i;
        self.iron_stock = [fe_mol - take_fe, si_mol - take_si];
        is.fe_end_mm = (fe_mol - take_fe) as f64 / kg_w * 1000.0;
        is.si_end_mm = (si_mol - take_si) as f64 / kg_w * 1000.0;
        // MANGANESE's book: Mn from the open ocean's account first, then the regional sea; rhodochrosite's C and two of its O from the air
        // and its third O from the open ocean's water, as siderite's
        if v4 {
            let mo = |x: f64| floor(x * kg_w) as i64;
            let mut rh = [mo(n_rh[0]), mo(n_rh[1])];
            let need = i128::from(rh[0] + rh[1]);
            if need > mn_mol.max(0) {
                let k = mn_mol.max(0) as f64 / need as f64;
                rh = [floor(rh[0] as f64 * k) as i64, floor(rh[1] as f64 * k) as i64];
            }
            let take = i128::from(rh[0] + rh[1]);
            let from_ocean = take.min(ocean_mn);
            self.ocean[imn] -= from_ocean;
            self.sea[imn] -= i64::try_from(take - from_ocean).map_err(|_| "sea Mn".to_string())?;
            self.air[el(El::C)] -= take;
            self.air[el(El::O)] -= 2 * take;
            self.ocean[el(El::O)] -= take;
            self.mn_stock = mn_mol - take;
            is.rhod = rh;
            is.mn_steady_mm = [last_mn[0] * 1000.0, last_mn[1] * 1000.0];
            is.mn_end_mm = (mn_mol - take) as f64 / kg_w * 1000.0;
        }
        // WHERE IT LIES
        if v4 {
            let fr = |v: i128, r: i128| if v + r.max(0) > 0 { v as f64 / (v + r.max(0)) as f64 } else { 0.0 };
            let phi_fe = fr(is.vent_fe_mol, is.river_fe_mol);
            let phi = [phi_fe, phi_fe, fr(is.vent_si_mol, is.river_si_mol), phi_fe, fr(is.vent_mn_mol, is.river_mn_mol)];
            let p_sh = [sh[0], sh[1], sh[2], 0, is.rhod[0]];
            let p_dp = [dp[0], dp[1], dp[2], uv, is.rhod[1]];
            let ocean_m2 = tc.ocean_area_km2 * 1.0e6;
            let land_m2 = (EARTH_KM2 * self.spec.planet.area * 1.0e6 - ocean_m2).max(0.0);
            let is4 = self.iron_lay4(t, is, p_sh, p_dp, phi, area_sea_m2, (ocean_m2, land_m2))?;
            row.iron_sea = is4;
            return Ok(());
        }
        let area = self.area_m2();
        let cap = self.set.sea_pile_max_m;
        let age = self.age_ka(t);
        let mut shelf_cols: Vec<usize> = Vec::new();
        let mut deep_cols: Vec<usize> = Vec::new();
        for c in 0..self.cols.len() {
            if self.cols[c].history[t] == Site::Ridge || !(f64::from(self.height[t][self.cols[c].cell]) < 0.0) {
                continue;
            }
            let depth = self.water_depth_m(c, t);
            if !(depth > 0.0) {
                continue;
            }
            if depth <= self.set.shelf_depth_m {
                shelf_cols.push(c);
            } else {
                deep_cols.push(c);
            }
        }
        let phases = [Phase::Siderite, Phase::Greenalite, Phase::Opal, Phase::Goethite];
        // the room of a column: its accommodation under its water and the pile cap
        let room_of = |r: &Realm, c: usize| -> f64 {
            let depth = r.water_depth_m(c, t);
            let acc = if r.set.physics() { r.accommodation_m(c, t, depth) } else { r.shelf_room_m(depth) };
            acc.min((cap - r.pile_m(c)).max(0.0))
        };
        // lay `mol` (siderite, greenalite, opal, goethite) evenly on `cols`, each to its room; returns what was laid by phase, the metres, the
        // columns that took some and the Fe and mass laid
        let lay = |r: &mut Realm, cols: &[usize], mol: [i64; 4]| -> R<([i64; 4], f64, u32, f64, f64)> {
            let mut put_all = [0i64; 4];
            let (mut m_sum, mut k_cols, mut fe_g, mut all_g) = (0.0f64, 0u32, 0.0f64, 0.0f64);
            let k = cols.len() as i64;
            if k == 0 {
                return Ok((put_all, 0.0, 0, 0.0, 0.0));
            }
            let share = [mol[0] / k, mol[1] / k, mol[2] / k, mol[3] / k];
            for &c in cols {
                let mut carb = Layer::new(Origin::Precipitated, age).with_texture(r.set.shelf_porosity_pm, 8);
                let mut mud = Layer::new(Origin::Precipitated, age).with_texture(r.set.shelf_porosity_pm, 8);
                if share[0] > 0 {
                    carb.add(Phase::Siderite, share[0]).map_err(err("iron sea siderite"))?;
                }
                for j in 1..4 {
                    if share[j] > 0 {
                        mud.add(phases[j], share[j]).map_err(err("iron sea mud"))?;
                    }
                }
                let th = island::thickness_m(&carb, area) + island::thickness_m(&mud, area);
                if !(th > 0.0) {
                    continue;
                }
                let room = room_of(r, c);
                let f = if th > room { room / th } else { 1.0 };
                let (carb, mud) = if f < 1.0 { (scaled(&carb, f, 0)?, scaled(&mud, f, 0)?) } else { (carb, mud) };
                let put = [carb.mol_of(Phase::Siderite), mud.mol_of(Phase::Greenalite), mud.mol_of(Phase::Opal), mud.mol_of(Phase::Goethite)];
                if put.iter().all(|&x| x == 0) {
                    continue;
                }
                k_cols += 1;
                m_sum += island::thickness_m(&carb, area) + island::thickness_m(&mud, area);
                for j in 0..4 {
                    put_all[j] += put[j];
                    let p = phases[j];
                    for &(e, cnt) in super::phase::formula(p) {
                        let g = put[j] as f64 * cnt as f64 * atomic_weight(e).unwrap_or(0.0);
                        all_g += g;
                        if e == El::Fe {
                            fe_g += g;
                        }
                    }
                }
                if put[0] > 0 {
                    r.push_bed(c, Bed { layer: carb, kind: Kind::Carbonate, born: t, meta: None, no_assemblage: None })?;
                }
                if put[1..].iter().any(|&x| x > 0) {
                    r.push_bed(c, Bed { layer: mud, kind: Kind::Clastic, born: t, meta: None, no_assemblage: None })?;
                }
            }
            Ok((put_all, m_sum, k_cols, fe_g, all_g))
        };
        // the shelf's
        let want_sh = [sh[0], sh[1], sh[2], 0];
        let (put_sh, m_sh, k_sh, fe_sh, g_sh) = lay(self, &shelf_cols, want_sh)?;
        is.shelf_cols = k_sh;
        is.shelf_m = if k_sh > 0 { m_sh / f64::from(k_sh) } else { 0.0 };
        is.wt_fe[0] = if g_sh > 0.0 { 100.0 * fe_sh / g_sh } else { 0.0 };
        // the deep floor's: the deep precipitate, the UV's goethite and the shelf's spill; the window's deep columns take their area's part
        let spill = [want_sh[0] - put_sh[0], want_sh[1] - put_sh[1], want_sh[2] - put_sh[2], 0];
        is.shelf_spill_mol = spill.iter().zip(phases.iter()).map(|(&m, &p)| super::phase::formula(p).iter().map(|x| i128::from(m) * i128::from(x.1)).sum::<i128>()).sum();
        let floor_m2 = area_sea_m2.max(1.0);
        let win = ((deep_cols.len() as f64 * area) / floor_m2).min(1.0);
        // the shelf's spill goes down the window's own slope (the realm's coast is its share's), not over the share's floor: first the deep
        // columns whose floor stays (the coast's ground), then the rest
        let slope_cols: Vec<usize> = deep_cols.iter().copied().filter(|&c| !matches!(self.floor.get(t).map(|v| v[c]), Some(Some(_)))).collect();
        let (put_sl, m_sl, k_sl, fe_sl, g_sl) = lay(self, &slope_cols, spill)?;
        is.slope_cols = k_sl;
        is.slope_m = if k_sl > 0 { m_sl / f64::from(k_sl) } else { 0.0 };
        is.wt_fe[1] = if g_sl > 0.0 { 100.0 * fe_sl / g_sl } else { 0.0 };
        // the deep precipitate and the UV's goethite fall on the whole floor, the window's deep columns taking their area's part, with what
        // the slope could not hold
        let all_dp = [dp[0] + spill[0] - put_sl[0], dp[1] + spill[1] - put_sl[1], dp[2] + spill[2] - put_sl[2], uv];
        let want_dp = [0, 1, 2, 3].map(|j| floor([dp[0], dp[1], dp[2], uv][j] as f64 * win) as i64 + spill[j] - put_sl[j]);
        let (put_dp, m_dp, k_dp, fe_dp, g_dp) = lay(self, &deep_cols, want_dp)?;
        is.deep_cols = k_dp;
        is.deep_m = if k_dp > 0 { m_dp / f64::from(k_dp) } else { 0.0 };
        is.wt_fe[2] = if g_dp > 0.0 { 100.0 * fe_dp / g_dp } else { 0.0 };
        // the rest falls beyond the window, and its plates carry it to the trenches
        for j in 0..4 {
            let left = all_dp[j] - put_dp[j];
            for &(e, cnt) in super::phase::formula(phases[j]) {
                let d = i128::from(left) * i128::from(cnt);
                self.slab[el(e)] += d;
                is.slab_mol += d;
            }
        }
        is.laid_cols = k_sh + k_sl + k_dp;
        is.laid_m = if is.laid_cols > 0 { (m_sh + m_sl + m_dp) / f64::from(is.laid_cols) } else { 0.0 };
        row.iron_sea = is;
        Ok(())
    }

    /// The ground metres a metre of a bed of density `rho_b` (kg/m3) takes of column `c`'s water in epoch `t` (Airy with the plate's share of
    /// its own load, `accommodation_m`'s `rise`).
    fn rise_per_m(&self, c: usize, t: usize, rho_b: f64) -> f64 {
        let rho_m = self.rho_mantle_at(t);
        let w = self.self_w_at(t, c);
        ((1.0 - w * rho_b / rho_m) / (1.0 - w * RHO_SEA / rho_m)).max(1.0e-3)
    }

    /// The beds the epoch has laid on top of column `c` that fill its water (debris, carbonate, salt, regolith: `accommodation_m`'s `used`):
    /// their indices, top first, and the ground metres they took.
    fn epoch_fill(&self, c: usize, t: usize) -> (Vec<usize>, f64) {
        let area = self.area_m2();
        let beds = &self.cols[c].beds;
        let mut idx = Vec::new();
        let mut g = 0.0;
        for i in (0..beds.len()).rev() {
            let b = &beds[i];
            if b.born != t {
                break;
            }
            if matches!(b.kind, Kind::Clastic | Kind::Carbonate | Kind::Evaporite | Kind::Regolith) {
                idx.push(i);
                g += self.rise_per_m(c, t, heat::bulk_density_kg_m3(&b.layer)) * island::thickness_m(&b.layer, area);
            }
        }
        (idx, g)
    }

    /// The thickness of a column's cover (the beds on the crust: lava, debris, carbonate, salt, regolith; `Kind::on_surface`), m.
    pub fn cover_m(&self, c: usize) -> f64 {
        let a = self.area_m2();
        self.cols[c].beds.iter().filter(|b| b.kind.on_surface()).map(|b| island::thickness_m(&b.layer, a)).sum()
    }

    /// ANOXIC v4, WHERE THE IRON FORMATION LIES (`IronSea4`; module doc). `p_sh` and `p_dp` are the moles the realm's share of the open ocean
    /// precipitated over the epoch on the shelf and in the deep (siderite, greenalite, opal, goethite, rhodochrosite; booked out of the
    /// ocean, the sea and the air by `iron_sea3`), `phi` each phase's share that came from the vents (its element's vent supply over vent and
    /// river), `share_floor_m2` the share's sea floor (its share of the planet's ocean area).
    ///  * THE SHARE. The share's precipitate stands for the planet's per area of floor: the vents' part of it falls on the window's floor at
    ///    the planet's rate per area of shelf (the shelf `shelf_share` of the floor) and of deep floor, not the share's whole on the window's
    ///    few columns (v3: the share's floor is ~200 km2, the window's sea a few thousand); the rivers' part is the window's own rivers' and
    ///    falls on the window, as v3's. What the window takes beyond the share's precipitate is the planet's ocean beyond the window: its
    ///    Fe, Si and Mn from the planet's store (`gone`, which the vents draw on), the carbonates' C and two O from the air, every other atom
    ///    from the open ocean's water; what the window does not take of the share's goes to the share's floor beyond the window, the
    ///    planet's slab (v3).
    ///  * THE SHARED ROOM. A sea column's room in the epoch is the water it starts the epoch under (the ground's subsidence since the last
    ///    epoch's fill: `water_depth_m`), and what the epoch brings it shares it: the rivers' debris and the shelf's carbonate were laid
    ///    first in the epoch's order, but over twenty million years they and the iron sea's precipitate arrive together, so where all of
    ///    them do not fit each keeps the share of the room its own volume asks for (in ground metres: a bed's metre takes `rise_per_m` of the
    ///    water). What the iron sea's share displaces of the epoch's debris and carbonate goes down the slope: the window's deep columns,
    ///    those whose floor stays first, each to its room; what no column has room for to the planet's slab. The pile cap
    ///    (`sea_pile_max_m`) bounds the cover, not the crust under it (v3's cap counted the continent's 10 km of basement).
    ///  * THE COMPACTION (`compact4`).
    fn iron_lay4(&mut self, t: usize, mut is: IronSea, p_sh: [i64; 5], p_dp: [i64; 5], phi: [f64; 5], share_floor_m2: f64, (ocean_m2, land_m2): (f64, f64)) -> R<IronSea> {
        let set4 = self.set.iron4.clone();
        let area = self.area_m2();
        let cap = self.set.sea_pile_max_m;
        let age = self.age_ka(t);
        let phases = [Phase::Siderite, Phase::Greenalite, Phase::Opal, Phase::Goethite, Phase::Rhodochrosite];
        let mut shelf_cols: Vec<usize> = Vec::new();
        let mut deep_cols: Vec<usize> = Vec::new();
        for c in 0..self.cols.len() {
            if self.cols[c].history[t] == Site::Ridge || !(f64::from(self.height[t][self.cols[c].cell]) < 0.0) {
                continue;
            }
            let depth = self.water_depth_m(c, t);
            if !(depth > 0.0) {
                continue;
            }
            if depth <= self.set.shelf_depth_m {
                shelf_cols.push(c);
            } else {
                deep_cols.push(c);
            }
        }
        let slope_cols: Vec<usize> = deep_cols.iter().copied().filter(|&c| !matches!(self.floor.get(t).map(|v| v[c]), Some(Some(_)))).collect();
        // the deep floor that turns over takes the deep's part after the slope
        let mut deep_order = slope_cols.clone();
        deep_order.extend(deep_cols.iter().copied().filter(|c| !slope_cols.contains(c)));
        // THE SHARE
        let (a_sh_win, a_dp_win) = (shelf_cols.len() as f64 * area, deep_cols.len() as f64 * area);
        let (a_sh, a_dp) = (share_floor_m2 * set4.shelf_share, share_floor_m2 * (1.0 - set4.shelf_share));
        is.win_km2 = [a_sh_win * 1.0e-6, a_dp_win * 1.0e-6];
        is.share_km2 = [a_sh * 1.0e-6, a_dp * 1.0e-6];
        let (k_sh, k_dp) = (if a_sh > 0.0 { a_sh_win / a_sh } else { 0.0 }, if a_dp > 0.0 { a_dp_win / a_dp } else { 0.0 });
        // the rivers' part: the window's land stands for the planet's (its rivers' load per area of land), and the ocean mixes it over the
        // planet's floor in a thousand years, so the window's floor takes the planet's rivers' per area of floor
        let land_win = (0..self.cols.len()).filter(|&c| self.height[t][self.cols[c].cell] >= 0).count() as f64 * area;
        let per_land = if land_win > 0.0 { land_m2 / land_win } else { 0.0 };
        let (r_sh, r_dp) = (
            if ocean_m2 > 0.0 { per_land * a_sh_win / (ocean_m2 * set4.shelf_share) } else { 0.0 },
            if ocean_m2 > 0.0 { per_land * a_dp_win / (ocean_m2 * (1.0 - set4.shelf_share)) } else { 0.0 },
        );
        is.river_k = [r_sh, r_dp];
        let mut want_sh = [0i64; 5];
        let mut want_dp = [0i64; 5];
        for j in 0..5 {
            want_sh[j] = floor(p_sh[j] as f64 * ((1.0 - phi[j]) * r_sh + phi[j] * k_sh)) as i64;
            want_dp[j] = floor(p_dp[j] as f64 * ((1.0 - phi[j]) * r_dp + phi[j] * k_dp)) as i64;
        }
        // what the planet's store can give of the Fe, Si and Mn beyond the share's: the extra scaled down to it if it cannot
        let metal = [El::Fe, El::Si, El::Mn];
        let mut need = [0i128; 3];
        for j in 0..5 {
            let extra = i128::from((want_sh[j] + want_dp[j] - p_sh[j] - p_dp[j]).max(0));
            for &(e, k) in super::phase::formula(phases[j]) {
                if let Some(m) = metal.iter().position(|&x| x == e) {
                    need[m] += extra * i128::from(k);
                }
            }
        }
        let s = (0..3).filter(|&m| need[m] > 0).map(|m| self.gone[el(metal[m])].max(0) as f64 / need[m] as f64).fold(1.0f64, f64::min).min(1.0);
        if s < 1.0 {
            for j in 0..5 {
                let (p, w) = (p_sh[j] + p_dp[j], want_sh[j] + want_dp[j]);
                if w > p {
                    let q = (p as f64 + s * (w - p) as f64) / w as f64;
                    want_sh[j] = floor(want_sh[j] as f64 * q) as i64;
                    want_dp[j] = floor(want_dp[j] as f64 * q) as i64;
                }
            }
        }
        // THE SHARED ROOM: lay `mol` evenly on `cols`, each to its share of its room and the cover's cap; the epoch's debris and carbonate it
        // displaces are returned (with their kind), with what was laid by phase, the metres, the columns, the Fe and all grams laid, and the
        // share of the room the old beds kept (summed, and the columns where they gave some)
        type Laid = ([i64; 5], f64, u32, f64, f64, Vec<(Layer, Kind)>, f64, u32);
        let lay = |r: &mut Realm, cols: &[usize], mol: [i64; 5]| -> R<Laid> {
            let mut put_all = [0i64; 5];
            let (mut m_sum, mut k_cols, mut fe_g, mut all_g, mut kept_sum, mut k_give) = (0.0f64, 0u32, 0.0f64, 0.0f64, 0.0f64, 0u32);
            let mut out: Vec<(Layer, Kind)> = Vec::new();
            let k = cols.len() as i64;
            if k == 0 {
                return Ok((put_all, 0.0, 0, 0.0, 0.0, out, 0.0, 0));
            }
            let share = mol.map(|m| m.max(0) / k);
            for &c in cols {
                // one bed of the epoch's whole precipitate (its phases fall together over the epoch)
                let mut bed = Layer::new(Origin::Precipitated, age).with_texture(r.set.shelf_porosity_pm, 8);
                for j in 0..5 {
                    if share[j] > 0 {
                        bed.add(phases[j], share[j]).map_err(err("iron sea v4 bed"))?;
                    }
                }
                let h_b = island::thickness_m(&bed, area);
                if !(h_b > 0.0) {
                    continue;
                }
                let depth = r.water_depth_m(c, t);
                let w_g = r.rise_per_m(c, t, heat::bulk_density_kg_m3(&bed)) * h_b;
                let (idx, u_g) = r.epoch_fill(c, t);
                let f = if u_g + w_g > depth { (depth / (u_g + w_g)).clamp(0.0, 1.0) } else { 1.0 };
                // the cover's cap bounds what the iron sea adds
                let cap_room = (cap - r.cover_m(c)).max(0.0);
                let f_i = f.min(cap_room / h_b);
                if f < 1.0 && !idx.is_empty() {
                    kept_sum += f;
                    k_give += 1;
                    for &i in &idx {
                        let kind = r.cols[c].beds[i].kind;
                        let part = carve(&mut r.cols[c].beds[i].layer, 1.0 - f);
                        if !layer_empty(&part) {
                            is_th_add(&mut out, part, kind);
                        }
                    }
                    r.cols[c].beds.retain(|b| !layer_empty(&b.layer));
                }
                let bed = if f_i < 1.0 { scaled(&bed, f_i, 0)? } else { bed };
                let put: [i64; 5] = std::array::from_fn(|j| bed.mol_of(phases[j]));
                if put.iter().all(|&x| x == 0) {
                    continue;
                }
                k_cols += 1;
                m_sum += island::thickness_m(&bed, area);
                for j in 0..5 {
                    put_all[j] += put[j];
                    for &(e, cnt) in super::phase::formula(phases[j]) {
                        let g = put[j] as f64 * cnt as f64 * atomic_weight(e).unwrap_or(0.0);
                        all_g += g;
                        if e == El::Fe {
                            fe_g += g;
                        }
                    }
                }
                // a carbonate where the carbonates make most of its solid volume, else a chemical mud (`Kind::Clastic`, as v3's)
                // (each phase's volume as the bed's thickness counts it: opal and greenalite have no molar volume and go by their mass)
                let vol = |j: usize| {
                    let mut l = Layer::new(Origin::Precipitated, age);
                    if put[j] > 0 {
                        l.add(phases[j], put[j]).expect("whole moles");
                    }
                    island::bulk_volume_m3(&l)
                };
                let kind = if vol(0) + vol(4) >= vol(1) + vol(2) + vol(3) { Kind::Carbonate } else { Kind::Clastic };
                r.push_bed(c, Bed { layer: bed, kind, born: t, meta: None, no_assemblage: None })?;
            }
            Ok((put_all, m_sum, k_cols, fe_g, all_g, out, kept_sum, k_give))
        };
        let mut displaced: Vec<(Layer, Kind)> = Vec::new();
        // the shelf's
        let (put_sh, m_sh, k_sh_c, fe_sh, g_sh, d1, kept1, kg1) = lay(self, &shelf_cols, want_sh)?;
        displaced.extend(d1);
        is.shelf_cols = k_sh_c;
        is.shelf_m = if k_sh_c > 0 { m_sh / f64::from(k_sh_c) } else { 0.0 };
        is.wt_fe[0] = if g_sh > 0.0 { 100.0 * fe_sh / g_sh } else { 0.0 };
        is.shelf_kept_share = if kg1 > 0 { kept1 / f64::from(kg1) } else { 1.0 };
        // what the window's shelf could not hold goes down its slope (v3), then the deep floor's own part
        let spill: [i64; 5] = std::array::from_fn(|j| want_sh[j] - put_sh[j]);
        is.shelf_spill_mol = (0..5).map(|j| super::phase::formula(phases[j]).iter().map(|x| i128::from(spill[j]) * i128::from(x.1)).sum::<i128>()).sum();
        let (put_sl, m_sl, k_sl, fe_sl, g_sl, d2, _, _) = lay(self, &slope_cols, spill)?;
        displaced.extend(d2);
        is.slope_cols = k_sl;
        is.slope_m = if k_sl > 0 { m_sl / f64::from(k_sl) } else { 0.0 };
        is.wt_fe[1] = if g_sl > 0.0 { 100.0 * fe_sl / g_sl } else { 0.0 };
        let rest: [i64; 5] = std::array::from_fn(|j| want_dp[j] + spill[j] - put_sl[j]);
        let (put_dp, m_dp, k_dp_c, fe_dp, g_dp, d3, _, _) = lay(self, &deep_order, rest)?;
        displaced.extend(d3);
        is.deep_cols = k_dp_c;
        is.deep_m = if k_dp_c > 0 { m_dp / f64::from(k_dp_c) } else { 0.0 };
        is.wt_fe[2] = if g_dp > 0.0 { 100.0 * fe_dp / g_dp } else { 0.0 };
        is.laid_cols = k_sh_c + k_sl + k_dp_c;
        is.laid_m = if is.laid_cols > 0 { (m_sh + m_sl + m_dp) / f64::from(is.laid_cols) } else { 0.0 };
        // the book of what the window kept against the share's precipitate
        for j in 0..5 {
            let laid = put_sh[j] + put_sl[j] + put_dp[j];
            is.kept[j] = laid;
            let p = p_sh[j] + p_dp[j];
            let d = i128::from(p - laid);
            for &(e, cnt) in super::phase::formula(phases[j]) {
                let n = d * i128::from(cnt);
                if d >= 0 {
                    // the share's precipitate the window did not take: its floor beyond the window, to the slab (v3)
                    self.slab[el(e)] += n;
                    is.slab_mol += n;
                } else if metal.contains(&e) {
                    // drawn from the planet beyond the window (n < 0)
                    self.gone[el(e)] += n;
                    is.drawn_mol -= n;
                } else if matches!(phases[j], Phase::Siderite | Phase::Rhodochrosite) && (e == El::C || e == El::O) {
                    let from_air = if e == El::C { n } else { 2 * d };
                    self.air[el(e)] += from_air;
                    is.drawn_mol -= from_air;
                    if e == El::O {
                        self.ocean[el(e)] += n - from_air;
                        is.drawn_mol -= n - from_air;
                    }
                } else {
                    self.ocean[el(e)] += n;
                    is.drawn_mol -= n;
                }
            }
        }
        // the displaced debris and carbonate go down the slope: the deep columns in order, each an even part to its room
        let mut to_slab = [0i128; N_EL];
        for (mut layer, kind) in displaced {
            let th0 = island::thickness_m(&layer, area);
            is.displaced_m += th0;
            let n = deep_order.len();
            for (i, &c) in deep_order.iter().enumerate() {
                if layer_empty(&layer) {
                    break;
                }
                let f = 1.0 / (n - i) as f64;
                let mut part = carve(&mut layer, f);
                let th = island::thickness_m(&part, area);
                let depth = self.water_depth_m(c, t);
                let room = self.accommodation_m(c, t, depth).min((cap - self.cover_m(c)).max(0.0));
                if th > room {
                    let back = carve(&mut part, if th > 0.0 { 1.0 - room / th } else { 1.0 });
                    absorb(&mut layer, &back)?;
                }
                if !layer_empty(&part) {
                    self.push_bed(c, Bed { layer: part, kind, born: t, meta: None, no_assemblage: None })?;
                }
            }
            if !layer_empty(&layer) {
                let w = layer.elements_wide().map_err(err("a displaced bed"))?;
                for k in 0..N_EL {
                    to_slab[k] += w[k];
                }
            }
        }
        for k in 0..N_EL {
            self.slab[k] += to_slab[k];
            is.displaced_slab_mol += to_slab[k];
        }
        // THE COMPACTION
        self.compact4(&mut is)?;
        Ok(is)
    }

    /// ANOXIC v4, THE COMPACTION (Athy's law; `IronSea4::athy_*`): every column's buried debris and carbonate (`Kind::Clastic` and
    /// `Kind::Carbonate`, the iron sea's beds among them) takes the porosity its depth below the column's top allows, phi0 exp(-c z) at the
    /// bed's middle, where that is under what it has (a bed never opens again); its solids keep their moles, so the column thins by the pore
    /// space it lost (room for the next epoch's sediment where the ground sinks with it), and pore water beyond the new pore space goes to the
    /// sea (H and O, its solutes with it in proportion), exactly. Top bed first: a bed's depth is the compacted thickness above it.
    // judgment: the iron sea's mud (chert, greenalite, siderite) compacts as shale (no Athy fit for a chemical mud was read); the realm's
    // debris is a mix of grains and clay, taken as shale; an evaporite, a lava and the crust do not compact by this law.
    fn compact4(&mut self, is: &mut IronSea) -> R<()> {
        let area = self.area_m2();
        let (sh, ch) = (self.set.iron4.athy_shale, self.set.iron4.athy_chalk);
        let mut to_sea = [0i128; N_EL];
        for c in 0..self.cols.len() {
            let mut z = 0.0f64;
            let n = self.cols[c].beds.len();
            for i in (0..n).rev() {
                let b = &mut self.cols[c].beds[i];
                let h0 = island::thickness_m(&b.layer, area);
                let law = match b.kind {
                    Kind::Clastic => Some(sh),
                    Kind::Carbonate => Some(ch),
                    _ => None,
                };
                if let Some((phi0, c_km)) = law {
                    let phi_now = f64::from(b.layer.porosity_pm) / 1000.0;
                    // the bed's middle after compaction: solve on its solid thickness (its pore space is what changes)
                    let solid = h0 * (1.0 - phi_now);
                    let mut phi = phi_now;
                    for _ in 0..20 {
                        let h = solid / (1.0 - phi).max(1.0e-6);
                        phi = (phi0 * exp(-c_km * (z + 0.5 * h) * 1.0e-3)).min(phi_now);
                    }
                    let pm = floor(phi * 1000.0) as u16;
                    if pm < b.layer.porosity_pm {
                        b.layer.porosity_pm = pm;
                        let h1 = island::thickness_m(&b.layer, area);
                        is.compact_m += h0 - h1;
                        // pore water beyond the pore space now (judgment: at sea water's density)
                        let pore_mol = (h1 * area * (f64::from(pm) / 1000.0) * RHO_SEA * 1000.0 / M_H2O) as i64;
                        if b.layer.pore_water > pore_mol {
                            let w0 = b.layer.pore_water;
                            let out_w = w0 - pore_mol;
                            b.layer.pore_water = pore_mol;
                            to_sea[el(El::H)] += 2 * i128::from(out_w);
                            to_sea[el(El::O)] += i128::from(out_w);
                            is.compact_water_mol += i128::from(out_w);
                            for k in 0..N_EL {
                                let sol = b.layer.solutes[k];
                                if sol > 0 {
                                    let go = (i128::from(sol) * i128::from(out_w) / i128::from(w0)) as i64;
                                    b.layer.solutes[k] -= go;
                                    to_sea[k] += i128::from(go);
                                }
                            }
                        }
                        z += h1;
                        continue;
                    }
                }
                z += h0;
            }
        }
        for k in 0..N_EL {
            add_to(&mut self.sea, k, to_sea[k])?;
        }
        Ok(())
    }

    // --- THE PAN: a closed basin's evaporites ---

    /// The salt the epoch's rain and river reach goes into solution (a land column's soluble evaporites:
    /// the beds of `Kind::Evaporite` within `need_m` of rock of the top of its stack (the salt above
    /// them is gone), the depth the epoch's
    /// denudation strips, and the salts held by their formulas, `Column::minerals`, which are at the
    /// surface of the basin). The weathering of a land layer is a quasi-steady column of rock and a
    /// little water (`denude`): a bed of halite is not that, and a bed of salt does not outlive 20 Myr of
    /// rain at the surface. Its elements, crystal water included, are the lake's of a closed basin (the
    /// column's `pan`: THE PAN evaporates them again with the epoch's new load, and the basin lays them
    /// anew) and the sea's where the river runs to the sea, exactly. A bed deeper than the epoch's
    /// stripping, under the cover the basin's debris laid on it, is kept.
    fn dissolve_evaporites(&mut self, c: usize, need_m: f64, fate: Fate, row: &mut EpochRow) -> R<()> {
        let area = self.area_m2();
        let mut taken: [i128; N_EL] = [0; N_EL];
        let mut depth = 0.0;
        let mut keep: Vec<Bed> = Vec::with_capacity(self.cols[c].beds.len());
        let beds = std::mem::take(&mut self.cols[c].beds);
        for b in beds.into_iter().rev() {
            let th = island::thickness_m(&b.layer, area);
            if b.kind == Kind::Evaporite && depth < need_m {
                // gone: the bed under it is the surface now, so its thickness does not count in the depth
                let w = b.layer.elements_wide().map_err(err("a soluble evaporite"))?;
                for i in 0..N_EL {
                    taken[i] += w[i];
                }
            } else {
                keep.push(b);
                depth += th;
            }
        }
        keep.reverse();
        self.cols[c].beds = keep;
        for (salt, n) in std::mem::take(&mut self.cols[c].minerals) {
            for (e, k) in salt.elements() {
                taken[el(e)] += i128::from(k) * i128::from(n);
            }
        }
        let total: i128 = taken.iter().sum();
        if total == 0 {
            return Ok(());
        }
        if fate == Fate::Closed {
            row.evaporite_to_pan_mol += total;
            for i in 0..N_EL {
                self.cols[c].pan[i] += taken[i];
            }
        } else {
            row.evaporite_to_sea_mol += total;
            for i in 0..N_EL {
                add_to(&mut self.sea, i, taken[i])?;
            }
        }
        Ok(())
    }

    /// THE PAN of the epoch, run when every land column has been finished (the
    /// basins' loads are laid on their columns). Every column that holds a pan
    /// (`Column::pan`: the rivers' dissolved load, and the bittern the epochs
    /// before left) is looked at in this epoch's drainage:
    ///  * its basin is still closed (its river ends in a closed lake): the pans
    ///    of the basin's columns are one brine, evaporated here (`lay_pans`);
    ///  * its basin is open now (the lake spills, or the column is not a
    ///    basin's any more): the pan goes down the river to the sea, element
    ///    by element, exactly (as every river's solutes do, `land_finish`).
    fn evaporate_pans(&mut self, t: usize, drain: &Drainage, runoff: f64, row: &mut EpochRow) -> R<()> {
        let routes = self.routes[t].clone();
        let mut by_sink: BTreeMap<u32, Vec<usize>> = BTreeMap::new();
        for c in 0..self.cols.len() {
            if self.cols[c].pan.iter().all(|&x| x == 0) {
                continue;
            }
            if routes[c].fate == Fate::Closed {
                by_sink.entry(routes[c].end).or_default().push(c);
            } else {
                let pan = std::mem::replace(&mut self.cols[c].pan, [0; N_EL]);
                for i in 0..N_EL {
                    add_to(&mut self.sea, i, pan[i])?;
                    row.pan_spilled_mol += pan[i];
                }
                row.pan_spilled_cols += 1;
            }
        }
        let mut jobs: Vec<PanJob> = Vec::with_capacity(by_sink.len());
        for (sink, holders) in by_sink {
            let (sx, sy) = ((sink as i32) % W, (sink as i32) / W);
            // the basin's columns, the nearest the lowest cell first (`closed_basin`'s rule)
            let mut order: Vec<usize> = (0..self.cols.len()).filter(|&k| routes[k].fate == Fate::Closed && routes[k].end == sink).collect();
            order.sort_by_key(|&k| {
                let (x, y) = self.cols[k].at;
                ((x - sx).pow(2) + (y - sy).pow(2), k)
            });
            let (lake_cells, catch) = drain.basins.iter().find(|b| b.fate == Fate::Closed && b.end == sink).map_or((0, 0), |b| (b.lake_cells, b.area_km2));
            // The lake the evaporites are laid on is the lake at its balance, where its evaporation
            // (`lake_evap_m_yr` over its area) is what the catchment's runoff brings, never more than the
            // lake when full; in the sample's columns (a column is `map_scale` cells of the map).
            let lake_now = (runoff * f64::from(catch) / self.set.lake_evap_m_yr).min(f64::from(lake_cells));
            let k = (round(lake_now / self.map_scale) as usize).clamp(1, order.len());
            // The water the epoch's rain brought through the basin's sampled columns, mol.
            let inflow = runoff * order.len() as f64 * self.area_m2() * self.set.epoch_years * 1000.0 * brine::MOL_PER_KG;
            jobs.push(self.pan_job(sink, holders, order, k, lake_cells, catch, inflow)?);
        }
        self.lay_pans(jobs, t, row)
    }

    /// One basin's pan as a brine for `brine::evaporate_salts`: the seven
    /// components of the Pitzer model (Na, K, Mg, Ca, Cl, S, C) of the pans of
    /// the columns that hold one, its oxygen and hydrogen as the model dresses them
    /// (`brine::dress`, never more than the pan has), in `water` moles of water.
    fn pan_job(&self, sink: u32, holders: Vec<usize>, order: Vec<usize>, k: usize, lake_cells: u32, catch: u32, inflow: f64) -> R<PanJob> {
        let mut pan = [0i128; N_EL];
        for &c in &holders {
            for i in 0..N_EL {
                pan[i] += self.cols[c].pan[i];
            }
        }
        let fit = |i: usize| i64::try_from(pan[i]).map_err(|_| format!("the pan at {sink} holds {:?} beyond an i64", ELS[i]));
        let mut b = [0i64; N_EL];
        for e in [El::Na, El::K, El::Mg, El::Ca, El::Cl, El::S, El::C, El::Si] {
            b[el(e)] = fit(el(e))?;
        }
        brine::dress(&mut b);
        b[el(El::O)] = b[el(El::O)].min(fit(el(El::O))?);
        b[el(El::H)] = b[el(El::H)].min(fit(el(El::H))?);
        let cap = self.set.pan_water_max_mol;
        let water = if inflow >= cap as f64 { cap } else { (floor(inflow) as i64).max(2) };
        let p_co2 = self.set.pan_gas.then(|| self.carbon.th.p_co2_bar() / 1.01325);
        #[cfg(test)]
        audit::pan(self.t_next, sink, &b, water, p_co2, holders.len(), order.len(), inflow);
        Ok(PanJob { sink, holders, order, k, lake_cells, catch_cells: catch, pan, brine: b, water, inflow, capped: inflow > cap as f64, p_co2, out: None })
    }

    /// Evaporate the jobs' brines (on all the machine's threads: they are independent) and lay what saturates.
    ///
    /// THE RULE. A basin's whole epoch of inflow is one batch (the lake's inflow, 20 Myr of rain, is
    /// evaporated, and each salt, once laid, is out of reach: fractional crystallisation,
    /// `brine::evaporate_salts_gas` over `LAKE_SALTS`, held with the air's CO2): the pan's solutes in `water` moles of water,
    /// concentrated in steps of 0.25 % of the water along the Pitzer sequence until the data run out
    /// (ionic strength 25) or the water is gone. What saturates is laid as beds on the basin's lowest columns,
    /// one bed of each salt, in the order it was first laid (the first at the bottom), whole moles, shared
    /// over the `k` columns nearest the lake's lowest cell, `k` the lake at its balance in sampled columns
    /// (at least one): the lake's floor is the thickness's area. Calcite and aragonite are a
    /// `Kind::Carbonate` bed (lacustrine limestone), the rest `Kind::Evaporite`. What does not saturate stays
    /// in the pan of the lowest column: the bittern, the dissolved silica and what else the pan holds that
    /// `brine` has no salt for. The book: the pan loses exactly the elements the beds gain, less their water of
    /// crystallisation, which the sea gives (the sea gives the weathering's water the same way, `land_finish`);
    /// the rain that fed the lake and the vapour it left in are the water cycle's, not the book's.
    fn lay_pans(&mut self, mut jobs: Vec<PanJob>, t: usize, row: &mut EpochRow) -> R<()> {
        run_pans(&mut jobs, self.set.pan_evaporated, self.set.threads);
        let (age, area) = (self.age_ka(t), self.area_m2());
        for mut j in jobs {
            let (ev, b1, w1, ionic, stop) = j.out.take().expect("the pan was evaporated");
            // what the salts took of the pan
            let mut left = j.pan;
            let mut dissolved = 0i128;
            let mut took = [0i128; N_EL];
            // (a brine whose alkalinity is more than its carbonate carries has the water's own hydrogen taken off it as
            // H+ in `brine::dress`, so its salts can take more H, or O, than the pan holds as such: the water cycle
            // gives the rest, as it gives the rain and the crystal water, exactly: `owed`)
            let mut owed = [0i128; N_EL];
            for i in 0..N_EL {
                let d = i128::from(j.brine[i]) - i128::from(b1[i]);
                took[i] = d;
                left[i] -= d;
                dissolved += d;
                if left[i] < 0 && (i == el(El::H) || i == el(El::O)) {
                    owed[i] = -left[i];
                    left[i] = 0;
                }
                if left[i] < 0 {
                    return Err(format!("the pan of the basin at cell {} would hold {:?} below zero after its salts ({d} of {})", j.sink, ELS[i], j.pan[i]));
                }
            }
            // the salts in the order they were first laid
            let mut seq: Vec<(Salt, f64)> = Vec::new();
            for e in &ev.events {
                if e.mol > 0 && !seq.iter().any(|s| s.0 == e.salt) {
                    // (the water the brine hydrates its CO2 with moves `water_after` by parts per thousand: the factor is
                    // kept from falling, and never under 1)
                    let prev = seq.last().map_or(1.0, |x| x.1);
                    seq.push((e.salt, (j.water as f64 / e.water_after.max(1) as f64).max(prev)));
                }
            }
            let kcols = j.k.min(j.order.len()).max(1);
            let co2 = ev.co2_in;
            let mut salts: Vec<PanSalt> = Vec::new();
            let mut laid_el = [0i128; N_EL];
            let mut hydration = 0i64;
            for &(salt, cf) in &seq {
                let n = ev.laid.iter().find(|x| x.0 == salt).map_or(0, |x| x.1);
                if n <= 0 {
                    continue;
                }
                let phase = salt.phase();
                let mut thickness_m = 0.0;
                for (q, &col) in j.order[..kcols].iter().enumerate() {
                    let nc = n / kcols as i64 + i64::from((q as i64) < n % kcols as i64);
                    if nc == 0 {
                        continue;
                    }
                    if let Some(phase) = phase {
                        let mut layer = Layer::new(Origin::Evaporated, age).with_texture(self.set.pan_porosity_pm, self.set.pan_grain_log2_um);
                        layer.add(phase, nc).map_err(err("evaporite"))?;
                        if q == 0 {
                            thickness_m = island::thickness_m(&layer, area);
                        }
                        let w = layer.elements_wide().map_err(err("evaporite"))?;
                        for i in 0..N_EL {
                            laid_el[i] += w[i];
                        }
                        let kind = if matches!(salt, Salt::Calcite | Salt::Aragonite) { Kind::Carbonate } else { Kind::Evaporite };
                        self.cols[col].beds.push(Bed { layer, kind, born: t, meta: None, no_assemblage: None });
                    } else {
                        // a salt the table has no phase for: held by its formula, exactly
                        for (e, k) in salt.elements() {
                            laid_el[el(e)] += i128::from(k) * i128::from(nc);
                        }
                        match self.cols[col].minerals.iter_mut().find(|m| m.0 == salt) {
                            Some(m) => m.1 += nc,
                            None => self.cols[col].minerals.push((salt, nc)),
                        }
                    }
                }
                hydration += n * i64::from(salt.water());
                salts.push(PanSalt { salt, phase, mol: n, thickness_m, first_cf: cf });
            }
            // the salts hold what the pan lost, less what the brine took from the air for its carbonate
            // (C, 3 O and 2 H a mole of CO2: `brine::exchange_co2`), and the water of crystallisation
            for i in 0..N_EL {
                let exch = match i {
                    x if x == el(El::C) => i128::from(co2),
                    x if x == el(El::O) => 3 * i128::from(co2),
                    x if x == el(El::H) => 2 * i128::from(co2),
                    _ => 0,
                };
                let water = match i {
                    x if x == el(El::H) => 2 * i128::from(hydration),
                    x if x == el(El::O) => i128::from(hydration),
                    _ => 0,
                };
                if laid_el[i] != took[i] + exch + water {
                    return Err(format!("the beds of the basin at cell {} hold {} of {:?}, the pan lost {} (the air gave {}) and the water {}", j.sink, laid_el[i], ELS[i], took[i], exch, water));
                }
            }
            // the sea gives the water of crystallisation and of the CO2 the brine hydrated, the air the
            // CO2 itself
            add_to(&mut self.sea, el(El::H), -2 * (i128::from(hydration) + i128::from(co2)) - owed[el(El::H)])?;
            add_to(&mut self.sea, el(El::O), -(i128::from(hydration) + i128::from(co2)) - owed[el(El::O)])?;
            self.air[el(El::C)] -= i128::from(co2);
            self.air[el(El::O)] -= 2 * i128::from(co2);
            for &c in &j.holders {
                self.cols[c].pan = [0; N_EL];
            }
            self.cols[j.order[0]].pan = left;
            row.pan_salt_mol += dissolved;
            row.pan_owed_mol += owed.iter().sum::<i128>();
            row.pan_water_mol += i128::from(hydration);
            row.pans.push(PanRow {
                sink: j.sink,
                members: j.order.len() as u32,
                lake_cells: j.lake_cells,
                catch_cells: j.catch_cells,
                cols: j.order[..kcols].to_vec(),
                t_k: row.t_k,
                inflow_water_mol: j.inflow,
                water_mol: j.water,
                water_left_mol: w1,
                ionic,
                stop,
                capped: j.capped,
                pan_mol: j.pan.iter().sum(),
                dissolved_mol: dissolved,
                salts,
                hydration_mol: hydration,
                p_co2_atm: j.p_co2,
                co2_in_mol: co2,
                ph_end: brine::speciation(&b1, w1).ph(),
                inflow_mole_pct: inflow_mole_pct(&j.brine, j.water),
                bittern: (0..N_EL).filter(|&i| left[i] != 0).map(|i| (ELS[i], left[i])).collect(),
            });
        }
        Ok(())
    }

    // --- the burial ---

    /// Heat and pressure at the middle of every bed of the column:
    /// `(bed index, mid depth m, p kbar, t K)`, top bed first.
    fn burial(&self, c: usize, t: usize) -> Option<Vec<(usize, f64, f64, f64)>> {
        let col = &self.cols[c];
        let n = col.beds.len();
        if n == 0 {
            return None;
        }
        let area = self.area_m2();
        // the water over the floor: GDH1's where the floor has turned over (THE FLOOR)
        let water_m = self.water_depth_m(c, t);
        let t_air = self.carbon.th.surface_k();
        let surface_k = if water_m > 0.0 { self.set.seafloor_k.min(t_air) } else { t_air };
        let idx: Vec<usize> = (0..n).rev().collect();
        let layers: Vec<&Layer> = idx.iter().map(|&i| &col.beds[i].layer).collect();
        let h: Vec<f64> = layers.iter().map(|l| island::thickness_m(l, area)).collect();
        if h.iter().any(|x| !(x.is_finite() && *x >= 0.0)) {
            return None;
        }
        let rho: Vec<f64> = layers.iter().map(|l| heat::bulk_density_kg_m3(l)).collect();
        let a: Vec<f64> = layers.iter().map(|l| heat::layer_heat_w_per_m3(l, 0.0)).collect();
        let k_of = |i: usize, t_k: f64| heat::conductivity(layers[i], t_k).map_or(K_BASALT_W_M_K, |c| c.k_w_m_k);
        // Surface heat flow by what the column is.
        let site = col.history[t];
        let q = match (site, col.crust) {
            (Site::Arc, _) | (Site::Plume, _) => self.set.q_volcanic,
            (_, Crust::Craton) => self.set.q_craton,
            (_, Crust::Terrane) => self.set.q_terrane,
            (_, Crust::Ocean) => {
                // Sea floor: the half-space of its age (Sandwell 2001): a ridge
                // cell's crust is as old as its distance from the axis over
                // the half rate, and ages from there (`crust_age_myr`).
                let age = self.crust_age_myr(c, t).max(self.set.min_heat_age_myr);
                heat::oceanic_heat_flow_w_m2(age, surface_k, heat::OCEAN_T_MANTLE_K, heat::OCEAN_K_W_M_K, heat::OCEAN_KAPPA_M2_S)
            }
        };
        // k at each bed's own temperature, three passes from the reference one.
        let mut temps = vec![heat::T_REF_K; n];
        let mut geo = None;
        for _ in 0..3 {
            let slabs: Vec<heat::Slab> = (0..n).map(|i| heat::Slab { thickness_m: h[i], k_w_m_k: k_of(i, temps[i]), a_w_m3: a[i] }).collect();
            let g = heat::solve_slabs(&slabs, heat::Boundary::SurfaceFlux(q), surface_k)?;
            let mut z = 0.0;
            for i in 0..n {
                temps[i] = 0.5 * (g.temperature_k(z) + g.temperature_k(z + h[i]));
                z += h[i];
            }
            geo = Some(g);
        }
        let g = geo?;
        let mut p_pa = 1030.0 * self.gravity * water_m;
        let mut z = 0.0;
        let mut out = Vec::with_capacity(n);
        for i in 0..n {
            let mid = z + 0.5 * h[i];
            out.push((idx[i], mid, (p_pa + 0.5 * rho[i] * self.gravity * h[i]) / 1.0e8, g.temperature_k(mid)));
            p_pa += rho[i] * self.gravity * h[i];
            z += h[i];
        }
        Some(out)
    }

    fn bury_col(&mut self, c: usize, t: usize, row: &mut EpochRow) -> R<Vec<Hot>> {
        let Some(lays) = self.burial(c, t) else { return Ok(Vec::new()) };
        let all = lays.clone();
        let emerged = self.height[t][self.cols[c].cell] > 0;
        let (dp, dt) = (self.meta.meta_bucket_kbar, self.meta.meta_bucket_k);
        for (bi, _mid, p_kbar, t_k) in lays {
            // judgment: `thermo` has no salt assemblages (no gypsum to anhydrite, no flow of rock salt), so an
            // evaporite bed is not recrystallised by the realm's burial; its lacustrine limestone is (`Carbonate`)
            if self.cols[c].beds[bi].kind == Kind::Evaporite {
                continue;
            }
            let t_c = t_k - 273.15;
            let (wet, last, no_asm) = {
                let b = &self.cols[c].beds[bi];
                let wet = b.meta.as_ref().map_or_else(|| bed_water_wt(&b.layer) >= self.meta.meta_wet_h2o_wt, |m| m.wet);
                (wet, b.meta.as_ref().map(|m| m.bucket), b.no_assemblage)
            };
            let hot = if wet { t_c >= self.meta.meta_min_t_c || p_kbar >= self.meta.meta_min_p_kbar } else { t_c >= self.meta.meta_dry_min_t_c };
            if !hot {
                continue;
            }
            let bucket = (floor(p_kbar / dp) as i64, floor(t_k / dt) as i64);
            let risen = |l: Option<(i64, i64)>| l.map_or(true, |b0| bucket.0 > b0.0 || bucket.1 > b0.1);
            if !(risen(last) && risen(no_asm)) {
                continue;
            }
            // Cook it, as the island chain does.
            let mut layer = self.cols[c].beds[bi].layer.clone();
            let mut held_out: Vec<Phase> = Vec::new();
            if t_c < self.meta.meta_wo_min_t_c {
                held_out.push(Phase::Wollastonite);
            }
            if p_kbar < self.meta.meta_jd_min_p_kbar {
                held_out.push(Phase::Jadeite);
            }
            // ANOXIC v4, THE IRON FORMATION'S DIAGENESIS: ds62's equilibrium makes grunerite of greenalite and chert at any temperature, but
            // the iron formations buried to 230 +- 20 C at most hold minnesotaite and siderite, no grunerite (Miyano 1976, the Dales Gorge
            // Member: "Maximum: 230+-20 C", "Dominant range: 80-160 C", "siderite, and minnesotaite"); grunerite comes at higher grades (Bekker
            // et al. 2010, "At higher grades, cummingtonite, grunerite"; `anoxic4-strata-mn.md` F). Below that the iron sea's beds take the
            // rest of the assemblage (minnesotaite, `Phase::FeTalc`, where the chert and the Fe silicate are).
            // Bekker's whole higher-grade list is held out with it (grunerite, pyroxene, garnet, fayalite: ds62 makes fayalite and quartz of
            // greenalite and chert from 150 C once grunerite is held out).
            // judgment: the Dales Gorge's highest burial temperature taken as the onset of every one of them.
            if self.set.iron4.on && t_c < IRON4_GRUNERITE_MIN_C && self.cols[c].beds[bi].layer.origin == Origin::Precipitated {
                held_out.extend(IRON4_HIGH_GRADE);
            }
            let t_prof = std::time::Instant::now();
            let cooked = thermo::metamorphose_without(&mut layer, p_kbar, t_k, &held_out);
            PROF[4].fetch_add(t_prof.elapsed().as_nanos() as u64, Ordering::Relaxed);
            PROF[5].fetch_add(1, Ordering::Relaxed);
            let m = match cooked {
                Ok(m) => m,
                Err(thermo::ThermoError::Infeasible) => {
                    self.cols[c].beds[bi].no_assemblage = Some(bucket);
                    row.meta_no_assemblage += 1;
                    continue;
                }
                Err(e) => return Err(format!("metamorphose: {e}")),
            };
            let (w, co2) = (layer.pore_water, m.fluid_co2);
            layer.pore_water = 0;
            layer.solutes[el(El::C)] -= co2;
            layer.solutes[el(El::O)] -= 2 * co2;
            // what the cooking left unplaced (rounding, Mn, P, S, Cl, Cr, Ni) is not a glass
            drop_trace_glass(&mut layer, self.set.trace_glass_share);
            layer.check().map_err(err("a recrystallised bed"))?;
            add_to(&mut self.sea, el(El::H), 2 * w as i128)?;
            add_to(&mut self.sea, el(El::O), w as i128)?;
            if co2 > 0 {
                if emerged {
                    self.air[el(El::C)] += co2 as i128;
                    self.air[el(El::O)] += 2 * co2 as i128;
                } else {
                    add_to(&mut self.sea, el(El::C), co2 as i128)?;
                    add_to(&mut self.sea, el(El::O), 2 * co2 as i128)?;
                }
            }
            row.metamorphic_co2_mol += co2 as i128;
            row.h2o_released_mol += w as i128;
            row.co2_released_mol += co2 as i128;
            row.meta_runs += 1;
            let b = &mut self.cols[c].beds[bi];
            let proto = match &b.meta {
                Some(m) => m.protolith.clone(),
                None => bed_name(&*b),
            };
            let runs = b.meta.as_ref().map_or(0, |m| m.runs);
            b.layer = layer;
            b.meta = Some(Meta { p_kbar, t_k, bucket, wet, runs: runs + 1, protolith: proto });
        }
        // THE ANATEXIS: the sediments (and what burial made of them) whose burial passes the mica breakdown, with where a granite
        // that leaves them is emplaced: the bed at or above the source whose pressure is nearest the pegmatite's (`PEGMATITE_P_KBAR`)
        let mut hot = Vec::new();
        for &(bi, _mid, p_kbar, t_k) in &all {
            // (a limestone and a salt do not melt in this model: no carbonate or evaporite melt; an arc's ultramafic cumulates do not melt to granite
            // either: they are the mantle's rock in the crust, their melt a basalt, not this chapter's)
            if matches!(self.cols[c].beds[bi].kind, Kind::Carbonate | Kind::Evaporite | Kind::Cumulate) {
                continue;
            }
            let t_c = t_k - 273.15;
            if t_c > row.magma.hot_max_t_c {
                row.magma.hot_max_t_c = t_c;
                row.magma.hot_max_p_kbar = p_kbar;
            }
            if self.set.anatexis && t_c >= self.set.anatexis_min_t_c && p_kbar <= ANATEXIS_P_MAX_KBAR {
                let into = all
                    .iter()
                    .filter(|x| x.0 >= bi)
                    .min_by(|a, b| (a.2 - anatexis::PEGMATITE_P_KBAR).abs().partial_cmp(&(b.2 - anatexis::PEGMATITE_P_KBAR).abs()).unwrap_or(std::cmp::Ordering::Equal))
                    .map_or(bi, |x| x.0);
                hot.push(Hot { c, bi, p_kbar, t_c, into, deep_m: None });
            }
        }
        Ok(hot)
    }

    /// THE DEEP CRUST (`Settings::anatexis`): for each continental column whose crust is `DEEP_CRUST_MIN_KM` thick or more, the geotherm of the
    /// whole crust (Rudnick & Gao's 15, 11 and the rest of the thickness at 1.65, 1.00 and 0.19 uW/m3, `crust::K_FALLBACK_W_M_K`, on the heat
    /// flow of the column's setting) and the slab of it, below the stack, past `anatexis_min_t_c` and no deeper than the melt model's pressure
    /// (`ANATEXIS_P_MAX_KBAR`): a `Hot` at the slab's middle pressure and temperature. Its rock is the column's crust beds' composition
    /// (`deep_slab_moles`: judgment, the same as the lower crust of the realm's thickening and top-up). Also the hottest Moho of the epoch.
    fn deep_hots(&self, row: &mut EpochRow) -> Vec<Hot> {
        let mut out = Vec::new();
        let t = self.t_next.min(EPOCHS - 1);
        let rho = DEEP_CRUST_RHO;
        for c in 0..self.cols.len() {
            if self.cols[c].crust == Crust::Ocean {
                continue;
            }
            let h_m = self.crust_m(c);
            if h_m < 1.0e3 * DEEP_CRUST_MIN_KM {
                continue;
            }
            // the heat flow of the plate (a craton's or a terrane's), not a volcanic province's: the deep crust's temperature is the plate's, and the
            // volcanic flux of an arc's surface (92 mW/m2, `q_volcanic`) is the magma's heat, which on a column 60 km thick put its Moho at 1300 C
            let q = if self.cols[c].crust == Crust::Craton { self.set.q_craton } else { self.set.q_terrane };
            let k = crust::K_FALLBACK_W_M_K;
            let slabs = [
                heat::Slab { thickness_m: 15.0e3, k_w_m_k: k, a_w_m3: crust::RG_HEAT_UW_M3[0] * 1.0e-6 },
                heat::Slab { thickness_m: 11.0e3, k_w_m_k: k, a_w_m3: crust::RG_HEAT_UW_M3[1] * 1.0e-6 },
                heat::Slab { thickness_m: (h_m - 26.0e3).max(1.0), k_w_m_k: k, a_w_m3: crust::RG_HEAT_UW_M3[2] * 1.0e-6 },
            ];
            let Some(g) = heat::solve_slabs(&slabs, heat::Boundary::SurfaceFlux(q), T_SURFACE_C_K) else { continue };
            let p_at = |z: f64| z * rho * self.gravity / 1.0e8;
            let t_moho = g.temperature_k(h_m) - 273.15;
            if t_moho > row.magma.moho_max_t_c {
                row.magma.moho_max_t_c = t_moho;
                row.magma.moho_max_p_kbar = p_at(h_m);
                row.magma.moho_max_km = h_m / 1000.0;
            }
            if t_moho < self.set.anatexis_min_t_c || !self.set.anatexis {
                continue;
            }
            // the slab: from where the geotherm crosses the threshold to the Moho (or the deepest the melt model is valid)
            let z_max = h_m.min(ANATEXIS_P_MAX_KBAR * 1.0e8 / (rho * self.gravity));
            let mut z = 0.0;
            while z < z_max && g.temperature_k(z) - 273.15 < self.set.anatexis_min_t_c {
                z += 250.0;
            }
            if z >= z_max {
                continue;
            }
            let (z_lo, z_hi) = (z, z_max);
            let z_mid = 0.5 * (z_lo + z_hi);
            // (the stack's own beds are tested by their own burial: the slab is the crust below them)
            let stack: f64 = self.pile_m(c);
            if z_hi <= stack {
                continue;
            }
            let z_lo = z_lo.max(stack);
            let z_mid = if z_lo > z_mid { 0.5 * (z_lo + z_hi) } else { z_mid };
            let Some(bi) = self.cols[c].beds.len().checked_sub(1) else { continue };
            // the bed a granite is emplaced above: the one nearest the pegmatite pressure
            let into = self.burial(c, t).and_then(|l| l.iter().min_by(|a, b| (a.2 - anatexis::PEGMATITE_P_KBAR).abs().partial_cmp(&(b.2 - anatexis::PEGMATITE_P_KBAR).abs()).unwrap_or(std::cmp::Ordering::Equal)).map(|x| x.0)).unwrap_or(bi);
            out.push(Hot { c, bi, p_kbar: p_at(z_mid), t_c: g.temperature_k(z_mid) - 273.15, into, deep_m: Some(z_hi - z_lo) });
        }
        out
    }

    /// The moles of a deep slab `slab_m` thick of column `c`: the composition of its crust beds (intrusive and basement: not the cumulates, the mantle's rock) scaled to the
    /// slab's mass (`DEEP_CRUST_RHO` over the column's area). `None` where the column has no crust bed.
    fn deep_slab_moles(&self, c: usize, slab_m: f64) -> Option<[i64; N_EL]> {
        let mut tot = [0i128; N_EL];
        let mut mass = 0.0;
        for b in self.cols[c].beds.iter().filter(|b| matches!(b.kind, Kind::Intrusive | Kind::Basement)) {
            let w = b.layer.elements_wide().ok()?;
            for k in 0..N_EL {
                tot[k] += w[k];
            }
            mass += b.layer.mass_g();
        }
        if !(mass > 0.0) {
            return None;
        }
        let slab_g = slab_m * self.area_m2() * DEEP_CRUST_RHO * 1.0e3;
        let f = slab_g / mass;
        let mut out = [0i64; N_EL];
        for k in 0..N_EL {
            out[k] = i64::try_from(round(tot[k] as f64 * f) as i128).ok()?;
        }
        Some(out)
    }

    /// THE ARC MAGMA: record the gems the epoch's arc melts found (`gems::gem_record` on each path, in the column that melted it, the
    /// moles of the canonical path scaled to the grams of melt that took it).
    fn arc_finds(&mut self, t: usize, row: &mut EpochRow) {
        for ((c, _key), (d, g)) in std::mem::take(&mut self.arc_acc) {
            let Ok(diff) = d.as_ref() else { continue };
            let scale = if diff.input_g > 0.0 { g / diff.input_g } else { 0.0 };
            for i in 0..6 {
                self.cols[c].gem_close[i] = self.cols[c].gem_close[i].max(diff.closest[i]);
            }
            for f in group_finds(&diff.gems, scale, t, FindSource::Arc) {
                self.cols[c].finds.push(f.clone());
                row.magma.finds.push((c, f));
            }
        }
    }

    /// THE ANATEXIS (`Settings::anatexis`): every buried sediment `bury_col` found past the mica breakdown is melted (`anatexis::melt_layer`
    /// at its own pressure and temperature, by the shares of its key's canonical rock: `AnDiff`); a melt that reaches the escape threshold
    /// segregates, in whole moles, and rises as granite to an upper-crust bed of its column (intrusive, at the pressure of
    /// `anatexis::PEGMATITE_P_KBAR` or the nearest bed above the source), the free fluid it leaves goes to the sea and the air with the
    /// cooked beds' water and CO2, the residue is what the bed now is (the norm of what is left, cooked again by the next epoch's
    /// burial), and the granite's pegmatite path (`granite_to_pegmatite`) gives the column its gem records. The book is exact: the bed
    /// held the granite, the fluid and the residue.
    fn anatexis(&mut self, hot: Vec<Hot>, t: usize, row: &mut EpochRow) -> R<()> {
        if hot.is_empty() {
            return Ok(());
        }
        let g_milli = round(self.spec.planet.gravity * 1000.0) as i32;
        let mut items: Vec<(Hot, AnKey, [i64; N_EL])> = Vec::new();
        for h in hot {
            let total = match h.deep_m {
                Some(_) => match self.deep_slab_moles(h.c, h.deep_m.unwrap_or(0.0)) {
                    Some(n) => n,
                    None => continue,
                },
                None => match self.cols[h.c].beds[h.bi].layer.elements() {
                    Ok(n) => n,
                    Err(_) => continue,
                },
            };
            // (a rock under 45 wt% SiO2 is a peridotite or a pyroxenite, not a crust that melts to granite)
            if MeltQ::of(&total).sio2_wt() < ANATEXIS_SIO2_MIN_WT {
                continue;
            }
            // (the bed's own composition, pressure and temperature, exact: the key is not a bin)
            let key = AnKey::new(&total, h.p_kbar, h.t_c, g_milli);
            items.push((h, key, total));
        }
        let keys: Vec<AnKey> = items.iter().map(|x| x.1.clone()).collect();
        let (n0, _) = AN_MEMO.stats();
        #[cfg(not(target_arch = "wasm32"))]
        let t0 = std::time::Instant::now();
        AN_MEMO.prefetch(&keys, self.set.threads, &|k: &AnKey| an_diff_of(k));
        #[cfg(not(target_arch = "wasm32"))]
        {
            row.magma.an_secs += t0.elapsed().as_secs_f64();
        }
        row.magma.an_keys_made += (AN_MEMO.stats().0 - n0) as u32;
        let age = self.age_ka(t);
        let (h, o_, c_) = (el(El::H), el(El::O), el(El::C));
        let mut granites: Vec<(usize, usize, Bed)> = Vec::new();
        for (hb, key, total) in items {
            let d = AN_MEMO.get(&key, |k| an_diff_of(k));
            #[cfg(test)]
            audit::an(t, hb.deep_m.is_some(), &total, hb.p_kbar, hb.t_c, &d);
            if hb.deep_m.is_some() {
                row.magma.an_deep += 1;
            } else {
                row.magma.an_beds += 1;
            }
            let an = match d.as_ref() {
                Ok(a) => a,
                Err(_) => {
                    row.magma.an_failed += 1;
                    continue;
                }
            };
            if !an.segregated {
                continue;
            }
            let (c, bi) = (hb.c, hb.bi);
            let mut granite = [0i64; N_EL];
            for k in 0..N_EL {
                granite[k] = frac_share(total[k], an.melt[k]).min(total[k]);
            }
            // the free fluid the segregation left: H2O and CO2 out of what the melt left
            let (h_left, o_left, c_left) = (total[h] - granite[h], total[o_] - granite[o_], total[c_] - granite[c_]);
            let n_h2o = frac_share(total[h] / 2, an.h2o).min(h_left / 2).min(o_left);
            let n_co2 = frac_share(total[c_], an.co2).min(c_left).min((o_left - n_h2o) / 2);
            if granite.iter().all(|&x| x == 0) {
                continue;
            }
            let mut residue = total;
            for k in 0..N_EL {
                residue[k] -= granite[k];
            }
            residue[h] -= 2 * n_h2o;
            residue[o_] -= n_h2o + 2 * n_co2;
            residue[c_] -= n_co2;
            if hb.deep_m.is_none() {
                // the bed is what is left; the next burial cooks it again
                let old = &self.cols[c].beds[bi];
                let (por, grain) = (old.layer.porosity_pm, old.layer.grain_log2_um);
                let mut l = norm_layer_s(&Glass { el: residue, fe3: 0 }, Origin::Metamorphosed, old.layer.age_ka, self.set.feldspathoids);
                crystalline(&mut l);
                l.porosity_pm = por;
                l.grain_log2_um = grain;
                l.check().map_err(err("a bed after its anatexis"))?;
                let b = &mut self.cols[c].beds[bi];
                b.layer = l;
                b.meta = None;
                b.no_assemblage = None;
            }
            // the fluid: its water to the sea, its CO2 to the sea under water and else the air
            add_to(&mut self.sea, h, 2 * n_h2o as i128)?;
            add_to(&mut self.sea, o_, n_h2o as i128)?;
            if n_co2 > 0 {
                if self.height[t][self.cols[c].cell] > 0 {
                    self.air[c_] += n_co2 as i128;
                    self.air[o_] += 2 * n_co2 as i128;
                } else {
                    add_to(&mut self.sea, c_, n_co2 as i128)?;
                    add_to(&mut self.sea, o_, 2 * n_co2 as i128)?;
                }
            }
            row.metamorphic_co2_mol += n_co2 as i128;
            row.co2_released_mol += n_co2 as i128;
            row.h2o_released_mol += n_h2o as i128;
            // the granite: an intrusive bed of the upper crust
            let mut g = norm_layer_s(&Glass { el: granite, fe3: 0 }, Origin::Intruded, age, self.set.feldspathoids);
            crystalline(&mut g);
            g.porosity_pm = 0;
            g.grain_log2_um = self.set.plutonic_grain_log2_um;
            g.check().map_err(err("a granite"))?;
            let g_g = glass_g(&Glass { el: granite, fe3: 0 });
            if hb.deep_m.is_some() {
                // THE DEEP CRUST is not in the book: its granite and its fluid are what the plate beyond the window gave (`lower_crust`), the granite's mass and thickness leave the root (`root_m`; the crust the realm does not carry
                // below it, `crust0_m`, if that is not enough) and enter the stack (`int_*`): the column's weight and its Moho do not move
                let fluid_mass = Ox::H2O.molar_mass() * n_h2o as f64 + Ox::CO2.molar_mass() * n_co2 as f64;
                for k in 0..N_EL {
                    self.lower_crust[k] -= i128::from(granite[k]);
                }
                self.lower_crust[h] -= 2 * i128::from(n_h2o);
                self.lower_crust[o_] -= i128::from(n_h2o) + 2 * i128::from(n_co2);
                self.lower_crust[c_] -= i128::from(n_co2);
                let a = self.area_m2();
                let (kg, th) = ((g_g + fluid_mass) * 1.0e-3 / a, island::thickness_m(&g, a));
                let col = &mut self.cols[c];
                let from_root = kg.min(col.root_kg_m2);
                let share = if kg > 0.0 { from_root / kg } else { 0.0 };
                col.root_kg_m2 -= from_root;
                col.root_m = (col.root_m - th * share).max(0.0);
                col.crust0_m = (col.crust0_m - th * (1.0 - share)).max(0.0);
                col.int_kg_m2 += g_g * 1.0e-3 / a;
                col.int_h_m += th;
            }
            let mg = &mut row.magma;
            mg.an_melted += 1;
            if hb.deep_m.is_some() {
                mg.an_deep_melted += 1;
            }
            mg.granite_g += g_g;
            mg.granite_mol += granite.iter().map(|&x| i128::from(x)).sum::<i128>();
            mg.an_fluid_mol[0] += n_h2o as i128;
            mg.an_fluid_mol[1] += n_co2 as i128;
            // its pegmatite path's gems
            if let Some(Ok(p)) = an.peg.as_deref() {
                let scale = if p.granite_g > 0.0 { g_g / p.granite_g } else { 0.0 };
                for i in 0..6 {
                    self.cols[c].gem_close[i] = self.cols[c].gem_close[i].max(p.closest[i]);
                }
                for f in group_finds(&p.gems, scale, t, FindSource::Granite) {
                    self.cols[c].finds.push(f.clone());
                    row.magma.finds.push((c, f));
                }
            }
            granites.push((c, hb.into, Bed { layer: g, kind: Kind::Intrusive, born: t, meta: None, no_assemblage: None }));
        }
        // the granites go in above the beds they were emplaced at, highest index first so the others stay where they are
        granites.sort_by(|a, b| (a.0, Reverse(a.1)).cmp(&(b.0, Reverse(b.1))));
        for (c, into, bed) in granites {
            let at = (into + 1).min(self.cols[c].beds.len());
            self.cols[c].beds.insert(at, bed);
        }
        Ok(())
    }


    // --- one epoch ---

    pub fn step(&mut self) -> R<EpochRow> {
        let t = self.t_next;
        if t >= EPOCHS {
            return Err("the history is over".to_string());
        }
        let sky = self.world.skies[t];
        let (age_myr, heat_rel, light) = self.hist[t];
        let tect = self.tects[t].clone();
        // THE CAVES: where each column's limestone stands at the start (before anything of the epoch is laid or stripped)
        let karst_snap = if self.set.karst.on { Some(self.karst_snapshot(t)) } else { None };
        for x in self.karst_soil.iter_mut() {
            *x = (0.0, 0.0);
        }
        self.tube_lava_m.iter_mut().for_each(|x| *x = 0.0);
        self.tube_e_m_yr.iter_mut().for_each(|x| *x = 0.0);
        self.tube_lava_ox.iter_mut().for_each(|x| *x = None);
        self.tube_window_yr.iter_mut().for_each(|x| *x = 0.0);
        self.tube_e_late_m_yr.iter_mut().for_each(|x| *x = 0.0);
        let t_e = self.set.epoch_years;
        // THE PRESENT'S CLOCK: in the last epoch (or every one, `clock.every_epoch`) the lava a plume lays on land is the shield's, laid in
        // the epoch's last `edifice_years` (`clock.rs`): the land step is cut at that step for those columns
        let (plume_win_yr, plume_cut) = if self.set.clock.active(t, EPOCHS) {
            let years = self.set.tubes.edifice_years.min(t_e);
            match clock::cut_step(self.set.iso_steps, t_e, years) {
                Some(k) => (clock::window_of_cut(self.set.iso_steps, t_e, k), Some(k)),
                None => (0.0, None),
            }
        } else {
            (0.0, None)
        };
        // THE PLANET GIVES THE CLIMATE: the epoch's starlight, the carbon the
        // planet has, the T and pCO2 the realm reads.
        self.carbon.th.set_light(light);
        let (t_k0, p0) = (self.carbon.th.surface_k(), self.carbon.th.p_co2_bar());
        let walker = planet::walker_weathering(self.spec.planet, self.set.land_rel);
        let left = self.carbon.mantle_left();
        let fl = planet::fluxes(&self.spec, &tect, walker(p0, t_k0), left);
        self.co2_ppm = self.source_co2_ppm(left);
        // THE ARC'S SLAB: the arcs run on what the realm's trench took down the epoch before, each limited to what
        // the slab account holds; else (`arc_slab_fed` off) the planet's ledger gives the CO2 per km of trench and
        // the average arc magma
        let (slab_km_mol, feed) = if self.set.arc_slab_fed {
            let feed = self.arc_feed_for(t)?;
            (feed.slab_km_mol, Some(feed))
        } else {
            (if tect.trench_km > 0.0 { fl.arc_slab / tect.trench_km * t_e } else { 0.0 }, None)
        };
        self.arc_feed = feed;
        let runoff = self.runoff_of(0, t);
        let mut row = EpochRow {
            t,
            sky: match sky {
                Sky::Humid => "humid",
                Sky::Arid => "arid",
                Sky::Mild => "mild",
            },
            map_sites: self.world.counts(t),
            t_k: t_k0,
            p_co2_ppm: p0 / P0_BAR * 320.0,
            runoff_m_per_yr: runoff,
            share: self.share,
            map_scale: self.map_scale,
            ..Default::default()
        };
        // THE ZONES: the planet's mean, spread over the latitude and the year the land weathers on
        self.set_land_zone(light, t_k0, &mut row);
        if let Some(f) = &self.arc_feed {
            row.arc_slab_in_flux = f.slab_in_flux;
            row.arc_wedge_flux = f.wedge_flux;
            row.arc_x_bulk_wt = f.x_bulk_wt;
            row.arc_melt_f = f.tpl.as_ref().map_or(0.0, |t| t.crust_per_src);
        } else {
            row.arc_melt_f = self.arc_t[t].crust_per_src;
        }
        row.planet = PlanetRow {
            age_myr,
            heat: heat_rel,
            light,
            t_p_c: tect.t_p_c,
            full_rate_mm_yr: tect.full_rate_mm_yr,
            half_rate_km_myr: self.half_rate_km_myr(t),
            area_km2_yr: tect.area_km2_yr,
            tau_m_myr: tect.tau_m_myr,
            crust_km: tect.crust_km,
            ridge_km: tect.ridge_km,
            trench_km: tect.trench_km,
            arc_km3_yr: tect.arc_km3_yr,
            mantle_left: left,
            source_co2_ppm: self.co2_ppm,
            alone_t_k_end: self.alone[t].t_k,
            alone_p_co2_ppm_end: self.alone[t].p_co2_bar / P0_BAR * 320.0,
            ..Default::default()
        };
        for c in &self.cols {
            row.col_sites[c.history[t] as usize] += 1;
            if self.height[t][c.cell] > 0 {
                row.land_cols += 1;
            } else {
                row.sea_cols += 1;
            }
        }
        // REALM BOOKS: each path's change of every reservoir (`keep_books`; reads only)
        let mut bk: Option<(ResBook, Vec<PathBook>)> = if self.keep_books { Some((self.res_snap()?, Vec::new())) } else { None };
        macro_rules! mark {
            ($p:expr) => {
                ON_PATH.with(|o| o.set($p));
                if self.iron_trace.is_some() {
                    self.iron_trace_mark(t, $p);
                }
                if let Some((prev, v)) = bk.as_mut() {
                    let now = self.res_snap()?;
                    let k = match v.iter().position(|b: &PathBook| b.path == $p) {
                        Some(k) => k,
                        None => {
                            v.push(PathBook { t, path: $p, d: [[0; N_EL]; N_RES] });
                            v.len() - 1
                        }
                    };
                    for r in 0..N_RES {
                        for i in 0..N_EL {
                            v[k].d[r][i] += now[r][i] - prev[r][i];
                        }
                    }
                    self.books_faults.extend(book_faults(t, $p, &prev, &now));
                    // THE AIR WITHOUT OXYGEN: the air holds no O2 (climate.rs: N2, the noble gases, CO2), so no path may take more O from it
                    // than its own gases carry: its CO2's (2 per C; its S is bare S). With O2 in the air the land's weathering takes it.
                    if self.set.anoxic_on() && now[3][el(El::O)] < 2 * now[3][el(El::C)] {
                        self.books_faults.push(format!(
                            "epoch {t} {}: the air's O {} is under its CO2's {}: O2 drawn from an air that holds none",
                            $p,
                            now[3][el(El::O)],
                            2 * now[3][el(El::C)]
                        ));
                    }
                    *prev = now;
                }
            };
        }
        if self.iron_trace.is_some() {
            self.iron_trace_mark(t, "start");
        }
        let clock = std::time::Instant::now();
        let lap = || clock.elapsed().as_secs_f64();
        let sea_start = self.sea;
        // 1-2. The plate has moved on from every ridge cell: its pile goes to
        // the planet's store. Then the melts, the drift through each ridge.
        let half = self.half_rate_km_myr(t);
        // THE FLOOR: the sea floor of every oceanic column that turns over this epoch (the ridge strip,
        // the floor beyond it), where its old pile goes, and the age and depth of the floor that arrives.
        let floors: Vec<Option<Floor>> = (0..self.cols.len()).map(|c| self.floor_state(c, t)).collect();
        self.floor.push(floors.clone());
        row.floor.tau_m_myr = tect.tau_m_myr;
        row.floor.trench_km = self.world.trench_km[t];
        let col_map_km2 = self.set.column_km2 * self.map_scale;
        // THE ARC MAGMA: the Moho of every arc column and the paths of the epoch's melts
        self.prepare_arcs(t, &mut row);
        let mut crust_beds = vec![0usize; self.cols.len()];
        for c in 0..self.cols.len() {
            match floors[c] {
                Some(fl) => {
                    // the plate has moved on: the old pile goes under or off the map, the crust the
                    // epoch makes is the floor's (`events`)
                    let th = self.pile_m(c);
                    let alt_left = self.cols[c].alt;
                    let (beds, tot) = self.send_pile(c, fl.lot == Lot::Subducts)?;
                    tally_left(&mut row.floor, c, &fl, beds, &tot, th, col_map_km2);
                    if fl.lot == Lot::Subducts {
                        row.floor.subducted_alt_c_mol += alt_left[el(El::C)];
                        row.floor.subducted_alt_h2o_mol += alt_left[el(El::H)] / 2;
                    }
                    if fl.ridge {
                        row.piles_left += beds;
                        row.ridge_ages.push((f64::from(self.world.far[t][self.cols[c].cell]) / 5.0 + 0.5, fl.age_myr));
                    }
                    self.cols[c].formed = Some((t, fl.age_myr));
                }
                None if self.cols[c].history[t] == Site::Ridge => {
                    row.piles_left += self.send_off(c)?;
                    let d_km = f64::from(self.world.far[t][self.cols[c].cell]) / 5.0 + 0.5;
                    let age = d_km / half;
                    row.ridge_ages.push((d_km, age));
                    self.cols[c].formed = Some((t, age));
                }
                None => {}
            }
            mark!("floor_off");
            // THE GROUND: the column's reference state, where its elevation is known without its pile: an oceanic
            // column that keeps its pile has the bare crust it started with (its first event's, GDH1 is the depth
            // of that), one whose floor arrives or whose ridge makes its crust has the crust of the epoch, a
            // continental column's is the geology's own elevation (the seed) with its epoch-0 basement
            let evs = self.events(c, t, slab_km_mol);
            let ocean = self.cols[c].crust == Crust::Ocean;
            let fresh = floors[c].is_some() || self.cols[c].history[t] == Site::Ridge;
            let mut first = (0.0, 0.0);
            let on_land = self.height[t][self.cols[c].cell] > 0;
            for (k, ev) in evs.iter().enumerate() {
                let late = plume_cut.is_some() && on_land && matches!(ev.tpl, Tpl::Plume) && ev.keep && !ev.bottom;
                self.lay_to(c, t, ev, &mut row, late)?;
                if late && !self.late_beds[c].is_empty() {
                    self.tube_window_yr[c] = plume_win_yr;
                }
                if t == 0 && k == 0 && ocean && !fresh {
                    self.mark_ref(c);
                    first = self.pile_hm(c);
                }
            }
            if t == 0 && ocean && !fresh {
                let now = self.pile_hm(c);
                self.cols[c].ev0_h_m = now.0 - first.0;
                self.cols[c].ev0_kg_m2 = now.1 - first.1;
            }
            if ocean && fresh {
                self.mark_ref(c);
            }
            if floors[c].is_some() {
                crust_beds[c] = self.cols[c].beds.len();
            }
            mark!("melts");
        }
        {
            let fr = &mut row.floor;
            if fr.cols > 0 {
                let mut n = 0.0;
                for f in floors.iter().flatten() {
                    fr.age_mean_myr += f.age_myr;
                    fr.age_max_myr = fr.age_max_myr.max(f.age_myr);
                    fr.depth_mean_m += f.depth_m;
                    n += 1.0;
                }
                fr.age_mean_myr /= n;
                fr.depth_mean_m /= n;
            }
        }
        // THE ARC MAGMA: the gems the epoch's arc melts found, by column
        self.arc_finds(t, &mut row);
        mark!("arc_finds");
        // The CO2 the melts gave the sea reaches the air in the sea's mixing
        // time, a thousand years of the twenty million.
        self.relax_sea()?;
        mark!("relax_sea");
        let t1 = lap();
        // 3. The land, on the epoch's one clock; the residue to the sea. A
        // stack that would run out is given the rock from below it needs, a
        // trace of glass in a bed is pore fluid, then every land column runs
        // its relief's path.
        let sea_cols = self.sea_cols(t);
        let land: Vec<usize> = (0..self.cols.len()).filter(|&c| self.height[t][self.cols[c].cell] > 0).collect();
        // THE DRAINAGE: every land cell of the full map routed to the sea, a
        // closed basin or the map's edge; each column takes its cell's river.
        let drain = drain_map(&self.height[t], runoff, &self.set);
        let routes: Vec<Route> = self.cols.iter().map(|c| Route { fate: drain.fate[c.cell], end: drain.end[c.cell], area_km2: drain.area[c.cell] }).collect();
        for r in &routes {
            match r.fate {
                Fate::Coast => row.route_cols[0] += 1,
                Fate::Closed => row.route_cols[1] += 1,
                Fate::Edge => row.route_cols[2] += 1,
                Fate::Sea => {}
            }
        }
        row.drain = DrainRow {
            land_cells: drain.land_cells,
            outlets: drain.basins.len() as u32,
            rivers: drain.basins.iter().filter(|b| b.area_km2 >= self.set.river_km2).count() as u32,
            coast_rivers: drain.basins.iter().filter(|b| b.fate == Fate::Coast && b.area_km2 >= self.set.river_km2).count() as u32,
            closed_basins: drain.basins.iter().filter(|b| b.fate == Fate::Closed).count() as u32,
            edge_rivers: drain.basins.iter().filter(|b| b.fate == Fate::Edge && b.area_km2 >= self.set.river_km2).count() as u32,
            lakes: drain.lakes,
            lakes_closed: drain.lakes_closed,
            coast_cells: drain.coast_cells,
            closed_cells: drain.closed_cells,
            edge_cells: drain.edge_cells,
            largest: drain.basins.iter().take(8).copied().collect(),
        };
        self.routes.push(routes.clone());
        // ONE WATER: the ground water of the ground the epoch starts on, with the epoch's sky and the melts just laid: the water that is in the streams (the
        // relief law and the rivers read it below; `realm_water.rs`; nothing with the flag off)
        // THE RIVERS: the epoch's beds, and the rock their slots take over the relief law's strip (`river_realm.rs`; nothing with the flag off). With the implicit
        // coupling the two are solved again with the relief read from the depth the beds end the epoch with, until it holds (`river::Set::relief_implicit`)
        self.water_and_rivers(t, &drain, runoff, self.land_zone.map_or(t_k0, |c| c.annual_k), p0 / 1.01325, &mut row)?;
        mark!("water_rivers");
        for &c in &land {
            let need = 1.02 * self.iso_path(c, t).total_m;
            self.dissolve_evaporites(c, need, routes[c].fate, &mut row)?;
            // (the beds held for the last window are laid on the stack when the land step reaches it and take the window's strip first: the stack
            // under them must hold the epoch's strip less what they take of it)
            let held_m = if self.late_beds[c].is_empty() {
                0.0
            } else {
                let area = self.area_m2();
                let held: f64 = self.late_beds[c].iter().map(|b| island::thickness_m(&b.layer, area)).sum();
                let p = self.iso_path_cut(c, t, self.late_cut(c));
                let late_strip: f64 = p.late_from.map_or(0.0, |k| p.strip_m[k..].iter().sum());
                held.min(late_strip)
            };
            self.top_up(c, t, need - held_m, &mut row)?;
            let share = self.set.trace_glass_share;
            for b in self.cols[c].beds.iter_mut().chain(self.late_beds[c].iter_mut()) {
                drop_trace_glass(&mut b.layer, share);
            }
        }
        mark!("evaporites_topup");
        let mut jobs: Vec<LandJob> = Vec::with_capacity(land.len());
        for &c in &land {
            if let Some(j) = self.land_job(c, t, runoff)? {
                jobs.push(j);
            }
        }
        let t_prof = std::time::Instant::now();
        let n_jobs = jobs.len();
        run_land(&mut jobs, self.area_m2(), &self.set.denude, self.set.threads);
        PROF[0].fetch_add(t_prof.elapsed().as_nanos() as u64, Ordering::Relaxed);
        PROF[1].fetch_add(n_jobs as u64, Ordering::Relaxed);
        PROF[2].fetch_add(jobs.iter().map(|j| j.windows.iter().map(|w| w.len()).sum::<usize>() as u64).sum::<u64>(), Ordering::Relaxed);
        let pile: Vec<f64> = (0..self.cols.len()).map(|c| self.pile_m(c)).collect();
        self.pile_start.push(pile.clone());
        // RAIN SALT: how far each cell is from the sea, and what comes with a mole of the rain's chloride
        let rain = self.set.rain_salt.then(|| {
            let dist = sea_distance_km(&self.height[t]);
            let cl = self.sea[el(El::Cl)] as f64;
            let mut per = [0.0f64; N_EL];
            if cl > 0.0 {
                for e in [El::Na, El::K, El::Mg, El::Ca, El::Cl, El::S, El::C] {
                    per[el(e)] = self.sea[el(e)] as f64 / cl;
                }
            }
            (dist, per)
        });
        // THE GROUND: the room the water over each sea column gives debris (`Landing::rise_left`)
        let rise_left: Vec<f64> = (0..self.cols.len())
            .map(|c| if self.set.physics() { (-f64::from(self.height[t][self.cols[c].cell])).max(0.0) } else { f64::INFINITY })
            .collect();
        let mut ld = Landing { sea_cols, pile, rise_left, routes, orders: BTreeMap::new(), basins: BTreeMap::new(), pending: Vec::new(), pans: Vec::new(), rain };
        let t_prof = std::time::Instant::now();
        for j in jobs {
            self.land_finish(j, &mut ld, &drain, t, &mut row)?;
        }
        PROF[3].fetch_add(t_prof.elapsed().as_nanos() as u64, Ordering::Relaxed);
        // the closed basins' loads, on their sinks' stacks now that every stack is final
        for (col, b) in std::mem::take(&mut ld.pending) {
            self.push_bed(col, b)?;
        }
        for (col, kept) in std::mem::take(&mut ld.pans) {
            for i in 0..N_EL {
                self.cols[col].pan[i] += i128::from(kept[i]);
            }
        }
        mark!("land");
        // THE PAN: the closed basins' brines evaporate; a basin that has opened sends its pan to the sea
        let tp = lap();
        self.evaporate_pans(t, &drain, runoff, &mut row)?;
        mark!("pans");
        row.pan_secs = lap() - tp;
        if row.weathered_cols > 0 {
            let n = f64::from(row.weathered_cols);
            row.relief_mean_m /= n;
            row.relief_end_mean_m /= n;
            for x in row.relief_decay.iter_mut() {
                *x /= n;
            }
            row.denudation_mean_m_myr /= n;
            row.e_start_mean_m_myr /= n;
            row.e_end_mean_m_myr /= n;
            row.windows_mean /= n;
            row.soil_mean_m /= n;
            row.cdf_mean /= n;
        }
        // 4. The sea keeps the steady state of the epoch's inflow, and its CO2
        // follows the air.
        self.mix_sea(t_e, &sea_start);
        mark!("mix_sea");
        self.relax_sea()?;
        mark!("relax_sea");
        let t2 = lap();
        // The shelf's carbonate, on the epoch's clock.
        self.shelf_carbonate(t, &mut row)?;
        mark!("shelf_carbonate");
        // THE IRON SEA: under an air without O2 the open ocean's Fe and Si precipitate to its saturation, on the sea floor
        if self.set.anoxic_on() {
            if self.set.iron3.on {
                self.iron_sea3(t, &mut row)?;
            } else {
                self.iron_sea(t, &mut row)?;
            }
            mark!("iron_sea");
        }
        // THE FLUX: the floor the trenches take that is not the columns' own, from the planet's store
        self.pelagic_ref = if self.set.floor_turnover && self.set.pelagic_cover { self.pelagic_clay_ref(t, &crust_beds)? } else { None };
        mark!("pelagic_ref");
        if self.set.floor_turnover {
            self.subduct_flux(t, &crust_beds, &mut row)?;
        }
        mark!("subduct_flux");
        // THE RIDER: what landed on floor that has since moved on goes with the plate
        if self.set.floor_turnover && self.set.floor_rider {
            self.ride_with_plate(t, &crust_beds, &mut row)?;
        }
        mark!("rider");
        // THE FLOOR: the sediment the arriving floors carried, under this epoch's.
        if self.set.floor_turnover && self.set.floor_sediment {
            self.bring_sediment(t, &crust_beds, &mut row)?;
        }
        mark!("bring_sediment");
        let t3 = lap();
        // 5. Burial.
        if self.set.burial {
            let mut hot: Vec<Hot> = Vec::new();
            for c in 0..self.cols.len() {
                hot.extend(self.bury_col(c, t, &mut row)?);
            }
            mark!("burial");
            // THE ANATEXIS: the crustal beds past their solidus, and the deep crust of the thick columns
            if self.set.anatexis {
                hot.extend(self.deep_hots(&mut row));
                self.anatexis(hot, t, &mut row)?;
            }
            mark!("anatexis");
        }
        self.relax_sea()?;
        mark!("relax_sea");
        // THE GROUND: the references of the seed (the pile the first burial leaves), before anything of the epoch's tectonics
        if t == 0 {
            self.seed_refs(&floors);
        }
        // THE OROGEN: the converging seams shorten and thicken the continental plates over them (`Topo::Physics`)
        if self.set.physics() && self.set.orogeny {
            self.orogen(t, &mut row)?;
        }
        mark!("orogen");
        let t4 = lap();
        // 6. The planet plays the epoch. Its weathering closure is its own law
        // with the realm's share swapped for the realm's measured rate: the
        // realm's CO2 uptake at the climate it saw at the start, following the
        // planet's own law of the climate inside the epoch (so the planet's
        // feedback acts on it). The realm's outgassing replaces its share of
        // the planet's out of the mantle and the slab in `PLANET_SPLIT` equal
        // parts of the epoch, so the feedback acts between them: whole moles
        // move between the planet's stocks, `Carbon::same` stays exact.
        let sc = self.map_scale;
        let share = self.share;
        let to_map = |x: i128| -> i128 { round(x as f64 * sc) as i128 };
        let share_of = |x: i128| -> i128 { round(x as f64 * share) as i128 };
        let w0 = walker(p0, t_k0);
        let w_realm = row.co2_consumed_mol as f64 * sc / t_e;
        let eps = if w0 > 0.0 { (w_realm - share * w0) / w0 } else { 0.0 };
        let w_eff = |p: f64, t: f64| walker(p, t) * (1.0 + eps);
        let (melt_map, slab_map) = (to_map(row.volcanic_co2_mol), to_map(row.slab_co2_mol + row.metamorphic_co2_mol));
        // THE FLOOR: the carbon the realm's floors took down replaces its share of what the planet takes
        // into its slab (altered crust, sediment, outer rise)
        let down_map = to_map(row.floor.subducted_c_mol);
        let (mut moved, mut d_melt, mut d_slab, mut d_in) = (planet::Moved::default(), 0i128, 0i128, 0i128);
        for k in 0..PLANET_SPLIT {
            let mv = self.carbon.step(t_e / PLANET_SPLIT as f64, &self.spec, &tect, &w_eff);
            let n = PLANET_SPLIT as i128;
            // the realm's share of this part, split exactly over the parts
            let part = |x: i128| -> i128 { x / n + i128::from((k as i128) < x % n) };
            let dm = part(melt_map) - share_of(mv.ridge + mv.plume + mv.arc_mantle);
            let ds = part(slab_map) - share_of(mv.arc_slab + mv.metamorphic);
            let di = part(down_map) - share_of(mv.aoc + mv.sediment + mv.outer_rise);
            let cb = &mut self.carbon;
            shift(&mut cb.mantle_mol, &mut cb.th.ocean_c_mol, dm);
            shift(&mut cb.slab_mol, &mut cb.th.ocean_c_mol, ds);
            shift(&mut cb.th.rock_c_mol, &mut cb.slab_mol, di);
            let solar = cb.th.solar;
            cb.th.set_light(solar);
            d_melt += dm;
            d_slab += ds;
            d_in += di;
            moved.ridge += mv.ridge;
            moved.plume += mv.plume;
            moved.arc_mantle += mv.arc_mantle;
            moved.arc_slab += mv.arc_slab;
            moved.metamorphic += mv.metamorphic;
            moved.aoc += mv.aoc;
            moved.sediment += mv.sediment;
            moved.outer_rise += mv.outer_rise;
            moved.deep += mv.deep;
            moved.weathering += mv.weathering;
        }
        let d_w = round(eps * moved.weathering as f64 / (1.0 + eps)) as i128;
        mark!("planet");
        self.relax_sea()?;
        mark!("relax_sea");
        let t45 = lap();
        row.delta_out_mol = d_melt + d_slab;
        row.delta_weathering_mol = d_w;
        row.delta_in_mol = d_in;
        row.floor.ledger_in_c_mol = share * moved.into_slab() as f64;
        row.floor.ledger_trench_c_mol = if tect.trench_km > 0.0 { moved.into_slab() as f64 * self.world.trench_km[t] / tect.trench_km } else { 0.0 };
        row.t_k_end = self.carbon.th.surface_k();
        row.p_co2_ppm_end = self.carbon.th.p_co2_bar() / P0_BAR * 320.0;
        row.th_book_ok = self.carbon.same().is_ok();
        // The realm's fluxes at the scale of the map, per year of the epoch.
        row.weathering_rate = row.co2_consumed_mol as f64 * sc / t_e;
        row.volcanic_rate = (row.volcanic_co2_mol + row.slab_co2_mol) as f64 * sc / t_e;
        row.metamorphic_rate = row.metamorphic_co2_mol as f64 * sc / t_e;
        let pr = &mut row.planet;
        pr.out_mol_yr = moved.out() as f64 / t_e;
        pr.ridge_mol_yr = moved.ridge as f64 / t_e;
        pr.plume_mol_yr = moved.plume as f64 / t_e;
        pr.arc_mol_yr = (moved.arc_mantle + moved.arc_slab) as f64 / t_e;
        pr.meta_mol_yr = moved.metamorphic as f64 / t_e;
        pr.weathering_mol_yr = moved.weathering as f64 / t_e;
        pr.carbon_book_ok = row.th_book_ok;
        pr.mantle_mol = self.carbon.mantle_mol;
        pr.slab_mol = self.carbon.slab_mol;
        pr.surface_mol = self.carbon.surface_mol();
        // The books.
        let b = self.book()?;
        row.book_ok = b.same(&self.book0).is_ok();
        let mut beds_mol = 0i128;
        for c in &self.cols {
            for bed in &c.beds {
                beds_mol += bed.layer.elements_wide().map_err(err("layer"))?.iter().sum::<i128>();
            }
        }
        row.reservoirs = [
            self.mantle.iter().sum(),
            self.deep.iter().sum(),
            beds_mol,
            self.sea.iter().map(|&x| x as i128).sum(),
            // (the world's account: the air's and the open ocean's, one sum as it was before REALM BOOKS split them)
            self.air.iter().sum::<i128>() + self.ocean.iter().sum::<i128>(),
            self.gone.iter().sum(),
            self.slab.iter().sum(),
            self.interior.iter().sum(),
        ];
        row.sea = self.sea_row();
        let t5 = lap();
        row.secs = [t1, t2 - t1, t3 - t2, t4 - t3, t45 - t4, t5 - t45];
        if !row.book_ok {
            let d = b.same(&self.book0).err().unwrap_or([0; N_EL]);
            return Err(format!("the book broke at epoch {t}: {d:?}"));
        }
        row.slab_c_mol_end = self.slab[el(El::C)];
        row.slab_h2o_mol_end = self.slab[el(El::H)] / 2;
        // what the trench took down, per km of it, for the next epoch's arcs
        self.supply = if self.world.trench_km[t] > 0.0 {
            Supply {
                c_per_km: row.floor.subducted_c_mol as f64 * self.map_scale / self.world.trench_km[t],
                h2o_per_km: row.floor.subducted_h2o_mol as f64 * self.map_scale / self.world.trench_km[t],
            }
        } else {
            Supply::default()
        };
        // THE GROUND: the map the epoch ran on, and the next epoch's, made of the piles the epoch left
        row.ground = self.grounds[t].clone();
        mark!("book_check");
        self.ground_next(t)?;
        mark!("ground_next");
        // THE GROUND WATER: the table the epoch's end ground, its rock and its climate hold (the caves and the tubes read it)
        self.ground_epoch(t, &mut row)?;
        mark!("ground_water");
        self.water_start_check(t, &mut row);
        // THE CAVES: the epoch's two grounds are known now, the water table's path between them
        if let Some(snap) = karst_snap {
            self.karst_epoch(t, &snap, t_k0, p0, &mut row)?;
        }
        mark!("karst");
        // THE LAVA TUBES: the epoch's lava on land, the tubes it made, and the older ones it covered
        self.tube_epoch(t, &mut row);
        mark!("tubes");
        if let Some((end, v)) = bk.take() {
            self.books.extend(v);
            self.books_end.push(end);
        }
        self.t_next += 1;
        Ok(row)
    }

    /// Play every epoch.
    pub fn run(&mut self) -> R<()> {
        while self.t_next < EPOCHS {
            let row = self.step()?;
            self.rows.push(row);
        }
        Ok(())
    }

    /// The surface bed of a column and its name.
    pub fn surface(&self, c: usize) -> Option<(&Bed, String)> {
        let b = self.cols[c].beds.last()?;
        Some((b, bed_name(b)))
    }

    /// Thickness of a column's pile, m.
    pub fn pile_m(&self, c: usize) -> f64 {
        let a = self.area_m2();
        self.cols[c].beds.iter().map(|b| island::thickness_m(&b.layer, a)).sum()
    }
}

// ---------------------------------------------------------------------------
// THE GROUND: the elevation of every column from its own pile
// ---------------------------------------------------------------------------

impl Realm {
    /// What share of its own load's weight the plate bears under column `c` in epoch `t` (`Ground::self_w`).
    pub fn self_w_at(&self, t: usize, c: usize) -> f64 {
        self.self_w.get(t).map_or(1.0, |v| v[c])
    }

    /// The mantle's density at the planet's ambient T_P in epoch `t`, kg/m3: Katz's 3300 (`ridge::RHO_MANTLE`,
    /// Table 2's solid, T&S 2.2's mean) at McKenzie's 1315 C less `alpha_mantle` per K of the epoch's T_P over
    /// it (seed 22: T_P is 1290 to 1345 C, so 3300 +/- 1). judgment: the asthenosphere the isostasy floats on.
    pub fn rho_mantle_at(&self, t: usize) -> f64 {
        ridge::RHO_MANTLE * (1.0 - self.set.alpha_mantle * (self.tects[t.min(EPOCHS - 1)].t_p_c - planet::MCKENZIE_T_P_C))
    }

    /// The surface heat flow of a column's setting in epoch `t`, W/m2: burial's (the volcanic province under an
    /// arc or a plume, else the column's own: craton or terrane).
    fn heat_flow_w_m2(&self, c: usize, t: usize) -> f64 {
        match (self.cols[c].history[t.min(EPOCHS - 1)], self.cols[c].crust) {
            (Site::Arc, _) | (Site::Plume, _) => self.set.q_volcanic,
            (_, Crust::Craton) => self.set.q_craton,
            _ => self.set.q_terrane,
        }
    }

    /// Where a continental column's lithosphere is heading in epoch `t` (`thermal_ground_m` at its setting's
    /// heat flow), m.
    fn thermal_target_m(&self, c: usize, t: usize) -> f64 {
        thermal_ground_m(self.set.alpha_mantle, self.tects[t.min(EPOCHS - 1)].t_p_c, flex::T_SURFACE_C, self.set.k_lithosphere, self.heat_flow_w_m2(c, t))
    }

    /// A continental column's elastic thickness in epoch `t`, m: the depth of its conductive geotherm's 450 C
    /// isotherm (`flex::TE_ISOTHERM_C`, Watts 2016 via Bellas et al. 2022), the sea floor's own rule.
    fn te_continental_m(&self, c: usize, t: usize) -> f64 {
        (flex::TE_ISOTHERM_C - flex::T_SURFACE_C) * self.set.k_lithosphere / self.heat_flow_w_m2(c, t)
    }

    /// A column's pile: its thickness (m) and its weight (kg/m2, pore water and solutes included): the beds'
    /// bulk volumes (`island::thickness_m`: the phases by their ds62 molar volumes, glass and the phases with
    /// none by the density `island` states, over one less the porosity) and their masses (`Layer::mass_g`).
    pub fn pile_hm(&self, c: usize) -> (f64, f64) {
        let a = self.area_m2();
        let (mut h, mut m) = (0.0, 0.0);
        for b in &self.cols[c].beds {
            h += island::thickness_m(&b.layer, a);
            m += b.layer.mass_g() * 1.0e-3 / a;
        }
        (h, m)
    }

    /// The mean density of a column's pile, kg/m3 (0 for an empty one).
    pub fn pile_density_kg_m3(&self, c: usize) -> f64 {
        let (h, m) = self.pile_hm(c);
        if h > 0.0 { m / h } else { 0.0 }
    }

    /// The continental crust of a column now, m (0 on sea floor): its crust at the reference (`Column::crust0_m`), what the melts
    /// made inside it and what the shortening thickened it by (`int_h_m`, `root_m`), less the old crust the rain has stripped.
    pub fn crust_m(&self, c: usize) -> f64 {
        let col = &self.cols[c];
        if col.crust == Crust::Ocean {
            return 0.0;
        }
        (col.crust0_m + col.int_h_m + col.root_m - (col.strip_h_m - col.strip_surf_h_m)).max(0.0)
    }

    /// THE OROGEN of epoch `t` (`Topo::Physics`). Every converging seam whose plates are not both sea floor shortens the
    /// continental plate that overrides it (a collision of two lands, both): the columns of that plate within the seam's range
    /// (`World::belt_far`: plates.rs's own, `12 + force / 8` tiles over a trench, `14 + force / 6` for two lands) take up a
    /// share `shorten_share` (Habel 2023: 1 of 8 cm/yr; Oncken 2012: 4 to 14 mm/a) of the planet's convergence rate
    /// (`Tectonics::convergence_mm_yr`, the rate the floor subducts at) over the epoch, S km.
    ///
    /// The belt is a pure shear that takes S out of its width B (the range's reach): its crust thickens by B / (B - S) (the
    /// same cross-section in the narrower belt; infinite for S >= B), up to the crust the column's place allows: the cap
    /// `crust_cap_km` (Habel: 70-80 km under the widest Andes) at the seam, falling linearly across the belt to the crust the
    /// column had at the seed at its edge (`belt_taper`; the cap everywhere with it off), so the factor on a column is
    /// `min(B / (B - S), allowed / crust)` and one already at what it is allowed takes none (the rest of the shortening is the
    /// megathrust's, and the plateau's spreading, which the realm does not model).
    ///
    /// The thickening is the column's own rock: every crust bed of the stack (cumulate, intrusive, basement; the cover rides on
    /// it unscaled) is scaled by the strain, in whole moles (`scaled`, each phase, glass, pore water and solute rounded down) and
    /// poured back into the same bed, and the moles the beds gain are debited from `Realm::interior` (the plate beyond the belt
    /// advances on the shortening: it gives the rock; the book is exact). The crust of the column that the realm does not carry
    /// (below its stack, `crust_m` less the stack's own crust) thickens by the same factor (`root_m`; it is isostasy only: that
    /// rock is not in the book). What the crust beds gain floats at its own Moho with the root (`int_h_m`). The uplift is then
    /// the Airy isostasy of the thickened columns, `ground_next`.
    fn orogen(&mut self, t: usize, row: &mut EpochRow) -> R<()> {
        // ONE HISTORY: the belts shorten in the epochs the globe closes a trench or a collision within the window (the map's
        // converging layout, `World::age`); the rate stays Habel's share of the planet's convergence (the globe's 171 km cell
        // does not resolve a belt's shortening, and its boundary rates reach 155 mm/yr, past Oncken's 4-14 at 1/8). The globe
        // sets the continents' mean height (`ground_next`): the belts are the relief within it
        let age = self.world.age(t);
        let active = self.world.globe_epoch(t).is_none_or(|e| e.trench || e.collision);
        let conv = self.tects[t].convergence_mm_yr;
        let short = self.set.shorten_share * conv;
        let s_km = short * self.set.epoch_years * 1.0e-6;
        let cap = 1000.0 * self.set.crust_cap_km;
        let mut o = OrogenyRow { convergence_mm_yr: conv, shortening_mm_yr: short, shortening_km: s_km, ..OrogenyRow::default() };
        for c in 0..self.cols.len() {
            if !active || self.cols[c].crust == Crust::Ocean {
                continue;
            }
            let reach = self.world.belt_reach[age][self.cols[c].cell];
            if reach == 0 {
                continue;
            }
            o.belt_cols += 1;
            let b = f64::from(reach);
            let before = self.crust_m(c);
            // the crust this column's place in the belt allows: the cap at the seam, the crust of the seed at the belt's edge
            let allowed = if self.set.belt_taper {
                let d = f64::from(self.world.belt_far[age][self.cols[c].cell]) / 5.0;
                let seed = self.cols[c].crust0_m.min(cap);
                seed + (cap - seed) * (1.0 - d / b).clamp(0.0, 1.0)
            } else {
                cap
            };
            let f_cap = allowed / before.max(1.0);
            let f_t = if s_km < b { b / (b - s_km) } else { f64::INFINITY };
            if f_cap <= f_t {
                o.capped_cols += 1;
            }
            let f = f_t.min(f_cap);
            if !(f > 1.0 + 1.0e-9) {
                continue;
            }
            let (mol, dh_stack) = self.thicken(c, f - 1.0, before)?;
            let after = self.crust_m(c);
            o.thickened_cols += 1;
            o.belt_km_mean += b;
            o.strain_mean += after / before - 1.0;
            o.crust_mean_m += after;
            o.crust_max_m = o.crust_max_m.max(after);
            o.added_m += after - before;
            o.added_stack_m += dh_stack;
            o.moles += mol;
        }
        if o.thickened_cols > 0 {
            let n = f64::from(o.thickened_cols);
            o.belt_km_mean /= n;
            o.strain_mean /= n;
            o.crust_mean_m /= n;
        }
        o.interior_mol = self.interior.iter().sum();
        row.orogeny = o;
        Ok(())
    }

    /// Thicken a continental column's crust by the strain `e` (THE OROGEN): every bed of the stack's crust (cumulate, intrusive,
    /// basement; the cover on it rides unscaled) scaled by `e` and poured back into itself in whole moles, the moles debited from
    /// `interior`; the crust of `crust_m` (`Realm::crust_m` before) thickens by `e` of itself in all, what those beds took and the
    /// rest (`root_m`). Returns the moles gained and the thickness the stack's crust beds gained, m.
    fn thicken(&mut self, c: usize, e: f64, crust_m: f64) -> R<(i128, f64)> {
        let area = self.area_m2();
        let (mut dh_in, mut dm_in, mut mol) = (0.0f64, 0.0f64, 0i128);
        for b in 0..self.cols[c].beds.len() {
            // the crust is what shortens: the cover on it (flows, debris, carbonate, salt) rides on it unscaled
            if self.cols[c].beds[b].kind.on_surface() {
                continue;
            }
            let add = scaled(&self.cols[c].beds[b].layer, e, 0)?;
            let w = add.elements_wide().map_err(err("a thickened bed"))?;
            let n: i128 = w.iter().sum();
            if n == 0 {
                continue;
            }
            dh_in += island::thickness_m(&add, area);
            dm_in += add.mass_g() * 1.0e-3 / area;
            for i in 0..N_EL {
                self.interior[i] -= w[i];
            }
            absorb(&mut self.cols[c].beds[b].layer, &add)?;
            mol += n;
        }
        let root = (e * crust_m - dh_in).max(0.0);
        // the rock below the stack is the stack's own: the density of the crust beds that took the strain (else of the whole
        // pile, else the new crust's)
        let rho = if dh_in > 0.0 {
            dm_in / dh_in
        } else {
            let (h, m) = self.pile_hm(c);
            if h > 0.0 { m / h } else { self.set.rho_crust }
        };
        let col = &mut self.cols[c];
        col.int_h_m += dh_in;
        col.int_kg_m2 += dm_in;
        col.root_m += root;
        col.root_kg_m2 += rho * root;
        Ok((mol, dh_in))
    }

    /// The reference of every column whose pile is not the bare crust of a floor that turns over, at the end of
    /// epoch 0 (after its burial). The geology's epoch-0 elevation is that of a continent (or an old ocean
    /// crust) whose crust is old and has cooked: the realm's basement is laid raw and cooks (and gives up its
    /// water, 3 % of its weight, which would lift it 400 m) in its first epoch, an artefact of the start, not of the
    /// ground. So the reference is the pile as the first burial leaves it, with back what the epoch's rain took
    /// off it (`strip_*`: the epoch's erosion is real) and less the rock from below the stack the epoch's top-up
    /// gave it (`below_*`: it is the column's own) and, on sea floor, the lava and intrusions of the epoch's arc
    /// or plume (`ev0_*`: they are on the old crust, not part of it).
    fn seed_refs(&mut self, floors: &[Option<Floor>]) {
        for c in 0..self.cols.len() {
            let ocean = self.cols[c].crust == Crust::Ocean;
            if ocean && (floors[c].is_some() || self.cols[c].history[0] == Site::Ridge) {
                continue;
            }
            let (h, m) = self.pile_hm(c);
            let col = &mut self.cols[c];
            col.ref_h_m = h + col.strip_h_m - col.ev0_h_m - col.below_m;
            col.ref_kg_m2 = m + col.strip_kg_m2 - col.ev0_kg_m2 - col.below_kg_m2;
            if !ocean {
                // everything the epoch-0 events made inside a continent is the seed's
                col.int_h_m = 0.0;
                col.int_kg_m2 = 0.0;
            }
        }
    }

    /// Take the column's pile as its reference (`Column::ref_h_m`) and start the account of what is made inside
    /// it again.
    fn mark_ref(&mut self, c: usize) {
        let (h, m) = self.pile_hm(c);
        let col = &mut self.cols[c];
        col.ref_h_m = h;
        col.ref_kg_m2 = m;
        col.int_h_m = 0.0;
        col.int_kg_m2 = 0.0;
    }

    /// The columns' elevations laid over the map's 1 km cells, bilinearly between the columns' centres (a
    /// column stands for the `grid_n` km block round its centre; outside the outermost centres the edge column's
    /// value is held): the map's cells are then the columns' own values at the columns' own cells, and the land
    /// and the sea of the map are where the interpolated ground crosses the sea. judgment: the ground between two
    /// columns is the straight line between them (no sub-column relief: the relief the denudation reads is the
    /// resolved ground's, `relief_in` of this map). The weights are `DatumGrid`'s, the one place that owns them:
    /// whatever else lays a per-column quantity over the map (the rivers' lowering of the ground at a river cell,
    /// `river_realm.rs`) reads them from there.
    fn datum_map(&self, z: &[f64]) -> Vec<f32> {
        let grid = DatumGrid::new(self.set.grid_n);
        let mut d = vec![0.0f32; N];
        for y in 0..H as usize {
            for x in 0..W as usize {
                d[y * W as usize + x] = grid.at(z, x, y) as f32;
            }
        }
        d
    }

    /// The water over a map of datum elevations at sea level `s`, m x km2 (a cell is a km2).
    fn volume_at(d: &[f32], s: f64) -> f64 {
        d.iter().map(|&v| (s - f64::from(v)).max(0.0)).sum()
    }

    /// The sea level that holds the window's water (`sea_v0`: the volume of the epoch-0 map at its own sea
    /// level) over the map `d`: bisection on the volume, which only rises with the level. judgment: the window
    /// stands for a sample of the planet's ocean and the planet's water is not lost (`ocean_m_per_land_column`
    /// is also this window's); the planet's own mean ocean depth (the cosmos's `seas`) is printed beside.
    fn sea_for(&self, d: &[f32]) -> f64 {
        if !self.set.sea_by_volume {
            return 0.0;
        }
        let (mut lo, mut hi) = (-15000.0f64, 15000.0f64);
        for _ in 0..60 {
            let mid = 0.5 * (lo + hi);
            if Self::volume_at(d, mid) < self.sea_v0 {
                lo = mid;
            } else {
                hi = mid;
            }
        }
        0.5 * (lo + hi)
    }

    /// Epoch 0's ground, the seed: the old geology's height at every column's cell (`Column::seed_m`) laid
    /// over the map, the sea level of the datum, the volume of water the window holds at it; and the thermal
    /// state every continental column's lithosphere has then.
    fn seed_ground(&mut self) {
        for c in 0..self.cols.len() {
            if self.cols[c].crust != Crust::Ocean {
                let th = self.thermal_target_m(c, 0);
                self.cols[c].th_m = th;
                self.cols[c].th0_m = th;
            }
        }
        if self.set.physics() {
            let z: Vec<f64> = self.cols.iter().map(|c| c.seed_m).collect();
            let d = self.datum_map(&z);
            self.sea_v0 = Self::volume_at(&d, 0.0);
            let height = d.iter().map(|&v| f64::from(v).round().clamp(-30000.0, 30000.0) as i16).collect();
            self.finish_ground(0, z, height, 0.0, (0.0, 0.0), 0.0);
        } else {
            // the geology's own maps for every epoch, from the start (v1.5's: the epochs make none)
            for t in 0..=EPOCHS {
                self.old_ground(t);
            }
        }
    }

    /// The geology's own map as the epoch's ground (`Topo::Map`: v1.5's).
    fn old_ground(&mut self, t_idx: usize) {
        let height = self.world.above[t_idx.min(EPOCHS - 1)].clone();
        let z: Vec<f64> = self.cols.iter().map(|c| f64::from(height[c.cell])).collect();
        self.finish_ground(t_idx, z, height, 0.0, (0.0, 0.0), 0.0);
    }

    /// Keep the map of epoch `t_idx` (`EPOCHS`: the end of the history): its heights, the columns' elevations,
    /// the sea level, the relief the epoch's denudation reads, and the row that compares it with the geology's.
    fn finish_ground(&mut self, t_idx: usize, elev: Vec<f64>, height: Vec<i16>, sea: f64, flex_dev: (f64, f64), floor_dev: f64) {
        let t_old = t_idx.min(EPOCHS - 1);
        let old = &self.world.above[t_old];
        let nn = height.len() as f64;
        let (mut sa, mut sb, mut saa, mut sbb, mut sab) = (0.0f64, 0.0f64, 0.0f64, 0.0f64, 0.0f64);
        let (mut land, mut land_sum, mut sea_sum, mut old_land, mut old_land_sum, mut old_sea_sum) = (0u32, 0.0f64, 0.0f64, 0u32, 0.0f64, 0.0f64);
        let (mut hi, mut lo) = (f64::MIN, f64::MAX);
        for i in 0..height.len() {
            let (a, b) = (f64::from(height[i]), f64::from(old[i]));
            sa += a;
            sb += b;
            saa += a * a;
            sbb += b * b;
            sab += a * b;
            hi = hi.max(a);
            lo = lo.min(a);
            if a > 0.0 {
                land += 1;
                land_sum += a;
            } else {
                sea_sum -= a;
            }
            if b > 0.0 {
                old_land += 1;
                old_land_sum += b;
            } else {
                old_sea_sum -= b;
            }
        }
        let (ma, mb) = (sa / nn, sb / nn);
        let (va, vb) = (saa / nn - ma * ma, sbb / nn - mb * mb);
        let corr = if va > 0.0 && vb > 0.0 { (sab / nn - ma * mb) / sqrt(va * vb) } else { f64::NAN };
        let sea_n = (height.len() as u32 - land).max(1) as f64;
        let old_sea_n = (height.len() as u32 - old_land).max(1) as f64;
        let radius = self.set.relief_radius_km;
        let cells: Vec<usize> = self.cols.iter().map(|c| c.cell).collect();
        if t_idx < EPOCHS {
            // (THE RIVERS: the window's lowest ground has the beds' depth in it, `river_realm.rs`; the ground's own with the flag off)
            let (relief, frac) = self.read_relief(&height, &self.river_d);
            self.relief.push(relief);
            // (the depths it was read with, kept: `river_relief_at` reads the same relief again from them, after the play)
            self.river_d_kept.push(self.river_d.clone());
            self.base_frac.push(frac);
        }
        let land_cols = cells.iter().filter(|&&cell| height[cell] > 0).count() as u32;
        let relief_mean = if land_cols > 0 { cells.iter().filter(|&&cell| height[cell] > 0).map(|&cell| relief_in(&height, cell, radius)).sum::<f64>() / f64::from(land_cols) } else { 0.0 };
        // the datum map is not kept: the water over it is the heights' (the sea cells' depths)
        let row = GroundRow {
            t: t_idx,
            sea_m: sea,
            water_m_km2: sea_sum,
            land_frac: f64::from(land) / nn,
            land_mean_m: if land > 0 { land_sum / f64::from(land) } else { 0.0 },
            ocean_mean_m: sea_sum / sea_n,
            highest_m: hi,
            deepest_m: -lo,
            land_cols,
            corr_old: corr,
            mean_diff_old_m: ma - mb,
            old_land_frac: f64::from(old_land) / nn,
            old_land_mean_m: if old_land > 0 { old_land_sum / f64::from(old_land) } else { 0.0 },
            old_ocean_mean_m: old_sea_sum / old_sea_n,
            flex_rms_m: flex_dev.0,
            flex_max_m: flex_dev.1,
            relief_mean_m: relief_mean,
            floor_dev_max_m: floor_dev,
        };
        if self.set.physics() {
            let crust: Vec<f64> = (0..self.cols.len()).map(|c| self.crust_m(c)).collect();
            self.crust_hist.push(crust);
        }
        self.height.push(height);
        self.elev.push(elev);
        self.sea_level_m.push(sea);
        self.grounds.push(row);
    }

    /// THE GROUND of epoch `t_done + 1` (`EPOCHS`: the end of the history), from the piles the epoch `t_done`
    /// left: every column's elevation by `isostasy`, the map of the window by `datum_map`, the sea level that
    /// holds the window's water, the relief the next epoch's denudation reads. See the module doc.
    ///
    /// * A continental column stands at the geology's elevation of epoch 0 (`Column::seed_m`: the one number
    ///   the old map gives, as a continent has no ridge age to date its crust) with the thermal state its
    ///   lithosphere has now less the one it had then, plus the response of its pile's change since: the crust
    ///   made inside it floats at its own Moho (`dh_int`), what lies on it and what the rain took (`dh_surf`)
    ///   is a load on the plate. The rock a top-up brought up from below is the column's own already.
    /// * An oceanic column stands at GDH1's depth for its age (Stein & Stein 1992, `flex::seafloor_depth_m`:
    ///   the thermal isostasy of the cooling plate, the depth of the bare crust) plus the response of
    ///   what has been laid since its reference crust. An oceanic column whose floor turns over at the
    ///   start of the next epoch (`floor_cand`) arrives bare: its sediments are gone with the old floor.
    ///
    /// The sea level is solved with the water loads at the epoch before's level and again at its own
    /// (two passes: a metre of sea over a sea floor sinks it 0.44 m, the answer converges in one).
    fn ground_next(&mut self, t_done: usize) -> R<()> {
        let t_next = t_done + 1;
        if !self.set.physics() {
            return Ok(());
        }
        let t_eff = t_next.min(EPOCHS - 1);
        let n = self.cols.len();
        // the continental lithospheres' thermal adjustment in the epoch just played
        if self.set.thermal_ground {
            let relax = 1.0 - exp(-self.set.epoch_years * 1.0e-6 / self.set.thermal_tau_myr);
            for c in 0..n {
                if self.cols[c].crust != Crust::Ocean {
                    let target = self.thermal_target_m(c, t_done);
                    self.cols[c].th_m += (target - self.cols[c].th_m) * relax;
                }
            }
        }
        let rho_m = self.rho_mantle_at(t_eff);
        let block_m = f64::from(self.set.grid_n.max(1)) * 1000.0;
        let gdh = |age: f64| flex::seafloor_depth_m(flex::DepthModel::Gdh1, age);
        let mut inputs: Vec<GroundCol> = Vec::with_capacity(n);
        let mut bare: Vec<bool> = Vec::with_capacity(n);
        let steer = self.steer_on();
        // REALM RIFT: the window's own stretching (zero when off)
        let rift_m = self.rift_offsets(t_next, rho_m);
        for c in 0..n {
            let col = &self.cols[c];
            let at_m = (f64::from(col.at.0) * 1000.0, f64::from(col.at.1) * 1000.0);
            let (h, m) = self.pile_hm(c);
            let rho_bar = if h > 0.0 { (m / h).clamp(1500.0, rho_m - 1.0) } else { 2800.0 };
            let mut g = GroundCol { at_m, ..GroundCol::default() };
            let mut is_bare = false;
            // what the rain stripped of the old crust is the mean lowering of the column's ground: the realm's relief law is
            // the local Airy one (`iso_path`), so that part floats locally (with what is made inside the column); what lies on
            // the surface (laid by the melts, the rivers, the sea) is carried by the plate, and so is its unloading
            let (strip_h, strip_kg) = (col.strip_h_m - col.strip_surf_h_m, col.strip_kg_m2 - col.strip_surf_kg_m2);
            if col.crust == Crust::Ocean {
                // the floor of the next epoch arrives bare (its sediments went with the old floor)
                is_bare = t_next < EPOCHS && self.set.floor_turnover && (col.history[t_next] == Site::Ridge || self.floor_cand(c, t_next));
                let age = if is_bare { self.floor_age_myr(c, t_next) } else { self.crust_age_myr(c, t_done) };
                let depth = gdh(age);
                g.z_ref_m = -depth;
                g.water_ref_m = depth;
                g.te_m = flex::elastic_thickness_m(flex::Cooling::GDH1_HALF_SPACE, age);
                if !is_bare {
                    g.dh_int_m = col.int_h_m - strip_h;
                    g.dm_int_kg_m2 = col.int_kg_m2 - strip_kg;
                    g.dh_surf_m = h - col.ref_h_m - col.int_h_m + strip_h;
                    g.dm_surf_kg_m2 = m - col.ref_kg_m2 - col.int_kg_m2 + strip_kg;
                }
            } else {
                // ONE HISTORY: the globe sets the continental columns' mean height (below)
                g.z_ref_m = col.seed_m + (col.th_m - col.th0_m) + self.globe_off_m + rift_m[c];
                g.water_ref_m = (-(col.seed_m + self.globe_off_m + rift_m[c])).max(0.0);
                g.te_m = self.te_continental_m(c, t_done);
                // (the crust the shortening thickened below the stack floats at its own Moho)
                g.dh_int_m = col.int_h_m - strip_h + col.root_m;
                g.dm_int_kg_m2 = col.int_kg_m2 - strip_kg + col.root_kg_m2;
                g.dh_surf_m = h - col.ref_h_m - col.below_m - col.int_h_m + strip_h;
                g.dm_surf_kg_m2 = m - col.ref_kg_m2 - col.below_kg_m2 - col.int_kg_m2 + strip_kg;
            }
            if steer {
                // ONE GROUND: the mantle flow's stress on the column's plate (`realm_ground.rs`)
                g.dm_dyn_kg_m2 = -rho_m * self.steer_m[c];
            }
            g.rho_infill = if g.z_ref_m < 0.0 { RHO_SEA } else { rho_bar };
            inputs.push(g);
            bare.push(is_bare);
        }
        let mut sea = *self.sea_level_m.last().unwrap_or(&0.0);
        let mut ground = Ground::default();
        let mut d = Vec::new();
        // ONE HISTORY: the globe's height of the continents over the footprint at this ground (its isostasy of its own 171 km column,
        // its erosion included) is the continental columns' mean: the realm's erosion and deposition shape the relief within it. The
        // shift is solved with the sea (one more round of the two passes when it moves)
        let target = if self.globe_crust_on() { None } else { self.world.drive.as_ref().map(|dr| rift::foot_at(&dr.spots, t_next.min(EPOCHS), self.set.foot_epoch_mean)).filter(|v| v.is_finite()) };
        let cont: Vec<usize> = (0..n).filter(|&c| self.cols[c].crust != Crust::Ocean).collect();
        // REALM IRON v2: the window's own precipitates weigh on the plate, and the mean it is held to sags by what the plate bears beneath it (`pin_load`)
        let (sag_m, pin_load_kg) = match target {
            Some(_) => self.pin_sag(&inputs, &bare, &GroundSet { block_m, rho_m, rho_w: RHO_SEA, g: self.gravity, sea_m: sea, flexure: self.set.flex_ground }),
            None => (0.0, 0.0),
        };
        let foot_held = target;
        let target = target.map(|w| w + sag_m);
        for round in 0..6 {
            for _ in 0..2 {
                let set = GroundSet { block_m, rho_m, rho_w: RHO_SEA, g: self.gravity, sea_m: sea, flexure: self.set.flex_ground };
                ground = isostasy(&inputs, &set);
                d = self.datum_map(&ground.z_m);
                // ONE HISTORY: the sea moves with the globe's, from epoch 0's
                sea = self.sea_for(&d) + self.world.drive.as_ref().map_or(0.0, |dr| dr.sea_m[t_next.min(EPOCHS)]);
            }
            let Some(want) = target else { break };
            if cont.is_empty() || round == 5 {
                break;
            }
            let mean = if steer {
                // (ONE GROUND on: the hold is of the ground without the steering's offsets)
                cont.iter().map(|&c| ground.z_m[c] - sea - self.steer_m[c]).sum::<f64>() / cont.len() as f64
            } else {
                cont.iter().map(|&c| ground.z_m[c] - sea).sum::<f64>() / cont.len() as f64
            };
            let dz = want - mean;
            if dz.abs() < 0.5 {
                break;
            }
            self.globe_off_m += dz;
            for &c in &cont {
                inputs[c].z_ref_m += dz;
                inputs[c].water_ref_m = (-(self.cols[c].seed_m + self.globe_off_m + rift_m[c])).max(0.0);
            }
        }
        if let (Some(foot), true) = (foot_held, self.set.pin_load || self.set.foot_epoch_mean) {
            let mean_m = if cont.is_empty() { f64::NAN } else { cont.iter().map(|&c| ground.z_m[c] - sea).sum::<f64>() / cont.len() as f64 };
            let te_m = if cont.is_empty() { f64::NAN } else { cont.iter().map(|&c| inputs[c].te_m).sum::<f64>() / cont.len() as f64 };
            self.pin_rows.push(rift::PinRow { t: t_next, foot_m: foot, sag_m, mean_m, load_kg_m2: pin_load_kg, airy_m: -pin_load_kg / rho_m, te_m });
        }
        if self.globe_crust_on() {
            self.hold_globe_crust(t_next, &mut inputs, GroundSet { block_m, rho_m, rho_w: RHO_SEA, g: self.gravity, sea_m: sea, flexure: self.set.flex_ground }, self.world.drive.as_ref().map_or(0.0, |dr| dr.sea_m[t_next.min(EPOCHS)]), &mut ground, &mut d, &mut sea);
        }
        // ONE GROUND: at the steered grounds the mantle's flow moves the columns toward the settings' (`realm_ground.rs`)
        if steer {
            let gset = GroundSet { block_m, rho_m, rho_w: RHO_SEA, g: self.gravity, sea_m: sea, flexure: self.set.flex_ground };
            let sea_add = self.world.drive.as_ref().map_or(0.0, |dr| dr.sea_m[t_next.min(EPOCHS)]);
            self.steer_ground(t_next, &mut inputs, gset, sea_add, &mut ground, &mut d, &mut sea);
        }
        self.self_w.push(ground.self_w.clone());
        self.loads.push(inputs.iter().map(|g| (g.dh_surf_m, g.dm_surf_kg_m2)).collect());
        let z: Vec<f64> = ground.z_m.iter().map(|&v| v - sea).collect();
        let height: Vec<i16> = d.iter().map(|&v| (f64::from(v) - sea).round().clamp(-30000.0, 30000.0) as i16).collect();
        let n_f = n as f64;
        let rms = sqrt(ground.z_m.iter().zip(&ground.z_airy_m).map(|(a, b)| (a - b) * (a - b)).sum::<f64>() / n_f);
        let max = ground.z_m.iter().zip(&ground.z_airy_m).map(|(a, b)| (a - b).abs()).fold(0.0, f64::max);
        let floor_dev = (0..n).filter(|&c| bare[c]).map(|c| (ground.z_m[c] - inputs[c].z_ref_m).abs()).fold(0.0, f64::max);
        self.finish_ground(t_next, z, height, sea, (rms, max), floor_dev);
        Ok(())
    }

    // -----------------------------------------------------------------------
    // THE CAVES (`caves.rs`)
    // -----------------------------------------------------------------------

    /// Whether a bed can hold a passage: a carbonate bed whose calcite (aragonite counted: it turns to calcite where the table
    /// exposes it) is at least `Set::calcite_share_min` of its carbonate (a dolostone is not karstified), and, if burial has
    /// recrystallised it, only where `Set::marble`.
    fn karst_ok(&self, b: &Bed) -> bool {
        if b.kind != Kind::Carbonate {
            return false;
        }
        if b.meta.is_some() && !self.set.karst.marble {
            return false;
        }
        let cal = (b.layer.mol_of(Phase::Calcite) + b.layer.mol_of(Phase::Aragonite)) as f64;
        let dol = b.layer.mol_of(Phase::Dolomite) as f64;
        cal > 0.0 && cal >= self.set.karst.calcite_share_min * (cal + dol)
    }

    /// The carbonate beds of a column in the rock's frame, bottom first: (bed index, id = (epoch laid, number among the
    /// carbonate beds of that epoch from the bottom), elevation of the bottom, thickness), the stack's top at `z_surf_m`.
    fn karst_beds(&self, c: usize, z_surf_m: f64) -> Vec<(usize, (usize, u8), f64, f64)> {
        let beds = &self.cols[c].beds;
        if !beds.iter().any(|b| b.kind == Kind::Carbonate) {
            return Vec::new();
        }
        let area = self.area_m2();
        let th: Vec<f64> = beds.iter().map(|b| island::thickness_m(&b.layer, area)).collect();
        let mut above = 0.0;
        let mut z_bot = vec![0.0; beds.len()];
        for i in (0..beds.len()).rev() {
            z_bot[i] = z_surf_m - above - th[i];
            above += th[i];
        }
        let mut count: BTreeMap<usize, u8> = BTreeMap::new();
        let mut out = Vec::new();
        for (i, b) in beds.iter().enumerate() {
            if b.kind != Kind::Carbonate {
                continue;
            }
            let k = count.entry(b.born).or_insert(0);
            if self.karst_ok(b) {
                out.push((i, (b.born, *k), z_bot[i], th[i]));
            }
            *k = k.saturating_add(1);
        }
        out
    }

    /// Where every column's limestone stands at the epoch's start: (epoch laid, number, bottom, thickness).
    fn karst_snapshot(&self, t: usize) -> Vec<Vec<(usize, u8, f64, f64)>> {
        (0..self.cols.len())
            .map(|c| self.karst_beds(c, self.elev[t][c]).into_iter().map(|(_, id, z_bot, th)| (id.0, id.1, z_bot, th)).collect())
            .collect()
    }

    /// The base level of a column's window in a map: the valley floor, or the sea (the same as `base_frac`'s).
    fn karst_base_m(&self, height: &[i16], cell: usize) -> f64 {
        let (_, lo) = window_in(height, cell, self.set.relief_radius_km);
        f64::from(lo.max(0))
    }

    /// Move calcite for a column's passages: `diss` moles dissolved from the bed by the conduits and `dep` laid in it again as
    /// speleothem (negative: the speleothem was taken back). The rain's CO2 comes from the air and its water from the sea; the
    /// bicarbonate goes to the sea, or to the pan of a closed basin; the CO2 a speleothem frees goes to the air. Exact.
    fn karst_move(&mut self, c: usize, bi: usize, diss: i64, dep: i64, closed: bool) -> R<()> {
        let lay = dep.max(0);
        // (what the bed holds caps it: `caves::advance` caps the passages' dissolution and laying at the bed's calcite, and
        // a speleothem taken back is the passage's own, laid in the bed; this is the book's guard, not a rule)
        let have = self.cols[c].beds[bi].layer.mol_of(Phase::Calcite);
        let diss = diss.min((have - (-dep).max(0) - lay).max(0));
        let take = diss + (-dep).max(0) + lay;
        if take <= 0 || take > have {
            return Ok(());
        }
        let mut v = [0i64; N_EL];
        v[el(El::H)] = 2 * take;
        v[el(El::O)] = 3 * take;
        v[el(El::C)] = take;
        add_to(&mut self.sea, el(El::H), -2 * i128::from(take))?;
        add_to(&mut self.sea, el(El::O), -i128::from(take))?;
        self.air[el(El::C)] -= i128::from(take);
        self.air[el(El::O)] -= 2 * i128::from(take);
        {
            let layer = &mut self.cols[c].beds[bi].layer;
            karst::move_calcite(layer, &mut v, take).map_err(err("dissolve calcite (caves)"))?;
            if lay > 0 {
                karst::move_calcite(layer, &mut v, -lay).map_err(err("lay a speleothem"))?;
            }
        }
        // the CO2 the speleothem frees leaves to the air
        if lay > 0 {
            v[el(El::C)] -= lay;
            v[el(El::O)] -= 2 * lay;
            self.air[el(El::C)] += i128::from(lay);
            self.air[el(El::O)] += 2 * i128::from(lay);
        }
        for i in 0..N_EL {
            if v[i] == 0 {
                continue;
            }
            if closed {
                self.cols[c].pan[i] += i128::from(v[i]);
            } else {
                add_to(&mut self.sea, i, i128::from(v[i]))?;
            }
        }
        Ok(())
    }

    // -----------------------------------------------------------------------
    // THE LAVA TUBES (`tube.rs`)
    // -----------------------------------------------------------------------

    /// The flow beds of a column in the rock's frame, bottom first: (bed index, id = (epoch laid, number among the flow beds of that
    /// epoch from the bottom), elevation of the bottom, thickness), the stack's top at `z_surf_m`.
    fn flow_beds(&self, c: usize, z_surf_m: f64) -> Vec<(usize, (usize, u8), f64, f64)> {
        let beds = &self.cols[c].beds;
        if !beds.iter().any(|b| b.kind == Kind::Flow) {
            return Vec::new();
        }
        let area = self.area_m2();
        let th: Vec<f64> = beds.iter().map(|b| island::thickness_m(&b.layer, area)).collect();
        let mut above = 0.0;
        let mut z_bot = vec![0.0; beds.len()];
        for i in (0..beds.len()).rev() {
            z_bot[i] = z_surf_m - above - th[i];
            above += th[i];
        }
        let mut count: BTreeMap<usize, u8> = BTreeMap::new();
        let mut out = Vec::new();
        for (i, b) in beds.iter().enumerate() {
            if b.kind != Kind::Flow {
                continue;
            }
            let k = count.entry(b.born).or_insert(0);
            out.push((i, (b.born, *k), z_bot[i], th[i]));
            *k = k.saturating_add(1);
        }
        out
    }

    /// The edifices of an epoch: the columns laid lava on land, in connected sets (columns a grid step apart, diagonals too).
    fn tube_edifices(&self, lava_cols: &[usize]) -> Vec<Vec<usize>> {
        let n = self.set.grid_n.max(1);
        let at: BTreeMap<(i32, i32), usize> = lava_cols.iter().map(|&c| (self.cols[c].at, c)).collect();
        let mut seen: BTreeMap<usize, bool> = BTreeMap::new();
        let mut out = Vec::new();
        for &c0 in lava_cols {
            if seen.contains_key(&c0) {
                continue;
            }
            let mut comp = vec![c0];
            seen.insert(c0, true);
            let mut k = 0;
            while k < comp.len() {
                let (x, y) = self.cols[comp[k]].at;
                for dx in [-n, 0, n] {
                    for dy in [-n, 0, n] {
                        if let Some(&c) = at.get(&(x + dx, y + dy)) {
                            if !seen.contains_key(&c) {
                                seen.insert(c, true);
                                comp.push(c);
                            }
                        }
                    }
                }
                k += 1;
            }
            out.push(comp);
        }
        out
    }

    /// The tubes of epoch `t`, after the epoch's ground is known (module `tube`): the tubes the columns held are filled by the lava
    /// laid on them this epoch (`tube::settle`) and unroofed where the denudation took their roof; the lava the epoch laid on land
    /// makes tubes in each edifice where it is pahoehoe on a slope that drains a tube (the edifice's lava over `Set::edifice_years`
    /// is the supply, a sustained eruption of at least `Set::q_min_m3_s`); the water table of the epoch's end (the column's base
    /// level and `Set::table_m`) says which are dry. Tubes are voids: the book is not touched.
    fn tube_epoch(&mut self, t: usize, row: &mut EpochRow) {
        let set = self.set.tubes;
        if !set.on {
            return;
        }
        let clock = std::time::Instant::now();
        let t_e = self.set.epoch_years;
        let area = self.area_m2();
        let g = self.gravity;
        let mut tr = TubeRow::default();
        // the table at the epoch's end in a column: the base level of its window and a few metres over it
        let table_of = |this: &Realm, c: usize, s1: f64| -> f64 {
            let b1 = this.karst_base_m(&this.height[t + 1], this.cols[c].cell);
            // THE GROUND WATER: the head the epoch's end ground holds under the column; else the old constant offset from the base level
            this.table_m(t, c).unwrap_or_else(|| b1 + set.table_m.min(0.5 * (s1 - b1).max(0.0)))
        };
        // --- the tubes the columns held ---
        for c in 0..self.cols.len() {
            if self.cols[c].tubes.is_empty() {
                continue;
            }
            let s1 = self.elev[t + 1][c];
            let beds = self.flow_beds(c, s1);
            let cover = self.tube_lava_m[c];
            let table = table_of(self, c, s1);
            let mut tubes = std::mem::take(&mut self.cols[c].tubes);
            for tb in tubes.iter_mut() {
                // the lava laid on the column this epoch covers a tube of the epochs before (a tube of this epoch is `born` below)
                let (f, _) = tube::settle(&set, tb, cover, 0.0);
                tr.filled += f;
                // the roof the denudation left it, from the host bed's own thickness
                match beds.iter().find(|b| b.1 == tb.host) {
                    Some(&(_, _, z_bot, th)) => {
                        tb.roof_m = th - tb.y_floor_m - tb.height_m;
                        if tb.roof_m <= 0.0 {
                            tr.unroofed += tb.count;
                            tb.unroofed += tb.count;
                            tb.count = 0.0;
                        } else {
                            tube::set_state(tb, z_bot + tb.y_floor_m, table);
                        }
                    }
                    None => {
                        tr.unroofed += tb.count;
                        tb.unroofed += tb.count;
                        tb.count = 0.0;
                    }
                }
            }
            tubes.retain(|x| x.count > 0.0);
            self.cols[c].tubes = tubes;
        }
        // --- the lava of the epoch ---
        let lava_cols: Vec<usize> = (0..self.cols.len()).filter(|&c| self.tube_lava_m[c] > 0.0).collect();
        tr.lava_cols = lava_cols.len() as u32;
        let set_ix = |h: Site| -> usize {
            match h {
                Site::Plume => 0,
                Site::Arc => 1,
                _ => 2,
            }
        };
        for &c in &lava_cols {
            tr.by_setting[set_ix(self.cols[c].history[t])] += 1;
        }
        let edifices = self.tube_edifices(&lava_cols);
        tr.edifices = edifices.len() as u32;
        let (mut q_sum, mut len_sum) = (0.0f64, 0.0f64);
        let mut tube_by = [0u32; 3];
        for comp in &edifices {
            let v_cl: f64 = comp.iter().map(|&c| self.tube_lava_m[c] * area).sum();
            tr.lava_km3 += v_cl * 1.0e-9;
            let supply = v_cl / (set.edifice_years * tube::YEAR_S);
            let q = tube::vent_q(&set, supply);
            for &c in comp {
                let (s0, s1) = (self.elev[t][c], self.elev[t + 1][c]);
                let beds = self.flow_beds(c, s1);
                let h_lava = self.tube_lava_m[c];
                tr.lava_m_mean += h_lava;
                tr.e_m_myr_mean += self.tube_e_m_yr[c] * 1.0e6;
                // the lava, as it erupted (the thickest flow laid on the column this epoch), else the epoch's bed
                let host = beds.iter().filter(|b| b.1 .0 == t).last().copied();
                let oxides = self.tube_lava_ox[c].map(|x| x.1).or_else(|| host.map(|(bi, _, _, _)| self.cols[c].beds[bi].layer.oxides()));
                let Some(lava) = oxides.and_then(|o| tube::lava_of(&set, &o)) else {
                    tr.no_lava_cols += 1;
                    continue;
                };
                // the slope: the relief of the column's window over its span, the path: the fall to its base level over that slope
                let cell = self.cols[c].cell;
                let (hi, lo) = window_in(&self.height[t + 1], cell, self.set.relief_radius_km);
                let relief = f64::from(hi) - f64::from(lo.max(0));
                let slope = tube::slope_of(relief.max(0.0), 2.0 * self.set.relief_radius_km * 1000.0);
                let b1 = self.karst_base_m(&self.height[t + 1], cell);
                let drop = (s1.max(s0) - b1).max(0.0);
                let path = tube::path_m(drop, slope);
                let f = tube::form(&set, &lava, q, slope, path, g);
                tr.q_crit_mean_m3_s += f.q_crit_m3_s;
                if f.pahoehoe {
                    tr.pahoehoe_cols += 1;
                }
                if let Some(_why) = f.no_tube {
                    if !f.pahoehoe {
                        tr.aa_cols += 1;
                    } else if !f.drains {
                        tr.flat_cols += 1;
                    } else {
                        tr.short_cols += 1;
                    }
                    continue;
                }
                // THE PRESENT'S CLOCK: a column whose lava was laid in the epoch's last window (a shield's life) made its tubes in that window and
                // loses them to the window's own lava and E; any other column's tubes are born through the whole epoch, as ever
                let window = self.tube_window_yr[c];
                let (e_yr, years) = if window > 0.0 { (self.tube_e_late_m_yr[c], window) } else { (self.tube_e_m_yr[c], t_e) };
                let (s_birth, a_max) = tube::birth_window(&set, h_lava, years, e_yr);
                if window > 0.0 {
                    tr.window_cols += 1;
                }
                tr.span_max_yr = tr.span_max_yr.max(a_max);
                let made_all = h_lava * area / f.eruption_m3 * set.fed_share;
                let count = made_all * s_birth;
                tr.made += made_all;
                tr.filled += made_all - count;
                let length_m = f.length_m * set.drained_share;
                tr.tube_cols += 1;
                tube_by[set_ix(self.cols[c].history[t])] += 1;
                q_sum += q;
                len_sum += length_m;
                // the tubes sit near the top of the epoch's top flow bed; a bed the epoch's rain stripped (or one thinner than a roof
                // and a tube) holds none: they are unroofed
                let Some((bi, id, z_bot, th)) = host else {
                    tr.unroofed += count;
                    tr.host_gone += 1;
                    continue;
                };
                let _ = bi;
                let y_floor = th - set.roof_m - f.section.height_m;
                if !(count > 0.0) || !(length_m > 0.0) || !(y_floor >= 0.0) {
                    tr.unroofed += count;
                    tr.host_gone += 1;
                    continue;
                }
                let table = table_of(self, c, s1);
                let mut tb = tube::Tube {
                    born: t,
                    host: id,
                    count,
                    length_m,
                    width_m: f.section.width_m,
                    height_m: f.section.height_m,
                    slope_deg: slope,
                    q_m3_s: q,
                    cooling_c_km: f.cooling_c_km,
                    downcut_m: f.section.downcut_m,
                    y_floor_m: y_floor,
                    z_floor_m: z_bot + y_floor,
                    roof_m: set.roof_m,
                    dry_m: 0.0,
                    wt_m: 0.0,
                    flooded_m: 0.0,
                    state: tube::State::Dry,
                    filled: made_all - count,
                    unroofed: 0.0,
                    born_yr: if window > 0.0 { (t + 1) as f64 * t_e - 0.5 * a_max } else { t as f64 * t_e },
                    dry_years: 0.0,
                };
                tube::set_state(&mut tb, z_bot + y_floor, table);
                self.cols[c].tubes.push(tb);
                self.cols[c].tube_span_yr.insert(t, a_max);
            }
        }
        if tr.lava_cols > 0 {
            tr.lava_m_mean /= f64::from(tr.lava_cols);
            tr.e_m_myr_mean /= f64::from(tr.lava_cols);
            tr.q_crit_mean_m3_s /= f64::from(tr.lava_cols);
        }
        if tr.tube_cols > 0 {
            tr.q_mean_m3_s = q_sum / f64::from(tr.tube_cols);
            tr.length_mean_km = len_sum / f64::from(tr.tube_cols) * 1.0e-3;
        }
        // --- what the realm holds ---
        tr.lowest_dry_z_m = f64::NAN;
        for c in 0..self.cols.len() {
            if self.cols[c].tubes.is_empty() {
                continue;
            }
            tr.cave_cols += 1;
            for tb in &self.cols[c].tubes {
                tr.count += tb.count;
                match tb.state {
                    tube::State::Dry => tr.dry += tb.count,
                    tube::State::Partly => tr.partly += tb.count,
                    tube::State::Flooded => tr.flooded += tb.count,
                }
                tr.length_km += tb.count * tb.length_m * 1.0e-3;
                tr.dry_km += tb.count * tb.dry_m * 1.0e-3;
                tr.wt_km += tb.count * tb.wt_m * 1.0e-3;
                tr.flooded_km += tb.count * tb.flooded_m * 1.0e-3;
                tr.void_m3 += tb.void_m3();
                if tb.walkable(&set) {
                    tr.walkable += tb.count;
                    tr.walkable_km += tb.count * tb.length_m * 1.0e-3;
                }
                tr.longest_km = tr.longest_km.max(tb.length_m * 1.0e-3);
                if tb.state == tube::State::Dry && !(tb.z_floor_m >= tr.lowest_dry_z_m) {
                    tr.lowest_dry_z_m = tb.z_floor_m;
                }
            }
        }
        tr.secs = clock.elapsed().as_secs_f64();
        row.tubes = tr;
    }

    /// The tubes the finished realm holds and what its history made of them.
    pub fn tube_report(&self) -> TubeReport {
        let mut k = TubeReport { young_myr: 1.0, ..TubeReport::default() };
        let mut age_sum = 0.0f64;
        for c in 0..self.cols.len() {
            let col = &self.cols[c];
            if col.tubes.is_empty() {
                continue;
            }
            k.cave_cols += 1;
            for tb in &self.cols[c].tubes {
                k.families += 1;
                k.count += tb.count;
                match tb.state {
                    tube::State::Dry => k.dry += tb.count,
                    tube::State::Partly => k.partly += tb.count,
                    tube::State::Flooded => k.flooded += tb.count,
                }
                k.length_km += tb.count * tb.length_m * 1.0e-3;
                k.dry_km += tb.count * tb.dry_m * 1.0e-3;
                k.flooded_km += tb.count * (tb.flooded_m + tb.wt_m) * 1.0e-3;
                k.void_m3 += tb.void_m3();
                if tb.walkable(&self.set.tubes) {
                    k.walkable += tb.count;
                    k.walkable_km += tb.count * tb.length_m * 1.0e-3;
                }
                k.longest_km = k.longest_km.max(tb.length_m * 1.0e-3);
                // the age: the history's end less the end of the epoch it was made in, plus how far back in that epoch its oldest tube was made
                let span = col.tube_span_yr.get(&tb.born).copied().unwrap_or(self.set.epoch_years);
                let old_yr = (self.rows.len().saturating_sub(tb.born + 1)) as f64 * self.set.epoch_years + span;
                k.age_oldest_myr = k.age_oldest_myr.max(old_yr * 1.0e-6);
                age_sum += tb.count * (old_yr - 0.5 * span) * 1.0e-6;
                if old_yr * 1.0e-6 <= k.young_myr {
                    k.young += tb.count;
                    if tb.state == tube::State::Dry {
                        k.young_dry += tb.count;
                    }
                }
            }
        }
        k.age_mean_myr = if k.count > 0.0 { age_sum / k.count } else { 0.0 };
        for r in &self.rows {
            let x = &r.tubes;
            k.lava_col_epochs += x.lava_cols;
            k.aa_cols += x.aa_cols;
            k.flat_cols += x.flat_cols;
            k.no_lava_cols += x.no_lava_cols;
            k.short_cols += x.short_cols;
            k.tube_col_epochs += x.tube_cols;
            k.pahoehoe_cols += x.pahoehoe_cols;
            k.host_gone += x.host_gone;
            k.lava_m_mean += x.lava_m_mean * f64::from(x.lava_cols);
            k.e_m_myr_mean += x.e_m_myr_mean * f64::from(x.lava_cols);
            for i in 0..3 {
                k.by_setting[i] += x.by_setting[i];
                k.tube_by_setting[i] += x.tube_by_setting[i];
            }
            k.made += x.made;
            k.filled += x.filled;
            k.unroofed += x.unroofed;
        }
        if k.lava_col_epochs > 0 {
            k.lava_m_mean /= f64::from(k.lava_col_epochs);
            k.e_m_myr_mean /= f64::from(k.lava_col_epochs);
        }
        k
    }

    /// The caves the finished realm holds, and where its limestone stands against base level (works with the caves off: the
    /// limestone counts are the stack's and the ground's).
    pub fn karst_report(&self) -> KarstReport {
        let mut k = KarstReport::default();
        let n_epochs = self.rows.len();
        if n_epochs == 0 || self.elev.len() <= n_epochs {
            return k;
        }
        let end = n_epochs;
        let end_yr = n_epochs as f64 * self.set.epoch_years;
        k.young_myr = 1.0;
        k.youngest_dry_myr = f64::NAN;
        k.youngest_myr = f64::NAN;
        for c in 0..self.cols.len() {
            let s1 = self.elev[end][c];
            let col = &self.cols[c];
            if s1 > 0.0 {
                k.land_cols += 1;
                let b1 = self.karst_base_m(&self.height[end], col.cell);
                let hosts = self.karst_beds(c, s1);
                if hosts.iter().any(|&(_, _, z_bot, th)| z_bot + th > b1) {
                    k.limestone_cols += 1;
                    if hosts.iter().any(|&(_, _, z_bot, th)| z_bot + th > b1 && th >= self.set.karst.host_min_m) {
                        k.thick_cols += 1;
                    }
                    for &(bi, _, z_bot, th) in &hosts {
                        if z_bot + th > b1 {
                            k.thickest_m = k.thickest_m.max(th);
                            k.exposed_mol += i128::from(col.beds[bi].layer.mol_of(Phase::Calcite) + col.beds[bi].layer.mol_of(Phase::Aragonite));
                        }
                    }
                    if hosts.iter().any(|&(bi, _, z_bot, th)| z_bot + th > b1 && col.beds[bi].meta.is_some()) {
                        k.marble_cols += 1;
                    }
                }
            }
            if col.caves.is_empty() {
                continue;
            }
            k.cave_cols += 1;
            for l in &col.caves {
                k.levels += 1;
                k.speleothem_mol += l.deposited_mol;
                k.dissolved_mol += l.dissolved_mol;
                let age_myr = (end_yr - l.born_yr) * 1.0e-6;
                if !(age_myr >= k.youngest_myr) {
                    k.youngest_myr = age_myr;
                }
                if age_myr <= k.young_myr {
                    k.young += 1;
                    k.young_dry += u32::from(l.state == karst::Hydro::Dry);
                }
                if l.state == karst::Hydro::Dry {
                    if let Some(y) = l.dry_since_yr {
                        let d = (end_yr - y) * 1.0e-6;
                        if !(d >= k.youngest_dry_myr) {
                            k.youngest_dry_myr = d;
                        }
                    }
                }
                match l.state {
                    karst::Hydro::Flooded => k.flooded += 1,
                    karst::Hydro::WaterTable => k.water_table += 1,
                    karst::Hydro::Dry => {
                        k.dry += 1;
                        k.deepest_dry_m = k.deepest_dry_m.max(s1 - l.z_floor_m);
                        if !(l.z_floor_m >= k.lowest_dry_z_m) {
                            k.lowest_dry_z_m = l.z_floor_m;
                        }
                    }
                }
                if let Some(y) = l.first_dry_yr {
                    k.oldest_dry_myr = k.oldest_dry_myr.max((self.set.epoch_years * EPOCHS as f64 - y) * 1.0e-6);
                }
            }
        }
        k.speleothem_kg = k.speleothem_mol as f64 * super::phase::molar_mass(Phase::Calcite) * 1.0e-3;
        let mut dissolved = 0i128;
        for r in &self.rows {
            k.limestone_col_epochs += r.karst.limestone_cols;
            k.new_levels += r.karst.new_levels;
            k.failed_stands += r.karst.failed_stands;
            k.destroyed += r.karst.destroyed;
            dissolved += r.karst.dissolved_mol;
        }
        // (the passages' own counters leave with an unroofed passage; the epochs' rows keep what was moved)
        k.dissolved_mol = dissolved;
        if k.limestone_col_epochs > 0 {
            k.denudation_m_myr = dissolved as f64 * karst::V_CALCITE * 1.0e-6 / self.area_m2() / (f64::from(k.limestone_col_epochs) * self.set.epoch_years * 1.0e-6);
        }
        k.lowest_dry_z_m = if k.dry > 0 { k.lowest_dry_z_m } else { f64::NAN };
        k
    }

    /// The caves of epoch `t`, after the epoch's ground and its piles are known (module `caves`): for every column with a
    /// karstifiable bed, the water table's straight path from its start to its end in each bed's own frame, the passages
    /// that stand, the calcite they dissolve and lay, and the row's counts.
    fn karst_epoch(&mut self, t: usize, snap: &[Vec<(usize, u8, f64, f64)>], t_k0: f64, p0_bar: f64, row: &mut EpochRow) -> R<()> {
        let clock = std::time::Instant::now();
        let set = self.set.karst.clone();
        let t_e = self.set.epoch_years;
        let area = self.area_m2();
        let flow_m = set.flow_m;
        let annual_k = self.land_zone.map_or(t_k0, |c| c.annual_k);
        let p_air = p0_bar / 1.01325;
        let p_soil = p_air + self.set.soil_excess_atm;
        let runoff = self.runoff_of(0, t);
        let mut cl: Option<caves::Climate> = None;
        self.karst_cin.iter_mut().for_each(|x| *x = f64::NAN);
        let built0 = self.karst_cache.built;
        // THE PRESENT'S CLOCK: the last epoch's water table in two pieces, the second the present window (`clock.rs`)
        let t_win = if self.set.clock.active(t, EPOCHS) { self.set.clock.table_years(t_e) } else { 0.0 };
        let f_cut = if t_win > 0.0 && t_win < t_e { 1.0 - t_win / t_e } else { 1.0 };
        let pieces: Vec<(f64, f64)> = if f_cut < 1.0 { vec![(0.0, f_cut), (f_cut, 1.0)] } else { vec![(0.0, 1.0)] };
        let (mut limestone_cols, mut hosts_n, mut trace_cols, mut host_m) = (0u32, 0u32, 0u32, 0.0f64);
        let (mut diss_tot, mut dep_tot) = (0i128, 0i128);
        let (mut new_levels, mut failed, mut destroyed) = (0u32, 0u32, 0u32);
        let (mut drain_cols, mut drain_years) = (0u32, 0.0f64);
        let mut den_sum = 0.0f64;
        let mut den_drain = 0.0f64;
        // the limestone that stood above base level when the epoch began (beds of `Set::host_min_m` and over), and how much of it
        // the epoch's denudation and the passages' dissolution had taken by its end
        let (mut start_cols, mut start_m, mut lost_m) = (0u32, 0.0f64, 0.0f64);
        for c in 0..self.cols.len() {
            let s0 = self.elev[t][c];
            if snap[c].is_empty() || s0 <= 0.0 {
                continue;
            }
            let b0 = self.karst_base_m(&self.height[t], self.cols[c].cell);
            let end = self.karst_beds(c, self.elev[t + 1][c]);
            let mut any = false;
            for &(born, k, z_bot, th) in &snap[c] {
                if z_bot + th > b0 && th >= set.host_min_m {
                    any = true;
                    start_m += th;
                    lost_m += th - end.iter().find(|e| e.1 == (born, k)).map_or(0.0, |e| e.3.min(th));
                }
            }
            start_cols += u32::from(any);
        }
        for c in 0..self.cols.len() {
            let (s0, s1) = (self.elev[t][c], self.elev[t + 1][c]);
            let has_levels = !self.cols[c].caves.is_empty();
            if s0.max(s1) <= 0.0 && !has_levels {
                continue;
            }
            let ends = self.karst_beds(c, s1);
            if ends.is_empty() && !has_levels {
                continue;
            }
            let cell = self.cols[c].cell;
            let (b0, b1) = (self.karst_base_m(&self.height[t], cell), self.karst_base_m(&self.height[t + 1], cell));
            let (r0, r1) = ((s0 - b0).max(0.0), (s1 - b1).max(0.0));
            // the water table stands `table_m` over the base level, and no higher than half the relief (judgment)
            let wt0 = b0 + set.table_m.min(0.5 * r0);
            let wt1 = b1 + set.table_m.min(0.5 * r1);
            // THE GROUND WATER: the heads of the epoch's two grounds in place of the constant offset (the start's is the epoch before's end; epoch 0's
            // start keeps the old rule); the conduit is driven by the table's height over the base level
            let (real0, real1) = (if t > 0 { self.table_m(t - 1, c) } else { None }, self.table_m(t, c));
            let (wt0, wt1) = (real0.unwrap_or(wt0), real1.unwrap_or(wt1));
            let real = real0.is_some() && real1.is_some();
            let recharge = if real1.is_some() { self.water_of(t, c).map(|w| w.recharge_m_yr) } else { None };
            // each carbonate bed that stands at the end and stood at the start: where its bottom and its thickness were (the lines between them
            // are the beds' path through the epoch: the realm has the two grounds only)
            let mut geo: Vec<(usize, (usize, u8), f64, f64, f64, f64)> = Vec::new();
            // CAVES v4: a bed laid within the epoch (not in the start's `snap`) karstifies for the part of the epoch it exists, from `born_f`
            // (the share of the epoch gone when it came to be) to the end. It rides with the column's ground from its birth: its bottom's
            // line is the end's bottom moved by the ground's own change, so its path is the same straight line as the old beds' (and at
            // `born_f` it is where it was laid). When it came to be: a column that rises out of the sea within the epoch had its marine beds
            // laid before it rose, and they can take the land's water only from the moment the ground crosses the sea's level on the
            // grounds' line; else the realm does not keep the moment a bed was laid within the epoch (judgment: the epoch's middle, the mean
            // of a laying time spread evenly over it).
            let mut born_f: Vec<f64> = Vec::new();
            let mut exposed = false;
            for &(bi, id, z_bot1, th1) in &ends {
                let (z_bot0, th0, f0) = match snap[c].iter().find(|x| (x.0, x.1) == id) {
                    Some(&(_, _, z_bot0, th0)) => (z_bot0, th0, 0.0),
                    None => {
                        let f0 = if s0 <= 0.0 && s1 > 0.0 { (-s0 / (s1 - s0)).clamp(0.0, 1.0) } else { 0.5 };
                        (z_bot1 - (s1 - s0), th1, f0)
                    }
                };
                if f0 >= 1.0 {
                    continue;
                }
                if z_bot1 + th1 > b1 && s1 > 0.0 {
                    exposed = true;
                }
                geo.push((bi, id, z_bot0, th0, z_bot1, th1));
                born_f.push(f0);
            }
            // the epoch's pieces for this column: the clock's, cut again where a bed laid within the epoch comes to be (a column whose beds all
            // stood at the start keeps the clock's pieces exactly)
            let col_pieces: Vec<(f64, f64)> = if born_f.iter().all(|&f| f <= 0.0) {
                pieces.clone()
            } else {
                let mut cuts: Vec<f64> = pieces.iter().map(|p| p.0).chain(born_f.iter().copied().filter(|&f| f > 0.0 && f < 1.0)).collect();
                cuts.sort_by(f64::total_cmp);
                cuts.dedup();
                cuts.iter().enumerate().map(|(i, &a)| (a, cuts.get(i + 1).copied().unwrap_or(1.0))).collect()
            };
            let has_new = born_f.iter().any(|&f| f > 0.0);
            if exposed {
                let thick: Vec<f64> = geo.iter().map(|g| g.5).filter(|&th| th >= set.host_min_m).collect();
                if thick.is_empty() {
                    trace_cols += 1;
                } else {
                    limestone_cols += 1;
                    hosts_n += thick.len() as u32;
                    host_m += thick.iter().sum::<f64>();
                }
            }
            if geo.is_empty() && !has_levels {
                continue;
            }
            let cl_ref = *cl.get_or_insert_with(|| caves::Climate::new(&set, annual_k, p_soil, p_air, runoff));
            // the head is the relief over base level (the epoch's mean of its two ends); the Ca the soil water carries in is what the
            // soil took of the rock per water through it, at most 95 % of saturation (judgment: the key's last bin)
            let (ca, wat) = self.karst_soil[c];
            let c_in = if wat > 0.0 { ca / (wat * 18.015) } else { 0.0 };
            let c_in_frac = if cl_ref.ceq > 0.0 { (c_in / cl_ref.ceq).clamp(0.0, 0.95) } else { 0.0 };
            self.karst_cin[c] = if cl_ref.ceq > 0.0 { c_in / cl_ref.ceq } else { f64::NAN };
            let closed = self.routes[t][c].fate == Fate::Closed;
            let mut col_diss = 0i128;
            let mut col_drain = 0.0f64;
            // THE PRESENT'S CLOCK: the epoch's water table is run in one piece, or, in the present window, in two: the straight path cut where the
            // window starts (`clock.rs`), each piece with the beds and the table as the lines have them there
            for (pi, &(fa, fb)) in col_pieces.iter().enumerate() {
                let host_eps: Vec<(caves::HostEp, usize)> = geo
                    .iter()
                    .zip(&born_f)
                    .filter(|&(_, &f0)| f0 <= fa)
                    .map(|(&(bi, id, z_bot0, th0, z_bot1, th1), _)| {
                        let b = &self.cols[c].beds[bi];
                        let marble = b.meta.is_some();
                        let (zb_a, zb_b) = (clock::lerp(z_bot0, z_bot1, fa), clock::lerp(z_bot0, z_bot1, fb));
                        (
                            caves::HostEp {
                                id,
                                z_bot1_m: zb_b,
                                surf1_m: clock::lerp(s0, s1, fb),
                                y0_m: clock::lerp(wt0, wt1, fa) - zb_a,
                                y1_m: clock::lerp(wt0, wt1, fb) - zb_b,
                                th1_m: clock::lerp(th0, th1, fb),
                                flow_m: if marble { flow_m.min(set.marble_flow_m) } else { flow_m },
                                depth_cap_m: if marble { Some(set.marble_depth_m) } else { None },
                                avail_mol: b.layer.mol_of(Phase::Calcite) + b.layer.mol_of(Phase::Aragonite),
                            },
                            bi,
                        )
                    })
                    .collect();
                if (pi > 0 || has_new) && host_eps.is_empty() && self.cols[c].caves.is_empty() {
                    continue;
                }
                let (r_a, r_b) = ((clock::lerp(s0, s1, fa) - clock::lerp(b0, b1, fa)).max(0.0), (clock::lerp(s0, s1, fb) - clock::lerp(b0, b1, fb)).max(0.0));
                let (r_a, r_b) = if real {
                    ((clock::lerp(wt0, wt1, fa) - clock::lerp(b0, b1, fa)).max(0.0), (clock::lerp(wt0, wt1, fb) - clock::lerp(b0, b1, fb)).max(0.0))
                } else {
                    (r_a, r_b)
                };
                let site = caves::Site { head_m: 0.5 * (r_a + r_b), area_m2: area, c_in_frac, recharge_m_yr: recharge };
                let ep = caves::Epoch { years: t_e * (fb - fa), t0_yr: t as f64 * t_e + t_e * fa, index: t };
                let hosts: Vec<caves::HostEp> = host_eps.iter().map(|h| h.0).collect();
                let mut levels = std::mem::take(&mut self.cols[c].caves);
                let out = caves::advance(&set, &mut self.karst_cache, &cl_ref, &site, &hosts, &mut levels, &ep);
                self.cols[c].caves = levels;
                new_levels += out.new_levels;
                failed += out.failed_stands;
                destroyed += out.destroyed;
                col_drain += out.drain_years;
                for (k, (h, bi)) in host_eps.iter().enumerate() {
                    let (d, p) = (out.dissolved[k], out.deposited[k]);
                    // a bed that holds a passage turns its aragonite to calcite in the meteoric water (judgment, as `island` does: the
                    // moles are the same, the molar volume 8 % bigger). The beds with no passage are left as the realm's own weathering
                    // has them: the inversion of every exposed bed would change the soils' limestone (aragonite and calcite weather at
                    // their own rates), which is not the caves' to do.
                    if self.cols[c].caves.iter().any(|l| l.host == h.id) {
                        let l = &mut self.cols[c].beds[*bi].layer;
                        let n = l.mol_of(Phase::Aragonite);
                        if n > 0 {
                            l.take(Phase::Aragonite, n).map_err(err("invert aragonite"))?;
                            l.add(Phase::Calcite, n).map_err(err("invert aragonite"))?;
                        }
                    }
                    if d != 0 || p != 0 {
                        // (in a closed basin the caves' load goes to the column's lake, `pan`: it is load the basin kept, and the row says
                        // so, as it does of the rivers' solutes the basin keeps)
                        let before: i128 = if closed { self.cols[c].pan.iter().sum() } else { 0 };
                        self.karst_move(c, *bi, d, p, closed)?;
                        if closed {
                            row.closed_solute_mol += self.cols[c].pan.iter().sum::<i128>() - before;
                        }
                    }
                    col_diss += i128::from(d);
                    diss_tot += i128::from(d);
                    dep_tot += i128::from(p);
                }
            }
            if col_drain > 0.0 {
                drain_cols += 1;
                drain_years += col_drain;
            }
            let m_myr = col_diss as f64 * karst::V_CALCITE * 1.0e-6 / area / (t_e * 1.0e-6);
            if exposed {
                den_sum += m_myr;
            }
            if col_drain > 0.0 {
                den_drain += m_myr;
            }
        }
        // the epoch's counts of every passage the columns hold
        let k = &mut row.karst;
        k.limestone_cols = limestone_cols;
        k.hosts = hosts_n;
        k.trace_cols = trace_cols;
        k.host_m = host_m;
        k.start_cols = start_cols;
        k.start_m = start_m;
        k.lost_m = lost_m;
        k.new_levels = new_levels;
        k.failed_stands = failed;
        k.destroyed = destroyed;
        k.drain_cols = drain_cols;
        k.drain_years_mean = if drain_cols > 0 { drain_years / f64::from(drain_cols) } else { 0.0 };
        k.dissolved_mol = diss_tot;
        k.deposited_mol = dep_tot;
        k.denudation_m_myr = if limestone_cols > 0 { den_sum / f64::from(limestone_cols) } else { 0.0 };
        k.denudation_drain_m_myr = if drain_cols > 0 { den_drain / f64::from(drain_cols) } else { 0.0 };
        k.lowest_dry_z_m = f64::NAN;
        for c in 0..self.cols.len() {
            let col = &self.cols[c];
            if col.caves.is_empty() {
                continue;
            }
            k.cave_cols += 1;
            for l in &col.caves {
                k.levels += 1;
                k.speleothem_mol += l.deposited_mol;
                match l.state {
                    karst::Hydro::Flooded => k.flooded += 1,
                    karst::Hydro::WaterTable => k.water_table += 1,
                    karst::Hydro::Dry => {
                        k.dry += 1;
                        k.deepest_dry_m = k.deepest_dry_m.max(self.elev[t + 1][c] - l.z_floor_m);
                        if !(l.z_floor_m >= k.lowest_dry_z_m) {
                            k.lowest_dry_z_m = l.z_floor_m;
                        }
                    }
                }
            }
        }
        k.templates = (self.karst_cache.built - built0) as u32;
        let b = self.book()?;
        k.book_ok = b.same(&self.book0).is_ok();
        k.secs = clock.elapsed().as_secs_f64();
        if !k.book_ok {
            let d = b.same(&self.book0).err().unwrap_or([0; N_EL]);
            return Err(format!("the book broke in the caves of epoch {t}: {d:?}"));
        }
        Ok(())
    }
}

/// Log one oceanic column whose old pile has left (THE FLOOR): its beds, thickness, moles of every
/// element, of carbon and of water (H / 2), and the area of the map it stands for.
fn tally_left(fr: &mut FloorRow, c: usize, fl: &Floor, beds: u32, tot: &[i128; N_EL], th_m: f64, area_km2: f64) {
    let sub = fl.lot == Lot::Subducts;
    let (all, carbon, water) = (tot.iter().sum::<i128>(), tot[el(El::C)], tot[el(El::H)] / 2);
    fr.cols += 1;
    fr.ridge_cols += u32::from(fl.ridge);
    fr.drawn_cols += u32::from(fl.drawn);
    fr.area_km2 += area_km2;
    fr.beds_left += beds;
    for k in 0..N_EL {
        if sub {
            fr.subducted_el[k] += tot[k];
        } else {
            fr.offmap_el[k] += tot[k];
        }
    }
    if sub {
        fr.subducted_cols += 1;
        fr.subducted_area_km2 += area_km2;
        fr.subducted_m += th_m;
        fr.subducted_mol += all;
        fr.subducted_c_mol += carbon;
        fr.subducted_h2o_mol += water;
    } else {
        fr.offmap_cols += 1;
        fr.offmap_area_km2 += area_km2;
        fr.offmap_m += th_m;
        fr.offmap_mol += all;
        fr.offmap_c_mol += carbon;
        fr.offmap_h2o_mol += water;
    }
    fr.left.push((c, sub));
}

/// The parts of an epoch the planet is played in (the realm's outgassing
/// is handed over part by part).
const PLANET_SPLIT: usize = 20;

/// Move `d` whole moles from `from` to `to` (a negative `d` moves them back),
/// as far as the stock it comes from holds.
fn shift(from: &mut i128, to: &mut i128, d: i128) {
    if d >= 0 {
        let m = d.min((*from).max(0));
        *from -= m;
        *to += m;
    } else {
        let m = (-d).min((*to).max(0));
        *to -= m;
        *from += m;
    }
}

/// The fraction of a template (`REF_G` of mantle) that makes `thick_m` of
/// rock over `area_m2` at `rho` kg/m3.
fn crust_f(tpl: &Template, thick_m: f64, area_m2: f64, rho: f64) -> f64 {
    let crust_g = thick_m * area_m2 * rho * 1000.0;
    crust_g / tpl.crust_per_src / REF_G
}

#[derive(Clone, Copy, Debug)]
enum Tpl {
    Ridge,
    Arc,
    Plume,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum EvKind {
    Ridge,
    Arc,
    Plume,
    Basement,
}

#[derive(Clone, Copy, Debug)]
struct Event {
    tpl: Tpl,
    f: f64,
    kind: EvKind,
    /// Crust the history starts with (a plate's basement, sea floor from
    /// before the history) or rises from below (the uplift): it carries no
    /// CO2 to the air.
    pre: bool,
    /// The column keeps it (beds); else it is the crust that passed through
    /// and its moles go to the planet's store.
    keep: bool,
    /// It goes under the pile, not on it.
    bottom: bool,
    /// CO2 the planet's slab gives up with it, mol.
    slab_mol: i64,
    /// The depth of the water it was made under, m: the crust of an oceanic column is made at a ridge
    /// (THE FLOOR) at the depth of the sea floor of its age, not at the geology's height of the cell.
    axis_m: Option<f64>,
}

/// THE DEEP CRUST: the thinnest crust whose deep part is tested for melting, km (a Moho of 40 km is 11 kbar), and the density its slab's mass is
/// counted at, kg/m3 (Christensen & Mooney's 2830 and Korenaga's 2880: `crust::CM_DENSITY`'s neighbourhood; the lower crust's).
const DEEP_CRUST_MIN_KM: f64 = 40.0;
const DEEP_CRUST_RHO: f64 = 2900.0;
/// The surface temperature of a continental geotherm, K (`flex::T_SURFACE_C` is Celsius).
const T_SURFACE_C_K: f64 = 288.15;
/// The least SiO2, wt% of the whole rock, of a rock the anatexis melts (the TAS basalt field's floor, 45).
const ANATEXIS_SIO2_MIN_WT: f64 = 45.0;

/// How many beds down a pile a bed laid this epoch looks for one of its own epoch to pour into (`Realm::push_bed`).
const SAME_EPOCH_SCAN: usize = 64;

/// The deepest a bed's anatexis is tested at, kbar: the G25 melt is valid wet to 2.0 GPa (`crust.rs`). H18's own words (p. 891): the
/// uncertainty in dealing with the solubility of silicate in aqueous fluid "limits use of the models to less than 20 kbar, with caution
/// extendable to 30 kbar". THE 30 KBAR WAS BENCHMARKED (11-26, `the_melt_model_at_two_to_two_point_eight_gigapascals_against_sisson_and_kelemen_and_winther_and_newton`)
/// against Sisson & Kelemen 2018's Table 2 (MORB + 4 wt% H2O, 2.0-2.8 GPa, 800 and 900 C) by a rule fixed beforehand (the model's melt fraction at T +/- 50 C
/// must bracket each run's, and the assemblage match) and it FAILED: the assemblage (garnet, clinopyroxene, rutile, no amphibole or plagioclase) matches at
/// all eight runs, the melt fraction is bracketed at six, and misses at 900 C (27.4 and 26.4 wt% against 22.3 and 21.2: the model is about 55 C too
/// fertile), is 2-3 times too small at 800 C and 2.6-2.8 GPa (6-8.5 against 14-19), and the melt's SiO2 is 3-13 wt% under theirs (and 9 under Winther &
/// Newton's glasses at 18-30 kbar). So the cut stays at 20 kbar.
const ANATEXIS_P_MAX_KBAR: f64 = 20.0;

/// A crustal bed whose burial passes the solidus (`Realm::bury_col`), or the deep crust of a thick column (`Realm::deep_hots`): its column,
/// bed, pressure (kbar) and temperature (C), and the bed of its column a granite from it is emplaced above.
#[derive(Clone, Copy, Debug)]
struct Hot {
    c: usize,
    bi: usize,
    p_kbar: f64,
    t_c: f64,
    into: usize,
    /// `Some(thickness m)`: the DEEP crust of a thick column below the stack (`Realm::deep_hots`), a slab of that thickness at this pressure
    /// and temperature, whose moles are the crust beds' composition scaled to its mass, not a bed of the column (`bi` is not used).
    deep_m: Option<f64>,
}

/// What a melt event made, in whole moles.
struct Parts {
    cum: Glass,
    inn: Glass,
    ex: Glass,
    submarine: bool,
    depth: f64,
    #[allow(dead_code)]
    crust_m: f64,
}

/// One land column's epoch of denudation: the stack that is left when the
/// epoch's windows have cut their slabs off it (the top last), the slabs of
/// each window (top first), the climate, the relief at the epoch's start and
/// its path through the epoch, the moles of glass silicon the stack started
/// with, and what `denude` made of the slabs.
///
/// The stack is cut first (a dry `denude_at_rate`: no water, so nothing is
/// weathered, only stripped, the moles kept) and every slab is weathered on
/// its own, which is what `denude` does with a slab (one soil of the slab's
/// own rock for its residence, `denude`'s module doc): the same soils and the
/// same moles, but the slabs of every column of the epoch are one pool of work
/// for the threads, so a column with three beds is not three times as slow as
/// its slowest.
struct LandJob {
    c: usize,
    layers: Vec<Layer>,
    /// THE PRESENT'S CLOCK: how many layers the stack had when the column's held beds were laid on it (`land_job`), if any were.
    late_at: Option<usize>,
    windows: Vec<Vec<Layer>>,
    /// The most whole-mole cutting of the windows' strips can have left of the epoch's strip, m (`Denuded::cut_slack_m`, summed over the windows).
    cut_slack_m: f64,
    climate: Climate,
    relief: f64,
    path: IsoPath,
    glass_si0: i128,
    out: Option<Result<Denuded, DenudeError>>,
}

/// What one epoch's debris is routed by: the sea columns that can take it,
/// the thickness of every column's pile (the sea columns' room), the river of
/// every column, the order of sea columns of each mouth's sea cell, the sink of
/// each closed basin, and the loads of closed basins to lay when every land
/// column has been finished (a land column's stack is cut back to what the
/// denudation left of it when it is finished, so nothing is laid on one before).
struct Landing {
    sea_cols: Vec<usize>,
    pile: Vec<f64>,
    /// THE GROUND: how far each sea column's top has left to rise before it reaches the sea, m: the water over it at
    /// the epoch's start less what the epoch's debris has raised it. A bed of thickness h and density rho raises a
    /// column by `h (1 - w rho / rho_m) / (1 - w rho_w / rho_m)` where `w` is the share of the load's weight the plate
    /// bears under the column (`Realm::self_w`: 1 for a column that floats alone, Airy, T&S 2.2: `d (rho_m - rho_w) /
    /// (rho_m - rho)` of debris fill a depth d; a few tenths for a narrow block on a stiff plate, which stands
    /// nearly its own thickness above the floor). Debris cannot be piled above the sea: what no column has room for
    /// goes on, as at the pile's cap.
    rise_left: Vec<f64>,
    routes: Vec<Route>,
    orders: BTreeMap<u32, Vec<usize>>,
    /// Each closed basin (by its sink cell): the columns that drain to it and
    /// the one nearest its lowest cell, where its lake's solutes are held.
    basins: BTreeMap<u32, (Vec<usize>, usize)>,
    pending: Vec<(usize, Bed)>,
    pans: Vec<(usize, [i64; N_EL])>,
    /// RAIN SALT: the distance of every cell of the map from the sea (km) and the moles of each
    /// element that comes with a mole of the rain's chloride (the sea store's own proportions,
    /// carbonate alkalinity included, so a parcel of rain salt is as neutral as the sea is).
    /// None: no rain salt.
    rain: Option<(Vec<f32>, [f64; N_EL])>,
}

/// Distance in km from every cell to the nearest sea cell (`above <= 0`), the map's cells being
/// 1 km: a two-pass chamfer (1 for a side, sqrt 2 for a diagonal). A map with no sea has none.
fn sea_distance_km(above: &[i16]) -> Vec<f32> {
    let (w, h) = (W as usize, H as usize);
    let big = f32::MAX / 4.0;
    let mut d: Vec<f32> = above.iter().map(|&a| if a <= 0 { 0.0 } else { big }).collect();
    let diag = std::f32::consts::SQRT_2;
    for y in 0..h {
        for x in 0..w {
            let i = y * w + x;
            let mut v = d[i];
            if x > 0 {
                v = v.min(d[i - 1] + 1.0);
            }
            if y > 0 {
                v = v.min(d[i - w] + 1.0);
                if x > 0 {
                    v = v.min(d[i - w - 1] + diag);
                }
                if x + 1 < w {
                    v = v.min(d[i - w + 1] + diag);
                }
            }
            d[i] = v;
        }
    }
    for y in (0..h).rev() {
        for x in (0..w).rev() {
            let i = y * w + x;
            let mut v = d[i];
            if x + 1 < w {
                v = v.min(d[i + 1] + 1.0);
            }
            if y + 1 < h {
                v = v.min(d[i + w] + 1.0);
                if x + 1 < w {
                    v = v.min(d[i + w + 1] + diag);
                }
                if x > 0 {
                    v = v.min(d[i + w - 1] + diag);
                }
            }
            d[i] = v;
        }
    }
    d
}

/// The chloride the rain deposits, kg Cl per hectare per year, at distance `d_km` from the sea
/// (the two-exponential fit of `Settings`).
pub fn rain_cl_kg_ha_yr(set: &Settings, d_km: f64) -> f64 {
    if !d_km.is_finite() || d_km > 1.0e5 {
        return 0.0;
    }
    set.rain_cl_a1_kg_ha_yr * exp(-d_km / set.rain_cl_l1_km) + set.rain_cl_a2_kg_ha_yr * exp(-d_km / set.rain_cl_l2_km)
}

/// One closed basin's pan to evaporate (THE PAN): the columns that hold a pan of it, its
/// columns nearest the lake's lowest cell first, how many of them the beds are laid on, the pan
/// (all elements) and the brine of it, the water, and what the evaporation made.
struct PanJob {
    sink: u32,
    holders: Vec<usize>,
    order: Vec<usize>,
    k: usize,
    lake_cells: u32,
    catch_cells: u32,
    pan: [i128; N_EL],
    brine: [i64; N_EL],
    water: i64,
    inflow: f64,
    capped: bool,
    /// The CO2 pressure the brine is held at (atm), none: closed.
    p_co2: Option<f64>,
    /// The evaporation, the brine and the water it left, and the ionic strength there.
    out: Option<(brine::Evaporation, [i64; N_EL], i64, f64, PanStop)>,
}

/// The largest share of the water one coarse evaporation step may take (`evaporate_pan`).
// judgment: 30 % (a concentration factor of 1.43 a step), where nothing new can saturate.
const PAN_JUMP_MAX: f64 = 0.3;
/// How much a coarse step grows after a step that laid no new salt and no big bite.
const PAN_JUMP_GROWTH: f64 = 1.5;
/// The most a coarse step may lay of a salt, as a share of what the run has laid of it so far.
// judgment: 4 % (v1.3's 2 % made the pans of v1.4's soda brines, where several salts are laid at every step, spend
// thousands of fine steps; the coarse-step test's onsets (1 %) and totals (2 %) of the module's own step hold at 4 %,
// not at 10 %: glauberite, which competes with gypsum, is 3.6 % short).
const PAN_JUMP_LAID: f64 = 0.04;

/// `brine::evaporate_salts` (fractional crystallisation of `salts`, to dryness within the Pitzer data)
/// with a step that grows while nothing new saturates. The module's own step is 0.25 % of the water
/// (`brine::STEP_REL`); a brine of a hundredth of a mole of calcium in an ocean of alkalinity spends
/// thousands of those steps (tens of seconds) laying the last moles of a salt that has been laid for
/// thousands of steps already. Here a trial step (water taken, then `evaporate_salts` at that
/// concentration with nothing more to evaporate: it lays what is supersaturated) is kept if it lays no salt
/// that has not been laid before in the run and no more than `PAN_JUMP_LAID` of any salt's total so far (the
/// brine at a given water is saturated with the salts being laid either way, for the solid is out of
/// reach; where salts compete for an ion, as the calcium sulphates do, the bites stay small); a trial that
/// would lay a new salt or a big bite is thrown away and tried at half the step, down to the module's own,
/// so the onset of every salt is resolved at 0.25 %, as `brine` resolves it. The step never takes the brine
/// past `I_MAX` by more than the module's own step does (a step is at most the share the ionic strength
/// has left, 0.9 of it). The book is exact: what is kept is `evaporate_salts`' own, step by step.
fn evaporate_pan(brine_v: &mut [i64; N_EL], water: &mut i64, frac: f64, salts: &[Salt], p_co2: Option<f64>) -> (brine::Evaporation, PanStop) {
    let mut out = brine::Evaporation::default();
    if !(0.0..1.0).contains(&frac) || *water < 2 {
        return (out, PanStop::Dry);
    }
    let mut held = [0i64; brine::N_SALT];
    let mut take = |out: &mut brine::Evaporation, e: brine::Evaporation, held: &mut [i64; brine::N_SALT]| {
        for &(s, n) in &e.laid {
            held[s as usize] += n;
        }
        out.events.extend(e.events);
        out.co2_in += e.co2_in;
    };
    let first = brine::evaporate_salts_gas(brine_v, water, 0.0, salts, false, p_co2);
    take(&mut out, first, &mut held);
    let total = floor(frac * *water as f64) as i64;
    let mut ionic = brine::speciation(brine_v, *water).ionic;
    let mut stop = if ionic.is_finite() { PanStop::Data } else { PanStop::Unspeciable };
    let mut jump = brine::STEP_REL;
    while ionic.is_finite() && out.water_removed < total && ionic <= brine::I_MAX {
        // the coarsest step the brine's ionic strength allows
        let room = (0.9 * (1.0 - ionic / brine::I_MAX)).max(brine::STEP_REL);
        let share = jump.min(room).max(brine::STEP_REL);
        let dw = ((*water as f64 * share).floor() as i64).max(1).min(total - out.water_removed);
        if *water - dw < 2 {
            stop = PanStop::Dry;
            break;
        }
        let (mut b2, mut w2) = (*brine_v, *water - dw);
        let e2 = brine::evaporate_salts_gas(&mut b2, &mut w2, 0.0, salts, false, p_co2);
        let ionic2 = brine::speciation(&b2, w2).ionic;
        let new_salt = e2.laid.iter().any(|&(s, _)| held[s as usize] == 0);
        let big = e2.laid.iter().any(|&(s, n)| n as f64 > PAN_JUMP_LAID * held[s as usize] as f64);
        // a coarse step may not carry the brine past the data (the ionic strength does not go as the water in a
        // brine whose carbon is mostly CO2(aq)); the module's own step may, by one step, as in `brine`
        let past = !ionic2.is_finite() || ionic2 > brine::I_MAX;
        if (new_salt || big || past) && share > brine::STEP_REL * 1.0001 {
            jump = (share / 2.0).max(brine::STEP_REL);
            continue;
        }
        if !ionic2.is_finite() {
            // the next step of the module's own lands in a brine the Pitzer model cannot speciate: stop before it
            stop = PanStop::Unspeciable;
            break;
        }
        *brine_v = b2;
        *water = w2;
        out.water_removed += dw;
        take(&mut out, e2, &mut held);
        ionic = ionic2;
        jump = if new_salt || big { brine::STEP_REL } else { (share * PAN_JUMP_GROWTH).min(PAN_JUMP_MAX) };
    }
    if out.water_removed >= total && stop == PanStop::Data && ionic <= brine::I_MAX {
        stop = PanStop::Dry;
    }
    for s in Salt::ALL {
        if held[s as usize] != 0 {
            out.laid.push((s, held[s as usize]));
        }
    }
    (out, stop)
}

/// A brine as Hardie & Eugster 1970 (Table 1) give the 63 dilute groundwaters they evaporated: "In mole % of anion sum and cation sum", Ca, Mg and Na (for Na + K)
/// of the cations, CO3 (for HCO3 + CO3), SO4 and Cl of the anions, in the order Ca, Mg, Na + K, HCO3 + CO3, SO4, Cl. (The carbonate is the speciated brine's, free ions
/// at its own pH; the rest are the elements the pan holds.)
fn inflow_mole_pct(brine_v: &[i64; N_EL], water: i64) -> [f64; 6] {
    let n = |e: El| brine_v[el(e)] as f64;
    let sp = brine::speciation(brine_v, water);
    let kg = water as f64 / brine::MOL_PER_KG;
    let carb = (sp.m[brine::Sp::HCO3 as usize] + sp.m[brine::Sp::CO3 as usize]) * kg;
    let (cat, an) = (n(El::Ca) + n(El::Mg) + n(El::Na) + n(El::K), carb + n(El::S) + n(El::Cl));
    if !(cat > 0.0 && an > 0.0) {
        return [0.0; 6];
    }
    [100.0 * n(El::Ca) / cat, 100.0 * n(El::Mg) / cat, 100.0 * (n(El::Na) + n(El::K)) / cat, 100.0 * carb / an, 100.0 * n(El::S) / an, 100.0 * n(El::Cl) / an]
}

fn run_pan(j: &mut PanJob, frac: f64) {
    let (mut b, mut w) = (j.brine, j.water);
    let any = [El::Na, El::K, El::Mg, El::Ca, El::Cl, El::S, El::C, El::Si].iter().any(|&e| b[el(e)] > 0);
    if !any {
        j.out = Some((brine::Evaporation::default(), b, w, 0.0, PanStop::Dry));
        return;
    }
    let (ev, stop) = evaporate_pan(&mut b, &mut w, frac, &brine::LAKE_SALTS, j.p_co2);
    let ionic = brine::speciation(&b, w).ionic;
    j.out = Some((ev, b, w, if ionic.is_finite() { ionic } else { 0.0 }, stop));
}

/// Evaporate the pans, over all the machine's threads where there are several (each is independent
/// and the answer is the same for any number of threads).
fn run_pans(jobs: &mut Vec<PanJob>, frac: f64, threads: usize) {
    #[cfg(not(target_arch = "wasm32"))]
    let parallel = {
        let all = std::thread::available_parallelism().map_or(1, |n| n.get());
        let n = if threads == 0 { all } else { threads }.min(jobs.len()).max(1);
        if n > 1 {
            let slots: Vec<Mutex<PanJob>> = jobs.drain(..).map(Mutex::new).collect();
            let next = AtomicUsize::new(0);
            std::thread::scope(|s| {
                for _ in 0..n {
                    s.spawn(|| loop {
                        let k = next.fetch_add(1, Ordering::Relaxed);
                        if k >= slots.len() {
                            break;
                        }
                        let mut j = slots[k].lock().unwrap_or_else(|e| e.into_inner());
                        run_pan(&mut j, frac);
                    });
                }
            });
            jobs.extend(slots.into_iter().map(|m| m.into_inner().unwrap_or_else(|e| e.into_inner())));
            true
        } else {
            false
        }
    };
    #[cfg(target_arch = "wasm32")]
    let parallel = false;
    let _ = threads;
    if !parallel {
        jobs.iter_mut().for_each(|j| run_pan(j, frac));
    }
}

/// The columns of a closed basin (those whose river ends at `sink`) and the one
/// nearest the lowest cell of its lake.
fn closed_basin(cols: &[Column], ld: &mut Landing, sink: u32) -> (Vec<usize>, usize) {
    if let Some(b) = ld.basins.get(&sink) {
        return b.clone();
    }
    let (sx, sy) = ((sink as i32) % W, (sink as i32) / W);
    let members: Vec<usize> = (0..cols.len()).filter(|&k| ld.routes[k].fate == Fate::Closed && ld.routes[k].end == sink).collect();
    let near = members
        .iter()
        .copied()
        .min_by_key(|&k| {
            let (x, y) = cols[k].at;
            ((x - sx).pow(2) + (y - sy).pow(2), k)
        })
        .expect("a closed basin has a column that drains to it");
    ld.basins.insert(sink, (members.clone(), near));
    (members, near)
}

/// A layer that holds nothing.
fn nothing(l: &Layer) -> bool {
    l.phases.is_empty() && l.glass.is_none() && l.pore_water == 0 && l.solutes.iter().all(|&x| x == 0)
}

/// One slab to weather: the E it was stripped at, the years
/// that strip a layer of its thickness at that E, and what came of it.
struct SlabTask {
    slab: Layer,
    e_m_yr: f64,
    years: f64,
    climate: Climate,
    out: Option<Result<Denuded, DenudeError>>,
}

/// The silicon of a layer's glass, mol.
fn glass_si(l: &Layer) -> i128 {
    l.glass.map_or(0, |g| g.el[el(El::Si)] as i128)
}

/// What an epoch's windows made, as one: the sums add, the soil and the
/// residence are the last window's (the soil of the end) and the extremes, the
/// eroded slabs follow in the order they were stripped (top first within a
/// window, the earlier window first), and the book closes if each did.
fn merge_denuded(a: &mut Denuded, b: Denuded) {
    a.wanted_m += b.wanted_m;
    a.stripped_m += b.stripped_m;
    a.cut_slack_m += b.cut_slack_m;
    a.soil_end_m = b.soil_end_m;
    a.residence_years = (a.residence_years.0.max(b.residence_years.0), if a.residence_years.1 == 0.0 { b.residence_years.1 } else if b.residence_years.1 == 0.0 { a.residence_years.1 } else { a.residence_years.1.min(b.residence_years.1) });
    for i in 0..N_EL {
        a.solute_moles[i] += b.solute_moles[i];
        a.drawn_moles[i] += b.drawn_moles[i];
        a.residue_moles[i] += b.residue_moles[i];
    }
    a.eroded.extend(b.eroded);
    a.co2_consumed_mol += b.co2_consumed_mol;
    a.hco3_mol += b.hco3_mol;
    a.water_mol += b.water_mol;
    a.solid_mass_before_g += b.solid_mass_before_g;
    a.solid_mass_after_g += b.solid_mass_after_g;
    a.soils += b.soils;
    a.steps += b.steps;
    a.closes = match (a.closes, b.closes) {
        (Ok(()), Ok(())) => Ok(()),
        (Err(x), Ok(())) | (Ok(()), Err(x)) => Err(x),
        (Err(mut x), Err(y)) => {
            for i in 0..N_EL {
                x[i] += y[i];
            }
            Err(x)
        }
    };
}

/// Weather one slab as `denude` does (module doc of `denude`): the slab alone is
/// the stack and the years are those that strip exactly its thickness at E.
fn run_slab(t: &mut SlabTask, area: f64, set: &denude::Settings) {
    let th = island::thickness_m(&t.slab, area);
    if !(th > 0.0 && t.years > 0.0) {
        // a layer of no volume: no soil to weather it in; it goes to the residue as it is
        let mut d = match denude::denude_at_rate(&mut Vec::new(), area, 0.0, &t.climate, 0.0, None, set) {
            Ok(d) => d,
            Err(e) => {
                t.out = Some(Err(e));
                return;
            }
        };
        let mut l = std::mem::replace(&mut t.slab, Layer::new(Origin::Residual, 0));
        l.origin = Origin::Residual;
        match Book::of(std::slice::from_ref(&l)) {
            Ok(b) => d.residue_moles = b.el,
            Err(e) => {
                t.out = Some(Err(e.into()));
                return;
            }
        }
        d.eroded.push(l);
        t.out = Some(Ok(d));
        return;
    }
    let mut stack = vec![t.slab.clone()];
    // (1e-9 over the thickness: the strip takes the whole layer, not a sliver short of it)
    t.out = Some(denude::denude_at_rate(&mut stack, area, t.years * (1.0 + 1.0e-9), &t.climate, t.e_m_yr, None, set));
}

/// Run the slabs of the jobs, over all the machine's threads where there are
/// any, the slowest (the lowest denudation: the longest soils) first: each
/// slab's weathering depends only on its own rock and the climate, so the
/// answer is the same whatever the thread count. Then each job's slabs are
/// merged in the order they were stripped.
fn run_land(jobs: &mut Vec<LandJob>, area: f64, set: &denude::Settings, threads: usize) {
    let mut tasks: Vec<SlabTask> = Vec::new();
    let mut owner: Vec<Vec<usize>> = vec![Vec::new(); jobs.len()];
    for (ji, j) in jobs.iter_mut().enumerate() {
        for (k, slabs) in std::mem::take(&mut j.windows).into_iter().enumerate() {
            let e = j.path.e_win_m_yr[k];
            for slab in slabs {
                let years = if e > 0.0 { island::thickness_m(&slab, area) / e } else { 0.0 };
                owner[ji].push(tasks.len());
                tasks.push(SlabTask { slab, e_m_yr: e, years, climate: j.climate, out: None });
            }
        }
    }
    #[cfg(not(target_arch = "wasm32"))]
    let parallel = {
        let all = std::thread::available_parallelism().map_or(1, |n| n.get());
        let n = if threads == 0 { all } else { threads }.min(tasks.len()).max(1);
        if n > 1 {
            let mut order: Vec<usize> = (0..tasks.len()).collect();
            order.sort_by(|&a, &b| tasks[a].e_m_yr.partial_cmp(&tasks[b].e_m_yr).unwrap_or(std::cmp::Ordering::Equal).then(a.cmp(&b)));
            let slots: Vec<Mutex<SlabTask>> = tasks.drain(..).map(Mutex::new).collect();
            let next = AtomicUsize::new(0);
            std::thread::scope(|s| {
                for _ in 0..n {
                    s.spawn(|| loop {
                        let k = next.fetch_add(1, Ordering::Relaxed);
                        if k >= order.len() {
                            break;
                        }
                        let mut t = slots[order[k]].lock().unwrap_or_else(|e| e.into_inner());
                        run_slab(&mut t, area, set);
                    });
                }
            });
            tasks.extend(slots.into_iter().map(|m| m.into_inner().unwrap_or_else(|e| e.into_inner())));
            true
        } else {
            false
        }
    };
    #[cfg(target_arch = "wasm32")]
    let parallel = false;
    let _ = threads;
    if !parallel {
        tasks.iter_mut().for_each(|t| run_slab(t, area, set));
    }
    let mut outs: Vec<Option<Result<Denuded, DenudeError>>> = tasks.into_iter().map(|t| t.out).collect();
    for (ji, j) in jobs.iter_mut().enumerate() {
        let mut total: Option<Denuded> = None;
        let mut failed: Option<DenudeError> = None;
        for &ti in &owner[ji] {
            match outs[ti].take().expect("the slab was run") {
                Ok(d) => match total.as_mut() {
                    Some(t) => merge_denuded(t, d),
                    None => total = Some(d),
                },
                Err(e) => {
                    failed.get_or_insert(e);
                }
            }
        }
        j.out = Some(match (failed, total) {
            (Some(e), _) => Err(e),
            (None, Some(mut d)) => {
                d.wanted_m = j.path.total_m;
                d.e_m_yr = j.path.total_m / j.path.years.iter().sum::<f64>().max(1.0);
                Ok(d)
            }
            (None, None) => denude::denude_at_rate(&mut Vec::new(), area, 0.0, &j.climate, 0.0, None, set).map(|mut d| {
                d.wanted_m = j.path.total_m;
                d
            }),
        });
    }
}

// ---------------------------------------------------------------------------
// Isostasy: the relief through an epoch
// ---------------------------------------------------------------------------

/// A land column's epoch (module doc, THE RELIEF and EXHUMATION): its relief
/// through the epoch's `steps` equal steps, and the windows the chemistry runs
/// on, each with the depth of rock the column's own stack loses in it.
#[derive(Clone, Debug)]
pub struct IsoPath {
    /// The relief at each step's edge, m (steps + 1 values; the first is the
    /// map's).
    pub relief_m: Vec<f64>,
    /// The denudation at each step's edge, m/yr.
    pub e_m_yr: Vec<f64>,
    /// Years of a step.
    pub step_years: f64,
    /// The windows: the steps they end at (the first starts at 0), the depth
    /// stripped in each (m), their years, and the mean E of each (m/yr).
    pub ends: Vec<usize>,
    pub strip_m: Vec<f64>,
    pub years: Vec<f64>,
    pub e_win_m_yr: Vec<f64>,
    /// The whole epoch's exhumation, m: the integral of E.
    pub total_m: f64,
    /// THE PRESENT'S CLOCK: the window the last part of the epoch starts at, when the path was cut there (`relief_path_with_cut`).
    pub late_from: Option<usize>,
}

impl IsoPath {
    /// The relief `frac` of the way through the epoch (0 to 1), m, linear
    /// between the steps.
    pub fn relief_at(&self, frac: f64) -> f64 {
        let n = self.relief_m.len() - 1;
        let x = frac.clamp(0.0, 1.0) * n as f64;
        let k = (floor(x) as usize).min(n - 1);
        let w = x - k as f64;
        self.relief_m[k] * (1.0 - w) + self.relief_m[k + 1] * w
    }
}

/// The relief of a column through `years`, from `r0` metres at the start: with
/// `rebound` = rho_c / rho_m, erosion at E lowers the surface by (1 - rebound)
/// E, so dR/dt = -(1 - rebound) E(R) (the relief never goes under 0 and E
/// does not stop there: the flat land keeps its background denudation), taken
/// in `steps` fourth-order steps of `e_of` (m of relief -> m/yr); the depth
/// stripped in a step is the same four stages' integral of E, so
/// `total_m x (1 - rebound) = r0 - R(end)` exactly while the relief stays over
/// 0. The windows end at the first step E has fallen to `ratio` times under
/// the E the window started with, except the last window of `max_windows`,
/// which takes the rest.
pub fn relief_path_with(r0: f64, years: f64, rebound: f64, steps: usize, max_windows: usize, ratio: f64, e_of: &dyn Fn(f64) -> f64) -> IsoPath {
    relief_path_with_cut(r0, years, rebound, steps, max_windows, ratio, None, e_of)
}

/// `relief_path_with` with a window's edge forced at step `cut` (THE PRESENT'S CLOCK: the plume lava of the last window is laid there):
/// the relief, E and the depth stripped are the same numbers step for step (the cut only splits a window in two, so the total is the
/// same, and the path is the same as without it where `cut` is `None`); `late_from` is the window that starts at the cut. A cut makes
/// one window more than `max_windows` where the windows were used up before it.
pub fn relief_path_with_cut(r0: f64, years: f64, rebound: f64, steps: usize, max_windows: usize, ratio: f64, cut: Option<usize>, e_of: &dyn Fn(f64) -> f64) -> IsoPath {
    relief_path_steps(r0, years, rebound, steps, max_windows, ratio, cut, &|_, r| e_of(r))
}

/// `relief_path_with_cut` with the law allowed to change from one step to the next: `e_of(k, r)` is the denudation (m/yr) of relief `r` in step `k` (ONE
/// WATER, W5: the present's young lava sheds its own water from the step its window starts at). The last edge takes the last step's law. With a law that
/// does not read `k` it is `relief_path_with_cut`, number for number.
pub fn relief_path_steps(r0: f64, years: f64, rebound: f64, steps: usize, max_windows: usize, ratio: f64, cut: Option<usize>, e_of: &dyn Fn(usize, f64) -> f64) -> IsoPath {
    let n = steps.max(1);
    let h = years / n as f64;
    let lower = 1.0 - rebound;
    let mut relief = Vec::with_capacity(n + 1);
    let mut e_edge = Vec::with_capacity(n + 1);
    let mut dstep = Vec::with_capacity(n);
    let mut r = r0.max(0.0);
    for k in 0..n {
        let e = |r: f64| e_of(k, r.max(0.0));
        relief.push(r);
        e_edge.push(e(r));
        let e1 = e(r);
        let e2 = e(r - 0.5 * h * lower * e1);
        let e3 = e(r - 0.5 * h * lower * e2);
        let e4 = e(r - h * lower * e3);
        let d = h * (e1 + 2.0 * e2 + 2.0 * e3 + e4) / 6.0;
        dstep.push(d);
        r = (r - lower * d).max(0.0);
    }
    relief.push(r);
    e_edge.push(e_of(n - 1, r.max(0.0)));
    let mut ends = Vec::new();
    let (mut strip, mut yrs, mut e_win) = (Vec::new(), Vec::new(), Vec::new());
    let (mut a, mut e_a) = (0usize, e_edge[0]);
    for k in 1..=n {
        let last = k == n;
        if last || cut == Some(k) || (ends.len() + 1 < max_windows.max(1) && e_edge[k] <= e_a / ratio) {
            let d: f64 = dstep[a..k].iter().sum();
            let y = (k - a) as f64 * h;
            ends.push(k);
            strip.push(d);
            yrs.push(y);
            e_win.push(if y > 0.0 { d / y } else { 0.0 });
            a = k;
            e_a = e_edge[k];
        }
    }
    let late_from = cut.and_then(|c| ends.iter().position(|&e| e == c).map(|i| i + 1)).filter(|&i| i < ends.len());
    IsoPath { total_m: strip.iter().sum(), relief_m: relief, e_m_yr: e_edge, step_years: h, ends, strip_m: strip, years: yrs, e_win_m_yr: e_win, late_from }
}

/// `relief_path_with` under the realm's settings: the denudation of the relief
/// law in the climate (`denude::denudation_in_climate_m_yr`: Montgomery &
/// Brandon's relief term scaled by the erodibility's runoff factor, `Settings::
/// denude`'s `runoff_exponent` m = 0.59, Kauai; 0 gives the relief law alone),
/// T&S's rho_c / rho_m.
pub fn relief_path(r0: f64, years: f64, runoff_m_yr: f64, set: &Settings) -> IsoPath {
    relief_path_cut(r0, years, runoff_m_yr, set, None)
}

/// `relief_path` with a window's edge forced at step `cut` (`relief_path_with_cut`).
pub fn relief_path_cut(r0: f64, years: f64, runoff_m_yr: f64, set: &Settings, cut: Option<usize>) -> IsoPath {
    let d = &set.denude;
    relief_path_with_cut(r0, years, set.rho_continent / set.rho_mantle, set.iso_steps, set.iso_max_windows, set.iso_window_ratio, cut, &|r| denude::denudation_in_climate_m_yr(d, r, runoff_m_yr))
}

// ---------------------------------------------------------------------------
// Glass
// ---------------------------------------------------------------------------

/// A layer with no glass: what a glass holds goes to the pore fluid, whole
/// moles, exactly (the water of its H and O to `pore_water`, every other mole
/// to `solutes`; a `Layer`'s element book is the same sum).
fn crystalline(l: &mut Layer) {
    let Some(g) = l.glass.take() else { return };
    let w = (g.el[el(El::H)] / 2).min(g.el[el(El::O)]);
    l.pore_water += w;
    for i in 0..N_EL {
        l.solutes[i] += g.el[i];
    }
    l.solutes[el(El::H)] -= 2 * w;
    l.solutes[el(El::O)] -= w;
}

/// `norm::norm_layer` of a melt with its sulphur held in the layer's pore fluid (`Layer::solutes`), not in pyrite: the sulphur of a
/// magma that froze is, in the model, dissolved in the pore water (as sulphide or sulphate), and the glass it was in keeps it (a quenched
/// pillow's glass is `quench`'s). judgment: the norm would put it in pyrite, which `weather.rs` has no rate row for (no P&K: it does not
/// weather) and which made the soils of the land far dearer to run: the closed-basin stress run, 18 epochs at N = 16, cost 595 CPU-s without
/// sulphur, 3012 with it in pyrite, 650 in the pore fluid (the slabs' phases are the soils' cache key, and pyrite varies from slab to slab).
fn norm_layer_s(g: &Glass, origin: Origin, age_ka: u32, feld: bool) -> Layer {
    let mut h = *g;
    let s = std::mem::take(&mut h.el[el(El::S)]);
    let mut l = norm::norm_layer_with(&h, origin, age_ka, feld);
    l.solutes[el(El::S)] += s;
    l
}

/// THE MIXED BED: a bed that two layers were poured into one is held to the rule of `drop_trace_glass` as it now stands: if its glass is under `share` of
/// the bed's mass it is pore fluid (the glass's water to `pore_water`, every other mole to `solutes`, whole moles: `crystalline`, the same place the rule sends the
/// glass of a slab, so the layer's element book is the sum it was), and the layer is checked again.
fn mixed_bed(l: &mut Layer, share: f64) -> R<()> {
    if drop_trace_glass(l, share) {
        l.check().map_err(err("a mixed bed"))?;
    }
    Ok(())
}

/// A glass that is only the rounding of a norm or a cooking (under `share` of
/// its layer's mass) is pore fluid.
fn drop_trace_glass(l: &mut Layer, share: f64) -> bool {
    let Some(g) = l.glass else { return false };
    if glass_g(&g) < share * l.mass_g() {
        crystalline(l);
        true
    } else {
        false
    }
}

/// `share` of a melt as glass, the rest of it (each part whole moles, one
/// fraction for every element; the ferric iron cut so that both parts are
/// legal glasses): `(glass, the rest)`.
fn split_glass(melt: &Glass, share: f64) -> (Glass, Glass) {
    let num = round(share.clamp(0.0, 1.0) * (1u64 << FIX) as f64) as i128;
    let mut g = Glass::default();
    let mut rest = *melt;
    for k in 0..N_EL {
        g.el[k] = frac_of(melt.el[k], num);
        rest.el[k] = melt.el[k] - g.el[k];
    }
    g.fe3 = frac_of(melt.fe3, num).min(g.el[el(El::Fe)]);
    rest.fe3 = melt.fe3 - g.fe3;
    if rest.fe3 > rest.el[el(El::Fe)] {
        let back = rest.fe3 - rest.el[el(El::Fe)];
        rest.fe3 -= back;
        g.fe3 += back;
    }
    (g, rest)
}

// ---------------------------------------------------------------------------
// Names
// ---------------------------------------------------------------------------

const CLAYS: [Phase; 5] = [Phase::Kaolinite, Phase::Smectite, Phase::Illite, Phase::MontmorCa, Phase::Gibbsite];

/// The plutonic cousin of a volcanic analysis, by TAS's silica breaks
/// (Le Bas et al. 1986: basic to 52, intermediate to 63).
// judgment: the root names only (no QAPF modes yet): gabbro, diorite, granitoid.
fn plutonic_name(ox: &Oxides) -> &'static str {
    let a = ox.anhydrous();
    let si = a.get(Ox::SiO2);
    if si < 45.0 {
        "ultramafic intrusive"
    } else if si < 52.0 {
        "gabbro"
    } else if si < 63.0 {
        "diorite"
    } else {
        "granitoid"
    }
}

/// What a bed is called.
pub fn bed_name(b: &Bed) -> String {
    let l = &b.layer;
    if let Some(m) = &b.meta {
        let (facies, _) = island::facies_of(l, m.p_kbar, m.t_k - 273.15);
        return format!("{facies} (after {})", m.protolith);
    }
    let ox = l.oxides();
    match b.kind {
        Kind::Cumulate => {
            let fo = l.mol_of(Phase::Forsterite) as f64;
            let fa = l.mol_of(Phase::Fayalite) as f64;
            let all: f64 = l.phases.iter().map(|p| p.1 as f64).sum::<f64>().max(1.0);
            if (fo + fa) / all > 0.9 { "dunite".to_string() } else { "olivine cumulate".to_string() }
        }
        Kind::Intrusive => plutonic_name(&ox).to_string(),
        Kind::Basement => format!("{} basement", plutonic_name(&ox)),
        Kind::Flow => format!("{} lava flow", ox_name(&ox)),
        Kind::Pillow => format!("{} pillow lava", ox_name(&ox)),
        Kind::Hyaloclastite => format!("{} hyaloclastite", ox_name(&ox)),
        Kind::Regolith | Kind::Clastic => {
            let total: f64 = l.phases.iter().map(|p| p.1 as f64).sum::<f64>().max(1.0);
            let clay: f64 = CLAYS.iter().map(|&p| l.mol_of(p) as f64).sum();
            // judgment: claystone if half the crystalline moles are clays;
            // else sand (1 mm grains, the lava's) or mud by the Wentworth
            // 62.5 um cut (log2 6).
            let rock = if clay / total >= 0.5 {
                "claystone"
            } else if l.grain_log2_um >= 6 {
                "volcanic sandstone"
            } else {
                "mudstone"
            };
            if b.kind == Kind::Regolith { format!("{rock} (regolith)") } else { rock.to_string() }
        }
        Kind::Carbonate => {
            let c = l.mol_of(Phase::Calcite) + l.mol_of(Phase::Aragonite);
            if l.mol_of(Phase::Dolomite) > c {
                "dolostone".to_string()
            } else if l.origin == Origin::Evaporated {
                "lacustrine limestone".to_string()
            } else {
                "limestone".to_string()
            }
        }
        // the salt the bed holds most of
        Kind::Evaporite => {
            let top = l.phases.iter().max_by_key(|p| p.1).map(|p| p.0);
            match top {
                Some(Phase::Halite) => "rock salt".to_string(),
                Some(Phase::Gypsum) => "gypsum".to_string(),
                Some(Phase::Anhydrite) => "anhydrite".to_string(),
                Some(Phase::Sylvite) => "sylvinite".to_string(),
                Some(Phase::Carnallite) => "carnallitite".to_string(),
                Some(p) => format!("{} evaporite", super::phase::name(p)),
                None => "evaporite".to_string(),
            }
        }
    }
}

/// The colour of a rock name on the map, by what the name says.
pub fn colour_of(name: &str) -> [u8; 3] {
    let has = |s: &str| name.contains(s);
    if has("greenschist") {
        [70, 140, 90]
    } else if has("amphibolite") || has("granulite") || has("eclogite") || has("blueschist") {
        [110, 90, 150]
    } else if has("zeolite") || has("prehnite") {
        [120, 170, 150]
    } else if has("metabasite") {
        [90, 110, 100]
    } else if has("limestone") || has("dolostone") {
        [150, 190, 225]
    } else if has("rock salt") || has("gypsum") || has("anhydrite") || has("sylvinite") || has("carnallitite") || has("evaporite") {
        [232, 222, 226]
    } else if has("claystone") {
        [185, 140, 100]
    } else if has("sandstone") || has("mudstone") {
        [215, 190, 120]
    } else if has("pillow") || has("hyaloclastite") {
        [40, 70, 110]
    } else if has("lava flow") {
        [150, 55, 45]
    } else if has("gabbro") || has("ultramafic") || has("dunite") || has("olivine") {
        [60, 60, 70]
    } else if has("diorite") || has("granitoid") {
        [190, 150, 160]
    } else {
        [128, 128, 128]
    }
}

// ---------------------------------------------------------------------------
// Outputs: JSON and PNG
// ---------------------------------------------------------------------------

fn js(s: &str) -> String {
    let mut o = String::with_capacity(s.len() + 2);
    o.push('"');
    for ch in s.chars() {
        match ch {
            '"' => o.push_str("\\\""),
            '\\' => o.push_str("\\\\"),
            c if (c as u32) < 0x20 => {}
            c => o.push(c),
        }
    }
    o.push('"');
    o
}

fn jn(x: f64) -> String {
    if x.is_finite() { format!("{x:.6e}") } else { "null".to_string() }
}

/// Names of the surface rocks and how many columns have each.
pub fn surface_counts(r: &Realm) -> Vec<(String, u32)> {
    let mut m: Vec<(String, u32)> = Vec::new();
    for c in 0..r.cols.len() {
        let n = r.surface(c).map_or_else(|| "(none)".to_string(), |s| s.1);
        match m.iter_mut().find(|e| e.0 == n) {
            Some(e) => e.1 += 1,
            None => m.push((n, 1)),
        }
    }
    m.sort_by(|a, b| b.1.cmp(&a.1).then(a.0.cmp(&b.0)));
    m
}

pub fn to_json(r: &Realm) -> String {
    let mut s = String::new();
    let w = r.world.as_ref();
    let orogen = r.set.physics() && r.set.orogeny;
    let _ = write!(s, "{{\"seed\":{},\"version\":\"realm {}\",\"topo\":{},\"grid_n\":{},\"columns\":{},\"epochs\":{},", r.seed, if orogen { "v1.7" } else { "v1.6" }, js(&format!("{:?}", r.set.topo)), r.set.grid_n, r.cols.len(), r.rows.len());
    let _ = write!(
        s,
        "\"settings\":{{\"epoch_years\":{},\"column_km2\":{},\"ridge_reach_tiles\":{},\"arc_inner_share\":{},\"plume_reach_ocean\":{},\"plume_reach_land\":{},\"arc_total_m\":{},\"basement_m\":{},\"carbonate_rate_m_myr\":{},\"rho_continent\":{},\"rho_mantle\":{},\"flow_glass_share\":{},\"relief_radius_km\":{},\"sea_pile_max_m\":{},\"bed_max_m\":{},\"runoff_exponent\":{},\"runoff_ref_m_yr\":{},\"lake_evap_m_yr\":{},\"river_km2\":{},\"map_scale\":{},\"realm_share_of_planet\":{},\"planet_area_rel\":{},\"planet_c_src_mol_kg\":{},\"planet_richness\":{},\"t_p_c_first\":{},\"t_p_c_last\":{}}},",
        jn(r.set.epoch_years),
        jn(r.set.column_km2),
        r.set.ridge_reach,
        jn(r.set.arc_inner_share),
        r.set.plume_reach_ocean,
        r.set.plume_reach_land,
        jn(r.set.arc_total_m),
        jn(r.set.basement_m),
        jn(r.set.carbonate_rate_m_myr),
        jn(r.set.rho_continent),
        jn(r.set.rho_mantle),
        jn(r.set.flow_glass_share),
        jn(r.set.relief_radius_km),
        jn(r.set.sea_pile_max_m),
        jn(r.set.bed_max_m),
        jn(r.set.denude.runoff_exponent),
        jn(r.set.denude.runoff_ref_m_yr),
        jn(r.set.lake_evap_m_yr),
        r.set.river_km2,
        jn(r.map_scale),
        jn(r.share),
        jn(r.spec.planet.area),
        jn(r.spec.c_src_mol_kg),
        jn(r.spec.richness),
        jn(r.tects.first().map_or(f64::NAN, |t| t.t_p_c)),
        jn(r.tects.last().map_or(f64::NAN, |t| t.t_p_c))
    );
    let lava = |v: &[Template]| -> String { format!("[{}]", v.iter().map(|t| js(t.lava)).collect::<Vec<_>>().join(",")) };
    let _ = write!(s, "\"lavas\":{{\"ridge\":{},\"arc\":{},\"plume\":{}}},", lava(&r.ridge_t), lava(&r.arc_t), lava(&r.plume_t));
    s.push_str("\"plates\":[");
    for (k, c) in w.plate_crust.iter().enumerate() {
        if k > 0 {
            s.push(',');
        }
        let _ = write!(s, "{}", js(&format!("{c:?}")));
    }
    s.push_str("],\"seams\":[");
    for (k, (a, b, reg, force, under)) in w.seams.iter().enumerate() {
        if k > 0 {
            s.push(',');
        }
        let _ = write!(
            s,
            "{{\"a\":{a},\"b\":{b},\"regime\":[{},{}],\"force\":[{},{}],\"under\":[{},{}]}}",
            js(&format!("{:?}", reg[0])),
            js(&format!("{:?}", reg[1])),
            force[0],
            force[1],
            under[0].map_or(-1, i32::from),
            under[1].map_or(-1, i32::from)
        );
    }
    s.push_str("],\"plumes\":[");
    for (k, (at, ocean, flux)) in w.plumes.iter().enumerate() {
        if k > 0 {
            s.push(',');
        }
        let _ = write!(s, "{{\"at\":[{},{}],\"ocean\":{ocean},\"flux_m\":{flux}}}", at.0, at.1);
    }
    s.push_str("],\"epoch_rows\":[");
    for (k, e) in r.rows.iter().enumerate() {
        if k > 0 {
            s.push(',');
        }
        let _ = write!(
            s,
            "{{\"t\":{},\"sky\":{},\"map_sites\":{{\"ridge\":{},\"arc\":{},\"plume\":{},\"interior\":{}}},\"column_sites\":{{\"ridge\":{},\"arc\":{},\"plume\":{},\"interior\":{}}},\"land_cols\":{},\"sea_cols\":{},",
            e.t,
            js(e.sky),
            e.map_sites[0],
            e.map_sites[1],
            e.map_sites[2],
            e.map_sites[3],
            e.col_sites[0],
            e.col_sites[1],
            e.col_sites[2],
            e.col_sites[3],
            e.land_cols,
            e.sea_cols
        );
        // the planet's epoch: what it was, what it moved, and its climate with
        // and without the realm
        let p = &e.planet;
        let _ = write!(
            s,
            "\"planet\":{{\"age_myr\":{},\"heat\":{},\"light\":{},\"t_p_c\":{},\"S_km2_yr\":{},\"full_rate_mm_yr\":{},\"half_rate_km_myr\":{},\"tau_max_myr\":{},\"crust_km\":{},\"ridge_km\":{},\"trench_km\":{},\"arc_km3_yr\":{},\"mantle_carbon_left\":{},\"source_co2_ppm\":{},\"out_mol_yr\":{},\"ridge_mol_yr\":{},\"plume_mol_yr\":{},\"arc_mol_yr\":{},\"metamorphic_mol_yr\":{},\"weathering_mol_yr\":{},\"carbon_book_ok\":{},\"mantle_c_mol\":{},\"slab_c_mol\":{},\"surface_c_mol\":{},\"t_k_start\":{},\"p_co2_ppm_start\":{},\"t_k_end\":{},\"p_co2_ppm_end\":{},\"alone_t_k_end\":{},\"alone_p_co2_ppm_end\":{}}},",
            jn(p.age_myr),
            jn(p.heat),
            jn(p.light),
            jn(p.t_p_c),
            jn(p.area_km2_yr),
            jn(p.full_rate_mm_yr),
            jn(p.half_rate_km_myr),
            jn(p.tau_m_myr),
            jn(p.crust_km),
            jn(p.ridge_km),
            jn(p.trench_km),
            jn(p.arc_km3_yr),
            jn(p.mantle_left),
            jn(p.source_co2_ppm),
            jn(p.out_mol_yr),
            jn(p.ridge_mol_yr),
            jn(p.plume_mol_yr),
            jn(p.arc_mol_yr),
            jn(p.meta_mol_yr),
            jn(p.weathering_mol_yr),
            p.carbon_book_ok,
            p.mantle_mol,
            p.slab_mol,
            p.surface_mol,
            jn(e.t_k),
            jn(e.p_co2_ppm),
            jn(e.t_k_end),
            jn(e.p_co2_ppm_end),
            jn(p.alone_t_k_end),
            jn(p.alone_p_co2_ppm_end)
        );
        // the realm's fluxes at the scale of the map, on the epoch's one clock
        let _ = write!(
            s,
            "\"realm_fluxes\":{{\"weathering_co2_mol_yr\":{},\"volcanic_co2_mol_yr\":{},\"metamorphic_co2_mol_yr\":{},\"weathering_over_volcanic\":{},\"weathering_over_outgassing\":{},\"weathering_co2_mol_epoch\":{},\"volcanic_co2_mol_epoch\":{},\"ridge_co2_mol_epoch\":{},\"arc_melt_co2_mol_epoch\":{},\"plume_co2_mol_epoch\":{},\"slab_co2_mol_epoch\":{},\"metamorphic_co2_mol_epoch\":{},\"to_planet_mantle_and_slab_mol\":{},\"to_planet_weathering_mol\":{}}},",
            jn(e.weathering_rate),
            jn(e.volcanic_rate),
            jn(e.metamorphic_rate),
            jn(e.weathering_over_volcanic()),
            jn(e.weathering_over_outgassing()),
            jn(e.weathering_rate * r.set.epoch_years),
            jn(e.volcanic_rate * r.set.epoch_years),
            jn(e.co2_by_setting[0] as f64 * e.map_scale),
            jn(e.co2_by_setting[1] as f64 * e.map_scale),
            jn(e.co2_by_setting[2] as f64 * e.map_scale),
            jn(e.slab_co2_mol as f64 * e.map_scale),
            jn(e.metamorphic_co2_mol as f64 * e.map_scale),
            e.delta_out_mol,
            e.delta_weathering_mol
        );
        let _ = write!(
            s,
            "\"t_k\":{},\"p_co2_ppm\":{},\"t_k_end\":{},\"p_co2_ppm_end\":{},\"runoff_m_per_yr\":{},\"volcanic_rate_mol_yr\":{},\"weathering_rate_mol_yr\":{},",
            jn(e.t_k),
            jn(e.p_co2_ppm),
            jn(e.t_k_end),
            jn(e.p_co2_ppm_end),
            jn(e.runoff_m_per_yr),
            jn(e.volcanic_rate),
            jn(e.weathering_rate)
        );
        let _ = write!(
            s,
            "\"volcanic_co2_mol\":{},\"metamorphic_co2_mol\":{},\"slab_co2_mol\":{},\"h2o_degassed_mol\":{},\"slab_water_mol\":{},\"mantle_melted_g\":{},\"crust_made_m\":{},\"new_crust_m\":{},\"crust_left_m\":{},\"piles_left\":{},\"weathered_cols\":{},\"co2_consumed_mol\":{},\"water_mol\":{},\"load_mol\":{{\"ca\":{},\"mg\":{},\"na\":{},\"k\":{},\"sio2\":{},\"hco3\":{}}},\"refused\":{},",
            e.volcanic_co2_mol,
            e.metamorphic_co2_mol,
            e.slab_co2_mol,
            e.h2o_degassed_mol,
            e.slab_water_mol,
            jn(e.mantle_melted_g),
            jn(e.crust_made_m),
            jn(e.new_crust_m),
            jn(e.crust_left_m),
            e.piles_left,
            e.weathered_cols,
            e.co2_consumed_mol,
            e.water_mol,
            e.load[0],
            e.load[1],
            e.load[2],
            e.load[3],
            e.load[4],
            e.load[5],
            e.refused
        );
        let _ = write!(
            s,
            "\"denudation\":{{\"relief_mean_m\":{},\"relief_end_mean_m\":{},\"relief_decay_m\":[{},{},{},{},{},{}],\"denudation_mean_m_myr\":{},\"e_start_mean_m_myr\":{},\"e_end_mean_m_myr\":{},\"windows_mean\":{},\"soil_mean_m\":{},\"bare_cols\":{},\"stripped_m\":{},\"wanted_m\":{},\"exhumed_m\":{},\"exhumed_per_land_col_m\":{},\"from_below_m\":{},\"from_below_cols\":{},\"glass_si_dissolved_mol\":{},\"cdf_mean\":{},\"bypass_m\":{}}},\"clastic_m\":{},\"shelf\":{{\"cols\":{},\"demand_mol\":{},\"supply_mol\":{},\"rivers_caco3_mol\":{},\"laid_mol\":{},\"laid_cols\":{},\"thickness_m\":{},\"max_m_myr\":{}}},\"carbonate_mol\":{},\"carbonate_cols\":{},\"meta_runs\":{},\"meta_no_assemblage\":{},\"h2o_released_mol\":{},\"co2_released_mol\":{},",
            jn(e.relief_mean_m),
            jn(e.relief_end_mean_m),
            jn(e.relief_decay[0]),
            jn(e.relief_decay[1]),
            jn(e.relief_decay[2]),
            jn(e.relief_decay[3]),
            jn(e.relief_decay[4]),
            jn(e.relief_decay[5]),
            jn(e.denudation_mean_m_myr),
            jn(e.e_start_mean_m_myr),
            jn(e.e_end_mean_m_myr),
            jn(e.windows_mean),
            jn(e.soil_mean_m),
            e.bare_cols,
            jn(e.stripped_m),
            jn(e.wanted_m),
            jn(e.exhumed_m),
            jn(if e.weathered_cols > 0 { e.exhumed_m / f64::from(e.weathered_cols) } else { 0.0 }),
            jn(e.below_m),
            e.below_cols,
            e.glass_si_dissolved_mol,
            jn(e.cdf_mean),
            jn(e.bypass_m),
            jn(e.clastic_m),
            e.shelf_cols,
            e.carbonate_demand_mol,
            e.carbonate_supply_mol,
            e.carbonate_rivers_mol,
            e.carbonate_mol,
            e.carbonate_cols,
            jn(e.carbonate_m),
            jn(e.carbonate_max_m_myr),
            e.carbonate_mol,
            e.carbonate_cols,
            e.meta_runs,
            e.meta_no_assemblage,
            e.h2o_released_mol,
            e.co2_released_mol
        );
        let d = &e.drain;
        let _ = write!(
            s,
            "\"drainage\":{{\"land_cells\":{},\"outlets\":{},\"rivers\":{},\"coast_rivers\":{},\"edge_rivers\":{},\"closed_basins\":{},\"lakes\":{},\"lakes_closed\":{},\"coast_cells\":{},\"closed_cells\":{},\"edge_cells\":{},\"columns\":{{\"coast\":{},\"closed\":{},\"edge\":{}}},\"offmap_m\":{},\"closed_m\":{},\"closed_solute_mol\":{},\"largest\":[",
            d.land_cells, d.outlets, d.rivers, d.coast_rivers, d.edge_rivers, d.closed_basins, d.lakes, d.lakes_closed, d.coast_cells, d.closed_cells, d.edge_cells, e.route_cols[0], e.route_cols[1], e.route_cols[2], jn(e.offmap_m), jn(e.closed_m), e.closed_solute_mol
        );
        for (n, b) in d.largest.iter().enumerate() {
            if n > 0 {
                s.push(',');
            }
            let sea = if b.sea_cell == NO_CELL { "null".to_string() } else { format!("[{},{}]", (b.sea_cell as i32) % W, (b.sea_cell as i32) / W) };
            let _ = write!(s, "{{\"fate\":{},\"mouth\":[{},{}],\"sea\":{},\"area_km2\":{}}}", js(b.fate.label()), (b.end as i32) % W, (b.end as i32) / W, sea, b.area_km2);
        }
        s.push_str("]},");
        let _ = write!(
            s,
            "\"rain_salt\":{{\"cl_mol\":{},\"cl_river_mol\":{},\"cl_closed_mol\":{},\"closed_mol\":{},\"evaporite_to_pan_mol\":{},\"evaporite_to_sea_mol\":{}}},",
            e.rain_cl_mol, e.rain_cl_river_mol, e.rain_cl_closed_mol, e.rain_salt_closed_mol, e.evaporite_to_pan_mol, e.evaporite_to_sea_mol
        );
        let _ = write!(s, "\"pan\":{{\"salt_mol\":{},\"water_mol\":{},\"spilled_mol\":{},\"spilled_cols\":{},\"basins\":[", e.pan_salt_mol, e.pan_water_mol, e.pan_spilled_mol, e.pan_spilled_cols);
        for (n, p) in e.pans.iter().enumerate() {
            if n > 0 {
                s.push(',');
            }
            let _ = write!(
                s,
                "{{\"sink\":[{},{}],\"members\":{},\"lake_cells\":{},\"catch_cells\":{},\"cols\":{},\"t_k\":{},\"rain_water_mol\":{},\"water_mol\":{},\"water_left_mol\":{},\"ionic\":{},\"stop\":{},\"capped\":{},\"pan_mol\":{},\"dissolved_mol\":{},\"hydration_mol\":{},\"p_co2_atm\":{},\"co2_in_mol\":{},\"ph_end\":{},\"salts\":[",
                (p.sink as i32) % W,
                (p.sink as i32) / W,
                p.members,
                p.lake_cells,
                p.catch_cells,
                p.cols.len(),
                jn(p.t_k),
                jn(p.inflow_water_mol),
                p.water_mol,
                p.water_left_mol,
                jn(p.ionic),
                js(p.stop.label()),
                p.capped,
                p.pan_mol,
                p.dissolved_mol,
                p.hydration_mol,
                p.p_co2_atm.map_or("null".to_string(), jn),
                p.co2_in_mol,
                jn(p.ph_end)
            );
            for (q, x) in p.salts.iter().enumerate() {
                if q > 0 {
                    s.push(',');
                }
                let _ = write!(s, "{{\"salt\":{},\"mol\":{},\"thickness_m\":{},\"first_cf\":{}}}", js(x.salt.name()), x.mol, jn(x.thickness_m), jn(x.first_cf));
            }
            s.push_str("],\"bittern_mol\":{");
            for (q, (el_, n)) in p.bittern.iter().enumerate() {
                if q > 0 {
                    s.push(',');
                }
                let _ = write!(s, "{}:{n}", js(&format!("{el_:?}")));
            }
            s.push_str("}}");
        }
        s.push_str("]},");
        let f = &e.floor;
        let _ = write!(
            s,
            "\"floor\":{{\"cols\":{},\"ridge_cols\":{},\"subducted_cols\":{},\"offmap_cols\":{},\"area_km2\":{},\"subducted_area_km2\":{},\"offmap_area_km2\":{},\"beds_left\":{},\"subducted_m\":{},\"offmap_m\":{},\"subducted_mol\":{},\"subducted_c_mol\":{},\"subducted_h2o_mol\":{},\"offmap_mol\":{},\"offmap_c_mol\":{},\"offmap_h2o_mol\":{},\"subducted_c_mol_map\":{},\"subducted_h2o_mol_map\":{},\"offmap_c_mol_map\":{},\"offmap_h2o_mol_map\":{},\"brought_beds\":{},\"brought_m\":{},\"brought_mol\":{},\"age_mean_myr\":{},\"age_max_myr\":{},\"depth_mean_m\":{},\"tau_m_myr\":{},\"trench_km\":{},\"ledger_in_c_mol\":{},\"ledger_trench_c_mol\":{},\"to_planet_slab_mol\":{},\"slab_water_demand_mol_map\":{},\"drawn_cols\":{},\"rider_mol\":{},\"rider_subducted_c_mol_map\":{},\"rider_subducted_h2o_mol_map\":{},\"delivered_m\":{},\"kept_m\":{},\"flux\":{{\"area_km2\":{},\"convergence_km_myr\":{},\"arrived_area_km2\":{},\"arrived_age_myr\":{},\"arrived_pile_m\":{},\"arrived_sediment_m\":{},\"arrived_c_mol_map\":{},\"arrived_h2o_mol_map\":{},\"arrived_cover_mol\":{}}}}},",
            f.cols,
            f.ridge_cols,
            f.subducted_cols,
            f.offmap_cols,
            jn(f.area_km2),
            jn(f.subducted_area_km2),
            jn(f.offmap_area_km2),
            f.beds_left,
            jn(f.subducted_m),
            jn(f.offmap_m),
            f.subducted_mol,
            f.subducted_c_mol,
            f.subducted_h2o_mol,
            f.offmap_mol,
            f.offmap_c_mol,
            f.offmap_h2o_mol,
            jn(f.subducted_c_mol as f64 * e.map_scale),
            jn(f.subducted_h2o_mol as f64 * e.map_scale),
            jn(f.offmap_c_mol as f64 * e.map_scale),
            jn(f.offmap_h2o_mol as f64 * e.map_scale),
            f.brought_beds,
            jn(f.brought_m),
            f.brought_mol,
            jn(f.age_mean_myr),
            jn(f.age_max_myr),
            jn(f.depth_mean_m),
            jn(f.tau_m_myr),
            jn(f.trench_km),
            jn(f.ledger_in_c_mol),
            jn(f.ledger_trench_c_mol),
            e.delta_in_mol,
            jn(e.slab_water_mol as f64 * e.map_scale),
            f.drawn_cols,
            f.rider_mol,
            jn(f.rider_subducted_c_mol as f64 * e.map_scale),
            jn(f.rider_subducted_h2o_mol as f64 * e.map_scale),
            jn(f.delivered_m),
            jn(f.kept_m),
            jn(f.flux_area_km2),
            jn(f.convergence_km_myr),
            jn(f.arrived_area_km2),
            jn(f.arrived_age_myr),
            jn(f.arrived_pile_m),
            jn(f.arrived_sediment_m),
            jn(f.arrived_c_mol as f64 * e.map_scale),
            jn(f.arrived_h2o_mol as f64 * e.map_scale),
            f.arrived_cover_mol
        );
        let _ = write!(
            s,
            "\"arc\":{{\"slab_fed\":{},\"slab_in_flux_tg_myr_m\":{},\"wedge_flux_tg_myr_m\":{},\"x_bulk_wt\":{},\"melt_fraction\":{},\"crust_m\":{},\"mantle_g\":{},\"melt_co2_mol\":{},\"slab_co2_mol\":{},\"slab_water_mol\":{},\"slab_c_mol_end\":{},\"slab_h2o_mol_end\":{}}},",
            r.set.arc_slab_fed,
            jn(e.arc_slab_in_flux),
            jn(e.arc_wedge_flux),
            jn(e.arc_x_bulk_wt),
            jn(e.arc_melt_f),
            jn(e.arc_crust_m),
            jn(e.arc_mantle_g),
            e.co2_by_setting[1],
            e.slab_co2_mol,
            e.slab_water_mol,
            e.slab_c_mol_end,
            e.slab_h2o_mol_end
        );
        let g = &e.ground;
        let _ = write!(
            s,
            "\"ground\":{{\"sea_m\":{},\"land_frac\":{},\"land_mean_m\":{},\"ocean_mean_m\":{},\"highest_m\":{},\"deepest_m\":{},\"land_cols\":{},\"corr_geology\":{},\"mean_diff_geology_m\":{},\"geology_land_frac\":{},\"geology_land_mean_m\":{},\"geology_ocean_mean_m\":{},\"flex_rms_m\":{},\"flex_max_m\":{},\"relief_mean_m\":{},\"floor_dev_max_m\":{}}},",
            jn(g.sea_m),
            jn(g.land_frac),
            jn(g.land_mean_m),
            jn(g.ocean_mean_m),
            jn(g.highest_m),
            jn(g.deepest_m),
            g.land_cols,
            jn(g.corr_old),
            jn(g.mean_diff_old_m),
            jn(g.old_land_frac),
            jn(g.old_land_mean_m),
            jn(g.old_ocean_mean_m),
            jn(g.flex_rms_m),
            jn(g.flex_max_m),
            jn(g.relief_mean_m),
            jn(g.floor_dev_max_m)
        );
        if orogen {
            let og = &e.orogeny;
            let _ = write!(
                s,
                "\"orogeny\":{{\"convergence_mm_yr\":{},\"shortening_mm_yr\":{},\"shortening_km\":{},\"belt_cols\":{},\"thickened_cols\":{},\"capped_cols\":{},\"belt_km_mean\":{},\"strain_mean\":{},\"crust_mean_m\":{},\"crust_max_m\":{},\"added_m\":{},\"added_stack_m\":{},\"moles\":{},\"interior_mol\":{}}},",
                jn(og.convergence_mm_yr),
                jn(og.shortening_mm_yr),
                jn(og.shortening_km),
                og.belt_cols,
                og.thickened_cols,
                og.capped_cols,
                jn(og.belt_km_mean),
                jn(og.strain_mean),
                jn(og.crust_mean_m),
                jn(og.crust_max_m),
                jn(og.added_m),
                jn(og.added_stack_m),
                og.moles,
                og.interior_mol
            );
        }
        s.push_str(&magma_json(e));
        s.push_str(&karst_json(e));
        s.push_str(&river_realm::river_json(e));
        s.push_str(&ground_water::one_water_json(e));
        s.push_str(&tubes_json(e));
        s.push_str("\"ridge_ages\":[");
        for (n, (d, a)) in e.ridge_ages.iter().enumerate() {
            if n > 0 {
                s.push(',');
            }
            let _ = write!(s, "[{},{}]", jn(*d), jn(*a));
        }
        s.push_str("],");
        let sr = &e.sea;
        let _ = write!(
            s,
            "\"sea\":{{\"kg\":{},\"na_mmol\":{},\"mg_mmol\":{},\"ca_mmol\":{},\"k_mmol\":{},\"cl_mmol\":{},\"so4_mmol\":{},\"si_umol\":{},\"dic_mmol\":{},\"ta_mmol\":{},\"ph\":{},\"omega_calcite\":{},\"omega_aragonite\":{},\"salinity\":{}}},",
            jn(sr.kg),
            jn(sr.na_mmol),
            jn(sr.mg_mmol),
            jn(sr.ca_mmol),
            jn(sr.k_mmol),
            jn(sr.cl_mmol),
            jn(sr.so4_mmol),
            jn(sr.si_umol),
            jn(sr.dic_mmol),
            jn(sr.ta_mmol),
            jn(sr.ph),
            jn(sr.omega_calcite),
            jn(sr.omega_aragonite),
            jn(sr.salinity)
        );
        let _ = write!(
            s,
            "\"book_ok\":{},\"thermostat_book_ok\":{},\"totals_mol\":{{\"mantle\":{},\"residue\":{},\"beds\":{},\"sea\":{},\"air\":{},\"planet_store\":{},\"slab\":{}{}}}}}",
            e.book_ok,
            e.th_book_ok,
            e.reservoirs[0],
            e.reservoirs[1],
            e.reservoirs[2],
            e.reservoirs[3],
            e.reservoirs[4],
            e.reservoirs[5],
            e.reservoirs[6],
            if orogen { format!(",\"interior\":{}", e.reservoirs[7]) } else { String::new() }
        );
    }
    s.push_str("],\"surface_counts\":{");
    for (k, (n, c)) in surface_counts(r).iter().enumerate() {
        if k > 0 {
            s.push(',');
        }
        let _ = write!(s, "{}:{c}", js(n));
    }
    s.push_str("},\"column_list\":[");
    let area = r.set.column_km2 * 1.0e6;
    let last = r.rows.len().saturating_sub(1);
    for (ci, c) in r.cols.iter().enumerate() {
        if ci > 0 {
            s.push(',');
        }
        let hist: String = c.history.iter().map(|h| h.letter()).collect();
        let name = r.surface(ci).map_or_else(|| "(none)".to_string(), |x| x.1);
        let age = if c.crust == Crust::Ocean && !r.rows.is_empty() { jn(r.crust_age_myr(ci, last)) } else { "null".to_string() };
        // THE FLOOR: the water over the column at the end (GDH1 at its age where its floor turned over,
        // else the geology's depth under the sea), and, per epoch, the age and depth of the floor that
        // arrived (null where the column's floor did not turn over)
        let depth = if c.crust == Crust::Ocean && !r.rows.is_empty() { jn(r.water_depth_m(ci, last)) } else { "null".to_string() };
        let (ages, depths): (Vec<String>, Vec<String>) = if c.crust == Crust::Ocean {
            (0..r.floor.len()).map(|t| r.floor[t][ci].map_or(("null".to_string(), "null".to_string()), |f| (jn(f.age_myr), jn(f.depth_m)))).unzip()
        } else {
            (Vec::new(), Vec::new())
        };
        let route = r.routes.last().map_or(Route { fate: Fate::Sea, end: NO_CELL, area_km2: 0 }, |v| v[ci]);
        let mouth = if route.end == NO_CELL { "null".to_string() } else { format!("[{},{}]", (route.end as i32) % W, (route.end as i32) / W) };
        // THE GROUND: the column's elevation above the sea at the start of every epoch and at the end of the history (m), the
        // thickness (m) and the mean density (kg/m3) of its pile at the end
        let elev: Vec<String> = r.elev.iter().map(|v| format!("{:.1}", v[ci])).collect();
        // THE OROGEN: the continental crust (km) at the start of every epoch and at the end (none on sea floor)
        let crust_km: Vec<String> = if c.crust == Crust::Ocean { Vec::new() } else { r.crust_hist.iter().map(|v| format!("{:.2}", v[ci] / 1000.0)).collect() };
        let (pile_h, pile_kg) = r.pile_hm(ci);
        let rho = if pile_h > 0.0 { jn(pile_kg / pile_h) } else { "null".to_string() };
        let _ = write!(
            s,
            "{{\"x\":{},\"y\":{},\"crust\":{},\"sites\":{},\"surface\":{},\"pile_m\":{},\"elev_m\":{},\"elev_by_epoch_m\":[{}],{}\"crust_m\":{},\"density_kg_m3\":{},\"crust_age_myr\":{},\"ocean_depth_m\":{},\"floor_age_by_epoch\":[{}],\"floor_depth_by_epoch\":[{}],\"upstream_km2\":{},\"drains\":{},\"mouth_id\":{},\"mouth\":{},\"pan_mol\":{},\"trace_ppm\":{},\"ore_mol\":{},\"finds\":{},\"gem_closest\":{},\"stack\":[",
            c.at.0,
            c.at.1,
            js(&format!("{:?}", c.crust)),
            js(&hist),
            js(&name),
            jn(r.pile_m(ci)),
            jn(r.elev.last().map_or(f64::NAN, |v| v[ci])),
            elev.join(","),
            if orogen { format!("\"crust_km_by_epoch\":[{}],", crust_km.join(",")) } else { String::new() },
            jn(pile_h),
            rho,
            age,
            depth,
            ages.join(","),
            depths.join(","),
            route.area_km2,
            js(route.fate.label()),
            if route.end == NO_CELL { -1 } else { i64::from(route.end) },
            mouth,
            c.pan.iter().sum::<i128>(),
            trace_ppm_json(c),
            ore_json(c),
            finds_json(&c.finds),
            gem_close_json(c)
        );
        // top first
        for (k, b) in c.beds.iter().rev().enumerate() {
            if k > 0 {
                s.push(',');
            }
            let _ = write!(s, "{{\"kind\":{},\"name\":{},\"thickness_m\":{},\"born\":{}}}", js(b.kind.label()), js(&bed_name(b)), jn(island::thickness_m(&b.layer, area)), b.born);
        }
        s.push(']');
        if !c.caves.is_empty() {
            s.push_str(",\"caves\":[");
            for (n, l) in c.caves.iter().enumerate() {
                if n > 0 {
                    s.push(',');
                }
                let _ = write!(
                    s,
                    "{{\"born\":{},\"host_born\":{},\"z_floor_m\":{},\"aperture_cm\":{},\"state\":{},\"active_myr\":{},\"dry_myr\":{},\"dry_since_myr\":{},\"dissolved_mol\":{},\"speleothem_mol\":{},\"reflooded\":{}}}",
                    l.born,
                    l.host.0,
                    jn(l.z_floor_m),
                    jn(l.aperture_cm),
                    js(match l.state {
                        karst::Hydro::Flooded => "flooded",
                        karst::Hydro::WaterTable => "water table",
                        karst::Hydro::Dry => "dry",
                    }),
                    jn(l.active_years * 1.0e-6),
                    jn(l.dry_years * 1.0e-6),
                    l.dry_since_yr.map_or("null".to_string(), |y| jn(r.set.epoch_years * EPOCHS as f64 * 1.0e-6 - y * 1.0e-6)),
                    l.dissolved_mol,
                    l.deposited_mol,
                    l.reflooded
                );
            }
            s.push(']');
        }
        if !c.tubes.is_empty() {
            s.push_str(",\"tubes\":[");
            for (n, t) in c.tubes.iter().enumerate() {
                if n > 0 {
                    s.push(',');
                }
                let _ = write!(
                    s,
                    "{{\"born\":{},\"host_born\":{},\"count\":{},\"length_m\":{},\"width_m\":{},\"height_m\":{},\"slope_deg\":{},\"q_m3_s\":{},\"cooling_c_km\":{},\"downcut_m\":{},\"z_floor_m\":{},\"roof_m\":{},\"state\":{},\"dry_m\":{},\"wt_m\":{},\"flooded_m\":{},\"filled\":{},\"unroofed\":{}}}",
                    t.born, t.host.0, jn(t.count), jn(t.length_m), jn(t.width_m), jn(t.height_m), jn(t.slope_deg), jn(t.q_m3_s), jn(t.cooling_c_km), jn(t.downcut_m), jn(t.z_floor_m), jn(t.roof_m),
                    js(t.state.label()), jn(t.dry_m), jn(t.wt_m), jn(t.flooded_m), jn(t.filled), jn(t.unroofed)
                );
            }
            s.push(']');
        }
        s.push('}');
    }
    s.push_str("]}");
    s
}

/// The epoch's lava tubes as a JSON member (with its trailing comma).
fn tubes_json(e: &EpochRow) -> String {
    let k = &e.tubes;
    format!(
        "\"tubes\":{{\"lava_cols\":{},\"edifices\":{},\"lava_km3\":{},\"aa_cols\":{},\"flat_cols\":{},\"no_lava_cols\":{},\"short_cols\":{},\"tube_cols\":{},\"by_setting\":[{},{},{}],\"lava_m_mean\":{},\"e_m_myr_mean\":{},\"q_crit_mean_m3_s\":{},\"pahoehoe_cols\":{},\"host_gone\":{},\"q_mean_m3_s\":{},\"length_mean_km\":{},\"made\":{},\"filled\":{},\"unroofed\":{},\"cave_cols\":{},\"count\":{},\"dry\":{},\"partly\":{},\"flooded\":{},\"length_km\":{},\"dry_km\":{},\"wt_km\":{},\"flooded_km\":{},\"walkable\":{},\"walkable_km\":{},\"void_m3\":{},\"longest_km\":{},\"lowest_dry_z_m\":{},\"window_cols\":{},\"span_max_myr\":{}}},",
        k.lava_cols, k.edifices, jn(k.lava_km3), k.aa_cols, k.flat_cols, k.no_lava_cols, k.short_cols, k.tube_cols, k.by_setting[0], k.by_setting[1], k.by_setting[2], jn(k.lava_m_mean), jn(k.e_m_myr_mean), jn(k.q_crit_mean_m3_s), k.pahoehoe_cols, k.host_gone, jn(k.q_mean_m3_s), jn(k.length_mean_km),
        jn(k.made), jn(k.filled), jn(k.unroofed), k.cave_cols, jn(k.count), jn(k.dry), jn(k.partly), jn(k.flooded), jn(k.length_km), jn(k.dry_km), jn(k.wt_km), jn(k.flooded_km), jn(k.walkable), jn(k.walkable_km),
        jn(k.void_m3), jn(k.longest_km), jn(k.lowest_dry_z_m), k.window_cols, jn(k.span_max_yr * 1.0e-6)
    )
}

/// The epoch's caves as a JSON member (with its trailing comma).
fn karst_json(e: &EpochRow) -> String {
    let k = &e.karst;
    format!(
        "\"karst\":{{\"limestone_cols\":{},\"hosts\":{},\"trace_cols\":{},\"start_cols\":{},\"start_m\":{},\"lost_m\":{},\"cave_cols\":{},\"levels\":{},\"flooded\":{},\"water_table\":{},\"dry\":{},\"new_levels\":{},\"failed_stands\":{},\"destroyed\":{},\"drain_cols\":{},\"drain_years_mean\":{},\"dissolved_mol\":{},\"deposited_mol\":{},\"speleothem_mol\":{},\"denudation_m_myr\":{},\"denudation_drain_m_myr\":{},\"deepest_dry_m\":{},\"lowest_dry_z_m\":{},\"book_ok\":{}}},",
        k.limestone_cols,
        k.hosts,
        k.trace_cols,
        k.start_cols,
        jn(k.start_m),
        jn(k.lost_m),
        k.cave_cols,
        k.levels,
        k.flooded,
        k.water_table,
        k.dry,
        k.new_levels,
        k.failed_stands,
        k.destroyed,
        k.drain_cols,
        jn(k.drain_years_mean),
        k.dissolved_mol,
        k.deposited_mol,
        k.speleothem_mol,
        jn(k.denudation_m_myr),
        jn(k.denudation_drain_m_myr),
        jn(k.deepest_dry_m),
        jn(k.lowest_dry_z_m),
        k.book_ok
    )
}

/// The ppm by weight of the traces (the twelve, Cr and S) of a column's surface bed, as a JSON object (`{}` for a column with no bed).
pub fn trace_ppm_json(c: &Column) -> String {
    let Some(b) = c.beds.last() else { return "{}".to_string() };
    bed_trace_ppm_json(b)
}

/// Same element list, mass basis and precision for a buried bed as at the surface.
pub fn bed_trace_ppm_json(b: &Bed) -> String {
    let Ok(el) = b.layer.elements() else { return "{}".to_string() };
    let mass = b.layer.mass_g();
    let mut s = String::from("{");
    for (k, e) in ELS[N_MAJOR..].iter().chain([El::Cr, El::S].iter()).enumerate() {
        if k > 0 {
            s.push(',');
        }
        let _ = write!(s, "\"{:?}\":{}", e, jn(trace::ppm(*e, el[*e as usize], mass)));
    }
    s.push('}');
    s
}

/// The moles of each element a column's fluids put in its ore record (`Column::ore`), as a JSON object (only the elements it holds).
pub fn ore_json(c: &Column) -> String {
    let mut s = String::from("{");
    let mut first = true;
    for (k, e) in ELS.iter().enumerate() {
        if c.ore[k] != 0 {
            if !first {
                s.push(',');
            }
            first = false;
            let _ = write!(s, "\"{:?}\":{}", e, c.ore[k]);
        }
    }
    s.push('}');
    s
}

/// How close a column's melts came to each gem (`Column::gem_close`), as a JSON object.
pub fn gem_close_json(c: &Column) -> String {
    let mut s = String::from("{");
    for (i, g) in gems::GEMS.iter().enumerate() {
        if i > 0 {
            s.push(',');
        }
        let _ = write!(s, "{}:{}", js(g.name()), jn(c.gem_close[i]));
    }
    s.push('}');
    s
}

/// A column's gem finds as a JSON array.
pub fn finds_json(f: &[Find]) -> String {
    let mut s = String::from("[");
    for (k, x) in f.iter().enumerate() {
        if k > 0 {
            s.push(',');
        }
        let _ = write!(
            s,
            "{{\"epoch\":{},\"gem\":{},\"verdict\":{},\"source\":{},\"depth_km\":{},\"t_c\":{},\"p_kbar\":{},\"mol\":{}}}",
            x.epoch,
            js(x.gem.name()),
            js(&format!("{:?}", x.verdict)),
            js(&format!("{:?}", x.source)),
            jn(x.depth_km),
            jn(x.t_c),
            jn(x.p_kbar),
            x.mol
        );
    }
    s.push(']');
    s
}

/// An epoch's magmas as a JSON member (with its trailing comma): the gases the arcs' melts sent out, what founded, the ore record, the
/// anatexis, the finds.
fn magma_json(e: &EpochRow) -> String {
    let m = &e.magma;
    format!(
        "\"magma\":{{\"gases_out_mol\":{{\"h2o\":{},\"co2\":{},\"s\":{}}},\"arc_events\":{},\"arc_cols\":{},\"arc_fallbacks\":{},\"arc_input_g\":{},\"foundered_g\":{},\"foundered_mol\":{},\"kept_g\":{},\"liquid_g\":{},\"gas_g\":{},\"ore_mol\":{},\"ferric_o_mol\":{},\"anatexis\":{{\"beds_hot\":{},\"deep_slabs\":{},\"melted\":{},\"deep_melted\":{},\"hottest_moho_c\":{},\"hottest_moho_kbar\":{},\"hottest_moho_crust_km\":{},\"failed\":{},\"granite_g\":{},\"granite_mol\":{},\"fluid_h2o_mol\":{},\"fluid_co2_mol\":{},\"hottest_bed_c\":{},\"hottest_bed_kbar\":{}}},\"finds\":[{}]}},",
        m.gas_mol[0],
        m.gas_mol[1],
        m.gas_mol[2],
        m.arc_events,
        m.arc_cols,
        m.arc_fallbacks,
        jn(m.arc_input_g),
        jn(m.foundered_g),
        m.foundered_mol,
        jn(m.kept_g),
        jn(m.liquid_g),
        jn(m.gas_g),
        m.ore_mol,
        m.ferric_o_mol,
        m.an_beds,
        m.an_deep,
        m.an_melted,
        m.an_deep_melted,
        jn(m.moho_max_t_c),
        jn(m.moho_max_p_kbar),
        jn(m.moho_max_km),
        m.an_failed,
        jn(m.granite_g),
        m.granite_mol,
        m.an_fluid_mol[0],
        m.an_fluid_mol[1],
        jn(m.hot_max_t_c),
        jn(m.hot_max_p_kbar),
        m.finds.iter().map(|(c, f)| format!("{{\"col\":{},\"gem\":{},\"verdict\":{},\"source\":{},\"depth_km\":{},\"t_c\":{},\"mol\":{}}}", c, js(f.gem.name()), js(&format!("{:?}", f.verdict)), js(&format!("{:?}", f.source)), jn(f.depth_km), jn(f.t_c), f.mol)).collect::<Vec<_>>().join(",")
    )
}

fn crc32(data: &[u8]) -> u32 {
    let mut table = [0u32; 256];
    for n in 0..256u32 {
        let mut c = n;
        for _ in 0..8 {
            c = if c & 1 != 0 { 0xedb8_8320 ^ (c >> 1) } else { c >> 1 };
        }
        table[n as usize] = c;
    }
    let mut c = 0xffff_ffffu32;
    for &b in data {
        c = table[((c ^ u32::from(b)) & 0xff) as usize] ^ (c >> 8);
    }
    c ^ 0xffff_ffff
}

fn adler32(data: &[u8]) -> u32 {
    let (mut a, mut b) = (1u32, 0u32);
    for &x in data {
        a = (a + u32::from(x)) % 65521;
        b = (b + a) % 65521;
    }
    (b << 16) | a
}

/// A minimal PNG: 8-bit RGB, no filter, zlib stored blocks (no compression;
/// no dependency).
pub fn png_rgb(w: u32, h: u32, rgb: &[u8]) -> Vec<u8> {
    assert_eq!(rgb.len(), (w * h * 3) as usize);
    let mut raw = Vec::with_capacity(((w * 3 + 1) * h) as usize);
    for y in 0..h {
        raw.push(0);
        raw.extend_from_slice(&rgb[(y * w * 3) as usize..((y + 1) * w * 3) as usize]);
    }
    let mut z = vec![0x78, 0x01];
    let mut chunks = raw.chunks(65535).peekable();
    while let Some(ch) = chunks.next() {
        z.push(u8::from(chunks.peek().is_none()));
        z.extend_from_slice(&(ch.len() as u16).to_le_bytes());
        z.extend_from_slice(&(!(ch.len() as u16)).to_le_bytes());
        z.extend_from_slice(ch);
    }
    z.extend_from_slice(&adler32(&raw).to_be_bytes());
    let mut out = vec![0x89, b'P', b'N', b'G', 0x0d, 0x0a, 0x1a, 0x0a];
    let mut chunk = |kind: &[u8; 4], data: &[u8]| {
        out.extend_from_slice(&(data.len() as u32).to_be_bytes());
        let mut body = kind.to_vec();
        body.extend_from_slice(data);
        out.extend_from_slice(&body);
        out.extend_from_slice(&crc32(&body).to_be_bytes());
    };
    let mut ihdr = Vec::new();
    ihdr.extend_from_slice(&w.to_be_bytes());
    ihdr.extend_from_slice(&h.to_be_bytes());
    ihdr.extend_from_slice(&[8, 2, 0, 0, 0]);
    chunk(b"IHDR", &ihdr);
    chunk(b"IDAT", &z);
    chunk(b"IEND", &[]);
    out
}

/// The map of the surface rock of every column: each sampled cell fills its
/// N x N block of the 240 x 176 map.
pub fn surface_png(r: &Realm) -> Vec<u8> {
    let n = r.set.grid_n;
    let (w, h) = (W as u32, H as u32);
    let mut rgb = vec![20u8; (w * h * 3) as usize];
    for (ci, c) in r.cols.iter().enumerate() {
        let col = r.surface(ci).map_or([0, 0, 0], |s| colour_of(&s.1));
        let (x0, y0) = (c.at.0 - n / 2, c.at.1 - n / 2);
        for y in y0..y0 + n {
            for x in x0..x0 + n {
                if x >= 0 && y >= 0 && x < W && y < H {
                    let o = ((y * W + x) * 3) as usize;
                    rgb[o..o + 3].copy_from_slice(&col);
                }
            }
        }
    }
    png_rgb(w, h, &rgb)
}

/// THE CACHES' AUDIT (tests only): while `audit::ON`, every anatexis call and every arc melt of the epochs played records the numbers it was asked at (the
/// rock's moles, its pressure and temperature as they are; the melt, the wedge and the Moho as they are) and the entry the cache gave, so the test can
/// run the exact evaluation beside each (`the_caches_give_the_exact_evaluation_on_every_call_of_the_n8_realm`).
#[cfg(test)]
mod audit {
    use super::*;
    use std::sync::atomic::AtomicBool;

    pub static ON: AtomicBool = AtomicBool::new(false);
    /// The gravity (thousandths of Earth's) whose arc paths all fail (none: -1): `arc_diff_of`.
    pub static FAIL_G: std::sync::atomic::AtomicI32 = std::sync::atomic::AtomicI32::new(-1);
    static AN: Mutex<Vec<AnCall>> = Mutex::new(Vec::new());
    static ARC: Mutex<Vec<ArcCall>> = Mutex::new(Vec::new());
    static MOHO: Mutex<BTreeMap<(usize, usize), f64>> = Mutex::new(BTreeMap::new());

    /// One anatexis call: the epoch, whether a deep slab, the rock, where, and what the cache gave.
    pub struct AnCall {
        pub epoch: usize,
        pub deep: bool,
        pub total: [i64; N_EL],
        pub p_kbar: f64,
        pub t_c: f64,
        pub cached: Arc<Result<AnDiff, String>>,
    }

    /// One arc melt: the epoch, the column, the melt (with its CO2), the wedge's ten oxides, the Moho (km) as they are, the key and what the cache gave.
    pub struct ArcCall {
        pub epoch: usize,
        pub col: usize,
        pub melt: [i64; N_EL],
        pub wedge: [f64; primary::N_PRIMARY],
        pub moho_km: f64,
        pub key: ArcKey,
        pub cached: Arc<Result<ArcDiff, String>>,
    }

    fn on() -> bool {
        ON.load(Ordering::Relaxed)
    }

    pub fn an(epoch: usize, deep: bool, total: &[i64; N_EL], p_kbar: f64, t_c: f64, cached: &Arc<Result<AnDiff, String>>) {
        if on() {
            AN.lock().unwrap_or_else(|e| e.into_inner()).push(AnCall { epoch, deep, total: *total, p_kbar, t_c, cached: cached.clone() });
        }
    }

    pub fn moho(epoch: usize, col: usize, km: f64) {
        if on() {
            MOHO.lock().unwrap_or_else(|e| e.into_inner()).insert((epoch, col), km);
        }
    }

    pub fn arc(epoch: usize, col: usize, melt: &[i64; N_EL], wedge: &[f64; primary::N_PRIMARY], key: &ArcKey, cached: &Arc<Result<ArcDiff, String>>) {
        if on() {
            let moho_km = MOHO.lock().unwrap_or_else(|e| e.into_inner()).get(&(epoch, col)).copied().unwrap_or(f64::from(key.moho_m) / 1000.0);
            ARC.lock().unwrap_or_else(|e| e.into_inner()).push(ArcCall { epoch, col, melt: *melt, wedge: *wedge, moho_km, key: key.clone(), cached: cached.clone() });
        }
    }

    /// One pan's brine as `pan_job` made it: the epoch, the basin's sink, the brine's moles and the water it is in, the CO2 it is held with, the
    /// pans' columns and the basin's, the epoch's inflow (mol of water).
    pub struct PanCall {
        pub epoch: usize,
        pub sink: u32,
        pub brine: [i64; N_EL],
        pub water: i64,
        pub p_co2: Option<f64>,
        pub holders: usize,
        pub columns: usize,
        pub inflow: f64,
    }

    static PAN: Mutex<Vec<PanCall>> = Mutex::new(Vec::new());

    pub fn pan(epoch: usize, sink: u32, brine: &[i64; N_EL], water: i64, p_co2: Option<f64>, holders: usize, columns: usize, inflow: f64) {
        if on() {
            PAN.lock().unwrap_or_else(|e| e.into_inner()).push(PanCall { epoch, sink, brine: *brine, water, p_co2, holders, columns, inflow });
        }
    }

    pub fn take_pans() -> Vec<PanCall> {
        std::mem::take(&mut *PAN.lock().unwrap_or_else(|e| e.into_inner()))
    }

    /// The calls recorded since the last take, in the order they were made (one thread's order: the realm's events are sequential).
    pub fn take() -> (Vec<AnCall>, Vec<ArcCall>) {
        (std::mem::take(&mut *AN.lock().unwrap_or_else(|e| e.into_inner())), std::mem::take(&mut *ARC.lock().unwrap_or_else(|e| e.into_inner())))
    }
}

#[path = "realm_water.rs"]
mod ground_water;

#[path = "river_realm.rs"]
mod river_realm;

#[path = "realm_drip.rs"]
mod drip;

#[path = "realm_ground.rs"]
pub mod one_ground;

#[path = "realm_rift.rs"]
pub mod rift;

#[cfg(test)]
#[path = "../../../tests/world/chem/realm__tests.rs"]
mod tests;
