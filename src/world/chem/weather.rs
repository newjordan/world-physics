//! Chemical weathering of rock by rain: rain's carbonic acid, a flushed
//! weathering box that dissolves a layer's minerals at the Palandri & Kharaka
//! rates through the balanced reactions, and the weathering index (CIA).
//!
//! Sources, all read from the files named:
//!  * Freshwater carbonate equilibria: `freshwater-carbonate.md`. log K(T) of
//!    CO2(g) = CO2(aq) (Henry), HCO3- + H+ = H2CO3*, H+ + CO3-- = HCO3-,
//!    H2O = H+ + OH-, and calcite, aragonite: the WATEQ4F expressions of Ball &
//!    Nordstrom 1991 (USGS OFR 91-183, Table 2) tagged there to Plummer &
//!    Busenberg 1982 (the paper itself was not read) and to Nordstrom et al.
//!    1989/90 for Henry and Kw. The Henry expression's 1/T^2 term is
//!    +669365: the file resolves the sign printed in Table 2 by the report's
//!    own summary table, its FORTRAN and PHREEQC's wateq4f.dat. Dolomite:
//!    phreeqc.dat's `-analytic 31.283 -0.0898 -6438`.
//!  * Activity model: the Davies equation as the PHREEQC manual (Parkhurst &
//!    Appelo 2013, p. 201) prints it, log gamma = -A z^2 (sqrt I / (1 + sqrt I)
//!    - 0.3 I), and 0.1 I for an uncharged species. The manual gives no formula
//!    for A and B against temperature; the file takes them from the WATEQ4F
//!    FORTRAN (report pp. 108-109: Uematsu & Franck 1980 dielectric constant),
//!    which it recomputed as A 0.5093, B 0.3283 at 25 C against llnl.dat's
//!    table (0.5114, 0.3288).
//!  * Silicate and clay equilibrium constants and the aqueous complexes: the
//!    PHREEQC `llnl.dat` of USGS phreeqc3 (copy
//!    `source notes: raw-J/phreeqc3_master_llnl.dat`, the Lawrence Livermore
//!    thermo.com V8 R6 data set), each log K(T) from its `-analytic` line,
//!    which the PHREEQC manual (Parkhurst & Appelo 2013, pp. 24, 128 and 200,
//!    in `manual.txt`) says "takes precedence" over `log_k` and `-delta_H` and
//!    evaluates as the same six-term expression `analytic` writes (LLNL's
//!    carry five terms, A6 = 0). Every constant below carries its line
//!    numbers in that file. LLNL writes aqueous silica as `SiO2` and aluminate
//!    as `AlO2-`, with the waters of hydration left out of the formula (and
//!    out of the mass action, water's activity being taken as 1); this module
//!    and `reaction.rs` write H4SiO4, H3SiO4-, Al(OH)3 and Al(OH)4- with them.
//!    They are the same species and the same K: SiO2 + H2O = HSiO3- + H+ is
//!    H4SiO4 = H3SiO4- + H+, `2 H2O + Al+3 = AlO2- + 4 H+` is Al+++ + 4 H2O =
//!    Al(OH)4- + 4 H+, and `Quartz: SiO2 = SiO2` is SiO2 + 2 H2O = H4SiO4. No
//!    log K is shifted; the water terms of the mineral reactions drop out of Q.
//!  * Dissolution rates: `rate.rs` (Palandri & Kharaka 2004), called through
//!    `pk_rate_unit_pq` (plain 1 - Omega) at surface temperature.
//!  * Reactions: `reaction.rs`, run through `apply`, so layer + solution
//!    elements are exact.
//!  * CIA: Nesbitt & Young 1982 as quoted in `cia-nesbitt1982.md` (Bahlburg &
//!    Dobrzinski 2011; Goldberg & Humayun 2010): a secondary quote, the Nature
//!    paper was not obtained.
//!  * The column: `maher.md` (copies in `raw-N/`). Maher 2010, EPSL 294:
//!    101-110, Eqs 2-5 (the one-dimensional advection-reaction balance
//!    phi dc/dt = 0 = -q dc/dz + Rd (1 - c/ceq), its equilibration length Leq
//!    and Damkohler number) and Table 1 (Leq of albite, K-feldspar and anorthite
//!    at 0.01 to 10 m/yr); Maher & Chamberlain 2014, Science 343: 1502-1504 and
//!    its Supplementary Materials, Eqs 1 and 3 and SI S1-S10 (the Damkohler
//!    coefficient Dw = L phi / Teq, one flowpath S3 and the exponential
//!    travel-time mean S10), Table S1.
//!  * The deep column (`ColumnModel`, `soil-co2.md`): the soil air's CO2
//!    pressure is the caller's `Setting::p_co2_atm`, for which 10^-2 atm is
//!    Maher 2010's own soil value (p. 103, "soil PCO2 is fixed at 0.01 bar")
//!    and the 1 % that Trainer & Heath assume for the non-growing season (3 %
//!    for the growing season), as Dyer & Brook 1991 quote them. Maher's Table 1
//!    columns are saturated and gas-free, the acid the rain's CO2 alone (p. 103),
//!    which is the closure used below the soil zone. The depth of the zone is
//!    in no read source (`SOIL_ZONE_M`, a judgment). The sinks' constants are
//!    llnl.dat's SiO2(am) (lines 15547-15553) for `Phase::Opal`, Montmor-Ca
//!    (lines 13860-13866) for `Phase::Smectite` and `Phase::MontmorCa`, and
//!    Analcime (lines 10056-10062) for `Phase::Analcime`, each from its
//!    `-analytic` line like the others, and the calcite solubility product
//!    above for `Phase::Calcite`. That secondary carbonates form in weathering basalt
//!    is `palagonite.md` C (Prause et al. 2020, Surtsey): the mobile elements
//!    the glass releases "form clays, zeolites, carbonates". Calcite growth
//!    from dilute water: `carbonate-precipitation.md` Table 2a (Reddy &
//!    Nancollas 1973; Reddy & Gaillard 1981, as the BRGM review R39062
//!    prints them), the rates `deposit.rs` leaves out (its Burton & Walter
//!    law is for seawater, whose Mg and sulphate slow calcite twenty-fold).
//!
//!  * Glass: `gislason-oelkers2003.md` (Gislason & Oelkers 2003, GCA 67:
//!    3817-3832, as Aradottir et al. 2013, GCA 121: 311-327, quote its Eq. 1;
//!    the original is paywalled and was not read): r = A_A exp(-E_A / RT) (a_H+^3
//!    / a_Al+++)^(1/3), A_A 10^-5.6 mol Si cm^-2 s^-1, E_A 25.5 kJ/mol, per
//!    GEOMETRIC surface; Table 4's orders n(H+) 1.00 and n(Al+3) -0.33 fix the
//!    cube-root form (see `GLASS_N_AL`). `palagonite.md` C (Prause et al. 2020):
//!    the glass's mobile elements "form clays, zeolites, carbonates", and
//!    `basalt-weathering.md` 2.3 (Gislason et al. 1996 Table 5): Ti and P are
//!    the least mobile.
//!  * The glass's saturation brake: `glass-saturation.md`. Aradottir et al.
//!    2013 eq. 4 ((1 - Q/K), page image read) with the glass reaction and log K(T)
//!    of Aradottir, Sonnenthal & Jonsson 2012a (Chem. Geol. 304-305: 26-38,
//!    Tables 3, 4, 7, eq. 7), through `rate.rs`; Gislason & Rettig 1986 (USGS
//!    OFR 87-49) Table 3 for the iron and the benchmark springs; Lu et al. 2024
//!    (arXiv 2405.05122) for the pure-water and CO2-charged glass runs.
//!
//! Transcendentals go through `libm` only (host and wasm agree).
//!
//! What the box is. A layer of rock of one grain size lies under rain that
//! runs through it at `runoff_m_per_yr`. In fixed steps of `dt_years` the box
//! solves, at the step's start composition, for the pH at which the water
//! leaving it carries exactly the alkalinity the dissolving minerals add (a
//! well-mixed flushed box, the water open to a fixed CO2 partial pressure),
//! dissolves each present phase at the Palandri & Kharaka rate at that pH
//! times its reactive surface area, runs the phase's weathering reaction a whole
//! number of times (sub-mole remainders carry between steps and are dropped at
//! the end of a call), keeps the residual solids those reactions name
//! (kaolinite, goethite, gibbsite, hematite) in the layer, and sends the
//! dissolved load out with the runoff. The `solution` vector is the box's
//! reservoir of rain water and air (reaction.rs's convention): the reactions
//! draw their water, CO2 and O2 from it and the export is withdrawn from it,
//! so layer + solution + export equals what they were before, per element,
//! exactly. `feed` builds a reservoir big enough for a run.
//!
//! The box is quasi-steady: it assumes the pore water is flushed many times in
//! a step (`Export::flush_years` well under `dt_years`).
//!
//! Saturation. Every phase's rate is the P&K rate at the water's pH times
//! (1 - Omega) (unit p and q), Omega = IAP / K(T) of the dissolution reaction
//! with the ion activities of the water leaving the box.
//!  * Carbonates (calcite, aragonite, dolomite): as before, each against the
//!    water the phases before it left, with total molalities (not free ions),
//!    the ionic strength found by repeating the pass.
//!  * Silicates (forsterite, enstatite, diopside, albite, anorthite,
//!    K-feldspar, quartz, muscovite, phlogopite, tremolite, kaolinite): the
//!    LLNL log K above, the free-ion activities of the water from Davies
//!    activity coefficients and the LLNL aqueous complexes (H3SiO4-, the
//!    carbonate complexes of Ca, Mg and Na; the water is open to CO2 so the
//!    ligand activities are fixed by the pH and the complexes are explicit),
//!    and Al+++ held by the secondary phases: the box's feldspars, micas and
//!    clays weather through kaolinite, so the Al activity is the lower of
//!    kaolinite's and gibbsite's saturation values (their total dissolved
//!    aluminium, with the four LLNL hydroxy species, is reported; it never
//!    enters the book, which keeps Al in the layer). The phases share ions, so
//!    the throttles are solved together: every phase is brought to its own
//!    r = r0 (1 - Omega) in turn against the others' output, in fixed sweeps
//!    until nothing moves by 1e-9 (60 at most).
//!  * The Fe silicates (fayalite, ferrosilite, hedenbergite, annite) are
//!    far from equilibrium: the routes oxidise every Fe++ to goethite as it is
//!    released, and goethite equilibrium with air puts a(Fe++) near 1e-24 at
//!    pH 8 (llnl.dat line 12602 goethite and line 988 Fe+++/Fe++ with O2), so
//!    Q is nil to any precision.
//!  * Secondary phases. The routes already hold the Al of every dissolving
//!    feldspar, mica and clay as kaolinite, so kaolinite precipitation is in
//!    the stoichiometry, and its Al activity (above) is its saturation. Where
//!    silica is below the kaolinite-gibbsite boundary (a(H4SiO4)^2 = K_kao /
//!    K_gib^2, near 3e-5 mol/kg at 16 C) kaolinite's Omega is below 1 and the
//!    existing kaolinite -> gibbsite route (desilication) runs at P&K's rate
//!    times (1 - Omega) and stops at the boundary. Above it kaolinite is the
//!    stable phase (Omega 1: it does not dissolve) and gibbsite is not made.
//!    Not done: the reverse (gibbsite + silica -> kaolinite, `resilication` in
//!    `reaction.rs`) as a flux, for lack of a rate law in the sources and
//!    because it would need a gibbsite route, which `weathers(Gibbsite)` (and
//!    its test) keep out; no sink holds silica from above either (opal or
//!    clay), so at low runoff it climbs past amorphous silica's solubility.
//! The pH loop and everything else is as before; the complexes' share of the
//! alkalinity is reported (`Export::complexed_alk_first`) and not fed back, so
//! the pH stays the carbonate-only one (feeding it back would lower the pH by
//! 0.43 times that share: 0.005 to 0.011 at 1.6 m/yr, 0.025 to 0.047 at 0.4 m/yr,
//! the olivine-free to the olivine rock). What this adds is
//! the one thing the old box lacked: slow runoff lets the solutes build toward
//! saturation, and the (1 - Omega) throttles dissolution then. It does not set
//! the whole of Dessert's law (concentration independent of runoff): the
//! elasticity it leaves is printed by the tests.
//!
//! The column. `weather_column` stacks the box. The runoff enters the top layer
//! and runs down through every layer in turn; each layer is the box above with
//! the water arriving already carrying what the layers above dissolved (the
//! pH solve starts from the inlet's alkalinity, and the ion activities of every
//! (1 - Omega) throttle include the inlet's solutes), so a deep enough column
//! brings the water to saturation and exports runoff x its saturated
//! concentration whatever the runoff: Maher's transport-controlled limit.
//! Each layer's residence time, porosity x thickness / runoff, is the fluid
//! travel time of Maher's Damkohler number Da = tau_f Rd / (phi Ceq); a layer is
//! one well-mixed stage, which for the box's first-order throttle is exactly
//! Maher & Chamberlain's exponential travel-time mean (their SI S10, C = Ceq
//! x / (1 + x) with x the Damkohler number), and a column of many layers tends
//! to their single flowpath (S3, C = Ceq (1 - exp(-x))): the tests check both on
//! a quartz column, where the throttle is first order exactly. Elasticity of
//! the flux with runoff, d ln W / d ln q, is then x / (1 + x) in the mixed form
//! (the paper prints none; derived there): 1 at the thermodynamic limit, 0 on
//! the kinetic plateau. What `weather_column` does not do: with every layer open
//! to CO2 and no silica or cation sink the saturated water is at tens of meq/kg
//! (30 to 120 at 100 to 300 m, the tests print it), against the 0.2 to 0.7 of
//! basalt rivers, so a column deep enough for elasticity near 1 exports 30 to
//! 130 times Dessert's flux; and the column is quasi-steady, as the box.
//! `weather_column_with` adds the missing controls:
//!
//! The deep column (`ColumnModel`). (1) CO2 closure. The layers whose
//! mid-depth is within `SOIL_ZONE_M` of the top are the box's: open, the water
//! re-equilibrating with the soil air at `Setting::p_co2_atm` in each. Below
//! them the water is closed to CO2: it arrives with the dissolved inorganic
//! carbon it left the soil zone with, the weathering reactions turn that CO2
//! into alkalinity and nothing replaces it (a carbonate adds its carbon), and
//! the pH is the one at which the carbon and the alkalinity balance (HCO3- +
//! 2 CO3-- + OH- + H3SiO4- - H+ = the alkalinity the minerals have added), so it
//! climbs as the carbon is used up, past 10 where the alkalinity exceeds it.
//! The rates (P&K at that pH), the saturation of every phase and the
//! complexes all use it. Maher 2010's Table 1 columns are this (saturated, no
//! gas phase, the rain's CO2 the only acid), closed from the top. (2) Sinks.
//! Opal (amorphous silica, LLNL SiO2(am)), smectite (Omega of LLNL Montmor-Ca,
//! `SINK_DISS`; the mass is `phase.rs`'s P&K smectite) and calcite (Omega =
//! a(Ca++) a(CO3--) / Ksp, the free ions of the water with the LLNL carbonate
//! complexes, Davies activities) precipitate wherever the water is over their
//! saturation, at local equilibrium, in the same Gauss-Seidel sweep as the
//! dissolving phases, so the water those see is the water after the sink and a
//! sink pulls the weathering on. The reactions are the table's (`SINKS`):
//! opal's precipitation; calcite's "precipitation from sea ions" (Ca++ + 2
//! HCO3- = calcite + CO2(aq) + H2O, the entry whose carrier is the ledger's
//! alkalinity HCO3-: the water loses 1 carbon and 2 eq of alkalinity per mole);
//! smectite's below. Whole bundles with carried remainders, never more than the
//! layer's solids and the reservoir's dissolved elements can pay for. The book
//! stays exact and charge zero (tests). Two more sinks run in the layers
//! closed to CO2 only (judgment: they are the deep water's; the open layers
//! and `ColumnModel { soil_zone_m: None, sinks: true }` keep the three
//! above, exactly as they were): the Fe-free clay `Phase::MontmorCa`
//! (held at the same LLNL Montmor-Ca as the smectite) and the sodium
//! zeolite `Phase::Analcime` (Omega of LLNL analcime, Al at kaolinite
//! saturation). Each takes its Al from the layer's kaolinite, by the table's
//! "kaolinite: congruent dissolution" run 167 and 12 times per mole, and
//! precipitates by its own table entry (`SINKS` has the bundles, with no
//! goethite, no K-feldspar and no backward oxidation); see `LLNL_ANALCIME`
//! for why that zeolite.
//!
//! Calcite: equilibrium within the step, not a rate. The layer's water is held
//! at Omega 1 of free-ion calcite (a closed layer's carbonate ion is a fixed
//! share of its carbon at the pH, so each mole made takes its carbon and its
//! carbonate ion out together). Why: `deposit.rs`'s Burton & Walter law is for
//! seawater; PWP's backward term (`rate.rs`) has no k4 outside pH 2 to 7.7 and
//! needs a calcite surface that a fresh layer does not have; the dilute-water
//! seeded-growth rates (Reddy & Gaillard 1981, log k -10.62 to -10.28 mol
//! cm^-2 s^-1, order 2) on a calcite surface of 1 % of the layer's grain area
//! hold the water within Omega - 1 = 0.1 of saturation at 1.6 m/yr even if one
//! layer took the calcite of the whole 100 m column (a test prints the
//! arithmetic), and the layer's water is changed every two months, so
//! equilibrium is the same answer within the precision of the rest (Omega - 1
//! of 0.1 is 10 % on the Ca, 0.08 mmol/kg).
//! Secondary calcite goes into the layer as the phase, where its own route
//! dissolves it again if the water arrives under saturation (a later step's
//! undersaturated water; the route uses total molalities, the sink the free
//! ions, so between the two there is a dead band a complex wide where it does
//! neither).
//!
//! Smectite: what was starved, and what is left. The sink took P&K's smectite
//! out of the water in P&K's proportions (K 4 : Ca 50 : Mg 70 : Si 765), so its
//! extent was capped by the scarcest of them, K, which the water holds at
//! K-feldspar's saturation (about 1e-4 of the Ca): the water left at Omega 10^3
//! to 10^5. The saturation is Montmor-Ca's, which has no K, so the cap was the
//! bundle's, not the mineral's. The K of a smectite is not in the water but in
//! the rock, so the bundle takes it from the layer's K-feldspar through the
//! table's own "k-feldspar to kaolinite: weathering by carbonic acid" (4 runs per
//! 2 smectite: 8 K+ made and used, net nil, the 4 kaolinite it leaves paying
//! part of the Al). With K out of the water's budget the cap is gone, and what
//! limits the sink is what it should be, the supply: the layer's kaolinite (the
//! Al, 311 per 2 smectite), goethite (the ferric iron, 106) and K-feldspar (8)
//! (the bundle's `Stoich::sol`), taken as the stock the layer holds
//! plus what its routes make over the step (continuous: the profile the column
//! reports is the water the ledger exports, a test pins it), then Mg and Ca
//! of the water. The 100 m column: the first metre holds the water at Omega 1;
//! in the layers below it goethite binds (P&K's smectite carries 53 Fe per 50
//! Ca and only the iron silicates' weathering in the step makes goethite), and
//! further down, where the feldspars have stopped dissolving, kaolinite does (no Al
//! arrives; the water's Al is held at kaolinite saturation and never enters
//! the book), with the water's Mg all but used (0.0004 mmol/kg). So the water
//! still leaves smectite-supersaturated (Omega 9e3 at 100 m, 10^4 to 10^5 in
//! the 12-layer columns) wherever the supply is short: that is the P&K
//! formula's Fe 53 and Al 315, not an LLNL fault. An Fe-free smectite (LLNL
//! Montmor-Ca, 200 units = Ca33 Mg66 Al334 Si800 O2400 H400) with its own
//! precipitation entry from Ca, Mg, Al(kaolinite) and H4SiO4 is what removes
//! the iron and the backward ferrous oxidation: `phase.rs` and `reaction.rs`
//! now have it (`Phase::MontmorCa`, "montmor-ca: precipitation from aqueous
//! ions") and the closed layers run it as a sink beside this one. It does not
//! close the gap at depth: the water's Mg is used up in the first closed
//! layers (both clays take it, 66 and 70 per formula unit), so at 100 m the
//! water still leaves over Montmor-Ca's saturation (Omega 254) for want of Mg,
//! not of Fe or Al.
//!
//! What the controls do, 1 m layers of the fresh rock at 16 C under soil air at
//! 10^-2 atm (Maher 2010's soil value), 1.6 m/yr: open column 100 m 51 meq/kg,
//! flux 52 times Dessert's law, runoff elasticity (0.4 to 4 m/yr) 0.21, d ln
//! F/dT 0.050; closure and the opal and K-starved smectite sinks 7.0 meq/kg, 7.2
//! times, 0.53, 0.018; with the calcite sink and the K fix 3.4 meq/kg, 3.7
//! times, 0.68, 0.017 (10 m: 1.6, 1.7 times, 0.28, 0.048; 30 m: 3.0, 3.3 times,
//! 0.71, 0.013). No depth is both river-like (0.2 to 0.7 meq/kg) and elastic
//! (Dessert's 1) with Dessert's temperature exponent (0.055 to 0.068): the
//! 1 m box has 0.8 meq/kg and elasticity 0.13, a column of 10 m 1.6 and 0.28, a
//! deep one 3 to 4 and about 0.7 (a shallower soil zone trades one for the
//! other: a 30 m column at 0.5 m of soil zone, the rain's carbon only, has 2.6
//! meq/kg and elasticity 0.88, at 1 m 2.8 and 0.79, at 5 m 3.7 and 0.45; the
//! test prints it), and its temperature exponent falls under Dessert's span
//! (the saturated water is at Maher's thermodynamic limit, where temperature
//! barely moves it). What was left in the deep water at 100 m before the
//! analcime and Fe-free clay sinks, from the export: Na+ 1.8 mmol/kg (albite's,
//! with nothing to take it out), Ca++ 0.8 mmol/kg (the calcite equilibrium at
//! the pH, the carbon used up to 0.01 mmol/kg), Mg nearly nil (the smectite
//! has it), and alkalinity carried by H3SiO4- and OH- at pH 10.7 rather than
//! by bicarbonate. With the two sinks (`DEEP`, 1.6 m/yr, 10^-2 atm): Na+ 0.88
//! mmol/kg at 10 m and 0.30 at 30 to 300 m (analcime holds it at its
//! saturation to 30 m, and where its kaolinite gives out, at 100 m and below,
//! over it: Omega 1.9 and 4.8), the silica 2.0 mmol/kg at 100 m (was 3.8), and
//! the concentration where it was: 1.0, 3.0, 3.3 and 4.2 meq/kg at 10, 30, 100
//! and 300 m (was 1.6, 3.0, 3.4, 4.3), 1.1, 3.0, 3.4 and 4.3 times Dessert's
//! flux (was 1.7, 3.3, 3.7, 4.7), runoff elasticity 0.39, 0.62, 0.70 and 0.54
//! (was 0.28, 0.71, 0.68, 0.54) and d ln F/dT 0.029, 0.015, -0.007 and 0.015
//! (was 0.048, 0.013, 0.017, 0.032): still no depth with all three of
//! Dessert's. What the cations Na+ used to carry moved
//! onto Ca++ (1.5 mmol/kg at 100 m, was 0.8): the carbon is used up
//! (0.005 mmol/kg), calcite's saturation then leaves the calcium unbound, and
//! with the silica lower the alkalinity is carried by OH- at pH 11.4 (was
//! 10.7). The test prints it. The ledger writes the alkalinity as
//! HCO3- (reaction.rs' carrier) in the closed layers too, so `Export::load`
//! HCO3- there is alkalinity, which exceeds the water's carbon where it is
//! carried as CO3--, OH- and H3SiO4-; the pH, the rates and the saturation use
//! the proper speciation, and the element book is exact either way.
//! `weather_column` is `ColumnModel::OPEN`: the earlier column, unchanged to
//! the bit, which the older tests pin (one layer is the box; a layer with
//! nothing in it passes the water on).
//!
//! Glass (`ColumnModel::glass`, on in `DEEP`). A layer's `Glass` is a whole-mole
//! element vector with no formula, so no table reaction holds it and `apply`
//! refuses it; it has its own balance (`glass_piece`, `apply_glass`). It
//! dissolves by Gislason & Oelkers' law per geometric surface, the layer's grains
//! as spheres over the glass's volume at `quench.rs`'s 2.8 g/cm3 (`glass_area_m2`;
//! geometric because the law's rates are, and the minerals' areas here are), at
//! the activity-pH of the water and the Al the box already holds the water at
//! (the lower of gibbsite's and kaolinite's saturation, so the glass feels the
//! silica: faster as it rises, since less Al then inhibits it). It is solved with
//! the others, as one more group in the sweeps (its own rate is the fixed point
//! of rate, silica, Al, rate, taken against the silica everything else makes
//! before the opal sink takes its share, and no more silica than opal's
//! saturation where the sink is on). The release is congruent: the glass's Si,
//! Al, Fe, Mn, Mg, Ca, Na and K leave it in its own proportions, in whole moles,
//! Mg, Ca, Na, K and Mn as the cations and Si as silicic acid, each cation
//! taking its charge of H+ from the water (which carbonic acid closes: the CO2
//! the rock consumes), and what the water cannot hold goes where the feldspars'
//! Al and the iron silicates' Fe go, kaolinite (with Si, two per two Al) and
//! goethite (ferrous iron oxidised by O2); the secondary phases the column
//! precipitates (opal, smectite, calcite, Montmor-Ca, analcime) then take what
//! saturates from that water, and kaolinite and goethite the glass made pay for
//! their bundles. Ti, P and every volatile stay in the glass (as ilmenite and
//! apatite stay in a layer). The book is exact: a piece is a few whole moles
//! trimmed (never more than 3 of an element) so every coefficient of its
//! balanced reaction is an integer, and what is trimmed dissolves in a later
//! step. A glass with fewer oxygens than its cations' oxides need is not an
//! oxide glass and is left alone. In `OPEN` (and `weather`) the glass is left
//! alone, as it always was.
//!
//! The glass's saturation brake (11-27, `glass-saturation.md`). Gislason &
//! Oelkers' rate is the far-from-equilibrium one; the glass's own solubility is
//! Aradottir et al. 2013's eq. 4, the same rate times (1 - Q/K) of the glass's
//! own reaction, SiAl0.36Fe0.19Mg0.28Ca0.26Na0.08K0.008O3.31 + 1.188 H+ + ... =
//! SiO2(aq) + 0.36 Al(OH)4- + 0.19 Fe++ + 0.28 Mg++ + 0.26 Ca++ + 0.08 Na+ +
//! 0.008 K+ (Aradottir et al. 2012a Table 3, `rate.rs`), with K from their
//! Table 7 (an oxide-mixture ESTIMATE, log K 6.5 at 3 C, 4.8 at 34 C). Q is
//! taken from the water's own activities (`Ctx::glass_log_q_over_k`): Na, K, Ca,
//! Mg and Si as the speciation `water` gives them (Davies coefficients, the LLNL
//! complexes), the Al as Al(OH)4- (the Al+++ the box already holds the water at,
//! gibbsite's or kaolinite's, times LLNL's AlO2- constant over a_H^4), the iron
//! at `GLASS_FE_FREE_MOL_KG` (the book does not carry Fe(II)). The glass's own
//! output is in the water it feels, so its rate is the fixed point of rate,
//! silica, cations, Q and rate (iterated from none as before, bisected if the
//! falling brake makes the map a poor contraction near saturation). Above
//! saturation the factor is zero: the equation goes negative there
//! (precipitation) and nothing here makes glass. The mass book does not change:
//! the brake only slows the congruent pieces. Which law: the whole-glass
//! affinity, not a silica-only one (the sources file prints both and why); its K
//! is the printed Table 7, which carries a slip (Table 4's Al2O3 row is 33 log
//! units off LLNL's aluminate, 6.02 in log K_glass, so the printed K is the
//! strong-brake end; `rate__tests` prints it).
//!
//! What it does (printed by `weather__tests`, `glass_brake_*`). Natural basalt
//! water is nowhere near it: the cold springs of NE Iceland (Gislason & Rettig
//! 1986) sit at log Q/K -5.0 to -5.4 (3 to 4 C, pH 9.15 to 9.45; -2.3 at 34 C,
//! pH 10.23) and the 15-layer DEEP column's layers 3.5 to 7 decades under, so
//! the factor is 1 to a few parts in 10^4 there. It binds where the water is at
//! pH 12 and 10 meq/kg or more: a column of 0.2 m glass layers closed to CO2
//! from the top at 5 C and 0.5 m/yr runs the unbraked glass to the glass's own
//! solubility (log Q/K +0.86 in the bottom layer, where eq. 4 would be negative);
//! braked it dissolves 4 % of the glass instead of 21.5 % and leaves 35 meq/kg
//! instead of 220. It does not hold a natural pH or load: that water leaves its
//! first 0.2 m at pH 12.6, and 2.4 m of 64 um glass at 22 C leaves pH 12.1 at
//! 0.5 to 5 m/yr and 11.9 at 500 m/yr (nine hours), against pH 9 to 9.5 for pure
//! water through glass (Galeczka et al. 2014, as Lu et al. 2024 print it) and
//! 0.7 to 1.4 meq/kg for the springs. The load of a glassy layer's water is set
//! by the rate and the sinks, not by the glass's solubility. (Closed layers'
//! pH is the solver's, bounded at 13: the run above sits on that bound.) The
//! seed-22 tube's water, pH 9.84 with Na 30 mmol/kg before its evaporation, is 3
//! to 4 decades under the glass's solubility too (log Q/K -4.1 before the
//! evaporation, -3.1 after): the brake does not touch it. Its pH is real (young
//! cold basalt water runs 9.0 to 9.45; 10.2 at 34 C); its load is 30 to 100
//! times a spring's.
//!
//! Feldspathoids (R1 of the water-in-the-rock design, 11-27; `norm::norm_moles_with`, behind `island::Settings::feldspathoids` and
//! `realm::Settings::feldspathoids`, off). A silica-deficient melt's nepheline is a mineral, `Phase::Nepheline`, not glass, so it is weathered
//! by ITS law and constant: the rate is P&K's Nepheline row (Table 18, `rate.rs`: acid log k -2.73, neutral -8.56, base -10.76, n -0.2) per
//! geometric surface of the phase's grains as every crystal's; its saturation is LLNL's nepheline, NaAlSiO4 + 4 H+ = Al+++ + Na+ + SiO2 + 2 H2O
//! (`LLNL_NEPHELINE`: llnl.dat lines 14227-14233, from the same file and the same `-analytic` line as the feldspars'), with the Al the box
//! already holds the water at, so that with kaolinite holding the Al log Omega = pH + log a(Na+) + (log K_kaolinite) / 2 - log K_nepheline
//! (silica drops out: the water's silica is the kaolinite's and the nepheline's own); and it weathers to kaolinite by the table's
//! "nepheline to kaolinite: weathering by carbonic acid" (2 NaAlSiO4 + 2 CO2 + 3 H2O = kaolinite + 2 Na+ + 2 HCO3-: NaAlSiO4's Si : Al of 1 : 1
//! is kaolinite's, so no silicic acid leaves), through the sinks' same pool (the kaolinite it makes pays the analcime and Montmor-Ca sinks).
//! LEUCITE is placed by the norm and has a phase, a molar volume and a P&K row (Table 18) but NO ROUTE: its saturation needs a log K(T) and
//! llnl.dat (the source of every constant above) has no leucite (no entry of that name, nor of its composition KAlSi2O6). So a layer's leucite
//! sits INERT in the box (as every phase without a route always did) until a constant is read; nothing here weathers it as "far from
//! equilibrium" (`Sat::Far`) to stand in for one. Kaliophilite (KAlSiO4) is not placed by the norm (no phase), and what the norm leaves in
//! the remainder (acmite, the metasilicates, any silica-deficient rest) is glass as ever.
//!
//! The rock front (R2, "rock is not soil"). `ColumnModel::front` (default None: the column exactly as it was, every number bit for bit)
//! stops the column weathering a lava pile as a soil. The kinetic column gives the water every face of every 1 mm grain (4128 m2 per m3 of the
//! seed 22 slab) at the laboratory's fresh rate. In COHERENT rock the water touches joints, vesicle walls and rubble, and the reaction goes
//! inward behind a rind (Sak et al. 2004 and 2018, Navarre-Sitchler et al. 2009, `source notes: rock-water-access.md` A and B). With a
//! `Front { wetted_m2_m3, speed_m_yr }` a layer of coherent rock can lose, in a step of dt years, at most the share
//! `min(1, wetted_m2_m3 x speed_m_yr x dt)` of each primary phase and of its glass, of what the layer holds at the step's start (the rind
//! consumes every primary phase alike: the plagioclase and the augite are both gone across the front, Navarre-Sitchler et al. 2009 Sect. 4.1);
//! within that cap the column's own kinetics, affinities and sinks decide as before (the cap is `Active::cap` / `GlassAct::cap_si`, which the continuous
//! solve reads where it read what the layer holds, `a.n` / `n_si`: so the (1 - Omega) throttles, the glass's brake and the Gauss-Seidel sweeps all
//! see it, and what reaches the whole-mole ledger is the same reactions on fewer moles: the book stays exact). Coherent rock is a layer whose `Origin` is
//! `Erupted`, `Intruded` or `Metamorphosed` (igneous or metamorphic); every other origin (`Quenched` pillows and hyaloclastite, `Clastic`,
//! `Precipitated`, `Evaporated`, `Biogenic`, `Altered`, `Residual` soils) is untouched in v1, and so are the phases that are not the rock's own
//! primary minerals: the carbonates (their own Omega holds them) and kaolinite (the layer's own weathering product, which lives behind the
//! front in the rind). `weather`, the single box, has no front.
//!
//! The speed is `front_speed_m_yr(T)`: 0.18 mm per kyr at 23 C (Sak et al. 2018 p. 27, read: the Guadeloupe clasts, "0.18 mm kyr-1" at MAP 3400 mm,
//! MAT 23 C; `rock-water-access.md` A2), an Arrhenius law at 50 kJ/mol (Sak et al. 2004, ABSTRACT ONLY: "apparent activation energy of about 50 kJ mol-1" for
//! basalt rind formation rates in the literature). No rain term in v1 (inside a pile the water is there or it is not). The wetted surface of a
//! lava flow is `Front::pahoehoe` (the joints of a 0.5 m column, both walls, Goehring & Morris 2008 Eq. 16) and `Front::aa` (the same joints
//! and the clinker, 39 % of the flow in 10 cm pieces: Wentworth & Macdonald 1953 p. 61). NOT modelled: a front that slows with the rind's
//! thickness on flat joint walls (parabolic, Lebedeva et al. 2015); joints sealed by their own secondary minerals (Lindberg 1989, via USGS:
//! "77 to >99% filled", SECONDARY); the cold dry sites' much slower rinds (Colman & Pierce 1981: precipitation dominates), which the
//! benchmarks print against the law and the law runs fast on; any rock but lava.
//!
//! The sinks' quantum (the defect hunt of 11-27, `ColumnModel::hold`, default off). The sinks precipitate WHOLE bundles of formula units, and a smectite
//! bundle is 2 units that take 100 Ca, 140 Mg and 884 Si from the water and 311 kaolinite from the layer (Montmor-Ca's: 33 Ca, 66 Mg, 466 Si; analcime's: 24 Na, 27 Si; `sink_stoich`), while the water of a step leaves
//! with the step: the reservoir carries nothing across steps. A bundle is therefore paid out of ONE step's release, and a step makes floor(release / bundle)
//! of them, not the release / bundle the continuous solve asked for; the whole part of a carried remainder is dropped (`acc.fract()`), the fraction goes out
//! in the water. In a layer whose step releases a few bundles (seed 22's 135 m slab with the rock front on: 1.89 bundles of Mg at the harness's step of five
//! transits, the nepheline slab's 2.00) the water jumps with the step wherever the release crosses a whole number: the glass slab's 2000 yr cations are 0.4505,
//! 0.3789, 0.3252 meq/kg at a quarter, one and four times the step, the nepheline slab (no glass in the box) 0.4553, 0.3270, 0.3270 and, made 0.93 of its
//! size, 0.3783 and 0.3270 at one and four steps: it is the size of the step's release against the bundle, not the glass. Scaled by 100 (moles and area
//! together, the water per kg the same) every step gives 0.3230. With `hold` the part of a bundle the continuous solve took out of the water and no whole
//! bundle has yet made (the carried remainder, up to `HOLD_CAP`) is KEPT in the reservoir, as the ions and the bicarbonate that balances them, instead of
//! being exported: the water leaves with the composition the continuous solve gave it, and the next step's bundle is paid out of what was kept
//! (`hold_target`, `hold_adjust`). The element book stays exact (what is kept is in `Export::unspent`), the export stays neutral, and with the switch off no
//! line of it runs.
//!
//! The air in the rock (R3, `ColumnModel::gas`, default None: the column exactly as it was, every number bit for bit). The column is open to the
//! surface's air down to `SOIL_ZONE_M` (a judgment) and closed below, so seed 22's lava water sits at pH 10.8 with almost no carbon, where the springs
//! of young basalt carry 0.3 to 0.96 mmol/kg of carbonate at pH 7.2 to 9.45. With `Gas` the rock above the water table has its own air (a source
//! of its own: `source notes: vadose-gas.md`). Each unsaturated layer holds CO2 at its own pressure p_k and its water is OPEN to it (the way a
//! layer above the soil zone is open to the surface's air: `Ctx::p_co2`, in `p_eff`, `lg_hco3`, the pH solve and the CO2 the water leaves with);
//! the layers under the water table (`Gas::table_depth_m`) are closed, as `soil_zone_m` closes them, and `soil_zone_m` decides nothing with the gas on.
//! THE TRANSPORT, steady: the flow of CO2 down through a layer's top is what that layer and every layer below it take up from their gas (per m2 and
//! year, `GasReport::take_mol_m2_yr`: the dissolved carbon the water gains in the layer less the carbon its own reactions add or the sinks take);
//! the concentration c = p / (R T) falls across a layer by (the flow through its top less half its own uptake) x thickness / D, and a layer's own gas
//! is at its mid-point; never under a floor. THE DIFFUSIVITY of a layer is Millington & Quirk's D0 theta_a^(10/3) / phi^2 on the air's share of the
//! layer's pores, D0 the free-air CO2 diffusivity (`co2_air_diffusivity_m2_s`), PLUS a pumped term proportional to the rock's air permeability
//! (`pumped_diffusivity_m2_s`: Vold 1997's barometric pumping of fractured rock). A layer with none of either is sealed to the gas: closed, and the
//! layers below it. THE SOLVE: the pressures start at the surface's, a column run on a clone reads each layer's uptake from its gas, the transport
//! sets the new pressures, an Anderson-accelerated damped iteration repeats until the largest change is under `GAS_TOL`, at most `GAS_TURNS_MAX`
//! turns (an unmet solve is counted in `Export::conv.gas_unmet`), then one run on the real column at the answer. The element book is exact by
//! construction: the pressure only sets the species equilibrium and the CO2 dissolved in the water that leaves, and every reaction is the whole-mole
//! `apply` it always was. No life: the only CO2 is the air's (no respiration).
//!
//! Slicing (the defect hunt of 11-28, `ColumnModel::pool_debt`, default off). The water that leaves a column depends on how many layers the same rock is cut into,
//! for two honest reasons and one defect. (1) A string of boxes is not one box, and the string is the physics: the water meets fresh conditions layer after layer
//! (plug flow), while a lone box evaluates every rate at the exit's composition (Maher & Chamberlain's mixed and piston forms above: a layer "should be cut into
//! slices no thicker than the distance its water takes to load"). A cap is linear in thickness, so a front-capped dissolution with no throttle and no sink gives
//! the same water for any slicing (seed 22's glass alone: Na and the load the same to 5 digits from 1 to 144 layers, its dissolved silica not: the Al is booked
//! as kaolinite where the water holds the silica and as gibbsite where it does not). The primary phases' (1 - Omega) throttles bind at the exit of a thick layer
//! (the 135 m slab, no sink: diopside dissolves in layers of 15 m and thinner and not at all in 34 m ones, the load is 14 % higher cut thin) and the Al a sink
//! needs is its own layer's kaolinite (solids do not travel with the water), so the kaolinite the top layers make before any sink is saturated serves no sink
//! below them, where a lone box pools it. The exit water converges as the layers thin to a fraction of the loading distance (6 to 9 m here, to the first
//! sink's saturation): a quarter of it holds every solute but K within 2 % of the limit. (2) A DEFECT, cured by the switch: the continuous solve lets a sink spend the layer's whole pool stock (kaolinite,
//! goethite, K-feldspar: `Ctx::pool_cap`) in every step, though what it took of the stock in earlier steps and no whole bundle has booked yet (the carried
//! remainder) has not left it. A layer whose stock is under a bundle (311 kaolinite for a smectite bundle) spends the same Al again and again: its water leaves
//! the continuous solve as if the clay had formed, the bookkeeping cannot pay, and the part of the remainder over `HOLD_CAP` goes out in the exit water (the 100 m2
//! slab in 18 layers: the continuous solve takes 197.9 mol of smectite, 136 are made, 32.5 owed, 29.4 never booked; Si 0.079 mmol/kg in the continuous water, 0.120 in the
//! exit's; with the footprint 1000 times larger the pool binds and both are 0.118; thinner layers make it worse and, uncured, the curve never converges). With
//! `pool_debt` the stock the continuous solve spends is the layer's less its sinks' owed bundles, plus what its routes and glass owe it (their carried remainders),
//! and a glass piece with an odd Al is cut one Si thinner so that its Al is whole kaolinite (an odd Al was a gibbsite, half a kaolinite short of what the solve
//! counted). Every layer then has nothing lost and nothing blocked by the pool (the continuous solve's 160 mol against 161 at 1000 times the footprint).
//! (3) NOT cured: a thin layer of a 100 m2 slab moves a few moles a step, and the whole moles' remainders at the end of the run (up to a mole per route and layer)
//! leave the ledger's exit water short of the continuous solve's by a few percent (288 layers: Si -5 %, Na -1 %), and the book's carbon high by 10 to 17 % at some counts
//! (not traced); the footprint is a free number of a column per m2, and 10 times larger has them under 1.6 % (the carbon excepted).
//!
//! Not modelled, and why: the glass's alteration layer and the passivation it
//! gives (Techer et al. 2001, Gin et al. 2015: what holds closed glass far under
//! its own solubility in the lab; no rate law read for it here);
//! the glass's Ti, P, S, Cl, F, H and carbon (they stay); ilmenite (its weathering would put Ti in solution and no TiO2 phase exists
//! to take it back, so Ti stays in the layer, which is also what every
//! measured profile shows: Ti is the most conservative major element);
//! phases without a molar volume (opal, smectite, illite, organic: no grain
//! area) or without a P&K row (apatite, sylvite, pyrite); the oxyhydroxides
//! gibbsite, goethite and hematite (end products, left in the layer: Nesbitt
//! & Wilson 1992 find Al and Fe effectively conserved except under extreme
//! weathering; gibbsite's K is used above, for the Al activity, but dissolving
//! it is still not a route).
//!
//! THE AIR WITHOUT OXYGEN (12-04, `ColumnModel::anoxic`, off by default: off, every number above bit for bit). Everything above weathers under an air
//! that holds O2: the routes oxidise every Fe++ to goethite as it is released. A world before life has no O2 in its air (climate.rs: N2, the noble
//! gases, CO2), and its soils are not that. The record (`source notes: anoxic-weathering.md`): Rye & Holland 1998 (Am. J. Sci. 298: 621-672,
//! full text) "Every definitely identified pre-2.44 Ga paleosol suffered significant Fe loss during weathering" (p. 621), the rule being that "if
//! carbon dioxide is supplied much more rapidly than oxygen, then Fe2+ will remain in the ferrous state ... Fe2+ will behave like Mg. The ΣFe/Al
//! ratios will be low in the top portion of the soil and can be high in the lower portion of the soil if Fe is reprecipitated there as a
//! constituent of one or more soil minerals" (p. 650): Mt Roe lost "essentially all Fe" from its upper parts, Hokkalampi about 40 and 50 % in two
//! cores, the Hekpoort section BB8 kept 0.58 of its iron (Yang & Holland 2003, Table 5), against 0.90 for a modern laterite. The air's O2 then:
//! under 1e-5 PAL to keep the sulphur MIF (Pavlov & Kasting 2002, abstract; Zahnle et al. 2006: 1e-5 PAL is 2 ppmv), 4e-9 bar in Claire et
//! al. 2006's Archean (eq. 23); with the rocks' own demand ratio R_c (O2 over CO2 needed, Rye & Holland p. 650) at 0.007 to 0.08, any such
//! air is a ferrous one by orders of magnitude, so the box takes it as none. With the switch:
//!  * the ferrous silicates (fayalite, ferrosilite, hedenbergite) dissolve congruently, Fe++ to the water; annite gives its Fe++ with its Al held as
//!    kaolinite (as before); magnetite gives its one ferrous iron and keeps its two ferric as goethite (Fe3O4 + 2 H+ = Fe++ + 2 FeOOH); the glass's
//!    Fe(II) goes to the water as Mg's does, its Fe(III) to goethite (`route_bundle`, `glass_piece_with`). No reaction takes or gives O2;
//!  * Fe++ is the sixth tracked ion (`I_FE`) with its LLNL complexes (FeHCO3+, FeCO3(aq), FeOH+, `Ctx::water`), so the ferrous silicates feel
//!    their own LLNL saturation (`D_FAYALITE` ...: they were `Sat::Far` because goethite held a(Fe++) at 1e-24), magnetite that of its route
//!    (`D_MAGNETITE`, log K 9.40 at 25 C: at pH 8 and a few 1e-6 mol/kg Fe++ it is past it and stays, as detrital magnetite does), and the
//!    glass's Q its real Fe++;
//!  * siderite precipitates at its LLNL solubility product wherever the water is over it, open layer or closed, as calcite does (`S_SIDERITE`;
//!    the two share a closed layer's carbon); the P&K smectite takes its 16 Fe++ from the water instead of from goethite by the oxidation run
//!    backwards (`SINKS_ANOXIC`), so it forms only where ferric iron (magnetite's goethite) is there to pay its 90 ferric iron;
//!  * greenalite (Fe3Si2O5(OH)4, `Phase::Greenalite`, ANOXIC v2), the Fe(II) sheet silicate Rye, Kuo & Holland 1995 (abstract) found the
//!    paleosols' iron reprecipitated as "rather than as iron carbonate", is a sink at LLNL's saturation (`S_GREENALITE`, `GREENALITE_K`), held
//!    against siderite by the water's own Fe++, H4SiO4 and pH: with both at saturation the crossover is pCO2* = Ksp/(K_H K1 K2) times
//!    (a(H4SiO4)^2/K)^(1/3), 10^-1.78 atm at amorphous silica's saturation at 25 C, under Rye et al.'s 10^-1.4 and at Rye & Holland 2000's
//!    2e-2 (test `the_soils_ferrous_phase_turns_from_greenalite_to_siderite_at_rye_and_hollands_co2`). Minnesotaite (`Phase::FeTalc`, LLNL)
//!    is more stable still but a late diagenetic product of greenalite (Tosca & Tutolo 2023: "a demonstrably secondary mineral"), so it is
//!    reported (`Export::fe_first`), not a sink. Fe-smectite (the reprecipitated mineral of Rye & Holland p. 651) is the P&K smectite's ferrous
//!    part at best: no read source gives its solubility (`anoxic2-fe-silicates.md`, NOT OBTAINED).
//!  * the two ferrous sinks give back (`ferrous_sink`): where the layer's water is under siderite's or greenalite's saturation it dissolves the
//!    layer's own to it (or all of it), at the same local equilibrium they precipitate at; every other sink still only grows. Without it the
//!    first Fe-rich water's siderite stayed in the top layer for a million years of rain (top Fe/Fe0 0.57 at 1 Myr); with it the top 9 m of
//!    the Kilauea column keep 0.26-0.32 of their iron at 1 Myr (the ferric iron of the magnetite, as goethite, and the smectite's), the
//!    greenalite front below them (`anoxic_column_profile_dump`).
//! Not done: photo-oxidation of Fe++ by UV in the surface sea (it is the sea's, not the soil's, and Konhauser et al. 2007, EPSL 258: 87-100,
//! full text, find mineral precipitation removes Fe(II) "irrespective of UV exposure", p. 97); any Fe(III) a lifeless world makes would have to
//! book its H2 (2 Fe++ + 2 H+ + hv = 2 Fe+++ + H2, their eq. 1).

use super::ground::DepthLaw;
use super::layer::{Glass, Layer, LayerError, Origin};
use super::oxide::aw;
use super::phase::{atomic_weight, formula, molar_volume, Phase};
use super::quench::{glass_mass_g, GLASS_DENSITY_G_CM3};
use super::rate::{log_k_basalt_glass, log_q_basalt_glass_logs, pk_rate_unit_pq, Mineral, R_GAS};
use super::reaction::{apply, by_name, Aq, Reaction, ReactionError, Species, N_AQ};
use crate::world::matter::{El, ELS, N_EL};
use libm::{exp, exp2, log, log10, pow, sqrt};

const LN10: f64 = std::f64::consts::LN_10;

// ---------------------------------------------------------------------------
// Freshwater equilibria
// ---------------------------------------------------------------------------

/// PHREEQC's six-term analytic expression (manual p. 200, `-analytic A1..A6`):
/// log10 K = A1 + A2 T + A3 / T + A4 log10 T + A5 / T^2 + A6 T^2.
pub(crate) fn analytic(t_k: f64, a: &[f64; 6]) -> f64 {
    a[0] + a[1] * t_k + a[2] / t_k + a[3] * log10(t_k) + a[4] / (t_k * t_k) + a[5] * t_k * t_k
}

/// WATEQ4F entry 137, CO2(g) + H2O = H2CO3* (Henry), `freshwater-carbonate.md`
/// A1: 108.3865 + 0.01985076 T - 6919.53 / T - 40.45154 log10 T + 669365 / T^2
/// (the sign of the last term resolved there as +). K_H in mol kg^-1 atm^-1.
const HENRY: [f64; 6] = [108.3865, 0.01985076, -6919.53, -40.45154, 669365.0, 0.0];
/// Entry 35, HCO3- + H+ = H2CO3* (log K = pK1 as a number; the file notes it).
const K1_ASSOC: [f64; 6] = [356.3094, 0.06091964, -21834.37, -126.8339, 1684915.0, 0.0];
/// Entry 68, H+ + CO3-- = HCO3- (log K = pK2 as a number).
const K2_ASSOC: [f64; 6] = [107.8871, 0.03252849, -5151.79, -38.92561, 563713.9, 0.0];
/// Entry 152, H2O = H+ + OH- (WATEQ4F's Kw, not phreeqc.dat's refit).
const KW: [f64; 6] = [-283.971, -0.05069842, 13323.0, 102.24447, -1.119669e6, 0.0];
/// Entry 12, CaCO3 (calcite) = Ca++ + CO3--, valid 0-90 C.
const KSP_CALCITE: [f64; 6] = [-171.9065, -0.077993, 2839.319, 71.595, 0.0, 0.0];
/// Entry 21, aragonite.
const KSP_ARAGONITE: [f64; 6] = [-171.9773, -0.077993, 2903.293, 71.595, 0.0, 0.0];
/// phreeqc.dat dolomite, CaMg(CO3)2 = Ca++ + Mg++ + 2 CO3--: `-analytic
/// 31.283 -0.0898 -6438` (25 C log K -17.09 printed; 25-175 C per the file).
const KSP_DOLOMITE: [f64; 6] = [31.283, -0.0898, -6438.0, 0.0, 0.0, 0.0];

/// log10 of Henry's constant of CO2, mol kg^-1 atm^-1 (-1.4679 at 25 C).
pub fn log_k_henry(t_k: f64) -> f64 {
    analytic(t_k, &HENRY)
}

/// pK1 of carbonic acid, -log10([H+][HCO3-]/[H2CO3*]) (6.3519 at 25 C).
pub fn pk1(t_k: f64) -> f64 {
    analytic(t_k, &K1_ASSOC)
}

/// pK2, -log10([H+][CO3--]/[HCO3-]) (10.3289 at 25 C).
pub fn pk2(t_k: f64) -> f64 {
    analytic(t_k, &K2_ASSOC)
}

/// log10 Kw (-13.9995 at 25 C).
pub fn log_kw(t_k: f64) -> f64 {
    analytic(t_k, &KW)
}

/// log10 Ksp of calcite (-8.4798 at 25 C).
pub fn log_ksp_calcite(t_k: f64) -> f64 {
    analytic(t_k, &KSP_CALCITE)
}

/// log10 Ksp of aragonite (-8.3361 at 25 C).
pub fn log_ksp_aragonite(t_k: f64) -> f64 {
    analytic(t_k, &KSP_ARAGONITE)
}

/// log10 Ksp of dolomite (-17.084 at 25 C from the printed expression; the
/// file prints -17.09).
pub fn log_ksp_dolomite(t_k: f64) -> f64 {
    analytic(t_k, &KSP_DOLOMITE)
}

/// log10 K(T) of the LLNL Montmor-Ca dissolution (`LLNL_MONTMOR_CA`: 2.4952 at
/// 25 C), the saturation the column's smectite sinks are held at. Exported
/// (with `log_k_analcime`) for `quench.rs`'s pore precipitation, which holds
/// its clay and zeolite at the same two constants; nothing in this file uses it.
pub fn log_k_montmor_ca(t_k: f64) -> f64 {
    analytic(t_k, &LLNL_MONTMOR_CA)
}

/// log10 K(T) of the LLNL analcime dissolution (`LLNL_ANALCIME`: 6.1396 at
/// 25 C), the saturation of the column's sodium-zeolite sink; see
/// `log_k_montmor_ca`.
pub fn log_k_analcime(t_k: f64) -> f64 {
    analytic(t_k, &LLNL_ANALCIME)
}

/// log10 Ksp of siderite, a(Fe++) a(CO3--) at saturation: LLNL's siderite (FeCO3 + H+ = Fe++ + HCO3-) plus its HCO3- = CO3-- + H+, both
/// `-analytic` (-10.57 at 25 C; the printed log_k give -10.52); the siderite sink's saturation under an air without O2 (`ColumnModel::anoxic`).
pub fn log_ksp_siderite(t_k: f64) -> f64 {
    analytic(t_k, &LLNL_SIDERITE) + analytic(t_k, &LLNL_HCO3_CO3)
}

/// log10 K(T) of the greenalite sink's dissolution, Fe3Si2O5(OH)4 + 6 H+ = 3 Fe++ + 2 H4SiO4 + H2O (`GREENALITE_K`): the soils' sink and the
/// anoxic sea's (`realm.rs` THE IRON SEA).
pub fn log_k_greenalite(t_k: f64) -> f64 {
    analytic(t_k, &GREENALITE_K)
}

/// log10 K(T) of the amorphous greenalite precursor (the anoxic sea's sink, `realm.rs` THE IRON SEA): `GREENALITE_PRECURSOR_LOG_K_25` at
/// 25 C, carried to other temperatures by LLNL greenalite's own fit (its van't Hoff slope, -165.3 kJ/mol).
// judgment: Sevgen et al. measured at 25 C only; the precursor's enthalpy is taken as the crystal's.
pub fn log_k_greenalite_precursor(t_k: f64) -> f64 {
    GREENALITE_PRECURSOR_LOG_K_25 + analytic(t_k, &LLNL_GREENALITE) - analytic(298.15, &LLNL_GREENALITE)
}

/// log10 K(T) of minnesotaite's dissolution, Fe3Si4O10(OH)2 + 6 H+ = 3 Fe++ + 4 H4SiO4 - 4 H2O (`LLNL_MINNESOTAITE`; `Phase::FeTalc`).
pub fn log_k_minnesotaite(t_k: f64) -> f64 {
    analytic(t_k, &LLNL_MINNESOTAITE)
}

/// log10 K(T) of amorphous silica, SiO2(am) = SiO2(aq) (`LLNL_SIO2_AM`): the opal sink's and the anoxic sea's chert.
pub fn log_k_sio2_am(t_k: f64) -> f64 {
    analytic(t_k, &LLNL_SIO2_AM)
}

/// The LLNL Fe++ complexes' log K, held at 25 C (`LLNL_FEHCO3_LOGK`, `LLNL_FECO3_LOGK`, `LLNL_FEOH_LOGK`): HCO3- + Fe++ = FeHCO3+,
/// HCO3- + Fe++ = FeCO3 + H+, H2O + Fe++ = FeOH+ + H+.
pub fn log_k_fe_complexes() -> [f64; 3] {
    [LLNL_FEHCO3_LOGK, LLNL_FECO3_LOGK, LLNL_FEOH_LOGK]
}

/// ANOXIC v4: log10 Ksp(T) of rhodochrosite, MnCO3 = Mn++ + CO3-- (the anoxic sea's Mn carbonate, `realm.rs` THE IRON SEA v4): LLNL's
/// dissolution to HCO3- (`LLNL_RHODOCHROSITE`) with HCO3- = CO3-- + H+ (`LLNL_HCO3_CO3`), as `log_ksp_siderite`.
pub fn log_ksp_rhodochrosite(t_k: f64) -> f64 {
    analytic(t_k, &LLNL_RHODOCHROSITE) + analytic(t_k, &LLNL_HCO3_CO3)
}

/// ANOXIC v4: the LLNL Mn++ complexes' log K, held at 25 C (`LLNL_MNHCO3_LOGK`, `LLNL_MNCO3_LOGK`, `LLNL_MNOH_LOGK`): HCO3- + Mn++ = MnHCO3+,
/// HCO3- + Mn++ = MnCO3(aq) + H+, H2O + Mn++ = MnOH+ + H+, in the order of `log_k_fe_complexes`.
pub fn log_k_mn_complexes() -> [f64; 3] {
    [LLNL_MNHCO3_LOGK, LLNL_MNCO3_LOGK, LLNL_MNOH_LOGK]
}

// ---------------------------------------------------------------------------
// LLNL silicate and complex constants
// ---------------------------------------------------------------------------
//
// All from `phreeqc3_master_llnl.dat` (module doc). Each entry is the printed
// `-analytic` line (A1..A5; A6 is 0), the line range is the entry's name line
// through its `-Range` line, and the printed `log_k` at 25 C is beside it: the
// analytic expression is the fit PHREEQC uses and differs from `log_k` by up
// to about 0.1 (the file's own fit residual; the tests print each).

/// Albite, NaAlSi3O8 + 4 H+ = Al+++ + Na+ + 2 H2O + 3 SiO2 (lines 9876-9882,
/// log_k 2.7645, -delta_H -51.8523 kJ).
const LLNL_ALBITE: [f64; 6] = [-1.1694e1, 1.4429e-2, 1.3784e4, -7.2866, -1.6136e6, 0.0];
/// Anorthite, CaAl2(SiO4)2 + 8 H+ = Ca++ + 2 Al+++ + 2 SiO2 + 4 H2O (lines
/// 10118-10124, log_k 26.578, -delta_H -303.039).
const LLNL_ANORTHITE: [f64; 6] = [3.9717e-1, -1.8751e-2, 1.4897e4, -6.3078, -2.3885e5, 0.0];
/// K-Feldspar, KAlSi3O8 + 4 H+ = Al+++ + K+ + 2 H2O + 3 SiO2 (lines
/// 13027-13033, log_k -0.2753, -delta_H -23.9408).
const LLNL_KFELD: [f64; 6] = [-1.0684, 1.3111e-2, 1.1671e4, -9.9129, -1.5855e6, 0.0];
/// Nepheline, NaAlSiO4 + 4 H+ = Al+++ + Na+ + SiO2 + 2 H2O (lines 14227-14233,
/// log_k 13.8006, -delta_H -135.068 kJ): the same file, the same `-analytic`
/// reading and the same Range (0-300 C) as albite's and K-feldspar's above.
/// (LLNL has no leucite: `weather.rs` does not weather `Phase::Leucite`, module
/// doc "Feldspathoids".)
const LLNL_NEPHELINE: [f64; 6] = [-2.4856e1, -8.8171e-3, 8.5653e3, 6.0904e0, -2.2786e5, 0.0];
/// Forsterite, Mg2SiO4 + 4 H+ = SiO2 + 2 H2O + 2 Mg++ (lines 12478-12484,
/// log_k 27.8626, -delta_H -205.614).
const LLNL_FORSTERITE: [f64; 6] = [-7.6195e1, -1.4013e-2, 1.4763e4, 2.509e1, -3.0379e5, 0.0];
/// Enstatite, MgSiO3 + 2 H+ = H2O + Mg++ + SiO2 (lines 12056-12062, log_k
/// 11.3269, -delta_H -82.7302).
const LLNL_ENSTATITE: [f64; 6] = [-4.9278e1, -3.2832e-3, 9.5205e3, 1.4437e1, -5.4324e5, 0.0];
/// Diopside, CaMgSi2O6 + 4 H+ = Ca++ + Mg++ + 2 H2O + 2 SiO2 (lines
/// 11964-11970, log_k 20.9643, -delta_H -133.775).
const LLNL_DIOPSIDE: [f64; 6] = [7.124e1, 1.5514e-2, 8.1437e3, -3.0672e1, -5.688e5, 0.0];
/// Quartz, SiO2 = SiO2 (lines 15083-15089, log_k -3.9993, -delta_H +32.949).
const LLNL_QUARTZ: [f64; 6] = [7.7698e-2, 1.0612e-2, 3.4651e3, -4.3551, -7.2138e5, 0.0];
/// Muscovite, KAl3Si3O10(OH)2 + 10 H+ = K+ + 3 Al+++ + 3 SiO2 + 6 H2O (lines
/// 13932-13938, log_k 13.5858, -delta_H -243.224).
const LLNL_MUSCOVITE: [f64; 6] = [3.3085e1, -1.2425e-2, 1.2477e4, -2.0865e1, -5.4692e5, 0.0];
/// Phlogopite, KAlMg3Si3O10(OH)2 + 10 H+ = Al+++ + K+ + 3 Mg++ + 3 SiO2 + 6
/// H2O (lines 14779-14785, log_k 37.44, -delta_H -310.503).
const LLNL_PHLOGOPITE: [f64; 6] = [-8.773e1, -1.7253e-2, 2.3748e4, 2.4465e1, -8.9045e5, 0.0];
/// Tremolite, Ca2Mg5Si8O22(OH)2 + 14 H+ = 2 Ca++ + 5 Mg++ + 8 H2O + 8 SiO2
/// (lines 16497-16503, log_k 61.2367, -delta_H -406.404).
const LLNL_TREMOLITE: [f64; 6] = [8.5291e1, 4.6337e-2, 3.9465e4, -5.4414e1, -3.1913e6, 0.0];
/// Kaolinite, Al2Si2O5(OH)4 + 6 H+ = 2 Al+++ + 2 SiO2 + 5 H2O (lines
/// 13149-13155, log_k 6.8101, -delta_H -151.779).
pub(crate) const LLNL_KAOLINITE: [f64; 6] = [1.6835e1, -7.8939e-3, 7.7636e3, -1.219e1, -3.2354e5, 0.0];
/// Gibbsite, Al(OH)3 + 3 H+ = Al+++ + 3 H2O (lines 12582-12588, log_k 7.756,
/// -delta_H -102.788).
pub(crate) const LLNL_GIBBSITE: [f64; 6] = [-1.1403e2, -3.6453e-2, 7.7236e3, 4.3134e1, 1.2055e2, 0.0];
/// Montmor-Ca, Ca.165Mg.33Al1.67Si4O10(OH)2 + 6 H+ = 0.165 Ca++ + 0.33 Mg++ +
/// 1.67 Al+++ + 4 SiO2 + 4 H2O (lines 13860-13866, log_k 2.4952, -delta_H
/// -100.154 kJ). The LLNL smectite closest to `phase.rs`'s: that formula (P&K
/// Table 29 footnote e) per O10(OH)2 is K.02 Ca.25 Mg.35 Al1.575 Fe.265
/// Si3.825, against Montmor-Ca's Ca.165 Mg.33 Al1.67 Si4 (atoms apart, summed
/// over the sites: 0.66); Smectite-low-Fe-Mg (lines 15636-15642: Ca.02 Na.15
/// K.2 Fe.45 Mg.9 Al1.25 Si3.75) is 1.70 apart, -high-Fe-Mg (15627-15633)
/// further, Beidellite-Ca (10513) has no Mg or Fe and the Nontronites no Mg.
/// Montmor-Ca has no iron, which the phase's formula has (5 % of its sites).
const LLNL_MONTMOR_CA: [f64; 6] = [6.0725, 1.0644e-2, 1.6024e4, -1.6334e1, -1.7982e6, 0.0];
/// Amorphous silica, SiO2 = SiO2 (LLNL name SiO2(am), lines 15547-15553,
/// log_k -2.7136, -delta_H +20.0539 kJ): the solubility of `Phase::Opal`, which
/// `phase.rs` writes as dry SiO2 and P&K rate as "Amorphous Silica".
const LLNL_SIO2_AM: [f64; 6] = [1.2109, 7.0767e-3, 2.3634e3, -3.4449, -4.8591e5, 0.0];
/// Analcime, Na.96Al.96Si2.04O6:H2O + 3.84 H+ = 0.96 Al+++ + 0.96 Na+ + 2.04 SiO2
/// + 2.92 H2O (lines 10056-10062, log_k 6.1396, -delta_H -75.844 kJ): the Na
/// sink. Why this one: in the 100 m DEEP water as it was before the sink (pH
/// 10.69, Na 1.85, Si 3.78 mmol/kg, Al at kaolinite saturation) the test
/// `the_na_sink_is_analcime_...` finds Omega 142 for analcime, 37 for
/// natrolite (lines 14139-14145) and 2e5 for Montmor-Na (lines 13892-13898,
/// log_k 2.4844, Na.33Mg.33Al1.67Si4O10(OH)2): that clay is the most over its
/// saturation and cannot be the sink, because it takes one Mg for each Na and
/// the Montmor-Ca sink has left the water 3.6e-7 mol/kg of Mg against 1.8e-3 of
/// Na. Analcime has no Mg and is the more supersaturated of the two zeolites,
/// so it holds the Na lower. The -analytic range is 0-300 C, so surface
/// temperature is inside it, and analcime is the zeolite palagonite.md C
/// (Prause et al. 2020) means by the "zeolites" that basalt's mobile elements
/// form.
const LLNL_ANALCIME: [f64; 6] = [-6.8694, 6.6052e-3, 9.826e3, -4.854, -8.878e5, 0.0];

// THE AIR WITHOUT OXYGEN (`ColumnModel::anoxic`): the ferrous silicates' saturation, the Fe(II) carbonate and the Fe++ complexes, from the same
// `phreeqc3_master_llnl.dat` and read the same way (the `-analytic` line; Range 0-300 C for every mineral below). Used only with the switch on.
/// Fayalite, Fe2SiO4 + 4 H+ = SiO2 + 2 Fe+2 + 2 H2O (lines 12326-12332, log_k 19.1113, -delta_H -152.256 kJ).
const LLNL_FAYALITE: [f64; 6] = [1.3853e1, -3.5501e-3, 7.1496e3, -6.871, -6.331e4, 0.0];
/// Ferrosilite, FeSiO3 + 2 H+ = Fe+2 + H2O + SiO2 (lines 12454-12460, log_k 7.4471, -delta_H -60.6011 kJ). On LLNL's FeSiO3, as enstatite's
/// Omega is on MgSiO3 (the phase's unit is Fe2Si2O6).
const LLNL_FERROSILITE: [f64; 6] = [9.0041, 3.7917e-3, 5.1625e3, -6.3009, -3.9565e5, 0.0];
/// Hedenbergite, CaFe(SiO3)2 + 4 H+ = Ca+2 + Fe+2 + 2 H2O + 2 SiO2 (lines 12688-12694, log_k 19.606, -delta_H -124.507 kJ).
const LLNL_HEDENBERGITE: [f64; 6] = [-1.9473e1, 1.5288e-3, 1.291e4, 2.1729, -9.0058e5, 0.0];
/// Annite, KFe3AlSi3O10(OH)2 + 10 H+ = Al+3 + K+ + 3 Fe+2 + 3 SiO2 + 6 H2O (lines 10110-10116, log_k 29.4693, -delta_H -259.964 kJ).
const LLNL_ANNITE: [f64; 6] = [-4.0186e1, -1.4238e-2, 1.8929e4, 7.9859, -8.4343e5, 0.0];
/// Siderite, FeCO3 + H+ = Fe+2 + HCO3- (lines 15555-15561, log_k -0.192, -delta_H -32.5306 kJ).
const LLNL_SIDERITE: [f64; 6] = [-1.599e2, -4.9361e-2, 5.4947e3, 6.3032e1, 8.5787e1, 0.0];
/// HCO3- = CO3-2 + H+ (lines 2092-2098, log_k -10.3288, -delta_H 14.6984 kJ): with `LLNL_SIDERITE`, siderite's own solubility product in the
/// same data set, log Ksp = log K(siderite) + log K(this) (-10.57 at 25 C from the two fits; -10.52 from the printed log_k), against which the box's free a(Fe++) a(CO3--) is measured.
const LLNL_HCO3_CO3: [f64; 6] = [-6.9958e1, -3.3526e-2, -7.0846e1, 2.8224e1, -1.0849, 0.0];
/// Greenalite, Fe3Si2O5(OH)4 + 6 H+ = 2 SiO2 + 3 Fe+2 + 5 H2O (lines 12610-12616, log_k 22.6701, -delta_H -165.297 kJ), and Minnesotaite,
/// Fe3Si4O10(OH)2 + 6 H+ = 3 Fe+2 + 4 H2O + 4 SiO2 (lines 13684-13690, log_k 13.9805, -delta_H -105.211 kJ): the Fe(II) sheet silicates the
/// water would precipitate; `phase.rs` has no greenalite (its `FeTalc` is minnesotaite's formula), so neither is a sink: their Omega in the water
/// is reported (`Export::fe_first`), not acted on.
const LLNL_GREENALITE: [f64; 6] = [-1.4187e1, -3.8377e-3, 1.171e4, 1.6442, -4.829e5, 0.0];
const LLNL_MINNESOTAITE: [f64; 6] = [-1.8812e1, 1.7261e-2, 1.9804e4, -6.441, -2.0433e6, 0.0];
/// The soils' greenalite sink's saturation (ANOXIC v2, `S_GREENALITE`): the dissolution Fe3Si2O5(OH)4 + 6 H+ = 3 Fe++ + 2 H4SiO4 + H2O at
/// LLNL's crystalline greenalite (log K 22.67 at 25 C), the data set of every other phase of the box. The published values of the same
/// reaction (`source notes: anoxic2-fe-silicates.md`) spread over 13 orders: 14.01 (Eugster & Chou 1973, as Johnson et al. 2018 compute
/// it), 22.67 (LLNL), 24.9 +/- 0.25 (the amorphous precursor's steady-state apparent solubility at 25 C, Sevgen et al. 2025, GCA 395: 135-148,
/// the sea's, `log_k_greenalite_precursor`) and 27.6 (the precursor's homogeneous nucleation threshold, Tosca et al. 2016 as Jiang & Tosca
/// 2019 and Sevgen et al. quote it).
// judgment: a soil is 1e4 to 1e6 yr of slowly moving water over its minerals, the time the precursor has to ripen (Nke et al. 2024: the gel
// "crystallized to greenalite during heating and burial"), so its sink is the crystalline phase at the box's own data set; the sea, which
// precipitates the precursor (Tosca & Tutolo 2023: "nanoparticulate" greenalite flocs, 80-95 % porosity), holds the precursor's.
const GREENALITE_K: [f64; 6] = LLNL_GREENALITE;
/// The amorphous greenalite precursor's apparent solubility at 25 C (Sevgen et al. 2025, Sect. 3: "log(K) = 24.9 ± 0.25", their R1 and Eq. 9 on
/// this reaction).
pub const GREENALITE_PRECURSOR_LOG_K_25: f64 = 24.9;
/// Magnetite, Fe3O4 + 8 H+ = Fe+2 + 2 Fe+3 + 4 H2O (lines 13448-13454, log_k 10.4724, -delta_H -216.597 kJ), and goethite, FeOOH + 3 H+ =
/// Fe+3 + 2 H2O (lines 12602-12608, log_k 0.5345, -delta_H -61.9291 kJ). Their difference is magnetite's route under an air without O2,
/// Fe3O4 + 2 H+ = Fe+2 + 2 FeOOH (no water, no O2; log K 9.4034 at 25 C): its one ferrous iron to the water, its two ferric kept as goethite.
/// The `-analytic` fit is linear in its coefficients, so the route's is magnetite's less twice goethite's.
const LLNL_MAGNETITE: [f64; 6] = [-3.051e2, -7.9919e-2, 1.8709e4, 1.1178e2, 2.9203e2, 0.0];
const LLNL_GOETHITE: [f64; 6] = [-6.0331e1, -1.0847e-2, 4.7759e3, 1.9429e1, 8.1122e1, 0.0];
const LLNL_MAGNETITE_TO_GOETHITE: [f64; 6] = [
    LLNL_MAGNETITE[0] - 2.0 * LLNL_GOETHITE[0],
    LLNL_MAGNETITE[1] - 2.0 * LLNL_GOETHITE[1],
    LLNL_MAGNETITE[2] - 2.0 * LLNL_GOETHITE[2],
    LLNL_MAGNETITE[3] - 2.0 * LLNL_GOETHITE[3],
    LLNL_MAGNETITE[4] - 2.0 * LLNL_GOETHITE[4],
    0.0,
];
/// The Fe++ complexes, as LLNL prints them with no enthalpy ("Not possible to calculate enthalpy of reaction"), so held at their 25 C log_k:
/// HCO3- + Fe+2 = FeHCO3+ (line 4019, 2.72), HCO3- + Fe+2 = FeCO3 + H+ (line 3927, -5.5988), H2O + Fe+2 = FeOH+ + H+ (line 4049, -9.5).
// judgment: the 25 C values at every temperature (LLNL has no -analytic and no delta_H for the three).
const LLNL_FEHCO3_LOGK: f64 = 2.72;
const LLNL_FECO3_LOGK: f64 = -5.5988;
const LLNL_FEOH_LOGK: f64 = -9.5;
/// ANOXIC v4: rhodochrosite, MnCO3 + H+ = HCO3- + Mn+2 (lines 15161-15167, log_k -0.1928, -delta_H -21.3426 kJ; the -analytic line).
const LLNL_RHODOCHROSITE: [f64; 6] = [-1.6195e2, -4.9344e-2, 5.0937e3, 6.4402e1, 7.9531e1, 0.0];
/// ANOXIC v4: the Mn++ complexes as LLNL prints them ("Not possible to calculate enthalpy of reaction"), held at their 25 C log_k:
/// Mn+2 + HCO3- = MnHCO3+ (line 5587, 0.8816), Mn+2 + HCO3- = MnCO3 + H+ (line 5555, -5.8088), Mn+2 + H2O = MnOH+ + H+ (line 5613, -10.59).
// judgment: the 25 C values at every temperature (LLNL has no -analytic and no delta_H for the three), as the Fe complexes.
const LLNL_MNHCO3_LOGK: f64 = 0.8816;
const LLNL_MNCO3_LOGK: f64 = -5.8088;
const LLNL_MNOH_LOGK: f64 = -10.59;

// The aqueous complexes (SOLUTION_SPECIES; the line is the reaction's line).
/// SiO2 + H2O = HSiO3- + H+, i.e. H4SiO4 = H3SiO4- + H+ (lines 4631-4637,
/// log_k -9.9525, -delta_H 25.991).
const LLNL_HSIO3: [f64; 6] = [6.4211e1, -2.4872e-2, -1.2707e4, -1.4681e1, 1.0853e6, 0.0];
/// H2O + Al+3 = AlOH+2 + H+ (lines 1796-1802, log_k -4.9571, -delta_H 49.798).
const LLNL_ALOH: [f64; 6] = [-2.6224e-1, 8.8816e-3, -1.8686e3, -4.3195e-1, -2.9158e1, 0.0];
/// 2 H2O + Al+3 = Al(OH)2+ + 2 H+ (lines 1712-1718, log_k -10.5945, -delta_H
/// 98.2822).
const LLNL_AL_OH2: [f64; 6] = [4.4036e1, 2.0168e-2, -5.5455e3, -1.6987e1, -8.6545e1, 0.0];
/// 2 H2O + Al+3 = HAlO2 + 3 H+, i.e. Al(OH)3 (aq) (lines 4435-4441, log_k
/// -16.4329, -delta_H 144.704).
const LLNL_HALO2: [f64; 6] = [4.2012e1, 1.998e-2, -7.7847e3, -1.547e1, -1.2149e2, 0.0];
/// 2 H2O + Al+3 = AlO2- + 4 H+, i.e. Al(OH)4- (lines 1788-1794, log_k
/// -22.8833, -delta_H 180.899).
const LLNL_ALO2: [f64; 6] = [1.0803e1, -3.4379e-3, -9.7391e3, 0.0, 0.0, 0.0];
/// HCO3- + Ca+2 = CaHCO3+ (lines 2166-2172, log_k 1.0467, -delta_H 1.45603).
const LLNL_CAHCO3: [f64; 6] = [5.5985e1, 3.4639e-2, -3.6972e2, -2.5864e1, -5.7859, 0.0];
/// HCO3- + Ca+2 = CaCO3 + H+ (lines 2128-2134, log_k -7.0017, -delta_H
/// 30.5767).
const LLNL_CACO3: [f64; 6] = [2.3045e2, 5.535e-2, -8.5056e3, -9.1096e1, -1.3279e2, 0.0];
/// Mg+2 + HCO3- = MgHCO3+ (lines 5459-5465, log_k 1.0357, -delta_H 2.15476).
const LLNL_MGHCO3: [f64; 6] = [3.8459e1, 3.0076e-2, 9.8068e1, -1.8869e1, 1.5187, 0.0];
/// Mg+2 + HCO3- = MgCO3 + H+ (lines 5429-5435, log_k -7.3499, -delta_H
/// 23.8279).
const LLNL_MGCO3: [f64; 6] = [2.3465e2, 5.5538e-2, -8.3947e3, -9.3104e1, -1.3106e2, 0.0];
/// Na+ + HCO3- = NaHCO3 (lines 5749-5755, log_k 0.1541, -delta_H -13.7741;
/// valid 0-200 C).
const LLNL_NAHCO3: [f64; 6] = [-9.0668e1, -2.9866e-2, 2.7947e3, 3.6515e1, 4.7489e1, 0.0];
/// Na+ + HCO3- = NaCO3- + H+ (lines 5725-5731, log_k -9.8144, -delta_H
/// -5.6521).
const LLNL_NACO3: [f64; 6] = [1.6939e2, 5.3122e-4, -7.6768e3, -6.2078e1, -1.1984e2, 0.0];
// judgment (species left out): NaHSiO3 (5769; at Na 1e-3 it is 4 % of H3SiO4-
// at pH 9, itself 10 % of the silica), H2SiO4-- (4371; pK2 near 13), CaOH+
// (2186; 1e-4 of Ca at pH 8.9) and KOH, NaOH (4939, 5785; 1e-5 of the ion),
// NaAlO2 (5695; 1e-4 of AlO2-); MgOH+ is not in the database, and the
// sulphate and chloride complexes belong to the salt phases, which are not
// silicates and keep Omega 0. None changes a log activity by 0.01 at the waters
// the box makes (the tests print the complexed shares that are kept).

/// One silicate's dissolution as LLNL writes it, on LLNL's formula unit:
/// phase + h H+ = sum nu_j (Na+, K+, Ca++, Mg++, H4SiO4) + al Al+++ + water.
// judgment: Omega is of the reaction on LLNL's formula unit (MgSiO3 for the
// enstatite whose phase unit is Mg2Si2O6, KAlSi3O8, one Ca of anorthite's two
// Al), the standard TST convention of P&K's (1 - Omega).
struct Diss {
    k: [f64; 6],
    h: f64,
    nu: [f64; N_ION],
    al: f64,
}

/// Number of solute ions the saturation solve tracks.
const N_ION: usize = 6;
const I_NA: usize = 0;
const I_K: usize = 1;
const I_CA: usize = 2;
const I_MG: usize = 3;
const I_SI: usize = 4;
/// Ferrous iron: tracked under an air without O2 (`ColumnModel::anoxic`, module doc "THE AIR WITHOUT OXYGEN"). Under the oxic routes every Fe++ is
/// oxidised to goethite as it is released, so no route, glass or sink leaves any in the water and its total is zero (it enters no Omega: every oxic
/// `Diss` row has nu 0 for it).
const I_FE: usize = 5;
/// The `Aq` species of each tracked ion (H4SiO4 is LLNL's SiO2(aq)).
const ION_AQ: [Aq; N_ION] = [Aq::Na, Aq::K, Aq::Ca, Aq::Mg, Aq::H4SiO4, Aq::Fe2];

const D_ALBITE: usize = 0;
const D_ANORTHITE: usize = 1;
const D_KFELD: usize = 2;
const D_FORSTERITE: usize = 3;
const D_ENSTATITE: usize = 4;
const D_DIOPSIDE: usize = 5;
const D_QUARTZ: usize = 6;
const D_MUSCOVITE: usize = 7;
const D_PHLOGOPITE: usize = 8;
const D_TREMOLITE: usize = 9;
const D_NEPHELINE: usize = 10;
/// The ferrous silicates, whose Omega binds only under an air without O2 (`ColumnModel::anoxic`; with O2 their routes oxidise every Fe++ and they
/// stay `Sat::Far`).
const D_FAYALITE: usize = 11;
const D_FERROSILITE: usize = 12;
const D_HEDENBERGITE: usize = 13;
const D_ANNITE: usize = 14;
/// Magnetite under an air without O2: its route gives one Fe++ and keeps two goethite (`LLNL_MAGNETITE_TO_GOETHITE`), and the water's Fe++ and
/// pH hold it to that equilibrium (at pH 8 and the siderite-held Fe++ of a closed layer, a few 1e-6 mol/kg, it is past it and stays).
const D_MAGNETITE: usize = 15;
const N_DISS: usize = 16;

// ion order: Na, K, Ca, Mg, Si, Fe
static DISS: [Diss; N_DISS] = [
    Diss { k: LLNL_ALBITE, h: 4.0, nu: [1.0, 0.0, 0.0, 0.0, 3.0, 0.0], al: 1.0 },
    Diss { k: LLNL_ANORTHITE, h: 8.0, nu: [0.0, 0.0, 1.0, 0.0, 2.0, 0.0], al: 2.0 },
    Diss { k: LLNL_KFELD, h: 4.0, nu: [0.0, 1.0, 0.0, 0.0, 3.0, 0.0], al: 1.0 },
    Diss { k: LLNL_FORSTERITE, h: 4.0, nu: [0.0, 0.0, 0.0, 2.0, 1.0, 0.0], al: 0.0 },
    Diss { k: LLNL_ENSTATITE, h: 2.0, nu: [0.0, 0.0, 0.0, 1.0, 1.0, 0.0], al: 0.0 },
    Diss { k: LLNL_DIOPSIDE, h: 4.0, nu: [0.0, 0.0, 1.0, 1.0, 2.0, 0.0], al: 0.0 },
    Diss { k: LLNL_QUARTZ, h: 0.0, nu: [0.0, 0.0, 0.0, 0.0, 1.0, 0.0], al: 0.0 },
    Diss { k: LLNL_MUSCOVITE, h: 10.0, nu: [0.0, 1.0, 0.0, 0.0, 3.0, 0.0], al: 3.0 },
    Diss { k: LLNL_PHLOGOPITE, h: 10.0, nu: [0.0, 1.0, 0.0, 3.0, 3.0, 0.0], al: 1.0 },
    Diss { k: LLNL_TREMOLITE, h: 14.0, nu: [0.0, 0.0, 2.0, 5.0, 8.0, 0.0], al: 0.0 },
    Diss { k: LLNL_NEPHELINE, h: 4.0, nu: [1.0, 0.0, 0.0, 0.0, 1.0, 0.0], al: 1.0 },
    Diss { k: LLNL_FAYALITE, h: 4.0, nu: [0.0, 0.0, 0.0, 0.0, 1.0, 2.0], al: 0.0 },
    Diss { k: LLNL_FERROSILITE, h: 2.0, nu: [0.0, 0.0, 0.0, 0.0, 1.0, 1.0], al: 0.0 },
    Diss { k: LLNL_HEDENBERGITE, h: 4.0, nu: [0.0, 0.0, 1.0, 0.0, 2.0, 1.0], al: 0.0 },
    Diss { k: LLNL_ANNITE, h: 10.0, nu: [0.0, 1.0, 0.0, 0.0, 3.0, 3.0], al: 1.0 },
    Diss { k: LLNL_MAGNETITE_TO_GOETHITE, h: 2.0, nu: [0.0, 0.0, 0.0, 0.0, 0.0, 1.0], al: 0.0 },
];

/// The secondary phases of the column's silica and cation sinks: opal,
/// smectite, calcite, Montmor-Ca (Fe-free), analcime, and siderite and greenalite (under an air
/// without O2 only, `ColumnModel::anoxic`).
const NS: usize = 7;
/// Index of the calcite sink in `SINKS` (opal is 0 and smectite 1, with an LLNL
/// dissolution reaction each, `SINK_DISS`).
const S_CALCITE: usize = 2;
/// The Montmor-Ca sink: the iron-free smectite, of the same saturation as the
/// P&K smectite's (`sink_diss`), paying its Al from the layer's kaolinite and
/// nothing else.
const S_MONTMOR: usize = 3;
/// The analcime sink, the one that takes Na out of the water.
const S_ANALCIME: usize = 4;
/// The siderite sink: the Fe(II) carbonate, held at its LLNL solubility product as calcite is at its own (`Ctx::sink_log_omega`), in every layer,
/// open or closed, and only under an air without O2 (`ColumnModel::anoxic`): with O2 the water holds no Fe++.
const S_SIDERITE: usize = 5;
/// The greenalite sink (ANOXIC v2): the Fe(II) serpentine Fe3Si2O5(OH)4, held at its saturation (`SINK_DISS`, `GREENALITE_K`) as opal is at
/// its own, in every layer, open or closed, and only under an air without O2 (`ColumnModel::anoxic`). It and siderite share the water's Fe++:
/// whichever holds it lower takes it (module doc "THE AIR WITHOUT OXYGEN").
const S_GREENALITE: usize = 6;
/// The LLNL dissolutions the sinks' saturation uses (`SINK_DISS`): amorphous
/// silica, Montmor-Ca, analcime, greenalite.
const N_SINK_DISS: usize = 4;
/// Whole-mole remainder slots a layer keeps: one per route, then one per sink,
/// then one for the glass (in moles of its silicon).
const NA: usize = NR + NS + 1;
/// The glass's slot.
const GL_SLOT: usize = NR + NS;
/// The solids the smectite sink pays its Al, Fe and K from, and the routes
/// feed: kaolinite, goethite, K-feldspar (`Stoich::sol` is in this order).
const N_POOL: usize = 3;
const POOL: [Phase; N_POOL] = [Phase::Kaolinite, Phase::Goethite, Phase::KFeldspar];

/// The saturation (Omega) of the silicate sinks, on the LLNL formula unit that
/// stands for each: amorphous silica SiO2(am), and smectite as Montmor-Ca.
/// (Calcite's is the carbonate's own, `Ctx::sink_log_omega`.)
// judgment: the cations the smectite takes out of the water are `phase.rs`'s
// (Ca 50 : Mg 70 : K 4 : Si 765, P&K's smectite, no Na; the K is the rock's,
// see `SINKS`), its saturation is
// Montmor-Ca's (`LLNL_MONTMOR_CA`: Ca.165 Mg.33 Al1.67 Si4O10(OH)2), the
// nearest LLNL smectite; the two formulas are not the same mineral and no
// source ties P&K's to a log K. Al is the water's, held at kaolinite or
// gibbsite saturation as everywhere in the box.
static SINK_DISS: [Diss; N_SINK_DISS] = [
    Diss { k: LLNL_SIO2_AM, h: 0.0, nu: [0.0, 0.0, 0.0, 0.0, 1.0, 0.0], al: 0.0 },
    Diss { k: LLNL_MONTMOR_CA, h: 6.0, nu: [0.0, 0.0, 0.165, 0.33, 4.0, 0.0], al: 1.67 },
    Diss { k: LLNL_ANALCIME, h: 3.84, nu: [0.96, 0.0, 0.0, 0.0, 2.04, 0.0], al: 0.96 },
    Diss { k: GREENALITE_K, h: 6.0, nu: [0.0, 0.0, 0.0, 0.0, 2.0, 3.0], al: 0.0 },
];

/// The `SINK_DISS` entry whose saturation sink `s` is held at. The iron-free
/// Montmor-Ca sink is held at the same LLNL Montmor-Ca as the P&K smectite
/// sink (that sink's saturation was always Montmor-Ca's: `phase.rs` has no
/// log K for P&K's). Calcite's is the carbonate's own and has none.
const fn sink_diss(s: usize) -> usize {
    match s {
        0 => 0,
        1 | S_MONTMOR => 1,
        S_ANALCIME => 2,
        S_GREENALITE => 3,
        _ => panic!("this sink has no LLNL dissolution"),
    }
}

/// How a sink is made, run through `apply` like a weathering route: the
/// reactions of the table, in the order they run, each with a signed extent
/// per bundle (negative: the reaction run backwards, the table's own
/// precipitation where it has one).
struct SinkRoute {
    phase: Phase,
    bundle: &'static [(&'static str, i64)],
}

// judgment (smectite): `reaction.rs` has no smectite precipitation entry, and
// none that avoids Fe++ or K. The table's "smectite to kaolinite: weathering"
// run backwards is one: 315 kaolinite + 90 goethite + 16 Fe++ + 8 K+ + 100
// Ca++ + 140 Mg++ + 900 H4SiO4 = 2 smectite + 520 H+ + 1815 H2O, taking Al from
// the layer's kaolinite (the aluminium the water holds at kaolinite saturation
// is that phase's) and the ferric iron from its goethite. (1) Its 16 Fe++ are
// not in the water (the box oxidises every Fe++ to goethite as it is
// released), so they come from goethite through the table's "ferrous iron to
// goethite: oxidation" run backwards, 4 bundles (4 goethite + 8 H+ = 4 Fe++ +
// O2(aq) + 6 H2O each), which releases 4 O2(aq) per 2 smectite to the water,
// 0.4 % of the silica the bundle takes. That backwards oxidation is
// bookkeeping for the iron of P&K's formula (a source line whose Fe(II) share,
// 8 of 53, `phase::ferric` sets by charge balance), not a redox the sources
// support. (2) Its 8 K+ are not in the water either, in any amount that
// matters (K-feldspar holds the water's K near 1e-4 of its Ca; with them in
// the bundle the sink was capped by that K and the water left at Omega 10^3 to
// 10^5 of a mineral, Montmor-Ca, that has no K): they come from the layer's
// K-feldspar through "k-feldspar to kaolinite: weathering by carbonic acid"
// run 4 times (8 K-feldspar make 4 kaolinite + 8 K+ + 8 HCO3- + 16 H4SiO4 and
// take 8 CO2), the K the same layer's rock holds, made and used inside the
// bundle. The bundle is exact in elements and charge (tests); the dissolved
// Fe++ and K+ it passes through are nil in the net. The Fe-free smectite entry
// that would replace both now exists (`Phase::MontmorCa`, Ca33 Mg66 Al334
// Si800 O2400 H400, 200 units of LLNL Montmor-Ca: 33 Ca++ + 66 Mg++ + 334
// Al+++ + 800 H4SiO4 = it + 1200 H+ + 800 H2O, the Al from "kaolinite:
// congruent dissolution") and is the fourth sink below; this bundle stays
// because the results and tests of the older sinks pin it. Calcite is the
// table's own "precipitation from sea ions" (its name is the carrier's: the
// ions are the water's, not the sea's).
static SINKS: [SinkRoute; NS] = [
    SinkRoute { phase: Phase::Opal, bundle: &[("opal: precipitation from silicic acid", 1)] },
    SinkRoute {
        phase: Phase::Smectite,
        bundle: &[
            ("ferrous iron to goethite: oxidation", -4),
            ("k-feldspar to kaolinite: weathering by carbonic acid", 4),
            ("smectite to kaolinite: weathering (ferric iron to goethite, ferrous iron stays dissolved)", -1),
        ],
    },
    SinkRoute { phase: Phase::Calcite, bundle: &[("calcite: precipitation from sea ions", 1)] },
    // The iron-free smectite (`phase.rs`'s LLNL Montmor-Ca, 200 units) and the
    // sodium zeolite (LLNL analcime, 25 units). Each takes the Al its formula
    // needs from the layer's kaolinite, by the table's "kaolinite: congruent
    // dissolution" run once per two Al (167 for Montmor-Ca's 334, 12 for
    // analcime's 24), and then precipitates from the aqueous ions with its own
    // entry: no goethite, no K-feldspar, no backward oxidation. Net per
    // Montmor-Ca: 33 Ca++ + 66 Mg++ + 466 H4SiO4 + 167 kaolinite = Montmor-Ca +
    // 198 H+ + 967 H2O; net per analcime: 24 Na+ + 27 H4SiO4 + 12 kaolinite =
    // analcime + 24 H+ + 41 H2O (the tests sum both against the formulas).
    // judgment: the Al is the layer's kaolinite, not the water's, as in the
    // smectite bundle: the water's Al is held at kaolinite or gibbsite
    // saturation and never enters the book, so the clay is made from the
    // kaolinite the feldspars left, which is what a weathering profile shows
    // (kaolinite giving way to smectite and zeolite as the water turns
    // basic and cation-rich).
    SinkRoute {
        phase: Phase::MontmorCa,
        bundle: &[
            ("kaolinite: congruent dissolution", 167),
            ("montmor-ca: precipitation from aqueous ions", 1),
        ],
    },
    SinkRoute {
        phase: Phase::Analcime,
        bundle: &[
            ("kaolinite: congruent dissolution", 12),
            ("analcime: precipitation from aqueous ions", 1),
        ],
    },
    // Siderite: Fe++ + CO2(aq) + H2O = siderite + 2 H+, the table's dissolution run backwards (its acid then closed by carbonic acid, as every
    // route's is: Fe++ + 2 HCO3- = siderite + CO2 + H2O, the calcite sink's form). Under an air without O2 only.
    SinkRoute { phase: Phase::Siderite, bundle: &[("siderite: congruent dissolution", -1)] },
    // Greenalite: 3 Fe++ + 2 H4SiO4 = greenalite + 6 H+ + H2O, the table's dissolution run backwards (its acid closed by carbonic acid as the
    // other sinks'). Under an air without O2 only.
    SinkRoute { phase: Phase::Greenalite, bundle: &[("greenalite: congruent dissolution", -1)] },
];

/// THE AIR WITHOUT OXYGEN: the sinks as they run under `ColumnModel::anoxic`. One differs: the P&K smectite takes the 16 Fe++ of its two units
/// from the water, where the rock's ferrous iron now is, instead of from goethite by the oxidation run backwards (which would give O2 to an air
/// that holds none); its 90 ferric iron is still the layer's goethite (the ferric iron magnetite and the glass leave), so with no goethite the
/// ferric clay does not form. The rest are the same entries.
static SINKS_ANOXIC: [SinkRoute; NS] = [
    SinkRoute { phase: Phase::Opal, bundle: &[("opal: precipitation from silicic acid", 1)] },
    SinkRoute {
        phase: Phase::Smectite,
        bundle: &[
            ("k-feldspar to kaolinite: weathering by carbonic acid", 4),
            ("smectite to kaolinite: weathering (ferric iron to goethite, ferrous iron stays dissolved)", -1),
        ],
    },
    SinkRoute { phase: Phase::Calcite, bundle: &[("calcite: precipitation from sea ions", 1)] },
    SinkRoute {
        phase: Phase::MontmorCa,
        bundle: &[
            ("kaolinite: congruent dissolution", 167),
            ("montmor-ca: precipitation from aqueous ions", 1),
        ],
    },
    SinkRoute {
        phase: Phase::Analcime,
        bundle: &[
            ("kaolinite: congruent dissolution", 12),
            ("analcime: precipitation from aqueous ions", 1),
        ],
    },
    SinkRoute { phase: Phase::Siderite, bundle: &[("siderite: congruent dissolution", -1)] },
    // Greenalite: 3 Fe++ + 2 H4SiO4 = greenalite + 6 H+ + H2O, the table's dissolution run backwards (its acid closed by carbonic acid as the
    // other sinks'). Under an air without O2 only.
    SinkRoute { phase: Phase::Greenalite, bundle: &[("greenalite: congruent dissolution", -1)] },
];

/// The sink table a column runs under.
fn sinks_of(anoxic: bool) -> &'static [SinkRoute; NS] {
    if anoxic { &SINKS_ANOXIC } else { &SINKS }
}

/// Which sinks act in a layer: none without sinks; the opal, smectite and calcite everywhere and the iron-free clay and the zeolite in the
/// layers closed to CO2 (`SINKS`); siderite everywhere, under an air without O2 only.
fn sinks_on(use_sinks: bool, closed: bool, anoxic: bool) -> [bool; NS] {
    let mut on = [false; NS];
    if use_sinks {
        for (si, o) in on.iter_mut().enumerate() {
            *o = match si {
                S_SIDERITE | S_GREENALITE => anoxic,
                S_MONTMOR | S_ANALCIME => closed,
                _ => true,
            };
        }
    }
    on
}

/// THE FERROUS SINKS GIVE BACK (ANOXIC v2): the sinks whose phase the layer's water dissolves again where it is under its saturation (siderite and
/// greenalite, the anoxic column's own). Every other sink only precipitates, as it always has.
// judgment: the same local equilibrium the sinks precipitate at (`solve_sink`), run both ways: no read source rates siderite or greenalite
// dissolution in a soil, and a sink that only grows keeps in a layer for ever the iron a first flush of Fe-rich water left there, under any rain
// after it (v1's 1 Myr column kept its top layer's early siderite whole).
fn ferrous_sink(si: usize) -> bool {
    si == S_SIDERITE || si == S_GREENALITE
}

/// Complexes the water speciates, in `Water::cf` order.
const N_CX: usize = 11;
const CX_CAHCO3: usize = 0;
const CX_CACO3: usize = 1;
const CX_MGHCO3: usize = 2;
const CX_MGCO3: usize = 3;
const CX_NAHCO3: usize = 4;
const CX_NACO3: usize = 5;
const CX_HSIO3: usize = 6;
const CX_ALOH: usize = 7; // AlOH++, Al(OH)2+, Al(OH)3, Al(OH)4-: 7 to 10
static CX: [[f64; 6]; N_CX] = [
    LLNL_CAHCO3,
    LLNL_CACO3,
    LLNL_MGHCO3,
    LLNL_MGCO3,
    LLNL_NAHCO3,
    LLNL_NACO3,
    LLNL_HSIO3,
    LLNL_ALOH,
    LLNL_AL_OH2,
    LLNL_HALO2,
    LLNL_ALO2,
];
/// Alkalinity weight of each complex (the carbonate in it counts as the
/// carbonate species does, H3SiO4- as one).
const CX_ALK: [f64; 7] = [1.0, 2.0, 1.0, 2.0, 1.0, 2.0, 1.0];

/// log10 K(T) of silicate `d`'s dissolution.
fn log_k_diss(d: usize, t_k: f64) -> f64 {
    analytic(t_k, &DISS[d].k)
}

/// Floor under a molality before its log is taken, mol/kg.
const C_FLOOR: f64 = 1e-300;

/// Debye-Hueckel A and B against temperature, from the WATEQ4F FORTRAN
/// (`freshwater-carbonate.md` A2): A in (mol/kg)^-1/2, B in
/// 1/(Angstrom (mol/kg)^1/2).
// judgment: the report's dielectric expression is for 0 to 100 C; outside that
// the temperature is held at the nearer end.
fn dh_ab(t_k: f64) -> (f64, f64) {
    let t = t_k.clamp(273.15, 373.15);
    let s1 = 374.11 - (t - 273.15);
    let s2 = pow(s1, 0.333333);
    let s3 = sqrt(
        (1.0 + 0.1342489 * s2 - 3.946263e-3 * s1)
            / (3.1975 - 0.3151548 * s2 - 1.203374e-3 * s1 + 7.48908e-13 * s1 * s1 * s1 * s1),
    );
    let c1 = 2727.586 + 0.6224107 * t - 466.9151 * log(t) - 52000.87 / t;
    let c1 = sqrt(c1 * t);
    (18248.277e2 * s3 / (c1 * c1 * c1), 50.2905 * s3 / c1)
}

/// Debye-Hueckel A at `t_k` (0.5093 at 25 C).
pub fn dh_a(t_k: f64) -> f64 {
    dh_ab(t_k).0
}

/// Debye-Hueckel B at `t_k` (0.3283 at 25 C).
pub fn dh_b(t_k: f64) -> f64 {
    dh_ab(t_k).1
}

/// Davies log10 activity coefficient of an ion of charge `z` at ionic
/// strength `i` (mol/kg), PHREEQC manual p. 201.
pub fn log_gamma_davies(z: f64, i: f64, a: f64) -> f64 {
    let si = sqrt(i);
    -a * z * z * (si / (1.0 + si) - 0.3 * i)
}

/// log10 activity coefficient of an uncharged species: 0.1 I.
pub fn log_gamma_neutral(i: f64) -> f64 {
    0.1 * i
}

/// Water open to CO2 at one partial pressure and one temperature, with the
/// alkalinity it was asked to carry (zero for pure rain).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Rain {
    pub t_k: f64,
    pub p_co2_atm: f64,
    /// pH = -log10 a(H+) (the activity pH).
    pub ph: f64,
    /// Ionic strength, mol/kg.
    pub ionic_strength: f64,
    /// Molalities, mol/kg of water.
    pub h: f64,
    pub co2_aq: f64,
    pub hco3: f64,
    pub co3: f64,
    pub oh: f64,
    /// Alkalinity HCO3- + 2 CO3-- + OH- - H+, eq/kg (what was asked for).
    pub alk: f64,
}

/// Constants of the carbonate system at one temperature, so a box that solves
/// it thousands of times computes them once.
#[derive(Clone, Copy)]
struct Carb {
    a_dh: f64,
    k_h: f64,
    k1: f64,
    k2: f64,
    kw: f64,
}

impl Carb {
    fn at(t_k: f64) -> Carb {
        Carb {
            a_dh: dh_a(t_k),
            k_h: pow(10.0, log_k_henry(t_k)),
            k1: pow(10.0, -pk1(t_k)),
            k2: pow(10.0, -pk2(t_k)),
            kw: pow(10.0, log_kw(t_k)),
        }
    }

    /// Activity coefficients (monovalent ion, divalent ion, uncharged) at `i`.
    fn gammas(&self, i: f64) -> (f64, f64, f64) {
        let l1 = log_gamma_davies(1.0, i, self.a_dh);
        (pow(10.0, l1), pow(10.0, 4.0 * l1), pow(10.0, log_gamma_neutral(i)))
    }

    /// The solution at activity-pH `ph`: (m_H, m_CO2, m_HCO3, m_CO3, m_OH).
    fn at_ph(&self, p_co2: f64, ph: f64, i: f64) -> (f64, f64, f64, f64, f64) {
        let (g1, g2, g0) = self.gammas(i);
        let a_h = exp(-LN10 * ph);
        let a_co2 = self.k_h * p_co2;
        let a_hco3 = self.k1 * a_co2 / a_h;
        let a_co3 = self.k2 * a_hco3 / a_h;
        (a_h / g1, a_co2 / g0, a_hco3 / g1, a_co3 / g2, self.kw / (a_h * g1))
    }

    /// Solve the charge balance HCO3- + 2 CO3-- + OH- - H+ = `alk` for pH.
    /// `i_fixed` is the ionic strength to use; `None` finds it self-consistently
    /// from the carbonate, H+ and OH- ions and monovalent counter-cations
    /// carrying `alk` (judgment: a caller who knows the cations passes `i`).
    fn solve(&self, t_k: f64, p_co2: f64, alk: f64, i_fixed: Option<f64>) -> Rain {
        let mut i = i_fixed.unwrap_or(0.0);
        let mut ph = 7.0;
        for _ in 0..if i_fixed.is_some() { 1 } else { 12 } {
            let (mut lo, mut hi) = (0.0f64, 14.0f64);
            for _ in 0..52 {
                ph = 0.5 * (lo + hi);
                let (h, _, hco3, co3, oh) = self.at_ph(p_co2, ph, i);
                if hco3 + 2.0 * co3 + oh - h < alk {
                    lo = ph;
                } else {
                    hi = ph;
                }
            }
            ph = 0.5 * (lo + hi);
            if i_fixed.is_none() {
                let (h, _, hco3, co3, oh) = self.at_ph(p_co2, ph, i);
                i = 0.5 * (alk.max(0.0) + h + hco3 + 4.0 * co3 + oh);
            }
        }
        let (h, co2_aq, hco3, co3, oh) = self.at_ph(p_co2, ph, i);
        Rain { t_k, p_co2_atm: p_co2, ph, ionic_strength: i, h, co2_aq, hco3, co3, oh, alk }
    }
}

/// Pure water in equilibrium with CO2 at `p_co2_atm` (atm) and `t_k`: the
/// charge balance [H+] = [HCO3-] + 2 [CO3--] + [OH-] with Davies activities.
/// Valid 273-373 K (the sources' range; P&B measured 0 to 90 C).
pub fn rain(t_k: f64, p_co2_atm: f64) -> Rain {
    Carb::at(t_k).solve(t_k, p_co2_atm, 0.0, None)
}

/// Water open to CO2 at `p_co2_atm` that carries `alk_eq_per_kg` of alkalinity,
/// at the ionic strength the caller knows (`None`: monovalent counter-cations).
pub fn speciate(t_k: f64, p_co2_atm: f64, alk_eq_per_kg: f64, ionic_strength: Option<f64>) -> Rain {
    Carb::at(t_k).solve(t_k, p_co2_atm, alk_eq_per_kg, ionic_strength)
}

// ---------------------------------------------------------------------------
// Surface area
// ---------------------------------------------------------------------------

/// Reactive surface area of one mole of `p` in grains of diameter `grain_m`
/// metres, m^2/mol: the area of a sphere over its volume (6 / d) times the
/// phase's molar volume. `None` where the phase has no molar volume.
// judgment: geometric (smooth sphere) area. Palandri & Kharaka's rates are
// mostly regressed from lab powders per BET area (only quartz's rows say
// which: e geometric, g BET), and natural grains are rougher than spheres, so
// the true area is a roughness factor (of order 10 to 100) above this and the
// model's rates are low by that factor; but field weathering runs slower than
// lab rates (Perez-Fodich & Derry 2019 lowered theirs by one order of
// magnitude to fit), which pulls the other way. Neither factor is applied. The
// area per mole is held fixed as a phase dissolves (every remaining mole keeps
// its grain size), so a phase decays by a first-order law.
pub fn area_per_mol(p: Phase, grain_m: f64) -> Option<f64> {
    let v_cm3 = molar_volume(p)?;
    Some(6.0 / grain_m * v_cm3 * 1e-6)
}

/// Grain diameter of a layer in metres: `grain_log2_um` is log2 of the mean
/// diameter in micrometres.
pub fn grain_m(layer: &Layer) -> f64 {
    exp2(layer.grain_log2_um as f64) * 1e-6
}

// ---------------------------------------------------------------------------
// Glass
// ---------------------------------------------------------------------------
//
// Basaltic glass has no fixed formula, so no table reaction holds it (`apply`
// refuses a glass term) and it is not a `Route`. It dissolves here by its own
// law and its own whole-mole bookkeeping: the layer's `Glass` element vector
// is the formula, a unit of it is one mole of its silicon.

/// log10 of Gislason & Oelkers 2003's constant A_A (Eq. 1 as Aradottir et al.
/// 2013 quote it, `gislason-oelkers2003.md` A): 10^-5.6 mol of Si per cm^2 of
/// geometric surface per second, at 1 in the activity ratio below.
const GLASS_LOG_A_CM2: f64 = -5.6;
/// E_A, the activation energy of the same equation, J/mol: 25.5 kJ/mol (and
/// 25.5 again in Gudbrandsson et al. 2011, which quotes it: file B).
const GLASS_EA_J_MOL: f64 = 25.5e3;
/// The activity of Al+++ enters as (a_H+^3 / a_Al+++)^(1/3) = a_H+ a_Al+++^(-1/3):
/// the same file's Table 4 (Aradottir's TOUGHREACT conversion) prints the
/// orders n(H+) = 1.00 and n(Al+3) = -0.33. (The file's own algebra line reads
/// the Al term as first order inverse; that line is the extractor's, flagged
/// there as not a quotation, and it contradicts Table 4, which a rate of
/// 1e10 times more at any natural Al activity would also contradict. Taken: -1/3.)
const GLASS_N_AL: f64 = -1.0 / 3.0;

/// log10 of the glass rate constant at `t_k`, mol Si m^-2 s^-1 (A_A in m^2 and
/// the Arrhenius factor), for a_H+ = a_Al+++ = 1.
pub fn glass_log_k(t_k: f64) -> f64 {
    GLASS_LOG_A_CM2 + 4.0 - GLASS_EA_J_MOL / (R_GAS * t_k * LN10)
}

/// Gislason & Oelkers 2003 Eq. (1), the steady-state rate far from
/// equilibrium of basaltic glass dissolving, mol of Si per m^2 of GEOMETRIC
/// surface per second, at activity-pH `ph` and `la_al` = log10 a(Al+++).
/// Fitted by them to 6 to 50 C and pH 2 to 11 (150 C near neutral); the box
/// runs it over its own 273 to 373 K. The law carries no separate (1 - Omega):
/// the Al activity is how it feels the water.
pub fn glass_rate_m2(t_k: f64, ph: f64, la_al: f64) -> f64 {
    pow(10.0, glass_log_k(t_k) - ph + GLASS_N_AL * la_al)
}

/// The free ferrous iron of the water in the glass's Q (the glass reaction
/// releases Fe2+: `rate.rs` writes it as a product), mol/kg. The box does not
/// carry Fe(II): every ferrous iron a route releases is oxidised to goethite
/// as it is made, and goethite in equilibrium with air would put a(Fe++) near
/// 1e-24 (module doc), which would take the Fe term out of Q by four and a
/// half orders and leave the glass's saturation to the other six products.
// judgment: 2e-8 mol/kg, the field's dissolved Fe, not the goethite value.
// Gislason & Rettig 1986 (USGS OFR 87-49) Table 3, the cold basalt springs of
// NE Iceland, the "unacidified" Fe column (the dissolved iron, the acidified
// column adds what is on particles) for the ten 1983 springs: 0.020, 0.001,
// 0.000, 0.001, 0.002, 0.000, 0.000, 0.000, 0.003, 0.002 mg/L, median 0.001
// mg/L = 1.8e-8 mol/L. It keeps the Fe term in Q at what a real basalt water
// holds, which makes Q larger (the brake stronger) than 1e-24 would: the term
// is 0.19 log a(Fe++), -1.5 at 2e-8 (before the divalent activity
// coefficient) and -4.6 at 1e-24, so the choice moves log Q by 3.1.
const GLASS_FE_FREE_MOL_KG: f64 = 2.0e-8;

/// The cations of a glass as the box moves them: the oxide-forming elements it
/// gives up. Ti, P and every volatile (H, C, S, Cl, F, the noble gases) stay in
/// the glass, as ilmenite and apatite stay in a layer (their routes do not
/// exist): Gislason et al. 1996 Table 5 has Ti and P the least mobile (0.0011
/// and 0.034 of Na's).
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
struct Cat {
    si: i64,
    al: i64,
    fe3: i64,
    fe2: i64,
    mn: i64,
    mg: i64,
    ca: i64,
    na: i64,
    k: i64,
}

impl Cat {
    fn of(g: &Glass) -> Cat {
        let i = |e: El| g.el[e as usize];
        Cat {
            si: i(El::Si),
            al: i(El::Al),
            fe3: g.fe3,
            fe2: i(El::Fe) - g.fe3,
            mn: i(El::Mn),
            mg: i(El::Mg),
            ca: i(El::Ca),
            na: i(El::Na),
            k: i(El::K),
        }
    }

    /// Twice the oxygen of their oxides (SiO2, Al2O3, Fe2O3, FeO, MnO, MgO,
    /// CaO, Na2O, K2O).
    fn two_o(&self) -> i128 {
        4 * self.si as i128
            + 3 * (self.al + self.fe3) as i128
            + 2 * (self.fe2 + self.mn + self.mg + self.ca) as i128
            + (self.na + self.k) as i128
    }

    /// The charge of the base cations they release, eq.
    fn base_eq(&self) -> i64 {
        self.na + self.k + 2 * (self.mg + self.ca + self.mn)
    }
}

/// One piece of glass dissolving, in whole moles, and the species and solids
/// it becomes. Congruent: every element in `cat` leaves the glass together.
/// What the water then holds is the water's: Na+, K+, Mg++, Ca++, Mn++ and
/// H4SiO4. What it cannot hold the box holds as it holds the feldspars'
/// leavings: the Al as kaolinite (with its two Si per two Al; gibbsite for
/// the Al that has no Si left to go with) and the Fe as goethite, the ferrous
/// iron oxidised by the water's O2 (the box is open to it). The cations take
/// their charge's worth of H+ from the water (`p`), which carbonic acid
/// closes like every other route's.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
struct GlassPiece {
    cat: Cat,
    n_kao: i64,
    n_gib: i64,
    /// H4SiO4 made.
    n_si: i64,
    n_goe: i64,
    /// H+ taken, H2O taken (negative: made), O2 taken, glass oxygen taken.
    p: i64,
    w: i64,
    o2: i64,
    r_o: i64,
    /// Fe++ to the water: none with O2 (the ferrous iron is goethite), all the ferrous iron under an air without it (`ColumnModel::anoxic`).
    fe_aq: i64,
}

/// The piece of `g` that holds `k_si` moles of its silicon (all of it if `k_si`
/// is at least what the glass has): each element in the glass's proportion,
/// rounded to whole moles and never more than it holds, then trimmed by the
/// few moles that keep every coefficient of the balanced reaction a whole
/// number (an even oxygen count and an even water count, the ferrous iron in
/// fours for the oxidation 4 Fe++ + O2): the trimmed moles stay in the glass for
/// a later step. `None` if there is no silicon or the glass does not hold the
/// oxygen of its cations' oxides. (The oxic piece, as the tests call it; the column calls `glass_piece_with`.)
#[cfg(test)]
fn glass_piece(g: &Glass, k_si: i64) -> Option<GlassPiece> {
    glass_piece_with(g, k_si, false)
}

/// `glass_piece` under an air with O2 (`anoxic` false: the ferrous iron oxidised to goethite by the water's O2, in fours) or without it (`anoxic`
/// true, `ColumnModel::anoxic`): the ferrous iron leaves as Fe++ (taking its charge's worth of H+, as Mg++ does), only the ferric iron is
/// goethite, and no O2 is taken; the ferrous iron is not trimmed to fours.
fn glass_piece_with(g: &Glass, k_si: i64, anoxic: bool) -> Option<GlassPiece> {
    let have = Cat::of(g);
    if have.si <= 0 || k_si <= 0 || have.two_o() > 2 * g.el[El::O as usize] as i128 {
        return None;
    }
    let all = k_si >= have.si;
    let share = |n: i64| -> i64 {
        if all || n <= 0 {
            n.max(0)
        } else {
            let x = (n as i128 * k_si as i128 + have.si as i128 / 2) / have.si as i128;
            (x as i64).min(n)
        }
    };
    let mut c = Cat {
        si: if all { have.si } else { k_si },
        al: share(have.al),
        fe3: share(have.fe3),
        fe2: share(have.fe2),
        mn: share(have.mn),
        mg: share(have.mg),
        ca: share(have.ca),
        na: share(have.na),
        k: share(have.k),
    };
    if !anoxic {
        c.fe2 -= c.fe2 % 4;
    }
    if (c.al + c.fe3 + c.na + c.k) % 2 != 0 {
        if c.na > 0 {
            c.na -= 1;
        } else if c.k > 0 {
            c.k -= 1;
        } else if c.al > 0 {
            c.al -= 1;
        } else {
            c.fe3 -= 1;
        }
    }
    let n_kao = (c.al / 2).min(c.si / 2);
    let n_gib = c.al - 2 * n_kao;
    let n_si = c.si - 2 * n_kao;
    let (n_goe, fe_aq) = if anoxic { (c.fe3, c.fe2) } else { (c.fe3 + c.fe2, 0) };
    let p = c.base_eq() + 2 * fe_aq;
    let h = 4 * n_si + 4 * n_kao + 3 * n_gib + n_goe;
    debug_assert!((h - p) % 2 == 0);
    let w = (h - p) / 2;
    let o = 4 * n_si + 9 * n_kao + 3 * n_gib + 2 * n_goe;
    let r_o = (c.two_o() / 2) as i64;
    let o2 = if anoxic { 0 } else { c.fe2 / 4 };
    debug_assert_eq!(r_o + w + 2 * o2, o);
    Some(GlassPiece { cat: c, n_kao, n_gib, n_si, n_goe, p, w, o2, r_o, fe_aq })
}

/// Dissolve `pc` out of the layer's glass: the glass loses the elements and
/// its oxygen, the layer gains kaolinite, gibbsite and goethite, the reservoir
/// gains the dissolved ions and silicic acid and pays the H+, water and O2.
/// Returns the net moles of each aqueous species (negative: used), as the
/// reactions' ledger. Nothing changes on an error.
fn apply_glass(
    layer: &mut Layer,
    solution: &mut [i64; N_EL],
    pc: &GlassPiece,
) -> Result<[i128; N_AQ], ReactionError> {
    let c = &pc.cat;
    let g = layer.glass.ok_or(ReactionError::Layer(LayerError::Negative("glass element moles")))?;
    let mut ng = g;
    let mut take = |e: El, n: i64| ng.el[e as usize] -= n;
    take(El::Si, c.si);
    take(El::Al, c.al);
    take(El::Fe, c.fe3 + c.fe2);
    take(El::Mn, c.mn);
    take(El::Mg, c.mg);
    take(El::Ca, c.ca);
    take(El::Na, c.na);
    take(El::K, c.k);
    take(El::O, pc.r_o);
    ng.fe3 -= c.fe3;
    ng.check().map_err(ReactionError::Layer)?;
    let mut del = [0i128; N_EL];
    let mut put = |e: El, n: i64| del[e as usize] += n as i128;
    put(El::Na, c.na);
    put(El::K, c.k);
    put(El::Mg, c.mg);
    put(El::Ca, c.ca);
    put(El::Mn, c.mn);
    put(El::Fe, pc.fe_aq);
    put(El::Si, pc.n_si);
    put(El::H, 4 * pc.n_si - pc.p - 2 * pc.w);
    put(El::O, 4 * pc.n_si - pc.w - 2 * pc.o2);
    let mut after = *solution;
    for i in 0..N_EL {
        if del[i] == 0 {
            continue;
        }
        let a = solution[i] as i128 + del[i];
        if a < 0 {
            return Err(ReactionError::ShortSolution { el: ELS[i], have: solution[i], want: -del[i] });
        }
        after[i] = i64::try_from(a).map_err(|_| ReactionError::Overflow("solution moles"))?;
    }
    let mut nl = layer.clone();
    nl.add(Phase::Kaolinite, pc.n_kao).map_err(ReactionError::Layer)?;
    nl.add(Phase::Gibbsite, pc.n_gib).map_err(ReactionError::Layer)?;
    nl.add(Phase::Goethite, pc.n_goe).map_err(ReactionError::Layer)?;
    nl.glass = if ng.is_empty() { None } else { Some(ng) };
    nl.check().map_err(ReactionError::Layer)?;
    *layer = nl;
    *solution = after;
    let mut led = [0i128; N_AQ];
    led[Aq::Na as usize] = c.na as i128;
    led[Aq::K as usize] = c.k as i128;
    led[Aq::Mg as usize] = c.mg as i128;
    led[Aq::Ca as usize] = c.ca as i128;
    led[Aq::Mn2 as usize] = c.mn as i128;
    led[Aq::H4SiO4 as usize] = pc.n_si as i128;
    led[Aq::Hplus as usize] = -(pc.p as i128);
    led[Aq::H2O as usize] = -(pc.w as i128);
    led[Aq::O2aq as usize] = -(pc.o2 as i128);
    led[Aq::Fe2 as usize] = pc.fe_aq as i128;
    Ok(led)
}

/// What one mole of a glass's silicon does as it dissolves, per mole of Si, in
/// real numbers for the box's solve (the same balance as `glass_piece`).
struct GlassUnit {
    aq: [f64; N_AQ],
    alk: f64,
    sol: [f64; N_POOL],
}

#[cfg(test)]
fn glass_unit(g: &Glass) -> Option<GlassUnit> {
    glass_unit_with(g, false)
}

/// `glass_unit` with or without O2 in the air (`glass_piece_with`).
fn glass_unit_with(g: &Glass, anoxic: bool) -> Option<GlassUnit> {
    let c = Cat::of(g);
    if c.si <= 0 || c.two_o() > 2 * g.el[El::O as usize] as i128 {
        return None;
    }
    let s = c.si as f64;
    let r = |n: i64| n as f64 / s;
    let (al, fe3, fe2) = (r(c.al), r(c.fe3), r(c.fe2));
    let n_kao = (0.5 * al).min(0.5);
    let n_gib = al - 2.0 * n_kao;
    let n_si = 1.0 - 2.0 * n_kao;
    let (n_goe, fe_aq) = if anoxic { (fe3, fe2) } else { (fe3 + fe2, 0.0) };
    let p = if anoxic { r(c.base_eq()) + 2.0 * fe_aq } else { r(c.base_eq()) };
    let w = 0.5 * (4.0 * n_si + 4.0 * n_kao + 3.0 * n_gib + n_goe - p);
    let mut aq = [0.0f64; N_AQ];
    aq[Aq::Na as usize] = r(c.na);
    aq[Aq::K as usize] = r(c.k);
    aq[Aq::Mg as usize] = r(c.mg);
    aq[Aq::Ca as usize] = r(c.ca);
    aq[Aq::Mn2 as usize] = r(c.mn);
    aq[Aq::H4SiO4 as usize] = n_si;
    aq[Aq::Hplus as usize] = -p;
    aq[Aq::H2O as usize] = -w;
    if anoxic {
        aq[Aq::Fe2 as usize] = fe_aq;
    } else {
        aq[Aq::O2aq as usize] = -0.25 * fe2;
    }
    let alk: f64 = Aq::ALL.iter().map(|&a| alk_weight(a) as f64 * aq[a as usize]).sum();
    let mut sol = [0.0f64; N_POOL];
    sol[0] = n_kao;
    sol[1] = n_goe;
    Some(GlassUnit { aq, alk, sol })
}

/// A layer's glass as the step sees it: the moles of its silicon, its
/// geometric surface, and what a mole of that silicon does.
struct GlassAct {
    n_si: i64,
    /// The moles of Si the step may take: all it holds, or the share a `Front` lets through (`Active::cap`).
    cap_si: f64,
    area: f64,
    unit: GlassUnit,
}

/// Geometric surface of a glass of grains `grain_m` across, m^2: the area of
/// spheres over their volume (6 / d) times the glass's volume, its mass over
/// `GLASS_DENSITY_G_CM3` (the density `island.rs` and `quench.rs` use). The
/// surface is held per mole of Si as the glass dissolves (every remaining
/// mole keeps its grain size), as the minerals' is.
// judgment: GEOMETRIC, not BET. The rate law is a geometric rate (Aradottir's
// Fig. 1 caption: "Geometric dissolution rates", file A) and the minerals'
// areas here are geometric; a BET area of the glass (15,330 cm^2/g is the
// one Table 4 lists, a ground lab powder) would be about 1000 times the
// geometric 2 cm^2/g of 1 mm grains and would only make the glass faster.
pub fn glass_area_m2(g: &Glass, grain_m: f64) -> f64 {
    6.0 / grain_m * glass_mass_g(g) / GLASS_DENSITY_G_CM3 * 1.0e-6
}

fn glass_act(layer: &Layer, grain: f64, anoxic: bool) -> Option<GlassAct> {
    let g = layer.glass.as_ref()?;
    let unit = glass_unit_with(g, anoxic)?;
    let n_si = g.el[El::Si as usize];
    Some(GlassAct { n_si, cap_si: n_si as f64, area: glass_area_m2(g, grain), unit })
}

/// Thickness of a layer, m: `Layer::thickness_m`, and for a layer holding
/// glass (which that refuses: no density model is sourced) the crystalline
/// volume plus the glass's mass over `GLASS_DENSITY_G_CM3`.
pub(crate) fn layer_thickness_m(layer: &Layer, area_m2: f64) -> Option<f64> {
    match &layer.glass {
        Some(g) if !g.is_empty() => {
            if !(area_m2 > 0.0 && area_m2.is_finite()) || layer.porosity_pm >= 1000 {
                return None;
            }
            let mut bare = layer.clone();
            bare.glass = None;
            let v_cm3 = bare.solid_volume_cm3()? + glass_mass_g(g) / GLASS_DENSITY_G_CM3;
            Some(v_cm3 * 1e-6 / ((1000 - layer.porosity_pm) as f64 / 1000.0) / area_m2)
        }
        _ => layer.thickness_m(area_m2),
    }
}

// ---------------------------------------------------------------------------
// Routes: which rate row and which reactions weather each phase
// ---------------------------------------------------------------------------

#[derive(Clone, Copy, PartialEq, Eq)]
enum Kind {
    Plain,
    /// Albite and anorthite weather as one plagioclase: a single rate row
    /// chosen by the pool's anorthite fraction, both end members dissolving at
    /// the same fractional rate.
    Plag,
    Calcite,
    Aragonite,
    Dolomite,
}

struct Route {
    phase: Phase,
    row: Mineral,
    /// Reactions run together, each with its extent per bundle. A bundle takes
    /// whole moles of the phase (`Stoich::phase` of them).
    bundle: &'static [(&'static str, i64)],
    kind: Kind,
}

const fn route(phase: Phase, row: Mineral, bundle: &'static [(&'static str, i64)], kind: Kind) -> Route {
    Route { phase, row, bundle, kind }
}

const FE2_OX: &str = "ferrous iron to goethite: oxidation";
const NR: usize = 23;

// judgment (the whole table): which P&K row stands for which phase, and the
// product each weathers to. Rows: ferrosilite takes Bronzite (the Mg-Fe
// orthopyroxene row; no ferrosilite row exists), hedenbergite takes Augite (no
// hedenbergite row), annite takes Biotite, aragonite takes Calcite (P&K has no
// aragonite row; the file says so). Products: the reaction.rs weathering entry
// that exists (kaolinite for feldspars and micas, goethite for iron), else
// the congruent dissolution with the ferrous iron oxidised to goethite
// (`FE2_OX`: the box is open to O2). Magnetite goes to hematite in place (no
// solute), kaolinite to gibbsite by desilication at the kaolinite dissolution
// rate (the dissolved Al is taken to precipitate as gibbsite at once; only the
// Si leaves). Per-mole basis of the rate rows: P&K do not print the formula
// unit of a pyroxene row, so the rate per mole of the phase as `phase.rs`
// writes it (Mg2Si2O6 for enstatite) is used.
static ROUTES: [Route; NR] = [
    route(Phase::Forsterite, Mineral::Forsterite, &[("forsterite: weathering by carbonic acid", 1)], Kind::Plain),
    route(Phase::Fayalite, Mineral::Fayalite, &[("fayalite to goethite: oxidising weathering", 1)], Kind::Plain),
    route(Phase::Enstatite, Mineral::Enstatite, &[("enstatite: congruent dissolution", 1)], Kind::Plain),
    route(
        Phase::Ferrosilite,
        Mineral::Bronzite,
        &[("ferrosilite: congruent dissolution", 2), (FE2_OX, 1)],
        Kind::Plain,
    ),
    route(Phase::Diopside, Mineral::Diopside, &[("diopside: weathering by carbonic acid", 1)], Kind::Plain),
    route(
        Phase::Hedenbergite,
        Mineral::Augite,
        &[("hedenbergite: congruent dissolution", 4), (FE2_OX, 1)],
        Kind::Plain,
    ),
    route(
        Phase::Albite,
        Mineral::Albite,
        &[("albite to kaolinite: weathering by carbonic acid", 1)],
        Kind::Plag,
    ),
    route(
        Phase::Anorthite,
        Mineral::Anorthite,
        &[("anorthite to kaolinite: weathering by carbonic acid", 1)],
        Kind::Plag,
    ),
    route(
        Phase::KFeldspar,
        Mineral::KFeldspar,
        &[("k-feldspar to kaolinite: weathering by carbonic acid", 1)],
        Kind::Plain,
    ),
    route(Phase::Quartz, Mineral::Quartz, &[("quartz: congruent dissolution", 1)], Kind::Plain),
    route(Phase::Muscovite, Mineral::Muscovite, &[("muscovite to kaolinite: weathering", 1)], Kind::Plain),
    route(Phase::Phlogopite, Mineral::Phlogopite, &[("phlogopite to kaolinite: weathering", 1)], Kind::Plain),
    route(
        Phase::Annite,
        Mineral::Biotite,
        &[("annite to kaolinite and goethite: oxidising weathering", 1)],
        Kind::Plain,
    ),
    route(Phase::Tremolite, Mineral::Tremolite, &[("tremolite: congruent dissolution", 1)], Kind::Plain),
    route(Phase::Magnetite, Mineral::Magnetite, &[("magnetite to hematite: oxidation", 1)], Kind::Plain),
    route(Phase::Kaolinite, Mineral::Kaolinite, &[("kaolinite to gibbsite: desilication", 1)], Kind::Plain),
    route(Phase::Calcite, Mineral::Calcite, &[("calcite: dissolution by carbonic acid", 1)], Kind::Calcite),
    route(Phase::Aragonite, Mineral::Calcite, &[("aragonite: dissolution by carbonic acid", 1)], Kind::Aragonite),
    route(
        Phase::Dolomite,
        Mineral::DolomiteSedimentary,
        &[("dolomite: dissolution by carbonic acid", 1)],
        Kind::Dolomite,
    ),
    route(Phase::Gypsum, Mineral::Gypsum, &[("gypsum: congruent dissolution", 1)], Kind::Plain),
    route(Phase::Anhydrite, Mineral::Anhydrite, &[("anhydrite: congruent dissolution", 1)], Kind::Plain),
    route(Phase::Halite, Mineral::Halite, &[("halite: congruent dissolution", 1)], Kind::Plain),
    // The feldspathoid the norm places when `norm::norm_moles_with` is asked to (R1): P&K's own Nepheline row (Table 18), LLNL's nepheline for
    // its saturation (`LLNL_NEPHELINE`), weathering to kaolinite as the feldspars do (its Si : Al of 1 : 1 is kaolinite's, so no silica leaves).
    // Leucite has a P&K row and a phase but no route: LLNL has no leucite, so no constant for its saturation (module doc "Feldspathoids").
    route(
        Phase::Nepheline,
        Mineral::Nepheline,
        &[("nepheline to kaolinite: weathering by carbonic acid", 1)],
        Kind::Plain,
    ),
];

/// Whether `weather` moves this phase: it has a route and a molar volume (the
/// area of a grain needs one).
pub fn weathers(p: Phase) -> bool {
    ROUTES.iter().any(|r| r.phase == p) && molar_volume(p).is_some()
}

/// Net per-bundle stoichiometry of a route.
#[derive(Clone, Copy)]
struct Stoich {
    /// Moles of the route's phase consumed per bundle.
    phase: i64,
    /// Net production of each aqueous species per bundle.
    aq: [i64; N_AQ],
    /// Alkalinity gained per bundle, eq: the proton condition HCO3- + 2 CO3--
    /// + OH- + Al(OH)4- + HS- - H+.
    alk: i64,
    /// Net moles of each `POOL` solid the bundle makes (negative: uses).
    sol: [i64; N_POOL],
}

fn alk_weight(a: Aq) -> i64 {
    match a {
        Aq::HCO3 | Aq::OHminus | Aq::AlOH4 | Aq::HS => 1,
        Aq::CO3 => 2,
        Aq::Hplus => -1,
        _ => 0,
    }
}

/// Add `n` moles of `p` to a pool vector if `p` is a pool solid.
fn add_pool(sol: &mut [i64; N_POOL], p: Phase, n: i64) {
    if let Some(i) = POOL.iter().position(|&q| q == p) {
        sol[i] += n;
    }
}

fn reaction_of(name: &str) -> &'static Reaction {
    by_name(name).unwrap_or_else(|| panic!("weather route names a reaction that does not exist: {name:?}"))
}

fn stoich_of(r: &Route) -> Stoich {
    stoich_of_bundle(r, r.bundle)
}

/// THE AIR WITHOUT OXYGEN: the bundle route `i` runs (`ColumnModel::anoxic`). With O2 the table's. Without, the iron is not oxidised:
///  * fayalite, ferrosilite, hedenbergite: the table's congruent dissolution (Fe++ and silica to the water);
///  * annite: its congruent dissolution with its Al held as kaolinite, as the oxic route holds it (2 annite + 14 H+ = kaolinite + 6 Fe++ + 2 K+ +
///    4 H4SiO4 - H2O: "annite: congruent dissolution" twice, "kaolinite: congruent dissolution" once backwards), on Biotite's P&K row as before;
///  * magnetite: its congruent dissolution with its ferric iron kept as goethite (Fe3O4 + 2 H+ = Fe++ + 2 FeOOH: "magnetite: congruent
///    dissolution" once, "goethite: congruent dissolution" twice backwards), on Magnetite's P&K row as before: the ferrous third leaves, the
///    ferric two thirds were never the air's to give;
///  * everything else (no iron, or the iron already ferric) as with O2.
fn route_bundle(i: usize, anoxic: bool) -> &'static [(&'static str, i64)] {
    let r = &ROUTES[i];
    if !anoxic {
        return r.bundle;
    }
    match r.phase {
        Phase::Fayalite => &[("fayalite: congruent dissolution", 1)],
        Phase::Ferrosilite => &[("ferrosilite: congruent dissolution", 1)],
        Phase::Hedenbergite => &[("hedenbergite: congruent dissolution", 1)],
        Phase::Annite => &[("annite: congruent dissolution", 2), ("kaolinite: congruent dissolution", -1)],
        Phase::Magnetite => &[("magnetite: congruent dissolution", 1), ("goethite: congruent dissolution", -2)],
        _ => r.bundle,
    }
}

/// Per bundle of the phase's route under an air without O2 (`route_bundle`): (moles of the phase consumed, net moles of each aqueous species
/// produced), for checking the anoxic table against the reactions.
pub fn route_stoich_anoxic(p: Phase) -> Option<(i64, [i64; N_AQ])> {
    ROUTES.iter().position(|r| r.phase == p).map(|i| {
        let s = stoich_of_bundle(&ROUTES[i], route_bundle(i, true));
        (s.phase, s.aq)
    })
}

/// Per bundle of a sink under an air without O2 (`SINKS_ANOXIC`): (moles of its phase made, net moles of each aqueous species produced).
pub fn sink_stoich_anoxic(p: Phase) -> Option<(i64, [i64; N_AQ])> {
    SINKS_ANOXIC.iter().find(|r| r.phase == p).map(|r| {
        let s = sink_stoich_of(r);
        (s.phase, s.aq)
    })
}

fn stoich_of_bundle(r: &Route, bundle: &[(&'static str, i64)]) -> Stoich {
    let mut s = Stoich { phase: 0, aq: [0; N_AQ], alk: 0, sol: [0; N_POOL] };
    for &(name, mult) in bundle {
        for &(sp, c) in reaction_of(name).terms {
            match sp {
                Species::Phase(p) if p == r.phase => {
                    s.phase -= c * mult;
                    add_pool(&mut s.sol, p, c * mult);
                }
                Species::Phase(p) => add_pool(&mut s.sol, p, c * mult),
                Species::Aq(a) => {
                    s.aq[a as usize] += c * mult;
                    s.alk += alk_weight(a) * c * mult;
                }
                Species::Glass => unreachable!("no route holds a glass term"),
            }
        }
    }
    assert!(s.phase > 0, "route of {:?} does not consume its own phase", r.phase);
    s
}

/// Net stoichiometry of a sink bundle: `phase` is the moles of the sink's
/// phase MADE per bundle (positive), `aq` the net production of each aqueous
/// species (negative: taken from the water), `alk` the alkalinity gained.
fn sink_stoich_of(r: &SinkRoute) -> Stoich {
    let mut s = Stoich { phase: 0, aq: [0; N_AQ], alk: 0, sol: [0; N_POOL] };
    for &(name, mult) in r.bundle {
        for &(sp, c) in reaction_of(name).terms {
            match sp {
                Species::Phase(p) if p == r.phase => {
                    s.phase += c * mult;
                    add_pool(&mut s.sol, p, c * mult);
                }
                Species::Phase(p) => add_pool(&mut s.sol, p, c * mult),
                Species::Aq(a) => {
                    s.aq[a as usize] += c * mult;
                    s.alk += alk_weight(a) * c * mult;
                }
                Species::Glass => unreachable!("no sink holds a glass term"),
            }
        }
    }
    assert!(s.phase > 0, "sink of {:?} does not make its own phase", r.phase);
    s
}

/// Per bundle of a sink: (moles of its phase made, net moles of each aqueous
/// species produced, negative for those it takes), for checking the table of
/// sinks against the reactions.
pub fn sink_stoich(p: Phase) -> Option<(i64, [i64; N_AQ])> {
    SINKS.iter().find(|r| r.phase == p).map(|r| {
        let s = sink_stoich_of(r);
        (s.phase, s.aq)
    })
}

/// The phases the box has a route for (whether or not each has a molar volume).
pub fn route_phases() -> Vec<Phase> {
    ROUTES.iter().map(|r| r.phase).collect()
}

/// Per bundle of the phase's route: (moles of the phase consumed, net moles of
/// each aqueous species produced). For checking the table against the
/// reactions.
pub fn route_stoich(p: Phase) -> Option<(i64, [i64; N_AQ])> {
    ROUTES.iter().find(|r| r.phase == p).map(|r| {
        let s = stoich_of(r);
        (s.phase, s.aq)
    })
}

/// P&K plagioclase row for an anorthite mole fraction `x`, by the IUGS
/// divisions the row names use (albite An0-10, oligoclase 10-30, andesine
/// 30-50, labradorite 50-70, bytownite 70-90, anorthite 90-100).
// judgment: the division limits are the textbook definitions of the names; the
// file's P&K extract gives no An content for its rows, only the names.
pub fn plagioclase_row(x_an: f64) -> Mineral {
    if x_an < 0.10 {
        Mineral::Albite
    } else if x_an < 0.30 {
        Mineral::Oligoclase
    } else if x_an < 0.50 {
        Mineral::Andesine
    } else if x_an < 0.70 {
        Mineral::Labradorite
    } else if x_an < 0.90 {
        Mineral::Bytownite
    } else {
        Mineral::Anorthite
    }
}

// ---------------------------------------------------------------------------
// The box
// ---------------------------------------------------------------------------

/// What the box runs under.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Setting {
    /// Temperature of the water and rock, K (273-373).
    pub t_k: f64,
    /// Water through the box, m per year over `area_m2`.
    pub runoff_m_per_yr: f64,
    /// CO2 partial pressure the water is open to, atm.
    pub p_co2_atm: f64,
    /// The footprint of the layer, m^2: the area the runoff is collected over.
    pub area_m2: f64,
    /// Fixed step, years (the run is cut into equal steps no longer than it).
    pub dt_years: f64,
}

/// Why a run stopped before its years were up.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Stop {
    /// The reservoir `solution` ran out of this element in the step.
    Starved(El),
}

// ---------------------------------------------------------------------------
// The solver says whether it converged (THE SOLVER CONVERGES OR SAYS SO)
// ---------------------------------------------------------------------------

/// The iterative loops of a layer's step that can end at a cap without meeting their tolerance, as `Conv` indexes them. The bisections
/// whose bracket always holds a root (`solve_theta`, `solve_sink`, the carbonates' own, `Carb::solve`, `solve_closed`) end at their
/// resolution by construction and are not here.
pub const L_SWEEP: usize = 0;
pub const L_GLASS: usize = 1;
pub const L_CARB: usize = 2;
pub const L_PH: usize = 3;
pub const L_BOUND: usize = 4;
pub const N_LOOPS: usize = 5;
/// What each loop's residual is measured in.
pub const LOOP_UNITS: [&str; N_LOOPS] = [
    "sweeps: the largest move of one unknown in the last sweep (a group's theta, the glass's rate over its cap, a sink's extent in 1e-3 mol/kg)",
    "glass: |r - rate(r)| over the glass's cap of the step (a fraction)",
    "carbonate passes: the largest move of a species' carbonate output between the last two passes, over that species' total made (a fraction)",
    "pH solve: |pH of the water the alkalinity gives - the pH tried| at the pH the bisection ended on (pH units)",
    "pH bound: how far the balanced pH lies beyond the bracket's end (pH units)",
];

/// The tolerance of the carbonate passes (the sweeps' `SWEEP_TOL`).
// judgment: 1e-9, the sweeps' own. The passes had no tolerance (a fixed 4); one number for the one fixed point as for the other.
const CARB_TOL: f64 = 1e-9;
/// The passes of the carbonates against the silicates that run whatever the switch says (what they always ran).
const CARB_PASSES_PLAIN: usize = 4;
/// The most passes of the carbonates against the silicates when the switch asks them to converge (4 is what they always ran).
// judgment: 40. Where the plain passes close it is by a ratio of 0.3 to 0.4 a pass (a hundredth of the output moves in the fourth); where a layer closed
// to CO2 sees its own carbon but not its own calcium they alternate between two outputs; the accelerated passes close in a few. 40 is far past 1e-9 at 0.5.
const CARB_PASSES_MAX: usize = 40;
/// The pH solve is met when the water's pH at the pH tried is within this of it.
// judgment: 1e-6 pH, 350 times the bracket's resolution (12 / 2^32 = 2.8e-9). A continuous g is under the resolution times its slope (about
// 1); a g that jumps over zero at a discontinuity (the inner loops' unmet state) is not.
const PH_RES_TOL: f64 = 1e-6;

/// What the iterative loops of a run did: how many steps ended with a loop unmet, and how far off the worst was. A step counts once
/// however many layers or loops were unmet in it. The evaluation that gave a layer's answer is the one that counts (`steps_by_loop`,
/// `worst_by_loop`); every evaluation of the pH solve (a trial) is counted besides (`trial_*`).
#[derive(Clone, Copy, Debug, PartialEq, Default)]
pub struct Conv {
    /// Steps counted.
    pub steps: u32,
    /// Steps in which any loop was unmet in the answer's evaluation, or the pH solve was (`L_PH`, `L_BOUND`).
    pub unconverged_steps: u32,
    /// Of those, per loop (`L_*`; a step with two loops unmet is in both).
    pub steps_by_loop: [u32; N_LOOPS],
    /// The worst residual an answer's evaluation ended with, per loop, in the loop's units (`LOOP_UNITS`), over all the steps, met or not.
    pub worst_by_loop: [f64; N_LOOPS],
    /// Evaluations of the pH solve (33 per layer-step) and those whose sweeps or passes ended unmet, and the steps in which at least one was (the
    /// sign of the pH solve's g was read at an unmet state there, whether or not the answer's own evaluation met its tolerance).
    pub trial_evals: u64,
    pub trial_unconverged: u64,
    pub trial_steps: u32,
    /// With the switch on: evaluations the plain sweeps left unmet that the converging solver took over and met, and the sweeps it spent in all.
    pub trial_rescued: u64,
    pub extra_sweeps: u64,
    /// THE AIR IN THE ROCK (`ColumnModel::gas`): outer solves on the layers' CO2 pressures run, those that ended at `GAS_TURNS_MAX` turns without the largest
    /// relative change under `GAS_TOL` (never silent), and the worst last change over the solves (a fraction).
    pub gas_solves: u32,
    pub gas_unmet: u32,
    pub gas_worst: f64,
}

impl Conv {
    /// Add `o`'s counts and take the worse of the residuals.
    pub fn add(&mut self, o: &Conv) {
        self.steps += o.steps;
        self.unconverged_steps += o.unconverged_steps;
        for l in 0..N_LOOPS {
            self.steps_by_loop[l] += o.steps_by_loop[l];
            self.worst_by_loop[l] = self.worst_by_loop[l].max(o.worst_by_loop[l]);
        }
        self.trial_evals += o.trial_evals;
        self.trial_unconverged += o.trial_unconverged;
        self.trial_steps += o.trial_steps;
        self.trial_rescued += o.trial_rescued;
        self.extra_sweeps += o.extra_sweeps;
        self.gas_solves += o.gas_solves;
        self.gas_unmet += o.gas_unmet;
        self.gas_worst = self.gas_worst.max(o.gas_worst);
    }
}

/// What one evaluation of the saturation passes (`Ctx::eval`) ended with.
#[derive(Clone, Copy, Debug, Default)]
struct EvConv {
    /// The worst last-sweep move over the evaluation's silicate passes, and whether any of them ended at its cap with a move of `SWEEP_TOL` or more.
    sweep_res: f64,
    sweep_open: bool,
    /// The worst `|r - rate(r)|` over cap of the glass's fixed point after it, and the times the plain substitution failed and the bisection ran.
    glass_res: f64,
    glass_bisect: u32,
    /// The carbonates' last pass's move (relative), and whether it was over `CARB_TOL`.
    carb_res: f64,
    carb_open: bool,
    /// The plain sweeps left the state unmet and the converging solver took over (`ColumnModel::converge`), and the sweeps it spent.
    rescued: bool,
    extra_sweeps: u32,
}

impl EvConv {
    fn open(&self) -> bool {
        self.sweep_open || self.carb_open
    }
}

/// What a run did.
#[derive(Clone, PartialEq)]
pub struct Export {
    /// Everything withdrawn from the reservoir with the runoff, element moles:
    /// the water, the CO2 dissolved in it, and the dissolved load.
    pub out: [i64; N_EL],
    /// The dissolved load by species, net moles produced by the reactions
    /// (index `Aq as usize`): Na+, Ca++, HCO3-, H4SiO4 ... The water is not
    /// in it.
    pub load: [i64; N_AQ],
    /// Moles of water that left.
    pub water_mol: i64,
    /// CO2(aq) the reactions took from the water (what the rock consumed).
    pub co2_consumed: i64,
    /// Years run, steps taken.
    pub years: f64,
    pub steps: u32,
    /// The box water's pH at the first step, the last, and the mean of all.
    pub ph_first: f64,
    pub ph_last: f64,
    pub ph_mean: f64,
    /// Steps (of `steps`) in which a layer's pH solve ended at one of its bounds, 1 or 13 (`PH_LO`, `PH_HI`: the solver brackets the pH in
    /// (1, 13) and bisects; a root outside leaves the bracket's end, within the solver's own resolution 12 / 2^32 of it). Such a step's pH is the
    /// bound's, not the water's: the true pH is beyond it and every rate, saturation and carbon number of that layer in that step was read at the bound.
    /// A column counts a step once however many of its layers were at a bound (`StagePoint::ph_bound` says which, for the first step). R4 of the
    /// water-in-the-rock design: the bound says when it binds. It changes no number.
    pub ph_bound_steps: u32,
    /// Pore-water residence time, years (porosity x thickness / runoff), if the
    /// layer's thickness is known; for `weather_column` the sum over its layers
    /// (the time down the whole column). The quasi-steady box wants this well
    /// under `dt_years`.
    pub flush_years: Option<f64>,
    pub stop: Option<Stop>,
    /// The first step's water: Omega of each silicate phase that was active
    /// (a plagioclase's two end members share one), the total dissolved
    /// aluminium (Al+++ and its four LLNL hydroxy species) and silica in
    /// mol/kg, and the share of the alkalinity the LLNL complexes (H3SiO4-,
    /// the Ca, Mg and Na carbonate complexes) carry, which the pH solve does
    /// not feed back (the pH is the carbonate-only one, as the tests pin).
    pub omega_first: Vec<(Phase, f64)>,
    pub al_first: f64,
    pub si_first: f64,
    pub complexed_alk_first: f64,
    /// `weather_column` only: the reservoir the run did not use (`weather`
    /// leaves its remainder in the `solution` it was given and reports zeros
    /// here). Layers + `unspent` + `out` equal layers + the reservoir given.
    pub unspent: [i64; N_EL],
    /// `weather_column` only: the first step's water as each layer, top
    /// first, left it.
    pub profile: Vec<StagePoint>,
    /// `weather_column` only: why the call was refused, if it was. Everything
    /// before the failing step stays done and accounted for.
    pub refused: Option<WeatherError>,
    /// `weather_column_with` only, with the sinks on: the moles of each
    /// secondary phase (opal, smectite, calcite, Montmor-Ca, analcime) the
    /// column made over the run,
    /// and their Omega at the first step in the water leaving the bottom layer
    /// (1 where the sink held the water at saturation, below 1 where the
    /// water never reached it, above 1 where the layer's solids could not pay
    /// for the sink, as smectite's Al and Fe may not).
    pub sunk: Vec<(Phase, i64)>,
    pub omega_sinks_first: Vec<(Phase, f64)>,
    /// Moles of the layers' glass silicon the run dissolved (the glass's
    /// other elements in its proportion, `GlassPiece`).
    pub glass_si: i64,
    /// Which iterative loops of the solver ended without meeting their tolerance, in how many steps and by how much (`Conv`). It changes no number.
    /// `Debug` leaves it out: the rock front's digest test hashes the text `Debug` prints, which is the text it printed before this field.
    pub conv: Conv,
    /// `ColumnModel::gas` only: the layers' own air, what each took from it, and how the solve for the pressures ended (`GasReport`; empty with the gas
    /// off). `Debug` leaves it out, as `conv`.
    pub gas: GasReport,
    /// `ColumnModel::anoxic` only: the ferrous iron of the water leaving the bottom layer at the first step (`FeWater`; None with O2). `Debug`
    /// leaves it out, as `conv`.
    pub fe_first: Option<FeWater>,
}

/// THE AIR WITHOUT OXYGEN (`ColumnModel::anoxic`): the ferrous iron of a water and the Fe(II) phases it is over or under.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct FeWater {
    /// Total dissolved Fe(II), mol/kg, and the share of it that is free Fe++ (the rest FeHCO3+, FeCO3(aq), FeOH+).
    pub fe_mol_kg: f64,
    pub free_share: f64,
    /// Activity pH.
    pub ph: f64,
    /// log10 Omega of siderite and greenalite (sinks), minnesotaite (reported only) and fayalite (a route's) in that water.
    pub log_omega: [f64; 4],
}

impl std::fmt::Debug for Export {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_struct("Export")
            .field("out", &self.out)
            .field("load", &self.load)
            .field("water_mol", &self.water_mol)
            .field("co2_consumed", &self.co2_consumed)
            .field("years", &self.years)
            .field("steps", &self.steps)
            .field("ph_first", &self.ph_first)
            .field("ph_last", &self.ph_last)
            .field("ph_mean", &self.ph_mean)
            .field("ph_bound_steps", &self.ph_bound_steps)
            .field("flush_years", &self.flush_years)
            .field("stop", &self.stop)
            .field("omega_first", &self.omega_first)
            .field("al_first", &self.al_first)
            .field("si_first", &self.si_first)
            .field("complexed_alk_first", &self.complexed_alk_first)
            .field("unspent", &self.unspent)
            .field("profile", &self.profile)
            .field("refused", &self.refused)
            .field("sunk", &self.sunk)
            .field("omega_sinks_first", &self.omega_sinks_first)
            .field("glass_si", &self.glass_si)
            .finish()
    }
}

impl Export {
    /// An export of nothing: no steps, nothing out.
    fn new(flush_years: Option<f64>) -> Export {
        Export {
            out: [0; N_EL],
            load: [0; N_AQ],
            water_mol: 0,
            co2_consumed: 0,
            years: 0.0,
            steps: 0,
            ph_first: f64::NAN,
            ph_last: f64::NAN,
            ph_mean: f64::NAN,
            ph_bound_steps: 0,
            flush_years,
            stop: None,
            omega_first: Vec::new(),
            al_first: f64::NAN,
            si_first: f64::NAN,
            complexed_alk_first: f64::NAN,
            unspent: [0; N_EL],
            profile: Vec::new(),
            refused: None,
            sunk: Vec::new(),
            omega_sinks_first: Vec::new(),
            glass_si: 0,
            conv: Conv::default(),
            gas: GasReport::default(),
            fe_first: None,
        }
    }
}

/// What can stop `weather` before it starts or mid-way, with nothing changed
/// by the failing step.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum WeatherError {
    /// A setting outside its range; the string says which.
    Setting(&'static str),
    Layer(LayerError),
    Reaction(ReactionError),
    /// A mole count would leave an `i64`.
    Overflow(&'static str),
}

impl std::fmt::Display for WeatherError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            WeatherError::Setting(s) => write!(f, "bad weathering setting: {s}"),
            WeatherError::Layer(e) => write!(f, "invalid layer: {e}"),
            WeatherError::Reaction(e) => write!(f, "reaction refused: {e}"),
            WeatherError::Overflow(s) => write!(f, "integer overflow in {s}"),
        }
    }
}

impl std::error::Error for WeatherError {}

/// Seconds in a year. judgment: the Julian year, 365.25 days.
pub const YEAR_S: f64 = 365.25 * 86400.0;
/// Molar mass of water, g/mol (CIAAW 2024 H and O, `oxide::aw`).
pub const M_H2O: f64 = 2.0 * aw::H + aw::O;
/// Density of the water, kg/m^3. judgment: 1000 (the real density runs 0.9997
/// to 0.9970 over 4 to 25 C).
const RHO_W: f64 = 1000.0;

/// The water of one step, mol: the runoff of `dt` years, rounded to a whole
/// mole (`weather` and `feed` both use this one number).
fn step_water_mol(set: &Setting, dt: f64) -> i128 {
    (set.runoff_m_per_yr * set.area_m2 * RHO_W * dt * 1000.0 / M_H2O).round() as i128
}

/// The equal steps a run of `years` is cut into: (count, length in years).
fn steps_of(set: &Setting, years: f64) -> (u32, f64) {
    let n = (years / set.dt_years).ceil().max(1.0);
    (n as u32, years / n)
}

/// A reservoir of rain water and air for a run of `years`: the element moles
/// the box will draw its water from (exactly the water its steps will take),
/// plus CO2 and O2 headroom of 1 mol per 100 mol of water each (0.55 mol per
/// kg, well above any weathering takes).
// judgment: the headroom is not a physical content, only a bound the reactions
// cannot reach; the book is exact however much is supplied.
pub fn feed(set: &Setting, years: f64) -> [i64; N_EL] {
    let (n, dt) = steps_of(set, years);
    let n_w = n as i128 * step_water_mol(set, dt);
    let c = (n_w as f64 * 0.01).ceil() as i128 + 16;
    let sat = |x: i128| i64::try_from(x).unwrap_or(i64::MAX);
    let mut s = [0i64; N_EL];
    s[El::H as usize] = sat(2 * n_w);
    s[El::C as usize] = sat(c);
    s[El::O as usize] = sat(n_w + 4 * c);
    s
}

struct Active {
    route: usize,
    n: i64,
    /// The moles of the phase the step may take: what the layer holds (`n`), or, in coherent rock under a `Front`, that times the share the
    /// front's surface and speed let through in the step (module doc, "The rock front").
    cap: f64,
    area: f64,
    st: Stoich,
    /// The tracked ions (Na+, K+, Ca++, Mg++, H4SiO4) the route leaves in the
    /// water per mole of the phase.
    ion: [f64; N_ION],
}

impl Active {
    fn new(route: usize, n: i64, area: f64, st: Stoich) -> Active {
        let mut ion = [0.0; N_ION];
        for j in 0..N_ION {
            ion[j] = st.aq[ION_AQ[j] as usize] as f64 / st.phase as f64;
        }
        Active { route, n, cap: n as f64, area, st, ion }
    }
}

/// How a phase meets saturation.
#[derive(Clone, Copy)]
enum Sat {
    /// Taken as far from equilibrium (Omega 0): the Fe silicates (module doc),
    /// the oxides, the salts.
    Far,
    /// A silicate with an LLNL dissolution (`DISS` index).
    Diss(usize),
    /// Kaolinite, whose Omega is its desilication to gibbsite.
    Kaolinite,
}

fn sat_of(p: Phase, anoxic: bool) -> Sat {
    match p {
        // THE AIR WITHOUT OXYGEN: the ferrous silicates leave their Fe++ in the water, which then holds them to their LLNL saturation.
        Phase::Fayalite if anoxic => Sat::Diss(D_FAYALITE),
        Phase::Ferrosilite if anoxic => Sat::Diss(D_FERROSILITE),
        Phase::Hedenbergite if anoxic => Sat::Diss(D_HEDENBERGITE),
        Phase::Annite if anoxic => Sat::Diss(D_ANNITE),
        Phase::Magnetite if anoxic => Sat::Diss(D_MAGNETITE),
        Phase::Albite => Sat::Diss(D_ALBITE),
        Phase::Anorthite => Sat::Diss(D_ANORTHITE),
        Phase::KFeldspar => Sat::Diss(D_KFELD),
        Phase::Forsterite => Sat::Diss(D_FORSTERITE),
        Phase::Enstatite => Sat::Diss(D_ENSTATITE),
        Phase::Diopside => Sat::Diss(D_DIOPSIDE),
        Phase::Quartz => Sat::Diss(D_QUARTZ),
        Phase::Muscovite => Sat::Diss(D_MUSCOVITE),
        Phase::Phlogopite => Sat::Diss(D_PHLOGOPITE),
        Phase::Tremolite => Sat::Diss(D_TREMOLITE),
        Phase::Nepheline => Sat::Diss(D_NEPHELINE),
        Phase::Kaolinite => Sat::Kaolinite,
        _ => Sat::Far,
    }
}

/// Phases that dissolve together at one fractional rate under one Omega: every
/// silicate alone, the two plagioclase end members together.
#[derive(Clone, Copy)]
struct Group {
    /// Indices into the active list.
    mem: [usize; 2],
    nm: usize,
    /// Per member: its `DISS` index and its mole fraction in the group (the
    /// solid solution is ideal).
    dis: [(usize, f64); 2],
    kaol: bool,
    /// The P&K rate (mol m^-2 s^-1) before (1 - Omega).
    r0: f64,
}

const NO_GROUP: Group = Group { mem: [0; 2], nm: 0, dis: [(0, 0.0); 2], kaol: false, r0: 0.0 };

/// The speciation of the water at one pH and ionic strength (the water is open
/// to CO2, so the ligand activities are fixed and the complexes are explicit).
#[derive(Clone, Copy)]
struct Water {
    /// log10 free activity minus log10 total molality, per tracked ion.
    off: [f64; N_ION],
    /// Complex molality over its free cation's (Al+++'s for the Al species).
    cf: [f64; N_CX],
    /// Total over free molality, per tracked ion.
    sp: [f64; N_ION],
    /// log10 gamma of a monovalent ion.
    l1: f64,
    /// log10 a(HCO3-) of the water (the carbonate system's anchor: a(CO3--) =
    /// K2 a(HCO3-) / a(H+)).
    lh: f64,
}

/// What the silicate pass leaves for the report.
struct Diag {
    omega: [f64; NR],
    al_tot: f64,
    si_tot: f64,
    cx_alk: f64,
    /// Omega of each sink phase in the water the silicate pass left.
    omega_sink: [f64; NS],
    /// log10 (Q/K) of the glass reaction in that water (NaN: no glass).
    glass_lqk: f64,
    /// What the evaluation's loops ended with (accumulated over its calls of `non_carbonates`).
    conv: EvConv,
    /// `ColumnModel::anoxic`: the water's ferrous iron (`FeWater`).
    fe: Option<FeWater>,
}

/// The most sweeps over the silicates and the movement that ends them.
const SWEEPS: usize = 60;
/// The most sweeps a layer holding glass gets. Its sinks (opal, smectite,
/// calcite) and the crystalline phases drift along a near-neutral mode that 60
/// sweeps do not close: with glass, opal gives up what smectite takes, a few
/// tenths of a mole per second a sweep, at no restoring force. Measured when
/// this was set (the denude benchmark's 20 and 50 % glass, 10 to 80 m/Myr, 6, 12,
/// 24 and 60 sweeps): the exported cations and the CO2 consumed moved by under
/// 1.5 %, the dissolved rock mass (the secondary phases' share) by 3 to 10 %,
/// and a 60-sweep call cost 10 to 30 times a crystalline one. A glassy layer
/// stops at 10.
// judgment: 10.
const SWEEPS_GLASS: usize = 10;
const SWEEP_TOL: f64 = 1e-9;
/// The concentration, mol/kg, a sink's movement between sweeps is measured
/// against (so it ends at the same relative size as a phase's fraction does).
const SINK_SCALE: f64 = 1e-3;

/// The sweep caps a run uses: (without glass, with glass).
#[cfg(not(test))]
#[inline]
fn sweep_caps() -> (usize, usize) {
    (SWEEPS, SWEEPS_GLASS)
}

// Measurement hooks, in the test build only: the caps a thread's runs use (the report's table of the answer against the cap), whether a thread's
// runs take the converging solver whatever their `ColumnModel` says (`WP_CONVERGE` in the environment turns it on in every thread: the suites run
// with the switch on), and the tally of every column run on the thread (for the callers, denude's soil and the island's rain, that do not keep
// the `Export`).
#[cfg(test)]
thread_local! {
    static TEST_CAPS: std::cell::Cell<Option<(usize, usize)>> = const { std::cell::Cell::new(None) };
    static TEST_FORCE: std::cell::Cell<Option<bool>> = const { std::cell::Cell::new(None) };
    static TEST_POOL_FREE: std::cell::Cell<bool> = const { std::cell::Cell::new(false) };
    static TEST_SINK_MASK: std::cell::Cell<u8> = const { std::cell::Cell::new(0x7f) };
    static TEST_TALLY: std::cell::RefCell<TestTally> = std::cell::RefCell::new(TestTally::default());
}

/// What a thread's column runs did since the last take (test hook): the solver's tally and the sum of the runs' mean pH over their steps.
#[cfg(test)]
#[derive(Clone, Copy, Debug, Default)]
pub(crate) struct TestTally {
    pub conv: Conv,
    pub ph_sum: f64,
    pub ph_steps: u64,
}

#[cfg(test)]
fn sweep_caps() -> (usize, usize) {
    TEST_CAPS.with(|c| c.get()).unwrap_or((SWEEPS, SWEEPS_GLASS))
}

/// Test hook: run this thread's columns with these sweep caps (None: the constants).
#[cfg(test)]
pub(crate) fn test_set_caps(c: Option<(usize, usize)>) {
    TEST_CAPS.with(|x| x.set(c));
}

/// Test hook: force the converging solver on (Some(true)) or off (Some(false)) on this thread, whatever the model says; None: the model's, and
/// `WP_CONVERGE` in the environment forces it on.
#[cfg(test)]
pub(crate) fn test_force_converge(f: Option<bool>) {
    TEST_FORCE.with(|x| x.set(f));
}

#[cfg(test)]
fn converge_forced() -> Option<bool> {
    TEST_FORCE.with(|x| x.get()).or_else(|| std::env::var_os("WP_CONVERGE").map(|_| true))
}

/// Test hook (the slicing hunt): which of the sinks (bit `s` of the mask, `SINKS` order: opal, smectite, calcite, Montmor-Ca, analcime, siderite,
/// greenalite) the continuous solve lets form on this thread; the others never do (their extent is 0 in every layer). 0x7f: all, the default (0x1f, the
/// five oxic ones, is the same thing for a column with O2: its siderite and greenalite sinks never act).
#[cfg(test)]
pub(crate) fn test_sink_mask(mask: u8) {
    TEST_SINK_MASK.with(|x| x.set(mask));
}

/// Test hook: the continuous solve's pool cap (`Ctx::pool_cap`: the layer's kaolinite, goethite and K-feldspar the sinks may use) is off on this thread, for the
/// printed one-at-a-time probe of the defect hunt. The whole-mole bookkeeping still pays from the layer's real solids.
#[cfg(test)]
pub(crate) fn test_pool_free(on: bool) {
    TEST_POOL_FREE.with(|x| x.set(on));
}

/// Test hook: `WP_GAS` in the environment (a permeability in m2, or empty for 1e-10) puts the air in the rock into every column run whose model has none: every layer
/// open to its own gas under a roof of that permeability, no water table, one atmosphere, no depth law. The suites then say which pinned numbers the switch moves.
#[cfg(test)]
fn gas_forced() -> Option<Gas> {
    std::env::var_os("WP_GAS").map(|v| Gas {
        table_depth_m: None,
        perm_m2: v.to_str().and_then(|t| t.parse::<f64>().ok()).unwrap_or(1.0e-10),
        p_total_pa: GAS_ATM_PA,
        depth: None,
    })
}

/// Test hook: `WP_HOLD` in the environment forces the carrying quantum on in every thread, whatever the model says (the suites run with the switch on).
#[cfg(test)]
fn hold_forced() -> Option<bool> {
    std::env::var_os("WP_HOLD").map(|_| true)
}

/// Test hook: `WP_POOL_DEBT` in the environment forces the pool's debts on in every thread, whatever the model says (the suites run with the switch on).
#[cfg(test)]
fn pool_debt_forced() -> bool {
    std::env::var_os("WP_POOL_DEBT").is_some()
}

/// Test hook: the tally of every column run on this thread since the last take, and reset it.
#[cfg(test)]
pub(crate) fn test_take_tally() -> TestTally {
    TEST_TALLY.with(|t| std::mem::take(&mut *t.borrow_mut()))
}

// Per-step trace, in the test build only (the glass-and-the-step defect hunt): what each step of each layer did, kept when a thread turns it on. It reads
// the step's results and changes none of them.
#[cfg(test)]
thread_local! {
    static TEST_TRACE_ON: std::cell::Cell<bool> = const { std::cell::Cell::new(false) };
    static TEST_TRACE: std::cell::RefCell<Vec<TestStep>> = const { std::cell::RefCell::new(Vec::new()) };
}

/// One layer's step as the trace keeps it.
#[cfg(test)]
#[derive(Clone, Debug)]
pub(crate) struct TestLayerStep {
    pub ph: f64,
    pub ph_bound: bool,
    /// The continuous solve's rate of each route (mol of the phase per second), its Omega, each sink's extent (mol of its phase per second) and Omega,
    /// the glass's rate (mol Si per second) and log10 Q/K of the glass in the water it left.
    pub rate: [f64; NR],
    pub omega: [f64; NR],
    pub sink: [f64; NS],
    pub omega_sink: [f64; NS],
    pub glass_rate: f64,
    pub glass_lqk: f64,
    /// Total dissolved Al and Si of the water the layer left, mol/kg (the box books the Al as kaolinite or gibbsite, so none of it is exported).
    pub al_tot: f64,
    pub si_tot: f64,
    /// Species the step's reactions made in this layer (whole moles, H+ closed) and what the solve said the layer's water carried out (mol/s).
    pub ledger: [i128; N_AQ],
    pub spec: [f64; N_AQ],
    pub sunk: [i64; NS],
    pub glass_si: i64,
    /// The sub-mole remainders the layer carried out of the step (routes, glass slot, sinks).
    pub acc: [f64; NA],
    pub closed: bool,
    pub sink_dbg: SinkDbg,
}

/// One step of a column as the trace keeps it: the layers after it and what left.
#[cfg(test)]
#[derive(Clone, Debug)]
pub(crate) struct TestStep {
    pub layers: Vec<Layer>,
    pub out: [i64; N_EL],
    pub water_mol: i128,
    pub load: [i128; N_AQ],
    pub per_layer: Vec<TestLayerStep>,
    pub dt_years: f64,
}

/// Test hook: keep (true) or not (false) the per-step trace of this thread's column runs; turning it on clears it.
#[cfg(test)]
pub(crate) fn test_trace(on: bool) {
    TEST_TRACE_ON.with(|x| x.set(on));
    TEST_TRACE.with(|t| t.borrow_mut().clear());
}

/// Test hook: the trace since the last take, and clear it.
#[cfg(test)]
pub(crate) fn test_take_trace() -> Vec<TestStep> {
    TEST_TRACE.with(|t| std::mem::take(&mut *t.borrow_mut()))
}

/// What one trial pH gives: phase rates (mol/s), species production (mol/s)
/// with H+ already closed by carbonic acid, and the alkalinity gained (eq/s),
/// and what the saturation pass saw.
struct Eval {
    rate: [f64; NR],
    spec: [f64; N_AQ],
    alk: f64,
    omega: [f64; NR],
    /// Total dissolved Al (the four LLNL hydroxy species and Al+++) and total
    /// dissolved silica, mol/kg; the eq/kg of alkalinity the complexes carry.
    al_tot: f64,
    si_tot: f64,
    cx_alk: f64,
    /// Each sink's extent, mol/s of its phase made, and its Omega.
    sink: [f64; NS],
    omega_sink: [f64; NS],
    /// The glass's dissolution, mol of its Si per second, and log10 (Q/K) of
    /// its reaction in the water it left (NaN: no glass here).
    glass: f64,
    glass_lqk: f64,
    /// What the evaluation's loops ended with.
    conv: EvConv,
    /// `ColumnModel::anoxic`: the water's ferrous iron.
    fe: Option<FeWater>,
}

struct Ctx<'a> {
    set: &'a Setting,
    carb: Carb,
    kg_s: f64,
    dt_s: f64,
    ksp: [f64; 3],
    /// log10 K(T) of the silicate dissolutions, gibbsite and kaolinite, and
    /// of the complexes.
    lk: [f64; N_DISS],
    lk_gib: f64,
    lk_kao: f64,
    lk_cx: [f64; N_CX],
    /// log10 (k1 K_H p): log10 a(HCO3-) is this plus the pH.
    lg_hco3: f64,
    /// The CO2 pressure the layer in hand is open to, atm: `Setting::p_co2_atm` (the surface's air) unless the column's gas model (`ColumnModel::gas`)
    /// gives the layer its own (`column_run` sets it, with `lg_hco3`, layer by layer).
    p_co2: f64,
    /// What the water already carries into the layer from the layers above it,
    /// per `Aq` species in mol/s (H+ closed), and its alkalinity in eq/s. Zero
    /// for a lone box; `weather_column` sets them layer by layer.
    inlet: [f64; N_AQ],
    inlet_alk: f64,
    /// The sinks (opal, smectite, calcite, Montmor-Ca, analcime) are on: they
    /// hold the water at their saturation, and `weather_column_with` runs
    /// them. Off for `weather`.
    use_sinks: bool,
    sink_st: [Stoich; NS],
    lk_sink: [f64; NS],
    /// The layer is closed to CO2 (below the soil zone): the water carries
    /// `dic_in` mol/kg of dissolved inorganic carbon in, plus the carbon the
    /// layer's own carbonates add, and the pH it leaves at is the one at which
    /// that carbon and the alkalinity balance (no gas to exchange with).
    closed: bool,
    dic_in: f64,
    /// Ionic strength of the water arriving, mol/kg (for the closed water's
    /// activity coefficients before the layer's own solutes are known).
    i_in: f64,
    /// log10 of the glass rate constant at the setting's temperature
    /// (`glass_log_k`).
    glass_lk: f64,
    /// The layers' glass dissolves (`ColumnModel::glass`).
    glass_on: bool,
    /// log10 K(T) of the glass reaction (`rate.rs` `log_k_basalt_glass`,
    /// Aradottir et al. 2012a Table 7) and whether the rate takes its (1 - Q/K)
    /// factor (on by default; off only for the printed before/after of
    /// `weather_column_with_glass_brake`).
    glass_lk_eq: f64,
    glass_brake: bool,
    /// The rock front the column's model gives its coherent layers (`ColumnModel::front`); None: none (the single box has none).
    front: Option<Front>,
    /// The converging solver (`ColumnModel::converge`).
    converge: bool,
    /// The sinks' quantum carries (`ColumnModel::hold`).
    hold: bool,
    /// The pool's stock is net of the layer's owed bundles (`ColumnModel::pool_debt`).
    pool_debt: bool,
    /// THE AIR WITHOUT OXYGEN (`ColumnModel::anoxic`): the routes' anoxic bundles (`route_bundle`), the ferrous silicates' Omega (`sat_of`), the
    /// Fe++ complexes (`Ctx::water`), the anoxic sink table (`SINKS_ANOXIC`) and the siderite sink.
    anoxic: bool,
    /// log10 K(T) of greenalite (`GREENALITE_K`, the sink's) and minnesotaite (`LLNL_MINNESOTAITE`, reported only).
    lk_fe_sheet: [f64; 2],
    /// THE FERROUS SINKS GIVE BACK (ANOXIC v2): the moles of each reversible sink's phase (`ferrous_sink`) the layer in hand holds, net of what its
    /// whole-mole account still owes, set before each layer's solve; 0 for every other sink and with O2.
    sink_hold: std::cell::Cell<[f64; NS]>,
}

/// The water's ionic strength from the species the reactions produce (mol/s)
/// and the water flowing (kg/s): half the sum over charged species of z^2 m.
fn ionic_strength(spec: &[f64; N_AQ], kg_s: f64) -> f64 {
    let mut s = 0.0;
    for a in Aq::ALL {
        let z = a.charge() as f64;
        if z != 0.0 && spec[a as usize] > 0.0 {
            s += z * z * spec[a as usize] / kg_s;
        }
    }
    0.5 * s
}

/// Run `r` mol/s of `a`'s phase: its species into `spec` and its alkalinity
/// into `alk`.
fn add_run(a: &Active, r: f64, spec: &mut [f64; N_AQ], alk: &mut f64) {
    add_run_st(&a.st, r, spec, alk)
}

/// Run `r` mol/s of `a`'s phase: the pool solids it makes into `sol`.
fn add_pool_run(a: &Active, r: f64, sol: &mut [f64; N_POOL]) {
    for i in 0..N_POOL {
        sol[i] += r * a.st.sol[i] as f64 / a.st.phase as f64;
    }
}

/// The same for a bare stoichiometry (a sink's: `r` mol/s of the phase made).
fn add_run_st(st: &Stoich, r: f64, spec: &mut [f64; N_AQ], alk: &mut f64) {
    let ext = r / st.phase as f64;
    for i in 0..N_AQ {
        spec[i] += ext * st.aq[i] as f64;
    }
    *alk += ext * st.alk as f64;
}

impl Ctx<'_> {
    /// Closed water: molalities (CO2(aq), HCO3-, CO3--) of `dic` mol/kg of
    /// dissolved inorganic carbon at activity-pH `ph` and ionic strength `i`
    /// (the carbonate constants and Davies activities of `Carb`).
    fn closed_parts(&self, ph: f64, dic: f64, i: f64) -> (f64, f64, f64) {
        let (g1, g2, g0) = self.carb.gammas(i);
        let a_h = exp(-LN10 * ph);
        let r1 = self.carb.k1 * g0 / (g1 * a_h);
        let r2 = self.carb.k2 * g1 / (g2 * a_h);
        let m0 = dic / (1.0 + r1 + r1 * r2);
        (m0, r1 * m0, r1 * r2 * m0)
    }

    /// The CO2 partial pressure the water holds at `ph`: the soil air's for an
    /// open layer, the closed water's own (its CO2(aq) activity over Henry's
    /// constant) below the soil zone.
    fn p_eff(&self, ph: f64, dic: f64, i: f64) -> f64 {
        if !self.closed {
            return self.p_co2;
        }
        let (m0, _, _) = self.closed_parts(ph, dic, i);
        let (_, _, g0) = self.carb.gammas(i);
        g0 * m0 / self.carb.k_h
    }

    /// log10 a(HCO3-): the open water's is fixed by the CO2 partial pressure
    /// and the pH, the closed water's by its carbon and the pH.
    fn lg_a_hco3(&self, ph: f64, i: f64, dic: f64) -> f64 {
        if !self.closed {
            return self.lg_hco3 + ph;
        }
        let (_, m1, _) = self.closed_parts(ph, dic, i);
        let (g1, _, _) = self.carb.gammas(i);
        log10((m1 * g1).max(C_FLOOR))
    }

    /// Alkalinity of closed water carrying `dic` mol/kg of carbon and `si_tot`
    /// of silica at `ph`: HCO3- + 2 CO3-- + OH- + H3SiO4- - H+, eq/kg.
    // judgment: H3SiO4- counts here (silica's first dissociation, LLNL's
    // constant, as the complexes do in `water`). The open box leaves it out
    // (the complexes' share is reported, not fed back), which is a few per
    // cent at pH 8; closed water climbs past pH 9, where silica's pK (9.95
    // at 25 C) puts a third of the silica, of the order of the carbonate,
    // into H3SiO4-. Al(OH)4- and the Ca, Mg and Na carbonate complexes stay
    // left out (the module doc's list), each far under it.
    fn closed_alk(&self, ph: f64, dic: f64, si_tot: f64, i: f64) -> f64 {
        let (_, m1, m3) = self.closed_parts(ph, dic, i);
        let (g1, _, g0) = self.carb.gammas(i);
        let a_h = exp(-LN10 * ph);
        let cf = pow(10.0, self.lk_cx[CX_HSIO3] + ph + log10(g0) - log10(g1));
        m1 + 2.0 * m3 + self.carb.kw / (a_h * g1) - a_h / g1 + si_tot * cf / (1.0 + cf)
    }

    /// The pH at which closed water with `dic` and `si_tot` carries `alk`.
    fn solve_closed(&self, dic: f64, alk: f64, si_tot: f64, i: f64) -> f64 {
        let (mut lo, mut hi) = (0.0f64, 14.0f64);
        for _ in 0..52 {
            let mid = 0.5 * (lo + hi);
            if self.closed_alk(mid, dic, si_tot, i) < alk {
                lo = mid;
            } else {
                hi = mid;
            }
        }
        0.5 * (lo + hi)
    }

    /// The water's speciation at activity-pH `ph` and ionic strength `i`
    /// (`dic`: the closed water's carbon, mol/kg, unused by an open layer).
    fn water(&self, ph: f64, i: f64, dic: f64) -> Water {
        let l1 = log_gamma_davies(1.0, i, self.carb.a_dh);
        let l0 = log_gamma_neutral(i);
        let lh = self.lg_a_hco3(ph, i, dic);
        let k = &self.lk_cx;
        let e = |x: f64| pow(10.0, x);
        // m_complex / m_cation = K x ligand activity x gamma_cation / gamma_complex.
        let mut cf = [0.0f64; N_CX];
        cf[CX_CAHCO3] = e(k[CX_CAHCO3] + lh + 3.0 * l1);
        cf[CX_CACO3] = e(k[CX_CACO3] + lh + ph + 4.0 * l1 - l0);
        cf[CX_MGHCO3] = e(k[CX_MGHCO3] + lh + 3.0 * l1);
        cf[CX_MGCO3] = e(k[CX_MGCO3] + lh + ph + 4.0 * l1 - l0);
        cf[CX_NAHCO3] = e(k[CX_NAHCO3] + lh + l1 - l0);
        cf[CX_NACO3] = e(k[CX_NACO3] + lh + ph);
        cf[CX_HSIO3] = e(k[CX_HSIO3] + ph + l0 - l1);
        cf[CX_ALOH] = e(k[CX_ALOH] + ph + 5.0 * l1);
        cf[CX_ALOH + 1] = e(k[CX_ALOH + 1] + 2.0 * ph + 8.0 * l1);
        cf[CX_ALOH + 2] = e(k[CX_ALOH + 2] + 3.0 * ph + 9.0 * l1 - l0);
        cf[CX_ALOH + 3] = e(k[CX_ALOH + 3] + 4.0 * ph + 8.0 * l1);
        // THE AIR WITHOUT OXYGEN: the Fe++ complexes as Ca's (FeHCO3+ as CaHCO3+, FeCO3 as CaCO3) and FeOH+ (H2O + Fe++ = FeOH+ + H+: K
        // gamma_Fe / (a_H gamma_FeOH)). With O2 the water holds no Fe++ and nothing reads them.
        let cf_fe = if self.anoxic {
            [
                e(LLNL_FEHCO3_LOGK + lh + 3.0 * l1),
                e(LLNL_FECO3_LOGK + lh + ph + 4.0 * l1 - l0),
                e(LLNL_FEOH_LOGK + ph + 3.0 * l1),
            ]
        } else {
            [0.0; 3]
        };
        let sp = [
            1.0 + cf[CX_NAHCO3] + cf[CX_NACO3],
            1.0,
            1.0 + cf[CX_CAHCO3] + cf[CX_CACO3],
            1.0 + cf[CX_MGHCO3] + cf[CX_MGCO3],
            1.0 + cf[CX_HSIO3],
            1.0 + cf_fe[0] + cf_fe[1] + cf_fe[2],
        ];
        let off = [
            -log10(sp[I_NA]) + l1,
            -log10(sp[I_K]) + l1,
            -log10(sp[I_CA]) + 4.0 * l1,
            -log10(sp[I_MG]) + 4.0 * l1,
            -log10(sp[I_SI]) + l0,
            -log10(sp[I_FE]) + 4.0 * l1,
        ];
        Water { off, cf, sp, l1, lh }
    }

    /// log10 a(Al+++): the lower of gibbsite's and kaolinite's saturation
    /// values (gibbsite: a_Al = K_gib a_H^3; kaolinite: a_Al^2 a_Si^2 =
    /// K_kao a_H^6), given log10 a(H4SiO4). Precipitation holds the water at
    /// whichever is lower.
    fn la_al(&self, ph: f64, la_si: f64) -> f64 {
        (self.lk_gib - 3.0 * ph).min(0.5 * self.lk_kao - 3.0 * ph - la_si)
    }

    /// log10 (Q/K) of the glass reaction (`rate.rs`, Aradottir et al. 2012a
    /// Table 3) in the water at activity-pH `ph` that holds `c` (mol/kg of
    /// Na, K, Ca, Mg, Si, as `water` speciates them) with log10 a(H4SiO4)
    /// `la_si`: every product's activity from the water's own speciation
    /// (`Water::off`: Davies activity coefficient and the LLNL complexes), the
    /// Al as Al(OH)4- (the Al+++ of `la_al` times LLNL's AlO2- constant over
    /// a_H^4: the species the reaction writes), the iron as the book does not
    /// carry it (`GLASS_FE_FREE_MOL_KG`).
    fn glass_log_q_over_k(&self, ph: f64, la_si: f64, c: &[f64; N_ION], w: &Water) -> f64 {
        let la_ion = |j: usize| log10(c[j].max(C_FLOOR)) + w.off[j];
        let la = [
            la_si,
            self.la_al(ph, la_si) + self.lk_cx[CX_ALOH + 3] + 4.0 * ph,
            // under an air without O2 the water's own Fe++ (`ColumnModel::anoxic`), with O2 the field's (`GLASS_FE_FREE_MOL_KG`)
            if self.anoxic { la_ion(I_FE) } else { log10(GLASS_FE_FREE_MOL_KG) + 4.0 * w.l1 },
            la_ion(I_MG),
            la_ion(I_CA),
            la_ion(I_NA),
            la_ion(I_K),
        ];
        log_q_basalt_glass_logs(ph, &la) - self.glass_lk_eq
    }

    /// log10 Omega of silicate `d` at totals `c` (mol/kg): the free-ion
    /// activities of the water, Al+++ from `la_al`.
    fn log_omega(&self, d: usize, c: &[f64; N_ION], w: &Water, ph: f64, la_si: f64) -> f64 {
        self.log_omega_of(&DISS[d], self.lk[d], c, w, ph, la_si)
    }

    /// The same for any dissolution `dd` of log K `lk` (the sinks' too).
    fn log_omega_of(&self, dd: &Diss, lk: f64, c: &[f64; N_ION], w: &Water, ph: f64, la_si: f64) -> f64 {
        let mut s = dd.h * ph - lk;
        for j in 0..N_ION {
            if dd.nu[j] != 0.0 {
                let la = if j == I_SI { la_si } else { log10(c[j].max(C_FLOOR)) + w.off[j] };
                s += dd.nu[j] * la;
            }
        }
        if dd.al != 0.0 {
            s += dd.al * self.la_al(ph, la_si);
        }
        s
    }

    /// Omega of a group at totals `c`. The plagioclase solid solution is
    /// ideal and dissolves stoichiometrically, so its Omega is the
    /// mole-fraction-weighted geometric mean of each end member's
    /// IAP / (K x_i) (the stoichiometric saturation of Thorstenson & Plummer).
    // judgment: that stoichiometric-saturation form; the sources say only that
    // the P&K plagioclase rows are single-mineral rows.
    fn omega_group(&self, g: &Group, c: &[f64; N_ION], w: &Water, ph: f64) -> f64 {
        let la_si = log10(c[I_SI].max(C_FLOOR)) + w.off[I_SI];
        let lo = if g.kaol {
            // Kaolinite + 5 H2O = 2 gibbsite + 2 H4SiO4, with Al held by
            // gibbsite when silica is below the boundary a_Si,eq^2 =
            // K_kao / K_gib^2 and by kaolinite itself above it (Omega 1).
            let la_eq = 0.5 * (self.lk_kao - 2.0 * self.lk_gib);
            2.0 * (la_si - la_eq).min(0.0)
        } else {
            let mut s = 0.0;
            for m in 0..g.nm {
                let (d, x) = g.dis[m];
                s += x * (self.log_omega(d, c, w, ph, la_si) - log10(x));
            }
            s
        };
        pow(10.0, lo.clamp(-300.0, 300.0))
    }

    /// The fraction theta = 1 - Omega at which group `g` dissolves into the
    /// water that already holds `cb` (mol/kg) of the ions from everything else:
    /// theta = 1 - Omega(cb + the group's own output at theta), where the
    /// output is the P&K rate x theta x area, capped at what the step leaves.
    /// Omega rises with theta, so the root is unique; 40 bisections.
    fn solve_theta(&self, g: &Group, act: &[Active], cb: &[f64; N_ION], w: &Water, ph: f64) -> f64 {
        let om = |theta: f64| -> f64 {
            let mut c = *cb;
            for m in 0..g.nm {
                let a = &act[g.mem[m]];
                let r = (g.r0 * a.area * theta).min(a.cap / self.dt_s);
                for j in 0..N_ION {
                    c[j] += r * a.ion[j] / self.kg_s;
                }
            }
            self.omega_group(g, &c, w, ph)
        };
        if om(0.0) >= 1.0 {
            return 0.0;
        }
        let o1 = om(1.0);
        if o1 < 1e-9 {
            return 1.0 - o1;
        }
        let (mut lo, mut hi) = (0.0f64, 1.0f64);
        for _ in 0..40 {
            let mid = 0.5 * (lo + hi);
            if om(mid) - (1.0 - mid) < 0.0 {
                lo = mid;
            } else {
                hi = mid;
            }
        }
        0.5 * (lo + hi)
    }

    /// The most the layer's solids let sink `s` make, mol/s of its phase: for
    /// each pool solid the bundle uses, what the layer holds at the step's
    /// start (`stock`) plus what the routes and the other sinks make of it
    /// over the step (`made`, mol/s), over the bundle's use of it.
    fn pool_cap(&self, s: usize, stock: &[f64; N_POOL], made: &[f64; N_POOL]) -> f64 {
        #[cfg(test)]
        if TEST_POOL_FREE.with(|x| x.get()) {
            return f64::INFINITY;
        }
        let st = &self.sink_st[s];
        let mut cap = f64::INFINITY;
        for i in 0..N_POOL {
            if st.sol[i] < 0 {
                let avail = (stock[i] / self.dt_s + made[i]).max(0.0);
                cap = cap.min(avail * st.phase as f64 / -(st.sol[i] as f64));
            }
        }
        cap
    }

    /// log10 Omega of sink `s` in water that holds `c` (mol/kg) of the ions.
    /// `dic_frac` is the share of the closed water's carbon left once the
    /// calcite sink has taken its part (1 for an open layer, whose carbon the
    /// soil air holds, and for the silicate sinks).
    fn sink_log_omega(&self, s: usize, c: &[f64; N_ION], w: &Water, ph: f64, dic_frac: f64) -> f64 {
        if s == S_CALCITE {
            // Calcite: Omega = a(Ca++) a(CO3--) / Ksp with the free Ca++ of the
            // water (the LLNL carbonate complexes are in `w.off`) and
            // a(CO3--) = K2 a(HCO3-) / a(H+). At fixed pH the closed water's
            // carbonate ion is a fixed share of its carbon (`closed_parts`), so
            // taking carbon out takes carbonate ion out in proportion.
            let la_ca = log10(c[I_CA].max(C_FLOOR)) + w.off[I_CA];
            let la_co3 = log10(self.carb.k2) + w.lh + ph + log10(dic_frac.max(C_FLOOR));
            return la_ca + la_co3 - self.lk_sink[s];
        }
        if s == S_SIDERITE {
            // Siderite: the same, with the free Fe++ of the water (its LLNL complexes in `w.off`) and siderite's Ksp.
            let la_fe = log10(c[I_FE].max(C_FLOOR)) + w.off[I_FE];
            let la_co3 = log10(self.carb.k2) + w.lh + ph + log10(dic_frac.max(C_FLOOR));
            return la_fe + la_co3 - self.lk_sink[s];
        }
        let la_si = log10(c[I_SI].max(C_FLOOR)) + w.off[I_SI];
        self.log_omega_of(&SINK_DISS[sink_diss(s)], self.lk_sink[s], c, w, ph, la_si)
    }

    /// Omega of sink `s` (see `sink_log_omega`).
    fn omega_sink_at(&self, s: usize, c: &[f64; N_ION], w: &Water, ph: f64, dic_frac: f64) -> f64 {
        pow(10.0, self.sink_log_omega(s, c, w, ph, dic_frac).clamp(-300.0, 300.0))
    }

    /// The share of its carbon a closed layer's water keeps when the calcite
    /// sink makes `xi` mol/s of calcite out of `dic` mol/kg.
    fn dic_frac(&self, s: usize, xi: f64, dic: f64) -> f64 {
        if (s == S_CALCITE || s == S_SIDERITE) && self.closed && dic > 0.0 {
            ((dic - xi / self.kg_s) / dic).max(0.0)
        } else {
            1.0
        }
    }

    /// The extent (mol/s of the sink's phase made) at which sink `s` holds the
    /// water that already carries `cb` (mol/kg of the ions from everything
    /// else) at its saturation, Omega = 1; none if the water is under it, and
    /// no more than the water's scarcest ion allows if even that leaves it
    /// over. Equilibrium precipitation: nothing in the sources gives a rate
    /// for opal or smectite; for calcite the dilute-water rates are read
    /// (carbonate-precipitation.md Table 2a) and are so much faster than the
    /// water's passage that equilibrium is the same answer (module doc and test).
    // judgment: the secondary phases form as fast as the water supplies them
    // (local equilibrium), which is what Maher & Chamberlain's Ceq is, the
    // water held at the secondary mineral's saturation. A finite rate would
    // let the water run past saturation by the throttle's share, as the
    // dissolving phases' (1 - Omega) does, and no read source rates opal or
    // smectite growth.
    fn solve_sink(&self, s: usize, cb: &[f64; N_ION], w: &Water, ph: f64, dic: f64, cap: f64) -> f64 {
        #[cfg(test)]
        if (TEST_SINK_MASK.with(|x| x.get()) >> s) & 1 == 0 {
            return 0.0;
        }
        let floor = self.sink_floor(s);
        let st = &self.sink_st[s];
        let per = st.phase as f64;
        // Ions taken per mole of the phase made.
        let mut nu = [0.0f64; N_ION];
        for j in 0..N_ION {
            nu[j] = -(st.aq[ION_AQ[j] as usize] as f64) / per;
        }
        let lo_om = |xi: f64| -> f64 {
            let mut c = *cb;
            for j in 0..N_ION {
                c[j] = (c[j] - xi * nu[j] / self.kg_s).max(0.0);
            }
            self.sink_log_omega(s, &c, w, ph, self.dic_frac(s, xi, dic))
        };
        if lo_om(0.0) <= 0.0 {
            if floor < 0.0 && lo_om(0.0) < 0.0 {
                // THE FERROUS SINKS GIVE BACK: the water under the saturation dissolves the layer's phase to it, or all of it
                if lo_om(floor) <= 0.0 {
                    return floor;
                }
                let (mut lo, mut hi) = (floor, 0.0f64);
                for _ in 0..60 {
                    let mid = 0.5 * (lo + hi);
                    if lo_om(mid) > 0.0 {
                        lo = mid;
                    } else {
                        hi = mid;
                    }
                }
                return 0.5 * (lo + hi);
            }
            return 0.0;
        }
        let mut xmax = f64::INFINITY;
        for j in 0..N_ION {
            if nu[j] > 0.0 {
                xmax = xmax.min(cb[j] * self.kg_s / nu[j]);
            }
        }
        // A closed layer's calcite (or siderite) cannot take more carbon than the water holds.
        if (s == S_CALCITE || s == S_SIDERITE) && self.closed {
            xmax = xmax.min(dic * self.kg_s);
        }
        // Nor more than the layer's solids can pay for (`pool_cap`).
        xmax = xmax.min(cap);
        if !(xmax.is_finite() && xmax > 0.0) {
            return 0.0;
        }
        if lo_om(xmax) >= 0.0 {
            return xmax;
        }
        let (mut lo, mut hi) = (0.0f64, xmax);
        for _ in 0..60 {
            let mid = 0.5 * (lo + hi);
            if lo_om(mid) > 0.0 {
                lo = mid;
            } else {
                hi = mid;
            }
        }
        0.5 * (lo + hi)
    }

    /// Everything but the carbonates at activity-pH `ph`: the rates (written
    /// into `rate`), their production (mol/s) and alkalinity (eq/s). `bg` is
    /// what the carbonates have put in the water (mol/s) in the previous pass.
    /// `p` is the CO2 partial pressure the water holds and `dic` the closed
    /// water's carbon (mol/kg).
    fn non_carbonates(
        &self,
        act: &[Active],
        plag_row: Mineral,
        ph: f64,
        bg: &[f64; N_AQ],
        rate: &mut [f64; NR],
        dg: &mut Diag,
        p: f64,
        dic: f64,
        stock: &[f64; N_POOL],
        sink: &mut [f64; NS],
        gl: Option<&GlassAct>,
        grate: &mut f64,
    ) -> ([f64; N_AQ], f64) {
        *grate = 0.0;
        let a_h = exp(-LN10 * ph);
        let t = self.set.t_k;
        let mut spec = [0.0f64; N_AQ];
        let mut alk = 0.0;
        // The pool solids (kaolinite, goethite, K-feldspar) the routes make,
        // mol/s, for the sinks' supply.
        let mut far_sol = [0.0f64; N_POOL];
        let mut groups = [NO_GROUP; NR];
        let mut ng = 0usize;
        let mut plag_g: Option<usize> = None;
        let n_plag: f64 = act.iter().filter(|a| ROUTES[a.route].kind == Kind::Plag).map(|a| a.n as f64).sum();
        for (ai, a) in act.iter().enumerate() {
            let rt = &ROUTES[a.route];
            let row = match rt.kind {
                Kind::Calcite | Kind::Aragonite | Kind::Dolomite => continue,
                Kind::Plag => plag_row,
                Kind::Plain => rt.row,
            };
            // The rate far from equilibrium; (1 - Omega) is the group's theta.
            let r0 = pk_rate_unit_pq(row, t, a_h, Some(p), 0.0);
            match sat_of(rt.phase, self.anoxic) {
                Sat::Far => {
                    let r = (r0 * a.area).min(a.cap / self.dt_s);
                    rate[a.route] = r;
                    add_run(a, r, &mut spec, &mut alk);
                    add_pool_run(a, r, &mut far_sol);
                }
                Sat::Diss(d) if rt.kind == Kind::Plag => {
                    let gi = match plag_g {
                        Some(gi) => gi,
                        None => {
                            groups[ng] = Group { r0, ..NO_GROUP };
                            plag_g = Some(ng);
                            ng += 1;
                            ng - 1
                        }
                    };
                    let g = &mut groups[gi];
                    g.mem[g.nm] = ai;
                    g.dis[g.nm] = (d, a.n as f64 / n_plag);
                    g.nm += 1;
                }
                Sat::Diss(d) => {
                    groups[ng] = Group { mem: [ai, 0], nm: 1, dis: [(d, 1.0), (0, 0.0)], kaol: false, r0 };
                    ng += 1;
                }
                Sat::Kaolinite => {
                    groups[ng] = Group { mem: [ai, 0], nm: 1, dis: [(0, 0.0); 2], kaol: true, r0 };
                    ng += 1;
                }
            }
        }
        for o in dg.omega.iter_mut() {
            *o = f64::NAN;
        }
        dg.al_tot = 0.0;
        dg.si_tot = 0.0;
        dg.cx_alk = 0.0;
        dg.omega_sink = [f64::NAN; NS];
        dg.glass_lqk = f64::NAN;
        *sink = [0.0; NS];
        // The iron-free clay and the zeolite are the closed water's: they act
        // in the layers below the soil zone only (`SINKS`).
        let on = sinks_on(self.use_sinks, self.closed, self.anoxic);
        if ng == 0 && !on.iter().any(|&o| o) && gl.is_none() {
            return (spec, alk);
        }
        // Gauss-Seidel over the groups: each against the water everything
        // else leaves, until nothing moves.
        let mut base = [0.0f64; N_AQ];
        for q in 0..N_AQ {
            base[q] = spec[q] + bg[q] + self.inlet[q];
        }
        let inp = SwIn { act, groups: &groups, ng, on, gl, ph, dic, stock, far_sol, base };
        let mut sw = Sw::new(self, &inp);
        let caps = sweep_caps();
        let mut last_dmax = 0.0f64;
        for _ in 0..if gl.is_some() { caps.1 } else { caps.0 } {
            last_dmax = self.sweep(&inp, &mut sw, &mut dg.conv, false);
            if last_dmax < SWEEP_TOL {
                break;
            }
        }
        // THE SOLVER CONVERGES OR SAYS SO: the plain sweeps ended at their cap with the tolerance unmet. With the switch on they go on, accelerated.
        if last_dmax >= SWEEP_TOL && self.converge {
            let (met, res, n) = self.accelerate(&inp, &mut sw, &mut dg.conv);
            last_dmax = res;
            dg.conv.extra_sweeps += n as u32;
            dg.conv.rescued |= met;
        }
        dg.conv.sweep_res = dg.conv.sweep_res.max(last_dmax);
        if last_dmax >= SWEEP_TOL {
            dg.conv.sweep_open = true;
        }
        let Sw { gspec, galk, theta, cur, sspec, salk, sink: sink_x, g_r, g_spec, g_alk, w, .. } = sw;
        *sink = sink_x;
        // The rates, their production, and the report.
        let mut c = [0.0f64; N_ION];
        for j in 0..N_ION {
            c[j] = (cur[ION_AQ[j] as usize] / self.kg_s).max(0.0);
        }
        for k in 0..ng {
            let g = &groups[k];
            let om = self.omega_group(g, &c, &w, ph);
            for m in 0..g.nm {
                let a = &act[g.mem[m]];
                rate[a.route] = (g.r0 * a.area * theta[k]).min(a.cap / self.dt_s);
                dg.omega[a.route] = om;
            }
            for q in 0..N_AQ {
                spec[q] += gspec[k][q];
            }
            alk += galk[k];
        }
        if gl.is_some() {
            for q in 0..N_AQ {
                spec[q] += g_spec[q];
            }
            alk += g_alk;
            *grate = g_r;
        }
        for si in (0..NS).filter(|&si| on[si]) {
            for q in 0..N_AQ {
                spec[q] += sspec[si][q];
            }
            alk += salk[si];
            dg.omega_sink[si] = self.omega_sink_at(si, &c, &w, ph, self.dic_frac(si, sink[si], dic));
        }
        let la_si = log10(c[I_SI].max(C_FLOOR)) + w.off[I_SI];
        let m_al3 = pow(10.0, self.la_al(ph, la_si) - 9.0 * w.l1);
        if gl.is_some() {
            // Q/K of the glass in the water as it finally stands (the totals
            // `c`, where the other phases' Omega is read too).
            dg.glass_lqk = self.glass_log_q_over_k(ph, la_si, &c, &w);
        }
        dg.al_tot = m_al3 * (1.0 + w.cf[CX_ALOH] + w.cf[CX_ALOH + 1] + w.cf[CX_ALOH + 2] + w.cf[CX_ALOH + 3]);
        dg.si_tot = c[I_SI];
        if self.anoxic {
            let la_fe = log10(c[I_FE].max(C_FLOOR)) + w.off[I_FE];
            let lo_sid = self.sink_log_omega(S_SIDERITE, &c, &w, ph, self.dic_frac(S_SIDERITE, sink[S_SIDERITE], dic));
            let lo_sheet = |k: usize, n_si: f64| 3.0 * la_fe + n_si * la_si + 6.0 * ph - self.lk_fe_sheet[k];
            dg.fe = Some(FeWater {
                fe_mol_kg: c[I_FE],
                free_share: 1.0 / w.sp[I_FE],
                ph,
                log_omega: [lo_sid, lo_sheet(0, 2.0), lo_sheet(1, 4.0), self.log_omega(D_FAYALITE, &c, &w, ph, la_si)],
            });
        }
        let share = |cx: usize, j: usize| c[j] * w.cf[cx] / w.sp[j];
        dg.cx_alk = CX_ALK[CX_CAHCO3] * share(CX_CAHCO3, I_CA)
            + CX_ALK[CX_CACO3] * share(CX_CACO3, I_CA)
            + CX_ALK[CX_MGHCO3] * share(CX_MGHCO3, I_MG)
            + CX_ALK[CX_MGCO3] * share(CX_MGCO3, I_MG)
            + CX_ALK[CX_NAHCO3] * share(CX_NAHCO3, I_NA)
            + CX_ALK[CX_NACO3] * share(CX_NACO3, I_NA)
            + CX_ALK[CX_HSIO3] * share(CX_HSIO3, I_SI);
        (spec, alk)
    }

    /// The phases' rates at activity-pH `ph`.
    fn eval(
        &self,
        act: &[Active],
        plag_row: Mineral,
        ph: f64,
        stock: &[f64; N_POOL],
        gl: Option<&GlassAct>,
    ) -> Eval {
        let a_h = exp(-LN10 * ph);
        let t = self.set.t_k;
        let mut rate = [0.0f64; NR];
        let mut sink = [0.0f64; NS];
        let mut grate = 0.0f64;
        let mut dg = Diag {
            omega: [f64::NAN; NR],
            al_tot: 0.0,
            si_tot: 0.0,
            cx_alk: 0.0,
            omega_sink: [f64::NAN; NS],
            glass_lqk: f64::NAN,
            conv: EvConv::default(),
            fe: None,
        };
        let mut carb_bg = [0.0f64; N_AQ];
        // The water's carbon (closed layers) with what the carbonates have
        // added, and the CO2 partial pressure it holds at this pH.
        let dic_of = |bg: &[f64; N_AQ]| {
            self.dic_in
                + (bg[Aq::CO2aq as usize] + bg[Aq::HCO3 as usize] + bg[Aq::CO3 as usize]) / self.kg_s
        };
        let dic0 = dic_of(&carb_bg);
        let mut p = self.p_eff(ph, dic0, self.i_in);
        // Everything but the carbonates: the P&K rate at the water's pH times
        // the area times (1 - Omega) (module doc), capped at what is left in
        // the step.
        let carbonates = [Kind::Calcite, Kind::Aragonite, Kind::Dolomite]
            .iter()
            .filter_map(|&k| act.iter().find(|a| ROUTES[a.route].kind == k))
            .count();
        let (mut spec, mut alk) =
            self.non_carbonates(act, plag_row, ph, &carb_bg, &mut rate, &mut dg, p, dic0, stock, &mut sink, gl, &mut grate);
        // The carbonates, with Omega, each against the water the phases before
        // it left. Their own ions raise the ionic strength that sets the
        // activity coefficients in Omega, and their Ca and Mg are in the water
        // the silicates dissolve into, so the pass is repeated with the
        // ionic strength and the carbonates' output of the previous one (four
        // passes: gamma moves by a fraction of a percent by the third).
        if carbonates > 0 {
            let mut carb_move: f64;
            let mut i_use = ionic_strength(&self.closed(&self.with_inlet(&spec)), self.kg_s).max(1e-9);
            let mut pass = 0usize;
            let mut aa: Option<Aa> = None;
            loop {
                // Closed water: the carbonates' own carbon moves its CO2 pressure.
                if self.closed {
                    p = self.p_eff(ph, dic_of(&carb_bg), i_use);
                }
                let a_hco3 = self.carb.k1 * self.carb.k_h * p / a_h;
                let a_co3 = self.carb.k2 * a_hco3 / a_h;
                let (spec_nc, alk_nc) = if pass == 0 {
                    (spec, alk)
                } else {
                    self.non_carbonates(
                        act,
                        plag_row,
                        ph,
                        &carb_bg,
                        &mut rate,
                        &mut dg,
                        p,
                        dic_of(&carb_bg),
                        stock,
                        &mut sink,
                        gl,
                        &mut grate,
                    )
                };
                spec = spec_nc;
                alk = alk_nc;
                let (_, g2, _) = self.carb.gammas(i_use);
                for kind in [Kind::Calcite, Kind::Aragonite, Kind::Dolomite] {
                    let Some(a) = act.iter().find(|a| ROUTES[a.route].kind == kind) else { continue };
                    let r0 = pk_rate_unit_pq(ROUTES[a.route].row, t, a_h, Some(p), 0.0);
                    let ca0 = (spec[Aq::Ca as usize] + self.inlet[Aq::Ca as usize]) / self.kg_s;
                    let mg0 = (spec[Aq::Mg as usize] + self.inlet[Aq::Mg as usize]) / self.kg_s;
                    let (ksp, dol) = match kind {
                        Kind::Calcite => (self.ksp[0], false),
                        Kind::Aragonite => (self.ksp[1], false),
                        _ => (self.ksp[2], true),
                    };
                    // Omega when the phase dissolves at `r` mol m^-2 s^-1 and
                    // adds its cations to the water.
                    let omega = |r: f64| {
                        let dm = r * a.area / self.kg_s;
                        let q = if dol {
                            g2 * (ca0 + dm) * g2 * (mg0 + dm) * a_co3 * a_co3
                        } else {
                            g2 * (ca0 + dm) * a_co3
                        };
                        q / ksp
                    };
                    let r = if omega(0.0) >= 1.0 || r0 <= 0.0 {
                        0.0
                    } else {
                        // r = r0 (1 - Omega(r)): f(r) = r - r0 (1 - Omega(r))
                        // rises with r, f(0) < 0, f(r0) > 0.
                        let (mut lo, mut hi) = (0.0, r0);
                        for _ in 0..60 {
                            let mid = 0.5 * (lo + hi);
                            if mid - r0 * (1.0 - omega(mid)) < 0.0 {
                                lo = mid;
                            } else {
                                hi = mid;
                            }
                        }
                        0.5 * (lo + hi)
                    };
                    let rt = (r * a.area).min(a.n as f64 / self.dt_s);
                    rate[a.route] = rt;
                    add_run(a, rt, &mut spec, &mut alk);
                }
                // How far the carbonates' output moved in this pass (a species the carbonates make under a millionth of its total is not weighed).
                let x_in = carb_bg;
                let mut moved = 0.0f64;
                let mut new_bg = [0.0f64; N_AQ];
                let mut den_of = [0.0f64; N_AQ];
                for q in 0..N_AQ {
                    let new = spec[q] - spec_nc[q];
                    let den = new.abs().max(x_in[q].abs());
                    if den > 0.0 && den > 1e-6 * spec[q].abs() {
                        moved = moved.max((new - x_in[q]).abs() / den);
                        den_of[q] = den;
                    }
                    new_bg[q] = new;
                }
                carb_move = moved;
                if pass < CARB_PASSES_PLAIN || !self.converge || moved < CARB_TOL {
                    carb_bg = new_bg;
                } else {
                    // THE SOLVER CONVERGES OR SAYS SO. The four plain passes left the carbonates' output moving by `CARB_TOL` or more: go on with
                    // Anderson acceleration of the pass as a map of that output (a closed layer's carbonate sees its own carbon in the water but
                    // not its own calcium, so the plain passes can alternate between two outputs for ever: a map whose slope is under -1).
                    let aa = aa.get_or_insert_with(|| {
                        let mut wt = [0.0f64; NX];
                        for q in 0..N_AQ {
                            if den_of[q] > 0.0 {
                                wt[q] = 1.0 / den_of[q];
                            }
                        }
                        Aa::new(wt)
                    });
                    let (mut xv, mut rv) = ([0.0f64; NX], [0.0f64; NX]);
                    for q in 0..N_AQ {
                        xv[q] = x_in[q];
                        rv[q] = new_bg[q] - x_in[q];
                    }
                    let nx = aa.next(&xv, &rv);
                    for q in 0..N_AQ {
                        carb_bg[q] = nx[q];
                    }
                }
                i_use = ionic_strength(&self.closed(&self.with_inlet(&spec)), self.kg_s).max(1e-9);
                pass += 1;
                if pass < CARB_PASSES_PLAIN {
                    continue;
                }
                if !self.converge || moved < CARB_TOL || pass >= CARB_PASSES_MAX {
                    break;
                }
            }
            dg.conv.carb_res = dg.conv.carb_res.max(carb_move);
            if carb_move >= CARB_TOL {
                dg.conv.carb_open = true;
            }
        }
        let alk_kg = (alk + self.inlet_alk) / self.kg_s;
        Eval {
            rate,
            spec: self.closed(&spec),
            alk,
            omega: dg.omega,
            al_tot: dg.al_tot,
            si_tot: dg.si_tot,
            cx_alk: if alk_kg > 0.0 { dg.cx_alk / alk_kg } else { 0.0 },
            sink,
            omega_sink: dg.omega_sink,
            glass: grate,
            glass_lqk: dg.glass_lqk,
            conv: dg.conv,
            fe: dg.fe,
        }
    }

    /// `spec` plus what the water brought in from above.
    fn with_inlet(&self, spec: &[f64; N_AQ]) -> [f64; N_AQ] {
        let mut s = *spec;
        for q in 0..N_AQ {
            s[q] += self.inlet[q];
        }
        s
    }

    /// `spec` with H+ closed by the first dissociation of carbonic acid: the
    /// acid the reactions consume comes from the CO2 in the water.
    fn closed(&self, spec: &[f64; N_AQ]) -> [f64; N_AQ] {
        let mut s = *spec;
        let e = -s[Aq::Hplus as usize];
        s[Aq::CO2aq as usize] -= e;
        s[Aq::H2O as usize] -= e;
        s[Aq::Hplus as usize] = 0.0;
        s[Aq::HCO3 as usize] += e;
        s
    }
}

// ---------------------------------------------------------------------------
// The silicate sweeps as a map of their unknowns, and the accelerated solver that closes them (THE SOLVER CONVERGES OR SAYS SO)
// ---------------------------------------------------------------------------

/// What the silicate sweeps of one call of `Ctx::non_carbonates` read and do not change.
struct SwIn<'a> {
    act: &'a [Active],
    groups: &'a [Group; NR],
    ng: usize,
    /// Which sinks act in this layer (`sinks_on`).
    on: [bool; NS],
    gl: Option<&'a GlassAct>,
    ph: f64,
    dic: f64,
    stock: &'a [f64; N_POOL],
    /// The pool solids the far-from-equilibrium routes make, mol/s.
    far_sol: [f64; N_POOL],
    /// The water before any group, the glass or a sink has acted: the far routes' output, the carbonates' (`bg`) and what arrives from above, mol/s.
    base: [f64; N_AQ],
}

/// The unknowns of the sweeps (each group's theta, the glass's rate, each sink's extent) and the sums they make.
#[derive(Clone)]
struct Sw {
    gspec: [[f64; N_AQ]; NR],
    gsol: [[f64; N_POOL]; NR],
    galk: [f64; NR],
    theta: [f64; NR],
    /// The water as it now stands, mol/s of every species: `base` and everything the groups, the glass and the sinks make.
    cur: [f64; N_AQ],
    sspec: [[f64; N_AQ]; NS],
    ssol: [[f64; N_POOL]; NS],
    salk: [f64; NS],
    /// Each sink's extent, mol/s of its phase.
    sink: [f64; NS],
    /// The glass: its rate (mol Si/s), what it makes and its alkalinity.
    g_r: f64,
    g_spec: [f64; N_AQ],
    g_sol: [f64; N_POOL],
    g_alk: f64,
    /// The speciation of the water the sweep starts from.
    w: Water,
}

impl Sw {
    fn new(ctx: &Ctx, inp: &SwIn) -> Sw {
        let cur = inp.base;
        let i_s = ionic_strength(&ctx.closed(&cur), ctx.kg_s).max(1e-9);
        Sw {
            gspec: [[0.0; N_AQ]; NR],
            gsol: [[0.0; N_POOL]; NR],
            galk: [0.0; NR],
            theta: [0.0; NR],
            cur,
            sspec: [[0.0; N_AQ]; NS],
            ssol: [[0.0; N_POOL]; NS],
            salk: [0.0; NS],
            sink: [0.0; NS],
            g_r: 0.0,
            g_spec: [0.0; N_AQ],
            g_sol: [0.0; N_POOL],
            g_alk: 0.0,
            w: ctx.water(inp.ph, i_s, inp.dic),
        }
    }
}

/// The sweeps' unknowns as one vector: the groups' theta, the glass's rate over its cap (index `NR`), the sinks' extents (from `NR + 1`), each as
/// `Ctx::sweep` measures its move.
const NX: usize = NR + 1 + NS;

/// The most sweeps the accelerated solver adds to the plain ones when `ColumnModel::converge` is on.
// judgment: 150. The plain loops that close do so in 3 to 60 sweeps, the accelerated ones in a median of 10 and a 90th percentile of 20 to 40 (82 to
// 137 the most seen); a state that has not closed in 150 is not one more sweeps will close, and the pH solve makes 33 evaluations per layer.
const CONVERGE_SWEEPS_MAX: usize = 150;
/// The accelerated solver gives a state up when, over this many sweeps, its best move has not fallen to `ACC_PROGRESS` of what it was.
// judgment: 40 sweeps and 0.8 (a contraction worse than 0.9944 a sweep is a state the plain sweeps would not close in the cap either); the closing
// cases the tables print take a median 10 sweeps and a 90th percentile of about 20.
const ACC_WINDOW: usize = 40;
const ACC_PROGRESS: f64 = 0.8;
/// An iterate whose move is this many times the best seen is a blow-up of the extrapolation: the history is dropped and a plain sweep is taken from the best.
// judgment: 3.
const ACC_BLOWUP: f64 = 3.0;
/// The plain sweeps taken after a blow-up before the acceleration starts again.
// judgment: 3.
const ACC_COOL: usize = 3;
/// Depth of the history Anderson acceleration keeps.
// judgment: 5, the usual 3 to 10 of the method for a vector of a few tens.
const AA_M: usize = 5;

/// Anderson acceleration (the usual type-II form, mixing 1; a numerical method, no physical constant) of a fixed-point map x -> F(x), the residuals weighed by `wt` (the weights that make
/// the move of each unknown count as the convergence test counts it).
struct Aa {
    wt: [f64; NX],
    dx: [[f64; NX]; AA_M],
    dr: [[f64; NX]; AA_M],
    len: usize,
    head: usize,
    prev: Option<([f64; NX], [f64; NX])>,
}

impl Aa {
    fn new(wt: [f64; NX]) -> Aa {
        Aa { wt, dx: [[0.0; NX]; AA_M], dr: [[0.0; NX]; AA_M], len: 0, head: 0, prev: None }
    }

    fn reset(&mut self) {
        self.len = 0;
        self.head = 0;
        self.prev = None;
    }

    fn dot(&self, a: &[f64; NX], b: &[f64; NX]) -> f64 {
        let mut s = 0.0;
        for i in 0..NX {
            s += a[i] * b[i] * self.wt[i] * self.wt[i];
        }
        s
    }

    /// The next iterate from this one `x` and its residual `r = F(x) - x`.
    fn next(&mut self, x: &[f64; NX], r: &[f64; NX]) -> [f64; NX] {
        if let Some((px, pr)) = self.prev {
            let slot = self.head;
            for i in 0..NX {
                self.dx[slot][i] = x[i] - px[i];
                self.dr[slot][i] = r[i] - pr[i];
            }
            self.head = (self.head + 1) % AA_M;
            self.len = (self.len + 1).min(AA_M);
        }
        self.prev = Some((*x, *r));
        let m = self.len;
        let mut out = [0.0; NX];
        for i in 0..NX {
            out[i] = x[i] + r[i];
        }
        if m == 0 {
            return out;
        }
        // min over gamma of |r - dR gamma|: the normal equations, ridged against dependent columns.
        let mut a = [[0.0f64; AA_M]; AA_M];
        let mut b = [0.0f64; AA_M];
        let mut dmax = 0.0f64;
        for i in 0..m {
            for j in 0..m {
                a[i][j] = self.dot(&self.dr[i], &self.dr[j]);
            }
            b[i] = self.dot(&self.dr[i], r);
            dmax = dmax.max(a[i][i]);
        }
        if !(dmax > 0.0) {
            return out;
        }
        for i in 0..m {
            a[i][i] += 1e-12 * dmax;
        }
        // Gaussian elimination with partial pivoting.
        let mut gamma = [0.0f64; AA_M];
        let mut ok = true;
        let mut mat = a;
        let mut rhs = b;
        for c in 0..m {
            let mut piv = c;
            for rr in c + 1..m {
                if mat[rr][c].abs() > mat[piv][c].abs() {
                    piv = rr;
                }
            }
            if !(mat[piv][c].abs() > 0.0) {
                ok = false;
                break;
            }
            mat.swap(c, piv);
            rhs.swap(c, piv);
            for rr in c + 1..m {
                let f = mat[rr][c] / mat[c][c];
                for cc in c..m {
                    mat[rr][cc] -= f * mat[c][cc];
                }
                rhs[rr] -= f * rhs[c];
            }
        }
        if ok {
            for c in (0..m).rev() {
                let mut v = rhs[c];
                for cc in c + 1..m {
                    v -= mat[c][cc] * gamma[cc];
                }
                gamma[c] = v / mat[c][c];
            }
        }
        if !ok || gamma.iter().any(|g| !g.is_finite()) {
            self.reset();
            return out;
        }
        for j in 0..m {
            for i in 0..NX {
                out[i] -= gamma[j] * (self.dx[j][i] + self.dr[j][i]);
            }
        }
        if out.iter().any(|v| !v.is_finite()) {
            self.reset();
            for i in 0..NX {
                out[i] = x[i] + r[i];
            }
        }
        out
    }
}

/// The unknowns after a jump along the residual `r` to the nearest bound of their ranges, if `r` is the residual of the last sweep too (the move is
/// the same step each sweep: a drift, not a convergence), else None. The jump is at least two steps and at most `DRIFT_JUMP_MAX`.
// judgment: the residual is the same when no component differs from the last by more than a tenth of the largest, in the weights `wt` (a group
// near saturation moves a few hundredths a sweep as the drifting extents change its water).
const DRIFT_SAME: f64 = 0.1;
fn drift_jump(wt: &[f64; NX], inp: &SwIn, x: &[f64; NX], r: &[f64; NX], prev: &[f64; NX]) -> Option<[f64; NX]> {
    let (mut big, mut diff) = (0.0f64, 0.0f64);
    for i in 0..NX {
        big = big.max(r[i].abs() * wt[i]);
        diff = diff.max((r[i] - prev[i]).abs() * wt[i]);
    }
    if !(big > 0.0) || diff > DRIFT_SAME * big {
        return None;
    }
    let mut t = DRIFT_JUMP_MAX;
    for i in 0..NX {
        let used = i < inp.ng || i == NR || (i > NR && inp.on[i - NR - 1]);
        if !used || r[i] == 0.0 {
            continue;
        }
        let up = if i <= NR { 1.0 } else { f64::INFINITY };
        let room = if r[i] < 0.0 { x[i] / -r[i] } else { (up - x[i]) / r[i] };
        t = t.min(room.max(0.0));
    }
    if t < 2.0 {
        return None;
    }
    let mut out = *x;
    for i in 0..NX {
        out[i] = x[i] + t * r[i];
    }
    Some(out)
}

/// The most steps one drift jump takes.
// judgment: 1e4. A jump ends at a bound of the unknowns (a group's theta in [0, 1], the glass's rate over its cap in [0, 1], an extent from 0); the
// number only keeps a step with no bound in its direction (a sink's extent going up) from leaving the range of the floats.
const DRIFT_JUMP_MAX: f64 = 1.0e4;

impl Ctx<'_> {
    /// What group `k` makes at fraction `th` of its far-from-equilibrium rate: its species (mol/s), alkalinity and pool solids.
    fn group_out(&self, inp: &SwIn, k: usize, th: f64) -> ([f64; N_AQ], f64, [f64; N_POOL]) {
        let g = &inp.groups[k];
        let mut gs = [0.0f64; N_AQ];
        let mut ga = 0.0;
        let mut gl = [0.0f64; N_POOL];
        for m in 0..g.nm {
            let a = &inp.act[g.mem[m]];
            let r = (g.r0 * a.area * th).min(a.cap / self.dt_s);
            add_run(a, r, &mut gs, &mut ga);
            add_pool_run(a, r, &mut gl);
        }
        (gs, ga, gl)
    }

    /// What sink `si` makes at extent `r` (mol/s of its phase): its species, alkalinity and pool solids.
    /// The least extent sink `si` may take, mol/s of its phase: minus what the layer holds of it over the step for a ferrous sink under an air without
    /// O2 (`ferrous_sink`, `sink_hold`), 0 (it only precipitates) otherwise.
    fn sink_floor(&self, si: usize) -> f64 {
        let h = self.sink_hold.get()[si];
        if self.anoxic && ferrous_sink(si) && h > 0.0 {
            -h / self.dt_s
        } else {
            0.0
        }
    }

    fn sink_out(&self, si: usize, r: f64) -> ([f64; N_AQ], f64, [f64; N_POOL]) {
        let mut gs = [0.0f64; N_AQ];
        let mut ga = 0.0;
        add_run_st(&self.sink_st[si], r, &mut gs, &mut ga);
        let st = &self.sink_st[si];
        let mut so = [0.0f64; N_POOL];
        for i in 0..N_POOL {
            so[i] = r * st.sol[i] as f64 / st.phase as f64;
        }
        (gs, ga, so)
    }

    /// One Gauss-Seidel sweep: each group against the water everything else leaves, then the glass, then each sink; the water's speciation
    /// is then refreshed. Returns the largest move of any unknown (a group's theta, the glass's rate over its cap, a sink's extent in `SINK_SCALE`s
    /// of a kg's worth).
    ///
    /// `single_glass`: the glass takes one step of its own map, r -> rate(r), from the rate it holds instead of solving r = rate(r) from none (the
    /// least fixed point). The nested solve is not continuous where the low fixed point of a glass whose rate grows with its own silica disappears
    /// (the rate jumps to the next one, the water at opal's saturation): a fixed point of the sweeps need not exist then, and the sweeps cycle between the two
    /// (a period of five, in the soil of the 20 % glass lava). The single step has every root of r = rate(r) as a fixed point, the low, the unstable
    /// middle and the high, and is continuous.
    fn sweep(&self, inp: &SwIn, s: &mut Sw, conv: &mut EvConv, single_glass: bool) -> f64 {
        let (act, groups, ng, on, gl, ph, dic, stock, far_sol) = (inp.act, inp.groups, inp.ng, inp.on, inp.gl, inp.ph, inp.dic, inp.stock, inp.far_sol);
        let mut dmax = 0.0f64;
        for k in 0..ng {
            let g = &groups[k];
            let mut cb = [0.0f64; N_ION];
            for j in 0..N_ION {
                let q = ION_AQ[j] as usize;
                cb[j] = ((s.cur[q] - s.gspec[k][q]) / self.kg_s).max(0.0);
            }
            let th = self.solve_theta(g, act, &cb, &s.w, ph);
            dmax = dmax.max((th - s.theta[k]).abs());
            s.theta[k] = th;
            let mut gs = [0.0f64; N_AQ];
            let mut ga = 0.0;
            let mut gl = [0.0f64; N_POOL];
            for m in 0..g.nm {
                let a = &act[g.mem[m]];
                let r = (g.r0 * a.area * th).min(a.cap / self.dt_s);
                add_run(a, r, &mut gs, &mut ga);
                add_pool_run(a, r, &mut gl);
            }
            for q in 0..N_AQ {
                s.cur[q] += gs[q] - s.gspec[k][q];
            }
            s.gspec[k] = gs;
            s.gsol[k] = gl;
            s.galk[k] = ga;
        }
        // The glass: Gislason & Oelkers' rate at the water as it now stands
        // (its Al the box's, held by kaolinite or gibbsite, so it feels the
        // silica), times Aradottir et al. 2013's (1 - Q/K) of the glass's
        // own reaction in that water, capped at the Si the step leaves it.
        if let Some(ga) = gl {
            // Its own output is in the water it feels (a well-mixed box),
            // so its rate is the fixed point of rate -> silica, cations ->
            // Al, Q -> rate, taken against what everything else leaves:
            // iterated from none (the least fixed point; without the brake
            // the map is increasing and its slope under 1 where it matters,
            // so it converges from below). The silica everything else
            // makes before the opal sink takes its share back (the opal
            // sink holds what is over saturation, so the glass is to see
            // the gross silica or saturation).
            let si_else = (s.cur[Aq::H4SiO4 as usize] - s.g_spec[Aq::H4SiO4 as usize]
                - if self.use_sinks { s.sspec[0][Aq::H4SiO4 as usize] } else { 0.0 })
                / self.kg_s;
            let cap = ga.cap_si / self.dt_s;
            // The tracked ions the rest of the water holds, mol/kg.
            let mut c_else = [0.0f64; N_ION];
            for j in 0..N_ION {
                let q = ION_AQ[j] as usize;
                c_else[j] = (s.cur[q] - s.g_spec[q]) / self.kg_s;
            }
            let w = &s.w;
            // The glass's rate (mol Si/s, capped) at the glass's own output
            // `r` (mol Si/s).
            let rate_at = |r: f64| -> f64 {
                let c_si = (si_else + r * ga.unit.aq[Aq::H4SiO4 as usize] / self.kg_s).max(0.0);
                let mut la_si = log10(c_si.max(C_FLOOR)) + w.off[I_SI];
                // With the sinks on, the opal sink holds the water's silica
                // at amorphous silica's saturation (a_H4SiO4 = K), so the
                // glass feels no more than that. (Not only convenience: the
                // glass speeds up with silica through the Al, and the opal it
                // makes takes the silica back, so a sweep that let the glass
                // see the silica before the opal took it alternated between
                // two rates for ever.)
                if self.use_sinks {
                    la_si = la_si.min(self.lk_sink[0]);
                }
                let la_al = self.la_al(ph, la_si);
                let k = pow(10.0, self.glass_lk - ph + GLASS_N_AL * la_al) * ga.area;
                // Q of the glass reaction at the water the glass would see:
                // the others' ions and the glass's own at `r`.
                let mut c = [0.0f64; N_ION];
                for jn in 0..N_ION {
                    c[jn] = (c_else[jn] + r * ga.unit.aq[ION_AQ[jn] as usize] / self.kg_s).max(0.0);
                }
                let lqk = self.glass_log_q_over_k(ph, la_si, &c, w);
                // Aradottir et al. 2013 eq. 4's (1 - Q/K); the equation goes
                // negative (precipitation) above saturation and nothing
                // here precipitates glass, so it is held at zero there.
                let brake = if self.glass_brake && lqk > -300.0 { (1.0 - pow(10.0, lqk)).max(0.0) } else { 1.0 };
                (k * brake).min(cap)
            };
            let mut r = 0.0f64;
            let mut met = false;
            if single_glass {
                r = rate_at(s.g_r.clamp(0.0, cap));
                met = true;
            }
            for _ in 0..if single_glass { 0 } else { 60 } {
                let rn = rate_at(r);
                let done = (rn - r).abs() <= 1e-13 * rn;
                r = rn;
                if done {
                    met = true;
                    break;
                }
            }
            if !met {
                // The brake falls as the glass's own output rises, so the
                // map need not be a contraction near saturation: bisect
                // r - rate_at(r), negative at none and not negative at cap.
                let (mut lo, mut hi) = (0.0f64, cap);
                for _ in 0..100 {
                    let mid = 0.5 * (lo + hi);
                    if mid - rate_at(mid) < 0.0 {
                        lo = mid;
                    } else {
                        hi = mid;
                    }
                    if hi - lo <= 1e-14 * hi {
                        break;
                    }
                }
                r = 0.5 * (lo + hi);
                conv.glass_bisect += 1;
                if cap > 0.0 {
                    conv.glass_res = conv.glass_res.max((r - rate_at(r)).abs() / cap);
                }
            }
            dmax = dmax.max((r - s.g_r).abs() / cap);
            let mut gs = [0.0f64; N_AQ];
            for q in 0..N_AQ {
                gs[q] = r * ga.unit.aq[q];
                s.cur[q] += gs[q] - s.g_spec[q];
            }
            s.g_spec = gs;
            s.g_alk = r * ga.unit.alk;
            for i in 0..N_POOL {
                s.g_sol[i] = r * ga.unit.sol[i];
            }
            s.g_r = r;
        }
        // The sinks, each against the water everything else leaves.
        for si in (0..NS).filter(|&si| on[si]) {
            let mut cb = [0.0f64; N_ION];
            for j in 0..N_ION {
                let q = ION_AQ[j] as usize;
                cb[j] = ((s.cur[q] - s.sspec[si][q]) / self.kg_s).max(0.0);
            }
            // What the layer can pay the sink in kaolinite, goethite and
            // K-feldspar: the stock it holds plus what the routes make in
            // the step, less what the other sinks take.
            let mut made = far_sol;
            for i in 0..N_POOL {
                made[i] += s.g_sol[i];
            }
            for k in 0..ng {
                for i in 0..N_POOL {
                    made[i] += s.gsol[k][i];
                }
            }
            for sj in (0..NS).filter(|&sj| on[sj]) {
                if sj != si {
                    for i in 0..N_POOL {
                        made[i] += s.ssol[sj][i];
                    }
                }
            }
            let cap = self.pool_cap(si, stock, &made);
            // A closed layer's two carbonate sinks share its carbon: each sees the water's less what the other takes (the siderite's is nil with O2).
            let dic_si = match si {
                S_CALCITE if self.closed => dic - s.sink[S_SIDERITE] / self.kg_s,
                S_SIDERITE if self.closed => dic - s.sink[S_CALCITE] / self.kg_s,
                _ => dic,
            };
            let r = self.solve_sink(si, &cb, &s.w, ph, dic_si, cap);
            dmax = dmax.max((r - s.sink[si]).abs() / self.kg_s / SINK_SCALE);
            s.sink[si] = r;
            let mut gs = [0.0f64; N_AQ];
            let mut ga = 0.0;
            add_run_st(&self.sink_st[si], r, &mut gs, &mut ga);
            let st = &self.sink_st[si];
            for i in 0..N_POOL {
                s.ssol[si][i] = r * st.sol[i] as f64 / st.phase as f64;
            }
            for q in 0..N_AQ {
                s.cur[q] += gs[q] - s.sspec[si][q];
            }
            s.sspec[si] = gs;
            s.salk[si] = ga;
        }
        let i_s = ionic_strength(&self.closed(&s.cur), self.kg_s).max(1e-9);
        s.w = self.water(ph, i_s, dic);
        dmax
    }

    /// The state's unknowns as a vector (see `NX`).
    fn x_pack(&self, inp: &SwIn, s: &Sw) -> [f64; NX] {
        let mut x = [0.0f64; NX];
        for k in 0..inp.ng {
            x[k] = s.theta[k];
        }
        if let Some(ga) = inp.gl {
            let cap = ga.cap_si / self.dt_s;
            x[NR] = if cap > 0.0 { s.g_r / cap } else { 0.0 };
        }
        for si in (0..NS).filter(|&si| inp.on[si]) {
            x[NR + 1 + si] = s.sink[si] / self.kg_s / SINK_SCALE;
        }
        x
    }

    /// The state the unknowns `x` make (clipped to their ranges): every sum rebuilt, the water's speciation read from it.
    fn x_unpack(&self, inp: &SwIn, x: &[f64; NX], s: &mut Sw) {
        for k in 0..inp.ng {
            let th = x[k].clamp(0.0, 1.0);
            let (gs, ga, gl) = self.group_out(inp, k, th);
            s.theta[k] = th;
            s.gspec[k] = gs;
            s.galk[k] = ga;
            s.gsol[k] = gl;
        }
        if let Some(ga) = inp.gl {
            let cap = ga.cap_si / self.dt_s;
            let r = x[NR].clamp(0.0, 1.0) * cap;
            let mut gs = [0.0f64; N_AQ];
            for q in 0..N_AQ {
                gs[q] = r * ga.unit.aq[q];
            }
            s.g_spec = gs;
            s.g_alk = r * ga.unit.alk;
            for i in 0..N_POOL {
                s.g_sol[i] = r * ga.unit.sol[i];
            }
            s.g_r = r;
        }
        for si in (0..NS).filter(|&si| inp.on[si]) {
            let r = x[NR + 1 + si].max(self.sink_floor(si) / self.kg_s / SINK_SCALE) * self.kg_s * SINK_SCALE;
            let (gs, ga, so) = self.sink_out(si, r);
            s.sink[si] = r;
            s.sspec[si] = gs;
            s.salk[si] = ga;
            s.ssol[si] = so;
        }
        let mut cur = inp.base;
        for k in 0..inp.ng {
            for q in 0..N_AQ {
                cur[q] += s.gspec[k][q];
            }
        }
        if inp.gl.is_some() {
            for q in 0..N_AQ {
                cur[q] += s.g_spec[q];
            }
        }
        for si in (0..NS).filter(|&si| inp.on[si]) {
            for q in 0..N_AQ {
                cur[q] += s.sspec[si][q];
            }
        }
        s.cur = cur;
        let i_s = ionic_strength(&self.closed(&s.cur), self.kg_s).max(1e-9);
        s.w = self.water(inp.ph, i_s, inp.dic);
    }

    /// The plain sweeps ended at their cap with the tolerance unmet: go on with Anderson acceleration of the sweep as a map of its unknowns until
    /// the move of every unknown is under `SWEEP_TOL`, or `CONVERGE_SWEEPS_MAX` sweeps are spent. Leaves in `s` the state of the sweep of the iterate with
    /// the smallest move seen. Returns (met, that move, the sweeps spent).
    // Why this and not under-relaxation or Newton. A sweep is a map F of the unknowns (a group's theta, the glass's rate, a sink's extent) whose
    // fixed point is the water the layer holds; Gauss-Seidel iterates it plainly. Where it does not close it does so in two ways: slowly (a near-neutral
    // mode, the opal and the smectite handing silica to each other: eigenvalue of F' near +1) and not at all (a limit cycle: eigenvalues of F' beyond
    // the unit circle, as at the pH bound with nepheline and the sinks, period 7). Under-relaxation cures the second and makes the first slower. Newton
    // cures both but costs a Jacobian of NX sweeps by differences, F being piecewise (caps, clamps, roots found by bisection) and not smooth at the
    // kinks. Anderson acceleration is a quasi-Newton on the same residual that costs one sweep per iterate, takes the slow mode and the cycle alike,
    // and needs nothing of F but its values; the box [0, 1]^n of the unknowns is kept by clipping.
    fn accelerate(&self, inp: &SwIn, s: &mut Sw, conv: &mut EvConv) -> (bool, f64, u64) {
        let _ = conv;
        let mut wt = [1.0f64; NX];
        let x0 = self.x_pack(inp, s);
        for i in 0..NX {
            wt[i] = 1.0 / x0[i].abs().max(1.0);
        }
        let mut aa = Aa::new(wt);
        let clip = |mut v: [f64; NX]| -> [f64; NX] {
            for k in 0..inp.ng {
                v[k] = v[k].clamp(0.0, 1.0);
            }
            v[NR] = v[NR].clamp(0.0, 1.0);
            for si in (0..NS).filter(|&si| inp.on[si]) {
                v[NR + 1 + si] = v[NR + 1 + si].max(self.sink_floor(si) / self.kg_s / SINK_SCALE);
            }
            v
        };
        let mut x = x0;
        // The iterate with the smallest move seen, and its residual vector.
        let mut best_x = x0;
        let mut best_r = [0.0f64; NX];
        let mut best_res = f64::INFINITY;
        // The best move at the last stagnation check.
        let mut mark = f64::INFINITY;
        let mut last_r = [0.0f64; NX];
        let mut cool = 0usize;
        let mut cool_len = ACC_COOL;
        let mut used = 0u64;
        let mut met = false;
        for it in 0..CONVERGE_SWEEPS_MAX {
            self.x_unpack(inp, &x, s);
            let xs = self.x_pack(inp, s);
            let res = self.sweep(inp, s, &mut EvConv::default(), true);
            used += 1;
            let fx = self.x_pack(inp, s);
            let mut r = [0.0f64; NX];
            for i in 0..NX {
                r[i] = fx[i] - xs[i];
            }
            let worse = res > ACC_BLOWUP * best_res && cool == 0;
            let prev_r = std::mem::replace(&mut last_r, r);
            if res < best_res {
                best_res = res;
                best_x = xs;
                best_r = r;
            }
            if res < SWEEP_TOL {
                met = true;
                break;
            }
            // Not closing: a window with the best move not down by a fifth is a state the sweeps do not close (a limit cycle the acceleration cannot
            // break, or a state with no fixed point): stop spending sweeps on it.
            if (it + 1) % ACC_WINDOW == 0 {
                if best_res > ACC_PROGRESS * mark {
                    break;
                }
                mark = best_res;
            }
            if worse {
                // The acceleration stepped somewhere much worse than the best: forget its history, go back to the best and take plain sweeps
                // from there for `cool_len` iterations (so a plain sweep that is itself worse is not judged at once and sent back to the same
                // point); the next blow-up doubles `cool_len`, since the acceleration restarted from the same sweeps takes the same step.
                aa.reset();
                cool = cool_len;
                cool_len *= 2;
                let mut xn = [0.0f64; NX];
                for i in 0..NX {
                    xn[i] = best_x[i] + best_r[i];
                }
                x = clip(xn);
            } else if let Some(j) = drift_jump(&wt, inp, &xs, &r, &prev_r) {
                // A constant residual: the sweeps move the unknowns by the same step each time (opal giving up what smectite takes, at no restoring
                // force). The map is affine along the step, so it goes on to the nearest bound of the unknowns in one jump.
                aa.reset();
                cool = ACC_COOL;
                x = clip(j);
            } else if cool > 0 {
                cool -= 1;
                let mut xn = [0.0f64; NX];
                for i in 0..NX {
                    xn[i] = xs[i] + r[i];
                }
                x = clip(xn);
            } else {
                x = clip(aa.next(&xs, &r));
            }
        }
        if !met && best_res < NEWTON_FROM {
            let (m, res, n) = self.newton(inp, s, &best_x, best_res);
            met = m;
            best_res = best_res.min(res);
            used += n;
            if m {
                return (true, best_res, used);
            }
        }
        if !met {
            // The least move seen: its sweep is the state returned.
            self.x_unpack(inp, &best_x, s);
            self.sweep(inp, s, &mut EvConv::default(), true);
            used += 1;
        }
        (met, best_res, used)
    }

    /// Newton's method on G(x) = F(x) - x = 0, F the sweep as a map of its unknowns, from `x0` (whose move is `res0`): the Jacobian of F by forward
    /// differences (one sweep per unknown), the step (I - F') dx = G, halved while the move does not fall. Leaves in `s` the state of the sweep of
    /// the last iterate it kept. Returns (met, the least move it reached, the sweeps spent). Where the sweeps cycle, near their fixed point F' has
    /// eigenvalues outside the unit circle: plain sweeps leave it and extrapolation can only guess; Newton's step is the one that does not mind.
    fn newton(&self, inp: &SwIn, s: &mut Sw, x0: &[f64; NX], res0: f64) -> (bool, f64, u64) {
        let mut idx: Vec<usize> = (0..inp.ng).collect();
        idx.push(NR);
        idx.extend((0..NS).filter(|&si| inp.on[si]).map(|si| NR + 1 + si));
        let n = idx.len();
        let clip = |mut v: [f64; NX]| -> [f64; NX] {
            for k in 0..inp.ng {
                v[k] = v[k].clamp(0.0, 1.0);
            }
            v[NR] = v[NR].clamp(0.0, 1.0);
            for si in (0..NS).filter(|&si| inp.on[si]) {
                v[NR + 1 + si] = v[NR + 1 + si].max(self.sink_floor(si) / self.kg_s / SINK_SCALE);
            }
            v
        };
        // F(x) and the move |F(x) - x| of an iterate (the state `s` is left at F(x)'s sweep).
        let eval = |this: &Self, s: &mut Sw, x: &[f64; NX], used: &mut u64| -> ([f64; NX], [f64; NX], f64) {
            this.x_unpack(inp, x, s);
            let xs = this.x_pack(inp, s);
            let res = this.sweep(inp, s, &mut EvConv::default(), true);
            *used += 1;
            let fx = this.x_pack(inp, s);
            (xs, fx, res)
        };
        let mut used = 0u64;
        let mut x = *x0;
        let (mut xs, mut fx, mut res) = eval(self, s, &x, &mut used);
        let mut best = res.min(res0);
        for _ in 0..NEWTON_ITERS {
            if res < SWEEP_TOL {
                return (true, res, used);
            }
            // M = I - F', by forward differences about xs.
            let mut m = [[0.0f64; NX]; NX];
            let mut g = [0.0f64; NX];
            for (a, &i) in idx.iter().enumerate() {
                g[a] = fx[i] - xs[i];
            }
            for (b, &j) in idx.iter().enumerate() {
                let h = NEWTON_H * xs[j].abs().max(1.0);
                // step away from the nearer end of the range
                let up = if j == NR || j < inp.ng { xs[j] + h <= 1.0 } else { true };
                let hh = if up { h } else { -h };
                let mut xp = xs;
                xp[j] += hh;
                let (xp_s, fp, _) = eval(self, s, &xp, &mut used);
                let dxj = xp_s[j] - xs[j];
                for (a, &i) in idx.iter().enumerate() {
                    let dfdx = if dxj.abs() > 1e-300 { (fp[i] - fx[i]) / dxj } else { 0.0 };
                    m[a][b] = if a == b { 1.0 } else { 0.0 } - dfdx;
                }
            }
            // Solve M dx = g (Gaussian elimination, partial pivoting).
            let mut rhs = g;
            let mut ok = true;
            for c in 0..n {
                let mut piv = c;
                for r in c + 1..n {
                    if m[r][c].abs() > m[piv][c].abs() {
                        piv = r;
                    }
                }
                if !(m[piv][c].abs() > 1e-300) {
                    ok = false;
                    break;
                }
                m.swap(c, piv);
                rhs.swap(c, piv);
                for r in c + 1..n {
                    let f = m[r][c] / m[c][c];
                    for cc in c..n {
                        m[r][cc] -= f * m[c][cc];
                    }
                    rhs[r] -= f * rhs[c];
                }
            }
            if !ok {
                break;
            }
            let mut dx = [0.0f64; NX];
            for c in (0..n).rev() {
                let mut v = rhs[c];
                for cc in c + 1..n {
                    v -= m[c][cc] * dx[cc];
                }
                dx[c] = v / m[c][c];
            }
            if dx[..n].iter().any(|v| !v.is_finite()) {
                break;
            }
            // Line search: halve the step until the move falls.
            let mut t = 1.0f64;
            let mut moved = false;
            for _ in 0..NEWTON_HALVINGS {
                let mut xn = xs;
                for (a, &i) in idx.iter().enumerate() {
                    xn[i] += t * dx[a];
                }
                let xn = clip(xn);
                let (nxs, nfx, nres) = eval(self, s, &xn, &mut used);
                if nres < res {
                    x = xn;
                    xs = nxs;
                    fx = nfx;
                    res = nres;
                    moved = true;
                    break;
                }
                t *= 0.5;
            }
            best = best.min(res);
            if !moved {
                break;
            }
        }
        let _ = x;
        (res < SWEEP_TOL, best, used)
    }
}

/// The accelerated solver hands a state to Newton's method when its best move is under this.
// judgment: 100 (a move of a hundred, in the units of the sweeps' unknowns, is no iterate to start from: the state is far from any fixed point).
const NEWTON_FROM: f64 = 100.0;
/// Newton iterations, the shortest step they try (1 / 2^NEWTON_HALVINGS of the full), and the forward-difference step of the Jacobian (relative).
// judgment: 12 iterations of at most 10 unknowns; 6 halvings; 1e-7, a hundred times the bisections' resolution in the sweeps (1e-12 of their range).
const NEWTON_ITERS: usize = 12;
const NEWTON_HALVINGS: usize = 6;
const NEWTON_H: f64 = 1e-7;

/// The refusals of a setting, shared by `weather` and `weather_column`.
fn check_setting(set: &Setting, years: f64) -> Result<(), WeatherError> {
    if !(set.t_k >= 273.0 && set.t_k <= 373.5) {
        return Err(WeatherError::Setting("t_k outside 273 to 373 K"));
    }
    if !(set.runoff_m_per_yr > 0.0 && set.runoff_m_per_yr.is_finite()) {
        return Err(WeatherError::Setting("runoff must be positive"));
    }
    if !(set.p_co2_atm > 0.0 && set.p_co2_atm.is_finite()) {
        return Err(WeatherError::Setting("p_co2 must be positive"));
    }
    if !(set.area_m2 > 0.0 && set.area_m2.is_finite()) {
        return Err(WeatherError::Setting("area must be positive"));
    }
    if !(set.dt_years > 0.0 && set.dt_years.is_finite()) {
        return Err(WeatherError::Setting("dt must be positive"));
    }
    if !(years >= 0.0 && years.is_finite()) {
        return Err(WeatherError::Setting("years must not be negative"));
    }
    Ok(())
}

/// Pore-water residence time of one layer, years: porosity x thickness /
/// runoff (Maher 2010's tau_f = phi L / q), if the layer's thickness is known.
fn residence_years(layer: &Layer, set: &Setting) -> Option<f64> {
    layer_thickness_m(layer, set.area_m2).map(|h| layer.porosity_pm as f64 / 1000.0 * h / set.runoff_m_per_yr)
}

/// The constants of a run of steps of `dt` years at `set`.
fn make_ctx(set: &Setting, dt: f64) -> Ctx<'_> {
    let carb = Carb::at(set.t_k);
    Ctx {
        set,
        carb,
        kg_s: set.runoff_m_per_yr * set.area_m2 * RHO_W / YEAR_S,
        dt_s: dt * YEAR_S,
        ksp: [
            pow(10.0, log_ksp_calcite(set.t_k)),
            pow(10.0, log_ksp_aragonite(set.t_k)),
            pow(10.0, log_ksp_dolomite(set.t_k)),
        ],
        lk: std::array::from_fn(|d| log_k_diss(d, set.t_k)),
        lk_gib: analytic(set.t_k, &LLNL_GIBBSITE),
        lk_kao: analytic(set.t_k, &LLNL_KAOLINITE),
        lk_cx: std::array::from_fn(|c| analytic(set.t_k, &CX[c])),
        lg_hco3: log10(carb.k1 * carb.k_h * set.p_co2_atm),
        p_co2: set.p_co2_atm,
        inlet: [0.0; N_AQ],
        inlet_alk: 0.0,
        use_sinks: false,
        sink_st: std::array::from_fn(|s| sink_stoich_of(&SINKS[s])),
        lk_sink: std::array::from_fn(|s| {
            if s == S_CALCITE {
                log_ksp_calcite(set.t_k)
            } else if s == S_SIDERITE {
                log_ksp_siderite(set.t_k)
            } else {
                analytic(set.t_k, &SINK_DISS[sink_diss(s)].k)
            }
        }),
        closed: false,
        dic_in: 0.0,
        i_in: 1e-9,
        glass_lk: glass_log_k(set.t_k),
        glass_on: false,
        // judgment: Table 7 starts at 0 C and the box takes 273.0 K (-0.15 C):
        // the 0 C value serves the last 0.15 K.
        glass_lk_eq: log_k_basalt_glass(set.t_k.max(273.15)).unwrap_or(f64::INFINITY),
        glass_brake: true,
        front: None,
        converge: false,
        hold: false,
        pool_debt: false,
        anoxic: false,
        lk_fe_sheet: [analytic(set.t_k, &GREENALITE_K), analytic(set.t_k, &LLNL_MINNESOTAITE)],
        sink_hold: std::cell::Cell::new([0.0; NS]),
    }
}

/// What a layer's step says of its solver: which loops ended unmet in the evaluation that gave the answer (and the pH solve), by how much, and
/// the trials of the pH solve.
#[derive(Clone, Copy, Debug, Default)]
struct LConv {
    open: [bool; N_LOOPS],
    res: [f64; N_LOOPS],
    trials: u32,
    trials_open: u32,
    trials_rescued: u32,
    extra_sweeps: u64,
}

impl LConv {
    /// Fold in another layer of the same step: a loop is unmet in the step if it was in any layer, the residual is the worst, the trials add.
    fn fold(&mut self, o: &LConv) {
        for l in 0..N_LOOPS {
            self.open[l] |= o.open[l];
            self.res[l] = self.res[l].max(o.res[l]);
        }
        self.trials += o.trials;
        self.trials_open += o.trials_open;
        self.trials_rescued += o.trials_rescued;
        self.extra_sweeps += o.extra_sweeps;
    }
}

impl Conv {
    /// Count one finished step of a run (its layers folded in `sc`).
    fn count_step(&mut self, sc: &LConv) {
        self.steps += 1;
        if sc.open.iter().any(|&b| b) {
            self.unconverged_steps += 1;
        }
        for l in 0..N_LOOPS {
            if sc.open[l] {
                self.steps_by_loop[l] += 1;
            }
            self.worst_by_loop[l] = self.worst_by_loop[l].max(sc.res[l]);
        }
        self.trial_evals += sc.trials as u64;
        self.trial_unconverged += sc.trials_open as u64;
        if sc.trials_open > 0 {
            self.trial_steps += 1;
        }
        self.trial_rescued += sc.trials_rescued as u64;
        self.extra_sweeps += sc.extra_sweeps;
    }
}

/// What one step of one layer leaves.
struct LayerStep {
    /// Activity pH of the water leaving the layer.
    ph: f64,
    /// The pH solve ended at a bound of its bracket (`PH_LO`, `PH_HI`).
    ph_bound: bool,
    /// The rates and the saturation report at that pH.
    ev: Eval,
    /// Ionic strength of the water leaving the layer (what it carried in
    /// included), mol/kg.
    i_out: f64,
    /// Whole moles of each aqueous species the step's reactions made
    /// (negative: used), H+ closed.
    ledger: [i128; N_AQ],
    /// Dissolved inorganic carbon of the water leaving, mol/kg, and the CO2
    /// the water leaving carries over the step, mol.
    dic_out: f64,
    co2_out: f64,
    /// Moles of each sink phase the step made.
    sunk: [i64; NS],
    /// Moles of the glass's silicon the step dissolved.
    glass_si: i64,
    /// What the solver's loops ended with.
    conv: LConv,
    /// Test build only: what the sinks saw (see `TestLayerStep::sink_dbg`).
    #[cfg(test)]
    sink_dbg: SinkDbg,
}

/// Test build only: the reservoir's elements as the sinks met them, each sink's whole bundles asked for and allowed, and what limited them.
#[cfg(test)]
#[derive(Clone, Copy, Debug)]
pub(crate) struct SinkDbg {
    /// `solution` after the routes and the glass, before the sinks (the step's own release, plus what the reservoir held).
    pub pre: [i64; N_EL],
    /// the layer's kaolinite, goethite, K-feldspar before the sinks
    pub stock: [i64; N_POOL],
    pub acc_before: [f64; NS],
    pub want: [i64; NS],
    pub limit: [i64; NS],
    pub made: [i64; NS],
}

/// The bracket the pH of a layer's water is solved in (bisection, 32 halvings: a root at the end of it is found to 12 / 2^32).
const PH_LO: f64 = 1.0;
const PH_HI: f64 = 13.0;

/// One step of one layer: the pH at which the water leaving carries the
/// alkalinity that came in (`ctx.inlet_alk`) plus what the layer's minerals
/// add, their rates at that pH against the water that came in (`ctx.inlet`)
/// plus what they add, and the whole-mole reactions. The reactions draw on
/// and write into `solution`; nothing is withdrawn from it. On an error the
/// layer and `solution` may be half-changed: the caller restores them.
fn layer_step(
    ctx: &Ctx,
    layer: &mut Layer,
    solution: &mut [i64; N_EL],
    acc: &mut [f64; NA],
    stoich: &[Stoich],
    g: f64,
) -> Result<LayerStep, WeatherError> {
    let set = ctx.set;
    let carb = ctx.carb;
    // THE ROCK FRONT (module doc): the share of each primary phase, and of the glass, a coherent layer can lose in this step; None for a layer
    // that is not coherent rock, and for every layer of a column without a front.
    let share = ctx.front.filter(|_| front_applies(layer.origin)).map(|f| f.share(ctx.dt_s / YEAR_S));
    // The step's active phases.
    let mut act: Vec<Active> = Vec::new();
    for (i, r) in ROUTES.iter().enumerate() {
        let n = layer.mol_of(r.phase);
        if n <= 0 {
            continue;
        }
        let Some(apm) = area_per_mol(r.phase, g) else { continue };
        let mut a = Active::new(i, n, n as f64 * apm, stoich[i]);
        if let (Some(sh), true) = (share, front_caps(r.phase)) {
            a.cap = n as f64 * sh;
        }
        act.push(a);
    }
    let mut gl = if ctx.glass_on { glass_act(layer, g, ctx.anoxic) } else { None };
    if let (Some(ga), Some(sh)) = (gl.as_mut(), share) {
        ga.cap_si = ga.n_si as f64 * sh;
    }
    let n_ab = layer.mol_of(Phase::Albite) as f64;
    let n_an = layer.mol_of(Phase::Anorthite) as f64;
    let plag_row = plagioclase_row(if n_ab + n_an > 0.0 { n_an / (n_ab + n_an) } else { 0.0 });

    // The pH at which the water leaving carries the alkalinity the minerals
    // add (to what it came in with): g(ph) = (pH of that water) - ph, falling
    // through zero.
    // The carbon the water holds in a closed layer: what came in plus what the
    // layer's reactions net (the carbonates', since a route that takes CO2 from
    // the acid gives it back as HCO3-).
    let mut stock: [f64; N_POOL] = std::array::from_fn(|i| layer.mol_of(POOL[i]) as f64);
    if ctx.anoxic && ctx.use_sinks {
        // THE FERROUS SINKS GIVE BACK: what the layer holds of each, net of the whole moles its account owes (made or dissolved, not yet booked)
        let rts = sinks_of(true);
        ctx.sink_hold.set(std::array::from_fn(|si| {
            if ferrous_sink(si) {
                (layer.mol_of(rts[si].phase) as f64 + acc[NR + si] * ctx.sink_st[si].phase as f64).max(0.0)
            } else {
                0.0
            }
        }));
    }
    if ctx.pool_debt && ctx.use_sinks {
        // THE POOL KEEPS ITS DEBTS: what the layer's own sinks took of the pool in earlier steps and no whole bundle has booked yet (`acc`, in bundles) is not the
        // stock's to spend again; and what the routes and the glass made of it (or used) in earlier steps and the whole moles have not booked yet (their carried
        // remainders) is the stock's already, as the continuous solve has it: the stock the continuous solve spends is the stock it has itself booked
        for (si, st) in ctx.sink_st.iter().enumerate() {
            let owed = acc[NR + si];
            if owed > 0.0 {
                for i in 0..N_POOL {
                    if st.sol[i] < 0 {
                        stock[i] -= owed * (-st.sol[i]) as f64;
                    }
                }
            }
        }
        for (r, st) in stoich.iter().enumerate() {
            if acc[r] > 0.0 {
                for i in 0..N_POOL {
                    stock[i] += acc[r] * st.sol[i] as f64;
                }
            }
        }
        if let Some(ga) = gl.as_ref() {
            if acc[GL_SLOT] > 0.0 {
                for i in 0..N_POOL {
                    stock[i] += acc[GL_SLOT] * ga.unit.sol[i] as f64;
                }
            }
        }
    }
    let dic_of = |ev: &Eval| -> f64 {
        ctx.dic_in
            + (ev.spec[Aq::CO2aq as usize] + ev.spec[Aq::HCO3 as usize] + ev.spec[Aq::CO3 as usize]) / ctx.kg_s
    };
    // (trials, trials with sweeps or passes unmet, trials rescued, sweeps the converging solver spent)
    let trial_tally = std::cell::Cell::new((0u32, 0u32, 0u32, 0u64));
    let g_of = |ph: f64| -> (f64, Eval) {
        let ev = ctx.eval(&act, plag_row, ph, &stock, gl.as_ref());
        let t = trial_tally.get();
        trial_tally.set((t.0 + 1, t.1 + ev.conv.open() as u32, t.2 + ev.conv.rescued as u32, t.3 + ev.conv.extra_sweeps as u64));
        let alk_kg = (ev.alk + ctx.inlet_alk) / ctx.kg_s;
        let i = ionic_strength(&ctx.with_inlet(&ev.spec), ctx.kg_s);
        let ph_out = if ctx.closed {
            ctx.solve_closed(dic_of(&ev), alk_kg, ev.si_tot, i.max(1e-9))
        } else {
            carb.solve(set.t_k, ctx.p_co2, alk_kg, Some(i.max(1e-9))).ph
        };
        (ph_out - ph, ev)
    };
    let (mut lo, mut hi) = (PH_LO, PH_HI);
    for _ in 0..32 {
        let mid = 0.5 * (lo + hi);
        if g_of(mid).0 > 0.0 {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    let ph = 0.5 * (lo + hi);
    // The bracket's end never moved: the water's pH is beyond the bound (a root nearer than the solver's resolution to it is the same to it).
    let ph_bound = hi == PH_HI || lo == PH_LO;
    let (g_fin, ev) = g_of(ph);
    let i_out = ionic_strength(&ctx.with_inlet(&ev.spec), ctx.kg_s).max(1e-9);
    // The carbon and CO2 of the water leaving: an open layer's is at the soil
    // air's CO2 pressure; a closed layer's is what it carried in.
    let (dic_out, co2_out) = if ctx.closed {
        let dic = dic_of(&ev);
        let (m0, _, _) = ctx.closed_parts(ph, dic, i_out);
        (dic, m0 * ctx.kg_s * ctx.dt_s)
    } else {
        let alk_kg = (ev.alk + ctx.inlet_alk) / ctx.kg_s;
        let r = carb.solve(set.t_k, ctx.p_co2, alk_kg, Some(i_out));
        (r.co2_aq + r.hco3 + r.co3, dissolved_co2(ctx, i_out))
    };

    // Whole-mole extents, remainders carried.
    let mut ledger = [0i128; N_AQ];
    for a in &act {
        if ev.rate[a.route] <= 0.0 {
            continue;
        }
        let per = a.st.phase;
        acc[a.route] += ev.rate[a.route] * ctx.dt_s / per as f64;
        let k = (acc[a.route].floor() as i64).min(a.n / per);
        if k <= 0 {
            continue;
        }
        acc[a.route] -= k as f64;
        for &(name, mult) in route_bundle(a.route, ctx.anoxic) {
            let rx = reaction_of(name);
            apply(rx, k * mult, layer, solution).map_err(WeatherError::Reaction)?;
            for &(sp, c) in rx.terms {
                if let Species::Aq(q) = sp {
                    ledger[q as usize] += c as i128 * (k * mult) as i128;
                }
            }
        }
    }
    // The glass: the moles of its silicon the rate asked for (remainders
    // carried), as one congruent piece (`glass_piece`), no more than it holds.
    let mut glass_si = 0i64;
    if let Some(ga) = &gl {
        if ev.glass > 0.0 {
            acc[GL_SLOT] += ev.glass * ctx.dt_s;
            let k = (acc[GL_SLOT].floor() as i64).min(ga.n_si);
            if k > 0 {
                let g_now = layer.glass.expect("a glass was active");
                let mut piece = glass_piece_with(&g_now, k, ctx.anoxic);
                if ctx.pool_debt && k < ga.n_si {
                    // THE POOL KEEPS ITS DEBTS: a piece with an odd Al books one of its Al as gibbsite instead of the half kaolinite the continuous solve counts for it
                    // (`glass_piece`: n_kao = Al / 2, floor), a share of a kaolinite short of the stock the solve has spent, in a thin layer a tenth of its step. A
                    // piece of one Si fewer (a few at most) with an even Al books the kaolinite whole; the Si left over stays in the carried remainder, as every
                    // fraction of a mole does.
                    let mut kk = k;
                    while piece.as_ref().is_some_and(|pc| pc.cat.al % 2 != 0) && kk > 1 && k - kk < 8 {
                        kk -= 1;
                        let cand = glass_piece_with(&g_now, kk, ctx.anoxic);
                        if cand.as_ref().is_some_and(|pc| pc.cat.al % 2 == 0) {
                            piece = cand;
                            break;
                        }
                    }
                }
                match piece {
                    Some(pc) => {
                        let led = apply_glass(layer, solution, &pc).map_err(WeatherError::Reaction)?;
                        for q in 0..N_AQ {
                            ledger[q] += led[q];
                        }
                        acc[GL_SLOT] -= pc.cat.si as f64;
                        if k >= ga.n_si {
                            acc[GL_SLOT] = acc[GL_SLOT].min(1.0);
                        }
                        glass_si = pc.cat.si;
                    }
                    None => acc[GL_SLOT] = acc[GL_SLOT].min(1.0),
                }
            }
        }
    }
    // The sinks: whole bundles of the secondary phases the water's saturation
    // asked for (remainders carried), no more than the layer's kaolinite and
    // goethite and the reservoir's dissolved elements can pay for. What the
    // layer or the reservoir cannot supply is left in the water (the
    // continuous solve above had assumed it taken).
    let mut sunk = [0i64; NS];
    #[cfg(test)]
    let mut sink_dbg = SinkDbg {
        pre: *solution,
        stock: std::array::from_fn(|i| layer.mol_of(POOL[i])),
        acc_before: std::array::from_fn(|si| acc[NR + si]),
        want: [0; NS],
        limit: [0; NS],
        made: [0; NS],
    };
    if ctx.use_sinks {
        for (si, rt) in sinks_of(ctx.anoxic).iter().enumerate() {
            let st = &ctx.sink_st[si];
            if ev.sink[si] < 0.0 && ctx.anoxic && ferrous_sink(si) {
                // THE FERROUS SINKS GIVE BACK: whole bundles of the phase dissolved (the bundle run forwards), no more than the layer holds
                acc[NR + si] += ev.sink[si] * ctx.dt_s / st.phase as f64;
                let want = -(acc[NR + si].ceil() as i64);
                let k = want.min(layer.mol_of(rt.phase) / st.phase);
                if k <= 0 {
                    acc[NR + si] = acc[NR + si].max(-1.0);
                    continue;
                }
                let snap_layer = layer.clone();
                let snap_sol = *solution;
                let mut done = Ok(());
                for &(name, mult) in rt.bundle {
                    if let Err(e) = apply(reaction_of(name), -k * mult, layer, solution) {
                        done = Err(e);
                        break;
                    }
                }
                if done.is_err() {
                    *layer = snap_layer;
                    *solution = snap_sol;
                    acc[NR + si] = acc[NR + si].max(-1.0);
                    continue;
                }
                acc[NR + si] += k as f64;
                acc[NR + si] = acc[NR + si].max(-1.0);
                sunk[si] = -k * st.phase;
                for &(name, mult) in rt.bundle {
                    for &(sp, c) in reaction_of(name).terms {
                        if let Species::Aq(q) = sp {
                            ledger[q as usize] += c as i128 * (-k * mult) as i128;
                        }
                    }
                }
                continue;
            }
            if ev.sink[si] <= 0.0 {
                continue;
            }
            acc[NR + si] += ev.sink[si] * ctx.dt_s / st.phase as f64;
            let want = acc[NR + si].floor() as i64;
            #[cfg(test)]
            {
                sink_dbg.want[si] = want;
                sink_dbg.limit[si] = sink_limit(rt, layer, solution);
            }
            if want <= 0 {
                continue;
            }
            let k = want.min(sink_limit(rt, layer, solution));
            if k <= 0 {
                acc[NR + si] = acc[NR + si].min(1.0);
                continue;
            }
            let snap_layer = layer.clone();
            let snap_sol = *solution;
            let mut done = Ok(());
            for &(name, mult) in rt.bundle {
                let rx = reaction_of(name);
                if let Err(e) = apply(rx, k * mult, layer, solution) {
                    done = Err(e);
                    break;
                }
            }
            if done.is_err() {
                // A step of the bundle the net count did not foresee (the
                // order of its reactions): put it all back and take none.
                *layer = snap_layer;
                *solution = snap_sol;
                acc[NR + si] = acc[NR + si].min(1.0);
                continue;
            }
            acc[NR + si] -= k as f64;
            if ctx.hold {
                // THE QUANTUM CARRIES: what the continuous solve took and no bundle has yet made stays owed (its ions are kept in the reservoir,
                // `hold_target`), up to `HOLD_CAP` bundles.
                acc[NR + si] = acc[NR + si].min(HOLD_CAP);
            } else if acc[NR + si] > 1.0 {
                acc[NR + si] = acc[NR + si].fract();
            }
            sunk[si] = k * st.phase;
            #[cfg(test)]
            {
                sink_dbg.made[si] = k;
            }
            for &(name, mult) in rt.bundle {
                for &(sp, c) in reaction_of(name).terms {
                    if let Species::Aq(q) = sp {
                        ledger[q as usize] += c as i128 * (k * mult) as i128;
                    }
                }
            }
        }
    }
    // Close the acid: the net H+ the reactions left is made up by (or sent
    // back to) carbonic acid.
    if ledger[Aq::Hplus as usize] != 0 {
        let e = -ledger[Aq::Hplus as usize];
        let rx = reaction_of("carbonic acid: first dissociation");
        let e64 = i64::try_from(e).map_err(|_| WeatherError::Overflow("acid closure"))?;
        apply(rx, e64, layer, solution).map_err(WeatherError::Reaction)?;
        for &(sp, c) in rx.terms {
            if let Species::Aq(q) = sp {
                ledger[q as usize] += c as i128 * e;
            }
        }
    }
    // What the solver's loops ended with in the evaluation that gave this answer, and in the pH solve.
    let mut conv = LConv::default();
    let tt = trial_tally.get();
    (conv.trials, conv.trials_open, conv.trials_rescued, conv.extra_sweeps) = (tt.0, tt.1, tt.2, tt.3);
    conv.res[L_SWEEP] = ev.conv.sweep_res;
    conv.open[L_SWEEP] = ev.conv.sweep_open;
    conv.res[L_GLASS] = ev.conv.glass_res;
    conv.open[L_GLASS] = ev.conv.glass_res >= SWEEP_TOL;
    conv.res[L_CARB] = ev.conv.carb_res;
    conv.open[L_CARB] = ev.conv.carb_open;
    if ph_bound {
        conv.res[L_BOUND] = g_fin.abs();
        conv.open[L_BOUND] = true;
    } else {
        conv.res[L_PH] = g_fin.abs();
        conv.open[L_PH] = !(g_fin.abs() < PH_RES_TOL);
    }
    Ok(LayerStep {
        ph,
        ph_bound,
        ev,
        i_out,
        ledger,
        dic_out,
        co2_out,
        sunk,
        glass_si,
        conv,
        #[cfg(test)]
        sink_dbg,
    })
}

/// The most bundles of sink `rt` the layer's phases and the reservoir's
/// elements can pay for, from the bundle's net change (the sequence inside a
/// bundle is ordered so no reaction needs what a later one makes).
fn sink_limit(rt: &SinkRoute, layer: &Layer, solution: &[i64; N_EL]) -> i64 {
    let mut dph: Vec<(Phase, i128)> = Vec::new();
    let mut del = [0i128; N_EL];
    for &(name, mult) in rt.bundle {
        for &(sp, c) in reaction_of(name).terms {
            let d = c as i128 * mult as i128;
            match sp {
                Species::Phase(p) => match dph.iter_mut().find(|e| e.0 == p) {
                    Some(e) => e.1 += d,
                    None => dph.push((p, d)),
                },
                Species::Aq(a) => {
                    for &(e, n) in a.formula() {
                        del[e as usize] += d * n as i128;
                    }
                }
                Species::Glass => {}
            }
        }
    }
    let mut k = i64::MAX as i128;
    for &(p, d) in &dph {
        if d < 0 {
            k = k.min(layer.mol_of(p) as i128 / -d);
        }
    }
    for i in 0..N_EL {
        if del[i] < 0 {
            k = k.min(solution[i] as i128 / -del[i]);
        }
    }
    k.max(0) as i64
}

/// What leaves with one step's runoff.
struct Leaving {
    /// Element moles: every species produced (not the water, which is the
    /// runoff itself), the runoff, and the CO2 dissolved in it.
    out: [i128; N_EL],
    load: [i128; N_AQ],
    /// Moles of water that left.
    water: i128,
}

/// The CO2 the water leaving at ionic strength `i` carries, mol per step
/// (Henry's law with the neutral species' activity coefficient).
fn dissolved_co2(ctx: &Ctx, i: f64) -> f64 {
    ctx.carb.k_h * ctx.p_co2 / pow(10.0, log_gamma_neutral(i)) * ctx.kg_s * ctx.dt_s
}

/// What leaves when `n_w` mol of water and `co2` mol of CO2 go out carrying
/// the species the step's reactions made (`ledger`, whole moles).
fn leaving(ledger: &[i128; N_AQ], n_w: i128, co2: f64) -> Leaving {
    let mut out = [0i128; N_EL];
    let mut load = [0i128; N_AQ];
    let w = n_w + ledger[Aq::H2O as usize];
    for a in Aq::ALL {
        let l = ledger[a as usize];
        if l > 0 && a != Aq::H2O {
            load[a as usize] = l;
            for &(e, n) in a.formula() {
                out[e as usize] += l * n as i128;
            }
        }
    }
    out[El::H as usize] += 2 * w;
    out[El::O as usize] += w;
    let c = co2.round() as i128;
    out[El::C as usize] += c;
    out[El::O as usize] += 2 * c;
    Leaving { out, load, water: w }
}

/// The first element the reservoir cannot pay out, if any.
fn short_of(out: &[i128; N_EL], solution: &[i64; N_EL]) -> Option<El> {
    (0..N_EL).find(|&i| out[i] > solution[i] as i128).map(|i| ELS[i])
}

/// Weather `layer` for `years` under `set`, drawing the water, CO2 and O2 from
/// `solution` (build one with `feed`) and taking the export out of it. The
/// layer's glass (`weather_column_with` and `ColumnModel::glass` weather it),
/// pore water and solutes are left alone. Per element, layer +
/// `solution` + `Export::out` after equals layer + `solution` before, exactly.
/// A step the reservoir cannot pay for is not taken: the run stops there with
/// `Export::stop` set and everything before it done.
pub fn weather(
    layer: &mut Layer,
    solution: &mut [i64; N_EL],
    set: &Setting,
    years: f64,
) -> Result<Export, WeatherError> {
    check_setting(set, years)?;
    layer.check().map_err(WeatherError::Layer)?;
    let mut ex = Export::new(residence_years(layer, set));
    if years == 0.0 {
        return Ok(ex);
    }
    let (n_steps, dt) = steps_of(set, years);
    let ctx = make_ctx(set, dt);
    let stoich: Vec<Stoich> = ROUTES.iter().map(stoich_of).collect();
    let g = grain_m(layer);
    // Sub-mole remainders, in bundles, per route.
    let mut acc = [0.0f64; NA];
    let mut out = [0i128; N_EL];
    let mut load = [0i128; N_AQ];
    let mut co2_used = 0i128;
    let mut water = 0i128;
    let mut ph_sum = 0.0;
    let mut glass_si = 0i128;
    let n_w = step_water_mol(set, dt);

    for step in 0..n_steps {
        let snap_layer = layer.clone();
        let snap_sol = *solution;
        let st = match layer_step(&ctx, layer, solution, &mut acc, &stoich, g) {
            Ok(st) => st,
            Err(e) => {
                *layer = snap_layer;
                *solution = snap_sol;
                if let WeatherError::Reaction(ReactionError::ShortSolution { el, .. }) = e {
                    ex.stop = Some(Stop::Starved(el));
                    break;
                }
                return Err(e);
            }
        };
        // What leaves: every species produced (not the water, which is the
        // runoff itself), the runoff, and the CO2 dissolved in it.
        let lv = leaving(&st.ledger, n_w, st.co2_out);
        if let Some(el) = short_of(&lv.out, solution) {
            *layer = snap_layer;
            *solution = snap_sol;
            ex.stop = Some(Stop::Starved(el));
            break;
        }
        for i in 0..N_EL {
            solution[i] -= lv.out[i] as i64;
            out[i] += lv.out[i];
        }
        for i in 0..N_AQ {
            load[i] += lv.load[i];
        }
        water += lv.water.max(0);
        co2_used += (-st.ledger[Aq::CO2aq as usize]).max(0);
        ph_sum += st.ph;
        glass_si += st.glass_si as i128;
        if st.ph_bound {
            ex.ph_bound_steps += 1;
        }
        ex.conv.count_step(&st.conv);
        if step == 0 {
            ex.ph_first = st.ph;
            for (route, &om) in st.ev.omega.iter().enumerate() {
                if !om.is_nan() {
                    ex.omega_first.push((ROUTES[route].phase, om));
                }
            }
            ex.al_first = st.ev.al_tot;
            ex.si_first = st.ev.si_tot;
            ex.complexed_alk_first = st.ev.cx_alk;
        }
        ex.ph_last = st.ph;
        ex.steps += 1;
        ex.years += dt;
    }
    let narrow = |x: i128, what: &'static str| i64::try_from(x).map_err(|_| WeatherError::Overflow(what));
    for i in 0..N_EL {
        ex.out[i] = narrow(out[i], "export elements")?;
    }
    for i in 0..N_AQ {
        ex.load[i] = narrow(load[i], "export load")?;
    }
    ex.water_mol = narrow(water, "export water")?;
    ex.co2_consumed = narrow(co2_used, "CO2 consumed")?;
    ex.glass_si = narrow(glass_si, "glass dissolved")?;
    if ex.steps > 0 {
        ex.ph_mean = ph_sum / ex.steps as f64;
    }
    Ok(ex)
}

// ---------------------------------------------------------------------------
// The column
// ---------------------------------------------------------------------------

/// Maher & Chamberlain 2014's scale factor tau = e^2 (Science 343: 1502, text
/// under Eq. 3 and SI p. 2: it "allows for the concentration to reach 99.9 %
/// of ceq when the travel time equals the equilibrium time"). The column does
/// not use it (its rates and its equilibrium are the box's own); the reference
/// formulas below take it as a parameter, 1 for a plain Damkohler number.
pub const MAHER_TAU: f64 = std::f64::consts::E * std::f64::consts::E;

/// Maher & Chamberlain 2014 Eq. 1 and SI S9: the Damkohler coefficient
/// Dw = L phi / Teq = L phi Rn / Ceq, m/yr, for a reactive flowpath of
/// `l_phi_m` (length times effective porosity, m), a net reaction rate `r_n`
/// and an equilibrium concentration `c_eq` (the rate's concentration unit per
/// year over the concentration's).
pub fn maher_dw(l_phi_m: f64, r_n: f64, c_eq: f64) -> f64 {
    l_phi_m * r_n / c_eq
}

/// Maher & Chamberlain 2014 Eq. 3 and SI S10: the mean concentration of the
/// water leaving a catchment whose travel times are exponentially distributed
/// (a well-mixed stage), C = (C0 + Ceq x) / (1 + x) with x = tau Dw / q, `q`
/// the runoff in m/yr and `d_w` in m/yr.
pub fn maher_mixed(c_eq: f64, c_0: f64, d_w: f64, q: f64, tau: f64) -> f64 {
    let x = tau * d_w / q;
    (c_0 + c_eq * x) / (1.0 + x)
}

/// Maher & Chamberlain 2014 SI S3 (and Maher 2010 Eq. 3 integrated): the
/// concentration at the end of one flowpath (plug flow), C = C0 exp(-x) +
/// Ceq (1 - exp(-x)), x = tau Dw / q.
pub fn maher_piston(c_eq: f64, c_0: f64, d_w: f64, q: f64, tau: f64) -> f64 {
    let e = exp(-tau * d_w / q);
    c_0 * e + c_eq * (1.0 - e)
}

/// The runoff elasticity d ln W / d ln q of the flux W = q C of `maher_mixed`
/// with C0 = 0: tau Dw / (q + tau Dw). 1 at the thermodynamic limit (q far
/// below tau Dw), 0 on the kinetic plateau (q far above it). Derived here from
/// Eq. 3; the paper prints no elasticity.
pub fn maher_elasticity(d_w: f64, q: f64, tau: f64) -> f64 {
    tau * d_w / (q + tau * d_w)
}

/// A layer of a column as the first step's water left it.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct StagePoint {
    /// The layer's pore-water residence time, years (porosity x thickness /
    /// runoff), if its thickness is known.
    pub residence_years: Option<f64>,
    /// Activity pH of the water leaving the layer.
    pub ph: f64,
    /// That pH is a bound of the solver (1 or 13: `Export::ph_bound_steps`), not a solution: the water's true pH is beyond it.
    pub ph_bound: bool,
    /// Dissolved Na+ + K+ + 2 Mg++ + 2 Ca++ in that water, eq per kg.
    pub cations_eq_kg: f64,
    /// Dissolved silica H4SiO4, mol per kg.
    pub si_mol_kg: f64,
    /// Alkalinity, eq per kg.
    pub alk_eq_kg: f64,
    /// Whether the layer was closed to CO2 (below the soil zone), and the
    /// dissolved inorganic carbon of the water leaving it, mol per kg.
    pub closed: bool,
    pub dic_mol_kg: f64,
    /// log10 (Q/K) of the glass reaction (Aradottir et al. 2012a Table 3 and 7,
    /// as `rate.rs` has it) in the water leaving the layer, NaN if the layer
    /// held no glass or the column's model has none. Negative: the glass is
    /// under its solubility and dissolves at (1 - Q/K) of its law's rate.
    pub glass_log_q_over_k: f64,
}

/// Weather a column of `layers`, top first, for `years` under `set`. The
/// runoff enters the top layer and runs down through every layer in turn; the
/// export is what leaves the bottom one.
///
/// Each layer is the box of `weather` with one addition: the water arrives
/// carrying what the layers above dissolved. The layer finds the pH at which
/// the water leaving carries the alkalinity that came in plus what its own
/// minerals add, and dissolves each mineral at the P&K rate at that pH times
/// (1 - Omega) against that water (the solutes from above in the ion
/// activities, so the throttle closes as the water loads). Water that has
/// picked up solutes in the layers above therefore dissolves less downstream,
/// and a column deep enough for the water to reach saturation exports
/// runoff x its saturated concentration whatever the runoff, which is the flux
/// law of catchments at the thermodynamic limit (Maher 2010 Eqs 2-4, 1-D
/// advection-reaction along a flowpath with Rd (1 - c/ceq); Maher &
/// Chamberlain 2014's Damkohler coefficient Dw = L phi / Teq, SI S1-S10).
/// A layer's residence time is porosity x thickness / runoff (`StagePoint`,
/// `Export::flush_years` for the sum): the layer's Damkohler number is that
/// time over the time its minerals take to load the water to saturation, and
/// it enters through the box's balance of dissolution against flushing.
///
/// A layer is one well-mixed stage (the exponential travel-time form of
/// Maher & Chamberlain's SI S10); a column of many layers tends to the single
/// flowpath of their S3, so a thick layer should be cut into slices no thicker
/// than the distance its water takes to load (Maher 2010 Table 1: metres to
/// tens of metres).
///
/// `solution_in` is the reservoir of rain water and air for the run (build it
/// with `feed`; only H, C and O are drawn). The whole of it is accounted:
/// layers + `Export::unspent` + `Export::out` after equal layers + `solution_in`
/// before, per element, exactly (the reactions of every layer draw on and
/// write into the one reservoir, and only the bottom layer's water is
/// withdrawn). A step the reservoir cannot pay for is not taken, as in
/// `weather`. A refused call (bad setting, an invalid layer, no layers, a
/// reaction the table refuses) changes nothing from that step on and says why
/// in `Export::refused`.
///
/// Quasi-steady, as the box: each step finds the profile the step's starting
/// minerals hold and holds it for the step, so the total residence time down
/// the column (`Export::flush_years`) should be well under `dt_years`.
///
/// Every layer is open to the CO2 at `Setting::p_co2_atm` and the only
/// secondary phases are kaolinite and gibbsite (`ColumnModel::OPEN`, the column
/// as it was first built). A deep column then saturates at tens of meq/kg;
/// `weather_column_with(.., &ColumnModel::DEEP)` closes the water to CO2 below
/// the soil zone and lets opal, smectite and calcite precipitate (module doc).
pub fn weather_column(layers: &mut [Layer], solution_in: [i64; N_EL], set: &Setting, years: f64) -> Export {
    weather_column_with(layers, solution_in, set, years, &ColumnModel::OPEN)
}

/// Depth of the soil zone, m: the water in layers whose mid-depth is above it
/// is open to the soil air at `Setting::p_co2_atm`; below it, closed to CO2.
// judgment: 2 m. The CO2 closure needs a depth and no read source gives one
// (`soil-co2.md`: Maher 2010's closed column is saturated from the top, Dyer &
// Brook's soil CO2 rises with depth through the 1.4 m they measured). 2 m is of
// the order of a forest's rooting depth, below which neither respiration nor
// the air feeds the water; the benchmark prints the column for 0 to 10 m.
pub const SOIL_ZONE_M: f64 = 2.0;

/// What `weather_column_with` adds to the column of `weather_column`.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct ColumnModel {
    /// Depth of the soil zone, m. A layer whose mid-depth is above it is open
    /// to the soil air at `Setting::p_co2_atm` (the water re-equilibrates with
    /// it in the layer, as the box's does); a layer below it is closed to CO2:
    /// the water arrives carrying the carbon it left the soil zone with, the
    /// reactions turn its CO2 into alkalinity without replacing it, and the pH
    /// is the one at which that carbon and the alkalinity balance (so it
    /// rises as the carbon is used up). `None`: every layer open, as the
    /// column was before. A layer of unknown thickness is open.
    pub soil_zone_m: Option<f64>,
    /// Amorphous silica (opal), smectite, calcite, the iron-free Montmor-Ca
    /// and analcime precipitate wherever the water is over their saturation,
    /// holding it at Omega 1 (module doc) as far as the layer's solids can pay
    /// for them: silica and the cations Ca, Mg and Na, which no other phase
    /// here takes back.
    pub sinks: bool,
    /// The layers' glass dissolves by Gislason & Oelkers 2003's law (`glass_rate_m2`),
    /// congruently, in whole moles. Off, a glass is left alone, as `weather`
    /// and `ColumnModel::OPEN` always did. Meant with `sinks` on: the glass's
    /// brakes are its own solubility (module doc: the (1 - Q/K) of Aradottir et
    /// al. 2013, which binds only near pH 12) and the Al activity, so without
    /// the silica, calcium and sodium sinks the water of a glassy layer runs
    /// to molar silica.
    pub glass: bool,
    /// The rock front (module doc, "The rock front"): the surface the water wets in COHERENT rock and the speed of the reaction front into it,
    /// which cap what a step can take of each primary phase and of the glass. `None`: the column as it was, every number bit for bit.
    pub front: Option<Front>,
    /// THE SOLVER CONVERGES OR SAYS SO. Off (today's column, bit for bit): the silicate sweeps stop at `SWEEPS` or `SWEEPS_GLASS` whether or not they
    /// have met `SWEEP_TOL`, and the carbonate passes are four. On: a sweep loop that has not met its tolerance in its cap goes on with an
    /// accelerated solver (Anderson acceleration, jumps along a drift, Newton's method as the last resort: `Ctx::accelerate`) until it does, or until
    /// `CONVERGE_SWEEPS_MAX` or a stall ends it; the carbonate passes go on past their four until they move less than `CARB_TOL`
    /// (`CARB_PASSES_MAX`); and what still has no solution is counted in `Export::conv`, as it always is. A layer step whose silicate sweeps met
    /// their tolerance in the plain cap and that holds no carbonate is the same bits either way.
    pub converge: bool,
    /// THE QUANTUM CARRIES. Off (today's column, bit for bit): a sink's whole bundles (a smectite bundle is 2 units that take 100 Ca, 140 Mg and 884 Si from the water and 311 kaolinite from the layer;
    /// Montmor-Ca's 33 Ca, 66 Mg, 466 Si; analcime's 24 Na, 27 Si) are paid out of the one step's own release, because the water of a step leaves with the step: a step
    /// whose release is 1.9 bundles of Mg forms one bundle, not the 1.8 the continuous solve asked for, and the fraction goes out in the water (the whole part of
    /// a carried remainder is dropped too). A glassy or crystalline layer whose release sits near a whole number of bundles then gives a water that jumps
    /// with the step (module doc, "The sinks' quantum"). On: the fraction of a bundle the continuous solve took out of the water and the whole-mole ledger has
    /// not yet precipitated is KEPT in the reservoir (the water leaves with the continuous solve's composition) and the next step's bundle is paid from it; the
    /// carried remainder is kept whole up to `HOLD_CAP` bundles. The element book is exact (the kept moles stay in `unspent`).
    pub hold: bool,
    /// THE AIR IN THE ROCK (R3, module doc). `None`: every layer open to `Setting::p_co2_atm` above `soil_zone_m` and closed below it, the column as it
    /// was, every number bit for bit. `Some`: each layer above the water table holds CO2 at its own pressure, supplied from the surface by diffusion and
    /// barometric pumping and consumed by the water's weathering (`Gas`), and `soil_zone_m` decides nothing.
    pub gas: Option<Gas>,
    /// THE POOL KEEPS ITS DEBTS (the slicing hunt, module doc "Slicing"). Off (today's column, bit for bit): the continuous solve lets a sink spend the layer's whole
    /// kaolinite, goethite and K-feldspar stock (`Ctx::pool_cap`) in EVERY step, though what a step took of it and no whole bundle has yet made (the carried remainder) has
    /// not been taken out of the stock: a layer whose stock is under a bundle's worth (a smectite bundle takes 311 kaolinite) keeps asking the same stock again, its water
    /// leaves the continuous solve as if the clay had formed, the bookkeeping cannot pay it, and the part of the remainder over `HOLD_CAP` is let go into the exit water.
    /// An Al that is spent twice. On: the stock the continuous solve may spend is the layer's less the pool solids the layer's own sinks' owed bundles have already taken, plus
    /// what its routes and glass owe it (their carried remainders), and a glass piece with an odd Al is cut one Si thinner (so its Al is whole kaolinite): a layer's sinks can
    /// never take over a step more of a pool solid than the layer holds and makes, the remainder never exceeds what the stock can pay, and the whole bundles pay it as they
    /// fill. Changes nothing where the stock is never short (a lone thick layer), or a column with no sinks.
    pub pool_debt: bool,
    /// THE AIR WITHOUT OXYGEN (module doc). Off (today's column, bit for bit): the air holds O2 and the routes oxidise every Fe++ the rock gives up to
    /// goethite as it is released (fayalite, ferrosilite, hedenbergite, annite and the glass's ferrous iron), magnetite to hematite, the smectite sink's
    /// ferrous iron comes from goethite by the oxidation run backwards, and the box draws the O2 from `solution`. On: the air holds none, so nothing
    /// is oxidised: the ferrous silicates and the glass give their Fe++ to the water (a tracked ion with its LLNL complexes, and the ferrous
    /// silicates' Omega binds through it), magnetite gives its Fe++ and keeps its ferric iron as goethite, the smectite sink takes its Fe++ from the
    /// water, and siderite precipitates wherever the water is over its saturation. No reaction takes or gives O2.
    pub anoxic: bool,
}

impl ColumnModel {
    /// The column as `weather_column` always was: every layer open to the
    /// soil air, no secondary phase but kaolinite and gibbsite.
    pub const OPEN: ColumnModel = ColumnModel { soil_zone_m: None, sinks: false, glass: false, front: None, converge: false, hold: false, gas: None, pool_debt: false, anoxic: false };
    /// Closed to CO2 below `SOIL_ZONE_M`, with the silica, calcium,
    /// magnesium and sodium sinks.
    pub const DEEP: ColumnModel = ColumnModel { soil_zone_m: Some(SOIL_ZONE_M), sinks: true, glass: true, front: None, converge: false, hold: false, gas: None, pool_debt: false, anoxic: false };
}

// ---------------------------------------------------------------------------
// The rock front (R2: rock is not soil)
// ---------------------------------------------------------------------------

/// The reaction front of coherent rock: the surface per volume the water wets, and how fast the front goes in from it (module doc, "The
/// rock front"). In a step of `dt` years a coherent layer can lose at most `share(dt)` of each primary phase and of its glass.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Front {
    /// Wetted surface, m2 per m3 of rock.
    pub wetted_m2_m3: f64,
    /// Speed of the front into the rock, m per year (`front_speed_m_yr` of the layer's temperature).
    pub speed_m_yr: f64,
}

impl Front {
    /// The share of what a layer holds that a step of `dt_years` can take: the volume the front sweeps, `min(1, S v dt)`.
    pub fn share(&self, dt_years: f64) -> f64 {
        (self.wetted_m2_m3 * self.speed_m_yr * dt_years).min(1.0)
    }

    /// A pahoehoe flow (and the roof of a lava tube, which runs in pahoehoe: no clinker) at `t_k`: the joints of a column `COLUMN_WIDTH_M` wide,
    /// both walls wet.
    pub fn pahoehoe(t_k: f64) -> Front {
        Front { wetted_m2_m3: joint_wetted_m2_m3(COLUMN_WIDTH_M), speed_m_yr: front_speed_m_yr(t_k) }
    }

    /// An aa flow at `t_k`: the joints of the massive part and the clinker, `CLINKER_SHARE` of the flow in `CLINKER_D_M` pieces.
    pub fn aa(t_k: f64) -> Front {
        Front {
            wetted_m2_m3: joint_wetted_m2_m3(COLUMN_WIDTH_M) + clinker_surface_m2_m3(CLINKER_SHARE, CLINKER_D_M),
            speed_m_yr: front_speed_m_yr(t_k),
        }
    }
}

/// The reference temperature of the front's speed, K: 23 C, the mean annual temperature of the Guadeloupe clasts (Sak et al. 2018 p. 27, read:
/// "MAP = 1800 mm and MAT = 23 C" at Deshaies, MAP 3400 mm and MAT 23 C at Bras David; `rock-water-access.md` A2).
pub const FRONT_T_REF_K: f64 = 273.15 + 23.0;
/// The speed of the front at `FRONT_T_REF_K`: 0.18 mm per kyr, m per year. Sak et al. 2018 p. 27 (read), "0.18 mm kyr-1" for the Guadeloupe
/// clasts (0.18 +/- 0.07, MAP 3400 mm, MAT 23 C; `rock-water-access.md` A2). The same paper gives 0.21 +/- 0.15, 0.29 +/- 0.11 (laser ablation) and
/// 0.08 (MAP 1800 mm); Costa Rica's clasts 0.27-0.5 (A1, A2). The one full-text warm-wet value is the reference: no rain term.
pub const FRONT_V_REF_M_YR: f64 = 0.18e-3 / 1000.0;
/// The apparent activation energy of the front, J/mol: "about 50 kJ mol-1", Sak et al. 2004 (GCA 68: 1453, abstract: "Basalt rind formation
/// rates in lower temperature settings described in the literature are also consistent with interface-controlled weathering with an apparent
/// activation energy of about 50 kJ mol-1"; `rock-water-access.md` A1). ABSTRACT ONLY: the paper's full text is closed, and the number is
/// what the literature's rind rates fit, not a measurement of one basalt.
pub const FRONT_EA_J_MOL: f64 = 50.0e3;

/// The speed of the front into coherent basalt at `t_k`, m per year: `FRONT_V_REF_M_YR` at `FRONT_T_REF_K` with an Arrhenius law at
/// `FRONT_EA_J_MOL`. A pure function of the temperature (no rain term: `rock-water-access.md` A4 says precipitation dominates in the dated
/// cold-dry moraines, which the benchmarks print against it).
pub fn front_speed_m_yr(t_k: f64) -> f64 {
    FRONT_V_REF_M_YR * exp(-FRONT_EA_J_MOL / R_GAS * (1.0 / t_k - 1.0 / FRONT_T_REF_K))
}

/// The width of a basalt column, m.
// judgment: 0.5 m, the middle of the 25-100 cm that Goehring & Morris 2008 (preprint p. 14) print for the Columbia River Basalt's lower
// colonnades ("average column side width is between 25 and 100 cm"; `rock-water-access.md` B1).
pub const COLUMN_WIDTH_M: f64 = 0.5;
/// The share of an aa flow that is clinker: 39 %, the mean of the 20 flow units at Paauilo ("17 to 66 percent, averaging 39 percent"),
/// Wentworth & Macdonald 1953 p. 61 (`rock-water-access.md` B4; 15 to 45 % in the 11 sections on Oahu).
pub const CLINKER_SHARE: f64 = 0.39;
/// The diameter of a clinker fragment, m.
// judgment: 0.10 m. Wentworth & Macdonald 1953 p. 61 say the fragments run "from a fraction of an inch to several feet in diameter, although
// most are less than 1 foot" (0.3 m): 10 cm is a third of that bound, one value for a size the source does not give (`rock-water-access.md`
// B4 prints 1, 5, 10 and 30 cm: 600, 120, 60 and 20 m2 per m3 of clinker).
pub const CLINKER_D_M: f64 = 0.10;

/// The crack surface of a column field, m2 per m3, each crack counted once (shared by its two columns): Goehring & Morris 2008 Eq. 16 (preprint
/// p. 11), the crack density per unit area `2 / (sqrt(3) w)` of hexagonal columns of mean width `w` (`rock-water-access.md` B2).
pub fn joint_surface_m2_m3(width_m: f64) -> f64 {
    2.0 / (sqrt(3.0) * width_m)
}

/// The same with both walls of every crack wet (a joint is two faces): twice Eq. 16.
pub fn joint_wetted_m2_m3(width_m: f64) -> f64 {
    2.0 * joint_surface_m2_m3(width_m)
}

/// The surface of clinker, m2 per m3 of the flow: the specific area of spheres `6 / d`, per m3 of clinker, times the clinker's `share` of the flow
/// (an upper bound: every face wet, no pore filling; `rock-water-access.md` B4's own arithmetic).
pub fn clinker_surface_m2_m3(share: f64, d_m: f64) -> f64 {
    share * 6.0 / d_m
}

/// Whether a layer of this `Origin` is coherent rock to the front: igneous or metamorphic (`Erupted`, `Intruded`, `Metamorphosed`). The
/// other origins are sediment, regolith, soil, carbonate or not sourced (`Quenched` pillows and hyaloclastite, `Altered`): untouched in v1.
// judgment: which origins. `Erupted` also holds ash (the enum: "lava or ash that cooled at the surface"), which is not coherent; the book has
// no way to tell, so a layer built as `Erupted` is a lava flow here.
pub fn front_applies(origin: Origin) -> bool {
    matches!(origin, Origin::Erupted | Origin::Intruded | Origin::Metamorphosed)
}

/// Whether the front caps this phase: the rock's primary minerals and its oxides (what a rind consumes alike). Not the carbonates (held by their
/// own Omega: a drip through limestone is calcite's equilibrium, not this) and not kaolinite (the layer's own weathering product, in the rind
/// behind the front).
// judgment: that list. Nothing read puts the carbonates or the clay behind a rind, and the design says "sediment, regolith and carbonate layers are
// untouched in v1"; the evaporites (gypsum, anhydrite, halite) are not in coherent igneous rock and are capped like the rest if a layer holds them.
fn front_caps(p: Phase) -> bool {
    !matches!(p, Phase::Calcite | Phase::Aragonite | Phase::Dolomite | Phase::Kaolinite)
}

// ---------------------------------------------------------------------------
// The air in the rock (R3)
// ---------------------------------------------------------------------------

/// Free-air diffusion coefficient of CO2 at `GAS_D0_T0_K` and `GAS_D0_P0_MB`, m2/s: 1.38e-5, Massman 1998 as Andreas relays it (Appendix A of a FSU COAPS
/// marine-meteorology workshop volume, Table A5, Eq. A12.5: `vadose-gas.md` 1a). SECONDARY: Massman's paper itself was not opened. Three other values in the
/// same table agree within 0.06e-5 at 0 C (1b) and the Fuller-Schettler-Giddings route agrees to 3 % at the INEEL laboratory's conditions (1d).
pub const GAS_D0_M2_S: f64 = 1.38e-5;
/// The reference temperature, K, and pressure, mb, of `GAS_D0_M2_S` (Table A5's caption, `vadose-gas.md` 1a).
pub const GAS_D0_T0_K: f64 = 273.15;
pub const GAS_D0_P0_MB: f64 = 1013.25;
/// The temperature exponent of the free-air diffusivity: Massman's 1.81 (Eq. A12.5; the Reid et al. form's is 1.75, `vadose-gas.md` 1a, 1b). SECONDARY, as the
/// coefficient.
pub const GAS_D0_EXPONENT: f64 = 1.81;
/// The standard atmosphere, Pa (the definition), for the CO2 pressure in atm.
pub const GAS_ATM_PA: f64 = 101_325.0;
/// The rock's water, as a share of the rock's volume: 4 %. The air's share of a layer's pores is the rest.
// judgment: 4 % by volume. Los Alamos tuff holds "<4% volumetric" water (Vold 1997, `vadose-gas.md` 3a: tuff, not basalt); no in-situ air share of a basalt
// was found (3d). Yucca Mountain's 60-90 % saturated cores and the Idaho basalt plugs (3b, 3c) are not the dry interior this stands for.
pub const GAS_WATER_VOL: f64 = 0.04;
/// The most of a layer's pores the water may fill: half.
// judgment: 0.5. A layer of porosity under 8 % holds less than 4 % of water; the rock's water cannot fill more than the pores it has, and no source gives
// a saturation for a tight basalt.
pub const GAS_WATER_MAX_SHARE: f64 = 0.5;
/// Vold 1997 (LANL, `vadose-gas.md` 4a), Eq. 47 and Eq. 49: the pumped diffusion of the gas at the effective permeability of the fractured tuff (3 mm
/// fractures a metre apart) is 1e-3 m2/s at K 2.3e-9 m2. Eq. 45: 4e-7 m2/s at the matrix's K of 1e-12 m2. The two are one line through the origin (the
/// printed formula, 2 (2/pi)^2 theta_a K p0 / (mu eps) x the sum of (pressure swing / p)^2, rebuilt from its printed constants gives 1.3e-7 and 3.0e-4: a
/// factor pi^4 / 32 = 3.04 under the printed results, which Vold's own arithmetic does not reproduce; the coefficient is therefore taken from the printed
/// results, not from the formula).
pub const VOLD_D_FRACTURED_M2_S: f64 = 1.0e-3;
pub const VOLD_K_FRACTURED_M2: f64 = 2.3e-9;
pub const VOLD_D_MATRIX_M2_S: f64 = 4.0e-7;
pub const VOLD_K_MATRIX_M2: f64 = 1.0e-12;
/// The pumped diffusivity per unit of permeability, 1/s: Vold's fractured case, D / K = 4.35e5. With the matrix's K it gives 4.35e-7 m2/s (the printed 4e-7,
/// 9 % over: the two printed results are one significant figure each).
// judgment: the coefficient is Los Alamos's, at its pressure (0.8e5 Pa), its air share (0.4) and its weather (the sum of (dp/p)^2 about 4e-5, Vold Eq. 41):
// the formula's D_p goes as p0 and its sum as 1 / p0^2 at a given swing, and the air share cancels (theta_a / eps), so another planet's pressure and weather
// would change it and no law for them was read. No attenuation with depth (Vold's pressure waves die over 44 m weekly and 320 m yearly at K 1e-12, and
// further in open rock: the roofs here are 5 to 135 m).
pub const VOLD_PUMP_PER_S: f64 = VOLD_D_FRACTURED_M2_S / VOLD_K_FRACTURED_M2;
/// The outer solve's tolerance: the largest change of a layer's pressure over its pressure is under this (the design's 1 %).
pub const GAS_TOL: f64 = 0.01;
/// The outer solve's turns at most (the design's 30). An unmet solve is counted (`Conv::gas_unmet`).
pub const GAS_TURNS_MAX: usize = 30;
/// A layer's CO2 pressure is never under this share of the surface air's: the water must be open to a pressure over zero (the solve's own bound).
// judgment: 1e-8. Far under any pressure a layer's own water holds (a pH 10.7 water of 0.14 meq/kg holds about 1e-3 of the air's), so it binds nowhere; it keeps the
// logarithm of the solve and the carbonate equilibrium finite. A first floor of 1e-4 bound in the deep layers of a tight rock (their water's own pressure is a few
// times under it) and left the balance with no solution.
pub const GAS_P_FLOOR: f64 = 1.0e-8;
/// The change of a layer's pressure is measured against its own pressure, but not against less than this share of the surface air's.
// judgment: 1 %. A layer whose gas is a hundredth of the air's changes by a tolerance of the air's own hundredth, a few thousandths of a pH unit.
const GAS_TOL_FLOOR: f64 = 0.01;
/// The balance of a turn (`gas_balance`) is closed when its residual, in the surface air's concentration, is under this.
// judgment: 1e-6 (a millionth of the air's CO2: far under the 1 % that decides the turns).
const GAS_BALANCE_TOL: f64 = 1.0e-6;
/// The damping of the outer iteration: the share of the balance's answer taken at a turn (Anderson's mixing).
// judgment: 0.8. A probe on the seed 22 slab (135 m, k 1e-10, 18 layers) of 0.5, 0.8 and 1.0 took 8 turns each; at 0.5 the last turn ended at the tolerance's edge
// (the real run's own change 0.037), at 0.8 and 1.0 it was 0.014 and 0.016, and the water's cations 0.617, 0.625 and 0.625 meq/kg: the tolerance's own 1 to 2 %.
const GAS_DAMP: f64 = 0.8;
/// Anderson's memory, turns.
// judgment: 5.
const GAS_ANDERSON_M: usize = 5;

/// How the rock's permeability falls with depth, as the ground water's law (`ground::DepthLaw`: Saar & Manga 2004's exponential to `z_t_m`, the power law of
/// the continental crust below; the numbers are the caller's, from `ground::Set::depth`). Copied field by field so `Gas` stays `Copy` and `PartialEq`;
/// the law itself is `DepthLaw::f`.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct GasDepth {
    pub z_ref_m: f64,
    pub z_e_m: f64,
    pub z_t_m: f64,
    pub p: f64,
}

impl GasDepth {
    pub fn of(law: &DepthLaw) -> GasDepth {
        GasDepth { z_ref_m: law.z_ref_m, z_e_m: law.z_e_m, z_t_m: law.z_t_m, p: law.p }
    }

    /// The factor on the permeability of the reference depth at depth `z_m`: `DepthLaw::f`.
    pub fn f(&self, z_m: f64) -> f64 {
        DepthLaw { z_ref_m: self.z_ref_m, z_e_m: self.z_e_m, z_t_m: self.z_t_m, p: self.p }.f(z_m)
    }
}

/// The air in the rock (`ColumnModel::gas`).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Gas {
    /// Depth of the water table under the column's top, m: a layer whose mid-depth is above it is unsaturated and holds its own CO2; one below is closed to
    /// it. `None`: the whole column is unsaturated (the roof of a dry tube).
    pub table_depth_m: Option<f64>,
    /// The rock's permeability to air, m2, at the depth law's reference depth (the whole column's when `depth` is `None`). The caller's: for a lava the
    /// ground water's law for its age (`Gas::lava`); a judgment where the caller has no rock class.
    pub perm_m2: f64,
    /// The pressure of the air, Pa (the free-air diffusivity goes as 1 / P).
    pub p_total_pa: f64,
    /// The fall of the permeability with depth (the ground water's depth law); `None`: the same at every depth.
    pub depth: Option<GasDepth>,
}

impl Gas {
    /// The air in a lava of age `age_yr`: the ground water's permeability for its age (`ground::Set::basalt_log_k`, log10 of the permeability at the depth
    /// law's reference depth) and the ground water's depth law (`Set::depth`), under `table_depth_m` of unsaturated rock (`None`: all of it), the air at
    /// `p_total_pa`.
    pub fn lava(set: &super::ground::Set, age_yr: f64, p_total_pa: f64, table_depth_m: Option<f64>) -> Gas {
        Gas { table_depth_m, perm_m2: pow(10.0, set.basalt_log_k(age_yr)), p_total_pa, depth: Some(GasDepth::of(&set.depth)) }
    }
}

/// The free-air diffusion coefficient of CO2 at `t_k` and `p_pa`, m2/s: `GAS_D0_M2_S` (T / T0)^1.81 (P0 / P) (Massman 1998 via Andreas, Eq. A12.5: SECONDARY).
pub fn co2_air_diffusivity_m2_s(t_k: f64, p_pa: f64) -> f64 {
    GAS_D0_M2_S * pow(t_k / GAS_D0_T0_K, GAS_D0_EXPONENT) * (GAS_D0_P0_MB / (p_pa / 100.0))
}

/// The air's share of a rock of porosity `phi` (fraction of the bulk volume): the pores less the rock's water, `GAS_WATER_VOL` of the volume and at most
/// `GAS_WATER_MAX_SHARE` of the pores.
pub fn air_filled_porosity(phi: f64) -> f64 {
    (phi - GAS_WATER_VOL.min(GAS_WATER_MAX_SHARE * phi)).max(0.0)
}

/// Millington & Quirk's relative diffusivity D / D0 = theta_a^(10/3) / phi^2 (as Ortiz et al. 2025 Eq. 2 print it: `vadose-gas.md` 2a). Measured in a tight
/// tuff "approximately an order of magnitude lower" (2e): an upper estimate. 0 for a rock with no pores.
pub fn millington_quirk(theta_a: f64, phi: f64) -> f64 {
    if !(phi > 0.0) || !(theta_a > 0.0) {
        return 0.0;
    }
    pow(theta_a, 10.0 / 3.0) / (phi * phi)
}

/// The pumped term, m2/s: Vold's coefficient (`VOLD_PUMP_PER_S`) times the rock's permeability.
pub fn pumped_diffusivity_m2_s(perm_m2: f64) -> f64 {
    VOLD_PUMP_PER_S * perm_m2.max(0.0)
}

/// A layer's gas diffusivity, m2/s: (the Millington & Quirk part, the pumped part).
pub fn gas_diffusivity_m2_s(t_k: f64, p_pa: f64, phi: f64, perm_m2: f64) -> (f64, f64) {
    let d0 = co2_air_diffusivity_m2_s(t_k, p_pa);
    (d0 * millington_quirk(air_filled_porosity(phi), phi), pumped_diffusivity_m2_s(perm_m2))
}

/// What a column with `ColumnModel::gas` says of its air (`Export::gas`; empty with the gas off). Per layer, top first.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct GasReport {
    /// The model was on for this run.
    pub on: bool,
    /// Each layer's mid-depth and thickness, m, and whether it holds its own gas (open): above the water table and not sealed (a layer with no diffusivity
    /// at all, and every layer below it, is closed).
    pub depth_mid_m: Vec<f64>,
    pub thickness_m: Vec<f64>,
    pub open: Vec<bool>,
    /// The diffusivity of the layer's gas, m2/s: the Millington & Quirk part and the pumped part.
    pub d_mq_m2_s: Vec<f64>,
    pub d_pump_m2_s: Vec<f64>,
    /// The CO2 pressure each open layer's water was open to, atm (the surface air's for a closed layer: not read).
    pub p_atm: Vec<f64>,
    /// What each layer took from its gas, mol of CO2 per m2 and year, run mean (the dissolved carbon the layer's water gained less what its reactions
    /// and sinks carry: negative where the water degasses), and the flow of CO2 through the layer's top (the sum of its own and every open layer
    /// below it).
    pub take_mol_m2_yr: Vec<f64>,
    pub flow_top_mol_m2_yr: Vec<f64>,
    /// What the solve reads of each layer's water, run means: the alkalinity of the water leaving it (eq/kg), its ionic strength (mol/kg), and the carbon its own
    /// reactions and sinks add to the water (net: a carbonate's, less a sink's), mol per m2 and year.
    pub alk_eq_kg: Vec<f64>,
    pub i_out: Vec<f64>,
    pub net_c_mol_m2_yr: Vec<f64>,
    /// The solve: turns of the outer iteration, column runs spent (the turns and the last, real, one), whether the largest relative change fell under
    /// `GAS_TOL`, that change at the last turn, and the same measured on the real run's uptake against the pressures it ran at.
    pub turns: u32,
    pub runs: u32,
    pub met: bool,
    pub residual: f64,
    pub residual_final: f64,
    /// The largest relative change of each turn, in order.
    pub history: Vec<f64>,
}

/// A layer's place in the air: its geometry and diffusivity.
struct GasGeom {
    h: Vec<f64>,
    mid: Vec<f64>,
    d_mq: Vec<f64>,
    d_pump: Vec<f64>,
    d: Vec<f64>,
    /// The layers open to their own gas are the first `n_open`. The layers whose thickness is known, and so have a place in depth, are the first `n_placed`: from
    /// the first layer of unknown thickness down (it cannot be placed) the gas model does not reach, and the water there is open to the surface's air, as the old
    /// rule had it for `soil_zone_m`.
    n_open: usize,
    n_placed: usize,
}

/// The pressures a run gives the layers (and which layers are open to them).
struct GasRun {
    open: Vec<bool>,
    p_atm: Vec<f64>,
}

fn gas_geom(layers: &[Layer], set: &Setting, gas: &Gas) -> Result<GasGeom, WeatherError> {
    if !(gas.perm_m2 >= 0.0 && gas.perm_m2.is_finite()) {
        return Err(WeatherError::Setting("the rock's permeability to air must be finite and not negative"));
    }
    if !(gas.p_total_pa > 0.0 && gas.p_total_pa.is_finite()) {
        return Err(WeatherError::Setting("the air's pressure must be positive"));
    }
    if let Some(z) = gas.table_depth_m {
        if !(z >= 0.0 && z.is_finite()) {
            return Err(WeatherError::Setting("the water table's depth must be finite and not negative"));
        }
    }
    let n = layers.len();
    let (mut h, mut mid, mut d_mq, mut d_pump, mut d) = (Vec::with_capacity(n), Vec::with_capacity(n), Vec::with_capacity(n), Vec::with_capacity(n), Vec::with_capacity(n));
    let mut top = 0.0f64;
    let mut n_open = 0usize;
    let mut still_open = true;
    let mut n_placed = 0usize;
    for l in layers {
        let Some(th) = layer_thickness_m(l, set.area_m2) else { break };
        n_placed += 1;
        let m = top + 0.5 * th;
        top += th;
        let perm = gas.perm_m2 * gas.depth.map_or(1.0, |g| g.f(m));
        let (dq, dp) = gas_diffusivity_m2_s(set.t_k, gas.p_total_pa, l.porosity_pm as f64 / 1000.0, perm);
        let above_table = gas.table_depth_m.map_or(true, |z| m < z);
        // a layer with no diffusivity at all is sealed to the gas, and so is everything under it; so is everything under the water table
        still_open = still_open && above_table && dq + dp > 0.0;
        if still_open {
            n_open += 1;
        }
        h.push(th);
        mid.push(m);
        d_mq.push(dq);
        d_pump.push(dp);
        d.push(dq + dp);
    }
    Ok(GasGeom { h, mid, d_mq, d_pump, d, n_open, n_placed })
}

/// The steady transport: the concentration c (mol per m3 of gas; the caller floors the pressure it makes, `GAS_P_FLOOR`) at each open layer's mid-point and the flow (mol/m2/s) through its top,
/// from the surface's `c_surface`, each layer taking `take` (mol/m2/s) uniformly through its thickness. The flow through a layer's top is its own take and
/// every open layer's under it (nothing leaves the bottom); c falls across a layer by the mean flow in it x its thickness / D: its mid-point by
/// (F - take / 4) h / 2D, its bottom by (F - take / 2) h / D.
fn gas_transport(g: &GasGeom, take: &[f64], c_surface: f64) -> (Vec<f64>, Vec<f64>) {
    let n = g.n_open;
    let mut flow = vec![0.0; n];
    let mut acc = 0.0;
    for k in (0..n).rev() {
        acc += take[k];
        flow[k] = acc;
    }
    let mut c_mid = vec![0.0; n];
    let mut c_top = c_surface;
    for k in 0..n {
        let u = take[k];
        c_mid[k] = c_top - (flow[k] - 0.25 * u) * 0.5 * g.h[k] / g.d[k];
        c_top -= (flow[k] - 0.5 * u) * g.h[k] / g.d[k];
    }
    (c_mid, flow)
}

/// Solve `a x = b` (n small) by Gaussian elimination with partial pivoting; None if singular.
fn gas_solve_linear(mut a: Vec<Vec<f64>>, mut b: Vec<f64>) -> Option<Vec<f64>> {
    let n = b.len();
    for c in 0..n {
        let piv = (c..n).max_by(|&i, &j| a[i][c].abs().total_cmp(&a[j][c].abs()))?;
        if !(a[piv][c].abs() > 1e-300) {
            return None;
        }
        a.swap(c, piv);
        b.swap(c, piv);
        for r in c + 1..n {
            let f = a[r][c] / a[c][c];
            for k in c..n {
                a[r][k] -= f * a[c][k];
            }
            b[r] -= f * b[c];
        }
    }
    let mut x = vec![0.0; n];
    for r in (0..n).rev() {
        let mut s = b[r];
        for k in r + 1..n {
            s -= a[r][k] * x[k];
        }
        x[r] = s / a[r][r];
    }
    x.iter().all(|v| v.is_finite()).then_some(x)
}

/// The next iterate of the outer fixed point from the iterates `xs` and the residuals `fs` (g(x) - x) so far, the last of each the present: Anderson
/// acceleration of memory `GAS_ANDERSON_M` and mixing `GAS_DAMP` (type II: the residual's least-squares combination of the last differences). With no
/// history, or a singular one, the damped step.
fn gas_next(xs: &[Vec<f64>], fs: &[Vec<f64>]) -> Vec<f64> {
    let k = xs.len() - 1;
    let n = xs[k].len();
    let beta = GAS_DAMP;
    let plain: Vec<f64> = (0..n).map(|i| xs[k][i] + beta * fs[k][i]).collect();
    let m = GAS_ANDERSON_M.min(k);
    if m == 0 {
        return plain;
    }
    let dx: Vec<Vec<f64>> = (0..m).map(|j| (0..n).map(|i| xs[k - m + j + 1][i] - xs[k - m + j][i]).collect()).collect();
    let df: Vec<Vec<f64>> = (0..m).map(|j| (0..n).map(|i| fs[k - m + j + 1][i] - fs[k - m + j][i]).collect()).collect();
    let mut a = vec![vec![0.0; m]; m];
    let mut b = vec![0.0; m];
    for i in 0..m {
        for j in 0..m {
            a[i][j] = (0..n).map(|t| df[i][t] * df[j][t]).sum();
        }
        b[i] = (0..n).map(|t| df[i][t] * fs[k][t]).sum();
    }
    let tr: f64 = (0..m).map(|i| a[i][i]).sum::<f64>() / m as f64;
    for i in 0..m {
        a[i][i] += 1e-10 * tr;
    }
    let Some(gamma) = gas_solve_linear(a, b) else { return plain };
    let next: Vec<f64> = (0..n)
        .map(|t| {
            let mut v = xs[k][t] + beta * fs[k][t];
            for j in 0..m {
                v -= gamma[j] * (dx[j][t] + beta * df[j][t]);
            }
            v
        })
        .collect();
    if next.iter().all(|v| v.is_finite()) {
        next
    } else {
        plain
    }
}

/// What a trial run read of the layers' water (per open layer, run means).
struct GasObs {
    /// What each layer took from its gas, mol/m2/s.
    take: Vec<f64>,
    /// The alkalinity of the water leaving each layer, eq/kg, and its ionic strength, mol/kg.
    alk: Vec<f64>,
    i: Vec<f64>,
    /// The carbon each layer's reactions and sinks add to the water (net), mol/m2/s.
    net_c: Vec<f64>,
}

/// One column run on a clone at the pressures `y` (each open layer's, as a share of the surface air's): what the layers' water did.
#[allow(clippy::too_many_arguments)]
fn gas_trial(
    layers: &[Layer],
    solution_in: &[i64; N_EL],
    set: &Setting,
    years: f64,
    model: &ColumnModel,
    glass_brake: bool,
    geom: &GasGeom,
    y: &[f64],
) -> Result<GasObs, WeatherError> {
    let mut cl = layers.to_vec();
    let mut sol = *solution_in;
    let mut ex = Export::new(None);
    let run = gas_run_of(layers.len(), geom, y, set);
    column_run(&mut cl, &mut sol, set, years, model, glass_brake, Some(&run), &mut ex)?;
    let per_s = |v: &[f64]| -> Vec<f64> { v.iter().map(|t| t / YEAR_S).collect() };
    Ok(GasObs { take: per_s(&ex.gas.take_mol_m2_yr), alk: ex.gas.alk_eq_kg.clone(), i: ex.gas.i_out.clone(), net_c: per_s(&ex.gas.net_c_mol_m2_yr) })
}

fn gas_run_of(n_layers: usize, geom: &GasGeom, y: &[f64], set: &Setting) -> GasRun {
    // `open[k]`: the layer's water is open to a gas (its own for the first `n_open`, the surface's for the layers past the last one placed in depth); the layers
    // between are closed (under the water table, or under a layer with no diffusivity)
    let mut open = vec![false; n_layers];
    let mut p = vec![set.p_co2_atm; n_layers];
    for k in 0..n_layers {
        if k < geom.n_open {
            open[k] = true;
            p[k] = y[k] * set.p_co2_atm;
        } else if k >= geom.n_placed {
            open[k] = true;
        }
    }
    GasRun { open, p_atm: p }
}

/// The relative change of the pressures `y` to the transport's answer `t`: the largest |t - y| over the larger of the two and `GAS_TOL_FLOOR`.
fn gas_change(y: &[f64], t: &[f64]) -> f64 {
    y.iter().zip(t).map(|(a, b)| (b - a).abs() / a.max(*b).max(GAS_TOL_FLOOR)).fold(0.0, f64::max)
}

/// The pressures that balance the transport against what the water takes, the carbonate system's own dependence on the pressure kept in closed form.
/// Cumulative from the top, what layers 0..k took from their gas is C_k = kg (DIC_k - DIC_top) - (the carbon the reactions added through layer k), the water
/// leaving layer k carrying the alkalinity and ionic strength the run saw (`obs`) and the dissolved carbon DIC_k the carbonate equilibrium gives it at
/// the layer's pressure; a layer's own take is C_k - C_(k-1) and the flow through its top is C_last - C_(k-1). That is solved (Newton on ln p, the
/// transport's own equations: `gas_transport`) for the pressures at which the layers' mid-point concentrations are the transport's. The run's own takes
/// are met exactly at the pressures it ran at (a constant per layer carries what the closed form of the run's mean water leaves over), so a fixed point of
/// the turns is a fixed point of the real column. The plain damped iteration on the pressures does not close where the water is carbonate-rich and the gas
/// is thin (the first try: 30 turns, a change of 0.99): the water's carbon moves by its whole alkalinity over a few percent of the air's pressure there.
fn gas_balance(geom: &GasGeom, obs: &GasObs, set: &Setting, y_run: &[f64]) -> (Vec<f64>, f64) {
    let n = geom.n_open;
    let carb = Carb::at(set.t_k);
    let rt = R_GAS * set.t_k;
    let c_s = set.p_co2_atm * GAS_ATM_PA / rt;
    let kg_m2_s = set.runoff_m_per_yr * RHO_W / YEAR_S;
    let r0 = rain(set.t_k, set.p_co2_atm);
    let dic_top = r0.co2_aq + r0.hco3 + r0.co3;
    let dic_of = |k: usize, y: f64| -> f64 {
        let r = carb.solve(set.t_k, y * set.p_co2_atm, obs.alk[k], Some(obs.i[k].max(1e-9)));
        r.co2_aq + r.hco3 + r.co3
    };
    // cumulative carbon the reactions added, and what the run measured the gas gave through layer k
    let mut net_cum = vec![0.0; n];
    let mut meas_cum = vec![0.0; n];
    let (mut a, mut b) = (0.0, 0.0);
    for k in 0..n {
        a += obs.net_c[k];
        b += obs.take[k];
        net_cum[k] = a;
        meas_cum[k] = b;
    }
    let delta: Vec<f64> = (0..n).map(|k| meas_cum[k] - (kg_m2_s * (dic_of(k, y_run[k]) - dic_top) - net_cum[k])).collect();
    // the residual (of the surface's concentration): the transport's mid-point concentration less the one the layer's pressure is. Nothing is floored here: a path
    // through negative concentrations is smooth, and at the answer none is (a layer the gas does not reach takes the pressure its own water holds, which is not zero:
    // it degasses into the layer until the transport balances it).
    let residual = |x: &[f64]| -> Vec<f64> {
        let y: Vec<f64> = x.iter().map(|v| exp(*v)).collect();
        let cum: Vec<f64> = (0..n).map(|k| kg_m2_s * (dic_of(k, y[k]) - dic_top) - net_cum[k] + delta[k]).collect();
        let total = cum[n - 1];
        let mut c_top = c_s;
        let mut r = vec![0.0; n];
        for k in 0..n {
            let prev = if k == 0 { 0.0 } else { cum[k - 1] };
            let (flow, u) = (total - prev, cum[k] - prev);
            let c_mid = c_top - (flow - 0.25 * u) * 0.5 * geom.h[k] / geom.d[k];
            r[k] = (c_mid - y[k] * c_s) / c_s;
            c_top -= (flow - 0.5 * u) * geom.h[k] / geom.d[k];
        }
        r
    };
    let norm = |r: &[f64]| r.iter().fold(0.0f64, |m, v| m.max(v.abs()));
    let lo = GAS_P_FLOOR.ln();
    // Newton on ln p from a start; the best of the starts (the run's own pressures, then even ones) if none closes
    let newton = |start: Vec<f64>| -> (Vec<f64>, f64) {
        let mut x = start;
        let mut r = residual(&x);
        for _ in 0..80 {
            if norm(&r) < 1e-10 {
                break;
            }
            let mut jac = vec![vec![0.0; n]; n];
            for j in 0..n {
                let mut xp = x.clone();
                let h = 1e-6;
                xp[j] += h;
                let rp = residual(&xp);
                for i in 0..n {
                    jac[i][j] = (rp[i] - r[i]) / h;
                }
            }
            let Some(dx) = gas_solve_linear(jac, r.iter().map(|v| -v).collect()) else { break };
            let mut t = 1.0;
            let mut moved = false;
            for _ in 0..24 {
                let xn: Vec<f64> = (0..n).map(|i| (x[i] + t * dx[i].clamp(-2.0, 2.0)).max(lo)).collect();
                let rn = residual(&xn);
                if norm(&rn) < norm(&r) * (1.0 - 1e-4 * t) {
                    x = xn;
                    r = rn;
                    moved = true;
                    break;
                }
                t *= 0.5;
            }
            if !moved {
                break;
            }
        }
        let nr = norm(&r);
        (x, nr)
    };
    let starts: [Vec<f64>; 3] = [y_run.iter().map(|v| v.max(GAS_P_FLOOR).ln()).collect(), vec![0.5f64.ln(); n], vec![0.01f64.ln(); n]];
    let mut best: Option<(Vec<f64>, f64)> = None;
    for st in starts {
        let (x, nr) = newton(st);
        if best.as_ref().map_or(true, |b| nr < b.1) {
            best = Some((x, nr));
        }
        if best.as_ref().map_or(false, |b| b.1 < 1e-8) {
            break;
        }
    }
    let (x, nr) = best.expect("a start");
    (x.iter().map(|v| exp(*v)).collect(), nr)
}

/// THE SOLVE for the layers' pressures: start at the surface air's, run the column on a clone, read each layer's uptake from its gas and its water's
/// alkalinity, set the pressures that balance the transport against them (`gas_balance`), accelerate and repeat until the largest relative change is under
/// `GAS_TOL` (at most `GAS_TURNS_MAX` turns). Returns the pressures to run the real column at and the report so far (the solve's own fields; `take` and
/// `flow_top` come with the real run).
#[allow(clippy::too_many_arguments)]
fn gas_solve(
    layers: &[Layer],
    solution_in: &[i64; N_EL],
    set: &Setting,
    years: f64,
    model: &ColumnModel,
    glass_brake: bool,
    geom: &GasGeom,
) -> Result<(Vec<f64>, GasReport), WeatherError> {
    let n = geom.n_open;
    let mut rep = GasReport {
        on: true,
        depth_mid_m: geom.mid.clone(),
        thickness_m: geom.h.clone(),
        open: (0..layers.len()).map(|k| k < n).collect(),
        d_mq_m2_s: geom.d_mq.clone(),
        d_pump_m2_s: geom.d_pump.clone(),
        ..GasReport::default()
    };
    let mut y = vec![1.0; n];
    let mut best: Option<(f64, Vec<f64>)> = None;
    let (mut xs, mut fs): (Vec<Vec<f64>>, Vec<Vec<f64>>) = (Vec::new(), Vec::new());
    rep.met = n == 0;
    if n > 0 {
        for turn in 1..=GAS_TURNS_MAX {
            let obs = gas_trial(layers, solution_in, set, years, model, glass_brake, geom, &y)?;
            rep.runs += 1;
            rep.turns = turn as u32;
            let (t, solved) = gas_balance(geom, &obs, set, &y);
            // (a balance that did not close is no answer: the turn is unmet, never a false fixed point)
            let res = if solved < GAS_BALANCE_TOL { gas_change(&y, &t) } else { gas_change(&y, &t).max(1.0) };
            rep.residual = res;
            rep.history.push(res);
            if best.as_ref().map_or(true, |b| res < b.0) {
                best = Some((res, t.clone()));
            }
            if res < GAS_TOL {
                rep.met = true;
                y = t;
                break;
            }
            xs.push(y.clone());
            fs.push((0..n).map(|i| t[i] - y[i]).collect());
            y = gas_next(&xs, &fs).into_iter().map(|v| v.max(GAS_P_FLOOR)).collect();
        }
        if !rep.met {
            // out of turns: the answer of the turn that came nearest
            if let Some((res, t)) = best {
                rep.residual = res;
                y = t;
            }
        }
    }
    rep.p_atm = (0..layers.len()).map(|k| if k < n { y[k] * set.p_co2_atm } else { set.p_co2_atm }).collect();
    Ok((y, rep))
}

/// `weather_column` under a chosen `ColumnModel`: the CO2 closure below the
/// soil zone and the secondary-phase sinks, each switched on its own.
pub fn weather_column_with(
    layers: &mut [Layer],
    solution_in: [i64; N_EL],
    set: &Setting,
    years: f64,
    model: &ColumnModel,
) -> Export {
    weather_column_with_glass_brake(layers, solution_in, set, years, model, true)
}

/// `weather_column_with` with the glass's saturation brake (the (1 - Q/K) of
/// Aradottir et al. 2013's eq. 4, module doc) switched on or off. On is what
/// `weather_column_with` does; off is the law as it ran before the brake
/// existed (Gislason & Oelkers' rate and the Al term alone), kept so the tests
/// can print what the brake changed.
pub fn weather_column_with_glass_brake(
    layers: &mut [Layer],
    solution_in: [i64; N_EL],
    set: &Setting,
    years: f64,
    model: &ColumnModel,
    glass_brake: bool,
) -> Export {
    #[cfg(test)]
    let forced_model = gas_forced().map(|g| ColumnModel { gas: model.gas.or(Some(g)), ..*model });
    #[cfg(test)]
    let model = forced_model.as_ref().unwrap_or(model);
    let mut solution = solution_in;
    let mut ex = Export::new(None);
    // THE AIR IN THE ROCK: the pressures first (clones of the column), then the one run on the real column at them
    let mut gas_run: Option<GasRun> = None;
    let mut geom_kept: Option<GasGeom> = None;
    let mut early: Option<WeatherError> = None;
    if let Some(g) = &model.gas {
        let prepared = check_setting(set, years).and_then(|_| if layers.is_empty() { Ok(None) } else { gas_geom(layers, set, g).map(Some) });
        match prepared {
            Err(e) => early = Some(e),
            Ok(Some(geom)) if years > 0.0 => match gas_solve(layers, &solution_in, set, years, model, glass_brake, &geom) {
                Ok((y, rep)) => {
                    ex.conv.gas_solves = 1;
                    ex.conv.gas_unmet = u32::from(!rep.met);
                    ex.conv.gas_worst = rep.residual;
                    gas_run = Some(gas_run_of(layers.len(), &geom, &y, set));
                    ex.gas = rep;
                    geom_kept = Some(geom);
                }
                Err(e) => early = Some(e),
            },
            Ok(_) => {}
        }
    }
    let refused = match early {
        Some(e) => Some(e),
        None => column_run(layers, &mut solution, set, years, model, glass_brake, gas_run.as_ref(), &mut ex).err(),
    };
    if let (true, Some(geom)) = (ex.gas.on, &geom_kept) {
        // the real run is one more column run; the flow through each open layer's top from what it took, and how far that is from the pressures it ran at
        ex.gas.runs += 1;
        let n = geom.n_open;
        let take: Vec<f64> = ex.gas.take_mol_m2_yr.iter().map(|t| t / YEAR_S).collect();
        let mut flow = vec![0.0; ex.gas.open.len()];
        let mut acc = 0.0;
        for k in (0..n.min(take.len())).rev() {
            acc += take[k];
            flow[k] = acc * YEAR_S;
        }
        ex.gas.flow_top_mol_m2_yr = flow;
        if n > 0 && take.len() >= n && ex.gas.alk_eq_kg.len() >= n {
            // the same balance as a turn's, on what the real run saw: how far the pressures it ran at are from the ones that balance its own takes
            let per_s = |v: &[f64]| -> Vec<f64> { v.iter().map(|t| t / YEAR_S).collect() };
            let obs = GasObs { take: take.clone(), alk: ex.gas.alk_eq_kg.clone(), i: ex.gas.i_out.clone(), net_c: per_s(&ex.gas.net_c_mol_m2_yr) };
            let y: Vec<f64> = ex.gas.p_atm[..n].iter().map(|p| p / set.p_co2_atm).collect();
            let (t, solved) = gas_balance(geom, &obs, set, &y);
            ex.gas.residual_final = if solved < GAS_BALANCE_TOL { gas_change(&y, &t) } else { gas_change(&y, &t).max(1.0) };
        }
    }
    ex.unspent = solution;
    ex.refused = refused;
    #[cfg(test)]
    TEST_TALLY.with(|t| {
        let mut t = t.borrow_mut();
        t.conv.add(&ex.conv);
        if ex.steps > 0 {
            t.ph_sum += ex.ph_mean * ex.steps as f64;
            t.ph_steps += ex.steps as u64;
        }
    });
    ex
}

/// The most bundles of a sink the carried remainder may hold (`ColumnModel::hold`). A remainder over it is what the layer's solids or the reservoir could not
/// pay for even with the kept ions, and is let go (it leaves in the water), as the carried remainder always was when it was blocked.
// judgment: 1 bundle, the cap the blocked case always had (`acc.min(1.0)`): the ions kept for it are at most one bundle's worth.
const HOLD_CAP: f64 = 1.0;

/// The species a sink's kept fraction holds back: the ions its bundle takes, and the bicarbonate that balances their charge (the bundle's H+ turns it into
/// CO2, so the continuous water has that much less of it).
const HOLD_IONS: [Aq; 6] = [Aq::Na, Aq::K, Aq::Mg, Aq::Ca, Aq::Mn2, Aq::H4SiO4];

/// The moles of each species the carried remainders of the layers' sinks say the water holds (see `ColumnModel::hold`): per sink, the remainder (bundles)
/// times the ions its bundle takes from the water, whole moles, and the bicarbonate that makes the kept ions neutral.
fn hold_target(ctx: &Ctx, acc: &[[f64; NA]]) -> [i64; N_AQ] {
    let mut t = [0i64; N_AQ];
    for a in acc {
        for si in 0..NS {
            let owed = a[NR + si];
            if owed <= 0.0 {
                continue;
            }
            for q in HOLD_IONS {
                let per = -ctx.sink_st[si].aq[q as usize];
                if per > 0 {
                    t[q as usize] += (owed * per as f64).round() as i64;
                }
            }
        }
    }
    t[Aq::HCO3 as usize] = hold_alk(&t);
    t
}

/// The bicarbonate (mol) that balances the charge of the kept ions in `h`.
fn hold_alk(h: &[i64; N_AQ]) -> i64 {
    HOLD_IONS.iter().map(|&q| q.charge() as i64 * h[q as usize]).sum()
}

/// Keep in the reservoir what the sinks owe (`target`) instead of exporting it: the step's export ledger gets the species the column held before and loses the
/// ones it holds now. The most a species can be held is what is in the reservoir beyond what it paid out: what it held and what the step left of it. If the
/// charge cannot be balanced within that, nothing changes this step.
fn hold_adjust(ledger: &mut [i128; N_AQ], held: &mut [i64; N_AQ], target: &[i64; N_AQ]) {
    let mut now = [0i64; N_AQ];
    let mut avail = [0i128; N_AQ];
    for q in HOLD_IONS.iter().copied().chain([Aq::HCO3]) {
        avail[q as usize] = (held[q as usize] as i128 + ledger[q as usize]).max(0);
    }
    for q in HOLD_IONS {
        now[q as usize] = (target[q as usize] as i128).clamp(0, avail[q as usize]) as i64;
    }
    now[Aq::HCO3 as usize] = hold_alk(&now);
    if (now[Aq::HCO3 as usize] as i128) > avail[Aq::HCO3 as usize] {
        return;
    }
    for q in HOLD_IONS.iter().copied().chain([Aq::HCO3]) {
        let i = q as usize;
        ledger[i] = (held[i] as i128 + ledger[i]) - now[i] as i128;
        held[i] = now[i];
    }
}

fn column_run(
    layers: &mut [Layer],
    solution: &mut [i64; N_EL],
    set: &Setting,
    years: f64,
    model: &ColumnModel,
    glass_brake: bool,
    gas: Option<&GasRun>,
    ex: &mut Export,
) -> Result<(), WeatherError> {
    check_setting(set, years)?;
    if let Some(f) = &model.front {
        if !(f.wetted_m2_m3 >= 0.0 && f.wetted_m2_m3.is_finite() && f.speed_m_yr >= 0.0 && f.speed_m_yr.is_finite()) {
            return Err(WeatherError::Setting("a front's wetted surface and speed must be finite and not negative"));
        }
    }
    if layers.is_empty() {
        return Err(WeatherError::Setting("a column needs a layer"));
    }
    for l in layers.iter() {
        l.check().map_err(WeatherError::Layer)?;
    }
    let times: Option<Vec<f64>> = layers.iter().map(|l| residence_years(l, set)).collect();
    ex.flush_years = times.map(|t| t.iter().sum());
    if years == 0.0 {
        return Ok(());
    }
    let (n_steps, dt) = steps_of(set, years);
    let mut ctx = make_ctx(set, dt);
    ctx.use_sinks = model.sinks;
    ctx.glass_on = model.glass;
    ctx.glass_brake = glass_brake;
    ctx.front = model.front;
    ctx.converge = model.converge;
    #[cfg(test)]
    if let Some(f) = converge_forced() {
        ctx.converge = f;
    }
    ctx.hold = model.hold;
    #[cfg(test)]
    if let Some(f) = hold_forced() {
        ctx.hold = f;
    }
    ctx.pool_debt = model.pool_debt;
    #[cfg(test)]
    if pool_debt_forced() {
        ctx.pool_debt = true;
    }
    // THE AIR WITHOUT OXYGEN: the anoxic routes and sinks (with O2 the tables as they were, bit for bit).
    ctx.anoxic = model.anoxic;
    let stoich: Vec<Stoich> = if model.anoxic {
        ctx.sink_st = std::array::from_fn(|s| sink_stoich_of(&SINKS_ANOXIC[s]));
        (0..NR).map(|i| stoich_of_bundle(&ROUTES[i], route_bundle(i, true))).collect()
    } else {
        ROUTES.iter().map(stoich_of).collect()
    };
    let grains: Vec<f64> = layers.iter().map(grain_m).collect();
    // Which layers are closed to CO2: those whose mid-depth is below the soil
    // zone (a layer of unknown thickness is open, and so is everything below
    // it that depends on its thickness).
    let mut closed_k = vec![false; layers.len()];
    if let Some(gr) = gas {
        // THE AIR IN THE ROCK: which layers hold their own gas is the water table's and the transport's, not the soil zone's
        for k in 0..layers.len() {
            closed_k[k] = !gr.open[k];
        }
    } else if let Some(z) = model.soil_zone_m {
        let mut top = 0.0f64;
        for (k, l) in layers.iter().enumerate() {
            let Some(h) = layer_thickness_m(l, set.area_m2) else { break };
            closed_k[k] = top + 0.5 * h >= z;
            top += h;
        }
    }
    // The carbon of the water as it enters the top: rain's, in equilibrium
    // with the CO2 pressure of the soil air.
    let rain0 = rain(set.t_k, set.p_co2_atm);
    let dic_top = rain0.co2_aq + rain0.hco3 + rain0.co3;
    // Sub-mole remainders, in bundles, per route and sink, per layer.
    let mut acc = vec![[0.0f64; NA]; layers.len()];
    let mut out = [0i128; N_EL];
    let mut load = [0i128; N_AQ];
    let mut co2_used = 0i128;
    let mut water = 0i128;
    let mut ph_sum = 0.0;
    let mut glass_si = 0i128;
    let n_w = step_water_mol(set, dt);
    let mut refused: Option<WeatherError> = None;
    let mut sunk = [0i64; NS];
    let mut omega_sinks: Vec<(Phase, f64)> = Vec::new();
    // `ColumnModel::hold`: the moles of each species the sinks' carried remainders keep in the reservoir rather than in the export.
    let mut held = [0i64; N_AQ];
    // `ColumnModel::gas`: what each layer's gas gave its water, mol over the run's accepted steps, and what the solve reads of its water (alkalinity, ionic strength,
    // the carbon its reactions add), summed over them.
    let mut take_tot = vec![0.0f64; layers.len()];
    let (mut alk_tot, mut i_tot, mut netc_tot) = (vec![0.0f64; layers.len()], vec![0.0f64; layers.len()], vec![0.0f64; layers.len()]);

    for step in 0..n_steps {
        let snap_layers: Vec<Layer> = layers.to_vec();
        let snap_sol = *solution;
        let snap_held = held;
        ctx.inlet = [0.0; N_AQ];
        ctx.inlet_alk = 0.0;
        ctx.dic_in = dic_top;
        ctx.i_in = 1e-9;
        let mut ledger = [0i128; N_AQ];
        let mut profile: Vec<StagePoint> = Vec::new();
        let mut bottom: Option<LayerStep> = None;
        let mut failure: Option<WeatherError> = None;
        let mut step_sunk = [0i64; NS];
        let mut step_glass = 0i128;
        let mut step_bound = false;
        let mut step_conv = LConv::default();
        let mut step_take = vec![0.0f64; layers.len()];
        let (mut step_alk, mut step_i, mut step_netc) = (vec![0.0f64; layers.len()], vec![0.0f64; layers.len()], vec![0.0f64; layers.len()]);
        #[cfg(test)]
        let mut trace_layers: Vec<TestLayerStep> = Vec::new();
        for (k, layer) in layers.iter_mut().enumerate() {
            ctx.closed = closed_k[k];
            if let Some(gr) = gas {
                ctx.p_co2 = gr.p_atm[k];
                ctx.lg_hco3 = log10(ctx.carb.k1 * ctx.carb.k_h * ctx.p_co2);
            }
            let dic_in_k = ctx.dic_in;
            match layer_step(&ctx, layer, solution, &mut acc[k], &stoich, grains[k]) {
                Ok(st) => {
                    if gas.is_some() && !closed_k[k] {
                        // the CO2 the layer's gas gave the water: the carbon the water gained in the layer (it left at the layer's pressure) less what its own reactions
                        // and sinks added of it (a carbonate's, a sink's), mol this step
                        let net_c = st.ev.spec[Aq::CO2aq as usize] + st.ev.spec[Aq::HCO3 as usize] + st.ev.spec[Aq::CO3 as usize];
                        step_take[k] = ((st.dic_out - dic_in_k) * ctx.kg_s - net_c) * ctx.dt_s;
                        step_alk[k] = (st.ev.alk + ctx.inlet_alk) / ctx.kg_s;
                        step_i[k] = st.i_out;
                        step_netc[k] = net_c * ctx.dt_s;
                    }
                    #[cfg(test)]
                    if TEST_TRACE_ON.with(|x| x.get()) {
                        trace_layers.push(TestLayerStep {
                            ph: st.ph,
                            ph_bound: st.ph_bound,
                            rate: st.ev.rate,
                            omega: st.ev.omega,
                            sink: st.ev.sink,
                            omega_sink: st.ev.omega_sink,
                            glass_rate: st.ev.glass,
                            glass_lqk: st.ev.glass_lqk,
                            al_tot: st.ev.al_tot,
                            si_tot: st.ev.si_tot,
                            ledger: st.ledger,
                            spec: st.ev.spec,
                            sunk: st.sunk,
                            glass_si: st.glass_si,
                            acc: acc[k],
                            closed: closed_k[k],
                            sink_dbg: st.sink_dbg,
                        });
                    }
                    for q in 0..N_AQ {
                        ledger[q] += st.ledger[q];
                        ctx.inlet[q] += st.ev.spec[q];
                    }
                    ctx.inlet_alk += st.ev.alk;
                    ctx.dic_in = st.dic_out;
                    ctx.i_in = st.i_out;
                    for si in 0..NS {
                        step_sunk[si] += st.sunk[si];
                    }
                    step_glass += st.glass_si as i128;
                    step_bound |= st.ph_bound;
                    step_conv.fold(&st.conv);
                    if step == 0 {
                        let c = &ctx.inlet;
                        profile.push(StagePoint {
                            residence_years: residence_years(layer, set),
                            ph: st.ph,
                            ph_bound: st.ph_bound,
                            cations_eq_kg: (c[Aq::Na as usize]
                                + c[Aq::K as usize]
                                + 2.0 * c[Aq::Mg as usize]
                                + 2.0 * c[Aq::Ca as usize])
                                / ctx.kg_s,
                            si_mol_kg: c[Aq::H4SiO4 as usize] / ctx.kg_s,
                            alk_eq_kg: ctx.inlet_alk / ctx.kg_s,
                            closed: closed_k[k],
                            dic_mol_kg: st.dic_out,
                            glass_log_q_over_k: st.ev.glass_lqk,
                        });
                    }
                    bottom = Some(st);
                }
                Err(e) => {
                    failure = Some(e);
                    break;
                }
            }
        }
        let restore = |layers: &mut [Layer], solution: &mut [i64; N_EL], held: &mut [i64; N_AQ]| {
            layers.clone_from_slice(&snap_layers);
            *solution = snap_sol;
            *held = snap_held;
        };
        if let Some(e) = failure {
            restore(layers, solution, &mut held);
            if let WeatherError::Reaction(ReactionError::ShortSolution { el, .. }) = e {
                ex.stop = Some(Stop::Starved(el));
            } else {
                refused = Some(e);
            }
            break;
        }
        let st = bottom.expect("the column has a layer, checked above");
        // What leaves the bottom: every species the whole column made, the
        // runoff, and the CO2 dissolved in it.
        // What leaves is the step's ledger; with the quantum carrying, less what the sinks still owe the water (kept in the reservoir).
        let mut ledger_out = ledger;
        if ctx.hold {
            hold_adjust(&mut ledger_out, &mut held, &hold_target(&ctx, &acc));
        }
        let lv = leaving(&ledger_out, n_w, st.co2_out);
        if let Some(el) = short_of(&lv.out, solution) {
            restore(layers, solution, &mut held);
            ex.stop = Some(Stop::Starved(el));
            break;
        }
        for i in 0..N_EL {
            solution[i] -= lv.out[i] as i64;
            out[i] += lv.out[i];
        }
        for i in 0..N_AQ {
            load[i] += lv.load[i];
        }
        water += lv.water.max(0);
        co2_used += (-ledger[Aq::CO2aq as usize]).max(0);
        ph_sum += st.ph;
        for si in 0..NS {
            sunk[si] += step_sunk[si];
        }
        glass_si += step_glass;
        if step_bound {
            ex.ph_bound_steps += 1;
        }
        ex.conv.count_step(&step_conv);
        if step == 0 {
            ex.ph_first = st.ph;
            for (route, &om) in st.ev.omega.iter().enumerate() {
                if !om.is_nan() {
                    ex.omega_first.push((ROUTES[route].phase, om));
                }
            }
            ex.al_first = st.ev.al_tot;
            ex.si_first = st.ev.si_tot;
            ex.complexed_alk_first = st.ev.cx_alk;
            ex.profile = profile;
            if model.anoxic {
                ex.fe_first = st.ev.fe;
            }
            if model.sinks {
                for (si, rt) in SINKS.iter().enumerate() {
                    // A sink the bottom layer did not run (the closed water's
                    // clay and zeolite, in an open layer) has no Omega to report.
                    if !st.ev.omega_sink[si].is_nan() {
                        omega_sinks.push((rt.phase, st.ev.omega_sink[si]));
                    }
                }
            }
        }
        ex.ph_last = st.ph;
        ex.steps += 1;
        ex.years += dt;
        for k in 0..take_tot.len() {
            take_tot[k] += step_take[k];
            alk_tot[k] += step_alk[k];
            i_tot[k] += step_i[k];
            netc_tot[k] += step_netc[k];
        }
        #[cfg(test)]
        if TEST_TRACE_ON.with(|x| x.get()) {
            TEST_TRACE.with(|t| {
                t.borrow_mut().push(TestStep {
                    layers: layers.to_vec(),
                    out: std::array::from_fn(|i| lv.out[i] as i64),
                    water_mol: lv.water,
                    load: lv.load,
                    per_layer: std::mem::take(&mut trace_layers),
                    dt_years: dt,
                })
            });
        }
    }
    let narrow = |x: i128, what: &'static str| i64::try_from(x).map_err(|_| WeatherError::Overflow(what));
    for i in 0..N_EL {
        ex.out[i] = narrow(out[i], "export elements")?;
    }
    for i in 0..N_AQ {
        ex.load[i] = narrow(load[i], "export load")?;
    }
    if gas.is_some() {
        ex.gas.on = true;
        ex.gas.take_mol_m2_yr = take_tot.iter().map(|t| if ex.years > 0.0 { t / set.area_m2 / ex.years } else { 0.0 }).collect();
        ex.gas.net_c_mol_m2_yr = netc_tot.iter().map(|t| if ex.years > 0.0 { t / set.area_m2 / ex.years } else { 0.0 }).collect();
        ex.gas.alk_eq_kg = alk_tot.iter().map(|t| if ex.steps > 0 { t / ex.steps as f64 } else { 0.0 }).collect();
        ex.gas.i_out = i_tot.iter().map(|t| if ex.steps > 0 { t / ex.steps as f64 } else { 0.0 }).collect();
    }
    ex.water_mol = narrow(water, "export water")?;
    ex.co2_consumed = narrow(co2_used, "CO2 consumed")?;
    ex.glass_si = narrow(glass_si, "glass dissolved")?;
    if ex.steps > 0 {
        ex.ph_mean = ph_sum / ex.steps as f64;
    }
    if model.sinks {
        // the siderite and greenalite sinks are the anoxic column's only (with O2 the list is the five it always was)
        ex.sunk = SINKS
            .iter()
            .enumerate()
            .filter(|&(si, _)| model.anoxic || (si != S_SIDERITE && si != S_GREENALITE))
            .map(|(si, rt)| (rt.phase, sunk[si]))
            .collect();
        ex.omega_sinks_first = omega_sinks;
    }
    match refused {
        Some(e) => Err(e),
        None => Ok(()),
    }
}

impl Export {
    /// Mass in grams of the dissolved base cations Na+, K+, Mg++ and Ca++ the
    /// run exported (Dessert et al.'s "cationic" load: the ions, not their
    /// oxides).
    pub fn cation_mass_g(&self) -> f64 {
        [(Aq::Na, El::Na), (Aq::K, El::K), (Aq::Mg, El::Mg), (Aq::Ca, El::Ca)]
            .iter()
            .map(|&(a, e)| self.load[a as usize] as f64 * atomic_weight(e).expect("a read atomic weight"))
            .sum()
    }

    /// Charge carried by the exported base cations, equivalents.
    pub fn cation_eq(&self) -> f64 {
        [(Aq::Na, 1.0), (Aq::K, 1.0), (Aq::Mg, 2.0), (Aq::Ca, 2.0)]
            .iter()
            .map(|&(a, z)| self.load[a as usize] as f64 * z)
            .sum()
    }

    /// Net charge of the exported species, elementary charges: zero for an
    /// exact export (every reaction balances charge).
    pub fn charge(&self) -> i128 {
        Aq::ALL.iter().map(|&a| self.load[a as usize] as i128 * a.charge() as i128).sum()
    }
}

// ---------------------------------------------------------------------------
// The weathering index
// ---------------------------------------------------------------------------

/// Chemical Index of Alteration, Nesbitt & Young 1982 (as quoted in
/// `cia-nesbitt1982.md`): 100 x Al2O3 / (Al2O3 + CaO* + Na2O + K2O) in moles
/// of the oxides, CaO* the calcium of the silicate phases only. `None` for a
/// layer with none of the four. Rules, each a decision: the carbonates,
/// sulphates and apatite are left out (the CaO* rule, Fedo et al. 1995 as
/// Bahlburg & Dobrzinski quote it; apatite as Bahlburg & Dobrzinski's note on
/// phosphates), and so are halite and sylvite (not silicate Na and K); a
/// glass counts by its element moles.
pub fn cia(layer: &Layer) -> Option<f64> {
    let (mut al, mut ca, mut na, mut k) = (0i128, 0i128, 0i128, 0i128);
    for &(p, n) in &layer.phases {
        if matches!(
            p,
            Phase::Calcite
                | Phase::Aragonite
                | Phase::Dolomite
                | Phase::Gypsum
                | Phase::Anhydrite
                | Phase::Apatite
                | Phase::Halite
                | Phase::Sylvite
        ) {
            continue;
        }
        for &(e, c) in formula(p) {
            let m = n as i128 * c as i128;
            match e {
                El::Al => al += m,
                El::Ca => ca += m,
                El::Na => na += m,
                El::K => k += m,
                _ => {}
            }
        }
    }
    if let Some(g) = &layer.glass {
        al += g.el[El::Al as usize] as i128;
        ca += g.el[El::Ca as usize] as i128;
        na += g.el[El::Na as usize] as i128;
        k += g.el[El::K as usize] as i128;
    }
    // Moles of oxide: Al2O3 has two Al, CaO one Ca, Na2O two Na, K2O two K.
    let al2o3 = al as f64 / 2.0;
    let denom = al2o3 + ca as f64 + na as f64 / 2.0 + k as f64 / 2.0;
    if denom <= 0.0 {
        return None;
    }
    Some(100.0 * al2o3 / denom)
}

#[cfg(test)]
#[path = "../../../tests/world/chem/weather__tests.rs"]
mod tests;
