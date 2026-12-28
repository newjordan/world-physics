//! MANTLE PLUMES: the planet's own heat makes plumes, plumes make hot spots, hot spots make island chains.
//!
//! The globe (`world::globe`) moves plates by slab pull and warms the mantle under continents, but had no plumes. This
//! module gives it the bottom of the mantle and what rises from it, run step by step with the globe
//! (`run`, through `Globe::run_each_mut`); with it off the globe is untouched. Sources: `source notes: plumes-*.md`
//! (and `plate-cooling.md`, `seafloor-depth.md`, `prem.md`, `globe-v6.md`); every constant below names its source or is a
//! `judgment:`.
//!
//! THE BOTTOM. The core loses heat into the mantle's lowest layer at `Settings::q_cmb_tw` (scaled to the world). The layer
//! is the core-mantle boundary's thermal boundary layer (the BBL): per grid cell (the mantle frame is the globe's grid,
//! radially below), the heat it holds, J/m2, which makes a hot layer: a conductive (erfc) profile across dT of thickness
//! y = 2.32 sqrt(kappa t) holds H = rho c_p dT 2 sqrt(kappa t / pi). A layer breaks away when its own Rayleigh number
//! reaches the critical one (Turcotte & Schubert 2002 eqs. 6.329-6.330: rho alpha g dT y^3 / (2 mu kappa) = 657.5):
//! y_c = (2 mu kappa Ra_c / (rho alpha g dT))^(1/3), grown in tau_c = y_c^2 / (2.32^2 kappa).
//!
//! WHERE PLUMES RISE. A layer that reaches delta_c outside every plume's catchment starts a plume (the cell holding the
//! most heat first). The plume drains the layer within `catch_rad` of it: the radius from which the layer flows into the
//! plume's root before it would go unstable on its own. DERIVED here (an order-of-magnitude scaling; judgment: its
//! factors of order one): a buoyant layer of thickness delta flows at u ~ (Delta rho g delta^2 / 3 eta) (delta / R) toward a
//! root R away (Poiseuille in the layer, the head of the layer's own buoyancy), so it arrives in 3 eta R^2 /
//! (Delta rho g delta^3); setting that to tau_c gives R = y_c sqrt(2 Ra_c / (3 x 2.32^2)). Slabs come down where the globe takes
//! floor down (every oceanic parcel that leaves the globe), reach the bottom after `sink_myr` (the mantle's depth at
//! `Settings::sink_mm_yr`), and sweep the layer off the cell they land on: its heat is pushed to its neighbours. A slab
//! that lands on a plume's root cuts it (judgment): the plume dies and its catchment is free again. So plumes rise where
//! no slab has landed for a while, the way they rise over the margins of the deep mantle's piles (Burke & Torsvik).
//!
//! WHAT RISES. At its birth a plume collects its catchment's layer as its HEAD (all the heat it holds; mass = heat /
//! (c_p dT_m), dT_m = H / (rho c_p y) = 0.486 dT the layer's mean excess) and rises as a low-viscosity sphere at Stokes's speed (Hadamard-Rybczynski,
//! Delta rho g a^2 / (3 eta)) through the lower and then the upper mantle. Behind it the TAIL carries what the layer
//! brings to the root each step (the drained heat): mass flux M = Q / (c_p dT_m). At the top its excess potential
//! temperature is the base's mean excess along the adiabat (times T_p / T_base: two parcels on adiabats keep the ratio of
//! their temperatures) less what the conduit loses by conduction on the way up (a cylinder losing 2 pi k Nu dT per metre:
//! dT falls as exp(-z / L), L = M / (2 pi rho kappa Nu); judgment: Nu = 1). Its buoyancy flux is B = M alpha dT_top
//! (Sleep 1990's B, whose heat is B c_p / alpha) and its potential temperature T_P = the ambient's + dT_top.
//!
//! WHAT IT MAKES. The tail ponds under the plate in a layer as thick as the swell it holds up needs (isostasy:
//! h_layer = h_swell (rho_m - rho_w) / (rho alpha dT)), the swell's section being Sleep's (W h_swell = B / ((rho_m - rho_w)
//! v)), its width `Settings::swell_width` (see there). Each part of the layer decompresses to its own top (the lid's base,
//! down to the layer's base) and melts to the Katz-model F of `chem::melt::rise` at the plume's T_P there; the melt is the
//! flux times the mean F (judgment: the flux spread evenly through the layer). It is laid on the parcel over the plume
//! each step as crust (`Settings::write_crust`): on the sea floor as the floor's own crust (`Parcel::crust_m`: the floor
//! stands higher by isostasy and goes down at a trench with its floor: the chain's seamounts), on a continent as
//! continental crust (`cont_m3`, in the globe's continental book: `Plumes::cont_m3` is what the plumes added, so
//! `Globe::book() == book0 + cont_m3` exactly). The lid: an oceanic parcel's plate is its thermal boundary layer
//! (2.32 sqrt(kappa t)) up to GDH1's 95 km plate; a continent's is T&S's 150 km over its stretching (beta). Each run of
//! steps over one parcel is a VOLCANO (its age the melt's mean time): the chain is the volcanoes whose parcels still stand.
//! The HEAD arrives as a flood basalt: it flattens under the lid over `flat_radius_m`, the part of the flattened head in
//! the melting window melts the same way, and that melt is laid at once over the parcels within the flattened radius
//! (a LARGE IGNEOUS PROVINCE, `Lip`); with `head_warms` the mantle under it (`Globe::mantle_k`) takes the head's excess,
//! so a head under a continent can rift it as the globe's own warm mantle does.
//!
//! THE BOOKS. Heat: the core's heat in = what the layer holds + what the heads and tails took, every step (f64, to
//! rounding). Crust: the plumes' continental crust is in the globe's book as above; their sea-floor crust is booked per
//! parcel (`Plumes::floor_m3`, whole m3): made = on standing parcels + gone down with them.
//!
//! NOT IN IT (said): the plumes do not drift (the base is fixed in the grid's frame; Tarduno et al. 2003's Hawaiian
//! drift is not modelled); the conduit is vertical (no mantle wind); the swell is reported, not added to the globe's
//! heights or its sea; the melt's chemistry is the realm's (`chem::melt`, `chem::primary` on the island chain), not
//! carried on the parcels (the globe's `Chem` still calls the plume crust MORB or the continent's); no oceanic plateau
//! resists subduction by its buoyancy (its crust goes down with its floor).
//!
//! VERSION 2 (12-03; each part behind its own `Settings` switch, all on in `Settings::earth`, all off in `Settings::v1`).
//! (1) THE CONDUIT IS NOT UNIFORMLY HOT (`radial`). What rises from the bottom carries a mean excess of a share of the
//! layer's step (Farnetani 1997: the head's excess in the upper mantle is 0.3 of the boundary layer's potential contrast
//! over a dense bottom layer, 0.6 without), and across the conduit its excess and its rise speed fall off from the axis as
//! Gaussians, the flow's narrower (Farnetani 2024 after Olson et al. 1993: speed 10 % of the axis' at 73 km, excess at
//! 160 km). The flux hotter than x of the axis' excess is then 1 - x^k, k = (160/73)^2 (DERIVED), its mean k/(k+1) = 0.83
//! of the axis'. Under the plate the tail ponds hottest on top (judgment: the hotter ring is the lighter), each ring as
//! deep under the lid's base as the flux hotter than it is thick, and decompresses to its own depth through
//! `chem::melt::rise` (`ring_parts` rings). Only the hot core reaches the shallow pond and melts most (Ribe & Christensen
//! 1999: "All the material that melts comes from the hottest central part of the plume"); a thick lid cuts the column
//! short (the lid effect: Niu et al. 2011, "caps the final depth of melting"). Heads are ponded the same way over their disc.
//! (2) A HEAD GROWS AT ITS ROOT AND SEPARATES (`head_grows`). A new plume's catchment drains into a head at its root; it
//! leaves when its Stokes rise outruns its growth (U >= da/dt, the diapir's separation: Whitehead & Luther 1975, Griffiths
//! & Campbell 1990), then rises step by step at its own Stokes speed while the faster tail keeps feeding it (Campbell 2005
//! after Griffiths & Campbell: "material in the high-temperature, low-viscosity tail rises faster than the head and feeds
//! a constant flux of hot mantle into the head"; the entrainment of cooler mantle is NOT modelled). A slab that lands on the
//! root before the head separates sweeps the head back into the layer: no flood basalt. At the top the head flattens to a
//! disc twice its diameter (Campbell 2005). A head's melt counts as a LARGE IGNEOUS PROVINCE only past Bryan & Ernst 2008's
//! 0.1 Mkm3 (`Lip::lip`); smaller ones are laid all the same.
//! (3) PLUMES DRIFT IN THE MANTLE WIND (`drift`). The conduit's top (the hot spot) moves with the large-scale flow of the
//! mantle under the plates, taken as the plates' own return flow: opposite to the area-mean plate motion around it
//! (Steinberger 2000: hotspot motion "frequently opposite to plate motion") at a tenth of its speed (Turcotte & Schubert
//! 2002 p.28: horizontal velocities "about an order of magnitude smaller than the plate velocities"); the root stays.
//! (4) THE SWELL IS TOPOGRAPHY (`swell_support`). Each tail holds up a dome around its hot spot: across the track a
//! Gaussian of half-width W/2 whose section carries Sleep's buoyancy flux, (rho_m - rho_w) A v = B; the plate carries the
//! support away and it decays with Hoggard et al. 2020's 45 Myr. It is written into the globe's heights as dynamic
//! support (`Globe::support_m`, dry frame: the water-loaded swell times (rho_m - rho_w)/rho_m): not rock, no crust book.
//!
//! VERSION 3 (12-03 evening; the melt law untouched: the melt audit found Katz faithful, the over-melt in the plume's own
//! inputs. Each part behind its own switch, all on in `Settings::earth`, all off in `Settings::v2`. Sources:
//! `source notes: plumes3.md`).
//! (1) ONE SCALE (`katz_scale`). The plumes' T_P lie on their own adiabat (alpha 3e-5, c_p 1250: ~13 K/GPa); Katz's on
//! his (alpha 4e-5, c_p 1000: ~22 K/GPa). v2 handed the one to the other as it was, 40-75 K too hot on Katz's scale for
//! a plume. Now a column is matched at its onset (`katz_of_lane`): the Katz T_P whose solid adiabat has the plume's own
//! temperature where the plume's adiabat meets the (wet) solidus. The bench's Herzberg-scale Hawaii (1550 C) goes to
//! Katz's by the melt audit's onset mapping (PRIMELT3-P Eq. 2 with Herzberg & Asimow 2015 Eq. 16: 1476 C) and to the
//! plumes' adiabat by the inverse of the above (1513 C: axis 198 K, not 235).
//! (2) ENTRAINMENT AND WATER (`entrain`). What the conduit loses by conduction is not lost: it warms the ambient mantle at
//! the conduit's edge into the flow (Hauri et al. 1994: "Entrainment = 1 - dT_top/dT_base"; "entrained mantle takes the
//! form of radially concentric regions surrounding a core of plume source material"). The flux at the top grows by the
//! inverse of the excess the conduit keeps (heat and B kept); its outer quantile, that share, melts with the ambient
//! mantle's water (MORB source, 150 ppm), the core with the plume's source water (570 ppm). Heads entrain Farnetani &
//! Richards 1995's 10-20 % (15 %). For Hawaii's B the conduit keeps ~93 % (Hauri: "<5%" entrained at 10 Mg/s).
//! (3) THE POND FROM LUBRICATION (`lube_pond`). Under the plate the tail is a gravity current; near its stem it stands
//! S0 = (48 eta_p Q / (drho g))^(1/4) thick (Ribe 1996 via Ito, Lin & Graham 2003 eq. 5, its order-one coefficient taken
//! as 1: judgment), eta_p the upper mantle's 3e20 Pa s softened by the flux's mean excess (Arrhenius, Korenaga's 300
//! kJ/mol: ~3.6e19 Pa s at Hawaii). The rings stack in it hottest on top as in v2; a ring melts only as far up as its place
//! in the pond lets it rise in the stem before it spreads and is carried off (Ribe & Christensen 1999: "All the material
//! that melts comes from the hottest central part of the plume"). The swell is still Sleep's (v2); the pond now melts at
//! its own thickness, not the swell's isostatic layer. NOT IN IT: the secondary melting zone downstream (Ribe &
//! Christensen 1999; Ballmer et al. 2011), where the thinning pond lifts its deeper rings again.
//!
//! VERSION 4 (12-03 night; the melt law untouched; each part behind its own switch, all on in `Settings::earth`, all off in
//! `Settings::v3`. Sources: `source notes: plumes4.md`, `plumes4-B.md`).
//! (1) THE DENSE POOL SETS THE SOURCE'S HEAT (`dense_layer`). Of the sea-floor crust each slab takes down, Christensen &
//! Hofmann 1994's "1/6 ... accumulates in pools at the bottom"; it lands where the slab lands and, with the layer's heat, is
//! pushed aside by the slabs after it (so it gathers where slabs do not fall: where plumes rise). The core's heat crosses
//! the pool by conduction (k 4 W/m/K, Frost et al. 2022), so the thermal boundary layer above it spans dT_cmb - q h / k,
//! and what rises carries Farnetani 1997's purely thermal 0.6 of that, weighted by what each cell of the catchment gives.
//! FR97's 0.3 (a dense layer picked) is no longer used. The pool starts empty: it is the globe's own recycled crust only.
//! (2) HEADS FROM THE UNSTABLE LAYER (`head_patch`, `retap`). A new plume's head is its catchment's layer already past
//! critical when it goes (Davaille & Vatteville 2005: plumes "comprise TBL material which empties itself into the plumes");
//! the rest drains into its tail. A root born within reach of a conduit dead less than the conduit's fading time (a^2 /
//! (4 kappa), a its thermal radius: D&V "fade away by thermal diffusion") rises up that conduit as a tail with no head
//! (judgment: no source read states it). A LIP is still a head whose melt passes Bryan & Ernst's floor.
//! (3) THE MANTLE'S FLOW (`flow_drift`; the `flow` module). The conduits are advected in a Stokes flow driven by the plates
//! (kinematic, Hager & O'Connell 1978) and the slabs' thermal mass, over Lau et al. 2016's two viscosities; each conduit
//! point moves with the flow at its depth and the conduit rises through it at Steinberger & O'Connell 1998's buoyant speed
//! (2.2 cm/yr at 1e21 Pa s, inversely with the viscosity); the root stays (judgment; SO98 move it with the flow).
//! (4) THE SWELL IS THE POND (`flex_swell`). The pond's width from its flux (Albers & Christensen 2001 via Ito et al. 2003
//! eq. 10), its peak thickness the lubrication S0, its buoyancy rho alpha dT g S0 a Gaussian dome held up by the plate's
//! flexure (`chem::flex`, Te the 450 C isotherm at the plate's age): the swell the globe carries is that dome.
//! (5) SECONDARY MELTING (`secondary`). Downstream the pond thins from S0 to the section it carries at its speed over its
//! width; every ring rises by as much (under the plate as old as it is there) and the extra melt is laid half the pond's
//! width downstream. Small-scale convection in the pond (Ballmer et al. 2011) is NOT in it.
//!
//! VERSION 5 (12-03 night; the melt law untouched; each part behind its own switch, all on in `Settings::earth`, all off in
//! `Settings::v4`. Sources: `source notes: plumes5.md`).
//! (1) THE POND SPREADS DOWNSTREAM (`pancake_swell`). v4's dome was a Gaussian of the ridge-centred pond width (Ito et al.
//! 2003 eq. 10) and the globe kept, per parcel, the largest dome it had passed under, decaying: the map's halos were that
//! history and the ponds of slow plates (W grows as v^-0.64). Now each tail's pond is the steady lubrication current under
//! its moving plate (Olson 1990 / Ribe & Christensen 1994, Ribe 2007 eq. 183) losing its buoyancy over Hoggard et al.'s 45
//! Myr, solved once in its own units for a table of Pe = U tau / R (`pancake`): it spreads across the track as it is
//! carried (R&C's width ~ x^(1/5)) and fades downstream. Its load drho g h is held up by the plate's flexure (Te from the
//! age) on a local grid: the swell the globe carries is that flexed field, moving with the hot spot (meeting ponds combined
//! in h^4, the steady equation's linear variable); a plume that dies
//! leaves its last field on the parcels, decaying over the same 45 Myr.
//! (2) THREE KINDS OF PLUME (`plume_classes`). The root's buoyancy ratio B = (drho_x / rho) min(1, h_pool / delta_c) /
//! (alpha dT_cmb) (Davaille et al. 2005's B; the pool's 2 % contrast, Lin & van Keken 2006; a pool thinner than the layer
//! mixed through it: judgment) sorts what rises: B < 0.03 a purely thermal plume and B >= 0.4 an anchored thermochemical
//! plume rising from the pool's top (both "no big head": its head no bigger than its stem, Davaille 2005: "head diameters
//! only less than twice their stem radius"), 0.03 <= B < 0.4 the whole-layer cavity plume whose head collects its
//! catchment (v2-v4's head; the only kind that makes traps). The capped heads separate at their cap; what drains after
//! goes up the conduit. An anchored plume carries the excess of the layer above the pool at its own root
//! (`anchored_root_dt`; Davaille 2005: "Their thermal anomaly scales with the temperature difference across the unstable
//! part of the TBL above the interface"), not the catchment's drained mean: with the mean its small heads still melted
//! ~0.5 Mkm3 and made 20-26 of a run's LIPs; with the root's step 2-6 (Earth n64 seeds 3, 7, 11).
//! (3) RE-TAP DROPPED (`retap` off): a swept root's layer regrows to critical in tau_c (261 Myr on Earth), its conduit fades
//! in a^2 / (4 kappa) (122 Myr): a root its plume drained cannot re-tap its own conduit. v4 re-tapped 0, 0, 2 and 1 of
//! 113-172 births in the Earth n64 runs (seeds 3, 5, 7, 11): roots that went critical near a conduit dead less than 122
//! Myr (not traced which); too few to keep a mechanism for.
//!
//! VERSION 6 (12-04 night; the globe's run untouched: both switches are read by the realm and the island only, all on in
//! `Settings::earth`, off in `Settings::v5`. Sources: `source notes: plumes6.md`).
//! (1) THE REALM STANDS ON THE PLUMES' SWELL (`realm_reads_swell`). Every epoch end keeps what built each living pond
//! (`pancake::Args`; `swells`) and the fossil swells (`fossils`); `chem::realm_globe::RealmPlume` rebuilds them bit for bit
//! and samples the swell over the realm's map, in its parcel's east/north frame where the plate has carried it, combined as
//! the globe's support combines them (`swell_of`). v2-v5's realm drew a Gaussian about the plume's ROOT (not its drifted
//! hot spot).
//! (2) THE ISLAND TAKES THE PLUME'S MELT (`island_from_plume`, `volcano_supply`). The tail's rings rise in the stem at the
//! radius that carries their flux quantile and melt straight up; a volcano on the track takes what rises within half the
//! volcano spacing (DePaolo & Stolper 1996's "about 40-60 km") ahead and behind it as the plate carries it over: its rate,
//! its T_P and its top (so its F and its lava) from the outer, cooler rings to the hottest and back, then the secondary
//! melt downstream. The chain's volcanoes share the plume's melt: a volcano is the plume's melt over the time between
//! volcanoes. `chem::island::Settings::supply` takes it step by step.
//! VERSION 8 (12-04 morning; each part behind its own switch, all on in `Settings::earth`, all off in `Settings::v7`; the
//! melt law and the realm's choice of its parcel untouched. Sources: `source notes: plumes8.md`, `plumes8-lane.md`).
//! (1) THE BOUNDARY LAYER MOVES WITH THE BOTTOM'S FLOW (`pool_sweep_heat` on). What a cell holds (`heat`) is the mantle's
//! thermal boundary layer over the core, not the pool's own enthalpy (the pool's temperature is not carried: it enters only
//! as the conduction step q h / k it takes off the layer above it, v4). Both are material at the bottom, and the Stokes
//! flow's velocity on the free-slipping bottom (`cmb_vel`) is the velocity of whatever is there: it carries the layer as it
//! carries the pool (Olson & Amit 2015: the dense basal layer "is swept into piles ..., reducing the thickness of the basal
//! thermal boundary layer in regions away from the piles"; Lay et al. 2008 Fig. 3: "high heat flux into regions of
//! low-mantle temperature"). The pool's spreading under its own weight is the pool's alone: the layer does not spread
//! with it. Left behind (v7), the layer stood still while the pool slid out from under it, so the heat gathered under a
//! pool stayed where the pool had been and a cell the flow had swept bare held a layer it had not grown. DERIVED scale (Earth
//! n64, `v8_the_bottom_heads_and_slab_degrees`): the bottom's rms speed is 1.6-2.6 cm/yr, the layer's Peclet number u
//! delta_c / kappa ~ 170, and in the tau_c (261 Myr) it takes to go critical the flow carries it ~5,600 km, 3.5 catchment
//! radii: conduction cannot hold it in place. What sets the layer's excess at a bare root is unchanged: the core's step
//! over the overlying adiabat (`dt_cmb_k`, 1408 K: Lay et al.'s "500-1,800 K" across "a 200 km thick superadiabatic TBL";
//! ours goes critical at delta_c = 178 km) and the core's flux (8 TW: Lay et al.'s "5-15 TW"); with the layer carried a
//! bare root holds what that flux has grown on the layer the flow brought there. Measured (Earth seed 3, n64, today's
//! globe, `v8_the_bottom_heads_and_slab_degrees`, 4 runs): carried (v8), births 1 thermal / 58 cavity / 24 anchored, 20 LIPs
//! over the last 250 Myr (Earth ~20), 19 hot spots now; left with the v8 arch, 68 / 67 / 4, 37 LIPs, 44 hot spots; carried
//! with the v7 arch, 3 / 46 / 20, 15 LIPs; v7 (left, v7 arch), 81 / 61 / 9, 56 LIPs, 36 hot spots. Carrying the layer
//! removes the bare-bottom thermal heads (17 bare-bottom roots in v7, 7 now): a bare cell no longer holds a layer it did
//! not grow. THE LIP COUNT IS HEADS (the test's head table, carried): of the 20, 15 are cavity heads (the layer over a thin
//! pool, 8-118 km at the root, base excess 460-820 K; their radius at separation 91-184 km is Whitehead & Luther's for the
//! flux draining into them, and the tail feeds them to 1e7-5e8 km3 on the way up, 1.5-45 Mkm3 of melt each, within
//! Griffiths & Campbell's 400-600 km diameter leaving the bottom and ~1000 km at the top); 1 is a thermal head (90 km); 4
//! are anchored heads on piles 138-335 km thick whose excess is ~1 K (q h / k takes the whole step): 0.13-0.32 Mkm3, the
//! ambient mantle melting under a thin lid, counted as LIPs by the 0.1 Mkm3 bar (said, not fixed). So the physical count
//! is ~16 per 250 Myr: set by cavity births (58 in 720 Myr, one per ~12 Myr), each the layer over a thin pool going
//! critical at delta_c, not by a tuned rate. THE THERMAL HEADS' SIZE (said, not fixed): a bare-bottom thermal head
//! separates at 35-100 km radius (Whitehead & Luther's a0 for its drained flux, capped at `small_head_m`), against the
//! Rayleigh-Taylor scale of the layer itself (W&L: lambda ~ 4.4 h for a free-slip layer; delta_c 178 km gives ~780 km,
//! a diapir of ~300 km radius) and Griffiths & Campbell's 200-300 km radius leaving the bottom: ours are 3-8 times too
//! small, since a0 here is the drainage of one catchment's flux, not the layer's instability. With the layer carried they
//! are 1 of 83 births, so it moves no count now; it is the next thing to fix if bare-bottom heads matter.
//! (2) (no switch) The slabs' degrees: `v8_the_bottom_heads_and_slab_degrees` prints the spherical-harmonic power of the
//! subducted area per 40 Myr and of the pool; ours is not Earth's degree-2 ring (see the test's output in the lane report).
//! (3) THE REJUVENATED MELT FOLLOWS THE ARCH'S RATE (`arch_rate`). v7 laid the residue's melt as a box over the static
//! crest's half-uplift zone. Now the chain's young end is a point load growing at the plume's melt rate at the hot spot
//! (Bianco et al. 2005: "the rate of lithospheric flexure of an elastic plate due to a linearly (in time) growing,
//! transverse load", their eq. 2, the Kelvin-function shape of the static deflection, on the plate of the mantle over water
//! of their eq. 1); a volcano rides away from it at the plate's speed, the plate under it rises where the rate is positive
//! (their r+: the deflection's first zero to its next), its residue rises by the rate over the speed integrated across that
//! band, and melts at the rate it is lifted (its whole secondary, the plume's residue over the time between volcanoes times
//! the gain at that rise, times the rate over the rise). The globe lays the tail's secondary crust over the rate's centre.
//! Measured on the Hawaii bench (`v8_the_rejuvenated_melt_follows_the_arch`; plate 104 mm/yr, Te 27 km, flexural radius
//! 52.9 km): the plate rises 207-441 km from the load, fastest (0.051 mm/yr) at 261 km, 56 m in all; the volcano's primary
//! ends at 51 km (0.98 Myr), its rejuvenated melt runs 2.48-4.72 Myr after its birth, peaking at 2.99 Myr, 56.4 km3 =
//! 0.109 % of its 51,660 km3 (Garcia et al. 2010's Koloa: 58 km3, "0·1% of the shield"); gap 1.49 Myr (Kaua'i 1.0; their
//! flexure model 0.85-1.75). NOT IN IT: the moat's burial before the band (the residue is taken from its primary top), the
//! residue's chemistry (alkalic), and the arch's episodes (Ozawa et al. 2005's two Honolulu pulses): one load, one pass.
//! (4) (in `chem::tube`) the vent's temperature is Helz & Thornber's (`tube::Set::helz_thornber`).
//! VERSION 9 (12-04; each part behind its own switch, all on in `Settings::earth`, all off in `Settings::v8`; the melt law,
//! MELTS and the realm's parcel untouched. Sources: `source notes: plumes9.md`).
//! (1) A HEAD RISES ON ITS OWN BUOYANCY (`head_buoyancy`, `head_cools`). Kumagai et al. 2008: a composite plume's buoyancy
//! ratio is B0 = drho_X,eff / (rho alpha dT_eff), and "the separation between active rising and sinking regions occurs for
//! Bl = 1.0"; "Because all plumes cool by thermal diffusion as they rise, a chemically composite thermal plume will
//! eventually attain a level of neutral buoyancy". A head now separates and rises on its net excess, its thermal excess less
//! its compositional one (as a temperature: the whole-layer head carries the pool mixed through its layer, the root's B
//! times dT_cmb; the anchored head the layer above the pool, its dragged filament not counted: judgment). At or under zero
//! it does not leave its root, or stops where it is. A head with no big head rides its conduit at Steinberger & Antretter
//! 2006's speeds times its net excess over their conduits' 500 K (Steinberger & O'Connell 1998's rise is linear in the
//! conduit's density contrast), so a ~1 K head no longer comes up at the full conduit speed. With `head_cools` a separated
//! head loses its excess to the mantle round it in a sphere's slowest diffusive mode (e-folding a^2 / (pi^2 kappa): 45 Myr
//! at 100 km, 280 Myr at 250 km); its composition stays, so a composite head can fail on its way.
//! (2) THE WHOLE-LAYER HEAD IS THE LAYER'S INSTABILITY (`rt_head`). v8's thermal heads separated at 35-100 km (Whitehead &
//! Luther's a0 for one catchment's drained flux, capped at `small_head_m`): 3-8 times under the layer's own Rayleigh-Taylor
//! scale. A thermal or cavity plume's head is now the layer within half the fastest wavelength of its root (W&L eq. 6,
//! lambda = 4.36 delta_c at a viscosity ratio of 1: 776 km on Earth), collected at its birth; it leaves as soon as it can
//! rise. The anchored head keeps Davaille et al. 2005's "No big head" (and their "head diameters only less than twice their
//! stem radius" for thermal plumes is set aside for Griffiths & Campbell 1990's 400-600 km and Kumagai et al.'s "500-1000
//! km in diameter" at birth).
//! (3) THE CORE'S HEAT FOLLOWS WHAT SITS ON IT (`cmb_lateral`). The core's total stays Jaupart's 8 TW (the core's cooling is
//! not modelled); its share per cell goes as the conductance of the pool (k_base) in series with the boundary layer's own
//! conductive thickness over the step (an erfc layer growing from its present thickness: `lateral_q`). A pile insulates; a
//! cell a slab has just swept (its layer reset: the cold slab against the core) takes the most (Olson & Amit 2015: "elevated
//! CMB heat flux where the basal layer is thin ... reduced CMB heat flux where the basal layer is thick beneath the
//! superplumes"; Lay et al. 2008: "high heat flux into regions of low-mantle temperature, a portion of which heats subducted
//! cooled slabs"). The layer's step above the pool is then dT_cmb - q_local h / k. The book: the core's heat in is the sum of
//! the cells' (exact to rounding). The slab's own cold (its temperature deficit) is not carried: only its sweeping.
//! (4) THE ARCH'S RATE ON THE INFILLED MOAT (`arch_infill`). v8's rate plate was Bianco et al.'s mantle over water; the
//! Hawaiian moat is infilled (`chem::flex::RHO_INFILL_HAWAII`, MacGregor et al. 2023's 2,701 kg/m3), which lengthens the
//! flexural radius by ((rho_m - rho_w) / (rho_m - rho_infill))^(1/4) = 1.40 and moves the rate's band out with it (judgment:
//! the infill everywhere, an upper bound; water everywhere, v8, the lower).
//! NOT IN IT (said): tertiary (upper-mantle) hot spots: the mantle flow here resolves pi R / 16 ~ 1250 km half wavelengths
//! at 4e20 Pa s; edge-driven and small-scale convection (King & Anderson 1998; Ballmer et al. 2007, which needs <= 1.5-2.5e19
//! Pa s) are below it.
//! VERSION 10 (12-05; no physics changed: the plumes' output is byte for byte v9's). GLOBE LAND v13's T&S fix moved the
//! switches-off world (id b907ba55 -> ecc9b1c2), and `plume_kinds_follow_the_buoyancy_ratio` (n16 Earth seed 3) read a
//! "capped head" at 19.53 of its cap. Traced: that head is plume 41, the world's one THERMAL plume (B 0.02), whose head is the
//! layer's own instability (`rt_head`, v9 (2): `small_head(0)` is false), collected at birth from the layer within half
//! Whitehead & Luther's lambda of its root: 269 km in radius, 538 km across (Griffiths & Campbell 1990: 400-600 km). The cap was
//! never meant for it. Every head the cap does bind (`small_head`: the 9 anchored plumes that separated) sits at exactly 1.000
//! of it. The test's old selection (`class != 1`) predates `rt_head`, and the old world's run read 1.00 (no thermal head, or
//! none over the cap). It now selects the heads the physics caps (`small_head`); the whole-layer heads are printed. The assert
//! (<= 1.0) is not loosened.
//! VERSION 11 (12-06; `rt_area_weighted`). GLOBE LAND v18 made `Land::standard()` the default world; its one thermal head
//! (plume 28, born -381 Myr) was 618 km across against Griffiths & Campbell 1990's 400-600 km (p. 74-75: "400-600 km in
//! diameter before commencing to rise"), and `plume_kinds_follow_the_buoyancy_ratio` was pinned to `Land::off()`. Traced
//! (the births' own printout): the layer was the same in both worlds (heat 0.77 of critical in the patch, base excess
//! 791-812 K); what differed was the number of cell centres in the 389 km patch of a 240 km grid: plume 28's head held 6
//! cells, 1.20 of the disc, plume 40's 3 free cells, 0.63 of it (512 km). The head's area was a grid count. A cell now
//! gives the share of itself the disc covers; the head is the disc's, to the grid's shape (the unit test: every root's
//! covered area within a tenth of the disc's, where the centres' count was 0.6-1.3). The world re-evolves (the heads'
//! births are the same but their heat is not): the default n16 seed-3 world has one thermal head, 493 km, and the test runs
//! on it unpinned. `Settings::v10()` is v10's plumes (a switch, as every default change here).
//! SAID, NOT FIXED: Griffiths & Campbell's 400-600 km is for a source anomaly of 400 K and a mantle of 1e22 Pa s (Fig. 4: "a
//! source anomaly ATs = 400 C in a mantle of viscosity 1022 Pa s"); the paper says the diameters are "almost independent of
//! the buoyancy flux" (Fig. 5) but they fall as the source anomaly rises (their ODE (10), V' = Q + C [kappa g alpha dTs Q (t -
//! t0) / nu]^(1/2) V^(1/3), with this layer's 790-810 K and 1e22 Pa s, has a head risen one radius at 250-440 km across
//! over their 3e3-8e4 N/s). This layer's heads are the Rayleigh-Taylor patch (Whitehead & Luther), not G&C's accumulating
//! diapir; the two predict different sizes at the layer's anomaly, and the test keeps the bound the source states.

use std::collections::{BTreeMap, HashMap, HashSet};

use super::chem::melt;
use super::cosmos::{Cosmos, Disc};
use super::geology::EPOCHS;
use super::globe::{self, angle, lat_lon, Globe, Kind, V3, EPOCH_MYR, RHO_M, RHO_W};

const YEAR_S: f64 = 365.25 * 86_400.0;
/// TS02 eq. 4-115 / 6.330: a conductive layer's thickness is 2.32 sqrt(kappa t) (plumes-slabs.md, plumes-dynamics.md 5).
const ERFC: f64 = 2.32;
/// The melting lattice: 5 K and 0.05 GPa (judgment: F varies smoothly at that scale).
const F_DT: f64 = 5.0;
const F_DP: f64 = 0.05;
/// v7 (2): the water lattice of `f_top_x`, mass fraction (judgment: 5 ppm; the residues' water spans 0-570 ppm).
const F_DX: f64 = 5.0e-6;

/// The heat a conductive layer of thickness `y` holds over the adiabat, J/m2: an erfc profile, rho c_p dT 2 sqrt(kappa t /
/// pi) with y = 2.32 sqrt(kappa t).
fn heat_of(y: f64, set: &Settings) -> f64 {
    set.rho_base * set.cp * set.dt_cmb_k * 2.0 * y / (ERFC * std::f64::consts::PI.sqrt())
}
const MYR_S: f64 = 1.0e6 * YEAR_S;

/// Everything the plumes take that the globe does not give: sourced, or a `judgment:` with its value here only.
#[derive(Clone, Debug)]
pub struct Settings {
    /// The core's heat into the mantle on Earth, TW: Jaupart et al. 2007 Table 3, "core 8 (5-13)" (plate-cooling.md).
    pub q_cmb_earth_tw: f64,
    /// The temperature step across the core-mantle boundary layer, K.
    pub dt_cmb_k: f64,
    /// The ambient adiabat's temperature at the top of that layer, K.
    pub t_base_k: f64,
    /// The layer's density, kg/m3, gravity, m/s2, thermal expansion, 1/K, diffusivity, m2/s, and heat capacity, J/kg/K.
    pub rho_base: f64,
    pub g_base: f64,
    pub alpha_base: f64,
    pub kappa: f64,
    pub cp: f64,
    /// The layer's viscosity, Pa s.
    pub eta_base: f64,
    /// The critical Rayleigh number of a boundary layer.
    pub ra_c: f64,
    /// The lower and upper mantle's viscosities, Pa s; the lower mantle's density, and its expansivity, for a head's rise.
    pub eta_lower: f64,
    pub eta_upper: f64,
    pub rho_lower: f64,
    pub alpha_lower: f64,
    /// The depth of the upper/lower mantle boundary and of the core-mantle boundary on Earth, m.
    pub depth_660_m: f64,
    pub depth_cmb_m: f64,
    /// The upper mantle's expansivity and heat capacity (the top's buoyancy and Sleep's heat, B c_p / alpha), 1/K, J/kg/K.
    pub alpha_top: f64,
    pub cp_top: f64,
    /// How fast slabs sink through the lower mantle, mm/yr.
    pub sink_mm_yr: f64,
    /// The conduit's Nusselt number (heat lost per metre = 2 pi k Nu dT).
    pub conduit_nu: f64,
    /// The radius a head flattens to under the plate, m.
    pub flat_radius_m: f64,
    /// The swell's full width, m, for a buoyancy flux of `swell_ref_b` kg/s; it scales as the square root of B / v.
    pub swell_width_ref_m: f64,
    pub swell_ref_b: f64,
    pub swell_ref_v_mm_yr: f64,
    /// The lid: an oceanic plate's thickness cap (GDH1), m, its growth factor on sqrt(kappa t), the lithosphere's kappa,
    /// and a continent's lithosphere, m.
    pub plate_m: f64,
    pub lid_factor: f64,
    pub lid_kappa: f64,
    pub cont_lid_m: f64,
    /// The melting model: the plume source's water (mass fraction) and cpx mode, the deepest pressure (GPa) and step.
    pub source_h2o: f64,
    pub m_cpx: f64,
    pub p_deep_gpa: f64,
    pub dp_gpa: f64,
    /// Layers the ponded tail is split into for its mean F.
    pub layer_parts: usize,
    /// Lay the melt on the globe's parcels (crust) and let a head warm the mantle under it.
    pub write_crust: bool,
    pub head_warms: bool,
    /// The world: gravity at the surface (m/s2), the core's radius over the planet's, and the core's heat over Earth's.
    pub gravity: f64,
    pub cmb_radius_share: f64,
    pub core_heat_rel: f64,
    /// v2 (1): the radial conduit and the ponded rings; the flux-weighted mean excess of what rises over the layer's
    /// temperature step `dt_cmb_k` (both as potential temperatures); the conduit's (thermal width / flow width)^2; rings.
    pub radial: bool,
    pub mean_base_share: f64,
    pub k_widths: f64,
    pub ring_parts: usize,
    /// v2 (2): heads grow at the root, separate, rise fed by the tail; a head's disc over its own diameter; the LIP floor, m3.
    pub head_grows: bool,
    pub flat_ratio: f64,
    pub lip_min_m3: f64,
    /// v2 (3): the hot spots drift: the wind over the area-mean plate motion within `wind_radius_rad`, the conduit's
    /// largest lean (its top's distance from its root over the mantle's depth).
    pub drift: bool,
    pub wind_share: f64,
    pub wind_radius_rad: f64,
    pub lean_max: f64,
    /// v2 (4): the swell in the globe's heights, and its decay time, Myr.
    pub swell_support: bool,
    pub swell_tau_myr: f64,
    /// v2: the ponded plume moves at this share of the plate's speed (the swell's height and the pond's thickness), and
    /// a plate slower than the speed at which its swell's steady volume B tau / drho would stand still holds the still swell.
    pub pond_speed_share: f64,
    /// v2 (5), off by default: a slab landing on a root pushes it to the root's hottest neighbour in its catchment (the
    /// plume dies only where it has none).
    pub slab_pushes_root: bool,
    /// v3 (1): ONE SCALE. Every T_P the plumes compute is on their own adiabat (`alpha_top`, `cp_top`, `RHO_M`); the melting
    /// law is Katz's, whose T_P sits on its own steeper adiabat. A column is handed to Katz at the T_P whose solid
    /// adiabat has the same temperature at the pressure where the plumes' adiabat meets Katz's solidus (the onset).
    pub katz_scale: bool,
    /// v3 (2): ENTRAINMENT. The conduit's heat lost by conduction warms the ambient mantle round it into the flow (Hauri
    /// et al. 1994): the mass flux at the top is the base's over (excess at the top / at the base), the entrained share
    /// is the flux's outer quantile, and it carries the ambient mantle's water `ambient_h2o` (the core keeps
    /// `source_h2o`). A head entrains `head_entrained`.
    pub entrain: bool,
    pub ambient_h2o: f64,
    pub head_entrained: f64,
    /// v3 (3): THE POND FROM LUBRICATION. The tail spreads under the lid as a gravity current; its thickness near the stem
    /// is S0 = (48 eta_p Q / (drho g))^(1/4) (Ribe 1996 via Ito et al. 2003), eta_p the upper mantle's `eta_upper` made
    /// hotter by the flux's mean excess through an Arrhenius law of activation energy `eta_act_j_mol`.
    pub lube_pond: bool,
    pub eta_act_j_mol: f64,
    /// v4 (1): THE DENSE LAYER. Of the oceanic crust the globe takes down, `crust_segregates` settles on the bottom where its
    /// slab lands (at `rho_crust_cmb`, mass kept) and is pushed aside with the layer's heat by the next slabs; the core's
    /// heat crosses it by conduction (`k_base`), so the thermal boundary layer above it spans dT_cmb - q h / k, and what
    /// rises carries `thermal_share` of that (Farnetani 1997's purely thermal ratio), weighted by what each cell gives.
    pub dense_layer: bool,
    pub crust_segregates: f64,
    pub rho_crust_cmb: f64,
    pub k_base: f64,
    pub thermal_share: f64,
    /// v4 (2): HEADS FROM THE UNSTABLE LAYER. A new plume's head is the layer of its catchment already past critical when it
    /// goes (the rest drains into its tail); a plume born within `catch_rad` of a conduit dead less than the conduit's
    /// fading time (`conduit_a_m`^2 / (4 kappa)) rises up that conduit: no head, its hot spot where the old one stood.
    pub head_patch: bool,
    pub retap: bool,
    pub conduit_a_m: f64,
    /// v4 (4): THE SWELL IS THE POND. The pond's width from its flux (Albers & Christensen 2001 via Ito et al. 2003 eq. 10),
    /// its buoyancy (peak S0, a Gaussian dome of half-width W/2) held up by the plate's flexure (`chem::flex`, Te the 450 C
    /// isotherm at the plate's age).
    pub flex_swell: bool,
    /// v4 (5): SECONDARY MELTING. Downstream the pond thins from S0 to its carried section over its width; every ring rises by
    /// as much and melts the more (Ribe & Christensen 1999), laid half the pond's width downstream.
    pub secondary: bool,
    /// v4 (3): THE MANTLE'S FLOW. The conduits are advected in a mass-conserving mantle flow driven by the plates and the
    /// sinking slabs over a layered viscosity (`flow` below); the hot spot is the conduit's top.
    pub flow_drift: bool,
    /// The conduit's buoyant rising speed through mantle of 1e21 Pa s, m/yr (Steinberger & O'Connell 1998's law, used when
    /// `rise_upper_m_yr` is 0), and Steinberger & Antretter 2006's rising speeds of a thermal plume's conduit above and
    /// below the 660, m/yr.
    pub conduit_u0_m_yr: f64,
    pub rise_upper_m_yr: f64,
    pub rise_lower_m_yr: f64,
    /// v4 (1): how long the crust has been recycling into the pool before now, Myr: the pool at the run's start holds
    /// `crust_segregates` of the crust made (the run's first epoch's rate) over that time less the run's span, evenly.
    pub pool_age_myr: f64,
    /// v4 (3): the mantle's viscosity for the flow and the conduits' rise: from the top down, (the depth of a layer's foot
    /// on Earth, m; its viscosity, Pa s); depths scale with the world's mantle.
    pub flow_eta: Vec<(f64, f64)>,
    /// v4 (3): the conduit's root moves with the flow along the core-mantle boundary (off: fixed at its birth cell).
    pub base_moves: bool,
    /// v5 (1): the swell is the flexed steady pond of the lubrication equation (`pancake`), refreshed every
    /// `pancake_every_myr`.
    pub pancake_swell: bool,
    pub pancake_every_myr: f64,
    /// v5 (2): the plume's kind from its root's buoyancy ratio: the pool's chemical density contrast (a share of rho), the
    /// B below which the pool does nothing and from which it anchors the plume, and the radius of a head no bigger than its
    /// stem, m.
    pub plume_classes: bool,
    pub pool_drho_share: f64,
    pub b_thermal: f64,
    pub b_anchored: f64,
    pub small_head_m: f64,
    /// v5 (2): an anchored plume carries the excess of the layer above the pool at its root only
    /// (Davaille et al. 2005: "Their thermal anomaly scales with the temperature difference across the unstable part of the
    /// TBL above the interface"), not its catchment's drained mean.
    pub anchored_root_dt: bool,
    /// v6 (1): the realm reads its swell from the plumes' own ponds (`chem::realm_globe::RealmPlume`: the flexed pancakes and
    /// the fossil swells, as the globe's support takes them, sampled over the realm's map) instead of v2's Gaussian of the
    /// nearest tails. Read by the realm only: the globe's run does not see it.
    pub realm_reads_swell: bool,
    /// v6 (2): the realm's island takes its supply from the plume (`volcano_supply`: the melt its rings make in the stem,
    /// captured as the plate carries the volcano over them, then the secondary melt downstream) instead of a fixed rate.
    /// Read by the realm and the island only.
    pub island_from_plume: bool,
    /// v6 (2): the spacing of the volcanoes along a chain, m: a volcano takes the melt that rises within half of it ahead of
    /// and behind it along the track (so the chain's volcanoes share the plume's melt and their volumes sum to it).
    pub volcano_spacing_m: f64,
    /// v6 (2): a volcano's life starts and ends where its supply passes this share of its peak.
    pub supply_floor: f64,
    /// v7 (4): THE FLOW SWEEPS THE POOL. Each step the dense pool is carried by the mantle flow's horizontal velocity at the
    /// core-mantle boundary (`flow`, the free-slipping bottom of the Stokes solution: the slabs' downwellings spread along it
    /// and push the pool to where the flow converges; McNamara & Zhong 2005 (abstract): the subduction history "tends to
    /// focus dense material into a ridge-like pile beneath Africa and a relatively more-rounded pile under the Pacific
    /// Ocean") and spreads under its own weight as a viscous gravity current at the deep mantle's viscosity (`flow_eta`'s
    /// deepest layer; judgment: the lubrication flux (drho g / 3 eta) h^3 grad h of a layer on a free-slip bottom, the pool
    /// as viscous as the mantle over it, where McNamara & Zhong 2004 say "an intrinsic compositional viscosity increase is
    /// required" for rounded piles). The scheme: donor-cell upwind across each cell's edge-sharing neighbours, the spreading
    /// from the thicker side of each edge only, sub-stepped to move at most half a cell's pool per sub-step, every move taken
    /// from one cell and given to another (the pool's book exact to rounding). With `pool_sweep_heat` the boundary layer's
    /// heat is carried by the same upwind shares.
    pub pool_sweep: bool,
    /// v8 (1): the boundary layer's heat moves with the bottom's flow (the advective shares only, not the pool's spreading
    /// under its own weight): the layer is mantle on the free-slipping bottom, carried by the velocity that carries the pool
    /// (module doc, VERSION 8 (1)). On in `earth`; off (`v7`), the heat stays where the pool leaves.
    pub pool_sweep_heat: bool,
    /// v7 (2): THE REJUVENATED MELT IS THE RESIDUE'S. The secondary melt (`secondary`) melts each ring's residue: it carries
    /// the depletion F the ring reached at its primary top and the water accumulated fractional melting left it (the
    /// ring's water times (1 - F)^(1/D), D Katz's `D_H2O`), and melts only where its equilibrium F under the new top passes
    /// that depletion. Its decompression is the pond's thinning downstream (v4, the plate's drift) plus the uplift of the
    /// flexural arch (Bianco et al. 2005) that the young end of the chain raises round itself, `arch_share` of the arch's
    /// uplift reaching `arch_depth_m` under the lid (decaying geometrically with depth); it rises over the arch's crest.
    pub residue_secondary: bool,
    /// v7 (2): the residue decompresses by the pond's thinning downstream too (v4's drift), not only by the arch. judgment:
    /// off. On the Hawaii bench (`the_rejuvenated_melt_is_the_residues`) the arch alone melts 70 km3 of residue under a
    /// 51,660 km3 shield (0.14 %; Garcia et al. 2010's Koloa: 58 km3, "0.1% of the shield"), the thinning another ~1,070
    /// km3 (2.2 % with both). The arch is the sourced trigger (Bianco et al. 2005); the thinning is v4's own judgment of
    /// the pond's carried section, which no source ties to the rejuvenated melt: it is off, picked on those numbers.
    pub residue_drift: bool,
    /// v7 (3): the islands the plume feeds take their lava's MgO by its path (`island::Settings::mgo_by_path`).
    pub lava_by_path: bool,
    pub arch_share: f64,
    pub arch_depth_m: f64,
    /// v8 (3): THE REJUVENATED MELT FOLLOWS THE ARCH'S RATE. The chain's young end is a point load growing at the plume's
    /// melt rate where the hot spot is (Bianco et al. 2005, eq. 2: "the rate of flexure due to a growing point load", the
    /// Nadai solution, of the same Kelvin-function shape as the static deflection); a volcano riding away on the plate at its
    /// speed is lifted at that rate where it is positive (the band from the first zero of the deflection to the next), and its
    /// residue melts at the rate it is lifted (the decompression rate), not as a box over the crest's half-uplift zone. Its
    /// residue's whole decompression is the rise it gathers crossing the band (the rate over the plate's speed, integrated).
    pub arch_rate: bool,
    /// v9 (1): A HEAD RISES ON ITS OWN BUOYANCY. A head's buoyancy is its thermal excess less its compositional excess
    /// (Kumagai et al. 2008: B0 = drho_X,eff / (rho alpha dT_eff), "the separation between active rising and sinking regions
    /// occurs for Bl = 1.0"); its separation and its Stokes rise use the net excess (no rise at or under zero: it stalls at
    /// its root), and a head no bigger than its stem rides its conduit at Steinberger & Antretter 2006's rising speeds scaled
    /// by its net excess over the base excess those conduits carry, `conduit_ref_dt_k` (Steinberger & O'Connell 1998's
    /// rising speed is linear in the conduit's density contrast). The whole-layer heads (thermal, cavity) carry the pool
    /// mixed through the layer (their root's B times `dt_cmb_k`, K); an anchored head the layer above the pool only
    /// (judgment: the "thin filament" of pool its rise drags up is not counted).
    pub head_buoyancy: bool,
    pub conduit_ref_dt_k: f64,
    /// v9 (1): A RISING HEAD COOLS BY DIFFUSION (Kumagai et al. 2008: "all plumes cool by thermal diffusion as they rise").
    /// Once it has left its root a head loses its excess heat to the mantle round it in the slowest mode of a sphere held at
    /// the ambient temperature on its surface, e-folding in a^2 / (pi^2 kappa) (DERIVED: the first term of the series
    /// solution; the faster modes, which take the rest early, are not counted); the tail that feeds it adds heat as before.
    /// The compositional excess stays, so a composite head can reach neutral buoyancy on its way up (`head_buoyancy`).
    pub head_cools: bool,
    /// v9 (2): A WHOLE-LAYER HEAD IS THE LAYER'S INSTABILITY. A thermal or cavity plume's head is the boundary layer within
    /// half the Rayleigh-Taylor wavelength of its root (Whitehead & Luther 1975 eq. 6, a low-viscosity layer on a free-slip
    /// bottom: lambda = 4.36 h eps^(1/3); judgment: eps = 1, the layer and the mantle over it at one viscosity in delta_c's
    /// own Rayleigh number, so lambda = `rt_lambda_share` x delta_c), collected at its birth, and it leaves the bottom as
    /// soon as it can rise; the head-no-bigger-than-its-stem cap stays the anchored plume's only.
    pub rt_head: bool,
    pub rt_lambda_share: f64,
    /// v9 (3): THE CORE'S HEAT FOLLOWS WHAT SITS ON IT. The core's heat (`q_cmb_earth_tw`, its total unchanged) crosses each
    /// cell in proportion to the conductance of what lies on it: the pool (`k_base`) in series with the boundary layer's own
    /// conductive thickness over the step (an erfc layer growing from its present thickness: DERIVED, the module doc's
    /// VERSION 9 (3)); a pile insulates, a slab-swept cell (its layer reset) takes the most (Olson & Amit 2015; Lay et al.
    /// 2008).
    pub cmb_lateral: bool,
    /// v9 (4): THE ARCH'S RATE ON THE INFILLED MOAT. The rate's plate is restored by the mantle less the moat's infill
    /// (`chem::flex::RHO_INFILL_HAWAII`) instead of less water (v8, Bianco et al. 2005 eq. 1).
    pub arch_infill: bool,
    /// v11: A WHOLE-LAYER HEAD TAKES ITS PATCH'S AREA, NOT ITS CELLS' COUNT. The head is the layer within half the
    /// Rayleigh-Taylor wavelength of its root (`rt_head`); v9 took every free cell whose centre lay in that disc, so on a
    /// grid whose cells are not small against it (n16: 240 km cells, a 389 km radius) the head's area was the number of
    /// centres, 3 to 6 cells, 0.63 to 1.20 of the disc: a thermal head 512 and 618 km across from one layer (the v18 world's
    /// plumes 40 and 28). Now each free cell gives the share of it the disc covers (DERIVED: the overlap of two circles, the
    /// cell as the circle of its own area) and keeps the rest; the heat book is as exact as before (what the head does not
    /// take stays in the cell, to drain into the plume as the cells outside the disc do).
    pub rt_area_weighted: bool,
}

impl Settings {
    /// Earth's mantle: the benchmark.
    pub fn earth() -> Settings {
        Settings {
            // Jaupart et al. 2007 Table 3 (plate-cooling.md, plumes-heat.md 1): "core 8 (5-13)" TW, the same budget as the
            // globe's 46 TW (chem::planet JLM_TOTAL_TW)
            q_cmb_earth_tw: 8.0,
            // Frost et al. 2022 p.9 (plumes-dynamics.md 5b): "TCMB = 4100 K (implying dTCMB = 1408 K)", the moderate case;
            // the adiabat at the layer's top DERIVED 4100 - 1408 = 2692 K
            dt_cmb_k: 1408.0,
            t_base_k: 4100.0 - 1408.0,
            // Frost et al. 2022 Table 2 (Olson et al. 2015): "k 4 W/mK; rho 5,570 kg/m3; CP 1,000 J/kgK; alpha 2e-5 K-1";
            // kappa DERIVED k / (rho c_p) = 7.18e-7 m2/s
            rho_base: 5570.0,
            // DERIVED from PREM (prem.md): (135.8 - 127.0) GPa over 150 km at 5.53 g/cc = 10.6 m/s2
            g_base: 10.6,
            alpha_base: 2.0e-5,
            kappa: 4.0 / (5570.0 * 1000.0),
            cp: 1000.0,
            // Frost et al. 2022 p.8-9 (plumes-dynamics.md): "Here we adopt a nominal lower-mantle viscosity of 10^22 Pa s"
            // (their Table 2, Olson et al. 2015: "eta 1 x 10^22 Pa s"); their hot-TBL alternative ~3e21 is run as a
            // sensitivity (PLUME_ETA_BASE)
            eta_base: 1.0e22,
            // Turcotte & Schubert 2002 eq. 6.329 (plumes-dynamics.md 5): the breakaway of a boundary layer,
            // Ra = rho alpha g dT y^3 / (2 mu kappa) = 657.5, y = 2.32 sqrt(kappa t) (eq. 6.330's 5.38 kappa)
            ra_c: 657.5,
            // Lau et al. 2016 (plumes-dynamics.md 8): "mean lower mantle viscosity to be ~5 x 10^21 Pa s"; upper mantle
            // "~3 x 10^20 Pa s" (TS02 p.595: "Typical upper mantle viscosity ... 3 x 10^20 Pa s")
            eta_lower: 5.0e21,
            eta_upper: 3.0e20,
            // DERIVED from PREM: the lower mantle's density, the mean of 4.38 (670 km) and 5.57 g/cc (2891 km)
            rho_lower: 4975.0,
            alpha_lower: 2.0e-5,
            // PREM's 670 and 2891 km (prem.md)
            depth_660_m: 670.0e3,
            depth_cmb_m: 2891.0e3,
            // TS02 p.478, Hoggard et al. 2020 Table 1, King & Adam 2014 (plumes-heat.md 2): "cp = 1.25 kJ kg-1 K-1 and
            // alpha_v = 3 x 10-5 K-1"
            alpha_top: 3.0e-5,
            cp_top: 1250.0,
            // van der Meer et al. 2010 (plumes-slabs.md): "average slab sinking velocity in the lower mantle of 12+/-3 mm yr-1"
            sink_mm_yr: 12.0,
            // judgment: Nu = 1 (a conduit losing heat by conduction alone)
            conduit_nu: 1.0,
            // Campbell 2005 / Campbell & Kerr 2007 (plumes-lips.md 8, plumes-dynamics.md 6): the head "flattening to 2000-2400
            // km" across: radius 1100 km
            flat_radius_m: 1100.0e3,
            // King & Adam 2014 Table 3 (plumes-tracks.md 3): Hawaii "W 1200 km", "B 4.66 Mg/s" (geometrical); plate speed at
            // Hawaii in HS3 104.3 mm/yr (their Table 4). judgment: W scales as sqrt(B / v) from there
            swell_width_ref_m: 1200.0e3,
            swell_ref_b: 4660.0,
            swell_ref_v_mm_yr: 104.3,
            // GDH1 (seafloor-depth.md): "95-km-thick plate"; TS02 eq. 4-115 (plumes-slabs.md): y = 2.32 sqrt(kappa t), kappa
            // 0.8e-6 (Parsons & Sclater's constants, seafloor-depth.md); a continent's lithosphere T&S's 150 km (globe-v6.md)
            plate_m: 95.0e3,
            lid_factor: 2.32,
            lid_kappa: 0.8e-6,
            cont_lid_m: 150.0e3,
            // the island chain's plume source and Katz rise (`island::Settings`: Herzberg 2007's 570 ppm, cpx 0.15, 8 GPa)
            source_h2o: 570.0e-6,
            m_cpx: 0.15,
            p_deep_gpa: 8.0,
            dp_gpa: 0.01,
            // judgment: eight parts
            layer_parts: 8,
            write_crust: true,
            head_warms: true,
            gravity: 9.80665,
            cmb_radius_share: 3480.0 / 6371.0,
            core_heat_rel: 1.0,
            radial: true,
            // Farnetani 1997 p.1585 (plumes2-profile.md 2): "For all models with Δρch=0 the calculated ΔTh is 0.6ΔTbl,
            // while for Δρch=3Δρt the calculated ΔTh is reduced to approximately 0.3ΔTbl" (ΔTh the head's mean excess in
            // the upper mantle, ΔTbl the boundary layer's potential-temperature contrast). judgment: Earth's bottom carries
            // the dense layer (the 0.3 case, which gives Hawaii's 200-300 K; the 0.6 case is run as a sensitivity)
            mean_base_share: 0.3,
            // Farnetani 2024 Fig. 5 (citing Olson et al. 1993; plumes2-profile.md 1): "Vz is 10% of Vzmax at 73 km distance,
            // whereas ΔT is 10% of ΔTmax at 160 km distance"; both Gaussian ("decreases exponentially with the square of the
            // radial distance"): k = (160 / 73)^2 = 4.80, mean / axis = k / (k + 1) = 0.83 (DERIVED). Hoggard et al. 2020's
            // "approximately half" is k = 1 (sensitivity)
            k_widths: (160.0f64 / 73.0).powi(2),
            // judgment: 40 rings (the melt converges to < 1 % at 20)
            ring_parts: 40,
            head_grows: true,
            // Campbell 2005 p.266 (plumes-lips.md 8): "When the plume head reaches the top of its ascent, it flattens to form
            // a disk with a diameter twice that of the head"
            flat_ratio: 2.0,
            // Bryan & Ernst 2008 (plumes-lips.md 7a): a LIP's igneous volume ">0.1 Mkm3"
            lip_min_m3: 0.1e6 * 1.0e9,
            drift: true,
            // Turcotte & Schubert 2002 p.28 (plumes-dynamics.md 9): "plumes that ascend through a mantle in which horizontal
            // velocities are about an order of magnitude smaller than the plate velocities"; Steinberger 2000 abstract:
            // "Hotspot surface motion often represents the horizontal component of midmantle flow, which is frequently
            // opposite to plate motion"
            wind_share: 0.1,
            // judgment: the large-scale flow is the plates' mean over 30 degrees around (a few thousand km, the scale of
            // Steinberger's flow fields)
            wind_radius_rad: 30.0f64.to_radians(),
            // Steinberger & O'Connell 1998 sec. 2.2 (plumes2-profile.md 5): "a tilt of 60° is reached after about 100 Myr,
            // leading to possible instability of the conduit": the top stays within tan 60 x the mantle's depth of its root
            lean_max: 3.0f64.sqrt(),
            swell_support: true,
            // Hoggard et al. 2020 abstract (plumes-tracks.md 3c): "a buoyancy decay timescale of ~45 Myr"
            swell_tau_myr: 45.0,
            // Hoggard et al. 2020 p.7 (plumes-tracks.md 3c): "For the model of Ribe & Christensen (1999), Couette-style flow
            // dominates and the average downstream velocity of plume-head material is only ~65% of the plate velocity"
            pond_speed_share: 0.65,
            // Steinberger 2000 abstract (plumes-dynamics.md 9): "source regions at the D'' moving in the lowermost mantle
            // flow"; Davaille & Vatteville 2005 (plumes-dynamics.md 5c): plumes "comprise TBL material which empties itself
            // into the plumes. As the TBL becomes exhausted, plumes start disappearing". OFF: with it on the plumes born in
            // the spin-up never die and no head rises after it (Earth n32: 0 LIPs in 480 Myr, land 0.52); the v1 rule (a
            // slab on the root ends the plume) stands
            slab_pushes_root: false,
            katz_scale: true,
            entrain: true,
            // MORB source "~50 to 200 micrograms per gram" (Sarafian et al. 2017), "The 50-200 ppm H2O in the upper mantle"
            // (Hirschmann 2006); Asimow & Langmuir 2003's ~150 ppm (meltaudit-sources.md 3c, 4c; plumes3.md 5)
            ambient_h2o: 150.0e-6,
            // Farnetani & Richards 1995 via Farnetani 1997 p.1583 (plumes2-profile.md 4.3): "The low degree of entrainment
            // (10-20%) quantified within the region of the plume head undergoing partial melting": the middle, 15 %
            head_entrained: 0.15,
            lube_pond: true,
            // Korenaga 2010 (plate-cooling.md 4b; plumes-dynamics.md 8): "eta_T(Tp) = eta_r exp(E/(R Tp) - E/(R Tr)), E =
            // 300 kJ/mol"
            eta_act_j_mol: 300.0e3,
            dense_layer: true,
            // Christensen & Hofmann 1994 abstract (plumes4.md 2): "of the order of 1/6 of the subducted crust accumulates in
            // pools at the bottom, which reside underneath thermal plumes"
            crust_segregates: 1.0 / 6.0,
            // judgment: the recycled crust at the bottom at the layer's own density (Frost et al. 2022's 5570; its few per
            // cent of excess density neglected for its volume)
            rho_crust_cmb: 5570.0,
            // Frost et al. 2022 Table 2 (plumes-dynamics.md 5b): "k 4 W/mK"
            k_base: 4.0,
            // Farnetani 1997 p.1585 (plumes2-profile.md 2.1): "For all models with Δρch=0 the calculated ΔTh is 0.6ΔTbl"
            thermal_share: 0.6,
            // judgment: off (measured: the past-critical layer of a whole catchment makes heads ~5x larger, not fewer LIPs)
            head_patch: false,
            // v5 (3): off. A swept root's layer takes tau_c (261 Myr) to go critical again, its conduit fades in a^2 / (4 kappa)
            // (122 Myr): a drained root cannot re-tap its own conduit (plumes5.md 4); v4 re-tapped 0-2 of 113-172 births (Earth
            // n64 seeds 3/5/7/11)
            retap: false,
            // Farnetani 2024 Fig. 5 (plumes2-profile.md 1.1): the conduit's excess "is 10% of ΔTmax at 160 km distance",
            // a Gaussian: radius 160 / sqrt(ln 10) km (DERIVED)
            conduit_a_m: 160.0e3 / 10.0f64.ln().sqrt(),
            flex_swell: true,
            secondary: true,
            flow_drift: true,
            // Steinberger & O'Connell 1998 sec. 2.3 (plumes4-B.md 3): "In all calculations shown here we will choose u0= 2.2
            // cm yr-1 for eta0= 10^21 Pa s"
            conduit_u0_m_yr: 0.022,
            // Steinberger & Antretter 2006 abstract (plumes4-B.md 3.3): "a plume conduit buoyant rise time of about 3 Myr
            // between 400 and 100 km depth" (DERIVED 10 cm/yr; judgment: for the whole upper mantle) and "During 100 Myr,
            // plume conduits rise buoyantly from about 1500-2000 km depth" (DERIVED 1.5-2 cm/yr, the middle 1.75, for the
            // lower mantle). SO98's chemical-plume law ("u0 = 2.2 cm/yr for eta0 = 10^21 Pa s") is a sensitivity (PLUME_SO98)
            rise_upper_m_yr: 0.10,
            rise_lower_m_yr: 0.0175,
            // Christensen & Hofmann 1994 abstract (plumes4.md 2): their 1/6 is what accumulated "After 3.6 Ga" of their
            // model (judgment: Earth's pool is that much recycling)
            pool_age_myr: 3600.0,
            // Konrad et al. 2018 Methods p.6 (plumes4-B.md 2): "For the Rudolph, et al. model we used a simplified version of
            // the results with viscosities of 3x10^22 Pa s below 1000 km, 4x10^21 Pa s for 1000-670 km depth, 4x10^20 Pa s for
            // 670-100 km and 1x10^22 Pa s above 100 km" (the profile they advect Pacific plume conduits in). Lau et al. 2016's
            // two-layer 3e20 / 5e21 (`eta_upper`, `eta_lower`) is run as a sensitivity (PLUME_ETA2)
            base_moves: true,
            flow_eta: vec![(100.0e3, 1.0e22), (670.0e3, 4.0e20), (1000.0e3, 4.0e21), (2891.0e3, 3.0e22)],
            pancake_swell: true,
            // judgment: the mantle flow's own refresh (`flow::EVERY_MYR`)
            pancake_every_myr: 2.0,
            plume_classes: true,
            // Lin & van Keken 2006 (plumes4.md 2): the dense layer "can survive Earth's history if its intrinsic density
            // contrast exceeds about 2%" (judgment: ours survives, so that much)
            pool_drho_share: 0.02,
            // Davaille et al. 2005 p.242 and Table 1 (plumes5.md 3): "For B smaller than ~0.03, density heterogeneities are so
            // weak that they have no influence"; "For B > Bc [~0.4] ... anchored plumes"; "Anchored hot thermochemical plumes
            // arise from TBL at the interface. No big head."
            b_thermal: 0.03,
            b_anchored: 0.4,
            // Davaille et al. 2005 p.242: thermal plumes "typical diameters less than 100-300 km, with head diameters only less
            // than twice their stem radius": the head's radius at most the stem's, 100 km (the middle diameter's half)
            small_head_m: 100.0e3,
            anchored_root_dt: true,
            realm_reads_swell: true,
            island_from_plume: true,
            // DePaolo & Stolper 1996 (plumes6.md A3a): Hawaiian volcano summits are spaced "about 40-60 km" along the chain: the
            // middle
            volcano_spacing_m: 50.0e3,
            // judgment: 1 %
            supply_floor: 0.01,
            pool_sweep: true,
            // v8 (1): the boundary layer is mantle at the bottom: the bottom's flow carries it as it carries the pool (the
            // module doc's VERSION 8 (1) derives it)
            pool_sweep_heat: true,
            residue_secondary: true,
            residue_drift: false,
            lava_by_path: true,
            // Bianco et al. 2005 p. 10 para [22] (plumes6.md A2): the asthenosphere's upwelling under the flexing plate "still
            // remains ~40% of the lithosphere velocity at 70 km below the lithosphere"
            arch_share: 0.4,
            arch_depth_m: 70.0e3,
            arch_rate: true,
            head_buoyancy: true,
            head_cools: true,
            // Steinberger & Antretter 2006 abstract (plumes4-B.md 3.3): "Results support a temperature anomaly of about 500 K at
            // the plume base" (the conduits whose rising speeds `rise_lower_m_yr` / `rise_upper_m_yr` are)
            conduit_ref_dt_k: 500.0,
            rt_head: true,
            // Whitehead & Luther 1975 eq. 6 (plumes8.md B3, IMAGE): k_m = 2.88 eps^(-1/3) / 2h, lambda = 2 pi / k_m = 4.36 h
            // at eps = 1 (DERIVED; judgment: eps = 1)
            rt_lambda_share: 4.0 * std::f64::consts::PI / 2.88,
            cmb_lateral: true,
            arch_infill: true,
            rt_area_weighted: true,
        }
    }

    /// Version 10's plumes: the v11 switch off (heads take every free cell whose centre is in the patch).
    pub fn v10() -> Settings {
        let mut s = Settings::earth();
        s.rt_area_weighted = false;
        s
    }

    /// Version 8's plumes (12-04 morning): the v9 switches off.
    pub fn v8() -> Settings {
        let mut s = Settings::v10();
        s.head_buoyancy = false;
        s.head_cools = false;
        s.rt_head = false;
        s.cmb_lateral = false;
        s.arch_infill = false;
        s
    }

    /// Version 7's plumes (12-04 small hours): the v8 switches off.
    pub fn v7() -> Settings {
        let mut s = Settings::v8();
        s.pool_sweep_heat = false;
        s.arch_rate = false;
        s
    }

    /// Version 6's plumes (12-04 night): the v7 switches off.
    pub fn v6() -> Settings {
        let mut s = Settings::v7();
        s.pool_sweep = false;
        s.pool_sweep_heat = false;
        s.residue_secondary = false;
        s.residue_drift = false;
        s.lava_by_path = false;
        s
    }

    /// Version 5's plumes (12-03 night): the v6 switches off.
    pub fn v5() -> Settings {
        let mut s = Settings::v6();
        s.realm_reads_swell = false;
        s.island_from_plume = false;
        s
    }

    /// Version 4's plumes (12-03 night): the v5 switches off (re-tap back on).
    pub fn v4() -> Settings {
        let mut s = Settings::v5();
        s.pancake_swell = false;
        s.plume_classes = false;
        s.anchored_root_dt = false;
        s.retap = true;
        s
    }

    /// Version 3's plumes (12-03 evening): the v4 switches off.
    pub fn v3() -> Settings {
        let mut s = Settings::v4();
        s.dense_layer = false;
        s.head_patch = false;
        s.retap = false;
        s.flex_swell = false;
        s.secondary = false;
        s.flow_drift = false;
        s
    }

    /// Version 2's plumes (12-03 afternoon): the v3 switches off.
    pub fn v2() -> Settings {
        let mut s = Settings::v3();
        s.katz_scale = false;
        s.entrain = false;
        s.lube_pond = false;
        s
    }

    /// Version 1's plumes (uniform conduits, heads collected at birth, fixed hot spots, the swell a number only).
    pub fn v1() -> Settings {
        let mut s = Settings::v2();
        s.radial = false;
        s.head_grows = false;
        s.drift = false;
        s.swell_support = false;
        s.lip_min_m3 = 0.0;
        s.pond_speed_share = 1.0;
        s.slab_pushes_root = false;
        s
    }

    /// The realm's world of `seed` (Sossi disc, as the globe's `Facts::of_seed`): Earth's mantle physics on its gravity,
    /// its core's size and its heat.
    pub fn of_seed(seed: u32) -> Settings {
        let c = Cosmos::of_with(seed, Disc::Sossi2022);
        let mut s = Settings::earth();
        s.gravity = 9.80665 * c.home.gravity as f64 / 1000.0;
        // judgment: the core's radius share goes as the cube root of its mass share (the same densities as ours)
        s.cmb_radius_share = 3480.0 / 6371.0 * (c.home.core as f64 / 325.0).cbrt();
        // judgment: the core's heat per area of the planet follows the planet's heat per area (`Home::heat`), as the
        // globe's plate heat does (the core cools with the mantle: Labrosse & Jaupart's coupled cooling)
        s.core_heat_rel = 1.0;
        s
    }
}

/// One plume.
#[derive(Clone, Debug)]
pub struct Plume {
    pub id: u32,
    /// The grid cell it rises from (the bottom), and the point on the surface over it (unit vector).
    pub root: u32,
    pub p: V3,
    /// When it was born at the bottom, when its head reaches the top, and when it died (a slab cut its root), Myr.
    pub born: f64,
    pub arrives: f64,
    pub died: Option<f64>,
    /// The head: its heat (J), mass (kg), radius at the bottom (m), excess potential temperature at the top (K), melt (m3).
    pub head_j: f64,
    pub head_kg: f64,
    pub head_r_m: f64,
    pub head_dt_k: f64,
    pub head_melt_m3: f64,
    /// The catchment's cells.
    pub catchment: Vec<u32>,
    /// The tail now: heat at the bottom (W), mass flux (kg/s), excess at the top (K), T_P (C), buoyancy flux (kg/s), heat
    /// at the top (W), the plate's speed over it (mm/yr), the lid (m), the ponded layer (m), the swell (m) and its width (m),
    /// the mean F and the melt (m3/yr).
    pub now: Tail,
    /// The volcanoes it built, oldest first.
    pub volcanoes: Vec<Volcano>,
    /// Heat taken by its tail since birth, J.
    pub tail_j: f64,
    /// v2: when its head left the root (None: still growing there), how far it has risen (m), and the hot spot: the
    /// conduit's top on the surface (drifts in the mantle wind; at the root's point until then).
    pub separated: Option<f64>,
    pub risen_m: f64,
    pub top: V3,
    /// v4: the mean excess (K, at the bottom) of what its root takes now (the layer above the dense pool), the plume whose
    /// conduit it rose up (re-tapped; None: its own), and its conduit: the points (unit vectors) at `flow::LEVELS` depths
    /// from the bottom up, advected in the mantle's flow (empty without `flow_drift`).
    pub base_k: f64,
    pub retap_of: Option<u32>,
    pub conduit: Vec<V3>,
    /// v5: its kind (0 thermal, 1 cavity: the whole-layer plume with a big head, 2 anchored on the pool; 1 without
    /// `plume_classes`), its root's buoyancy ratio at birth, and its swell's pond now (`pancake_swell`).
    pub class: u8,
    pub b_root: f64,
    pub pancake: Option<pancake::Pancake>,
    /// v9 (1): the head's compositional excess as a temperature (K: the pool it carries times its density contrast over
    /// rho alpha; 0 without `head_buoyancy`), and (2) whether its head is the layer's instability collected at birth.
    pub chem_k: f64,
    pub rt: bool,
}

#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct Tail {
    pub q_base_w: f64,
    pub m_kg_s: f64,
    pub dt_top_k: f64,
    pub t_p_c: f64,
    pub b_kg_s: f64,
    pub q_top_w: f64,
    pub v_mm_yr: f64,
    pub lid_m: f64,
    pub layer_m: f64,
    pub swell_m: f64,
    pub swell_w_m: f64,
    pub f_mean: f64,
    pub melt_m3_yr: f64,
    pub on_continent: bool,
    /// The age of the parcel over it (its floor's age; a continent's since the history began), Myr.
    pub floor_age_myr: f64,
    /// v2: the axis' excess at the top (K; `dt_top_k` is the flux-weighted mean), the share of the flux that melts, and
    /// the deepest ring that melts (m below the surface; 0 if none).
    pub axis_k: f64,
    pub melt_share: f64,
    pub melt_base_m: f64,
    /// v2: the excess of what melts, weighted by its melt (K; the realm's island takes T_P = ambient + this).
    pub melt_dt_k: f64,
    /// v3: the entrained share of the flux at the top, the pond the rings melt in (m: the lubrication thickness, or
    /// `layer_m`), the plume's viscosity there (Pa s; 0 without `lube_pond`), and the melt-weighted T_P on Katz's scale
    /// (C; what the realm's Katz-model island takes).
    pub entrained: f64,
    pub pond_m: f64,
    pub eta_p: f64,
    pub melt_tp_katz_c: f64,
    /// v4: the base mean excess of what rises (K), the dense pool under the catchment (m, its drained-heat mean), the plate's
    /// elastic thickness (m), the pond's width and its carried thickness downstream (m), the swell's section over Sleep's
    /// B / ((rho_m - rho_w) u), and the secondary melt (m3/yr) and its mean F.
    pub base_k: f64,
    pub dense_m: f64,
    pub te_m: f64,
    pub pond_w_m: f64,
    pub pond_far_m: f64,
    pub section_ratio: f64,
    pub sec_m3_yr: f64,
    pub sec_f: f64,
    /// v5: the pancake swell: its Pe and length scale R (m), the full widths across the plate's motion at half and a tenth
    /// of the peak and King & Adam's sine width (m) at the section that carries the most, that section (m2), how far
    /// downstream it is (m), and the swell's volume (m3, water-loaded). `swell_m` is its peak and `swell_w_m` its FWHM.
    pub swell_pe: f64,
    pub swell_r_m: f64,
    pub swell_w10_m: f64,
    pub swell_wsine_m: f64,
    pub swell_section_m2: f64,
    pub swell_x_m: f64,
    pub swell_m3: f64,
}

/// A volcano: the melt the plume laid on one parcel in one run of steps.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Volcano {
    pub parcel: u32,
    /// Melt laid, m3, and its mean time (Myr).
    pub m3: f64,
    pub age_sum: f64,
    pub from: f64,
    pub to: f64,
    pub continent: bool,
}

impl Volcano {
    pub fn time(&self) -> f64 {
        if self.m3 > 0.0 { self.age_sum / self.m3 } else { 0.5 * (self.from + self.to) }
    }
}

/// A head's flood basalt.
#[derive(Clone, Debug, PartialEq)]
pub struct Lip {
    pub plume: u32,
    pub time: f64,
    pub lat_deg: f64,
    pub lon_deg: f64,
    /// Melt laid, m3; the area it covers, m2; the share of that melt laid on continent.
    pub m3: f64,
    pub area_m2: f64,
    pub cont_share: f64,
    /// v2: the head's volume at the top (m3), its axis excess (K), its disc's radius (m), and whether the melt passes the
    /// LIP floor (`Settings::lip_min_m3`).
    pub head_m3: f64,
    pub axis_k: f64,
    pub disc_m: f64,
    pub lip: bool,
    /// v3: the parcels it was laid on (ids): the province stands in the record while any of them does.
    pub parcels: Vec<u32>,
}

/// What the plumes did over one epoch (rows at the globe's epoch ends).
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Row {
    pub time_myr: f64,
    /// Plumes alive, alive with their head arrived (making melt at the top: hot spots), born and died in the epoch.
    pub alive: usize,
    pub hotspots: usize,
    pub born: usize,
    pub died: usize,
    /// Heat into the bottom over the epoch (TW), drained by tails at the bottom (TW), carried by tails at the top
    /// (TW, B c_p / alpha), and the buoyancy flux of all tails (kg/s).
    pub q_cmb_tw: f64,
    pub q_base_tw: f64,
    pub q_top_tw: f64,
    pub b_kg_s: f64,
    /// Melt laid by tails (km3/yr), by heads (km3 in the epoch), the LIPs that arrived.
    pub tail_km3_yr: f64,
    pub lip_km3: f64,
    pub lips: usize,
    /// The layer's mean and largest thickness now, m.
    pub bbl_mean_m: f64,
    pub bbl_max_m: f64,
    /// v2: heads swept back into the layer before they separated (in the epoch), and the swell's support now: its
    /// water-loaded volume (km3) and its highest point (m).
    pub swept_heads: usize,
    pub swell_km3: f64,
    pub swell_max_m: f64,
    /// v4: the dense pool's mean and largest thickness (m), the hot spots' mean base excess (K), re-tapped births (in the
    /// epoch), and the secondary melt now (km3/yr).
    pub dense_mean_m: f64,
    pub dense_max_m: f64,
    pub base_mean_k: f64,
    pub retaps: usize,
    pub sec_km3_yr: f64,
    /// v7 (4): the pool now: the area share standing at least `PILE_M` (a pile), the piles' mean height (m), and the share
    /// thinner than the thermal-plume bound (B < `b_thermal`: bare core-mantle boundary for a root).
    pub pile_share: f64,
    pub pile_mean_m: f64,
    pub bare_share: f64,
}

/// v7 (4): the pool thickness counted as a pile, m. judgment: 100 km (Davaille & Romanowicz 2020's continuous piles stand
/// "200-300km" high; McNamara 2019's ULVZs "10 to 40 km": a hundred is past every ULVZ and under every pile).
pub const PILE_M: f64 = 100.0e3;

/// The plumes of one globe and their books.
pub struct Plumes {
    pub set: Settings,
    pub r_cmb_m: f64,
    /// Per grid cell: its area at the bottom, m2; the layer's heat, J/m2; which plume drains it (u32::MAX: none).
    pub cell_m2: Vec<f64>,
    pub heat: Vec<f64>,
    pub owner: Vec<u32>,
    /// delta_c (m), its heat (J/m2), tau_c (Myr), the catchment's radius (m at the bottom; radians).
    pub delta_c: f64,
    pub heat_c: f64,
    pub tau_c_myr: f64,
    pub catch_m: f64,
    pub catch_rad: f64,
    pub sink_myr: f64,
    pub plumes: Vec<Plume>,
    pub lips: Vec<Lip>,
    pub rows: Vec<Row>,
    /// Slabs on their way down: (when they land, Myr; the cell; v4: the sea-floor crust it carries, m3 at the surface).
    slabs: std::collections::VecDeque<(f64, u32, f64, f64)>,
    /// Last step's oceanic parcels: id -> (cell, its sea-floor crust, m3; its plate's thermal mass excess, kg).
    ocean_was: HashMap<u32, (u32, f64, f64)>,
    /// The heat book, J: in from the core; taken by heads and by tails.
    pub cmb_j: f64,
    pub heads_j: f64,
    pub tails_j: f64,
    pub swept: u64,
    /// The crust book: continental crust added (whole m3; in the globe's book), sea-floor crust added per parcel (whole
    /// m3), and the plume floor crust that went down with its parcel.
    pub cont_m3: i128,
    pub floor_m3: BTreeMap<u32, i64>,
    pub floor_down_m3: i128,
    pub floor_made_m3: i128,
    /// F of the melting model at the lattice's nodes (`f_top`).
    f_memo: HashMap<(i64, i64, u8), f64>,
    /// v7 (2): F at the lattice's nodes for any water (`f_top_x`; water on a lattice of `F_DX`).
    fx_memo: HashMap<(i64, i64, i64), f64>,
    /// Each epoch end: every parcel's place (id -> unit vector), for following a parcel back (the realm).
    pub places: Vec<(f64, HashMap<u32, V3>)>,
    /// At the same times: every living plume (its id, its place, whether its head has arrived, its tail then).
    pub tails: Vec<Vec<(u32, V3, bool, Tail)>>,
    /// The layer's heat at the start, J (the heat book's opening balance).
    pub opening_j: f64,
    epoch_from: (f64, f64, f64, usize, usize, f64),
    /// v2: heads swept back before they separated (count), the swell's water-loaded support per parcel (id -> m), and
    /// the heads' heat now growing at their roots (J; in `heads_j`).
    pub swept_heads: usize,
    epoch_swept: usize,
    pub support: BTreeMap<u32, f64>,
    /// v2: roots a slab pushed, and the plumes' melt laid on continents by tails and by heads (m3).
    pub roots_pushed: usize,
    pub cont_tail_m3: f64,
    pub cont_head_m3: f64,
    /// v4: the dense pool per grid cell (m thick at the bottom) and its book (m3 laid; held = laid to rounding); plumes
    /// that re-tapped an old conduit; the secondary melt laid (m3; on continents m3).
    pub dense_m: Vec<f64>,
    pub dense_in_m3: f64,
    pub dense_open_m3: f64,
    pub retaps: usize,
    epoch_retaps: usize,
    pub sec_m3: f64,
    pub cont_sec_m3: f64,
    /// v4 (3): the mantle's flow now (None until the first step with `flow_drift`).
    pub flow: Option<flow::Flow>,
    /// v5 (1): the swells left by plumes that died, per parcel (water-loaded m, decaying), and births by kind (thermal,
    /// cavity, anchored).
    pub fossil: BTreeMap<u32, f64>,
    pub births_by_class: [usize; 3],
    /// The mantle's depth, m.
    pub depth_m: f64,
    /// v6: at the same times as `places`: every living plume's pond (its id, its hot spot, what rebuilds its pancake) and
    /// the fossil swells (id -> water-loaded m); empty without `pancake_swell`. What the realm reads its swell from.
    pub swells: Vec<Vec<(u32, V3, pancake::Args)>>,
    pub fossils: Vec<BTreeMap<u32, f64>>,
    /// v7 (4): the flow's horizontal velocity at the core-mantle boundary per cell (m/yr, tangent) and when it was taken
    /// (Myr); each cell's edge neighbours (id, the unit tangent toward it, the distance to it at the bottom, m); the pool's
    /// volume the flow and the spreading moved between cells (m3, gross).
    pub cmb_vel: Vec<V3>,
    pub cmb_vel_at: f64,
    edges: Vec<Vec<(u32, V3, f64)>>,
    pub pool_moved_m3: f64,
    /// v9 (3): the core's heat flux into each cell over the last step, W/m2 (uniform without `cmb_lateral`).
    pub cmb_q: Vec<f64>,
    /// v9 (1): the heat the rising heads have lost to the mantle round them (`head_cools`), J (part of `heads_j`: it left
    /// the bottom with them).
    pub heads_cooled_j: f64,
}

/// The share of a disc of radius `r` (a grid cell as the circle of its own area) that a disc of radius `big` covers, their
/// centres `d` apart (the overlap of two circles: DERIVED).
fn disc_share(d: f64, big: f64, r: f64) -> f64 {
    if d >= big + r {
        return 0.0;
    }
    if d <= (big - r).abs() {
        return if big >= r { 1.0 } else { (big / r).powi(2) };
    }
    let a = r * r * ((d * d + r * r - big * big) / (2.0 * d * r)).clamp(-1.0, 1.0).acos() + big * big * ((d * d + big * big - r * r) / (2.0 * d * big)).clamp(-1.0, 1.0).acos()
        - 0.5 * ((-d + r + big) * (d + r - big) * (d - r + big) * (d + r + big)).max(0.0).sqrt();
    (a / (std::f64::consts::PI * r * r)).clamp(0.0, 1.0)
}

impl Plumes {
    /// The plumes of a globe at its start: the layer at a seeded share of its critical heat in every cell (judgment: a
    /// mantle already convecting; the spin-up's first 240 Myr let it settle before the realm's epoch 0).
    pub fn new(g: &Globe, set: Settings) -> Plumes {
        let r_cmb_m = g.facts.radius_m * set.cmb_radius_share;
        let cell_m2: Vec<f64> = g.grid.sr.iter().map(|&s| s * r_cmb_m * r_cmb_m).collect();
        let g_base = set.g_base * set.gravity / 9.80665;
        let d_rho = set.rho_base * set.alpha_base * set.dt_cmb_k;
        // TS02 6.329-6.330: y_c = (2 mu kappa Ra_c / (rho alpha g dT))^(1/3), t_c = y_c^2 / (2.32^2 kappa)
        let delta_c = (2.0 * set.ra_c * set.kappa * set.eta_base / (d_rho * g_base)).cbrt();
        let heat_c = heat_of(delta_c, &set);
        let tau_c_myr = delta_c * delta_c / (ERFC * ERFC * set.kappa) / MYR_S;
        // R^2 = tau_c (Delta rho g y^3 / (3 eta)) = y^2 (2 Ra_c) / (3 x 2.32^2): the module doc's scaling
        let catch_m = delta_c * (2.0 * set.ra_c / (3.0 * ERFC * ERFC)).sqrt();
        let catch_rad = catch_m / r_cmb_m;
        let depth = (g.facts.radius_m - r_cmb_m).max(0.0);
        let sink_myr = depth / (set.sink_mm_yr * 1.0e-3) / 1.0e6;
        let n = g.grid.centre.len();
        let heat: Vec<f64> = (0..n).map(|c| heat_c * unit(c as u64, 0x504c_554d, g.seed)).collect();
        let ocean_was = Plumes::ocean_now(g, &set);
        let mut pl = Plumes {
            set,
            r_cmb_m,
            cell_m2,
            heat,
            owner: vec![u32::MAX; n],
            delta_c,
            heat_c,
            tau_c_myr,
            catch_m,
            catch_rad,
            sink_myr,
            plumes: Vec::new(),
            lips: Vec::new(),
            rows: Vec::new(),
            slabs: std::collections::VecDeque::new(),
            ocean_was,
            cmb_j: 0.0,
            heads_j: 0.0,
            tails_j: 0.0,
            swept: 0,
            cont_m3: 0,
            floor_m3: BTreeMap::new(),
            floor_down_m3: 0,
            floor_made_m3: 0,
            f_memo: HashMap::new(),
            fx_memo: HashMap::new(),
            places: Vec::new(),
            tails: Vec::new(),
            opening_j: 0.0,
            epoch_from: (g.now, 0.0, 0.0, 0, 0, 0.0),
            swept_heads: 0,
            epoch_swept: 0,
            support: BTreeMap::new(),
            roots_pushed: 0,
            cont_tail_m3: 0.0,
            cont_head_m3: 0.0,
            dense_m: vec![0.0; n],
            dense_in_m3: 0.0,
            dense_open_m3: 0.0,
            retaps: 0,
            epoch_retaps: 0,
            sec_m3: 0.0,
            cont_sec_m3: 0.0,
            flow: None,
            fossil: BTreeMap::new(),
            births_by_class: [0; 3],
            depth_m: (g.facts.radius_m - r_cmb_m).max(0.0),
            swells: Vec::new(),
            fossils: Vec::new(),
            cmb_vel: Vec::new(),
            cmb_vel_at: f64::NEG_INFINITY,
            edges: Vec::new(),
            pool_moved_m3: 0.0,
            cmb_q: Vec::new(),
            heads_cooled_j: 0.0,
        };
        pl.opening_j = pl.held_j();
        if pl.set.dense_layer {
            let pre_myr = (pl.set.pool_age_myr + g.now).max(0.0);
            let v = pl.set.crust_segregates * g.facts.tect[0].crust_km3_yr * 1.0e9 * pre_myr * 1.0e6 * super::chem::ridge::RHO_CRUST / pl.set.rho_crust_cmb;
            let a: f64 = pl.cell_m2.iter().sum();
            for d in pl.dense_m.iter_mut() {
                *d = v / a;
            }
            pl.dense_in_m3 = v;
            pl.dense_open_m3 = v;
        }
        pl
    }

    /// Every oceanic parcel now: id -> (its cell, its sea-floor crust (m3), and (v4, `flow_drift`) its plate's thermal mass
    /// excess, kg: rho_m alpha T_P 2 sqrt(kappa t / pi) per area (the half-space's heat deficit, TS02 4-125's, as mass; DERIVED),
    /// at most the plate's rho_m alpha T_P L / 2, over its area).
    fn ocean_now(g: &Globe, set: &Settings) -> HashMap<u32, (u32, f64, f64)> {
        let t_p = {
            let e = g.epoch_of(g.now).min(g.facts.tect.len() - 1);
            g.facts.tect[e].t_p_c
        };
        g.parcels
            .iter()
            .filter(|q| q.kind == Kind::Ocean)
            .map(|q| {
                let kg = if set.flow_drift {
                    let age_s = (g.now - q.born).max(0.0) * MYR_S;
                    let h = (2.0 * (set.lid_kappa * age_s / std::f64::consts::PI).sqrt()).min(0.5 * set.plate_m);
                    RHO_M * set.alpha_top * t_p * h * q.area_m2
                } else {
                    0.0
                };
                (q.id, (g.grid.cell_of(q.p) as u32, q.crust_m * q.area_m2, kg))
            })
            .collect()
    }

    /// The heat the layer holds now, J.
    pub fn held_j(&self) -> f64 {
        self.heat.iter().zip(&self.cell_m2).map(|(h, a)| h * a).sum()
    }

    /// The core's heat into the bottom now, W.
    pub fn q_cmb_w(&self, g: &Globe) -> f64 {
        let e = g.epoch_of(g.now).min(g.facts.tect.len() - 1);
        let area_rel = (g.facts.radius_m / globe::EARTH_RADIUS_M).powi(2);
        self.set.q_cmb_earth_tw * 1.0e12 * g.facts.tect[e].heat * area_rel * self.set.core_heat_rel
    }

    /// The ambient potential temperature now, C.
    pub fn t_p_c(&self, g: &Globe) -> f64 {
        let e = g.epoch_of(g.now).min(g.facts.tect.len() - 1);
        g.facts.tect[e].t_p_c
    }

    /// The layer's thickness at a cell, m (`heat_of` inverted).
    pub fn delta_m(&self, c: usize) -> f64 {
        self.heat[c] * ERFC * std::f64::consts::PI.sqrt() / (2.0 * self.set.rho_base * self.set.cp * self.set.dt_cmb_k)
    }

    /// The mean excess of the layer's material over the adiabat at its top, K: its heat over rho c_p y (the erfc profile:
    /// dT 2 / (2.32 sqrt(pi)) = 0.486 dT).
    pub fn dt_mean_k(&self) -> f64 {
        2.0 * self.set.dt_cmb_k / (ERFC * std::f64::consts::PI.sqrt())
    }

    /// v4: the thermal boundary layer's temperature step above the dense pool at cell `c`, K: the core-mantle step less what
    /// the pool's conduction takes, q h / k (`q_w_m2` the core's heat per area), never below 0.
    pub fn layer_dt_k(&self, c: usize, q_w_m2: f64) -> f64 {
        (self.set.dt_cmb_k - q_w_m2 * self.dense_m[c] / self.set.k_base).max(0.0)
    }

    /// The flux-weighted mean excess of what rises from a root, K (heads and tails alike): v1 the layer's mean; v2
    /// `mean_base_share` of the layer's step (the adiabat then carries both to the top as potential temperatures).
    pub fn base_mean_k(&self) -> f64 {
        if self.set.radial { self.set.mean_base_share * self.set.dt_cmb_k } else { self.dt_mean_k() }
    }

    /// The mean excess over the axis' of the radial conduit: k / (k + 1).
    pub fn mean_over_axis(&self) -> f64 {
        self.set.k_widths / (self.set.k_widths + 1.0)
    }

    /// The axis' excess of a flux whose mean excess is `mean_k` (v1: uniform, the mean itself).
    pub fn axis_of(&self, mean_k: f64) -> f64 {
        if self.set.radial { mean_k / self.mean_over_axis() } else { mean_k }
    }

    /// v2: a conduit's flux over the ambient `t_amb` (C) with excess `axis` x exp(-r^2/a_T^2) and flow exp(-r^2/a_w^2),
    /// k = a_T^2 / a_w^2: the share of the flux hotter than x axis is 1 - x^k (DERIVED: r^2 < a_T^2 ln(1/x) carries
    /// 1 - exp(-r^2/a_w^2) of the flow). Ponded hottest on top under a lid `lid_m` deep in a pond `pond_m` thick, the ring
    /// of flux quantile u (from the hottest) has excess axis (1 - u)^(1/k), decompresses to lid + pond u and melts to
    /// `f_top` there. Returns the mean F over the whole flux, the share of it that melts, the deepest ring that melts
    /// (m below the surface; 0 if none) and the melt-weighted excess of the melting rings (K). All of it the plume's
    /// source (v2); `f_rings_in` gives the outer quantile its entrained share.
    pub fn f_rings(&mut self, t_amb: f64, axis: f64, lid_m: f64, pond_m: f64) -> (f64, f64, f64, f64) {
        self.f_rings_in(t_amb, axis, lid_m, pond_m, 0.0)
    }

    /// v3: `f_rings` with the flux's outer quantile `entrained` (Hauri et al. 1994: "entrained mantle takes the form of
    /// radially concentric regions surrounding a core of plume source material") melting with the ambient mantle's water.
    pub fn f_rings_in(&mut self, t_amb: f64, axis: f64, lid_m: f64, pond_m: f64, entrained: f64) -> (f64, f64, f64, f64) {
        let n = self.set.ring_parts.max(1);
        let (mut sum, mut melting, mut deep, mut fx) = (0.0, 0usize, 0.0f64, 0.0);
        let k = self.set.k_widths.max(1e-6);
        for i in 0..n {
            let u = (i as f64 + 0.5) / n as f64;
            let x = (1.0 - u).powf(1.0 / k);
            let z = lid_m + pond_m * u;
            let wet = if u > 1.0 - entrained { 1 } else { 0 };
            let f = self.f_top_of(t_amb + axis * x, RHO_M * self.set.gravity * z * 1.0e-9, wet);
            if f > 0.0 {
                sum += f;
                fx += f * axis * x;
                melting += 1;
                deep = deep.max(z);
            }
        }
        (sum / n as f64, melting as f64 / n as f64, deep, if sum > 0.0 { fx / sum } else { 0.0 })
    }

    /// The mean F of a pond: v2 the rings (`f_rings`), v1 a uniform layer (`f_layer`) at the mean.
    pub fn f_pond(&mut self, t_amb: f64, mean_k: f64, lid_m: f64, pond_m: f64) -> (f64, f64, f64, f64) {
        self.f_pond_in(t_amb, mean_k, lid_m, pond_m, 0.0)
    }

    /// `f_pond` with an entrained outer share (v3).
    pub fn f_pond_in(&mut self, t_amb: f64, mean_k: f64, lid_m: f64, pond_m: f64, entrained: f64) -> (f64, f64, f64, f64) {
        if self.set.radial {
            let axis = self.axis_of(mean_k);
            self.f_rings_in(t_amb, axis, lid_m, pond_m, entrained)
        } else {
            let f = self.f_layer(t_amb + mean_k, lid_m, pond_m);
            (f, if f > 0.0 { 1.0 } else { 0.0 }, if f > 0.0 { lid_m + pond_m } else { 0.0 }, mean_k)
        }
    }

    /// v3: the potential temperature on Katz's scale (C) of mantle at `t_p` (C) on the plumes' own adiabat (T = T_P exp(
    /// alpha_top P / (rho_m c_p,top)), P = rho_m g z as everywhere here) carrying water `x_bulk`: the T_P whose Katz solid
    /// adiabat (`melt::t_solid_adiabat`) has the same temperature at the pressure P* where the plumes' adiabat first meets
    /// the (wet) solidus coming up from `p_deep_gpa` (the onset; P* = p_deep if it starts above it). Both are the same
    /// state where melting begins, so Katz's isentropic melting goes on from the plumes' own column. A column that never
    /// meets the solidus is matched at the surface (the two T_P are the same).
    pub fn katz_of_lane(&self, t_p: f64, x_bulk: f64) -> f64 {
        let s = &self.set;
        let a = s.alpha_top / (RHO_M * s.cp_top) * 1.0e9; // per GPa
        let lane = |p: f64| (t_p + melt::KELVIN) * (a * p).exp() - melt::KELVIN;
        let above = |p: f64| lane(p) > melt::t_of_f(p, 0.0, x_bulk, s.m_cpx);
        let p_deep = s.p_deep_gpa;
        let mut onset = None;
        if above(p_deep) {
            onset = Some(p_deep);
        } else {
            let n = (p_deep / F_DP).ceil() as usize;
            for i in 1..=n {
                let p = (p_deep - i as f64 * F_DP).max(1.0e-3);
                if above(p) {
                    let (mut lo, mut hi) = (p, (p + F_DP).min(p_deep));
                    for _ in 0..50 {
                        let mid = 0.5 * (lo + hi);
                        if above(mid) {
                            lo = mid;
                        } else {
                            hi = mid;
                        }
                    }
                    onset = Some(0.5 * (lo + hi));
                    break;
                }
            }
        }
        match onset {
            Some(p) => (lane(p) + melt::KELVIN) * (-melt::katz::ALPHA_S / melt::katz::RHO_S * p * 1.0e9 / melt::katz::CP).exp() - melt::KELVIN,
            None => t_p,
        }
    }

    /// v2: a head's Stokes speed (m/s) at `risen_m` above the bottom: TS02 eq. 6.242 with the lower mantle's density,
    /// expansivity, gravity and viscosity below the 660 (scaled to the world's mantle) and the upper mantle's above it, the
    /// head's radius from its mass at that density, its excess the mean (along the adiabat in the upper mantle).
    pub fn head_speed(&self, head_kg: f64, risen_m: f64, depth_m: f64, t_p_c: f64) -> f64 {
        self.head_speed_at(head_kg, risen_m, depth_m, t_p_c, self.base_mean_k())
    }

    /// `head_speed` for a head of mean excess `dt` (K, at the bottom).
    pub fn head_speed_at(&self, head_kg: f64, risen_m: f64, depth_m: f64, t_p_c: f64, dt: f64) -> f64 {
        let s = &self.set;
        let share = depth_m / s.depth_cmb_m;
        let lower = (s.depth_cmb_m - s.depth_660_m) * share;
        let (rho, alpha, eta, g, dt) = if risen_m < lower {
            (s.rho_lower, s.alpha_lower, s.eta_lower, s.g_base * s.gravity / 9.80665, dt)
        } else {
            (RHO_M, s.alpha_top, s.eta_upper, s.gravity, dt * (t_p_c + 273.15) / s.t_base_k)
        };
        let a = (3.0 * head_kg / rho / (4.0 * std::f64::consts::PI)).cbrt();
        rho * alpha * dt * g * a * a / (3.0 * eta)
    }

    /// The batch melt fraction at the top of a rise of mantle at potential temperature `t_p` (C) to `p_top` (GPa):
    /// `chem::melt::rise` on a lattice of 5 K and 0.05 GPa (each node computed once), read bilinearly. The plume's source
    /// water; `f_top_of` with `wet` 1 the ambient mantle's (v3). v3 `katz_scale`: `t_p` is on the plumes' adiabat and is
    /// handed to Katz through `katz_of_lane`.
    pub fn f_top(&mut self, t_p: f64, p_top: f64) -> f64 {
        self.f_top_of(t_p, p_top, 0)
    }

    pub fn f_top_of(&mut self, t_p: f64, p_top: f64, wet: u8) -> f64 {
        if !(p_top < self.set.p_deep_gpa) || !t_p.is_finite() {
            return 0.0;
        }
        let (ti, pi) = (t_p / F_DT, p_top / F_DP);
        let (t0, p0) = (ti.floor(), pi.floor());
        let (ft, fp) = (ti - t0, pi - p0);
        let mut v = [0.0; 4];
        for (k, (dt, dp)) in [(0, 0), (1, 0), (0, 1), (1, 1)].into_iter().enumerate() {
            v[k] = self.f_node(t0 as i64 + dt, p0 as i64 + dp, wet);
        }
        (v[0] * (1.0 - ft) + v[1] * ft) * (1.0 - fp) + (v[2] * (1.0 - ft) + v[3] * ft) * fp
    }

    /// The water a ring melts with: the plume's source (0) or the entrained ambient mantle (1).
    pub fn water_of(&self, wet: u8) -> f64 {
        if wet == 1 { self.set.ambient_h2o } else { self.set.source_h2o }
    }

    /// v7 (2): Katz's batch F at the top `p_top` (GPa) of a column at Katz potential temperature `t_katz` (C; no lane mapping:
    /// the caller maps its lane with its own source water) for any bulk water `x_bulk` (mass fraction): a lattice of
    /// `F_DT`, `F_DP` and `F_DX`, trilinear between its nodes.
    pub fn f_top_x(&mut self, t_katz: f64, p_top: f64, x_bulk: f64) -> f64 {
        let t_p = t_katz;
        if !(p_top < self.set.p_deep_gpa) || !t_p.is_finite() {
            return 0.0;
        }
        let (ti, pi, xi) = (t_p / F_DT, p_top / F_DP, x_bulk.max(0.0) / F_DX);
        let (t0, p0, x0) = (ti.floor(), pi.floor(), xi.floor());
        let (ft, fp, fx) = (ti - t0, pi - p0, xi - x0);
        let mut v = 0.0;
        for (dt, dp, dx) in [(0, 0, 0), (1, 0, 0), (0, 1, 0), (1, 1, 0), (0, 0, 1), (1, 0, 1), (0, 1, 1), (1, 1, 1)] {
            let w = (if dt == 1 { ft } else { 1.0 - ft }) * (if dp == 1 { fp } else { 1.0 - fp }) * (if dx == 1 { fx } else { 1.0 - fx });
            if w > 0.0 {
                v += w * self.fx_node(t0 as i64 + dt, p0 as i64 + dp, x0 as i64 + dx);
            }
        }
        v
    }

    fn fx_node(&mut self, ti: i64, pi: i64, xi: i64) -> f64 {
        if let Some(&f) = self.fx_memo.get(&(ti, pi, xi)) {
            return f;
        }
        let (t, p, x) = (ti as f64 * F_DT, pi as f64 * F_DP, xi as f64 * F_DX);
        let f = if p < self.set.p_deep_gpa { melt::rise(t, x, self.set.m_cpx, self.set.p_deep_gpa, p.max(1e-3), self.set.dp_gpa).top().f } else { 0.0 };
        self.fx_memo.insert((ti, pi, xi), f);
        f
    }

    fn f_node(&mut self, ti: i64, pi: i64, wet: u8) -> f64 {
        if let Some(&f) = self.f_memo.get(&(ti, pi, wet)) {
            return f;
        }
        let (t, p) = (ti as f64 * F_DT, pi as f64 * F_DP);
        let x = self.water_of(wet);
        let tk = if self.set.katz_scale { self.katz_of_lane(t, x) } else { t };
        let f = if p < self.set.p_deep_gpa { melt::rise(tk, x, self.set.m_cpx, self.set.p_deep_gpa, p.max(1e-3), self.set.dp_gpa).top().f } else { 0.0 };
        self.f_memo.insert((ti, pi, wet), f);
        f
    }

    /// The lid over a cell's parcel now: its plate's base, m.
    pub fn lid_m(&self, g: &Globe, c: usize) -> (f64, bool) {
        let q = &g.parcels[g.owner[c] as usize];
        match q.kind {
            Kind::Ocean => {
                let age_s = ((g.now - q.born).max(0.0)) * MYR_S;
                ((self.set.lid_factor * (self.set.lid_kappa * age_s).sqrt()).min(self.set.plate_m), false)
            }
            Kind::Continent => (self.set.cont_lid_m / q.beta.max(1.0), true),
        }
    }

    /// The mean F of plume mantle at `t_p` (C) ponded in a layer `layer_m` thick under a lid `lid_m` deep: each of
    /// `layer_parts` parts rises to its own top.
    pub fn f_layer(&mut self, t_p: f64, lid_m: f64, layer_m: f64) -> f64 {
        let n = self.set.layer_parts.max(1);
        let mut s = 0.0;
        for k in 0..n {
            let z = lid_m + layer_m * (k as f64 + 0.5) / n as f64;
            let p = RHO_M * self.set.gravity * z * 1.0e-9;
            s += self.f_top(t_p, p);
        }
        s / n as f64
    }

    /// The time a head of radius `a` (m) and excess `dt` (K, at the bottom) takes to rise to the top, Myr.
    pub fn rise_myr(&self, a: f64, dt: f64, depth_m: f64) -> f64 {
        let s = &self.set;
        let share = depth_m / s.depth_cmb_m;
        let lower = (s.depth_cmb_m - s.depth_660_m) * share;
        let upper = s.depth_660_m * share;
        // TS02 eq. 6.242: U = a^2 g rho alpha dT / (3 mu) (a fluid sphere far less viscous than the mantle)
        let u = |rho: f64, alpha: f64, eta: f64, g: f64| rho * alpha * dt * g * a * a / (3.0 * eta);
        let ul = u(s.rho_lower, s.alpha_lower, s.eta_lower, s.g_base * s.gravity / 9.80665);
        let uu = u(RHO_M, s.alpha_top, s.eta_upper, s.gravity);
        (lower / ul + upper / uu) / MYR_S
    }

    /// The tail's state from the heat its root takes, at the top: (mass flux, excess at the top, B, heat at the top).
    pub fn tail_of(&self, q_base_w: f64, t_p_c: f64, depth_m: f64) -> (f64, f64, f64, f64) {
        self.tail_of_at(q_base_w, t_p_c, depth_m, self.base_mean_k())
    }

    /// `tail_of` for a root whose drained flux carries the mean excess `dt_mean` (K, at the bottom; v4).
    pub fn tail_of_at(&self, q_base_w: f64, t_p_c: f64, depth_m: f64, dt_mean: f64) -> (f64, f64, f64, f64) {
        let s = &self.set;
        let m = q_base_w / (s.cp * dt_mean);
        if !(m > 0.0) {
            return (0.0, 0.0, 0.0, 0.0);
        }
        let adiabat = (t_p_c + 273.15) / s.t_base_k;
        let keep = self.conduit_keeps(m, depth_m);
        if !(keep > 0.0) {
            // a thread that keeps nothing of its excess arrives as ambient mantle (it gave NaN through m / keep before)
            return (m, 0.0, 0.0, 0.0);
        }
        let dt_top = dt_mean * adiabat * keep;
        // v3: the heat the conduit loses warms the ambient mantle into it (Hauri et al. 1994 eq. 4: the mass flux at the top
        // is the base's x dT_base / dT_top): the heat and B stay, the flux grows
        let m = if s.entrain { m / keep } else { m };
        (m, dt_top, m * s.alpha_top * dt_top, m * s.cp_top * dt_top)
    }

    /// The share of its excess a conduit of mass flux `m` (kg/s, at its base) keeps over the mantle's depth: exp(-z / L),
    /// L = M / (2 pi rho kappa Nu) (the module doc). v3: one less it is the entrained share of the flux at the top (Hauri et
    /// al. 1994: "Entrainment = 1 - dT_top / dT_base").
    pub fn conduit_keeps(&self, m: f64, depth_m: f64) -> f64 {
        let s = &self.set;
        let l = m / (2.0 * std::f64::consts::PI * s.rho_lower * s.kappa * s.conduit_nu);
        (-depth_m / l).exp()
    }

    /// v3: the plume's viscosity at a flux-mean excess `dt` (K) over the ambient `t_amb` (C): the upper mantle's, made
    /// hotter by the Arrhenius law (`eta_act_j_mol`; R = 8.3144 J/mol/K, TS02 Table 7.5).
    pub fn eta_plume(&self, t_amb: f64, dt: f64) -> f64 {
        let s = &self.set;
        let (t0, t1) = (t_amb + melt::KELVIN, t_amb + dt + melt::KELVIN);
        s.eta_upper * (s.eta_act_j_mol / 8.3144 * (1.0 / t1 - 1.0 / t0)).exp()
    }

    /// v3: the lubrication pond's thickness near the stem, m: S0 = (Q / sigma)^(1/4), sigma = drho g / (48 eta_p) (Ribe 1996
    /// via Ito et al. 2003 eqs. 3, 5), for a volume flux `q_m3_s` with flux-mean excess `dt` (drho = rho_m alpha dt).
    pub fn lube_pond_m(&self, q_m3_s: f64, dt: f64, eta_p: f64) -> f64 {
        let s = &self.set;
        let drho = RHO_M * s.alpha_top * dt;
        if !(drho > 0.0) || !(q_m3_s > 0.0) {
            return 0.0;
        }
        (48.0 * eta_p * q_m3_s / (drho * s.gravity)).powf(0.25)
    }

    /// The swell over a tail of buoyancy flux `b` (kg/s) on a plate moving at `v_mm_yr`: (width, height), m.
    pub fn swell(&self, b: f64, v_mm_yr: f64) -> (f64, f64) {
        let s = &self.set;
        // judgment (v1): a plate slower than 5 mm/yr is taken at 5 (the section B / v grows without bound over a still plate)
        let mut v = v_mm_yr.max(5.0);
        if s.swell_support {
            // v2: the pond moves at `pond_speed_share` of the plate; below the speed v_min at which a Gaussian swell of
            // half-width W/2 carried off at v holds Hoggard et al.'s steady volume B tau / drho (v = (W/2) sqrt(pi) / tau,
            // with W(v) as below: DERIVED), the swell is the still one
            v *= s.pond_speed_share;
            let tau = s.swell_tau_myr * MYR_S;
            let k = s.swell_width_ref_m * 0.5 * std::f64::consts::PI.sqrt() / tau;
            let v_min_mm_yr = (k * k * (b / s.swell_ref_b) * s.swell_ref_v_mm_yr * 1.0e-3 / YEAR_S).cbrt() * 1.0e3 * YEAR_S;
            v = v.max(v_min_mm_yr);
        }
        let w = s.swell_width_ref_m * ((b / s.swell_ref_b) / (v / s.swell_ref_v_mm_yr)).sqrt();
        let h = b / ((RHO_M - RHO_W) * w * v * 1.0e-3 / YEAR_S);
        (w, h)
    }

    /// v5 (2) / v9 (2): whether a plume of `class` has a head no bigger than its stem (the anchored plume; the thermal one too
    /// without `rt_head`).
    pub fn small_head(&self, class: u8) -> bool {
        self.set.plume_classes && class != 1 && !(self.set.rt_head && class == 0)
    }

    /// v9 (3): the core's heat flux into each cell, W/m2, for a step of `dt_s` s at the mean `q_mean` (W/m2): each cell's
    /// share goes as the conductance of what lies on it, the pool (thickness / `k_base`) in series with the boundary layer's
    /// conductive thickness over the step (an erfc layer of thickness d = 2.32 sqrt(kappa t) takes rho c_p dT 2 sqrt(kappa /
    /// pi) (sqrt(t + dt) - sqrt(t)) in dt: the thickness that conducts that much at the step's dT is sqrt(pi kappa) dt / (2
    /// (sqrt(t + dt) - sqrt(t))): DERIVED), the total the core's (`q_cmb_w`).
    pub fn lateral_q(&self, q_mean: f64, dt_s: f64) -> Vec<f64> {
        let s = &self.set;
        let n = self.heat.len();
        let k_layer = s.kappa * s.rho_base * s.cp;
        let res: Vec<f64> = (0..n)
            .map(|c| {
                let d = self.delta_m(c).max(0.0);
                let t = (d / ERFC).powi(2) / s.kappa;
                let deff = (std::f64::consts::PI * s.kappa).sqrt() * dt_s / (2.0 * ((t + dt_s).sqrt() - t.sqrt()));
                let pool = if s.dense_layer { self.dense_m[c] / s.k_base } else { 0.0 };
                pool + deff / k_layer
            })
            .collect();
        let area: f64 = self.cell_m2.iter().sum();
        let cond: f64 = (0..n).map(|c| self.cell_m2[c] / res[c]).sum();
        let scale = q_mean * area / cond;
        res.iter().map(|r| scale / r).collect()
    }

    /// One step of `dt` Myr after the globe's.
    pub fn step(&mut self, g: &mut Globe, dt: f64) {
        let dt_s = dt * MYR_S;
        let n = g.grid.centre.len();
        let now = g.now;
        // 1. Slabs: every oceanic parcel that left the globe this step goes down where it was.
        let standing: HashSet<u32> = g.parcels.iter().map(|q| q.id).collect();
        let mut gone: Vec<(u32, u32, f64, f64)> = self.ocean_was.iter().filter(|(id, _)| !standing.contains(id)).map(|(&id, &(c, v, kg))| (id, c, v, kg)).collect();
        gone.sort_by(|a, b| a.0.cmp(&b.0));
        for &(id, c, v, kg) in &gone {
            self.slabs.push_back((now + self.sink_myr, c, v, kg));
            if let Some(v) = self.floor_m3.remove(&id) {
                self.floor_down_m3 += i128::from(v);
            }
        }
        self.ocean_was = Plumes::ocean_now(g, &self.set);
        // 2. Slabs landing sweep the layer off their cell to its neighbours; one on a root cuts its plume (and sweeps back
        //    into the layer a head still growing there, v2).
        let mut land: Vec<u32> = Vec::new();
        let mut crust_at: BTreeMap<u32, f64> = BTreeMap::new();
        while let Some(&(t, c, v, _)) = self.slabs.front() {
            if t > now + 1e-9 {
                break;
            }
            land.push(c);
            *crust_at.entry(c).or_insert(0.0) += v;
            self.slabs.pop_front();
        }
        land.sort();
        land.dedup();
        for &c in &land {
            let ci = c as usize;
            let c = ci;
            let e = self.heat[c] * self.cell_m2[c];
            self.heat[c] = 0.0;
            let nb = &g.grid.near[c];
            let tot: f64 = nb.iter().map(|&k| self.cell_m2[k as usize]).sum();
            for &k in nb {
                self.heat[k as usize] += e / tot;
            }
            if self.set.dense_layer {
                // v4: the slab's segregated crust (mass kept, at the bottom's density) and the pool it lands on are pushed
                // aside with the layer's heat
                let laid = crust_at.get(&(ci as u32)).copied().unwrap_or(0.0) * self.set.crust_segregates * super::chem::ridge::RHO_CRUST / self.set.rho_crust_cmb;
                self.dense_in_m3 += laid;
                let v = self.dense_m[c] * self.cell_m2[c] + laid;
                self.dense_m[c] = 0.0;
                for &k in nb {
                    self.dense_m[k as usize] += v / tot;
                }
            }
            self.swept += 1;
            for k in 0..self.plumes.len() {
                if self.plumes[k].died.is_none() && self.plumes[k].root as usize == c && self.set.slab_pushes_root {
                    // v2: the root moves to its hottest neighbour still in its catchment, if it has one
                    let next = g.grid.near[c].iter().map(|&x| x as usize).filter(|&x| self.owner[x] == k as u32 && !land.contains(&(x as u32))).max_by(|&a, &b| self.heat[a].total_cmp(&self.heat[b]).then(b.cmp(&a)));
                    if let Some(x) = next {
                        self.plumes[k].root = x as u32;
                        self.plumes[k].p = g.grid.centre[x];
                        self.roots_pushed += 1;
                        continue;
                    }
                }
                if self.plumes[k].died.is_none() && self.plumes[k].root as usize == c {
                    self.plumes[k].died = Some(now);
                    // v5 (1): its swell stays on the parcels it stood under and fades with them
                    if let Some(pc) = self.plumes[k].pancake.take() {
                        let (top, r) = (self.plumes[k].top, g.facts.radius_m);
                        for q in &g.parcels {
                            let v = pc.at(q.p, top, r);
                            if v > 1.0e-3 {
                                let e = self.fossil.entry(q.id).or_insert(0.0);
                                *e = (e.powi(4) + v.powi(4)).powf(0.25);
                            }
                        }
                    }
                    let owned: Vec<usize> = self.plumes[k].catchment.iter().map(|&cc| cc as usize).filter(|&cc| self.owner[cc] == k as u32).collect();
                    if self.set.head_grows && self.plumes[k].separated.is_none() {
                        // the head never left: its heat goes back into the layer it came from, evenly per area
                        let e = self.plumes[k].head_j;
                        let area: f64 = owned.iter().map(|&cc| self.cell_m2[cc]).sum();
                        if e > 0.0 && area > 0.0 {
                            for &cc in &owned {
                                self.heat[cc] += e / area;
                            }
                            self.heads_j -= e;
                        } else if e > 0.0 {
                            self.heat[c] += e / self.cell_m2[c];
                            self.heads_j -= e;
                        }
                        self.plumes[k].head_j = 0.0;
                        self.plumes[k].head_kg = 0.0;
                        self.plumes[k].head_melt_m3 = 0.0;
                        self.swept_heads += 1;
                    }
                    for cc in owned {
                        self.owner[cc] = u32::MAX;
                    }
                }
            }
        }
        // 3. The core heats the layer.
        let q = self.q_cmb_w(g) / self.cell_m2.iter().sum::<f64>();
        let qv: Vec<f64> = if self.set.cmb_lateral {
            // v9 (3): the core's heat goes where what lies on the bottom conducts it
            let qv = self.lateral_q(q, dt_s);
            let mut added = 0.0;
            for c in 0..n {
                self.heat[c] += qv[c] * dt_s;
                added += qv[c] * dt_s * self.cell_m2[c];
            }
            self.cmb_j += added;
            qv
        } else {
            for h in self.heat.iter_mut() {
                *h += q * dt_s;
            }
            self.cmb_j += q * dt_s * self.cell_m2.iter().sum::<f64>();
            vec![q; n]
        };
        self.cmb_q.clone_from(&qv);
        // 4. Each plume's catchment drains into its root: a cell r from the root in tau_c (r / R)^2 (judgment: the
        //    scaling of the catchment's radius, cell by cell; the root's own cell in a tenth of tau_c). v2: until its head
        //    reaches the top what drains feeds the head.
        let base_mean = self.base_mean_k();
        for k in 0..self.plumes.len() {
            if self.plumes[k].died.is_some() {
                continue;
            }
            let root = g.grid.centre[self.plumes[k].root as usize];
            let mut took = 0.0;
            let (mut wdt, mut wh) = (0.0, 0.0);
            for &c in &self.plumes[k].catchment {
                let c = c as usize;
                if self.owner[c] != k as u32 {
                    continue;
                }
                let r = angle(root, g.grid.centre[c]) / self.catch_rad;
                let tau = self.tau_c_myr * (r * r).max(0.1);
                let d = self.heat[c] * (1.0 - (-dt / tau).exp());
                self.heat[c] -= d;
                took += d * self.cell_m2[c];
                if self.set.dense_layer {
                    wdt += d * self.cell_m2[c] * self.layer_dt_k(c, qv[c]);
                    wh += d * self.cell_m2[c] * self.dense_m[c];
                }
            }
            if self.set.dense_layer && took > 0.0 {
                // v4: what rises carries Farnetani's share of the layer's step above the pool, weighted by what each cell gives
                self.plumes[k].base_k = self.set.thermal_share * wdt / took;
                if self.set.plume_classes && self.set.anchored_root_dt && self.plumes[k].class == 2 {
                    let rc = self.plumes[k].root as usize;
                    self.plumes[k].base_k = self.set.thermal_share * self.layer_dt_k(rc, qv[rc]);
                }
                self.plumes[k].now.dense_m = wh / took;
            }
            let base_k = if self.set.dense_layer { self.plumes[k].base_k.max(1.0) } else { base_mean };
            // v5 (2): a head no bigger than its stem stops growing when it leaves; what drains after goes up the conduit
            let capped = self.small_head(self.plumes[k].class) && self.plumes[k].separated.is_some();
            if self.set.head_grows && self.plumes[k].arrives > now + 1e-9 && !capped {
                // v5 (2): a head no bigger than its stem takes only what fills it to its cap; the rest goes up the conduit
                let mut to_head = took;
                if self.small_head(self.plumes[k].class) {
                    let cap = self.set.rho_base * 4.0 / 3.0 * std::f64::consts::PI * self.set.small_head_m.powi(3);
                    let room = ((cap - self.plumes[k].head_kg) * self.set.cp * base_k).max(0.0);
                    to_head = took.min(room);
                    self.plumes[k].tail_j += took - to_head;
                    self.tails_j += took - to_head;
                }
                self.plumes[k].head_j += to_head;
                if base_k > 0.0 {
                    self.plumes[k].head_kg += to_head / (self.set.cp * base_k);
                }
                self.heads_j += to_head;
            } else {
                self.plumes[k].tail_j += took;
                self.tails_j += took;
            }
            self.plumes[k].now.q_base_w = took / dt_s;
        }
        let t_p = self.t_p_c(g);
        let depth = g.facts.radius_m - self.r_cmb_m;
        // 4b. v2: a head still at its root leaves when its Stokes rise outruns its growth; a head on its way rises.
        if self.set.head_grows {
            let s = &self.set;
            let g_low = s.g_base * s.gravity / 9.80665;
            for k in 0..self.plumes.len() {
                let pk = &self.plumes[k];
                if pk.arrives <= now + 1e-9 || pk.head_kg <= 0.0 {
                    continue;
                }
                match pk.separated {
                    None => {
                        if pk.died.is_some() {
                            continue;
                        }
                        let a = (3.0 * pk.head_kg / s.rho_base / (4.0 * std::f64::consts::PI)).cbrt();
                        let bm = if s.dense_layer { pk.base_k.max(1.0) } else { base_mean };
                        // v9 (1): the head rises on its thermal excess less its compositional one; at or under zero it stays
                        let bn = if s.head_buoyancy { bm - pk.chem_k } else { bm };
                        if s.head_buoyancy && bn <= 0.0 {
                            continue;
                        }
                        let qv = pk.now.q_base_w / (s.cp * bm) / s.rho_base;
                        let u = s.rho_lower * s.alpha_lower * bn * g_low * a * a / (3.0 * s.eta_lower);
                        let grow = qv / (4.0 * std::f64::consts::PI * a * a);
                        // v5 (2): a head no bigger than its stem leaves at that size
                        let cap = self.small_head(pk.class) && pk.head_kg >= (1.0 - 1e-9) * s.rho_base * 4.0 / 3.0 * std::f64::consts::PI * s.small_head_m.powi(3);
                        // v9 (2): a head that is the layer's instability leaves as soon as it can rise
                        if u >= grow || cap || pk.rt {
                            self.plumes[k].separated = Some(now);
                        }
                    }
                    Some(_) => {
                        if self.set.head_cools {
                            // v9 (1): the head's excess diffuses into the mantle round it as it rises
                            let a = (3.0 * pk.head_kg / s.rho_base / (4.0 * std::f64::consts::PI)).cbrt();
                            let tau = a * a / (std::f64::consts::PI * std::f64::consts::PI * s.kappa);
                            let lost = self.plumes[k].head_j * (1.0 - (-dt_s / tau).exp());
                            self.plumes[k].head_j -= lost;
                            self.heads_cooled_j += lost;
                        }
                        let pk = &self.plumes[k];
                        let mut u = if self.set.head_buoyancy {
                            // v9 (1): its own net excess (thermal less compositional); none: it stalls where it is
                            let dt_h = if self.set.dense_layer { pk.head_j / (pk.head_kg * self.set.cp) } else { base_mean };
                            let net = dt_h - pk.chem_k;
                            if net > 0.0 { self.head_speed_at(pk.head_kg, pk.risen_m, depth, t_p, net) } else { 0.0 }
                        } else if self.set.dense_layer {
                            self.head_speed_at(pk.head_kg, pk.risen_m, depth, t_p, pk.head_j / (pk.head_kg * self.set.cp))
                        } else {
                            self.head_speed(pk.head_kg, pk.risen_m, depth, t_p)
                        };
                        if self.small_head(pk.class) {
                            // v5 (2): a plume with no big head comes up as its conduit does (judgment: at Steinberger & Antretter
                            // 2006's conduit rising speeds, `rise_lower_m_yr` / `rise_upper_m_yr`, if its small head is slower)
                            let lower = (s.depth_cmb_m - s.depth_660_m) * depth / s.depth_cmb_m;
                            let c = if pk.risen_m < lower { s.rise_lower_m_yr } else { s.rise_upper_m_yr };
                            // v9 (1): those speeds are of conduits `conduit_ref_dt_k` warm at their base; the rising speed goes
                            // as the conduit's density contrast (Steinberger & O'Connell 1998)
                            let share = if self.set.head_buoyancy {
                                let dt_h = if self.set.dense_layer { pk.head_j / (pk.head_kg * self.set.cp) } else { base_mean };
                                ((dt_h - pk.chem_k) / s.conduit_ref_dt_k).max(0.0)
                            } else {
                                1.0
                            };
                            u = u.max(c / YEAR_S * share);
                        }
                        let risen = pk.risen_m + u * dt_s;
                        self.plumes[k].risen_m = risen.min(depth);
                        if risen >= depth {
                            self.plumes[k].arrives = now;
                        }
                    }
                }
            }
        }
        // 5. Births: the layer past critical outside every catchment, the most heat first.
        let mut ready: Vec<usize> = (0..n).filter(|&c| self.owner[c] == u32::MAX && self.heat[c] >= self.heat_c).collect();
        ready.sort_by(|&a, &b| self.heat[b].total_cmp(&self.heat[a]).then(a.cmp(&b)));
        for c in ready {
            if self.owner[c] != u32::MAX {
                continue;
            }
            let k = self.plumes.len() as u32;
            let root = g.grid.centre[c];
            let mut catchment: Vec<u32> = (0..n as u32).filter(|&cc| self.owner[cc as usize] == u32::MAX && angle(root, g.grid.centre[cc as usize]) <= self.catch_rad).collect();
            if catchment.is_empty() {
                catchment.push(c as u32);
            }
            // v4 (2): a conduit dead less than its fading time within reach is re-tapped: the new root drains up it, no head
            let fade_myr = self.set.conduit_a_m * self.set.conduit_a_m / (4.0 * self.set.kappa) / MYR_S;
            let old = if self.set.retap {
                self.plumes
                    .iter()
                    .filter(|p| p.died.is_some_and(|d| now - d < fade_myr) && p.arrives <= now + 1e-9)
                    .map(|p| (angle(root, p.p), p.id, p.died.unwrap_or(now)))
                    // within the dead conduit's thermal radius as diffusion has spread it, a(t)^2 = a^2 + 4 kappa t (DERIVED)
                    // judgment: or within the root's own cell (at this grid's spacing a root in the dead conduit's cell is that conduit)
                    .filter(|&(d, _, died)| {
                        let a = (self.set.conduit_a_m * self.set.conduit_a_m + 4.0 * self.set.kappa * (now - died) * MYR_S).sqrt();
                        d * self.r_cmb_m <= a.max((self.cell_m2[c] / std::f64::consts::PI).sqrt())
                    })
                    .map(|(d, id, _)| (d, id))
                    .min_by(|a, b| a.0.total_cmp(&b.0).then(a.1.cmp(&b.1)))
                    .map(|x| x.1)
            } else {
                None
            };
            // v5 (2): the root's buoyancy ratio (Davaille et al. 2005): the pool's chemical contrast, mixed through the layer
            // that rises where the pool is thinner than it, over the layer's thermal contrast
            let (class, b_root) = if self.set.plume_classes {
                let b = self.set.pool_drho_share * (self.dense_m[c] / self.delta_c).min(1.0) / (self.set.alpha_base * self.set.dt_cmb_k);
                (if b < self.set.b_thermal { 0 } else if b < self.set.b_anchored { 1 } else { 2 }, b)
            } else {
                (1, 0.0)
            };
            // v9 (2): a whole-layer head is the layer within half the Rayleigh-Taylor wavelength of its root
            let rt = self.set.rt_head && self.set.head_grows && old.is_none() && !self.small_head(class);
            let rt_rad = 0.5 * self.set.rt_lambda_share * self.delta_c / self.r_cmb_m;
            let mut e = 0.0;
            let (mut wdt, mut wh, mut we) = (0.0, 0.0, 0.0);
            for &cc in &catchment {
                let ci = cc as usize;
                // v11: the share of the cell the whole-layer patch covers (1 inside it and 0 outside it, as v9 took it, without
                // `rt_area_weighted`)
                let cover = if !rt {
                    0.0
                } else if self.set.rt_area_weighted {
                    disc_share(angle(root, g.grid.centre[ci]) * self.r_cmb_m, rt_rad * self.r_cmb_m, (self.cell_m2[ci] / std::f64::consts::PI).sqrt())
                } else if angle(root, g.grid.centre[ci]) <= rt_rad {
                    1.0
                } else {
                    0.0
                };
                if !self.set.head_grows {
                    e += self.heat[ci] * self.cell_m2[ci];
                    self.heat[ci] = 0.0;
                } else if (self.set.head_patch && old.is_none() && self.heat[ci] >= self.heat_c) || cover > 0.0 {
                    // v4 (2): the head is the catchment's layer already past critical when it goes
                    let take = if self.set.head_patch && old.is_none() && self.heat[ci] >= self.heat_c { 1.0 } else { cover };
                    let x = self.heat[ci] * self.cell_m2[ci] * take;
                    e += x;
                    self.heat[ci] *= 1.0 - take;
                    if self.set.dense_layer {
                        wdt += x * self.layer_dt_k(ci, qv[ci]);
                        wh += x * self.dense_m[ci];
                        we += x;
                    }
                }
                if self.set.dense_layer && we == 0.0 && ci == c {
                    // the root's own step until a patch is taken
                    wdt = self.layer_dt_k(ci, qv[ci]);
                    wh = self.dense_m[ci];
                }
                self.owner[ci] = k;
            }
            let base_k = if self.set.dense_layer { self.set.thermal_share * if we > 0.0 { wdt / we } else { wdt } } else { base_mean };
            self.heads_j += e;
            let kg = e / (self.set.cp * base_k.max(1.0));
            let a = (3.0 * kg / self.set.rho_base / (4.0 * std::f64::consts::PI)).cbrt();
            let arrives = if old.is_some() { now } else if self.set.head_grows { f64::INFINITY } else { now + self.rise_myr(a, base_mean, depth) };
            let head_dt = base_k * (t_p + 273.15) / self.set.t_base_k;
            let top = match old {
                Some(o) => self.plumes[o as usize].top,
                None => root,
            };
            let conduit = match old {
                Some(o) => self.plumes[o as usize].conduit.clone(),
                None => Vec::new(),
            };
            if old.is_some() {
                self.retaps += 1;
            }
            let mut tail = Tail::default();
            tail.dense_m = if self.set.dense_layer { if we > 0.0 { wh / we } else { wh } } else { 0.0 };
            // v9 (1): the head's compositional excess: the pool mixed through a whole layer (B times the layer's step); an
            // anchored head is the layer above the pool (judgment: its dragged filament not counted)
            let chem_k = if self.set.head_buoyancy && class != 2 { b_root * self.set.dt_cmb_k } else { 0.0 };
            self.births_by_class[class as usize] += 1;
            self.plumes.push(Plume {
                id: k,
                root: c as u32,
                p: root,
                born: now,
                arrives,
                died: None,
                head_j: e,
                head_kg: kg,
                head_r_m: a,
                head_dt_k: head_dt,
                head_melt_m3: if old.is_some() { 0.0 } else { -1.0 },
                catchment,
                now: tail,
                volcanoes: Vec::new(),
                tail_j: 0.0,
                separated: if old.is_some() || !self.set.head_grows { Some(now) } else { None },
                risen_m: if old.is_some() { depth } else { 0.0 },
                top,
                base_k,
                retap_of: old,
                conduit,
                class,
                b_root,
                pancake: None,
                chem_k,
                rt,
            });
        }
        // 6. At the top: heads arrive as flood basalts; tails melt under the plate over them.
        for k in 0..self.plumes.len() {
            if self.plumes[k].arrives > now + 1e-9 {
                continue;
            }
            if self.plumes[k].head_melt_m3 < 0.0 {
                self.head_arrives(g, k);
            }
            if self.plumes[k].died.is_some() {
                self.plumes[k].now = Tail::default();
                continue;
            }
            self.tail_melts(g, k, dt);
        }
        // 7. v2: the hot spots drift in the mantle wind.
        if self.set.flow_drift {
            self.flow_drift(g, dt);
        } else if self.set.drift {
            self.drift(g, dt);
        }
        // 7b. v7 (4): the flow sweeps the pool (and, with `pool_sweep_heat`, the layer's heat) along the bottom.
        if self.set.pool_sweep && self.set.dense_layer && self.flow.is_some() {
            self.sweep_pool(g, dt);
        }
        // 8. v2: the swells stand on the globe.
        if self.set.swell_support {
            self.support_swells(g, dt);
        }
        if self.set.write_crust || self.set.swell_support {
            g.sea_m = g.solve_sea();
        }
    }

    /// v4 (3): the conduits in the mantle's flow. The flow is refreshed every `flow::EVERY_MYR` from the plates' motion and
    /// the slabs in the mantle (each where its parcel went down, at the depth its sinking has reached). Each conduit point
    /// above the root moves with the flow at its depth, and the conduit rises through the mantle at the flow's radial speed
    /// plus its own buoyant speed (`conduit_rise_m_yr`), carrying the shape below it up; the hot spot is its top point.
    fn flow_drift(&mut self, g: &Globe, dt: f64) {
        let r = g.facts.radius_m;
        let depth = r - self.r_cmb_m;
        if self.flow.is_none() {
            let s = &self.set;
            let r660 = r - s.depth_660_m * depth / s.depth_cmb_m;
            let _ = r660;
            let layers: Vec<(f64, f64)> = s.flow_eta.iter().map(|&(d, e)| (r - d * depth / s.depth_cmb_m, e)).collect();
            self.flow = Some(flow::Flow::new(self.r_cmb_m, r, &layers, s.gravity));
        }
        let now = g.now;
        let stale = self.flow.as_ref().is_some_and(|f| now - f.at >= flow::EVERY_MYR - 1e-9);
        if stale {
            let vel = flow::plate_vel(g);
            let slabs: Vec<(V3, f64, f64)> = self
                .slabs
                .iter()
                .map(|&(t, c, _, kg)| {
                    let frac = (1.0 - (t - now) / self.sink_myr).clamp(0.0, 1.0);
                    (g.grid.centre[c as usize], r - frac * depth, kg)
                })
                .collect();
            let f = self.flow.as_mut().unwrap();
            f.set_plates(&g.grid.centre, &g.grid.sr, &vel);
            f.set_slabs(&slabs);
            f.combine();
            f.at = now;
        }
        let f = self.flow.as_ref().unwrap();
        let n = flow::LEVELS;
        let lean = self.set.lean_max * depth / r;
        let years = dt * 1.0e6;
        for k in 0..self.plumes.len() {
            if self.plumes[k].died.is_some() {
                continue;
            }
            if self.plumes[k].conduit.len() != n {
                self.plumes[k].conduit = vec![self.plumes[k].p; n];
            }
            let rise = self.conduit_rise_m_yr(k);
            let old = self.plumes[k].conduit.clone();
            let mut new = old.clone();
            let dr = depth / (n - 1) as f64;
            // the base moves with the flow along the bottom (Steinberger & O'Connell 1998 sec. 2.3; Konrad et al. 2018 "rooted,
            // but not anchored"): the root follows it
            if self.set.base_moves {
                let (vh, _) = f.at(old[0], self.r_cmb_m);
                let d = (vh[0] * vh[0] + vh[1] * vh[1] + vh[2] * vh[2]).sqrt() * years;
                if d > 0.0 {
                    let ax = globe::norm(globe::cross(old[0], [vh[0], vh[1], vh[2]]));
                    new[0] = globe::rotate(old[0], ax, d / r);
                }
            }
            for i in 1..n {
                let ri = self.r_cmb_m + dr * i as f64;
                let (vh, ur) = f.at(old[i], ri);
                // the flow: a tangent displacement (m) turned into a rotation
                let d = (vh[0] * vh[0] + vh[1] * vh[1] + vh[2] * vh[2]).sqrt() * years;
                let mut x = old[i];
                if d > 0.0 {
                    let ax = globe::norm(globe::cross(x, [vh[0], vh[1], vh[2]]));
                    x = globe::rotate(x, ax, d / r);
                }
                // the rise: the shape below comes up by (rise + u_r) dt
                let up = ((rise[i] + ur) * years / dr).clamp(0.0, 1.0);
                if up > 0.0 {
                    let below = new[i - 1];
                    let a = angle(x, below);
                    if a > 0.0 {
                        let ax = globe::norm(globe::cross(x, below));
                        x = globe::rotate(x, ax, a * up);
                    }
                }
                new[i] = x;
            }
            let root = new[0];
            self.plumes[k].p = root;
            self.plumes[k].root = g.grid.cell_of(root) as u32;
            let top = new[n - 1];
            let off = angle(root, top);
            if off > lean && off > 0.0 {
                let ax = globe::norm(globe::cross(root, top));
                new[n - 1] = globe::rotate(root, ax, lean);
            }
            self.plumes[k].conduit = new;
            if self.plumes[k].arrives <= now + 1e-9 {
                self.plumes[k].top = self.plumes[k].conduit[n - 1];
            }
        }
    }

    /// v7 (4): THE FLOW SWEEPS THE POOL. The flow's horizontal velocity at the bottom (`flow::Flow::at` at the core's
    /// radius: its free-slipping base, where what the slabs push down spreads out) is taken per cell whenever the flow is
    /// refreshed. Each step every cell's pool moves with it, first-order upwind (donor cell) to its edge neighbours (the
    /// share the displacement's component toward each over the distance to it; judgment: the scheme, the edge neighbours
    /// those within 1.25 of a cell's nearest), and spreads as a viscous gravity current under its own excess weight
    /// (Huppert 1982's lubrication flux, drho g h^3 / (3 eta) grad h across each edge, h the edge's mean; drho the pool's
    /// `pool_drho_share` of `rho_base`, eta the deepest layer of `flow_eta`; judgment: the overlying mantle's drag as the
    /// no-slip side, the pool's heat ignored), in as many sub-steps as keep each cell's outflow under half its pool. Every
    /// move takes volume from one cell and gives the same to another: the pool's book is unchanged. With
    /// `pool_sweep_heat` the layer's heat (J/m2) is carried by the same upwind moves.
    fn sweep_pool(&mut self, g: &Globe, dt: f64) {
        let n = g.grid.centre.len();
        if self.edges.len() != n {
            let r = self.r_cmb_m;
            // the cells sharing an edge: the four nearest of the eight round a cell (a quadrilateral's sides a, b are each
            // nearer than its diagonals' sqrt(a^2 + b^2)), made symmetric (a cell is its neighbour's neighbour)
            let mut nb: Vec<Vec<u32>> = (0..n)
                .map(|c| {
                    let p = g.grid.centre[c];
                    let mut ds: Vec<(u32, f64)> = g.grid.near[c].iter().map(|&k| (k, angle(p, g.grid.centre[k as usize]))).collect();
                    ds.sort_by(|a, b| a.1.total_cmp(&b.1).then(a.0.cmp(&b.0)));
                    ds.iter().take(4).map(|x| x.0).collect()
                })
                .collect();
            for c in 0..n {
                for j in 0..nb[c].len() {
                    let k = nb[c][j] as usize;
                    if !nb[k].contains(&(c as u32)) {
                        nb[k].push(c as u32);
                    }
                }
            }
            self.edges = (0..n)
                .map(|c| {
                    let p = g.grid.centre[c];
                    nb[c]
                        .iter()
                        .map(|&k| {
                            let q = g.grid.centre[k as usize];
                            // the unit tangent at p toward q
                            let d = globe::dot(p, q);
                            let t = globe::norm([q[0] - d * p[0], q[1] - d * p[1], q[2] - d * p[2]]);
                            (k, t, angle(p, q) * r)
                        })
                        .collect()
                })
                .collect();
        }
        let f = self.flow.as_ref().expect("the flow");
        if f.at != self.cmb_vel_at || self.cmb_vel.len() != n {
            let rc = self.r_cmb_m;
            let centre = &g.grid.centre;
            self.cmb_vel = globe::par_map(n, |c| f.at(centre[c], rc).0);
            self.cmb_vel_at = f.at;
        }
        let years = dt * 1.0e6;
        let s = &self.set;
        let drho = s.pool_drho_share * s.rho_base;
        let gb = s.g_base * s.gravity / 9.80665;
        let eta = s.flow_eta.last().map_or(s.eta_lower, |l| l.1);
        let kappa = drho * gb / (3.0 * eta) * YEAR_S; // m^-1 yr^-1 times h^3 grad h -> m2/yr per m of edge
        // the upwind shares per edge (of the cell's pool, per year) and the spreading's largest rate, for the sub-steps
        let shares: Vec<Vec<f64>> = (0..n)
            .map(|c| {
                let v = self.cmb_vel[c];
                self.edges[c].iter().map(|&(_, t, l)| (globe::dot(v, t)).max(0.0) / l).collect()
            })
            .collect();
        let adv_max = shares.iter().map(|x| x.iter().sum::<f64>()).fold(0.0, f64::max);
        let hmax = self.dense_m.iter().cloned().fold(0.0, f64::max);
        let lmin = self.edges.iter().flat_map(|e| e.iter().map(|x| x.2)).fold(f64::INFINITY, f64::min);
        // explicit diffusion: per year a cell can lose up to (edges) kappa h^3 / l^2 of its thickness
        let dif_max = 8.0 * kappa * hmax.powi(3) / (lmin * lmin);
        let nsub = (((adv_max + dif_max) * years / 0.5).ceil() as usize).clamp(1, 10_000);
        let dy = years / nsub as f64;
        let area = &self.cell_m2;
        for _ in 0..nsub {
            let mut dv = vec![0.0f64; n];
            let mut dh = vec![0.0f64; n];
            for c in 0..n {
                let vol = self.dense_m[c] * area[c];
                let heat = self.heat[c] * area[c];
                let mut out = 0.0;
                let mut outs: Vec<(usize, f64, f64)> = Vec::with_capacity(self.edges[c].len());
                for (e, &(k, _, l)) in self.edges[c].iter().enumerate() {
                    let k = k as usize;
                    // carried: the upwind share of the pool
                    let mut m = shares[c][e] * dy * vol;
                    // spread: down the pool's own slope (only from the thicker side, so each edge counts once)
                    let (hc, hk) = (self.dense_m[c], self.dense_m[k]);
                    if hc > hk {
                        let hm = 0.5 * (hc + hk);
                        let face = (area[c].sqrt() + area[k].sqrt()) * 0.5;
                        m += kappa * hm * hm * hm * (hc - hk) / l * face * dy;
                    }
                    out += m;
                    outs.push((k, m, shares[c][e] * dy));
                }
                // never more than the cell holds
                let scale = if out > vol && out > 0.0 { vol / out } else { 1.0 };
                for (k, m, sh) in outs {
                    let m = m * scale;
                    dv[c] -= m;
                    dv[k] += m;
                    if self.set.pool_sweep_heat && heat > 0.0 {
                        let hh = sh * heat;
                        dh[c] -= hh;
                        dh[k] += hh;
                    }
                }
            }
            for c in 0..n {
                self.dense_m[c] = ((self.dense_m[c] * area[c] + dv[c]) / area[c]).max(0.0);
                if self.set.pool_sweep_heat {
                    self.heat[c] = ((self.heat[c] * area[c] + dh[c]) / area[c]).max(0.0);
                }
            }
            self.pool_moved_m3 += dv.iter().filter(|x| **x > 0.0).sum::<f64>();
        }
    }

    /// v4 (3): the conduit's buoyant rise through the ambient mantle at each of its points, m/yr (index as the conduit's).
    /// Steinberger & O'Connell 1998 sec. 2.3: the rising speed goes inversely as the surrounding mantle's viscosity, "u0= 2.2
    /// cm yr-1 for eta0= 10^21 Pa s" (`conduit_u0_m_yr`); the upper mantle's above the 660, the lower's below.
    fn conduit_rise_m_yr(&self, k: usize) -> Vec<f64> {
        let _ = k;
        let s = &self.set;
        let n = flow::LEVELS;
        let depth = self.depth_m.max(1.0);
        (0..n)
            .map(|i| {
                let z = depth * (1.0 - i as f64 / (n - 1) as f64) * s.depth_cmb_m / depth;
                if s.rise_upper_m_yr > 0.0 {
                    return if z <= s.depth_660_m { s.rise_upper_m_yr } else { s.rise_lower_m_yr };
                }
                let eta = s.flow_eta.iter().find(|l| z <= l.0 + 1.0).or(s.flow_eta.last()).map_or(s.eta_lower, |l| l.1);
                s.conduit_u0_m_yr * 1.0e21 / eta
            })
            .collect()
    }

    /// v2: each living hot spot moves with the wind: `wind_share` of the area-mean plate motion within `wind_radius_rad`,
    /// reversed (the plates' return flow); its top stays within `lean_max` x the mantle's depth of its root.
    fn drift(&mut self, g: &Globe, dt: f64) {
        let n = g.grid.centre.len();
        let vel: Vec<V3> = (0..n).map(|c| g.vel(g.parcels[g.owner[c] as usize].plate, g.grid.centre[c])).collect();
        let cos_r = self.set.wind_radius_rad.cos();
        let depth = g.facts.radius_m - self.r_cmb_m;
        let lean = self.set.lean_max * depth / g.facts.radius_m;
        for k in 0..self.plumes.len() {
            let pk = &self.plumes[k];
            if pk.died.is_some() || pk.arrives > g.now + 1e-9 {
                continue;
            }
            let top = pk.top;
            let (mut m, mut a) = ([0.0f64; 3], 0.0);
            for c in 0..n {
                let x = g.grid.centre[c];
                if x[0] * top[0] + x[1] * top[1] + x[2] * top[2] >= cos_r {
                    let w = g.grid.sr[c];
                    for i in 0..3 {
                        m[i] += w * vel[c][i];
                    }
                    a += w;
                }
            }
            if a <= 0.0 {
                continue;
            }
            // the mean flow, reversed and scaled, in the top's tangent plane (radians per Myr)
            let mut w = [-self.set.wind_share * m[0] / a, -self.set.wind_share * m[1] / a, -self.set.wind_share * m[2] / a];
            let d = w[0] * top[0] + w[1] * top[1] + w[2] * top[2];
            for i in 0..3 {
                w[i] -= d * top[i];
            }
            let moved = globe::norm([top[0] + w[0] * dt, top[1] + w[1] * dt, top[2] + w[2] * dt]);
            let root = pk.p;
            let off = angle(root, moved);
            self.plumes[k].top = if off <= lean || off <= 0.0 {
                moved
            } else {
                // back onto the circle of the largest lean, on the great circle from the root through the moved top
                let ax = globe::norm(globe::cross(root, moved));
                globe::rotate(root, ax, lean)
            };
        }
    }

    /// v2: every standing parcel's support decays over `swell_tau_myr`; around each living tail it is raised to the dome's
    /// (a Gaussian of half-width W/2 about the hot spot, its peak the tail's `swell_m`); the globe's cells take their
    /// parcels' support, in the dry frame.
    fn support_swells(&mut self, g: &mut Globe, dt: f64) {
        if self.set.pancake_swell {
            self.support_pancakes(g, dt);
            return;
        }
        let k_decay = (-dt / self.set.swell_tau_myr).exp();
        let standing: HashSet<u32> = g.parcels.iter().map(|q| q.id).collect();
        self.support.retain(|id, v| {
            *v *= k_decay;
            standing.contains(id) && *v > 1.0e-3
        });
        let r = g.facts.radius_m;
        for pk in &self.plumes {
            if pk.died.is_some() || pk.arrives > g.now + 1e-9 || !(pk.now.swell_m > 0.0) || !(pk.now.swell_w_m > 0.0) {
                continue;
            }
            let s = 0.5 * pk.now.swell_w_m / r;
            let cos3 = (3.0 * s).min(std::f64::consts::PI).cos();
            for q in &g.parcels {
                let c = q.p[0] * pk.top[0] + q.p[1] * pk.top[1] + q.p[2] * pk.top[2];
                if c < cos3 {
                    continue;
                }
                let d = angle(q.p, pk.top) / s;
                let h = pk.now.swell_m * (-d * d).exp();
                let e = self.support.entry(q.id).or_insert(0.0);
                if h > *e {
                    *e = h;
                }
            }
        }
        let dry = (RHO_M - RHO_W) / RHO_M;
        g.support_m = (0..g.grid.centre.len()).map(|c| self.support.get(&g.parcels[g.owner[c] as usize].id).copied().unwrap_or(0.0) * dry).collect();
    }

    /// v5 (1): the swells now: every living tail's flexed pond about its hot spot and the fossil swells of dead plumes on
    /// their parcels (fading over `swell_tau_myr`), overlapping ponds combined as (sum w^4)^(1/4) (DERIVED: the steady
    /// lubrication equation without advection or loss is linear in h^4, so meeting ponds add in h^4, not in h; judgment: so
    /// with them, and for their flexed swells); the globe's cells take them in the dry frame.
    fn support_pancakes(&mut self, g: &mut Globe, dt: f64) {
        let k_decay = (-dt / self.set.swell_tau_myr).exp();
        let standing: HashSet<u32> = g.parcels.iter().map(|q| q.id).collect();
        self.fossil.retain(|id, v| {
            *v *= k_decay;
            standing.contains(id) && *v > 1.0e-3
        });
        let r = g.facts.radius_m;
        let n = g.grid.centre.len();
        let mut live = vec![0.0; n];
        for pk in &self.plumes {
            if pk.died.is_some() || pk.arrives > g.now + 1e-9 {
                continue;
            }
            if let Some(pc) = &pk.pancake {
                for (c, x) in live.iter_mut().enumerate() {
                    let w = pc.at(g.grid.centre[c], pk.top, r).max(0.0);
                    *x += w * w * w * w;
                }
            }
        }
        let fos = |id: u32| self.fossil.get(&id).copied().unwrap_or(0.0).powi(4);
        let total: Vec<f64> = (0..n).map(|c| (live[c] + fos(g.parcels[g.owner[c] as usize].id)).powf(0.25)).collect();
        let mut sup: BTreeMap<u32, f64> = BTreeMap::new();
        for c in 0..n {
            let id = g.parcels[g.owner[c] as usize].id;
            let v = total[c];
            if v > 1.0e-3 {
                let e = sup.entry(id).or_insert(0.0);
                *e = e.max(v);
            }
        }
        for (id, v) in &self.fossil {
            sup.entry(*id).or_insert(*v);
        }
        self.support = sup;
        let dry = (RHO_M - RHO_W) / RHO_M;
        g.support_m = total.iter().map(|v| v * dry).collect();
    }

    fn head_arrives(&mut self, g: &mut Globe, k: usize) {
        let base_mean = self.base_mean_k();
        let t_amb = self.t_p_c(g);
        let pl = &self.plumes[k];
        let (p, kg) = (pl.top, pl.head_kg);
        // v1 kept the head's excess from its birth
        let base = if self.set.dense_layer && kg > 0.0 { pl.head_j / (kg * self.set.cp) } else { base_mean };
        let mean = if self.set.head_grows { base * (t_amb + 273.15) / self.set.t_base_k } else { pl.head_dt_k };
        let r = g.facts.radius_m;
        let v = kg / RHO_M;
        let a_top = (3.0 * v / (4.0 * std::f64::consts::PI)).cbrt();
        let disc = if self.set.head_grows { self.set.flat_ratio * a_top } else { self.set.flat_radius_m };
        let rad = disc / r;
        let mut cells: Vec<usize> = (0..g.grid.centre.len()).filter(|&c| angle(p, g.grid.centre[c]) <= rad).collect();
        if cells.is_empty() {
            cells.push(g.grid.cell_of(p));
        }
        let area: f64 = cells.iter().map(|&c| g.grid.sr[c] * r * r).sum::<f64>().max(1.0);
        let pond = v / area;
        let mut melt = 0.0;
        let mut on_cont = 0.0;
        let mut covered = 0.0;
        let mut laid_on: Vec<u32> = Vec::new();
        for &c in &cells {
            let (lid, cont) = self.lid_m(g, c);
            let ent = if self.set.entrain { self.set.head_entrained } else { 0.0 };
            let (f, _, _, _) = if v > 0.0 { self.f_pond_in(t_amb, mean, lid, pond, ent) } else { (0.0, 0.0, 0.0, 0.0) };
            let a = g.grid.sr[c] * r * r;
            let m3 = v * (a / area) * f;
            if m3 > 0.0 {
                covered += a;
                if cont {
                    on_cont += m3;
                }
                melt += m3;
                self.lay(g, c, m3, None);
                laid_on.push(g.parcels[g.owner[c] as usize].id);
            }
            if self.set.head_warms && v > 0.0 {
                g.mantle_k[c] = g.mantle_k[c].max(mean);
            }
        }
        self.plumes[k].head_melt_m3 = melt;
        self.plumes[k].head_dt_k = mean;
        let (la, lo) = lat_lon(p);
        if melt > 0.0 {
            let axis = self.axis_of(mean);
            self.lips.push(Lip { plume: k as u32, time: g.now, lat_deg: la, lon_deg: lo, m3: melt, area_m2: covered, cont_share: on_cont / melt, head_m3: v, axis_k: axis, disc_m: disc, lip: melt >= self.set.lip_min_m3, parcels: { laid_on.sort(); laid_on.dedup(); laid_on } });
        }
    }

    fn tail_melts(&mut self, g: &mut Globe, k: usize, dt: f64) {
        let depth = g.facts.radius_m - self.r_cmb_m;
        let t_amb = self.t_p_c(g);
        let base = if self.set.dense_layer { self.plumes[k].base_k.max(1.0) } else { self.base_mean_k() };
        let (m, dt_top, b, q_top) = self.tail_of_at(self.plumes[k].now.q_base_w, t_amb, depth, base);
        let p = self.plumes[k].top;
        let c = g.grid.cell_of(p);
        let q = g.parcels[g.owner[c] as usize];
        let v = g.vel(q.plate, p);
        let v_mm_yr = (v[0] * v[0] + v[1] * v[1] + v[2] * v[2]).sqrt() * g.facts.radius_m * 1.0e-3;
        let (lid, cont) = self.lid_m(g, c);
        let axis = self.axis_of(dt_top);
        let mut t = Tail { q_base_w: self.plumes[k].now.q_base_w, m_kg_s: m, dt_top_k: dt_top, t_p_c: t_amb + dt_top, b_kg_s: b, q_top_w: q_top, v_mm_yr, lid_m: lid, on_continent: cont, floor_age_myr: g.now - q.born, axis_k: axis, ..Tail::default() };
        if self.set.dense_layer {
            t.base_k = base;
            t.dense_m = self.plumes[k].now.dense_m;
        }
        let mut sec: Option<(usize, f64)> = None;
        // judgment: a tail that reaches the top less than 1 K warm makes no swell and no melt (the layer M / (rho w v) would
        // grow without bound as its excess goes to zero)
        if b > 0.0 && dt_top >= 1.0 {
            let (w, h) = self.swell(b, v_mm_yr);
            t.swell_w_m = w;
            // v2: the dome's peak: a Gaussian section of half-width W/2 carrying the same section W h (h 2 / sqrt(pi))
            t.swell_m = if self.set.swell_support { h * 2.0 / std::f64::consts::PI.sqrt() } else { h };
            t.layer_m = h * (RHO_M - RHO_W) / (RHO_M * self.set.alpha_top * dt_top);
            // v3: the entrained share (Hauri) melts with the ambient water; the pond is the lubrication current's
            t.entrained = if self.set.entrain { 1.0 - self.conduit_keeps(self.plumes[k].now.q_base_w / (self.set.cp * base), depth) } else { 0.0 };
            t.pond_m = t.layer_m;
            if self.set.lube_pond {
                t.eta_p = self.eta_plume(t_amb, dt_top);
                t.pond_m = self.lube_pond_m(m / RHO_M, dt_top, t.eta_p);
            }
            let (f, share, deep, melt_dt) = self.f_pond_in(t_amb, dt_top, lid, t.pond_m, t.entrained);
            t.f_mean = f;
            t.melt_share = share;
            t.melt_base_m = deep;
            t.melt_dt_k = melt_dt;
            t.melt_tp_katz_c = if f > 0.0 { if self.set.katz_scale { self.katz_of_lane(t_amb + melt_dt, self.set.source_h2o) } else { t_amb + melt_dt } } else { 0.0 };
            t.melt_m3_yr = m / RHO_M * t.f_mean * YEAR_S;
            if self.set.flex_swell || self.set.secondary {
                // v4 (4): the pond's width and its carried section; its buoyancy held up by the plate's flexure
                let (w, far) = self.pond_shape(m / RHO_M, t.pond_m, v_mm_yr);
                t.pond_w_m = w;
                t.pond_far_m = far;
                if self.set.flex_swell {
                    let age = if cont { t.floor_age_myr.max(0.0) } else { t.floor_age_myr.max(0.1) };
                    t.te_m = super::chem::flex::elastic_thickness_m(super::chem::flex::Cooling::GDH1_HALF_SPACE, age);
                    t.swell_m = self.flexed_dome_m(RHO_M * self.set.alpha_top * dt_top * self.set.gravity * t.pond_m, 0.5 * w, t.te_m);
                    t.swell_w_m = w;
                    let u_pond = v_mm_yr.max(5.0) * 1.0e-3 / YEAR_S * self.set.pond_speed_share;
                    t.section_ratio = t.swell_m * 0.5 * w * std::f64::consts::PI.sqrt() / (b / ((RHO_M - RHO_W) * u_pond));
                }
                if self.set.secondary && self.set.residue_secondary {
                    // v7 (2): the residues melt over the arch's crest (`rejuvenation`), laid there downstream
                    if let Some(rj) = self.rejuvenation(&t) {
                        t.sec_f = rj.gain;
                        t.sec_m3_yr = m / RHO_M * rj.gain * YEAR_S;
                        let vn = (v[0] * v[0] + v[1] * v[1] + v[2] * v[2]).sqrt();
                        if t.sec_m3_yr > 0.0 && vn > 0.0 {
                            let ax = globe::norm(globe::cross(p, [v[0] / vn, v[1] / vn, v[2] / vn]));
                            // v8 (3): with `arch_rate` over the rate's centre in the band where the plate rises
                            let x_sec = if self.set.arch_rate { rj.rate_centre_m } else { 0.5 * (rj.zone.0 + rj.zone.1) };
                            let at = globe::rotate(p, ax, x_sec / g.facts.radius_m);
                            sec = Some((g.grid.cell_of(at), t.sec_m3_yr * dt * 1.0e6));
                        } else if t.sec_m3_yr > 0.0 {
                            sec = Some((c, t.sec_m3_yr * dt * 1.0e6));
                        }
                    }
                } else if self.set.secondary && far < t.pond_m {
                    // v4 (5): downstream every ring rises by the pond's thinning, under the plate as it is half the pond's
                    // width on (the lid of that age)
                    let u_plate = v_mm_yr.max(5.0) * 1.0e-3 / YEAR_S;
                    let lid2 = if cont { lid } else { (self.set.lid_factor * (self.set.lid_kappa * ((t.floor_age_myr.max(0.0)) * MYR_S + 0.5 * w / u_plate)).sqrt()).min(self.set.plate_m) };
                    let gain = self.f_rings_gain(t_amb, axis, lid, t.pond_m, lid2, far, t.entrained);
                    t.sec_f = gain;
                    t.sec_m3_yr = m / RHO_M * gain * YEAR_S;
                    // where: half the pond's width downstream along the plate's motion
                    let vn = (v[0] * v[0] + v[1] * v[1] + v[2] * v[2]).sqrt();
                    if t.sec_m3_yr > 0.0 && vn > 0.0 {
                        let ax = globe::norm(globe::cross(p, [v[0] / vn, v[1] / vn, v[2] / vn]));
                        let at = globe::rotate(p, ax, 0.5 * w / g.facts.radius_m);
                        sec = Some((g.grid.cell_of(at), t.sec_m3_yr * dt * 1.0e6));
                    } else if t.sec_m3_yr > 0.0 {
                        sec = Some((c, t.sec_m3_yr * dt * 1.0e6));
                    }
                }
            }
            if self.set.pancake_swell {
                // v5 (1): the swell is the flexed steady pond, refreshed every `pancake_every_myr`
                let now = g.now;
                let fresh = self.plumes[k].pancake.as_ref().is_some_and(|pc| now - pc.at < self.set.pancake_every_myr - 1e-9);
                let age = if cont { t.floor_age_myr.max(0.0) } else { t.floor_age_myr.max(0.1) };
                let te = super::chem::flex::elastic_thickness_m(super::chem::flex::Cooling::GDH1_HALF_SPACE, age).max(1.0);
                t.te_m = te;
                if !fresh {
                    use super::chem::flex;
                    let d_nm = flex::E_PA * te.powi(3) / (12.0 * (1.0 - flex::NU * flex::NU));
                    let kg = (RHO_M - RHO_W) * self.set.gravity;
                    let eta_p = if t.eta_p > 0.0 { t.eta_p } else { self.eta_plume(t_amb, dt_top) };
                    let u = v_mm_yr * 1.0e-3 / YEAR_S * self.set.pond_speed_share;
                    let vn = (v[0] * v[0] + v[1] * v[1] + v[2] * v[2]).sqrt();
                    let dir = if vn > 0.0 { [v[0] / vn, v[1] / vn, v[2] / vn] } else { [0.0; 3] };
                    self.plumes[k].pancake = pancake::Pancake::build(m / RHO_M, RHO_M * self.set.alpha_top * dt_top, eta_p, u, self.set.swell_tau_myr * MYR_S, self.set.gravity, d_nm, kg, p, dir, now);
                }
                if let Some(pc) = &self.plumes[k].pancake {
                    t.swell_m = pc.peak_m;
                    t.swell_w_m = pc.fwhm_m;
                    t.swell_pe = pc.pe;
                    t.swell_r_m = pc.r_m;
                    t.swell_w10_m = pc.w10_m;
                    t.swell_wsine_m = pc.w_sine_m;
                    t.swell_section_m2 = pc.section_m2;
                    t.swell_x_m = pc.x_section_m;
                    t.swell_m3 = pc.volume_m3;
                    let u_pond = v_mm_yr.max(5.0) * 1.0e-3 / YEAR_S * self.set.pond_speed_share;
                    t.section_ratio = pc.section_m2 / (b / ((RHO_M - RHO_W) * u_pond));
                }
            }
        } else if self.set.pancake_swell {
            self.plumes[k].pancake = None;
        }
        self.plumes[k].now = t;
        let m3 = t.melt_m3_yr * dt * 1.0e6;
        if m3 > 0.0 {
            self.lay(g, c, m3, Some(k));
        }
        if let Some((cs, v3)) = sec {
            let cont_s = g.parcels[g.owner[cs] as usize].kind == Kind::Continent;
            self.sec_m3 += v3;
            if cont_s {
                self.cont_sec_m3 += v3;
            }
            self.lay_crust(g, cs, v3);
        }
    }

    /// v4 (4): the pond of a volume flux `q_m3_s` (m3/s) near its stem `s0_m` thick under a plate at `v_mm_yr`: its full
    /// width W = 2.13 (Q/U)^(1/2) Pi_b^0.069, Pi_b = (W0/S0)^4 (Albers & Christensen 2001 via Ito et al. 2003 eqs. 6, 10;
    /// judgment: the ridge-centred law for a plume under a plate), and the peak thickness downstream of a Gaussian section
    /// of half-width W/2 carrying Q at the pond's speed (`pond_speed_share` of the plate's; never thicker than S0), m.
    pub fn pond_shape(&self, q_m3_s: f64, s0_m: f64, v_mm_yr: f64) -> (f64, f64) {
        if !(q_m3_s > 0.0) || !(s0_m > 0.0) {
            return (0.0, 0.0);
        }
        // judgment (v1): a plate slower than 5 mm/yr is taken at 5
        let u = v_mm_yr.max(5.0) * 1.0e-3 / YEAR_S;
        let w0 = (q_m3_s / u).sqrt();
        let pib = (w0 / s0_m).powi(4);
        let w = 2.13 * w0 * pib.powf(0.069);
        let far = q_m3_s / (u * self.set.pond_speed_share) / (0.5 * w * std::f64::consts::PI.sqrt());
        (w, far.min(s0_m))
    }

    /// v4 (4): the peak uplift (m, water-loaded) of an elastic plate of thickness `te_m` under an upward Gaussian load of
    /// peak `p0_pa` and e-folding radius `s_m`: the load as stacked uniform discs, each by `chem::flex::Plate::disc_center`
    /// (the restoring contrast rho_m - rho_w).
    pub fn flexed_dome_m(&self, p0_pa: f64, s_m: f64, te_m: f64) -> f64 {
        use super::chem::flex;
        if !(p0_pa > 0.0) || !(s_m > 0.0) {
            return 0.0;
        }
        let pl = flex::Plate { te_m: te_m.max(1.0), e_pa: flex::E_PA, nu: flex::NU, rho_mantle: RHO_M, rho_infill: RHO_W, g: self.set.gravity };
        // judgment: 200 discs out to 4 e-folding radii
        let n = 200;
        let r_max = 4.0 * s_m;
        let mut w = 0.0;
        for i in 0..n {
            let (r0, r1) = (r_max * i as f64 / n as f64, r_max * (i + 1) as f64 / n as f64);
            let dp = p0_pa * ((-(r0 / s_m).powi(2)).exp() - (-(r1 / s_m).powi(2)).exp());
            w += pl.disc_center(dp, r1);
        }
        w
    }

    /// v4 (5): the mean over the rings (as `f_rings_in`) of the melt each ring adds when it rises from under `lid1` in a pond
    /// `pond1` thick to under `lid2` in one `pond2` thick (batch melt at the new top less the old, never negative).
    pub fn f_rings_gain(&mut self, t_amb: f64, axis: f64, lid1: f64, pond1: f64, lid2: f64, pond2: f64, entrained: f64) -> f64 {
        let n = self.set.ring_parts.max(1);
        let k = self.set.k_widths.max(1e-6);
        let mut sum = 0.0;
        for i in 0..n {
            let u = (i as f64 + 0.5) / n as f64;
            let x = (1.0 - u).powf(1.0 / k);
            let wet = if u > 1.0 - entrained { 1 } else { 0 };
            let gv = self.set.gravity;
            let pg = |z: f64| RHO_M * gv * z * 1.0e-9;
            let f1 = self.f_top_of(t_amb + axis * x, pg(lid1 + pond1 * u), wet);
            let f2 = self.f_top_of(t_amb + axis * x, pg(lid2 + pond2 * u), wet);
            sum += (f2 - f1).max(0.0);
        }
        sum / n as f64
    }

    /// v4: lay `m3` of melt as crust on the parcel in cell `c` (whole m3), booked as `lay` does, no volcano.
    fn lay_crust(&mut self, g: &mut Globe, c: usize, m3: f64) {
        let i = g.owner[c] as usize;
        let id = g.parcels[i].id;
        let cont = g.parcels[i].kind == Kind::Continent;
        let v = m3.round() as i64;
        if self.set.write_crust && v > 0 {
            let q = &mut g.parcels[i];
            if cont {
                q.cont_m3 += v;
                self.cont_m3 += i128::from(v);
            } else {
                q.crust_m += v as f64 / q.area_m2;
                *self.floor_m3.entry(id).or_insert(0) += v;
                self.floor_made_m3 += i128::from(v);
            }
        }
    }

    /// Lay `m3` of melt as crust on the parcel in cell `c` (whole m3); a tail's melt joins its plume's volcano there.
    fn lay(&mut self, g: &mut Globe, c: usize, m3: f64, tail: Option<usize>) {
        let i = g.owner[c] as usize;
        let id = g.parcels[i].id;
        let cont = g.parcels[i].kind == Kind::Continent;
        if cont {
            if tail.is_some() {
                self.cont_tail_m3 += m3;
            } else {
                self.cont_head_m3 += m3;
            }
        }
        let v = m3.round() as i64;
        if self.set.write_crust && v > 0 {
            let q = &mut g.parcels[i];
            if cont {
                q.cont_m3 += v;
                self.cont_m3 += i128::from(v);
            } else {
                q.crust_m += v as f64 / q.area_m2;
                *self.floor_m3.entry(id).or_insert(0) += v;
                self.floor_made_m3 += i128::from(v);
            }
        }
        if let Some(k) = tail {
            let now = g.now;
            let vs = &mut self.plumes[k].volcanoes;
            match vs.last_mut() {
                Some(last) if last.parcel == id => {
                    last.m3 += m3;
                    last.age_sum += m3 * now;
                    last.to = now;
                }
                _ => vs.push(Volcano { parcel: id, m3, age_sum: m3 * now, from: now, to: now, continent: cont }),
            }
        }
    }

    /// Every parcel's place now (the realm's start and each epoch's end).
    pub fn keep_places(&mut self, g: &Globe) {
        self.places.push((g.now, g.parcels.iter().map(|q| (q.id, q.p)).collect()));
        self.tails.push(self.plumes.iter().filter(|p| p.died.is_none()).map(|p| (p.id, p.top, p.arrives <= g.now + 1e-9, p.now)).collect());
        // v6: the ponds as the globe's support takes them now (living, arrived) and the fossils
        if self.set.pancake_swell {
            self.swells.push(self.plumes.iter().filter(|p| p.died.is_none() && p.arrives <= g.now + 1e-9).filter_map(|p| p.pancake.as_ref().map(|pc| (p.id, p.top, pc.args))).collect());
            self.fossils.push(self.fossil.clone());
        } else {
            self.swells.push(Vec::new());
            self.fossils.push(BTreeMap::new());
        }
    }

    /// At an epoch's end: the epoch's row.
    pub fn epoch_end(&mut self, g: &Globe) {
        let (t0, cmb0, base0, born0, died0, lip0) = self.epoch_from;
        let span_s = ((g.now - t0) * MYR_S).max(1.0);
        let alive: Vec<&Plume> = self.plumes.iter().filter(|p| p.died.is_none()).collect();
        let hot: Vec<&&Plume> = alive.iter().filter(|p| p.arrives <= g.now + 1e-9 && p.now.melt_m3_yr > 0.0).collect();
        let born = self.plumes.len();
        let died = self.plumes.iter().filter(|p| p.died.is_some()).count();
        let lip_m3: f64 = self.lips.iter().map(|l| l.m3).sum();
        let deltas: Vec<f64> = (0..self.heat.len()).map(|c| self.delta_m(c)).collect();
        let a: f64 = self.cell_m2.iter().sum();
        let row = Row {
            time_myr: g.now,
            alive: alive.len(),
            hotspots: hot.len(),
            born: born - born0,
            died: died - died0,
            q_cmb_tw: (self.cmb_j - cmb0) / span_s * 1e-12,
            q_base_tw: (self.tails_j - base0) / span_s * 1e-12,
            q_top_tw: alive.iter().filter(|p| p.arrives <= g.now + 1e-9).map(|p| p.now.q_top_w).sum::<f64>() * 1e-12,
            b_kg_s: alive.iter().filter(|p| p.arrives <= g.now + 1e-9).map(|p| p.now.b_kg_s).sum(),
            tail_km3_yr: hot.iter().map(|p| p.now.melt_m3_yr).sum::<f64>() * 1e-9,
            lip_km3: (lip_m3 - lip0) * 1e-9,
            lips: self.lips.iter().filter(|l| l.time > t0 + 1e-9 && l.lip).count(),
            bbl_mean_m: deltas.iter().zip(&self.cell_m2).map(|(d, a)| d * a).sum::<f64>() / a,
            bbl_max_m: deltas.iter().cloned().fold(0.0, f64::max),
            swept_heads: self.swept_heads - self.epoch_swept,
            swell_km3: self.swell_m3(g) * 1e-9,
            swell_max_m: self.support.values().cloned().fold(0.0, f64::max),
            dense_mean_m: self.dense_m.iter().zip(&self.cell_m2).map(|(d, a)| d * a).sum::<f64>() / a,
            dense_max_m: self.dense_m.iter().cloned().fold(0.0, f64::max),
            base_mean_k: if hot.is_empty() { 0.0 } else { hot.iter().map(|p| p.now.base_k).sum::<f64>() / hot.len() as f64 },
            retaps: self.retaps - self.epoch_retaps,
            sec_km3_yr: hot.iter().map(|p| p.now.sec_m3_yr).sum::<f64>() * 1e-9,
            pile_share: self.dense_m.iter().zip(&self.cell_m2).filter(|(d, _)| **d >= PILE_M).map(|(_, a)| a).sum::<f64>() / a,
            pile_mean_m: {
                let (v, ar) = self.dense_m.iter().zip(&self.cell_m2).filter(|(d, _)| **d >= PILE_M).fold((0.0, 0.0), |(v, ar), (d, m)| (v + d * m, ar + m));
                if ar > 0.0 { v / ar } else { 0.0 }
            },
            bare_share: {
                let th = self.set.b_thermal * self.set.alpha_base * self.set.dt_cmb_k / self.set.pool_drho_share * self.delta_c;
                self.dense_m.iter().zip(&self.cell_m2).filter(|(d, _)| **d < th).map(|(_, a)| a).sum::<f64>() / a
            },
        };
        self.epoch_retaps = self.retaps;
        self.rows.push(row);
        self.epoch_swept = self.swept_heads;
        self.epoch_from = (g.now, self.cmb_j, self.tails_j, born, died, lip_m3);
    }

    /// v6 (1): the ponds of record `k` (`swells`), rebuilt from what built them: (plume id, hot spot, pond).
    pub fn ponds_of(&self, k: usize) -> Vec<(u32, V3, pancake::Pancake)> {
        self.swells.get(k).map_or(Vec::new(), |v| v.iter().filter_map(|(id, top, a)| a.build().map(|pc| (*id, *top, pc))).collect())
    }

    /// v6 (1): the swell (water-loaded m) at `p` on a planet of radius `r` from `ponds` and the fossil swell `fossil_m` of the
    /// parcel there, combined as the globe's support combines them (`support_pancakes`: (sum w^4 + f^4)^(1/4)).
    pub fn swell_of(ponds: &[(u32, V3, pancake::Pancake)], p: V3, r: f64, fossil_m: f64) -> f64 {
        let live: f64 = ponds.iter().map(|(_, top, pc)| pc.at(p, *top, r).max(0.0).powi(4)).sum();
        (live + fossil_m.max(0.0).powi(4)).powf(0.25)
    }

    /// The swell's water-loaded volume now over the globe's cells, m3.
    pub fn swell_m3(&self, g: &Globe) -> f64 {
        let r2 = g.facts.radius_m * g.facts.radius_m;
        (0..g.grid.centre.len()).map(|c| self.support.get(&g.parcels[g.owner[c] as usize].id).copied().unwrap_or(0.0) * g.grid.sr[c] * r2).sum()
    }

    /// The heat book's error, J: in less held, heads and tails (0 to rounding).
    pub fn heat_error_j(&self) -> f64 {
        self.cmb_j + self.opening_j - self.held_j() - self.heads_j - self.tails_j
    }
}

/// v7 (2): the rejuvenated (secondary) melt of a tail from its rings' residues (`Plumes::rejuvenation`).
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Rejuv {
    /// Per melting ring: (its gain in F over its depletion, its Katz T_P (C), its new top (GPa), its water lane (0 the
    /// plume's, 1 entrained), its depletion F at its primary top, that top (GPa), its residue's bulk water (mass fraction of
    /// the ring's original mantle)).
    pub rings: Vec<(f64, f64, f64, f64, f64, f64, f64)>,
    /// The mean gain over all rings (the tail's secondary F: its melt is the flux times it).
    pub gain: f64,
    /// The arch: the chain's young end as a point load (N; the plume's melt over the time the plate takes to cross one
    /// flexural radius, at the volcano rock's density less the sea's), the plate's Te (m), its flexural radius (m), the
    /// crest's distance from the load (m), its uplift (m), and the run of the arch over half its uplift (from, to; m).
    pub load_n: f64,
    pub te_m: f64,
    pub alpha_m: f64,
    pub crest_m: f64,
    pub uplift_m: f64,
    pub zone: (f64, f64),
    /// v8 (3), with `arch_rate`: the load's growth (N/s: the plume's melt a second at the infill's density less the sea's),
    /// the band where the plate rises as it grows (m from the load: the deflection's first zero to its next), the rate's peak
    /// (m/yr) and where (m), and the rise a volcano gathers crossing the band at the plate's speed (m; the rings' rise is it,
    /// `uplift_m` stays the static crest's). Zeros without `arch_rate`.
    pub pdot_n_s: f64,
    pub band: (f64, f64),
    pub wdot_peak_m_yr: f64,
    pub wdot_peak_r_m: f64,
    pub rise_m: f64,
    /// v8 (3): the flexural radius of the rate's plate (m): Bianco et al. 2005's, the mantle over water (eq. 1: "Dr is the
    /// density contrast between the mantle and water"), where `alpha_m` is the island's infilled plate's.
    pub rate_alpha_m: f64,
    /// v8 (3): the band's centre weighted by the rate (m from the load): where the globe lays the tail's secondary crust.
    pub rate_centre_m: f64,
    /// v9 (4): the density restoring the rate's plate above the mantle (kg/m3): the sea's (v8) or the moat's infill
    /// (`arch_infill`).
    pub rate_rho_infill: f64,
}

impl Rejuv {
    /// v8 (3): the rate the plate rises at `r_m` from the growing load, m/yr (positive up; the Nadai rate, Bianco et al. 2005
    /// eq. 2, as `chem::flex::Plate::point_deflection` of the load's growth).
    pub fn wdot_m_yr(&self, r_m: f64, g: f64) -> f64 {
        use super::chem::flex;
        let plate = flex::Plate { te_m: self.te_m, e_pa: flex::E_PA, nu: flex::NU, rho_mantle: RHO_M, rho_infill: if self.rate_rho_infill > 0.0 { self.rate_rho_infill } else { RHO_W }, g };
        -plate.point_deflection(self.pdot_n_s, r_m.abs().max(1.0)) * YEAR_S
    }
}

/// v6 (2): one step of a volcano's supply (`Plumes::volcano_supply`).
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct SupplyStep {
    /// Years since the volcano's life began (its supply's first pass over `supply_floor` of its peak), and the step's length.
    pub t0_yr: f64,
    pub dt_yr: f64,
    /// Where the volcano is: its distance downstream of the hot spot along the plate's motion (m; negative upstream).
    pub x_m: f64,
    /// The melt it takes (km3/yr; the volcano's whole, dense rock), of which secondary.
    pub km3_yr: f64,
    pub sec_km3_yr: f64,
    /// What it takes, melt-weighted: the T_P on Katz's scale (C), the top of its melting (GPa), its F (batch, of the rings
    /// it takes), and the share of it from entrained (ambient-water) mantle.
    pub t_p_katz_c: f64,
    pub p_top_gpa: f64,
    pub f: f64,
    pub wet_share: f64,
    /// The swell under it (water-loaded m; the plume's pond as the globe's support takes it; 0 without one).
    pub swell_m: f64,
    /// v7 (2), with `residue_secondary`: the secondary part's melt-weighted depletion (the F its rings reached at their
    /// primary tops) and those tops (GPa): it melts the residue, not fresh mantle (0 without).
    pub sec_f1: f64,
    pub sec_p1_gpa: f64,
    /// v7 (2): the secondary part's own melt-weighted Katz T_P (C) and top (GPa), and the primary part's (0 without one).
    pub sec_t_p_katz_c: f64,
    pub sec_p_top_gpa: f64,
    /// v7 (2): the secondary part's melt-weighted gain in F over the residue's depletion.
    pub sec_gain: f64,
    pub pri_t_p_katz_c: f64,
    pub pri_p_top_gpa: f64,
}

/// v6 (2): a volcano's life over a plume, from the plume's tail (`Plumes::volcano_supply`).
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Supply {
    pub steps: Vec<SupplyStep>,
    /// v7 (3): the island the supply feeds takes its lava's MgO by its path (`island::Settings::mgo_by_path`; the plumes'
    /// `lava_by_path`).
    pub lava_by_path: bool,
    /// The plate's speed over the hot spot (mm/yr), the volcanoes' spacing (m), the time between volcanoes (yr).
    pub v_mm_yr: f64,
    pub spacing_m: f64,
    pub every_yr: f64,
    /// The plume's melt (km3/yr, primary and secondary), and what this volcano takes over its life (km3): all of it,
    /// the primary part; and its peak rate (km3/yr).
    pub plume_km3_yr: f64,
    pub plume_sec_km3_yr: f64,
    pub total_km3: f64,
    pub primary_km3: f64,
    pub peak_km3_yr: f64,
    /// The primary stage's span over the floor (yr) and how much of its volume it lays in the middle span over half its peak
    /// (the shield, by its rate); the gap between the primary and the secondary supply (yr; None if no secondary).
    pub primary_yr: f64,
    pub half_peak_yr: f64,
    pub half_peak_share: f64,
    pub gap_yr: Option<f64>,
    /// The outer radius of the stem's melting rings (m): the primary melting zone's.
    pub melt_r_m: f64,
    /// v7 (2): the rejuvenated melt's residues and the arch that lifts them (None without `residue_secondary`).
    pub rejuv: Option<Rejuv>,
}

impl Plumes {
    /// v7 (2): THE REJUVENATED MELT FROM THE RESIDUE. Each ring of the tail (as `f_rings_in`: flux quantile u from the
    /// hottest, excess axis (1 - u)^(1/k), top lid + pond u, its water) has melted at its primary top to F1 (batch, Katz) and
    /// left a residue depleted by F1 whose water accumulated fractional melting took (the island's own law, `primary::
    /// pooled_melt`'s residue in the limit of small steps: C_res = C0 (1 - F1)^(1/D - 1) at a constant D, Katz's `D_H2O`;
    /// DERIVED; per mass of the ring's mantle x0 (1 - F1)^(1/D)). Downstream the residue decompresses by the flexural arch
    /// (and, with `residue_drift`, by the pond's thinning, v4: from S0 to its carried section; under the plate as old as it
    /// is at the arch): the
    /// chain's young end loads the plate as a point (Bianco et al. 2005: "the axisymmetric response of an elastic plate to a
    /// (volcanic) point load"; judgment: the load is the plume's melt over the time the plate takes to cross one flexural
    /// radius, at `chem::flex::RHO_INFILL_HAWAII` less the sea's density, on a plate of the GDH1 450 C Te of its age), whose
    /// crest (`flex::Plate::axi_bulge_m`) stands `uplift_m` high; the mantle under the lid rises with it by `arch_share` at
    /// `arch_depth_m` below the lid's base (judgment: geometric decay with depth). The residue melts again by its own
    /// productivity over that decompression at its own dried water: gain = F(p2; x_res) - F(p1; x_res), Katz batch F at
    /// the ring's Katz T_P (judgment: the residue goes on along its melting path as a source of its own water; F1 stays far
    /// under Katz's cpx-out, so the exhaustion of cpx is ignored). A residue's batch F at its own water is not compared to
    /// F1: Katz's F of a source as dry as the residue sits under F1 at the same top (the water left with the melt), so that
    /// comparison would never melt it. None if the tail melts nothing.
    pub fn rejuvenation(&mut self, t: &Tail) -> Option<Rejuv> {
        use super::chem::flex;
        if !(t.m_kg_s > 0.0) || !(t.v_mm_yr >= 0.0) {
            return None;
        }
        let n = self.set.ring_parts.max(1);
        let k = self.set.k_widths.max(1e-6);
        let gv = self.set.gravity;
        let t_amb = t.t_p_c - t.dt_top_k;
        let v = t.v_mm_yr.max(5.0) * 1.0e-3; // m/yr (judgment v1: a plate slower than 5 mm/yr is taken at 5)
        // the arch of the chain's young end
        let age = if t.on_continent { t.floor_age_myr.max(0.0) } else { t.floor_age_myr.max(0.1) };
        let te = flex::elastic_thickness_m(flex::Cooling::GDH1_HALF_SPACE, age).max(1.0);
        let plate = flex::Plate { te_m: te, e_pa: flex::E_PA, nu: flex::NU, rho_mantle: RHO_M, rho_infill: flex::RHO_INFILL_HAWAII, g: gv };
        let alpha = plate.alpha_axi();
        let load = t.melt_m3_yr / YEAR_S * (alpha / v) * YEAR_S * (flex::RHO_INFILL_HAWAII - RHO_W) * gv;
        let crest = plate.axi_bulge_m();
        let up = |r: f64| -plate.point_deflection(load, r);
        let uplift = up(crest).max(0.0);
        // the run over half the crest's uplift (1 km steps, judgment)
        let (mut za, mut zb) = (crest, crest);
        if uplift > 0.0 {
            while za > 1.0e3 && up(za - 1.0e3) >= 0.5 * uplift {
                za -= 1.0e3;
            }
            while zb < 10.0 * crest && up(zb + 1.0e3) >= 0.5 * uplift {
                zb += 1.0e3;
            }
        }
        // v8 (3): the load grows at the plume's melt rate where the hot spot is; a volcano carried away at the plate's speed
        // rises at the Nadai rate where it is positive (the band from the deflection's first zero to the next), and gathers
        // the rate over the speed, integrated across the band (1 km steps, judgment)
        let (mut pdot, mut band, mut wpk, mut wpr, mut rise_tot, mut alpha_w) = (0.0, (0.0, 0.0), 0.0, 0.0, 0.0, 0.0);
        let (mut rw, mut ww) = (0.0, 0.0);
        if self.set.arch_rate {
            // the rate's plate: Bianco et al.'s eq. (1), the mantle over water; v9 (4) over the moat's infill
            let pw = flex::Plate { rho_infill: if self.set.arch_infill { flex::RHO_INFILL_HAWAII } else { RHO_W }, ..plate };
            alpha_w = pw.alpha_axi();
            let crest = pw.axi_bulge_m();
            pdot = t.melt_m3_yr / YEAR_S * (flex::RHO_INFILL_HAWAII - RHO_W) * gv;
            let ra = flex::kei_zero() * alpha_w;
            let wd = |r: f64| -pw.point_deflection(pdot, r) * YEAR_S;
            let mut r = ra;
            let dr = 1.0e3;
            while r < 20.0 * crest {
                let w = 0.5 * (wd(r) + wd(r + dr));
                if w <= 0.0 && r > crest {
                    break;
                }
                if w > 0.0 {
                    rise_tot += w * dr / v;
                    rw += (r + 0.5 * dr) * w;
                    ww += w;
                }
                if w > wpk {
                    wpk = w;
                    wpr = r + 0.5 * dr;
                }
                r += dr;
            }
            band = (ra, r);
        }
        let lift = if self.set.arch_rate { rise_tot } else { uplift };
        // the plate under the arch: older by the crest's distance over the plate's speed
        let at_m = if self.set.arch_rate { wpr } else { crest };
        let lid2 = if t.on_continent { t.lid_m } else { (self.set.lid_factor * (self.set.lid_kappa * (age * MYR_S + at_m / v * YEAR_S)).sqrt()).min(self.set.plate_m) };
        let far = if self.set.residue_drift && t.pond_far_m > 0.0 && t.pond_far_m < t.pond_m { t.pond_far_m } else { t.pond_m };
        let d = melt::katz::D_H2O;
        let mut rings = Vec::new();
        let mut sum = 0.0;
        for i in 0..n {
            let u = (i as f64 + 0.5) / n as f64;
            let x = (1.0 - u).powf(1.0 / k);
            let wet = if u > 1.0 - t.entrained { 1 } else { 0 };
            let tp = t_amb + t.axis_k * x;
            let p1 = RHO_M * gv * (t.lid_m + t.pond_m * u) * 1.0e-9;
            let f1 = self.f_top_of(tp, p1, wet);
            let x_res = self.water_of(wet) * (1.0 - f1).max(0.0).powf(1.0 / d);
            let rise = lift * self.set.arch_share.powf(t.pond_m * u / self.set.arch_depth_m.max(1.0));
            let p2 = RHO_M * gv * (lid2 + far * u - rise).max(0.0) * 1.0e-9;
            let tk = if self.set.katz_scale { self.katz_of_lane(tp, self.water_of(wet)) } else { tp };
            let gain = if p2 < p1 { (self.f_top_x(tk, p2, x_res) - self.f_top_x(tk, p1, x_res)).max(0.0) } else { 0.0 };
            sum += gain;
            if gain > 0.0 {
                rings.push((gain, tk, p2, f64::from(wet), f1, p1, x_res));
            }
        }
        Some(Rejuv { rings, gain: sum / n as f64, load_n: load, te_m: te, alpha_m: alpha, crest_m: crest, uplift_m: uplift, zone: (za, zb), pdot_n_s: pdot, band, wdot_peak_m_yr: wpk, wdot_peak_r_m: wpr, rise_m: rise_tot, rate_alpha_m: alpha_w, rate_centre_m: if ww > 0.0 { rw / ww } else { 0.0 }, rate_rho_infill: if self.set.arch_rate { if self.set.arch_infill { flex::RHO_INFILL_HAWAII } else { RHO_W } } else { 0.0 } })
    }

    /// v6 (2): A VOLCANO'S LIFE OVER ITS PLUME. The tail's rings (`f_rings_in`: flux quantile u from the hottest, excess
    /// axis (1 - u)^(1/k), decompressing to lid + pond u) rise in the stem at the radius that carries that quantile of the
    /// flow, r = a_w sqrt(-ln(1 - u)), a_w the flow's e-folding radius (Farnetani 2024: `conduit_a_m` / sqrt(k_widths)),
    /// and their melt rises straight up (judgment: Ribe & Christensen 1999, "All the material that melts comes from the
    /// hottest central part of the plume"). A volcano on the track through the hot spot takes the melt that rises within
    /// half the volcano spacing ahead of and behind it (across the track all of it: the chain's volcanoes share the
    /// plume's melt, their volumes summing to it; judgment), the plate carrying it at its speed over the hot spot: the
    /// outer, cooler rings first and last (low F, the deeper top), the hottest at the middle. Downstream the secondary melt
    /// (`secondary`, v4: the pond thinning to its carried section) rises over a zone centred half the pond's width
    /// downstream as long as R&C's 300-500 km zone is to its centre (judgment: 200 / 400 of the distance), the volcano
    /// taking the spacing's share of it while it is in it. The swell under the volcano is the pond's along its path
    /// (`pond`, if any). Steps of `dt_yr`; None if the tail melts nothing. Every number is the tail's: no rate of its own.
    pub fn volcano_supply(&mut self, t: &Tail, pond: Option<&pancake::Pancake>, dt_yr: f64) -> Option<Supply> {
        if !(t.melt_m3_yr > 0.0) || !(t.m_kg_s > 0.0) || !(dt_yr > 0.0) {
            return None;
        }
        let n = self.set.ring_parts.max(1);
        let k = self.set.k_widths.max(1e-6);
        let a_w = self.set.conduit_a_m / k.sqrt();
        let t_amb = t.t_p_c - t.dt_top_k;
        let axis = t.axis_k;
        let q_ring = t.m_kg_s / RHO_M / n as f64 * YEAR_S * 1.0e-9; // km3/yr of mantle per ring
        let gv = self.set.gravity;
        // the rings: (inner, outer radius m; melt km3/yr; Katz T_P; top GPa; F; wet)
        let mut rings = Vec::new();
        for i in 0..n {
            let u = (i as f64 + 0.5) / n as f64;
            let x = (1.0 - u).powf(1.0 / k);
            let z = t.lid_m + t.pond_m * u;
            let wet = if u > 1.0 - t.entrained { 1 } else { 0 };
            let tp = t_amb + axis * x;
            let p = RHO_M * gv * z * 1.0e-9;
            let f = self.f_top_of(tp, p, wet);
            if f > 0.0 {
                let ra = a_w * (-(1.0 - i as f64 / n as f64).ln()).max(0.0).sqrt();
                let rb = a_w * (-(1.0 - (i + 1) as f64 / n as f64).max(1e-12).ln()).sqrt();
                let tk = if self.set.katz_scale { self.katz_of_lane(tp, self.water_of(wet)) } else { tp };
                rings.push((ra, rb, q_ring * f, tk, p, f, wet));
            }
        }
        if rings.is_empty() {
            return None;
        }
        let melt_r = rings.iter().map(|r| r.1).fold(0.0, f64::max);
        let s = self.set.volcano_spacing_m.max(1.0);
        let v = t.v_mm_yr.max(1.0e-3) * 1.0e-3; // m/yr
        // the share of an annulus [ra, rb] whose melt rises within x +- s/2 along the track (20 radii, the chord's share of
        // each circle exactly)
        let share = |ra: f64, rb: f64, x: f64| -> f64 {
            let m = 20;
            let (mut w, mut tot) = (0.0, 0.0);
            for j in 0..m {
                let r = ra + (rb - ra) * (j as f64 + 0.5) / m as f64;
                let c = |y: f64| (y / r).clamp(-1.0, 1.0).acos();
                w += r * (c(x - 0.5 * s) - c(x + 0.5 * s)) / std::f64::consts::PI;
                tot += r;
            }
            if tot > 0.0 { w / tot } else { 0.0 }
        };
        // v7 (2): the residues' melt over the arch's crest
        let rejuv = if self.set.residue_secondary { self.rejuvenation(t) } else { None };
        // the secondary zone: centred half the pond's width downstream, 200/400 of that long (v7: over the arch's crest)
        let (sec_q, sec_c, sec_l) = if let Some(rj) = &rejuv {
            let q = t.m_kg_s / RHO_M * rj.gain * YEAR_S * 1.0e-9;
            if self.set.arch_rate {
                // v8 (3): the band where the plate rises
                if q > 0.0 && rj.band.1 > rj.band.0 && rj.rise_m > 0.0 { (q, 0.5 * (rj.band.0 + rj.band.1), rj.band.1 - rj.band.0) } else { (0.0, 0.0, 0.0) }
            } else if q > 0.0 && rj.zone.1 > rj.zone.0 { (q, 0.5 * (rj.zone.0 + rj.zone.1), rj.zone.1 - rj.zone.0) } else { (0.0, 0.0, 0.0) }
        } else if t.sec_m3_yr > 0.0 && t.pond_w_m > 0.0 {
            (t.sec_m3_yr * 1.0e-9, 0.5 * t.pond_w_m, 0.5 * 0.5 * t.pond_w_m)
        } else {
            (0.0, 0.0, 0.0)
        };
        // the secondary melt's own T_P and top: its rings from under the lid of the plate there in the carried pond (v7: and
        // their depletion and primary tops)
        let sec_rings: Vec<(f64, f64, f64, f64, f64, f64)> = if let Some(rj) = &rejuv {
            rj.rings.iter().map(|r| (r.0, r.1, r.2, r.3, r.4, r.5)).collect()
        } else if sec_q > 0.0 {
            let lid2 = if t.on_continent { t.lid_m } else { (self.set.lid_factor * (self.set.lid_kappa * (t.floor_age_myr.max(0.0) * MYR_S + sec_c / v * YEAR_S)).sqrt()).min(self.set.plate_m) };
            (0..n)
                .filter_map(|i| {
                    let u = (i as f64 + 0.5) / n as f64;
                    let x = (1.0 - u).powf(1.0 / k);
                    let wet = if u > 1.0 - t.entrained { 1 } else { 0 };
                    let tp = t_amb + axis * x;
                    let p1 = RHO_M * gv * (t.lid_m + t.pond_m * u) * 1.0e-9;
                    let p2 = RHO_M * gv * (lid2 + t.pond_far_m * u) * 1.0e-9;
                    let g = (self.f_top_of(tp, p2, wet) - self.f_top_of(tp, p1, wet)).max(0.0);
                    (g > 0.0).then(|| (g, if self.set.katz_scale { self.katz_of_lane(tp, self.water_of(wet)) } else { tp }, p2, f64::from(wet), 0.0, 0.0))
                })
                .collect()
        } else {
            Vec::new()
        };
        let sec_g: f64 = sec_rings.iter().map(|r| r.0).sum();
        let at = |x: f64| -> SupplyStep {
            let mut st = SupplyStep { x_m: x, ..SupplyStep::default() };
            let (mut wt, mut wp, mut wf, mut ww) = (0.0, 0.0, 0.0, 0.0);
            for &(ra, rb, q, tk, p, f, wet) in &rings {
                let c = q * share(ra, rb, x);
                st.km3_yr += c;
                wt += c * tk;
                wp += c * p;
                wf += c * f;
                ww += c * f64::from(wet);
            }
            // v8 (3): the volcano's residue (the plume's over the time between volcanoes) melts at the rate it is lifted: its
            // whole secondary, sec_q s / v, times the rate over the rise it gathers across the band
            let c_rate = match (&rejuv, self.set.arch_rate) {
                (Some(rj), true) if rj.rise_m > 0.0 => sec_q * (s / v) * rj.wdot_m_yr(x, gv).max(0.0) / rj.rise_m,
                _ => 0.0,
            };
            let in_sec = if self.set.arch_rate { c_rate > 0.0 && (x - sec_c).abs() < 0.5 * sec_l } else { (x - sec_c).abs() < 0.5 * sec_l };
            if sec_q > 0.0 && in_sec && sec_g > 0.0 {
                let c = if self.set.arch_rate { c_rate } else { sec_q * (s / sec_l).min(1.0) };
                st.sec_km3_yr = c;
                st.km3_yr += c;
                let (mut wf1, mut wp1, mut st_t, mut st_p) = (0.0, 0.0, 0.0, 0.0);
                if st.km3_yr > c {
                    st.pri_t_p_katz_c = wt / (st.km3_yr - c);
                    st.pri_p_top_gpa = wp / (st.km3_yr - c);
                }
                for &(g, tk, p, wet, f1, p1) in &sec_rings {
                    let cc = c * g / sec_g;
                    wt += cc * tk;
                    wp += cc * p;
                    wf += cc * g;
                    ww += cc * wet;
                    wf1 += cc * f1;
                    wp1 += cc * p1;
                    st_t += cc * tk;
                    st_p += cc * p;
                }
                st.sec_f1 = wf1 / c;
                st.sec_p1_gpa = wp1 / c;
                st.sec_t_p_katz_c = st_t / c;
                st.sec_p_top_gpa = st_p / c;
                st.sec_gain = sec_rings.iter().map(|r| r.0 * r.0).sum::<f64>() / sec_g;
            } else if st.km3_yr > 0.0 {
                st.pri_t_p_katz_c = wt / st.km3_yr;
                st.pri_p_top_gpa = wp / st.km3_yr;
            }
            if st.km3_yr > 0.0 {
                st.t_p_katz_c = wt / st.km3_yr;
                st.p_top_gpa = wp / st.km3_yr;
                st.f = wf / st.km3_yr;
                st.wet_share = ww / st.km3_yr;
            }
            st.swell_m = pond.map_or(0.0, |pc| pc.local(x, 0.0));
            st
        };
        // the path: from upstream of the melting zone to past the secondary zone (or the primary's end)
        let x_a = -(melt_r + 0.5 * s);
        let x_b = if sec_q > 0.0 { sec_c + 0.5 * sec_l + 0.5 * s } else { melt_r + 0.5 * s };
        let dx = v * dt_yr;
        let nsteps = (((x_b - x_a) / dx).ceil() as usize).max(1);
        let mut all: Vec<SupplyStep> = (0..nsteps).map(|i| at(x_a + (i as f64 + 0.5) * dx)).collect();
        let peak = all.iter().map(|x| x.km3_yr).fold(0.0, f64::max);
        let floor = self.set.supply_floor * peak;
        let first = all.iter().position(|x| x.km3_yr >= floor)?;
        // v7 (2): the residues' melt is a few hundredths of the shield's peak (Kaua'i's Koloa 0.1 % of its shield): the
        // floor trims the primary's tail, not the secondary's steps
        let last = if rejuv.is_some() { all.iter().rposition(|x| x.km3_yr >= floor || x.sec_km3_yr > 0.0)? } else { all.iter().rposition(|x| x.km3_yr >= floor)? };
        all = all[first..=last].to_vec();
        for (i, st) in all.iter_mut().enumerate() {
            st.t0_yr = i as f64 * dt_yr;
            st.dt_yr = dt_yr;
        }
        let total: f64 = all.iter().map(|x| x.km3_yr * x.dt_yr).sum();
        let primary: f64 = all.iter().map(|x| (x.km3_yr - x.sec_km3_yr) * x.dt_yr).sum();
        let primary_yr = all.iter().filter(|x| x.km3_yr - x.sec_km3_yr >= floor).count() as f64 * dt_yr;
        let half_n = all.iter().filter(|x| x.km3_yr - x.sec_km3_yr >= 0.5 * peak).count();
        let half_km3: f64 = all.iter().filter(|x| x.km3_yr - x.sec_km3_yr >= 0.5 * peak).map(|x| (x.km3_yr - x.sec_km3_yr) * x.dt_yr).sum();
        let p_end = all.iter().rposition(|x| x.km3_yr - x.sec_km3_yr >= floor);
        let s_start = all.iter().position(|x| x.sec_km3_yr > 0.0);
        let gap_yr = match (p_end, s_start) {
            (Some(a), Some(b)) if b > a => Some((b - a - 1) as f64 * dt_yr),
            (Some(_), Some(_)) => Some(0.0),
            _ => None,
        };
        Some(Supply {
            steps: all,
            lava_by_path: self.set.lava_by_path,
            v_mm_yr: t.v_mm_yr,
            spacing_m: s,
            every_yr: s / v,
            plume_km3_yr: t.melt_m3_yr * 1.0e-9,
            plume_sec_km3_yr: sec_q,
            total_km3: total,
            primary_km3: primary,
            peak_km3_yr: peak,
            primary_yr,
            half_peak_yr: half_n as f64 * dt_yr,
            half_peak_share: if primary > 0.0 { half_km3 / primary } else { 0.0 },
            gap_yr,
            melt_r_m: melt_r,
            rejuv,
        })
    }
}

/// A deterministic number in [0, 1) of `a` and the seed.
fn unit(a: u64, b: u64, seed: u32) -> f64 {
    let mut h = a.wrapping_mul(0x9e37_79b9_7f4a_7c15) ^ b.wrapping_mul(0xc2b2_ae3d_27d4_eb4f) ^ u64::from(seed).wrapping_mul(0x1656_67b1_9e37_79f9);
    h ^= h >> 33;
    h = h.wrapping_mul(0xff51_afd7_ed55_8ccd);
    h ^= h >> 33;
    (h >> 11) as f64 / (1u64 << 53) as f64
}

/// Run a globe to the present with its plumes: the globe's own run (`Globe::run_each_mut`) with the plumes stepped after
/// every step of it, and a plume row at every epoch end.
pub fn run(g: &mut Globe, pl: &mut Plumes) {
    run_with(g, pl, |_, _| {});
}

/// `run`, calling `each` after every step (and its epoch-end bookkeeping).
pub fn run_with(g: &mut Globe, pl: &mut Plumes, mut each: impl FnMut(&Globe, &Plumes)) {
    let t0 = -(EPOCHS as f64) * EPOCH_MYR;
    if (g.now - t0).abs() < 1e-6 {
        pl.keep_places(g);
    }
    g.run_each_mut(|g, dt| {
        pl.step(g, dt);
        let k = ((g.now - t0) / EPOCH_MYR).round();
        if k >= 0.0 && (g.now - (t0 + k * EPOCH_MYR)).abs() < 1e-6 && pl.places.len() as f64 == k {
            pl.keep_places(g);
            if k >= 1.0 {
                pl.epoch_end(g);
            }
        }
        each(g, pl);
    });
}

/// v4 (3): THE MANTLE'S FLOW. Incompressible Stokes flow in the spherical shell between the core and the surface over a
/// viscosity that is the upper mantle's above the 660 and the lower mantle's below it (`Settings::eta_upper`,
/// `eta_lower`: Lau et al. 2016), driven by the plates' motion at the surface (prescribed, the kinematic models of Hager &
/// O'Connell) and by the slabs sinking in it (their thermal mass, DERIVED from their plate's age), free-slipping on the
/// core. Per spherical-harmonic degree l the poloidal part solves the 4x4 system in x = ln(r / R) for (u_r, v, r sigma_rr
/// / eta0, r tau / eta0),
///   d/dx = [[-2, L, 0, 0], [-1, 1, 0, 1/e], [12 e, -6 L e, 1, L], [-6 e, 2 (2L - 1) e, -1, -2]],  L = l (l + 1),
/// e = eta / eta0 (whose growing and decaying solutions go as r^(l+1), r^(l-1), r^-l, r^-(l+2): the unit test checks them),
/// a layer of mass per area f at r_j making the jump r_j g f / eta0 in the radial stress; the toroidal part (w, r tau /
/// eta0) solves [[1, 1/e], [(l - 1)(l + 2) e, -2]] (r^l and r^-(l+1)). Top: u_r = 0 and the plates' poloidal and toroidal
/// coefficients; bottom: u_r = 0, tau = 0. Mass is conserved by construction (the first row is continuity). The surface
/// velocity is split into its poloidal and toroidal scalars by projection on the grid (real orthonormal harmonics to
/// `LMAX`). Judgments: LMAX 16 (the plates' scale, no ringing at the grid's), the flow refreshed every `EVERY_MYR`.
pub mod flow {
    use super::super::globe::{self, Globe, V3};

    pub const LMAX: usize = 16;
    /// Radial nodes of the profiles (x from the core to the surface).
    pub const NR: usize = 48;
    /// The conduit's points, bottom to top.
    pub const LEVELS: usize = 24;
    pub const EVERY_MYR: f64 = 2.0;

    const NPLM: usize = (LMAX + 1) * (LMAX + 2) / 2;

    /// The recursion's coefficients (a_lm, b_lm), once.
    fn coefs() -> &'static [(f64, f64); NPLM] {
        static C: std::sync::OnceLock<[(f64, f64); NPLM]> = std::sync::OnceLock::new();
        C.get_or_init(|| {
            let mut c = [(0.0, 0.0); NPLM];
            for m in 0..=LMAX {
                for l in (m + 2)..=LMAX {
                    let (lf, mf) = (l as f64, m as f64);
                    let a = ((4.0 * lf * lf - 1.0) / (lf * lf - mf * mf)).sqrt();
                    let b = (((lf - 1.0) * (lf - 1.0) - mf * mf) / (4.0 * (lf - 1.0) * (lf - 1.0) - 1.0)).sqrt();
                    c[l * (l + 1) / 2 + m] = (a, b);
                }
            }
            c
        })
    }

    /// Real orthonormal spherical harmonics (l <= lmax <= `LMAX`, index l^2 + l + m, m in -l..=l) at a unit vector: the
    /// normalised associated Legendre recursion (sqrt((2l+1)/(4 pi) (l-m)!/(l+m)!) P_lm), sqrt 2 cos / sin m phi for m > 0.
    pub fn ylm(p: V3, lmax: usize, out: &mut Vec<f64>) {
        assert!(lmax <= LMAX);
        let n = (lmax + 1) * (lmax + 1);
        out.clear();
        out.resize(n, 0.0);
        let ct = p[2].clamp(-1.0, 1.0);
        let st = (1.0 - ct * ct).max(0.0).sqrt();
        let rxy = (p[0] * p[0] + p[1] * p[1]).sqrt();
        let (c1, s1) = if rxy > 0.0 { (p[0] / rxy, p[1] / rxy) } else { (1.0, 0.0) };
        let idx = |l: usize, m: usize| l * (l + 1) / 2 + m;
        let cf = coefs();
        let mut plm = [0.0f64; NPLM];
        plm[0] = (1.0 / (4.0 * std::f64::consts::PI)).sqrt();
        for m in 1..=lmax {
            plm[idx(m, m)] = -((2 * m + 1) as f64 / (2 * m) as f64).sqrt() * st * plm[idx(m - 1, m - 1)];
        }
        for m in 0..lmax {
            plm[idx(m + 1, m)] = ((2 * m + 3) as f64).sqrt() * ct * plm[idx(m, m)];
        }
        for m in 0..=lmax {
            for l in (m + 2)..=lmax {
                let (a, b) = cf[idx(l, m)];
                plm[idx(l, m)] = a * (ct * plm[idx(l - 1, m)] - b * plm[idx(l - 2, m)]);
            }
        }
        let (mut cm, mut sm) = (1.0f64, 0.0f64);
        for m in 0..=lmax {
            if m > 0 {
                let (c, s) = (cm * c1 - sm * s1, sm * c1 + cm * s1);
                cm = c;
                sm = s;
            }
            for l in m..=lmax {
                if m == 0 {
                    out[l * l + l] = plm[idx(l, 0)];
                } else {
                    let v = std::f64::consts::SQRT_2 * plm[idx(l, m)];
                    out[l * l + l + m] = v * cm;
                    out[l * l + l - m] = v * sm;
                }
            }
        }
    }

    /// A tangent basis at `p`.
    pub fn basis(p: V3) -> (V3, V3) {
        let k = if p[2].abs() < 0.9 { [0.0, 0.0, 1.0] } else { [1.0, 0.0, 0.0] };
        let e1 = globe::norm(globe::cross(k, p));
        let e2 = globe::cross(p, e1);
        (e1, e2)
    }

    /// Every harmonic and its surface gradient (as 3-vectors in the tangent plane) at `p`: central differences of the
    /// harmonics along the tangent basis (judgment: a step of 1e-4 rad).
    pub fn ylm_grad(p: V3, lmax: usize, y: &mut Vec<f64>, gr: &mut Vec<V3>) {
        let h = 1.0e-4;
        let (e1, e2) = basis(p);
        ylm(p, lmax, y);
        let n = y.len();
        gr.clear();
        gr.resize(n, [0.0; 3]);
        let mut a = Vec::new();
        let mut b = Vec::new();
        for e in [e1, e2] {
            let ax = globe::norm(globe::cross(p, e));
            ylm(globe::rotate(p, ax, h), lmax, &mut a);
            ylm(globe::rotate(p, ax, -h), lmax, &mut b);
            for i in 0..n {
                let d = (a[i] - b[i]) / (2.0 * h);
                for k in 0..3 {
                    gr[i][k] += d * e[k];
                }
            }
        }
    }

    /// The radial profiles of one degree on the `NR` nodes, and the flow's coefficients now.
    #[derive(Clone, Debug)]
    pub struct Flow {
        pub r_m: Vec<f64>,
        /// Per l: the poloidal response (u_r, v) at each node to a unit horizontal coefficient at the top, the toroidal
        /// response w, and per node j the response (u_r, v) to a unit mass per area (kg/m2) at node j with the top held.
        pub pol: Vec<Vec<(f64, f64)>>,
        pub tor: Vec<Vec<f64>>,
        pub load: Vec<Vec<Vec<(f64, f64)>>>,
        /// The coefficients now: the plates' poloidal and toroidal (m/yr), and the slabs' mass per area per node (kg/m2).
        pub phi: Vec<f64>,
        pub psi: Vec<f64>,
        pub mass: Vec<Vec<f64>>,
        /// When it was last refreshed (Myr).
        pub at: f64,
        /// Per node, per harmonic: the radial, poloidal and toroidal coefficients of the whole flow (m/yr).
        pub cu: Vec<Vec<f64>>,
        pub cv: Vec<Vec<f64>>,
        pub ct: Vec<Vec<f64>>,
    }

    fn pol_rhs(y: [f64; 4], l: f64, e: f64) -> [f64; 4] {
        let ll = l * (l + 1.0);
        [
            -2.0 * y[0] + ll * y[1],
            -y[0] + y[1] + y[3] / e,
            12.0 * e * y[0] - 6.0 * ll * e * y[1] + y[2] + ll * y[3],
            -6.0 * e * y[0] + 2.0 * (2.0 * ll - 1.0) * e * y[1] - y[2] - 2.0 * y[3],
        ]
    }

    fn tor_rhs(y: [f64; 2], l: f64, e: f64) -> [f64; 2] {
        [y[0] + y[1] / e, (l - 1.0) * (l + 2.0) * e * y[0] - 2.0 * y[1]]
    }

    fn rk4<const N: usize>(y: [f64; N], h: f64, f: &dyn Fn([f64; N]) -> [f64; N]) -> [f64; N] {
        let add = |a: [f64; N], b: [f64; N], s: f64| {
            let mut o = a;
            for i in 0..N {
                o[i] += s * b[i];
            }
            o
        };
        let k1 = f(y);
        let k2 = f(add(y, k1, 0.5 * h));
        let k3 = f(add(y, k2, 0.5 * h));
        let k4 = f(add(y, k3, h));
        let mut o = y;
        for i in 0..N {
            o[i] += h / 6.0 * (k1[i] + 2.0 * k2[i] + 2.0 * k3[i] + k4[i]);
        }
        o
    }

    /// The normalising viscosity, Pa s.
    pub const ETA0: f64 = 1.0e21;

    /// Propagate a poloidal vector from node `from` to every node above it (the values at each node).
    fn pol_up(x: &[f64], es: &[f64], l: f64, from: usize, y0: [f64; 4]) -> Vec<[f64; 4]> {
        let mut out = vec![[0.0; 4]; x.len()];
        out[from] = y0;
        let mut y = y0;
        for i in from..x.len() - 1 {
            let sub = 8;
            let h = (x[i + 1] - x[i]) / sub as f64;
            for _ in 0..sub {
                y = rk4(y, h, &|v| pol_rhs(v, l, es[i]));
            }
            out[i + 1] = y;
        }
        out
    }

    impl Flow {
        /// The profiles for a shell from `r_cmb` to `r_top` (m), the 660 at `r_660`, gravity `g`, the two viscosities.
        pub fn new(r_cmb: f64, r_top: f64, layers: &[(f64, f64)], g: f64) -> Flow {
            // `layers`: from the top down, (the radius of the layer's foot, m; its viscosity, Pa s); eta0 = 1e21 Pa s.
            // Nodes even in x within each layer, every layer boundary a node.
            let eta_up = ETA0;
            let x0 = (r_cmb / r_top).ln();
            let mut bounds: Vec<(f64, f64)> = Vec::new(); // (x of the foot, eta), top down
            for &(rb, eta) in layers {
                let xb = (rb.max(r_cmb) / r_top).ln();
                if xb < 0.0 && bounds.last().is_none_or(|b| xb < b.0) {
                    bounds.push((xb, eta));
                }
                if xb <= x0 {
                    break;
                }
            }
            if bounds.last().is_none_or(|b| b.0 > x0) {
                let eta = layers.last().map_or(ETA0, |l| l.1);
                bounds.push((x0, eta));
            }
            let nl = bounds.len();
            // intervals per layer by its span in x, at least one
            let mut counts = Vec::with_capacity(nl);
            let mut prev = 0.0;
            for &(xb, _) in &bounds {
                counts.push(((NR - 1 - nl) as f64 * (prev - xb) / (0.0 - x0)).floor() as usize + 1);
                prev = xb;
            }
            let mut left = (NR - 1) as i64 - counts.iter().sum::<usize>() as i64;
            let mut i = 0;
            while left > 0 {
                counts[i % nl] += 1;
                left -= 1;
                i += 1;
            }
            // x from the core up
            let mut x = vec![x0];
            let mut es = Vec::with_capacity(NR - 1);
            for k in (0..nl).rev() {
                let (xb, eta) = bounds[k];
                let xt = if k == 0 { 0.0 } else { bounds[k - 1].0 };
                for j in 1..=counts[k] {
                    x.push(xb + (xt - xb) * j as f64 / counts[k] as f64);
                    es.push(eta / ETA0);
                }
            }
            assert_eq!(x.len(), NR);
            let r_m: Vec<f64> = x.iter().map(|v| r_top * v.exp()).collect();
            let mut pol = Vec::new();
            let mut tor = Vec::new();
            let mut load = Vec::new();
            for l in 0..=LMAX {
                let lf = l as f64;
                if l == 0 {
                    pol.push(vec![(0.0, 0.0); NR]);
                    tor.push(vec![0.0; NR]);
                    load.push(vec![vec![(0.0, 0.0); NR]; NR]);
                    continue;
                }
                // bottom: u_r = 0, tau = 0; free (v, sigma)
                let a = pol_up(&x, &es, lf, 0, [0.0, 1.0, 0.0, 0.0]);
                let b = pol_up(&x, &es, lf, 0, [0.0, 0.0, 1.0, 0.0]);
                let top = NR - 1;
                // top: u_r = 0, v = target; solve [a0 b0; a1 b1] [ca cb] = [0 - j0, v - j1]
                let solve = |j: [f64; 4], vt: f64| {
                    let (m00, m01, m10, m11) = (a[top][0], b[top][0], a[top][1], b[top][1]);
                    let det = m00 * m11 - m01 * m10;
                    let (r0, r1) = (-j[0], vt - j[1]);
                    ((r0 * m11 - m01 * r1) / det, (m00 * r1 - m10 * r0) / det)
                };
                let (ca, cb) = solve([0.0; 4], 1.0);
                pol.push((0..NR).map(|i| (ca * a[i][0] + cb * b[i][0], ca * a[i][1] + cb * b[i][1])).collect());
                // toroidal: bottom tau = 0, w free; top w = 1
                let mut ty = vec![[0.0f64; 2]; NR];
                ty[0] = [1.0, 0.0];
                let mut y = ty[0];
                for i in 0..NR - 1 {
                    let h = (x[i + 1] - x[i]) / 8.0;
                    for _ in 0..8 {
                        y = rk4(y, h, &|v| tor_rhs(v, lf, es[i]));
                    }
                    ty[i + 1] = y;
                }
                let sc = 1.0 / ty[top][0];
                tor.push(ty.iter().map(|v| v[0] * sc).collect());
                // a unit mass per area at node j (interior): the radial stress jumps by r_j g / eta0 (x-form, per kg/m2)
                let mut lj = Vec::with_capacity(NR);
                for j in 0..NR {
                    if j == 0 || j == top {
                        lj.push(vec![(0.0, 0.0); NR]);
                        continue;
                    }
                    let jump = pol_up(&x, &es, lf, j, [0.0, 0.0, r_m[j] * g / eta_up, 0.0]);
                    let (ca, cb) = solve(jump[top], 0.0);
                    lj.push((0..NR).map(|i| (ca * a[i][0] + cb * b[i][0] + jump[i][0], ca * a[i][1] + cb * b[i][1] + jump[i][1])).collect());
                }
                load.push(lj);
            }
            let n = (LMAX + 1) * (LMAX + 1);
            Flow { r_m, pol, tor, load, phi: vec![0.0; n], psi: vec![0.0; n], mass: vec![vec![0.0; n]; NR], at: f64::NEG_INFINITY, cu: vec![vec![0.0; n]; NR], cv: vec![vec![0.0; n]; NR], ct: vec![vec![0.0; n]; NR] }
        }

        /// Sum the plates' and the slabs' parts into the per-node coefficients.
        pub fn combine(&mut self) {
            let n = (LMAX + 1) * (LMAX + 1);
            for i in 0..NR {
                for l in 1..=LMAX {
                    let (pu, pv) = self.pol[l][i];
                    let tw = self.tor[l][i];
                    for k in l * l..(l + 1) * (l + 1) {
                        let (mut cu, mut cv) = (self.phi[k] * pu, self.phi[k] * pv);
                        for j in 1..NR - 1 {
                            let f = self.mass[j][k];
                            if f != 0.0 {
                                let (lu, lv) = self.load[l][j][i];
                                // the load's response is m/s per kg/m2: to m/yr
                                cu += f * lu * super::YEAR_S;
                                cv += f * lv * super::YEAR_S;
                            }
                        }
                        self.cu[i][k] = cu;
                        self.cv[i][k] = cv;
                        self.ct[i][k] = self.psi[k] * tw;
                    }
                }
                let _ = n;
            }
        }

        /// The node below radius `r` and the weight of the one above.
        pub fn node(&self, r: f64) -> (usize, f64) {
            let r = r.clamp(self.r_m[0], self.r_m[NR - 1]);
            let mut i = 0;
            while i + 2 < NR && self.r_m[i + 1] < r {
                i += 1;
            }
            let w = ((r - self.r_m[i]) / (self.r_m[i + 1] - self.r_m[i])).clamp(0.0, 1.0);
            (i, w)
        }

        /// The plates' surface velocity (per cell, m/yr, tangent) split into poloidal and toroidal coefficients:
        /// phi_lm = (1/L) sum v . grad Y sr, psi_lm = (1/L) sum v . (rhat x grad Y) sr.
        pub fn set_plates(&mut self, centre: &[V3], sr: &[f64], vel: &[V3]) {
            let n = (LMAX + 1) * (LMAX + 1);
            let (mut phi, mut psi) = (vec![0.0; n], vec![0.0; n]);
            let (mut y, mut gr) = (Vec::new(), Vec::new());
            for c in 0..centre.len() {
                ylm_grad(centre[c], LMAX, &mut y, &mut gr);
                let p = centre[c];
                let v = vel[c];
                let pxv = globe::cross(p, v);
                for i in 1..n {
                    // v . (p x g) = g . (v x p) = -g . (p x v)
                    phi[i] += sr[c] * globe::dot(v, gr[i]);
                    psi[i] -= sr[c] * globe::dot(pxv, gr[i]);
                }
            }
            for l in 1..=LMAX {
                let ll = (l * (l + 1)) as f64;
                for i in l * l..(l + 1) * (l + 1) {
                    phi[i] /= ll;
                    psi[i] /= ll;
                }
            }
            self.phi = phi;
            self.psi = psi;
        }

        /// The slabs in the mantle: each (unit vector, radius m, mass excess kg) laid on its nearest node as mass per area.
        pub fn set_slabs(&mut self, slabs: &[(V3, f64, f64)]) {
            let n = (LMAX + 1) * (LMAX + 1);
            let mut mass = vec![vec![0.0; n]; NR];
            let mut y = Vec::new();
            for &(p, r, kg) in slabs {
                let (i, w) = self.node(r);
                let j = if w < 0.5 { i } else { i + 1 };
                if j == 0 || j == NR - 1 {
                    continue;
                }
                ylm(p, LMAX, &mut y);
                let f = kg / (self.r_m[j] * self.r_m[j]);
                for k in 0..n {
                    mass[j][k] += f * y[k];
                }
            }
            self.mass = mass;
        }

        /// The flow at radius `r` under `p`: (horizontal velocity, a tangent 3-vector, and radial velocity), m/yr.
        pub fn at(&self, p: V3, r: f64) -> (V3, f64) {
            let (i, w) = self.node(r);
            let n = (LMAX + 1) * (LMAX + 1);
            let (mut y, mut gr) = (Vec::new(), Vec::new());
            ylm_grad(p, LMAX, &mut y, &mut gr);
            let (mut vh, mut ur) = ([0.0f64; 3], 0.0);
            for k in 1..n {
                let cu = self.cu[i][k] * (1.0 - w) + self.cu[i + 1][k] * w;
                let cv = self.cv[i][k] * (1.0 - w) + self.cv[i + 1][k] * w;
                let ct = self.ct[i][k] * (1.0 - w) + self.ct[i + 1][k] * w;
                ur += cu * y[k];
                let pxg = globe::cross(p, gr[k]);
                for d in 0..3 {
                    vh[d] += cv * gr[k][d] + ct * pxg[d];
                }
            }
            (vh, ur)
        }
    }

    /// The plates' velocity at every cell, m/yr (tangent 3-vectors).
    pub fn plate_vel(g: &Globe) -> Vec<V3> {
        let r = g.facts.radius_m;
        (0..g.grid.centre.len())
            .map(|c| {
                let v = g.vel(g.parcels[g.owner[c] as usize].plate, g.grid.centre[c]);
                [v[0] * r * 1.0e-6, v[1] * r * 1.0e-6, v[2] * r * 1.0e-6]
            })
            .collect()
    }
}

/// v5 (1): THE POND SPREADS DOWNSTREAM. The steady lubrication equation of a plume's pond under a moving plate (Olson 1990
/// via Ribe 2007 eq. 183: U h_x = sigma lap(h^4) + Q delta, sigma = drho g / (48 eta_p)), its buoyancy lost at the rate
/// 1/tau (Hoggard et al. 2020's swell decay; judgment: as a loss term), is in the units R = (sigma Q^3 tau^4)^(1/8), H = Q
/// tau / R^2 the one-number family Pe h_x = lap(h^4) + delta - h, Pe = U tau / R (DERIVED; `source notes: plumes5.md`
/// 1). Its shapes are solved once on a table of Pe (`shapes`); a plume's pond is the shape at its Pe scaled by R and H, its
/// load drho g h held up by the plate's flexure (`flexed`, a spectral thin plate). Judgments: the source a Gaussian of
/// radius 0.15 R, the grid 0.1 R, the table's Pe 0-16 (past 16 the 16 shape stretched), the field cut where the shape is
/// below 1 % of its peak, at most 256 x 128 cells.
pub mod pancake {
    use super::super::globe::{self, V3};

    /// The table's Pe.
    pub const PE: [f64; 7] = [0.0, 0.5, 1.0, 2.0, 4.0, 8.0, 16.0];
    const DX: f64 = 0.1;
    const SRC_R: f64 = 0.15;

    /// One shape: h~ on a grid x~ from `x0` (downstream +), y~ symmetric, spacing `DX`; its volume (1 when steady) and the
    /// iterations it took.
    #[derive(Clone, Debug)]
    pub struct Shape {
        pub pe: f64,
        pub x0: f64,
        pub nx: usize,
        pub ny: usize,
        pub h: Vec<f64>,
        pub volume: f64,
        pub iters: usize,
        pub residual: f64,
    }

    impl Shape {
        /// h~ at (x~, y~), bilinear; 0 outside.
        pub fn at(&self, x: f64, y: f64) -> f64 {
            let fx = (x - self.x0) / DX;
            let fy = (y + 0.5 * (self.ny - 1) as f64 * DX) / DX;
            if !(fx >= 0.0 && fy >= 0.0) || fx >= (self.nx - 1) as f64 || fy >= (self.ny - 1) as f64 {
                return 0.0;
            }
            let (i, j) = (fx as usize, fy as usize);
            let (a, b) = (fx - i as f64, fy - j as f64);
            let v = |i: usize, j: usize| self.h[j * self.nx + i];
            (v(i, j) * (1.0 - a) + v(i + 1, j) * a) * (1.0 - b) + (v(i, j + 1) * (1.0 - a) + v(i + 1, j + 1) * a) * b
        }

        /// The x~ span and the y~ half-span where the shape stands above `cut` of its peak.
        pub fn extent(&self, cut: f64) -> (f64, f64, f64) {
            let top = self.h.iter().cloned().fold(0.0, f64::max);
            let (mut xa, mut xb, mut yb) = (f64::INFINITY, f64::NEG_INFINITY, 0.0f64);
            for j in 0..self.ny {
                for i in 0..self.nx {
                    if self.h[j * self.nx + i] > cut * top {
                        let x = self.x0 + i as f64 * DX;
                        let y = (j as f64 - 0.5 * (self.ny - 1) as f64) * DX;
                        xa = xa.min(x);
                        xb = xb.max(x);
                        yb = yb.max(y.abs());
                    }
                }
            }
            (xa, xb, yb)
        }
    }

    /// Solve Pe h_x = lap(h^4) + s - h to steady state (pseudo-time, each cell at its own stable step: the steady state is
    /// the same), h = 0 on the edges.
    pub fn solve(pe: f64) -> Shape {
        let (xu, xd, yh) = (4.0, 4.0 + 5.0 * pe, 4.0 + 0.6 * pe.max(0.0).powf(0.2));
        let nx = ((xu + xd) / DX).round() as usize + 1;
        let ny = 2 * (yh / DX).round() as usize + 1;
        let x0 = -xu;
        let yc = 0.5 * (ny - 1) as f64;
        let mut s = vec![0.0; nx * ny];
        let mut tot = 0.0;
        for j in 0..ny {
            for i in 0..nx {
                let (x, y) = (x0 + i as f64 * DX, (j as f64 - yc) * DX);
                let v = (-(x * x + y * y) / (SRC_R * SRC_R)).exp();
                s[j * nx + i] = v;
                tot += v * DX * DX;
            }
        }
        for v in s.iter_mut() {
            *v /= tot;
        }
        let mut h = vec![0.0; nx * ny];
        let mut u = vec![0.0; nx * ny];
        let mut nh = h.clone();
        let inv = 1.0 / (DX * DX);
        let mut iters = 0;
        let mut residual = f64::INFINITY;
        while iters < 400_000 {
            for k in 0..h.len() {
                let x = h[k] * h[k];
                u[k] = x * x;
            }
            let mut rmax = 0.0f64;
            for j in 1..ny - 1 {
                for i in 1..nx - 1 {
                    let k = j * nx + i;
                    let lap = (u[k + 1] + u[k - 1] + u[k + nx] + u[k - nx] - 4.0 * u[k]) * inv;
                    let adv = pe * (h[k] - h[k - 1]) / DX;
                    let r = lap - adv + s[k] - h[k];
                    let hm = h[k].max(h[k + 1]).max(h[k - 1]).max(h[k + nx]).max(h[k - nx]);
                    let d = 4.0 * hm * hm * hm;
                    let dt = 0.45 / (8.0 * d * inv + pe / DX + 1.0);
                    nh[k] = (h[k] + dt * r).max(0.0);
                    rmax = rmax.max(r.abs());
                }
            }
            std::mem::swap(&mut h, &mut nh);
            iters += 1;
            residual = rmax;
            if iters % 500 == 0 && rmax < 1.0e-6 {
                break;
            }
        }
        let volume = h.iter().sum::<f64>() * DX * DX;
        Shape { pe, x0, nx, ny, h, volume, iters, residual }
    }

    /// The table, solved once.
    pub fn shapes() -> &'static Vec<Shape> {
        static S: std::sync::OnceLock<Vec<Shape>> = std::sync::OnceLock::new();
        S.get_or_init(|| PE.iter().map(|&pe| solve(pe)).collect())
    }

    /// h~ at Pe (linear between the table's Pe; past the last, the last stretched downstream by Pe / 16 and thinned by as
    /// much: judgment, the decay length grows as Pe and the volume is kept).
    pub fn h_at(pe: f64, x: f64, y: f64) -> f64 {
        let t = shapes();
        let last = PE[PE.len() - 1];
        if pe > last {
            let s = pe / last;
            return t[PE.len() - 1].at(x / s, y) / s;
        }
        let pe = pe.clamp(0.0, last);
        let k = PE.iter().position(|&p| p >= pe).unwrap_or(PE.len() - 1);
        if k == 0 || PE[k] == pe {
            return t[k].at(x, y);
        }
        let w = (pe - PE[k - 1]) / (PE[k] - PE[k - 1]);
        t[k - 1].at(x, y) * (1.0 - w) + t[k].at(x, y) * w
    }

    /// In-place radix-2 FFT (`re`, `im` of a power-of-two length); `inv` the inverse (scaled by 1/n).
    pub fn fft(re: &mut [f64], im: &mut [f64], inv: bool) {
        let n = re.len();
        let mut j = 0;
        for i in 1..n {
            let mut bit = n >> 1;
            while j & bit != 0 {
                j ^= bit;
                bit >>= 1;
            }
            j |= bit;
            if i < j {
                re.swap(i, j);
                im.swap(i, j);
            }
        }
        let mut len = 2;
        while len <= n {
            let ang = 2.0 * std::f64::consts::PI / len as f64 * if inv { 1.0 } else { -1.0 };
            let (wr, wi) = (ang.cos(), ang.sin());
            let mut i = 0;
            while i < n {
                let (mut cr, mut ci) = (1.0, 0.0);
                for k in 0..len / 2 {
                    let (ar, ai) = (re[i + k], im[i + k]);
                    let (br, bi) = (re[i + k + len / 2], im[i + k + len / 2]);
                    let (tr, ti) = (br * cr - bi * ci, br * ci + bi * cr);
                    re[i + k] = ar + tr;
                    im[i + k] = ai + ti;
                    re[i + k + len / 2] = ar - tr;
                    im[i + k + len / 2] = ai - ti;
                    let c = cr * wr - ci * wi;
                    ci = cr * wi + ci * wr;
                    cr = c;
                }
                i += len;
            }
            len <<= 1;
        }
        if inv {
            for k in 0..n {
                re[k] /= n as f64;
                im[k] /= n as f64;
            }
        }
    }

    /// The deflection (m, up) of a thin elastic plate of rigidity `d_nm` over a fluid of restoring weight `kg` (Pa/m) under
    /// an upward load `p` (Pa) on an `nx` x `ny` grid of spacing `dx` m (powers of two; periodic): w(k) = p(k) / (kg + D k^4).
    pub fn flexed(p: &[f64], nx: usize, ny: usize, dx: f64, d_nm: f64, kg: f64) -> Vec<f64> {
        let mut re = p.to_vec();
        let mut im = vec![0.0; p.len()];
        // rows then columns
        let (mut rr, mut ri) = (vec![0.0; nx], vec![0.0; nx]);
        for j in 0..ny {
            rr.copy_from_slice(&re[j * nx..(j + 1) * nx]);
            ri.copy_from_slice(&im[j * nx..(j + 1) * nx]);
            fft(&mut rr, &mut ri, false);
            re[j * nx..(j + 1) * nx].copy_from_slice(&rr);
            im[j * nx..(j + 1) * nx].copy_from_slice(&ri);
        }
        let (mut cr, mut ci) = (vec![0.0; ny], vec![0.0; ny]);
        let kx = |i: usize, n: usize| 2.0 * std::f64::consts::PI * (if i <= n / 2 { i as f64 } else { i as f64 - n as f64 }) / (n as f64 * dx);
        for i in 0..nx {
            for j in 0..ny {
                cr[j] = re[j * nx + i];
                ci[j] = im[j * nx + i];
            }
            fft(&mut cr, &mut ci, false);
            for j in 0..ny {
                let k2 = kx(i, nx).powi(2) + kx(j, ny).powi(2);
                let f = 1.0 / (kg + d_nm * k2 * k2);
                cr[j] *= f;
                ci[j] *= f;
            }
            fft(&mut cr, &mut ci, true);
            for j in 0..ny {
                re[j * nx + i] = cr[j];
                im[j * nx + i] = ci[j];
            }
        }
        for j in 0..ny {
            rr.copy_from_slice(&re[j * nx..(j + 1) * nx]);
            ri.copy_from_slice(&im[j * nx..(j + 1) * nx]);
            fft(&mut rr, &mut ri, true);
            re[j * nx..(j + 1) * nx].copy_from_slice(&rr);
        }
        re
    }

    /// v6: what a pond is built from (`Pancake::build`'s arguments): kept with it so a record can rebuild it bit for bit
    /// without holding its grid (`Plumes::swells`).
    #[derive(Clone, Copy, Debug, Default, PartialEq)]
    pub struct Args {
        pub q: f64,
        pub drho: f64,
        pub eta_p: f64,
        pub u: f64,
        pub tau_s: f64,
        pub g: f64,
        pub d_nm: f64,
        pub kg: f64,
        pub top: V3,
        pub dir: V3,
        pub now: f64,
    }

    impl Args {
        /// The pond these arguments build.
        pub fn build(&self) -> Option<Pancake> {
            Pancake::build(self.q, self.drho, self.eta_p, self.u, self.tau_s, self.g, self.d_nm, self.kg, self.top, self.dir, self.now)
        }
    }

    /// A plume's swell now: the flexed dome (water-loaded m) on a local grid in the hot spot's tangent plane, x along the
    /// plate's motion (downstream +), y to its left.
    #[derive(Clone, Debug, Default)]
    pub struct Pancake {
        /// v6: what it was built from.
        pub args: Args,
        pub at: f64,
        pub top: V3,
        pub ex: V3,
        pub ey: V3,
        pub x0: f64,
        pub y0: f64,
        pub dx: f64,
        pub nx: usize,
        pub ny: usize,
        pub w: Vec<f64>,
        /// R (m), H (m), Pe, the flexural parameter (m), and what is measured on it: peak (m), the full width at half and at a
        /// tenth of the peak across the plate's motion at the section that carries the most (m), that section's area
        /// (m2), the width of a sine of the peak's height and that area (King & Adam's W: area / (2/pi peak)), the
        /// volume (m3, water-loaded), how far downstream that section is (m).
        pub r_m: f64,
        pub h_m: f64,
        pub pe: f64,
        pub alpha_m: f64,
        pub peak_m: f64,
        pub fwhm_m: f64,
        pub w10_m: f64,
        pub section_m2: f64,
        pub w_sine_m: f64,
        pub volume_m3: f64,
        pub x_section_m: f64,
    }

    impl Pancake {
        /// Build it: volume flux `q` (m3/s), the pond's density deficit `drho` (kg/m3), its viscosity `eta_p`, its speed `u`
        /// (m/s), the decay time `tau_s`, gravity, the plate's rigidity `d_nm`, the restoring weight `kg`, the hot spot and
        /// the downstream direction (a unit tangent there, or zero).
        #[allow(clippy::too_many_arguments)]
        pub fn build(q: f64, drho: f64, eta_p: f64, u: f64, tau_s: f64, g: f64, d_nm: f64, kg: f64, top: V3, dir: V3, now: f64) -> Option<Pancake> {
            if !(q > 0.0 && drho > 0.0 && eta_p > 0.0) {
                return None;
            }
            let sigma = drho * g / (48.0 * eta_p);
            let r = (sigma * q.powi(3)).powf(0.125) * tau_s.sqrt();
            let h = q * tau_s / (r * r);
            let pe = u.max(0.0) * tau_s / r;
            // the frame: downstream along the plate, or east if it stands still
            let ex = {
                let d = globe::dot(dir, top);
                let v = [dir[0] - d * top[0], dir[1] - d * top[1], dir[2] - d * top[2]];
                if globe::dot(v, v) > 1e-20 { globe::norm(v) } else { super::flow::basis(top).0 }
            };
            let ey = globe::cross(top, ex);
            let alpha = (4.0 * d_nm / kg).powf(0.25);
            // the shape's extent at this Pe (the bracketing shapes' union), and a margin of three flexural parameters
            let t = shapes();
            let pc = pe.clamp(0.0, PE[PE.len() - 1]);
            let k = PE.iter().position(|&p| p >= pc).unwrap_or(PE.len() - 1);
            let (mut xa, mut xb, mut yb) = t[k].extent(1.0e-2);
            if k > 0 && pe <= PE[PE.len() - 1] {
                let e = t[k - 1].extent(1.0e-2);
                xa = xa.min(e.0);
                xb = xb.max(e.1);
                yb = yb.max(e.2);
            }
            if pe > PE[PE.len() - 1] {
                let s = pe / PE[PE.len() - 1];
                xa *= s;
                xb *= s;
            }
            let m = 3.0 * alpha;
            let (lx, ly) = ((xb - xa) * r + 2.0 * m, 2.0 * yb * r + 2.0 * m);
            // judgment: 128 x 64 cells, doubled while a cell is coarser than the flexural parameter (to 256 x 128)
            let (mut nx, mut ny) = (128usize, 64usize);
            while (lx / nx as f64).max(ly / ny as f64) > alpha && nx < 256 {
                nx *= 2;
                ny *= 2;
            }
            let dx = (lx / nx as f64).max(ly / ny as f64);
            let x0 = xa * r - m;
            let y0 = -0.5 * ny as f64 * dx;
            let mut p = vec![0.0; nx * ny];
            for j in 0..ny {
                for i in 0..nx {
                    let (x, y) = (x0 + (i as f64 + 0.5) * dx, y0 + (j as f64 + 0.5) * dx);
                    p[j * nx + i] = drho * g * h * h_at(pe, x / r, y / r);
                }
            }
            let w = flexed(&p, nx, ny, dx, d_nm, kg);
            let args = Args { q, drho, eta_p, u, tau_s, g, d_nm, kg, top, dir, now };
            let mut pc = Pancake { args, at: now, top, ex, ey, x0, y0, dx, nx, ny, w, r_m: r, h_m: h, pe, alpha_m: alpha, ..Pancake::default() };
            pc.measure();
            Some(pc)
        }

        fn measure(&mut self) {
            let (nx, ny, dx) = (self.nx, self.ny, self.dx);
            self.peak_m = self.w.iter().cloned().fold(0.0, f64::max);
            self.volume_m3 = self.w.iter().map(|v| v.max(0.0)).sum::<f64>() * dx * dx;
            let mut best = (0usize, 0.0f64);
            for i in 0..nx {
                let a: f64 = (0..ny).map(|j| self.w[j * nx + i].max(0.0)).sum::<f64>() * dx;
                if a > best.1 {
                    best = (i, a);
                }
            }
            let i = best.0;
            self.section_m2 = best.1;
            self.x_section_m = self.x0 + (i as f64 + 0.5) * dx;
            let col: Vec<f64> = (0..ny).map(|j| self.w[j * nx + i]).collect();
            let top = col.iter().cloned().fold(0.0, f64::max);
            let width = |f: f64| {
                // the outermost crossings of f x the section's top (linear between cells)
                let lvl = f * top;
                let (mut lo, mut hi) = (None, None);
                for j in 0..ny - 1 {
                    let (a, b) = (col[j], col[j + 1]);
                    if (a - lvl) * (b - lvl) <= 0.0 && a != b {
                        let y = j as f64 + (lvl - a) / (b - a);
                        if lo.is_none() {
                            lo = Some(y);
                        }
                        hi = Some(y);
                    }
                }
                match (lo, hi) {
                    (Some(a), Some(b)) => (b - a) * dx,
                    _ => 0.0,
                }
            };
            self.fwhm_m = width(0.5);
            self.w10_m = width(0.1);
            self.w_sine_m = if top > 0.0 { self.section_m2 / (2.0 / std::f64::consts::PI * top) } else { 0.0 };
        }

        /// v6: the swell (water-loaded m) at `x` m downstream of the hot spot and `y` m to its left, in its own frame.
        pub fn local(&self, x: f64, y: f64) -> f64 {
            let fx = (x - self.x0) / self.dx - 0.5;
            let fy = (y - self.y0) / self.dx - 0.5;
            if !(fx >= 0.0 && fy >= 0.0) || fx >= (self.nx - 1) as f64 || fy >= (self.ny - 1) as f64 {
                return 0.0;
            }
            let (i, j) = (fx as usize, fy as usize);
            let (a, b) = (fx - i as f64, fy - j as f64);
            let w = |i: usize, j: usize| self.w[j * self.nx + i];
            (w(i, j) * (1.0 - a) + w(i + 1, j) * a) * (1.0 - b) + (w(i, j + 1) * (1.0 - a) + w(i + 1, j + 1) * a) * b
        }

        /// The swell (water-loaded m) at a point of the sphere (unit vector) on a planet of radius `r`, with the hot spot now
        /// at `top` (the field moves with it; the axes are carried to its tangent plane).
        pub fn at(&self, p: V3, top: V3, r: f64) -> f64 {
            let c = globe::dot(p, top);
            let reach = ((self.nx as f64).max(self.ny as f64) * self.dx + self.x0.abs()) / r;
            if c < reach.min(std::f64::consts::PI).cos() {
                return 0.0;
            }
            let v = [p[0] - c * top[0], p[1] - c * top[1], p[2] - c * top[2]];
            let s = globe::dot(v, v).sqrt();
            let d = globe::angle(p, top) * r;
            let (x, y) = if s > 0.0 { (d * globe::dot(v, self.ex) / s, d * globe::dot(v, self.ey) / s) } else { (0.0, 0.0) };
            let fx = (x - self.x0) / self.dx - 0.5;
            let fy = (y - self.y0) / self.dx - 0.5;
            if !(fx >= 0.0 && fy >= 0.0) || fx >= (self.nx - 1) as f64 || fy >= (self.ny - 1) as f64 {
                return 0.0;
            }
            let (i, j) = (fx as usize, fy as usize);
            let (a, b) = (fx - i as f64, fy - j as f64);
            let w = |i: usize, j: usize| self.w[j * self.nx + i];
            (w(i, j) * (1.0 - a) + w(i + 1, j) * a) * (1.0 - b) + (w(i, j + 1) * (1.0 - a) + w(i + 1, j + 1) * a) * b
        }
    }
}

#[cfg(test)]
#[path = "../../tests/world/plumes__tests.rs"]
mod tests;
