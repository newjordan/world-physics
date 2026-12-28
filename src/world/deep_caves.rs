//! DEEP SYSTEMS: the caves that go DOWN (12-08; operator: "caves that can extend all the way down to the magma",
//! "players can dig down into the crust very very deep").
//!
//! The karst networks the realm has (`fluids`: a cave where a SOLUBLE bed stands open, `voxel::passages` laying its
//! passages in one flat band at that bed's top) are the crust's first storey. They are horizontal by construction: a
//! band tens of metres thick, joined to a neighbour only where the bands overlap. Nothing in them descends, and the
//! realm's 21,859 networks are all in the upper few hundred metres (the 12-08 regional map).
//!
//! A DEEP SYSTEM is the second kind of cave. It hangs off a karst network that has a way in (`Cave::mouth`) and it
//! DESCENDS: from the network's floor a shaft steps down through the strata in FLIGHTS, each flight a steeply dipping
//! passage and the level at its foot, as a real deep cave does (the Hirlatzhöhle: 1,560 m of vertical range behind a
//! single entrance; Sistema Huautla: 1,560 m). What ends it is not a typed depth but the column's own physics
//! (`deep::limit_under`): the depth where the rock's ductile strength falls below its brittle strength, and cavities
//! close. That is the roof of what flows: the limit IS "as far as the magma".
//!
//! THE DENSE GAS IS LOAD-BEARING HERE (operator's concept, `deep` §5). The fluid in the cavity carries part of the
//! load by its own pressure, and a heavy gas brings pressure to depth sooner than air does (`Fluid::pressure_mpa`).
//! A deep system is a TRAP: its shaft is a sump, and a gas heavier than air sinks into it and stays. So a system that
//! holds the heavy gas stands open kilometres deeper than one open to the sky, and the gas's presence is the difference
//! between a cave that ends at a few kilometres and one that reaches the transition. The deepest places in this world
//! are reachable BECAUSE the gas holds the roof up.
//!
//! What this module lays out is GEOMETRY bounded by physics: where the flights go and how far. It does not touch the
//! voxels. The voxel world's floor (`voxel::Spec::z_floor_m`, -6,000 m today) is raised by the caller when a system
//! goes deeper: see `Voxels::deep_spec`.
use super::deep::{limit_under, ColumnPhysics, Fluid, Limit, TECTONIC_EDS_1_S};
use super::fluids::Cave;

/// How a deep system descends. Judgment, from what deep caves do: a flight is steep (a shaft or a steeply dipping
/// bedding plane, 50-80 degrees), its level at the foot is near-flat and short, and the next flight leaves from the
/// level's far end.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Form {
    /// A flight's dip below horizontal, degrees.
    pub dip_deg: f64,
    /// A level's length at a flight's foot, m.
    pub level_m: f64,
    /// The shaft's clear width, m (a flight is one passage: a tube wider than tall, as the karst trunk is).
    pub width_m: f64,
    /// Its clear height, m.
    pub height_m: f64,
    /// How far one flight falls before its level, m (a pitch: a shaft's pitch in a deep cave is tens to a couple of
    /// hundred metres; the Hirlatzhöhne's deepest single shaft is 490 m).
    pub fall_m: f64,
    /// The share of the way to the limit a system reaches: the last flight stops short of the crossing by this margin
    /// (rock near the transition creeps: a passage there closes in years, not ages. `judgment:` 0.9).
    pub reach: f64,
}

impl Default for Form {
    fn default() -> Self {
        Form { dip_deg: 65.0, level_m: 180.0, width_m: 6.0, height_m: 4.5, fall_m: 320.0, reach: 0.9 }
    }
}

/// One flight of a deep system: a straight piece of passage between two ends (map metres and height against the sea).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Flight {
    pub a: [f64; 3],
    pub b: [f64; 3],
    /// Which flight down the system it is (0 the first).
    pub n: u32,
}

/// A deep system laid out under one karst network.
#[derive(Clone, Debug, PartialEq)]
pub struct System {
    /// The karst network it hangs off.
    pub cave: Cave,
    /// The flights, top to bottom; the level passages are pieces too (a flat piece at each foot).
    pub flights: Vec<Flight>,
    /// The floor of the last flight, m against today's sea: the deepest place a player can stand in this system.
    pub z_bottom_m: f64,
    /// The column's cavity limit, m below the ground: where the rock begins to flow. `flights` never pass it.
    pub z_bdt_m: f64,
    /// The fluid in the cavity, and whether the system holds the heavy gas (it sank in and stayed: a deeper system).
    pub fluid: Fluid,
    pub holds_gas: bool,
    /// The system's own breath, kg/s: the mass flow its fluid gives itself by its weight through the system's shaft
    /// (`thermosiphon_kg_s`: a loop open at the mouth and at its lowest level). The heavy gas breathes `rho` times
    /// harder than air. It cools the passages people keep; it does NOT move the cavity limit (the rock flows where it
    /// flows: `the_gas_breathes_by_its_own_weight`).
    pub breath_kg_s: f64,
    /// The flights' tube, m.
    pub width_m: f64,
    pub height_m: f64,
}

/// The distance between two points, m.
fn len_m(a: &[f64; 3], b: &[f64; 3]) -> f64 {
    ((b[0] - a[0]).powi(2) + (b[1] - a[1]).powi(2) + (b[2] - a[2]).powi(2)).sqrt()
}

/// The gas of a deep system: the operator's heavy gas. Its molar mass is NOT DECIDED (`deep` §5); 0.100 kg/mol is the
/// value `the_dense_gas_opens_the_cool_crust` pins the effect with (about 3.4x air: within what real dense gases reach,
/// and it must be BREATHABLE, which sets its composition apart from any real one).
pub const HEAVY_GAS: Fluid = Fluid { molar_kg_mol: 0.100, p0_mpa: 0.101325, t_k: 288.0 };

/// Does a karst network carry a deep system? Only a network with a way in (`Cave::mouth`): a player must be able to
/// walk to the top of the shaft. And a flooded network's shaft would be a water-filled sump: the system still
/// exists below it, but the way down is diving. Both are laid out; the caller says which it wants.
pub fn hangs_off(c: &Cave) -> bool {
    c.mouth
}

/// Lay out the deep system under one karst network: from the network's floor at its cell's middle, down through the
/// column to the limit the physics sets.
///
/// * `c` the karst network (its `depth` is the band's top below the ground, its `thick` the band).
/// * `ground_m` the ground's height at the cell's middle, m against today's sea.
/// * `ph` the column's physics (the geotherm under this crust: `Geotherm::under_realm`).
/// * `gas` whether the system holds the heavy gas (sinks into the shaft and stays: the fluid is then `HEAVY_GAS`, else
///   the world's air).
/// * `form` how it descends.
///
/// The limit is asked with `Fluid::HEAVY_GAS` when the system holds the gas and `Fluid::AIR` when it does not, so a
/// gas-holding system's flights reach deeper by exactly the difference the physics gives (never a typed number).
pub fn lay(c: &Cave, ground_m: f64, ph: &dyn ColumnPhysics, gravity_m_s2: f64, gas: bool, form: &Form) -> System {
    let fluid = if gas { HEAVY_GAS } else { Fluid::AIR };
    let lim: Limit = limit_under(ph, &fluid, gravity_m_s2, TECTONIC_EDS_1_S, 120_000.0, 250.0);
    let z_bdt_m = lim.z_bdt_m;
    // the top: the karst band's floor at the cell's middle
    let (cx, cy) = ((f64::from(c.at.0) + 0.5) * super::voxel::CELL_M, (f64::from(c.at.1) + 0.5) * super::voxel::CELL_M);
    let z_top_m = ground_m - f64::from(c.depth) - f64::from(c.thick);
    // the deepest floor: a share of the way to the crossing (rock at the crossing creeps shut)
    let z_stop_m = ground_m - z_bdt_m * form.reach;
    let dip = form.dip_deg.to_radians();
    let mut flights = Vec::new();
    let mut at = [cx, cy, z_top_m];
    let (mut bearing, mut n) = (0.0f64, 0u32);
    let mut z_bottom_m = z_top_m;
    // each flight: down the dip from where the last ended; its length is set so it falls a flight's worth, and the
    // flight is cut short when its foot would pass the stop
    while z_bottom_m > z_stop_m + 1.0 {
        let fall: f64 = form.fall_m.min(z_bottom_m - z_stop_m);
        let len = fall / dip.sin();
        let (ux, uy) = (bearing.cos(), bearing.sin());
        let b = [at[0] + ux * len * dip.cos(), at[1] + uy * len * dip.cos(), at[2] - fall];
        flights.push(Flight { a: at, b, n });
        at = b;
        z_bottom_m = at[2];
        n += 1;
        if z_bottom_m <= z_stop_m + 1.0 {
            break;
        }
        // the level at the foot: flat, its length along a bearing that turns 90 degrees each time (a switchback)
        bearing += std::f64::consts::FRAC_PI_2;
        let (lx, ly) = (bearing.cos(), bearing.sin());
        let e = [at[0] + lx * form.level_m, at[1] + ly * form.level_m, at[2]];
        flights.push(Flight { a: at, b: e, n });
        at = e;
        n += 1;
    }
    // the system's own breath: its fluid's weight driving a loop through its shaft, from the mouth to the floor.
    // The flow section is the shaft's (a passage `width_m` by `height_m`), its hydraulic diameter four times the area
    // over the wetted perimeter. The air's viscosity is used for both fluids (`judgment:` the heavy gas's is not
    // decided; a dense gas's is within a factor of two of air's and the flow goes as its square root).
    let reach_m = (z_top_m - z_bottom_m).max(0.0);
    let area = form.width_m * form.height_m;
    let perim = 2.0 * (form.width_m + form.height_m);
    let visc = 1.1e-5;
    let breath_kg_s = thermosiphon_kg_s(&fluid, ph, gravity_m_s2, reach_m, 4.0 * area / perim, area, visc);
    System { cave: *c, flights, z_bottom_m, z_bdt_m, fluid, holds_gas: gas, breath_kg_s, width_m: form.width_m, height_m: form.height_m }
}

impl System {
    /// The system as PASSAGES, in the shape every other cave passage has (`voxel::Seg`): one per piece (a flight or a
    /// level), the system's clear width and height, a natural tube (no canyon, no arch), and DRY: the deep is cut off
    /// from the water table. A passage here holds air or the heavy gas, never water, whatever the karst it hangs off.
    /// This is the seam the renderers and the game read: a deep passage is a passage.
    pub fn segs(&self) -> Vec<super::voxel::Seg> {
        self.flights
            .iter()
            .map(|f| super::voxel::Seg {
                a: f.a,
                b: f.b,
                w: self.width_m,
                h: self.height_m,
                canyon: 0.0,
                arch: 0.0,
                table: f64::NEG_INFINITY,
            })
            .collect()
    }
}

/// Where a HOME can be kept: the deepest height in a column at which the rock is cool enough to live in. The structural
/// limit (`z_bdt_m`) says where a cavity CLOSES; this says where it is too hot to inhabit. Two different bounds, and
/// between them lies the world's deep frontier: caves that exist, that a player can reach, where nobody can settle.
///
/// `t_max_k` is the warmest a home can be kept (judgment: 313 K, 40 C, a hot mine's working face; the deepest mines on
/// Earth stop near 323 K for rock temperature, and their air is refrigerated: 330 K is the limit of refrigerated work).
/// Below it the passage is a furnace: crossable with preparation, not a place to keep a kingdom.
pub const HOME_T_MAX_K: f64 = 313.0;

/// The mass flow a deep system's own gas gives itself, kg/s: THE THERMOSIPHON.
///
/// No fan drives a natural cave. What does is the gas's own weight, and this is where the heavy gas earns its keep a
/// second time. A shaft open top and bottom, warmed by the rock toward the geotherm, is a column of gas lighter than
/// the gas at the mouth by `rho dT / T`; beside it a second way down (the karst's own passages, a level to another
/// mouth) holds gas at the surface's temperature. The two columns stand on the same floor and the same air, so the
/// difference in their weights is a pressure that drives a loop: cold gas down one way, warm up the other.
///
///   drive   = `g · rho · (dT / T) · H`                      the weights of a cold and a warm column, Pa
///   loss    = `f · (L / d_h) · (rho v^2 / 2)`               Darcy-Weisbach; `f = 64 / Re` while laminar, else the
///                                                           turbulent `0.316 / Re^0.25` (Blasius: a rough rock
///                                                           shaft's friction at these speeds)
///   solved  = the `v` at which the two balance, then `mdot = rho · A · v`.
///
/// The flow is an EQUILIBRIUM, as `Ventilated`'s is. (A first draft balanced the drive against LAMINAR friction alone
/// and got five million kg/s down a 3 m shaft: the laminar balance leaves `v` proportional to `d^2` with no depth to
/// check it, and the speed it gives is kilometres a second, where the flow is anything but laminar. The test's
/// printed Reynolds number is what catches this: `the_gas_breathes_by_its_own_weight`.)
///
/// * `fluid` the gas in the shaft (its density from the ideal gas law at its own surface pressure).
/// * `ph` the column's still physics (the geotherm the gas is warmed toward).
/// * `depth_m` the loop's height: the system's floor below the mouth.
/// * `d_h_m` the shaft's hydraulic diameter, m; `area_m2` its flow area; `visc_pa_s` the gas's dynamic viscosity.
pub fn thermosiphon_kg_s(fluid: &Fluid, ph: &dyn ColumnPhysics, gravity_m_s2: f64, depth_m: f64, d_h_m: f64, area_m2: f64, visc_pa_s: f64) -> f64 {
    if depth_m <= 0.0 || d_h_m <= 0.0 || area_m2 <= 0.0 || visc_pa_s <= 0.0 {
        return 0.0;
    }
    let r_specific = 8.314462618 / fluid.molar_kg_mol;
    // the gas's density at its own surface pressure and temperature (the ideal gas law)
    let rho = fluid.p0_mpa * 1.0e6 / (r_specific * fluid.t_k);
    // how warm the rising column has grown: the rock's mean over the loop, less the inlet
    let t_in = ph.temperature_k(0.0);
    let mut t_mean = 0.0;
    let n = 64;
    for i in 0..n {
        t_mean += ph.temperature_k(depth_m * (i as f64 + 0.5) / n as f64);
    }
    t_mean /= n as f64;
    let d_t = (t_mean - t_in).max(0.0);
    if d_t <= 0.0 {
        return 0.0;
    }
    let drive_pa = rho * gravity_m_s2 * (d_t / fluid.t_k) * depth_m;
    // the friction factor at the speed in question (64/Re laminar, Blasius turbulent) and the loss it gives
    let f_at = |re: f64| if re < 2000.0 { 64.0 / re.max(1e-9) } else { (0.316 / re.max(2000.0).powf(0.25)).max(64.0 / 2000.0) };
    let loss_at = |v: f64| {
        let re = rho * v.max(1e-6) * d_h_m / visc_pa_s;
        f_at(re) * (depth_m / d_h_m) * (rho * v * v * 0.5)
    };
    // solve loss(v) = drive by bisection: the loss rises with v, from 0
    let (mut lo, mut hi) = (0.0, 1.0);
    while loss_at(hi) < drive_pa && hi < 1.0e4 {
        hi *= 2.0;
    }
    for _ in 0..80 {
        let mid = 0.5 * (lo + hi);
        if loss_at(mid) < drive_pa { lo = mid } else { hi = mid }
    }
    let v = 0.5 * (lo + hi);
    rho * area_m2 * v
}

/// The depth below the ground at which the column reaches `t_max_k`, m: the floor of the habitable strata. Where the
/// geotherm never gets that warm within `z_max_m`, the habitable floor is that depth (nowhere too hot).
pub fn habitable_floor_m(ph: &dyn ColumnPhysics, t_max_k: f64, z_max_m: f64) -> f64 {
    // the geotherm is monotonic in depth (Fourier: T rises with z), so the crossing is found by halving
    if ph.temperature_k(0.0) >= t_max_k {
        return 0.0;
    }
    if ph.temperature_k(z_max_m) <= t_max_k {
        return z_max_m;
    }
    let (mut lo, mut hi) = (0.0, z_max_m);
    while hi - lo > 1.0 {
        let mid = 0.5 * (lo + hi);
        if ph.temperature_k(mid) <= t_max_k { lo = mid } else { hi = mid }
    }
    0.5 * (lo + hi)
}

/// A column whose cavities are VENTILATED: cold gas from the surface moves down through them and carries the rock's
/// heat away. (12-08: an earlier draft modelled steady convection to the gas's adiabatic lapse rate, `g/cp`, 9.76 K/km for
/// air. The test caught the premise: a cool craton's CONDUCTIVE gradient is 11.8 K/km, already near adiabatic, so an
/// adiabatic column deepens the habitable floor by 440 m and no more. That is a true result and it rules the mechanism
/// out: steady convection is NOT why deep mines are workable at 3-4 km.)
///
/// What does it is VENTILATION, and its limit is an EQUILIBRIUM, not a free lunch. A second draft warmed the air only by
/// the region's surface heat flow and got "cold to 200 km", which is wrong: a passage sunk in hot rock draws heat from the
/// rock AROUND it far faster than the regional flux, because a cold hole in warm rock makes a steep local gradient.
/// The passage settles where the two agree:
///
///   heat conducted into the passage from the surrounding rock  =  heat carried out by the air
///   `U · perim · (T_still - T_passage) · L`                   =  `mdot · cp · (T_out - T_in)`
///
/// with `U` the surrounding rock's effective heat-transfer coefficient to the passage (W/m2/K): conduction from the rock
/// through a thermally disturbed zone of a few metres around it. A cold passage at depth cools the rock beside it, the
/// zone grows, and `U` falls with time; `U` here is its long-run value, the rock's conductivity over the zone's radius.
/// (Judgment: a disturbed zone of 3 m, `U = k / r` = 1.1 W/m2/K for the crust's 3.3 W/m/K.)
///
/// The result is a passage temperature between the surface's and the still rock's, set by how much air is spent on it.
pub struct Ventilated<'a> {
    /// The rock: its load, its creep and its conductive profile (the no-flow limit, and the temperature a dead end
    /// with no through-flow returns to as the rock around it re-warms).
    pub rock: &'a dyn ColumnPhysics,
    /// The surrounding rock's heat-transfer coefficient to the passage, W/m2/K (its conductivity over the radius of the
    /// thermally disturbed zone around the passage).
    pub u_w_m2k: f64,
    /// The ventilating gas's mass flow down THIS passage, kg/s (a kingdom's downcast split among its workings).
    pub mdot_kg_s: f64,
    /// Its specific heat at constant pressure, J/kg/K (air: 1005).
    pub cp_j_kg_k: f64,
    /// The passage's perimeter, m (a wetted perimeter: what the gas flows over).
    pub perim_m: f64,
}

impl ColumnPhysics for Ventilated<'_> {
    fn temperature_k(&self, z_m: f64) -> f64 {
        let still = self.rock.temperature_k(z_m);
        if self.mdot_kg_s <= 0.0 || self.cp_j_kg_k <= 0.0 || self.u_w_m2k <= 0.0 {
            return still;
        }
        // the air enters at the surface temperature and is drawn down toward the still rock's as it goes: the number of
        // transfer units over the depth travelled, and the approach it buys
        let t_in = self.rock.temperature_k(0.0);
        let ntu = self.u_w_m2k * self.perim_m * z_m / (self.mdot_kg_s * self.cp_j_kg_k);
        t_in + (still - t_in) * (1.0 - (-ntu).exp())
    }
    fn mean_density_kg_m3(&self, z_m: f64) -> f64 {
        self.rock.mean_density_kg_m3(z_m)
    }
    fn creep(&self, z_m: f64) -> super::deep::Creep {
        self.rock.creep(z_m)
    }
}

impl Ventilated<'_> {
    /// The same rock and air, split among `ways` passages: each gets `1/ways` of the flow, and the air reaches the
    /// rock's temperature that much sooner. A kingdom's warren: the air is spent as it divides.
    pub fn split(&self, ways: u32) -> Ventilated<'_> {
        Ventilated { rock: self.rock, u_w_m2k: self.u_w_m2k, mdot_kg_s: self.mdot_kg_s / f64::from(ways.max(1)), cp_j_kg_k: self.cp_j_kg_k, perim_m: self.perim_m }
    }

    /// The temperature this column settles to where the air does NOT reach: the still rock's.
    pub fn still_k(&self, z_m: f64) -> f64 {
        self.rock.temperature_k(z_m)
    }

    /// The depth at which the air has come halfway to the still rock's temperature, m: the ventilation's REACH. Below
    /// it the passage is more rock than surface, and a home there is a home in a warm passage whatever the fan does.
    pub fn reach_m(&self) -> f64 {
        if self.u_w_m2k <= 0.0 || self.perim_m <= 0.0 || self.mdot_kg_s <= 0.0 || self.cp_j_kg_k <= 0.0 {
            return 0.0;
        }
        std::f64::consts::LN_2 * self.mdot_kg_s * self.cp_j_kg_k / (self.u_w_m2k * self.perim_m)
    }
}

/// The rock's long-run heat-transfer coefficient to a passage, W/m2/K: its conductivity over the radius of the thermally
/// disturbed zone around the passage. `judgment:` a zone of 3 m.
pub fn rock_to_passage_u_w_m2k(k_w_m_k: f64, zone_r_m: f64) -> f64 {
    k_w_m_k / zone_r_m
}

/// HOW THE HEAVY GAS CARRIES HEAT. The gas's heat properties are NOT DECIDED (`deep` §5: only its molar mass is). They
/// follow from it for a gas of air's atoms, by the kinetic theory every gas obeys:
///
/// * HEAT CAPACITY PER KILOGRAM falls as `1 / M` (an ideal gas's is `cp = (f/2 + 1) R / M`, and the degrees of freedom
///   `f` are the molecule's, not the mass's). So per KILOGRAM moved, a gas 3.4x heavier than air carries 3.4x less heat.
/// * But a fan moves VOLUME, and a cubic metre of it at the same pressure holds 3.4x the MASS. Per CUBIC METRE the two
///   cancel exactly: a heavy gas is a WASH for ventilation at equal volume flow.
/// * Its CONDUCTIVITY falls too, as roughly `1 / sqrt(M)` (a heavier molecule diffuses slower). Air conducts 0.026
///   W/m/K; a gas of 0.100 kg/mol, as `sqrt(0.029/0.100)`, about 0.014. That is the property a deep home WANTS: a
///   gas-filled passage, once cooled, soaks heat back from the rock more slowly than an air-filled one.
pub mod gas_heat {
    use super::HEAVY_GAS;
    use super::super::deep::{Fluid, R_GAS};

    /// The gas's molar heat capacity at constant pressure, J/mol/K, for a diatomic molecule (`cp = 7/2 R`: air's is
    /// 29.1). The heavy gas must be BREATHABLE, so its molecules are air-like in their atoms.
    pub const CP_DIATOMIC_J_MOL_K: f64 = 3.5 * R_GAS;

    /// Heat capacity at constant pressure per kilogram, J/kg/K: `cp_molar / M`. Air: 1005.
    pub fn cp_j_kg_k(f: &Fluid) -> f64 {
        CP_DIATOMIC_J_MOL_K / f.molar_kg_mol
    }

    /// Thermal conductivity relative to air's, for a gas of the same atomic makeup: `sqrt(M_air / M)`.
    pub fn conductivity_vs_air(f: &Fluid) -> f64 {
        (Fluid::AIR.molar_kg_mol / f.molar_kg_mol).sqrt()
    }

    /// The same ventilating fan (the same VOLUME of gas) in the heavy gas instead of air: the mass flow is heavier in
    /// proportion, and the heat capacity per kilogram lighter, so per cubic metre the heat carried is the same.
    pub fn same_fan_in_gas(mdot_air_kg_s: f64, f: &Fluid) -> f64 {
        mdot_air_kg_s * f.molar_kg_mol / Fluid::AIR.molar_kg_mol
    }

    /// Is this the operator's gas?
    pub fn is_heavy(f: &Fluid) -> bool {
        (f.molar_kg_mol - HEAVY_GAS.molar_kg_mol).abs() < 1e-9
    }
}

impl System {
    /// The system's total vertical range, m: its floor below its top.
    pub fn range_m(&self) -> f64 {
        self.flights.first().map(|f| f.a[2]).unwrap_or(self.z_bottom_m) - self.z_bottom_m
    }

    /// Its total length along the passages, m.
    pub fn length_m(&self) -> f64 {
        self.flights.iter().map(|f| len_m(&f.a, &f.b)).sum()
    }

    /// The deepest a home can be kept in this system, m against today's sea (the column's habitable floor, or the
    /// system's own floor where that is higher).
    pub fn z_home_m(&self, ph: &dyn ColumnPhysics) -> f64 {
        let ground = self.cave_ground_m();
        ground - habitable_floor_m(ph, HOME_T_MAX_K, 200_000.0).min(ground - self.z_bottom_m)
    }

    /// How much of the system lies below the habitable floor: the part that exists and can be walked, where a home
    /// cannot be kept (the deep frontier), m of its range.
    pub fn frontier_m(&self, ph: &dyn ColumnPhysics) -> f64 {
        (self.z_home_m(ph) - self.z_bottom_m).max(0.0)
    }

    /// The temperature at the system's floor, K.
    pub fn t_floor_k(&self, ph: &dyn ColumnPhysics) -> f64 {
        ph.temperature_k(self.cave_ground_m() - self.z_bottom_m)
    }

    /// Is every flight's foot above the crossing? (The law of the module: nothing passes the limit.)
    pub fn within_limit(&self) -> bool {
        self.flights.iter().all(|f| f.b[2] >= self.z_bottom_m - 1e-6) && self.z_bottom_m > self.cave_ground_m() - self.z_bdt_m
    }

    fn cave_ground_m(&self) -> f64 {
        self.flights.first().map(|f| f.a[2] + f64::from(self.cave.depth) + f64::from(self.cave.thick)).unwrap_or(0.0)
    }
}

#[cfg(test)]
mod tests {
    use super::super::deep::{Geotherm, LimitReason};
    use super::*;

    const G: f64 = 9.80665;

    fn karst(depth: i32, thick: i32, mouth: bool) -> Cave {
        Cave { at: (9, 37), bed: 3, rock: super::super::geology::Rock::Limestone, depth, thick, open: 400, flooded: false, sour: false, mouth }
    }

    /// THE LAW: a system ends where the rock begins to flow, and nowhere typed. On the cool craton with air, with the
    /// heavy gas, the floor is the crossing less the margin.
    #[test]
    fn the_floor_is_the_column_s_limit() {
        let c = karst(80, 30, true);
        let air = lay(&c, 120.0, &Geotherm::CRATON, G, false, &Form::default());
        let gas = lay(&c, 120.0, &Geotherm::CRATON, G, true, &Form::default());
        let ground = 120.0;
        let want = |f: &Fluid| ground - limit_under(&Geotherm::CRATON, f, G, TECTONIC_EDS_1_S, 120_000.0, 250.0).z_bdt_m * 0.9;
        assert!((air.z_bottom_m - want(&Fluid::AIR)).abs() <= 330.0, "air: floor {:.0}, the limit's share {:.0}", air.z_bottom_m, want(&Fluid::AIR));
        assert!((gas.z_bottom_m - want(&HEAVY_GAS)).abs() <= 330.0, "gas: floor {:.0}, the limit's share {:.0}", gas.z_bottom_m, want(&HEAVY_GAS));
        assert!(air.within_limit() && gas.within_limit(), "no flight may pass the crossing");
    }

    /// THE OPERATOR'S CONCEPT, IN THE WORLD: the system that holds the heavy gas reaches kilometres deeper than the one
    /// open to the sky, under the same rock.
    #[test]
    fn the_gas_holding_system_goes_kilometres_deeper() {
        let c = karst(80, 30, true);
        let air = lay(&c, 120.0, &Geotherm::CRATON, G, false, &Form::default());
        let gas = lay(&c, 120.0, &Geotherm::CRATON, G, true, &Form::default());
        eprintln!("craton, from 10 m above the sea: air reaches {:.1} km down | the gas {:.1} km down", (120.0 - air.z_bottom_m) / 1000.0, (120.0 - gas.z_bottom_m) / 1000.0);
        assert!(gas.z_bottom_m < air.z_bottom_m - 3000.0, "the gas must open kilometres: air {:.0}, gas {:.0}", air.z_bottom_m, gas.z_bottom_m);
    }

    /// A cool crust stands deeper than a warm one: the three crusts, in the read order, by the systems they carry.
    #[test]
    fn the_three_crusts_carry_systems_in_the_read_order() {
        let c = karst(80, 30, true);
        let d = |g: &Geotherm| -lay(&c, 120.0, g, G, false, &Form::default()).z_bottom_m;
        let (cr, t, v) = (d(&Geotherm::CRATON), d(&Geotherm::TERRANE), d(&Geotherm::VOLCANIC));
        assert!(cr > t && t > v, "older and cooler must go deeper: {:.0} {:.0} {:.0}", cr, t, v);
    }

    /// The descent is a real cave's shape: flights that FALL and levels that are FLAT, alternating, and every flight
    /// longer than its fall (a dip below vertical).
    #[test]
    fn flights_fall_and_levels_are_flat() {
        let s = lay(&karst(80, 30, true), 120.0, &Geotherm::TERRANE, G, false, &Form::default());
        assert!(s.flights.len() >= 8, "a system is many flights: {}", s.flights.len());
        for (i, f) in s.flights.iter().enumerate() {
            let fall = f.a[2] - f.b[2];
            if i % 2 == 0 {
                assert!(fall > 0.0, "a flight falls");
            } else {
                assert!(fall.abs() < 1e-9, "a level is flat");
            }
        }
    }

    /// THE DEEP FRONTIER: the dense gas opens the crust to where it is far too hot to live. The deepest CAVE and the
    /// deepest HOME are two different numbers, and on a cool craton with the gas the gap between them is tens of
    /// kilometres: the strata a kingdom can only raid, cross, or lose itself in.
    #[test]
    fn the_deepest_cave_and_the_deepest_home_are_two_numbers() {
        let c = karst(80, 30, true);
        let gas = lay(&c, 120.0, &Geotherm::CRATON, G, true, &Form::default());
        let air = lay(&c, 120.0, &Geotherm::CRATON, G, false, &Form::default());
        eprintln!("craton, gas: cave floor {:.1} km down at {:.0} K | home floor {:.1} km down | frontier {:.1} km",
            (120.0 - gas.z_bottom_m) / 1000.0, gas.t_floor_k(&Geotherm::CRATON), (120.0 - gas.z_home_m(&Geotherm::CRATON)) / 1000.0, gas.frontier_m(&Geotherm::CRATON) / 1000.0);
        assert!(gas.z_home_m(&Geotherm::CRATON) > gas.z_bottom_m, "part of a gas-held system is too hot to keep a home in");
        assert!(gas.frontier_m(&Geotherm::CRATON) > 10_000.0, "the frontier is tens of kilometres: {:.0}", gas.frontier_m(&Geotherm::CRATON));
        assert!(gas.t_floor_k(&Geotherm::CRATON) > HOME_T_MAX_K, "the floor of a gas-held system is a furnace");
        // and with air, on the same rock, most or all of the system is habitable: the home floor and the cave floor
        // are within a few km, which is what makes the gas matter: it opens rock too hot to settle
        eprintln!("craton, air: cave floor {:.1} km down at {:.0} K | home floor {:.1} km down", (120.0 - air.z_bottom_m) / 1000.0, air.t_floor_k(&Geotherm::CRATON), (120.0 - air.z_home_m(&Geotherm::CRATON)) / 1000.0);
        assert!(air.frontier_m(&Geotherm::CRATON) < gas.frontier_m(&Geotherm::CRATON) - 10_000.0);
    }

    /// VENTILATION IS WHAT MAKES THE DEEP LIVEABLE, and its reach is a real number, not a free lunch. A craton's still
    /// rock is 313 K at 2.12 km. Air drawn down a passage approaches the rock's temperature as it goes, over a reach
    /// set by the airflow: a mine's main fan all down one shaft reaches tens of km; the same air split fifty ways a
    /// tenth of that. (A first draft said "steady convection", and a second warmed the air by the surface flux alone
    /// and got "cold to 200 km"; the assertions here are what caught both.)
    #[test]
    /// The heavy gas earns its keep a SECOND time: a gas-filled deep system breathes by its own weight (a cold column
    /// sinking, a rock-warmed one rising), and the denser the gas the harder the loop drives. What must hold, and is
    /// asserted: the heavy gas drives more than air, a wider shaft breathes more, a deeper system breathes more, and
    /// still rock (no warmth to spend) breathes nothing. The SIZES are printed and read, not pinned: a natural cave's
    /// flow is whatever the law says it is.
    #[test]
    fn the_gas_breathes_by_its_own_weight() {
        let ph = Geotherm::TERRANE;
        let (d_h, a, visc) = (3.0, 7.0, 1.1e-5);
        let air = |depth: f64| thermosiphon_kg_s(&Fluid::AIR, &ph, G, depth, d_h, a, visc);
        let gas = |depth: f64| thermosiphon_kg_s(&HEAVY_GAS, &ph, G, depth, d_h, a, visc);
        for depth in [2_000.0, 5_000.0, 10_000.0, 12_000.0] {
            eprintln!("thermosiphon at {:.0} km, a 3 m shaft: air {:.2} kg/s | the heavy gas {:.2} kg/s | the rising column is {:.0} K warmer", depth / 1000.0, air(depth), gas(depth), ph.temperature_k(depth * 0.5) - ph.temperature_k(0.0));
        }
        // the heavy gas drives harder than air, at every depth
        for depth in [2_000.0, 5_000.0, 10_000.0] {
            assert!(gas(depth) > air(depth) * 2.0, "the heavy gas must drive harder than air at {:.0} km: {:.2} vs {:.2}", depth, gas(depth), air(depth));
        }
        // deeper breathes more, wider breathes more
        assert!(gas(10_000.0) > gas(2_000.0), "a deeper loop drives more");
        let wide = thermosiphon_kg_s(&HEAVY_GAS, &ph, G, 5_000.0, 6.0, 28.0, visc);
        eprintln!("thermosiphon at 5 km: a 3 m shaft {:.2} kg/s | a 6 m shaft {:.2} kg/s", gas(5_000.0), wide);
        assert!(wide > gas(5_000.0) * 4.0, "the drive is a pressure and the loss a gradient: doubling a shaft's width more than quadruples its breath");
        // THE MAGNITUDE, which the inequalities above did not catch: a first draft balanced the drive against laminar
        // friction alone and moved five million kg/s down this shaft (25 km a second). A natural shaft's breath is a
        // mine's: tens to a few thousand kg/s, its speed metres a second, and at that speed the flow is TURBULENT
        // (the laminar law's own premise fails, which is the draft's error stated as a number).
        let mdot = gas(5_000.0);
        let rho_gas = HEAVY_GAS.p0_mpa * 1.0e6 / ((8.314462618 / HEAVY_GAS.molar_kg_mol) * HEAVY_GAS.t_k);
        let v = mdot / (rho_gas * a);
        let re = rho_gas * v * d_h / visc;
        eprintln!("thermosiphon at 5 km, the heavy gas: {:.0} kg/s at {:.1} m/s, Re {:.0}", mdot, v, re);
        assert!(mdot > 10.0 && mdot < 10_000.0, "a natural shaft breathes a mine's flow, not a cannon's: {:.0} kg/s", mdot);
        assert!(v > 0.05 && v < 50.0, "metres a second: {:.1}", v);
        assert!(re > 2000.0, "at a natural shaft's speed the flow is turbulent, so the laminar balance does not hold: Re {:.0}", re);
        // AND WHAT THE BREATH DOES NOT BUY: depth. A gas system's column, aired by its own breath and spent over its
        // workings, has cooler passages but the SAME cavity limit on every crust (printed below: 42.2, 13.9, 10.3 km,
        // unchanged). The reason is in the law: the cavity ends where the ROCK FLOWS, and a few tens of kelvin off
        // the passage air is nothing against the conductive geotherm at that depth (the air has long since warmed to
        // the rock's temperature: `Ventilated`'s approach to `still`). What the breath cools is where PEOPLE are: it
        // deepens the HABITABLE floor (the 313 K isotherm), as `ventilation_not_convection_is_what_cools_the_deep`
        // shows, and that is a different number (`the_deepest_cave_and_the_deepest_home_are_two_numbers`). So it is
        // NOT wired into `lay`'s limit: adding it there would be a mechanism that does no work. On a warm crust the
        // gas's pressure buys about a hundred metres, and that is the physics; the deep gas-filled realm is a
        // CRATON's (18.7 km of gain on the tested table). Asserted: aired walls are never weaker.
        for crust in [Geotherm::CRATON, Geotherm::TERRANE, Geotherm::VOLCANIC] {
            let depth_guess = 6_000.0;
            let (d_h, a) = (4.0, 12.0);
            let whole = thermosiphon_kg_s(&HEAVY_GAS, &crust, G, depth_guess, d_h, a, 1.1e-5);
            let u = rock_to_passage_u_w_m2k(Geotherm::CRATON.k_w_m_k, 3.0);
            // the system's whole breath, split among its levels (a warren: the gas is spent as it divides)
            let aired = Ventilated { rock: &crust, u_w_m2k: u, mdot_kg_s: whole / 40.0, cp_j_kg_k: 900.0, perim_m: 12.0 };
            let still = limit_under(&crust, &HEAVY_GAS, G, TECTONIC_EDS_1_S, 120_000.0, 250.0);
            let cool = limit_under(&aired, &HEAVY_GAS, G, TECTONIC_EDS_1_S, 120_000.0, 250.0);
            eprintln!("the breath on {:?}: {:.0} kg/s whole; the rock flows at {:.1} km still, {:.1} km aired", (crust.q_w_m2 * 1000.0) as u32, whole, still.z_bdt_m / 1000.0, cool.z_bdt_m / 1000.0);
            assert!(cool.z_bdt_m >= still.z_bdt_m - 1.0, "cooler walls are never weaker: still {:.0}, aired {:.0}", still.z_bdt_m, cool.z_bdt_m);
        }
        // still rock (no geotherm) gives the loop nothing to run on
        #[derive(Clone, Copy)]
        struct Still;
        impl ColumnPhysics for Still {
            fn temperature_k(&self, _z_m: f64) -> f64 { 288.0 }
            fn mean_density_kg_m3(&self, _z_m: f64) -> f64 { 2700.0 }
            fn creep(&self, _z_m: f64) -> super::super::deep::Creep { Geotherm::TERRANE.creep(0.0) }
        }
        assert!(thermosiphon_kg_s(&HEAVY_GAS, &Still, G, 5_000.0, d_h, a, visc) == 0.0, "no warmth, no breath");
    }

    fn ventilation_not_convection_is_what_cools_the_deep() {
        let adiabat_k_per_km = G / 1005.0 * 1000.0;
        let craton_still_k_per_km = Geotherm::CRATON.q_w_m2 / Geotherm::CRATON.k_w_m_k * 1000.0;
        assert!(adiabat_k_per_km > craton_still_k_per_km * 0.7, "an adiabatic column is within 30% of a craton's still rock: {:.2} vs {:.2} K/km", adiabat_k_per_km, craton_still_k_per_km);
        // a passage 10 m round (2 m by 3 m), the craton's rock, 50 kg/s of air (a mine's main fan) all down ONE shaft
        let u = rock_to_passage_u_w_m2k(Geotherm::CRATON.k_w_m_k, 3.0);
        let shaft = Ventilated { rock: &Geotherm::CRATON, u_w_m2k: u, mdot_kg_s: 50.0, cp_j_kg_k: 1005.0, perim_m: 10.0 };
        let still = habitable_floor_m(&Geotherm::CRATON, HOME_T_MAX_K, 200_000.0);
        let one = habitable_floor_m(&shaft, HOME_T_MAX_K, 200_000.0);
        // the surface-flux-only draft's number, for the record: it is two orders of magnitude too kind
        let naive_k_per_km = Geotherm::CRATON.q_w_m2 * 10.0 / (50.0 * 1005.0) * 1000.0;
        eprintln!("craton: still rock {:.2} K/km, a home to {:.2} km | the surface-flux-only draft: {:.3} K/km (too kind)", craton_still_k_per_km, still / 1000.0, naive_k_per_km);
        eprintln!("craton: one shaft at 50 kg/s reaches {:.1} km to half-way | a home to {:.2} km", shaft.reach_m() / 1000.0, one / 1000.0);
        assert!(naive_k_per_km < 0.1);
        assert!(one < 50_000.0, "ventilation is an equilibrium, not cold-to-the-mantle: a home to {:.0} km", one / 1000.0);
        // and it is Earth's own number: the deepest mines keep working faces at 3-4 km with air refrigerated and forced
        // (Mponeng, 4.0 km; the rock there is ~330 K). A model that said "cold to 200 km" or "no deeper than 2 km"
        // would both be wrong, and this one is neither.
        assert!(one > 1.5 * still && one < 6_000.0, "a mine's airflow down one shaft deepens a home to a few km, as on Earth: still {:.0}, aired {:.0}", still, one);
        // THE COST: the same air split among a warren's passages reaches a tenth as far
        let warren = shaft.split(50);
        let many = habitable_floor_m(&warren, HOME_T_MAX_K, 200_000.0);
        eprintln!("craton: the same fan split fifty ways reaches {:.1} km to half-way | a home to {:.2} km", warren.reach_m() / 1000.0, many / 1000.0);
        assert!((warren.reach_m() - shaft.reach_m() / 50.0).abs() < 1.0, "fifty ways, a fiftieth of the reach");
        assert!(many < one - 500.0, "a warren's air is spent: one {:.0}, fifty {:.0}", one, many);
        // a dead end, no through-flow: the still rock, exactly
        let none = Ventilated { rock: &Geotherm::CRATON, u_w_m2k: u, mdot_kg_s: 0.0, cp_j_kg_k: 1005.0, perim_m: 10.0 };
        assert!((habitable_floor_m(&none, HOME_T_MAX_K, 200_000.0) - still).abs() < 1e-9, "no air is still rock");
        // and cooler walls are stronger walls: the cavity limit deepens with them
        let (l_still, l_aired) = (limit_under(&Geotherm::CRATON, &Fluid::AIR, G, TECTONIC_EDS_1_S, 60_000.0, 250.0), limit_under(&shaft, &Fluid::AIR, G, TECTONIC_EDS_1_S, 60_000.0, 250.0));
        let says = |l: &super::Limit| if l.reason == LimitReason::TheRockStands { format!("{:.0} km, and the rock still stands at the box's floor", l.z_bdt_m / 1000.0) } else { format!("{:.0} km, where it flows", l.z_bdt_m / 1000.0) };
        eprintln!("craton, air: cavities close at {} | down the ventilated shaft, {}", says(&l_still), says(&l_aired));
        assert!(l_aired.z_bdt_m > l_still.z_bdt_m, "cooler walls stand deeper: still {:.0}, aired {:.0}", l_still.z_bdt_m, l_aired.z_bdt_m);
    }

    /// THE HEAVY GAS'S HEAT, from first principles: a wash for a fan (volume against mass), and a real gain in keeping
    /// cold (it conducts heat back from the rock more slowly). Decided here by the relations, not by intuition.
    #[test]
    fn the_heavy_gas_is_a_wash_to_move_and_a_gain_to_keep() {
        use gas_heat::*;
        let (air, gas) = (cp_j_kg_k(&Fluid::AIR), cp_j_kg_k(&HEAVY_GAS));
        eprintln!("heat per kg: air {:.0}, the heavy gas {:.0} J/kg/K | conducted, vs air: {:.2}", air, gas, conductivity_vs_air(&HEAVY_GAS));
        assert!((air - 1005.0).abs() < 1.0, "air's cp from first principles: {}", air);
        assert!(gas < air / 2.5, "per kilogram the heavy gas carries much less heat");
        // a wash per cubic metre: the same fan, the same volume, the same heat
        let moved = |f: &Fluid| same_fan_in_gas(50.0, f) * cp_j_kg_k(f);
        assert!((moved(&HEAVY_GAS) - moved(&Fluid::AIR)).abs() < 1.0, "per cubic metre the heat carried is the same: air {:.0}, gas {:.0}", moved(&Fluid::AIR), moved(&HEAVY_GAS));
        // and slower to soak heat back: its conductivity is a good deal below air's
        let k = conductivity_vs_air(&HEAVY_GAS);
        assert!(k > 0.4 && k < 0.7, "the heavy gas conducts about half as well as air: {:.2}", k);
        assert!(k * 0.026 < 0.018, "about {:.3} W/m/K against air's 0.026", k * 0.026);
    }

    /// The habitable floor is Fourier's own: on the terrane (0.0655 W/m2 through 3.3 W/m/K) the rock is 313 K at
    /// (313-288)*3.3/0.0655 = 1,259.5 m.
    #[test]
    fn the_habitable_floor_is_the_geotherm_s() {
        let z = habitable_floor_m(&Geotherm::TERRANE, HOME_T_MAX_K, 60_000.0);
        let want = (HOME_T_MAX_K - 288.0) * Geotherm::TERRANE.k_w_m_k / Geotherm::TERRANE.q_w_m2;
        assert!((z - want).abs() < 1.0, "habitable floor {:.0} m, Fourier says {:.0}", z, want);
        assert!((want - 1259.5).abs() < 0.1, "the geotherm's constants moved: {}", want);
    }

    /// Only a network with a way in carries a system: a player must be able to walk to the shaft's top.
    #[test]
    fn only_a_network_with_a_mouth_hangs_a_system() {
        assert!(hangs_off(&karst(80, 30, true)));
        assert!(!hangs_off(&karst(80, 30, false)));
    }

    /// The system AS PASSAGES is what a renderer or the game reads: one piece per flight, a real width and height, all
    /// of them dry, and none reaching below the system's floor.
    #[test]
    fn the_system_reads_as_passages() {
        let s = lay(&karst(80, 30, true), 120.0, &Geotherm::CRATON, G, true, &Form::default());
        let segs = s.segs();
        assert_eq!(segs.len(), s.flights.len(), "one passage per piece");
        let f = &s.flights[0];
        assert_eq!((segs[0].a, segs[0].b), (f.a, f.b), "the piece is the flight, where the flight is");
        assert!(segs.iter().all(|g| g.w == s.width_m && g.h == s.height_m), "the system's clear width and height");
        assert!(segs.iter().all(|g| g.dry()), "the deep is cut off from the water table: no passage holds water");
        assert!(segs.iter().all(|g| g.canyon == 0.0 && g.arch == 0.0), "a natural tube, as generated");
        let lowest = segs.iter().map(|g| g.floor_crown().0).fold(f64::INFINITY, f64::min);
        assert!(lowest >= s.z_bottom_m - s.height_m, "nothing below the system's floor: {:.0} vs {:.0}", lowest, s.z_bottom_m);
    }

    /// A deep passage under a FLOODED karst is still dry: the gas (or the air) in it is sealed from the water above.
    #[test]
    fn the_deep_under_a_flooded_karst_is_still_dry() {
        let mut c = karst(80, 30, true);
        c.flooded = true;
        let s = lay(&c, 120.0, &Geotherm::TERRANE, G, false, &Form::default());
        assert!(s.cave.flooded, "the karst above is flooded");
        assert!(s.segs().iter().all(|g| g.dry()), "and the deep below it is not");
    }

    /// The system is continuous: each piece starts where the last ended (a player walks it without teleporting).
    #[test]
    fn the_system_is_continuous() {
        let s = lay(&karst(80, 30, true), 120.0, &Geotherm::TERRANE, G, false, &Form::default());
        for w in s.flights.windows(2) {
            let d = len_m(&w[0].b, &w[1].a);
            assert!(d < 1e-6, "piece {} ends {:.3} m from the next", w[0].n, d);
        }
    }
}
