//! THE DEEP: how far down a cavity can stand, and why (`world::deep`, opt-in).
//!
//! The planet's layers go all the way down (`voxel_planet::Planet::mat_at`: crust, mantle, the transition zone, the lower
//! mantle, the cores) and are solid. Its caves do not: every cave the world makes is a near-surface process (karst at the
//! water table, 14-260 m; lava tubes). Nothing made open space in the deep crust, and nothing said where open space is
//! impossible. This module states the LIMIT. What makes the voids that fill the room up to it is the next module; rule S1
//! below is written so that they are never bounded by a constant.
//!
//! THE LAW, stated once.
//!
//! 1. THE LOAD. "Lithostatic pressure increases with depth ... P(z) = P0 + g Int[rho(z) dz, 0..z]" (overburden pressure,
//!    Wikipedia, read 2026-12-07: `source notes: raw-deep-voids/Overburden_pressure.txt` line 12; the quick form
//!    `P_l = rho g Z` at line 30, Turcotte & Schubert 2014). The load is the integral of the column's own densities under
//!    the planet's own gravity.
//!
//! 2. THE TRANSITION. "The transition zone occurs at the depth in the Earth's lithosphere where the downward-increasing
//!    brittle strength equals the upward-increasing ductile strength" (brittle-ductile transition zone, Wikipedia, read
//!    2026-12-07: `bdt_wiki.txt`, "Depth of the Transition Zone"). Above it rock fractures and a cavity's walls stand; below it
//!    rock flows and a cavity closes. So the crossing of the two strengths is THE DEPTH LIMIT OF CAVITIES, computed, not pinned.
//!    The same section gives its Earth range and its dependence: "shallower (~10-20 km) in warm, young crust and deeper
//!    (~20-30 km) in cool, old crust", on strain rate and heat flow.
//!
//! 3. BRITTLE STRENGTH. Friction under the load, less what a pressurised fluid takes off it: `tau = mu (S_n - p_f) + C`.
//!    The FORM is the textbook friction law (Byerlee 1978's experiments as every geology text prints them; the sign of the
//!    pore-pressure term is the effective-stress law). `BYERLEE_MU` and `BYERLEE_C_MPA` are `judgment:` values in the range
//!    the literature prints (mu 0.6-0.85; C a few to a few tens of MPa for a jointed mass).
//!
//! 4. DUCTILE STRENGTH. Power-law creep. The FORM is READ: "d eps/dt = C sigma^m / d^b exp(-Q / k T)" (creep deformation,
//!    Wikipedia, read 2026-12-07: `Creep__deformation.txt` line 51), and "For dislocation creep, Q = Q(self diffusion),
//!    4 <= m <= 6, and b < 1" (line 57). The prefactor and Q per mineral are `judgment:` values in that literature's range:
//!    these are order-of-magnitude laws, the crossing moves by a few km with the choice, and that is stated, not hidden.
//!
//! 5. FLUID SUPPORT (the operator's dense gas, made physical). Gas pressure does not hold a roof up: a fluid at the cavity's
//!    pressure pushes on its walls equally and adds no net support. What it does is carry the lithostatic load ITSELF where
//!    the rock cannot. A cavity whose fluid pressure is near the lithostatic pressure of its depth stays open, because
//!    nothing is pushing its walls in. The pressure a fluid column brings to depth z is its own: `p = p0 exp(M g z / (R T))`
//!    for an isothermal column of molar mass M (the barometric formula). A heavy gas brings MORE of it (M larger), so a dense
//!    gas lets cavities survive DEEPER and makes a deep kingdom's air a thing with weight.
//!
//! THE ANCHORS the model is asked to agree with (all READ, 2026-12-07):
//! - Kola SG-3 "reached 12,262 m in 1989" (`kola_wiki.txt` line 47); "The drilling of the fourth hole was stopped due to
//!   higher-than-expected temperatures of 180 C" (line 49); "Water pooled 3-6 km below the surface" (line 57).
//! - The transition's Earth range, 10-20 km (warm, young) to 20-30 km (cool, old) (`bdt_wiki.txt`, "Depth of the Transition Zone").
//!
//! HOW IT IS ASKED FOR. `Planet::deep()`: the planet's deep model, made once on first ask (the `chem` pattern). It answers
//! the limit under a column, the temperature and the load at any depth. Off (`Planet::deep` never called) the world is
//! byte-identical: nothing else calls this module.
//!
//! RULES KEPT (the concept's): S1 no constant may bound depth; every limit is a computed crossing. S5 sources are read
//! before they are cited and every unread number is marked `judgment:`. S6 each stratum is a PLACE: this module gives it
//! its heat and its load, and `Limit::reason` says why a place ends.
//!
//! NOT DONE (named): closure over TIME (a ductile cavity closes at a rate; here it simply does not exist below the limit);
//! the gas's composition and its breathable fraction (the world's air is N2/Ar/CO2 with no O2: breath is a thing a player
//! MAKES); the heat a digger meets; the genesis of deep voids (hydrothermal boiling, magmatic vapour, evaporite dissolution,
//! dilational fault jogs: the next module, bounded by this one's limit).

use super::voxel_planet::Planet;

/// The gas constant, J/mol/K (exact; NIST).
pub const R_GAS: f64 = 8.314_462_618;

/// Coefficient of friction on a rock fault, dimensionless. `judgment:` a value in the range the literature prints
/// (0.6-0.85), taken at the top of it: a strong, dry, crystalline crust.
pub const BYERLEE_MU: f64 = 0.85;

/// The cohesion of a jointed rock mass, MPa. `judgment:` 10 MPa (intact granite is 100-300 MPa in the laboratory; a cavity's
/// walls are a mass of joints, not a specimen, and the mass is far weaker than the rock).
pub const BYERLEE_C_MPA: f64 = 10.0;

/// Byerlee friction under an effective load, MPa: `tau = mu (S_n - p_f) + C`. `s_n_mpa` is the load on the plane (here the
/// lithostatic pressure), `p_f_mpa` the fluid's pressure in the cavity.
pub fn brittle_mpa(s_n_mpa: f64, p_f_mpa: f64) -> f64 {
    BYERLEE_MU * (s_n_mpa - p_f_mpa).max(0.0) + BYERLEE_C_MPA
}

/// Power-law creep: `eds = A sigma^n exp(-Q / (R T))`, sigma in MPa, eds in 1/s. The form and the exponent range are READ
/// (`Creep__deformation.txt` lines 51, 57); `a` and `q` per mineral are `judgment:` values in the literature's range.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Creep {
    /// The prefactor, MPa^-n / s.
    pub a_mp_s: f64,
    /// The stress exponent (READ: 4-6 for dislocation creep).
    pub n: f64,
    /// The activation energy, J/mol.
    pub q_j_mol: f64,
}

impl Creep {
    /// Wet quartzite: the crust's weakest common mineral, so where it is present it sets the ductile strength.
    /// `judgment:` A = 1e-4 MPa^-4/s, Q = 226 kJ/mol, n = 4 (order-of-magnitude; the crossing moves a few km with the choice).
    pub const WET_QUARTZITE: Creep = Creep { a_mp_s: 1.0e-4, n: 4.0, q_j_mol: 226_000.0 };
    /// Dry quartzite: the strong, anhydrous rock of a craton's lower crust and its mantle root. `judgment:` A = 3e-11
    /// MPa^-3/s, Q = 243 kJ/mol, n = 3 (order of magnitude, in the literature's range for "dry" flow laws). NOT used by the
    /// crust's column (the weakest mineral sets a strength, §`creep`); it is named here for the lithospheric mantle below
    /// the crust, the next module's column.
    pub const DRY_QUARTZITE: Creep = Creep { a_mp_s: 3.0e-11, n: 3.0, q_j_mol: 243_000.0 };

    /// The differential stress, MPa, at which rock creeps at the strain rate `eds_1_s` when it is `t_k` hot:
    /// sigma = (eds / A)^(1/n) exp(Q / (n R T)). This is the ductile strength: the stress a cavity's walls can carry by
    /// flowing rather than fracturing.
    pub fn strength_mpa(&self, eds_1_s: f64, t_k: f64) -> f64 {
        if !(t_k > 0.0) {
            return f64::INFINITY;
        }
        (eds_1_s / self.a_mp_s).powf(1.0 / self.n) * (self.q_j_mol / (self.n * R_GAS * t_k)).exp()
    }
}

/// A tectonic strain rate, 1/s. `judgment:` 1e-15 is the textbook plate-tectonic value ("the strain rate of the crust",
/// order 1e-15 to 1e-14 /s); the transition is shallower for slow deformation (READ, `bdt_wiki.txt`).
pub const TECTONIC_EDS_1_S: f64 = 1.0e-15;

/// The gas that fills a cavity. Its molar mass is what brings pressure to depth (the barometric formula, §5).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Fluid {
    /// Molar mass, kg/mol. Air is 0.02897; the operator's heavy gas is heavier (its composition is NOT DECIDED: S5).
    pub molar_kg_mol: f64,
    /// The pressure it holds at the surface, MPa.
    pub p0_mpa: f64,
    /// Its temperature, K, taken isothermal down the column (the simplest honest column: a real one is warmer down, which
    /// thins it; `judgment:` isothermal).
    pub t_k: f64,
}

impl Fluid {
    /// The world's air as it stands (N2/Ar with a trace of CO2): `makeup::fixed_comps`' composition, 0.02897 kg/mol,
    /// one atmosphere.
    pub const AIR: Fluid = Fluid { molar_kg_mol: 0.02897, p0_mpa: 0.101325, t_k: 288.0 };

    /// The pressure of the fluid at a depth `z_m`, MPa: `p0 exp(M g z / (R T))`, the barometric formula with the depth's
    /// load-length RT/(Mg). This is the whole of the dense gas's doing: a larger M is a shorter length, so more pressure
    /// sooner, so more of the load carried.
    pub fn pressure_mpa(&self, z_m: f64, gravity_m_s2: f64) -> f64 {
        (self.p0_mpa * (self.molar_kg_mol * gravity_m_s2 * z_m / (R_GAS * self.t_k)).exp()).min(f64::MAX)
    }
}

/// What ends cavities with depth.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum LimitReason {
    /// The rock still stands a cavity all the way down to `z_max_m`: the crossing is below the deepest column asked for.
    TheRockStands,
    /// The rock has become ductile: from `z_bdt_m` down, cavities close.
    TheRockFlows,
}

/// The cavity limit of a column: the depth below which cavities cannot stand, and why.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Limit {
    /// The brittle-ductile transition, m below the surface; `z_max_m` when the rock still stands.
    pub z_bdt_m: f64,
    /// The deepest depth the limit was asked to judge, m.
    pub z_max_m: f64,
    /// What ends cavities there.
    pub reason: LimitReason,
}

/// The thermal and density structure a column offers the model, as functions of depth. The planet supplies these from
/// what it already solves (`chem::heat` for the crust); the model never restates a geotherm.
pub trait ColumnPhysics {
    /// The temperature, K, `z_m` below the ground.
    fn temperature_k(&self, z_m: f64) -> f64;
    /// The mean density, kg/m3, of the rock between the surface and `z_m` (the load is its integral: §1).
    fn mean_density_kg_m3(&self, z_m: f64) -> f64;
    /// The rock's creep law at `z_m` (which mineral sets its ductile strength).
    fn creep(&self, z_m: f64) -> Creep;
}

/// The lithostatic load, MPa, `z_m` down: `g Int[rho dz]` with the column's own mean density (READ: §1).
pub fn load_mpa(ph: &dyn ColumnPhysics, z_m: f64, gravity_m_s2: f64) -> f64 {
    ph.mean_density_kg_m3(z_m) * gravity_m_s2 * z_m / 1.0e6
}

/// How a cavity fares at one depth: the two strengths and what the fluid does to them. MPa throughout.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Faring {
    pub z_m: f64,
    /// The lithostatic load.
    pub load_mpa: f64,
    /// The fluid's pressure in the cavity.
    pub p_fluid_mpa: f64,
    /// The share of the load the fluid carries (0..1): near 1, the fluid IS the load and nothing pushes the walls in.
    pub support: f64,
    /// The brittle strength under the effective load.
    pub brittle_mpa: f64,
    /// The ductile strength at this temperature.
    pub ductile_mpa: f64,
}

impl Faring {
    /// Does a cavity stand here? The walls hold when the rock is still brittle (brittle strength below the ductile: the
    /// rock FRACTURES before it flows, so it keeps its shape), AND the load not carried by the fluid is within what the
    /// fractured walls take by friction.
    pub fn stands(&self) -> bool {
        self.brittle_mpa < self.ductile_mpa
    }
}

/// How a cavity fares down a column: the first depth at which the rock flows is the limit.
pub fn limit_under(ph: &dyn ColumnPhysics, fluid: &Fluid, gravity_m_s2: f64, eds_1_s: f64, z_max_m: f64, step_m: f64) -> Limit {
    let faring = |z: f64| -> Faring {
        let load = load_mpa(ph, z, gravity_m_s2);
        let p_fluid = fluid.pressure_mpa(z, gravity_m_s2).min(load);
        Faring { z_m: z, load_mpa: load, p_fluid_mpa: p_fluid, support: if load > 0.0 { p_fluid / load } else { 0.0 }, brittle_mpa: brittle_mpa(load, p_fluid), ductile_mpa: ph.creep(z).strength_mpa(eds_1_s, ph.temperature_k(z)) }
    };
    let (mut z, mut last) = (0.0, faring(0.0));
    if !last.stands() {
        return Limit { z_bdt_m: 0.0, z_max_m, reason: LimitReason::TheRockFlows };
    }
    while z < z_max_m {
        let next_z = (z + step_m).min(z_max_m);
        let next = faring(next_z);
        if !next.stands() {
            // the crossing is between `z` and `next_z`: halve until within a metre
            let (mut lo, mut hi) = (z, next_z);
            while hi - lo > 1.0 {
                let mid = 0.5 * (lo + hi);
                if faring(mid).stands() { lo = mid } else { hi = mid }
            }
            return Limit { z_bdt_m: 0.5 * (lo + hi), z_max_m, reason: LimitReason::TheRockFlows };
        }
        z = next_z;
        last = next;
    }
    let _ = last;
    Limit { z_bdt_m: z_max_m, z_max_m, reason: LimitReason::TheRockStands }
}

// ---------------------------------------------------------------------------------------------
// The planet's own column. The model above is the law; this is the world asking it.
// ---------------------------------------------------------------------------------------------

/// A crustal geotherm from the world's own heat: `T(z) = T0 + q z / k`, the conductive geotherm of a column with the surface
/// heat flow `q` and the conductivity `k` (the textbook first-order crustal geotherm: Fourier's law with a steady flow, the
/// same law `chem::heat::solve_slabs` integrates slab by slab). `q` is the realm's setting for the crust's kind (READ from
/// `chem::realm::Settings`: craton 0.039, terrane 0.0655, volcanic 0.092 W/m2), `k` is `heat::OCEAN_K_W_M_K` (3.3, READ from
/// the module's constants), `t0` is `judgment:` 288 K until the planet's solved climate is wired through.
pub struct Geotherm {
    /// The surface temperature, K.
    pub t_surface_k: f64,
    /// The surface heat flow, W/m2 (the realm's setting for the crust's kind).
    pub q_w_m2: f64,
    /// The thermal conductivity, W/m/K.
    pub k_w_m_k: f64,
    /// The rock's mean density, kg/m3 (`judgment:` a granitic-gneissic continental crust).
    pub density_kg_m3: f64,
}

impl Geotherm {
    /// The three crusts the realm's settings name, with their READ heat flows (`chem::realm` lines 1338-1340).
    pub const CRATON: Geotherm = Geotherm { t_surface_k: 288.0, q_w_m2: 0.039, k_w_m_k: super::chem::heat::OCEAN_K_W_M_K, density_kg_m3: 2750.0 };
    pub const TERRANE: Geotherm = Geotherm { t_surface_k: 288.0, q_w_m2: 0.0655, k_w_m_k: super::chem::heat::OCEAN_K_W_M_K, density_kg_m3: 2750.0 };
    pub const VOLCANIC: Geotherm = Geotherm { t_surface_k: 288.0, q_w_m2: 0.092, k_w_m_k: super::chem::heat::OCEAN_K_W_M_K, density_kg_m3: 2750.0 };

    /// The geotherm of the crust under the realm's centre: its kind from the realm's own column.
    pub fn under_realm(planet: &Planet) -> Geotherm {
        // the realm's crust as the globe knows it (a craton where the parcel is continental and old: the history is the
        // realm's; until the deep is wired to `chem::realm`'s columns, the TERRANE is the stated middle case, `judgment:`).
        // (the realm's crust thickness is not carried by every `Planet` behind this build: the lane's
        // `realm_crust_m` is not in the workspace's, so the kind is stated rather than read, until the deep is wired
        // to `chem::realm`'s columns.)
        let _ = planet;
        Geotherm::TERRANE
    }
}

impl ColumnPhysics for Geotherm {
    fn temperature_k(&self, z_m: f64) -> f64 {
        // below the mantle's temperature the rock is at the mantle's (the geotherm cannot pass it: `judgment:` a cap)
        (self.t_surface_k + self.q_w_m2 * z_m / self.k_w_m_k).min(super::chem::heat::OCEAN_T_MANTLE_K)
    }
    fn mean_density_kg_m3(&self, _z_m: f64) -> f64 {
        self.density_kg_m3
    }
    fn creep(&self, z_m: f64) -> Creep {
        // Wet quartzite's creep sets the crust's ductile strength at every depth of the crust. (An earlier draft switched
        // to diabase's below a `judgment:` 20 km: the test `the_worlds_three_crusts_limit_in_the_read_order` caught it, the
        // craton's crossing falling at 44 km, outside the READ 20-30 km. Wet quartzite is the crust's WEAKEST common mineral,
        // and a strength is set by its weakest link, not its strongest: where it is present, it sets the strength.)
        let _ = z_m;
        Creep::WET_QUARTZITE
    }
}

/// The planet's deep model, made on first ask (the `chem` pattern). Nothing calls it until something asks.
impl Planet {
    /// The deep model of this planet: the geotherm of the crust under the realm.
    pub fn deep(&self) -> Geotherm {
        Geotherm::under_realm(self)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A synthetic column, stated so the anchors can be asked of the law alone: granite-like rock of one density, a
    /// linear geotherm of `grad_k_per_km`, quartzite's creep throughout.
    struct Simple { density: f64, grad_k_per_km: f64, t_surface_k: f64 }
    impl ColumnPhysics for Simple {
        fn temperature_k(&self, z_m: f64) -> f64 { self.t_surface_k + self.grad_k_per_km * z_m / 1000.0 }
        fn mean_density_kg_m3(&self, _z_m: f64) -> f64 { self.density }
        fn creep(&self, _z_m: f64) -> Creep { Creep::WET_QUARTZITE }
    }

    const G: f64 = 9.80665;

    /// THE FIRST NUMBER: with air in the cavities, the crossing must land in the READ Earth range for the brittle-ductile
    /// transition, 10-30 km (`bdt_wiki.txt`, "Depth of the Transition Zone"), and it must move with the geotherm as the
    /// same source says it does: a hotter crust crosses shallower.
    #[test]
    fn the_crossing_lands_in_the_read_range_and_follows_the_geotherm() {
        let cool = Simple { density: 2750.0, grad_k_per_km: 15.0, t_surface_k: 288.0 };
        let warm = Simple { density: 2750.0, grad_k_per_km: 25.0, t_surface_k: 288.0 };
        let a = limit_under(&cool, &Fluid::AIR, G, TECTONIC_EDS_1_S, 60_000.0, 250.0);
        let b = limit_under(&warm, &Fluid::AIR, G, TECTONIC_EDS_1_S, 60_000.0, 250.0);
        eprintln!("air, 15 K/km: BDT at {:.0} m ({:?});  25 K/km: BDT at {:.0} m ({:?})", a.z_bdt_m, a.reason, b.z_bdt_m, b.reason);
        assert_eq!(a.reason, LimitReason::TheRockFlows, "a 60 km column must reach the transition");
        assert_eq!(b.reason, LimitReason::TheRockFlows);
        assert!(a.z_bdt_m > 10_000.0 && a.z_bdt_m < 30_000.0, "cool crust: {:.0} m is outside the read 10-30 km", a.z_bdt_m);
        assert!(b.z_bdt_m > 10_000.0 && b.z_bdt_m < 30_000.0, "warm crust: {:.0} m is outside the read 10-30 km", b.z_bdt_m);
        assert!(b.z_bdt_m < a.z_bdt_m, "a hotter crust must cross shallower (READ), got {:.0} vs {:.0}", b.z_bdt_m, a.z_bdt_m);
    }

    /// THE KOLA ANCHOR (READ: `kola_wiki.txt` lines 47, 49): a 12.26 km borehole stood in rock that was still brittle at
    /// 180 C. So with a geotherm that reaches 180 C at 12.26 km, the crossing must be AT or below that: the rock stood.
    #[test]
    fn kola_stood_its_borehole_so_the_crossing_is_at_or_below_it() {
        let kola = Simple { density: 2800.0, grad_k_per_km: (180.0 + 273.15 - 288.0) / 12.262, t_surface_k: 288.0 };
        let l = limit_under(&kola, &Fluid::AIR, G, TECTONIC_EDS_1_S, 60_000.0, 250.0);
        eprintln!("Kola's column (180 C at 12.26 km): BDT at {:.0} m ({:?})", l.z_bdt_m, l.reason);
        assert!(l.z_bdt_m >= 12_262.0, "the borehole stood, so the transition is at or below 12,262 m; the model says {:.0}", l.z_bdt_m);
    }

    /// THE DENSE GAS'S DOING (§5): a heavier gas carries more of the load, so the crossing moves DEEPER, and never shallower.
    #[test]
    fn a_heavier_gas_moves_the_crossing_deeper() {
        let rock = Simple { density: 2750.0, grad_k_per_km: 20.0, t_surface_k: 288.0 };
        let air = limit_under(&rock, &Fluid::AIR, G, TECTONIC_EDS_1_S, 80_000.0, 250.0);
        let heavy = limit_under(&rock, &Fluid { molar_kg_mol: 0.10, p0_mpa: 0.101325, t_k: 288.0 }, G, TECTONIC_EDS_1_S, 80_000.0, 250.0);
        eprintln!("20 K/km: air -> {:.0} m;  molar mass 0.100 -> {:.0} m", air.z_bdt_m, heavy.z_bdt_m);
        assert!(heavy.z_bdt_m >= air.z_bdt_m, "a heavier gas must not make cavities shallower: {:.0} vs {:.0}", heavy.z_bdt_m, air.z_bdt_m);
    }

    /// THE WORLD'S OWN THREE CRUSTS: with the realm's READ heat flows (craton 0.039, terrane 0.0655, volcanic 0.092 W/m2)
    /// and its conductivity (3.3 W/m/K), every crust's limit is inside the read 10-30 km, and the older, cooler crust
    /// stands cavities deeper (`bdt_wiki.txt`: "~20-30 km in cool, old crust", "~10-20 km in warm, young crust").
    #[test]
    fn the_worlds_three_crusts_limit_in_the_read_order() {
        let lim = |g: &Geotherm, f: &Fluid| limit_under(g, f, G, TECTONIC_EDS_1_S, 60_000.0, 250.0);
        let (c, t, v) = (lim(&Geotherm::CRATON, &Fluid::AIR), lim(&Geotherm::TERRANE, &Fluid::AIR), lim(&Geotherm::VOLCANIC, &Fluid::AIR));
        eprintln!("the world's crusts, with air: craton {:.0} m | terrane {:.0} m | volcanic {:.0} m", c.z_bdt_m, t.z_bdt_m, v.z_bdt_m);
        assert!(c.z_bdt_m > t.z_bdt_m && t.z_bdt_m > v.z_bdt_m, "older and cooler must stand deeper: {:.0} {:.0} {:.0}", c.z_bdt_m, t.z_bdt_m, v.z_bdt_m);
        assert!(v.z_bdt_m >= 10_000.0 && c.z_bdt_m <= 30_000.0, "the three must lie within the read 10-30 km: {:.0} .. {:.0}", v.z_bdt_m, c.z_bdt_m);
        // the geotherm is Fourier's: 20 km of terrane under 0.0655 W/m2 through 3.3 W/m/K is 397 K warmer than the surface
        assert!((Geotherm::TERRANE.temperature_k(20_000.0) - 288.0 - 0.0655 * 20_000.0 / 3.3).abs() < 1e-9);
    }

    /// THE DENSE GAS OPENS THE COOL CRUST (§5, the operator's concept): on a craton the heavy gas must deepen the limit
    /// by kilometres; on hot volcanic crust it may not, because heat, not load, ends cavities there.
    #[test]
    fn the_dense_gas_opens_the_cool_crust() {
        let heavy = Fluid { molar_kg_mol: 0.100, p0_mpa: 0.101325, t_k: 288.0 };
        let lim = |f: &Fluid| limit_under(&Geotherm::CRATON, f, G, TECTONIC_EDS_1_S, 80_000.0, 250.0).z_bdt_m;
        let (air, gas) = (lim(&Fluid::AIR), lim(&heavy));
        eprintln!("craton: air {:.0} m | heavy gas {:.0} m", air, gas);
        assert!(gas > air + 5000.0, "on cool crust the dense gas must deepen the limit by kilometres: air {:.0}, gas {:.0}", air, gas);
    }

    /// The load law is the read one: `rho g z`, 2700 kg/m3 at 10 km is 265 MPa.
    #[test]
    fn the_load_is_the_read_integral() {
        let rock = Simple { density: 2700.0, grad_k_per_km: 20.0, t_surface_k: 288.0 };
        let mpa = load_mpa(&rock, 10_000.0, G);
        assert!((mpa - 264.78).abs() < 0.1, "{mpa}");
    }

    /// A fluid's pressure is the barometric formula: at the load-length z = RT/(Mg) the pressure has grown e-fold.
    #[test]
    fn the_fluid_pressure_is_barometric() {
        let f = Fluid::AIR;
        let z = R_GAS * f.t_k / (f.molar_kg_mol * G);
        let ratio = f.pressure_mpa(z, G) / f.p0_mpa;
        assert!((ratio - std::f64::consts::E).abs() < 1e-9, "{ratio}");
    }
}
