//! What the liquids are made of and how they behave: water, its vapour, the world's air, and the lava (a melt of the
//! column's own basalt). Every number is a read source's (the file cited) or marked `judgment:`.
//!
//! Sources: `source notes: water-steam.md` (IAPWS-IF97 Region 4; NIST WebBook water and nitrogen tables; molar masses
//! and R), `source notes: raw-D/iapws.txt` (IAPWS R13-08 seawater, Table 8), `source notes: lava-thermal.md`
//! (Peck 1978: heat capacity, latent heat, conductivity), `source notes: lava-viscosity-measured.md` (Shaw et al.
//! 1968: liquidus, solidus, yield strength, crust growth), `source notes: lava-tubes.md` (Cashman et al. 1999:
//! crystallisation rate, Einstein-Roscoe, the crystal limits of flow), `source notes: lava-flow-heat.md` (the lava
//! surface's emissivity and convection, lava against water), `source notes: grd2008.md` via `chem::lava` (the melt's
//! viscosity), `source notes: melt-density.md` via `chem::magma` (its density).

use crate::world::chem::lava::{grd_vft, Vft};
use crate::world::chem::magma;
use crate::world::chem::oxide::{Ox, Oxides, OXES};
use crate::world::matter::{El, N_EL};
use crate::world::settings::Settings;

/// The molar gas constant, J/mol/K: R = N_A k, exact in the SI of 2019 (water-steam.md D, CODATA 2022).
pub const R_GAS: f64 = 8.314_462_618_153_24;
/// Molar masses, kg/mol: H2O 18.0153 and N2 28.0134 g/mol (water-steam.md D, NIST WebBook).
pub const M_WATER: f64 = 0.018_015_3;
pub const M_N2: f64 = 0.028_013_4;
/// Our sea level's air pressure, Pa: the standard atmosphere, 101 325 Pa by definition (IAPWS R13-08 Table 8 takes it
/// as p0, raw-D/iapws.txt).
pub const P_OURS: f64 = 101_325.0;
/// Our pull, m/s2 (the standard gravity, the same number the film's air carries).
pub const G_OURS: f64 = 9.806_65;

/// Liquid water's isobaric heat capacity, J/kg/K: NIST at 20 C, 4.1841 J/g/K (water-steam.md B2). judgment: one value
/// for the liquid from 0 to its boiling point (NIST runs 4.1794 to 4.2157 over 0-100 C, 4.2521 at 125 C saturated).
pub const CP_WATER: f64 = 4184.1;
/// Seawater's, J/kg/K: IAPWS R13-08 Table 8a at S = 35.165 g/kg, 273.15 K: 3986.48579 (raw-D/iapws.txt).
pub const CP_SEA: f64 = 3986.485_79;
/// Water's vapour, J/kg/K: NIST saturated vapour at 20 C, 1.9059 J/g/K (water-steam.md B4). judgment: one value (NIST
/// 1.89 at 5 C to 2.08 at 100 C saturated).
pub const CP_VAPOUR: f64 = 1905.9;
/// Nitrogen, the world's air (`chem::climate`: "The air's moles are of nitrogen"), J/kg/K: NIST at 290 K, 0.1 MPa,
/// 1.0413 J/g/K, steady at 1.041-1.046 over 290-400 K and to 0.25 MPa (water-steam.md C).
pub const CP_AIR: f64 = 1041.3;
/// Nitrogen's viscosity at 290 K, Pa s: 17.426 uPa s (water-steam.md C).
pub const MU_AIR: f64 = 17.426e-6;
/// Fresh water's density at 20 C, kg/m3: 998.21 (NIST, water-steam.md B2). Seawater's at S 35.165 g/kg, 273.15 K,
/// 101325 Pa: 1028.10720 (IAPWS R13-08 Table 8a). judgment: one density per body at any temperature (the liquid's
/// expansion, under 3 % to its boiling point, is not carried).
pub const RHO_FRESH: f64 = 998.21;
pub const RHO_SEA: f64 = 1028.107_20;

// ───────────────────────── water's boiling ─────────────────────────

/// IAPWS-IF97 Table 34, n1..n10 of the saturation equations 29-31 (water-steam.md A).
const IF97_N: [f64; 10] = [
    1167.052_145_276_7,
    -724_213.167_032_06,
    -17.073_846_940_092,
    12_020.824_702_47,
    -3_232_555.032_233_3,
    14.915_108_613_53,
    -4_823.265_736_159_1,
    405_113.405_420_57,
    -0.238_555_575_678_49,
    650.175_348_447_98,
];

/// Water's saturation pressure at `t_k`, Pa: IAPWS-IF97 Eq. 30 (valid 273.15 to 647.096 K; clamped to it).
pub fn p_sat(t_k: f64) -> f64 {
    let n = &IF97_N;
    let t = t_k.clamp(273.15, 647.096);
    let th = t + n[8] / (t - n[9]);
    let a = th * th + n[0] * th + n[1];
    let b = n[2] * th * th + n[3] * th + n[4];
    let c = n[5] * th * th + n[6] * th + n[7];
    let x = 2.0 * c / (-b + (b * b - 4.0 * a * c).sqrt());
    x * x * x * x * 1.0e6
}

/// Water's saturation (boiling) temperature at `p_pa`, K: IAPWS-IF97 Eq. 31 (valid 611.213 Pa to 22.064 MPa; clamped).
pub fn t_sat(p_pa: f64) -> f64 {
    let n = &IF97_N;
    let beta = (p_pa.clamp(611.213, 22.064e6) / 1.0e6).powf(0.25);
    let e = beta * beta + n[2] * beta + n[5];
    let f = n[0] * beta * beta + n[3] * beta + n[6];
    let g = n[1] * beta * beta + n[4] * beta + n[7];
    let d = 2.0 * g / (-f - (f * f - 4.0 * e * g).sqrt());
    (n[9] + d - ((n[9] + d) * (n[9] + d) - 4.0 * (n[8] + n[9] * d)).sqrt()) / 2.0
}

/// The enthalpy of vaporisation, h'' - h' (kJ/kg) on the saturation line every 5 C from 5 to 150 C: the differences of
/// NIST's printed saturated vapour and liquid enthalpies (IAPWS-95; water-steam.md B1 and B4, "(derived)").
const LATENT_KJ: [f64; 30] = [
    2489.08, 2477.18, 2465.32, 2453.49, 2441.67, 2429.77, 2417.87, 2405.97, 2393.97, 2381.96, 2369.84, 2357.62, 2345.38, 2333.03, 2320.57,
    2307.99, 2295.29, 2282.46, 2269.51, 2256.43, 2243.13, 2229.68, 2216.01, 2202.09, 2188.03, 2173.72, 2159.16, 2144.24, 2129.16, 2113.72,
];

/// Water's latent heat of vaporisation at `t_k`, J/kg: NIST's table, linear between its rows. judgment: held at the
/// table's ends outside 5-150 C.
pub fn latent(t_k: f64) -> f64 {
    let c = (t_k - 273.15).clamp(5.0, 150.0);
    let f = (c - 5.0) / 5.0;
    let i = (f.floor() as usize).min(LATENT_KJ.len() - 2);
    let u = f - i as f64;
    1000.0 * (LATENT_KJ[i] + (LATENT_KJ[i + 1] - LATENT_KJ[i]) * u)
}

// ───────────────────────── the world's air ─────────────────────────

/// The world round the liquids: its pull, its air's pressure and warmth, and its water.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Ambient {
    /// m/s2.
    pub g: f64,
    /// The air's pressure at the region's floor, Pa (judgment: one pressure over the region, which is a few hundred
    /// metres tall at most: the air's weight over 300 m is 1 % of it here).
    pub p_pa: f64,
    /// The air's and the ground's temperature, K.
    pub t_k: f64,
    pub ground_t_k: f64,
    /// The air's molar mass, kg/mol.
    pub air_molar: f64,
    /// The region's water: its density and heat capacity (sea or fresh).
    pub water_density: f64,
    pub water_cp: f64,
}

impl Ambient {
    /// A world's: its pull (`World::gravity`, thousandths of ours), its air's pressure (its column's weight: `World::air`
    /// thousandths of our air's mass times the pull, against our 101 325 Pa, as the film's air takes it), its warmth
    /// (`World::warmth`, K) for the air and the ground, nitrogen air; sea water or fresh.
    pub fn of_world(s: &Settings, sea: bool) -> Ambient {
        let w = &s.world;
        let g = G_OURS * f64::from(w.gravity) / 1000.0;
        let p = P_OURS * f64::from(w.air) / 1000.0 * f64::from(w.gravity) / 1000.0;
        let t = f64::from(w.warmth);
        Ambient {
            g,
            p_pa: p,
            t_k: t,
            ground_t_k: t,
            air_molar: M_N2,
            water_density: if sea { RHO_SEA } else { RHO_FRESH },
            water_cp: if sea { CP_SEA } else { CP_WATER },
        }
    }

    /// The dry air's density at `t_k`, kg/m3 (an ideal gas at the region's pressure).
    pub fn air_density(&self, t_k: f64) -> f64 {
        self.p_pa * self.air_molar / (R_GAS * t_k)
    }

    /// Water's boiling point at an absolute pressure, K.
    pub fn boil_k(&self, p_abs: f64) -> f64 {
        t_sat(p_abs)
    }
}

// ───────────────────────── the lava ─────────────────────────

/// The lava's liquidus and solidus, K: Shaw et al. 1968 p.255 for Hawaiian tholeiite, "lava solidus ~980 C, liquidus
/// ~1200 C" (lava-viscosity-measured.md A). judgment: the world's basalts are taken to share them.
pub const LIQUIDUS_K: f64 = 1200.0 + 273.15;
pub const SOLIDUS_K: f64 = 980.0 + 273.15;
/// The crystal fraction the lava reaches when it has released all its latent heat: Peck's "80 percent crystallization"
/// (lava-thermal.md A).
pub const CRYSTALS_MAX: f64 = 0.8;
/// The crystal fraction past which lava cannot flow: Cashman et al. 1999 (Einstein-Roscoe's phi_m), "viscous flow is
/// impossible for phi > 0.6" (lava-tubes.md 9).
pub const PHI_M: f64 = 0.6;
/// How fast lava grows crystals, per second: Cashman et al. 1999, "rates of 20-50 % per hour" in Kilauea's channel
/// (lava-tubes.md 9). judgment: the middle, 35 % an hour, as the fastest it can follow its cooling.
pub const CRYSTAL_RATE: f64 = 0.35 / 3600.0;
/// The yield strength of the lava Shaw et al. 1968 measured at 1130-1135 C with ~24 % crystals: 70 and 120 Pa at their
/// two positions (lava-viscosity-measured.md A). judgment: their mean, at 25 %.
pub const YIELD_SHAW_PA: f64 = 95.0;

/// The crystals lava holds at equilibrium at `t_k`: Peck's latent-heat release (`magma::latent_heat_released_fraction`,
/// his three intervals 1140-1080-1050-980 C) times his 80 % crystallisation.
pub fn crystals_eq(t_k: f64) -> f64 {
    CRYSTALS_MAX * magma::latent_heat_released_fraction(t_k - 273.15)
}

/// Lava's yield strength at a crystal fraction, Pa. Cashman et al. 1999: suspensions "start to exhibit non-Newtonian
/// (Bingham) behavior at minimum crystallinities of 0.25-0.30 ... possess a yield strength when crystallinities exceed
/// ~0.4, and ... viscous flow is impossible for phi > 0.6"; Shaw's 95 Pa at 25 %. judgment: nought under 20 %, rising
/// linearly to Shaw's 95 Pa at 25 %, then as (0.35 / (0.6 - phi))^2 times it, without bound at 0.6.
pub fn yield_strength(phi: f64) -> f64 {
    if phi < 0.20 {
        0.0
    } else if phi < 0.25 {
        YIELD_SHAW_PA * (phi - 0.20) / 0.05
    } else if phi < PHI_M {
        let r = (PHI_M - 0.25) / (PHI_M - phi);
        YIELD_SHAW_PA * r * r
    } else {
        f64::INFINITY
    }
}

/// The crust's thickness after `t_s` seconds open to the air, m: Shaw et al. 1968 p.230, the depth to the 1075 C
/// isotherm in Makaopuhi's crust, "delta = 1.35e-3 t^(1/2) m, t in s" (lava-viscosity-measured.md A).
pub fn crust_m(t_s: f64) -> f64 {
    1.35e-3 * t_s.max(0.0).sqrt()
}

/// Lava's sensible enthalpy at `t_k` from nought, J/kg: Peck 1978's heat capacity c = 0.2356 + 4.3635e-5 T - 6.3440e3/T^2
/// cal/g/K (`magma::basalt_specific_heat`, lava-thermal.md A) integrated: a T + b T^2 / 2 + c / T. Calibrated 300-1400 K
/// (judgment: carried to the liquidus, 1473 K; no liquid heat capacity is in the sources).
pub fn lava_sensible(t_k: f64) -> f64 {
    4184.0 * (0.2356 * t_k + 4.3635e-5 * t_k * t_k / 2.0 + 6.3440e3 / t_k)
}

/// Lava's latent heat per unit of crystal fraction, J/kg: Peck's 80 cal/g for 80 % crystallisation
/// (`magma::LATENT_HEAT_CRYSTALLISATION`).
pub fn latent_per_crystal() -> f64 {
    magma::LATENT_HEAT_CRYSTALLISATION / CRYSTALS_MAX
}

/// Lava's enthalpy (J/kg from an arbitrary nought) at a temperature and crystal fraction: its crystals have given up
/// their latent heat.
pub fn lava_enthalpy(t_k: f64, phi: f64) -> f64 {
    lava_sensible(t_k) - latent_per_crystal() * phi
}

/// The temperature of lava of enthalpy `h` (J/kg) holding crystals `phi`: Newton's method on `lava_enthalpy` from the
/// guess, kept inside 150-4000 K every step (the sensible enthalpy rises monotonically there), bisection if it has not
/// closed to a millijoule.
/// LIVE CYCLE v3 (`Liquids::heat_bounds`): `lava_temperature` for the crystal fraction as the liquid stores it (f32), then one
/// Newton step past its 1e-3 J/kg tolerance: the pair (temperature, stored fraction) then holds `h` to f64's rounding. (The
/// tolerance, kept to one side by a guess from below, and the fraction's rounding drifted the 2 h run's heat book to -2.6e-5
/// and the 0.5 m run's to 1.1e-5.) Returns the temperature and the fraction to store.
pub fn lava_temperature_stored(h: f64, phi: f64, guess: f64) -> (f64, f32) {
    let xs = phi as f32;
    let x = f64::from(xs);
    let t = lava_temperature(h, x, guess);
    if t <= 150.0 || t >= 4000.0 {
        return (t, xs);
    }
    let f = lava_enthalpy(t, x) - h;
    (t - f / magma::basalt_specific_heat(t).max(100.0), xs)
}

pub fn lava_temperature(h: f64, phi: f64, guess: f64) -> f64 {
    let target = h + latent_per_crystal() * phi;
    let (lo_t, hi_t) = (150.0, 4000.0);
    let mut t = guess.clamp(lo_t, hi_t);
    for _ in 0..12 {
        let f = lava_sensible(t) - target;
        if f.abs() < 1.0e-3 {
            return t;
        }
        let d = magma::basalt_specific_heat(t).max(100.0);
        t = (t - f / d).clamp(lo_t, hi_t);
    }
    if (lava_sensible(t) - target).abs() < 1.0e-3 {
        return t;
    }
    let (mut lo, mut hi) = (lo_t, hi_t);
    for _ in 0..60 {
        let m = 0.5 * (lo + hi);
        if lava_sensible(m) < target { lo = m } else { hi = m }
    }
    0.5 * (lo + hi)
}

/// The melt: the lava's chemistry and what follows from it.
#[derive(Clone, Copy, Debug)]
pub struct Melt {
    /// Oxide wt % (all iron as FeO).
    pub ox: Oxides,
    /// Element mass fractions (sum to one): the rock it sets to holds these.
    pub el: [f64; N_EL],
    /// The GRD law for the melt alone (`chem::lava`), and its glass transition (K).
    pub vft: Vft,
    pub tg_k: f64,
    /// The liquid's density, kg/m3 (`magma::melt_density` at 1150 C and 1 bar), and the rock it sets to.
    pub density: f64,
    pub solid_density: f64,
}

impl Melt {
    /// A melt of an oxide analysis. `solid_density` is the rock it sets to (judgment for the caller: the column's own
    /// flow's bulk density from `makeup`, else the quenched glass's 2.8 g/cm3 of `chem::quench`).
    pub fn of_oxides(ox: Oxides, solid_density: f64) -> Melt {
        let vft = grd_vft(&ox);
        let density = magma::melt_density(&ox, 1150.0 + 273.15, 1.0);
        Melt { ox, el: elements_of(&ox), vft, tg_k: vft.glass_transition_k(), density, solid_density }
    }

    /// A melt of a composition's elements (mass fractions): its oxides by the elements' own oxides (all iron FeO,
    /// hydrogen as H2O), the other elements dropped (judgment: the GRD and density models take only these).
    pub fn of_elements(el: &[f64; N_EL], solid_density: f64) -> Melt {
        let ox = oxides_of(el);
        let mut m = Melt::of_oxides(ox, solid_density);
        m.el = *el;
        m
    }

    /// A melt of a rock's elements come out at the surface: its water held only to what dissolves at the air's pressure
    /// `p_pa` and `t_k` (`magma::h2o_solubility_wt`, Newman & Lowenstern's model as the chemistry uses it; judgment: the
    /// calibration runs from 200 bar, and the air's few bar are a Henry's-law reach below it), the rest gone as gas;
    /// the other volatiles dropped (as `oxides_of`).
    pub fn degassed(el: &[f64; N_EL], solid_density: f64, p_pa: f64, t_k: f64) -> Melt {
        let mut ox = oxides_of(el);
        let sio2 = ox.get(Ox::SiO2);
        let sol = magma::h2o_solubility_wt(p_pa / 1.0e5, t_k, sio2);
        let h2o = ox.get(Ox::H2O);
        if h2o > sol {
            let scale = (100.0 - sol) / (100.0 - h2o).max(1e-9);
            for o in OXES {
                if o != Ox::H2O {
                    ox.0[o as usize] *= scale;
                }
            }
            ox.0[Ox::H2O as usize] = sol;
        }
        let mut m = Melt::of_oxides(ox, solid_density);
        // the rock it sets to holds what the melt held
        m.el = elements_of(&ox);
        m
    }

    /// The lava's viscosity at `t_k` with crystals `phi`, Pa s: the melt's GRD viscosity times Einstein-Roscoe's
    /// (1 - phi / 0.6)^-2.5 (Cashman et al. 1999 Eq. 4, "[eta] phi_m commonly assumed to be 2.5", phi_m 0.6; lava-tubes.md
    /// 9). Infinite at the GRD law's C or past phi_m. judgment: the melt's own composition is not changed as crystals
    /// leave it.
    pub fn viscosity(&self, t_k: f64, phi: f64) -> f64 {
        if t_k <= self.vft.c + 1.0 || phi >= PHI_M {
            return f64::INFINITY;
        }
        let log = self.vft.log10_viscosity(t_k).min(15.0);
        libm::pow(10.0, log) * libm::pow(1.0 - phi / PHI_M, -2.5)
    }
}

/// Element mass fractions of an oxide analysis (normalised).
pub fn elements_of(ox: &Oxides) -> [f64; N_EL] {
    use crate::world::chem::phase::atomic_weight;
    let mut el = [0.0f64; N_EL];
    for o in OXES {
        let w = ox.get(o);
        if !(w > 0.0) {
            continue;
        }
        let Some((e, n_e, n_o)) = oxide_formula(o) else { continue };
        let m = o.molar_mass();
        let mol = w / m;
        el[e as usize] += mol * n_e * atomic_weight(e).unwrap_or(0.0);
        el[El::O as usize] += mol * n_o * atomic_weight(El::O).unwrap_or(0.0);
    }
    let t: f64 = el.iter().sum();
    if t > 0.0 {
        el.iter_mut().for_each(|x| *x /= t);
    }
    el
}

/// The cation of an oxide formula and its counts: (element, cations, oxygens).
fn oxide_formula(o: Ox) -> Option<(El, f64, f64)> {
    Some(match o {
        Ox::SiO2 => (El::Si, 1.0, 2.0),
        Ox::TiO2 => (El::Ti, 1.0, 2.0),
        Ox::Al2O3 => (El::Al, 2.0, 3.0),
        Ox::Fe2O3 => (El::Fe, 2.0, 3.0),
        Ox::FeO => (El::Fe, 1.0, 1.0),
        Ox::MnO => (El::Mn, 1.0, 1.0),
        Ox::MgO => (El::Mg, 1.0, 1.0),
        Ox::CaO => (El::Ca, 1.0, 1.0),
        Ox::Na2O => (El::Na, 2.0, 1.0),
        Ox::K2O => (El::K, 2.0, 1.0),
        Ox::P2O5 => (El::P, 2.0, 5.0),
        Ox::Cr2O3 => (El::Cr, 2.0, 3.0),
        Ox::NiO => (El::Ni, 1.0, 1.0),
        Ox::H2O => (El::H, 2.0, 1.0),
        _ => return None,
    })
}

/// Oxide wt % of element mass fractions: each element of the GRD basis as its oxide (iron as FeO), normalised to 100.
pub fn oxides_of(el: &[f64; N_EL]) -> Oxides {
    use crate::world::chem::phase::atomic_weight;
    let mut w = [0.0f64; crate::world::chem::oxide::N_OX];
    for o in [Ox::SiO2, Ox::TiO2, Ox::Al2O3, Ox::FeO, Ox::MnO, Ox::MgO, Ox::CaO, Ox::Na2O, Ox::K2O, Ox::P2O5, Ox::H2O] {
        let Some((e, n_e, _)) = oxide_formula(o) else { continue };
        let f = el[e as usize];
        if !(f > 0.0) {
            continue;
        }
        let mol_e = f / atomic_weight(e).unwrap_or(1.0);
        w[o as usize] = mol_e / n_e * o.molar_mass();
    }
    let t: f64 = w.iter().sum();
    if t > 0.0 {
        w.iter_mut().for_each(|x| *x *= 100.0 / t);
    }
    Oxides(w)
}

// ───────────────────────── lava's heat ─────────────────────────

/// The Stefan-Boltzmann constant, W/m2/K4, from the SI's exact h, c, k (blackbody-colour.md A): 2 pi^5 k^4 / (15 h^3 c^2),
/// as `chem::climate` derives it.
pub const SIGMA: f64 = {
    const H: f64 = 6.626_070_15e-34;
    const K: f64 = 1.380_649e-23;
    const C: f64 = 299_792_458.0;
    const PI: f64 = std::f64::consts::PI;
    2.0 * PI * PI * PI * PI * PI * K * K * K * K / (15.0 * H * H * H * C * C)
};

/// The lava surface's emissivity: FLOWGO (Harris & Rowland 2001, Table 1), 0.95 for the whole surface (lava-flow-heat.md
/// 1a). judgment: one value for crust and melt (Ramsey et al. 2019 quote ~0.6 for the molten part over 5-25 um, a band
/// that holds little of a 1400 K body's light).
pub const EMISSIVITY: f64 = 0.95;
/// FLOWGO's forced convection, Q = U C_H dT rho_air cp_air (Harris & Rowland 2001 Table 1 and eq.; lava-flow-heat.md 2a):
/// the wind friction factor C_H 0.0036 (Greeley & Iverson 1987) and the wind 5 m/s FLOWGO runs with.
pub const C_H: f64 = 0.0036;
/// judgment: FLOWGO's wind, 5 m/s, for every surface (the world has no wind model at the liquids' scale).
pub const WIND_M_S: f64 = 5.0;

/// The convective heat-transfer coefficient from a lava surface at `ts` to the air at `ta` (W/m2/K): FLOWGO's U C_H rho
/// cp with the world's air (nitrogen at the region's pressure) at the mean of the two temperatures (judgment: FLOWGO's
/// rho_air 0.4412 is hot air over the flow). 26 W/m2/K over a 900 K crust here; Keszthelyi et al. 2003 measured 45-50 in
/// a 10 m/s wind (2b).
pub fn h_conv(ts: f64, ta: f64, p_pa: f64) -> f64 {
    let film = 0.5 * (ts + ta);
    WIND_M_S * C_H * p_pa * M_N2 / (R_GAS * film) * CP_AIR
}

/// Lava against water: Moitra & Sonder 2022 Table 1, the heat-transfer coefficient of boiling water on lava, 1.48 x 10^3
/// (still water) to 1.72 x 10^3 W/m2/K (0.13 m/s) (lava-flow-heat.md 4b); they report fluxes over 10^6 W/m2 at eruption
/// temperatures, Moitra et al. 2020 up to 4 x 10^6 (4a). judgment: the middle, 1.6 x 10^3, at every temperature (the
/// vapour film that insulates the first seconds, under 5 s in Moitra et al. 2020, is not carried).
pub const H_LAVA_WATER: f64 = 1.6e3;

/// The rock under the lava: conductivity of basalt (`magma::basalt_conductivity`, porosity 0.11 as Alae's) at the
/// ground's temperature, and Peck's diffusivity 6e-7 m2/s (`magma::LAVA_DIFFUSIVITY`). judgment: every ground the lava
/// meets is taken as basalt.
pub fn ground_conductivity(t_k: f64) -> f64 {
    magma::basalt_conductivity(0.11, t_k - 273.15)
}

/// Heat flux into a cold half-space whose face was raised by `dt_k` kelvin `t_s` seconds ago, W/m2: k dT / sqrt(pi kappa t)
/// (the conduction solution for a suddenly heated half-space).
pub fn contact_flux(dt_k: f64, t_s: f64, k: f64) -> f64 {
    k * dt_k / (std::f64::consts::PI * magma::LAVA_DIFFUSIVITY * t_s.max(1.0)).sqrt()
}

/// The top of a crusted lava: its surface temperature, where the heat conducted up through a crust `crust_m` thick from
/// the interior at `t_in` equals what the surface radiates and convects to air at `t_air`. Returns (surface K, W/m2
/// radiated, W/m2 convected).
pub fn crust_balance(t_in: f64, t_air: f64, crust: f64, p_pa: f64) -> (f64, f64, f64) {
    let k = magma::basalt_conductivity(0.0, (t_in - 273.15) * 0.5);
    let loss = |ts: f64| (EMISSIVITY * SIGMA * (ts.powi(4) - t_air.powi(4)), h_conv(ts, t_air, p_pa) * (ts - t_air));
    if crust < 1.0e-5 {
        let (r, c) = loss(t_in);
        return (t_in, r, c);
    }
    // k (t_in - ts) / crust = loss(ts): monotone in ts, bisected
    let (mut lo, mut hi) = (t_air, t_in);
    for _ in 0..40 {
        let ts = 0.5 * (lo + hi);
        let (r, c) = loss(ts);
        if k * (t_in - ts) / crust > r + c {
            lo = ts;
        } else {
            hi = ts;
        }
    }
    let ts = 0.5 * (lo + hi);
    let (r, c) = loss(ts);
    (ts, r, c)
}

/// LIVE CYCLE v2: saturated liquid water (Lienhard & Lienhard, A Heat Transfer Textbook 6th ed. 2024, Table A.3, `sources/cycle2-film-boiling.md`):
/// T K, k W/m/K, alpha m2/s, nu m2/s, Pr, beta 1/K.
pub const WATER_A3: [(f64, f64, f64, f64, f64, f64); 7] = [
    (290.0, 0.5927, 1.417e-7, 10.85e-7, 7.66, 0.000172),
    (300.0, 0.6103, 1.465e-7, 8.568e-7, 5.85, 0.000275),
    (320.0, 0.6396, 1.546e-7, 5.832e-7, 3.77, 0.000436),
    (340.0, 0.6605, 1.610e-7, 4.308e-7, 2.68, 0.000565),
    (360.0, 0.6737, 1.657e-7, 3.371e-7, 2.03, 0.000679),
    (373.15, 0.6791, 1.681e-7, 2.940e-7, 1.75, 0.000751),
    (400.0, 0.6836, 1.713e-7, 2.332e-7, 1.36, 0.000895),
];

/// LIVE CYCLE v2: the heat transfer coefficient from a face at the boil `t_sat` into the water's bulk below it at `t_bulk`, W/m2/K: turbulent natural
/// convection from an upward-facing hot plate, Raithby and Hollands' Nu_L = 0.14 Ra_L^1/3 (1 + 0.0107 Pr)/(1 + 0.01 Pr) (Lienhard eq. 8.35, Ra_L >= 1e7, "the
/// choice of length scale L is immaterial": the coefficient is independent of the size, so of the cell's), properties at the film's temperature
/// (Table A.3, linear between rows). judgment: the lava's faces of every attitude take the upward plate's law, and the vapour film's own stirring is
/// not added (the bulk takes the less).
pub fn h_subcooled(t_bulk: f64, t_sat: f64) -> f64 {
    let dt = (t_sat - t_bulk).max(0.0);
    if dt <= 0.0 {
        return 0.0;
    }
    let tf = (0.5 * (t_bulk + t_sat)).clamp(WATER_A3[0].0, WATER_A3[6].0);
    let i = WATER_A3.iter().position(|r| r.0 >= tf).unwrap_or(6).max(1);
    let (a, b) = (WATER_A3[i - 1], WATER_A3[i]);
    let f = (tf - a.0) / (b.0 - a.0);
    let lerp = |x: f64, y: f64| x + f * (y - x);
    let (k, al, nu, pr, be) = (lerp(a.1, b.1), lerp(a.2, b.2), lerp(a.3, b.3), lerp(a.4, b.4), lerp(a.5, b.5));
    0.14 * k * (G_OURS * be * dt / (nu * al)).cbrt() * (1.0 + 0.0107 * pr) / (1.0 + 0.01 * pr)
}

/// The heat flux from lava at `t_l` into water at `t_w` across their contact, W/m2 (`H_LAVA_WATER`).
pub fn lava_water_flux(t_l: f64, t_w: f64) -> f64 {
    H_LAVA_WATER * (t_l - t_w).max(0.0)
}

// ───────────────────────── LIVE CYCLE v3: the crust's hold and the quench's break ─────────────────────────

/// LIVE CYCLE v3 (`Liquids::inflate`): the crust that holds its core in. Hon et al. 1994 (abstract, source notes: cycle3-inflation.md
/// sec. 1a): "After the crust attains a thickness of 2-5 cm, it behaves more rigidly and develops enough strength to retain incoming lava,
/// thus increasing the hydrostatic head at the flow front." judgment: the low end, 2 cm (the first crust that holds).
pub const CRUST_RETAIN_M: f64 = 0.02;
/// LIVE CYCLE v3: the excess pressure an inflating sheet's core holds under its crust before it breaks out, Pa. Hon et al. 1994 via USGS PP 1676
/// p. 69 (cycle3-inflation.md): "subjected to 2 to 4 bars of excess pressure within a tumulus". judgment: the middle, 3 bar, and a tumulus's
/// excess taken for the sheet's (no strength in Pa for a sheet's crust was obtained; Hoblitt et al. 2012's tensile criterion is verbal only).
pub const CORE_EXCESS_PA: f64 = 3.0e5;

/// LIVE CYCLE v3 (`Liquids::granulate`): the melt's volumetric thermal expansion (1/K) and compressibility (1/Pa) at a lava-water contact,
/// Sonder & Moitra 2022 Table 3 (alpha_p after Buttner et al. 1998, beta_T after Kuryaeva & Kirkinskii 1997; cycle3-quench.md sec. H): 8.3e-5
/// and 2.5e-11; their ratio, 3.3 MPa per kelvin, is the stress of a melt held at its volume as it cools (their Eq. 16).
pub const MELT_ALPHA_P: f64 = 8.3e-5;
pub const MELT_BETA_T: f64 = 2.5e-11;
/// LIVE CYCLE v3: the thermal effusivities sqrt(k rho c) of melt and water, W s^0.5 / m2 / K, from Sonder & Moitra 2022 Table 3's k, rho, c_p
/// (melt 2.0 W/m/K, 2950 kg/m3, 1200 J/kg/K; water 0.675, 980, 4200): 2661 and 1667 (cycle3-quench.md sec. H, the arithmetic there).
pub const EFF_MELT: f64 = 2661.0;
pub const EFF_WATER: f64 = 1667.0;
/// LIVE CYCLE v3: the strength of glass, Pa: Sonder & Moitra 2022 p. 11, "estimates for the strength of glass vary in a wide range, likely
/// between 50 and 500 MPa (Bruckner, 1970)". judgment: the top of the range (the contact breaks only past the strongest glass).
pub const GLASS_STRENGTH_PA: f64 = 5.0e8;

/// LIVE CYCLE v3: the contact temperature of melt at `t_l` against water at `t_w` (two half-spaces, Sonder & Moitra 2022 Eq. 15), K.
pub fn contact_k(t_l: f64, t_w: f64) -> f64 {
    (EFF_MELT * t_l + EFF_WATER * t_w) / (EFF_MELT + EFF_WATER)
}

/// LIVE CYCLE v3: the thermal stress in the melt's skin as it drops from `t_l` to the contact's temperature, Pa (Sonder & Moitra 2022 Eq. 16
/// with constant properties: alpha_p / beta_T times the drop). This is their isochoric shock estimate; they write that for granulation
/// "steady-state considerations are likely more appropriate" (p. 12): judgment: the shock form used (no steady-state stress for basaltic glass
/// was obtained: E, nu and tensile strength from Kokelaar 1986 / van Otterloo 2015 / Buttner 2006 were not read).
pub fn quench_stress(t_l: f64, t_w: f64) -> f64 {
    MELT_ALPHA_P / MELT_BETA_T * (t_l - contact_k(t_l, t_w)).max(0.0)
}

/// LIVE CYCLE v3: whether the quenched skin breaks (its thermal stress past the glass's strength): lava more than 391 K over the water.
pub fn quench_breaks(t_l: f64, t_w: f64) -> bool {
    quench_stress(t_l, t_w) > GLASS_STRENGTH_PA
}

/// LIVE CYCLE v3 (`Liquids::spray`): sea spray lifted with an entry's steam, grams of sea water per gram of steam. Sansone et al. 2002 (the laze
/// plume's buoyant core 15 m downwind of the entry, 10 m over the sea, "about 36 C", source notes: cycle3-plume.md item 1): its liquid's
/// Na, Mg, K and SO4 at 0.62 of sea water's ("aerosol was 62% seawater"), the rest condensed steam; the liquid there 4.8 g/m3 (the sources
/// file's inference from Sansone's Table 1: every row's input rate over its concentration gives 3.2 kg/s collected, over the 667 m3/s of
/// footnote b; not printed by Sansone). Spray 0.62 x 4.8 = 3.0 g/m3; the steam's water there, its condensate 1.8 g/m3 and the vapour of air
/// saturated at 36 C (IAPWS-IF97 5.94 kPa: 41.6 g/m3): 3.0 / 43.4 = 0.069 (mine). judgment: all the vapour there taken as the entry's (the
/// air's own humidity not taken off: a lower bound on the ratio; with 12 g/m3 of the air's own, 0.095), and the ratio at 15 m taken as the
/// ratio lifted at the face. (A first reading, 0.62 / 0.38 = 1.63 per gram of condensate, took every gram of steam as condensed: wrong by
/// Sansone's own 36 C, which holds 23 times the condensate as vapour.)
pub const SPRAY_PER_STEAM: f64 = 0.069;

/// LIVE CYCLE v4: the angle the lava delta's clasts rest at on its front (`Liquids::clast_repose`, its tangent), 35 deg. Lee, Torresan & McArthur
/// 1994 (USGS OFR 94-638 p. 13, cycle4-foundation-strength.md A): "The upper slope off the present lava deltas would represent the gravitational
/// angle or repose, which would range between 25° and 40°. These values would be equivalent to the friction angle"; Soule et al. 2021 (citing
/// Moore et al. 1973, cycle4-mauna-ulu-delta.md): the 1971 Mauna Ulu delta's "lava talus (i.e., volcaniclastic breccia) with slopes of 35–40°";
/// Samuelson et al. 2008: granular volcanic debris' peak internal friction 0.66-0.69 (33-35 deg). judgment: 35 deg, where the three meet.
pub const CLAST_REPOSE_DEG: f64 = 35.0;
/// LIVE CYCLE v4: the share of a hyaloclastite deposit's volume that is grain (`Liquids::clast_packing`): 1 - 0.397, Eggertsson et al. 2020
/// (cycle4-foundation-strength.md D): "porosity reduced from 39.7% in the surface samples to 22.1% in the 70 m drill core sample" (Krafla's
/// hyaloclastite; the surface samples taken for a fresh deposit). Taylor-West et al. 2024's random close packing 0.64 is the same within 6 %.
pub const CLAST_PACKING: f64 = 0.603;

/// LIVE CYCLE v5: the molar HCl/H2O that steam at `p_h2o_pa` holds in equilibrium with MgCl2 hydrolysing, MgCl2(s) + H2O(g) = MgO(s) + 2 HCl(g), at `t_k`.
/// NIST Chemistry WebBook (source notes: cycle5-hcl-thermo.md): dH = +97.226 kJ, dS = +122.299 J/K (constant: dCp neglected, judgment; anhydrous
/// MgCl2 as the reference, the hydrates hold less HCl, so this is an upper bound). K = (pHCl/p0)^2 / (pH2O/p0), p0 = 1 bar; HCl/H2O = sqrt(K p0 / pH2O).
pub fn hcl_equilibrium(t_k: f64, p_h2o_pa: f64) -> f64 {
    const DH: f64 = 97_226.0;
    const DS: f64 = 122.299;
    const R: f64 = 8.314_462_618;
    let k = (-(DH - t_k * DS) / (R * t_k)).exp();
    (k * 1.0e5 / p_h2o_pa).sqrt()
}
