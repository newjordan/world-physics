//! The ground the weather sits on: what each column of the map is (sea, lake,
//! land), how it reflects and warms and holds water, and the heat and water it
//! keeps from step to step. The heights, kinds and climate come from the world's
//! settings (`super::realm`) or are made up for a test.

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Kind {
    Sea,
    Lake,
    Land,
}

pub struct Surface {
    pub kind: Vec<Kind>,
    /// True ground height, m above the sea.
    pub height: Vec<f64>,
    /// Albedo without snow, roughness length (m), heat capacity of the skin that answers the day (J/m2/K).
    pub albedo: Vec<f64>,
    pub z0: Vec<f64>,
    pub c_heat: Vec<f64>,
    /// Temperature the deep ground or sea holds the skin to (the world's year-mean warmth at the column's height), K, and how hard (W/m2/K).
    pub t_deep: Vec<f64>,
    pub k_deep: Vec<f64>,
    /// Skin temperature, K (on the sea and lakes: the bulk of the mixed layer; the interface is `skin_dt` cooler).
    pub t_g: Vec<f64>,
    /// The sea's and lakes' cool skin, K: how much cooler the interface is than the mixed layer under it (COARE 3.0's cool skin, `super::coare`);
    /// 0 on land.
    pub skin_dt: Vec<f64>,
    /// Land only: the deeper soil layer the year's swing sinks into (temperature K, heat capacity J/m2/K, conductance from the skin W/m2/K); 0 capacity on sea and lakes.
    pub t2: Vec<f64>,
    pub c2: Vec<f64>,
    pub g12: Vec<f64>,
    /// The slow temperature of what the deep reservoir touches (the sea's mixed layer, the deep soil), a running mean over `TAU_SLOW`: the pull to
    /// the world's year-mean warmth acts on this, not on the skin, so it holds the year's mean and leaves the day's and the season's swing to the
    /// radiation and the ground's heat capacity.
    pub t_slow: Vec<f64>,
    /// Snow on the ground, kg/m2 of water; soil water, kg/m2, and the most the soil holds.
    pub swe: Vec<f64>,
    pub soil: Vec<f64>,
    pub soil_cap: Vec<f64>,
    /// Friction velocity squared from the last step (sets the sea's roughness), m2/s2.
    pub ustar2: Vec<f64>,
    /// Rain, snow, evaporation, runoff since the start, kg/m2.
    pub rain: Vec<f64>,
    pub snowfall: Vec<f64>,
    pub evap: Vec<f64>,
    pub runoff: Vec<f64>,
    /// The water the ground under the bucket took out of it since the start, kg/m2 (`Atmos::drain_soil`: the wire's soak-in), beside `runoff`.
    pub drain: Vec<f64>,
    /// Fringe flag: columns outside the map proper.
    pub fringe: Vec<bool>,
    /// The bare ground's colour, linear red, green and blue albedo (the pictures': the realm's rock and regolith, `realm::ground_rgb_of`; grey of the
    /// albedo elsewhere).
    pub rgb: Vec<[f64; 3]>,
}

impl Surface {
    pub fn flat_sea(nc: usize, t: f64) -> Surface {
        Surface {
            kind: vec![Kind::Sea; nc],
            height: vec![0.0; nc],
            albedo: vec![0.06; nc],
            z0: vec![1e-4; nc],
            c_heat: vec![SEA_C; nc],
            t_deep: vec![t; nc],
            k_deep: vec![SEA_K_DEEP; nc],
            t_g: vec![t; nc],
            skin_dt: vec![0.0; nc],
            t2: vec![t; nc],
            c2: vec![0.0; nc],
            g12: vec![0.0; nc],
            t_slow: vec![t; nc],
            swe: vec![0.0; nc],
            soil: vec![0.0; nc],
            soil_cap: vec![0.0; nc],
            ustar2: vec![0.01; nc],
            rain: vec![0.0; nc],
            snowfall: vec![0.0; nc],
            evap: vec![0.0; nc],
            runoff: vec![0.0; nc],
            drain: vec![0.0; nc],
            fringe: vec![false; nc],
            rgb: vec![[0.06; 3]; nc],
        }
    }

    pub fn nc(&self) -> usize {
        self.kind.len()
    }

    /// Set one column to land with the given albedo, roughness, soil capacity (kg/m2).
    pub fn make_land(&mut self, c: usize, albedo: f64, z0: f64, cap: f64) {
        self.kind[c] = Kind::Land;
        self.albedo[c] = albedo;
        self.z0[c] = z0;
        self.c_heat[c] = LAND_C;
        self.k_deep[c] = LAND_K_DEEP;
        self.soil_cap[c] = cap;
        self.soil[c] = 0.6 * cap;
    }
}

/// Heat capacity of the sea's mixed layer, 40 m deep (judgment), and of a lake's, 10 m: rho c h with rho c = 4.1e6 J/m3/K.
pub const SEA_C: f64 = 4.1e6 * 40.0;
pub const LAKE_C: f64 = 4.1e6 * 10.0;

/// Wet soil: 30 % water (porosity of sediment, Frost.md table 1) and 70 % rock, volumetric heat capacity 4210 and 2094 kJ/m3/K and thermal
/// conductivity 0.56 and 3.0 W/m/K (same table; `source notes: frost.md`); the heat capacity is the volume-weighted mean (2.73e6 J/m3/K), the
/// conductivity the geometric mean (1.81 W/m/K), (derived).
pub const SOIL_RHO_C: f64 = 0.3 * 4.21e6 + 0.7 * 2.094e6;
pub fn soil_k() -> f64 {
    libm::exp(0.3 * libm::log(0.56) + 0.7 * libm::log(3.0))
}

/// The land's two layers from the soil and the world's rotation and orbit: the depth a periodic warming of angular frequency omega reaches is
/// d = sqrt(2 kappa / omega) (kappa = k / (rho c); the damping depth of a heat wave in a conducting half-space, derived: it is the depth where the wave has
/// fallen to 1/e). The skin is the soil the world's day reaches, the deeper layer the soil its year reaches, and the skin gives to the deeper layer through
/// the conductance k / d_day. Returns (skin heat capacity J/m2/K, conductance W/m2/K, deeper layer's heat capacity J/m2/K).
pub fn land_layers(day_s: f64, year_s: f64) -> (f64, f64, f64) {
    let kappa = soil_k() / SOIL_RHO_C;
    let d = |period: f64| libm::sqrt(2.0 * kappa * period / (2.0 * std::f64::consts::PI));
    let (d_day, d_year) = (d(day_s), d(year_s));
    (SOIL_RHO_C * d_day, soil_k() / d_day, SOIL_RHO_C * d_year)
}

/// How long the slow temperature the deep reservoir's pull acts on remembers (judgment: a year of the world: the pull holds the year's mean and
/// is out of step with, and so nearly silent at, the day and the season).
pub fn tau_slow(year_s: f64) -> f64 {
    year_s
}
/// Heat capacity of the land skin for a standalone `Surface` (tests): the soil the 9-hour day reaches.
pub const LAND_C: f64 = 2.25e5;
/// How hard the deep ground and sea pull the slow temperature to the world's year-mean warmth, W/m2/K (judgment).
pub const SEA_K_DEEP: f64 = 30.0;
pub const LAND_K_DEEP: f64 = 12.0;
