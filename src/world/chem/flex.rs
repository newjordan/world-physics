//! The island sinks under its own weight, and its reef grows up into an atoll:
//! plate flexure, thermal subsidence of the sea floor and reef accretion.
//!
//! Sources: `flexure.md` (thin elastic
//! plate, line and disc loads, Hawaiian Te and moat), `hawaii-subsidence.md`
//! (Moore 1987 and the reef-based rates), `seafloor-depth.md` (Parsons &
//! Sclater 1977 and Stein & Stein 1992 GDH1), `reef-growth.md` (accretion
//! rates, the Darwin Point, drowning depths, sea-level rise). Second-hand
//! numbers are marked as the files mark them. Transcendentals go through
//! `libm` only.
//!
//! THE MODEL, stated.
//!  1. The plate. A thin elastic plate over a fluid mantle (Turcotte &
//!     Schubert eqs. 3.72, 3.103), flexural rigidity D = E Te^3 / (12 (1 -
//!     nu^2)). The restoring density contrast is rho_mantle - rho_infill; the
//!     moat is taken as filled with the volcano's own products, the infill
//!     density of MacGregor et al. 2023 (flexure.md E). Line load: eqs. 27-28
//!     of the Colorado notes (unbroken plate, `alpha = (4 D / drho g)^(1/4)`).
//!     Point and disc load: the axisymmetric Kelvin-function solutions
//!     (gFlex docs; Johnson & Sandwell 1994 eqs. 4 and 6,
//!     `alpha_axi = alpha / sqrt 2`). The disc is uniformly loaded, radius `a`;
//!     the deflection is read at the centre (closed form, derived below) and
//!     from the rim outward (J&S eq. 4, with one sign corrected against the
//!     sourced point-load solution: see `disc_outside_factor`).
//!  2. Te. The depth of the 450 C isotherm (Watts 2016 via Bellas et al. 2022:
//!     "~450 C" at the Hawaiian Islands, flexure.md F3-F4) of the cooling
//!     lithosphere at the plate's age when the load goes on (A6: ~90 Ma along
//!     the Hawaiian Ridge). The default cooling is the HALF-SPACE solution
//!     with the GDH1 mantle temperature and the Parsons & Sclater diffusivity
//!     (the isotherms of Bellas et al. Fig. 5 are half-space,
//!     flexure.md F2); the PLATE model (series) is selectable. Each load
//!     increment takes the Te of its own moment and keeps it.
//!  3. The response is instantaneous and elastic, as Moore 1987 p. 99 reads
//!     it ("downbowing of the crust is an almost immediate response to
//!     volcanic loading"); nothing relaxes after the load stops, and the load
//!     does not move with the plate.
//!  4. The volcano is a column of the island's own footprint (as `island.rs`),
//!     built from `volume / (area (1 - porosity))`; its pile starts on the sea
//!     floor of the plate's age (GDH1 or PS77 depth), or at a stated summit
//!     (an older edifice already supported: its weight is not re-applied).
//!     An increment's load is its weight less the water it displaces where it
//!     is below sea level (Moore p. 99: "its effective weight is 1 g/cm3
//!     greater" above it); the sag it makes is filled by the pile, so the
//!     top rises by the erupted thickness less the sag.
//!  5. The sea floor also sinks thermally with the plate's age (GDH1 / PS77).
//!  6. The reef (`reef`): its top grows at the site's sourced accretion rate
//!     shaped by the depth law of Porites lobata (Fletcher et al. 2008),
//!     never above the sea surface, never below the drowning depth; stage
//!     fringing -> barrier -> atoll by the lagoon and the summit; drowned when
//!     relative sea-level rise outruns growth to the drowning depth.
//!
//! Not modelled (nothing sourced): erosion of the emergent volcano (no file
//! gives a rate; `ReefSettings::erosion_mm_yr` is 0, a flagged gap), the
//! lithosphere's viscoelastic relaxation, the plate's motion off the plume
//! (the load is fixed on the plate), the swell's subsidence (Huppert et al.
//! 2020: 0.37 mm/yr on the Pacific plate, hawaii-subsidence.md section 3; off
//! unless `swell_mm_yr` is set), the load's shape (a uniform disc, not a cone).

use super::deposit::YEAR_S;
use super::island;
use super::layer::Layer;
use libm::{cos, erf, exp, floor, log, pow, sin, sqrt};
use std::f64::consts::PI;

// ---------------------------------------------------------------------------
// Constants
// ---------------------------------------------------------------------------

/// Standard gravity, m/s2. judgment: the CGPM value, the one `island.rs` uses
/// for Earth (9.80665; flexure.md's derived tables use 9.81).
pub const G_STD: f64 = 9.80665;

/// Mantle density, kg/m3: Parsons & Sclater 1977 eq. 18 "3.33 g cm^-3"
/// (seafloor-depth.md 1c); Stein & Stein 1992 p. 125 "3,330 kg m^-3" (2b);
/// MacGregor et al. 2023 (3,330 and 3,300) and Huppert et al. 2020 (3330)
/// (flexure.md E).
pub const RHO_MANTLE: f64 = 3330.0;

/// Water density, kg/m3: P&S eq. 18 "1.0 g cm^-3"; S&S p. 125 "1,000"
/// (seafloor-depth.md 1c, 2b).
pub const RHO_WATER: f64 = 1000.0;

/// Thermal conductivity, W/m/K: Stein & Stein 1992 p. 125, "3.138 W m^-1 K^-1
/// (7.5 x 10^-3 cal K^-1 cm^-1 s^-1)" (seafloor-depth.md 2b); P&S eq. 18.
pub const K_COND: f64 = 3.138;

/// Specific heat, J/kg/K: P&S eq. 18 "C_p = 0.28 cal g^-1 C^-1"
/// (seafloor-depth.md 1c) at 4184 J/kcal. judgment: the thermochemical
/// calorie (4.184 J), which S&S's own conversion of k (7.5e-3 cal ... =
/// 3.138 W) confirms: 7.5e-3 x 4.184 x 100 = 3.138.
pub const CP: f64 = 0.28 * 4184.0;

/// Thermal diffusivity kappa = k / (rho C_p), m2/s: 0.804e-6, the value
/// seafloor-depth.md derives from P&S p. 804's definition and eq. 18.
pub const KAPPA: f64 = K_COND / (RHO_MANTLE * CP);

/// Seconds in a million years (`YEAR_S`, the Julian year).
pub const MYR_S: f64 = 1.0e6 * YEAR_S;

/// Surface temperature of the cooling model, C. judgment: 0 C (the sea
/// floor's; the files do not print the models' surface temperature).
pub const T_SURFACE_C: f64 = 0.0;

/// Young's modulus, Pa, and Poisson's ratio: Watts et al. 2025 Methods "a
/// Young's modulus of 100 GPa and Poisson's ratio of 0.25"; Huppert et al.
/// 2020 "10^11 Pa ... 0.25"; T&S p. 221 (100 GPa, 0.25) (flexure.md E, B5).
pub const E_PA: f64 = 100.0e9;
pub const NU: f64 = 0.25;

/// Density of the moat's infill, kg/m3: MacGregor et al. 2023 p. 14, "an
/// average infill density of 2,701 kg/m3" (flexure.md E); the Hawaiian moats
/// "are partially filled with volcanoclastic material, pelagic sediments, and
/// the products of mass wasting" (flexure.md G).
pub const RHO_INFILL_HAWAII: f64 = 2701.0;

/// The 450 C isotherm that sets Te under the Hawaiian Islands (Watts 2016 via
/// Bellas et al. 2022 p. 2; flexure.md F3), C.
pub const TE_ISOTHERM_C: f64 = 450.0;

/// Average subsidence of a swell as the plate carries an island off it,
/// mm/yr, Pacific plate: Huppert et al. 2020, "0.37 mm/year" (hawaii-
/// subsidence.md section 3). Not part of the default run (`swell_mm_yr`).
pub const SWELL_MM_YR_PACIFIC: f64 = 0.37;

/// Plate age at loading along the Hawaiian Ridge, Ma: Watts et al. 2025 p. 2,
/// "constant at ~90 Ma" (flexure.md F5).
pub const HAWAII_PLATE_AGE_MA: f64 = 90.0;

/// GDH1 (Stein & Stein 1992, p. 126; seafloor-depth.md 2a-2b): ridge depth,
/// the young-plate coefficient (m per sqrt Myr), the join age (Myr), the old
/// asymptote, the exponential amplitude and rate (per Myr), plate thickness
/// (m), basal temperature (C), thermal expansion (1/K).
pub const GDH1_RIDGE_M: f64 = 2600.0;
pub const GDH1_SQRT_COEF: f64 = 365.0;
pub const GDH1_JOIN_MYR: f64 = 20.0;
pub const GDH1_ASYMPTOTE_M: f64 = 5651.0;
pub const GDH1_EXP_AMP_M: f64 = 2473.0;
pub const GDH1_EXP_RATE: f64 = 0.0278;
pub const GDH1_PLATE_M: f64 = 95.0e3;
pub const GDH1_T_BASE_C: f64 = 1450.0;
pub const GDH1_ALPHA: f64 = 3.1e-5;

/// Parsons & Sclater 1977 (seafloor-depth.md 1a-1b): ridge depth 2500 m,
/// 350 m per sqrt Myr (eq. 21, for 0 < t < 70), the asymptote 6400 m, the
/// amplitude 3200 m and e-folding 62.8 Myr (eq. 22, "good for t > 20"); the
/// plate: 125 km, 1350 C, 3.2e-5 /K (abstract).
pub const PS77_RIDGE_M: f64 = 2500.0;
pub const PS77_SQRT_COEF: f64 = 350.0;
pub const PS77_ASYMPTOTE_M: f64 = 6400.0;
pub const PS77_EXP_AMP_M: f64 = 3200.0;
pub const PS77_TAU_MYR: f64 = 62.8;
pub const PS77_PLATE_M: f64 = 125.0e3;
pub const PS77_T_BASE_C: f64 = 1350.0;
pub const PS77_ALPHA: f64 = 3.2e-5;
/// Where the model switches from the square root to the exponential.
// judgment: 20 Myr, the age P&S say the exponential holds from; the file's
// derived table has the two within 8 m there (4065 / 4073 m), and GDH1 joins
// at the same age.
pub const PS77_JOIN_MYR: f64 = 20.0;

// ---------------------------------------------------------------------------
// Sea-floor depth with age
// ---------------------------------------------------------------------------

/// Which depth-age relation.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum DepthModel {
    /// Stein & Stein 1992 GDH1 (seafloor-depth.md 2a).
    Gdh1,
    /// Parsons & Sclater 1977 (seafloor-depth.md 1b).
    Ps77,
}

/// Depth of the sea floor (top of the crust), m below sea level, at `age_myr`.
/// GDH1: 2600 + 365 sqrt(t) for t < 20, 5651 - 2473 exp(-0.0278 t) after.
/// P&S: 2500 + 350 sqrt(t) for t < 20 (judgment, see `PS77_JOIN_MYR`),
/// 6400 - 3200 exp(-t/62.8) after.
pub fn seafloor_depth_m(m: DepthModel, age_myr: f64) -> f64 {
    let t = age_myr.max(0.0);
    match m {
        DepthModel::Gdh1 => {
            if t < GDH1_JOIN_MYR {
                GDH1_RIDGE_M + GDH1_SQRT_COEF * sqrt(t)
            } else {
                GDH1_ASYMPTOTE_M - GDH1_EXP_AMP_M * exp(-GDH1_EXP_RATE * t)
            }
        }
        DepthModel::Ps77 => {
            if t < PS77_JOIN_MYR {
                PS77_RIDGE_M + PS77_SQRT_COEF * sqrt(t)
            } else {
                PS77_ASYMPTOTE_M - PS77_EXP_AMP_M * exp(-t / PS77_TAU_MYR)
            }
        }
    }
}

/// Thermal subsidence rate of the sea floor, mm/yr: the age derivative of
/// `seafloor_depth_m` (1 m per Myr is 1e-3 mm/yr). The age is floored at 1e-6
/// Myr (the square-root law's rate is infinite at the ridge).
pub fn seafloor_rate_mm_yr(m: DepthModel, age_myr: f64) -> f64 {
    let t = age_myr.max(1.0e-6);
    let m_per_myr = match m {
        DepthModel::Gdh1 => {
            if t < GDH1_JOIN_MYR {
                GDH1_SQRT_COEF / (2.0 * sqrt(t))
            } else {
                GDH1_EXP_AMP_M * GDH1_EXP_RATE * exp(-GDH1_EXP_RATE * t)
            }
        }
        DepthModel::Ps77 => {
            if t < PS77_JOIN_MYR {
                PS77_SQRT_COEF / (2.0 * sqrt(t))
            } else {
                PS77_EXP_AMP_M / PS77_TAU_MYR * exp(-t / PS77_TAU_MYR)
            }
        }
    };
    m_per_myr * 1.0e-3
}

/// The half-space model's depth coefficient, m per sqrt(Myr):
/// `2 alpha rho_m (T_m - T_s) / (rho_m - rho_w) sqrt(kappa / pi)` (the
/// half-space cooling law behind the 365 and 350 of the two papers; the
/// closed form is the textbook one, not printed in the extracts, and is
/// checked against the printed 365 and 350 in the tests).
pub fn halfspace_depth_coef(alpha_per_k: f64, t_mantle_c: f64, t_surface_c: f64) -> f64 {
    2.0 * alpha_per_k * RHO_MANTLE * (t_mantle_c - t_surface_c) / (RHO_MANTLE - RHO_WATER) * sqrt(KAPPA / PI) * sqrt(MYR_S)
}

// ---------------------------------------------------------------------------
// The cooling lithosphere and Te
// ---------------------------------------------------------------------------

/// The thermal model of the lithosphere.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Cooling {
    /// Half-space: `T = Ts + (Tm - Ts) erf(z / (2 sqrt(kappa t)))`.
    HalfSpace { t_mantle_c: f64 },
    /// Plate of thickness `thick_m` held at `t_base_c` at its foot:
    /// `T = Ts + (T1 - Ts) [z/a + sum_n 2/(n pi) sin(n pi z/a) exp(-n^2 pi^2 kappa t / a^2)]`
    /// (the first term of the series is the `8/pi^2 exp(-kappa pi^2 t/a^2)`
    /// of GDH1's depth law, seafloor-depth.md 2a; the series itself is the
    /// textbook plate solution, not printed in the extracts).
    Plate { t_base_c: f64, thick_m: f64 },
}

impl Cooling {
    pub const GDH1_HALF_SPACE: Cooling = Cooling::HalfSpace { t_mantle_c: GDH1_T_BASE_C };
    pub const GDH1_PLATE: Cooling = Cooling::Plate { t_base_c: GDH1_T_BASE_C, thick_m: GDH1_PLATE_M };
    pub const PS77_HALF_SPACE: Cooling = Cooling::HalfSpace { t_mantle_c: PS77_T_BASE_C };
    pub const PS77_PLATE: Cooling = Cooling::Plate { t_base_c: PS77_T_BASE_C, thick_m: PS77_PLATE_M };

    /// Temperature, C, at depth `z_m` below the sea floor of age `age_myr`.
    pub fn temperature_c(self, t_surface_c: f64, z_m: f64, age_myr: f64) -> f64 {
        let ts = t_surface_c;
        let age_s = age_myr.max(0.0) * MYR_S;
        let deep = match self {
            Cooling::HalfSpace { t_mantle_c } => t_mantle_c,
            Cooling::Plate { t_base_c, .. } => t_base_c,
        };
        if z_m <= 0.0 {
            return ts;
        }
        if age_s <= 0.0 {
            return deep;
        }
        let half = |t_m: f64| ts + (t_m - ts) * erf(z_m / (2.0 * sqrt(KAPPA * age_s)));
        match self {
            Cooling::HalfSpace { t_mantle_c } => half(t_mantle_c),
            Cooling::Plate { t_base_c, thick_m } => {
                if z_m >= thick_m {
                    return t_base_c;
                }
                let r = KAPPA * age_s / (thick_m * thick_m);
                // Before the foot feels the surface the half-space is the
                // plate (erfc(a / 2 sqrt(kappa t)) < 1e-12 for r < 1e-3).
                if r < 1.0e-3 {
                    return half(t_base_c);
                }
                let mut s = z_m / thick_m;
                for n in 1..400 {
                    let nf = n as f64;
                    let e = nf * nf * PI * PI * r;
                    if e > 60.0 {
                        break;
                    }
                    s += 2.0 / (nf * PI) * sin(nf * PI * z_m / thick_m) * exp(-e);
                }
                ts + (t_base_c - ts) * s
            }
        }
    }

    /// Depth of the `theta_c` isotherm, m, at `age_myr` (bisection on the
    /// temperature, which rises with depth in both models). 0 at age 0 or when
    /// `theta_c` is at or under the surface; the plate's thickness (half-space:
    /// infinity) when `theta_c` is at or over the deep temperature.
    pub fn isotherm_depth_m(self, t_surface_c: f64, theta_c: f64, age_myr: f64) -> f64 {
        let age_s = age_myr.max(0.0) * MYR_S;
        let (deep, top) = match self {
            Cooling::HalfSpace { t_mantle_c } => (t_mantle_c, f64::INFINITY),
            Cooling::Plate { t_base_c, thick_m } => (t_base_c, thick_m),
        };
        if age_s <= 0.0 || theta_c <= t_surface_c {
            return 0.0;
        }
        if theta_c >= deep {
            return top;
        }
        let mut lo = 0.0;
        let mut hi = match self {
            Cooling::HalfSpace { .. } => 12.0 * sqrt(KAPPA * age_s),
            Cooling::Plate { thick_m, .. } => thick_m,
        };
        for _ in 0..80 {
            let mid = 0.5 * (lo + hi);
            if self.temperature_c(t_surface_c, mid, age_myr) < theta_c {
                lo = mid;
            } else {
                hi = mid;
            }
        }
        0.5 * (lo + hi)
    }
}

/// Elastic thickness Te, m: the depth of the ~450 C isotherm at the plate's
/// age at loading (`TE_ISOTHERM_C`, flexure.md F3-F6).
pub fn elastic_thickness_m(c: Cooling, age_myr: f64) -> f64 {
    c.isotherm_depth_m(T_SURFACE_C, TE_ISOTHERM_C, age_myr)
}

// ---------------------------------------------------------------------------
// The thin elastic plate
// ---------------------------------------------------------------------------

/// Flexural rigidity, N m: Turcotte & Schubert eq. 3.72, `E h^3 / (12 (1 -
/// nu^2))` (flexure.md B1).
pub fn rigidity(e_pa: f64, te_m: f64, nu: f64) -> f64 {
    e_pa * te_m * te_m * te_m / (12.0 * (1.0 - nu * nu))
}

/// Flexural parameter of a line load, m: `(4 D / (drho g))^(1/4)` (Colorado
/// notes eq. 24, UBC eq. 21, gFlex alpha_1D; flexure.md C1, C2, D2).
pub fn alpha_line(d: f64, drho: f64, g: f64) -> f64 {
    pow(4.0 * d / (drho * g), 0.25)
}

/// Flexural parameter of a point or disc load, m: `(D / (drho g))^(1/4)`
/// (gFlex alpha_2D; Johnson & Sandwell eq. 6, `alpha_axi = alpha_car / sqrt
/// 2`; flexure.md D1, D2).
pub fn alpha_axi(d: f64, drho: f64, g: f64) -> f64 {
    pow(d / (drho * g), 0.25)
}

/// An elastic plate with its fluid below and its infill above.
#[derive(Clone, Copy, Debug)]
pub struct Plate {
    pub te_m: f64,
    pub e_pa: f64,
    pub nu: f64,
    pub rho_mantle: f64,
    /// What fills the depression: water (1000) for the open sea, the volcano's
    /// own rock for an island (T&S 3.103 and UBC: delta-rho = rho_mantle -
    /// rho_infill).
    pub rho_infill: f64,
    pub g: f64,
}

impl Plate {
    /// The Hawaiian plate of MacGregor et al. 2023 (Te 26.7 km, flexure.md E)
    /// with the constants above.
    pub fn hawaii(te_m: f64) -> Plate {
        Plate { te_m, e_pa: E_PA, nu: NU, rho_mantle: RHO_MANTLE, rho_infill: RHO_INFILL_HAWAII, g: G_STD }
    }

    pub fn rigidity(&self) -> f64 {
        rigidity(self.e_pa, self.te_m, self.nu)
    }

    /// `rho_mantle - rho_infill`, kg/m3.
    pub fn drho(&self) -> f64 {
        self.rho_mantle - self.rho_infill
    }

    pub fn alpha_line(&self) -> f64 {
        alpha_line(self.rigidity(), self.drho(), self.g)
    }

    pub fn alpha_axi(&self) -> f64 {
        alpha_axi(self.rigidity(), self.drho(), self.g)
    }

    /// Deflection under a line load of `v0_n_per_m` N per metre of line, m,
    /// positive down, at distance `x_m` from the line, on an unbroken plate:
    /// `w = w0 exp(-x/alpha) (cos x/alpha + sin x/alpha)`, `w0 = V0 alpha^3 /
    /// (8 D)` (Colorado eqs. 27-28, gFlex 1-D; flexure.md C1, D2).
    pub fn line_deflection(&self, v0_n_per_m: f64, x_m: f64) -> f64 {
        let a = self.alpha_line();
        let w0 = v0_n_per_m * a * a * a / (8.0 * self.rigidity());
        let u = x_m.abs() / a;
        w0 * exp(-u) * (cos(u) + sin(u))
    }

    /// Where a line load's depression ends and the forebulge begins, m: the
    /// zero crossing at `0.75 pi alpha` (Colorado text, flexure.md C1).
    pub fn line_zero_m(&self) -> f64 {
        0.75 * PI * self.alpha_line()
    }

    /// Distance to the forebulge's crest, m: `pi alpha` (gFlex "flexural
    /// half-wavelength"; UBC eq. 23 `xb - x0 = pi alpha / 4`; flexure.md C2,
    /// D2).
    pub fn line_bulge_m(&self) -> f64 {
        PI * self.alpha_line()
    }

    /// The forebulge's height as a share of the line load's maximum
    /// deflection: `exp(-pi)` (flexure.md C3 derives it; the Colorado text
    /// says "just under 5%").
    pub fn line_bulge_share() -> f64 {
        exp(-PI)
    }

    /// Deflection under a point load of `p_n` newtons at distance `r_m`, m,
    /// positive down: `w = P alpha^2 / (2 pi D) (-kei(r / alpha))` (gFlex
    /// 2-D, flexure.md D2, with the sign of w taken downward).
    pub fn point_deflection(&self, p_n: f64, r_m: f64) -> f64 {
        let a = self.alpha_axi();
        -p_n * a * a / (2.0 * PI * self.rigidity()) * kelvin(r_m / a).kei
    }

    /// Deflection of the plate at `r_m >= a_m` from the centre of a uniform
    /// disc load of `p0_pa` over radius `a_m`, m, positive down: Johnson &
    /// Sandwell eq. 4 (flexure.md D1) in the form `disc_outside_factor`
    /// derives. Inside the disc `r` is read as `a`.
    pub fn disc_deflection(&self, p0_pa: f64, a_m: f64, r_m: f64) -> f64 {
        let alpha = self.alpha_axi();
        p0_pa / (self.drho() * self.g) * disc_outside_factor(a_m / alpha, r_m.max(a_m) / alpha)
    }

    /// Deflection at the centre of the disc, m: `(p0 / (drho g)) (1 + X
    /// ker'(X))`, X = a/alpha. Derived (not in the extracts) from the
    /// point-load solution integrated over the disc with the Kelvin identity
    /// `int x kei dx = -x ker'(x) - 1`; the tests check it against the
    /// numerical integral of the point-load solution of the sources.
    pub fn disc_center(&self, p0_pa: f64, a_m: f64) -> f64 {
        p0_pa / (self.drho() * self.g) * disc_center_factor(a_m / self.alpha_axi())
    }

    /// Where an axisymmetric load's depression ends, m: `kei`'s first zero
    /// (3.914 alpha, derived by `kei_zero`) from the load's centre.
    pub fn axi_zero_m(&self) -> f64 {
        kei_zero() * self.alpha_axi()
    }

    /// Distance of the axisymmetric forebulge's crest from the load's centre,
    /// m: where `kei` peaks (4.93 alpha, derived by `kei_peak`).
    pub fn axi_bulge_m(&self) -> f64 {
        kei_peak() * self.alpha_axi()
    }
}

// ---------------------------------------------------------------------------
// Kelvin functions (Abramowitz & Stegun 9.9, 9.10)
// ---------------------------------------------------------------------------

const EULER_GAMMA: f64 = 0.577_215_664_901_532_9;

/// Largest argument the power series is used for; beyond it the asymptotic
/// form of `ker` and `kei` (A&S 9.10) is, and the rest are not available.
const KELVIN_SERIES_MAX: f64 = 14.0;

/// ber, bei, ker, kei and their first derivatives.
#[derive(Clone, Copy, Debug)]
pub struct Kelvin {
    pub ber: f64,
    pub bei: f64,
    pub ker: f64,
    pub kei: f64,
    pub dber: f64,
    pub dbei: f64,
    pub dker: f64,
    pub dkei: f64,
}

/// The Kelvin functions of order 0 at `x > 0`. A&S 9.9.10-9.9.13's power
/// series (`psi(n) = -gamma + sum_{m<n} 1/m`) and their term-by-term
/// derivatives; for `x > 14` only `ker` and `kei` (from `K0(x e^{i pi/4})`'s
/// asymptotic expansion), the other six fields NaN.
pub fn kelvin(x: f64) -> Kelvin {
    let x = x.max(1.0e-300);
    if x > KELVIN_SERIES_MAX {
        // ker + i kei = K0(z), z = x e^{i pi/4}; K0(z) ~ sqrt(pi/2z) e^{-z}
        // (1 - 1/(8z) + 9/(128 z^2) - 225/(3072 z^3)).
        let s = 1.0 / sqrt(2.0);
        let zr = x * s;
        let zi = x * s;
        // 1/z = (1 - i) / (x sqrt 2), as (re, im).
        let (ir, ii) = (s / x, -s / x);
        let mul = |a: (f64, f64), b: (f64, f64)| (a.0 * b.0 - a.1 * b.1, a.0 * b.1 + a.1 * b.0);
        let i2 = mul((ir, ii), (ir, ii));
        let i3 = mul(i2, (ir, ii));
        let series = (
            1.0 - ir / 8.0 + 9.0 / 128.0 * i2.0 - 225.0 / 3072.0 * i3.0,
            -ii / 8.0 + 9.0 / 128.0 * i2.1 - 225.0 / 3072.0 * i3.1,
        );
        // sqrt(pi / 2z) = sqrt(pi / 2x) e^{-i pi/8}; e^{-z} = e^{-zr} e^{-i zi}.
        let amp = sqrt(PI / (2.0 * x)) * exp(-zr);
        let ph = -PI / 8.0 - zi;
        let pre = (amp * cos(ph), amp * sin(ph));
        let k = mul(pre, series);
        return Kelvin { ber: f64::NAN, bei: f64::NAN, ker: k.0, kei: k.1, dber: f64::NAN, dbei: f64::NAN, dker: f64::NAN, dkei: f64::NAN };
    }
    let q = x * x / 4.0;
    let q2 = q * q;
    let lx = log(x / 2.0);
    let (mut ber, mut bei, mut sk, mut se) = (0.0, 0.0, 0.0, 0.0);
    let (mut dber, mut dbei, mut dsk, mut dse) = (0.0, 0.0, 0.0, 0.0);
    // a_k = (-1)^k q^(2k) / ((2k)!)^2 ; b_k = (-1)^k q^(2k+1) / ((2k+1)!)^2.
    let (mut a, mut b) = (1.0, q);
    // Harmonic numbers: h = H_{2k} for psi(2k+1), h + 1/(2k+1) for psi(2k+2).
    let mut h = 0.0;
    for k in 0..80usize {
        let kf = k as f64;
        let psi_a = -EULER_GAMMA + h;
        let psi_b = -EULER_GAMMA + h + 1.0 / (2.0 * kf + 1.0);
        ber += a;
        bei += b;
        sk += psi_a * a;
        se += psi_b * b;
        dber += a * 4.0 * kf / x;
        dbei += b * (4.0 * kf + 2.0) / x;
        dsk += psi_a * a * 4.0 * kf / x;
        dse += psi_b * b * (4.0 * kf + 2.0) / x;
        let small = a.abs() < 1.0e-19 * (1.0 + ber.abs()) && b.abs() < 1.0e-19 * (1.0 + bei.abs());
        if small && kf > 2.0 {
            break;
        }
        let fa = (2.0 * kf + 1.0) * (2.0 * kf + 2.0);
        let fb = (2.0 * kf + 2.0) * (2.0 * kf + 3.0);
        a *= -q2 / (fa * fa);
        b *= -q2 / (fb * fb);
        h += 1.0 / (2.0 * kf + 1.0) + 1.0 / (2.0 * kf + 2.0);
    }
    let ker = -lx * ber + PI / 4.0 * bei + sk;
    let kei = -lx * bei - PI / 4.0 * ber + se;
    let dker = -ber / x - lx * dber + PI / 4.0 * dbei + dsk;
    let dkei = -bei / x - lx * dbei - PI / 4.0 * dber + dse;
    Kelvin { ber, bei, ker, kei, dber, dbei, dker, dkei }
}

/// Where `kei` first crosses zero (x in units of the axisymmetric flexural
/// parameter): bisection on the series, 3.914.
pub fn kei_zero() -> f64 {
    let (mut lo, mut hi) = (3.0, 5.0);
    for _ in 0..60 {
        let mid = 0.5 * (lo + hi);
        if kelvin(mid).kei < 0.0 {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    0.5 * (lo + hi)
}

/// Where `kei` peaks after its zero (the forebulge's crest, units of alpha):
/// the zero of `kei'`, bisection on the series, 4.93.
pub fn kei_peak() -> f64 {
    let (mut lo, mut hi) = (4.0, 6.0);
    for _ in 0..60 {
        let mid = 0.5 * (lo + hi);
        if kelvin(mid).dkei > 0.0 {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    0.5 * (lo + hi)
}

/// `1 + X ker'(X)`: the deflection at a uniform disc's centre in units of the
/// local isostatic one `p0 / (drho g)`; 1 for a disc much wider than alpha.
fn disc_center_factor(x_disc: f64) -> f64 {
    if x_disc <= 0.0 {
        return 0.0;
    }
    if x_disc > KELVIN_SERIES_MAX {
        return 1.0;
    }
    1.0 + x_disc * kelvin(x_disc).dker
}

/// The deflection at `r >= a` of a uniform disc in units of `p0 / (drho g)`,
/// down: `X (ber'(X) ker(x) - bei'(X) kei(x))`, X = a/alpha, x = r/alpha. The
/// ring solution (Graf's addition theorem on the point load of the sources)
/// integrated over the disc with `int s ber = s bei'`, `int s bei = -s ber'`.
/// Johnson & Sandwell eq. 4 as the extract prints it (flexure.md D1) has a
/// plus between the two terms and the up-positive sign; the point-load
/// solution of the sources, integrated numerically over a disc, needs the
/// minus (the tests do that integral), so the minus is used.
/// A disc wider than 14 alpha is read as one of 14 alpha whose edge is
/// brought to the same distance from the point (the edge's profile depends on
/// `r - a` once the disc is wide).
fn disc_outside_factor(x_disc: f64, x_r: f64) -> f64 {
    if x_disc <= 0.0 {
        return 0.0;
    }
    let shift = (x_disc - KELVIN_SERIES_MAX).max(0.0);
    let xd = x_disc - shift;
    let xr = (x_r - shift).max(xd);
    let kd = kelvin(xd);
    let kr = kelvin(xr);
    xd * (kd.dber * kr.ker - kd.dbei * kr.kei)
}

// ---------------------------------------------------------------------------
// The island on the plate
// ---------------------------------------------------------------------------

/// Everything the island's flexure takes: sourced where a source gives it.
#[derive(Clone, Debug)]
pub struct FlexSettings {
    /// Age of the sea floor when the volcano starts loading it, Myr: ~90 Ma
    /// along the Hawaiian Ridge (`HAWAII_PLATE_AGE_MA`).
    pub age_myr: f64,
    pub depth: DepthModel,
    pub cooling: Cooling,
    pub e_pa: f64,
    pub nu: f64,
    pub rho_mantle: f64,
    pub rho_infill: f64,
    pub rho_water: f64,
    pub g: f64,
    /// Footprint of the load, m2: the volcano's disc (`island.rs`'s
    /// `island_km2`).
    pub area_m2: f64,
    /// Porosity (0..1) of the pile: its bulk thickness is the dense-rock
    /// volume over `area (1 - porosity)` (`island.rs`).
    pub porosity: f64,
    /// Elevation of the pile's top at the start, m above sea level; `None`
    /// is the sea floor of the plate's age (the volcano starts on it).
    pub top0_m: Option<f64>,
    /// Distance from the load's centre at which the moat is read, m: the
    /// Hawaiian Deep's arc, "a radius of about 140 km" (Moore 1987 p. 85;
    /// hawaii-subsidence.md 1a).
    pub moat_r_m: f64,
    /// Subsidence of the hot-spot swell the island rides off, mm/yr, added to
    /// the plate's thermal subsidence. judgment: 0 (off); `SWELL_MM_YR_PACIFIC`
    /// is the sourced average.
    pub swell_mm_yr: f64,
}

impl Default for FlexSettings {
    /// The Hawaiian plate: 90 Ma, GDH1 depth and half-space cooling, E = 100
    /// GPa, nu = 0.25, mantle 3330, infill 2701 (MacGregor 2023), a disc of
    /// the Big Island's area.
    // judgment: 10,433 km2, the Big Island (the figure `island.rs` cites from
    // Dessert et al. 2003), as the load's footprint; porosity 0 (the load's
    // density is the bulk 2737 of MacGregor et al. 2023 p. 14, flexure.md E).
    fn default() -> FlexSettings {
        FlexSettings {
            age_myr: HAWAII_PLATE_AGE_MA,
            depth: DepthModel::Gdh1,
            cooling: Cooling::GDH1_HALF_SPACE,
            e_pa: E_PA,
            nu: NU,
            rho_mantle: RHO_MANTLE,
            rho_infill: RHO_INFILL_HAWAII,
            rho_water: RHO_WATER,
            g: G_STD,
            area_m2: 10_433.0e6,
            porosity: 0.0,
            top0_m: None,
            moat_r_m: 140.0e3,
            swell_mm_yr: 0.0,
        }
    }
}

impl FlexSettings {
    /// The plate at `age_myr` of the sea floor (Te from the isotherm).
    pub fn plate_at(&self, age_myr: f64) -> Plate {
        Plate {
            te_m: elastic_thickness_m(self.cooling, age_myr),
            e_pa: self.e_pa,
            nu: self.nu,
            rho_mantle: self.rho_mantle,
            rho_infill: self.rho_infill,
            g: self.g,
        }
    }

    /// Radius of the load's disc, m.
    pub fn disc_radius_m(&self) -> f64 {
        sqrt(self.area_m2 / PI)
    }
}

/// One step of the load history.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Step {
    pub dt_years: f64,
    /// Dense-rock volume erupted in the step, m3.
    pub volume_m3: f64,
    /// Density of that rock, kg/m3 (`layer_density_kg_m3`, or
    /// `magma::melt_density` for a liquid).
    pub density_kg_m3: f64,
    /// Sea level during the step, m (0 = the start's).
    pub sea_level_m: f64,
}

impl Step {
    /// A step that erupts the rock of `l` (its solid volume and density).
    pub fn of_layer(l: &Layer, dt_years: f64, sea_level_m: f64) -> Step {
        let solid_m3 = island::bulk_volume_m3(l) * ((1000 - l.porosity_pm.min(999)) as f64 / 1000.0);
        Step { dt_years, volume_m3: solid_m3, density_kg_m3: layer_density_kg_m3(l), sea_level_m }
    }
}

/// Density of a layer's solid, kg/m3: its solid mass over its solid volume,
/// the phases by `phase::molar_volume` and glass at `quench`'s density (the
/// volumes `island::bulk_volume_m3` uses). 0 for an empty layer.
pub fn layer_density_kg_m3(l: &Layer) -> f64 {
    let solid_m3 = island::bulk_volume_m3(l) * ((1000 - l.porosity_pm.min(999)) as f64 / 1000.0);
    if !(solid_m3 > 0.0) {
        return 0.0;
    }
    l.solid_mass_g() / solid_m3 / 1000.0
}

/// One load increment, kept so the final deflection can be read anywhere.
#[derive(Clone, Copy, Debug)]
pub struct Inc {
    /// Topographic load of the increment, Pa.
    pub q_pa: f64,
    /// The axisymmetric flexural parameter it was laid under, m.
    pub alpha_m: f64,
}

/// One row of the subsidence run (the end of a step).
#[derive(Clone, Copy, Debug)]
pub struct Sub {
    pub t_years: f64,
    /// Age of the sea floor, Myr.
    pub age_myr: f64,
    /// Te laid under this step's load, m, and the flexural parameter, m.
    pub te_m: f64,
    pub alpha_m: f64,
    /// Bulk thickness erupted so far, m.
    pub built_m: f64,
    /// Flexural deflection so far, m, down: at the centre, the rim, and at
    /// the moat radius.
    pub flex_center_m: f64,
    pub flex_rim_m: f64,
    pub moat_m: f64,
    /// Thermal subsidence of the sea floor so far, m.
    pub thermal_m: f64,
    /// Elevation of the pile's top and of its base (the old sea floor under
    /// the centre), m above sea level.
    pub top_m: f64,
    pub base_m: f64,
    pub sea_level_m: f64,
    /// Subsidence rate at the centre in this step, mm/yr (flexure + thermal),
    /// and the flexural part alone.
    pub rate_mm_yr: f64,
    pub flex_rate_mm_yr: f64,
    /// Share of this step's eruption that lay below the sea.
    pub sea_share: f64,
    pub emerged: bool,
}

/// The whole run.
#[derive(Clone, Debug)]
pub struct SubsideRun {
    pub rows: Vec<Sub>,
    pub incs: Vec<Inc>,
    pub a_m: f64,
    pub drho: f64,
    pub g: f64,
    /// Depth of the sea floor at the start, m (GDH1 or P&S at the start age).
    pub floor_depth0_m: f64,
}

/// The arch the flexure leaves, from the load's centre.
#[derive(Clone, Copy, Debug)]
pub struct Arch {
    /// Radius where the depression ends, m.
    pub zero_m: f64,
    /// Radius of the arch's crest, m, and its height, m (up).
    pub crest_m: f64,
    pub uplift_m: f64,
}

impl SubsideRun {
    /// Cumulative deflection at `r_m` from the centre, m down (negative = up):
    /// the sum of every increment's disc under its own alpha (for `r >= a`).
    pub fn deflection_at(&self, r_m: f64) -> f64 {
        let mut w = 0.0;
        for inc in &self.incs {
            if inc.q_pa == 0.0 {
                continue;
            }
            let x = self.a_m / inc.alpha_m;
            w += inc.q_pa / (self.drho * self.g) * disc_outside_factor(x, r_m.max(self.a_m) / inc.alpha_m);
        }
        w
    }

    /// The first arch outside the depression, scanned in `step_m` from the
    /// rim out to `reach_m`; `None` if the deflection never goes up.
    pub fn arch(&self, step_m: f64, reach_m: f64) -> Option<Arch> {
        let mut r = self.a_m;
        let mut zero = None;
        let mut best: Option<(f64, f64)> = None;
        let mut prev = self.deflection_at(r);
        while r < reach_m {
            r += step_m;
            let w = self.deflection_at(r);
            if zero.is_none() && prev > 0.0 && w <= 0.0 {
                zero = Some(r - step_m * w / (w - prev));
            }
            if zero.is_some() {
                match best {
                    Some((_, bw)) if w > bw => break,
                    _ if w < 0.0 => best = Some((r, w)),
                    _ => {}
                }
            }
            prev = w;
        }
        let (crest_m, w) = best?;
        Some(Arch { zero_m: zero?, crest_m, uplift_m: -w })
    }

    /// Fraction of the pile's erupted thickness the centre has sunk by.
    pub fn offset(&self) -> f64 {
        self.rows.last().map_or(0.0, |r| if r.built_m > 0.0 { r.flex_center_m / r.built_m } else { 0.0 })
    }
}

type R<T> = Result<T, String>;

/// Lay a load history on the plate and read the island sinking: the pile's
/// top, the deflection under the centre and the rim, the moat, the plate's
/// thermal subsidence. See the module header for the model.
///
/// Each step: Te from the isotherm at the plate's mid-step age; `dH` the bulk
/// thickness erupted; the share of it below the sea (island.rs's `f_sea`
/// rule on the top's rise) sets the increment's density `rho_b - rho_w
/// share`; the sag `dw` it makes at the centre fills with the pile, so the top
/// rises by `dH - dw` and the topographic load is `g rho_eff (dH - dw)`:
/// `dw = kappa dH / (1 + kappa)`, `kappa = c rho_eff / drho`, `c` the disc's
/// centre factor (1 for a wide disc: Airy). The same load, uniform over the
/// disc, gives the rim and moat deflections.
pub fn subside(set: &FlexSettings, steps: &[Step]) -> R<SubsideRun> {
    if !(set.area_m2 > 0.0) || !(set.age_myr >= 0.0) || !(0.0..1.0).contains(&set.porosity) {
        return Err(format!("flexure settings: area {} m2, age {} Myr, porosity {}", set.area_m2, set.age_myr, set.porosity));
    }
    if !(set.rho_mantle > set.rho_infill) || !(set.rho_water >= 0.0) || !(set.g > 0.0) {
        return Err("flexure settings: the mantle must be denser than the infill".to_string());
    }
    let a_m = set.disc_radius_m();
    let drho = set.rho_mantle - set.rho_infill;
    let floor0 = seafloor_depth_m(set.depth, set.age_myr);
    let base0 = -floor0;
    let mut top = set.top0_m.unwrap_or(base0);
    let (mut t, mut built, mut wc, mut wr, mut wm, mut th) = (0.0, 0.0, 0.0, 0.0, 0.0, 0.0);
    let mut rows = Vec::with_capacity(steps.len());
    let mut incs = Vec::with_capacity(steps.len());
    for (k, s) in steps.iter().enumerate() {
        if !(s.dt_years > 0.0) || !(s.volume_m3 >= 0.0) || !(s.density_kg_m3 >= 0.0) {
            return Err(format!("step {k}: dt {} yr, volume {} m3, density {}", s.dt_years, s.volume_m3, s.density_kg_m3));
        }
        let age_mid = set.age_myr + (t + 0.5 * s.dt_years) / 1.0e6;
        let plate = Plate {
            te_m: elastic_thickness_m(set.cooling, age_mid),
            e_pa: set.e_pa,
            nu: set.nu,
            rho_mantle: set.rho_mantle,
            rho_infill: set.rho_infill,
            g: set.g,
        };
        let alpha = plate.alpha_axi();
        let x = a_m / alpha;
        let (c_c, c_r, c_m) = (disc_center_factor(x), disc_outside_factor(x, x), disc_outside_factor(x, set.moat_r_m.max(a_m) / alpha));
        let dh = s.volume_m3 / (set.area_m2 * (1.0 - set.porosity));
        let rho_b = s.density_kg_m3 * (1.0 - set.porosity);
        let age_end = set.age_myr + (t + s.dt_years) / 1.0e6;
        let dth = seafloor_depth_m(set.depth, age_end) - seafloor_depth_m(set.depth, set.age_myr + t / 1.0e6) + set.swell_mm_yr * 1.0e-3 * s.dt_years;
        let sl = s.sea_level_m;
        // The sag and the share of the increment under the sea settle together.
        let (mut dw, mut share) = (0.0, 0.0);
        for _ in 0..12 {
            let top1 = top + dh - dw - dth;
            share = if dh <= 0.0 {
                0.0
            } else if top1 <= sl {
                1.0
            } else if top >= sl {
                0.0
            } else {
                (sl - top) / (top1 - top)
            };
            let rho_eff = (rho_b - set.rho_water * share).max(0.0);
            let kap = c_c * rho_eff / drho;
            let dw_new = kap * dh / (1.0 + kap);
            let done = (dw_new - dw).abs() < 1.0e-12 * (1.0 + dh);
            dw = dw_new;
            if done {
                break;
            }
        }
        let rho_eff = (rho_b - set.rho_water * share).max(0.0);
        let q = set.g * rho_eff * (dh - dw);
        let (dwr, dwm) = (c_r * q / (drho * set.g), c_m * q / (drho * set.g));
        t += s.dt_years;
        built += dh;
        wc += dw;
        wr += dwr;
        wm += dwm;
        th += dth;
        top += dh - dw - dth;
        incs.push(Inc { q_pa: q, alpha_m: alpha });
        rows.push(Sub {
            t_years: t,
            age_myr: age_end,
            te_m: plate.te_m,
            alpha_m: alpha,
            built_m: built,
            flex_center_m: wc,
            flex_rim_m: wr,
            moat_m: wm,
            thermal_m: th,
            top_m: top,
            base_m: base0 - wc - th,
            sea_level_m: sl,
            rate_mm_yr: (dw + dth) / s.dt_years * 1.0e3,
            flex_rate_mm_yr: dw / s.dt_years * 1.0e3,
            sea_share: share,
            emerged: top > sl,
        });
    }
    Ok(SubsideRun { rows, incs, a_m, drho, g: set.g, floor_depth0_m: floor0 })
}

// ---------------------------------------------------------------------------
// The reef
// ---------------------------------------------------------------------------

/// Where the reef grows: Grigg 1982's four sites (Table 14.4 of Rooney et al.
/// 2008, second-hand through reef-growth.md 1b).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Site {
    Hawaii,
    Oahu,
    FrenchFrigateShoals,
    Kure,
}

impl Site {
    /// Coral colony extension, Porites lobata at -10 m, mm/yr (13, 12, 8, 3).
    pub fn colony_mm_yr(self) -> f64 {
        match self {
            Site::Hawaii => 13.0,
            Site::Oahu => 12.0,
            Site::FrenchFrigateShoals => 8.0,
            Site::Kure => 3.0,
        }
    }

    /// Reef accretion by corals alone, mm/yr (10.6, 6.8, 6.4, 0.2).
    pub fn coral_accretion_mm_yr(self) -> f64 {
        match self {
            Site::Hawaii => 10.6,
            Site::Oahu => 6.8,
            Site::FrenchFrigateShoals => 6.4,
            Site::Kure => 0.2,
        }
    }
}

/// Kure's accretion with the coralline algae, mm/yr: "he suggests that the
/// latter value might be about 0.6 mm/yr when accretion from coralline algae
/// is included" (Rooney et al. 2008 p. 54, via Grigg 1982; reef-growth.md 1b).
pub const KURE_WITH_ALGAE_MM_YR: f64 = 0.6;
/// Kure's predicted net accretion on the fore reef, mm/yr, and the weighted
/// mean over its environments: Siciliano 2005 via Rooney et al. 2008 Table
/// 14.5 (reef-growth.md 1b).
pub const KURE_NET_FORE_REEF_MM_YR: f64 = 1.7;
pub const KURE_NET_MEAN_MM_YR: f64 = 2.1;
/// The Darwin Point's latitude, deg N: Grigg 1982 at Kure Atoll, "29 N"; the
/// guyots north of Kure drowned "no further north than between 27-31 N"
/// (Rotondo 1980); "~24 to 30 N zone of atoll drowning" (Huppert et al.
/// 2020). Rooney et al. 2008 p. 71; reef-growth.md 1b, 4.
pub const DARWIN_POINT_LAT_N: f64 = 29.0;
pub const GUYOT_LAT_RANGE_N: (f64, f64) = (27.0, 31.0);
pub const ATOLL_DROWNING_ZONE_N: (f64, f64) = (24.0, 30.0);
/// Corals' share of the carbonate needed to keep pace at Kure: ~20 % (Grigg
/// 1983 p. 7), 22 % to 60 % (Rooney et al. 2008 p. 71; reef-growth.md 1a-1b).
pub const KURE_CORAL_SHARE_GRIGG1983: f64 = 0.20;
pub const KURE_CORAL_SHARE_RANGE: (f64, f64) = (0.22, 0.60);

/// Porites lobata linear extension against depth (Fletcher et al. 2008 pp.
/// 472, 474; reef-growth.md 1c): 13.5 mm/yr at 6 m depth, the exponential fit
/// 3.26 mm/yr at 50 m ("straight line 2.96"), growth "slightly inhibited (14%
/// at -3 m)" shallower.
pub const PORITES_MAX_MM_YR: f64 = 13.5;
pub const PORITES_MAX_DEPTH_M: f64 = 6.0;
pub const PORITES_50M_MM_YR: f64 = 3.26;
pub const PORITES_INHIBITED_AT_3M: f64 = 0.14;
/// Grigg's table is at -10 m.
pub const GRIGG_TABLE_DEPTH_M: f64 = 10.0;
/// Permanent reef accretion only shallower than -50 m, "a site-specific
/// vertical Darwin Point" (Fletcher et al. 2008 p. 472); the NWHI banks'
/// critical depth is -30 to -40 m (Grigg & Epp 1989 via Rooney et al. 2008
/// pp. 71-72).
pub const DROWN_DEPTH_M: f64 = 50.0;
pub const NWHI_CRITICAL_DEPTH_M: (f64, f64) = (30.0, 40.0);

/// Porites lobata extension at depth `z_m` below the sea, mm/yr.
/// Exponential from 13.5 at 6 m (rate `ln(13.5/3.26)/44` per m, through the
/// 50 m point); between 6 m and 3 m it falls linearly to 86 % of the maximum,
/// and stays there to the surface.
// judgment: the linear interpolation of the 14 % inhibition at 3 m, and its
// being held to the surface (no source below 3 m).
pub fn porites_mm_yr(z_m: f64) -> f64 {
    let z = z_m.max(0.0);
    let k = log(PORITES_MAX_MM_YR / PORITES_50M_MM_YR) / (50.0 - PORITES_MAX_DEPTH_M);
    if z >= PORITES_MAX_DEPTH_M {
        PORITES_MAX_MM_YR * exp(-k * (z - PORITES_MAX_DEPTH_M))
    } else {
        let f = ((PORITES_MAX_DEPTH_M - z) / 3.0).min(1.0);
        PORITES_MAX_MM_YR * (1.0 - PORITES_INHIBITED_AT_3M * f)
    }
}

/// The depth law relative to Grigg's -10 m table depth.
pub fn growth_shape(z_m: f64) -> f64 {
    porites_mm_yr(z_m) / porites_mm_yr(GRIGG_TABLE_DEPTH_M)
}

/// What the reef is doing about the sea.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Mode {
    /// No reef yet.
    None,
    /// Top within `keep_up_m` of the sea surface.
    KeepUp,
    /// Below the surface but inside the drowning depth: growing to reach it.
    CatchUp,
    /// Deeper than the drowning depth: no accretion.
    GiveUp,
    /// Above the sea (it fell).
    Exposed,
}

/// Darwin's sequence.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Stage {
    /// No reef yet (the volcano has not reached the sea surface).
    NoReef,
    Fringing,
    Barrier,
    Atoll,
    /// The reef is under its drowning depth: a drowned barrier or guyot.
    Drowned,
}

impl Stage {
    pub fn label(self) -> &'static str {
        match self {
            Stage::NoReef => "no reef",
            Stage::Fringing => "fringing reef",
            Stage::Barrier => "barrier reef",
            Stage::Atoll => "atoll",
            Stage::Drowned => "drowned reef",
        }
    }
}

/// The reef's settings.
#[derive(Clone, Debug)]
pub struct ReefSettings {
    /// Reef accretion by corals at -10 m, mm/yr (a site's Table 14.4 value).
    pub coral_mm_yr: f64,
    /// Accretion by other calcifiers (coralline algae, molluscs, ...), mm/yr,
    /// on top of the corals' (Grigg 1982: at Kure, 0.6 in all, 0.4 on the
    /// corals' 0.2).
    pub other_mm_yr: f64,
    /// Depth under which the reef no longer accretes, m (`DROWN_DEPTH_M`).
    pub drown_depth_m: f64,
    /// A reef this near the surface is "keeping up", m.
    // judgment: 1 m (no source gives the keep-up window).
    pub keep_up_m: f64,
    /// The fringing reef is a barrier once the lagoon is this deep, m.
    // judgment: 6 m, the depth of the corals' maximum growth (Fletcher et al.
    // 2008 p. 472): a lagoon deeper than that is a lagoon the reef edge looks
    // across, not a reef flat. No file gives the number.
    pub lagoon_barrier_m: f64,
    /// Erosion of the emergent volcano, mm/yr. judgment: 0, flagged. None of
    /// the four source files gives a rate (reef-growth.md 6; Rooney et al.
    /// 2008 only say islands "are eroded down to sea level").
    pub erosion_mm_yr: f64,
}

impl ReefSettings {
    /// A site's coral-only reef (Table 14.4), no other calcifiers.
    pub fn site(s: Site) -> ReefSettings {
        ReefSettings {
            coral_mm_yr: s.coral_accretion_mm_yr(),
            other_mm_yr: 0.0,
            drown_depth_m: DROWN_DEPTH_M,
            keep_up_m: 1.0,
            lagoon_barrier_m: PORITES_MAX_DEPTH_M,
            erosion_mm_yr: 0.0,
        }
    }

    /// The same reef with all its calcifiers adding up to `total_mm_yr`.
    pub fn with_total(mut self, total_mm_yr: f64) -> ReefSettings {
        self.other_mm_yr = (total_mm_yr - self.coral_mm_yr).max(0.0);
        self
    }

    /// Reef accretion at depth `z_m`, mm/yr: the site's rate at -10 m times
    /// the depth law, zero under the drowning depth.
    pub fn capacity_mm_yr(&self, z_m: f64) -> f64 {
        if z_m > self.drown_depth_m {
            return 0.0;
        }
        (self.coral_mm_yr + self.other_mm_yr) * growth_shape(z_m)
    }
}

/// What the reef is given each step.
#[derive(Clone, Copy, Debug)]
pub struct Forcing {
    /// Sea level during the step, m.
    pub sea_level_m: f64,
    /// Sinking of the reef's foundation in the step, m, down (flexure at the
    /// rim plus thermal).
    pub subsidence_m: f64,
    /// Elevation of the volcano's top at the end of the step, m.
    pub summit_m: f64,
}

/// One row of the reef (the end of a step).
#[derive(Clone, Copy, Debug)]
pub struct ReefRow {
    pub t_years: f64,
    pub sea_level_m: f64,
    /// Elevation of the reef's top and its depth under the sea, m.
    pub top_m: f64,
    pub depth_m: f64,
    /// Mean accretion in the step, mm/yr, and the relative sea-level rise on
    /// the foundation (sea level + subsidence), mm/yr.
    pub growth_mm_yr: f64,
    pub rsl_mm_yr: f64,
    /// Depth of the lagoon (the foundation's drop under the sea since the
    /// reef began), m, and the volcano's top above the sea (after erosion), m.
    pub lagoon_m: f64,
    pub summit_m: f64,
    pub mode: Mode,
    pub stage: Stage,
}

/// Grow a reef on a subsiding foundation (keep-up / catch-up / give-up).
///
/// The reef starts as a fringing reef at the end of the first step the
/// volcano's top is above the sea, its top at the sea surface. Each substep its depth `z`
/// (top under the sea) changes by the relative sea-level rise on its
/// foundation (the sea's rise plus the foundation's sinking) less its growth,
/// `capacity_mm_yr(z)`; growth cannot lift the top above the sea, and below
/// `drown_depth_m` there is none. Stages: drowned when `z` is past the
/// drowning depth; else fringing while the volcano is above the sea and the
/// lagoon (the foundation's drop under the sea since the start) is under
/// `lagoon_barrier_m`; barrier when it is deeper; atoll once the volcano's
/// top is under the sea. `sea0_m` is the sea level before the first step.
pub fn reef(set: &ReefSettings, dt_years: f64, sea0_m: f64, forcing: &[Forcing]) -> Vec<ReefRow> {
    let mut rows = Vec::with_capacity(forcing.len());
    let (mut started, mut z, mut lagoon, mut eroded) = (false, 0.0f64, 0.0f64, 0.0f64);
    let mut sea_prev = sea0_m;
    let cap_max = (set.coral_mm_yr + set.other_mm_yr) * 1.2;
    for (k, f) in forcing.iter().enumerate() {
        let t = (k + 1) as f64 * dt_years;
        let rsl = (f.sea_level_m - sea_prev) + f.subsidence_m;
        let rsl_rate = rsl / dt_years * 1.0e3;
        // Erosion of what is emergent.
        if set.erosion_mm_yr > 0.0 && f.summit_m - eroded > f.sea_level_m {
            eroded += set.erosion_mm_yr * 1.0e-3 * dt_years;
        }
        let summit = f.summit_m - eroded;
        // The reef begins at the end of the step the volcano reaches the sea.
        let began = !started && summit > f.sea_level_m;
        if began {
            started = true;
            z = 0.0;
            lagoon = 0.0;
        }
        let mut grown_m = 0.0;
        if started && !began {
            let n = ((rsl.abs().max(cap_max * 1.0e-3 * dt_years)) / 0.5).ceil().clamp(1.0, 4000.0) as usize;
            let (r, dts) = (rsl / n as f64, dt_years / n as f64);
            for _ in 0..n {
                lagoon = (lagoon + r).max(0.0);
                let raw = z + r;
                if raw >= 0.0 {
                    let g = set.capacity_mm_yr(raw) * 1.0e-3 * dts;
                    let z_new = (raw - g).max(0.0);
                    grown_m += raw - z_new;
                    z = z_new;
                } else {
                    z = raw;
                }
            }
        }
        sea_prev = f.sea_level_m;
        let mode = if !started {
            Mode::None
        } else if z < 0.0 {
            Mode::Exposed
        } else if z > set.drown_depth_m {
            Mode::GiveUp
        } else if z <= set.keep_up_m {
            Mode::KeepUp
        } else {
            Mode::CatchUp
        };
        let stage = if !started {
            Stage::NoReef
        } else if z > set.drown_depth_m {
            Stage::Drowned
        } else if summit > f.sea_level_m {
            if lagoon < set.lagoon_barrier_m {
                Stage::Fringing
            } else {
                Stage::Barrier
            }
        } else {
            Stage::Atoll
        };
        rows.push(ReefRow {
            t_years: t,
            sea_level_m: f.sea_level_m,
            top_m: f.sea_level_m - z,
            depth_m: z,
            growth_mm_yr: grown_m / dt_years * 1.0e3,
            rsl_mm_yr: rsl_rate,
            lagoon_m: lagoon,
            summit_m: summit,
            mode,
            stage,
        });
    }
    rows
}

/// The times the reef changes stage: `(t_years, stage)` for the first row and
/// every row whose stage differs from the one before.
pub fn stage_changes(rows: &[ReefRow]) -> Vec<(f64, Stage)> {
    let mut out: Vec<(f64, Stage)> = Vec::new();
    for r in rows {
        if out.last().map_or(true, |&(_, s)| s != r.stage) {
            out.push((r.t_years, r.stage));
        }
    }
    out
}

/// The Darwin Point's logic: a reef persists while what it can build keeps up
/// with the sea it must outgrow (Grigg 1982, 1983: corals at Kure supply only
/// a fifth to a half of the carbonate that keeps pace).
pub fn keeps_up(capacity_mm_yr: f64, rsl_rise_mm_yr: f64) -> bool {
    capacity_mm_yr >= rsl_rise_mm_yr
}

// ---------------------------------------------------------------------------
// The hook for island.rs
// ---------------------------------------------------------------------------

/// What `island_history` needs: the island's own numbers (the `island.rs`
/// `Settings` fields of the same names) and the plate under it.
#[derive(Clone, Debug)]
pub struct IslandInput {
    pub flex: FlexSettings,
    pub reef: ReefSettings,
    pub years: f64,
    pub dt_years: f64,
    /// Dense-rock volume erupted per year, km3, and for how long, years.
    pub erupt_km3_per_yr: f64,
    pub erupt_years: f64,
    /// Density of the erupted rock, kg/m3.
    pub density_kg_m3: f64,
    /// Sea level falls by `sea_fall_m` linearly between these shares of the
    /// run (`island.rs`'s `sea_level_at`).
    pub sea_fall_m: f64,
    pub sea_fall_from: f64,
    pub sea_fall_to: f64,
}

impl IslandInput {
    /// The input that matches an `island.rs` run: its footprint, eruption
    /// rate, porosity, summit depth and sea-level fall, on a plate of
    /// `plate_age_myr` and a reef of `site`; the rock's density from the
    /// caller (`layer_density_kg_m3` of a land flow, or ~2.9 t/m3).
    pub fn from_island(set: &island::Settings, years: f64, dt_years: f64, plate_age_myr: f64, density_kg_m3: f64, site: Site) -> IslandInput {
        let flex = FlexSettings {
            age_myr: plate_age_myr,
            area_m2: set.island_km2 * 1.0e6,
            porosity: set.lava_porosity_pm as f64 / 1000.0,
            top0_m: Some(-set.summit_depth_m),
            ..FlexSettings::default()
        };
        IslandInput {
            flex,
            reef: ReefSettings::site(site),
            years,
            dt_years,
            erupt_km3_per_yr: set.erupt_km3_per_yr,
            erupt_years: years,
            density_kg_m3,
            sea_fall_m: set.sea_fall_m,
            sea_fall_from: set.sea_fall_from,
            sea_fall_to: set.sea_fall_to,
        }
    }

    /// Sea level at `t` years, m (`island.rs`'s linear fall).
    pub fn sea_level_at(&self, t: f64) -> f64 {
        let (a, b) = (self.sea_fall_from * self.years, self.sea_fall_to * self.years);
        if t <= a {
            0.0
        } else if t >= b {
            -self.sea_fall_m
        } else {
            -self.sea_fall_m * (t - a) / (b - a)
        }
    }
}

/// The island's sinking and its reef through the run.
#[derive(Clone, Debug)]
pub struct History {
    pub run: SubsideRun,
    pub reef: Vec<ReefRow>,
}

/// The hook `island.rs` can call: for each step of `dt_years` over `years`,
/// the island's top above the sea after flexure and thermal subsidence
/// (`run.rows[k].top_m` replaces `top_m + dh`), the moat, and the reef's stage
/// (`reef[k].stage`). Eruption goes on for `erupt_years`, then stops; the
/// plate keeps its deflection and goes on sinking thermally.
pub fn island_history(inp: &IslandInput) -> R<History> {
    if !(inp.dt_years > 0.0) || !(inp.years >= inp.dt_years) {
        return Err(format!("island history: dt {} yr over {} yr", inp.dt_years, inp.years));
    }
    let n = floor(inp.years / inp.dt_years + 1.0e-9) as usize;
    let mut steps = Vec::with_capacity(n);
    for k in 0..n {
        let t0 = k as f64 * inp.dt_years;
        let active = (inp.erupt_years - t0).clamp(0.0, inp.dt_years);
        steps.push(Step {
            dt_years: inp.dt_years,
            volume_m3: inp.erupt_km3_per_yr * 1.0e9 * active,
            density_kg_m3: inp.density_kg_m3,
            sea_level_m: inp.sea_level_at(t0 + 0.5 * inp.dt_years),
        });
    }
    let run = subside(&inp.flex, &steps)?;
    let mut forcing = Vec::with_capacity(n);
    let (mut prev_rim, mut prev_th) = (0.0, 0.0);
    for r in &run.rows {
        forcing.push(Forcing {
            sea_level_m: r.sea_level_m,
            subsidence_m: (r.flex_rim_m - prev_rim) + (r.thermal_m - prev_th),
            summit_m: r.top_m,
        });
        prev_rim = r.flex_rim_m;
        prev_th = r.thermal_m;
    }
    let reef = reef(&inp.reef, inp.dt_years, inp.sea_level_at(0.0), &forcing);
    Ok(History { run, reef })
}

#[cfg(test)]
#[path = "../../../tests/world/chem/flex__tests.rs"]
mod tests;
