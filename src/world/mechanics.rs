//! What the world's matter does under load, heat and tools, voxel by voxel: how hard a voxel is to dig, how strong it is
//! to build with, how it carries heat and when it melts, and (in `collapse`) what falls when the game removes support.
//! Efficient approximations a game can run, over the compositions of `makeup`; the method, every source, every judgment
//! and the costs are in `docs/WORLD-MECHANICS.md`.
//!
//! THE LAYERS (each opens into the next only when something asks):
//!
//! 1. A mineral (`table::TABLE`, one row per phase of `chem::phase`): Mohs hardness (Handbook of Mineralogy), bulk and
//!    shear modulus (Hacker & Abers 2004, Stixrude & Lithgow-Bertelloni 2011, Holland & Powell ds62 for the bulk
//!    modulus of the rest), thermal conductivity (Diment & Pratt 1988, Robertson 1988), heat capacity (the ds62 Maier-Kelley
//!    coefficients), the temperature it melts or breaks down. Each row names its basis; `judgment` rows say so.
//! 2. A composition (`Props::of`): the minerals' moduli mixed by Voigt-Reuss-Hill (Hill 1952), conductivity by the
//!    geometric mean (Robertson 1988 Eq. 4), heat capacity by mass; strength from the rock-former classes the minerals
//!    belong to (Hoek's Tables 2, 3 and 8: unconfined strength, the Hoek-Brown constant `mi`, the modulus ratio) mixed by
//!    volume, the pores taking their toll by an exponential (Chang, Zoback & Khaksar 2006), pore water and glass and salts
//!    each their own row. Loose sand, regolith and rubble get an angle of repose.
//! 3. A rock mass (`Props::rock_mass`): the Hoek-Brown criterion with a Geological Strength Index (Hoek, Carranza-Torres &
//!    Corkum 2002 as printed in Hoek's Practical Rock Engineering ch. 11): the tensile and compressive strength, the
//!    Mohr-Coulomb cohesion and friction angle, the modulus of the jointed mass.
//! 4. A tool (`Tool`) against a rock: dig energy and time.
//! 5. An edit (`collapse::settle`): what fails round it, where the debris goes.
//!
//! THE GAME'S NUMBERS ARE THE WORLD'S: gravity is the world's own (`world_gravity`), never Earth's.

pub mod collapse;
pub mod table;

use super::chem::brine::Salt;
use super::chem::gems::Gem;
use super::chem::phase::{self, Phase};
use super::makeup::{Comp, CompId, Deep, Makeup, Mineral as Mn};
use super::settings::Settings;
use super::voxel::{AIR, CORE, FRESH, INNER_CORE, LOWER_MANTLE, MANTLE, Mat, REGOLITH, SAND, SEA, TRANSITION};

/// Earth's standard gravity, m/s2 (the settings give the world's pull in thousandths of it).
pub const G_EARTH: f64 = 9.80665;

/// The world's own gravity, m/s2: the settings' pull in thousandths of ours (seed 22: 13.19 m/s2).
pub fn world_gravity(s: &Settings) -> f64 {
    f64::from(s.world.gravity) / 1000.0 * G_EARTH
}

// ───────────────────────── rock-former classes ─────────────────────────

/// The rock a mineral is the stuff of, for strength: each class carries the reference values of the rocks it names
/// (Hoek's tables, `ClassParams`). A composition's strength is the volume-weighted mix of its minerals' classes.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Class {
    Quartz,
    Feldspar,
    Mafic,
    Sheet,
    Clay,
    Limestone,
    Dolomite,
    Anhydrite,
    Gypsum,
    Salt,
    Oxide,
    Earthy,
    Organic,
    Glass,
    Peridotite,
}

/// One class's reference values for a pore-free aggregate.
#[derive(Clone, Copy, Debug)]
pub struct ClassParams {
    /// Unconfined compressive strength of the dense rock, MPa.
    pub ucs_mpa: f64,
    /// The Hoek-Brown constant of the intact rock.
    pub mi: f64,
    /// The modulus ratio E_i / UCS (Deere 1968; Hoek & Diederichs 2006 Table 8).
    pub mr: f64,
    /// The pore exponent: UCS falls as exp(-b x porosity).
    pub b_por: f64,
    /// Where each number comes from, for the docs and the tests.
    pub basis: &'static str,
}

impl Class {
    pub const ALL: [Class; 15] = [
        Class::Quartz,
        Class::Feldspar,
        Class::Mafic,
        Class::Sheet,
        Class::Clay,
        Class::Limestone,
        Class::Dolomite,
        Class::Anhydrite,
        Class::Gypsum,
        Class::Salt,
        Class::Oxide,
        Class::Earthy,
        Class::Organic,
        Class::Glass,
        Class::Peridotite,
    ];

    /// The class's numbers. `HR2` = Hoek's Practical Rock Engineering ch. 11 Table 2 (field strength grades), `HR3` its Table 3
    /// (`mi`), `HR8` its Table 8 (modulus ratio), `CZK06` Chang, Zoback & Khaksar 2006 Tables 1 and 3, `J` a judgment.
    /// The pore exponent is 10 for the sandstone fit (CZK06 Eq. 11), 5.9 the middle of the two limestone fits (Eqs. 27, 28:
    /// 6.95 and 4.8), and 8 (the mean of the two) where no fit was read.
    pub const fn params(self) -> ClassParams {
        match self {
            Class::Quartz => ClassParams {
                ucs_mpa: 277.0,
                mi: 20.0,
                mr: 375.0,
                b_por: 10.0,
                basis: "UCS CZK06 Eq.11 intercept (R6 >250, HR2); mi HR3 quartzites 20; MR HR8 quartzites 300-450",
            },
            Class::Feldspar => ClassParams {
                ucs_mpa: 250.0,
                mi: 32.0,
                mr: 425.0,
                b_por: 8.0,
                basis: "UCS HR2 R6 lower bound (fresh granite); mi HR3 granite 32; MR HR8 granite 300-550",
            },
            Class::Mafic => ClassParams {
                ucs_mpa: 158.0,
                mi: 26.5,
                mr: 450.0,
                b_por: 8.0,
                basis: "UCS HR2 R5 100-250 geometric middle (amphibolite, gabbro); mi HR3 amphibolites 26, gabbro 27; MR HR8 400-500",
            },
            Class::Sheet => ClassParams {
                ucs_mpa: 50.0,
                mi: 12.0,
                mr: 500.0,
                b_por: 8.0,
                basis: "UCS HR2 R3-R4 union 25-100 geometric middle (schist, shale, phyllite); mi HR3 schists 12; MR HR8 slates 400-600 (schists 250-1100)",
            },
            Class::Clay => ClassParams {
                ucs_mpa: 35.0,
                mi: 4.0,
                mr: 250.0,
                b_por: 8.0,
                basis: "UCS HR2 R3 25-50 middle (claystone); mi HR3 claystones 4; MR HR8 claystones 200-300",
            },
            Class::Limestone => ClassParams {
                ucs_mpa: 140.0,
                mi: 10.0,
                mr: 600.0,
                b_por: 5.9,
                basis: "UCS CZK06 Eqs.27,28 intercepts 143.8 and 135.9; mi HR3 sparitic limestone 10; MR HR8 crystalline limestone 400-600; b mean of 6.95 and 4.8",
            },
            Class::Dolomite => ClassParams {
                ucs_mpa: 80.0,
                mi: 9.0,
                mr: 425.0,
                b_por: 5.9,
                basis: "UCS CZK06 Eq.25 validity 60-100 MPa middle; mi HR3 dolomites 9; MR HR8 dolomites 350-500",
            },
            Class::Anhydrite => ClassParams {
                ucs_mpa: 70.0,
                mi: 12.0,
                mr: 350.0,
                b_por: 8.0,
                basis: "UCS J (HR2 R4 middle: the table names no evaporite there); mi HR3 anhydrite 12; MR HR8 anhydrite 350 (an estimate in the source)",
            },
            Class::Gypsum => ClassParams {
                ucs_mpa: 25.0,
                mi: 8.0,
                mr: 350.0,
                b_por: 8.0,
                basis: "UCS J (HR2 R2/R3 boundary); mi HR3 gypsum 8; MR HR8 gypsum 350 (an estimate in the source)",
            },
            Class::Salt => ClassParams {
                ucs_mpa: 11.0,
                mi: 10.0,
                mr: 350.0,
                b_por: 8.0,
                basis: "UCS HR2 R2 5-25 geometric middle (rocksalt, potash); mi J (HR3 lists no halite); MR J as the other evaporites",
            },
            Class::Oxide => ClassParams {
                ucs_mpa: 250.0,
                mi: 20.0,
                mr: 400.0,
                b_por: 8.0,
                basis: "J: dense brittle oxide and sulphide ore, taken at R6 with the hornfels/quartzite mi of HR3 (19-20)",
            },
            Class::Earthy => {
                ClassParams { ucs_mpa: 11.0, mi: 6.0, mr: 250.0, b_por: 8.0, basis: "J: weak earthy hydroxides (bauxite, laterite) at HR2 R2, mi of shale 6" }
            }
            Class::Organic => ClassParams { ucs_mpa: 35.0, mi: 8.0, mr: 250.0, b_por: 8.0, basis: "UCS HR2 R3 25-50 middle (coal); mi, MR J" },
            Class::Glass => ClassParams {
                ucs_mpa: 158.0,
                mi: 19.0,
                mr: 400.0,
                b_por: 8.0,
                basis: "UCS HR2 R5 (rhyolite, tuff); mi HR3 obsidian 19; MR HR8 rhyolite 300-500",
            },
            Class::Peridotite => ClassParams {
                ucs_mpa: 158.0,
                mi: 25.0,
                mr: 275.0,
                b_por: 8.0,
                basis: "UCS HR2 R5 (the mantle's rock); mi HR3 peridotite 25; MR HR8 peridotite 250-300",
            },
        }
    }
}

/// What a mineral does at its breakdown temperature.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Break {
    Melts,
    Incongruent,
    Decomposes,
    Dehydrates,
    /// No source was read, or the change is a polymorphic one (quartz at 573 deg C) that does not weaken the rock.
    Unknown,
}

/// One mineral of the table: the properties of a phase at 298 K and 1 bar. Generated into `table.rs`; the letters of the
/// `*_basis` fields say where each number came from: `HA04` Hacker & Abers 2004, `SLB11` Stixrude & Lithgow-Bertelloni 2011
/// as BurnMan prints it, `HP11` Holland & Powell 2011 ds62, `RRB58` Robertson, Robie & Books 1958, `FMU` the fmu-pem defaults
/// from the Rock Physics Handbook, `nu:family` a shear modulus from the bulk modulus and the Poisson ratio of the
/// family (judgment), `proxy:X` the numbers of another phase (judgment), `judgment`.
#[derive(Clone, Copy, Debug)]
pub struct Row {
    pub phase: Phase,
    /// Mohs hardness, lowest and highest the source gives.
    pub mohs: (f64, f64),
    pub mohs_read: bool,
    /// Isothermal bulk modulus and shear modulus, GPa.
    pub k_gpa: f64,
    pub g_gpa: f64,
    pub k_basis: &'static str,
    pub g_basis: &'static str,
    /// Thermal conductivity of the randomly oriented aggregate, W/m/K, and its basis: `R` a read row, `D` derived from
    /// read rows, `J` a judgment.
    pub cond: f64,
    pub cond_basis: u8,
    /// Heat capacity, J/mol/K: a + b T + c T^-2 + d T^-0.5 (T in kelvin; the ds62 form).
    pub cp: [f64; 4],
    pub cp_basis: &'static str,
    /// Melting or breakdown temperature, deg C: lowest, highest (the source's range), whether a source was read.
    pub t_break_c: (f64, f64, bool),
    pub class: Class,
}

/// The molar heat capacity of a phase, J/mol/K, at `t_k` kelvin.
pub fn cp_at(p: Phase, t_k: f64) -> f64 {
    cp_mol(&row(p).cp, t_k)
}

/// The mineral table's row of a phase.
pub fn row(p: Phase) -> &'static Row {
    &table::TABLE[p as usize]
}

// ───────────────────────── the non-phase minerals ─────────────────────────

/// The phase whose numbers stand for a basin's salt (judgment where the salt is not itself a phase: a hydrated sulphate is
/// taken as epsomite, a chloride as halite, a carbonate as calcite).
pub fn salt_phase(s: Salt) -> Phase {
    match s {
        Salt::Calcite => Phase::Calcite,
        Salt::Aragonite => Phase::Aragonite,
        Salt::Dolomite => Phase::Dolomite,
        Salt::Gypsum => Phase::Gypsum,
        Salt::Anhydrite => Phase::Anhydrite,
        Salt::Glauberite => Phase::Glauberite,
        Salt::Polyhalite => Phase::Polyhalite,
        Salt::Kainite => Phase::Kainite,
        Salt::Epsomite => Phase::Epsomite,
        Salt::Hexahydrite => Phase::Hexahydrite,
        Salt::Kieserite => Phase::Kieserite,
        Salt::Halite => Phase::Halite,
        Salt::Sylvite => Phase::Sylvite,
        Salt::Carnallite => Phase::Carnallite,
        Salt::Bischofite | Salt::Mgcl2W4 | Salt::Mgcl2W2 => Phase::Bischofite,
        Salt::Nahcolite | Salt::Natron | Salt::Trona | Salt::Gaylussite => Phase::Calcite,
        Salt::Thenardite | Salt::Arcanite | Salt::Glaserite | Salt::Burkeite => Phase::Anhydrite,
        _ => Phase::Epsomite,
    }
}

/// The phase whose numbers stand for a gem (judgment, by Mohs hardness: Wikipedia's table gives topaz 8, corundum 9,
/// emerald 7.5-8, fluorite 4).
pub fn gem_phase(g: Gem) -> Phase {
    match g {
        Gem::Corundum => Phase::Corundum,
        Gem::Topaz => Phase::Spinel,
        Gem::Beryl => Phase::Coesite,
        Gem::Zircon | Gem::Tourmaline => Phase::Pyrope,
        Gem::Spodumene => Phase::Jadeite,
        Gem::Fluorite => Phase::Siderite,
    }
}

/// Stixrude & Lithgow-Bertelloni 2011 (BurnMan `SLB_2011.py`: mg_wadsleyite, mg_ringwoodite, mg_majorite, mg_perovskite,
/// periclase, ca_perovskite): K_S and G, GPa, of the deep's minerals.
fn deep_kg(d: Deep) -> (f64, f64) {
    match d {
        Deep::Wadsleyite => (168.69, 112.0),
        Deep::Ringwoodite => (184.90, 123.0),
        Deep::Majorite => (165.12, 85.0),
        Deep::Bridgmanite => (250.53, 172.9),
        Deep::Ferropericlase => (161.38, 130.9),
        Deep::CaPerovskite => (236.0, 156.83),
        // judgment: iron's moduli at the surface (the outer core is liquid: no shear, see `Props::of`)
        Deep::Alloy => (170.0, 82.0),
    }
}

// ───────────────────────── hardness ─────────────────────────

/// Mohs hardness against absolute (sclerometer) hardness: Wikipedia's table of the ten reference minerals (read 2026-12-01).
pub const ABSOLUTE_HARDNESS: [(f64, f64); 10] =
    [(1.0, 1.0), (2.0, 2.0), (3.0, 14.0), (4.0, 21.0), (5.0, 48.0), (6.0, 72.0), (7.0, 100.0), (8.0, 200.0), (9.0, 400.0), (10.0, 1500.0)];

/// Absolute hardness (quartz = 100) of a Mohs number, interpolated linearly in the logarithm between the reference minerals.
pub fn absolute_hardness(mohs: f64) -> f64 {
    let m = mohs.clamp(1.0, 10.0);
    for w in ABSOLUTE_HARDNESS.windows(2) {
        if m <= w[1].0 {
            let f = (m - w[0].0) / (w[1].0 - w[0].0);
            return (w[0].1.ln() * (1.0 - f) + w[1].1.ln() * f).exp();
        }
    }
    1500.0
}

// ───────────────────────── a composition's properties ─────────────────────────

/// A loose material's own numbers (sand, regolith, rubble): it has no tensile strength.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Loose {
    /// Angle of repose, degrees.
    pub repose_deg: f64,
    /// Cohesion, Pa.
    pub cohesion: f64,
}

/// Wikipedia's angle-of-repose table (read 2026-12-01): dry sand 34 deg; soil 30-45 deg (taken at 37.5); granite 35-40 deg
/// (taken at 37.5 for the rubble of every rock: judgment).
pub const REPOSE_SAND_DEG: f64 = 34.0;
pub const REPOSE_SOIL_DEG: f64 = 37.5;
pub const REPOSE_RUBBLE_DEG: f64 = 37.5;
/// Engineering ToolBox's bulk factors (read 2026-12-01): hard rocks 75-80 %, dolomite 50-60 %, "rock" 40-80 %. Taken at 1.6, the
/// middle of the general row, because rock already broken by its joints swells less than intact rock (judgment).
pub const BULKING_ROCK: f64 = 1.6;

/// Everything a composition does, in SI units.
#[derive(Clone, Debug)]
pub struct Props {
    /// A solid that holds a shape (rock, sand, regolith, the solid deep); water, air and the molten core are not.
    pub solid: bool,
    pub density: f64,
    pub porosity: f64,
    /// Aggregate moduli of the pore-free crystals by Voigt-Reuss-Hill, Pa, and the Poisson ratio they give.
    pub k_vrh: f64,
    pub g_vrh: f64,
    pub poisson: f64,
    /// Intact rock (lab specimen) with its pores: unconfined strength, Pa; tensile strength, Pa; the Hoek-Brown `mi`;
    /// Young's modulus E_i = MR x UCS, Pa; the shear and bulk moduli that follow with the Poisson ratio, Pa.
    pub ucs: f64,
    pub tensile: f64,
    pub mi: f64,
    pub young: f64,
    pub g_static: f64,
    pub k_static: f64,
    /// Mohr-Coulomb cohesion (Pa) and friction angle (deg) of the intact rock (Hoek-Brown fit to 0 < s3 < UCS/4), or the
    /// loose material's own.
    pub cohesion: f64,
    pub friction_deg: f64,
    pub loose: Option<Loose>,
    /// Hardest mineral that makes up at least 5 % of the solid volume (Mohs, the middle of its range), the volume-weighted
    /// mean Mohs, and the equivalent-quartz abrasiveness: sum of volume fraction x absolute hardness / 100.
    pub mohs_hard: f64,
    pub mohs_mean: f64,
    pub abrasion: f64,
    /// Thermal conductivity, W/m/K; heat capacity per kg, J/kg/K at 300 K; diffusivity, m2/s.
    pub cond: f64,
    pub cp: f64,
    pub diffusivity: f64,
    /// The temperatures (deg C) at which a phase of at least 5 % of the solids breaks down: first dehydration or
    /// decomposition; the lowest melting; the highest melting (NaN where nothing melts or no source was read).
    pub t_break_c: f64,
    pub t_solidus_c: f64,
    pub t_liquidus_c: f64,
    /// The class that makes most of the solids.
    pub main_class: Class,
}

/// One mineral of a composition, its properties gathered.
struct Part {
    /// Mass fraction of the voxel; volume fraction of the solids (after normalising).
    m: f64,
    v: f64,
    k: f64,
    g: f64,
    cond: f64,
    mohs: f64,
    class: Class,
    t_break: (f64, f64),
    kind: Break,
}

fn cp_mol(cp: &[f64; 4], t: f64) -> f64 {
    cp[0] + cp[1] * t + cp[2] / (t * t) + cp[3] / t.sqrt()
}

/// Basalt's heat capacity, J/kg/K, Peck 1978 as read in `lava-thermal.md`: c = 0.2356 + 4.3635e-5 T - 6.344e3 / T2 cal/g/K.
fn cp_glass(t: f64) -> f64 {
    (0.2356 + 4.3635e-5 * t - 6.344e3 / (t * t)) * 4184.0
}

fn part_of_phase(p: Phase, m: f64, rho_g_cm3: f64) -> Part {
    let r = row(p);
    Part {
        m,
        v: m / rho_g_cm3,
        k: r.k_gpa * 1e9,
        g: r.g_gpa * 1e9,
        cond: r.cond,
        mohs: (r.mohs.0 + r.mohs.1) / 2.0,
        class: r.class,
        t_break: (r.t_break_c.0, r.t_break_c.1),
        kind: table::KIND[p as usize],
    }
}

impl Props {
    /// The properties of a composition at 300 K (the heat capacity at another temperature: `heat_capacity_at`).
    pub fn of(c: &Comp) -> Props {
        let phi = c.porosity.clamp(0.0, 1.0);
        let rho_bulk = c.density.max(0.0);
        let fluid_mat = matches!(c.mat, AIR | SEA | FRESH | CORE);
        let deep_solid = matches!(c.mat, MANTLE | TRANSITION | LOWER_MANTLE | INNER_CORE);
        let mut parts: Vec<Part> = Vec::new();
        let mut water_m = 0.0;
        for &(mn, f) in &c.minerals {
            if f <= 0.0 {
                continue;
            }
            match mn {
                Mn::Water => water_m += f,
                Mn::Gas => {}
                Mn::Phase(p) => parts.push(part_of_phase(p, f, phase::density(p).unwrap_or(2.7))),
                Mn::Salt(s) => {
                    let p = salt_phase(s);
                    parts.push(part_of_phase(p, f, phase::density(p).unwrap_or(2.2)));
                }
                Mn::Gem(g) => {
                    let p = gem_phase(g);
                    parts.push(part_of_phase(p, f, phase::density(p).unwrap_or(3.5)));
                }
                // judgment: a basalt glass's moduli (no row read), Mohs 5.5 (Wikipedia: glass 5.5), conductivity 1.5 W/m/K (Robertson 1988:
                // rock glass K a little under the basalts'); it melts between the solidus ~980 C (Wright & Okamura 1977) and the
                // eruption temperature 1150 C (Cashman & Mangan 1994), both as read in `lava-flow-heat.md`
                Mn::Glass => parts.push(Part {
                    m: f,
                    v: f / 2.7,
                    k: 50e9,
                    g: 30e9,
                    cond: 1.5,
                    mohs: 5.5,
                    class: Class::Glass,
                    t_break: (980.0, 1150.0),
                    kind: Break::Melts,
                }),
                Mn::Trace => parts.push(Part {
                    m: f,
                    v: f / 5.0,
                    k: 150e9,
                    g: 60e9,
                    cond: 20.0,
                    mohs: 3.0,
                    class: Class::Oxide,
                    t_break: (f64::NAN, f64::NAN),
                    kind: Break::Unknown,
                }),
                Mn::Deep(d) => {
                    let (k, g) = deep_kg(d);
                    let g = if c.mat == CORE { 0.0 } else { g };
                    parts.push(Part {
                        m: f,
                        v: f / (rho_bulk / 1000.0).max(1.0),
                        k: k * 1e9,
                        g: g * 1e9,
                        cond: 4.0,
                        mohs: 7.0,
                        class: Class::Peridotite,
                        t_break: (f64::NAN, f64::NAN),
                        kind: Break::Unknown,
                    });
                }
            }
        }
        let vsum: f64 = parts.iter().map(|p| p.v).sum();
        let cp = heat_capacity_at(c, 300.0);
        // water, air and the molten core: no strength
        if vsum <= 0.0 || fluid_mat {
            let cond_f = if water_m > 0.0 || matches!(c.mat, SEA | FRESH) { 0.611 } else { 0.0264 };
            return Props {
                solid: false,
                density: rho_bulk,
                porosity: phi,
                k_vrh: 0.0,
                g_vrh: 0.0,
                poisson: 0.5,
                ucs: 0.0,
                tensile: 0.0,
                mi: 0.0,
                young: 0.0,
                g_static: 0.0,
                k_static: 0.0,
                cohesion: 0.0,
                friction_deg: 0.0,
                loose: None,
                mohs_hard: 0.0,
                mohs_mean: 0.0,
                abrasion: 0.0,
                cond: cond_f,
                cp,
                diffusivity: cond_f / (rho_bulk.max(1e-6) * cp),
                t_break_c: f64::NAN,
                t_solidus_c: f64::NAN,
                t_liquidus_c: f64::NAN,
                main_class: Class::Peridotite,
            };
        }
        let cond_f: f64 = if water_m > 0.0 { 0.611 } else { 0.0264 };
        for p in parts.iter_mut() {
            p.v /= vsum;
        }
        // Voigt-Reuss-Hill of the dense aggregate (Hill 1952, as Hacker & Abers 2004 write them)
        let kv: f64 = parts.iter().map(|p| p.v * p.k).sum();
        let kr = 1.0 / parts.iter().map(|p| p.v / p.k).sum::<f64>();
        let gv: f64 = parts.iter().map(|p| p.v * p.g).sum();
        let gr = if parts.iter().any(|p| p.g <= 0.0) { 0.0 } else { 1.0 / parts.iter().map(|p| p.v / p.g).sum::<f64>() };
        let (k_vrh, g_vrh) = ((kv + kr) / 2.0, (gv + gr) / 2.0);
        let poisson = if k_vrh + g_vrh > 0.0 { ((3.0 * k_vrh - 2.0 * g_vrh) / (2.0 * (3.0 * k_vrh + g_vrh))).clamp(0.0, 0.5) } else { 0.25 };
        // strength: the class mix (log for the strength, linear for the rest) then the pores
        let ln_ucs: f64 = parts.iter().map(|p| p.v * p.class.params().ucs_mpa.ln()).sum();
        let mi: f64 = parts.iter().map(|p| p.v * p.class.params().mi).sum();
        let mr: f64 = parts.iter().map(|p| p.v * p.class.params().mr).sum();
        let b_por: f64 = parts.iter().map(|p| p.v * p.class.params().b_por).sum();
        let loose = match c.mat {
            SAND => Some(Loose { repose_deg: REPOSE_SAND_DEG, cohesion: 0.0 }),
            REGOLITH => Some(Loose { repose_deg: REPOSE_SOIL_DEG, cohesion: 0.0 }),
            _ => None,
        };
        let ucs = if loose.is_some() {
            0.0
        } else if deep_solid {
            ln_ucs.exp() * 1e6
        } else {
            ln_ucs.exp() * (-b_por * phi).exp() * 1e6
        };
        let young = mr * ucs;
        let tensile = if ucs > 0.0 { ucs / 2.0 * ((mi * mi + 4.0).sqrt() - mi) } else { 0.0 };
        let k_static = if young > 0.0 { young / (3.0 * (1.0 - 2.0 * poisson).max(0.02)) } else { 0.0 };
        let g_static = young / (2.0 * (1.0 + poisson));
        // hardness
        let mohs_hard = parts.iter().filter(|p| p.v >= 0.05).map(|p| p.mohs).fold(0.0, f64::max);
        let mohs_mean: f64 = parts.iter().map(|p| p.v * p.mohs).sum();
        let abrasion: f64 = parts.iter().map(|p| p.v * absolute_hardness(p.mohs) / 100.0).sum();
        // heat: conductivity by the geometric mean over the solids and the pore fluid (Robertson 1988 Eq. 4)
        let ln_k: f64 = parts.iter().map(|p| p.v * p.cond.ln()).sum();
        let cond = (ln_k * (1.0 - phi) + cond_f.ln() * phi).exp();
        let diffusivity = cond / (rho_bulk.max(1.0) * cp);
        // breakdown temperatures of the phases that are at least 5 % of the solids
        let (mut tb, mut ts, mut tl) = (f64::INFINITY, f64::INFINITY, f64::NEG_INFINITY);
        for p in parts.iter().filter(|p| p.v >= 0.05 && p.t_break.0.is_finite()) {
            match p.kind {
                Break::Decomposes | Break::Dehydrates => tb = tb.min(p.t_break.0),
                Break::Melts | Break::Incongruent => {
                    ts = ts.min(p.t_break.0);
                    tl = tl.max(p.t_break.1);
                }
                Break::Unknown => {}
            }
        }
        let nan = |x: f64| if x.is_finite() { x } else { f64::NAN };
        let _ = parts.iter().map(|p| p.m).sum::<f64>();
        let main_class = Class::ALL
            .iter()
            .copied()
            .max_by(|a, b| {
                let wa: f64 = parts.iter().filter(|p| p.class == *a).map(|p| p.v).sum();
                let wb: f64 = parts.iter().filter(|p| p.class == *b).map(|p| p.v).sum();
                wa.total_cmp(&wb)
            })
            .unwrap_or(Class::Mafic);
        let (cohesion, friction_deg) = match loose {
            Some(l) => (l.cohesion, l.repose_deg),
            None if ucs > 0.0 => {
                let rm = hoek_brown(ucs, mi, 100.0, 0.0, young);
                (rm.cohesion, rm.friction_deg)
            }
            None => (0.0, 0.0),
        };
        Props {
            solid: true,
            density: rho_bulk,
            porosity: phi,
            k_vrh,
            g_vrh,
            poisson,
            ucs,
            tensile,
            mi,
            young,
            g_static,
            k_static,
            cohesion,
            friction_deg,
            loose,
            mohs_hard,
            mohs_mean,
            abrasion,
            cond,
            cp,
            diffusivity,
            t_break_c: nan(tb),
            t_solidus_c: nan(ts),
            t_liquidus_c: nan(tl),
            main_class,
        }
    }

    /// The loose version of this rock after it has fallen: bulked by `bulking` (density down by it, pores up to match),
    /// no tensile strength, the angle of repose of rubble, no cohesion. Mass per volume of rubble is `density / bulking`.
    pub fn rubble(&self, bulking: f64) -> Props {
        let mut p = self.clone();
        p.density = self.density / bulking;
        p.porosity = 1.0 - (1.0 - self.porosity) / bulking;
        p.ucs = 0.0;
        p.tensile = 0.0;
        p.young = 0.0;
        p.k_static = 0.0;
        p.g_static = 0.0;
        p.cohesion = 0.0;
        p.friction_deg = REPOSE_RUBBLE_DEG;
        p.loose = Some(Loose { repose_deg: REPOSE_RUBBLE_DEG, cohesion: 0.0 });
        p
    }

    /// The jointed mass this rock makes at a Geological Strength Index (`d` the blast-disturbance factor, 0 for natural
    /// ground): Hoek-Brown strength, Mohr-Coulomb fit and the mass modulus.
    pub fn rock_mass(&self, gsi: f64, d: f64) -> RockMass {
        if self.loose.is_some() || self.ucs <= 0.0 {
            let (c, phi) = self.loose.map(|l| (l.cohesion, l.repose_deg)).unwrap_or((0.0, 0.0));
            return RockMass { gsi, mb: 0.0, s: 0.0, a: 0.5, sigma_t: 0.0, sigma_cm: 0.0, cohesion: c, friction_deg: phi, e_rm: 0.0 };
        }
        hoek_brown(self.ucs, self.mi, gsi, d, self.young)
    }
}

/// The heat capacity of a composition at a temperature (kelvin), J/kg/K: the mineral's ds62 coefficients (Maier-Kelley form)
/// weighted by mass, the pore water at 4,184.
pub fn heat_capacity_at(c: &Comp, t_k: f64) -> f64 {
    let per_kg = |p: Phase| cp_mol(&row(p).cp, t_k) / (phase::molar_mass(p) / 1000.0);
    let mut tot = 0.0;
    let mut m = 0.0;
    for &(mn, f) in &c.minerals {
        let cp = match mn {
            Mn::Water => 4184.0,
            Mn::Gas => 1005.0,
            Mn::Phase(p) => per_kg(p),
            Mn::Salt(s) => per_kg(salt_phase(s)),
            Mn::Gem(g) => per_kg(gem_phase(g)),
            Mn::Glass => cp_glass(t_k),
            Mn::Trace => 400.0,
            Mn::Deep(_) => 1000.0,
        };
        tot += f * cp;
        m += f;
    }
    tot / m.max(1e-12)
}

// ───────────────────────── the jointed rock mass ─────────────────────────

/// A rock mass: Hoek, Carranza-Torres & Corkum 2002 as printed in Hoek's Practical Rock Engineering ch. 11.
#[derive(Clone, Copy, Debug)]
pub struct RockMass {
    pub gsi: f64,
    pub mb: f64,
    pub s: f64,
    pub a: f64,
    /// Tensile strength, Pa (positive): s UCS / mb (Eq. 15).
    pub sigma_t: f64,
    /// Global compressive strength of the mass, Pa (Eq. 21).
    pub sigma_cm: f64,
    /// Mohr-Coulomb cohesion (Pa) and friction (deg) fitted over 0 < s3 < UCS / 4 (Eqs. 16, 17).
    pub cohesion: f64,
    pub friction_deg: f64,
    /// Deformation modulus of the mass, Pa (Eq. 27).
    pub e_rm: f64,
}

/// The Hoek-Brown constants and the numbers drawn from them (Hoek's ch. 11 Eqs. 11-13, 15, 16, 17, 21, 27).
pub fn hoek_brown(ucs: f64, mi: f64, gsi: f64, d: f64, e_i: f64) -> RockMass {
    let mb = mi * ((gsi - 100.0) / (28.0 - 14.0 * d)).exp();
    let s = ((gsi - 100.0) / (9.0 - 3.0 * d)).exp();
    let a = 0.5 + ((-gsi / 15.0).exp() - (-20.0 / 3.0_f64).exp()) / 6.0;
    let sigma_t = s * ucs / mb;
    let sigma_cm = ucs * (mb + 4.0 * s - a * (mb - 8.0 * s)) * (mb / 4.0 + s).powf(a - 1.0) / (2.0 * (1.0 + a) * (2.0 + a));
    // Mohr-Coulomb equivalents at s3n = 0.25 (the range of the global strength, Eq. 21)
    let s3n = 0.25;
    let t = s + mb * s3n;
    let x = 6.0 * a * mb * t.powf(a - 1.0);
    let sin_phi = x / (2.0 * (1.0 + a) * (2.0 + a) + x);
    let cohesion = ucs * ((1.0 + 2.0 * a) * s + (1.0 - a) * mb * s3n) * t.powf(a - 1.0) / ((1.0 + a) * (2.0 + a) * (1.0 + x / ((1.0 + a) * (2.0 + a))).sqrt());
    let e_rm = e_i * (0.02 + (1.0 - d / 2.0) / (1.0 + ((60.0 + 15.0 * d - gsi) / 11.0).exp()));
    RockMass { gsi, mb, s, a, sigma_t, sigma_cm, cohesion, friction_deg: sin_phi.clamp(0.0, 1.0).asin().to_degrees(), e_rm }
}

// ───────────────────────── tools and digging ─────────────────────────

/// A drilling rig delivers about 15-30 % of its power to the rock (Kelessidis 2011, J. SAIMM 111(6), after Teale 1965, who
/// found the specific energy of drilling of the order of the rock's unconfined strength), so the energy to excavate a
/// volume is its unconfined strength per volume over the efficiency: here 22.5 %, the middle.
pub const DIG_ETA: f64 = 0.225;
/// The wear scale: quartz-rich rock (abrasion 1) wears a steel edge (Mohs 4.5, absolute hardness about 32) through in about
/// 1,000 m3 (judgment: the scale; Archard's law has wear going as abrasiveness over the edge's hardness).
pub const WEAR_K: f64 = 0.033;

/// A digging tool.
#[derive(Clone, Copy, Debug)]
pub struct Tool {
    pub name: &'static str,
    /// Mohs hardness of its cutting edge.
    pub mohs: f64,
    /// Power it puts to the rock, W (judgment for the presets).
    pub power_w: f64,
    /// Share of that power that breaks rock: 15-30 % for drilling (Kelessidis 2011); a chip-forming pick or a blast may do better.
    pub eta: f64,
}

impl Tool {
    /// Tiers by edge material, Mohs numbers from Wikipedia's table (hardwood 2, copper 2.5-3 (taken 3), iron 4, ordinary
    /// steel 4-4.5 (taken 4.5); judgment: tool steel 6, carbide 9, diamond 10); powers are judgments: a person 100 W, then
    /// a machine each tier.
    pub const TIERS: [Tool; 7] = [
        Tool { name: "wood", mohs: 2.0, power_w: 100.0, eta: DIG_ETA },
        Tool { name: "copper", mohs: 3.0, power_w: 100.0, eta: DIG_ETA },
        Tool { name: "iron", mohs: 4.0, power_w: 100.0, eta: DIG_ETA },
        Tool { name: "steel", mohs: 4.5, power_w: 1.0e3, eta: DIG_ETA },
        Tool { name: "tool steel", mohs: 6.0, power_w: 1.0e4, eta: DIG_ETA },
        Tool { name: "carbide", mohs: 9.0, power_w: 1.0e5, eta: DIG_ETA },
        Tool { name: "diamond", mohs: 10.0, power_w: 1.0e6, eta: DIG_ETA },
    ];
}

impl Props {
    /// The energy, J, to excavate one voxel of `vox_m` with a tool that cuts it at full effect: the unconfined strength over
    /// `DIG_ETA`; a loose material costs at least lifting its weight 1 m (its cohesion is not counted).
    pub fn dig_energy_j(&self, vox_m: f64, gravity: f64) -> f64 {
        let v = vox_m * vox_m * vox_m;
        let cut = self.ucs / DIG_ETA; // the drilling efficiency: `dig_seconds` rescales it by the tool's own
        let lift = self.density * gravity;
        cut.max(lift) * v
    }

    /// How well a tool of `mohs` cuts this rock: 1 if its edge is at least as hard as the hardest major mineral, else the
    /// square of the ratio of their absolute hardnesses (the edge blunts as it cuts; judgment).
    pub fn tool_effect(&self, tool: &Tool) -> f64 {
        if self.loose.is_some() {
            return 1.0;
        }
        let r = absolute_hardness(tool.mohs) / absolute_hardness(self.mohs_hard.max(1.0));
        if r >= 1.0 { 1.0 } else { r * r }
    }

    /// Seconds for the tool to excavate one voxel: `dig_energy_j / (power x tool_effect)`.
    pub fn dig_seconds(&self, tool: &Tool, vox_m: f64, gravity: f64) -> f64 {
        let v = vox_m * vox_m * vox_m;
        let cut = self.ucs / tool.eta;
        let lift = self.density * gravity;
        cut.max(lift) * v / (tool.power_w * self.tool_effect(tool))
    }

    /// The tool's wear, as the fraction of the edge worn through per cubic metre dug: `WEAR_K x abrasion / edge hardness`
    /// (a hundredth of that in loose ground).
    pub fn tool_wear_per_m3(&self, tool: &Tool) -> f64 {
        let w = WEAR_K * self.abrasion / absolute_hardness(tool.mohs);
        if self.loose.is_some() { w * 0.01 } else { w }
    }
}

// ───────────────────────── the book of a world's compositions ─────────────────────────

/// The properties of every composition of a `Makeup`, computed once, at the world's gravity.
pub struct Mechanics {
    props: Vec<Props>,
    pub gravity: f64,
    /// Where the rubble compositions begin (`with_rubble`): the rubble of composition `i` is `rubble_from + i`; 0 where the book
    /// has none.
    rubble_from: usize,
}

impl Mechanics {
    pub fn new(mk: &Makeup, gravity: f64) -> Mechanics {
        Mechanics { props: mk.comps.iter().map(Props::of).collect(), gravity, rubble_from: 0 }
    }

    /// The book of a hand-made list of compositions (the id of each is its place in the list).
    pub fn from_comps(comps: &[Comp], gravity: f64) -> Mechanics {
        Mechanics { props: comps.iter().map(Props::of).collect(), gravity, rubble_from: 0 }
    }

    pub fn props(&self, id: CompId) -> &Props {
        &self.props[id as usize]
    }

    /// The same book with the rubble of every composition added after them (`Props::rubble(bulking)`: the broken rock of that
    /// composition, loose, `bulking` times the volume): the rubble of composition `i` is composition `rubble_of(i)`. (The
    /// ids past the makeup's own name no composition of the makeup: they are for a collapse's heaps.)
    pub fn with_rubble(mut self, bulking: f64) -> Mechanics {
        let n = self.props.len();
        let rub: Vec<Props> = self.props.iter().map(|p| p.rubble(bulking)).collect();
        self.props.extend(rub);
        self.rubble_from = n;
        self
    }

    /// The composition of the rubble of composition `id` (`with_rubble`); `id` itself where the book holds none, or `id` is
    /// already rubble.
    pub fn rubble_of(&self, id: CompId) -> CompId {
        if self.rubble_from > 0 && (id as usize) < self.rubble_from { (self.rubble_from + id as usize) as CompId } else { id }
    }

    /// Whether `id` is a rubble composition made by `with_rubble`.
    pub fn is_rubble(&self, id: CompId) -> bool {
        self.rubble_from > 0 && (id as usize) >= self.rubble_from
    }

    pub fn len(&self) -> usize {
        self.props.len()
    }

    pub fn is_empty(&self) -> bool {
        self.props.is_empty()
    }

    /// Whether a voxel's material holds a shape (cheap: by `Mat`, no composition).
    pub fn is_solid_mat(m: Mat) -> bool {
        super::voxel::is_solid(m)
    }
}

#[cfg(test)]
#[path = "../../tests/world/mechanics__tests.rs"]
mod tests;
