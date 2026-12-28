//! Mineral dissolution rates: how fast a mineral surface dissolves in water at
//! a temperature, a pH and a distance from saturation.
//!
//! Three published laws, each read from its source extract:
//!
//! - Palandri & Kharaka 2004, USGS OFR 2004-1068 (`source notes:
//!   palandri-kharaka2004.md`): the summed-mechanism rate law (their eqs. 5-7)
//!   and the parameter rows of 68 mineral entries (their Tables 4, 6, 13, 15,
//!   18, 23, 26-34, 37). Surface-controlled, far-from-equilibrium dissolution,
//!   per m^2 of mineral surface, mol m^-2 s^-1.
//! - Plummer, Wigley & Parkhurst 1978, Am. J. Sci. 278, 179-216 (`pwp1978.md`):
//!   the calcite rate equation R = k1 a_H + k2 a_H2CO3* + k3 a_H2O - k4 a_Ca
//!   a_HCO3 with its temperature expressions.
//! - Gislason & Oelkers 2003, GCA 67, 3817 (`gislason-oelkers2003.md`): basaltic
//!   glass, as quoted by Aradottir et al. 2013 (the original was not read).
//!   Its near-equilibrium factor (1 - Q/K), Aradottir et al. 2013 eq. 4, takes
//!   the glass's reaction and log K(T) from Aradottir et al. 2012 (Chem. Geol.
//!   304-305: 26-38, Tables 3, 4 and 7; `gislason-oelkers2003.md` "Glass
//!   solubility (11-25)").
//!
//! Left out on purpose: the sulfides (pyrite, pyrrhotite, As2S3; their
//! mechanisms run on Fe3+ and O2 activities that `pk_rate` has no argument for)
//! and the silica-polymorph precipitation row (a precipitation law, not a
//! dissolution one).
//!
//! Transcendentals go through `libm` only (host and wasm agree).

/// Gas constant, J mol^-1 K^-1. judgment: not printed in any of the three
/// sources (Palandri & Kharaka and Gislason & Oelkers both say only "R is the
/// gas constant"); this is the exact SI value (CODATA 2018, k_B x N_A).
pub const R_GAS: f64 = 8.314_462_618;

/// Reference temperature of every Palandri & Kharaka rate constant: "rate
/// constants at 298.15 K (25 C) and pH = 0" (their eq. 6 text), K.
pub const T_REF: f64 = 298.15;

/// Floor under activities raised to a negative or fractional order. judgment:
/// Palandri & Kharaka note a numerical singularity when an activity is zero and
/// its order negative; this keeps the rate finite and sits far below any
/// activity the world produces (a_H+ at pH 14 is 1e-14).
const A_FLOOR: f64 = 1.0e-20;

/// One rate mechanism: k at 25 C and unit activity, its activation energy and
/// its reaction order. Copied exactly from a Palandri & Kharaka row.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Mech {
    /// log10 of k at 298.15 K, pH = 0 (a_H+ = 1), mol m^-2 s^-1 (the tables'
    /// "log k" column). For the carbonate mechanism the same constant refers to
    /// P(CO2) = 1. judgment: the unit of P(CO2) is not printed; atm, the unit of
    /// the Plummer et al. data the calcite row is built on.
    pub log_k25: f64,
    /// Arrhenius activation energy, kJ mol^-1.
    pub ea_kj: f64,
    /// Reaction order: of a_H+ in the acid mechanism, of a_H+ (negative) in the
    /// base mechanism, of P(CO2) in the carbonate mechanism. The neutral
    /// mechanism has no order in the tables; judgment: 0.0, never applied.
    pub n: f64,
}

impl Mech {
    /// k at 25 C, mol m^-2 s^-1.
    pub fn k25(&self) -> f64 {
        libm::pow(10.0, self.log_k25)
    }

    /// k at `t_k`: Palandri & Kharaka eq. 6, k25 exp[(-E/R)(1/T - 1/298.15)].
    pub fn k_at(&self, t_k: f64) -> f64 {
        self.k25() * libm::exp(-self.ea_kj * 1000.0 / R_GAS * (1.0 / t_k - 1.0 / T_REF))
    }
}

/// The mechanisms a mineral dissolves by; `None` where its row prints `--`.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Mechanisms {
    pub acid: Option<Mech>,
    pub neutral: Option<Mech>,
    pub base: Option<Mech>,
    /// The carbonate minerals' third mechanism, ordered in P(CO2) (Table 33).
    pub carbonate: Option<Mech>,
}

/// Which mechanism of a row.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum MechKind {
    Acid,
    Neutral,
    Base,
    Carbonate,
}

const KINDS: [MechKind; 4] = [MechKind::Acid, MechKind::Neutral, MechKind::Base, MechKind::Carbonate];

impl Mechanisms {
    pub const fn get(&self, kind: MechKind) -> Option<Mech> {
        match kind {
            MechKind::Acid => self.acid,
            MechKind::Neutral => self.neutral,
            MechKind::Base => self.base,
            MechKind::Carbonate => self.carbonate,
        }
    }
}

const NO: Option<Mech> = None;

const fn mech(log_k25: f64, ea_kj: f64, n: f64) -> Option<Mech> {
    Some(Mech { log_k25, ea_kj, n })
}

const fn neu(log_k25: f64, ea_kj: f64) -> Option<Mech> {
    Some(Mech { log_k25, ea_kj, n: 0.0 })
}

const fn mechs(acid: Option<Mech>, neutral: Option<Mech>, base: Option<Mech>, carbonate: Option<Mech>) -> Mechanisms {
    Mechanisms { acid, neutral, base, carbonate }
}

/// Every mineral with a Palandri & Kharaka row, in table order.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
#[repr(u8)]
pub enum Mineral {
    // Table 13: plagioclase
    Albite,
    Oligoclase,
    Andesine,
    Labradorite,
    Bytownite,
    Anorthite,
    // Table 15
    KFeldspar,
    // Table 4: quartz; Table 6: amorphous silica and cristobalite
    Quartz,
    AmorphousSilica,
    AlphaCristobalite,
    BetaCristobalite,
    // Table 18: feldspathoids
    Nepheline,
    Leucite,
    // Table 23: orthosilicates
    Forsterite,
    Fayalite,
    Almandine,
    Grossular,
    Andradite,
    Kyanite,
    Staurolite,
    Epidote,
    Zoisite,
    // Table 26: pyroxenes and pyroxenoids
    Augite,
    Bronzite,
    Diopside,
    Enstatite,
    Jadeite,
    Spodumene,
    Wollastonite,
    // Table 27: amphiboles
    Anthophyllite,
    Glaucophane,
    Hornblende,
    Riebeckite,
    Tremolite,
    // Table 28: micas (the paper titles it "Orthosilicate" in error; its text,
    // section 3.5.1, calls it the mica table)
    Biotite,
    Glauconite,
    Muscovite,
    Paragonite,
    Phlogopite,
    Pyrophyllite,
    // Table 29: clays
    Kaolinite,
    Montmorillonite,
    Smectite,
    // Table 30: miscellaneous phyllosilicates
    Lizardite,
    Chrysotile,
    Chlorite,
    Talc,
    Prehnite,
    // Table 31: oxides
    Goethite,
    Hematite,
    Magnetite,
    Ilmenite,
    Uraninite,
    // Table 32: hydroxides
    Brucite,
    Gibbsite,
    Diaspore,
    // Table 33: carbonates (dolomite has two printed rows)
    Calcite,
    Dawsonite,
    DolomiteSedimentary,
    DolomiteHydrothermal,
    Magnesite,
    // Table 34: sulfates
    Anglesite,
    Anhydrite,
    Gypsum,
    Barite,
    Celestite,
    // Table 37: halides
    Halite,
    Fluorite,
}

pub const N_MINERAL: usize = 68;

pub const MINERALS: [Mineral; N_MINERAL] = [
    Mineral::Albite,
    Mineral::Oligoclase,
    Mineral::Andesine,
    Mineral::Labradorite,
    Mineral::Bytownite,
    Mineral::Anorthite,
    Mineral::KFeldspar,
    Mineral::Quartz,
    Mineral::AmorphousSilica,
    Mineral::AlphaCristobalite,
    Mineral::BetaCristobalite,
    Mineral::Nepheline,
    Mineral::Leucite,
    Mineral::Forsterite,
    Mineral::Fayalite,
    Mineral::Almandine,
    Mineral::Grossular,
    Mineral::Andradite,
    Mineral::Kyanite,
    Mineral::Staurolite,
    Mineral::Epidote,
    Mineral::Zoisite,
    Mineral::Augite,
    Mineral::Bronzite,
    Mineral::Diopside,
    Mineral::Enstatite,
    Mineral::Jadeite,
    Mineral::Spodumene,
    Mineral::Wollastonite,
    Mineral::Anthophyllite,
    Mineral::Glaucophane,
    Mineral::Hornblende,
    Mineral::Riebeckite,
    Mineral::Tremolite,
    Mineral::Biotite,
    Mineral::Glauconite,
    Mineral::Muscovite,
    Mineral::Paragonite,
    Mineral::Phlogopite,
    Mineral::Pyrophyllite,
    Mineral::Kaolinite,
    Mineral::Montmorillonite,
    Mineral::Smectite,
    Mineral::Lizardite,
    Mineral::Chrysotile,
    Mineral::Chlorite,
    Mineral::Talc,
    Mineral::Prehnite,
    Mineral::Goethite,
    Mineral::Hematite,
    Mineral::Magnetite,
    Mineral::Ilmenite,
    Mineral::Uraninite,
    Mineral::Brucite,
    Mineral::Gibbsite,
    Mineral::Diaspore,
    Mineral::Calcite,
    Mineral::Dawsonite,
    Mineral::DolomiteSedimentary,
    Mineral::DolomiteHydrothermal,
    Mineral::Magnesite,
    Mineral::Anglesite,
    Mineral::Anhydrite,
    Mineral::Gypsum,
    Mineral::Barite,
    Mineral::Celestite,
    Mineral::Halite,
    Mineral::Fluorite,
];

impl Mineral {
    pub const fn name(self) -> &'static str {
        match self {
            Mineral::Albite => "albite",
            Mineral::Oligoclase => "oligoclase",
            Mineral::Andesine => "andesine",
            Mineral::Labradorite => "labradorite",
            Mineral::Bytownite => "bytownite",
            Mineral::Anorthite => "anorthite",
            Mineral::KFeldspar => "k-feldspar",
            Mineral::Quartz => "quartz",
            Mineral::AmorphousSilica => "amorphous silica",
            Mineral::AlphaCristobalite => "alpha-cristobalite",
            Mineral::BetaCristobalite => "beta-cristobalite",
            Mineral::Nepheline => "nepheline",
            Mineral::Leucite => "leucite",
            Mineral::Forsterite => "forsterite",
            Mineral::Fayalite => "fayalite",
            Mineral::Almandine => "almandine",
            Mineral::Grossular => "grossular",
            Mineral::Andradite => "andradite",
            Mineral::Kyanite => "kyanite",
            Mineral::Staurolite => "staurolite",
            Mineral::Epidote => "epidote",
            Mineral::Zoisite => "zoisite",
            Mineral::Augite => "augite",
            Mineral::Bronzite => "bronzite",
            Mineral::Diopside => "diopside",
            Mineral::Enstatite => "enstatite",
            Mineral::Jadeite => "jadeite",
            Mineral::Spodumene => "spodumene",
            Mineral::Wollastonite => "wollastonite",
            Mineral::Anthophyllite => "anthophyllite",
            Mineral::Glaucophane => "glaucophane",
            Mineral::Hornblende => "hornblende",
            Mineral::Riebeckite => "riebeckite",
            Mineral::Tremolite => "tremolite",
            Mineral::Biotite => "biotite",
            Mineral::Glauconite => "glauconite",
            Mineral::Muscovite => "muscovite",
            Mineral::Paragonite => "paragonite",
            Mineral::Phlogopite => "phlogopite",
            Mineral::Pyrophyllite => "pyrophyllite",
            Mineral::Kaolinite => "kaolinite",
            Mineral::Montmorillonite => "montmorillonite",
            // The table prints "smecite"; its footnote e spells it Smectite.
            Mineral::Smectite => "smectite",
            Mineral::Lizardite => "lizardite",
            Mineral::Chrysotile => "chrysotile",
            Mineral::Chlorite => "chlorite",
            Mineral::Talc => "talc",
            Mineral::Prehnite => "prehnite",
            Mineral::Goethite => "goethite",
            Mineral::Hematite => "hematite",
            Mineral::Magnetite => "magnetite",
            Mineral::Ilmenite => "ilmenite",
            Mineral::Uraninite => "uraninite",
            Mineral::Brucite => "brucite",
            Mineral::Gibbsite => "gibbsite",
            Mineral::Diaspore => "diaspore",
            Mineral::Calcite => "calcite",
            Mineral::Dawsonite => "dawsonite",
            Mineral::DolomiteSedimentary => "dolomite (sedimentary, disordered)",
            Mineral::DolomiteHydrothermal => "dolomite (hydrothermal, ordered)",
            Mineral::Magnesite => "magnesite",
            Mineral::Anglesite => "anglesite",
            Mineral::Anhydrite => "anhydrite",
            Mineral::Gypsum => "gypsum",
            Mineral::Barite => "barite",
            Mineral::Celestite => "celestite",
            Mineral::Halite => "halite",
            Mineral::Fluorite => "fluorite",
        }
    }

    /// The mineral's printed row: (log k at 25 C and pH 0, E in kJ/mol, n) per
    /// mechanism, Palandri & Kharaka 2004.
    pub const fn mechanisms(self) -> Mechanisms {
        match self {
            // Table 13 (printed p. 24).
            // source oddity: the albite row takes its log k values from Table 1's
            // Non-Linear Regression row (-10.16, -12.56, -15.60) but its n
            // (0.457, -0.572) and neutral/base E (69.8, 71.0) from Table 1's
            // Linear Regression row; copied as printed in Table 13, the summary
            // table every other mineral uses. (Table 1's non-linear row alone
            // would give n 0.317 / -0.471 and E 65.0 / 66.5.)
            Mineral::Albite => mechs(mech(-10.16, 65.0, 0.457), neu(-12.56, 69.8), mech(-15.60, 71.0, -0.572), NO),
            Mineral::Oligoclase => mechs(mech(-9.67, 65.0, 0.457), neu(-11.84, 69.8), NO, NO),
            Mineral::Andesine => mechs(mech(-8.88, 53.5, 0.541), neu(-11.47, 57.4), NO, NO),
            Mineral::Labradorite => mechs(mech(-7.87, 42.1, 0.626), neu(-10.91, 45.2), NO, NO),
            Mineral::Bytownite => mechs(mech(-5.85, 29.3, 1.018), neu(-9.82, 31.5), NO, NO),
            Mineral::Anorthite => mechs(mech(-3.50, 16.6, 1.411), neu(-9.12, 17.8), NO, NO),
            // Table 15 (p. 26).
            Mineral::KFeldspar => mechs(mech(-10.06, 51.7, 0.500), neu(-12.41, 38.0), mech(-21.20, 94.1, -0.823), NO),
            // Table 4 (p. 14). Quartz has four neutral rows: e (this paper,
            // geometric surface area: A 333, log k -13.40, E 90.9), f (Tester et
            // al. 1994, geometric: 276, -13.34, 90.1), g (this paper, BET: 23.3,
            // -13.99, 87.6), h (Tester, BET: 24, -13.99, 87.7). judgment: row e,
            // because a grain in the world has a geometric surface and a
            // geometric-area rate belongs to it. The acid region has no mechanism
            // of its own ("rates apparently independent of pH ... equated with
            // rates in the neutral region").
            // The base row i (Knauss & Wolery 1988) prints E = 108366.
            // source oddity: every other E in the paper is kJ/mol; 108366 is
            // joules (eq. 1's text says E is J/mol), so 108.366 kJ/mol is used.
            // Evidence: log10(491) - 108366/(R T ln10) = -16.294 at 25 C, the
            // printed log k -16.29, so the log k was computed from the original
            // A = 491 and E = 108366 J/mol; the printed A = 10 ("adjusted here
            // from 491 to 10") does not reproduce that log k, and log k is the
            // column the rate law (eq. 6) uses.
            Mineral::Quartz => mechs(NO, neu(-13.40, 90.9), mech(-16.29, 108.366, -0.5), NO),
            // Table 6 (p. 15), neutral only. Amorphous silica has three rows:
            // d (Icenhower & Dove 2000, reported k and E: -12.23, 74.5), e
            // (regressed from their Table 5: -12.31, 76.0), f (Rimstidt & Barnes
            // 1980: -12.77, 68.7). judgment: row d, the reported values of the
            // study the paper chose ("Data from Icenhower and Dove (2000) were
            // selected").
            Mineral::AmorphousSilica => mechs(NO, neu(-12.23, 74.5), NO, NO),
            Mineral::AlphaCristobalite => mechs(NO, neu(-12.31, 65.0), NO, NO),
            Mineral::BetaCristobalite => mechs(NO, neu(-12.14, 62.9), NO, NO),
            // Table 18 (p. 27).
            Mineral::Nepheline => mechs(mech(-2.73, 62.9, 1.130), neu(-8.56, 65.4), mech(-10.76, 37.8, -0.200), NO),
            Mineral::Leucite => mechs(mech(-6.00, 132.2, 0.700), neu(-9.20, 75.5), mech(-10.66, 56.6, -0.200), NO),
            // Table 23 (p. 35).
            Mineral::Forsterite => mechs(mech(-6.85, 67.2, 0.470), neu(-10.64, 79.0), NO, NO),
            // source oddity: the fayalite acid n cell is blank in Table 23 (checked
            // on the page image). Table 20 (Sverdrup 1990, the source of this log
            // k, -4.8) gives n = 1.0, used here.
            Mineral::Fayalite => mechs(mech(-4.80, 94.4, 1.0), neu(-12.80, 94.4), NO, NO),
            Mineral::Almandine => mechs(mech(-5.20, 94.4, 1.000), neu(-10.70, 103.8), mech(-13.71, 37.8, -0.350), NO),
            Mineral::Grossular => mechs(mech(-5.10, 85.0, 1.000), neu(-10.70, 103.8), NO, NO),
            Mineral::Andradite => mechs(mech(-5.20, 94.4, 1.000), neu(-10.70, 103.8), NO, NO),
            // source oddity: the kyanite acid E prints negative (-53.9); used as
            // printed, so its acid rate falls as the temperature rises.
            Mineral::Kyanite => mechs(mech(-10.17, -53.9, 1.268), neu(-17.44, 53.9), NO, NO),
            Mineral::Staurolite => mechs(mech(-6.90, 18.9, 1.000), neu(-12.20, 56.6), mech(-14.90, 47.2, -0.300), NO),
            Mineral::Epidote => mechs(mech(-10.60, 71.1, 0.338), neu(-11.99, 70.7), mech(-17.33, 79.1, -0.556), NO),
            Mineral::Zoisite => mechs(mech(-7.50, 66.1, 0.500), neu(-11.20, 66.1), NO, NO),
            // Table 26 (p. 37).
            Mineral::Augite => mechs(mech(-6.82, 78.0, 0.700), neu(-11.97, 78.0), NO, NO),
            Mineral::Bronzite => mechs(mech(-8.30, 47.2, 0.650), neu(-11.70, 66.1), NO, NO),
            Mineral::Diopside => mechs(mech(-6.36, 96.1, 0.710), neu(-11.11, 40.6), NO, NO),
            Mineral::Enstatite => mechs(mech(-9.02, 80.0, 0.600), neu(-12.72, 80.0), NO, NO),
            Mineral::Jadeite => mechs(mech(-6.00, 132.2, 0.700), neu(-9.50, 94.4), NO, NO),
            Mineral::Spodumene => mechs(mech(-4.60, 94.4, 0.700), neu(-9.30, 66.1), NO, NO),
            Mineral::Wollastonite => mechs(mech(-5.37, 54.7, 0.400), neu(-8.88, 54.7), NO, NO),
            // Table 27 (p. 37).
            Mineral::Anthophyllite => mechs(mech(-11.94, 51.0, 0.440), neu(-14.24, 51.0), NO, NO),
            Mineral::Glaucophane => mechs(mech(-5.60, 85.0, 0.700), neu(-10.10, 94.4), NO, NO),
            Mineral::Hornblende => mechs(mech(-7.00, 75.5, 0.600), neu(-10.30, 94.4), NO, NO),
            Mineral::Riebeckite => mechs(mech(-7.70, 56.6, 0.700), neu(-12.20, 47.2), NO, NO),
            Mineral::Tremolite => mechs(mech(-8.40, 18.9, 0.700), neu(-10.60, 94.4), NO, NO),
            // Table 28 (p. 38).
            Mineral::Biotite => mechs(mech(-9.84, 22.0, 0.525), neu(-12.55, 22.0), NO, NO),
            Mineral::Glauconite => mechs(mech(-4.80, 85.0, 0.700), neu(-9.10, 85.0), NO, NO),
            // source oddity: muscovite prints two rows. judgment: the first, the
            // one with all three mechanisms (acid -11.85/22.0/0.370, neutral
            // -13.55/22.0, base -14.55/22.0/-0.220). The second row has the
            // neutral mechanism only (-13.00, 22.0), the same value as
            // paragonite's.
            Mineral::Muscovite => mechs(mech(-11.85, 22.0, 0.370), neu(-13.55, 22.0), mech(-14.55, 22.0, -0.220), NO),
            Mineral::Paragonite => mechs(NO, neu(-13.00, 22.0), NO, NO),
            Mineral::Phlogopite => mechs(NO, neu(-12.40, 29.0), NO, NO),
            Mineral::Pyrophyllite => mechs(NO, neu(-12.40, 29.0), NO, NO),
            // Table 29 (p. 39).
            Mineral::Kaolinite => mechs(mech(-11.31, 65.9, 0.777), neu(-13.18, 22.2), mech(-17.05, 17.9, -0.472), NO),
            // The montmorillonite base E prints as "48." (a trailing point;
            // checked on the page image): 48.0.
            Mineral::Montmorillonite => mechs(mech(-12.71, 48.0, 0.220), neu(-14.41, 48.0), mech(-14.41, 48.0, -0.130), NO),
            Mineral::Smectite => mechs(mech(-10.98, 23.6, 0.340), neu(-12.78, 35.0), mech(-16.52, 58.9, -0.400), NO),
            // Table 30 (p. 40).
            Mineral::Lizardite => mechs(mech(-5.70, 75.5, 0.800), neu(-12.40, 56.6), NO, NO),
            Mineral::Chrysotile => mechs(NO, neu(-12.00, 73.5), mech(-13.58, 73.5, -0.230), NO),
            Mineral::Chlorite => mechs(mech(-11.11, 88.0, 0.500), neu(-12.52, 88.0), NO, NO),
            Mineral::Talc => mechs(NO, neu(-12.00, 42.0), NO, NO),
            Mineral::Prehnite => mechs(mech(-10.66, 80.5, 0.256), neu(-13.16, 93.4), mech(-14.86, 93.4, -0.200), NO),
            // Table 31 (p. 40).
            Mineral::Goethite => mechs(NO, neu(-7.94, 86.5), NO, NO),
            Mineral::Hematite => mechs(mech(-9.39, 66.2, 1.000), neu(-14.60, 66.2), NO, NO),
            Mineral::Magnetite => mechs(mech(-8.59, 18.6, 0.279), neu(-10.78, 18.6), NO, NO),
            Mineral::Ilmenite => mechs(mech(-8.35, 37.9, 0.421), neu(-11.16, 37.9), NO, NO),
            Mineral::Uraninite => mechs(NO, neu(-7.98, 32.0), NO, NO),
            // Table 32 (p. 41).
            Mineral::Brucite => mechs(mech(-4.73, 59.0, 0.500), neu(-8.24, 42.0), NO, NO),
            Mineral::Gibbsite => mechs(mech(-7.65, 47.5, 0.992), neu(-11.50, 61.2), mech(-16.65, 80.1, -0.784), NO),
            Mineral::Diaspore => mechs(NO, neu(-13.33, 47.5), mech(-23.60, 47.5, -1.503), NO),
            // Table 33 (p. 42): the third column is the carbonate mechanism, order
            // in P(CO2).
            Mineral::Calcite => mechs(mech(-0.30, 14.4, 1.000), neu(-5.81, 23.5), NO, mech(-3.48, 35.4, 1.000)),
            Mineral::Dawsonite => mechs(NO, neu(-7.00, 62.8), NO, NO),
            // Footnote e: sedimentary (disordered) dolomite; f: hydrothermal
            // (ordered). Both rows kept, as two entries.
            Mineral::DolomiteSedimentary => {
                mechs(mech(-3.19, 36.1, 0.500), neu(-7.53, 52.2), NO, mech(-5.11, 34.8, 0.500))
            }
            Mineral::DolomiteHydrothermal => {
                mechs(mech(-3.76, 56.7, 0.500), neu(-8.60, 95.3), NO, mech(-5.37, 45.7, 0.500))
            }
            // source oddity: Table 2 (the magnesite fit example) prints a different
            // acid E (14.5) and n (0.589 linear / 0.448 non-linear; its non-linear
            // "log k" 32.21 is evidently log10 of A = 1.62E+32). Table 33, the
            // paper's summary table, is used: n = 1.000, E = 14.4 (the calcite
            // value, "assigned to magnesite" in the absence of data).
            Mineral::Magnesite => mechs(mech(-6.38, 14.4, 1.000), neu(-9.34, 23.5), NO, mech(-5.22, 62.8, 1.000)),
            // Table 34 (p. 43).
            Mineral::Anglesite => mechs(mech(-5.58, 31.3, 0.298), neu(-6.50, 31.3), NO, NO),
            Mineral::Anhydrite => mechs(NO, neu(-3.19, 14.3), NO, NO),
            // source oddity: gypsum E = 0 as printed (the paper had too little data
            // for a neutral-mechanism E), so its rate does not change with T.
            Mineral::Gypsum => mechs(NO, neu(-2.79, 0.0), NO, NO),
            Mineral::Barite => mechs(mech(-6.90, 30.8, 0.220), neu(-7.90, 30.8), NO, NO),
            Mineral::Celestite => mechs(mech(-5.66, 23.8, 0.109), NO, NO, NO),
            // Table 37 (p. 45).
            Mineral::Halite => mechs(NO, neu(-0.21, 7.4), NO, NO),
            Mineral::Fluorite => mechs(mech(-7.14, 73.0, 1.000), neu(-13.79, 73.0), NO, NO),
        }
    }

    /// The chemical-affinity exponents (p, q) of one mechanism, Palandri &
    /// Kharaka eq. 4; "default to unity if not specified". Printed for two
    /// minerals only: albite, base mechanism, p = 0.76, q = 90.0 (Table 1,
    /// Alekseyev et al. 1997; the table's page image puts them under Base, and
    /// the paper limits their use to "conditions near the experimental
    /// conditions ... 300 C and pH = 9"); magnesite, acid mechanism, p = 4.00,
    /// q = 1.00 (Table 2, Pokrovsky & Schott 1999, 25 C, pH 0.2-12).
    pub const fn affinity_pq(self, kind: MechKind) -> (f64, f64) {
        match (self, kind) {
            (Mineral::Albite, MechKind::Base) => (0.76, 90.0),
            (Mineral::Magnesite, MechKind::Acid) => (4.00, 1.00),
            _ => (1.0, 1.0),
        }
    }
}

/// g(dG_r) = (1 - Omega^p)^q, Palandri & Kharaka eq. 4. judgment: zero at and
/// above saturation (Omega >= 1): these are dissolution constants, and the
/// paper has no precipitation rate for most minerals, so this law never goes
/// negative; precipitation is the caller's to model. Omega below 0 counts as 0.
fn affinity_term(omega: f64, p: f64, q: f64) -> f64 {
    if omega >= 1.0 {
        return 0.0;
    }
    libm::pow(1.0 - libm::pow(omega.max(0.0), p), q)
}

fn pk_sum(m: Mineral, t_k: f64, a_h: f64, x: Option<f64>, omega: f64, use_pq: bool) -> f64 {
    if !(t_k > 0.0) {
        return 0.0;
    }
    let a_h = a_h.max(A_FLOOR);
    let row = m.mechanisms();
    let mut rate = 0.0;
    for kind in KINDS {
        let Some(mc) = row.get(kind) else { continue };
        let f = match kind {
            MechKind::Acid | MechKind::Base => libm::pow(a_h, mc.n),
            MechKind::Neutral => 1.0,
            // judgment: no P(CO2) given means no carbonate term (P -> 0 takes the
            // term to 0 for the printed orders, 0.5 and 1.0).
            MechKind::Carbonate => match x {
                Some(x) => libm::pow(x.max(0.0), mc.n),
                None => 0.0,
            },
        };
        let (p, q) = if use_pq { m.affinity_pq(kind) } else { (1.0, 1.0) };
        rate += mc.k_at(t_k) * f * affinity_term(omega, p, q);
    }
    rate
}

/// The Palandri & Kharaka summed-mechanism dissolution rate, mol m^-2 s^-1 of
/// mineral surface (their eq. 7, over the mechanisms a row has):
///
/// rate = sum_i k_i(298.15) exp[(-E_i/R)(1/T - 1/298.15)] a_i^n_i (1 - Omega^p_i)^q_i
///
/// `a_h` is the H+ activity (10^-pH). `p_co2_or_a_hco3` feeds only the
/// carbonate mechanism, which Table 33 orders in P(CO2) (atm; see
/// `Mech::log_k25`); `None` leaves that mechanism out. `omega` = Q/K, the
/// saturation ratio. The affinity exponents (p, q) are the printed ones where
/// the paper prints them (albite base 0.76/90.0, magnesite acid 4.00/1.00),
/// else unity, the paper's default, i.e. the plain (1 - Omega). The albite pair
/// is for about 300 C and pH 9 only (see `affinity_pq`); `pk_rate_unit_pq`
/// leaves it out.
pub fn pk_rate(m: Mineral, t_k: f64, a_h: f64, p_co2_or_a_hco3: Option<f64>, omega: f64) -> f64 {
    pk_sum(m, t_k, a_h, p_co2_or_a_hco3, omega, true)
}

/// `pk_rate` with p = q = 1 for every mineral: the plain (1 - Omega) that the
/// paper's eq. 4 defaults to. For albite at near-surface temperature, where the
/// printed p = 0.76, q = 90 are outside their stated range of use.
pub fn pk_rate_unit_pq(m: Mineral, t_k: f64, a_h: f64, p_co2_or_a_hco3: Option<f64>, omega: f64) -> f64 {
    pk_sum(m, t_k, a_h, p_co2_or_a_hco3, omega, false)
}

/// 1 mmol cm^-2 s^-1 expressed in mol m^-2 s^-1: 1e-3 mol per 1e-4 m^2 (exact).
pub const MMOL_CM2_TO_MOL_M2: f64 = 10.0;

/// Plummer, Wigley & Parkhurst 1978 eq. 5: log10 k1 = 0.198 - 444/T, k1 in
/// cm s^-1 (the H+ transport-limited constant; the paper gives it for a
/// stirring rate of about 1800-2300 rpm). Activation energy 2.0 kcal/mol.
pub fn pwp_k1(t_k: f64) -> f64 {
    libm::pow(10.0, 0.198 - 444.0 / t_k)
}

/// PWP eq. 7: log10 k2 = 2.84 - 2177/T, k2 in cm s^-1; Arrhenius from 5 to at
/// least 48 C (10.0 kcal/mol).
pub fn pwp_k2(t_k: f64) -> f64 {
    libm::pow(10.0, 2.84 - 2177.0 / t_k)
}

/// PWP eqs. 8 and 9: log10 k3 = -5.86 - 317/T for 5 to 25 C (eq. 8), and
/// -1.10 - 1737/T for 25 to 48 C and perhaps higher (eq. 9), k3 in cm s^-1.
/// judgment: the paper writes 25 C in both ranges; exactly 298.15 K and below
/// use eq. 8, above use eq. 9 (the two differ by 0.003 in log10 at 25 C; the
/// paper gives no continuity fix).
pub fn pwp_k3(t_k: f64) -> f64 {
    if t_k <= 298.15 {
        libm::pow(10.0, -5.86 - 317.0 / t_k)
    } else {
        libm::pow(10.0, -1.10 - 1737.0 / t_k)
    }
}

/// PWP forward rate of calcite dissolution, k1 a_H+ + k2 a_H2CO3* + k3 a_H2O,
/// in mol m^-2 s^-1 of calcite surface (the paper's mmol cm^-2 s^-1 times 10).
/// Activities are molalities (the paper's convention, p. 186); `a_h2co3` is
/// H2CO3* = CO2(aq) + H2CO3 (molality); `a_h2o` is about 1. The paper's range:
/// 5 to 60 C, P(CO2) 0 to 1 atm, pH 2.0 to 7.7, pure CO2-water (no inhibitors);
/// it says the equation predicts only an upper limit for natural waters.
pub fn pwp_forward(t_k: f64, a_h: f64, a_h2co3: f64, a_h2o: f64) -> f64 {
    (pwp_k1(t_k) * a_h + pwp_k2(t_k) * a_h2co3 + pwp_k3(t_k) * a_h2o) * MMOL_CM2_TO_MOL_M2
}

/// PWP backward (precipitation) term, k4 a_Ca a_HCO3, in mol m^-2 s^-1. `k4`
/// is in the paper's units (cm s^-1, activities as molality). The paper has no
/// closed expression of k4 in T: it is tabulated per free-drift run (Table 2,
/// p. 195) and is a function of both T and P(CO2); take it from there, or from
/// `pwp_k4_eq25`.
pub fn pwp_backward(k4: f64, a_ca: f64, a_hco3: f64) -> f64 {
    k4 * a_ca * a_hco3 * MMOL_CM2_TO_MOL_M2
}

/// PWP eq. 25: k4 = (K2/Kc) { k1 + (1/a_H+(s)) [k2 a_H2CO3*(s) + k3 a_H2O(s)] },
/// in cm s^-1. The paper evaluated it with k1' (the forward constant of
/// CaCO3 + H+) replaced by k1, "so computed k4 is biased low by design"; so
/// does this. The inputs the paper does not give as expressions are arguments:
/// `k2_diss`, the second dissociation constant of carbonic acid, and
/// `k_calcite`, the calcite solubility product (both at `t_k`, molal units; the
/// paper took them from Harned & Scholes 1941 and Jacobson & Langmuir 1974);
/// `a_h_sat`, the H+ activity at calcite saturation at the bulk P(CO2) and T;
/// `a_h2co3`, the bulk H2CO3* molality; `a_h2o`, about 1. With this k4 the net
/// rate is exactly zero at calcite saturation.
pub fn pwp_k4_eq25(t_k: f64, k2_diss: f64, k_calcite: f64, a_h_sat: f64, a_h2co3: f64, a_h2o: f64) -> f64 {
    k2_diss / k_calcite * (pwp_k1(t_k) + (pwp_k2(t_k) * a_h2co3 + pwp_k3(t_k) * a_h2o) / a_h_sat)
}

/// Gislason & Oelkers 2003, as quoted by Aradottir et al. 2013 (their eq. 1):
/// r = A_A exp(-E_A/RT) (a_H+^3 / a_Al3+)^(1/3), with A_A = 10^-5.6 mol Si
/// cm^-2 s^-1 and E_A = 25.5 kJ mol^-1: the steady-state, far-from-equilibrium
/// rate of basaltic glass, per GEOMETRIC surface area (Aradottir et al. 2013
/// eq. 1, printed p. 312; same form Wolff-Boenisch et al. 2004 eq. 2; both
/// read 11-25, source notes: gislason-oelkers2003.md "Exponent resolved").
/// Returned in mol Si m^-2 s^-1 (A_A x 1e4). First order in a_H+ and order
/// -1/3 in a_Al3+ (the TOUGHREACT row n(H+) 1.00, n(Al3+) -0.33 agrees).
/// Corrected 11-25: this used a_Al^-1 from a mis-transcribed a_Al3+^3.
/// judgment: both activities are floored at 1e-20, so a fluid with no Al
/// returns a large finite rate instead of infinity.
pub fn basalt_glass_rate(t_k: f64, a_h: f64, a_al3: f64) -> f64 {
    if !(t_k > 0.0) {
        return 0.0;
    }
    let a_a = libm::pow(10.0, -5.6) * 1.0e4;
    let e_a = 25.5e3;
    a_a * libm::exp(-e_a / (R_GAS * t_k)) * libm::cbrt(libm::pow(a_h.max(A_FLOOR), 3.0) / a_al3.max(A_FLOOR))
}

// ---------------------------------------------------------------------------
// Basaltic glass: the near-equilibrium factor (1 - Q/K)
// ---------------------------------------------------------------------------
//
// Aradottir et al. 2013 eq. 4 (read off the page image 11-25; the extract's
// pdftotext order "(Q/K - 1)" is a text-extraction artefact):
//   r = 10^-5.6 A exp(-E_A/RT) (a_H+^3 / a_Al3+)^(1/3) (1 - Q/K),
// that is `basalt_glass_rate` times (1 - Q/K), with Q and K of the glass's own
// dissolution reaction. The K is Aradottir et al. 2012a (Chem. Geol. 304-305:
// 26-38, open copy https://zenodo.org/record/12894/files/
// 1-s2.0-S0009254112000599-main.pdf), whose Table 3 gives the reaction of the
// Stapafell glass (the glass Gislason & Oelkers dissolved), Table 4 the oxide
// log K_i behind it (the Paul 1977 oxide-mixture estimate, their eq. 7) and
// Table 7 the log K of the glass at eight temperatures:
//   SiAl0.36 Fe(II)0.19 Mg0.28 Ca0.26 Na0.08 K0.008 O3.31 + 1.15 H+ + 0.14 H2O
//     = SiO2(aq) + 0.36 Al(OH)4- + 0.19 Fe2+ + 0.28 Mg2+ + 0.26 Ca2+
//       + 0.08 Na+ + 0.008 K+.
// It is an ESTIMATE, not a measurement, and it is for the whole glass with all
// its cations released and Al as Al(OH)4-; the Gislason & Oelkers rate is for
// the leached layer SiAl0.36O2(OH)1.08 (Aradottir 2013 eq. 2, p. 313), whose own K no
// read source prints. Aradottir 2013 pairs the two exactly as this does.

/// Temperatures of Aradottir et al. 2012a Table 7, C.
const GLASS_K_T_C: [f64; 8] = [0.0, 25.0, 60.0, 100.0, 150.0, 200.0, 250.0, 300.0];
/// Table 7, row "Basaltic glass", log10 K of the Table 3 reaction at those
/// temperatures, as printed (checked against the page image).
const GLASS_LOG_K: [f64; 8] = [6.697, 5.305, 3.609, 1.995, 0.322, -1.121, -2.481, -3.926];

/// Product coefficients of the Table 3 reaction per Si, as printed.
const GLASS_NU_AL: f64 = 0.36;
const GLASS_NU_FE: f64 = 0.19;
const GLASS_NU_MG: f64 = 0.28;
const GLASS_NU_CA: f64 = 0.26;
const GLASS_NU_NA: f64 = 0.08;
const GLASS_NU_K: f64 = 0.008;
/// H+ consumed per Si. judgment: charge balance of the printed products gives
/// 2 (0.19 + 0.28 + 0.26) + 0.08 + 0.008 - 0.36 = 1.188, which is also what the
/// Table 4 oxide reactions sum to; Table 3 prints 1.15 (and 0.14 H2O where the
/// balance wants 0.126), a rounding or typesetting slip of 0.038 in the paper.
/// The balanced value is used so Q and the printed log K belong to one balanced
/// reaction; `GLASS_NU_H_PRINTED` is kept for the sensitivity a test prints.
pub const GLASS_NU_H: f64 = 2.0 * (GLASS_NU_FE + GLASS_NU_MG + GLASS_NU_CA) + GLASS_NU_NA + GLASS_NU_K - GLASS_NU_AL;
/// The H+ coefficient as Table 3 prints it.
pub const GLASS_NU_H_PRINTED: f64 = 1.15;

/// log10 K of the glass reaction above at `t_k`, from Table 7. judgment: linear
/// in 1/T between the eight printed temperatures (the table's own spacing is
/// 25-50 C, and the glass log K is nearly linear in 1/T over such a step).
/// `None` outside the table's 0 to 300 C.
pub fn log_k_basalt_glass(t_k: f64) -> Option<f64> {
    let t_c = t_k - 273.15;
    if !(t_c >= GLASS_K_T_C[0] && t_c <= GLASS_K_T_C[7]) {
        return None;
    }
    let x = 1.0 / t_k;
    for i in 0..7 {
        if t_c <= GLASS_K_T_C[i + 1] {
            let (x0, x1) = (1.0 / (GLASS_K_T_C[i] + 273.15), 1.0 / (GLASS_K_T_C[i + 1] + 273.15));
            let f = (x - x0) / (x1 - x0);
            return Some(GLASS_LOG_K[i] + f * (GLASS_LOG_K[i + 1] - GLASS_LOG_K[i]));
        }
    }
    Some(GLASS_LOG_K[7])
}

/// The dissolved products of the glass reaction, as activities (mol/kg scale).
/// `a_aloh4` is Al(OH)4-, the Al species of the reaction (not Al3+); `a_fe2`
/// is ferrous iron.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct GlassSolutes {
    pub a_sio2: f64,
    pub a_aloh4: f64,
    pub a_fe2: f64,
    pub a_mg: f64,
    pub a_ca: f64,
    pub a_na: f64,
    pub a_k: f64,
}

/// log10 of the reaction quotient Q of the glass reaction at activity pH `ph`:
/// the product activities to their coefficients over a_H+^GLASS_NU_H (water at
/// unit activity). Negative infinity if any product has no activity (Q is then
/// zero: the water is as far from the glass's saturation as it can be).
pub fn log_q_basalt_glass(ph: f64, s: &GlassSolutes) -> f64 {
    let terms = [
        (1.0, s.a_sio2),
        (GLASS_NU_AL, s.a_aloh4),
        (GLASS_NU_FE, s.a_fe2),
        (GLASS_NU_MG, s.a_mg),
        (GLASS_NU_CA, s.a_ca),
        (GLASS_NU_NA, s.a_na),
        (GLASS_NU_K, s.a_k),
    ];
    let mut lq = GLASS_NU_H * ph;
    for (nu, a) in terms {
        if !(a > 0.0) {
            return f64::NEG_INFINITY;
        }
        lq += nu * libm::log10(a);
    }
    lq
}

/// The same Q from the log10 activities of the products (SiO2(aq), Al(OH)4-,
/// Fe2+, Mg2+, Ca2+, Na+, K+, in that order), for a caller that already holds
/// them as logs (the weathering box: no pow and log10 round trip per rate
/// evaluation). A log of negative infinity (no activity) makes Q zero, as above.
pub fn log_q_basalt_glass_logs(ph: f64, la: &[f64; 7]) -> f64 {
    const NU: [f64; 7] = [1.0, GLASS_NU_AL, GLASS_NU_FE, GLASS_NU_MG, GLASS_NU_CA, GLASS_NU_NA, GLASS_NU_K];
    let mut lq = GLASS_NU_H * ph;
    for i in 0..7 {
        lq += NU[i] * la[i];
    }
    lq
}

/// log10 (Q/K) of the glass in water of activity pH `ph` and solutes `s` at
/// `t_k`; `None` outside the table's temperature range.
pub fn basalt_glass_log_q_over_k(t_k: f64, ph: f64, s: &GlassSolutes) -> Option<f64> {
    Some(log_q_basalt_glass(ph, s) - log_k_basalt_glass(t_k)?)
}

/// Aradottir et al. 2013 eq. 4: `basalt_glass_rate` times (1 - Q/K), mol Si
/// m^-2 s^-1, given log10 (Q/K). Signed as the equation is: it is zero at
/// equilibrium and NEGATIVE when Q exceeds K (the water is supersaturated with
/// the glass and the equation's direction is precipitation, which nothing here
/// models; a caller that moves a dissolution front takes the positive part).
/// judgment: log10 (Q/K) is held to 300 so the power cannot overflow.
pub fn basalt_glass_rate_affinity(t_k: f64, a_h: f64, a_al3: f64, log_q_over_k: f64) -> f64 {
    basalt_glass_rate(t_k, a_h, a_al3) * (1.0 - libm::exp10(log_q_over_k.min(300.0)))
}

#[cfg(test)]
#[path = "../../../tests/world/chem/rate__tests.rs"]
mod tests;
