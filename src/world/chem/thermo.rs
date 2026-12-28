//! Metamorphism from thermodynamics: the Gibbs energy of every end-member
//! from the Holland & Powell ds62 dataset, and the stable assemblage of a rock
//! at (P, T) as the minimum of total Gibbs energy over fixed-composition
//! phases (a linear program), written back into a `Layer` with the element
//! book unchanged.
//!
//! Sources:
//! - `ds62-format.md`: the record layout of tc-ds62 and the G(P,T) equations
//!   (`DS` below; section numbers are that file's). The records themselves are
//!   copied from `raw-F/hp/x/ds62.lf.txt` (the metapelite-set `tc-ds62.txt`,
//!   Holland & Powell 2011, J. Metamorphic Geol. 29:333-383, "HP2011"); each
//!   `Rec` names its record and the file line it starts on. The constants are
//!   in this file; nothing is read at run time.
//! - `raw-S/hp1998.txt`: Holland & Powell 1998, J. Metamorphic Geol. 16:309-343
//!   ("HP98"), Table 2 (printed p. 313): RT ln f of H2O and CO2 from the CORK
//!   equations at 0.5-10 kbar and 200-1000 C (file lines 517-538 and 546-565);
//!   and its Landau equations (p. 312, `DS` section 4).
//! - `metamorphic-facies.md`: the benchmark coordinates (tests).
//!
//! The Gibbs energy of a solid end-member at (P kbar, T K), kJ/mol (`DS` 2-4):
//!   G = H(T) - T S(T)                                  [Cp polynomial, section 2]
//!     + P V0 (1 - a + a ((1 - b Pth)^(1-c) - (1 + b (P - Pth))^(1-c))
//!                        / (b (c - 1) P))              [Tait EoS, eq. 13]
//!     + G_excess (Landau, HP98)                        [flag 1 records only]
//! with Cp = a + bT + cT^-2 + dT^-1/2, a, b, c from the bulk modulus and its
//! derivatives (eq. 3), Pth the Einstein thermal pressure (eq. 11), theta =
//! 10636 / (S/n + 6.44). Pressure is measured from the 1 bar of the records
//! (P = 0 is 1 bar), as the reader's checks do.
//!
//! The assemblage is the vertex of  min sum g_j x_j  s.t.  sum_j A_ej x_j =
//! b_e,  x >= 0  found by a two-phase tableau simplex with Bland's rule (the
//! first improving column, ties of the ratio test broken by the lowest basic
//! index): deterministic, no cycling. The final amounts and the element
//! chemical potentials are then re-solved from the original matrix for the
//! final basis, and `Solution::dual_violation` is the optimality certificate
//! (no candidate has a negative reduced cost). Whole moles are taken by
//! flooring, so the integer assemblage never exceeds the bulk in any element;
//! what the floors leave over (a few moles) goes to the glass (`metamorphose`).
//!
//! Oxygen is the one element whose count the cations do not fix. Every
//! end-member holds at least the oxygen of its elements' plain oxides (H as
//! H2O, C as CO2, Na and K as the oxide, Fe as FeO) and only ferric iron holds
//! more (half a mole per Fe at most, in hematite), so a bulk whose oxygen is
//! below the all-ferrous floor of its cations is infeasible however the
//! phases are chosen, and one above the all-ferric ceiling is too. A bulk
//! built from whole-mole oxides lands on the floor to within the rounding of
//! its own counts (an all-ferrous basalt's half-moles of oxygen from Na2O,
//! Al2O3, K2O), and half a mole too little made the simplex return
//! `Infeasible` at every (P, T), at the scales where the rounding went down.
//! `redox_reconcile` settles that exactly, in integers, before the simplex:
//! see there.
//!
//! Judgments (each also at its line):
//! - Fluids are pure phases (an H2O fluid and a CO2 fluid that do not mix),
//!   G = G_gas(1 bar, T) from the ds62 `H2O` / `CO2` record + RT ln f from the
//!   HP98 CORK table (cubic Lagrange in P and T inside the table). Outside the
//!   table: below 0.5 kbar the fugacity coefficient is held (ideal-gas shape),
//!   above 10 kbar the volume is carried on as a power of P fitted to the last
//!   two table intervals, outside 200-1000 C RT ln f is extended linearly in T.
//! - End-members with ds62 flag 2 (Bragg-Williams order-disorder: sill, an,
//!   cats, dol, ank, sp, herc, ab) are taken as their record alone: the
//!   disordering terms of Table 2c serve the solution models of HP96 (not
//!   read), and sillimanite from the record alone reproduces the published
//!   triple point (tests).
//! - No solid solutions in `metamorphose`: every end-member is a phase of its
//!   own (so a garnet or an amphibole is a set of end-members, with no mixing
//!   entropy).
//! - The melt is NOT in `metamorphose`: it is the opt-in `equilibrate` of the
//!   child module `melt` (a non-ideal silicate liquid by pseudocompounds in
//!   the same linear program; sources and method are at the top of
//!   `thermo/melt.rs`). The mixed crystals that coexist with it (olivine,
//!   pyroxenes, spinel, garnet, feldspar, amphibole, biotite, ilmenite) are
//!   the child module `ss` (the a-x files' solution models, their dataset
//!   records, and the Gibbs energy of a mix), in `equilibrate` only.
//!
//! Transcendentals go through `libm` only (host and wasm agree).

use super::layer::{Glass, Layer, LayerError, Origin};
use super::phase::{formula, Phase};
use super::rate::R_GAS;
use crate::world::matter::{El, ELS, N_EL};

/// The dataset's reference temperature, K (`DS` section 2: T0 = 298.15).
pub const T0: f64 = 298.15;

/// Gas constant, kJ mol^-1 K^-1 (`rate::R_GAS`, the exact SI value).
const R_KJ: f64 = R_GAS / 1000.0;

/// What the end-member's record flags (`DS` section 1, line 4 of the record).
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Kind {
    /// Flag 0: Cp polynomial and Tait EoS only.
    Plain,
    /// Flag 1: a tricritical Landau transition (`DS` section 4): Tc at 1 bar
    /// in K, Smax in kJ/K/mol, Vmax in kJ/kbar/mol.
    Landau { tc: f64, smax: f64, vmax: f64 },
    /// Flag 2: Bragg-Williams (symmetric formalism) order-disorder; the
    /// record alone is used here (module docs).
    Sf,
}

/// One ds62 record, as printed in `ds62.lf.txt` (kJ, K, kbar).
#[derive(Clone, Copy, Debug)]
pub struct Rec {
    /// The record's name in the file.
    pub name: &'static str,
    /// The first line of the record in `ds62.lf.txt`.
    pub line: u16,
    /// Enthalpy of formation at 1 bar and 298.15 K, kJ/mol.
    pub h: f64,
    /// Entropy, kJ/K/mol.
    pub s: f64,
    /// Volume, kJ/kbar/mol (10 cm3/mol).
    pub v: f64,
    /// Cp = a + b T + c T^-2 + d T^-1/2 (kJ, K).
    pub a: f64,
    pub b: f64,
    pub c: f64,
    pub d: f64,
    /// Thermal expansion parameter, 1/K.
    pub alpha0: f64,
    /// Bulk modulus (kbar) and its first and second pressure derivatives.
    pub k0: f64,
    pub k1: f64,
    pub k2: f64,
    pub kind: Kind,
}


/// The ds62 records of the end-members the minimisation chooses from, each
/// with the `Phase` it is. Every number is the file's own text; `line` is the
/// first of the record's four lines in
/// `source notes: raw-F/hp/x/ds62.lf.txt`.
static RECS: [(Phase, Rec); 85] = [
    (Phase::Pyrope, Rec { name: "py", line: 76, h: -6281.96, s: 0.26950, v: 11.3130, a: 0.6335, b: 0.000000000, c: -5196.1, d: -4.3152, alpha0: 0.0000237, k0: 1743.00, k1: 4.05, k2: -0.00230, kind: Kind::Plain }),
    (Phase::Almandine, Rec { name: "alm", line: 80, h: -5260.70, s: 0.34200, v: 11.5250, a: 0.6773, b: 0.000000000, c: -3772.7, d: -5.0440, alpha0: 0.0000212, k0: 1900.00, k1: 2.98, k2: -0.00160, kind: Kind::Plain }),
    (Phase::Grossular, Rec { name: "gr", line: 88, h: -6643.01, s: 0.25500, v: 12.5350, a: 0.6260, b: 0.000000000, c: -5779.2, d: -4.0029, alpha0: 0.0000220, k0: 1720.00, k1: 5.53, k2: -0.00320, kind: Kind::Plain }),
    (Phase::Andradite, Rec { name: "andr", line: 92, h: -5769.10, s: 0.31640, v: 13.2040, a: 0.6386, b: 0.000000000, c: -4955.1, d: -3.9892, alpha0: 0.0000286, k0: 1588.00, k1: 5.68, k2: -0.00360, kind: Kind::Plain }),
    (Phase::Andalusite, Rec { name: "and", line: 116, h: -2588.67, s: 0.09270, v: 5.1530, a: 0.2773, b: -0.000006588, c: -1914.1, d: -2.2656, alpha0: 0.0000181, k0: 1442.00, k1: 6.89, k2: -0.00480, kind: Kind::Plain }),
    (Phase::Kyanite, Rec { name: "ky", line: 120, h: -2592.97, s: 0.08350, v: 4.4140, a: 0.2794, b: -0.000007124, c: -2055.6, d: -2.2894, alpha0: 0.0000192, k0: 1601.00, k1: 4.05, k2: -0.00250, kind: Kind::Plain }),
    (Phase::Sillimanite, Rec { name: "sill", line: 124, h: -2585.79, s: 0.09540, v: 4.9860, a: 0.2802, b: -0.000006900, c: -1375.7, d: -2.3994, alpha0: 0.0000112, k0: 1640.00, k1: 5.06, k2: -0.00310, kind: Kind::Sf }),
    (Phase::Zoisite, Rec { name: "zo", line: 172, h: -6896.29, s: 0.29800, v: 13.5750, a: 0.6620, b: 0.000010416, c: -6006.4, d: -4.2607, alpha0: 0.0000312, k0: 1044.00, k1: 4.00, k2: -0.00380, kind: Kind::Plain }),
    (Phase::Clinozoisite, Rec { name: "cz", line: 176, h: -6895.54, s: 0.30100, v: 13.6300, a: 0.6309, b: 0.000013693, c: -6645.8, d: -3.7311, alpha0: 0.0000233, k0: 1197.00, k1: 4.07, k2: -0.00340, kind: Kind::Plain }),
    (Phase::Epidote, Rec { name: "ep", line: 180, h: -6473.83, s: 0.31500, v: 13.9200, a: 0.6133, b: 0.000022070, c: -7160.0, d: -2.9877, alpha0: 0.0000234, k0: 1340.00, k1: 4.00, k2: -0.00300, kind: Kind::Plain }),
    (Phase::FerricEpidote, Rec { name: "fep", line: 184, h: -6028.59, s: 0.32900, v: 14.2100, a: 0.5847, b: 0.000030447, c: -7674.2, d: -2.2443, alpha0: 0.0000231, k0: 1513.00, k1: 4.00, k2: -0.00260, kind: Kind::Plain }),
    (Phase::Lawsonite, Rec { name: "law", line: 192, h: -4868.63, s: 0.22900, v: 10.1320, a: 0.6878, b: 0.000001566, c: 375.9, d: -7.1792, alpha0: 0.0000265, k0: 1229.00, k1: 5.45, k2: -0.00440, kind: Kind::Plain }),
    (Phase::Prehnite, Rec { name: "pre", line: 500, h: -6202.17, s: 0.29280, v: 14.0260, a: 0.7249, b: -0.000013865, c: -2059.0, d: -6.3239, alpha0: 0.0000158, k0: 1093.00, k1: 4.01, k2: -0.00370, kind: Kind::Plain }),
    (Phase::FerricPrehnite, Rec { name: "fpre", line: 504, h: -5766.64, s: 0.32000, v: 14.8000, a: 0.7371, b: -0.000016810, c: -1957.3, d: -6.3581, alpha0: 0.0000158, k0: 1093.00, k1: 4.01, k2: -0.00370, kind: Kind::Plain }),
    (Phase::Pumpellyite, Rec { name: "mpm", line: 196, h: -14386.91, s: 0.62900, v: 29.5500, a: 1.7208, b: -0.000024928, c: -5998.7, d: -14.6203, alpha0: 0.0000248, k0: 1615.00, k1: 4.05, k2: -0.00250, kind: Kind::Plain }),
    (Phase::FePumpellyite, Rec { name: "fpm", line: 200, h: -14034.04, s: 0.65700, v: 29.6800, a: 1.7372, b: -0.000024582, c: -5161.1, d: -14.9630, alpha0: 0.0000249, k0: 1615.00, k1: 4.05, k2: -0.00250, kind: Kind::Plain }),
    (Phase::Jadeite, Rec { name: "jd", line: 288, h: -3025.27, s: 0.13350, v: 6.0400, a: 0.3194, b: 0.000003616, c: -1173.9, d: -2.4695, alpha0: 0.0000210, k0: 1281.00, k1: 3.81, k2: -0.00300, kind: Kind::Plain }),
    (Phase::Acmite, Rec { name: "acm", line: 292, h: -2583.43, s: 0.17060, v: 6.4590, a: 0.3071, b: 0.000016758, c: -1685.5, d: -2.1258, alpha0: 0.0000211, k0: 1060.00, k1: 4.08, k2: -0.00380, kind: Kind::Plain }),
    (Phase::Wollastonite, Rec { name: "wo", line: 316, h: -1633.77, s: 0.08250, v: 3.9930, a: 0.1593, b: 0.000000000, c: -967.3, d: -1.0754, alpha0: 0.0000254, k0: 795.00, k1: 4.10, k2: -0.00520, kind: Kind::Plain }),
    (Phase::CaTschermak, Rec { name: "cats", line: 300, h: -3310.11, s: 0.13500, v: 6.3560, a: 0.3476, b: -0.000006974, c: -1781.6, d: -2.7575, alpha0: 0.0000208, k0: 1192.00, k1: 5.19, k2: -0.00440, kind: Kind::Sf }),
    (Phase::Glaucophane, Rec { name: "gl", line: 344, h: -11960.24, s: 0.53000, v: 25.9800, a: 1.7175, b: -0.000121070, c: 7075.0, d: -19.2720, alpha0: 0.0000149, k0: 883.00, k1: 4.09, k2: -0.00460, kind: Kind::Plain }),
    (Phase::FerroGlaucophane, Rec { name: "fgl", line: 348, h: -10880.21, s: 0.62400, v: 26.5900, a: 1.7629, b: -0.000118992, c: 9423.7, d: -20.2071, alpha0: 0.0000183, k0: 890.00, k1: 4.09, k2: -0.00460, kind: Kind::Plain }),
    (Phase::Pargasite, Rec { name: "parg", line: 340, h: -12664.73, s: 0.63500, v: 27.1900, a: 1.2802, b: 0.000022997, c: -12359.5, d: -8.0658, alpha0: 0.0000280, k0: 912.00, k1: 4.09, k2: -0.00450, kind: Kind::Plain }),
    (Phase::Tschermakite, Rec { name: "ts", line: 336, h: -12555.27, s: 0.53300, v: 26.8000, a: 1.2448, b: 0.000024348, c: -11965.0, d: -8.1121, alpha0: 0.0000266, k0: 760.00, k1: 4.10, k2: -0.00540, kind: Kind::Plain }),
    (Phase::FerroActinolite, Rec { name: "fact", line: 332, h: -10504.12, s: 0.71000, v: 28.4200, a: 1.2900, b: 0.000029992, c: -8447.5, d: -8.9470, alpha0: 0.0000288, k0: 760.00, k1: 4.10, k2: -0.00540, kind: Kind::Plain }),
    (Phase::Riebeckite, Rec { name: "rieb", line: 352, h: -10024.78, s: 0.69500, v: 27.4900, a: 1.7873, b: -0.000124882, c: 9627.1, d: -20.2755, alpha0: 0.0000181, k0: 890.00, k1: 4.09, k2: -0.00460, kind: Kind::Plain }),
    (Phase::Anthophyllite, Rec { name: "anth", line: 356, h: -12066.84, s: 0.53700, v: 26.5400, a: 1.2773, b: 0.000025825, c: -9704.6, d: -9.0747, alpha0: 0.0000252, k0: 700.00, k1: 4.11, k2: -0.00590, kind: Kind::Plain }),
    (Phase::Grunerite, Rec { name: "grun", line: 368, h: -9607.15, s: 0.73500, v: 27.8400, a: 1.3831, b: 0.000030669, c: -4224.7, d: -11.2576, alpha0: 0.0000274, k0: 648.00, k1: 4.12, k2: -0.00640, kind: Kind::Plain }),
    (Phase::Paragonite, Rec { name: "pa", line: 412, h: -5942.84, s: 0.27700, v: 13.2110, a: 0.8030, b: -0.000031580, c: 217.0, d: -8.1510, alpha0: 0.0000370, k0: 515.00, k1: 6.51, k2: -0.01260, kind: Kind::Plain }),
    (Phase::Margarite, Rec { name: "ma", line: 416, h: -6242.07, s: 0.26500, v: 12.9640, a: 0.7444, b: -0.000016800, c: -2074.4, d: -6.7832, alpha0: 0.0000233, k0: 1000.00, k1: 4.08, k2: -0.00410, kind: Kind::Plain }),
    (Phase::Eastonite, Rec { name: "east", line: 432, h: -6330.38, s: 0.31800, v: 14.7380, a: 0.7855, b: -0.000038031, c: -2130.3, d: -6.8937, alpha0: 0.0000380, k0: 530.00, k1: 7.33, k2: -0.01430, kind: Kind::Plain }),
    (Phase::Celadonite, Rec { name: "cel", line: 404, h: -5834.84, s: 0.29000, v: 13.9570, a: 0.7412, b: -0.000018748, c: -2368.8, d: -6.6169, alpha0: 0.0000307, k0: 700.00, k1: 4.11, k2: -0.00590, kind: Kind::Plain }),
    (Phase::FerroCeladonite, Rec { name: "fcel", line: 408, h: -5468.49, s: 0.33000, v: 14.0700, a: 0.7563, b: -0.000019147, c: -1586.1, d: -6.9287, alpha0: 0.0000318, k0: 700.00, k1: 4.11, k2: -0.00590, kind: Kind::Plain }),
    (Phase::Clinochlore, Rec { name: "clin", line: 440, h: -8909.16, s: 0.43700, v: 21.1400, a: 1.1708, b: -0.000001508, c: -3825.8, d: -10.3150, alpha0: 0.0000204, k0: 870.00, k1: 4.09, k2: -0.00470, kind: Kind::Plain }),
    (Phase::Daphnite, Rec { name: "daph", line: 452, h: -7116.91, s: 0.58400, v: 21.6200, a: 1.1920, b: -0.000005940, c: -4826.4, d: -9.7683, alpha0: 0.0000227, k0: 870.00, k1: 4.09, k2: -0.00470, kind: Kind::Plain }),
    (Phase::Amesite, Rec { name: "ames", line: 444, h: -9040.46, s: 0.41200, v: 20.7100, a: 1.1860, b: -0.000002599, c: -3627.2, d: -10.6770, alpha0: 0.0000200, k0: 870.00, k1: 4.09, k2: -0.00470, kind: Kind::Plain }),
    (Phase::Sudoite, Rec { name: "sud", line: 460, h: -8626.54, s: 0.39500, v: 20.3000, a: 1.4361, b: -0.000048749, c: -2748.5, d: -13.7640, alpha0: 0.0000199, k0: 870.00, k1: 4.09, k2: -0.00470, kind: Kind::Plain }),
    (Phase::Talc, Rec { name: "ta", line: 472, h: -5897.17, s: 0.25900, v: 13.6650, a: 0.6222, b: 0.000000000, c: -6385.5, d: -3.9163, alpha0: 0.0000180, k0: 430.00, k1: 6.17, k2: -0.01440, kind: Kind::Plain }),
    (Phase::FeTalc, Rec { name: "fta", line: 476, h: -4798.54, s: 0.35200, v: 14.2250, a: 0.5797, b: 0.000039494, c: -6459.3, d: -3.0881, alpha0: 0.0000180, k0: 430.00, k1: 6.17, k2: -0.01440, kind: Kind::Plain }),
    (Phase::Pyrophyllite, Rec { name: "prl", line: 468, h: -5640.61, s: 0.23900, v: 12.8040, a: 0.7845, b: -0.000042948, c: 1251.0, d: -8.4959, alpha0: 0.0000450, k0: 370.00, k1: 10.00, k2: -0.02710, kind: Kind::Plain }),
    (Phase::Chrysotile, Rec { name: "chr", line: 508, h: -4361.00, s: 0.22130, v: 10.7460, a: 0.6247, b: -0.000020770, c: -1721.8, d: -5.6194, alpha0: 0.0000220, k0: 628.00, k1: 4.00, k2: -0.00640, kind: Kind::Plain }),
    (Phase::Lizardite, Rec { name: "liz", line: 512, h: -4369.19, s: 0.21200, v: 10.6450, a: 0.6147, b: -0.000020770, c: -1721.8, d: -5.6194, alpha0: 0.0000220, k0: 710.00, k1: 3.20, k2: -0.00450, kind: Kind::Plain }),
    (Phase::Antigorite, Rec { name: "atg", line: 528, h: -71404.69, s: 3.62000, v: 175.4800, a: 9.6210, b: -0.000091183, c: -35941.6, d: -83.0342, alpha0: 0.0000280, k0: 631.00, k1: 5.92, k2: -0.00940, kind: Kind::Plain }),
    (Phase::Brucite, Rec { name: "br", line: 724, h: -925.56, s: 0.06320, v: 2.4630, a: 0.1584, b: -0.000004076, c: -1052.3, d: -1.1713, alpha0: 0.0000620, k0: 415.00, k1: 6.45, k2: -0.01550, kind: Kind::Plain }),
    (Phase::AlbiteHigh, Rec { name: "abh", line: 536, h: -3921.48, s: 0.22430, v: 10.1050, a: 0.4520, b: -0.000013364, c: -1275.9, d: -3.9536, alpha0: 0.0000241, k0: 541.00, k1: 5.91, k2: -0.01090, kind: Kind::Plain }),
    (Phase::Coesite, Rec { name: "coe", line: 576, h: -907.00, s: 0.03960, v: 2.0640, a: 0.1078, b: -0.000003279, c: -190.3, d: -1.0416, alpha0: 0.0000123, k0: 979.00, k1: 4.19, k2: -0.00430, kind: Kind::Plain }),
    (Phase::Laumontite, Rec { name: "lmt", line: 616, h: -7262.70, s: 0.46500, v: 20.3700, a: 1.0134, b: -0.000021413, c: -2235.8, d: -8.8067, alpha0: 0.0000137, k0: 860.00, k1: 4.09, k2: -0.00480, kind: Kind::Plain }),
    (Phase::Heulandite, Rec { name: "heu", line: 620, h: -10545.22, s: 0.78300, v: 31.7000, a: 1.5048, b: -0.000033224, c: -2959.3, d: -13.2972, alpha0: 0.0000157, k0: 274.00, k1: 4.00, k2: -0.01460, kind: Kind::Plain }),
    (Phase::Stilbite, Rec { name: "stlb", line: 624, h: -10896.76, s: 0.71000, v: 32.8700, a: 1.5884, b: -0.000032043, c: -3071.6, d: -13.9669, alpha0: 0.0000151, k0: 860.00, k1: 4.09, k2: -0.00480, kind: Kind::Plain }),
    (Phase::Wairakite, Rec { name: "wrk", line: 612, h: -6662.45, s: 0.38000, v: 19.0400, a: 0.8383, b: -0.000021460, c: -2272.0, d: -7.2923, alpha0: 0.0000149, k0: 860.00, k1: 4.09, k2: -0.00480, kind: Kind::Plain }),
    (Phase::Analcite, Rec { name: "anl", line: 628, h: -3307.22, s: 0.23200, v: 9.7400, a: 0.6435, b: -0.000016067, c: 9302.3, d: -9.1796, alpha0: 0.0000276, k0: 400.00, k1: 4.18, k2: -0.01040, kind: Kind::Plain }),
    (Phase::Rutile, Rec { name: "ru", line: 636, h: -944.36, s: 0.05050, v: 1.8820, a: 0.0904, b: 0.000002900, c: 0.0, d: -0.6238, alpha0: 0.0000224, k0: 2220.00, k1: 4.24, k2: -0.00190, kind: Kind::Plain }),
    (Phase::Titanite, Rec { name: "sph", line: 244, h: -2601.66, s: 0.12400, v: 5.5650, a: 0.2279, b: 0.000002924, c: -3539.5, d: -0.8943, alpha0: 0.0000158, k0: 1017.00, k1: 9.85, k2: -0.00970, kind: Kind::Landau { tc: 485.0, smax: 0.00040, vmax: 0.0050 } }),
    (Phase::Corundum, Rec { name: "cor", line: 652, h: -1675.27, s: 0.05090, v: 2.5580, a: 0.1395, b: 0.000005890, c: -2460.6, d: -0.5892, alpha0: 0.0000180, k0: 2540.00, k1: 4.34, k2: -0.00170, kind: Kind::Plain }),
    (Phase::Periclase, Rec { name: "per", line: 640, h: -601.53, s: 0.02650, v: 1.1250, a: 0.0605, b: 0.000000362, c: -535.8, d: -0.2992, alpha0: 0.0000311, k0: 1616.00, k1: 3.95, k2: -0.00240, kind: Kind::Plain }),
    (Phase::Spinel, Rec { name: "sp", line: 700, h: -2301.19, s: 0.08200, v: 3.9780, a: 0.2229, b: 0.000006127, c: -1686.0, d: -1.5510, alpha0: 0.0000193, k0: 1922.00, k1: 4.04, k2: -0.00210, kind: Kind::Sf }),
    (Phase::Hercynite, Rec { name: "herc", line: 704, h: -1953.03, s: 0.11390, v: 4.0750, a: 0.2167, b: 0.000005868, c: -2430.2, d: -1.1783, alpha0: 0.0000206, k0: 1922.00, k1: 4.04, k2: -0.00210, kind: Kind::Sf }),
    (Phase::Diaspore, Rec { name: "dsp", line: 728, h: -999.84, s: 0.03450, v: 1.7860, a: 0.1451, b: 0.000008709, c: 584.4, d: -1.7411, alpha0: 0.0000357, k0: 2280.00, k1: 4.04, k2: -0.00180, kind: Kind::Plain }),
    (Phase::Magnesite, Rec { name: "mag", line: 744, h: -1110.92, s: 0.06550, v: 2.8030, a: 0.1864, b: -0.000003772, c: 0.0, d: -1.8862, alpha0: 0.0000338, k0: 1028.00, k1: 5.41, k2: -0.00530, kind: Kind::Plain }),
    (Phase::Siderite, Rec { name: "sid", line: 748, h: -762.22, s: 0.09330, v: 2.9430, a: 0.1684, b: 0.000000000, c: 0.0, d: -1.4836, alpha0: 0.0000439, k0: 1200.00, k1: 4.07, k2: -0.00340, kind: Kind::Plain }),
    (Phase::Ankerite, Rec { name: "ank", line: 760, h: -1971.41, s: 0.18846, v: 6.6060, a: 0.3410, b: -0.000001161, c: 0.0, d: -3.0548, alpha0: 0.0000346, k0: 914.00, k1: 3.88, k2: -0.00430, kind: Kind::Sf }),
    (Phase::Nepheline, Rec { name: "ne", line: 584, h: -2094.56, s: 0.12440, v: 5.4190, a: 0.2727, b: -0.000012398, c: 0.0, d: -2.7631, alpha0: 0.0000463, k0: 465.00, k1: 4.16, k2: -0.00890, kind: Kind::Landau { tc: 467.0, smax: 0.01000, vmax: 0.0800 } }),
    (Phase::Leucite, Rec { name: "lc", line: 604, h: -3029.27, s: 0.19850, v: 8.8260, a: 0.3698, b: -0.000016332, c: 684.7, d: -3.6831, alpha0: 0.0000185, k0: 450.00, k1: 5.70, k2: -0.01270, kind: Kind::Sf }),
    (Phase::Forsterite, Rec { name: "fo", line: 4, h: -2172.59, s: 0.09510, v: 4.3660, a: 0.2333, b: 0.000001494, c: -603.8, d: -1.8697, alpha0: 0.0000285, k0: 1285.00, k1: 3.84, k2: -0.00300, kind: Kind::Plain }),
    (Phase::Fayalite, Rec { name: "fa", line: 8, h: -1477.72, s: 0.15100, v: 4.6310, a: 0.2011, b: 0.000017330, c: -1960.6, d: -0.9009, alpha0: 0.0000282, k0: 1256.00, k1: 4.68, k2: -0.00370, kind: Kind::Plain }),
    (Phase::Enstatite, Rec { name: "en", line: 256, h: -3090.22, s: 0.13250, v: 6.2620, a: 0.3562, b: -0.000002990, c: -596.9, d: -3.1853, alpha0: 0.0000227, k0: 1059.00, k1: 8.65, k2: -0.00820, kind: Kind::Plain }),
    (Phase::Ferrosilite, Rec { name: "fs", line: 272, h: -2388.71, s: 0.18990, v: 6.5920, a: 0.3987, b: -0.000006579, c: 1290.1, d: -4.0580, alpha0: 0.0000326, k0: 1010.00, k1: 4.08, k2: -0.00400, kind: Kind::Plain }),
    (Phase::Diopside, Rec { name: "di", line: 280, h: -3201.85, s: 0.14290, v: 6.6190, a: 0.3145, b: 0.000000041, c: -2745.9, d: -2.0201, alpha0: 0.0000273, k0: 1192.00, k1: 5.19, k2: -0.00440, kind: Kind::Plain }),
    (Phase::Hedenbergite, Rec { name: "hed", line: 284, h: -2842.06, s: 0.17500, v: 6.7950, a: 0.3402, b: 0.000000812, c: -1047.8, d: -2.6467, alpha0: 0.0000238, k0: 1192.00, k1: 3.97, k2: -0.00330, kind: Kind::Plain }),
    (Phase::Albite, Rec { name: "ab", line: 532, h: -3935.48, s: 0.20740, v: 10.0670, a: 0.4520, b: -0.000013364, c: -1275.9, d: -3.9536, alpha0: 0.0000236, k0: 541.00, k1: 5.91, k2: -0.01090, kind: Kind::Sf }),
    (Phase::Anorthite, Rec { name: "an", line: 548, h: -4232.69, s: 0.20050, v: 10.0790, a: 0.3705, b: 0.000010010, c: -4339.1, d: -1.9606, alpha0: 0.0000141, k0: 860.00, k1: 4.09, k2: -0.00480, kind: Kind::Sf }),
    (Phase::KFeldspar, Rec { name: "mic", line: 540, h: -3975.35, s: 0.21430, v: 10.8710, a: 0.4488, b: -0.000010075, c: -1007.3, d: -3.9731, alpha0: 0.0000166, k0: 583.00, k1: 4.02, k2: -0.00690, kind: Kind::Plain }),
    (Phase::Quartz, Rec { name: "q", line: 564, h: -910.72, s: 0.04143, v: 2.2690, a: 0.0929, b: -0.000000642, c: -714.9, d: -0.7161, alpha0: 0.0000000, k0: 730.00, k1: 6.00, k2: -0.00820, kind: Kind::Landau { tc: 847.0, smax: 0.00495, vmax: 0.1188 } }),
    (Phase::Muscovite, Rec { name: "mu", line: 400, h: -5976.51, s: 0.29200, v: 14.0830, a: 0.7564, b: -0.000019840, c: -2170.0, d: -6.9792, alpha0: 0.0000307, k0: 490.00, k1: 4.15, k2: -0.00850, kind: Kind::Plain }),
    (Phase::Phlogopite, Rec { name: "phl", line: 420, h: -6214.88, s: 0.32600, v: 14.9640, a: 0.7703, b: -0.000036939, c: -2328.9, d: -6.5316, alpha0: 0.0000380, k0: 513.00, k1: 7.33, k2: -0.01430, kind: Kind::Plain }),
    (Phase::Annite, Rec { name: "ann", line: 424, h: -5143.72, s: 0.42000, v: 15.4320, a: 0.8157, b: -0.000034861, c: 19.8, d: -7.4667, alpha0: 0.0000380, k0: 513.00, k1: 7.33, k2: -0.01430, kind: Kind::Plain }),
    (Phase::Tremolite, Rec { name: "tr", line: 328, h: -12304.87, s: 0.55300, v: 27.2700, a: 1.2602, b: 0.000003830, c: -11455.0, d: -8.2376, alpha0: 0.0000261, k0: 762.00, k1: 4.10, k2: -0.00540, kind: Kind::Plain }),
    (Phase::Magnetite, Rec { name: "mt", line: 708, h: -1114.50, s: 0.14690, v: 4.4520, a: 0.2625, b: -0.000007205, c: -1926.2, d: -1.6557, alpha0: 0.0000371, k0: 1857.00, k1: 4.05, k2: -0.00220, kind: Kind::Landau { tc: 848.0, smax: 0.03500, vmax: 0.0000 } }),
    (Phase::Ilmenite, Rec { name: "ilm", line: 684, h: -1230.45, s: 0.10950, v: 3.1690, a: 0.1389, b: 0.000005081, c: -1288.8, d: -0.4637, alpha0: 0.0000240, k0: 1700.00, k1: 8.30, k2: -0.00490, kind: Kind::Landau { tc: 1900.0, smax: 0.01200, vmax: 0.0200 } }),
    (Phase::Hematite, Rec { name: "hem", line: 660, h: -825.61, s: 0.08740, v: 3.0270, a: 0.1639, b: 0.000000000, c: -2257.2, d: -0.6576, alpha0: 0.0000279, k0: 2230.00, k1: 4.04, k2: -0.00180, kind: Kind::Landau { tc: 955.0, smax: 0.01560, vmax: 0.0000 } }),
    (Phase::Goethite, Rec { name: "gth", line: 732, h: -561.77, s: 0.06030, v: 2.0820, a: 0.1393, b: 0.000000147, c: -212.7, d: -1.0778, alpha0: 0.0000435, k0: 2500.00, k1: 4.03, k2: -0.00160, kind: Kind::Plain }),
    (Phase::Kaolinite, Rec { name: "kao", line: 496, h: -4122.00, s: 0.20370, v: 9.9340, a: 0.4367, b: -0.000034295, c: -4055.9, d: -2.6991, alpha0: 0.0000251, k0: 645.00, k1: 4.12, k2: -0.00640, kind: Kind::Plain }),
    (Phase::Calcite, Rec { name: "cc", line: 736, h: -1207.76, s: 0.09250, v: 3.6890, a: 0.1409, b: 0.000005029, c: -950.7, d: -0.8584, alpha0: 0.0000252, k0: 733.00, k1: 4.06, k2: -0.00550, kind: Kind::Landau { tc: 1240.0, smax: 0.01000, vmax: 0.0400 } }),
    (Phase::Aragonite, Rec { name: "arag", line: 740, h: -1207.65, s: 0.08980, v: 3.4150, a: 0.1671, b: 0.000010695, c: 162.0, d: -1.5649, alpha0: 0.0000614, k0: 614.00, k1: 5.87, k2: -0.00960, kind: Kind::Plain }),
    (Phase::Dolomite, Rec { name: "dol", line: 756, h: -2326.22, s: 0.15610, v: 6.4290, a: 0.3589, b: -0.000004905, c: 0.0, d: -3.4562, alpha0: 0.0000328, k0: 943.00, k1: 3.74, k2: -0.00400, kind: Kind::Sf }),
];

/// ds62 `H2O` (line 820): the 1 bar ideal-gas standard state; V = 0, the
/// pressure term is the fluid's RT ln f.
const REC_H2O: Rec = Rec {
    name: "H2O",
    line: 820,
    h: -241.81,
    s: 0.18880,
    v: 0.0000,
    a: 0.0401,
    b: 0.000008656,
    c: 487.5,
    d: -0.2512,
    alpha0: 0.0000000,
    k0: 0.00,
    k1: 0.00,
    k2: 0.00000,
    kind: Kind::Plain,
};

/// ds62 `CO2` (line 824), as `REC_H2O`.
const REC_CO2: Rec = Rec {
    name: "CO2",
    line: 824,
    h: -393.51,
    s: 0.21370,
    v: 0.0000,
    a: 0.0878,
    b: -0.000002644,
    c: 706.4,
    d: -0.9989,
    alpha0: 0.0000000,
    k0: 0.00,
    k1: 0.00,
    k2: 0.00000,
    kind: Kind::Plain,
};

/// The ds62 record of `p`, or `None` for a phase ds62 does not have (opal,
/// smectite, gypsum, apatite, the evaporites, ...) or whose elements the
/// minimisation does not handle (pyrite, halite, anhydrite, ...).
pub fn record(p: Phase) -> Option<&'static Rec> {
    RECS.iter().find(|e| e.0 == p).map(|e| &e.1)
}

/// The phase a ds62 record name is (`"ky"` -> kyanite), if it is one of the
/// end-members here.
pub fn phase_of_ds62(name: &str) -> Option<Phase> {
    RECS.iter().find(|e| e.1.name == name).map(|e| e.0)
}

/// Every phase that has a record here, in `Phase` order.
pub fn phases_with_records() -> Vec<Phase> {
    let mut v: Vec<Phase> = RECS.iter().map(|e| e.0).collect();
    v.sort();
    v
}

// ---------------------------------------------------------------------------
// The Gibbs energy of a solid end-member
// ---------------------------------------------------------------------------

/// G(1 bar, T) of the Cp polynomial, kJ/mol (`DS` section 2).
fn g_poly(r: &Rec, t: f64) -> f64 {
    let (st, s0) = (libm::sqrt(t), libm::sqrt(T0));
    let h = r.h + r.a * (t - T0) + r.b / 2.0 * (t * t - T0 * T0) - r.c * (1.0 / t - 1.0 / T0) + 2.0 * r.d * (st - s0);
    let s = r.s + r.a * libm::log(t / T0) + r.b * (t - T0) - r.c / 2.0 * (1.0 / (t * t) - 1.0 / (T0 * T0))
        - 2.0 * r.d * (1.0 / st - 1.0 / s0);
    h - t * s
}

/// The Tait parameters a, b, c from the bulk modulus and its derivatives
/// (HP2011 eq. 3, `DS` section 3).
fn tait(r: &Rec) -> (f64, f64, f64) {
    let (k0, k1, k2) = (r.k0, r.k1, r.k2);
    let a = (1.0 + k1) / (1.0 + k1 + k0 * k2);
    let b = k1 / k0 - k2 / (1.0 + k1);
    let c = (1.0 + k1 + k0 * k2) / (k1 * k1 + k1 - k0 * k2);
    (a, b, c)
}

/// The Einstein function xi = u^2 e^u / (e^u - 1)^2, u = theta / T (`DS` 3).
fn einstein_xi(theta: f64, t: f64) -> f64 {
    let u = theta / t;
    let e = libm::exp(u);
    u * u * e / ((e - 1.0) * (e - 1.0))
}

/// Thermal pressure, kbar (HP2011 eq. 11, `DS` section 3), with the Einstein
/// temperature theta = 10636 / (S/n + 6.44), S in J/K/mol, n atoms per formula.
fn thermal_pressure(r: &Rec, n_atoms: f64, t: f64) -> f64 {
    let theta = 10636.0 / (r.s * 1000.0 / n_atoms + 6.44);
    let (u, u0) = (theta / t, theta / T0);
    r.alpha0 * r.k0 * theta / einstein_xi(theta, T0) * (1.0 / (libm::exp(u) - 1.0) - 1.0 / (libm::exp(u0) - 1.0))
}

/// G(P,T) - G(1 bar,T) of the Tait equation with thermal pressure (HP2011
/// eq. 13, `DS` section 3), kJ/mol.
fn g_pressure(r: &Rec, n_atoms: f64, p: f64, t: f64) -> f64 {
    if p < 1e-9 {
        return p * r.v;
    }
    let (a, b, c) = tait(r);
    let pth = thermal_pressure(r, n_atoms, t);
    p * r.v * (1.0 - a + a * (libm::pow(1.0 - b * pth, 1.0 - c) - libm::pow(1.0 + b * (p - pth), 1.0 - c)) / (b * (c - 1.0) * p))
}

/// The Landau excess Gibbs energy G_equil - G_alpha (HP98 p. 312, `DS`
/// section 4), kJ/mol. Zero at 298 K and 1 bar by construction. The tricritical
/// Tc rises linearly with P (Tc = Tc0 + Vmax/Smax P); above Tc, Q = 0.
fn g_landau(r: &Rec, tc0: f64, smax: f64, vmax: f64, p: f64, t: f64) -> f64 {
    let tc = if smax > 0.0 { tc0 + vmax / smax * p } else { tc0 };
    let q298_4 = 1.0 - 298.0 / tc0;
    let q298_2 = if q298_4 > 0.0 { libm::sqrt(q298_4) } else { 0.0 };
    let q298_6 = q298_2 * q298_2 * q298_2;
    let h = smax * tc0 * (q298_2 - q298_6 / 3.0);
    let sp = smax * q298_2;
    let v_t = vmax * q298_2 * (1.0 + r.alpha0 * (t - 298.0) - 20.0 * r.alpha0 * (libm::sqrt(t) - libm::sqrt(298.0)));
    let kap = r.k0 * (1.0 - 1.5e-4 * (t - 298.0));
    let int_v = (1.0 / 3.0) * v_t * kap * (libm::pow(1.0 + 4.0 * p / kap, 0.75) - 1.0);
    let q4 = 1.0 - t / tc;
    let dg_land = if q4 > 0.0 {
        let q2 = libm::sqrt(q4);
        smax * ((t - tc) * q2 + (1.0 / 3.0) * tc * q2 * q2 * q2)
    } else {
        0.0
    };
    h - t * sp + int_v + dg_land
}

/// G(P,T) of a solid record with `n_atoms` atoms to the formula, kJ/mol.
fn g_solid(r: &Rec, n_atoms: f64, p: f64, t: f64) -> f64 {
    let mut g = g_poly(r, t) + g_pressure(r, n_atoms, p, t);
    if let Kind::Landau { tc, smax, vmax } = r.kind {
        g += g_landau(r, tc, smax, vmax, p, t);
    }
    g
}

fn atoms(p: Phase) -> f64 {
    formula(p).iter().map(|&(_, n)| n as f64).sum()
}

/// The Gibbs energy of one formula unit of `p` at `p_kbar` kbar and `t_k` K,
/// kJ/mol, from its ds62 record (Cp polynomial, Tait EoS with thermal
/// pressure, Landau term where the record flags one). Panics for a phase with
/// no record (`record(p).is_some()` says which have one).
pub fn g_endmember(p: Phase, p_kbar: f64, t_k: f64) -> f64 {
    let r = record(p).unwrap_or_else(|| panic!("no ds62 record for {p:?}"));
    g_solid(r, atoms(p), p_kbar, t_k)
}

/// `g_endmember` by the record's own name in ds62 (`"ky"`, `"q"`, ...), or
/// `"H2O"` / `"CO2"` for the pure fluids; `None` for a name not here.
pub fn g_by_name(name: &str, p_kbar: f64, t_k: f64) -> Option<f64> {
    match name {
        "H2O" => Some(g_fluid(Fluid::H2O, p_kbar, t_k)),
        "CO2" => Some(g_fluid(Fluid::CO2, p_kbar, t_k)),
        _ => phase_of_ds62(name).map(|p| g_endmember(p, p_kbar, t_k)),
    }
}

// ---------------------------------------------------------------------------
// The pure fluids
// ---------------------------------------------------------------------------

/// A pure fluid end-member.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub enum Fluid {
    H2O,
    CO2,
}

/// Pressures of the HP98 Table 2 rows, kbar: 0.5 to 10 in steps of 0.5.
const FL_NP: usize = 20;
/// Temperatures of its columns, degrees C: 200 to 1000 in steps of 100.
const FL_NT: usize = 9;
const FL_P0: f64 = 0.5;
const FL_DP: f64 = 0.5;
const FL_T0_C: f64 = 200.0;
const FL_DT: f64 = 100.0;
/// 0 C in K (the table is in degrees C).
const KELVIN_AT_0C: f64 = 273.15;

/// HP98 Table 2 (printed p. 313; `raw-S/hp1998.txt` lines 517-538): RT ln f of
/// H2O, kJ/mol, rows P = 0.5 .. 10 kbar, columns T = 200 .. 1000 C.

static RT_LN_F_H2O: [[f64; 9]; 20] = [
    [11.48, 20.93, 30.10, 37.36, 43.35, 49.04, 54.57, 60.02, 65.40], // 0.5 kbar, line 517
    [12.48, 22.06, 31.44, 39.52, 46.83, 53.60, 60.06, 66.34, 72.50], // 1.0 kbar, line 518
    [13.45, 23.14, 32.66, 41.03, 48.84, 56.20, 63.23, 70.04, 76.69], // 1.5 kbar, line 519
    [14.40, 24.18, 33.81, 42.38, 50.46, 58.17, 65.57, 72.75, 79.75], // 2.0 kbar, line 521
    [15.34, 25.20, 34.92, 43.64, 51.92, 59.86, 67.53, 74.98, 82.25], // 2.5 kbar, line 522
    [16.26, 26.19, 35.99, 44.83, 53.26, 61.39, 69.26, 76.91, 84.40], // 3.0 kbar, line 523
    [17.17, 27.16, 37.03, 45.97, 54.53, 62.80, 70.83, 78.65, 86.31], // 3.5 kbar, line 524
    [18.06, 28.11, 38.04, 47.07, 55.73, 64.12, 72.29, 80.26, 88.06], // 4.0 kbar, line 526
    [18.93, 29.03, 39.02, 48.13, 56.89, 65.39, 73.66, 81.76, 89.69], // 4.5 kbar, line 527
    [19.80, 29.95, 39.99, 49.17, 58.01, 66.60, 74.98, 83.17, 91.22], // 5.0 kbar, line 528
    [20.66, 30.85, 40.93, 50.18, 59.09, 67.77, 76.23, 84.53, 92.67], // 5.5 kbar, line 529
    [21.50, 31.74, 41.87, 51.17, 60.15, 68.90, 77.45, 85.82, 94.05], // 6.0 kbar, line 530
    [22.34, 32.61, 42.78, 52.15, 61.19, 70.00, 78.62, 87.08, 95.38], // 6.5 kbar, line 531
    [23.17, 33.48, 43.69, 53.10, 62.20, 71.08, 79.77, 88.29, 96.67], // 7.0 kbar, line 532
    [23.99, 34.34, 44.58, 54.05, 63.20, 72.13, 80.88, 89.47, 97.91], // 7.5 kbar, line 533
    [24.80, 35.19, 45.47, 54.97, 64.18, 73.16, 81.97, 90.62, 99.12], // 8.0 kbar, line 534
    [25.61, 36.03, 46.34, 55.89, 65.14, 74.17, 83.03, 91.74, 100.30], // 8.5 kbar, line 535
    [26.41, 36.86, 47.20, 56.79, 66.09, 75.17, 84.08, 92.83, 101.45], // 9.0 kbar, line 536
    [27.20, 37.68, 48.06, 57.69, 67.02, 76.15, 85.10, 93.91, 102.58], // 9.5 kbar, line 537
    [27.99, 38.50, 48.90, 58.57, 67.94, 77.11, 86.11, 94.97, 103.68], // 10.0 kbar, line 538
];

/// HP98 Table 2 (`raw-S/hp1998.txt` lines 546-565): RT ln f of CO2, kJ/mol, same grid.
static RT_LN_F_CO2: [[f64; 9]; 20] = [
    [23.33, 29.27, 34.97, 40.52, 45.99, 51.40, 56.77, 62.11, 67.42], // 0.5 kbar, line 546
    [26.51, 33.19, 39.64, 45.94, 52.14, 58.27, 64.34, 70.37, 76.37], // 1.0 kbar, line 547
    [29.07, 36.13, 42.99, 49.72, 56.35, 62.90, 69.39, 75.84, 82.25], // 1.5 kbar, line 548
    [31.37, 38.69, 45.83, 52.85, 59.77, 66.62, 73.41, 80.16, 86.87], // 2.0 kbar, line 549
    [33.52, 41.04, 48.39, 55.63, 62.77, 69.85, 76.87, 83.86, 90.80], // 2.5 kbar, line 550
    [35.58, 43.26, 50.78, 58.18, 65.51, 72.77, 79.98, 87.15, 94.29], // 3.0 kbar, line 551
    [37.57, 45.38, 53.04, 60.59, 68.06, 75.48, 82.85, 90.18, 97.48], // 3.5 kbar, line 552
    [39.51, 47.43, 55.21, 62.88, 70.49, 78.04, 85.54, 93.00, 100.44], // 4.0 kbar, line 553
    [41.41, 49.43, 57.31, 65.09, 72.81, 80.47, 88.09, 95.68, 103.23], // 4.5 kbar, line 554
    [43.27, 51.38, 59.35, 67.23, 75.05, 82.81, 90.54, 98.23, 105.89], // 5.0 kbar, line 555
    [45.07, 53.26, 61.31, 69.28, 77.19, 85.04, 92.86, 100.65, 108.41], // 5.5 kbar, line 556
    [46.81, 55.07, 63.21, 71.25, 79.24, 87.18, 95.08, 102.96, 110.81], // 6.0 kbar, line 557
    [48.52, 56.85, 65.05, 73.17, 81.23, 89.25, 97.23, 105.19, 113.12], // 6.5 kbar, line 558
    [50.18, 58.58, 66.85, 75.03, 83.16, 91.25, 99.31, 107.34, 115.35], // 7.0 kbar, line 559
    [51.83, 60.28, 68.61, 76.86, 85.05, 93.21, 101.33, 109.43, 117.51], // 7.5 kbar, line 560
    [53.44, 61.95, 70.34, 78.64, 86.90, 95.12, 103.30, 111.47, 119.61], // 8.0 kbar, line 561
    [55.03, 63.59, 72.03, 80.40, 88.71, 96.99, 105.23, 113.46, 121.66], // 8.5 kbar, line 562
    [56.61, 65.22, 73.71, 82.12, 90.49, 98.82, 107.12, 115.40, 123.67], // 9.0 kbar, line 563
    [58.16, 66.82, 75.36, 83.82, 92.24, 100.62, 108.97, 117.31, 125.63], // 9.5 kbar, line 564
    [59.70, 68.40, 76.98, 85.50, 93.96, 102.39, 110.80, 119.18, 127.55], // 10.0 kbar, line 565
];

/// Four-point Lagrange interpolation through `ys` at the equally spaced nodes
/// `x0 + k dx`, k = 0..3, at `x`.
fn lagrange4(x0: f64, dx: f64, ys: [f64; 4], x: f64) -> f64 {
    let s = (x - x0) / dx;
    let mut sum = 0.0;
    for k in 0..4 {
        let mut w = 1.0;
        for m in 0..4 {
            if m != k {
                w *= (s - m as f64) / (k as f64 - m as f64);
            }
        }
        sum += w * ys[k];
    }
    sum
}

/// One table row at `t_k`: cubic Lagrange inside 200-1000 C; outside, the end
/// interval's slope carried on linearly. judgment: RT ln f is nearly linear in
/// T (it is RT ln P for an ideal gas), so a linear tail is the plain choice
/// where no table exists.
fn row_at(row: &[f64; FL_NT], t_k: f64) -> f64 {
    let tc = t_k - KELVIN_AT_0C;
    let t_lo = FL_T0_C;
    let t_hi = FL_T0_C + FL_DT * (FL_NT - 1) as f64;
    if tc <= t_lo {
        return row[0] + (tc - t_lo) * (row[1] - row[0]) / FL_DT;
    }
    if tc >= t_hi {
        return row[FL_NT - 1] + (tc - t_hi) * (row[FL_NT - 1] - row[FL_NT - 2]) / FL_DT;
    }
    let i = (((tc - t_lo) / FL_DT) as usize).min(FL_NT - 2);
    let w = if i == 0 { 0 } else { (i - 1).min(FL_NT - 4) };
    lagrange4(t_lo + FL_DT * w as f64, FL_DT, [row[w], row[w + 1], row[w + 2], row[w + 3]], tc)
}

/// RT ln f inside the table's pressure range (0.5 to 10 kbar).
fn rt_ln_f_in(tab: &[[f64; FL_NT]; FL_NP], p: f64, t_k: f64) -> f64 {
    let i = (((p - FL_P0) / FL_DP) as usize).min(FL_NP - 2);
    let w = if i == 0 { 0 } else { (i - 1).min(FL_NP - 4) };
    let ys = [row_at(&tab[w], t_k), row_at(&tab[w + 1], t_k), row_at(&tab[w + 2], t_k), row_at(&tab[w + 3], t_k)];
    lagrange4(FL_P0 + FL_DP * w as f64, FL_DP, ys, p)
}

/// RT ln f of a pure fluid, kJ/mol: the pressure term of its Gibbs energy
/// above the 1 bar ideal-gas standard state of the ds62 record (HP98 Table 2,
/// from the CORK equations).
///
/// judgment, outside the table (the table ends at 0.5 and 10 kbar):
/// - below 0.5 kbar the fugacity coefficient is kept at its 0.5 kbar value, so
///   RT ln f falls as RT ln P (an ideal gas's shape); poor for liquid-like
///   water under about 370 C, which no metamorphic pressure of interest here
///   reaches;
/// - above 10 kbar the molar volume V = d(RT ln f)/dP is carried on as
///   V10 (P/10)^-m, with m taken from the table's last two 1 kbar intervals at
///   the same T (kept within 0 to 0.9), and integrated.
pub fn rt_ln_f(f: Fluid, p_kbar: f64, t_k: f64) -> f64 {
    let tab = match f {
        Fluid::H2O => &RT_LN_F_H2O,
        Fluid::CO2 => &RT_LN_F_CO2,
    };
    let p_hi = FL_P0 + FL_DP * (FL_NP - 1) as f64;
    if p_kbar < FL_P0 {
        let p = p_kbar.max(1e-6);
        return rt_ln_f_in(tab, FL_P0, t_k) + R_KJ * t_k * libm::log(p / FL_P0);
    }
    if p_kbar <= p_hi {
        return rt_ln_f_in(tab, p_kbar, t_k);
    }
    let f10 = rt_ln_f_in(tab, p_hi, t_k);
    let v_a = (f10 - rt_ln_f_in(tab, p_hi - 0.5, t_k)) / 0.5; // V at 9.75
    let v_b = (rt_ln_f_in(tab, p_hi - 1.0, t_k) - rt_ln_f_in(tab, p_hi - 1.5, t_k)) / 0.5; // V at 8.75
    let m = if v_a > 0.0 && v_b > 0.0 {
        (libm::log(v_b / v_a) / libm::log(9.75 / 8.75)).clamp(0.0, 0.9)
    } else {
        0.0
    };
    let v10 = v_a * libm::pow(9.75 / p_hi, -m);
    f10 + v10 * p_hi / (1.0 - m) * (libm::pow(p_kbar / p_hi, 1.0 - m) - 1.0)
}

/// G of a pure fluid, kJ/mol: the 1 bar ideal-gas record G(T) + RT ln f.
pub fn g_fluid(f: Fluid, p_kbar: f64, t_k: f64) -> f64 {
    let r = match f {
        Fluid::H2O => &REC_H2O,
        Fluid::CO2 => &REC_CO2,
    };
    g_poly(r, t_k) + rt_ln_f(f, p_kbar, t_k)
}

// ---------------------------------------------------------------------------
// Components and reactions
// ---------------------------------------------------------------------------

/// A component the minimisation can place: a solid end-member or a pure fluid.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub enum Comp {
    Solid(Phase),
    Fluid(Fluid),
}

pub const H2O: Comp = Comp::Fluid(Fluid::H2O);
pub const CO2: Comp = Comp::Fluid(Fluid::CO2);

/// Whole element counts of one formula unit, in `El` order.
pub fn formula_of(c: Comp) -> Vec<(El, u32)> {
    match c {
        Comp::Solid(p) => formula(p).to_vec(),
        Comp::Fluid(Fluid::H2O) => vec![(El::H, 2), (El::O, 1)],
        Comp::Fluid(Fluid::CO2) => vec![(El::C, 1), (El::O, 2)],
    }
}

/// G of one formula unit of `c`, or `None` for a solid with no record.
pub fn g_comp(c: Comp, p_kbar: f64, t_k: f64) -> Option<f64> {
    match c {
        Comp::Solid(p) => record(p).map(|_| g_endmember(p, p_kbar, t_k)),
        Comp::Fluid(f) => Some(g_fluid(f, p_kbar, t_k)),
    }
}

/// A reaction: whole coefficients, negative for what is consumed.
pub type Rxn<'a> = &'a [(Comp, i32)];

/// Whether the reaction conserves every element.
pub fn rxn_balanced(r: Rxn) -> bool {
    let mut sum = [0i64; N_EL];
    for &(c, nu) in r {
        for (e, n) in formula_of(c) {
            sum[e as usize] += nu as i64 * n as i64;
        }
    }
    sum.iter().all(|&x| x == 0)
}

/// Delta G of the reaction (products minus reactants), kJ; `None` if a solid
/// has no record.
pub fn delta_g(r: Rxn, p_kbar: f64, t_k: f64) -> Option<f64> {
    let mut sum = 0.0;
    for &(c, nu) in r {
        sum += nu as f64 * g_comp(c, p_kbar, t_k)?;
    }
    Some(sum)
}

/// Bisection steps: 100 halvings leave no interval a double can resolve.
const BISECT: usize = 100;

fn bisect(mut lo: f64, mut hi: f64, f: impl Fn(f64) -> Option<f64>) -> Option<f64> {
    let (mut flo, fhi) = (f(lo)?, f(hi)?);
    if flo == 0.0 {
        return Some(lo);
    }
    if fhi == 0.0 {
        return Some(hi);
    }
    if flo.signum() == fhi.signum() {
        return None;
    }
    for _ in 0..BISECT {
        let mid = 0.5 * (lo + hi);
        let fm = f(mid)?;
        if fm == 0.0 {
            return Some(mid);
        }
        if fm.signum() == flo.signum() {
            lo = mid;
            flo = fm;
        } else {
            hi = mid;
        }
    }
    Some(0.5 * (lo + hi))
}

/// The pressure (kbar) in `[p_lo, p_hi]` at which the reaction is at
/// equilibrium (Delta G = 0) at `t_k`, by bisection (a fixed 100 halvings);
/// `None` if Delta G has the same sign at both ends.
pub fn reaction_boundary(r: Rxn, t_k: f64, p_lo: f64, p_hi: f64) -> Option<f64> {
    bisect(p_lo, p_hi, |p| delta_g(r, p, t_k))
}

/// The temperature (K) in `[t_lo, t_hi]` at which the reaction is at
/// equilibrium at `p_kbar`, by bisection; `None` if Delta G has the same sign
/// at both ends.
pub fn reaction_boundary_t(r: Rxn, p_kbar: f64, t_lo: f64, t_hi: f64) -> Option<f64> {
    bisect(t_lo, t_hi, |t| delta_g(r, p_kbar, t))
}

/// The invariant point (T K, P kbar) where reaction `b` also holds along the
/// boundary of reaction `a`: `a`'s pressure at T is found in `[0, p_max]`,
/// then T is bisected in `[t_lo, t_hi]` for Delta G_b = 0 on that curve.
pub fn invariant_point(a: Rxn, b: Rxn, t_lo: f64, t_hi: f64, p_max: f64) -> Option<(f64, f64)> {
    let on_a = |t: f64| reaction_boundary(a, t, 0.0, p_max);
    let t = bisect(t_lo, t_hi, |t| delta_g(b, on_a(t)?, t))?;
    Some((t, on_a(t)?))
}

// ---------------------------------------------------------------------------
// The linear program
// ---------------------------------------------------------------------------

/// What can go wrong.
#[derive(Clone, Debug, PartialEq)]
pub enum ThermoError {
    Layer(LayerError),
    /// P or T not a finite number in range (P >= 0, T > 0).
    Conditions,
    /// A component with no ds62 record was offered.
    NoRecord(Comp),
    /// The bulk holds an element the minimisation does not handle.
    Unhandled(El),
    /// A negative bulk mole count.
    NegativeBulk(El),
    /// No non-negative combination of the candidates makes the bulk.
    Infeasible,
    /// The simplex did not finish in its pivot limit.
    NoConvergence,
    /// Internal: the element book changed (never, by construction).
    BookBroken,
}

impl From<LayerError> for ThermoError {
    fn from(e: LayerError) -> Self {
        ThermoError::Layer(e)
    }
}

impl std::fmt::Display for ThermoError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            ThermoError::Layer(e) => write!(f, "{e}"),
            ThermoError::Conditions => write!(f, "pressure or temperature out of range"),
            ThermoError::NoRecord(c) => write!(f, "no ds62 record for {c:?}"),
            ThermoError::Unhandled(e) => write!(f, "{e:?} is not an element the minimisation handles"),
            ThermoError::NegativeBulk(e) => write!(f, "negative bulk moles of {e:?}"),
            ThermoError::Infeasible => write!(f, "no assemblage of the candidates makes this bulk"),
            ThermoError::NoConvergence => write!(f, "simplex pivot limit reached"),
            ThermoError::BookBroken => write!(f, "the element book changed"),
        }
    }
}

impl std::error::Error for ThermoError {}

/// The elements the minimisation handles: the system NCKFMASHTO of the
/// metabasite and metapelite datasets, plus C for the carbonates and CO2.
pub const HANDLED: [El; 11] = [El::H, El::C, El::O, El::Na, El::Mg, El::Al, El::Si, El::K, El::Ca, El::Ti, El::Fe];

pub fn handled(e: El) -> bool {
    HANDLED.contains(&e)
}

/// Every component that can be placed: each phase with a record, H2O, CO2.
pub fn all_candidates() -> Vec<Comp> {
    let mut v: Vec<Comp> = phases_with_records().into_iter().map(Comp::Solid).collect();
    v.push(H2O);
    v.push(CO2);
    v
}

/// The minimum-Gibbs-energy assemblage.
#[derive(Clone, Debug)]
pub struct Solution {
    /// Moles of each component present (the vertex), in candidate order.
    pub amounts: Vec<(Comp, f64)>,
    /// Total Gibbs energy of the assemblage, kJ.
    pub g_total_kj: f64,
    /// Element chemical potentials (the LP duals), kJ/mol, by `El as usize`;
    /// 0 for an element with no bulk.
    pub mu: [f64; N_EL],
    /// Optimality certificate: the largest amount by which a candidate's
    /// Gibbs energy falls below what the element potentials say its elements
    /// are worth, kJ per formula unit. Zero (to rounding) means no other
    /// assemblage has a lower Gibbs energy (LP duality).
    pub dual_violation: f64,
    /// Largest |sum A x - b| over the elements, as a fraction of the biggest
    /// bulk element (`b` is the bulk less `unplaced`).
    pub primal_residual: f64,
    /// Whole moles of each element the redox reconciliation set aside before
    /// the solve (`redox_reconcile`): iron without its oxygen (a bulk too
    /// short of oxygen for its iron to be all FeO) or oxygen the iron cannot
    /// take up (a bulk past all-ferric). All zero for a bulk whose oxygen the
    /// phases can match. `amounts` makes the bulk less this; the caller owes
    /// these moles to the glass (`to_whole_moles` leaves them in its residual,
    /// so the book stays whole).
    pub unplaced: [i64; N_EL],
}

impl Solution {
    pub fn moles(&self, c: Comp) -> f64 {
        self.amounts.iter().find(|e| e.0 == c).map_or(0.0, |e| e.1)
    }
}

/// Simplex tolerances (judgments): a reduced cost below -1e-7 kJ is an
/// improving column; a pivot entry must exceed 1e-9; ratios within 1e-12 tie
/// (broken by the lowest basic variable); a feasibility sum under 1e-9 of the
/// largest bulk element is feasible.
const EPS_COST: f64 = 1e-7;
const EPS_PIVOT: f64 = 1e-9;
const EPS_RATIO: f64 = 1e-12;
const EPS_FEAS: f64 = 1e-9;
const MAX_PIVOTS: usize = 50_000;

struct Tab {
    /// m rows, each nc + 1 wide (the last is the right-hand side).
    t: Vec<Vec<f64>>,
    /// Reduced costs, then minus the objective in the last cell.
    obj: Vec<f64>,
    basis: Vec<usize>,
    nc: usize,
}

impl Tab {
    fn pivot(&mut self, r: usize, c: usize) {
        let pv = self.t[r][c];
        for k in 0..=self.nc {
            self.t[r][k] /= pv;
        }
        let prow = self.t[r].clone();
        for i in 0..self.t.len() {
            if i != r {
                let f = self.t[i][c];
                if f != 0.0 {
                    for k in 0..=self.nc {
                        self.t[i][k] -= f * prow[k];
                    }
                    self.t[i][c] = 0.0;
                }
            }
        }
        let f = self.obj[c];
        if f != 0.0 {
            for k in 0..=self.nc {
                self.obj[k] -= f * prow[k];
            }
            self.obj[c] = 0.0;
        }
        self.basis[r] = c;
    }

    /// Bland's rule over the columns `< allowed`.
    fn run(&mut self, allowed: usize) -> Result<(), ThermoError> {
        for _ in 0..MAX_PIVOTS {
            let Some(c) = (0..allowed).find(|&j| self.obj[j] < -EPS_COST) else {
                return Ok(());
            };
            let mut best: Option<(usize, f64)> = None;
            for i in 0..self.t.len() {
                let a = self.t[i][c];
                if a > EPS_PIVOT {
                    let ratio = self.t[i][self.nc] / a;
                    best = match best {
                        None => Some((i, ratio)),
                        Some((bi, br)) => {
                            if ratio < br - EPS_RATIO || ((ratio - br).abs() <= EPS_RATIO && self.basis[i] < self.basis[bi]) {
                                Some((i, ratio))
                            } else {
                                Some((bi, br))
                            }
                        }
                    };
                }
            }
            let Some((r, _)) = best else {
                // An improving column that nothing bounds: cannot happen with
                // non-negative columns and a bounded bulk.
                return Err(ThermoError::NoConvergence);
            };
            self.pivot(r, c);
        }
        Err(ThermoError::NoConvergence)
    }
}

/// Solve the square system `a x = rhs` by Gaussian elimination with partial
/// pivoting (the largest entry, the lowest row on ties). `None` if singular.
fn solve_dense(mut a: Vec<Vec<f64>>, mut rhs: Vec<f64>) -> Option<Vec<f64>> {
    let n = rhs.len();
    for col in 0..n {
        let mut piv = col;
        for i in col + 1..n {
            if a[i][col].abs() > a[piv][col].abs() {
                piv = i;
            }
        }
        if a[piv][col].abs() < 1e-12 {
            return None;
        }
        a.swap(col, piv);
        rhs.swap(col, piv);
        for i in col + 1..n {
            let f = a[i][col] / a[col][col];
            if f != 0.0 {
                for k in col..n {
                    a[i][k] -= f * a[col][k];
                }
                rhs[i] -= f * rhs[col];
            }
        }
    }
    let mut x = vec![0.0; n];
    for i in (0..n).rev() {
        let mut s = rhs[i];
        for k in i + 1..n {
            s -= a[i][k] * x[k];
        }
        x[i] = s / a[i][i];
    }
    Some(x)
}

/// The element counts of a component's formula unit as an array.
fn counts(c: Comp) -> [i64; N_EL] {
    let mut a = [0i64; N_EL];
    for (e, n) in formula_of(c) {
        a[e as usize] = n as i64;
    }
    a
}

/// Oxygen of the plain oxide of one mole of `e`, in halves of a mole: H2O
/// (1), Na2O and K2O (1), MgO, CaO and FeO (2), Al2O3 (3), CO2, SiO2 and TiO2
/// (4). Every candidate holds at least this much oxygen for each of its
/// elements (a test checks all of them), whatever else it is.
fn oxide_o_halves(e: El) -> i64 {
    match e {
        El::H | El::Na | El::K => 1,
        El::Mg | El::Ca | El::Fe => 2,
        El::Al => 3,
        El::C | El::Si | El::Ti => 4,
        _ => 0,
    }
}

/// Settle the oxygen a bulk cannot place, exactly and before the simplex:
/// returns (the bulk to solve, what was set aside), both whole moles by
/// `El as usize`; the two add up to `bulk`.
///
/// With `d` the bulk's oxygen less the oxygen of its elements' plain oxides
/// (`oxide_o_halves`), every end-member has `d >= 0` and only ferric iron has
/// `d > 0`, at most half a mole per Fe. So the phases can make the bulk's
/// oxygen only if `0 <= d <= Fe/2`; outside that no assemblage exists,
/// whatever the (P, T), and the simplex would only say `Infeasible`. Oxygen
/// is the one element whose count the others do not fix, and a count built
/// from whole-mole oxides is off by the rounding of the others (each cation
/// count is within half a mole, moving the oxygen it needs by `v/2`, and the
/// oxygen's own is within half a mole), so these two edges are where the
/// rounding lands.
/// - `d < 0` (too little oxygen): the bulk has iron with no oxygen to be FeO.
///   Whole moles of Fe, `ceil(-d)` of them, are set aside as the reduced end
///   of the one redox couple the system has (iron metal, which is not among
///   the candidates: as one it would turn every all-ferrous bulk below the
///   fayalite = Fe + quartz + magnetite curve into a metal-bearing rock): the
///   glass keeps them.
/// - `d > Fe/2` (more oxygen than all-ferric iron holds): whole moles of O,
///   the least that brings `d` to `Fe/2`, are set aside (free oxygen, which
///   the layer keeps in its glass).
///
/// judgment: only up to the rounding the counts can carry, the largest oxygen
/// error rounding of the present elements can make, `ceil((1 + sum v)/2)`
/// moles (`v` the element's oxide oxygen per mole). More than that is
/// chemistry (a reduced or over-oxidised bulk), not rounding, and the bulk is
/// left as it is (`Infeasible` follows). The same goes for a deficit with not
/// enough Fe to take it. Nothing is dropped: what is set aside goes back to
/// the layer as glass (`metamorphose`), and `Solution::unplaced` says how
/// much. A bulk the phases can already match is returned untouched.
pub fn redox_reconcile(bulk: &[i64; N_EL]) -> ([i64; N_EL], [i64; N_EL]) {
    let (o, fe) = (El::O as usize, El::Fe as usize);
    let mut need_h = 0i128;
    let mut sum_h = 0i128;
    for i in 0..N_EL {
        let h = oxide_o_halves(ELS[i]) as i128;
        need_h += h * bulk[i] as i128;
        if bulk[i] > 0 {
            sum_h += h;
        }
    }
    // The most the rounding of the counts can have moved the oxygen, moles.
    let allowance = (2 + sum_h + 3) / 4;
    let mut d_h = 2 * bulk[o] as i128 - need_h;
    let mut eff = *bulk;
    let mut set_aside = [0i64; N_EL];
    let mut spent = 0i128;
    if d_h < 0 {
        let k = (-d_h + 1) / 2;
        if k > eff[fe] as i128 || k > allowance {
            return (*bulk, set_aside);
        }
        eff[fe] -= k as i64;
        set_aside[fe] = k as i64;
        d_h += 2 * k;
        spent += k;
    }
    let ceiling = eff[fe] as i128;
    if d_h > ceiling {
        let k = (d_h - ceiling + 1) / 2;
        if spent + k > allowance || k > eff[o] as i128 {
            return (*bulk, [0; N_EL]);
        }
        eff[o] -= k as i64;
        set_aside[o] = k as i64;
    }
    (eff, set_aside)
}

/// Minimise the total Gibbs energy of the `candidates` at `p_kbar` and `t_k`
/// subject to making exactly `bulk` (whole moles of each element, by
/// `El as usize`; only the `HANDLED` elements may be non-zero), less the few
/// moles of iron or oxygen `redox_reconcile` sets aside (`Solution::unplaced`).
///
/// Candidates holding an element the bulk has none of are dropped (they could
/// only be present at zero). The bulk is divided by its largest element before
/// the simplex so the tableau is O(1).
pub fn gibbs_minimise(bulk: &[i64; N_EL], candidates: &[Comp], p_kbar: f64, t_k: f64) -> Result<Solution, ThermoError> {
    if !(p_kbar.is_finite() && p_kbar >= 0.0 && t_k.is_finite() && t_k > 0.0) {
        return Err(ThermoError::Conditions);
    }
    for (i, &b) in bulk.iter().enumerate() {
        if b < 0 {
            return Err(ThermoError::NegativeBulk(ELS[i]));
        }
        if b > 0 && !handled(ELS[i]) {
            return Err(ThermoError::Unhandled(ELS[i]));
        }
    }
    let (eff, unplaced) = redox_reconcile(bulk);
    let bulk = &eff;
    let rows: Vec<usize> = (0..N_EL).filter(|&i| bulk[i] > 0).collect();
    let mut sol = Solution { amounts: Vec::new(), g_total_kj: 0.0, mu: [0.0; N_EL], dual_violation: 0.0, primal_residual: 0.0, unplaced };
    if rows.is_empty() {
        return Ok(sol);
    }
    // Columns: the candidates whose elements are all in the bulk.
    let mut cols: Vec<(Comp, f64, [i64; N_EL])> = Vec::new();
    for &c in candidates {
        let a = counts(c);
        if (0..N_EL).any(|i| a[i] > 0 && bulk[i] == 0) {
            continue;
        }
        let g = g_comp(c, p_kbar, t_k).ok_or(ThermoError::NoRecord(c))?;
        cols.push((c, g, a));
    }
    let (m, n) = (rows.len(), cols.len());
    let scale = bulk.iter().copied().max().unwrap_or(1) as f64;
    let b: Vec<f64> = rows.iter().map(|&i| bulk[i] as f64 / scale).collect();
    // Phase I: artificial variables n..n+m, minimise their sum.
    let nc = n + m;
    let mut tab = Tab { t: vec![vec![0.0; nc + 1]; m], obj: vec![0.0; nc + 1], basis: (0..m).map(|i| n + i).collect(), nc };
    for i in 0..m {
        for j in 0..n {
            tab.t[i][j] = cols[j].2[rows[i]] as f64;
        }
        tab.t[i][n + i] = 1.0;
        tab.t[i][nc] = b[i];
    }
    for j in 0..n {
        tab.obj[j] = -(0..m).map(|i| tab.t[i][j]).sum::<f64>();
    }
    tab.obj[nc] = -b.iter().sum::<f64>();
    tab.run(n)?;
    let infeas: f64 = (0..m).filter(|&i| tab.basis[i] >= n).map(|i| tab.t[i][nc]).sum();
    if infeas > EPS_FEAS {
        return Err(ThermoError::Infeasible);
    }
    // Drive artificials still in the basis (at zero) out; a row with none to
    // pivot on is a combination of the others (redundant).
    let mut redundant = vec![false; m];
    for i in 0..m {
        if tab.basis[i] >= n {
            let basic: Vec<usize> = tab.basis.clone();
            match (0..n).find(|&j| tab.t[i][j].abs() > 1e-8 && !basic.contains(&j)) {
                Some(j) => {
                    tab.t[i][nc] = 0.0;
                    tab.pivot(i, j);
                }
                None => redundant[i] = true,
            }
        }
    }
    // Phase II: the Gibbs energies as costs (artificials cost 0 and may not enter).
    let cost = |j: usize| if j < n { cols[j].1 } else { 0.0 };
    for j in 0..=nc {
        let mut d = if j < nc { cost(j) } else { 0.0 };
        for i in 0..m {
            if !redundant[i] {
                d -= cost(tab.basis[i]) * tab.t[i][j];
            }
        }
        tab.obj[j] = d;
    }
    for i in 0..m {
        if redundant[i] {
            // Pin the redundant row's artificial: nothing in the row can leave.
            for j in 0..n {
                tab.t[i][j] = 0.0;
            }
        }
    }
    tab.run(n)?;
    // Re-solve the final basis from the original matrix.
    let live: Vec<usize> = (0..m).filter(|&i| !redundant[i]).collect();
    let bcols: Vec<usize> = live.iter().map(|&i| tab.basis[i]).collect();
    if bcols.iter().any(|&j| j >= n) {
        return Err(ThermoError::NoConvergence);
    }
    let amat: Vec<Vec<f64>> = live.iter().map(|&i| bcols.iter().map(|&j| cols[j].2[rows[i]] as f64).collect()).collect();
    let rhs: Vec<f64> = live.iter().map(|&i| b[i]).collect();
    let x = solve_dense(amat.clone(), rhs).ok_or(ThermoError::NoConvergence)?;
    let at: Vec<Vec<f64>> = (0..live.len()).map(|r| (0..live.len()).map(|c| amat[c][r]).collect()).collect();
    let gb: Vec<f64> = bcols.iter().map(|&j| cols[j].1).collect();
    let mu = solve_dense(at, gb).ok_or(ThermoError::NoConvergence)?;
    let mut mu_full = [0.0f64; N_EL];
    for (k, &i) in live.iter().enumerate() {
        mu_full[rows[i]] = mu[k];
    }
    if x.iter().any(|&v| v < -1e-9) {
        return Err(ThermoError::NoConvergence);
    }
    let mut viol = 0.0f64;
    for (_, g, a) in &cols {
        let worth: f64 = (0..N_EL).map(|i| mu_full[i] * a[i] as f64).sum();
        viol = viol.max(worth - g);
    }
    let mut resid = 0.0f64;
    for &i in &rows {
        let have: f64 = bcols.iter().zip(&x).map(|(&j, &v)| v * cols[j].2[i] as f64).sum();
        resid = resid.max((have - bulk[i] as f64 / scale).abs());
    }
    let mut order: Vec<(usize, f64)> = bcols.iter().copied().zip(x.iter().map(|&v| v.max(0.0))).filter(|e| e.1 > 0.0).collect();
    order.sort_by_key(|e| e.0);
    for (j, v) in order {
        sol.amounts.push((cols[j].0, v * scale));
        sol.g_total_kj += v * scale * cols[j].1;
    }
    sol.mu = mu_full;
    sol.dual_violation = viol.max(0.0);
    sol.primal_residual = resid;
    Ok(sol)
}

/// The whole-mole form of a solution.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Whole {
    pub amounts: Vec<(Comp, i64)>,
    /// What the floors leave of each element: `bulk - sum n A`, never negative.
    pub residual: [i64; N_EL],
}

/// Round a solution down to whole moles so that no element is over-used:
/// each amount is floored (after adding 1e-9 of itself, so that an amount the
/// solve left a hair under a whole number is that number), then, if that left
/// an element negative, moles are given back from the largest holder of that
/// element until none is. The residual is `bulk - sum n A`, element by
/// element. What the solve set aside (`Solution::unplaced`) is never used: it
/// is in the residual, whole.
pub fn to_whole_moles(sol: &Solution, bulk: &[i64; N_EL]) -> Whole {
    let mut n: Vec<(Comp, i64)> = sol.amounts.iter().map(|&(c, x)| (c, libm::floor(x + 1e-9 * x.max(1.0)) as i64)).collect();
    let residual_of = |base: &[i64; N_EL], n: &[(Comp, i64)]| {
        let mut r = *base;
        for &(c, k) in n {
            let a = counts(c);
            for i in 0..N_EL {
                r[i] -= k * a[i];
            }
        }
        r
    };
    let mut avail = *bulk;
    for i in 0..N_EL {
        avail[i] -= sol.unplaced[i];
    }
    loop {
        let r = residual_of(&avail, &n);
        let Some(i) = (0..N_EL).find(|&i| r[i] < 0) else { break };
        let short = -r[i];
        let (idx, per) = n
            .iter()
            .enumerate()
            .filter(|(_, e)| e.1 > 0 && counts(e.0)[i] > 0)
            .max_by_key(|(k, e)| (e.1 * counts(e.0)[i], std::cmp::Reverse(*k)))
            .map(|(k, e)| (k, counts(e.0)[i]))
            .expect("an element over-used is held by some phase taken");
        let back = ((short + per - 1) / per).min(n[idx].1);
        n[idx].1 -= back;
    }
    n.retain(|e| e.1 > 0);
    let residual = residual_of(bulk, &n);
    Whole { amounts: n, residual }
}

// ---------------------------------------------------------------------------
// Metamorphism of a layer
// ---------------------------------------------------------------------------

/// What a layer's rock became.
#[derive(Clone, Debug)]
pub struct Metamorphism {
    /// The stable assemblage, whole moles per phase (sorted by `Phase`).
    pub phases: Vec<(Phase, i64)>,
    /// Free H2O fluid left, mol (now the layer's pore water).
    pub fluid_h2o: i64,
    /// Free CO2 fluid left, mol (now dissolved C and O in the layer's solutes).
    pub fluid_co2: i64,
    /// Phases the layer kept untouched because they hold an element outside
    /// `HANDLED`.
    pub kept: Vec<(Phase, i64)>,
    /// What the whole-mole floors left over, by element, mol (now glass).
    /// Includes `unplaced`.
    pub rounding: [i64; N_EL],
    /// The part of `rounding` the redox reconciliation set aside before the
    /// solve (`Solution::unplaced`): iron without oxygen, or free oxygen.
    pub unplaced: [i64; N_EL],
    /// The Gibbs energy of the assemblage, kJ.
    pub g_total_kj: f64,
    /// The solution's optimality certificate (`Solution::dual_violation`).
    pub dual_violation: f64,
}

/// Oxygen a glass keeps with an element the minimisation does not handle, per
/// mole of the element, in halves. judgment: the oxide each is reported as in
/// `layer::OXIDE_OF` (MnO, Cr2O3, NiO, P2O5; ThO2 and UO2 for the two
/// actinides); S, Cl, N and the noble gases carry none, as the book reports
/// them as elements.
fn glass_o_halves(e: El) -> i128 {
    match e {
        El::Mn | El::Ni => 2,
        El::Cr => 3,
        El::P => 5,
        El::Th | El::U => 4,
        _ => 0,
    }
}

/// The bulk a layer offers the minimisation, and what it keeps back:
/// (bulk element moles, untouched phases, the glass's unhandled part).
fn bulk_of(layer: &Layer) -> Result<([i64; N_EL], Vec<(Phase, i64)>, Glass), ThermoError> {
    let mut bulk = [0i128; N_EL];
    let mut kept = Vec::new();
    for &(p, mol) in &layer.phases {
        // judgment: organic matter (CH2O) stays as it is: the book has no
        // graphite or methane phase for its carbon to become (graphite would be
        // counted as CO2 by `Layer::oxides`), and its carbon is not carbonate.
        if p != Phase::Organic && formula(p).iter().all(|&(e, _)| handled(e)) {
            for &(e, n) in formula(p) {
                bulk[e as usize] += mol as i128 * n as i128;
            }
        } else {
            kept.push((p, mol));
        }
    }
    let mut keep_glass = Glass::default();
    if let Some(g) = &layer.glass {
        let mut keep_o2 = 0i128;
        for &e in ELS.iter() {
            let n = g.el[e as usize] as i128;
            if e == El::O {
                continue;
            }
            if handled(e) {
                bulk[e as usize] += n;
            } else {
                keep_glass.el[e as usize] = g.el[e as usize];
                keep_o2 += n * glass_o_halves(e);
            }
        }
        let have_o = g.el[El::O as usize] as i128;
        let keep_o = (keep_o2 / 2).min(have_o);
        keep_glass.el[El::O as usize] = keep_o as i64;
        bulk[El::O as usize] += have_o - keep_o;
    }
    // The pore water is H2O; its solutes stay where they are.
    bulk[El::H as usize] += 2 * layer.pore_water as i128;
    bulk[El::O as usize] += layer.pore_water as i128;
    let mut out = [0i64; N_EL];
    for i in 0..N_EL {
        out[i] = i64::try_from(bulk[i]).map_err(|_| ThermoError::Layer(LayerError::ElementOverflow(ELS[i])))?;
    }
    Ok((out, kept, keep_glass))
}

/// The element moles a layer offers the minimisation (`metamorphose`'s bulk).
pub fn bulk_moles(layer: &Layer) -> Result<[i64; N_EL], ThermoError> {
    layer.check()?;
    bulk_of(layer).map(|b| b.0)
}

/// Replace the layer's phases by the stable assemblage at `p_kbar` and `t_k`
/// (the minimum of the Gibbs energy over every end-member with a ds62 record
/// and the two pure fluids), and set its origin to `Metamorphosed`. The
/// layer's element book is exactly unchanged (checked before it is returned);
/// on error the layer is unchanged.
///
/// What is and is not metamorphosed (each a judgment, because the
/// minimisation covers only `HANDLED`):
/// - Phases made only of handled elements, the glass's handled elements (its
///   oxygen less what `glass_o_halves` leaves with its unhandled cations) and
///   the pore water (as H2O) are the bulk; clays, opal, goethite and gibbsite
///   are in it too, as their elements.
/// - Phases with an unhandled element (pyrite, halite, sylvite, anhydrite,
///   gypsum, apatite, the evaporites, pyrrhotite) and organic matter stay as
///   they are, and so do
///   the glass's unhandled elements (Mn, P, S, Cl, Cr, Ni, N, noble gases,
///   Th, U) and every solute.
/// - Free H2O becomes the pore water; free CO2 becomes dissolved C and O in
///   the solutes (the layer has no gas slot).
/// - The few moles the whole-mole floors leave over (`Metamorphism::rounding`,
///   fewer than the formula counts of the phases used) are kept as glass: the
///   same rule `norm_layer` follows.
/// - So are the few moles of iron without oxygen (or of free oxygen) a bulk
///   whose oxygen is off its cations' by the rounding of its counts cannot
///   place (`redox_reconcile`, `Metamorphism::unplaced`).
pub fn metamorphose(layer: &mut Layer, p_kbar: f64, t_k: f64) -> Result<Metamorphism, ThermoError> {
    metamorphose_without(layer, p_kbar, t_k, &[])
}

/// `metamorphose` with some end-members held out of the candidates: for a
/// caller that knows a phase cannot form at this (P, T) from the sources (a
/// phase the dataset's missing neighbours would otherwise stand in for), as
/// `island.rs` holds wollastonite out below its published temperature and
/// jadeite below its published pressure. The assemblage is the minimum over
/// the rest; `Infeasible` if they cannot make the bulk.
pub fn metamorphose_without(layer: &mut Layer, p_kbar: f64, t_k: f64, excluded: &[Phase]) -> Result<Metamorphism, ThermoError> {
    let before = layer.elements_wide()?;
    let (bulk, kept, keep_glass) = bulk_of(layer)?;
    let candidates: Vec<Comp> = all_candidates().into_iter().filter(|c| !matches!(c, Comp::Solid(p) if excluded.contains(p))).collect();
    let sol = gibbs_minimise(&bulk, &candidates, p_kbar, t_k)?;
    let whole = to_whole_moles(&sol, &bulk);
    let mut new = layer.clone();
    new.phases = kept.clone();
    new.pore_water = 0;
    let mut glass = keep_glass;
    for i in 0..N_EL {
        glass.el[i] += whole.residual[i];
    }
    glass.fe3 = 0;
    new.glass = if glass.is_empty() { None } else { Some(glass) };
    let (mut fluid_h2o, mut fluid_co2) = (0, 0);
    let mut phases = Vec::new();
    for &(c, k) in &whole.amounts {
        match c {
            Comp::Solid(p) => {
                new.add(p, k)?;
                phases.push((p, k));
            }
            Comp::Fluid(Fluid::H2O) => fluid_h2o = k,
            Comp::Fluid(Fluid::CO2) => fluid_co2 = k,
        }
    }
    new.pore_water = fluid_h2o;
    new.solutes[El::C as usize] += fluid_co2;
    new.solutes[El::O as usize] += 2 * fluid_co2;
    new.origin = Origin::Metamorphosed;
    if new.elements_wide()? != before {
        return Err(ThermoError::BookBroken);
    }
    phases.sort_by_key(|e| e.0);
    *layer = new;
    Ok(Metamorphism {
        phases,
        fluid_h2o,
        fluid_co2,
        kept,
        rounding: whole.residual,
        unplaced: sol.unplaced,
        g_total_kj: sol.g_total_kj,
        dual_violation: sol.dual_violation,
    })
}

mod melt;
mod ss;
mod ss_data;
pub use ss::{active_ems, defs as ss_defs, g633, record_of as ss_record, records as ss_records, SolidSolution, SsCtx, SsDef, SsEm, SsKind, SsRec, SsSet, NE as SS_NE};
pub use melt::{
    equilibrate, g_liq, oxide_moles, oxide_weights, EqDiag, EqOpts, Equilibrium, Fluxes, LiqCtx, LiqModel, LiqRec, Liquid, DS62_LIQ, DS636_LIQ, OXIDE_WT_NAMES,
};

#[cfg(test)]
#[path = "../../../tests/world/chem/thermo__tests.rs"]
mod tests;
