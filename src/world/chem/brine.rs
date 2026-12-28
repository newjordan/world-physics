//! Evaporating seawater: Pitzer activities, saturation indices of the marine
//! evaporite salts, and an evaporation that lays them in the order the
//! chemistry sets.
//!
//! The solution model is the PHREEQC `pitzer.dat` database (Harvie, Moller &
//! Weare 1984's Na-K-Mg-Ca-H-Cl-SO4-OH-HCO3-CO3-CO2-H2O system, refit with
//! temperature terms), evaluated at 25 C, where every temperature term of a
//! Pitzer parameter vanishes and the parameter is the first number on its
//! line. The equations are PHREEQC's own `pitzer()` (pitzer.cpp); the
//! activity of water is exp(-sum(m) * phi / 55.50837).
//!
//! Sources, all read from the files named (untrusted data, nothing run from
//! them), copies in source notes: raw-M/:
//!  * `pitzer.dat`, USGS phreeqc3 master (database/pitzer.dat, 1045 lines):
//!    SOLUTION_SPECIES (lines 128-142, 185-188: Kw, CO3+H=HCO3, CO3+2H=CO2,
//!    MgCO3), PHASES (lines 199-505: log K of every salt), PITZER (lines
//!    509-785: -B0 510, -B1 565, -B2 614, -C0 623, -THETA 656, -LAMBDA 687,
//!    -ZETA 715, -PSI 726). Each parameter below carries its file line.
//!  * `pitzer.cpp` (src/pitzer.cpp of the same repository): `pitzer()` lines
//!    855-1190 (F, B, C, theta, psi, lambda, zeta sums and the water
//!    activity), `PTEMP`/`calc_pitz_param` 733-830 (the parameter at 298.15 K
//!    is `a[0]`), alpha defaults 223-268 (alpha1 1.4 for 2-2 pairs, else 2;
//!    alpha2 12 for any pair with a monovalent ion or a 2-2 pair), `G`/`GP`
//!    1485-1508, `ETHETAS` 1512-1558 and `ETHETA_PARAMS` 1561-1630 (the
//!    Chebyshev J of Pitzer 1987, constants copied), unsymmetrical-mixing
//!    terms for every unlike-charge cation pair and anion pair 107-148.
//!  * `utilities.cpp`: `calc_dielectrics` 81-130 and `calc_rho_0` 161-229,
//!    which give A_phi (= `A0`) from the Bradley-Pitzer dielectric constant
//!    and the density of water; `global_structures.h:30` (AVOGADRO).
//!  * `prep.cpp` `k_calc` 5548-5572 and `tidy.cpp` `select_log_k_expression`
//!    516-552, used for phases at 1482 and species at 507 (when a phase or
//!    reaction has an -analytic expression it replaces `log_k`):
//!    log K(T) = A1 + A2 T + A3/T + A4 log10 T + A5/T^2 + A6 T^2.
//!  * PHREEQC manual (USGS TM 6-A43, source notes: raw-J/manual.txt):
//!    Pitzer equations summary 5876-6070, Example 17 (Black Sea water) 16640
//!    -16870.
//!  * Harvie, Moller & Weare 1984, GCA 48:723-751, Table 8 (35 permil
//!    artificial seawater, molalities and MacInnes ion activity coefficients,
//!    a_w = .981), read from source notes: raw-K/harvie1984_wipp.pdf.
//!  * McCaffrey, Lazar & Holland 1987 via its abstract (evaporites.md):
//!    CaCO3 1.8x, gypsum 3.8x, halite 10.6x, MgSO4 ~70x, K phases >90x.
//!  * Hardie & Eugster 1970, Mineral. Soc. Am. Spec. Pap. 3: 273-290 (open copy at
//!    minsocam.org, source notes: raw-brine/): the chemical divides of a
//!    closed-basin water at pCO2 10^-3.5 (calcite, sepiolite, gypsum; then trona,
//!    burkeite, halite, thenardite on the Na-CO3-SO4-Cl side).
//!  * the soda-lake additions of pitzer.dat: nahcolite 387-389, natron 391-393,
//!    trona 449-451, burkeite 257-259, gaylussite 312-314, pirssonite 400-402,
//!    magnesite 369-371, nesquehonite 394-396, sepiolite(d) 417-419, sepiolite
//!    421-423, SiO2(a) 426-429, quartz 410-412, H4SiO4 = H3SiO4- + H+ 191-193, the
//!    H4SiO4 lambdas 694, 708, 710-712, CO2(g) 475-478.
//!
//! What the book holds. The brine is the element vector of what is dissolved
//! (`layer::Layer::solutes`: moles on top of the water's own H and O) and
//! `water_mol` the moles of H2O. Eight elements take part in the chemistry:
//! Na, K, Mg, Ca, Cl, S (as sulfate), C (as carbonate species) and Si (as
//! silicic acid, H4SiO4 and H3SiO4-). The brine's O and H are bookkeeping that
//! follows from them: O = 4 S + 3 C + 2 Si and H = 2 C - E, where E = Na + K +
//! 2 Mg + 2 Ca - Cl - 2 S is the charge the strong ions leave for the carbonate
//! (and silicate) system (the alkalinity), because H+ and OH- are counted in
//! the water and the silica is SiO2 on top of it. `dress` writes them. A salt
//! laid takes its elements out of the brine, its water of hydration out of
//! `water_mol` and its H+ (nahcolite and trona give one, sepiolite takes
//! eight: `SaltDef`) out of the brine's hydrogen, so brine + water + salts laid +
//! water evaporated is the same sum before and after, exactly, in integers.
//!
//! The carbonate system is closed by default (`evaporate_salts`): a brine
//! whose alkalinity has been used up by calcite keeps its carbon as CO2(aq),
//! which is right for the sea and wrong for a lake. `evaporate_salts_gas` holds
//! the brine with the air's CO2 (Hardie & Eugster 1970's evaporation "in
//! equilibrium with the atmosphere", pCO2 10^-3.5): at each step the brine
//! takes or gives the CO2 (and the water that hydrates it) that keeps its
//! CO2(aq) at Henry's law (pitzer.dat 476-478), and the gas is a term of the
//! book (`Evaporation::co2_in`). The soda-lake salts (`SODA_SALTS`: nahcolite,
//! natron, trona, burkeite, gaylussite, pirssonite, sepiolite, amorphous
//! silica) are the database's, lines in `SALTS`; notes in
//! source notes: brine-pathways.md. Transcendentals go through `libm` only.
//!
//! judgment: temperature is 25 C only. The database carries temperature terms
//! for most parameters, but A_phi(T) needs the Bradley-Pitzer dielectric
//! constant and the density of water at T, which this module does not build.
//! judgment: the species are Na+, K+, Mg++, Ca++, H+, Cl-, SO4--, HCO3-,
//! CO3--, OH-, CO2(aq) and the MgCO3(aq) ion pair (pitzer.dat 185-188: Mg-CO3
//! has no Pitzer term, so the pair carries it). Left out: HSO4- and MgOH+
//! (below 1e-3 of their parent above pH 5), borate species, and the
//! MacInnes rescaling of single-ion activities, which cancels in every
//! charge-balanced reaction used here.

use super::phase::Phase;
use super::sea;
use crate::world::matter::{El, N_EL};
use libm::{exp, exp10, log, log10, pow, sqrt};

// ---------------------------------------------------------------------------
// Constants
// ---------------------------------------------------------------------------

/// 25 C in kelvin: `TR` in PTEMP (pitzer.cpp:743). Every parameter of the
/// database is read at this temperature.
pub const T_REF: f64 = 298.15;

/// Debye-Hueckel A_phi at 25 C and 1 atm, (kg/mol)^0.5. PHREEQC computes it
/// (`A0 = DH_B * e2_DkT / 6`, utilities.cpp:121) from the Bradley-Pitzer
/// relative dielectric constant (u1..u9, utilities.cpp:96-98; 78.3844 at 25
/// C, 1 atm) and the density of water (calc_rho_0, utilities.cpp:161-229,
/// Wagner-Pruss 2002 plus PHREEQC's pressure fit; 0.997043 g/cm3), with
/// AVOGADRO 6.02252e23 (global_structures.h:30) and e^2/k = 1.671008e-3
/// esu^2 K/erg (utilities.cpp:112-114). Worked through those lines: 0.3914585.
/// pitzer.dat has no `-A0` line, so PHREEQC uses this value too.
pub const A_PHI: f64 = 0.391_458_5;

/// The Debye-Hueckel ion-size parameter b, (kg/mol)^0.5 (pitzer.cpp:942).
const B_DH: f64 = 1.2;

/// Moles of H2O in one kilogram, as the activity of water uses it
/// (pitzer.cpp:1158). Also converts the water's moles to kilograms.
pub const MOL_PER_KG: f64 = 55.50837;

const LN10: f64 = core::f64::consts::LN_10;

// ---------------------------------------------------------------------------
// Species and Pitzer parameters
// ---------------------------------------------------------------------------

/// The aqueous species, cations first, then anions, then neutrals.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
#[repr(u8)]
pub enum Sp {
    Na,
    K,
    Mg,
    Ca,
    H,
    /// Fe++ (pitzer.dat 87; ANOXIC v3): carried at the molality a caller gives it, zero in every brine of the book (`Bulk::from_brine`
    /// has no Fe), where its Pitzer activity coefficient is the trace one of its own parameters (Cl-, SO4--: pitzer.dat 533, 546, 585,
    /// 597, 618, 636, 646).
    Fe,
    /// CaB(OH)4+ and MgB(OH)4+ (pitzer.dat 170-175; ANOXIC v3): the sea's borate held by Ca++ and Mg++, zero but in a sea vector.
    CaBOH4,
    MgBOH4,
    Cl,
    SO4,
    HCO3,
    CO3,
    OH,
    /// H3SiO4-, the first dissociation of silicic acid (pitzer.dat 191-193).
    H3SiO4,
    /// B(OH)4- (pitzer.dat 161-163; ANOXIC v3): the sea's borate, zero in every brine but a sea vector's (`Bulk::from_sea`).
    BOH4,
    CO2,
    MgCO3,
    /// H4SiO4, dissolved silica (the database's master species of Si, 27).
    H4SiO4,
    /// B(OH)3 (pitzer.dat 120; ANOXIC v3), with B(OH)4- the sea vector's boron.
    BOH3,
}

pub const N_SP: usize = 19;

/// Charge of each species, in `Sp` order.
pub const CHARGE: [i32; N_SP] = [1, 1, 2, 2, 1, 2, 1, 1, -1, -2, -1, -2, -1, -1, -1, 0, 0, 0, 0];

const N_CATIONS: usize = 8;
const N_IONS: usize = 15;

struct CaParam {
    c: Sp,
    a: Sp,
    b0: f64,
    b1: f64,
    b2: f64,
    c0: f64,
    /// pitzer.dat lines of the B0, B1, B2 and C0 values (0: not listed, zero).
    #[allow(dead_code)]
    at: [u16; 4],
}

struct Theta {
    i: Sp,
    j: Sp,
    theta: f64,
    #[allow(dead_code)]
    at: u16,
}

struct Psi {
    i: Sp,
    j: Sp,
    k: Sp,
    psi: f64,
    #[allow(dead_code)]
    at: u16,
}

struct Lambda {
    n: Sp,
    i: Sp,
    lambda: f64,
    #[allow(dead_code)]
    at: u16,
}

struct Zeta {
    n: Sp,
    c: Sp,
    a: Sp,
    zeta: f64,
    #[allow(dead_code)]
    at: u16,
}

// Every table below is every line of pitzer.dat's PITZER block whose species
// are all in `Sp` (MgCO3 has none), at 25 C: the first number of the line.
// Generated by reading the file, not typed; `at` is the line it came from.
const CA_PARAMS: [CaParam; 25] = [
    CaParam { c: Sp::Na, a: Sp::Cl, b0: 0.07534, b1: 0.2769, b2: 0.0, c0: 0.00148, at: [541, 592, 0, 642] },
    CaParam { c: Sp::Na, a: Sp::SO4, b0: 0.0273, b1: 0.956, b2: 0.0, c0: 0.003418, at: [563, 612, 0, 655] },
    CaParam { c: Sp::Na, a: Sp::HCO3, b0: -0.018, b1: -0.0101, b2: 6.84, c0: 0.0, at: [551, 601, 619, 0] },
    CaParam { c: Sp::Na, a: Sp::CO3, b0: 0.0399, b1: 1.389, b2: 0.0, c0: 0.0044, at: [544, 595, 0, 645] },
    CaParam { c: Sp::Na, a: Sp::OH, b0: 0.0864, b1: 0.253, b2: 0.0, c0: 0.0044, at: [562, 611, 0, 654] },
    CaParam { c: Sp::K, a: Sp::Cl, b0: 0.04808, b1: 0.2168, b2: 0.0, c0: -0.000788, at: [535, 587, 0, 638] },
    CaParam { c: Sp::K, a: Sp::SO4, b0: 0.0317, b1: 0.756, b2: 0.0, c0: 0.00818, at: [557, 606, 0, 650] },
    CaParam { c: Sp::K, a: Sp::HCO3, b0: 0.0296, b1: 0.25, b2: 0.0, c0: -0.008, at: [549, 599, 0, 648] },
    CaParam { c: Sp::K, a: Sp::CO3, b0: 0.1488, b1: 1.43, b2: 0.0, c0: -0.0015, at: [543, 594, 0, 644] },
    CaParam { c: Sp::K, a: Sp::OH, b0: 0.1298, b1: 0.32, b2: 0.0, c0: 0.0041, at: [556, 605, 0, 649] },
    CaParam { c: Sp::Mg, a: Sp::Cl, b0: 0.351, b1: 1.65, b2: 0.0, c0: 0.00651, at: [537, 589, 0, 640] },
    CaParam { c: Sp::Mg, a: Sp::SO4, b0: 0.2135, b1: 3.367, b2: -32.45, c0: 0.02875, at: [560, 609, 620, 652] },
    CaParam { c: Sp::Mg, a: Sp::HCO3, b0: 0.329, b1: 0.6072, b2: 0.0, c0: 0.0, at: [550, 600, 0, 0] },
    CaParam { c: Sp::Ca, a: Sp::Cl, b0: 0.3159, b1: 1.614, b2: -1.13, c0: 0.00014, at: [527, 580, 615, 634] },
    CaParam { c: Sp::Ca, a: Sp::SO4, b0: 0.0, b1: 3.546, b2: -59.3, c0: 0.114, at: [531, 584, 617, 635] },
    CaParam { c: Sp::Ca, a: Sp::HCO3, b0: 0.4, b1: 2.977, b2: 0.0, c0: 0.0, at: [528, 581, 0, 0] },
    CaParam { c: Sp::Ca, a: Sp::OH, b0: -0.1747, b1: -0.2303, b2: -5.72, c0: 0.0, at: [530, 583, 616, 0] },
    CaParam { c: Sp::H, a: Sp::Cl, b0: 0.1775, b1: 0.2945, b2: 0.0, c0: 0.0008, at: [534, 586, 0, 637] },
    CaParam { c: Sp::H, a: Sp::SO4, b0: 0.0298, b1: 0.0, b2: 0.0, c0: 0.0438, at: [548, 0, 0, 647] },
    // ANOXIC v3: Fe++ and B(OH)4- (every PITZER line that names them with a species of `Sp`; Fe+2 HSO4- (545, 596) has no HSO4-)
    CaParam { c: Sp::Fe, a: Sp::Cl, b0: 0.335925, b1: 1.53225, b2: 0.0, c0: -0.00860725, at: [533, 585, 0, 636] },
    CaParam { c: Sp::Fe, a: Sp::SO4, b0: 0.2568, b1: 3.063, b2: -42.0, c0: 0.0209, at: [546, 597, 618, 646] },
    CaParam { c: Sp::Na, a: Sp::BOH4, b0: -0.0427, b1: 0.089, b2: 0.0, c0: 0.0114, at: [512, 567, 0, 624] },
    CaParam { c: Sp::K, a: Sp::BOH4, b0: 0.035, b1: 0.14, b2: 0.0, c0: 0.0, at: [511, 566, 0, 0] },
    CaParam { c: Sp::CaBOH4, a: Sp::Cl, b0: 0.12, b1: 0.0, b2: 0.0, c0: 0.0, at: [532, 0, 0, 0] },
    CaParam { c: Sp::MgBOH4, a: Sp::Cl, b0: 0.16, b1: 0.0, b2: 0.0, c0: 0.0, at: [538, 0, 0, 0] },
];

const THETAS: [Theta; 20] = [
    Theta { i: Sp::Ca, j: Sp::H, theta: 0.092, at: 667 },
    Theta { i: Sp::Ca, j: Sp::K, theta: -0.00535, at: 668 },
    Theta { i: Sp::Ca, j: Sp::Mg, theta: 0.007, at: 669 },
    Theta { i: Sp::Ca, j: Sp::Na, theta: 0.0922, at: 670 },
    Theta { i: Sp::Cl, j: Sp::CO3, theta: -0.02, at: 671 },
    Theta { i: Sp::Cl, j: Sp::HCO3, theta: 0.0512, at: 672 },
    Theta { i: Sp::Cl, j: Sp::OH, theta: -0.05, at: 674 },
    Theta { i: Sp::Cl, j: Sp::SO4, theta: 0.03, at: 675 },
    Theta { i: Sp::CO3, j: Sp::OH, theta: 0.1, at: 676 },
    Theta { i: Sp::CO3, j: Sp::SO4, theta: 0.02, at: 677 },
    Theta { i: Sp::H, j: Sp::K, theta: 0.005, at: 678 },
    Theta { i: Sp::H, j: Sp::Mg, theta: 0.1, at: 679 },
    Theta { i: Sp::H, j: Sp::Na, theta: 0.036, at: 680 },
    Theta { i: Sp::HCO3, j: Sp::CO3, theta: -0.04, at: 681 },
    Theta { i: Sp::HCO3, j: Sp::SO4, theta: 0.01, at: 682 },
    Theta { i: Sp::K, j: Sp::Na, theta: -0.012, at: 683 },
    Theta { i: Sp::Mg, j: Sp::Na, theta: 0.07, at: 684 },
    Theta { i: Sp::OH, j: Sp::SO4, theta: -0.013, at: 686 },
    Theta { i: Sp::BOH4, j: Sp::Cl, theta: -0.065, at: 657 },
    Theta { i: Sp::BOH4, j: Sp::SO4, theta: -0.012, at: 658 },
];

const PSIS: [Psi; 41] = [
    Psi { i: Sp::Ca, j: Sp::Cl, k: Sp::H, psi: -0.015, at: 734 },
    Psi { i: Sp::Ca, j: Sp::Cl, k: Sp::K, psi: -0.025, at: 735 },
    Psi { i: Sp::Ca, j: Sp::Cl, k: Sp::Mg, psi: -0.012, at: 736 },
    Psi { i: Sp::Ca, j: Sp::Cl, k: Sp::Na, psi: -0.0148, at: 737 },
    Psi { i: Sp::Ca, j: Sp::Cl, k: Sp::OH, psi: -0.025, at: 738 },
    Psi { i: Sp::Ca, j: Sp::Cl, k: Sp::SO4, psi: -0.122, at: 739 },
    Psi { i: Sp::Ca, j: Sp::K, k: Sp::SO4, psi: -0.0365, at: 740 },
    Psi { i: Sp::Ca, j: Sp::Mg, k: Sp::SO4, psi: 0.024, at: 741 },
    Psi { i: Sp::Ca, j: Sp::Na, k: Sp::SO4, psi: -0.055, at: 742 },
    Psi { i: Sp::Cl, j: Sp::CO3, k: Sp::K, psi: 0.004, at: 744 },
    Psi { i: Sp::Cl, j: Sp::CO3, k: Sp::Na, psi: 0.0085, at: 745 },
    Psi { i: Sp::Cl, j: Sp::H, k: Sp::K, psi: -0.011, at: 746 },
    Psi { i: Sp::Cl, j: Sp::H, k: Sp::Mg, psi: -0.011, at: 747 },
    Psi { i: Sp::Cl, j: Sp::H, k: Sp::Na, psi: -0.004, at: 748 },
    Psi { i: Sp::Cl, j: Sp::HCO3, k: Sp::Mg, psi: -0.096, at: 749 },
    Psi { i: Sp::Cl, j: Sp::HCO3, k: Sp::Na, psi: -0.00473, at: 750 },
    Psi { i: Sp::Cl, j: Sp::K, k: Sp::Mg, psi: -0.022, at: 753 },
    Psi { i: Sp::Cl, j: Sp::K, k: Sp::Na, psi: -0.0015, at: 754 },
    Psi { i: Sp::Cl, j: Sp::K, k: Sp::OH, psi: -0.006, at: 755 },
    Psi { i: Sp::Cl, j: Sp::K, k: Sp::SO4, psi: -0.001, at: 756 },
    Psi { i: Sp::Cl, j: Sp::Mg, k: Sp::Na, psi: -0.012, at: 758 },
    Psi { i: Sp::Cl, j: Sp::Mg, k: Sp::SO4, psi: -0.008, at: 759 },
    Psi { i: Sp::Cl, j: Sp::Na, k: Sp::OH, psi: -0.006, at: 760 },
    Psi { i: Sp::Cl, j: Sp::Na, k: Sp::SO4, psi: 0.0, at: 761 },
    Psi { i: Sp::CO3, j: Sp::HCO3, k: Sp::K, psi: 0.012, at: 763 },
    Psi { i: Sp::CO3, j: Sp::HCO3, k: Sp::Na, psi: 0.002, at: 764 },
    Psi { i: Sp::CO3, j: Sp::K, k: Sp::Na, psi: 0.003, at: 765 },
    Psi { i: Sp::CO3, j: Sp::K, k: Sp::OH, psi: -0.01, at: 766 },
    Psi { i: Sp::CO3, j: Sp::K, k: Sp::SO4, psi: -0.009, at: 767 },
    Psi { i: Sp::CO3, j: Sp::Na, k: Sp::OH, psi: -0.017, at: 768 },
    Psi { i: Sp::CO3, j: Sp::Na, k: Sp::SO4, psi: -0.005, at: 769 },
    Psi { i: Sp::H, j: Sp::K, k: Sp::SO4, psi: 0.197, at: 774 },
    Psi { i: Sp::HCO3, j: Sp::K, k: Sp::Na, psi: -0.003, at: 775 },
    Psi { i: Sp::HCO3, j: Sp::Mg, k: Sp::SO4, psi: -0.161, at: 776 },
    Psi { i: Sp::HCO3, j: Sp::Na, k: Sp::SO4, psi: -0.005, at: 777 },
    Psi { i: Sp::K, j: Sp::Mg, k: Sp::SO4, psi: -0.048, at: 781 },
    Psi { i: Sp::K, j: Sp::Na, k: Sp::SO4, psi: -0.01, at: 782 },
    Psi { i: Sp::K, j: Sp::OH, k: Sp::SO4, psi: -0.05, at: 783 },
    Psi { i: Sp::Mg, j: Sp::Na, k: Sp::SO4, psi: -0.015, at: 784 },
    Psi { i: Sp::Na, j: Sp::OH, k: Sp::SO4, psi: -0.009, at: 785 },
    Psi { i: Sp::BOH4, j: Sp::Cl, k: Sp::Na, psi: -0.0073, at: 727 },
];

const LAMBDAS: [Lambda; 16] = [
    Lambda { n: Sp::CO2, i: Sp::Ca, lambda: 0.183, at: 693 },
    Lambda { n: Sp::CO2, i: Sp::Cl, lambda: -0.005, at: 695 },
    Lambda { n: Sp::CO2, i: Sp::CO2, lambda: -0.0134, at: 699 },
    Lambda { n: Sp::CO2, i: Sp::K, lambda: 0.051, at: 701 },
    Lambda { n: Sp::CO2, i: Sp::Mg, lambda: 0.183, at: 702 },
    Lambda { n: Sp::CO2, i: Sp::Na, lambda: 0.085, at: 703 },
    Lambda { n: Sp::CO2, i: Sp::SO4, lambda: 0.075, at: 704 },
    // H4SiO4 (pitzer.dat 694, 708, 710-712; the Mg, Na and SO4 lines carry
    // temperature terms after the first number, which vanish at 25 C). No
    // line of the PITZER block names H3SiO4-: it has only the Debye-Hueckel
    // and the unlike-charge mixing terms.
    Lambda { n: Sp::H4SiO4, i: Sp::Ca, lambda: 0.238, at: 694 },
    Lambda { n: Sp::H4SiO4, i: Sp::K, lambda: 0.0298, at: 708 },
    Lambda { n: Sp::H4SiO4, i: Sp::Mg, lambda: 0.238, at: 710 },
    Lambda { n: Sp::H4SiO4, i: Sp::Na, lambda: 0.0566, at: 711 },
    Lambda { n: Sp::H4SiO4, i: Sp::SO4, lambda: -0.085, at: 712 },
    // B(OH)3 (ANOXIC v3; pitzer.dat 688-691)
    Lambda { n: Sp::BOH3, i: Sp::Cl, lambda: 0.091, at: 688 },
    Lambda { n: Sp::BOH3, i: Sp::K, lambda: -0.14, at: 689 },
    Lambda { n: Sp::BOH3, i: Sp::Na, lambda: -0.097, at: 690 },
    Lambda { n: Sp::BOH3, i: Sp::SO4, lambda: 0.018, at: 691 },
];

const ZETAS: [Zeta; 3] = [
    Zeta { n: Sp::CO2, c: Sp::Na, a: Sp::SO4, zeta: -0.015, at: 720 },
    // B(OH)3 (ANOXIC v3; pitzer.dat 716-717)
    Zeta { n: Sp::BOH3, c: Sp::H, a: Sp::Cl, zeta: -0.0102, at: 716 },
    Zeta { n: Sp::BOH3, c: Sp::Na, a: Sp::SO4, zeta: 0.046, at: 717 },
];

// ---------------------------------------------------------------------------
// The Pitzer equations (pitzer.cpp `pitzer()`)
// ---------------------------------------------------------------------------

/// What the Pitzer equations give for one set of molalities.
#[derive(Clone, Copy, Debug)]
pub struct Pitzer {
    /// ln of the activity coefficient of each species, Pitzer's symmetric
    /// convention (no MacInnes rescaling).
    pub ln_gamma: [f64; N_SP],
    /// ln of the activity of water.
    pub ln_aw: f64,
    /// Osmotic coefficient phi.
    pub osmotic: f64,
    /// Ionic strength, mol/kg.
    pub ionic: f64,
}

/// g(x) = 2 (1 - (1 + x) e^-x) / x^2 (pitzer.cpp:1485, `G`).
fn g_fun(x: f64) -> f64 {
    if x == 0.0 {
        return 0.0;
    }
    2.0 * (1.0 - (1.0 + x) * exp(-x)) / (x * x)
}

/// g'(x) as the code writes it: -2 (1 - (1 + x + x^2/2) e^-x) / x^2
/// (pitzer.cpp:1499, `GP`).
fn gp_fun(x: f64) -> f64 {
    if x == 0.0 {
        return 0.0;
    }
    -2.0 * (1.0 - (1.0 + x + x * x / 2.0) * exp(-x)) / (x * x)
}

/// Chebyshev constants of the integrals J0 and J1 (Pitzer 1987), copied from
/// pitzer.cpp:1577-1594 (`AKX`): the first 21 serve x <= 1, the last 21 x > 1.
const AKX: [f64; 42] = [
    1.925154014814667,
    -0.060076477753119,
    -0.029779077456514,
    -0.007299499690937,
    0.000388260636404,
    0.000636874599598,
    0.000036583601823,
    -0.000045036975204,
    -0.000004537895710,
    0.000002937706971,
    0.000000396566462,
    -0.000000202099617,
    -0.000000025267769,
    0.000000013522610,
    0.000000001229405,
    -0.000000000821969,
    -0.000000000050847,
    0.000000000046333,
    0.000000000001943,
    -0.000000000002563,
    -0.000000000010991,
    0.628023320520852,
    0.462762985338493,
    0.150044637187895,
    -0.028796057604906,
    -0.036552745910311,
    -0.001668087945272,
    0.006519840398744,
    0.001130378079086,
    -0.000887171310131,
    -0.000242107641309,
    0.000087294451594,
    0.000034682122751,
    -0.000004583768938,
    -0.000003548684306,
    -0.000000250453880,
    0.000000216991779,
    0.000000080779570,
    0.000000004558555,
    -0.000000006944757,
    -0.000000002849257,
    0.000000000237816,
];

/// J(x) and J'(x) of the unsymmetrical-mixing terms, by the Clenshaw
/// recursion of `ETHETA_PARAMS` (pitzer.cpp:1561-1630).
fn j_fun(x: f64) -> (f64, f64) {
    let (z, dz, ak) = if x <= 1.0 {
        let p = pow(x, 0.2);
        (4.0 * p - 2.0, 0.8 * p / 2.0, &AKX[0..21])
    } else {
        let p = pow(x, -0.1);
        ((40.0 * p - 22.0) / 9.0, -4.0 * p / 18.0, &AKX[21..42])
    };
    let mut bk = [0.0_f64; 23];
    let mut dk = [0.0_f64; 23];
    bk[20] = ak[20];
    bk[19] = z * ak[20] + ak[19];
    dk[19] = ak[20];
    for i in (0..=18).rev() {
        bk[i] = z * bk[i + 1] - bk[i + 2] + ak[i];
        dk[i] = bk[i + 1] + z * dk[i + 1] - dk[i + 2];
    }
    let jay = x / 4.0 - 1.0 + 0.5 * (bk[0] - bk[2]);
    let jprime = x * 0.25 + dz * (dk[0] - dk[2]);
    (jay, jprime)
}

/// E-theta and E-theta' of two ions of charges `zj` and `zk` at ionic
/// strength `i` (pitzer.cpp:1512, `ETHETAS`; zero for equal charges).
fn etheta(zj: f64, zk: f64, i: f64) -> (f64, f64) {
    if zj == zk {
        return (0.0, 0.0);
    }
    let xcon = 6.0 * A_PHI * sqrt(i);
    let zz = zj * zk;
    let (jjk, pjk) = j_fun(xcon * zz);
    let (jjj, pjj) = j_fun(xcon * zj * zj);
    let (jkk, pkk) = j_fun(xcon * zk * zk);
    let e = zz * (jjk - jjj / 2.0 - jkk / 2.0) / (4.0 * i);
    let ep = zz * (pjk - pjj / 2.0 - pkk / 2.0) / (8.0 * i * i) - e / i;
    (e, ep)
}

fn z_of(s: usize) -> f64 {
    CHARGE[s] as f64
}

/// alpha1 and alpha2 of a cation-anion pair (pitzer.cpp:223-268).
fn alphas(c: usize, a: usize) -> (f64, f64) {
    let both_two = CHARGE[c].abs() == 2 && CHARGE[a].abs() == 2;
    (if both_two { 1.4 } else { 2.0 }, 12.0)
}

/// The Pitzer activity coefficients and activity of water of the molalities
/// `m` (mol/kg of water, indexed by `Sp`), at 25 C. Transcribes pitzer.cpp
/// `pitzer()` (lines 855-1190) with the parameters of this file's tables.
pub fn pitzer(m: &[f64; N_SP]) -> Pitzer {
    let mut ionic = 0.0;
    let mut zsum = 0.0;
    let mut osum = 0.0;
    for s in 0..N_SP {
        ionic += 0.5 * m[s] * z_of(s) * z_of(s);
        zsum += m[s] * z_of(s).abs();
        osum += m[s];
    }
    let mut lng = [0.0_f64; N_SP];
    if ionic <= 0.0 {
        return Pitzer { ln_gamma: lng, ln_aw: -osum / MOL_PER_KG, osmotic: 1.0, ionic };
    }
    let di = sqrt(ionic);
    // F starts as the Debye-Hueckel term (line 943); `os` is the sum that
    // becomes the osmotic coefficient (line 971).
    let mut f = -A_PHI * (di / (1.0 + B_DH * di) + 2.0 * log(1.0 + B_DH * di) / B_DH);
    let mut os = -A_PHI * ionic * di / (1.0 + B_DH * di);
    let mut csum = 0.0;

    // g, g' and e^-x at the three alphas the database's rules give (1.4, 2 and 12), once per call and not
    // once per pair of ions: the same numbers
    let gtab = |al: f64| {
        let x = al * di;
        (g_fun(x), gp_fun(x), exp(-x))
    };
    let (t14, t2, t12) = (gtab(1.4), gtab(2.0), gtab(12.0));
    for p in CA_PARAMS.iter() {
        let (c, a) = (p.c as usize, p.a as usize);
        let (mc, ma) = (m[c], m[a]);
        let (al1, al2) = alphas(c, a);
        lng[c] += ma * 2.0 * p.b0;
        lng[a] += mc * 2.0 * p.b0;
        os += mc * ma * p.b0;
        for &(b, al) in &[(p.b1, al1), (p.b2, al2)] {
            if b != 0.0 {
                let (g, gp, ex) = if al == 1.4 {
                    t14
                } else if al == 2.0 {
                    t2
                } else {
                    t12
                };
                f += mc * ma * b * gp / ionic;
                lng[c] += ma * 2.0 * b * g;
                lng[a] += mc * 2.0 * b * g;
                os += mc * ma * b * ex;
            }
        }
        let cmx = p.c0 / (2.0 * sqrt((z_of(c) * z_of(a)).abs()));
        csum += mc * ma * cmx;
        lng[c] += ma * zsum * cmx;
        lng[a] += mc * zsum * cmx;
        os += mc * ma * zsum * cmx;
    }

    // theta of every like-charge pair that has one, plus E-theta of every
    // unlike-charge cation pair and anion pair (lines 107-148).
    let mut theta = [[0.0_f64; N_SP]; N_SP];
    for t in THETAS.iter() {
        theta[t.i as usize][t.j as usize] = t.theta;
        theta[t.j as usize][t.i as usize] = t.theta;
    }
    // E-theta depends on the two charges and the ionic strength only: the charge pairs are (1, 2) and
    // (2, 1) of the cations and (-1, -2) and (-2, -1) of the anions (equal charges give zero), so the
    // Chebyshev sums are done once for each ordered pair of charges, not once for each pair of ions
    // (the same numbers, in the same order of arithmetic).
    let mut e_cache: [Option<(i32, i32, (f64, f64))>; 4] = [None; 4];
    let mut e_of = |zi: i32, zj: i32| -> (f64, f64) {
        for c in e_cache.iter().flatten() {
            if c.0 == zi && c.1 == zj {
                return c.2;
            }
        }
        let v = etheta(zi as f64, zj as f64, ionic);
        if let Some(slot) = e_cache.iter_mut().find(|c| c.is_none()) {
            *slot = Some((zi, zj, v));
        }
        v
    };
    for (lo, hi) in [(0, N_CATIONS), (N_CATIONS, N_IONS)] {
        for i in lo..hi {
            for j in (i + 1)..hi {
                let (e, ep) = e_of(CHARGE[i], CHARGE[j]);
                let th = theta[i][j];
                lng[i] += 2.0 * m[j] * (th + e);
                lng[j] += 2.0 * m[i] * (th + e);
                f += m[i] * m[j] * ep;
                os += m[i] * m[j] * (th + e + ionic * ep);
            }
        }
    }
    for p in PSIS.iter() {
        let (i, j, k) = (p.i as usize, p.j as usize, p.k as usize);
        lng[i] += m[j] * m[k] * p.psi;
        lng[j] += m[i] * m[k] * p.psi;
        lng[k] += m[i] * m[j] * p.psi;
        os += m[i] * m[j] * m[k] * p.psi;
    }
    for p in LAMBDAS.iter() {
        let (n, i) = (p.n as usize, p.i as usize);
        if n == i {
            // type n, n (pitzer.cpp:489-495): coefficients 1, 1, osmotic 1/2.
            lng[n] += 2.0 * m[n] * p.lambda;
            os += 0.5 * m[n] * m[n] * p.lambda;
        } else {
            // neutral-ion (496-501): coefficients 2, 2, osmotic 1.
            lng[n] += 2.0 * m[i] * p.lambda;
            lng[i] += 2.0 * m[n] * p.lambda;
            os += m[n] * m[i] * p.lambda;
        }
    }
    for p in ZETAS.iter() {
        let (n, c, a) = (p.n as usize, p.c as usize, p.a as usize);
        lng[n] += m[c] * m[a] * p.zeta;
        lng[c] += m[n] * m[a] * p.zeta;
        lng[a] += m[n] * m[c] * p.zeta;
        os += m[n] * m[c] * m[a] * p.zeta;
    }
    for s in 0..N_IONS {
        let z = z_of(s).abs();
        lng[s] += z * z * f + z * csum;
    }
    let osmotic = 1.0 + 2.0 * os / osum;
    Pitzer { ln_gamma: lng, ln_aw: -osum * osmotic / MOL_PER_KG, osmotic, ionic }
}

// ---------------------------------------------------------------------------
// Equilibrium constants
// ---------------------------------------------------------------------------

/// A log K: a fixed number (`log_k`) or, where the database gives an
/// -analytic expression, the expression (which then replaces `log_k`;
/// tidy.cpp `select_log_k_expression`). The second field is the line of
/// pitzer.dat.
#[derive(Clone, Copy, Debug)]
enum K {
    Fixed(f64, u16),
    Analytic([f64; 6], u16),
}

/// log10 K at `T_REF` (prep.cpp `k_calc`).
fn log_k_25(k: &K) -> f64 {
    match *k {
        K::Fixed(v, _) => v,
        K::Analytic(a, _) => {
            let t = T_REF;
            a[0] + a[1] * t + a[2] / t + a[3] * log10(t) + a[4] / (t * t) + a[5] * t * t
        }
    }
}

/// H2O = OH- + H+ (pitzer.dat 129-130).
const K_WATER: K = K::Analytic([293.29227, 0.1360833, -10576.913, -123.73158, 0.0, -6.996455e-5], 130);
/// CO3-2 + H+ = HCO3- (134-136; the -analytic replaces log_k 10.329).
const K_HCO3: K = K::Analytic([107.8871, 0.03252849, -5151.79, -38.92561, 563713.9, 0.0], 136);
/// CO3-2 + 2 H+ = CO2 + H2O (140-142; replaces log_k 16.6767).
const K_CO2: K = K::Analytic([464.1965, 0.09344813, -26986.16, -165.75951, 2248628.9, 0.0], 142);
/// Mg+2 + CO3-2 = MgCO3 (185-188; replaces log_k 2.928).
const K_MGCO3: K = K::Analytic([-32.225, 0.0, 1093.486, 12.72433, 0.0, 0.0], 188);

/// H4SiO4 = H3SiO4- + H+ (pitzer.dat 191-193; the -analytic replaces -log_k
/// -9.83).
const K_SI1: K = K::Analytic([-302.3724, -0.050698, 15669.69, 108.18466, -1119669.0, 0.0], 193);

/// B(OH)3 + H2O = B(OH)4- + H+ (pitzer.dat 161-163: log_k -9.239, delta_h 0 kcal; ANOXIC v3).
const K_BOH4: K = K::Fixed(-9.239, 162);
/// Ca+2 + B(OH)3 + H2O = CaB(OH)4+ + H+ (pitzer.dat 170-172: log_k -7.589, delta_h 0) and Mg+2's (173-175: -7.84, delta_h 0).
const K_CABOH4: K = K::Fixed(-7.589, 171);
const K_MGBOH4: K = K::Fixed(-7.84, 174);

#[derive(Clone, Copy, Debug)]
struct AqK {
    kw: f64,
    hco3: f64,
    co2: f64,
    mgco3: f64,
    si1: f64,
    /// B(OH)4-'s and the Ca and Mg borate pairs' (ANOXIC v3; read only where a brine has boron).
    boh4: f64,
    caboh4: f64,
    mgboh4: f64,
}

fn aq_k() -> AqK {
    AqK {
        kw: exp10(log_k_25(&K_WATER)),
        hco3: exp10(log_k_25(&K_HCO3)),
        co2: exp10(log_k_25(&K_CO2)),
        mgco3: exp10(log_k_25(&K_MGCO3)),
        si1: exp10(log_k_25(&K_SI1)),
        boh4: exp10(log_k_25(&K_BOH4)),
        caboh4: exp10(log_k_25(&K_CABOH4)),
        mgboh4: exp10(log_k_25(&K_MGBOH4)),
    }
}

/// log10 K at `t_k` (prep.cpp `k_calc`: the -analytic expression at T; a fixed log_k with its delta_h by van 't Hoff, and the
/// database's delta_h of the borate is 0). ANOXIC v3 (`speciate_sea`).
fn log_k_at(k: &K, t_k: f64) -> f64 {
    match *k {
        K::Fixed(v, _) => v,
        K::Analytic(a, _) => {
            let t = t_k;
            a[0] + a[1] * t + a[2] / t + a[3] * log10(t) + a[4] / (t * t) + a[5] * t * t
        }
    }
}

/// The equilibrium constants at `t_k` (ANOXIC v3, `speciate_sea`).
fn aq_k_at(t_k: f64) -> AqK {
    AqK {
        kw: exp10(log_k_at(&K_WATER, t_k)),
        hco3: exp10(log_k_at(&K_HCO3, t_k)),
        co2: exp10(log_k_at(&K_CO2, t_k)),
        mgco3: exp10(log_k_at(&K_MGCO3, t_k)),
        si1: exp10(log_k_at(&K_SI1, t_k)),
        boh4: exp10(log_k_at(&K_BOH4, t_k)),
        caboh4: exp10(log_k_at(&K_CABOH4, t_k)),
        mgboh4: exp10(log_k_at(&K_MGBOH4, t_k)),
    }
}

// ---------------------------------------------------------------------------
// The salts
// ---------------------------------------------------------------------------

/// The salts of the database that a marine brine can lay (plus dolomite,
/// which the sea is supersaturated with and never lays).
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, PartialOrd, Ord)]
#[repr(u8)]
pub enum Salt {
    Calcite,
    Aragonite,
    Dolomite,
    Gypsum,
    Anhydrite,
    Glauberite,
    Thenardite,
    Mirabilite,
    Bloedite,
    Syngenite,
    Polyhalite,
    Arcanite,
    Glaserite,
    Leonite,
    Schoenite,
    Kainite,
    Epsomite,
    Hexahydrite,
    Kieserite,
    Halite,
    Sylvite,
    Carnallite,
    Bischofite,
    /// MgCl2.4H2O.
    Mgcl2W4,
    /// MgCl2.2H2O.
    Mgcl2W2,
    // The soda-lake salts: the phases of pitzer.dat for a Na-HCO3-CO3 brine
    // of a basalt's weathering (they follow the marine salts so that every
    // marine index and order stays where it was).
    /// NaHCO3 (pitzer.dat 387-389).
    Nahcolite,
    /// Na2CO3.10H2O (391-393).
    Natron,
    /// Na3H(CO3)2.2H2O (449-451).
    Trona,
    /// Na6CO3(SO4)2 (257-259).
    Burkeite,
    /// CaNa2(CO3)2.5H2O (312-314).
    Gaylussite,
    /// Na2Ca(CO3)2.2H2O (400-402).
    Pirssonite,
    /// MgCO3 (369-371).
    Magnesite,
    /// MgCO3.3H2O (394-396).
    Nesquehonite,
    /// Mg4Si6O15(OH)2.6H2O, the "(d)" of the database (417-419): the
    /// disordered sepiolite that Wollast's log K 18.8 (Hardie & Eugster 1970)
    /// is.
    SepioliteD,
    /// The same, crystalline (421-423).
    Sepiolite,
    /// Amorphous silica, SiO2 (426-429).
    SilicaAm,
    /// Quartz (410-412).
    Quartz,
}

pub const N_SALT: usize = 37;

impl Salt {
    pub const ALL: [Salt; N_SALT] = [
        Salt::Calcite,
        Salt::Aragonite,
        Salt::Dolomite,
        Salt::Gypsum,
        Salt::Anhydrite,
        Salt::Glauberite,
        Salt::Thenardite,
        Salt::Mirabilite,
        Salt::Bloedite,
        Salt::Syngenite,
        Salt::Polyhalite,
        Salt::Arcanite,
        Salt::Glaserite,
        Salt::Leonite,
        Salt::Schoenite,
        Salt::Kainite,
        Salt::Epsomite,
        Salt::Hexahydrite,
        Salt::Kieserite,
        Salt::Halite,
        Salt::Sylvite,
        Salt::Carnallite,
        Salt::Bischofite,
        Salt::Mgcl2W4,
        Salt::Mgcl2W2,
        Salt::Nahcolite,
        Salt::Natron,
        Salt::Trona,
        Salt::Burkeite,
        Salt::Gaylussite,
        Salt::Pirssonite,
        Salt::Magnesite,
        Salt::Nesquehonite,
        Salt::SepioliteD,
        Salt::Sepiolite,
        Salt::SilicaAm,
        Salt::Quartz,
    ];
}

/// One salt: its dissolution reaction in pitzer.dat's PHASES block.
///
/// The reaction, in the species the Pitzer model carries, is
/// salt = sum(nu_i X_i) + nu_Si H4SiO4 + q H+ + water H2O: `nu` are the
/// moles of Na+, K+, Mg++, Ca++, Cl-, SO4--, CO3-- and H4SiO4 per formula
/// unit, `q` the net H+ the dissolution releases (nahcolite 1, sepiolite
/// -8), and `water` the net H2O it releases (the hydration water of a salt;
/// for a silicate it counts the water of the H4SiO4 too, so it is negative:
/// sepiolite takes water to make its silicic acid). The ion activity product
/// of the salt is prod a_i^nu_i . a_H^q . a_w^water (what PHREEQC's mass
/// action law is), and the water the salt takes from the book is `water + 2
/// nu_Si` (the book holds silica as SiO2: H4SiO4 = SiO2 + 2 H2O).
struct SaltDef {
    name: &'static str,
    /// Moles of Na+, K+, Mg++, Ca++, Cl-, SO4--, CO3--, H4SiO4 per formula
    /// unit.
    nu: [u8; 8],
    /// Net moles of water released on dissolution (see above).
    water: i8,
    /// Net H+ released on dissolution.
    q: i8,
    log_k: K,
    /// pitzer.dat line of the reaction.
    rxn_line: u16,
    /// The `phase::Phase` of the same formula, where the table has one.
    phase: Option<Phase>,
}

/// Index of the eight components in `Bulk::n` and `SaltDef::nu`.
const COMP: [El; 8] = [El::Na, El::K, El::Mg, El::Ca, El::Cl, El::S, El::C, El::Si];
const N_COMP: usize = 8;
const C_SO4: usize = 5;
const C_CO3: usize = 6;
const C_SI: usize = 7;

const SALTS: [SaltDef; N_SALT] = [
    SaltDef {
        name: "calcite",
        nu: [0, 0, 0, 1, 0, 0, 1, 0],
        water: 0,
        q: 0,
        log_k: K::Analytic([-67.278, -0.050767, 0.0, 29.8956, 0.0, 0.0], 264),
        rxn_line: 262,
        phase: Some(Phase::Calcite),
    },
    SaltDef {
        name: "aragonite",
        nu: [0, 0, 0, 1, 0, 0, 1, 0],
        water: 0,
        q: 0,
        log_k: K::Analytic([-171.8607, -0.077993, 2903.293, 71.595, 0.0, 0.0], 224),
        rxn_line: 221,
        phase: Some(Phase::Aragonite),
    },
    SaltDef {
        name: "dolomite",
        nu: [0, 0, 1, 1, 0, 0, 2, 0],
        water: 0,
        q: 0,
        log_k: K::Analytic([-120.63, -0.1051, 0.0, 54.509, 0.0, 0.0], 295),
        rxn_line: 292,
        phase: Some(Phase::Dolomite),
    },
    SaltDef {
        name: "gypsum",
        nu: [0, 0, 0, 1, 0, 1, 0, 0],
        water: 2,
        q: 0,
        log_k: K::Analytic([82.381, 0.0, -3804.5, -29.9952, 0.0, 0.0], 332),
        rxn_line: 330,
        phase: Some(Phase::Gypsum),
    },
    SaltDef {
        name: "anhydrite",
        nu: [0, 0, 0, 1, 0, 1, 0, 0],
        water: 0,
        q: 0,
        log_k: K::Analytic([5.009, -0.0221, -796.4, 0.0, 0.0, 0.0], 208),
        rxn_line: 206,
        phase: Some(Phase::Anhydrite),
    },
    SaltDef {
        name: "glauberite",
        nu: [2, 0, 0, 1, 0, 2, 0, 0],
        water: 0,
        q: 0,
        log_k: K::Analytic([218.142, 0.0, -9285.0, -77.735, 0.0, 0.0], 322),
        rxn_line: 320,
        phase: Some(Phase::Glauberite),
    },
    SaltDef {
        name: "thenardite",
        nu: [2, 0, 0, 0, 0, 1, 0, 0],
        water: 0,
        q: 0,
        log_k: K::Analytic([57.185, 0.086024, 0.0, -30.8341, 0.0, -7.6905e-05], 447),
        rxn_line: 446,
        phase: None,
    },
    SaltDef {
        name: "mirabilite",
        nu: [2, 0, 0, 0, 0, 1, 0, 0],
        water: 10,
        q: 0,
        log_k: K::Analytic([-301.9326, -0.16232, 0.0, 141.078, 0.0, 0.0], 382),
        rxn_line: 381,
        phase: None,
    },
    SaltDef {
        name: "bloedite",
        nu: [2, 0, 1, 0, 0, 2, 0, 0],
        water: 4,
        q: 0,
        log_k: K::Fixed(-2.347, 249),
        rxn_line: 248,
        phase: None,
    },
    SaltDef {
        name: "syngenite",
        nu: [0, 2, 0, 1, 0, 2, 0, 0],
        water: 1,
        q: 0,
        log_k: K::Fixed(-6.43, 438),
        rxn_line: 437,
        phase: None,
    },
    SaltDef {
        name: "polyhalite",
        nu: [0, 2, 1, 2, 0, 4, 0, 0],
        water: 2,
        q: 0,
        log_k: K::Fixed(-13.744, 405),
        rxn_line: 404,
        phase: Some(Phase::Polyhalite),
    },
    SaltDef {
        name: "arcanite",
        nu: [0, 2, 0, 0, 0, 1, 0, 0],
        water: 0,
        q: 0,
        log_k: K::Analytic([674.142, 0.30423, -18037.0, -280.236, 0.0, -0.000144055], 229),
        rxn_line: 227,
        phase: None,
    },
    SaltDef {
        name: "glaserite",
        nu: [1, 3, 0, 0, 0, 2, 0, 0],
        water: 0,
        q: 0,
        log_k: K::Fixed(-3.803, 317),
        rxn_line: 316,
        phase: None,
    },
    SaltDef {
        name: "leonite",
        nu: [0, 2, 1, 0, 0, 2, 0, 0],
        water: 4,
        q: 0,
        log_k: K::Fixed(-3.979, 368),
        rxn_line: 367,
        phase: None,
    },
    SaltDef {
        name: "schoenite",
        nu: [0, 2, 1, 0, 0, 2, 0, 0],
        water: 6,
        q: 0,
        log_k: K::Fixed(-4.328, 416),
        rxn_line: 415,
        phase: None,
    },
    SaltDef {
        name: "kainite",
        nu: [0, 1, 1, 0, 1, 1, 0, 0],
        water: 3,
        q: 0,
        log_k: K::Fixed(-0.193, 351),
        rxn_line: 350,
        phase: Some(Phase::Kainite),
    },
    SaltDef {
        name: "epsomite",
        nu: [0, 0, 1, 0, 0, 1, 0, 0],
        water: 7,
        q: 0,
        log_k: K::Analytic([4.479, -0.00699, -1265.0, 0.0, 0.0, 0.0], 305),
        rxn_line: 303,
        phase: Some(Phase::Epsomite),
    },
    SaltDef {
        name: "hexahydrite",
        nu: [0, 0, 1, 0, 0, 1, 0, 0],
        water: 6,
        q: 0,
        log_k: K::Analytic([-0.733, -0.0028, -0.00857, 0.0, 0.0, 0.0], 342),
        rxn_line: 340,
        phase: Some(Phase::Hexahydrite),
    },
    SaltDef {
        name: "kieserite",
        nu: [0, 0, 1, 0, 0, 1, 0, 0],
        water: 1,
        q: 0,
        log_k: K::Analytic([47.24, -0.12077, -5356.0, 0.0, 0.0, 7.272e-05], 358),
        rxn_line: 356,
        phase: Some(Phase::Kieserite),
    },
    SaltDef {
        name: "halite",
        nu: [1, 0, 0, 0, 1, 0, 0, 0],
        water: 0,
        q: 0,
        log_k: K::Analytic([159.605, 0.084294, -3975.6, -66.857, 0.0, -4.9364e-05], 337),
        rxn_line: 335,
        phase: Some(Phase::Halite),
    },
    SaltDef {
        name: "sylvite",
        nu: [0, 1, 0, 0, 1, 0, 0, 0],
        water: 0,
        q: 0,
        log_k: K::Analytic([-50.571, 0.098815, 13135.0, 0.0, -1375400.0, -7.393e-05], 434),
        rxn_line: 432,
        phase: Some(Phase::Sylvite),
    },
    SaltDef {
        name: "carnallite",
        nu: [0, 1, 1, 0, 3, 0, 0, 0],
        water: 6,
        q: 0,
        log_k: K::Analytic([24.06, -0.0311, -3090.0, 0.0, 0.0, 0.0], 269),
        rxn_line: 267,
        phase: Some(Phase::Carnallite),
    },
    SaltDef {
        name: "bischofite",
        nu: [0, 0, 1, 0, 2, 0, 0, 0],
        water: 6,
        q: 0,
        log_k: K::Analytic([7.526, -0.01114, 115.7, 0.0, 0.0, 0.0], 245),
        rxn_line: 243,
        phase: Some(Phase::Bischofite),
    },
    SaltDef {
        name: "mgcl24h2o",
        nu: [0, 0, 1, 0, 2, 0, 0, 0],
        water: 4,
        q: 0,
        log_k: K::Analytic([12.98, -0.02013, 0.0, 0.0, 0.0, 0.0], 379),
        rxn_line: 378,
        phase: None,
    },
    SaltDef {
        name: "mgcl22h2o",
        nu: [0, 0, 1, 0, 2, 0, 0, 0],
        water: 2,
        q: 0,
        log_k: K::Analytic([-10.273, 0.0, 7403.0, 0.0, 0.0, 0.0], 376),
        rxn_line: 375,
        phase: None,
    },
    // ---- the soda-lake salts (pitzer.dat) ----
    SaltDef {
        name: "nahcolite",
        nu: [1, 0, 0, 0, 0, 0, 1, 0],
        water: 0,
        q: 1,
        log_k: K::Fixed(-10.742, 389),
        rxn_line: 388,
        phase: None,
    },
    SaltDef {
        name: "natron",
        nu: [2, 0, 0, 0, 0, 0, 1, 0],
        water: 10,
        q: 0,
        log_k: K::Fixed(-0.825, 393),
        rxn_line: 392,
        phase: None,
    },
    SaltDef {
        name: "trona",
        nu: [3, 0, 0, 0, 0, 0, 2, 0],
        water: 2,
        q: 1,
        log_k: K::Fixed(-11.384, 451),
        rxn_line: 450,
        phase: None,
    },
    SaltDef {
        name: "burkeite",
        nu: [6, 0, 0, 0, 0, 2, 1, 0],
        water: 0,
        q: 0,
        log_k: K::Fixed(-0.772, 259),
        rxn_line: 258,
        phase: None,
    },
    SaltDef {
        name: "gaylussite",
        nu: [2, 0, 0, 1, 0, 0, 2, 0],
        water: 5,
        q: 0,
        log_k: K::Fixed(-9.421, 314),
        rxn_line: 313,
        phase: None,
    },
    SaltDef {
        name: "pirssonite",
        nu: [2, 0, 0, 1, 0, 0, 2, 0],
        water: 2,
        q: 0,
        log_k: K::Fixed(-9.234, 402),
        rxn_line: 401,
        phase: None,
    },
    SaltDef {
        name: "magnesite",
        nu: [0, 0, 1, 0, 0, 0, 1, 0],
        water: 0,
        q: 0,
        log_k: K::Fixed(-7.834, 371),
        rxn_line: 370,
        phase: Some(Phase::Magnesite),
    },
    SaltDef {
        name: "nesquehonite",
        nu: [0, 0, 1, 0, 0, 0, 1, 0],
        water: 3,
        q: 0,
        log_k: K::Fixed(-5.167, 396),
        rxn_line: 395,
        phase: None,
    },
    // Sepiolite: the database writes Mg2Si3O7.5(OH).3H2O + 4 H+ + 0.5 H2O =
    // 2 Mg++ + 3 H4SiO4; the half water makes a half formula unit, so the unit
    // here is the crystal's own Mg4Si6O15(OH)2.6H2O, twice the database's:
    // nu 4, 6, q -8, water -1, and log K twice the database's.
    SaltDef {
        name: "sepiolite(d)",
        nu: [0, 0, 4, 0, 0, 0, 0, 6],
        water: -1,
        q: -8,
        log_k: K::Fixed(2.0 * 18.66, 419),
        rxn_line: 418,
        phase: None,
    },
    SaltDef {
        name: "sepiolite",
        nu: [0, 0, 4, 0, 0, 0, 0, 6],
        water: -1,
        q: -8,
        log_k: K::Fixed(2.0 * 15.76, 423),
        rxn_line: 422,
        phase: None,
    },
    SaltDef {
        name: "sio2(a)",
        nu: [0, 0, 0, 0, 0, 0, 0, 1],
        water: -2,
        q: 0,
        log_k: K::Analytic([20.42, 3.107e-3, -1492.0, -7.68, 0.0, 0.0], 429),
        rxn_line: 427,
        phase: Some(Phase::Opal),
    },
    SaltDef {
        name: "quartz",
        nu: [0, 0, 0, 0, 0, 0, 0, 1],
        water: -2,
        q: 0,
        log_k: K::Fixed(-3.98, 412),
        rxn_line: 411,
        phase: Some(Phase::Quartz),
    },
];

impl Salt {
    fn def(self) -> &'static SaltDef {
        &SALTS[self as usize]
    }

    /// The salt's name as the database spells it, lower case.
    pub fn name(self) -> &'static str {
        self.def().name
    }

    /// The table `Phase` of the same formula, where `phase` has one.
    pub fn phase(self) -> Option<Phase> {
        self.def().phase
    }

    /// log10 of the solubility product at 25 C, activity of water included
    /// for the hydrates: K = prod a_ion^nu * a_w^water (pitzer.dat).
    pub fn log_k(self) -> f64 {
        log_k_25(&self.def().log_k)
    }

    /// The lines of pitzer.dat that give this salt: its reaction and its
    /// log K (the -analytic line where there is one, else the log_k line).
    pub fn pitzer_dat_lines(self) -> (u16, u16) {
        let d = self.def();
        let k = match d.log_k {
            K::Fixed(_, l) | K::Analytic(_, l) => l,
        };
        (d.rxn_line, k)
    }

    /// Moles of water one formula unit takes from the book's water when it
    /// is laid: its hydration water (for a silicate, the water of the silicic
    /// acid it is made of as well: `SaltDef`).
    pub fn water(self) -> u32 {
        self.def().store_water() as u32
    }

    /// Net H+ one formula unit releases on dissolving (nahcolite and trona
    /// 1, sepiolite -8): laying it takes `q` from the brine's hydrogen.
    pub fn protons(self) -> i64 {
        self.def().q as i64
    }

    /// Whole element counts of one formula unit, hydration water included
    /// (H and O), in `El` order.
    pub fn elements(self) -> Vec<(El, i64)> {
        let d = self.def();
        let mut n = [0i64; N_EL];
        for k in 0..N_COMP {
            n[COMP[k] as usize] += d.nu[k] as i64;
        }
        let w = d.store_water();
        n[El::O as usize] += 4 * d.nu[C_SO4] as i64 + 3 * d.nu[C_CO3] as i64 + 2 * d.nu[C_SI] as i64 + w;
        n[El::H as usize] += 2 * w + d.q as i64;
        let mut v = Vec::new();
        for (i, &c) in n.iter().enumerate() {
            if c != 0 {
                v.push((crate::world::matter::ELS[i], c));
            }
        }
        v
    }

    /// Moles of oxygen the dissolved part (sulfate, carbonate and silica, no
    /// water) of one formula unit takes out of the brine vector.
    fn brine_oxygen(self) -> i64 {
        let d = self.def();
        4 * d.nu[C_SO4] as i64 + 3 * d.nu[C_CO3] as i64 + 2 * d.nu[C_SI] as i64
    }
}

impl SaltDef {
    /// The water of the book one formula unit takes: the net water of the
    /// reaction and the two H2O of each H4SiO4 (the book holds silica as
    /// SiO2).
    fn store_water(&self) -> i64 {
        self.water as i64 + 2 * self.nu[C_SI] as i64
    }
}

/// The salts the table (`phase::Phase`) holds: calcite, aragonite, gypsum,
/// anhydrite, halite, sylvite, and glauberite, polyhalite, kainite, epsomite,
/// hexahydrite, kieserite, carnallite and bischofite (added with their phases;
/// the first six were the whole set before). `evaporate` lays only these.
/// The salts of the database still without a phase: thenardite, mirabilite,
/// bloedite, syngenite, arcanite, glaserite, leonite, schoenite and the two
/// lower hydrates of MgCl2.
pub const TABLE_SALTS: [Salt; 14] = [
    Salt::Calcite,
    Salt::Aragonite,
    Salt::Gypsum,
    Salt::Anhydrite,
    Salt::Glauberite,
    Salt::Polyhalite,
    Salt::Kainite,
    Salt::Epsomite,
    Salt::Hexahydrite,
    Salt::Kieserite,
    Salt::Halite,
    Salt::Sylvite,
    Salt::Carnallite,
    Salt::Bischofite,
];

/// Every salt of the database a marine brine can lay. judgment: dolomite is
/// left out. The sea is supersaturated with it by orders of magnitude and
/// never lays it at 25 C (the "dolomite problem"); its saturation index is
/// still reported.
pub const MARINE_SALTS: [Salt; 24] = [
    Salt::Calcite,
    Salt::Aragonite,
    Salt::Gypsum,
    Salt::Anhydrite,
    Salt::Glauberite,
    Salt::Thenardite,
    Salt::Mirabilite,
    Salt::Bloedite,
    Salt::Syngenite,
    Salt::Polyhalite,
    Salt::Arcanite,
    Salt::Glaserite,
    Salt::Leonite,
    Salt::Schoenite,
    Salt::Kainite,
    Salt::Epsomite,
    Salt::Hexahydrite,
    Salt::Kieserite,
    Salt::Halite,
    Salt::Sylvite,
    Salt::Carnallite,
    Salt::Bischofite,
    Salt::Mgcl2W4,
    Salt::Mgcl2W2,
];

/// The salts of a continental brine that comes of a basalt's weathering and
/// the sea's rain: all the marine salts (the cyclic salt of the rain carries
/// the sea's ions inland) and the soda-lake salts of the database. Hardie &
/// Eugster 1970 (the chemical divides: calcite, then a Mg silicate, then, in a
/// brine that kept its carbonate, the sodium carbonates) lay calcite,
/// sepiolite and gypsum (their silica held by amorphous silica) in the dilute
/// part and trona, mirabilite/thenardite, burkeite and halite in the
/// concentrated part; the database adds nahcolite and natron (the other
/// sodium carbonates), gaylussite and pirssonite (their calcium ones). Their
/// sepiolite is the database's `sepiolite(d)` (log K 18.66 against Wollast's
/// 18.8 that they used), the precipitated, poorly ordered one.
/// judgment: left out, as dolomite is: crystalline sepiolite (the disordered
/// one precipitates first), nesquehonite and magnesite (Mg carbonates the
/// pathway of Hardie & Eugster did not lay, and the second a salt that the
/// laboratory does not make at 25 C), and quartz. Their indices are reported.
pub const SODA_SALTS: [Salt; 8] = [
    Salt::Nahcolite,
    Salt::Natron,
    Salt::Trona,
    Salt::Burkeite,
    Salt::Gaylussite,
    Salt::Pirssonite,
    Salt::SepioliteD,
    Salt::SilicaAm,
];

/// Every salt of a continental pan: `MARINE_SALTS` and `SODA_SALTS`.
pub const LAKE_SALTS: [Salt; 32] = [
    Salt::Calcite,
    Salt::Aragonite,
    Salt::Gypsum,
    Salt::Anhydrite,
    Salt::Glauberite,
    Salt::Thenardite,
    Salt::Mirabilite,
    Salt::Bloedite,
    Salt::Syngenite,
    Salt::Polyhalite,
    Salt::Arcanite,
    Salt::Glaserite,
    Salt::Leonite,
    Salt::Schoenite,
    Salt::Kainite,
    Salt::Epsomite,
    Salt::Hexahydrite,
    Salt::Kieserite,
    Salt::Halite,
    Salt::Sylvite,
    Salt::Carnallite,
    Salt::Bischofite,
    Salt::Mgcl2W4,
    Salt::Mgcl2W2,
    Salt::Nahcolite,
    Salt::Natron,
    Salt::Trona,
    Salt::Burkeite,
    Salt::Gaylussite,
    Salt::Pirssonite,
    Salt::SepioliteD,
    Salt::SilicaAm,
];

// ---------------------------------------------------------------------------
// Speciation
// ---------------------------------------------------------------------------

/// What is in the water, in moles: the seven components and the moles of
/// water. Real numbers, so a hypothetical brine (a salt half laid) can be
/// speciated without touching the integer book.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Bulk {
    /// Na, K, Mg, Ca, Cl, S (as sulfate), C (all carbonate species).
    pub n: [f64; N_COMP],
    /// Moles of H2O.
    pub water: f64,
    /// ANOXIC v3 (`Bulk::from_sea`; zero for every brine of the book): the charge, equivalents, of the conservative ions the vector
    /// stands for and does not carry (the realm's sea vector's Sr++, Br-, F-: `deposit::seawater_vector`), and its boron, moles
    /// (B(OH)3 + B(OH)4-).
    pub minor_eq: f64,
    pub boron: f64,
}

impl Bulk {
    pub fn from_brine(brine: &[i64; N_EL], water_mol: i64) -> Bulk {
        let mut n = [0.0; N_COMP];
        for k in 0..N_COMP {
            n[k] = brine[COMP[k] as usize] as f64;
        }
        Bulk { n, water: water_mol as f64, minor_eq: 0.0, boron: 0.0 }
    }

    /// ANOXIC v3: a SEA VECTOR as the realm writes it (`deposit::seawater_vector`): its six strong ions' charge excess is the total
    /// alkalinity less the charge of the Reference Composition's minor conservative ions (2 Sr - Br - F, which the book does not carry:
    /// `deposit::Water::ta`), and the borate alkalinity is in it. Read through `from_brine` that excess is all carbonate alkalinity
    /// (the reference sea's 2.3 mmol/kg read as 3.06: pH 9.2, test `anoxic3_pitzer_seawater_ph_diagnostic`); here the minor ions'
    /// charge and the boron are the Reference Composition's per chlorine (TEOS-10 Table D.3, `sea::composition`), so the carbonate
    /// alkalinity is what the vector's total alkalinity leaves after the borate and the water's own ions.
    pub fn from_sea(brine: &[i64; N_EL], water_mol: i64) -> Bulk {
        let mut b = Bulk::from_brine(brine, water_mol);
        let n = sea::composition(35.0);
        let x = |j: sea::Sol| n[j as usize];
        let cl = brine[El::Cl as usize] as f64;
        let per_cl = cl / x(sea::Sol::Cl);
        b.minor_eq = (2.0 * x(sea::Sol::Sr) - x(sea::Sol::Br) - x(sea::Sol::F)) * per_cl;
        b.boron = (x(sea::Sol::BOH3) + x(sea::Sol::BOH4)) * per_cl;
        b
    }

    /// Kilograms of water.
    pub fn kg(&self) -> f64 {
        self.water / MOL_PER_KG
    }
}

/// A brine speciated: molalities, activity coefficients, activity of water.
#[derive(Clone, Copy, Debug)]
pub struct Speciation {
    /// Molality of each species, mol/kg of water, by `Sp`. `Mg` and `CO3`
    /// are the free ions; the MgCO3(aq) pair is its own entry.
    pub m: [f64; N_SP],
    pub ln_gamma: [f64; N_SP],
    pub ln_aw: f64,
    pub osmotic: f64,
    pub ionic: f64,
    /// ln of the activity of H+ (unscaled).
    pub ln_a_h: f64,
    /// The charge of the ions the brine stands for and does not carry, eq/kg (`Bulk::minor_eq`; zero but for a sea vector).
    pub minor: f64,
}

impl Speciation {
    /// Activity coefficient of a species.
    pub fn gamma(&self, s: Sp) -> f64 {
        exp(self.ln_gamma[s as usize])
    }

    /// Activity of water.
    pub fn a_w(&self) -> f64 {
        exp(self.ln_aw)
    }

    /// -log10 of the activity of H+ (the Pitzer scale, no MacInnes shift).
    pub fn ph(&self) -> f64 {
        -self.ln_a_h / LN10
    }

    /// Charge excess of the speciated solution, eq/kg (zero when the
    /// bisection found a pH).
    pub fn charge_residual(&self) -> f64 {
        let mut s = 0.0;
        for i in 0..N_SP {
            s += self.m[i] * z_of(i);
        }
        if self.minor != 0.0 {
            s += self.minor;
        }
        s
    }
}

// judgment: the numerical controls below (bisection and iteration counts,
// tolerances) are not physical constants; each is a fixed number, so the
// answer is the same on every host.
/// Bisection steps on ln a(H+): the bracket spans 48 in ln; halved 100 times
/// it is far below the spacing of doubles.
const BISECT_STEPS: usize = 100;
/// ln a(H+) bounds: 4e-20 .. 20.
const LN_H_LO: f64 = -45.0;
const LN_H_HI: f64 = 3.0;
/// Fixed-point iterations of the activity coefficients, and the change in
/// any ln gamma below which they stop. The major ions' molalities are given,
/// so only the carbonate species and the MgCO3 pair feed back: it settles in
/// a few passes.
const GAMMA_ITER: usize = 100;
const GAMMA_TOL: f64 = 1e-13;

/// The molalities that satisfy the carbonate equilibria, the Mg pair and the
/// charge balance, given the activity coefficients and the activity of water.
/// Returns them with ln a(H+).
///
/// Unknowns: the activity of H+, h. With x the free CO3--, y the free Mg++:
/// m(HCO3) = x c1 h, m(CO2) = x c2 h^2, m(MgCO3) = kp x y, with c1, c2, kp the
/// mass-action constants and the activity coefficients folded in, so
/// C = x (1 + c1 h + c2 h^2) + kp x y and Mg = y (1 + kp x). With u = kp x the
/// carbon balance is A u^2 + (A + Mg kp - C kp) u - C kp = 0, A = 1 + c1 h +
/// c2 h^2: closed form. The charge residual then rises monotonically with h
/// and is bisected.
fn species_given(tot: &[f64; N_COMP], extra: &[f64; 2], lng: &[f64; N_SP], ln_aw: f64, k: &AqK, hint: Option<f64>) -> ([f64; N_SP], f64) {
    let g = |s: Sp| exp(lng[s as usize]);
    let aw = exp(ln_aw);
    let (g_h, g_oh, g_hco3, g_co3, g_co2, g_mg) = (g(Sp::H), g(Sp::OH), g(Sp::HCO3), g(Sp::CO3), g(Sp::CO2), g(Sp::Mg));
    let (na, kk, mg_t, ca, cl, s_t, c_t, si_t) = (tot[0], tot[1], tot[2], tot[3], tot[4], tot[5], tot[6], tot[7]);
    let (g_h3, g_h4) = (g(Sp::H3SiO4), g(Sp::H4SiO4));
    // H3SiO4- by H4SiO4 = H3SiO4- + H+ : m(H3)/m(H4) = c3 / h.
    let c3 = k.si1 * g_h4 / g_h3;
    let kp = k.mgco3 * g_mg * g_co3;
    let c1 = k.hco3 * g_co3 / g_hco3;
    let c2 = k.co2 * g_co3 / (g_co2 * aw);

    let at = |ln_h: f64| -> ([f64; N_SP], f64) {
        let h = exp(ln_h);
        let a = 1.0 + c1 * h + c2 * h * h;
        let b = a + mg_t * kp - c_t * kp;
        let disc = sqrt(b * b + 4.0 * a * c_t * kp);
        let u = if b >= 0.0 { 2.0 * c_t * kp / (b + disc) } else { (-b + disc) / (2.0 * a) };
        let x = u / kp;
        let y = mg_t / (1.0 + u);
        let hco3 = x * c1 * h;
        let co2 = x * c2 * h * h;
        let mgco3 = u * y;
        let mh = h / g_h;
        let moh = k.kw * aw / (h * g_oh);
        let m_h4 = si_t / (1.0 + c3 / h);
        let m_h3 = m_h4 * c3 / h;
        let mut m = [0.0; N_SP];
        m[Sp::Na as usize] = na;
        m[Sp::K as usize] = kk;
        m[Sp::Mg as usize] = y;
        m[Sp::Ca as usize] = ca;
        m[Sp::H as usize] = mh;
        m[Sp::Cl as usize] = cl;
        m[Sp::SO4 as usize] = s_t;
        m[Sp::HCO3 as usize] = hco3;
        m[Sp::CO3 as usize] = x;
        m[Sp::OH as usize] = moh;
        m[Sp::CO2 as usize] = co2;
        m[Sp::MgCO3 as usize] = mgco3;
        m[Sp::H3SiO4 as usize] = m_h3;
        m[Sp::H4SiO4 as usize] = m_h4;
        let mut resid = na + kk + 2.0 * y + 2.0 * ca + mh - (cl + 2.0 * s_t + hco3 + 2.0 * x + moh + m_h3);
        // ANOXIC v3: a sea vector's borate and the charge of its minor ions (`Bulk::from_sea`; both zero for every other brine, which
        // then take nothing here)
        let (b_t, minor) = (extra[0], extra[1]);
        if b_t > 0.0 || minor != 0.0 {
            // per mole of B(OH)3: B(OH)4- cb / h, CaB(OH)4+ cca m(Ca) / h, MgB(OH)4+ cmg m(Mg) / h; the pairs taken from the free Ca++ and
            // Mg++ (judgment: the Mg++ the carbonate pair sees is the free Mg++ before the borate pair takes its 1e-3 of it)
            let g3 = g(Sp::BOH3);
            let cb = k.boh4 * aw * g3 / g(Sp::BOH4);
            let cca = k.caboh4 * aw * g3 * g(Sp::Ca) / g(Sp::CaBOH4);
            let cmg = k.mgboh4 * aw * g3 * g(Sp::Mg) / g(Sp::MgBOH4);
            let b3 = b_t / (1.0 + (cb + cca * ca + cmg * y) / h);
            let (boh4, cab, mgb) = (b3 * cb / h, b3 * cca * ca / h, b3 * cmg * y / h);
            m[Sp::BOH4 as usize] = boh4;
            m[Sp::BOH3 as usize] = b3;
            m[Sp::CaBOH4 as usize] = cab;
            m[Sp::MgBOH4 as usize] = mgb;
            m[Sp::Ca as usize] = ca - cab;
            m[Sp::Mg as usize] = y - mgb;
            // each pair puts one charge where its cation had two: the charge falls by its moles, as a borate ion's
            resid += minor - boh4 - cab - mgb;
        }
        (m, resid)
    };

    let ln_h = bisect_ln_h(|x| at(x).1, hint);
    (at(ln_h).0, ln_h)
}

/// The root in ln a(H+) of a charge residual that rises with it, by bisection over the bounds, or
/// over a bracket of one around `hint` (the answer of a neighbouring brine, which is where it nearly
/// always is: it takes about half the steps) when that brackets the root. The steps stop where the
/// bracket is a unit in the last place wide.
fn bisect_ln_h(resid: impl Fn(f64) -> f64, hint: Option<f64>) -> f64 {
    let (mut lo, mut hi) = (LN_H_LO, LN_H_HI);
    if let Some(h0) = hint {
        let (a, b) = (h0 - 1.0, h0 + 1.0);
        if a > lo && b < hi && resid(a) <= 0.0 && resid(b) > 0.0 {
            lo = a;
            hi = b;
        }
    }
    for _ in 0..BISECT_STEPS {
        let mid = 0.5 * (lo + hi);
        if mid <= lo || mid >= hi {
            break;
        }
        if resid(mid) > 0.0 {
            hi = mid;
        } else {
            lo = mid;
        }
    }
    0.5 * (lo + hi)
}

/// The same, for a brine in equilibrium with a gas phase that holds its CO2 at
/// activity `ln_a_co2` (ln of the activity of CO2(aq), by Henry's law): the carbon
/// total is not given, it is what the equilibrium takes. With x the free CO3--,
/// m(CO2) = x c2 h^2 is fixed, so x = m(CO2) / (c2 h^2) and the rest follows
/// (HCO3 = x c1 h, the Mg pair with u = kp x, y = Mg / (1 + u)); the charge residual
/// still rises monotonically with h and is bisected. The carbon total comes out as
/// the sum of the carbonate species (`carbon_molality`).
fn species_open(tot: &[f64; N_COMP], extra: &[f64; 2], lng: &[f64; N_SP], ln_aw: f64, k: &AqK, ln_a_co2: f64, hint: Option<f64>) -> ([f64; N_SP], f64) {
    let g = |s: Sp| exp(lng[s as usize]);
    let aw = exp(ln_aw);
    let (g_h, g_oh, g_hco3, g_co3, g_co2, g_mg) = (g(Sp::H), g(Sp::OH), g(Sp::HCO3), g(Sp::CO3), g(Sp::CO2), g(Sp::Mg));
    let (na, kk, mg_t, ca, cl, s_t, si_t) = (tot[0], tot[1], tot[2], tot[3], tot[4], tot[5], tot[7]);
    let (g_h3, g_h4) = (g(Sp::H3SiO4), g(Sp::H4SiO4));
    let c3 = k.si1 * g_h4 / g_h3;
    let kp = k.mgco3 * g_mg * g_co3;
    let c1 = k.hco3 * g_co3 / g_hco3;
    let c2 = k.co2 * g_co3 / (g_co2 * aw);
    let co2 = exp(ln_a_co2) / g_co2;
    let at = |ln_h: f64| -> ([f64; N_SP], f64) {
        let h = exp(ln_h);
        let x = co2 / (c2 * h * h);
        let u = kp * x;
        let y = mg_t / (1.0 + u);
        let hco3 = x * c1 * h;
        let mgco3 = u * y;
        let mh = h / g_h;
        let moh = k.kw * aw / (h * g_oh);
        let m_h4 = si_t / (1.0 + c3 / h);
        let m_h3 = m_h4 * c3 / h;
        let mut m = [0.0; N_SP];
        m[Sp::Na as usize] = na;
        m[Sp::K as usize] = kk;
        m[Sp::Mg as usize] = y;
        m[Sp::Ca as usize] = ca;
        m[Sp::H as usize] = mh;
        m[Sp::Cl as usize] = cl;
        m[Sp::SO4 as usize] = s_t;
        m[Sp::HCO3 as usize] = hco3;
        m[Sp::CO3 as usize] = x;
        m[Sp::OH as usize] = moh;
        m[Sp::CO2 as usize] = co2;
        m[Sp::MgCO3 as usize] = mgco3;
        m[Sp::H3SiO4 as usize] = m_h3;
        m[Sp::H4SiO4 as usize] = m_h4;
        let mut resid = na + kk + 2.0 * y + 2.0 * ca + mh - (cl + 2.0 * s_t + hco3 + 2.0 * x + moh + m_h3);
        // ANOXIC v3: a sea vector's borate and the charge of its minor ions (`Bulk::from_sea`; both zero for every other brine, which
        // then take nothing here)
        let (b_t, minor) = (extra[0], extra[1]);
        if b_t > 0.0 || minor != 0.0 {
            // per mole of B(OH)3: B(OH)4- cb / h, CaB(OH)4+ cca m(Ca) / h, MgB(OH)4+ cmg m(Mg) / h; the pairs taken from the free Ca++ and
            // Mg++ (judgment: the Mg++ the carbonate pair sees is the free Mg++ before the borate pair takes its 1e-3 of it)
            let g3 = g(Sp::BOH3);
            let cb = k.boh4 * aw * g3 / g(Sp::BOH4);
            let cca = k.caboh4 * aw * g3 * g(Sp::Ca) / g(Sp::CaBOH4);
            let cmg = k.mgboh4 * aw * g3 * g(Sp::Mg) / g(Sp::MgBOH4);
            let b3 = b_t / (1.0 + (cb + cca * ca + cmg * y) / h);
            let (boh4, cab, mgb) = (b3 * cb / h, b3 * cca * ca / h, b3 * cmg * y / h);
            m[Sp::BOH4 as usize] = boh4;
            m[Sp::BOH3 as usize] = b3;
            m[Sp::CaBOH4 as usize] = cab;
            m[Sp::MgBOH4 as usize] = mgb;
            m[Sp::Ca as usize] = ca - cab;
            m[Sp::Mg as usize] = y - mgb;
            // each pair puts one charge where its cation had two: the charge falls by its moles, as a borate ion's
            resid += minor - boh4 - cab - mgb;
        }
        (m, resid)
    };
    let ln_h = bisect_ln_h(|x| at(x).1, hint);
    (at(ln_h).0, ln_h)
}

/// The carbon of a speciation, mol/kg of water: the carbonate species.
pub fn carbon_molality(s: &Speciation) -> f64 {
    s.m[Sp::CO3 as usize] + s.m[Sp::HCO3 as usize] + s.m[Sp::CO2 as usize] + s.m[Sp::MgCO3 as usize]
}

/// ln of the activity of CO2(aq) in equilibrium with CO2 gas at `p_atm` atmospheres
/// at 25 C: the database's CO2(g) = CO2 (pitzer.dat 475-477, log K -1.465 at
/// 25 C, from the -analytic there) with the fugacity of the gas its pressure.
/// judgment: the fugacity coefficient is 1 (the database's Peng-Robinson one is
/// within a part in a thousand of it at a few thousand ppm).
pub fn ln_a_co2_of(p_atm: f64) -> f64 {
    log_k_25(&K_CO2G) * LN10 + log(p_atm)
}

/// CO2(g) = CO2 (pitzer.dat 476-478: log_k -1.465 on 477, the -analytic on 478
/// replaces it).
const K_CO2G: K = K::Analytic([11.74, -2.7311e-2, -4091.3, 0.0, 5.875e5, 2.307e-5], 478);

/// Speciate a brine (its water must be positive), starting the activity coefficients from `ln_gamma0`
/// (zero is a cold start; the last answer of a neighbouring brine converges
/// in a pass or two). The answer does not depend on the start beyond
/// `GAMMA_TOL`.
pub fn speciate_from(b: &Bulk, ln_gamma0: &[f64; N_SP]) -> Speciation {
    speciate_gas(b, ln_gamma0, None)
}

/// `speciate_from` for a brine held at CO2 activity `gas` (`ln_a_co2_of`; the carbon of
/// `b` is then ignored) or, with `None`, closed.
pub fn speciate_gas(b: &Bulk, ln_gamma0: &[f64; N_SP], gas: Option<f64>) -> Speciation {
    speciate_gas_h(b, ln_gamma0, gas, None)
}

/// `speciate_gas` that looks for the pH first near `hint` (the ln a(H+) of a neighbouring brine).
pub fn speciate_gas_h(b: &Bulk, ln_gamma0: &[f64; N_SP], gas: Option<f64>, hint: Option<f64>) -> Speciation {
    speciate_k(b, ln_gamma0, gas, hint, &aq_k())
}

/// `speciate_gas_h` with the equilibrium constants `k` (25 C's, `aq_k`, or `aq_k_at`'s).
fn speciate_k(b: &Bulk, ln_gamma0: &[f64; N_SP], gas: Option<f64>, hint: Option<f64>, k: &AqK) -> Speciation {
    let kg = b.kg();
    let mut tot = [0.0; N_COMP];
    for k in 0..N_COMP {
        tot[k] = if b.n[k] > 0.0 { b.n[k] / kg } else { 0.0 };
    }
    let extra = [if b.boron > 0.0 { b.boron / kg } else { 0.0 }, b.minor_eq / kg];
    let k = *k;
    let mut lng = *ln_gamma0;
    let mut ln_aw = 0.0;
    let mut out = (pitzer(&[0.0; N_SP]), [0.0; N_SP], 0.0);
    let mut hint = hint;
    for _ in 0..GAMMA_ITER {
        let (m, ln_h) = match gas {
            None => species_given(&tot, &extra, &lng, ln_aw, &k, hint),
            Some(ln_a) => species_open(&tot, &extra, &lng, ln_aw, &k, ln_a, hint),
        };
        hint = Some(ln_h);
        let pz = pitzer(&m);
        let mut delta = (pz.ln_aw - ln_aw).abs();
        for s in 0..N_SP {
            delta = delta.max((pz.ln_gamma[s] - lng[s]).abs());
        }
        lng = pz.ln_gamma;
        ln_aw = pz.ln_aw;
        out = (pz, m, ln_h);
        if delta < GAMMA_TOL {
            break;
        }
    }
    let (pz, m, ln_h) = out;
    Speciation { m, ln_gamma: pz.ln_gamma, ln_aw: pz.ln_aw, osmotic: pz.osmotic, ionic: pz.ionic, ln_a_h: ln_h, minor: extra[1] }
}

/// ANOXIC v3: THE SEA'S ONE CHEMISTRY. A sea vector (`Bulk::from_sea`: its minor ions and borate) speciated at `t_k`: the database's
/// equilibrium constants at that temperature (`aq_k_at`, pitzer.dat's -analytic expressions), closed at its own carbon or, with
/// `p_co2_atm`, held at that CO2 (the carbon is then what the equilibrium takes, `carbon_molality`).
/// judgment: the Pitzer interaction parameters and A_phi stay at 25 C (`T_REF`; brine.rs reads each line's first number only): their
/// temperature terms move the activity coefficients by a few per cent over 0-25 C, the constants' by orders of magnitude more.
pub fn speciate_sea(brine: &[i64; N_EL], water_mol: i64, t_k: f64, p_co2_atm: Option<f64>) -> Speciation {
    let b = Bulk::from_sea(brine, water_mol);
    let gas = p_co2_atm.map(|p| log_k_at(&K_CO2G, t_k) * LN10 + log(p));
    speciate_k(&b, &[0.0; N_SP], gas, None, &aq_k_at(t_k))
}

/// ANOXIC v3: the sea vector's total alkalinity in the Guide's sense, mol/kg of water, from a `speciate_sea` speciation: HCO3- +
/// 2 CO3-- + 2 MgCO3 + B(OH)4- + CaB(OH)4+ + MgB(OH)4+ + OH- + H3SiO4- - H+ (the free scale).
pub fn total_alkalinity(s: &Speciation) -> f64 {
    let m = |q: Sp| s.m[q as usize];
    m(Sp::HCO3) + 2.0 * m(Sp::CO3) + 2.0 * m(Sp::MgCO3) + m(Sp::BOH4) + m(Sp::CaBOH4) + m(Sp::MgBOH4) + m(Sp::OH) + m(Sp::H3SiO4) - m(Sp::H)
}

/// Speciate a brine from a cold start.
pub fn speciate(b: &Bulk) -> Speciation {
    speciate_from(b, &[0.0; N_SP])
}

// ---------------------------------------------------------------------------
// Saturation
// ---------------------------------------------------------------------------

/// log10 of the ion activity product of `salt` in the speciated brine,
/// activity of water to the power of its hydration water included. Negative
/// infinity if an ion the salt needs is absent.
pub fn log_iap(salt: Salt, s: &Speciation) -> f64 {
    let d = salt.def();
    let mut ln_iap = 0.0;
    for k in 0..N_COMP {
        let nu = d.nu[k] as f64;
        if nu > 0.0 {
            let m = s.m[SP_OF[k] as usize];
            if m <= 0.0 {
                return f64::NEG_INFINITY;
            }
            ln_iap += nu * (log(m) + s.ln_gamma[SP_OF[k] as usize]);
        }
    }
    ln_iap += d.water as f64 * s.ln_aw;
    ln_iap += d.q as f64 * s.ln_a_h;
    ln_iap / LN10
}

/// The species of `SaltDef::nu`, in its order.
const SP_OF: [Sp; N_COMP] = [Sp::Na, Sp::K, Sp::Mg, Sp::Ca, Sp::Cl, Sp::SO4, Sp::CO3, Sp::H4SiO4];

/// ln of the activity of each species a salt is made of (`SP_OF`): the logarithms a sweep over all
/// the salts would take again and again (negative infinity where the species is absent).
fn ln_activities(s: &Speciation) -> [f64; N_COMP] {
    let mut act = [f64::NEG_INFINITY; N_COMP];
    for k in 0..N_COMP {
        let m = s.m[SP_OF[k] as usize];
        if m > 0.0 {
            act[k] = log(m) + s.ln_gamma[SP_OF[k] as usize];
        }
    }
    act
}

/// `saturation_index` from `ln_activities` (the same sum, in the same order).
fn saturation_index_act(salt: Salt, act: &[f64; N_COMP], s: &Speciation) -> f64 {
    let d = salt.def();
    let mut ln_iap = 0.0;
    for k in 0..N_COMP {
        let nu = d.nu[k] as f64;
        if nu > 0.0 {
            if act[k] == f64::NEG_INFINITY {
                return f64::NEG_INFINITY;
            }
            ln_iap += nu * act[k];
        }
    }
    ln_iap += d.water as f64 * s.ln_aw;
    ln_iap += d.q as f64 * s.ln_a_h;
    ln_iap / LN10 - salt.log_k()
}

/// Saturation index log10(IAP / K) of `salt` (zero at saturation, positive
/// supersaturated).
pub fn saturation_index(salt: Salt, s: &Speciation) -> f64 {
    log_iap(salt, s) - salt.log_k()
}

/// The saturation index of every salt (in `Salt::ALL` order) of a brine.
pub fn saturation_indices(brine: &[i64; N_EL], water_mol: i64) -> [f64; N_SALT] {
    let sp = speciate(&Bulk::from_brine(brine, water_mol));
    let mut si = [0.0; N_SALT];
    for (i, s) in Salt::ALL.iter().enumerate() {
        si[i] = saturation_index(*s, &sp);
    }
    si
}

/// Speciate the brine and water of the book.
pub fn speciation(brine: &[i64; N_EL], water_mol: i64) -> Speciation {
    speciate(&Bulk::from_brine(brine, water_mol))
}

// ---------------------------------------------------------------------------
// Brines of the book
// ---------------------------------------------------------------------------

/// Write the brine's oxygen and hydrogen from its eight components: O = 4 S
/// + 3 C + 2 Si, H = 2 C - E with E = Na + K + 2 Mg + 2 Ca - Cl - 2 S (the
/// module documentation says why: silica is SiO2 on top of the water, its
/// ionisation is alkalinity like the carbonate's, and E is whatever the
/// strong ions leave). Returns false when E exceeds 2 C (a brine whose
/// alkalinity is more than its carbonate can carry: hydroxide or silicate
/// alkalinity); H is then negative, the water's own hydrogen taken as H+
/// off the brine, and the book keeps it as the number it is.
pub fn dress(brine: &mut [i64; N_EL]) -> bool {
    let g = |e: El| brine[e as usize] as i128;
    let strong = g(El::Na) + g(El::K) + 2 * g(El::Mg) + 2 * g(El::Ca) - g(El::Cl) - 2 * g(El::S);
    let o = 4 * g(El::S) + 3 * g(El::C) + 2 * g(El::Si);
    let h = 2 * g(El::C) - strong;
    brine[El::O as usize] = o as i64;
    brine[El::H as usize] = h as i64;
    h >= 0
}

/// The Reference Composition of Practical Salinity `sp` (TEOS-10, `sea`) as
/// a brine of `water_mol` moles of water: whole moles per component at the
/// reference molalities.
///
/// judgment: the book has no Br, Sr, F or B. Br-, F- and B(OH)4- count as
/// chloride and Sr++ as calcium, which keeps the sea electroneutral and the
/// carbonate alkalinity (E) exactly the reference sample's HCO3- + 2 CO3--
/// + OH-: Cl +0.17%, Ca +0.9%, and the borate alkalinity (about 4% of the
/// total) is dropped. Total carbon is HCO3- + CO3-- + CO2.
pub fn reference_brine(sp: f64, water_mol: i64) -> [i64; N_EL] {
    let n = sea::composition(sp);
    // Per kg of water, not of solution.
    let per_water = 1.0 / (1.0 - sea::reference_salinity(sp) / 1000.0);
    let kg = water_mol as f64 / MOL_PER_KG;
    let mol = |x: f64| (x * per_water * kg).round() as i64;
    use sea::Sol as S;
    let ix = |s: S| n[s as usize];
    let mut b = [0i64; N_EL];
    b[El::Na as usize] = mol(ix(S::Na));
    b[El::K as usize] = mol(ix(S::K));
    b[El::Mg as usize] = mol(ix(S::Mg));
    b[El::Ca as usize] = mol(ix(S::Ca) + ix(S::Sr));
    b[El::Cl as usize] = mol(ix(S::Cl) + ix(S::Br) + ix(S::F) + ix(S::BOH4));
    b[El::S as usize] = mol(ix(S::SO4));
    b[El::C as usize] = mol(ix(S::HCO3) + ix(S::CO3) + ix(S::CO2));
    dress(&mut b);
    b
}

// ---------------------------------------------------------------------------
// Evaporation
// ---------------------------------------------------------------------------

/// The relative size of one evaporation step: a step takes this fraction of
/// the water present (at least one mole). judgment: 0.25% in concentration
/// gives a concentration factor at which a salt first appears to a quarter
/// of a percent, and a few thousand steps from seawater to bittern.
pub const STEP_REL: f64 = 0.0025;
/// A salt is laid when its saturation index exceeds this. judgment: numerical
/// control; the whole-mole rounding of what is laid dominates it.
pub const SI_TOL: f64 = 1e-9;
/// Settling passes per step before the brine is left as it is.
const MAX_SWEEPS: usize = 400;
/// The ionic strength, mol/kg, past which the evaporation stops. judgment:
/// the parameters were fitted to saturated solutions of the single salts and
/// their mixtures, whose ionic strengths top out near 20 (bischofite, 5.8 m
/// MgCl2, is I = 17); past 25 the brine is outside the data, and a brine that
/// no table salt can thin (the Mg and SO4 of `evaporate`) would run to
/// absurd values.
pub const I_MAX: f64 = 25.0;
/// Iterations of the extent solver per salt.
const MAX_ROOT: usize = 60;

/// One whole-mole change of the solid: `mol` moles of `salt` laid (positive)
/// or taken back into solution (negative, equilibrium mode), with the water
/// left afterwards.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Event {
    pub salt: Salt,
    pub mol: i64,
    pub water_after: i64,
}

/// What an evaporation did.
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct Evaporation {
    /// Net moles of each salt laid, in `Salt` order, none zero.
    pub laid: Vec<(Salt, i64)>,
    /// Every laying and redissolving, in order.
    pub events: Vec<Event>,
    /// Moles of H2O that left as vapour.
    pub water_removed: i64,
    /// Moles of CO2 the brine took from the gas it was held with (negative: gave
    /// to it); zero for a closed brine. The book then adds C and 2 O of it per mole.
    pub co2_in: i64,
}

fn si_after(bulk: &Bulk, salt: Salt, xi: f64, guess: &[f64; N_SP], gas: Option<f64>, hint: Option<f64>) -> (f64, [f64; N_SP]) {
    let d = salt.def();
    let mut b = *bulk;
    for k in 0..N_COMP {
        b.n[k] -= d.nu[k] as f64 * xi;
    }
    b.water -= d.store_water() as f64 * xi;
    if b.water <= 1.0 {
        return (f64::NEG_INFINITY, *guess);
    }
    let sp = speciate_gas_h(&b, guess, gas, hint);
    (saturation_index(salt, &sp), sp.ln_gamma)
}

/// The most of `salt` (formula units, real) the bulk can give up: every
/// component it holds and half the water.
fn xi_limit(bulk: &Bulk, salt: Salt) -> f64 {
    let d = salt.def();
    let mut lim = f64::INFINITY;
    for k in 0..N_COMP {
        if d.nu[k] > 0 {
            lim = lim.min(bulk.n[k] / d.nu[k] as f64);
        }
    }
    if d.store_water() > 0 {
        lim = lim.min(0.5 * bulk.water / d.store_water() as f64);
    }
    lim
}

/// d(saturation index)/d(moles laid) in an ideal solution, magnitude: the sum
/// of nu / n over the salt's components, over ln 10.
fn ideal_slope(bulk: &Bulk, salt: Salt) -> f64 {
    let d = salt.def();
    let mut slope = 0.0;
    for k in 0..N_COMP {
        if d.nu[k] > 0 {
            slope += d.nu[k] as f64 / bulk.n[k].max(1e-30);
        }
    }
    slope / LN10
}

/// Extent (formula units, real) of laying (positive) or redissolving
/// (negative, at most `held`) `salt` that takes the brine back to saturation.
/// Illinois regula falsi on the saturation index, bracketed from the ideal-
/// solution estimate; a fixed iteration cap.
fn extent(bulk: &Bulk, salt: Salt, si0: f64, held: f64, guess: &[f64; N_SP], gas: Option<f64>, hint: Option<f64>) -> f64 {
    let mut lng = *guess;
    let mut f = |xi: f64| -> f64 {
        let (si, g) = si_after(bulk, salt, xi, &lng, gas, hint);
        if si.is_finite() {
            lng = g;
        }
        si
    };
    let slope = ideal_slope(bulk, salt);
    if si0 > 0.0 {
        let lim = xi_limit(bulk, salt) * (1.0 - 1e-6);
        let mut hi = (2.0 * si0 / slope).min(lim);
        let mut fh = f(hi);
        while fh > 0.0 && hi < lim {
            hi = (hi * 2.0).min(lim);
            fh = f(hi);
        }
        if fh >= 0.0 {
            return hi;
        }
        root(&mut f, 0.0, si0, hi, fh)
    } else {
        let lim = held.min(-2.0 * si0 / slope);
        let mut lo = -lim;
        let mut fl = f(lo);
        while fl < 0.0 && -lo < held {
            lo = (lo * 2.0).max(-held);
            fl = f(lo);
        }
        if fl <= 0.0 {
            return lo;
        }
        root(&mut f, lo, fl, 0.0, si0)
    }
}

/// Illinois regula falsi: a root of `f` between `a` and `b`, where `fa` and
/// `fb` have opposite signs.
fn root(f: &mut impl FnMut(f64) -> f64, mut a: f64, mut fa: f64, mut b: f64, mut fb: f64) -> f64 {
    let mut side = 0i32;
    let mut c = 0.5 * (a + b);
    for _ in 0..MAX_ROOT {
        c = (fa * b - fb * a) / (fa - fb);
        let fc = f(c);
        if fc.abs() < 1e-11 {
            return c;
        }
        if fc * fb > 0.0 {
            b = c;
            fb = fc;
            if side == -1 {
                fa *= 0.5;
            }
            side = -1;
        } else {
            a = c;
            fa = fc;
            if side == 1 {
                fb *= 0.5;
            }
            side = 1;
        }
    }
    c
}

/// Most formula units of `salt` the integer book can give up, or take
/// back. Positive laying: limited by every component, by the oxygen the
/// brine carries and by the water of hydration (at least one mole of water
/// stays).
fn capacity(brine: &[i64; N_EL], water: i64, salt: Salt, gas: bool) -> i64 {
    let d = salt.def();
    let mut cap = i64::MAX;
    for k in 0..N_COMP {
        // a brine held with a gas has the carbon the gas gives it: what a salt takes of it is
        // given back at the next exchange, so it does not limit the salt
        if d.nu[k] > 0 && !(gas && k == C_CO3) {
            cap = cap.min(brine[COMP[k] as usize] / d.nu[k] as i64);
        }
    }
    let o = salt.brine_oxygen();
    if o > 0 && !gas {
        cap = cap.min(brine[El::O as usize] / o);
    }
    if d.store_water() > 0 {
        cap = cap.min((water - 1).max(0) / d.store_water());
    }
    cap.max(0)
}

/// Take (`dn` > 0) or give (`dn` < 0) moles of CO2 from the gas a brine is held with: the
/// carbon, the oxygen the brine's convention gives it (3 per C) and the hydrogen (2 per C), of
/// which one O and two H are the water the CO2 hydrates with (`water`).
fn exchange_co2(brine: &mut [i64; N_EL], water: &mut i64, dn: i64) {
    brine[El::C as usize] += dn;
    brine[El::O as usize] += 3 * dn;
    brine[El::H as usize] += 2 * dn;
    *water -= dn;
}

/// Lay (`n` > 0) or redissolve (`n` < 0) whole moles of a salt in the book.
fn apply(brine: &mut [i64; N_EL], water: &mut i64, salt: Salt, n: i64) {
    let d = salt.def();
    for k in 0..N_COMP {
        brine[COMP[k] as usize] -= n * d.nu[k] as i64;
    }
    brine[El::O as usize] -= n * salt.brine_oxygen();
    brine[El::H as usize] -= n * d.q as i64;
    *water -= n * d.store_water();
}

/// The salts of `set` in `Salt` order, no repeats.
fn order(set: &[Salt]) -> Vec<Salt> {
    let mut v = set.to_vec();
    v.sort();
    v.dedup();
    v
}

/// Bring the brine to saturation with every salt of `salts`: lay each that is
/// supersaturated (most supersaturated first), back to saturation, in whole
/// moles; with `redissolve` also take back any laid salt that has become
/// undersaturated. A salt whose excess is under one mole waits.
fn settle(
    brine: &mut [i64; N_EL],
    water: &mut i64,
    salts: &[Salt],
    redissolve: bool,
    held: &mut [i64; N_SALT],
    events: &mut Vec<Event>,
    lng: &mut [f64; N_SP],
    gas: Option<f64>,
    co2_in: &mut i64,
) -> f64 {
    let mut blocked = [false; N_SALT];
    let mut ionic = 0.0;
    let mut h_hint: Option<f64> = None;
    for _ in 0..MAX_SWEEPS {
        let mut bulk = Bulk::from_brine(brine, *water);
        let mut sp = speciate_gas_h(&bulk, lng, gas, h_hint);
        if gas.is_some() {
            // the brine takes or gives the CO2 that holds it at the gas's: whole moles
            let dn = (carbon_molality(&sp) * bulk.kg() - brine[El::C as usize] as f64).round() as i64;
            if dn != 0 && *water - dn >= 2 {
                exchange_co2(brine, water, dn);
                *co2_in += dn;
                // the speciation does not depend on the brine's carbon (the gas sets it), only on the water,
                // which the exchange moved by dn moles: it is taken again only if that is more than a part
                // in 1e8 (the next sweep takes it again anyway)
                if (dn.unsigned_abs() as f64) > 1.0e-8 * *water as f64 {
                    bulk = Bulk::from_brine(brine, *water);
                    sp = speciate_gas_h(&bulk, &sp.ln_gamma, gas, Some(sp.ln_a_h));
                } else {
                    bulk = Bulk::from_brine(brine, *water);
                }
            }
        }
        *lng = sp.ln_gamma;
        ionic = sp.ionic;
        h_hint = Some(sp.ln_a_h);
        let act = ln_activities(&sp);
        // The salt furthest from saturation, in whichever direction it may go.
        let mut best: Option<(Salt, f64, f64)> = None;
        for &s in salts {
            if blocked[s as usize] {
                continue;
            }
            let si = saturation_index_act(s, &act, &sp);
            let score = if si > SI_TOL {
                si
            } else if redissolve && held[s as usize] > 0 && si < -SI_TOL {
                -si
            } else {
                continue;
            };
            if best.map_or(true, |(_, sc, _)| score > sc) {
                best = Some((s, score, si));
            }
        }
        let Some((salt, _, si)) = best else { return ionic };
        // A salt whose excess is a small fraction of a mole waits, without
        // the cost of solving for it.
        if si.abs() / ideal_slope(&bulk, salt) < 0.2 {
            blocked[salt as usize] = true;
            continue;
        }
        let xi = extent(&bulk, salt, si, held[salt as usize] as f64, lng, gas, Some(sp.ln_a_h));
        let n = if xi >= 0.0 {
            (xi.floor() as i64).min(capacity(brine, *water, salt, gas.is_some()))
        } else {
            -(((-xi).floor() as i64).min(held[salt as usize]))
        };
        if n == 0 {
            blocked[salt as usize] = true;
            continue;
        }
        apply(brine, water, salt, n);
        held[salt as usize] += n;
        events.push(Event { salt, mol: n, water_after: *water });
        blocked = [false; N_SALT];
    }
    ionic
}

/// Evaporate `frac` of the water (0 <= frac < 1) of a brine in steps of
/// `STEP_REL`, laying the salts of `salts` as they supersaturate. The brine is
/// first brought to saturation (concentration factor 1). With `redissolve`
/// the solid stays in contact with the brine and a salt that becomes
/// unstable (gypsum before anhydrite, glauberite before polyhalite) goes
/// back into solution; without it each salt, once laid, is out of reach
/// (fractional crystallisation).
///
/// The book is exact: the brine and water after, plus the salts laid (their
/// `elements`), plus `water_removed` as H2O, are the brine and water before.
/// The evaporation stops short of `frac` when the brine passes `I_MAX`;
/// `water_removed` and the water left say where.
pub fn evaporate_salts(
    brine: &mut [i64; N_EL],
    water_mol: &mut i64,
    frac: f64,
    salts: &[Salt],
    redissolve: bool,
) -> Evaporation {
    evaporate_salts_gas(brine, water_mol, frac, salts, redissolve, None)
}

/// `evaporate_salts` for a brine held with a CO2 gas at `p_co2` atmospheres (Hardie & Eugster
/// 1970's evaporation "in equilibrium with the atmosphere", 10^-3.5 atm): at every step the
/// brine takes or gives the CO2 that holds its CO2(aq) at Henry's law (`ln_a_co2_of`), so a
/// calcite does not leave its CO2 in a brine short of alkalinity and an alkaline brine finds
/// the pH its carbonate alkalinity and the gas give it. The carbon of `brine` is whatever it is
/// at the start: the first settling takes or gives it to the gas's. `Evaporation::co2_in` is
/// what the gas gave, and the book is exact with it (brine + water + salts + vapour = what
/// began + `co2_in` x CO2). `None` is `evaporate_salts`: the carbonate system closed.
pub fn evaporate_salts_gas(
    brine: &mut [i64; N_EL],
    water_mol: &mut i64,
    frac: f64,
    salts: &[Salt],
    redissolve: bool,
    p_co2: Option<f64>,
) -> Evaporation {
    let gas = p_co2.map(ln_a_co2_of);
    let mut ev = Evaporation::default();
    if !(0.0..1.0).contains(&frac) || *water_mol < 2 {
        return ev;
    }
    let salts = order(salts);
    let total = (frac * *water_mol as f64).floor() as i64;
    let mut held = [0i64; N_SALT];
    let mut lng = [0.0; N_SP];
    let mut ionic = settle(brine, water_mol, &salts, redissolve, &mut held, &mut ev.events, &mut lng, gas, &mut ev.co2_in);
    while ev.water_removed < total && ionic <= I_MAX {
        let dw = ((*water_mol as f64 * STEP_REL).floor() as i64).max(1).min(total - ev.water_removed);
        *water_mol -= dw;
        ev.water_removed += dw;
        ionic = settle(brine, water_mol, &salts, redissolve, &mut held, &mut ev.events, &mut lng, gas, &mut ev.co2_in);
    }
    for s in Salt::ALL {
        if held[s as usize] != 0 {
            ev.laid.push((s, held[s as usize]));
        }
    }
    ev
}

/// Evaporate `frac` of the water of a brine and return the salts of the
/// table laid, by fractional crystallisation: `TABLE_SALTS`, the salts
/// `phase::Phase` holds (calcite, aragonite, gypsum, anhydrite, glauberite,
/// polyhalite, kainite, epsomite, hexahydrite, kieserite, halite, sylvite,
/// carnallite, bischofite). The brine and `water_mol` are updated; the book is
/// exact (brine + water + laid salts, hydration water included, + the water
/// that left = what began).
///
/// judgment: the sodium sulfates (thenardite, mirabilite), bloedite,
/// syngenite, arcanite, glaserite, leonite, schoenite and the lower
/// hydrates of MgCl2 are not in `phase::Phase`, so this does not lay them:
/// their saturation indices rise unchecked and the brine stays richer in Na,
/// K, Mg and SO4 than a sea that laid them would be. `evaporate_salts` lays
/// all of them.
pub fn evaporate(brine: &mut [i64; N_EL], water_mol: &mut i64, frac: f64) -> Vec<(Phase, i64)> {
    let ev = evaporate_salts(brine, water_mol, frac, &TABLE_SALTS, false);
    ev.laid.iter().map(|&(s, n)| (s.phase().expect("a table salt has a phase"), n)).collect()
}

#[cfg(test)]
#[path = "../../../tests/world/chem/brine__tests.rs"]
mod tests;
