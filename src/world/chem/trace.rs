//! Trace-element partitioning: where Li, Be, B, F, Cr, Co, Cu, Zn, Zr, Ag, Sn, Au
//! and Pb go when a melt crystallises and exsolves a fluid. The residual melts and
//! fluids that concentrate them are the road to pegmatite gems and to ore.
//!
//! Sources (the extract is source notes: trace-partitioning.md; every number
//! below is in it, with its page and the status of the copy):
//! - the lattice-strain (Brice) model: Wood & Blundy 1997 (CMP 129:166), Eq. 9-10
//!   (the strain energy and `D_i = D_0 exp(-4 pi E N_A [r0/2 (ri-r0)^2 + (ri-r0)^3/3]
//!   / RT)`), Eq. 12-13 (`K = 750 Zc d^-3` GPa, `E = 1.5 K`), Eq. 14 (the
//!   clinopyroxene M2 site, `E3 = 318.6 + 6.9 P - 0.036 T` GPa), Eq. 15 (`r0 = 0.974
//!   + 0.067 X_Ca(M2) - 0.051 X_Al(M1)` A) and Eq. 34 (the strain-free `D0` of the 3+
//!   cations from `RT ln(D0 X_Mg(M1) / Mg#melt) - 7050 P + 770 P^2 = 88750 - 65.644 T`);
//!   the paper's concluding point 1 (p. 178-179) puts the site modulus linear in the
//!   charge, `E1 = E2 / 2 = E3 / 3`, which is the same `E3 = 1.5 E2` the extract has;
//! - garnet: van Westrenen, Blundy & Wood 1999 (Am. Min. 84:838; Tables 2.5-2.6 of the
//!   thesis chapter) and van Westrenen et al. 2000 (Lithos 53:189; the 3+ X-site
//!   `r0(3+)` and `E(3+)` of the abstract, Tables 3.4-3.5);
//! - mineral/melt D: Davis et al. 2013 (GCA 104:232, Table 13: Cr, Co, Zn in ol, opx,
//!   cpx, grt, spl at 3 GPa), Brenan et al. 1998 (GCA 62:2129; the abstract's ranges
//!   for Li, Be, B in ol/opx/cpx/amphibole), Evensen 2001 (dissertation; Be in a
//!   hydrous haplogranite melt at 200 MPa), and, for F in the micas (11-26, both ABSTRACTS: no Mg' in `Crystal`, so the biotite's range is entered as its geometric mean),
//!   Icenhower & London 1997 (CMP 127:17: biotite/melt D_F 1.5-7.2 over Mg' 21-76) and Price 2007 (GSA Abstracts 39(1):40: muscovite/melt 2.2); lepidolite and the
//!   Li-F micas have none (fluxes.md 1m);
//!   and, from the gap-filling extract (G1-G3): Cannao et al. 2022 (Eur. J. Mineral.
//!   34:35, Table 5: amphibole/andesite melt D of Pb, Li, Be, B, Zn, Cr, Co, Zr), Sun,
//!   Graff & Liang 2017 (GCA 206:273, Table 1: plagioclase Pb, Cu, Zn, Co, Zr), Kiseeva et
//!   al. 2017 (Elements 13:111, Table 2: Pb, Au, Cu in ol, cpx, opx, spl; origin not
//!   stated), Simon et al. 2007 and Englander 2005 (magnetite Au, Cu, Ag);
//! - fluid/melt D: Williams, Candela & Piccoli 1995 (CMP 121:388, Table 2: Cu), Keppler
//!   & Audetat 2025 (GCA 394:182, Table 5: Sn), Cassidy et al. 2022 (Am. Min. 107:1825:
//!   F and Cl), Zajacz et al. (GCA 2008; the Goldschmidt 2006 abstract: Li, Zn, Pb
//!   against salinity), Simon et al. 2007 (Au), Maner 2017 (B);
//! - Boehnke et al. 2013 (Chem. Geol. 351:324, Eq. 2): zircon saturation, as a diagnostic.
//!
//! WHAT IS A D HERE. A concentration ratio by weight, crystal (or fluid) over melt,
//! as the experiments report it.
//!
//! THE MODEL, stated.
//!  1. LATTICE STRAIN where the sources hold the parameters: `brice_d` (Eq. 10) with
//!     the clinopyroxene M2 site (`cpx_*`: Eq. 14, 15, 34, and the charge ladder
//!     E1:E2:E3 = 1:2:3) and the garnet X site (`garnet_*`: r0(3+), E(3+)). Both are for
//!     the 3+ and neighbouring ions of the REE series; none of the thirteen elements
//!     of this chapter is one (the sources' own limit, p. 169: cations of ri <~ 0.95 A
//!     go into M1 as well, so an M2-only fit fails for Li+, Zn2+, Co2+, Zr4+; Be and B
//!     are tetrahedral; Cr3+ is octahedral; Pb2+ and Ag+ have no r0, D0 for any host
//!     in the extract), so the elements' own D's are tabulated.
//!  2. TABULATED D's (`d_mineral_melt`, `d_fluid_melt`), each entry with its source,
//!     conditions and a flag for being used outside them. A range quoted by its source
//!     is entered as its geometric mean (judgment, at its line). Garnet Li, B, Zr are
//!     a table over the grossular content of the X site (the one variable that orders
//!     the seven experiments), ln D linear between them, `None` outside; Be in
//!     plagioclase is Evensen's An31 and holds for An 0.21-0.41 only (`None` outside).
//!  3. NOTHING IS GUESSED. A D with no source is `None`. `partition_step` carries the
//!     element by the phases that have a D and records the (element, phase) pair
//!     (`TraceNotes::unpartitioned`); a phase with no D takes none of the element,
//!     which is "not known", NOT "perfectly incompatible" (no source in the extract
//!     says any of the thirteen is perfectly incompatible). The enrichment of such an
//!     element is the upper bound of the sourced phases alone.
//!  4. THE STEP (`partition_step`): fractional crystallisation with the fluid. The
//!     crystals and the fluid of a step leave the melt as it cools through the step
//!     (the same fractional protocol as the major elements). With `x` the share of the
//!     melt's mass left (mass after / before) and `D_eff` the mass-weighted mean D of
//!     everything that left (crystals and fluid), Rayleigh's `dm/m = D dM/M` integrates
//!     to `n_after = n_before x^D_eff` (`C_after/C_before = x^(D_eff - 1)`); the amount
//!     that left is shared among the crystals and the fluid in the ratio of their
//!     `D_i m_i`. All in whole moles: the share that left is rounded once, the split
//!     is the integer remainder, so crystals + fluid + melt = before, exactly.
//!  5. THE FLUID'S CHEMISTRY: its Cl is the melt's Cl taken in by Cassidy's D_Cl (the
//!     melt's Cl and the fluid's mass say the molality); the chlorine-dependent D's
//!     (Cu, Sn, Li, Zn, Pb) read it. A fluid with no Cl to read gives `None` for them.
//!  6. THE FREEZE (`freeze_split`): the residual melt that freezes in place exsolves
//!     its fluid (second boiling): melt and fluid equilibrate once (batch) and the rest
//!     freezes with the rock.
//!
//! Judgments (the sources print none of these): the geometric mean of a quoted range (or
//! of the two runs nearest the crust path's oxygen fugacity: Cannao's amphibole);
//! the classification of a spinel with more than half magnetite + ulvospinel as magnetite;
//! the log-linear interpolations between two sourced points (Cu, the garnet and
//! cordierite tables, the salinity ranges); the 63 wt% SiO2 (the IUGS andesite/dacite
//! boundary) that picks Cassidy's Kelud (basaltic andesite) or Quizapu (dacite) F and
//! Cl; Keppler & Audetat's Ni-NiO+0.5 slope for Sn (the nearest of their buffers to the
//! crust path's Fe3+/Fe = 0.18); a D used outside its experiments' P-T-composition range
//! is used and listed (`TraceNotes::extrapolated`), not refused.
//!
//! Not in the model, on purpose: mineral saturation (beryl, tourmaline, topaz,
//! spodumene, zircon: the next chapter; `zircon_saturation_zr_ppm` is a diagnostic only,
//! the melt model has no zircon), the sulphide and pyrrhotite phases of Cu, Ag, Au, Pb
//! IN THE CRUST PATH (it has no sulphur solubility law and no sulphide), volatile complexing
//! beyond Cl. MANTLE melting does have a sulphide (11-26): `d_sulphide_melt_info` holds
//! Kiseeva et al.'s sulphide/silicate-melt D's (Cu, Ag, Co, Pb, Au; Zn from Zhang & Li as a
//! caution; none for Sn) and `primary`'s melting columns use them while residual sulphide lasts.
//!
//! Transcendentals go through `libm` only (host and wasm agree).

use super::phase::{atomic_weight, molar_mass, Phase};
use super::thermo::{ss_defs, Equilibrium, SolidSolution, SsCtx, SS_NE};
use crate::world::matter::{El, N_EL};

// ---------------------------------------------------------------------------
// Constants and the element set
// ---------------------------------------------------------------------------

/// The thirteen elements of the chapter: El 23-34 plus Cr.
pub const TRACE_ELS: [El; 13] = [El::Li, El::Be, El::B, El::F, El::Cr, El::Co, El::Cu, El::Zn, El::Zr, El::Ag, El::Sn, El::Au, El::Pb];

/// The elements the engine partitions: the thirteen and Cl (the fluid's own salt, which
/// the chlorine-dependent D's read), Cl first (the fluid's Cl is read by the others).
pub const ENGINE_ELS: [El; 14] = [El::Cl, El::Li, El::Be, El::B, El::F, El::Cr, El::Co, El::Cu, El::Zn, El::Zr, El::Ag, El::Sn, El::Au, El::Pb];

/// Whether `e` is one of the engine's elements.
pub fn is_engine(e: El) -> bool {
    ENGINE_ELS.contains(&e)
}

/// The gas constant, J/mol/K (CODATA 2018).
const R_GAS: f64 = 8.314_462_618;
/// Avogadro's number, 1/mol (SI 2019).
const N_A: f64 = 6.022_140_76e23;

// ---------------------------------------------------------------------------
// The lattice-strain (Brice) model
// ---------------------------------------------------------------------------

/// Wood & Blundy 1997 Eq. 9: the strain energy of putting an ion of radius `ri_a` (A)
/// in a site of strain-free radius `r0_a` (A) and Young's modulus `e_gpa` (GPa), J/mol:
/// `4 pi E N_A [r0/2 (ri-r0)^2 + (ri-r0)^3/3]` (SI inside: Pa and m).
pub fn brice_strain_j_mol(e_gpa: f64, r0_a: f64, ri_a: f64) -> f64 {
    let (e, r0, d) = (e_gpa * 1.0e9, r0_a * 1.0e-10, (ri_a - r0_a) * 1.0e-10);
    4.0 * core::f64::consts::PI * e * N_A * (0.5 * r0 * d * d + d * d * d / 3.0)
}

/// Wood & Blundy 1997 Eq. 10: `D_i = D_0 exp(-dG_strain / RT)`.
pub fn brice_d(d0: f64, e_gpa: f64, r0_a: f64, ri_a: f64, t_k: f64) -> f64 {
    d0 * libm::exp(-brice_strain_j_mol(e_gpa, r0_a, ri_a) / (R_GAS * t_k))
}

/// Wood & Blundy 1997 Eq. 14: the Young's modulus of the clinopyroxene M2 site for a
/// 3+ cation, GPa (P in GPa, T in K).
pub fn cpx_e3_gpa(p_gpa: f64, t_k: f64) -> f64 {
    318.6 + 6.9 * p_gpa - 0.036 * t_k
}

/// The M2 site's modulus for a cation of charge `z` (1, 2 or 3): linear in the charge,
/// `E1 = E2/2 = E3/3` (the paper's concluding point 1; the extract's `E3 = 1.5 E2`).
pub fn cpx_e_gpa(z: u8, p_gpa: f64, t_k: f64) -> f64 {
    cpx_e3_gpa(p_gpa, t_k) * z as f64 / 3.0
}

/// Wood & Blundy 1997 Eq. 15: the clinopyroxene M2 site's strain-free radius, A.
pub fn cpx_r0(x_ca_m2: f64, x_al_m1: f64) -> f64 {
    0.974 + 0.067 * x_ca_m2 - 0.051 * x_al_m1
}

/// Wood & Blundy 1997 Eq. 34: `D_0` of the 3+ cations in clinopyroxene from the
/// pyroxene's `X_Mg(M1)` and the melt's Mg number (P in GPa, T in K).
pub fn cpx_d0_3plus(x_mg_m1: f64, mg_number_melt: f64, p_gpa: f64, t_k: f64) -> f64 {
    let rt_ln = 88750.0 - 65.644 * t_k + 7050.0 * p_gpa - 770.0 * p_gpa * p_gpa;
    mg_number_melt / x_mg_m1 * libm::exp(rt_ln / (R_GAS * t_k))
}

/// The D of a cation of charge `z` and radius `ri_a` in the clinopyroxene M2 site (the
/// pyroxene's `r0_a` and `d0`).
pub fn cpx_d(z: u8, ri_a: f64, d0: f64, r0_a: f64, p_gpa: f64, t_k: f64) -> f64 {
    brice_d(d0, cpx_e_gpa(z, p_gpa, t_k), r0_a, ri_a, t_k)
}

/// van Westrenen et al. 2000 (abstract; extract 1.3): the strain-free radius of the
/// garnet X site for 3+ cations, A, from its end-member fractions (pyrope, grossular,
/// almandine, spessartine, andradite + uvarovite) and the pressure (GPa).
pub fn garnet_r0_3plus(x_py: f64, x_gr: f64, x_alm: f64, x_spes: f64, x_and_uv: f64, p_gpa: f64) -> f64 {
    0.930 * x_py + 0.993 * x_gr + 0.916 * x_alm + 0.946 * x_spes + 1.05 * x_and_uv - 0.005 * (p_gpa - 3.0)
}

/// van Westrenen et al. 2000 (abstract): the Young's modulus of the garnet X site for
/// 3+ cations, GPa, from `r0(3+)`: `3.5e12 (1.38 + r0)^-26.7`.
pub fn garnet_e_3plus_gpa(r0_a: f64) -> f64 {
    3.5e12 * libm::pow(1.38 + r0_a, -26.7)
}

// ---------------------------------------------------------------------------
// The crystals
// ---------------------------------------------------------------------------

/// The kind of mineral a D belongs to.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Kind {
    Olivine,
    Orthopyroxene,
    Clinopyroxene,
    Garnet,
    Spinel,
    Plagioclase,
    AlkaliFeldspar,
    Quartz,
    Muscovite,
    Biotite,
    Amphibole,
    Cordierite,
    Ilmenite,
    Magnetite,
    /// Anything else (a phase with no D in any source here).
    Other,
}

/// A crystal as the D's see it: its kind and the composition the lattice-strain model
/// and the tables read.
#[derive(Clone, Debug, PartialEq)]
pub struct Crystal {
    pub kind: Kind,
    /// Plagioclase: An = Ca/(Ca+Na) of its A site.
    pub an: f64,
    /// Garnet X site: grossular + andradite, almandine, and the rest (pyrope-like).
    pub x_gr: f64,
    pub x_alm: f64,
    pub x_py: f64,
    /// Clinopyroxene sites (`None` if the solution has no such site).
    pub x_ca_m2: Option<f64>,
    pub x_al_m1: Option<f64>,
    pub x_mg_m1: Option<f64>,
}

impl Crystal {
    /// A crystal of `kind` with no further composition.
    pub fn of(kind: Kind) -> Crystal {
        Crystal { kind, an: 0.0, x_gr: 0.0, x_alm: 0.0, x_py: 0.0, x_ca_m2: None, x_al_m1: None, x_mg_m1: None }
    }

    /// A plagioclase of anorthite fraction `an`.
    pub fn plagioclase(an: f64) -> Crystal {
        Crystal { an, ..Crystal::of(Kind::Plagioclase) }
    }

    /// A garnet of X-site fractions.
    pub fn garnet(x_py: f64, x_gr: f64, x_alm: f64) -> Crystal {
        Crystal { x_py, x_gr, x_alm, ..Crystal::of(Kind::Garnet) }
    }

    /// A clinopyroxene of M2 Ca, M1 Al and M1 Mg site fractions.
    pub fn cpx(x_ca_m2: f64, x_al_m1: f64, x_mg_m1: f64) -> Crystal {
        Crystal { x_ca_m2: Some(x_ca_m2), x_al_m1: Some(x_al_m1), x_mg_m1: Some(x_mg_m1), ..Crystal::of(Kind::Clinopyroxene) }
    }

    /// The crystal of a pure mineral (ds62 end-member): the end-members of the series
    /// at their own compositions.
    pub fn from_phase(p: Phase) -> Crystal {
        match p {
            Phase::Forsterite | Phase::Fayalite => Crystal::of(Kind::Olivine),
            Phase::Enstatite | Phase::Ferrosilite => Crystal::of(Kind::Orthopyroxene),
            Phase::Diopside | Phase::Hedenbergite => Crystal::of(Kind::Clinopyroxene),
            Phase::Albite => Crystal::plagioclase(0.0),
            Phase::Anorthite => Crystal::plagioclase(1.0),
            Phase::KFeldspar => Crystal::of(Kind::AlkaliFeldspar),
            Phase::Quartz => Crystal::of(Kind::Quartz),
            Phase::Muscovite => Crystal::of(Kind::Muscovite),
            Phase::Phlogopite | Phase::Annite => Crystal::of(Kind::Biotite),
            Phase::Tremolite | Phase::Pargasite | Phase::Tschermakite => Crystal::of(Kind::Amphibole),
            Phase::Ilmenite => Crystal::of(Kind::Ilmenite),
            Phase::Magnetite => Crystal::of(Kind::Magnetite),
            Phase::Pyrope => Crystal::garnet(1.0, 0.0, 0.0),
            Phase::Almandine => Crystal::garnet(0.0, 0.0, 1.0),
            Phase::Grossular | Phase::Andradite => Crystal::garnet(0.0, 1.0, 0.0),
            _ => Crystal::of(Kind::Other),
        }
    }

    /// The crystal of a solid solution of an equilibrium at `p_kbar`, `t_k`: its kind
    /// from the a-x file's short name (the igneous and the metabasite sets), its
    /// composition from the end-member proportions and, for the clinopyroxene, the
    /// site fractions of its own model.
    pub fn from_solution(s: &SolidSolution, p_kbar: f64, t_k: f64) -> Crystal {
        let pr = |n: &str| s.proportion(n);
        match s.short {
            "ol" => Crystal::of(Kind::Olivine),
            "opx" => Crystal::of(Kind::Orthopyroxene),
            "cpx" | "aug" => {
                let mut c = Crystal::of(Kind::Clinopyroxene);
                if let Some(def) = ss_defs(s.set).iter().find(|d| d.short == s.short) {
                    let ctx = SsCtx::new(s.set, def, p_kbar, t_k);
                    let mut p = [0.0; SS_NE];
                    for (i, slot) in p.iter_mut().enumerate().take(ctx.n) {
                        *slot = pr(ctx.em_name(i));
                    }
                    let (sites, _) = ctx.sites(&p);
                    let site = |name: &str| def.sites.iter().position(|n| *n == name).map(|i| sites[i]);
                    c.x_ca_m2 = site("xCaM2");
                    c.x_al_m1 = site("xAlM1");
                    c.x_mg_m1 = site("xMgM1");
                }
                c
            }
            "g" => {
                // Every garnet end-member of the sets has three X-site cations.
                let x_gr = pr("gr") + pr("andr");
                let x_alm = pr("alm");
                Crystal::garnet((1.0 - x_gr - x_alm).max(0.0), x_gr, x_alm)
            }
            "spl" => {
                // A spinel that is mostly magnetite + ulvospinel is a Ti-magnetite (the oxide of
                // the Cu, Ag, Au sources); otherwise a (chromian) spinel.
                if pr("nmt") + pr("imt") + pr("usp") >= 0.5 { Crystal::of(Kind::Magnetite) } else { Crystal::of(Kind::Spinel) }
            }
            "sp" => Crystal::of(Kind::Spinel),
            "fsp" | "plc" => {
                let (an, ab, san) = (pr("an"), pr("ab"), pr("san"));
                if san > an.max(ab) {
                    Crystal::of(Kind::AlkaliFeldspar)
                } else if an + ab > 0.0 {
                    Crystal::plagioclase(an / (an + ab))
                } else {
                    Crystal::plagioclase(0.0)
                }
            }
            "ilm" => Crystal::of(Kind::Ilmenite),
            "bi" => Crystal::of(Kind::Biotite),
            "amp" | "hb" => Crystal::of(Kind::Amphibole),
            _ => Crystal::of(Kind::Other),
        }
    }
}

/// The crystals of an equilibrium with their labels and masses (g): the pure minerals
/// by their formula masses, the solid solutions by their own masses.
pub fn crystals_of(eq: &Equilibrium, p_kbar: f64, t_k: f64) -> Vec<(String, Crystal, f64)> {
    let mut v: Vec<(String, Crystal, f64)> = eq.phases.iter().map(|&(ph, n)| (format!("{ph:?}"), Crystal::from_phase(ph), n as f64 * molar_mass(ph))).collect();
    v.extend(eq.solutions.iter().map(|s| (s.short.to_string(), Crystal::from_solution(s, p_kbar, t_k), s.mass_g)));
    v
}

// ---------------------------------------------------------------------------
// The mineral/melt D's
// ---------------------------------------------------------------------------

/// How an entry gives its D.
#[derive(Clone, Copy, Debug)]
enum Dv {
    /// One value.
    Const(f64),
    /// Two values quoted by their source (the ends of a range, or two runs), entered as
    /// their geometric mean (judgment).
    Range(f64, f64),
    /// Two sourced points (An, D): ln D linear in the plagioclase's An between them;
    /// no D outside.
    AnLerp([(f64, f64); 2]),
    /// Two sourced points (T in C, D): ln D linear in T between them, held at the
    /// ends outside (judgment).
    LnT([(f64, f64); 2]),
    /// Garnet: (grossular fraction of the X site, D) points: ln D linear between
    /// them; `None` outside the points.
    GarnetGr(&'static [(f64, f64)]),
}

/// One tabulated mineral/melt D.
struct Entry {
    el: El,
    kind: Kind,
    dv: Dv,
    /// The experiments' pressure (GPa) and temperature (C) ranges.
    p_gpa: (f64, f64),
    t_c: (f64, f64),
    /// The plagioclase compositions (An) the entry holds for; outside it there is no D.
    an: Option<(f64, f64)>,
    src: &'static str,
}

/// van Westrenen, Blundy & Wood 1999 Table 2.5 (experiments 8, 11, 12, 13, 14: Py82Gr18,
/// Py84Gr16, Py65Gr35, Py9Gr91, Py60Gr40; 3.0 GPa, 1530-1565 C) and van Westrenen et al.
/// 2000 Table 3.4 (experiments 16 and 18: Py72Gr19Alm9, Py56Gr13Alm31, 1538-1540 C): the
/// garnet/melt D of Li, B and Zr against the grossular fraction of the X site, sorted.
pub const GRT_LI: [(f64, f64); 7] = [(0.13, 0.0084), (0.16, 0.0052), (0.18, 0.018), (0.19, 0.022), (0.35, 0.48), (0.40, 0.38), (0.91, 0.083)];
pub const GRT_B: [(f64, f64); 2] = [(0.16, 0.0060), (0.18, 0.018)];
pub const GRT_ZR: [(f64, f64); 7] = [(0.13, 0.31), (0.16, 0.4), (0.18, 0.3), (0.19, 0.39), (0.35, 3.6), (0.40, 3.1), (0.91, 1.1)];

const DAVIS: &str = "Davis et al. 2013 GCA 104:232, Table 13 (3 GPa, 1460-1475 C, near-solidus garnet peridotite)";
const BRENAN: &str = "Brenan et al. 1998 GCA 62:2129, abstract (1 atm-1.5 GPa, 1000-1350 C, basaltic-andesitic melts)";
const EVENSEN: &str = "Evensen 2001 dissertation, abstract (200 MPa H2O, 650-900 C, haplogranitic melt, trace-level Be)";
const VW: &str = "van Westrenen et al. 1999 Table 2.5 and 2000 Table 3.4 (3.0 GPa, 1530-1565 C, CMAS +- Fe)";
const CANNAO: &str = "Cannao et al. 2022 Eur. J. Mineral. 34:35, Table 5 (1.4 GPa, 1050 C, andesitic melts, dFMQ +1.7 runs 17-8HM and 18-15HM)";
const SUN: &str = "Sun, Graff & Liang 2017 GCA 206:273, Table 1 (0.6 GPa, 1350-1400 C; An86 MORB and An98 picrite)";
const KISEEVA: &str = "Kiseeva et al. 2017 Elements 13:111, Table 2 (D used for mantle melting; origin and conditions not stated)";
const SIMON07: &str = "Simon et al. 2007 GCA 71:1764 p. 1777 (quoting Simon et al. 2003; 800 C, 120 MPa)";
const ICENHOWER97: &str = "Icenhower & London 1997 CMP 127:17 (ABSTRACT only, read through a search summary: biotite/melt D_F 1.5 to 7.2 over biotite Mg' 21 to 76; 200 MPa H2O, 640-680 C, NNO, Spor Mountain F-rich rhyolite; the Mg' function is not read)";
const PRICE07: &str = "Price 2007 GSA Northeastern Section 42nd Meeting, Abstracts with Programs 39(1):40 (ABSTRACT, opened: muscovite/melt D_F 2.2, biotite/melt 2.3; 1 GPa, 850 C, quartz + muscovite partial melting, one run)";
const ENGLANDER: &str = "Englander 2005 MS thesis (Maryland), pp. 79-80 (derived; quoting Jugo 1999, Simon 2003; 800 C, 140 MPa)";

fn table() -> &'static [Entry] {
    const D_P: (f64, f64) = (3.0, 3.0);
    const D_T: (f64, f64) = (1460.0, 1475.0);
    const B_P: (f64, f64) = (0.0, 1.5);
    const B_T: (f64, f64) = (1000.0, 1350.0);
    const E_P: (f64, f64) = (0.2, 0.2);
    const E_T: (f64, f64) = (650.0, 900.0);
    const VW_P: (f64, f64) = (3.0, 3.0);
    const VW_T: (f64, f64) = (1530.0, 1565.0);
    const C_P: (f64, f64) = (1.4, 1.4);
    const C_T: (f64, f64) = (1050.0, 1050.0);
    const S_P: (f64, f64) = (0.6, 0.6);
    const S_T: (f64, f64) = (1350.0, 1400.0);
    const M_P: (f64, f64) = (0.12, 0.14);
    const M_T: (f64, f64) = (800.0, 800.0);
    // Conditions not stated: NaN fails every range test, so the D is always flagged as outside.
    const NO_P: (f64, f64) = (f64::NAN, f64::NAN);
    const NO_T: (f64, f64) = (f64::NAN, f64::NAN);
    macro_rules! e {
        ($el:ident, $kind:ident, $dv:expr, $p:expr, $t:expr, $an:expr, $src:expr) => {
            Entry { el: El::$el, kind: Kind::$kind, dv: $dv, p_gpa: $p, t_c: $t, an: $an, src: $src }
        };
    }
    static TABLE: &[Entry] = &[
        // Davis et al. 2013, Table 13 (average mineral/melt D): Cr, Co, Zn.
        e!(Cr, Olivine, Dv::Const(0.79), D_P, D_T, None, DAVIS),
        e!(Cr, Orthopyroxene, Dv::Const(8.8), D_P, D_T, None, DAVIS),
        e!(Cr, Clinopyroxene, Dv::Const(7.5), D_P, D_T, None, DAVIS),
        e!(Cr, Garnet, Dv::Const(10.2), D_P, D_T, None, DAVIS),
        e!(Cr, Spinel, Dv::Const(54.0), D_P, D_T, None, DAVIS),
        e!(Co, Olivine, Dv::Const(2.37), D_P, D_T, None, DAVIS),
        e!(Co, Orthopyroxene, Dv::Const(1.29), D_P, D_T, None, DAVIS),
        e!(Co, Clinopyroxene, Dv::Const(0.86), D_P, D_T, None, DAVIS),
        e!(Co, Garnet, Dv::Const(0.83), D_P, D_T, None, DAVIS),
        e!(Co, Spinel, Dv::Const(3.0), D_P, D_T, None, DAVIS),
        e!(Zn, Olivine, Dv::Const(0.96), D_P, D_T, None, DAVIS),
        e!(Zn, Orthopyroxene, Dv::Const(0.451), D_P, D_T, None, DAVIS),
        e!(Zn, Clinopyroxene, Dv::Const(0.333), D_P, D_T, None, DAVIS),
        e!(Zn, Garnet, Dv::Const(0.213), D_P, D_T, None, DAVIS),
        e!(Zn, Spinel, Dv::Const(5.2), D_P, D_T, None, DAVIS),
        // Brenan et al. 1998 (abstract): ol, opx, cpx-melt Li 0.1-0.2, Be and B 0.002-0.03.
        e!(Li, Olivine, Dv::Range(0.1, 0.2), B_P, B_T, None, BRENAN),
        e!(Li, Orthopyroxene, Dv::Range(0.1, 0.2), B_P, B_T, None, BRENAN),
        e!(Li, Clinopyroxene, Dv::Range(0.1, 0.2), B_P, B_T, None, BRENAN),
        e!(Be, Olivine, Dv::Range(0.002, 0.03), B_P, B_T, None, BRENAN),
        e!(Be, Orthopyroxene, Dv::Range(0.002, 0.03), B_P, B_T, None, BRENAN),
        e!(Be, Clinopyroxene, Dv::Range(0.002, 0.03), B_P, B_T, None, BRENAN),
        e!(B, Olivine, Dv::Range(0.002, 0.03), B_P, B_T, None, BRENAN),
        e!(B, Orthopyroxene, Dv::Range(0.002, 0.03), B_P, B_T, None, BRENAN),
        e!(B, Clinopyroxene, Dv::Range(0.002, 0.03), B_P, B_T, None, BRENAN),
        // Amphibole: Cannao et al. 2022 Table 5, the two runs at dFMQ +1.7 (the crust path's NNO is
        // 1.0 log unit from them, 3.3 from their reduced runs: judgment), geometric mean of the two;
        // Ti-pargasite and kaersutite from 1.4 GPa andesitic melts. (Brenan's amphibole B, about
        // 0.02, is ten times lower than Cannao's 0.11-0.38; the table with its runs is used.)
        e!(Pb, Amphibole, Dv::Range(0.091, 0.064), C_P, C_T, None, CANNAO),
        e!(Li, Amphibole, Dv::Range(0.314, 0.257), C_P, C_T, None, CANNAO),
        e!(Be, Amphibole, Dv::Range(0.306, 0.347), C_P, C_T, None, CANNAO),
        e!(B, Amphibole, Dv::Range(0.316, 0.375), C_P, C_T, None, CANNAO),
        e!(Zn, Amphibole, Dv::Range(1.020, 0.923), C_P, C_T, None, CANNAO),
        e!(Cr, Amphibole, Dv::Range(6.636, 37.04), C_P, C_T, None, CANNAO),
        e!(Co, Amphibole, Dv::Range(6.339, 4.285), C_P, C_T, None, CANNAO),
        e!(Zr, Amphibole, Dv::Range(0.394, 0.250), C_P, C_T, None, CANNAO),
        // Sun, Graff & Liang 2017 Table 1: plagioclase An86 (1350 C) and An98 (1400 C) at 0.6 GPa.
        e!(Pb, Plagioclase, Dv::AnLerp([(0.86, 0.134), (0.98, 0.102)]), S_P, S_T, None, SUN),
        e!(Cu, Plagioclase, Dv::AnLerp([(0.86, 0.14), (0.98, 0.08)]), S_P, S_T, None, SUN),
        e!(Zn, Plagioclase, Dv::AnLerp([(0.86, 0.082), (0.98, 0.019)]), S_P, S_T, None, SUN),
        e!(Co, Plagioclase, Dv::AnLerp([(0.86, 0.086), (0.98, 0.019)]), S_P, S_T, None, SUN),
        e!(Zr, Plagioclase, Dv::AnLerp([(0.86, 0.015), (0.98, 0.00022)]), S_P, S_T, None, SUN),
        // Kiseeva et al. 2017 Table 2 (the D's their mantle-melting model uses; their source and
        // conditions are not stated in the text read, so these are always flagged as outside).
        e!(Pb, Olivine, Dv::Const(0.003), NO_P, NO_T, None, KISEEVA),
        e!(Pb, Clinopyroxene, Dv::Const(0.1), NO_P, NO_T, None, KISEEVA),
        e!(Pb, Orthopyroxene, Dv::Const(0.009), NO_P, NO_T, None, KISEEVA),
        e!(Pb, Spinel, Dv::Const(0.001), NO_P, NO_T, None, KISEEVA),
        e!(Au, Olivine, Dv::Const(0.01), NO_P, NO_T, None, KISEEVA),
        e!(Cu, Olivine, Dv::Const(0.05), NO_P, NO_T, None, KISEEVA),
        e!(Cu, Clinopyroxene, Dv::Const(0.043), NO_P, NO_T, None, KISEEVA),
        e!(Cu, Orthopyroxene, Dv::Const(0.15), NO_P, NO_T, None, KISEEVA),
        e!(Cu, Spinel, Dv::Const(0.22), NO_P, NO_T, None, KISEEVA),
        // Magnetite: Au 4 (Simon et al. 2003, as quoted by Simon et al. 2007), Cu 1 and Ag about
        // 140 (Englander 2005, derived; Cu from Jugo 1999 / Simon 2003). Sulphide melt and
        // pyrrhotite (Au 140, Ag 2000, Cu 2600; Kiseeva's sulphide/silicate D's) are not in the
        // crust path (no sulphur solubility law, no sulphide phase): not used.
        e!(Au, Magnetite, Dv::Const(4.0), M_P, M_T, None, SIMON07),
        e!(Cu, Magnetite, Dv::Const(1.0), M_P, M_T, None, ENGLANDER),
        e!(Ag, Magnetite, Dv::Const(140.0), M_P, M_T, None, ENGLANDER),
        // Evensen 2001 (abstract p. xviii-xix): Be, trace level, in a haplogranitic melt.
        e!(Be, Plagioclase, Dv::Const(1.84), E_P, E_T, Some((0.21, 0.41)), EVENSEN),
        e!(Be, Muscovite, Dv::Const(1.35), E_P, E_T, None, EVENSEN),
        e!(Be, Biotite, Dv::Range(0.39, 0.54), E_P, (650.0, 800.0), None, EVENSEN),
        e!(Be, AlkaliFeldspar, Dv::Range(0.19, 0.38), E_P, (680.0, 850.0), None, EVENSEN),
        e!(Be, Quartz, Dv::Const(0.24), E_P, (800.0, 800.0), None, EVENSEN),
        e!(Be, Cordierite, Dv::LnT([(700.0, 202.0), (850.0, 6.7)]), E_P, (700.0, 850.0), None, EVENSEN),
        // F in the micas (no Mg' in `Crystal`, so the biotite's D is the geometric mean of the abstract's range, judgment; lepidolite and the Li-F micas have no D in any source read).
        e!(F, Biotite, Dv::Range(1.5, 7.2), (0.2, 0.2), (640.0, 680.0), None, ICENHOWER97),
        e!(F, Muscovite, Dv::Const(2.2), (1.0, 1.0), (850.0, 850.0), None, PRICE07),
        // van Westrenen et al.: garnet Li, B, Zr against the grossular fraction.
        e!(Li, Garnet, Dv::GarnetGr(&GRT_LI), VW_P, VW_T, None, VW),
        e!(B, Garnet, Dv::GarnetGr(&GRT_B), VW_P, VW_T, None, VW),
        e!(Zr, Garnet, Dv::GarnetGr(&GRT_ZR), VW_P, VW_T, None, VW),
    ];
    TABLE
}

/// A D with where it came from.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct DInfo {
    pub d: f64,
    pub src: &'static str,
    /// Inside the experiments' pressure, temperature and composition range.
    pub in_range: bool,
}

fn lerp_ln(x: f64, (x0, y0): (f64, f64), (x1, y1): (f64, f64)) -> f64 {
    if x1 == x0 {
        return y0;
    }
    let w = (x - x0) / (x1 - x0);
    libm::exp(libm::log(y0) + w * (libm::log(y1) - libm::log(y0)))
}

/// ln D linear in `x` through the sorted `pts`; `None` outside their span.
fn interp_pts(x: f64, pts: &[(f64, f64)]) -> Option<f64> {
    let (first, last) = (pts.first()?, pts.last()?);
    if x < first.0 - 1e-12 || x > last.0 + 1e-12 {
        return None;
    }
    for w in pts.windows(2) {
        if x <= w[1].0 + 1e-12 {
            return Some(lerp_ln(x.clamp(w[0].0, w[1].0), w[0], w[1]));
        }
    }
    Some(last.1)
}

/// The mineral/melt D of `el` for `c` at `p_gpa` and `t_c`, with its source and whether
/// it is inside the experiments' range; `None` where no source has one.
pub fn d_mineral_melt_info(el: El, c: &Crystal, p_gpa: f64, t_c: f64) -> Option<DInfo> {
    let e = table().iter().find(|e| e.el == el && e.kind == c.kind)?;
    let d = match e.dv {
        Dv::Const(v) => v,
        Dv::Range(lo, hi) => libm::sqrt(lo * hi),
        Dv::LnT(pts) => lerp_ln(t_c.clamp(pts[0].0, pts[1].0), pts[0], pts[1]),
        Dv::GarnetGr(pts) => interp_pts(c.x_gr, pts)?,
        Dv::AnLerp(pts) => interp_pts(c.an, &pts)?,
    };
    // A plagioclase's composition is a hard bound (a D for An31 is not one for An85: `None`);
    // pressure and temperature are soft (the D is used and flagged).
    if let Some((lo, hi)) = e.an {
        if c.an < lo || c.an > hi {
            return None;
        }
    }
    let eps = 1e-9;
    let in_range = p_gpa >= e.p_gpa.0 - eps && p_gpa <= e.p_gpa.1 + eps && t_c >= e.t_c.0 - eps && t_c <= e.t_c.1 + eps;
    Some(DInfo { d, src: e.src, in_range })
}

/// The mineral/melt D of `el` for the crystal `c` at `p_gpa` and `t_c` (weight
/// concentration ratio, crystal over melt); `None` where no source has one.
pub fn d_mineral_melt(el: El, c: &Crystal, p_gpa: f64, t_c: f64) -> Option<f64> {
    d_mineral_melt_info(el, c, p_gpa, t_c).map(|i| i.d)
}

// ---------------------------------------------------------------------------
// The sulphide/silicate-melt D's (mantle melting only)
// ---------------------------------------------------------------------------

const KISEEVA_SULF: &str = "Kiseeva, Fonseca & Smythe 2017 Elements 13:111, Table 1 (sulphide melt/silicate melt, 1.5 GPa, 1400 C, FeS-saturated; from Kiseeva & Wood 2015)";
const KISEEVA_PB_FIT: &str = "Kiseeva et al. 2017 Fig. 3B (from Kiseeva & Wood 2013): log D_Pb = -1.09 log[FeO] + 2.64, R2 0.96, FeO in wt% of the silicate glass";
const MUNGALL_AU: &str = "Kiseeva et al. 2017 Table 1: Au 4100-11200 (mean 6300), 1 atm, 1200 C (Mungall & Brenan 2014)";
const ZHANG_ZN: &str = "Zhang & Li 2025 Chem. Geol. 679:122671, abstract: Zn 0.3-7, 1-14 GPa, 1300-2100 C (a magma-ocean study; the source says use only as a caution)";

/// The FeO (wt% of the silicate melt) at the middle of Kiseeva et al.'s three columns
/// (andesite 6-9, basalt 8-11, komatiite 10-14: 7.5, 9.5, 12).
const SULF_FEO_MID: [f64; 3] = [7.5, 9.5, 12.0];
/// The ranges of Kiseeva et al. 2017 Table 1, (low, high) for the andesite, basalt and komatiite
/// columns.
const SULF_CU: [(f64, f64); 3] = [(420.0, 560.0), (360.0, 460.0), (290.0, 390.0)];
const SULF_AG: [(f64, f64); 3] = [(530.0, 700.0), (460.0, 580.0), (370.0, 490.0)];
const SULF_CO: [(f64, f64); 3] = [(56.0, 86.0), (45.0, 63.0), (34.0, 50.0)];

/// ln D linear in ln FeO through the geometric means of the three columns' ranges; the FeO is
/// held to the columns' own span (7.5 to 12), outside it the end value is used.
fn sulf_band_d(bands: &[(f64, f64); 3], feo_wt: f64) -> f64 {
    let x = feo_wt.clamp(SULF_FEO_MID[0], SULF_FEO_MID[2]);
    let k = if x <= SULF_FEO_MID[1] { 0 } else { 1 };
    let (x0, x1) = (SULF_FEO_MID[k], SULF_FEO_MID[k + 1]);
    let gm = |b: (f64, f64)| libm::sqrt(b.0 * b.1);
    let (y0, y1) = (libm::log(gm(bands[k])), libm::log(gm(bands[k + 1])));
    let w = (libm::log(x) - libm::log(x0)) / (libm::log(x1) - libm::log(x0));
    libm::exp(y0 + w * (y1 - y0))
}

/// The sulphide melt / silicate melt D of `el` for a silicate melt of `feo_wt` wt% FeO (total
/// iron as FeO), with its source and whether it is inside the experiments' range: Cu, Ag, Co from
/// Kiseeva et al. 2017 Table 1 (their three FeO columns joined in ln D against ln FeO), Pb from
/// the same paper's fit, Au their 1 atm mean (no FeO dependence given; out of the pressure
/// range), Zn the range of Zhang & Li 2025 (geometric mean; flagged: the source says caution).
/// `None` for every other element: Sn has no sulphide/silicate D in any source read (the sulphide
/// holds none of it here), and Li, Be, B, F, Cr, Zr are not chalcophile. The D's are of a sulphide
/// LIQUID; a mantle that holds its sulphide as monosulphide solid solution would have lower Cu,
/// Ag and Au D's.
pub fn d_sulphide_melt_info(el: El, feo_wt: f64) -> Option<DInfo> {
    let in_feo = feo_wt >= 6.0 && feo_wt <= 14.0;
    match el {
        El::Cu => Some(DInfo { d: sulf_band_d(&SULF_CU, feo_wt), src: KISEEVA_SULF, in_range: in_feo }),
        El::Ag => Some(DInfo { d: sulf_band_d(&SULF_AG, feo_wt), src: KISEEVA_SULF, in_range: in_feo }),
        El::Co => Some(DInfo { d: sulf_band_d(&SULF_CO, feo_wt), src: KISEEVA_SULF, in_range: in_feo }),
        El::Pb => Some(DInfo { d: libm::pow(10.0, -1.09 * libm::log10(feo_wt.max(1.0e-3)) + 2.64), src: KISEEVA_PB_FIT, in_range: in_feo }),
        El::Au => Some(DInfo { d: 6300.0, src: MUNGALL_AU, in_range: false }),
        El::Zn => Some(DInfo { d: libm::sqrt(0.3 * 7.0), src: ZHANG_ZN, in_range: false }),
        _ => None,
    }
}

/// The sulphide melt / silicate melt D of `el` (`d_sulphide_melt_info`'s number).
pub fn d_sulphide_melt(el: El, feo_wt: f64) -> Option<f64> {
    d_sulphide_melt_info(el, feo_wt).map(|i| i.d)
}

// ---------------------------------------------------------------------------
// The fluid/melt D's
// ---------------------------------------------------------------------------

/// What the fluid/melt D's read besides the element, P and T.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct FluidCtx {
    /// The fluid's chlorine, mol per kg of fluid; `None` if it has none to read (the
    /// Cl-dependent D's are then `None`).
    pub cl_mol_kg: Option<f64>,
    /// The melt's SiO2, wt% anhydrous (picks Cassidy's basaltic andesite or dacite).
    pub melt_sio2_wt: f64,
    /// Keppler & Audetat's slope of D(Sn) per wt% NaCl equivalent (the oxygen buffer).
    pub sn_slope: f64,
}

/// Keppler & Audetat 2025 Table 5: the slopes a of `D_Sn(fluid/melt) = a NaCl_eq(wt%)`:
/// Co-CoO, Ni-NiO+0.5, Re-ReO2, Fe3O4-Fe2O3.
pub const SN_SLOPES: [(&str, f64); 4] = [("Co-CoO", 0.4224), ("Ni-NiO+0.5", 0.8690), ("Re-ReO2", 0.4727), ("Fe3O4-Fe2O3", 0.1571)];

/// Keppler & Audetat 2025: D_Sn is linear in NaCl_eq up to their 25 wt% maximum.
pub const SN_NACL_MAX_WT: f64 = 25.0;

/// NaCl molar mass, g/mol (Na 22.990 + Cl 35.45).
const NACL_G_MOL: f64 = 58.44;

impl FluidCtx {
    /// A fluid of `cl_mol_kg` over a melt of `melt_sio2_wt` (judgment: Sn at Ni-NiO+0.5).
    pub fn new(cl_mol_kg: Option<f64>, melt_sio2_wt: f64) -> FluidCtx {
        FluidCtx { cl_mol_kg, melt_sio2_wt, sn_slope: SN_SLOPES[1].1 }
    }

    /// The fluid's salinity as wt% NaCl equivalent (all its Cl as NaCl).
    pub fn nacl_eq_wt(&self) -> Option<f64> {
        self.cl_mol_kg.map(|m| 100.0 * m * NACL_G_MOL / (1000.0 + m * NACL_G_MOL))
    }
}

/// The IUGS boundary between andesite and dacite, wt% SiO2: below it Cassidy's Kelud
/// (basaltic andesite) D's, above it Quizapu (dacite). Judgment.
const ANDESITE_DACITE_SIO2: f64 = 63.0;

/// Williams, Candela & Piccoli 1995, Table 2 (800 C, 1 kbar, Bishop Tuff rhyolite): D(Cu,
/// aqueous mixture/melt) against total Cl, mol/kg: 3.0 at 0.2, 27 at 0.8, 126-160 at
/// 2.4-3.3 (the range's ends read in order).
pub const CU_CL: [(f64, f64); 4] = [(0.2, 3.0), (0.8, 27.0), (2.4, 126.0), (3.3, 160.0)];

/// Simon et al. 2007 (GCA 71:1764; extract G1.3): D_Au(vapour/melt), S-free runs 6-21, mean 15
/// (sulphur has no significant effect), rhyolite melt, 2 wt% NaCl eq vapour, 800 C, 120 MPa, NNO.
pub const AU_FLUID_MELT: f64 = 15.0;

/// Maner 2017 (dissertation Table 4-4, extract G3): D_B = B2O3(aqueous)/B2O3(melt) of the
/// thirteen runs (CGB97-108, 700-800 C, and CGB88, 750 C), 200 MPa; their text: about 1.3
/// (5 wt% B2O3 series) and about 1 (2.5 wt%), no temperature dependence. The mean of the
/// runs (geometric) is used.
pub const B_FLUID_RUNS: [f64; 13] = [1.25, 1.29, 1.09, 1.47, 1.56, 1.38, 0.73, 0.92, 1.06, 1.83, 1.04, 1.11, 1.03];

/// Zajacz et al. (2008; Goldschmidt 2006 abstract): D from 5 to 35 wt% salinity: Li 2 to
/// 50, Zn 2 to 100, Pb 1 to 85 (the abstract's arrow lost in the text: read from-to).
const SALINITY_RANGE_WT: (f64, f64) = (5.0, 35.0);

/// The fluid/melt D of `el` (weight concentration ratio, fluid over melt) at `p_gpa`,
/// `t_c`, with its source and whether it is inside its experiments' range; `None`
/// where no source has one (or the fluid has no Cl to read).
pub fn d_fluid_melt_info(el: El, p_gpa: f64, t_c: f64, ctx: &FluidCtx) -> Option<DInfo> {
    let dacite = ctx.melt_sio2_wt >= ANDESITE_DACITE_SIO2;
    let (d, src, ok_p, ok_t, ok_x): (f64, &'static str, (f64, f64), (f64, f64), bool) = match el {
        El::F => (
            if dacite { 0.8 } else { 1.7 },
            "Cassidy et al. 2022 Am. Min. 107:1825 (Kelud basaltic andesite 1.7, Quizapu dacite 0.8; 50-120 MPa, 800-1100 C)",
            (0.05, 0.12),
            (800.0, 1100.0),
            true,
        ),
        El::Cl => (
            if dacite { 11.1 } else { 3.4 },
            "Cassidy et al. 2022 Am. Min. 107:1825 (Kelud basaltic andesite 3.4, Quizapu dacite 11.1; 50-120 MPa, 800-1100 C)",
            (0.05, 0.12),
            (800.0, 1100.0),
            true,
        ),
        El::Cu => {
            let m = ctx.cl_mol_kg?;
            // Linear in the fluid's Cl below the first point (Candela & Holland 1984, per
            // Williams p. 388), ln-ln between the points, held at the last above.
            let d = if m <= CU_CL[0].0 {
                CU_CL[0].1 * m / CU_CL[0].0
            } else if m >= CU_CL[3].0 {
                CU_CL[3].1
            } else {
                let k = CU_CL.windows(2).position(|w| m <= w[1].0).unwrap_or(2);
                let (a, b) = (CU_CL[k], CU_CL[k + 1]);
                let w = (libm::log(m) - libm::log(a.0)) / (libm::log(b.0) - libm::log(a.0));
                libm::exp(libm::log(a.1) + w * (libm::log(b.1) - libm::log(a.1)))
            };
            (d, "Williams et al. 1995 CMP 121:388, Table 2 (800 C, 1 kbar; fO2 about NNO+2)", (0.05, 0.1), (800.0, 850.0), m >= CU_CL[0].0 && m <= CU_CL[3].0)
        }
        El::Sn => {
            let nacl = ctx.nacl_eq_wt()?;
            (
                ctx.sn_slope * nacl.min(SN_NACL_MAX_WT),
                "Keppler & Audetat 2025 GCA 394:182, Table 5 (800 C, 150 MPa, granitic melt)",
                (0.15, 0.15),
                (800.0, 800.0),
                nacl <= SN_NACL_MAX_WT,
            )
        }
        El::Li | El::Zn | El::Pb => {
            let sal = ctx.nacl_eq_wt()?;
            let (lo, hi) = match el {
                El::Li => (2.0, 50.0),
                El::Zn => (2.0, 100.0),
                _ => (1.0, 85.0),
            };
            let s = sal.clamp(SALINITY_RANGE_WT.0, SALINITY_RANGE_WT.1);
            let d = lerp_ln(s, (SALINITY_RANGE_WT.0, lo), (SALINITY_RANGE_WT.1, hi));
            (
                d,
                "Zajacz et al. 2008 (Goldschmidt 2006 abstract: granites and pegmatites, 130-350 MPa, salinity 5-35 wt%)",
                (0.13, 0.35),
                (600.0, 900.0),
                sal >= SALINITY_RANGE_WT.0 && sal <= SALINITY_RANGE_WT.1,
            )
        }
        El::Au => (
            AU_FLUID_MELT,
            "Simon et al. 2007 GCA 71:1764, Table 4 (S-free runs 6-21, mean 15; 800 C, 120 MPa, NNO, 2 wt% NaCl eq vapour)",
            (0.12, 0.12),
            (800.0, 800.0),
            // D(Au) rises with the fluid's Cl (Candela et al. 1996: 300 at 3 wt% NaCl eq): above their 2-3 wt% it is a floor.
            ctx.nacl_eq_wt().is_none_or(|s| s <= 3.0),
        ),
        El::B => {
            let ln_mean = B_FLUID_RUNS.iter().map(|d| libm::log(*d)).sum::<f64>() / B_FLUID_RUNS.len() as f64;
            (libm::exp(ln_mean), "Maner 2017 dissertation Table 4-4 (haplogranite + aqueous fluid, 200 MPa, 700-800 C, 2.5-5 wt% B2O3)", (0.2, 0.2), (700.0, 800.0), true)
        }
        _ => return None,
    };
    let in_range = ok_x && p_gpa >= ok_p.0 - 1e-9 && p_gpa <= ok_p.1 + 1e-9 && t_c >= ok_t.0 - 1e-9 && t_c <= ok_t.1 + 1e-9;
    Some(DInfo { d, src, in_range })
}

/// The fluid/melt D of `el` (weight concentration ratio, fluid over melt) at `p_gpa`,
/// `t_c`; `None` where no source has one or the fluid has no Cl to read.
pub fn d_fluid_melt(el: El, p_gpa: f64, t_c: f64, ctx: &FluidCtx) -> Option<f64> {
    d_fluid_melt_info(el, p_gpa, t_c, ctx).map(|i| i.d)
}

// ---------------------------------------------------------------------------
// Zircon saturation (a diagnostic: the melt model has no zircon)
// ---------------------------------------------------------------------------

/// Boehnke, Watson et al. 2013 (Chem. Geol. 351:324; extract G2): the melt's M factor,
/// `M = (Na + K + 2 Ca) / (Al Si)` in cation mole fractions (all the cations of the oxides,
/// anhydrous), from `OXIDE_WT_NAMES`-ordered weight percents (SiO2, TiO2, Al2O3, Fe2O3, FeO,
/// MgO, CaO, Na2O, K2O, H2O).
pub fn melt_m_factor(oxide_wt: &[f64; 10]) -> f64 {
    use super::oxide::Ox;
    let ox = [Ox::SiO2, Ox::TiO2, Ox::Al2O3, Ox::Fe2O3, Ox::FeO, Ox::MgO, Ox::CaO, Ox::Na2O, Ox::K2O];
    let mol: Vec<f64> = ox.iter().enumerate().map(|(i, o)| oxide_wt[i] / o.molar_mass() * o.cations_oxygens().0 as f64).collect();
    let tot: f64 = mol.iter().sum();
    if tot <= 0.0 {
        return 0.0;
    }
    let f = |i: usize| mol[i] / tot;
    (f(7) + f(8) + 2.0 * f(6)) / (f(2) * f(0))
}

/// Boehnke et al. 2013 Eq. 2: `ln D_Zr = 10108/T - 1.16 (M - 1) - 1.48` (T in K), with
/// `D_Zr = 500000 ppm / [Zr]melt`: the Zr (ppm by weight) a melt holds at zircon saturation.
/// Calibrated 750-1020 C, M 0.88-2.09, not for peralkaline melts or T > 1100 C.
pub fn zircon_saturation_zr_ppm(m: f64, t_k: f64) -> f64 {
    500_000.0 / libm::exp(10108.0 / t_k - 1.16 * (m - 1.0) - 1.48)
}

// ---------------------------------------------------------------------------
// The step: fractional crystallisation and the fluid, in whole moles
// ---------------------------------------------------------------------------

/// What the partitioning could not do.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct TraceNotes {
    /// (element, phase) pairs with no sourced D: the phase took none of the element
    /// ("not known", not "incompatible"). "fluid" is the fluid.
    pub unpartitioned: Vec<(El, String)>,
    /// (element, phase or "fluid", source) used outside its experiments' range.
    pub extrapolated: Vec<(El, String, &'static str)>,
}

impl TraceNotes {
    /// Sorted and without repeats.
    pub fn tidy(&mut self) {
        self.unpartitioned.sort_by(|a, b| (a.0 as usize, &a.1).cmp(&(b.0 as usize, &b.1)));
        self.unpartitioned.dedup();
        self.extrapolated.sort_by(|a, b| (a.0 as usize, &a.1, a.2).cmp(&(b.0 as usize, &b.1, b.2)));
        self.extrapolated.dedup();
    }

    /// Take the notes of `o` in.
    pub fn absorb(&mut self, o: TraceNotes) {
        self.unpartitioned.extend(o.unpartitioned);
        self.extrapolated.extend(o.extrapolated);
        self.tidy();
    }

    /// The elements that had a phase with no D, once each.
    pub fn unpartitioned_elements(&self) -> Vec<El> {
        let mut v: Vec<El> = self.unpartitioned.iter().map(|x| x.0).collect();
        v.sort_by_key(|e| *e as usize);
        v.dedup();
        v
    }
}

/// One step of a cooling melt.
pub struct StepIn<'a> {
    /// The melt's trace moles before the step (the engine elements only are read).
    pub n: &'a [i64; N_EL],
    /// The melt's mass before and after the step's crystals and fluid left, g.
    pub m_before_g: f64,
    pub m_after_g: f64,
    /// The step's crystals: label, crystal, mass (g).
    pub crystals: &'a [(String, Crystal, f64)],
    /// The fluid that left with the step, g (0 if none).
    pub fluid_g: f64,
    pub p_gpa: f64,
    pub t_c: f64,
    /// The melt's SiO2, wt% anhydrous.
    pub melt_sio2_wt: f64,
}

/// What a step did.
#[derive(Clone, Debug, PartialEq)]
pub struct StepOut {
    pub to_crystals: [i64; N_EL],
    pub to_fluid: [i64; N_EL],
    /// The mass-weighted mean D of what left (crystals and fluid), by element.
    pub d_eff: [f64; N_EL],
    /// The fluid's Cl, mol/kg, if it had any.
    pub fluid_cl_mol_kg: Option<f64>,
    pub notes: TraceNotes,
}

/// The whole moles of `n` that leave when `x^d_eff` is kept.
fn removed_moles(n: i64, x: f64, d_eff: f64) -> i64 {
    if n <= 0 {
        return 0;
    }
    let keep = if x <= 0.0 {
        if d_eff > 0.0 { 0.0 } else { 1.0 }
    } else {
        libm::pow(x, d_eff)
    };
    let kept = libm::round(n as f64 * keep.clamp(0.0, 1.0)) as i64;
    (n - kept).clamp(0, n)
}

/// The share of `removed` that goes to the crystals, in the ratio of their `D m` to the
/// fluid's; the rest is the fluid's.
fn split_removed(removed: i64, w_cry: f64, w_fl: f64) -> (i64, i64) {
    let t = w_cry + w_fl;
    if removed <= 0 || t <= 0.0 {
        return (0, 0);
    }
    let c = (libm::round(removed as f64 * w_cry / t) as i64).clamp(0, removed);
    (c, removed - c)
}

/// Distribute the melt's trace elements among the step's crystals and fluid (module doc
/// 4 and 5): fractional (Rayleigh) within the step, in whole moles.
pub fn partition_step(inp: &StepIn) -> StepOut {
    let mut out = StepOut { to_crystals: [0; N_EL], to_fluid: [0; N_EL], d_eff: [0.0; N_EL], fluid_cl_mol_kg: None, notes: TraceNotes::default() };
    let x = if inp.m_before_g > 0.0 { (inp.m_after_g / inp.m_before_g).clamp(0.0, 1.0) } else { 1.0 };
    let m_cry: f64 = inp.crystals.iter().map(|c| c.2).sum();
    let lost = m_cry + inp.fluid_g;
    if lost <= 0.0 {
        return out;
    }
    // The fluid's chlorine first (Cl is the fluid's own salt; `ENGINE_ELS` has it first).
    let mut ctx = FluidCtx::new(None, inp.melt_sio2_wt);
    for &e in ENGINE_ELS.iter() {
        let k = e as usize;
        let n = inp.n[k];
        if n <= 0 {
            continue;
        }
        let (mut w_cry, mut w_fl) = (0.0, 0.0);
        for (label, c, m) in inp.crystals.iter().filter(|c| c.2 > 0.0).map(|c| (&c.0, &c.1, c.2)) {
            match d_mineral_melt_info(e, c, inp.p_gpa, inp.t_c) {
                Some(i) => {
                    w_cry += m * i.d;
                    if !i.in_range {
                        out.notes.extrapolated.push((e, label.clone(), i.src));
                    }
                }
                None => out.notes.unpartitioned.push((e, label.clone())),
            }
        }
        if inp.fluid_g > 0.0 {
            match d_fluid_melt_info(e, inp.p_gpa, inp.t_c, &ctx) {
                Some(i) => {
                    w_fl += inp.fluid_g * i.d;
                    if !i.in_range {
                        out.notes.extrapolated.push((e, "fluid".to_string(), i.src));
                    }
                }
                None => out.notes.unpartitioned.push((e, "fluid".to_string())),
            }
        }
        let d_eff = (w_cry + w_fl) / lost;
        out.d_eff[k] = d_eff;
        let removed = removed_moles(n, x, d_eff);
        let (c, f) = split_removed(removed, w_cry, w_fl);
        out.to_crystals[k] = c;
        out.to_fluid[k] = f;
        if e == El::Cl && inp.fluid_g > 0.0 && f > 0 {
            let m = f as f64 / (inp.fluid_g / 1000.0);
            out.fluid_cl_mol_kg = Some(m);
            ctx.cl_mol_kg = Some(m);
        }
    }
    out.notes.tidy();
    out
}

/// The melt's trace moles that second boiling takes into the fluid when `melt_g` grams of
/// residual melt (the fluid's own mass included) exsolve `fluid_g` grams of fluid: batch
/// equilibrium, `n_fluid = n D m_f / (M - m_f + D m_f)`. The rest freezes with the rock.
/// Returns the moles to the fluid, the fluid's Cl (mol/kg) and the notes.
pub fn freeze_split(n: &[i64; N_EL], melt_g: f64, fluid_g: f64, p_gpa: f64, t_c: f64, melt_sio2_wt: f64) -> ([i64; N_EL], Option<f64>, TraceNotes) {
    let mut to_fluid = [0i64; N_EL];
    let mut notes = TraceNotes::default();
    let mut cl_m = None;
    if fluid_g <= 0.0 || melt_g <= fluid_g {
        return (to_fluid, cl_m, notes);
    }
    let mut ctx = FluidCtx::new(None, melt_sio2_wt);
    for &e in ENGINE_ELS.iter() {
        let k = e as usize;
        if n[k] <= 0 {
            continue;
        }
        match d_fluid_melt_info(e, p_gpa, t_c, &ctx) {
            Some(i) => {
                if !i.in_range {
                    notes.extrapolated.push((e, "fluid".to_string(), i.src));
                }
                let f = (libm::round(n[k] as f64 * i.d * fluid_g / (melt_g - fluid_g + i.d * fluid_g)) as i64).clamp(0, n[k]);
                to_fluid[k] = f;
                if e == El::Cl && f > 0 {
                    let m = f as f64 / (fluid_g / 1000.0);
                    cl_m = Some(m);
                    ctx.cl_mol_kg = Some(m);
                }
            }
            None => notes.unpartitioned.push((e, "fluid".to_string())),
        }
    }
    notes.tidy();
    (to_fluid, cl_m, notes)
}

/// ppm by weight of an element's moles in `mass_g` of melt.
pub fn ppm(el: El, mol: i64, mass_g: f64) -> f64 {
    if mass_g > 0.0 { mol as f64 * atomic_weight(el).unwrap_or(0.0) / mass_g * 1.0e6 } else { 0.0 }
}

// ---------------------------------------------------------------------------
// The primary melt's traces: batch melting of the source
// ---------------------------------------------------------------------------

/// The traces of a primary melt: `C_L = C_0 / (D + F (1 - D))` (batch melting) with the
/// bulk D of the residue's phases, in whole moles of the melt of `melt_g` grams.
/// `source_ppm` are the source's concentrations (ppm by weight); `residue` the solid phases
/// the melt leaves, with masses. An element with no D in a phase of the residue is noted
/// and that phase takes none of it (module doc 3). Returns the moles, the bulk D's and
/// the notes.
pub fn batch_melt_moles(source_ppm: &[(El, f64)], f_melt: f64, residue: &[(String, Crystal, f64)], p_gpa: f64, t_c: f64, melt_g: f64) -> ([i64; N_EL], [f64; N_EL], TraceNotes) {
    let mut mol = [0i64; N_EL];
    let mut dbulk = [0.0; N_EL];
    let mut notes = TraceNotes::default();
    let m_res: f64 = residue.iter().map(|r| r.2).sum();
    for &(e, c0) in source_ppm {
        if c0 <= 0.0 {
            continue;
        }
        let mut d = 0.0;
        for (label, c, m) in residue {
            match d_mineral_melt_info(e, c, p_gpa, t_c) {
                Some(i) => {
                    d += m / m_res.max(1e-300) * i.d;
                    if !i.in_range {
                        notes.extrapolated.push((e, label.clone(), i.src));
                    }
                }
                None => notes.unpartitioned.push((e, label.clone())),
            }
        }
        dbulk[e as usize] = d;
        let c_l = c0 / (d + f_melt * (1.0 - d));
        mol[e as usize] = libm::round(c_l * 1.0e-6 * melt_g / atomic_weight(e).unwrap_or(f64::INFINITY)) as i64;
    }
    notes.tidy();
    (mol, dbulk, notes)
}

#[cfg(test)]
#[path = "../../../tests/world/chem/trace__tests.rs"]
mod tests;
