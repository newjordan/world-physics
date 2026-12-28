//! Primary mantle-melt composition: batch melting of a peridotite source with
//! bulk partition coefficients measured on experimental residues.
//!
//! Model. For each oxide i the batch (equilibrium) melting law is
//! C_L = C_0 / (D + F (1 - D)), with D_i the bulk solid/melt partition
//! coefficient. D_i is not a free parameter here: at every experimental run
//! (an "anchor") it is read off the run itself, D_i = (sum_j x_j C_ij) / C_iL,
//! where x_j is the mass fraction of mineral j in the solid residue and C_ij,
//! C_iL are the measured mineral and quenched-melt oxide contents. Between
//! anchors D_i is interpolated: linearly in the melt fraction F inside one
//! pressure's anchor set, then linearly in pressure between the enabled sets
//! (see `Sets`).
//!
//! Anchors (oxides SiO2 TiO2 Al2O3 Cr2O3 FeO(total) MnO MgO CaO Na2O K2O; NiO
//! dropped). Every number is copied from source notes: peridotite-melts.md
//! (Davis, Rodrigues) and source notes: peridotite-melts-2.md (Falloon),
//! which quote the originals. The Falloon cells were entered by script from
//! the tables of the second file, not retyped.
//! - 1.0 and 1.5 GPa, MM-3 (a fertile peridotite: SiO2 45.50, Al2O3 3.98, MgO
//!   38.30, CaO 3.57, Na2O 0.31 wt%; no K2O): Falloon, T.J., Green, D.H.,
//!   Danyushevsky, L.V. & Faul, U.H. (1999), "Peridotite melting at 1.0 and
//!   1.5 GPa: an experimental evaluation of techniques using diamond
//!   aggregates and mineral mixes for determination of near-solidus melts", J.
//!   Petrol. 40: 1343-1375, doi:10.1093/petrology/40.9.1343, piston cylinder.
//!   Table 1 (p. 1346) the bulk, Table 2 the run list, Table 3 (pp. 1349-1353)
//!   the phase analyses and the PETMIX mass-balance weight fractions; "MB
//!   MM-3" is the melt fraction F and the modes of MM-3 alone, also for the
//!   sandwich runs (whose "MB bulk" includes the added basalt layer). These
//!   were read from the author-uploaded copies on a public mirror,
//!   repository.geologyscience.ru, not from the publisher (peridotite-melts-2
//!   .md section 1 records the URL and that the mirror's copyright status is
//!   unknown). 1.0 GPa, F 0.125-0.397, by rising F: T-4280, T-4256, T-4255
//!   (sandwich runs with spinel; T-4280 also holds 9 % cpx) and T-4243,
//!   T-4330, T-4264 (direct melting: olivine + opx, then olivine alone). 1.5
//!   GPa, F 0.17-0.458: T-4262 (sandwich, spinel), T-4335 (direct, spinel),
//!   T-4309, T-4333, T-4326 (direct; opx out at the last two).
//!   Left out of Falloon 1999, run by run: the subsolidus runs T-4193, T-4259,
//!   T-4260 (no melt) and T-4268, T-4272 (Table 2 only); T-4258, MM3-3,
//!   T-4242, T-4257, T-4226, whose quench-modified glass the authors did not
//!   analyse (no melt, no F); T-4235, T-4263, T-4269 (Table 2 only);
//!   T-4337 (negative spinel mode, residual 0.478, and the source rebuilt
//!   from its phases misses SiO2 by 2.7 and MgO by 3.6 wt%); T-4332 (F = 0.01
//!   +- 0.04 on the MM-3 basis, residual 0.17); the mixed runs T-4293 and
//!   T-4271 (F 0.06 +- 0.04 and 0.05 +- 0.02, the small difference of two
//!   liquid masses near 0.40, residual 0.85 and 0.18; the glass is a hybrid
//!   with 40 wt% basalt) and T-4254, T-4267 (plagioclase-bearing mixed runs:
//!   no modes, no F, glass marked as only the least quench-modified); T-4281
//!   (spinel "assumed present" but not found, so no spinel analysis); the
//!   crystallisation runs (no peridotite residue) and the KLB-1 mineral-mix
//!   runs (another bulk, and their pyroxene analyses are split into
//!   unreacted cores and reacted rims). Falloon et al. (2001) is not entered:
//!   its 1 GPa runs are of other bulks (MPY-87, TQ-40) and are not mixed into
//!   the MM-3 set, and its Appendix B (reanalysed 0.8-3.5 GPa runs, with a
//!   3.5 GPa garnet run, T-2087) prints no bulk and gives melt fractions of
//!   peridotite plus basalt layer, so there is no F of the peridotite and no
//!   closure test. No complete plagioclase-bearing run with an MM-3 F exists,
//!   so the residue has spinel (`Mineral::Sp`) but no plagioclase.
//! - 3 GPa, KLB-1 (Takahashi 1986 as used in Davis et al. 2008), piston
//!   cylinder, graphite-lined Pt capsules: Davis, F.A. (2011), "Determination
//!   of Small Melt Fraction Peridotite Partial Melts Using Re Foil Melt
//!   Traps", M.S. thesis, Univ. of Minnesota (advisor M. M. Hirschmann), Tables
//!   1-7 (thesis pp. 24-27). Runs A593, A591, A597, A595. Table 2 gives the
//!   modes and F ("least sum of square residuals mass balance", thesis p. 9),
//!   Table 3 the quenched melts, Tables 4-7 olivine, opx, cpx, garnet.
//!   Left out: A598 (the author excludes it: garnet with large unreacted
//!   spinel cores, "incomplete approach to equilibrium", thesis pp. 9, 11) and
//!   the oxide-mix run (Table 2 calls it A631, Tables 3-7 call the column
//!   B197; the thesis never says they are one run, so its modes and melt
//!   cannot be paired with certainty).
//! - 5 GPa, GKR-001 (a synthetic mildly depleted garnet lherzolite): Rodrigues,
//!   R.F., Yaxley, G.M. & Kamber, B.S. (2025), "Phase relations and solidus
//!   temperature of garnet lherzolite at 5 GPa revisited", Contrib. Mineral.
//!   Petrol. 180: 57, doi:10.1007/s00410-025-02250-4. Table 1 (p. 3) the
//!   starting mix, Table 2 (p. 8) modes and F, Online Resource 2 Table S2.2
//!   the minerals and Table S2.3 the melts (FeO corrected by the authors and
//!   normalised to 100). The sheet S2.2 labels the 1650 C run "UHP40" and the
//!   1725 C run "UHP43", which conflict with Table 2 (UHP37, UHP47), so the
//!   minerals are keyed by temperature, the reliable key; the run names here
//!   are Table 2's. The seven melt-bearing runs, 1600-1750 C, are the anchors
//!   (UHP41, 1575 C, has 1.27 % melt too thin to analyse: no melt composition).
//!
//! Low-F anchors (11-25; `ANCHORS_1_5_NS`, `ANCHORS_3_NS`, switch `Sets::low_f`).
//! The sets above start at F 0.059 (3 GPa), 0.077 (5), 0.125 (1.0) and 0.17
//! (1.5) and hold their first D below that. The 1.5 GPa set's first run,
//! T-4262, has no cpx left (Falloon: cpx is out between F 0.125 and 0.17), so
//! the first percents of a ridge or arc column took cpx-free D's and their
//! melts came out CaO-rich and SiO2-poor (ridge CaO 17.0 SiO2 45.3 against
//! MORB means 12.3 and 50.2). Added: runs near the solidus, with a lherzolite
//! residue that still holds 13-25 % cpx.
//! - Falloon et al. (1999), 1.5 GPa, MM-3 bulk, the same Table 3: T-4332
//!   (sandwich, spinel), T-4271 and T-4293 (mixed with 40 % basalt IE; no
//!   spinel reported). Cells read by script from peridotite-melts-2.md by
//!   column position (the script reproduces the entered T-4262 cells exactly).
//! - Davis, Humayun, Hirschmann & Cooper (2013), GCA 104: 232-260, 3 GPa,
//!   KLB-1ox.2 inside a mix with basalt 7 (and, for FRTE 2.x, a garnet
//!   powder); Tables 1-7 (peridotite-melts.md section 2): A788, A784, A825,
//!   A786, A842, A830.
//! F and the residue are DERIVED here, as the papers derive theirs (PETMIX;
//! Davis 2011 "least sum of square residuals"): a least-squares mass balance
//! of the peridotite alone (Falloon's "MB MM-3"), minimising
//! sum_i (C0_i - F C_Li - sum_j x_j C_ij)^2 + (100 (1 - F - sum_j x_j))^2
//! over F, x_j >= 0, unweighted, i over the oxides below (the last term is the
//! closure row: the fractions add to 1); the x_j are then renormalised to the
//! residue's modes (`residue`). The test `low_f_fits_are_the_least_squares_mass_balance`
//! redoes every fit from the entered cells and prints the residuals.
//! - Falloon runs: nine oxides (SiO2 to Na2O; K2O is not reported).
//!   It gives T-4332 F 0.0099, ol/opx/cpx/sp 0.510/0.303/0.164/0.013 against
//!   the paper's own MB MM-3 0.01(4), 0.51/0.31/0.16/0.013, and T-4271, T-4293
//!   F 0.072, 0.074 against the printed 0.05(2), 0.06(4). Largest oxide
//!   residual 0.28, 0.35, 0.64 wt% (the sets' closure is 0.57-0.77; this
//!   is the 0.7 bound of the Falloon test). Earlier exclusions of these three
//!   (F 0.01 +- 0.04, hybrid glass) are lifted: D needs the modes and the
//!   phases, which close; F only places the anchor on a 0-0.07 axis.
//! - Davis 2013 runs: nine oxides, FeO left OUT of the fit (iron is lost to
//!   the Pt capsule, Table 2 note a: the six runs' FeO residuals are -0.64 to
//!   +1.26 and are shown with each anchor), and F capped at the TiO2 ceiling
//!   C0_TiO2 / C_L,TiO2 = 0.032-0.044 (a melt cannot hold more TiO2 than the
//!   bulk; uncapped, the five give F 0.06-0.11, whose melt alone carries 1.5-2.5
//!   times the bulk's TiO2). A788 fits below its ceiling, the other five sit AT theirs: F is
//!   not measured within 0.03-0.044, the order of the six is the order of the
//!   ceilings. These are melts of the mix, not of KLB-1ox.2 alone, so TiO2,
//!   Na2O and K2O do not close (residual -0.04 to -0.15); D is formed from the
//!   phases and does not need them to. Mass balance of the whole mix was
//!   tried and rejected: with 70-80 % of the mass in the melt, opx and cpx
//!   are degenerate (opx fitted to ~0 in 8 of 9 runs).
//! - Run screen (all ten oxides inside the existing 1.7 wt% backstop, and a
//!   lherzolite residue: opx >= 5 wt%): left out, run by run: A779, A781 (olivine
//!   + cpx only), A834, A847 (no opx: ol + cpx + grt), A791 (CaO -1.10, FeO
//!   +2.44, opx 0.04), A799 (opx 0.04), A806 (the one spinel run: FeO +2.58,
//!   fitted spinel mode 0.0009). A842's melt is Table 3's "Quench" column (rebuilt
//!   by broad-beam microprobe), a weaker analysis than the others' glass.
//! The 1.0 GPa set has no near-solidus run with a melt analysis (T-4193 is
//! subsolidus; T-4254 and T-4267 print no modes), so it has no extension.
//!
//! Judgments (the sources print none of these choices):
//! - "bdl" (below detection) is entered as 0.0. A blank cell in a Falloon
//!   table is "not reported". Blank for that mineral in every run of the
//!   paper (olivine TiO2, Al2O3, Na2O; spinel Na2O) it is read as below
//!   detection and entered 0.0. Blank where the same mineral reports the oxide
//!   in other runs it is "not analysed in this run": entered 0.0, and where
//!   the missing mineral share (the mineral's mode times its mean reported
//!   value elsewhere in Table 3) would move the oxide's batch melt by 2 % or
//!   more, `Anchor::unreported` marks the oxide and the anchor is skipped for
//!   it, as for K2O below: T-4280 MnO and Na2O, T-4256 MnO (olivine), T-4262
//!   TiO2, MnO and Na2O (opx). The 2 % is a judgment. No Falloon phase and not
//!   MM-3 reports K2O, so every K2O cell of the 1.0 and 1.5 GPa sets is 0.0
//!   and D_K2O is undefined at every one of those anchors; the P
//!   interpolation then uses only the sets that define it.
//! - A negative printed analysis (A597 olivine TiO2 -0.01) is entered as
//!   printed and floored at 0.0 wherever it enters a sum.
//! - A595's Table 2 cpx mode is "(0)" although Table 6 prints a cpx analysis
//!   for the run: the mode 0 is used, so that analysis never enters a sum.
//! - The residue weights x_j are the printed solid modes divided by their own
//!   sum (the printed modes with the melt do not sum to 100, Table 2 of
//!   Rodrigues: 97.90 to 101.18; Falloon's MB MM-3 fractions add to 0.986-1.002
//!   with the melt); F is the printed melt mode / 100 (Falloon: the MB MM-3
//!   fraction), not renormalised.
//! - D_i is undefined where the anchor's melt has C_iL = 0 (K2O of UHP44, "0"
//!   in S2.3; every mineral has K2O bdl there too, so it is 0/0; the K2O of
//!   every Falloon anchor; MnO of T-4280 and T-4333, whose glass has none).
//!   That anchor is skipped for that oxide: the interpolation in F runs
//!   between its two neighbouring anchors that do define D_i. An oxide present
//!   in a melt and 0 in every mineral gets D = 0 (the formula gives it).
//! - The D tables are clamped, not extrapolated: below the lowest and above
//!   the highest F of a set the end anchor's D holds; below the lowest and
//!   above the highest enabled pressure the end set holds. Linear
//!   interpolation in F and in P is a choice: no source gives a law for D(F)
//!   or D(P). P is interpolated oxide by oxide between the enabled sets that
//!   define that oxide.
//! - The sets are of different bulks: 1.0 and 1.5 GPa MM-3 (Al2O3 3.98 wt%,
//!   Na2O 0.31), 3 GPa KLB-1 (3.5, 0.30), 5 GPa GKR-001 (4.4, 0.09). Each
//!   set's D carries its own bulk's mineralogy (spinel, garnet and cpx
//!   modes), so the P interpolation mixes a pressure effect with a bulk
//!   effect, and between 1.5 and 5 GPa it mixes a spinel lherzolite with a
//!   garnet lherzolite residue linearly. The effects cannot be separated from
//!   the data read.
//! - F is floored at `F_FLOOR` in the batch law so an oxide with D = 0 does
//!   not divide by zero; the lowest anchor is F = 0.059, so anything below
//!   that is outside the data in any case. The 1.0 and 1.5 GPa sets begin at
//!   F 0.125 and 0.17: below that their D is held at the lowest anchor's.
//! - Renormalisation. `batch_melt` rescales the ten oxides to 100 wt%. The
//!   per-oxide D's come from different runs, interpolated oxide by oxide, and
//!   the measured melts themselves total 99.47-99.97 wt% (Davis Table 3), so
//!   no set of interpolated D's closes the mass balance exactly; the rescale
//!   absorbs that closure error, and `batch_melt_raw_sum` returns the raw
//!   total so the caller sees how large it was.
//! - Known weaknesses of the data, kept as printed (the source note's reading
//!   of Davis's thesis, sections 1 and 6b): the 3 GPa melts are low in FeO
//!   and high in CaO against other peridotite-melting studies (thesis p. 12),
//!   and about a third of the bulk Na2O (0.30) is missing from each run's
//!   melt + minerals (reconstruction 0.19-0.21), so the model Na2O of a 3 GPa
//!   melt comes out 1.4-1.6 times its measured value at an anchor. The 3 GPa
//!   K2O is at the probe's floor (melt 0.02-0.03, minerals 0.01-0.02 wt%, s.d.
//!   0.01), so its D (0.59-1.0) is noise, not a partition coefficient.
//!
//! The batch law itself, C_L = C_0 / (D + F (1 - D)), is the standard
//! equilibrium (batch) melting equation (Shaw 1970, Geochim. Cosmochim. Acta
//! 34: 237). It is the mass balance C_0 = F C_L + (1 - F) D C_L rearranged.

//!
//! TRACE ELEMENTS (11-26). The same residues carry Li, Be, B, F, Co, Cu, Zn, Zr,
//! Ag, Sn, Au, Pb (El 23-34) into the melt, and Cr a second time as a check.
//! The source's concentrations are the planet's silicate stock
//! (`mantle::silicate_trace_source`); each run's residue (its measured modes:
//! ol, opx, cpx, grt, sp) holds them by `trace.rs`'s mineral/melt D's, so a
//! run's bulk D of a trace is the mode-weighted mean of its minerals' D's, and
//! that bulk D is carried through the SAME interpolation as the oxides' (linear
//! in F inside a set, by facies and linear in P between the sets:
//! `interp_in_f`, `blend_facies`) into the same batch and pooled laws
//! (`TraceTable`, `batch_melt_traces`, `pooled_melt_traces`). Rules of
//! `trace.rs` hold: a mineral with no sourced D takes none of the element
//! ("not known", not "incompatible"; `trace_notes` lists the pairs), so the
//! melt's enrichment of such an element is the upper bound of the sourced
//! phases alone; nothing is guessed. Cr is NOT taken from this path: its
//! moles are the oxide path's (Cr2O3 is one of the ten oxides and its bulk D
//! is read off the same experiments); the trace path's Cr (Davis et al. 2013's
//! D's) is returned beside it as a cross-check. Whole moles: `melt_parcel_traced`
//! rounds the source's and the melt's, and the residue is the integer
//! difference. The garnet's grossular fraction (the one variable of its Li, B,
//! Zr D's) is the anchor's own garnet analysis.

use super::oxide::{Ox, Oxides};
use super::phase::atomic_weight;
use super::trace::{self, Crystal, Kind, TraceNotes, TRACE_ELS};
use crate::world::matter::{El, N_EL};

/// Oxides carried: the ten the anchor runs report for every phase.
pub const N_PRIMARY: usize = 10;

/// The ten oxides, in the order of every `[f64; N_PRIMARY]` here (total iron
/// as FeO).
pub const OXP: [Ox; N_PRIMARY] =
    [Ox::SiO2, Ox::TiO2, Ox::Al2O3, Ox::Cr2O3, Ox::FeO, Ox::MnO, Ox::MgO, Ox::CaO, Ox::Na2O, Ox::K2O];

/// Smallest melt fraction the batch law is evaluated at. judgment: keeps
/// D = 0 oxides finite; the data start at F = 0.059.
pub const F_FLOOR: f64 = 1e-3;

/// Residue minerals of the anchor runs: olivine, orthopyroxene,
/// clinopyroxene, garnet, spinel. (No plagioclase: no complete run with a melt
/// fraction of its own bulk has it, see the module notes.)
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Mineral {
    Ol,
    Opx,
    Cpx,
    Grt,
    Sp,
}

/// Residue minerals carried per anchor, in the order ol, opx, cpx, grt, sp.
pub const N_MIN: usize = 5;

impl Mineral {
    pub const fn name(self) -> &'static str {
        match self {
            Mineral::Ol => "ol",
            Mineral::Opx => "opx",
            Mineral::Cpx => "cpx",
            Mineral::Grt => "grt",
            Mineral::Sp => "sp",
        }
    }
}

/// One experimental run: pressure, melt fraction, residue, minerals, melt.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Anchor {
    pub label: &'static str,
    pub p_gpa: f64,
    /// Melt mass fraction, the printed melt mode / 100.
    pub f: f64,
    /// The run's starting bulk composition (wt%, ten oxides).
    pub bulk: [f64; N_PRIMARY],
    /// Mass fraction of each mineral in the solid residue (sums to 1); 0 for
    /// a mineral the run does not hold. Always in the order ol, opx, cpx, grt,
    /// sp.
    pub modes: [(Mineral, f64); N_MIN],
    /// Measured oxide wt% of each mineral, same order as `modes`; all 0 for
    /// an absent mineral.
    pub minerals: [(Mineral, [f64; N_PRIMARY]); N_MIN],
    /// Measured melt, oxide wt%, as printed (not renormalised).
    pub melt: [f64; N_PRIMARY],
    /// Oxides the run does not report for every phase that holds them (their
    /// cells are 0.0 as entered): D is not formed there, as where the melt
    /// has none of the oxide. All false where every cell is a measurement.
    pub unreported: [bool; N_PRIMARY],
}

/// Printed solid modes (ol, opx, cpx, grt, sp; any unit) -> residue mass
/// fractions.
const fn residue5(wt: [f64; N_MIN]) -> [(Mineral, f64); N_MIN] {
    let s = wt[0] + wt[1] + wt[2] + wt[3] + wt[4];
    [
        (Mineral::Ol, wt[0] / s),
        (Mineral::Opx, wt[1] / s),
        (Mineral::Cpx, wt[2] / s),
        (Mineral::Grt, wt[3] / s),
        (Mineral::Sp, wt[4] / s),
    ]
}

/// A residue without spinel: printed modes (ol, opx, cpx, grt).
const fn residue(wt: [f64; 4]) -> [(Mineral, f64); N_MIN] {
    residue5([wt[0], wt[1], wt[2], wt[3], 0.0])
}

/// A residue without garnet: printed modes (ol, opx, cpx, sp).
const fn residue_sp(wt: [f64; 4]) -> [(Mineral, f64); N_MIN] {
    residue5([wt[0], wt[1], wt[2], 0.0, wt[3]])
}

const fn phases5(
    ol: [f64; N_PRIMARY],
    opx: [f64; N_PRIMARY],
    cpx: [f64; N_PRIMARY],
    grt: [f64; N_PRIMARY],
    sp: [f64; N_PRIMARY],
) -> [(Mineral, [f64; N_PRIMARY]); N_MIN] {
    [(Mineral::Ol, ol), (Mineral::Opx, opx), (Mineral::Cpx, cpx), (Mineral::Grt, grt), (Mineral::Sp, sp)]
}

/// Mineral analyses of a spinel-free run: ol, opx, cpx, grt.
const fn phases(
    ol: [f64; N_PRIMARY],
    opx: [f64; N_PRIMARY],
    cpx: [f64; N_PRIMARY],
    grt: [f64; N_PRIMARY],
) -> [(Mineral, [f64; N_PRIMARY]); N_MIN] {
    phases5(ol, opx, cpx, grt, NONE)
}

/// Mineral analyses of a garnet-free run: ol, opx, cpx, sp.
const fn phases_sp(
    ol: [f64; N_PRIMARY],
    opx: [f64; N_PRIMARY],
    cpx: [f64; N_PRIMARY],
    sp: [f64; N_PRIMARY],
) -> [(Mineral, [f64; N_PRIMARY]); N_MIN] {
    phases5(ol, opx, cpx, NONE, sp)
}

/// An absent mineral.
const NONE: [f64; N_PRIMARY] = [0.0; N_PRIMARY];

/// Every oxide of the run is a measurement (`Anchor::unreported`).
const NONE_UNREPORTED: [bool; N_PRIMARY] = [false; N_PRIMARY];

/// KLB-1 starting composition, Davis (2011) thesis Table 1 (p. 24, column
/// KLB-1, "from Davis et al, 2008"); total 100.01. Order SiO2 TiO2 Al2O3
/// Cr2O3 FeO MnO MgO CaO Na2O K2O.
pub const KLB1: [f64; N_PRIMARY] = [44.84, 0.11, 3.51, 0.32, 8.20, 0.12, 39.52, 3.07, 0.30, 0.02];

/// GKR-001 starting composition, Rodrigues et al. (2025) Table 1 (p. 3,
/// column "This study", FeOt; NiO 0.10 dropped). The printed total is 99.90 with
/// NiO, its cells add to 99.92, so the ten oxides total 99.82.
pub const GKR001: [f64; N_PRIMARY] = [45.52, 0.07, 4.41, 0.32, 7.11, 0.15, 38.18, 3.96, 0.09, 0.01];

/// MM-3 starting composition, Falloon et al. (1999) Table 1 (p. 1346; the
/// composition of Baker & Stolper 1994); mg-number 0.905. No K2O is reported
/// (0.0 here), so the ten oxides total 99.76.
pub const MM3: [f64; N_PRIMARY] = [45.50, 0.11, 3.98, 0.68, 7.18, 0.13, 38.30, 3.57, 0.31, 0.0];

// Order in every row below: SiO2 TiO2 Al2O3 Cr2O3 FeO MnO MgO CaO Na2O K2O.

/// The 3 GPa anchors (KLB-1), by rising F.
pub static ANCHORS_3: [Anchor; 4] = [
    Anchor {
        label: "A593",
        p_gpa: 3.0,
        f: 0.059,
        bulk: KLB1,
        // Table 2: liq 5.9, ol 62.0, opx 13.4, cpx 15.4, gt 3.2.
        modes: residue([62.0, 13.4, 15.4, 3.2]),
        minerals: phases(
            [39.66, 0.01, 0.18, 0.13, 9.84, 0.13, 48.96, 0.27, 0.02, 0.02], // Table 4
            [53.91, 0.09, 5.94, 0.59, 5.79, 0.12, 30.88, 2.04, 0.19, 0.02], // Table 5
            [52.44, 0.1, 6.81, 0.8, 5.01, 0.14, 22.93, 10.8, 0.66, 0.02], // Table 6
            [42.01, 0.2, 22.94, 1.86, 6.2, 0.18, 20.8, 5.23, 0.02, 0.01], // Table 7
        ),
        melt: [47.4, 1.03, 13.44, 0.24, 7.92, 0.15, 14.71, 13.35, 1.2, 0.02], // Table 3
        unreported: NONE_UNREPORTED,
    },
    Anchor {
        label: "A591",
        p_gpa: 3.0,
        f: 0.147,
        bulk: KLB1,
        // Table 2: liq 14.7, ol 60.8, opx 19.2, cpx 5.2.
        modes: residue([60.8, 19.2, 5.2, 0.0]),
        minerals: phases(
            [40.43, 0.01, 0.19, 0.12, 9.43, 0.13, 48.71, 0.29, 0.03, 0.02], // Table 4
            [53.97, 0.07, 6.27, 0.68, 5.7, 0.11, 31.07, 2.13, 0.16, 0.01], // Table 5
            [52.68, 0.1, 6.9, 0.83, 5.12, 0.12, 23.35, 10.14, 0.59, 0.02], // Table 6
            NONE,
        ),
        melt: [47.39, 0.5, 12.95, 0.43, 6.57, 0.14, 17.41, 13.65, 0.87, 0.03], // Table 3
        unreported: NONE_UNREPORTED,
    },
    Anchor {
        label: "A597",
        p_gpa: 3.0,
        f: 0.159,
        bulk: KLB1,
        // Table 2: liq 15.9, ol 60.3, opx 21.9, cpx 2.0.
        modes: residue([60.3, 21.9, 2.0, 0.0]),
        minerals: phases(
            [40.55, -0.01, 0.17, 0.14, 9.21, 0.12, 49.13, 0.29, 0.02, 0.02], // Table 4 (TiO2 -0.01 as printed)
            [53.85, 0.06, 5.75, 0.72, 5.53, 0.1, 31.37, 2.31, 0.15, 0.02], // Table 5
            [53.03, 0.08, 6.19, 0.86, 5.01, 0.13, 23.9, 10.54, 0.55, 0.02], // Table 6
            NONE,
        ),
        melt: [47.09, 0.55, 13.68, 0.37, 6.64, 0.17, 16.15, 14.29, 0.84, 0.02], // Table 3
        unreported: NONE_UNREPORTED,
    },
    Anchor {
        label: "A595",
        p_gpa: 3.0,
        f: 0.223,
        bulk: KLB1,
        // Table 2: liq 22.3, ol 61.1, opx 16.6, cpx (0).
        modes: residue([61.1, 16.6, 0.0, 0.0]),
        minerals: phases(
            [40.87, 0.01, 0.17, 0.18, 9.12, 0.12, 49.19, 0.29, 0.02, 0.02], // Table 4
            [54.3, 0.04, 5.49, 0.7, 5.42, 0.12, 31.09, 2.3, 0.15, 0.02], // Table 5
            [53.53, 0.07, 5.61, 0.82, 5.04, 0.12, 24.88, 9.74, 0.47, 0.02], // Table 6 (mode 0: never enters a sum)
            NONE,
        ),
        melt: [48.37, 0.41, 11.22, 0.44, 7.57, 0.17, 19.28, 11.42, 0.75, 0.02], // Table 3
        unreported: NONE_UNREPORTED,
    },
];

/// The 5 GPa anchors (GKR-001), by rising F. Run names and modes from Table
/// 2, minerals from S2.2 keyed by temperature, melts from S2.3 (FeO
/// corrected). "bdl" is 0.0.
pub static ANCHORS_5: [Anchor; 7] = [
    Anchor {
        label: "UHP40",
        p_gpa: 5.0,
        f: 0.0769,
        bulk: GKR001,
        // Table 2, 1600 C: ol 51.84, opx 8.24, cpx 19.66, grt 12.23, melt 7.69.
        modes: residue([51.84, 8.24, 19.66, 12.23]),
        minerals: phases(
            [41.1, 0.0, 0.15, 0.1, 8.31, 0.13, 50.24, 0.28, 0.02, 0.0], // S2.2, 1600 C
            [56.12, 0.03, 3.11, 0.32, 4.93, 0.12, 32.98, 2.56, 0.07, 0.0],
            [54.74, 0.03, 3.12, 0.35, 4.56, 0.15, 26.74, 9.79, 0.21, 0.01],
            [42.85, 0.15, 22.71, 1.36, 5.22, 0.2, 22.71, 4.95, 0.0, 0.0],
        ),
        melt: [46.74, 0.24, 8.9, 0.44, 11.11, 0.17, 18.0, 13.95, 0.45, 0.01], // S2.3
        unreported: NONE_UNREPORTED,
    },
    Anchor {
        label: "UHP42",
        p_gpa: 5.0,
        f: 0.1537,
        bulk: GKR001,
        // Table 2, 1625 C: ol 52.10, opx 8.84, cpx 14.20, grt 9.33, melt 15.37.
        modes: residue([52.10, 8.84, 14.20, 9.33]),
        minerals: phases(
            [41.24, 0.0, 0.19, 0.13, 7.84, 0.13, 50.37, 0.31, 0.02, 0.01], // S2.2, 1625 C
            [55.5, 0.02, 3.5, 0.4, 4.44, 0.12, 33.14, 2.58, 0.06, 0.0],
            [54.71, 0.02, 3.5, 0.38, 4.31, 0.14, 27.58, 8.78, 0.2, 0.01],
            [43.03, 0.1, 22.51, 1.62, 4.54, 0.18, 23.24, 4.85, 0.02, 0.0],
        ),
        melt: [47.83, 0.3, 9.13, 0.42, 10.42, 0.2, 19.07, 12.26, 0.3, 0.06], // S2.3
        unreported: NONE_UNREPORTED,
    },
    Anchor {
        label: "UHP37",
        p_gpa: 5.0,
        f: 0.2433,
        bulk: GKR001,
        // Table 2, 1650 C: ol 51.66, opx 14.89, cpx 1.44, grt 7.29, melt 24.33.
        modes: residue([51.66, 14.89, 1.44, 7.29]),
        minerals: phases(
            [41.79, 0.0, 0.18, 0.14, 7.13, 0.13, 50.55, 0.32, 0.0, 0.0], // S2.2, 1650 C (the sheet's "UHP40 (1650)")
            [56.76, 0.02, 3.58, 0.41, 4.24, 0.12, 33.04, 2.58, 0.05, 0.0],
            [54.83, 0.02, 3.37, 0.39, 4.15, 0.14, 27.84, 8.89, 0.16, 0.0],
            [43.22, 0.07, 22.79, 1.65, 4.3, 0.17, 23.53, 4.49, 0.0, 0.0],
        ),
        melt: [47.53, 0.2, 8.52, 0.43, 9.97, 0.2, 20.7, 12.18, 0.26, 0.02], // S2.3
        unreported: NONE_UNREPORTED,
    },
    Anchor {
        label: "UHP44",
        p_gpa: 5.0,
        f: 0.3387,
        bulk: GKR001,
        // Table 2, 1670 C: ol 49.61, opx 14.42, melt 33.87 (cpx, grt out).
        modes: residue([49.61, 14.42, 0.0, 0.0]),
        minerals: phases(
            [40.79, 0.0, 0.21, 0.19, 6.46, 0.12, 51.92, 0.26, 0.0, 0.0], // S2.2, 1670 C
            [55.87, 0.02, 3.54, 0.43, 3.93, 0.11, 34.23, 1.97, 0.03, 0.0],
            NONE,
            NONE,
        ),
        melt: [48.6, 0.07, 9.67, 0.67, 8.38, 0.17, 21.25, 11.01, 0.18, 0.0], // S2.3 (K2O 0: D_K2O undefined here)
        unreported: NONE_UNREPORTED,
    },
    Anchor {
        label: "UHP39",
        p_gpa: 5.0,
        f: 0.4532,
        bulk: GKR001,
        // Table 2, 1700 C: ol 44.30, opx 10.95, melt 45.32.
        modes: residue([44.30, 10.95, 0.0, 0.0]),
        minerals: phases(
            [41.71, 0.03, 0.2, 0.17, 5.69, 0.11, 52.3, 0.24, 0.02, 0.0], // S2.2, 1700 C
            [57.15, 0.03, 2.95, 0.38, 3.54, 0.1, 34.91, 1.56, 0.04, 0.0],
            NONE,
            NONE,
        ),
        melt: [47.0, 0.22, 9.27, 0.49, 8.07, 0.21, 25.5, 9.05, 0.15, 0.03], // S2.3
        unreported: NONE_UNREPORTED,
    },
    Anchor {
        label: "UHP47",
        p_gpa: 5.0,
        f: 0.5759,
        bulk: GKR001,
        // Table 2, 1725 C: ol 42.41, melt 57.59 (opx out).
        modes: residue([42.41, 0.0, 0.0, 0.0]),
        minerals: phases(
            [40.0, 0.0, 0.17, 0.17, 5.06, 0.09, 52.86, 0.2, 0.0, 0.0], // S2.2, 1725 C (the sheet's "UHP43 (1725)")
            NONE,
            NONE,
            NONE,
        ),
        melt: [47.22, 0.14, 6.93, 0.45, 8.25, 0.19, 30.2, 6.48, 0.13, 0.02], // S2.3
        unreported: NONE_UNREPORTED,
    },
    Anchor {
        label: "UHP43",
        p_gpa: 5.0,
        f: 0.6948,
        bulk: GKR001,
        // Table 2, 1750 C: ol 31.70, melt 69.48.
        modes: residue([31.70, 0.0, 0.0, 0.0]),
        minerals: phases(
            [42.03, 0.0, 0.14, 0.14, 4.3, 0.08, 53.76, 0.15, 0.0, 0.01], // S2.2, 1750 C
            NONE,
            NONE,
            NONE,
        ),
        melt: [47.83, 0.15, 6.66, 0.42, 7.24, 0.19, 31.35, 6.09, 0.07, 0.01], // S2.3
        unreported: NONE_UNREPORTED,
    },
];

/// The 1.0 GPa anchors (MM-3, Falloon et al. 1999), by rising F: three
/// sandwich runs, then three direct-melting runs. Cells from Table 3, "MB
/// MM-3" modes and F; run temperature and kind in each anchor's comment; a
/// blank table cell is 0.0 (the comment lists them), K2O is not reported.
pub static ANCHORS_1: [Anchor; 6] = [
    Anchor {
        label: "T-4280",
        p_gpa: 1.0,
        f: 0.125,
        bulk: MM3,
        // 1325 C, sandwich, basalt layer 55T-H (22%) (Ol+Opx+Cpx+Sp+L).
        // Table 3 MB MM-3: ol/opx/cpx/sp 0.579/0.206/0.080/0.008, melt 0.125; residual 0.0114.
        modes: residue_sp([0.579, 0.206, 0.080, 0.008]),
        minerals: phases_sp(
            [41.23, 0.0, 0.0, 0.15, 8.7, 0.0, 49.60, 0.30, 0.0, 0.0], // olivine A(6) (blank: MnO)
            [54.7, 0.09, 4.8, 1.2, 5.2, 0.0, 31.3, 2.6, 0.0, 0.0], // opx A(5) (blank: MnO, Na2O)
            [51.7, 0.23, 6.1, 1.74, 3.6, 0.0, 19.7, 16.7, 0.30, 0.0], // cpx A(5) (blank: MnO)
            [0.2, 0.22, 44.0, 27.0, 8.7, 0.0, 20.2, 0.16, 0.0, 0.0], // spinel A(9) (blank: MnO, Na2O)
        ),
        melt: [50.1, 0.76, 16.93, 0.20, 6.44, 0.0, 11.19, 12.18, 2.15, 0.0], // glass A(10) (blank: MnO)
        unreported: [false, false, false, false, false, true, false, false, true, false], // MnO, Na2O
    },
    Anchor {
        label: "T-4256",
        p_gpa: 1.0,
        f: 0.221,
        bulk: MM3,
        // 1350 C, sandwich, basalt layer 24-H-2 (13%) (Ol+Opx+Cpx+Sp+L).
        // Table 3 MB MM-3: ol/opx/cpx/sp 0.579/0.193/0.002/0.0031, melt 0.221; residual 0.0047.
        modes: residue_sp([0.579, 0.193, 0.002, 0.0031]),
        minerals: phases_sp(
            [40.9, 0.0, 0.0, 0.36, 8.05, 0.0, 50.2, 0.34, 0.0, 0.0], // olivine A(5) (blank: MnO)
            [55.2, 0.09, 3.4, 1.2, 4.9, 0.13, 32.3, 2.70, 0.05, 0.0], // opx A(5)
            [52.1, 0.19, 4.93, 1.97, 3.32, 0.13, 20.49, 16.59, 0.27, 0.0], // cpx Sel
            [0.2, 0.24, 33.0, 38.0, 9.3, 0.12, 18.8, 0.11, 0.0, 0.0], // spinel A(5) (blank: Na2O)
        ),
        melt: [50.2, 0.59, 14.6, 0.50, 6.9, 0.13, 13.2, 12.8, 1.12, 0.0], // glass A(10)
        unreported: [false, false, false, false, false, true, false, false, false, false], // MnO
    },
    Anchor {
        label: "T-4255",
        p_gpa: 1.0,
        f: 0.29,
        bulk: MM3,
        // 1390 C, sandwich, basalt layer 26-H (15%) (Ol+Opx+Sp+L).
        // Table 3 MB MM-3: ol/opx/cpx/sp 0.59/0.12/0.0/0.002, melt 0.29; residual 0.0366.
        modes: residue_sp([0.59, 0.12, 0.0, 0.002]),
        minerals: phases_sp(
            [41.1, 0.0, 0.0, 0.5, 7.6, 0.12, 50.4, 0.30, 0.0, 0.0], // olivine A(6)
            [55.9, 0.05, 2.5, 1.3, 4.7, 0.1, 33.3, 2.2, 0.04, 0.0], // opx A(3)
            NONE,
            [0.16, 0.20, 22.2, 50.1, 9.8, 0.16, 17.3, 0.1, 0.0, 0.0], // spinel A(3) (blank: Na2O)
        ),
        melt: [51.0, 0.47, 12.3, 0.64, 7.4, 0.14, 15.7, 11.4, 0.94, 0.0], // glass A(10)
        unreported: NONE_UNREPORTED,
    },
    Anchor {
        label: "T-4243",
        p_gpa: 1.0,
        f: 0.312,
        bulk: MM3,
        // 1400 C, direct melting (Ol+Opx+L).
        // Table 3 MB MM-3: ol/opx/cpx/sp 0.592/0.094/0.0/0.0, melt 0.312; residual 0.0029.
        modes: residue_sp([0.592, 0.094, 0.0, 0.0]),
        minerals: phases_sp(
            [40.83, 0.0, 0.0, 0.49, 7.5, 0.10, 50.8, 0.27, 0.0, 0.0], // olivine A(5)
            [56.1, 0.03, 2.2, 1.2, 4.6, 0.09, 33.79, 2.0, 0.05, 0.0], // opx A(3)
            NONE,
            NONE,
        ),
        melt: [51.4, 0.49, 12.04, 0.81, 7.23, 0.16, 16.23, 10.59, 1.05, 0.0], // glass A(3)
        unreported: NONE_UNREPORTED,
    },
    Anchor {
        label: "T-4330",
        p_gpa: 1.0,
        f: 0.34,
        bulk: MM3,
        // 1440 C, direct melting (Ol+Opx+L).
        // Table 3 MB MM-3: ol/opx/cpx/sp 0.593/0.06/0.0/0.0, melt 0.34; residual 0.0833.
        modes: residue_sp([0.593, 0.06, 0.0, 0.0]),
        minerals: phases_sp(
            [40.9, 0.0, 0.0, 0.57, 7.6, 0.13, 50.6, 0.25, 0.0, 0.0], // olivine A(7)
            [56.5, 0.05, 2.0, 1.2, 4.8, 0.13, 33.7, 1.63, 0.04, 0.0], // opx A(3)
            NONE,
            NONE,
        ),
        melt: [51.6, 0.45, 10.98, 0.94, 7.64, 0.20, 17.9, 9.44, 0.84, 0.0], // glass A(5)
        unreported: NONE_UNREPORTED,
    },
    Anchor {
        label: "T-4264",
        p_gpa: 1.0,
        f: 0.3970,
        bulk: MM3,
        // 1450 C, direct melting (Ol+L).
        // Table 3 MB MM-3: ol/opx/cpx/sp 0.6012/0.0/0.0/0.0, melt 0.3970; residual 0.0041.
        modes: residue_sp([0.6012, 0.0, 0.0, 0.0]),
        minerals: phases_sp(
            [41.5, 0.0, 0.0, 0.54, 6.7, 0.11, 51.0, 0.22, 0.0, 0.0], // olivine A(6)
            NONE,
            NONE,
            NONE,
        ),
        melt: [51.72, 0.38, 10.04, 0.90, 7.99, 0.16, 19.26, 8.76, 0.79, 0.0], // glass A(2)
        unreported: NONE_UNREPORTED,
    },
];

/// The 1.5 GPa anchors (MM-3, Falloon et al. 1999), by rising F: one sandwich
/// run, then four direct-melting runs. Same conventions as `ANCHORS_1`.
pub static ANCHORS_1_5: [Anchor; 5] = [
    Anchor {
        label: "T-4262",
        p_gpa: 1.5,
        f: 0.17,
        bulk: MM3,
        // 1400 C, sandwich, basalt layer 26-H (14%) (Ol+Opx+Cpx+Sp+L).
        // Table 3 MB MM-3: ol/opx/cpx/sp 0.53/0.28/0.0008/0.005, melt 0.17; residual 0.0328.
        modes: residue_sp([0.53, 0.28, 0.0008, 0.005]),
        minerals: phases_sp(
            [41.1, 0.0, 0.0, 0.27, 8.42, 0.15, 49.7, 0.32, 0.0, 0.0], // olivine A(10)
            [54.9, 0.0, 4.4, 1.41, 5.14, 0.0, 31.5, 2.76, 0.0, 0.0], // opx A(5) (blank: TiO2, MnO, Na2O)
            [51.57, 0.12, 6.42, 1.71, 3.76, 0.0, 20.56, 15.43, 0.44, 0.0], // cpx Sel (blank: MnO)
            [0.0, 0.21, 43.0, 28.0, 8.7, 0.0, 20.1, 0.14, 0.0, 0.0], // spinel A(5) (blank: SiO2, MnO, Na2O)
        ),
        melt: [48.4, 0.65, 14.4, 0.38, 7.7, 0.15, 14.45, 12.6, 1.25, 0.0], // glass A(8)
        unreported: [false, true, false, false, false, true, false, false, true, false], // TiO2, MnO, Na2O
    },
    Anchor {
        label: "T-4335",
        p_gpa: 1.5,
        f: 0.22,
        bulk: MM3,
        // 1425 C, direct melting (Ol+Opx+Sp+L).
        // Table 3 MB MM-3: ol/opx/cpx/sp 0.56/0.21/0.0/0.01, melt 0.22; residual 0.1082.
        modes: residue_sp([0.56, 0.21, 0.0, 0.01]),
        minerals: phases_sp(
            [41.0, 0.0, 0.0, 0.35, 8.22, 0.14, 50.0, 0.34, 0.0, 0.0], // olivine A(5)
            [55.3, 0.07, 3.7, 1.55, 4.89, 0.13, 31.8, 2.6, 0.08, 0.0], // opx A(3)
            NONE,
            [0.21, 0.22, 30.7, 41.2, 9.65, 0.05, 18.0, 0.06, 0.0, 0.0], // spinel A(2) (blank: Na2O)
        ),
        melt: [49.1, 0.61, 12.8, 0.59, 7.86, 0.19, 15.49, 12.4, 0.99, 0.0], // glass A(3)
        unreported: NONE_UNREPORTED,
    },
    Anchor {
        label: "T-4309",
        p_gpa: 1.5,
        f: 0.34,
        bulk: MM3,
        // 1500 C, direct melting (Ol+Opx+L).
        // Table 3 MB MM-3: ol/opx/cpx/sp 0.571/0.09/0.0/0.0, melt 0.34; residual 0.0984.
        modes: residue_sp([0.571, 0.09, 0.0, 0.0]),
        minerals: phases_sp(
            [41.1, 0.0, 0.0, 0.56, 7.5, 0.10, 50.48, 0.24, 0.0, 0.0], // olivine A(6)
            [56.4, 0.04, 2.4, 1.5, 4.61, 0.08, 33.6, 1.42, 0.05, 0.0], // opx A(4)
            NONE,
            NONE,
        ),
        melt: [50.3, 0.46, 10.7, 0.87, 8.09, 0.15, 19.1, 9.5, 0.75, 0.0], // glass A(3)
        unreported: NONE_UNREPORTED,
    },
    Anchor {
        label: "T-4333",
        p_gpa: 1.5,
        f: 0.427,
        bulk: MM3,
        // 1525 C, direct melting (Ol+L).
        // Table 3 MB MM-3: ol/opx/cpx/sp 0.574/0.0/0.0/0.0, melt 0.427; residual 0.094.
        modes: residue_sp([0.574, 0.0, 0.0, 0.0]),
        minerals: phases_sp(
            [41.4, 0.0, 0.0, 0.51, 6.85, 0.13, 50.9, 0.22, 0.0, 0.0], // olivine A(4)
            NONE,
            NONE,
            NONE,
        ),
        melt: [50.87, 0.36, 9.12, 0.89, 8.25, 0.0, 21.3, 8.29, 0.67, 0.0], // glass Sel (blank: MnO)
        unreported: NONE_UNREPORTED,
    },
    Anchor {
        label: "T-4326",
        p_gpa: 1.5,
        f: 0.458,
        bulk: MM3,
        // 1550 C, direct melting (Ol+L).
        // Table 3 MB MM-3: ol/opx/cpx/sp 0.543/0.0/0.0/0.0, melt 0.458; residual 0.0948.
        modes: residue_sp([0.543, 0.0, 0.0, 0.0]),
        minerals: phases_sp(
            [41.2, 0.0, 0.0, 0.53, 6.69, 0.2, 51.2, 0.20, 0.0, 0.0], // olivine A(5)
            NONE,
            NONE,
            NONE,
        ),
        melt: [50.3, 0.32, 8.60, 1.01, 8.31, 0.17, 22.9, 7.80, 0.62, 0.0], // glass A(2)
        unreported: NONE_UNREPORTED,
    },
];

/// KLB-1ox.2 starting composition, Davis, Humayun, Hirschmann & Cooper (2013) Table 1
/// (p. 234), column KLB-1ox.2 (the synthetic KLB-1 analogue that is 20-30 % of every
/// starting mix); total 100.00. Order SiO2 TiO2 Al2O3 Cr2O3 FeO MnO MgO CaO Na2O K2O.
pub const KLB1OX2: [f64; N_PRIMARY] = [44.79, 0.11, 3.52, 0.32, 8.19, 0.12, 39.57, 3.07, 0.30, 0.01];

/// The 1.5 GPa near-solidus anchors (MM-3, Falloon et al. 1999), by rising F: the
/// low-F end of `ANCHORS_1_5`, below its first run (T-4262, F 0.17, which has
/// no cpx left). Run T-4332 is a sandwich, T-4271 and T-4293 are mixed runs
/// with 40 % of the IE basalt. F and the residue are the least-squares fit of
/// the module notes ("Low-F anchors"), not the paper's printed MB MM-3 (given in each
/// comment beside the fit). Cells and blanks as in `ANCHORS_1`.
pub static ANCHORS_1_5_NS: [Anchor; 3] = [
    Anchor {
        label: "T-4332",
        p_gpa: 1.5,
        f: 0.0099,
        bulk: MM3,
        // 1375 C, sandwich, basalt layer 24-H-2 (19%) (Ol+Opx+Cpx+Sp+L).
        // Fitted (PETMIX-style least squares on MM-3 alone, see the module notes): F 0.0099, ol/opx/cpx/sp 0.5102/0.303/0.1636/0.0131; the paper's own MB MM-3: F 0.01, modes 0.51/0.31/0.16/0.013, residual 0.1715.
        // Nine-oxide residual (bulk - fit): SiO2 -0.04 TiO2 +0.03 Al2O3 +0.07 Cr2O3 -0.23 FeO -0.28 MnO +0.01 MgO +0.04 CaO -0.01 Na2O +0.19.
        modes: residue_sp([0.5102, 0.303, 0.1636, 0.0131]),
        minerals: phases_sp(
            [40.4, 0.0, 0.0, 0.17, 9.6, 0.11, 49.3, 0.36, 0.0, 0.0], // olivine
            [53.1, 0.11, 6.3, 1.18, 5.6, 0.17, 30.9, 2.6, 0.1, 0.0], // opx
            [51.1, 0.2, 7.09, 1.4, 4.11, 0.04, 20.42, 15.19, 0.46, 0.0], // cpx
            [0.26, 0.16, 52.0, 18.0, 8.6, 0.12, 20.8, 0.09, 0.0, 0.0], // spinel
        ),
        melt: [48.1, 0.92, 16.24, 0.22, 7.62, 0.16, 12.9, 12.17, 1.71, 0.0], // glass
        unreported: NONE_UNREPORTED,
    },
    Anchor {
        label: "T-4271",
        p_gpa: 1.5,
        f: 0.0724,
        bulk: MM3,
        // 1350 C, mixed with IE basalt (40%) (Ol+Opx+Cpx+L).
        // Fitted (PETMIX-style least squares on MM-3 alone, see the module notes): F 0.0724, ol/opx/cpx/sp 0.5815/0.1924/0.1526/0.0; the paper's own MB MM-3: F 0.05, modes 0.57/0.21/0.15, residual 0.1818.
        // Nine-oxide residual (bulk - fit): SiO2 -0.16 TiO2 -0.05 Al2O3 +0.02 Cr2O3 +0.35 FeO -0.29 MnO +0.13 MgO -0.03 CaO -0.08 Na2O -0.04.
        modes: residue_sp([0.5815, 0.1924, 0.1526, 0.0]),
        minerals: phases_sp(
            [41.24, 0.0, 0.0, 0.1, 9.15, 0.0, 49.2, 0.3, 0.0, 0.0], // olivine
            [53.3, 0.16, 7.5, 0.76, 5.4, 0.0, 30.6, 2.3, 0.0, 0.0], // opx
            [51.64, 0.38, 8.16, 0.75, 3.97, 0.0, 19.66, 14.85, 0.66, 0.0], // cpx
            NONE,
        ),
        melt: [48.9, 0.98, 17.5, 0.11, 7.0, 0.0, 11.5, 10.57, 3.4, 0.0], // glass
        unreported: [false, false, false, false, false, true, false, false, true, false], // MnO (no cell in the run), Na2O (opx blank)
    },
    Anchor {
        label: "T-4293",
        p_gpa: 1.5,
        f: 0.0735,
        bulk: MM3,
        // 1325 C, mixed with IE basalt (40%) (Ol+Opx+Cpx+L).
        // Fitted (PETMIX-style least squares on MM-3 alone, see the module notes): F 0.0735, ol/opx/cpx/sp 0.5787/0.2174/0.1295/0.0; the paper's own MB MM-3: F 0.06, modes 0.59/0.22/0.13, residual 0.8511.
        // Nine-oxide residual (bulk - fit): SiO2 -0.22 TiO2 -0.03 Al2O3 +0.24 Cr2O3 +0.39 FeO -0.64 MnO +0.13 MgO +0.10 CaO -0.03 Na2O -0.07.
        modes: residue_sp([0.5787, 0.2174, 0.1295, 0.0]),
        minerals: phases_sp(
            [41.0, 0.0, 0.0, 0.01, 9.74, 0.0, 49.0, 0.31, 0.0, 0.0], // olivine
            [53.7, 0.14, 6.8, 0.8, 5.5, 0.0, 30.4, 2.5, 0.0, 0.0], // opx
            [51.84, 0.25, 7.19, 0.82, 3.7, 0.0, 19.0, 16.41, 0.8, 0.0], // cpx
            NONE,
        ),
        melt: [49.1, 1.08, 18.1, 0.0, 6.9, 0.0, 10.6, 10.3, 3.8, 0.0], // glass
        unreported: [false, false, false, false, false, true, false, false, true, false], // MnO (no cell in the run), Na2O (opx blank)
    },
];

/// The 3 GPa near-solidus anchors (KLB-1ox.2 inside a mix with basalt 7, Davis et
/// al. 2013), by rising F: the low-F end of `ANCHORS_3`, below A593 (F 0.059).
/// Cells from their Tables 3-7 ("Phases" in Table 2 say which minerals each
/// run holds), garnet where the run holds it (A784, A825) and olivine +
/// opx + cpx otherwise (as A591, A597 and A595 of `ANCHORS_3`). F and the
/// residue are the least-squares fit of the module notes ("Low-F anchors"):
/// the paper prints neither.
pub static ANCHORS_3_NS: [Anchor; 6] = [
    Anchor {
        label: "A788",
        p_gpa: 3.0,
        f: 0.0311,
        bulk: KLB1OX2,
        // dwell 1465 C 84 h (T1 1565), mix FRTE 1.1 = 30:70 KLB-1ox.2:basalt 7; melt = glass.
        // Fitted: F 0.0311 (free fit, below the TiO2 ceiling 0.0328); ol/opx/cpx/grt 0.6284/0.1241/0.2166/0.0.
        // Ten-oxide residual (bulk - fit): SiO2 -0.02 TiO2 -0.13 Al2O3 +0.17 Cr2O3 +0.19 FeO -0.64 MnO +0.00 MgO +0.07 CaO +0.09 Na2O -0.10 K2O -0.05.
        modes: residue([0.6284, 0.1241, 0.2166, 0.0]),
        minerals: phases(
            [40.53, 0.01, 0.16, 0.03, 10.58, 0.12, 48.57, 0.22, 0.03, 0.006], // Table 4
            [52.9, 0.32, 8.6, 0.24, 6.2, 0.11, 29.9, 2.2, 0.34, 0.013], // Table 5
            [52.8, 0.42, 7.9, 0.35, 5.1, 0.108, 22.2, 10.6, 1.14, 0.012], // Table 6
            NONE,
        ),
        melt: [43.0, 3.35, 14.99, 0.04, 9.96, 0.13, 14.6, 8.77, 3.05, 1.64], // Table 3
        unreported: NONE_UNREPORTED,
    },
    Anchor {
        label: "A784",
        p_gpa: 3.0,
        f: 0.0319,
        bulk: KLB1OX2,
        // dwell 1465 C 24 h (T1 1565), mix FRTE 1.1; Table 2 phases glass+cpx+ol+opx+grt; melt = glass.
        // Fitted: F 0.0319 (capped at the TiO2 ceiling 0.0319); ol/opx/cpx/grt 0.6079/0.069/0.2377/0.0519.
        // Ten-oxide residual (bulk - fit): SiO2 -0.16 TiO2 -0.15 Al2O3 -0.21 Cr2O3 +0.18 FeO +1.09 MnO +0.01 MgO -0.21 CaO -0.21 Na2O -0.10 K2O -0.05.
        modes: residue([0.6079, 0.069, 0.2377, 0.0519]),
        minerals: phases(
            [40.95, 0.02, 0.14, 0.03, 8.66, 0.11, 49.92, 0.23, 0.03, 0.005], // Table 4
            [55.7, 0.16, 4.49, 0.34, 4.14, 0.09, 32.9, 2.21, 0.24, 0.008], // Table 5
            [53.5, 0.34, 7.2, 0.35, 4.12, 0.104, 23.5, 10.1, 1.06, 0.002], // Table 6
            [41.31, 0.92, 23.7, 0.3, 5.96, 0.17, 20.66, 5.6, 0.03, 0.004], // Table 7
        ),
        melt: [42.4, 3.45, 12.36, 0.03, 8.23, 0.13, 16.01, 9.33, 3.48, 1.72], // Table 3
        unreported: NONE_UNREPORTED,
    },
    Anchor {
        label: "A825",
        p_gpa: 3.0,
        f: 0.0363,
        bulk: KLB1OX2,
        // dwell 1470 C 48 h (T1 1520), mix FRTE 2.0 = 20:70:10 KLB-1ox.2:basalt 7:MISEgrt; Table 2 phases include grt; melt = glass column.
        // Fitted: F 0.0363 (capped at the TiO2 ceiling 0.0363); ol/opx/cpx/grt 0.6127/0.0904/0.2421/0.0155.
        // Ten-oxide residual (bulk - fit): SiO2 -0.30 TiO2 -0.14 Al2O3 -0.35 Cr2O3 +0.13 FeO +1.24 MnO +0.01 MgO -0.35 CaO -0.34 Na2O -0.11 K2O -0.04.
        modes: residue([0.6127, 0.0904, 0.2421, 0.0155]),
        minerals: phases(
            [41.33, 0.02, 0.175, 0.04, 8.29, 0.1, 50.53, 0.237, 0.022, -0.002], // Table 4
            [53.9, 0.22, 6.9, 0.43, 4.9, 0.1, 31.4, 2.23, 0.27, 0.0], // Table 5
            [52.3, 0.41, 9.4, 0.47, 4.35, 0.13, 21.7, 10.9, 1.07, 0.011], // Table 6
            [42.29, 0.82, 23.94, 0.42, 5.67, 0.18, 21.52, 5.33, 0.024, 0.003], // Table 7
        ),
        melt: [43.54, 3.03, 13.44, 0.04, 7.86, 0.16, 14.92, 9.43, 3.05, 1.39], // Table 3
        unreported: NONE_UNREPORTED,
    },
    Anchor {
        label: "A786",
        p_gpa: 3.0,
        f: 0.0377,
        bulk: KLB1OX2,
        // dwell 1465 C 24 h (T1 1565), mix FRTE 1.1; melt = glass.
        // Fitted: F 0.0377 (capped at the TiO2 ceiling 0.0377); ol/opx/cpx/grt 0.609/0.1117/0.2411/0.0.
        // Ten-oxide residual (bulk - fit): SiO2 -0.16 TiO2 -0.11 Al2O3 +0.71 Cr2O3 +0.15 FeO +0.63 MnO +0.02 MgO +0.02 CaO -0.21 Na2O -0.10 K2O -0.05.
        modes: residue([0.609, 0.1117, 0.2411, 0.0]),
        minerals: phases(
            [40.2, 0.02, 0.16, 0.05, 9.23, 0.1, 49.05, 0.23, 0.04, 0.011], // Table 4
            [54.81, 0.164, 4.64, 0.36, 4.53, 0.1, 32.2, 2.45, 0.25, 0.007], // Table 5
            [52.8, 0.33, 6.9, 0.39, 4.53, 0.09, 22.8, 10.4, 1.01, 0.007], // Table 6
            NONE,
        ),
        melt: [43.0, 2.92, 14.0, 0.06, 8.94, 0.12, 15.5, 9.45, 2.8, 1.4], // Table 3
        unreported: NONE_UNREPORTED,
    },
    Anchor {
        label: "A842",
        p_gpa: 3.0,
        f: 0.0433,
        bulk: KLB1OX2,
        // dwell 1470 C 48 h (T1 1520), mix FRTE 2.1 (not defined in Table 1); melt = Table 3 'Quench' column, melt rebuilt by broad-beam EMP.
        // Fitted: F 0.0433 (capped at the TiO2 ceiling 0.0433); ol/opx/cpx/grt 0.6353/0.0984/0.222/0.0.
        // Ten-oxide residual (bulk - fit): SiO2 -0.15 TiO2 -0.12 Al2O3 +0.16 Cr2O3 +0.10 FeO -0.05 MnO +0.01 MgO -0.06 CaO -0.11 Na2O -0.08 K2O -0.04.
        modes: residue([0.6353, 0.0984, 0.222, 0.0]),
        minerals: phases(
            [41.06, 0.011, 0.17, 0.08, 9.8, 0.11, 48.9, 0.27, 0.04, 0.004], // Table 4
            [53.8, 0.29, 6.9, 0.39, 5.1, 0.1, 31.4, 2.33, 0.25, 0.0], // Table 5
            [52.6, 0.36, 8.7, 0.55, 4.82, 0.106, 21.8, 10.8, 1.07, 0.012], // Table 6
            NONE,
        ),
        melt: [43.26, 2.538, 14.76, 0.118, 10.16, 0.144, 14.52, 8.88, 2.14, 1.108], // Table 3
        unreported: NONE_UNREPORTED,
    },
    Anchor {
        label: "A830",
        p_gpa: 3.0,
        f: 0.044,
        bulk: KLB1OX2,
        // dwell 1470 C 48 h (T1 1520), mix FRTE 2.0; melt = glass column.
        // Fitted: F 0.044 (capped at the TiO2 ceiling 0.044); ol/opx/cpx/grt 0.5969/0.1002/0.2546/0.0.
        // Ten-oxide residual (bulk - fit): SiO2 -0.55 TiO2 -0.12 Al2O3 +0.06 Cr2O3 +0.07 FeO +1.26 MnO +0.01 MgO -0.39 CaO -0.46 Na2O -0.10 K2O -0.05.
        modes: residue([0.5969, 0.1002, 0.2546, 0.0]),
        minerals: phases(
            [41.06, 0.031, 0.18, 0.07, 8.34, 0.11, 50.82, 0.23, 0.03, 0.001], // Table 4
            [53.9, 0.219, 7.0, 0.52, 4.98, 0.1, 31.3, 2.34, 0.27, 0.0], // Table 5
            [52.9, 0.33, 7.9, 0.6, 4.35, 0.12, 22.8, 10.7, 0.95, 0.002], // Table 6
            NONE,
        ),
        melt: [44.6, 2.5, 14.61, 0.114, 7.89, 0.13, 15.6, 9.93, 2.65, 1.23], // Table 3
        unreported: NONE_UNREPORTED,
    },
];

/// Every anchor's mineral contribution to oxide `i`: sum_j x_j C_ij, the
/// numerator of the bulk D. Negative printed analyses count as 0.
fn solid_conc(a: &Anchor, i: usize) -> f64 {
    let mut s = 0.0;
    for k in 0..N_MIN {
        s += a.modes[k].1 * a.minerals[k].1[i].max(0.0);
    }
    s
}

/// The bulk partition coefficient of each oxide at one anchor,
/// D_i = sum_j x_j C_ij / C_iL, or `None` where the melt has none of the
/// oxide (C_iL = 0) or the run does not report it for every phase
/// (`Anchor::unreported`).
pub fn anchor_d(a: &Anchor) -> [Option<f64>; N_PRIMARY] {
    let mut d = [None; N_PRIMARY];
    for i in 0..N_PRIMARY {
        if a.melt[i] > 0.0 && !a.unreported[i] {
            d[i] = Some(solid_conc(a, i) / a.melt[i]);
        }
    }
    d
}

/// The anchor's source reconstructed from its own phases,
/// F C_L + (1 - F) sum_j x_j C_ij, wt% per oxide.
pub fn reconstructed_source(a: &Anchor) -> [f64; N_PRIMARY] {
    let mut r = [0.0; N_PRIMARY];
    for i in 0..N_PRIMARY {
        r[i] = a.f * a.melt[i] + (1.0 - a.f) * solid_conc(a, i);
    }
    r
}

/// Mass-balance residual of an anchor: reconstructed source minus the run's
/// starting bulk (`Anchor::bulk`), wt% per oxide. The data's own closure.
pub fn mass_balance_residual(a: &Anchor) -> [f64; N_PRIMARY] {
    let r = reconstructed_source(a);
    let mut out = [0.0; N_PRIMARY];
    for i in 0..N_PRIMARY {
        out[i] = r[i] - a.bulk[i];
    }
    out
}

/// D_i at melt fraction `f` inside one pressure's anchor set (ascending F):
/// piecewise linear between the anchors that define D_i, held at the end
/// anchors outside; `None` where no anchor of the set defines D_i (K2O of the
/// Falloon sets, which report none). `set` may be a main set with its
/// near-solidus anchors in front (`chain`).
fn d_in_set(set: &[&Anchor], f: f64) -> [Option<f64>; N_PRIMARY] {
    let ds: Vec<(f64, [Option<f64>; N_PRIMARY])> = set.iter().map(|a| (a.f, anchor_d(a))).collect();
    interp_in_f(&ds, f)
}

/// Any per-anchor quantity (the (F, q) of one pressure's anchors, ascending F)
/// at melt fraction `f`, as `d_in_set` does the oxides' bulk D: piecewise
/// linear between the anchors that define it, held at the end anchors
/// outside; `None` where no anchor defines it. The traces' bulk D's
/// (`TraceTable`) go through the same lines.
fn interp_in_f<const K: usize>(ds: &[(f64, [Option<f64>; K])], f: f64) -> [Option<f64>; K] {
    let mut out = [None; K];
    for i in 0..K {
        let mut lo: Option<(f64, f64)> = None; // last defined anchor at or below f
        let mut hi: Option<(f64, f64)> = None; // first defined anchor at or above f
        for k in 0..ds.len() {
            if let Some(d) = ds[k].1[i] {
                let fk = ds[k].0;
                if fk <= f {
                    lo = Some((fk, d));
                }
                if fk >= f && hi.is_none() {
                    hi = Some((fk, d));
                }
            }
        }
        out[i] = match (lo, hi) {
            (Some(a), Some(b)) if b.0 > a.0 => Some(a.1 + (b.1 - a.1) * (f - a.0) / (b.0 - a.0)),
            (Some(a), Some(_)) => Some(a.1),
            (Some(a), None) => Some(a.1),
            (None, Some(b)) => Some(b.1),
            (None, None) => None,
        };
    }
    out
}

/// One pressure's anchors in ascending F: its near-solidus anchors first when
/// `low_f` is on (`Sets::low_f`), then the main set. The near-solidus runs all
/// lie below the main set's first F (a test holds that).
fn chain<'a>(low: &'a [Anchor], main: &'a [Anchor], low_f: bool) -> Vec<&'a Anchor> {
    let mut v: Vec<&Anchor> = Vec::with_capacity(low.len() + main.len());
    if low_f {
        v.extend(low.iter());
    }
    v.extend(main.iter());
    v
}

/// Whether `bulk_d` uses the 3 GPa (Davis 2011) set. OFF (decided 11-24,
/// after the Hawaii benchmark): the set's author states "CaO contents of
/// our melts are high in comparison to Walter (1998) and Hirose and Kushiro
/// (1993)" and "The FeO* content of our melts are also low compared with
/// other peridotite partial melting studies" (thesis p. 12), and its runs
/// close Na2O about a third low (peridotite-melts.md 6b). With it on, a
/// Hawaiian plume pools Al2O3 11.3 / FeO 9.9 / CaO 13.6 against Herzberg's
/// 9.7 / 11.2 / 9.8; with the 5 GPa set alone, 9.0 / 12.3 / 12.2.
/// 11-25, re-tested with the Davis et al. 2013 near-solidus anchors in front of
/// it (`ANCHORS_3_NS`, `Sets::ALL`): plume CaO 13.7, Al2O3 11.7 against 9.8 / 9.7,
/// ridge Al2O3 z +4.5 and FeO z -2.4, arc FeO out of Kelley's range, island
/// test failing: the case did not change, the set stays off.
pub const USE_3GPA_SET: bool = false;

/// Whether `bulk_d` uses the 1.0 and 1.5 GPa MM-3 sets (Falloon et al. 1999).
/// ON (11-24, the Falloon tables read): they are the pressure dependence below
/// 5 GPa that the model lacked with the Davis set off. Between 1.5 and 5 GPa D
/// is the straight line between the two sets (see the module notes).
/// Hawaii benchmark (T_P 1526 C, 3.3 GPa, the printed test "hawaii before and
/// after the Falloon sets"): with them a plume pools MgO 15.8 / CaO 13.9 / Al2O3 10.6 / FeO
/// 11.0 against Herzberg's 18.6 / 9.8 / 9.7 / 11.2; with the 5 GPa set alone,
/// 17.3 / 12.6 / 9.0 / 12.3. The Falloon runs that hold cpx are few (T-4280,
/// F 0.125, is the only one below F 0.17), so below that F the sets' D carries
/// almost no cpx.
pub const USE_FALLOON_SETS: bool = true;

/// Whether `bulk_d` puts the near-solidus anchors (`ANCHORS_1_5_NS`: Falloon
/// et al. 1999; `ANCHORS_3_NS`: Davis et al. 2013) in front of the sets they
/// extend. ON (11-25): the lowest run of the 1.5 GPa set has no cpx left, so
/// a column's first percent of melt took cpx-free D's; see "Low-F anchors" in
/// the module notes and `low_f_anchors_before_and_after_printed`. Only the 1.5
/// GPa extension reaches the default (the 3 GPa set is off).
pub const USE_LOW_F_ANCHORS: bool = true;

/// Which pressure sets of anchors feed the D tables: 1.0 GPa and 1.5 GPa (MM-3,
/// Falloon et al. 1999), 3 GPa (KLB-1, Davis 2011), 5 GPa (GKR-001, Rodrigues
/// et al. 2025). D is interpolated linearly in P between the enabled sets and
/// held outside their range, oxide by oxide over the sets that define it.
/// `low_f` puts each enabled set's near-solidus anchors (`ANCHORS_1_5_NS`,
/// `ANCHORS_3_NS`) in front of its own, so D at F below the set's first run
/// is a measured near-solidus D instead of the first run's, held.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Sets {
    pub gpa1: bool,
    pub gpa1_5: bool,
    pub gpa3: bool,
    pub gpa5: bool,
    pub low_f: bool,
}

impl Sets {
    /// What `bulk_d` uses: the 5 GPa set, the Falloon sets per
    /// `USE_FALLOON_SETS`, the Davis set per `USE_3GPA_SET`, the near-solidus
    /// anchors per `USE_LOW_F_ANCHORS`.
    pub const DEFAULT: Sets =
        Sets { gpa1: USE_FALLOON_SETS, gpa1_5: USE_FALLOON_SETS, gpa3: USE_3GPA_SET, gpa5: true, low_f: USE_LOW_F_ANCHORS };
    /// The 5 GPa set alone: the default of the model before the Falloon sets.
    pub const P5: Sets = Sets { gpa1: false, gpa1_5: false, gpa3: false, gpa5: true, low_f: false };
    /// The 3 and 5 GPa sets: the model's first pair (Davis and Rodrigues).
    pub const P3_P5: Sets = Sets { gpa1: false, gpa1_5: false, gpa3: true, gpa5: true, low_f: false };
    /// The 1.0, 1.5 and 5 GPa sets with their near-solidus anchors: the default.
    pub const P1_P15_P5: Sets = Sets { gpa1: true, gpa1_5: true, gpa3: false, gpa5: true, low_f: true };
    /// The same sets without the near-solidus anchors: the default before they
    /// were added.
    pub const P1_P15_P5_NO_LOW_F: Sets = Sets { gpa1: true, gpa1_5: true, gpa3: false, gpa5: true, low_f: false };
    /// Every set, with the near-solidus anchors.
    pub const ALL: Sets = Sets { gpa1: true, gpa1_5: true, gpa3: true, gpa5: true, low_f: true };
    /// Every set, without the near-solidus anchors.
    pub const ALL_NO_LOW_F: Sets = Sets { gpa1: true, gpa1_5: true, gpa3: true, gpa5: true, low_f: false };
}

impl From<bool> for Sets {
    /// The old explicit switch of the `*_with` functions: true is the 3 and 5
    /// GPa pair (`Sets::P3_P5`), false the 5 GPa set alone (`Sets::P5`).
    fn from(use_3gpa: bool) -> Sets {
        if use_3gpa { Sets::P3_P5 } else { Sets::P5 }
    }
}

/// Bulk partition coefficients (SiO2 TiO2 Al2O3 Cr2O3 FeO MnO MgO CaO Na2O
/// K2O) at `p_gpa` and melt fraction `f`: piecewise linear in F inside each
/// enabled anchor set (held at the end anchors outside its F range), then
/// linear in P between the enabled sets (`Sets::DEFAULT`), held outside their
/// range. judgment: all the clamps/interpolations (see the module notes).
pub fn bulk_d(p_gpa: f64, f: f64) -> [f64; N_PRIMARY] {
    bulk_d_with(p_gpa, f, Sets::DEFAULT)
}

/// D_i at pressure `p` from the (P, D) points of the enabled sets that define
/// oxide i, ascending in P: linear between neighbours, held outside.
fn d_at_p(pts: &[(f64, f64)], p: f64) -> f64 {
    let Some(first) = pts.first() else {
        // judgment: no enabled set defines the oxide; 0 is the neutral
        // "incompatible" value.
        return 0.0;
    };
    let last = pts[pts.len() - 1];
    if p <= first.0 {
        return first.1;
    }
    if p >= last.0 {
        return last.1;
    }
    for w in pts.windows(2) {
        if p <= w[1].0 {
            // convex form: exactly the end value at either end of the segment
            let t = (p - w[0].0) / (w[1].0 - w[0].0);
            return w[0].1 * (1.0 - t) + w[1].1 * t;
        }
    }
    last.1
}

/// The anchor chains of the enabled sets, by rising pressure: (P, the set's
/// anchors in ascending F, near-solidus ones first when `low_f`).
fn enabled_chains(sets: Sets) -> Vec<(f64, Vec<&'static Anchor>)> {
    let mut v = Vec::with_capacity(4);
    if sets.gpa1 {
        v.push((ANCHORS_1[0].p_gpa, chain(&[], &ANCHORS_1, sets.low_f)));
    }
    if sets.gpa1_5 {
        v.push((ANCHORS_1_5[0].p_gpa, chain(&ANCHORS_1_5_NS, &ANCHORS_1_5, sets.low_f)));
    }
    if sets.gpa3 {
        v.push((ANCHORS_3[0].p_gpa, chain(&ANCHORS_3_NS, &ANCHORS_3, sets.low_f)));
    }
    if sets.gpa5 {
        v.push((ANCHORS_5[0].p_gpa, chain(&[], &ANCHORS_5, sets.low_f)));
    }
    v
}

/// `bulk_d` with the sets chosen explicitly (tests and comparisons); a `bool`
/// is the old switch (`Sets::from`).
pub fn bulk_d_with(p_gpa: f64, f: f64, sets: impl Into<Sets>) -> [f64; N_PRIMARY] {
    let sets: Sets = sets.into();
    // (P, D at f) of each enabled set, by rising pressure.
    let tab: Vec<(f64, [Option<f64>; N_PRIMARY])> = enabled_chains(sets).iter().map(|(p, ch)| (*p, d_in_set(ch, f))).collect();
    blend_facies(&tab, p_gpa)
}

/// A per-anchor quantity at `p_gpa` from its value in each enabled set (P, q at
/// the melt fraction), by rising pressure.
///
/// By the residue's facies, not straight across it: D's depend on which
/// minerals hold each oxide, and garnet takes over from spinel between the
/// spinel-field sets (Falloon, 1.0-1.5 GPa, spinel in every residue) and
/// the garnet-field ones (Davis 3 GPa: garnet in the near-solidus run;
/// Rodrigues 5 GPa: garnet to 25-34% melting). Inside a family, linear in
/// P; between SPINEL_TOP and GARNET_FROM, a linear blend of the two
/// families. judgment: the blend window's ends (no transition-pressure
/// source read; Klemme & O'Neill 2000 would be the one to fetch).
/// Measured 11-24: straight-across interpolation put half the weight at
/// 3.3 GPa on 1.5 GPa spinel data and moved the Hawaii pooled melt to
/// MgO 15.8 / CaO 13.9 (Herzberg 18.6 / 9.8).
fn blend_facies<const K: usize>(tab: &[(f64, [Option<f64>; K])], p_gpa: f64) -> [f64; K] {
    let mut d = [0.0; K];
    for i in 0..K {
        let (mut sp, mut gt) = ([(0.0, 0.0); 4], [(0.0, 0.0); 4]);
        let (mut ks, mut kg) = (0, 0);
        for (p, t) in tab {
            if let Some(v) = t[i] {
                if *p <= SPINEL_TOP {
                    sp[ks] = (*p, v);
                    ks += 1;
                } else {
                    gt[kg] = (*p, v);
                    kg += 1;
                }
            }
        }
        d[i] = match (ks, kg) {
            (0, _) => d_at_p(&gt[..kg], p_gpa),
            (_, 0) => d_at_p(&sp[..ks], p_gpa),
            _ => {
                let w = ((p_gpa - SPINEL_TOP) / (GARNET_FROM - SPINEL_TOP)).clamp(0.0, 1.0);
                (1.0 - w) * d_at_p(&sp[..ks], p_gpa) + w * d_at_p(&gt[..kg], p_gpa)
            }
        };
    }
    d
}

/// Highest pressure of the spinel-field sets (Falloon et al. 1999, 1.5 GPa).
pub const SPINEL_TOP: f64 = 1.5;
/// From here up, D's come from the garnet-field sets alone. judgment: 3 GPa,
/// where Davis 2011's near-solidus KLB-1 residue holds garnet.
pub const GARNET_FROM: f64 = 3.0;

/// The source's ten oxides as an array, total iron as FeO (`feo_total`);
/// P2O5, NiO, volatiles and the rest are left out.
pub fn source_vector(source: &Oxides) -> [f64; N_PRIMARY] {
    let mut v = [0.0; N_PRIMARY];
    for (i, o) in OXP.iter().enumerate() {
        v[i] = if *o == Ox::FeO { source.feo_total() } else { source.get(*o) };
    }
    v
}

/// An array in `OXP` order as an `Oxides` (FeO holds total iron).
pub fn to_oxides(v: &[f64; N_PRIMARY]) -> Oxides {
    let mut w = Oxides::default();
    for (i, o) in OXP.iter().enumerate() {
        w.0[*o as usize] = v[i];
    }
    w
}

/// Batch melt of `source` before any renormalisation:
/// C_L = C_0 / (D + F (1 - D)) per oxide, with D from `bulk_d`.
pub fn batch_melt_raw(source: &Oxides, p_gpa: f64, f: f64) -> [f64; N_PRIMARY] {
    batch_melt_raw_with(source, p_gpa, f, Sets::DEFAULT)
}

/// `batch_melt_raw` with the sets chosen explicitly (a `bool` is the old 3 GPa
/// switch, `Sets::from`).
pub fn batch_melt_raw_with(source: &Oxides, p_gpa: f64, f: f64, sets: impl Into<Sets>) -> [f64; N_PRIMARY] {
    let f = f.clamp(F_FLOOR, 1.0);
    let d = bulk_d_with(p_gpa, f, sets);
    let c0 = source_vector(source);
    let mut c = [0.0; N_PRIMARY];
    for i in 0..N_PRIMARY {
        c[i] = c0[i] / (d[i] + f * (1.0 - d[i]));
    }
    c
}

/// The raw total (wt%) of `batch_melt_raw`: how far the interpolated D's are
/// from closing the mass balance. It equals the source's own ten-oxide total
/// when they close exactly.
pub fn batch_melt_raw_sum(source: &Oxides, p_gpa: f64, f: f64) -> f64 {
    batch_melt_raw(source, p_gpa, f).iter().sum()
}

/// `batch_melt_raw_sum` with the sets chosen explicitly.
pub fn batch_melt_raw_sum_with(source: &Oxides, p_gpa: f64, f: f64, sets: impl Into<Sets>) -> f64 {
    batch_melt_raw_with(source, p_gpa, f, sets).iter().sum()
}

/// The primary melt of `source` at `p_gpa` and melt fraction `f`: the batch
/// law per oxide, rescaled so the ten oxides total 100 wt% (FeO is total
/// iron). The rescale absorbs the closure error that `batch_melt_raw_sum`
/// reports.
pub fn batch_melt(source: &Oxides, p_gpa: f64, f: f64) -> Oxides {
    batch_melt_with(source, p_gpa, f, Sets::DEFAULT)
}

/// `batch_melt` with the sets chosen explicitly.
pub fn batch_melt_with(source: &Oxides, p_gpa: f64, f: f64, sets: impl Into<Sets>) -> Oxides {
    let mut c = batch_melt_raw_with(source, p_gpa, f, sets);
    let t: f64 = c.iter().sum();
    if t > 0.0 {
        for v in c.iter_mut() {
            *v *= 100.0 / t;
        }
    }
    to_oxides(&c)
}

/// What a rising column leaves: the pooled melt and the depleted residue,
/// both raw (not renormalised), as wt% of their own masses.
#[derive(Clone, Debug, PartialEq)]
pub struct Pooled {
    /// Total melt fraction extracted (of the source's mass).
    pub f: f64,
    pub melt: [f64; N_PRIMARY],
    pub residue: [f64; N_PRIMARY],
}

impl Pooled {
    /// The pooled melt rescaled to 100 wt% over the ten oxides.
    pub fn melt_oxides(&self) -> Oxides {
        let t: f64 = self.melt.iter().sum();
        let mut c = self.melt;
        if t > 0.0 {
            for v in c.iter_mut() {
                *v *= 100.0 / t;
            }
        }
        to_oxides(&c)
    }
}

/// Accumulated (near-)fractional melting along a rise path: Herzberg &
/// Asimow's "accumulated fractional melt" (primary-melt.md (a)), the melt
/// a plume or ridge pools from every depth it melted at.
///
/// `path` is (P GPa, total F) from the onset upward (e.g. `melt::rise`).
/// Each step's increment dF (a fraction of the SOURCE's mass) leaves the
/// residue (mass 1 - F) as a small batch: x = dF / (1 - F),
/// C_inc = C_res / (D + x (1 - D)) with D = `bulk_d` at the step's mid P
/// and mid F; the residue keeps (C_res - x C_inc) / (1 - x). As the steps
/// shrink this is fractional melting; each step conserves every oxide
/// exactly (in exact arithmetic): x C_inc + (1 - x) C_res' = C_res.
/// judgment: the experiments' batch D's (calibrated on fertile sources) are
/// applied to the depleting residue unchanged.
pub fn pooled_melt(source: &Oxides, path: &[(f64, f64)]) -> Pooled {
    pooled_melt_with(source, path, Sets::DEFAULT)
}

/// `pooled_melt` with the sets chosen explicitly (a `bool` is the old 3 GPa
/// switch, `Sets::from`).
pub fn pooled_melt_with(source: &Oxides, path: &[(f64, f64)], sets: impl Into<Sets>) -> Pooled {
    march(source, path, sets.into(), |_| {})
}

/// One step of the accumulated-fractional march, as `march` hands it to its observer.
struct MarchStep<'a> {
    /// The step runs from `path[k]` to `path[k + 1]`.
    k: usize,
    /// Mid-step pressure (GPa) and melt fraction (F floored), the D's arguments.
    p_mid: f64,
    f_mid: f64,
    /// The step's increment, a fraction of the SOURCE's mass, and its share of the residue's.
    df: f64,
    x: f64,
    /// The melt fraction made before the step.
    f_before: f64,
    /// The increment's melt, raw wt% of its own mass (`OXP` order).
    inc: &'a [f64; N_PRIMARY],
}

/// `pooled_melt_with`'s march, calling `each` with every step it takes (steps that melt
/// nothing are skipped, as they always were). The oxide arithmetic is the whole of
/// `pooled_melt_with`'s: the observer reads, it changes nothing.
fn march(source: &Oxides, path: &[(f64, f64)], sets: Sets, mut each: impl FnMut(&MarchStep)) -> Pooled {
    let mut res = source_vector(source);
    let mut pool = [0.0; N_PRIMARY];
    let mut f_done = 0.0f64;
    for (k, w) in path.windows(2).enumerate() {
        let (p0, f0) = w[0];
        let (p1, f1) = w[1];
        let df = f1 - f0;
        if df <= 0.0 || f_done >= 1.0 {
            continue;
        }
        let x = (df / (1.0 - f_done)).min(1.0);
        let (p_mid, f_mid) = (0.5 * (p0 + p1), (0.5 * (f0 + f1)).max(F_FLOOR));
        let d = bulk_d_with(p_mid, f_mid, sets);
        let mut inc = [0.0; N_PRIMARY];
        for i in 0..N_PRIMARY {
            inc[i] = res[i] / (d[i] + x * (1.0 - d[i]));
            pool[i] += df * inc[i];
            res[i] = if x < 1.0 { ((res[i] - x * inc[i]) / (1.0 - x)).max(0.0) } else { 0.0 };
        }
        each(&MarchStep { k, p_mid, f_mid, df, x, f_before: f_done, inc: &inc });
        f_done += df;
    }
    let mut melt = pool;
    if f_done > 0.0 {
        for v in melt.iter_mut() {
            *v /= f_done;
        }
    }
    Pooled { f: f_done, melt, residue: res }
}

// ---------------------------------------------------------------------------
// Trace elements
// ---------------------------------------------------------------------------

/// The thirteen traces of `trace::TRACE_ELS` (Li Be B F Cr Co Cu Zn Zr Ag Sn Au Pb).
pub const N_TR: usize = TRACE_ELS.len();

/// A concentration (ppm by weight) or a D per element of `TRACE_ELS`.
pub type TraceVec = [f64; N_TR];

/// The temperature (C) the mineral D's are asked at. judgment: the D's of
/// `trace.rs` do not depend on T except through their range flags and the
/// cordierite's, which no residue holds; a mantle melt's 1300-1400 C.
const T_D_C: f64 = 1350.0;

/// The crystal a D reads for mineral `k` of an anchor's residue; a garnet's
/// X site (Fe, Mn, Mg, Ca, one cation per oxide) from the run's own garnet
/// analysis.
fn anchor_crystal(a: &Anchor, k: usize) -> Crystal {
    match a.modes[k].0 {
        Mineral::Ol => Crystal::of(Kind::Olivine),
        Mineral::Opx => Crystal::of(Kind::Orthopyroxene),
        Mineral::Cpx => Crystal::of(Kind::Clinopyroxene),
        Mineral::Sp => Crystal::of(Kind::Spinel),
        Mineral::Grt => {
            let an = &a.minerals[k].1;
            let mol = |o: Ox, i: usize| an[i].max(0.0) / o.molar_mass();
            let (fe, mn, mg, ca) = (mol(Ox::FeO, 4), mol(Ox::MnO, 5), mol(Ox::MgO, 6), mol(Ox::CaO, 7));
            let t = fe + mn + mg + ca;
            if t > 0.0 { Crystal::garnet((mg + mn) / t, ca / t, fe / t) } else { Crystal::of(Kind::Garnet) }
        }
    }
}

/// The bulk D of each trace at one anchor: the mode-weighted mean of the
/// residue's minerals' D's (`trace::d_mineral_melt`); a mineral with no sourced
/// D adds nothing (module doc).
pub fn anchor_trace_d(a: &Anchor) -> TraceVec {
    let crystals: Vec<(f64, Crystal)> = (0..N_MIN).filter(|&k| a.modes[k].1 > 0.0).map(|k| (a.modes[k].1, anchor_crystal(a, k))).collect();
    let mut out = [0.0; N_TR];
    for (j, e) in TRACE_ELS.iter().enumerate() {
        // (+ 0.0: an empty sum is -0.0)
        out[j] = crystals.iter().filter_map(|(w, c)| trace::d_mineral_melt(*e, c, a.p_gpa, T_D_C).map(|d| w * d)).sum::<f64>() + 0.0;
    }
    out
}

/// The traces' bulk D's of the enabled anchor sets, built once: `d(p, f)` is
/// what `bulk_d_with` is for the oxides (the same F-interpolation inside a set
/// and the same facies blend across them), of the anchors' `anchor_trace_d`.
#[derive(Clone, Debug)]
pub struct TraceTable {
    /// (P, [(F, bulk D)]) of each enabled set, by rising pressure.
    sets: Vec<(f64, Vec<(f64, [Option<f64>; N_TR])>)>,
}

impl TraceTable {
    pub fn new(sets: impl Into<Sets>) -> TraceTable {
        let sets: Sets = sets.into();
        let sets = enabled_chains(sets)
            .into_iter()
            .map(|(p, ch)| {
                let pts = ch.iter().map(|a| (a.f, anchor_trace_d(a).map(Some))).collect();
                (p, pts)
            })
            .collect();
        TraceTable { sets }
    }

    /// The bulk D of each trace at `p_gpa` and melt fraction `f`.
    pub fn d(&self, p_gpa: f64, f: f64) -> TraceVec {
        let tab: Vec<(f64, [Option<f64>; N_TR])> = self.sets.iter().map(|(p, pts)| (*p, interp_in_f(pts, f))).collect();
        blend_facies(&tab, p_gpa)
    }
}

/// The traces of a batch melt of `src` (ppm) at `p_gpa`, melt fraction `f`:
/// C_L = C_0 / (D + F (1 - D)), D from the table, F floored as the oxides' is.
pub fn batch_melt_traces(table: &TraceTable, src: &TraceVec, p_gpa: f64, f: f64) -> TraceVec {
    let f = f.clamp(F_FLOOR, 1.0);
    let d = table.d(p_gpa, f);
    let mut c = [0.0; N_TR];
    for j in 0..N_TR {
        c[j] = src[j] / (d[j] + f * (1.0 - d[j]));
    }
    c
}

/// What a rising column leaves of the traces: the pooled melt and the
/// residue, ppm of their own masses (`Pooled` for the oxides).
#[derive(Clone, Debug, PartialEq)]
pub struct PooledTraces {
    pub f: f64,
    pub melt: TraceVec,
    pub residue: TraceVec,
}

/// `pooled_melt_with` for the traces: each step's increment leaves the residue
/// as a small batch with the table's D at the step's mid P and mid F, and the
/// residue keeps the rest, so the step conserves every trace (exact arithmetic).
pub fn pooled_melt_traces_with(table: &TraceTable, src: &TraceVec, path: &[(f64, f64)]) -> PooledTraces {
    let mut res = *src;
    let mut pool = [0.0; N_TR];
    let mut f_done = 0.0f64;
    for w in path.windows(2) {
        let (p0, f0) = w[0];
        let (p1, f1) = w[1];
        let df = f1 - f0;
        if df <= 0.0 || f_done >= 1.0 {
            continue;
        }
        let x = (df / (1.0 - f_done)).min(1.0);
        let d = table.d(0.5 * (p0 + p1), (0.5 * (f0 + f1)).max(F_FLOOR));
        for j in 0..N_TR {
            let inc = res[j] / (d[j] + x * (1.0 - d[j]));
            pool[j] += df * inc;
            res[j] = if x < 1.0 { ((res[j] - x * inc) / (1.0 - x)).max(0.0) } else { 0.0 };
        }
        f_done += df;
    }
    let mut melt = pool;
    if f_done > 0.0 {
        for v in melt.iter_mut() {
            *v /= f_done;
        }
    }
    PooledTraces { f: f_done, melt, residue: res }
}

/// `pooled_melt_with` for the traces with the sets chosen (`Sets::DEFAULT`
/// for the model's own).
pub fn pooled_melt_traces(src: &TraceVec, path: &[(f64, f64)], sets: impl Into<Sets>) -> PooledTraces {
    pooled_melt_traces_with(&TraceTable::new(sets), src, path)
}

// ---------------------------------------------------------------------------
// Sulphide in mantle melting (11-26)
// ---------------------------------------------------------------------------
//
// The mantle's sulphur is held as residual sulphide, not in the silicates (no source read gives
// a D of S in olivine or pyroxene, so the silicates hold none here). Each melt increment
// dissolves S up to its sulphide saturation (SCSS, Smythe, Wood & Kiseeva 2017 Eq. 12 at the
// increment's T, P and composition); the residue's sulphide shrinks by what the melt took, until
// the melt has taken it all (sulphide exhausted; F of exhaustion reported, Ding & Dasgupta 2018:
// 4-19 wt% for 50-200 ppm bulk S at Tp 1450 C). While sulphide remains the chalcophiles
// partition between it and the melt: the bulk D of the residue is its silicates' (`TraceTable`)
// plus (sulphide mass fraction) x (the sulphide/silicate-melt D, `trace::d_sulphide_melt`),
// Ding & Dasgupta 2018 Eq. 5 and Zhao et al. 2022 Eqs. 1-2. After exhaustion the melt's S
// falls (the same S, spread over more melt) and the chalcophiles are the silicates' alone.
//
// SOURCE STATUS and judgments (flags):
//  - SCSS: Smythe 2017 Table 2's Eq. 12 column "ideal, dG(1 bar) from O'Neill & Mavrogenes", read from the page
//    image; recomputed to within 7% of the paper's two printed values (sulphide-dmm.md section 1). Omitted: the H
//    term (water, +-3% at 0.1 wt% H2O), MnO and Cr2O3 (outside its eight oxides), the Fe2+/Fe3+
//    split (all iron is FeO here, so SCSS is a few % low). Its sulphide is the mantle's: 20 wt% Ni,
//    5 wt% Cu (Ding & Dasgupta 2018, the sulphide their exhaustion F's are of), 36.9 wt% S (Jugo, Luth &
//    Richards 2005 as Zhao et al. 2022 print it), Fe by difference, giving X_FeS (`x_fes_mantle`)
//    MY COMPUTATION, not a printed number; Smythe's own MORB application used 0.7.
//  - Au, Cu, Ag, Pb, Co D's: Kiseeva et al. 2017 (sulphide LIQUID, 1.5 GPa, 1400 C; Au at 1 atm 1200 C).
//    Zn: a 23-fold range from a magma-ocean paper, geometric mean; its effect on the bulk D is nil
//    (0.0003 x 1.4). Sn: no sulphide/silicate D in any source read: held by no sulphide here.
//  - The sulphide mass fraction of the residue is its S over 36.9 wt%; the silicate residue's mass
//    is not reduced by it (0.03 wt%).
//  - Within a step the sulphide mass fraction is the mean of its start and its end.

/// S in the mantle's sulphide, ppm by weight: 36.9 wt% (Jugo, Luth & Richards 2005, as Zhao et
/// al. 2022 print it, sulphide-dmm.md 6b).
pub const S_IN_SULPHIDE_PPM: f64 = 369_000.0;

/// Fe/(Fe + Ni + Cu) by moles of the mantle's residual sulphide: Ding & Dasgupta 2018's 20 wt% Ni
/// and 5 wt% Cu, 36.9 wt% S, the rest Fe (38.1 wt%). MY COMPUTATION from those printed numbers
/// (0.619); Smythe 2017 used 0.7 for MORB sulphides.
pub fn x_fes_mantle() -> f64 {
    let aw = |e: El| atomic_weight(e).unwrap_or(1.0);
    let fe = (100.0 - 20.0 - 5.0 - 36.9) / aw(El::Fe);
    let ni = 20.0 / aw(El::Ni);
    let cu = 5.0 / aw(El::Cu);
    fe / (fe + ni + cu)
}

/// Sulphide content at sulphide saturation (SCSS), ppm S by weight of the melt: Smythe, Wood &
/// Kiseeva 2017 (Am. Mineral. 102:795) Eq. 12 with Table 2's ideal-solution coefficients:
/// ln[S] = 14695/T - 9.656 + 1.02 ln T + B' + C P/T + SUM_M X_M A_M / T + X_Si X_Fe A_SiFe / T
///         + ln X_FeS - ln X_FeO,
/// T in K, P in GPa, X the cation fractions (SiO2, TiO2, AlO1.5, MgO, CaO, FeO, NaO0.5, KO0.5)
/// of `melt` (the ten `OXP` oxides, any total), `x_fes` the sulphide's Fe/(Fe+Ni+Cu).
/// Valid to the paper's fit ranges (1150-2160 C, 1 bar-24 GPa, FeO 0.3-40 wt%).
pub fn scss_ppm(melt: &[f64; N_PRIMARY], t_c: f64, p_gpa: f64, x_fes: f64) -> f64 {
    // OXP: SiO2 0, TiO2 1, Al2O3 2, Cr2O3 3, FeO 4, MnO 5, MgO 6, CaO 7, Na2O 8, K2O 9.
    let cat = |i: usize, o: Ox, n: f64| melt[i].max(0.0) / o.molar_mass() * n;
    let (si, ti, al, mg) = (cat(0, Ox::SiO2, 1.0), cat(1, Ox::TiO2, 1.0), cat(2, Ox::Al2O3, 2.0), cat(6, Ox::MgO, 1.0));
    let (ca, fe, na, k) = (cat(7, Ox::CaO, 1.0), cat(4, Ox::FeO, 1.0), cat(8, Ox::Na2O, 2.0), cat(9, Ox::K2O, 2.0));
    let n = si + ti + al + mg + ca + fe + na + k;
    if !(n > 0.0 && fe > 0.0 && x_fes > 0.0) {
        return 0.0;
    }
    let t = t_c + 273.15;
    let x = |v: f64| v / n;
    let a_m = x(si) * -27561.0
        + x(ti) * -11220.0
        + x(al) * -18450.0
        + x(mg) * -13970.0
        + x(ca) * -7831.0
        + x(fe) * -34274.0
        + x(na) * -13247.0
        + x(k) * -29015.0;
    let ln_s = 14695.0 / t - 9.656 + 1.02 * libm::log(t) + 9.087 - 269.40 * p_gpa / t + a_m / t + x(si) * x(fe) * 116568.0 / t + libm::log(x_fes) - libm::log(x(fe));
    libm::exp(ln_s)
}

/// What the sulphide did in one melting column.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct SulphideRun {
    /// The source's S, ppm by weight.
    pub s_source_ppm: f64,
    /// S in the pooled melt, ppm by weight of the melt.
    pub s_melt_ppm: f64,
    /// S the residue still holds (all in sulphide), ppm by weight of the residue.
    pub s_residue_ppm: f64,
    /// The melt fraction (of the source) at which the melt had taken all the S, `None` if the
    /// column ended with sulphide left (or the source had none).
    pub f_exhausted: Option<f64>,
    /// SCSS (ppm) of the first melt increment of the column and of the last one that still had
    /// sulphide to dissolve (the one that exhausted it, or the column's top if it never was).
    pub scss_first_ppm: f64,
    pub scss_last_ppm: f64,
}

/// The sulphide/silicate-melt D's of the thirteen traces for a melt of `feo_wt` wt% FeO; 0 for an
/// element with none (`trace::d_sulphide_melt`).
fn sulphide_d(feo_wt: f64) -> TraceVec {
    let mut d = [0.0; N_TR];
    for (j, e) in TRACE_ELS.iter().enumerate() {
        d[j] = trace::d_sulphide_melt(*e, feo_wt).unwrap_or(0.0);
    }
    d
}

/// `pooled_melt_with` and `pooled_melt_traces_with` together, with the source's sulphide: one march
/// along `path` (P, F) with `t_c` (C, one per path point), the oxides' arithmetic exactly
/// `pooled_melt_with`'s, the traces' that of `pooled_melt_traces_with` plus the residue's sulphide
/// in the bulk D, `s_ppm` the source's S (ppm by weight; 0 gives `pooled_melt_traces_with`'s traces
/// exactly). Each step dissolves S up to `scss_ppm` of the increment's own melt. S is conserved
/// exactly: f x melt + (1 - f) x residue = source (to rounding).
pub fn pooled_melt_sulphide(
    table: &TraceTable,
    source: &Oxides,
    c0: &TraceVec,
    s_ppm: f64,
    path: &[(f64, f64)],
    t_c: &[f64],
    sets: impl Into<Sets>,
) -> (Pooled, PooledTraces, SulphideRun) {
    assert_eq!(path.len(), t_c.len(), "one temperature per path point");
    let x_fes = x_fes_mantle();
    let s0 = s_ppm.max(0.0);
    let (mut res, mut pool) = (*c0, [0.0; N_TR]);
    let (mut s_res, mut pool_s) = (s0, 0.0f64);
    let (mut exhausted, mut scss_first, mut scss_last) = (None, None, 0.0f64);
    let ox = march(source, path, sets.into(), |st| {
        let tot: f64 = st.inc.iter().sum();
        let feo_wt = if tot > 0.0 { st.inc[4] * 100.0 / tot } else { 0.0 };
        let s_before = s_res;
        let mut inc_s = 0.0;
        if s_before > 0.0 {
            let scss = scss_ppm(st.inc, 0.5 * (t_c[st.k] + t_c[st.k + 1]), st.p_mid, x_fes);
            scss_first.get_or_insert(scss);
            scss_last = scss;
            let take = st.x * scss;
            if take < s_before && st.x < 1.0 {
                inc_s = scss;
                s_res = (s_before - take) / (1.0 - st.x);
            } else {
                inc_s = s_before / st.x;
                s_res = 0.0;
                let theta = if take > 0.0 { (s_before / take).min(1.0) } else { 1.0 };
                exhausted = Some(st.f_before + theta * st.df);
            }
        }
        pool_s += st.df * inc_s;
        let x_sulf = 0.5 * (s_before + s_res) / S_IN_SULPHIDE_PPM;
        let d_sil = table.d(st.p_mid, st.f_mid);
        let d_sul = if x_sulf > 0.0 { sulphide_d(feo_wt) } else { [0.0; N_TR] };
        for j in 0..N_TR {
            let d = d_sil[j] + x_sulf * d_sul[j];
            let inc = res[j] / (d + st.x * (1.0 - d));
            pool[j] += st.df * inc;
            res[j] = if st.x < 1.0 { ((res[j] - st.x * inc) / (1.0 - st.x)).max(0.0) } else { 0.0 };
        }
    });
    let mut melt = pool;
    let mut s_melt = pool_s;
    if ox.f > 0.0 {
        for v in melt.iter_mut() {
            *v /= ox.f;
        }
        s_melt /= ox.f;
    }
    let run = SulphideRun {
        s_source_ppm: s0,
        s_melt_ppm: s_melt,
        s_residue_ppm: s_res,
        f_exhausted: exhausted,
        scss_first_ppm: scss_first.unwrap_or(0.0),
        scss_last_ppm: scss_last,
    };
    let f = ox.f;
    (ox, PooledTraces { f, melt, residue: res }, run)
}

/// `batch_melt_traces` with the source's sulphide, at `t_c` (C): the melt at `f` has S at SCSS
/// (of the batch melt's own oxides, `batch_melt_raw_with`) while sulphide is left, else all of it
/// (`s_ppm / f`); the residue's sulphide is the rest, in the bulk D of the chalcophiles.
pub fn batch_melt_sulphide(
    table: &TraceTable,
    source: &Oxides,
    c0: &TraceVec,
    s_ppm: f64,
    p_gpa: f64,
    t_c: f64,
    f: f64,
    sets: impl Into<Sets>,
) -> (TraceVec, SulphideRun) {
    let f = f.clamp(F_FLOOR, 1.0);
    let s0 = s_ppm.max(0.0);
    let melt = batch_melt_raw_with(source, p_gpa, f, sets);
    let tot: f64 = melt.iter().sum();
    let feo_wt = if tot > 0.0 { melt[4] * 100.0 / tot } else { 0.0 };
    let scss = scss_ppm(&melt, t_c, p_gpa, x_fes_mantle());
    let (s_melt, s_res, f_exh) = if s0 <= 0.0 {
        (0.0, 0.0, None)
    } else if f * scss < s0 && f < 1.0 {
        (scss, (s0 - f * scss) / (1.0 - f), None)
    } else {
        (s0 / f, 0.0, Some(if scss > 0.0 { (s0 / scss).min(1.0) } else { 1.0 }))
    };
    let d_sil = table.d(p_gpa, f);
    let x_sulf = s_res / S_IN_SULPHIDE_PPM;
    let d_sul = if x_sulf > 0.0 { sulphide_d(feo_wt) } else { [0.0; N_TR] };
    let mut c = [0.0; N_TR];
    for j in 0..N_TR {
        let d = d_sil[j] + x_sulf * d_sul[j];
        c[j] = c0[j] / (d + f * (1.0 - d));
    }
    (c, SulphideRun { s_source_ppm: s0, s_melt_ppm: s_melt, s_residue_ppm: s_res, f_exhausted: f_exh, scss_first_ppm: scss, scss_last_ppm: scss })
}

/// The source's S in a `source_ppm` list (`(El::S, ppm)`), the switch that turns the sulphide on in
/// `ridge::parcel_traced` and `arc::arc_parcel_traced`: `None` if the list has no S or none of it.
/// (The traces' own reading, `trace_source`, skips an `El::S` entry, so the list is still the
/// twelve traces' too.)
pub fn source_s_ppm(source_ppm: &[(El, f64)]) -> Option<f64> {
    source_ppm.iter().find(|(e, _)| *e == El::S).map(|(_, c)| *c).filter(|c| *c > 0.0)
}

/// Whole moles of S in `mass_g` grams at `ppm` (by weight).
pub fn s_moles(ppm: f64, mass_g: f64) -> i64 {
    libm::round(ppm * 1.0e-6 * mass_g / atomic_weight(El::S).unwrap_or(32.06)) as i64
}

/// The S of the moles `el` (a `Glass`'s element vector) in `mass_g` grams, ppm by weight.
pub fn s_ppm_of(el: &[i64; N_EL], mass_g: f64) -> f64 {
    if mass_g > 0.0 { el[El::S as usize] as f64 * atomic_weight(El::S).unwrap_or(32.06) / mass_g * 1.0e6 } else { 0.0 }
}

/// The source's concentrations as a `TraceVec`: the ppm of `ppm` for the
/// twelve traces, Cr from the source's own Cr2O3 (ppm by weight of the ten
/// oxides' total, as `element_moles` counts it). An element not listed is 0.
pub fn trace_source(source: &Oxides, ppm: &[(El, f64)]) -> TraceVec {
    let mut v = [0.0; N_TR];
    for (j, e) in TRACE_ELS.iter().enumerate() {
        if *e == El::Cr {
            let w = source_vector(source);
            let t: f64 = w.iter().sum();
            let o = Ox::Cr2O3;
            let (cat, _) = o.cations_oxygens();
            if t > 0.0 {
                v[j] = w[3] / t * 1.0e6 * cat as f64 * o.cation_weight() / o.molar_mass();
            }
        } else if let Some((_, c)) = ppm.iter().find(|(x, _)| x == e) {
            v[j] = *c;
        }
    }
    v
}

/// Whole moles of the twelve traces (El 23-34) in `mass_g` grams of `ppm`.
/// Cr is not here: it is an original element, counted by the oxides.
pub fn trace_moles(ppm: &TraceVec, mass_g: f64) -> [i64; N_EL] {
    let mut out = [0i64; N_EL];
    for (j, e) in TRACE_ELS.iter().enumerate() {
        if e.is_trace() {
            out[*e as usize] = libm::round(ppm[j] * 1.0e-6 * mass_g / atomic_weight(*e).unwrap_or(f64::INFINITY)) as i64;
        }
    }
    out
}

/// The twelve traces' ppm by weight in `mass_g` grams holding the moles `el`
/// (a `Glass`'s element vector): the reading of a parcel.
pub fn trace_ppm_of(el: &[i64; N_EL], mass_g: f64) -> Vec<(El, f64)> {
    TRACE_ELS
        .iter()
        .filter(|e| e.is_trace())
        .map(|e| (*e, if mass_g > 0.0 { el[*e as usize] as f64 * atomic_weight(*e).unwrap_or(0.0) / mass_g * 1.0e6 } else { 0.0 }))
        .collect()
}

/// The traces' D's in olivine (`None` where no source has one): the ridge's
/// olivine cumulate and the plume's take them by Rayleigh.
pub fn olivine_trace_d() -> [Option<f64>; N_TR] {
    let c = Crystal::of(Kind::Olivine);
    let mut out = [None; N_TR];
    for (j, e) in TRACE_ELS.iter().enumerate() {
        out[j] = trace::d_mineral_melt(*e, &c, 1.0, T_D_C);
    }
    out
}

/// What the trace D's could not do at `p_gpa`, `t_c`: for each mineral held by the
/// residues of the anchor sets that bracket `p_gpa` (their anchors' modes above
/// 0), the elements with no sourced D (`unpartitioned`: the mineral took none
/// of it) and the D's used outside their experiments' P-T-composition range
/// (`extrapolated`). Minerals are labelled ol, opx, cpx, grt, sp.
pub fn trace_notes(p_gpa: f64, t_c: f64, sets: impl Into<Sets>) -> TraceNotes {
    let chains = enabled_chains(sets.into());
    let below = chains.iter().filter(|(p, _)| *p <= p_gpa).map(|(p, _)| *p).fold(f64::NEG_INFINITY, f64::max);
    let above = chains.iter().filter(|(p, _)| *p >= p_gpa).map(|(p, _)| *p).fold(f64::INFINITY, f64::min);
    let mut notes = TraceNotes::default();
    for (p, ch) in &chains {
        if *p != below && *p != above {
            continue;
        }
        for a in ch {
            for k in 0..N_MIN {
                if a.modes[k].1 <= 0.0 {
                    continue;
                }
                let c = anchor_crystal(a, k);
                for e in TRACE_ELS.iter() {
                    match trace::d_mineral_melt_info(*e, &c, p_gpa, t_c) {
                        None => notes.unpartitioned.push((*e, a.modes[k].0.name().to_string())),
                        Some(i) if !i.in_range => notes.extrapolated.push((*e, a.modes[k].0.name().to_string(), i.src)),
                        Some(_) => {}
                    }
                }
            }
        }
    }
    notes.tidy();
    notes
}

/// Olivine-melt Fe2+-Mg exchange coefficient (FeO/MgO)ol / (FeO/MgO)liq,
/// molar: 0.30, "independent of temperature" (Roeder & Emslie 1970, CMP 29:
/// 275, abstract; olivine-kd.md). Later work finds 0.34-0.345 for high-MgO
/// Hawaiian picrites (Ashcroft & Wood 2015 citing Matzen et al. 2011);
/// PRIMELT3's Toplis-model value for Mauna Kea at 1 bar is 0.2968.
pub const KD_OL: f64 = 0.30;

/// What fractional crystallisation of olivine left.
#[derive(Clone, Debug, PartialEq)]
pub struct Fractionated {
    /// The remaining melt, raw wt% of its own mass (sums to the start's sum).
    pub melt: [f64; N_PRIMARY],
    /// Olivine removed, as a fraction of the starting melt's mass.
    pub olivine: f64,
    /// Forsterite fraction (molar Mg/(Mg+Fe)) of the first and last olivine.
    pub fo_first: f64,
    pub fo_last: f64,
}

/// Fractional crystallisation of olivine alone from `melt` (ten oxides in
/// `OXP` order, FeO = total iron, raw wt%) until its MgO, renormalised to
/// 100, falls to `target_mgo`. Each step removes olivine of mass `step`
/// (fraction of the current melt) in Fe-Mg equilibrium with the melt by
/// `kd`, counting only the ferrous share `fe2` of the iron (Herzberg &
/// Asimow's PRIMELT3 input Fe2+/Fe* = 0.9 for Mauna Kea; primary-melt.md
/// (d), cell F5). The olivine is (Mg,Fe)2SiO4 only.
/// judgment: olivine carries no CaO, MnO, NiO, Cr2O3 (small in the sources'
/// analyses: Davis Table 4 CaO 0.25-0.29, MnO 0.12-0.13 wt%).
/// Mass is conserved exactly in exact arithmetic: melt_before = melt_after
/// x (1 - dm) + olivine x dm, oxide by oxide.
pub fn olivine_fractionate(melt: &[f64; N_PRIMARY], fe2: f64, kd: f64, target_mgo: f64, step: f64) -> Fractionated {
    let iof = |o: Ox| OXP.iter().position(|x| *x == o).unwrap();
    let (isi, ife, img) = (iof(Ox::SiO2), iof(Ox::FeO), iof(Ox::MgO));
    let (m_mgo, m_feo, m_sio2) = (Ox::MgO.molar_mass(), Ox::FeO.molar_mass(), Ox::SiO2.molar_mass());
    let mut c = *melt;
    let start: f64 = c.iter().sum();
    let mut remaining = 1.0f64; // melt mass, fraction of the start
    let mut fo_first = None;
    let mut fo_last = 0.0;
    for _ in 0..100_000 {
        let t: f64 = c.iter().sum();
        if c[img] * 100.0 / t <= target_mgo {
            break;
        }
        // Olivine in equilibrium: (Fe/Mg)ol = kd (Fe2+/Mg)liq, molar.
        let fe_mg_liq = (fe2 * c[ife] / m_feo) / (c[img] / m_mgo);
        let x_mg = 1.0 / (1.0 + kd * fe_mg_liq);
        fo_first.get_or_insert(x_mg);
        fo_last = x_mg;
        // Olivine oxide wt%: per mole 2x MgO + 2(1-x) FeO + SiO2.
        let mass = 2.0 * x_mg * m_mgo + 2.0 * (1.0 - x_mg) * m_feo + m_sio2;
        let mut ol = [0.0; N_PRIMARY];
        ol[img] = 100.0 * 2.0 * x_mg * m_mgo / mass;
        ol[ife] = 100.0 * 2.0 * (1.0 - x_mg) * m_feo / mass;
        ol[isi] = 100.0 * m_sio2 / mass;
        // Scale to the sum the melt is carried in, so the books stay in one unit.
        for v in ol.iter_mut() {
            *v *= start / 100.0;
        }
        for i in 0..N_PRIMARY {
            c[i] = (c[i] - step * ol[i]) / (1.0 - step);
        }
        remaining *= 1.0 - step;
    }
    Fractionated { melt: c, olivine: 1.0 - remaining, fo_first: fo_first.unwrap_or(0.0), fo_last }
}

/// The element moles (whole) of `mass_g` grams of an analysis in the ten
/// `OXP` oxides (wt%, any total: rescaled to 100), iron all ferrous.
/// Each oxide's moles are rounded to whole; O follows the oxides' own
/// stoichiometry exactly from the rounded cation moles.
/// judgment: iron counted as FeO (Fe2+) throughout; Fe3+ enters later
/// (Kress & Carmichael via secondary sources is read but not built).
pub fn element_moles(analysis: &[f64; N_PRIMARY], mass_g: f64) -> [i64; crate::world::matter::N_EL] {
    use crate::world::matter::El;
    let el_of = |o: Ox| -> El {
        match o {
            Ox::SiO2 => El::Si,
            Ox::TiO2 => El::Ti,
            Ox::Al2O3 => El::Al,
            Ox::Cr2O3 => El::Cr,
            Ox::FeO => El::Fe,
            Ox::MnO => El::Mn,
            Ox::MgO => El::Mg,
            Ox::CaO => El::Ca,
            Ox::Na2O => El::Na,
            Ox::K2O => El::K,
            _ => unreachable!("not one of the ten"),
        }
    };
    let total: f64 = analysis.iter().sum();
    let mut out = [0i64; crate::world::matter::N_EL];
    for (i, o) in OXP.iter().enumerate() {
        let (cat, oxy) = o.cations_oxygens();
        let mol_ox = mass_g * analysis[i] / total / o.molar_mass();
        let cations = libm::round(mol_ox * cat as f64) as i64;
        // Oxygen from the rounded cations, so the oxide stays whole-formula
        // where cat divides evenly, and within half a mole otherwise.
        let oxygens = (cations * oxy as i64 + cat as i64 / 2) / cat as i64;
        out[el_of(*o) as usize] += cations;
        out[El::O as usize] += oxygens;
    }
    out
}

/// A mantle parcel of `mass_g` grams of `source` melted along `path`
/// (`pooled_melt`), split into whole moles: the pooled melt as a Glass
/// and the residue as what is left, so that melt + residue = source
/// EXACTLY, element by element (the residue is the integer difference, not
/// a second rounding). Returns (source, melt, residue). The ten oxides only:
/// `melt_parcel_traced` adds the traces.
pub fn melt_parcel(
    source: &Oxides,
    mass_g: f64,
    path: &[(f64, f64)],
) -> (super::layer::Glass, super::layer::Glass, super::layer::Glass) {
    melt_parcel_traced(source, &[], mass_g, path)
}

/// `melt_parcel` with the source's trace elements (`source_ppm`: ppm by weight of
/// the twelve, e.g. `mantle::silicate_trace_source`) carried into the melt by the
/// residue's mineral D's (`pooled_melt_traces`, `Sets::DEFAULT`): the element
/// vectors of all three glasses then hold the traces (El 23-34), in whole moles,
/// the source's and the melt's rounded and the residue the integer difference (the
/// melt never takes more of a trace than the source holds). With `source_ppm`
/// empty it is `melt_parcel`, exactly. No sulphide here: this path has no temperature, so an
/// `(El::S, ppm)` entry is left out (`ridge::parcel_traced` and `arc::arc_parcel_traced` melt
/// with the mantle's sulphide, `pooled_melt_sulphide`).
pub fn melt_parcel_traced(
    source: &Oxides,
    source_ppm: &[(El, f64)],
    mass_g: f64,
    path: &[(f64, f64)],
) -> (super::layer::Glass, super::layer::Glass, super::layer::Glass) {
    use super::layer::Glass;
    let pm = pooled_melt(source, path);
    let mut src = element_moles(&source_vector(source), mass_g);
    let mut melt = element_moles(&pm.melt, mass_g * pm.f);
    // The melt never takes more of an element than the source holds.
    for k in 0..melt.len() {
        melt[k] = melt[k].min(src[k]);
    }
    let mut res = [0i64; crate::world::matter::N_EL];
    for k in 0..res.len() {
        res[k] = src[k] - melt[k];
    }
    if !source_ppm.is_empty() {
        let c0 = trace_source(source, source_ppm);
        let pt = pooled_melt_traces(&c0, path, Sets::DEFAULT);
        let (s_tr, mut m_tr) = (trace_moles(&c0, mass_g), trace_moles(&pt.melt, mass_g * pt.f));
        for e in TRACE_ELS.iter().filter(|e| e.is_trace()) {
            let k = *e as usize;
            m_tr[k] = m_tr[k].min(s_tr[k]);
            src[k] = s_tr[k];
            melt[k] = m_tr[k];
            res[k] = s_tr[k] - m_tr[k];
        }
    }
    (Glass { el: src, fe3: 0 }, Glass { el: melt, fe3: 0 }, Glass { el: res, fe3: 0 })
}

#[cfg(test)]
#[path = "../../../tests/world/chem/primary__tests.rs"]
mod tests;
