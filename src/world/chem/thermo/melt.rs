//! A silicate melt in the Gibbs minimisation: a non-ideal liquid solution
//! that coexists with the ds62 minerals and the pure H2O / CO2 fluids, found
//! by the PSEUDOCOMPOUND method (as Perple_X does it). `equilibrate` is the
//! new, opt-in entry; `metamorphose` and `metamorphose_without` are untouched.
//!
//! Sources (copies at source notes: , the reader's notes in
//! `melt-model.md`, section numbers are that file's; raw files in
//! `raw-melt/`):
//! - The liquid is `liq_G25w`, Green, Holland, Powell, Weller & Riel (2025),
//!   J. Petrology 66(1) egae079, the corrected and recalibrated successor of
//!   Holland, Green & Powell (2018). H18's own liquid was withdrawn by its
//!   authors ("incorrect, do not use", hpxeosandthermocalc.org), and is not
//!   here. Every number of `liq_G25w` is copied from the authors' THERMOCALC
//!   a-x file `g25/tc-thermoinput-igG25-H18corr-2024-12-21/tc-ig51G25.txt.nl`
//!   (line cites at each number; the file's own W table has 66 pairs, the
//!   delG list 12 end-members).
//! - `LiqModel::G16` is the ds62-native fallback: Green et al. 2016, J.
//!   Metamorphic Geol. 34:845-869, the `liq` of `tc-mb50NCKFMASHTO`
//!   (`mb/.../metabasite_set_full_descriptions.nl` lines 40-166). It has no
//!   ferric iron and no TiO2, is calibrated to 13 kbar, and is the one
//!   whose THERMOCALC 3.50 benchmark outputs the bundle carries
//!   (`mb/bench/0_summary_files-20200918-2130/`): the tests reproduce them.
//! - The liquid species' own Gibbs energy (HP dataset, liquid branch,
//!   `impl/g633.pdf`, section 2): the ds636 records of qL, silL, woL, foL, faL,
//!   abL, kspL, hemL, eskL, ruL, h2oL (`DS636_LIQ`, an OVERLAY: ds62 has no
//!   hemL, eskL or ruL, and its h2oL is up to 8 kJ different, section 5.1)
//!   for G25; the ds62 records (`DS62_LIQ`) for G16.
//!
//! The Gibbs energy of the liquid, per mole of its mixing units (sum of the
//! end-member proportions p_i = 1), kJ, K, kbar (sections 2, 3):
//!   G = sum_i p_i [ G_i + RT ln a_i + RT ln gamma_i ]
//!   G_i = (sum of the dataset species of the end-member's recipe) + a + b T + c P
//!   a_i  = the ideal activities of the model's sites (`ln_a_g25`, `ln_a_g16`)
//!   RT ln gamma_l = (U p)_l / A - alpha_l (p U p) / (2 A^2),
//!     U_ij = 2 alpha_i alpha_j W_ij / (alpha_i + alpha_j), A = sum alpha_i p_i
//! (the asymmetric van Laar formalism of Holland & Powell 2003; this closed
//! form is the derivative of its G_ex = sum_{i<j} phi_i phi_j B_ij and equals
//! the printed `RT ln gamma_l = - sum_{i<j} q_i q_j W*_ij`, a test checks the
//! two against each other and against the reader's reference vector).
//! One end-member is ORDERED (ctL = wo1L + slL - q4L/4 in G25, anoL = woL +
//! silL in G16): its proportion is not free but fixed by the internal
//! equilibrium mu_ord = sum_k nu_k mu_k at each macroscopic composition
//! (`eval_pc`), as the authors' fO2melt does it.
//!
//! The minimisation (`equilibrate`): the liquid's composition space (the
//! proportions of the disordered end-members, a simplex) is discretised into
//! fixed-composition pseudocompounds, each with its G at (P, T) from the
//! internal equilibrium above, each a column of the same linear program as
//! the pure phases (rows are elements, so oxygen and the ferric iron of hmL
//! are in the rows; rows that are combinations of others, such as O of an
//! iron-free bulk or Al when Al = Na + K, are dropped: `independent_rows`).
//! The first discretisation is a net (the pure end-members, every pair at
//! 1/4, 1/2, 3/4, the bulk itself as a liquid, 400 quasi-random points) plus,
//! for each mineral and fluid, the bulk less the amount of it that makes
//! melt + that phase least in Gibbs energy (a line search): so the exact
//! two-phase melts are in the pool at the start. Every pseudocompound ever
//! made stays in the LP (as in Perple_X). Each round solves the LP (warm
//! started from the last basis) and then re-grids around what it chose, and
//! around the six cheapest others: a move of `delta` between every pair of
//! species, and successive-substitution steps down the tangent-plane gradient
//! mu_k - y.f_k at the LP's duals and at least-squares duals that the liquid's
//! own chemical potentials and the minerals agree on. `delta` halves each
//! time a round did not lower the LP's Gibbs energy by more than `tol_kj` per
//! mixing unit of liquid; it starts at 0.05 and the grid is done when it has
//! reached `delta_min` (5e-4) and two rounds in a row did not. The result is
//! a vertex of an LP: whole moles come out exactly (the liquid is the integer
//! remainder of the bulk after the minerals and the fluid are floored, fitted
//! to the model by `fit_liquid`; what had to be left out and the shift of the
//! remainder from the LP's liquid are reported).
//!
//! The solid solutions (`ss.rs`, data `ss_data.rs`) are columns of the same
//! program. Each solution of the model's set (`EqOpts::ss_set`: the 2025
//! igneous set with G25, the 2016 metabasite set with G16) has its own pool of
//! pseudocompounds (a proportion vector of its end-members, its Gibbs energy,
//! its element moles per mixing unit). The pure end-members a solution is
//! made of (`phase_of_ds62` of its single-species end-members) stand out of
//! the program (they stay in the very first feasibility solve); the first
//! pool is a net (the pure end-members, every pair at 1/4, 1/2, 3/4, the
//! centroid), and each round prices the LP's element potentials (the LP's own
//! duals and the least-squares duals) out of the solution's Gibbs energy by a
//! damped Newton minimisation (`SsCtx::price`) from what the LP chose of it
//! and its three cheapest others, so the pool gains the exact stationary
//! compositions; two columns of one solution closer than 1e-5 in L1 are one
//! column (and every column of any phase in one cell of `key_of`'s 1e-4 grid), unless the
//! later one is the stability test's and lowers the Gibbs energy at the LP's element
//! potentials: the grid does not stop that one (`Pool::admit`). An end-member below `P_TRIM` is absent. Whole moles: the
//! columns the LP took are merged when they are one phase (within 0.02 in L1),
//! each phase holds the floor of its element moles, and the liquid is the
//! remainder as before (`Equilibrium::solutions`, `SolidSolution::elements`).
//! `EqOpts::solutions` (default on, and only with a melt) and `EqOpts::only`
//! switch them.
//!
//! THE STABILITY TEST (the global check). The LP is optimal over the columns
//! it has; the re-grid only prices from what the LP chose and its few cheapest
//! others, by a Newton minimisation that ends, from most starts, in a poor
//! basin of the (non-convex) driving force. A phase whose composition basin
//! no start has visited (a garnet, a biotite of another Ti or Fe3+ content) is
//! never priced, and the grid ends in a local minimum: the upper continental
//! crust at 8 kbar and 780 C ended at 15.9% melt with no amphibole, where the
//! lowest-G assemblage has 3.4% (the biotite holding the titanium, no ilmenite,
//! no clinopyroxene), 2.4e8 kJ lower; a wet basalt at 900 C and 10 kbar kept
//! its amphibole where a garnet-clinopyroxene assemblage is 285 kJ lower, and
//! the 4% H2O basalt's stage-A solidus fell from 701 to 636 C. When the grid
//! has converged (two rounds with no fall of G at `delta_min`), the LP's
//! element potentials y are taken and, for every solid solution, the driving
//! force G(p) - y.A(p) (the reduced cost: what the phase gains per mixing unit
//! by entering) is minimised over its whole composition space from several
//! starts (`SsCtx::unstable`): the net and 400 quasi-random compositions
//! (Halton, no random numbers) screened by their driving force, the 16 lowest
//! of them that are apart, the centroid, and every composition the assemblage
//! already has with the weighted mean of each solution's columns (whose
//! driving force two chosen columns' mean can undercut); each start is
//! minimised as it is and after successive substitution down the driving force
//! (`SsCtx::mirror`, which finds basins Newton does not), then by a damped
//! Newton. For the liquid, 2000 quasi-random compositions the net did not have
//! are priced at y. A minimum below minus `tol_kj` is a phase that lowers the
//! Gibbs energy (by LP duality the continuous problem has no better assemblage
//! once none is left): its column goes into the pool and the grid goes on; at
//! most 12 such rounds. The pool is only added to until it passes `PRUNE_AT`
//! columns, when the columns furthest above the LP's duals go (never the basis,
//! the columns the LP took or the round's new ones): a pool full at `POOL_CAP`
//! takes no more, and the wet basalts ended there. The whole-mole bookkeeping
//! that follows is as before, so the book is exact. Every round up to the first
//! convergence is the earlier method's, and columns only come in after it, so
//! the Gibbs energy of the answer is never above the earlier method's at the
//! same (bulk, P, T) except where pruning drops what a later round would have
//! needed. If the LP fails on new columns (a singular basis), the pool goes back
//! to the last LP that solved and the result says `converged: false`; if the
//! final re-solve of the chosen columns fails, the pool LP's own amounts stand.
//!
//! THE FLUXES (`EqOpts::fluxes`, `Fluxes`; sources: source notes: fluxes.md, section 1d). F, B and Li are carried IN THE LIQUID, on top of
//! the bulk, as whole moles with no oxygen of their own (the ledger `trace.rs` and `anatexis.rs` keep): no phase of the set holds any of them
//! (no topaz, cryolite, fluorite, borate, tourmaline, Li mica or phosphate: not modelled), so the liquid holds ALL of each in every assemblage
//! and `Liquid::fluxes` says so; they are not in `Liquid::elements`, `mass_g` or `oxide_wt`, and `liquid + minerals + fluids + rounding =
//! bulk` is unchanged. Consequences, stated: the liquid never vanishes while a flux is in the bulk (below the silicate solidus it is a
//! shrinking melt that is mostly the complexes: `Liquid::proportions` rfL/rbL/liL), and F beyond the Na that can complex it is refused
//! (`Infeasible`).
//! - F and B: Burnham & Nekvasil 1986 (Am. Mineral. 71:239) Reaction 19, 8 HF + 4 NaAlSi3O8 = Na4Al(4/3)F8 (cryolite) + 11/6 dpy + 5/3 Si4O8
//!   + 4 H2O, and Reaction 20, B2O3 + albite = Na2B4O7 (their ntb, scaled to 8 O) + 11/7 dpy + qz, with dpy = Al(16/11) Si(32/11) O8; both
//!   "must run essentially to completion" to fit Manning's F minima. So every F (B) is the products of the reaction: `rfL` (`rbL`) is the
//!   products' elements (Na, Al and Si of the albite they consumed, and the F or B) in B&N's proportions, and it is ONE ideal particle per unit
//!   of 8 anions (the products as separate ideal species mix with the same entropy, up to a constant of the fixed amount). It dilutes the
//!   others' activities through the sum of proportions being 1 (no W with anything) and takes its Na, Al and Si from the species of G25 (the
//!   leftover free melt keeps the albite's Al = Na: it does not turn peraluminous). The water the reaction makes is not in the engine's
//!   ledger (the F and B are atoms on top of the oxides): in a saturated melt it would leave as fluid. The G of `rfL`, `rbL`, `liL` is an
//!   arbitrary constant (0): it is the same in every assemblage and cancels.
//!   Their effect, as the haplogranite minimum, is only the dilution by these ideal species and the albite they lock: the engine gets about
//!   half of the experiments' F depression and a third to two thirds of B's (the tests print every one as inside or MISS against the
//!   sources, none loosened); B&N's own model had more than ideal dilution of these species can give (a cryoscopic redo of Reaction 19
//!   with their Table 1a equations and a water X_w that puts the flux-free minimum at their 750 C gives 9, 19 and 39 K for 1, 2 and 4 wt% F).
//! - Li: fluxes.md has no thermodynamic treatment of Li (B&N's Li analogue of ntb needs B and gives no number; Wyllie & Tuttle 1964's and
//!   Stewart 1978's depressions are the only data). `liL` is an IDEAL SOLUTE of one particle per Li atom: an assumption, not a fit and not
//!   sourced; its effect is far under the 90 K per wt% Li2O of the data (printed). P: no treatment at all (the sources give no per-wt%
//!   relation, only "under 550 C at 200 MPa"): it is not an input; the caller's ledger keeps it, and it does nothing here.
//! - The pegmatite chapter's use: `crust::differentiate_melt` passes `equilibrate` only the handled elements (F, B, Li are the traces
//!   `trace.rs` carries, not in its `liq`), so the fluxes reach this engine only from a caller that holds their ledger (the test
//!   `the_granite_melt_with_its_fluxes_...`, whose driver does what `differentiate_melt` does with the fluxes passed). Put in `EqOpts` of
//!   `MeltPath::eq` they would also go to every rock re-equilibrated at the Moho: they belong in the bulk of the liquid's own calls.
//!
//! judgments (each also at its line):
//! - P is the absolute pressure for the liquid species (the dataset's own
//!   P0 = 0.001 kbar is in its Tait integral); the solids and fluids of
//!   thermo.rs measure from 1 bar (P = 0 is 1 bar): the two differ by 1 bar
//!   (at most 0.01 kJ in any phase difference), below every tolerance here.
//! - R is the exact SI value (THERMOCALC prints with 0.0083144: 7.5e-6
//!   relative, below the benchmark tolerance).
//! - ekL (Cr) is in the model and in the tests; Cr is not a `HANDLED`
//!   element, so a bulk never has it and the liquid has no ekL.
//! - CO2, S, P, Mn are not in the liquid (section 10); a CO2 fluid stays a
//!   pure phase beside it.

use std::collections::HashSet;

use super::ss::{active_ems, defs, SolidSolution, SsCtx, SsSet, NE};
use super::{all_candidates, counts, g_comp, handled, oxide_o_halves, phase_of_ds62, redox_reconcile, solve_dense, Comp, Fluid, ThermoError, EPS_FEAS, R_KJ, T0};
use crate::world::chem::oxide::aw;
use crate::world::chem::phase::Phase;
use crate::world::matter::{El, ELS, N_EL};

// ---------------------------------------------------------------------------
// The dataset's liquid species
// ---------------------------------------------------------------------------

/// One dataset record of a liquid species (the HP dataset's liquid branch,
/// section 2): kJ, K, kbar. Cp = a only (b = c = d = 0 for every liquid used).
#[derive(Clone, Copy, Debug)]
pub struct LiqRec {
    pub name: &'static str,
    /// The line of the record's name in the file it is copied from.
    pub line: u16,
    pub h: f64,
    pub s: f64,
    pub v: f64,
    pub a: f64,
    pub alpha0: f64,
    pub k0: f64,
    pub k1: f64,
    /// K'', printed by ds62; `None` for ds636, whose file omits it and whose
    /// dataset rule (hp636ver.dat) is K'' = -K'/K0.
    pub k2: Option<f64>,
    pub dkdt: f64,
}

const fn lr(name: &'static str, line: u16, h: f64, s: f64, v: f64, a: f64, alpha0: f64, k0: f64, k1: f64, k2: Option<f64>, dkdt: f64) -> LiqRec {
    LiqRec { name, line, h, s, v, a, alpha0, k0, k1, k2, dkdt }
}

/// The ds62 liquid records G16 needs, as printed in `raw-melt/ds62/ds62.lf.txt`
/// (the `line` is the record's name line there).
pub static DS62_LIQ: [LiqRec; 8] = [
    lr("qL", 872, -921.07, 0.01630, 2.7300, 0.0825, 0.0000000, 220.0, 9.46, Some(-0.04300), -0.03500),
    lr("silL", 900, -2593.43, 0.01000, 6.0510, 0.2530, 0.0000408, 220.0, 6.36, Some(-0.02890), -0.02900),
    lr("woL", 888, -1642.22, 0.02250, 3.9650, 0.1674, 0.0000669, 305.0, 9.38, Some(-0.03080), -0.02000),
    lr("foL", 880, -2237.35, -0.06200, 4.3120, 0.2694, 0.0000920, 362.0, 10.06, Some(-0.02780), -0.04400),
    lr("faL", 884, -1463.02, 0.09600, 4.6770, 0.2437, 0.0001071, 290.0, 10.42, Some(-0.03590), -0.05500),
    lr("abL", 912, -3926.52, 0.14990, 10.8580, 0.3580, 0.0000337, 176.0, 14.35, Some(-0.08150), -0.02600),
    lr("kspL", 908, -3985.19, 0.12920, 11.4310, 0.3680, 0.0000493, 173.0, 6.84, Some(-0.03930), -0.00900),
    lr("h2oL", 876, -295.01, 0.04550, 1.3900, 0.0800, 0.0005210, 50.60, 4.00, Some(-0.07900), -0.00370),
];

/// The ds636 liquid records of the G25 overlay, as printed in
/// `raw-melt/g25/.../tc-ds636.txt.nl` (the `line` is the record's name line).
/// K'' is the dataset's rule -K'/K0 (`k2: None`).
pub static DS636_LIQ: [LiqRec; 11] = [
    lr("qL", 1253, -921.102, 0.01640, 2.7300, 0.0825, 0.0000000, 220.0, 9.46, None, -0.03500),
    lr("silL", 1288, -2593.972, 0.01000, 6.0510, 0.2530, 0.0000408, 220.0, 6.36, None, -0.02900),
    lr("woL", 1273, -1642.633, 0.02250, 3.9850, 0.1674, 0.0000669, 325.0, 9.38, None, -0.02000),
    lr("foL", 1263, -2237.206, -0.06200, 4.3120, 0.2694, 0.0000920, 362.0, 10.06, None, -0.04400),
    lr("faL", 1268, -1462.697, 0.09600, 4.6770, 0.2437, 0.0001071, 290.0, 10.42, None, -0.05500),
    lr("abL", 1303, -3925.460, 0.14990, 10.8580, 0.3580, 0.0000337, 176.0, 14.35, None, -0.02600),
    lr("kspL", 1298, -3985.140, 0.12920, 11.4310, 0.3680, 0.0000493, 173.0, 6.84, None, -0.00900),
    lr("hemL", 1248, -875.035, -0.03320, 3.2208, 0.2290, 0.0001953, 230.0, 4.00, None, -0.04600),
    lr("eskL", 1243, -1062.178, 0.06330, 3.7090, 0.1576, 0.0000703, 150.0, 6.00, None, -0.03500),
    lr("ruL", 1318, -947.875, 0.00100, 1.7032, 0.1118, 0.0002901, 149.0, 8.00, None, -0.03500),
    lr("h2oL", 1258, -281.655, 0.06660, 1.3355, 0.0650, 0.0006260, 42.28, 4.00, None, -0.01060),
];

/// The dataset's reference pressure in the liquid's Tait integral, kbar
/// (`g633.pdf`: P0 = 0.001).
const P0_LIQ: f64 = 0.001;

/// G(P, T) of a liquid species, kJ/mol (section 2; P absolute, kbar):
///   G = H - T S + a (T - T0) - T a ln(T/T0) + V(T) [ ... ] / [ ... ]
/// with K(T) = K0 + dK/dT (T - T0), V(T) = V0 exp(alpha0 (T - T0)) and the
/// Tait integral (the same form as the solids', thermal pressure 0).
pub fn g_liq(r: &LiqRec, p_kbar: f64, t_k: f64) -> f64 {
    let k = r.k0 + r.dkdt * (t_k - T0);
    let k1 = r.k1;
    let k2 = r.k2.unwrap_or(-r.k1 / r.k0);
    let ta = (1.0 + k1) / (1.0 + k1 + k * k2);
    let tb = (k1 + k1 * k1 - k * k2) / (k * (1.0 + k1));
    let tc = (1.0 + k1 + k * k2) / (k1 + k1 * k1 - k * k2);
    let v = r.v * libm::exp(r.alpha0 * (t_k - T0));
    let num = (p_kbar - P0_LIQ) * (1.0 - ta)
        + ta * (libm::pow(1.0 + tb * P0_LIQ, 1.0 - tc) - libm::pow(1.0 + tb * p_kbar, 1.0 - tc)) / (tb * (tc - 1.0));
    let den = (1.0 - ta) + ta * libm::pow(1.0 + tb * P0_LIQ, -tc);
    let cp = r.a * (t_k - T0) - t_k * r.a * libm::log(t_k / T0);
    r.h - t_k * r.s + cp + v * num / den
}

// ---------------------------------------------------------------------------
// The two models
// ---------------------------------------------------------------------------

/// Most end-members of any model here (G25 has 12 and the 3 flux species).
pub const NMAX: usize = 15;

/// Which liquid.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum LiqModel {
    /// `liq_G25w`, ds636 overlay: the 2025 corrected, recalibrated liquid
    /// (basalt to granite, wet below 20 kbar).
    G25,
    /// G16, ds62-native: tonalitic to granitic metabasite melts to 13 kbar;
    /// no Fe3+, no TiO2.
    G16,
}

/// One end-member of a liquid model.
struct Em {
    name: &'static str,
    /// The dataset species it is made of (record name, coefficient).
    recipe: &'static [(&'static str, f64)],
    /// DeltaG = a + b T + c P (kJ, K, kbar).
    dg: (f64, f64, f64),
    /// The size parameter alpha (G25 prints v = 100 alpha).
    alpha: f64,
    /// Element counts of one mixing unit (per formula).
    el: &'static [(El, f64)],
}

struct Def {
    name: &'static str,
    recs: &'static [LiqRec],
    ems: &'static [Em],
    /// (i, j, a, c): W_ij = a + c P, kJ, P in kbar (b = 0 throughout).
    w: &'static [(usize, usize, f64, f64)],
    /// The ordered end-member's index.
    ord: usize,
    /// ordered = sum nu_k species_k (disordered species consumed).
    nu: &'static [(usize, f64)],
    /// ln of the ideal activities of every end-member at proportions p.
    ln_a: fn(&[f64; NMAX], &mut [f64; NMAX]),
    /// The disordered-species amounts (sum not 1; element moles in, mixing
    /// units out) that make an element vector, or `None` if it is not a
    /// liquid of this model.
    from_el: fn(&[f64; N_EL]) -> Option<[f64; NMAX]>,
}

fn ln(x: f64) -> f64 {
    libm::log(x.max(1e-300))
}

/// G25's ideal activities (section 3.4, from `tc-ig51G25.txt.nl` 374-420 and
/// the site fractions of 168-212, in proportions; f = xv^2/sumT = 1 - p_h2o1L).
fn ln_a_g25(p: &[f64; NMAX], out: &mut [f64; NMAX]) {
    let f = 1.0 - p[11];
    let sm = 4.0 * p[3] + 4.0 * p[4] + p[2] + p[1];
    let pol = p[3] + p[4];
    let lf = ln(f);
    out[0] = lf + ln(p[0]);
    out[1] = lf + 2.0 * ln(p[1]) - ln(sm);
    out[2] = lf + 2.0 * ln(p[2]) - ln(sm);
    out[3] = lf + ln(pol) + 4.0 * (ln(4.0 * p[3]) - ln(sm));
    out[4] = lf + ln(pol) + 4.0 * (ln(4.0 * p[4]) - ln(sm));
    for i in 5..=10 {
        out[i] = lf + ln(p[i]);
    }
    out[11] = 2.0 * ln(p[11]);
    // the flux species: ideal solutes of the same melt (the others' proportions
    // are diluted by them through the sum of p being 1)
    for i in 12..NMAX {
        out[i] = lf + ln(p[i]);
    }
}

/// G16's ideal activities (`metabasite_set_full_descriptions.nl` 110-120;
/// "5-fold entropy of mixing from the M site"); fac = 1 - p_h2oL.
fn ln_a_g16(p: &[f64; NMAX], out: &mut [f64; NMAX]) {
    let lf = ln(1.0 - p[7]);
    let pol = p[5] + p[6];
    out[0] = lf + ln(p[0]);
    out[1] = lf + ln(p[1]);
    out[2] = lf + ln(p[2]);
    out[3] = lf + ln(p[3]);
    out[4] = lf + ln(p[4]);
    out[5] = lf + ln(pol) + 5.0 * (ln(p[5]) - ln(pol));
    out[6] = lf + ln(pol) + 5.0 * (ln(p[6]) - ln(pol));
    out[7] = 2.0 * ln(p[7]);
    out[8] = lf + ln(p[8]);
}

/// Oxygen of the plain oxides of an element vector (SiO2, TiO2, Al2O3, CaO,
/// MgO, FeO, Na2O, K2O, H2O, Cr2O3), moles of O. The oxygen beyond it is
/// half a mole per Fe3+.
fn plain_oxygen(el: &[f64; N_EL]) -> f64 {
    let g = |e: El| el[e as usize];
    2.0 * g(El::Si) + 2.0 * g(El::Ti) + 1.5 * g(El::Al) + g(El::Ca) + g(El::Mg) + g(El::Fe) + 0.5 * g(El::Na) + 0.5 * g(El::K) + 0.5 * g(El::H) + 1.5 * g(El::Cr)
}

/// A negative amount under this many moles is rounding, not chemistry.
const NEG_TOL: f64 = 1e-6;

fn from_el_g25(el: &[f64; N_EL]) -> Option<[f64; NMAX]> {
    let g = |e: El| el[e as usize];
    let hm = 2.0 * (g(El::O) - plain_oxygen(el)); // FeO1.5 units: one per Fe3+
    let fe = g(El::Fe);
    if hm < -NEG_TOL || hm > fe + NEG_TOL {
        return None;
    }
    let mut n = [0.0; NMAX];
    // the fluxes hold all the F and B, with the Na, Al and Si of the albite they consumed
    let n_rf = g(El::F) * 17.0 / 48.0; // rfL: 48/17 F, 24/17 Na, 24/17 Al, 32/17 Si
    let n_rb = g(El::B) * 9.0 / 16.0; // rbL: 16/9 B, 8/9 Na, 8/9 Al, 16/9 Si
    let na = g(El::Na) - 24.0 / 17.0 * n_rf - 8.0 / 9.0 * n_rb;
    let al = g(El::Al) - 24.0 / 17.0 * n_rf - 8.0 / 9.0 * n_rb;
    let si = g(El::Si) - 32.0 / 17.0 * n_rf - 16.0 / 9.0 * n_rb;
    n[12] = n_rf;
    n[13] = n_rb;
    n[14] = g(El::Li);
    n[3] = g(El::Mg) / 4.0; // fo2L
    n[4] = (fe - hm).max(0.0) / 4.0; // fa2L
    n[5] = na; // jdL
    n[9] = g(El::K); // kjL
    n[8] = g(El::Ti); // tiL
    n[11] = g(El::H) / 2.0; // h2o1L
    n[6] = hm.max(0.0); // hmL
    n[7] = g(El::Cr); // ekL
    n[2] = g(El::Ca); // wo1L, ctL not split out
    n[1] = (al - na - g(El::K)) / 2.0; // slL
    n[0] = (si - n[1] - n[2] - 2.0 * n[3] - 2.0 * n[4] - 2.0 * n[5] - 2.0 * n[9]) / 4.0; // q4L
    n.iter().all(|&x| x >= -NEG_TOL).then_some(n)
}

fn from_el_g16(el: &[f64; N_EL]) -> Option<[f64; NMAX]> {
    let g = |e: El| el[e as usize];
    if (g(El::O) - plain_oxygen(el)).abs() > NEG_TOL || g(El::Ti) > NEG_TOL || g(El::Cr) > NEG_TOL {
        return None; // no Fe3+, no TiO2, no Cr2O3 in G16's liquid
    }
    let mut n = [0.0; NMAX];
    n[1] = g(El::Na); // abL
    n[2] = g(El::K); // kspL
    n[3] = g(El::Ca); // wo1L
    n[4] = (g(El::Al) - g(El::Na) - g(El::K)) / 2.0; // sl1L
    n[5] = g(El::Fe) / 4.0; // fa2L
    n[6] = g(El::Mg) / 4.0; // fo2L
    n[7] = g(El::H) / 2.0; // h2oL
    n[0] = (g(El::Si) - 3.0 * n[1] - 3.0 * n[2] - n[3] - n[4] - 2.0 * n[5] - 2.0 * n[6]) / 4.0; // q4L
    n.iter().all(|&x| x >= -NEG_TOL).then_some(n)
}

static EMS_G25: [Em; 15] = [
    Em { name: "q4L", recipe: &[("qL", 4.0)], dg: (1.57, 0.0, -0.031), alpha: 1.00, el: &[(El::Si, 4.0), (El::O, 8.0)] },
    Em { name: "slL", recipe: &[("silL", 1.0)], dg: (7.07, 0.0, -0.334), alpha: 1.20, el: &[(El::Al, 2.0), (El::Si, 1.0), (El::O, 5.0)] },
    Em { name: "wo1L", recipe: &[("woL", 1.0)], dg: (0.65, 0.0, -0.130), alpha: 1.40, el: &[(El::Ca, 1.0), (El::Si, 1.0), (El::O, 3.0)] },
    Em { name: "fo2L", recipe: &[("foL", 2.0)], dg: (7.74, 0.0, -0.156), alpha: 2.40, el: &[(El::Mg, 4.0), (El::Si, 2.0), (El::O, 8.0)] },
    Em { name: "fa2L", recipe: &[("faL", 2.0)], dg: (13.85, 0.0, -0.054), alpha: 1.00, el: &[(El::Fe, 4.0), (El::Si, 2.0), (El::O, 8.0)] },
    Em { name: "jdL", recipe: &[("abL", 1.0), ("qL", -1.0)], dg: (11.31, 0.0, -0.092), alpha: 1.20, el: &[(El::Na, 1.0), (El::Al, 1.0), (El::Si, 2.0), (El::O, 6.0)] },
    Em { name: "hmL", recipe: &[("hemL", 0.5)], dg: (2.93, 0.0, -0.041), alpha: 1.00, el: &[(El::Fe, 1.0), (El::O, 1.5)] },
    Em { name: "ekL", recipe: &[("eskL", 0.5)], dg: (25.02, 0.0, 0.244), alpha: 1.00, el: &[(El::Cr, 1.0), (El::O, 1.5)] },
    Em { name: "tiL", recipe: &[("ruL", 1.0)], dg: (-6.24, 0.0, -0.235), alpha: 1.00, el: &[(El::Ti, 1.0), (El::O, 2.0)] },
    Em { name: "kjL", recipe: &[("kspL", 1.0), ("qL", -1.0)], dg: (11.69, 0.0, -0.202), alpha: 1.00, el: &[(El::K, 1.0), (El::Al, 1.0), (El::Si, 2.0), (El::O, 6.0)] },
    Em { name: "ctL", recipe: &[("woL", 1.0), ("silL", 1.0), ("qL", -1.0)], dg: (-106.16, 0.055, 0.052), alpha: 1.00, el: &[(El::Ca, 1.0), (El::Al, 2.0), (El::Si, 1.0), (El::O, 6.0)] },
    Em { name: "h2o1L", recipe: &[("h2oL", 1.0)], dg: (3.59, -0.0041, 0.00065), alpha: 0.65, el: &[(El::H, 2.0), (El::O, 1.0)] },
    // THE FLUX SPECIES (Burnham & Nekvasil 1986 Reactions 19 and 20; module docs, THE FLUXES): ideal solutes with no
    // interaction with the others (no W) and an arbitrary constant G (0): all the F (or B) of a bulk is in them in every
    // assemblage (no phase here holds it), so their G cancels between assemblages. One unit is ONE ideal particle: a
    // fraction of the products of the reaction in the proportions B&N give them (the entropy of mixing of the products as
    // separate ideal species is that of this one species, up to a constant of the fixed amount). The F and B atoms are on
    // top of the oxides' oxygen (as the caller's ledger has them): the oxygen of a unit is that of its Na, Al and Si.
    // rfL: Reaction 19's cryolite + 11/6 dpy (8 F, 4 Na, 4 Al, 16/3 Si) over 17/6 particles.
    Em { name: "rfL", recipe: &[], dg: (0.0, 0.0, 0.0), alpha: 1.0, el: &[(El::Na, 24.0 / 17.0), (El::Al, 24.0 / 17.0), (El::Si, 32.0 / 17.0), (El::O, 112.0 / 17.0), (El::F, 48.0 / 17.0)] },
    // rbL: Reaction 20's Na tetraborate + 11/7 dpy (Na 16/7, B 32/7, Al 16/7, Si 32/7) over 18/7 particles.
    Em { name: "rbL", recipe: &[], dg: (0.0, 0.0, 0.0), alpha: 1.0, el: &[(El::Na, 8.0 / 9.0), (El::Al, 8.0 / 9.0), (El::B, 16.0 / 9.0), (El::Si, 16.0 / 9.0), (El::O, 16.0 / 3.0)] },
    // liL: Li as an ideal solute, one particle per Li atom. NOT from B&N (their Li analogue needs B and gives no number): fluxes.md has
    // no thermodynamic treatment of Li, so this is the ideal-solute assumption, not a fit (module docs, THE FLUXES).
    Em { name: "liL", recipe: &[], dg: (0.0, 0.0, 0.0), alpha: 1.0, el: &[(El::Li, 1.0)] },
];

static EMS_G16: [Em; 9] = [
    Em { name: "q4L", recipe: &[("qL", 4.0)], dg: (0.0, 0.0, 0.0), alpha: 1.0, el: &[(El::Si, 4.0), (El::O, 8.0)] },
    Em { name: "abL", recipe: &[("abL", 1.0)], dg: (0.0, 0.0, 0.0), alpha: 1.0, el: &[(El::Na, 1.0), (El::Al, 1.0), (El::Si, 3.0), (El::O, 8.0)] },
    Em { name: "kspL", recipe: &[("kspL", 1.0)], dg: (0.0, 0.0, 0.0), alpha: 1.0, el: &[(El::K, 1.0), (El::Al, 1.0), (El::Si, 3.0), (El::O, 8.0)] },
    Em { name: "wo1L", recipe: &[("woL", 1.0)], dg: (1.3, 0.0, 0.0), alpha: 1.0, el: &[(El::Ca, 1.0), (El::Si, 1.0), (El::O, 3.0)] },
    Em { name: "sl1L", recipe: &[("silL", 1.0)], dg: (-7.8, 0.0, 0.0), alpha: 1.0, el: &[(El::Al, 2.0), (El::Si, 1.0), (El::O, 5.0)] },
    Em { name: "fa2L", recipe: &[("faL", 2.0)], dg: (-8.2, 0.0, -1.4), alpha: 1.0, el: &[(El::Fe, 4.0), (El::Si, 2.0), (El::O, 8.0)] },
    Em { name: "fo2L", recipe: &[("foL", 2.0)], dg: (-4.0, 0.0, 0.0), alpha: 1.0, el: &[(El::Mg, 4.0), (El::Si, 2.0), (El::O, 8.0)] },
    Em { name: "h2oL", recipe: &[("h2oL", 1.0)], dg: (0.0, 0.0, 0.0), alpha: 1.0, el: &[(El::H, 2.0), (El::O, 1.0)] },
    Em { name: "anoL", recipe: &[("woL", 1.0), ("silL", 1.0)], dg: (-46.5, 0.0, -0.25), alpha: 1.0, el: &[(El::Ca, 1.0), (El::Al, 2.0), (El::Si, 2.0), (El::O, 8.0)] },
];

/// G25's W table: the 66 pairs of `tc-ig51G25.txt.nl` lines 223-298 (kJ, P in
/// kbar; the file's T column is 0 for every pair).
static W25: [(usize, usize, f64, f64); 66] = [
    (0, 1, 9.2, -0.08),
    (0, 2, -10.3, 0.0),
    (0, 3, -47.6, -4.31),
    (0, 4, -13.1, -0.53),
    (0, 5, -15.5, -0.11),
    (0, 6, 20.0, 0.0),
    (0, 7, 0.0, 0.0),
    (0, 8, 24.1, 0.0),
    (0, 9, -20.1, -0.05),
    (0, 10, -14.2, 0.03),
    (0, 11, 18.7, -0.71),
    (1, 2, -28.5, 0.83),
    (1, 3, 1.2, 0.1),
    (1, 4, 2.5, 0.0),
    (1, 5, 18.8, 0.04),
    (1, 6, -5.0, 0.0),
    (1, 7, 0.0, 0.0),
    (1, 8, 16.2, -0.04),
    (1, 9, 6.9, 0.1),
    (1, 10, 3.7, 0.0),
    (1, 11, 24.3, -0.94),
    (2, 3, 25.9, 0.07),
    (2, 4, 13.9, 0.0),
    (2, 5, 0.1, -0.03),
    (2, 6, 0.0, 0.0),
    (2, 7, 0.0, 0.0),
    (2, 8, 17.9, 0.0),
    (2, 9, -0.5, 0.1),
    (2, 10, 9.6, -0.04),
    (2, 11, 53.2, -1.1),
    (3, 4, 17.9, 0.03),
    (3, 5, 0.1, 0.07),
    (3, 6, 0.0, 0.0),
    (3, 7, 0.0, 0.0),
    (3, 8, 9.0, 0.0),
    (3, 9, 3.8, 0.07),
    (3, 10, -7.6, 0.0),
    (3, 11, 21.0, -1.67),
    (4, 5, 8.3, -0.04),
    (4, 6, -30.0, 0.0),
    (4, 7, 0.0, 0.0),
    (4, 8, -4.1, 0.0),
    (4, 9, 9.4, 0.1),
    (4, 10, -6.1, 0.0),
    (4, 11, 20.9, -1.6),
    (5, 6, 9.8, 0.01),
    (5, 7, 0.0, 0.0),
    (5, 8, 15.4, 0.14),
    (5, 9, -4.7, 0.1),
    (5, 10, 6.8, 0.0),
    (5, 11, -10.1, -0.06),
    (6, 7, 0.0, 0.0),
    (6, 8, 0.0, 0.0),
    (6, 9, 8.9, 0.1),
    (6, 10, 0.0, 0.0),
    (6, 11, 57.4, -0.66),
    (7, 8, 0.0, 0.0),
    (7, 9, 0.0, 0.0),
    (7, 10, 0.0, 0.0),
    (7, 11, 60.0, -0.66),
    (8, 9, 9.6, 0.04),
    (8, 10, 0.0, 0.0),
    (8, 11, 50.0, -0.2),
    (9, 10, -5.4, 0.0),
    (9, 11, 2.0, 0.06),
    (10, 11, 8.9, -0.03),
];

/// G16's W table: the 36 pairs of `metabasite_set_full_descriptions.nl` lines
/// 122-157 (kJ, P in kbar), indices as `EMS_G16`.
static W16: [(usize, usize, f64, f64); 36] = [
    (0, 1, 12.0, -0.4),
    (0, 2, -2.0, -0.5),
    (0, 3, -5.0, 0.0),
    (0, 4, 0.0, 0.0),
    (0, 5, 0.0, 0.0),
    (0, 6, 42.0, 1.0),
    (0, 7, 18.1, -0.68),
    (0, 8, -29.5, -0.1),
    (1, 2, -6.0, 3.0),
    (1, 3, -12.0, 0.0),
    (1, 4, 10.0, 0.0),
    (1, 5, -30.0, 0.8),
    (1, 6, -47.3, 0.3),
    (1, 7, -4.4, -0.17),
    (1, 8, 8.6, 0.4),
    (2, 3, -13.0, 0.0),
    (2, 4, 0.0, 0.0),
    (2, 5, -11.3, 0.0),
    (2, 6, 6.8, 0.0),
    (2, 7, 10.4, -0.39),
    (2, 8, -16.0, -0.25),
    (3, 4, -1.6, 0.0),
    (3, 5, 6.5, 0.0),
    (3, 6, 4.0, 0.0),
    (3, 7, 21.0, 0.0),
    (3, 8, 3.5, 0.0),
    (4, 5, 12.0, 0.0),
    (4, 6, 12.0, 0.0),
    (4, 7, 11.0, -0.5),
    (4, 8, 6.4, 0.0),
    (5, 6, 18.0, 0.0),
    (5, 7, 29.0, 0.0),
    (5, 8, -43.5, -0.95),
    (6, 7, 29.0, -0.5),
    (6, 8, -26.0, -0.6),
    (7, 8, 9.75, -0.5),
];

static DEF_G25: Def = Def {
    name: "liq_G25w",
    recs: &DS636_LIQ,
    ems: &EMS_G25,
    w: &W25,
    ord: 10,
    nu: &[(2, 1.0), (1, 1.0), (0, -0.25)],
    ln_a: ln_a_g25,
    from_el: from_el_g25,
};

static DEF_G16: Def = Def {
    name: "G16 liq",
    recs: &DS62_LIQ,
    ems: &EMS_G16,
    w: &W16,
    ord: 8,
    nu: &[(3, 1.0), (4, 1.0)],
    ln_a: ln_a_g16,
    from_el: from_el_g16,
};

fn def_of(m: LiqModel) -> &'static Def {
    match m {
        LiqModel::G25 => &DEF_G25,
        LiqModel::G16 => &DEF_G16,
    }
}

/// The liquid model at one (P, T): end-member energies and the van Laar
/// matrix, precomputed.
pub struct LiqCtx {
    def: &'static Def,
    pub model: LiqModel,
    pub p_kbar: f64,
    pub t_k: f64,
    /// RT, kJ.
    pub rt: f64,
    n: usize,
    /// G_i + DeltaG_i at (P, T), kJ (the dataset species of the recipe
    /// included).
    g: [f64; NMAX],
    alpha: [f64; NMAX],
    /// U_ij = 2 alpha_i alpha_j W_ij / (alpha_i + alpha_j).
    u: [[f64; NMAX]; NMAX],
    /// Element counts per mixing unit of each end-member.
    f: [[f64; N_EL]; NMAX],
}

fn rec_of(def: &Def, name: &str) -> &'static LiqRec {
    def.recs.iter().find(|r| r.name == name).unwrap_or_else(|| panic!("{}: no liquid record {name}", def.name))
}

impl LiqCtx {
    pub fn new(model: LiqModel, p_kbar: f64, t_k: f64) -> LiqCtx {
        let def = def_of(model);
        let n = def.ems.len();
        let mut g = [0.0; NMAX];
        let mut alpha = [1.0; NMAX];
        let mut f = [[0.0; N_EL]; NMAX];
        for (i, em) in def.ems.iter().enumerate() {
            let mut gi = em.dg.0 + em.dg.1 * t_k + em.dg.2 * p_kbar;
            for &(nm, c) in em.recipe {
                gi += c * g_liq(rec_of(def, nm), p_kbar, t_k);
            }
            g[i] = gi;
            alpha[i] = em.alpha;
            for &(e, c) in em.el {
                f[i][e as usize] = c;
            }
        }
        let mut u = [[0.0; NMAX]; NMAX];
        for &(i, j, a, c) in def.w {
            let wij = a + c * p_kbar;
            let v = 2.0 * alpha[i] * alpha[j] * wij / (alpha[i] + alpha[j]);
            u[i][j] = v;
            u[j][i] = v;
        }
        LiqCtx { def, model, p_kbar, t_k, rt: R_KJ * t_k, n, g, alpha, u, f }
    }

    pub fn n_em(&self) -> usize {
        self.n
    }

    pub fn em_name(&self, i: usize) -> &'static str {
        self.def.ems[i].name
    }

    /// G_i + DeltaG_i of end-member `i` at this (P, T), kJ.
    pub fn g_end(&self, i: usize) -> f64 {
        self.g[i]
    }

    /// The ideal part of ln a_i at proportions `p` (sum 1).
    pub fn ln_a_ideal(&self, p: &[f64; NMAX]) -> [f64; NMAX] {
        let mut out = [0.0; NMAX];
        (self.def.ln_a)(p, &mut out);
        out
    }

    /// RT ln gamma_i, kJ (the closed form in the module docs).
    pub fn rt_ln_gamma(&self, p: &[f64; NMAX]) -> [f64; NMAX] {
        let n = self.n;
        let mut a_sum = 0.0;
        for i in 0..n {
            a_sum += self.alpha[i] * p[i];
        }
        let mut up = [0.0; NMAX];
        let mut pup = 0.0;
        for i in 0..n {
            let mut s = 0.0;
            for j in 0..n {
                s += self.u[i][j] * p[j];
            }
            up[i] = s;
            pup += p[i] * s;
        }
        let mut out = [0.0; NMAX];
        for i in 0..n {
            out[i] = up[i] / a_sum - self.alpha[i] * pup / (2.0 * a_sum * a_sum);
        }
        out
    }

    /// The chemical potentials mu_i = G_i + RT ln a_i + RT ln gamma_i, kJ.
    pub fn mu(&self, p: &[f64; NMAX]) -> [f64; NMAX] {
        let la = self.ln_a_ideal(p);
        let gm = self.rt_ln_gamma(p);
        let mut out = [0.0; NMAX];
        for i in 0..self.n {
            out[i] = self.g[i] + self.rt * la[i] + gm[i];
        }
        out
    }

    /// G of the liquid per mole of mixing units, kJ: sum p_i mu_i.
    pub fn g_mix(&self, p: &[f64; NMAX]) -> f64 {
        let mu = self.mu(p);
        (0..self.n).map(|i| p[i] * mu[i]).sum()
    }

    /// Excess Gibbs energy of mixing G_ex = sum p_l RT ln gamma_l, kJ.
    pub fn g_excess(&self, p: &[f64; NMAX]) -> f64 {
        let gm = self.rt_ln_gamma(p);
        (0..self.n).map(|i| p[i] * gm[i]).sum()
    }

    /// Element formula of each end-member's mixing unit.
    pub fn formula(&self, i: usize) -> Vec<(El, f64)> {
        self.def.ems[i].el.to_vec()
    }

    /// Molar mass of end-member `i`, g/mol.
    pub fn molar_mass(&self, i: usize) -> f64 {
        self.def.ems[i].el.iter().map(|&(e, c)| c * atomic_weight(e)).sum()
    }
}

fn atomic_weight(e: El) -> f64 {
    match e {
        El::H => aw::H,
        El::O => aw::O,
        El::Na => aw::NA,
        El::Mg => aw::MG,
        El::Al => aw::AL,
        El::Si => aw::SI,
        El::K => aw::K,
        El::Ca => aw::CA,
        El::Ti => aw::TI,
        El::Cr => aw::CR,
        El::Fe => aw::FE,
        El::F => aw::F,
        El::B => aw::B,
        El::Li => aw::LI,
        _ => 0.0,
    }
}

// ---------------------------------------------------------------------------
// A pseudocompound: a fixed liquid composition with its G
// ---------------------------------------------------------------------------

/// The internal equilibrium of one macroscopic composition.
#[derive(Clone, Copy, Debug)]
pub struct PcEval {
    /// G of one unit (the disordered amounts sum to 1), kJ.
    pub g: f64,
    /// The ordered end-member's moles per unit at equilibrium.
    pub xi: f64,
    /// Proportions of every end-member at equilibrium (sum 1).
    pub p: [f64; NMAX],
    /// The chemical potentials mu_i there, kJ.
    pub mu: [f64; NMAX],
}

impl LiqCtx {
    /// The state of `p0` (disordered amounts, sum 1) with the ordered
    /// end-member `xi`: proportions and chemical potentials.
    fn state_at(&self, p0: &[f64; NMAX], xi: f64) -> ([f64; NMAX], [f64; NMAX], f64) {
        let mut nn = *p0;
        let mut sum_nu = 0.0;
        for &(k, nu) in self.def.nu {
            nn[k] -= nu * xi;
            sum_nu += nu;
        }
        nn[self.def.ord] = xi;
        let tot = 1.0 - (sum_nu - 1.0) * xi;
        let mut p = [0.0; NMAX];
        for i in 0..self.n {
            p[i] = (nn[i] / tot).max(0.0);
        }
        (p, self.mu(&p), tot)
    }

    /// The residual of the internal equilibrium, mu_ord - sum nu_k mu_k, kJ
    /// (increasing in xi).
    fn order_residual(&self, mu: &[f64; NMAX]) -> f64 {
        let mut f = mu[self.def.ord];
        for &(k, nu) in self.def.nu {
            f -= nu * mu[k];
        }
        f
    }

    /// G of the macroscopic composition `p0` (disordered amounts, sum 1) with
    /// the ordered end-member at its internal equilibrium. The root of the
    /// residual is found by Illinois' method in s = ln(xi/(xi_max - xi)), where
    /// the residual is monotone and close to linear (ln xi at the small end,
    /// ln(p_wo p_sl) at the large).
    pub fn eval_pc(&self, p0: &[f64; NMAX]) -> PcEval {
        let mut xmax = f64::INFINITY;
        for &(k, nu) in self.def.nu {
            if nu > 0.0 {
                xmax = xmax.min(p0[k] / nu);
            }
        }
        let xi_of = |s: f64| xmax / (1.0 + libm::exp(-s));
        let finish = |xi: f64, this: &LiqCtx| -> PcEval {
            let (p, mu, tot) = this.state_at(p0, xi);
            let mut nn = [0.0; NMAX];
            for i in 0..this.n {
                nn[i] = p[i] * tot;
            }
            let g: f64 = (0..this.n).map(|i| nn[i] * mu[i]).sum();
            PcEval { g, xi, p, mu }
        };
        if !(xmax > 1e-13) {
            return finish(0.0, self);
        }
        let fres = |s: f64| -> f64 {
            let (_, mu, _) = self.state_at(p0, xi_of(s));
            self.order_residual(&mu)
        };
        let (mut lo, mut hi) = (-30.0, 30.0);
        let (mut flo, mut fhi) = (fres(lo), fres(hi));
        if flo >= 0.0 {
            return finish(xi_of(lo), self);
        }
        if fhi <= 0.0 {
            return finish(xi_of(hi), self);
        }
        let mut side = 0;
        let mut s = 0.5 * (lo + hi);
        for _ in 0..80 {
            s = (lo * fhi - hi * flo) / (fhi - flo);
            if !(s > lo && s < hi) {
                s = 0.5 * (lo + hi);
            }
            let fs = fres(s);
            if fs.abs() < 1e-10 {
                break;
            }
            if fs < 0.0 {
                lo = s;
                flo = fs;
                if side == -1 {
                    fhi *= 0.5;
                }
                side = -1;
            } else {
                hi = s;
                fhi = fs;
                if side == 1 {
                    flo *= 0.5;
                }
                side = 1;
            }
            if hi - lo < 1e-12 {
                break;
            }
        }
        finish(xi_of(s), self)
    }

    /// Element moles of `n0` disordered-species amounts (the ordered one is
    /// made of them, so it adds nothing).
    pub fn elements_of(&self, n0: &[f64; NMAX]) -> [f64; N_EL] {
        let mut el = [0.0; N_EL];
        for k in 0..self.n {
            if n0[k] != 0.0 && k != self.def.ord {
                for e in 0..N_EL {
                    el[e] += n0[k] * self.f[k][e];
                }
            }
        }
        el
    }

    /// The disordered-species amounts of an element vector (`None` if it is
    /// not a liquid of this model).
    pub fn species_of(&self, el: &[f64; N_EL]) -> Option<[f64; NMAX]> {
        (self.def.from_el)(el)
    }
}

// ---------------------------------------------------------------------------
// The linear program with real-valued columns
// ---------------------------------------------------------------------------

/// One entry of the original matrix: column `j` (a real column, or the
/// identity column of artificial `j - n`), row `i`.
fn a_entry(cols: &[(f64, Vec<f64>)], n: usize, j: usize, i: usize) -> f64 {
    if j < n {
        cols[j].1[i]
    } else if j - n == i {
        1.0
    } else {
        0.0
    }
}

struct LpOut {
    x: Vec<f64>,
    /// Row duals (the element potentials), kJ per mole; 0 for a redundant row.
    mu: Vec<f64>,
    /// Largest |A x - b| over the rows (b scaled as passed).
    resid: f64,
    /// The final basis (column numbers, in the order of the kept rows): a
    /// start for the next solve of a matrix with more columns.
    basis: Vec<usize>,
    /// The rows that basis lives on (the independent ones).
    rows: Vec<usize>,
}

/// The revised simplex's state: the live rows and the basic column of each
/// position (a real column or an artificial `n + row`).
struct Rsm<'a> {
    cols: &'a [(f64, Vec<f64>)],
    b: &'a [f64],
    n: usize,
    rows: Vec<usize>,
    basis: Vec<usize>,
    /// (the last resort, `lp_last_resort`) the columns taken out of this solve: none of them comes into the basis. `None` in every other solve.
    out: Option<&'a [bool]>,
}

impl Rsm<'_> {
    fn bmat(&self) -> Vec<Vec<f64>> {
        let l = self.rows.len();
        (0..l).map(|r| (0..l).map(|k| a_entry(self.cols, self.n, self.basis[k], self.rows[r])).collect()).collect()
    }

    fn rhs(&self) -> Vec<f64> {
        self.rows.iter().map(|&i| self.b[i]).collect()
    }

    /// Minimise `cost` from the current (feasible) basis. The B matrix is
    /// rebuilt from the original data and solved afresh at every iteration, so
    /// nothing accumulates (the pseudocompounds' columns are real numbers and
    /// some are nearly parallel, which wrecked a tableau that was updated in
    /// place). The entering column is the one of most negative reduced cost
    /// (Dantzig: with thousands of pseudocompound columns Bland's first-found
    /// rule takes thousands of pivots); the leaving one is Harris' (the largest
    /// pivot entry among the rows within 1e-9 of the least ratio); from the
    /// 3000th iteration on Bland's own rules (first improving column, least
    /// ratio, lowest index), which cannot cycle.
    ///
    /// `repair` (the last resort of `lp_solve_from`, 11-28): a pivot that leaves a basis `solve_dense` cannot solve (two columns in it parallel
    /// to rounding: the liquid's own pseudocompounds around a bulk that is all liquid, a few thousandths apart) is taken back, and the column that
    /// came in is out of this solve. Without it the solve ends there with no answer, as it always did.
    fn optimise(&mut self, cost: &dyn Fn(usize) -> f64, harris: bool, eps_cost: f64, repair: bool) -> Result<(), ThermoError> {
        let eps_cost = eps_cost;
        const EPS_PIVOT: f64 = 1e-7;
        const DELTA: f64 = 1e-9;
        let mut banned: Vec<bool> = if repair { vec![false; self.n] } else { Vec::new() };
        // the last pivot: the position, and the column that left it
        let mut last: Option<(usize, usize)> = None;
        // (repair) the lowest cost a basis has had, and the pivots since one lowered it: see `REPAIR_STALL` below
        let (mut best_cost, mut idle) = (f64::INFINITY, 0usize);
        for it in 0..40_000 {
            let l = self.rows.len();
            if l == 0 {
                return Ok(());
            }
            let bm = self.bmat();
            let cb: Vec<f64> = self.basis.iter().map(|&j| cost(j)).collect();
            let solved = solve_dense(bm.clone(), self.rhs()).and_then(|xb| {
                let bt: Vec<Vec<f64>> = (0..l).map(|r| (0..l).map(|c| bm[c][r]).collect()).collect();
                solve_dense(bt, cb.clone()).map(|y| (xb, y))
            });
            let (xb, y) = match (solved, last.take()) {
                (Some(s), _) => s,
                (None, Some((k, old))) if repair => {
                    banned[self.basis[k]] = true;
                    self.basis[k] = old;
                    continue;
                }
                (None, _) => return Err(ThermoError::NoConvergence),
            };
            if repair {
                // THE LAST RESORT STOPS WHERE THE REDUCED COSTS ARE NOISE (11-28). With the bulk's oxygen fixed and no column at a real level holding
                // ferric iron, the element potentials carry a common part of 1e5 kJ and more, and a reduced cost, a difference of such numbers through
                // an ill-conditioned basis, is good to about 1e-5 kJ, not to `eps_cost`. Two columns of one phase a hair apart then each look better
                // than the other by a few 1e-6 and trade places for ever (measured: a slab at 18.08 kbar, 670 C, 40 000 pivots between two columns
                // with a pivot entry of 1.001 and reduced costs of -7.0e-6 and -1.07e-5; the cost did not move). A basis no pivot has bettered by
                // more than a part in 1e12 for `REPAIR_STALL` pivots is the optimum to that noise.
                const REPAIR_STALL: usize = 200;
                let z: f64 = cb.iter().zip(&xb).map(|(c, x)| c * x).sum();
                if z < best_cost - 1.0e-12 * best_cost.abs().max(1.0) {
                    best_cost = z;
                    idle = 0;
                } else {
                    idle += 1;
                    if idle > REPAIR_STALL {
                        return Ok(());
                    }
                }
            }
            let mut enter = None;
            let mut best_d = -eps_cost;
            for j in 0..self.n {
                if self.basis.contains(&j) || (repair && banned[j]) || self.out.is_some_and(|o| o[j]) {
                    continue;
                }
                let d = cost(j) - (0..l).map(|r| y[r] * self.cols[j].1[self.rows[r]]).sum::<f64>();
                if d < best_d {
                    best_d = d;
                    enter = Some(j);
                    if it >= 3000 {
                        break; // Bland: the first improving column
                    }
                }
            }
            let Some(j) = enter else {
                return Ok(());
            };
            let aj: Vec<f64> = self.rows.iter().map(|&i| self.cols[j].1[i]).collect();
            let w = solve_dense(bm, aj).ok_or(ThermoError::NoConvergence)?;
            let leave = if harris && it < 3000 {
                let mut theta_max = f64::INFINITY;
                for k in 0..l {
                    if w[k] > EPS_PIVOT {
                        theta_max = theta_max.min((xb[k].max(0.0) + DELTA) / w[k]);
                    }
                }
                let mut best: Option<usize> = None;
                for k in 0..l {
                    if w[k] > EPS_PIVOT && xb[k].max(0.0) / w[k] <= theta_max {
                        best = match best {
                            None => Some(k),
                            Some(bk) => Some(if w[k] > w[bk] * (1.0 + 1e-9) || ((w[k] - w[bk]).abs() <= w[bk] * 1e-9 && self.basis[k] < self.basis[bk]) { k } else { bk }),
                        };
                    }
                }
                best
            } else {
                let mut best: Option<(usize, f64)> = None;
                for k in 0..l {
                    if w[k] > EPS_PIVOT {
                        let ratio = xb[k].max(0.0) / w[k];
                        best = match best {
                            None => Some((k, ratio)),
                            Some((bk, br)) => Some(if ratio < br - 1e-12 || ((ratio - br).abs() <= 1e-12 && self.basis[k] < self.basis[bk]) { (k, ratio) } else { (bk, br) }),
                        };
                    }
                }
                best.map(|e| e.0)
            };
            let Some(k) = leave else {
                return Err(ThermoError::NoConvergence);
            };
            last = Some((k, self.basis[k]));
            self.basis[k] = j;
        }
        Err(ThermoError::NoConvergence)
    }
}

/// The rows of the matrix (the elements) that are linearly independent over
/// all the columns, by Gram-Schmidt on the row vectors (a row whose part
/// outside the earlier ones is below 1e-8 of its length is a combination of
/// them: oxygen of an iron-free bulk, Al when Al = Na + K for every column).
/// A dependent row is dropped from the LP (its dual is 0): left in, the
/// basis is singular to rounding and the pivots follow the noise.
fn independent_rows(cols: &[(f64, Vec<f64>)], m: usize) -> Vec<usize> {
    let n = cols.len();
    let mut basis: Vec<Vec<f64>> = Vec::new();
    let mut kept = Vec::new();
    for i in 0..m {
        let mut v: Vec<f64> = (0..n).map(|j| cols[j].1[i]).collect();
        let len0 = libm::sqrt(v.iter().map(|x| x * x).sum::<f64>());
        for q in &basis {
            let d: f64 = v.iter().zip(q).map(|(x, y)| x * y).sum();
            for (x, y) in v.iter_mut().zip(q) {
                *x -= d * y;
            }
        }
        let len = libm::sqrt(v.iter().map(|x| x * x).sum::<f64>());
        if len > 1e-8 * len0.max(1e-300) && len > 0.0 {
            for x in v.iter_mut() {
                *x /= len;
            }
            basis.push(v);
            kept.push(i);
        }
    }
    kept
}

/// `lp_try` with Harris' ratio test, and, if that ends on a basis with a
/// negative amount (nearly parallel columns can do it), again with the plain
/// least ratio; and, if that has no answer either, the last resort
/// (`lp_last_resort`: every solve the first two answer is theirs to the bit).
fn lp_solve(cols: &[(f64, Vec<f64>)], b: &[f64]) -> Result<LpOut, ThermoError> {
    lp_solve_from(cols, b, None)
}

/// `lp_solve` starting from `warm`, the basis of an earlier solve of the same
/// columns with more added after (used if it is still a feasible basis: then
/// phase I is skipped, and a re-solve takes a few pivots, not hundreds).
fn lp_solve_from(cols: &[(f64, Vec<f64>)], b: &[f64], warm: Option<(&[usize], &[usize])>) -> Result<LpOut, ThermoError> {
    if let Some(w) = warm {
        if let Ok(r) = lp_try(cols, b, true, Some(w), false) {
            return Ok(r);
        }
    }
    match lp_try(cols, b, true, None, false) {
        Err(ThermoError::NoConvergence) => match lp_try(cols, b, false, None, false) {
            Err(ThermoError::NoConvergence) => lp_last_resort(cols, b),
            r => r,
        },
        r => r,
    }
}

/// `gibbs_minimise`'s linear program for columns of real entries: minimise
/// sum g_j x_j subject to sum_j a_ij x_j = b_i, x >= 0, by a two-phase revised
/// simplex (`Rsm`) whose basis is solved from the original matrix at every
/// pivot; the duals are A^T mu = g on the final basis. Written beside
/// `gibbs_minimise` so that it (which `metamorphose` runs) is untouched.
/// THE LAST RESORT of `lp_solve_from`: a cold solve with the plain least ratio (Harris' test lets an amount go a hair negative, and a basis stopped at the
/// noise would then be refused) and the repair of `Rsm::optimise`. And (11-29) A COLUMN THAT ENDS AT A NEGATIVE AMOUNT IS OUT, and the program is solved again
/// without it. The primal simplex reads a basic amount under zero as zero in its ratio test, so it never mends one: two slabs of the N=8 realm at 18.07 and 18.10
/// kbar, 670 C, written at 1e15 g and more, ended every attempt on the same basis with one late column at -8.7e-6 (or -1.2e-6, or -8.5e-6) of a bulk scaled to
/// 1, were refused each time, and after three such rounds the solve stopped not converged, 1.8e-3 kJ/g above the state the same rock reaches at 1e13 g, with
/// 0.14 to 0.20 % of a melt it does not have. A column the basis can only hold at a negative amount is one the assemblage does not hold; the next round's
/// columns may bring its like back. At most `LAST_RESORT_OUT` columns go.
fn lp_last_resort(cols: &[(f64, Vec<f64>)], b: &[f64]) -> Result<LpOut, ThermoError> {
    // judgment: 16 (each is one column of some thousands and one more cold solve; a program that needs more is not helped by it)
    const LAST_RESORT_OUT: usize = 16;
    let mut out = vec![false; cols.len()];
    let mut any = false;
    for _ in 0..=LAST_RESORT_OUT {
        let mut negative = None;
        match lp_try_out(cols, b, false, None, true, if any { Some(&out) } else { None }, &mut negative) {
            Err(ThermoError::NoConvergence) => match negative {
                Some(j) if !out[j] => {
                    out[j] = true;
                    any = true;
                }
                _ => return Err(ThermoError::NoConvergence),
            },
            r => return r,
        }
    }
    Err(ThermoError::NoConvergence)
}

fn lp_try(cols: &[(f64, Vec<f64>)], b: &[f64], harris: bool, warm: Option<(&[usize], &[usize])>, repair: bool) -> Result<LpOut, ThermoError> {
    lp_try_out(cols, b, harris, warm, repair, None, &mut None)
}

/// `lp_try` with some columns taken out of the solve (`out`), and, when it ends on a basis with a column at an amount under minus 1e-6, that column's
/// index in `negative` (the most negative one; `None` if it is a row's artificial). With `out` `None` it is `lp_try` to the bit.
fn lp_try_out(cols: &[(f64, Vec<f64>)], b: &[f64], harris: bool, warm: Option<(&[usize], &[usize])>, repair: bool, out: Option<&[bool]>, negative: &mut Option<usize>) -> Result<LpOut, ThermoError> {
    let (m, n) = (b.len(), cols.len());
    let kept = independent_rows(cols, m);
    let mut st = Rsm { cols, b, n, rows: kept.clone(), basis: kept.iter().map(|&i| n + i).collect(), out };
    let mut warmed = false;
    if let Some((wr, wb)) = warm {
        if wb.len() == wr.len() && wr.iter().all(|&i| i < m) && wb.iter().all(|&j| j < n) {
            st.rows = wr.to_vec();
            st.basis = wb.to_vec();
            if let Some(xb) = solve_dense(st.bmat(), st.rhs()) {
                warmed = xb.iter().all(|&v| v >= -1e-9);
            }
        }
        if !warmed {
            return Err(ThermoError::NoConvergence);
        }
    }
    if !warmed {
        // Phase I: artificial variables n..n+m, each costing 1.
        st.optimise(&|j| if j >= n { 1.0 } else { 0.0 }, harris, 1e-11, repair)?;
        {
            let xb = solve_dense(st.bmat(), st.rhs()).ok_or(ThermoError::NoConvergence)?;
            let infeas: f64 = st.basis.iter().zip(&xb).filter(|e| *e.0 >= n).map(|e| *e.1).sum();
            if infeas > EPS_FEAS {
                return Err(ThermoError::Infeasible);
            }
        }
        // Drive the artificials still basic (at zero) out; a row with nothing to
        // pivot on is a combination of the others: drop it with its artificial.
        loop {
            let Some(k) = (0..st.basis.len()).find(|&k| st.basis[k] >= n) else { break };
            let l = st.rows.len();
            let bm = st.bmat();
            let bt: Vec<Vec<f64>> = (0..l).map(|r| (0..l).map(|c| bm[c][r]).collect()).collect();
            let mut e = vec![0.0; l];
            e[k] = 1.0;
            let z = solve_dense(bt, e).ok_or(ThermoError::NoConvergence)?;
            let pick = (0..n).find(|&j| !st.basis.contains(&j) && !out.is_some_and(|o| o[j]) && (0..l).map(|r| z[r] * cols[j].1[st.rows[r]]).sum::<f64>().abs() > 1e-8);
            match pick {
                Some(j) => st.basis[k] = j,
                None => {
                    let row = st.basis[k] - n;
                    st.rows.retain(|&r| r != row);
                    st.basis.remove(k);
                }
            }
        }
    }
    st.optimise(&|j| if j < n { cols[j].0 } else { 0.0 }, harris, 1e-7, repair)?;
    let l = st.rows.len();
    let bm = st.bmat();
    let xb = solve_dense(bm.clone(), st.rhs()).ok_or(ThermoError::NoConvergence)?;
    let bt: Vec<Vec<f64>> = (0..l).map(|r| (0..l).map(|c| bm[c][r]).collect()).collect();
    let gb: Vec<f64> = st.basis.iter().map(|&j| cols[j].0).collect();
    let mub = solve_dense(bt, gb).ok_or(ThermoError::NoConvergence)?;
    if xb.iter().any(|&v| v < -1e-6) {
        let worst = (0..l).min_by(|&a, &c| xb[a].partial_cmp(&xb[c]).unwrap_or(std::cmp::Ordering::Equal));
        *negative = worst.map(|k| st.basis[k]).filter(|&j| j < n);
        return Err(ThermoError::NoConvergence);
    }
    let mut mu = vec![0.0; m];
    for (r, &i) in st.rows.iter().enumerate() {
        mu[i] = mub[r];
    }
    let mut x = vec![0.0; n];
    for (&j, &v) in st.basis.iter().zip(&xb) {
        x[j] = v.max(0.0);
    }
    let mut resid = 0.0f64;
    for i in 0..m {
        let have: f64 = (0..n).map(|j| x[j] * cols[j].1[i]).sum();
        resid = resid.max((have - b[i]).abs());
    }
    Ok(LpOut { x, mu, resid, basis: st.basis.clone(), rows: st.rows.clone() })
}

// ---------------------------------------------------------------------------
// Options and results
// ---------------------------------------------------------------------------

/// The flux elements of a melt (whole moles), carried in the liquid on top of
/// the bulk (THE FLUXES in the module docs), as the caller's ledger has them: atoms
/// with no oxygen of their own, neither B2O3's nor Li2O's, and none taken out
/// for F. Phosphorus is not here: nothing in the sources gives it a treatment,
/// so the caller's ledger keeps it.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct Fluxes {
    pub f: i64,
    pub b: i64,
    pub li: i64,
}

impl Fluxes {
    pub fn is_none(&self) -> bool {
        *self == Fluxes::default()
    }
}

/// What `equilibrate` is asked for.
#[derive(Clone, Debug)]
pub struct EqOpts {
    /// Which liquid.
    pub model: LiqModel,
    /// `false` leaves the melt out (the same minimum over the minerals and
    /// fluids as `gibbs_minimise`, by the same method).
    pub melt: bool,
    /// End-members held out of the candidates (as `metamorphose_without`).
    pub excluded: Vec<Phase>,
    /// A pseudocompound whose reduced cost is below minus this (kJ per
    /// mixing unit) still improves the assemblage: the stopping tolerance.
    /// RT is 10 kJ at 1200 K, so 1e-4 is 1e-5 RT.
    pub tol_kj: f64,
    /// The finest spacing of the grid's re-grid, in proportion of a mixing
    /// unit (the polish that follows carries the chosen pseudocompounds to
    /// their continuous stationary point).
    pub delta_min: f64,
    /// Refinement rounds allowed.
    pub max_iter: usize,
    /// The solid solutions of the model's set (`SsSet::Ig` with G25, `Mb`
    /// with G16) stand in for the pure end-members they are made of; `false`
    /// leaves every mineral a pure end-member.
    pub solutions: bool,
    /// Only these solutions (the `short` names of `ss::defs`), if set; all of
    /// the set's if `None`.
    pub only: Option<Vec<&'static str>>,
    /// The global check (module docs, THE STABILITY TEST): when the grid has
    /// converged, every phase's driving force is minimised over its whole
    /// composition space and a phase that lowers the Gibbs energy is added; and
    /// the pool is pruned past `PRUNE_AT` columns. `false` is the grid alone
    /// (the earlier method, answer for answer).
    pub global: bool,
    /// The fluxes (F, B, Li) the melt carries on top of the bulk; none by
    /// default, and then the answer is the flux-free one, bit for bit. Only
    /// G25 has flux species, and only with a melt.
    pub fluxes: Fluxes,
}

impl Default for EqOpts {
    fn default() -> Self {
        EqOpts { model: LiqModel::G25, melt: true, excluded: Vec::new(), tol_kj: 1e-4, delta_min: 5e-4, max_iter: 400, solutions: true, only: None, global: true, fluxes: Fluxes::default() }
    }
}

impl EqOpts {
    /// The solution set that goes with the melt model.
    pub fn ss_set(&self) -> SsSet {
        match self.model {
            LiqModel::G25 => SsSet::Ig,
            LiqModel::G16 => SsSet::Mb,
        }
    }
}

/// The liquid of an equilibrium.
#[derive(Clone, Debug)]
pub struct Liquid {
    pub model: LiqModel,
    /// Whole moles of each element the liquid holds (the exact remainder of
    /// the bulk after the minerals and the fluid).
    pub elements: [i64; N_EL],
    /// Mixing units (the disordered-species amounts, sum of n0), the unit of
    /// `g_kj`.
    pub units: f64,
    /// Moles of the phase on its own end-member basis (sum of the amounts).
    pub moles: f64,
    /// End-member proportions at the internal equilibrium (sum 1), by name.
    pub proportions: Vec<(&'static str, f64)>,
    /// The liquid's Gibbs energy at its exact composition, kJ.
    pub g_kj: f64,
    /// Mass, g.
    pub mass_g: f64,
    /// THERMOCALC's oxide moles (H2O, SiO2, Al2O3, CaO, MgO, FeO, K2O, Na2O,
    /// TiO2, O): `oxide_moles`.
    pub oxide_mol: [f64; 10],
    /// Oxide weight percent, in the order of `OXIDE_WT_NAMES`.
    pub oxide_wt: [f64; 10],
    /// Fe3+ / (Fe2+ + Fe3+).
    pub fe3_ratio: f64,
    /// The fluxes the liquid holds (all of `EqOpts::fluxes`: no phase holds
    /// them); they are not in `elements`, `mass_g` or `oxide_wt`.
    pub fluxes: Fluxes,
}

impl Liquid {
    pub fn h2o_wt(&self) -> f64 {
        self.oxide_wt[9]
    }

    pub fn proportion(&self, name: &str) -> f64 {
        self.proportions.iter().find(|e| e.0 == name).map_or(0.0, |e| e.1)
    }
}

/// How well the answer is converged and how exact it is.
#[derive(Clone, Debug, Default)]
pub struct EqDiag {
    /// Refinement rounds run.
    pub iterations: usize,
    /// Pseudocompounds evaluated.
    pub n_pc: usize,
    /// The spacing the re-grid ended at.
    pub delta_final: f64,
    /// `true` if the re-grid reached `delta_min` with no pseudocompound
    /// improving (`false` if `max_iter` stopped it).
    pub converged: bool,
    /// The largest amount any candidate (mineral, fluid) falls below the
    /// element potentials' worth, kJ per formula (LP duality: 0 is optimal).
    pub dual_violation: f64,
    /// The same over every pseudocompound evaluated, kJ per mixing unit.
    pub pc_violation: f64,
    /// The liquid's tangent-plane stationarity at the end: the largest
    /// |mu_k - mu.f_k - lambda| over the species it holds (and the shortfall of
    /// the ones it lacks), kJ; 0 at the continuous optimum of its composition.
    pub stationarity_kj: f64,
    /// Largest |A x - b| of the LP, as a fraction of the largest bulk element.
    pub primal_residual: f64,
    /// The LP's total Gibbs energy (pseudocompounds' G), kJ.
    pub g_lp_kj: f64,
    /// The same assemblage with the liquid at its exact composition, kJ
    /// (whole moles of the minerals).
    pub g_exact_kj: f64,
    /// Largest |whole-mole liquid - LP liquid| over the elements, moles: what
    /// the floors of the minerals moved into the liquid.
    pub liquid_shift: f64,
    /// Moles of an end-member the whole-mole liquid is short of (clamped to
    /// 0 in the reported composition); 0 if none.
    pub negative_clamped: f64,
}

/// The equilibrium assemblage at (P, T).
#[derive(Clone, Debug)]
pub struct Equilibrium {
    /// Minerals, whole moles, sorted by `Phase`.
    pub phases: Vec<(Phase, i64)>,
    /// The melt, if there is one.
    pub liquid: Option<Liquid>,
    /// The solid solutions, whole moles of each element they hold.
    pub solutions: Vec<SolidSolution>,
    /// Free H2O fluid, mol (saturated: the melt holds all it can).
    pub fluid_h2o: i64,
    /// Free CO2 fluid, mol.
    pub fluid_co2: i64,
    /// What the whole-mole floors (and, with no melt, the liquid's share)
    /// leave over, by element; includes `unplaced`.
    pub rounding: [i64; N_EL],
    /// What `redox_reconcile` set aside before the solve.
    pub unplaced: [i64; N_EL],
    /// The LP's total Gibbs energy, kJ.
    pub g_total_kj: f64,
    pub diag: EqDiag,
}

impl Equilibrium {
    pub fn moles(&self, p: Phase) -> i64 {
        self.phases.iter().find(|e| e.0 == p).map_or(0, |e| e.1)
    }

    pub fn has(&self, p: Phase) -> bool {
        self.moles(p) > 0
    }
}

/// Names of `Liquid::oxide_wt`.
pub const OXIDE_WT_NAMES: [&str; 10] = ["SiO2", "TiO2", "Al2O3", "Fe2O3", "FeO", "MgO", "CaO", "Na2O", "K2O", "H2O"];

/// THERMOCALC's oxide moles of an element vector (its "bulk" line, in
/// mol per its own total): H2O, SiO2, Al2O3, CaO, MgO, FeO (all iron as FeO),
/// K2O, Na2O, TiO2 and O (the oxygen beyond the plain oxides: half a mole per
/// Fe3+). Their sum is the benchmark files' 100 (mol%).
pub fn oxide_moles(el: &[f64; N_EL]) -> [f64; 10] {
    let g = |e: El| el[e as usize];
    [g(El::H) / 2.0, g(El::Si), g(El::Al) / 2.0, g(El::Ca), g(El::Mg), g(El::Fe), g(El::K) / 2.0, g(El::Na) / 2.0, g(El::Ti), g(El::O) - plain_oxygen(el)]
}

/// Oxide weight percent of an element vector, in `OXIDE_WT_NAMES` order
/// (Cr2O3 is not listed: no handled bulk has chromium).
pub fn oxide_weights(el: &[f64; N_EL]) -> [f64; 10] {
    let g = |e: El| el[e as usize];
    let fe3 = (2.0 * (g(El::O) - plain_oxygen(el))).clamp(0.0, g(El::Fe));
    let fe2 = g(El::Fe) - fe3;
    let m = |parts: &[(f64, f64)]| -> f64 { parts.iter().map(|&(n, w)| n * w).sum() };
    let w = [
        g(El::Si) * m(&[(1.0, aw::SI), (2.0, aw::O)]),
        g(El::Ti) * m(&[(1.0, aw::TI), (2.0, aw::O)]),
        g(El::Al) / 2.0 * m(&[(2.0, aw::AL), (3.0, aw::O)]),
        fe3 / 2.0 * m(&[(2.0, aw::FE), (3.0, aw::O)]),
        fe2 * m(&[(1.0, aw::FE), (1.0, aw::O)]),
        g(El::Mg) * m(&[(1.0, aw::MG), (1.0, aw::O)]),
        g(El::Ca) * m(&[(1.0, aw::CA), (1.0, aw::O)]),
        g(El::Na) / 2.0 * m(&[(2.0, aw::NA), (1.0, aw::O)]),
        g(El::K) / 2.0 * m(&[(2.0, aw::K), (1.0, aw::O)]),
        g(El::H) / 2.0 * m(&[(2.0, aw::H), (1.0, aw::O)]),
    ];
    let tot: f64 = w.iter().sum();
    let mut out = [0.0; 10];
    if tot > 0.0 {
        for i in 0..10 {
            out[i] = 100.0 * w[i] / tot;
        }
    }
    out
}

// ---------------------------------------------------------------------------
// The pseudocompound pool
// ---------------------------------------------------------------------------

/// The proportion an absent species is given when its chemical potential is
/// wanted (the tangent-plane gradient says how much it wants in). The
/// pseudocompounds themselves hold exact zeros: a floor of 1e-10 or 1e-7 of
/// aluminium in a column makes the LP basis of a bulk whose Al is exactly
/// Na + K singular to that much, and the duals of the basis blow up to
/// 1e7-1e10 and the pricing with them.
const P_ABSENT: f64 = 1e-9;

/// A species below this proportion in a pseudocompound is taken as absent
/// (judgment): successive substitution leaves 1e-9 of a species it has shrunk,
/// which makes the column 1e-9 off the bulk's own linear relations (Al = Na +
/// K) and the LP basis singular to that much; 1e-7 of a mixing unit moves its
/// Gibbs energy by 1e-5 kJ.
const P_TRIM: f64 = 1e-7;

/// Rounds of the stability test one equilibrium may add columns in.
const MAX_STAB_ROUNDS: usize = 12;
/// Quasi-random points, and minimiser starts, the stability test of one solid
/// solution tries.
const STAB_HALTON: usize = 400;
const STAB_STARTS: usize = 16;
/// Quasi-random liquid compositions the stability test of the melt tries.
const STAB_LIQUID: usize = 2000;

/// The most pseudocompounds one equilibrium keeps.
const POOL_CAP: usize = 30_000;
/// The size past which a round's end prunes the pool, and the size it prunes to
/// (at most: the columns that must stay are kept).
/// The rounds whose LP may fail on its new columns (from the warm basis, from both cold starts and in the last resort) before the solve ends not
/// converged: each such round is dropped and the loop goes on from the last solve (`equilibrate`'s loop).
// judgment: 3 (one is what it always was; a state that fails three rounds running is not helped by a fourth).
const LP_FAIL_ROUNDS: usize = 3;
const PRUNE_AT: usize = 22_000;
const PRUNE_TO: usize = 12_000;

/// Two columns of one phase closer than this in L1 (proportions) are the same column, whatever they do to the Gibbs energy: two that close make
/// the LP's basis singular (the rule `add_ss` always had for the solid solutions; 11-28 it is the liquid's too for a column the grid would have
/// stopped). judgment: the earlier 1e-5, kept; a first build of `Pool::admit` took 1e-9 and was not kept (see there).
const SAME_COLUMN: f64 = 1e-5;

struct StoredPc {
    /// The liquid's disordered amounts, or a solution's proportions.
    p0: [f64; NMAX],
    g: f64,
    /// Element moles per unit, by LP row.
    a: Vec<f64>,
    /// 0 for the liquid; k + 1 for solution k of the equilibrium.
    ss: u8,
}

/// One solid solution of the equilibrium at (P, T) with the end-members the
/// bulk can make.
struct SolCtx {
    ctx: SsCtx,
    act: [bool; NE],
}

struct Pool {
    pcs: Vec<StoredPc>,
    seen: HashSet<(u8, [i64; NMAX])>,
}

impl Pool {
    /// Put `pc` in the pool unless it is a repeat. A repeat is a column of the same phase in the same cell of `key_of`'s grid (1e-4 in each
    /// proportion). That is the right test for the ordinary candidates, which are thousands and need not be distinct to 1e-4. It is the wrong
    /// one for a column the STABILITY TEST found (`mu` given): that one lowers the Gibbs energy at the LP's own element potentials (reduced
    /// cost below minus `tol`), so it is a phase the assemblage lacks, and it is not a repeat of a neighbour that does not. The driving force of a
    /// phase with a site fraction near zero is a narrow well (its curvature is RT over that fraction, 1e8 kJ per unit squared and more): a column
    /// 1.5e-4 from the well's bottom has a reduced cost of 0 where the bottom has minus 1.8 kJ per unit. The grid's cell refused that bottom as
    /// the same as its neighbour, the stability test found it every round and the pool never took it, and the solve ended where the pool let
    /// it, on an assemblage (with or without the melt) that the last digits of the bulk, the whole-mole rounding of the rock at the mass it is
    /// written in, decided. Such a column is refused only as the same to `SAME_COLUMN`.
    ///
    /// ONLY THE STABILITY TEST passes `mu` (11-28, measured). A first build passed it from every round's pricing as well (`SsCtx::price`), and
    /// the solve then crept: each round's priced column, a hair from the last, was let in and lowered G by a little more than the stop asks, so
    /// no round stalled, the grid's step never halved and the stability test was never reached (the ten-oxide benchmark at 10 kbar, 850 C: 400
    /// rounds at the coarsest step, 470 kJ above where the halvings then took it; five tests of `thermo` and `crust` ended not converged). The
    /// rounds before the stability test are therefore as they always were, to the bit.
    fn admit(&mut self, pc: StoredPc, mu: Option<&[f64]>, tol: f64, max: usize) -> bool {
        if self.pcs.len() >= max {
            return false;
        }
        let key = key_of(pc.ss, &pc.p0);
        let improving = mu.is_some_and(|mu| pc.g - dot(mu, &pc.a) < -tol);
        if improving {
            if self.pcs.iter().any(|q| q.ss == pc.ss && l1(&q.p0, &pc.p0) < SAME_COLUMN) {
                return false;
            }
            self.seen.insert(key);
        } else if !self.seen.insert(key) {
            return false;
        }
        self.pcs.push(pc);
        true
    }
}

fn key_of(ss: u8, p0: &[f64; NMAX]) -> (u8, [i64; NMAX]) {
    let mut k = [0i64; NMAX];
    for i in 0..NMAX {
        k[i] = libm::round(p0[i] * 10000.0) as i64;
    }
    (ss, k)
}

/// Set inactive species to 0 and renormalise to sum 1.
fn tidy(p: &mut [f64; NMAX], active: &[bool; NMAX]) {
    let mut s = 0.0;
    for i in 0..NMAX {
        p[i] = if active[i] { p[i].max(0.0) } else { 0.0 };
        if p[i] < P_TRIM {
            p[i] = 0.0;
        }
        s += p[i];
    }
    for x in p.iter_mut() {
        *x /= s;
    }
}

/// Van der Corput radical inverse: the i-th point of the Halton sequence in
/// `base`.
pub(super) fn halton(mut i: usize, base: usize) -> f64 {
    let (mut f, mut r) = (1.0, 0.0);
    while i > 0 {
        f /= base as f64;
        r += f * (i % base) as f64;
        i /= base;
    }
    r
}

pub(super) const HALTON_BASES: [usize; 15] = [2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47];

/// The first discretisation of the composition simplex: the pure
/// end-members, every pair at 1/4, 1/2 and 3/4, the centroid, the bulk itself
/// (a full melt) with each of its components stepped toward the pure ones, and
/// `n_halton` quasi-random points (u^3 stretched toward the faces, where melts
/// are), all deterministic.
fn net_points(active: &[bool; NMAX], bulk: Option<[f64; NMAX]>, n_halton: usize) -> Vec<[f64; NMAX]> {
    let act: Vec<usize> = (0..NMAX).filter(|&i| active[i]).collect();
    let mut out = Vec::new();
    for &k in &act {
        let mut p = [0.0; NMAX];
        p[k] = 1.0;
        out.push(p);
    }
    for (ai, &i) in act.iter().enumerate() {
        for &j in &act[ai + 1..] {
            for w in [0.25, 0.5, 0.75] {
                let mut p = [0.0; NMAX];
                p[i] = w;
                p[j] = 1.0 - w;
                out.push(p);
            }
        }
    }
    let mut c = [0.0; NMAX];
    for &k in &act {
        c[k] = 1.0 / act.len() as f64;
    }
    out.push(c);
    if let Some(b) = bulk {
        out.push(b);
        for &k in &act {
            for w in [0.1, 0.3, 0.6] {
                let mut p = b;
                for x in p.iter_mut() {
                    *x *= 1.0 - w;
                }
                p[k] += w;
                out.push(p);
            }
        }
    }
    for h in 1..=n_halton {
        let mut p = [0.0; NMAX];
        for (d, &k) in act.iter().enumerate() {
            let u = halton(h, HALTON_BASES[d % NMAX]);
            p[k] = u * u * u;
        }
        out.push(p);
    }
    for p in out.iter_mut() {
        tidy(p, active);
    }
    out
}

// ---------------------------------------------------------------------------
// equilibrate
// ---------------------------------------------------------------------------

fn dot(a: &[f64], b: &[f64]) -> f64 {
    a.iter().zip(b).map(|(x, y)| x * y).sum()
}

/// The candidates of one re-grid around the pseudocompound `p0`: a move of
/// `delta` between every ordered pair of species (as Perple_X re-grids around
/// a chosen pseudocompound: the LP, not a gradient, says which way is down),
/// the snap of the small species to their floor, and successive substitution
/// down the tangent-plane gradients `g` (one set per entry of `grads`:
/// g_k = mu_k - y.f_k at element potentials y, exact for an ideal mixture)
/// at three step lengths.
fn neighbours(p0: &[f64; NMAX], grads: &[([f64; NMAX], f64)], rt: f64, active: &[bool; NMAX], delta: f64) -> Vec<[f64; NMAX]> {
    let mut out = Vec::new();
    for (g, lam) in grads {
        for eta in [1.0, 0.5, 0.2] {
            let mut p = *p0;
            for k in 0..NMAX {
                if active[k] {
                    p[k] *= libm::exp((-eta * (g[k] - lam) / rt).clamp(-8.0, 8.0));
                }
            }
            out.push(p);
        }
    }
    for j in 0..NMAX {
        if active[j] && p0[j] > 1e-9 {
            for i in 0..NMAX {
                if active[i] && i != j {
                    let mut p = *p0;
                    let d = delta.min(p0[j]);
                    p[j] -= d;
                    p[i] += d;
                    out.push(p);
                }
            }
        }
    }
    let mut p = *p0;
    let mut moved = false;
    for k in 0..NMAX {
        if active[k] && p[k] < 2.0 * delta && p[k] > 0.0 {
            // the mass of a small species goes to the largest one
            let big = (0..NMAX).filter(|&i| active[i]).max_by(|&a, &b| p0[a].partial_cmp(&p0[b]).unwrap_or(std::cmp::Ordering::Equal)).unwrap_or(k);
            if big != k {
                p[big] += p[k];
                p[k] = 0.0;
                moved = true;
            }
        }
    }
    if moved {
        out.push(p);
    }
    out
}

/// Make the whole moles the liquid is to hold a liquid of its model, and
/// return what had to be left out (the caller owes it to the rounding):
/// - elements the model has no species for (Ti, Cr in G16) go;
/// - the oxygen must match the cations: d, the oxygen beyond the plain oxides
///   in halves of a mole, is 0 for a model without Fe3+ (G16) and between 0 and
///   the iron for one with hmL (G25). Too much oxygen: whole moles of O (or, for
///   an odd half mole, one H) go; too little: iron goes. How many is the
///   imbalance's own size, taken out in ONE step (not a mole at a time under a
///   cap): the imbalance is what the LP's own rounding (its residual, about 1e-13 of
///   the largest element, the limit of double precision on a basis of a few
///   thousand columns) and the floors of the minerals left in the remainder, and
///   that grows with the mass the rock is written in: 8 half-moles at 1e14 g, 511 at
///   1e15, 4626 at 1e16 in the same rock. Under the old cap of 200 single moles
///   the fit failed from about 1e15 g on, the liquid was refused, and the whole
///   melt (1e13 mol and more) went into the rounding: a rock melted 4 % at 1e14 g
///   and 0 at 1e15. All of it is reported (`Equilibrium::rounding`).
fn fit_liquid(ctx: &LiqCtx, liq: &mut [i64; N_EL]) -> [i64; N_EL] {
    let mut left = [0i64; N_EL];
    let holds: Vec<El> = (0..ctx.n_em()).flat_map(|i| ctx.def.ems[i].el.iter().map(|e| e.0)).collect();
    for e in 0..N_EL {
        if !holds.contains(&ELS[e]) {
            left[e] = liq[e];
            liq[e] = 0;
        }
    }
    let ferric = (0..ctx.n_em()).any(|i| ctx.def.ems[i].name == "hmL");
    let need_h = |l: &[i64; N_EL]| -> i64 { (0..N_EL).map(|i| oxide_o_halves(ELS[i]) * l[i]).sum() };
    let (o, h, fe) = (El::O as usize, El::H as usize, El::Fe as usize);
    // each pass is one kind of move, by as many moles as the imbalance needs (a few passes at most: an odd half mole, a species that
    // another move leaves short); the cap only stops a state no move can mend
    for _ in 0..200 {
        let mut f = [0.0; N_EL];
        for i in 0..N_EL {
            f[i] = liq[i] as f64;
        }
        if ctx.species_of(&f).is_some() {
            break;
        }
        let d_h = 2 * liq[o] - need_h(liq);
        if d_h > 0 {
            if ferric && d_h <= liq[fe] {
                break; // within the ferric iron: some other end-member is short
            }
            if d_h >= 2 && liq[o] > 0 {
                // O out, 2 halves each: to the iron's count with Fe3+, to 0 without
                let k = if ferric { (d_h - liq[fe] + 1) / 2 } else { d_h / 2 };
                let k = k.clamp(1, liq[o]);
                liq[o] -= k;
                left[o] += k;
            } else if liq[h] > 0 {
                liq[h] -= 1;
                left[h] += 1;
            } else if liq[o] > 0 {
                liq[o] -= 1;
                left[o] += 1;
            } else {
                break;
            }
        } else if d_h < 0 {
            if liq[fe] > 0 {
                // Fe out, 2 halves each: up to the whole of the deficit
                let k = ((-d_h + 1) / 2).clamp(1, liq[fe]);
                liq[fe] -= k;
                left[fe] += k;
            } else if liq[h] > 0 {
                let k = (-d_h).clamp(1, liq[h]);
                liq[h] -= k;
                left[h] += k;
            } else {
                break;
            }
        } else {
            break;
        }
    }
    left
}

/// The whole-mole liquid of an element vector: its `Liquid`.
fn make_liquid(ctx: &LiqCtx, el_i: &[i64; N_EL], diag: &mut EqDiag) -> Option<Liquid> {
    let mut el = [0.0; N_EL];
    for i in 0..N_EL {
        el[i] = el_i[i] as f64;
    }
    let mut n0 = ctx.species_of(&el)?;
    let mut worst = 0.0f64;
    for k in 0..ctx.n_em() {
        if n0[k] < 0.0 {
            worst = worst.max(-n0[k]);
            n0[k] = 0.0;
        }
    }
    n0[ctx.def.ord] = 0.0;
    diag.negative_clamped = worst;
    let units: f64 = n0.iter().sum();
    if !(units > 0.0) {
        return None;
    }
    let mut p0 = [0.0; NMAX];
    for k in 0..NMAX {
        p0[k] = n0[k] / units;
    }
    let ev = ctx.eval_pc(&p0);
    let proportions: Vec<(&'static str, f64)> = (0..ctx.n_em()).map(|i| (ctx.em_name(i), ev.p[i])).collect();
    // (the flux atoms are the caller's, not the handled bulk's: not in the mass)
    let mass_g: f64 = (0..N_EL).filter(|&e| !matches!(ELS[e], El::F | El::B | El::Li)).map(|e| el[e] * atomic_weight(ELS[e])).sum();
    let om = oxide_moles(&el);
    let fe = el[El::Fe as usize];
    let fe3 = (2.0 * om[9]).clamp(0.0, fe);
    let tot_ph: f64 = {
        let sum_nu: f64 = ctx.def.nu.iter().map(|e| e.1).sum();
        1.0 - (sum_nu - 1.0) * ev.xi
    };
    Some(Liquid {
        model: ctx.model,
        elements: *el_i,
        units,
        moles: units * tot_ph,
        proportions,
        g_kj: units * ev.g,
        mass_g,
        oxide_mol: om,
        oxide_wt: oxide_weights(&el),
        fe3_ratio: if fe > 0.0 { fe3 / fe } else { 0.0 },
        fluxes: Fluxes::default(),
    })
}

/// The minimum-Gibbs-energy assemblage of `bulk` (whole moles of each element,
/// by `El as usize`; only the `HANDLED` elements may be non-zero) at `p_kbar`
/// and `t_c` degrees C: the ds62 minerals, the pure H2O and CO2 fluids and,
/// unless `opts.melt` is false, a silicate liquid solution (the method and the
/// sources are in the module docs). The few moles of iron without oxygen (or
/// of free oxygen) that `redox_reconcile` sets aside before the solve come
/// back in `Equilibrium::unplaced`; the bulk's element book is exactly
/// conserved: minerals + liquid + fluids + rounding = bulk, mole for mole.
pub fn equilibrate(bulk: &[i64; N_EL], p_kbar: f64, t_c: f64, opts: &EqOpts) -> Result<Equilibrium, ThermoError> {
    let t_k = t_c + 273.15;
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
    let (mut eff, unplaced) = redox_reconcile(bulk);
    // THE FLUXES: F and B (Li is carried only: no treatment yet) go into the
    // bulk the program makes, with the oxygen of their oxides; the book's
    // `rounding[O]` takes that oxygen out again at the end.
    let fx = opts.fluxes;
    if fx.f < 0 || fx.b < 0 || fx.li < 0 {
        return Err(ThermoError::NegativeBulk(if fx.f < 0 { El::F } else if fx.b < 0 { El::B } else { El::Li }));
    }
    let fx_on = !fx.is_none();
    if fx_on && (opts.model != LiqModel::G25 || !opts.melt) {
        return Err(ThermoError::Unhandled(if fx.f > 0 { El::F } else if fx.b > 0 { El::B } else { El::Li }));
    }
    if fx_on {
        // the complexes take the albite they consume: Na and Al (one each per 2 F or 2 B) and Si (2 per 3 F, 1 per B)
        let na_need = 0.5 * (fx.f + fx.b) as f64;
        let si_need = 2.0 / 3.0 * fx.f as f64 + fx.b as f64;
        if na_need > eff[El::Na as usize] as f64 || na_need > eff[El::Al as usize] as f64 || si_need > eff[El::Si as usize] as f64 {
            return Err(ThermoError::Infeasible);
        }
        eff[El::F as usize] += fx.f;
        eff[El::B as usize] += fx.b;
        eff[El::Li as usize] += fx.li;
    }
    let rows: Vec<usize> = (0..N_EL).filter(|&i| eff[i] > 0).collect();
    let mut out = Equilibrium {
        phases: Vec::new(),
        solutions: Vec::new(),
        liquid: None,
        fluid_h2o: 0,
        fluid_co2: 0,
        rounding: unplaced,
        unplaced,
        g_total_kj: 0.0,
        diag: EqDiag::default(),
    };
    if rows.is_empty() {
        return Ok(out);
    }
    let scale = eff.iter().copied().max().unwrap_or(1) as f64;
    let b: Vec<f64> = rows.iter().map(|&i| eff[i] as f64 / scale).collect();
    // The solid solutions of the model's set that the bulk can make, and the
    // pure end-members they stand in for.
    let present: [bool; N_EL] = std::array::from_fn(|i| eff[i] > 0);
    let mut sols: Vec<SolCtx> = Vec::new();
    let mut dropped: Vec<Phase> = Vec::new();
    if opts.melt && opts.solutions {
        let set = opts.ss_set();
        for def in defs(set) {
            if opts.only.as_ref().is_some_and(|o| !o.contains(&def.short)) {
                continue;
            }
            let sctx = SsCtx::new(set, def, p_kbar, t_k);
            let act = active_ems(&sctx, &present);
            if !act.iter().any(|&x| x) {
                continue;
            }
            for (i, em) in def.ems.iter().enumerate() {
                // an end-member that IS a dataset species (any state, any
                // offset): the pure phase of that name is the solution's own
                if act[i] && em.recipe.len() == 1 && em.recipe[0].2 == 1.0 {
                    if let Some(ph) = phase_of_ds62(em.recipe[0].0) {
                        if !dropped.contains(&ph) {
                            dropped.push(ph);
                        }
                    }
                }
            }
            sols.push(SolCtx { ctx: sctx, act });
        }
    }
    // The minerals and fluids.
    let mut base: Vec<(Comp, f64, [i64; N_EL])> = Vec::new();
    // the pure end-members a solution stands in for: held back from the
    // linear program, but they make the first solve of it feasible
    let mut standing_in: Vec<(f64, Vec<f64>)> = Vec::new();
    for c in all_candidates() {
        if matches!(c, Comp::Solid(p) if opts.excluded.contains(&p)) {
            continue;
        }
        let a = counts(c);
        if (0..N_EL).any(|i| a[i] > 0 && eff[i] == 0) {
            continue;
        }
        let g = g_comp(c, p_kbar, t_k).ok_or(ThermoError::NoRecord(c))?;
        if matches!(c, Comp::Solid(p) if dropped.contains(&p)) {
            standing_in.push((g, rows.iter().map(|&i| a[i] as f64).collect()));
            continue;
        }
        base.push((c, g, a));
    }
    let n_base = base.len();
    let mut cols: Vec<(f64, Vec<f64>)> = base.iter().map(|(_, g, a)| (*g, rows.iter().map(|&i| a[i] as f64).collect())).collect();
    // The liquid's species the bulk can make.
    let ctx = LiqCtx::new(opts.model, p_kbar, t_k);
    let n = ctx.n_em();
    let ord = ctx.def.ord;
    let mut active = [false; NMAX];
    for k in 0..n {
        active[k] = k != ord && ctx.def.ems[k].el.iter().all(|&(e, _)| eff[e as usize] > 0);
    }
    let n_active = active.iter().filter(|&&x| x).count();
    let with_melt = opts.melt && n_active >= 2;
    let mut diag = EqDiag { delta_final: 0.0, converged: true, ..Default::default() };
    let mut sol = {
        let mut first = cols.clone();
        first.extend(standing_in.iter().cloned());
        if fx_on {
            // the first solve has no liquid: the pure flux species make it feasible
            for k in [12, 13, 14] {
                if active[k] {
                    first.push((0.0, rows.iter().map(|&i| ctx.f[k][i]).collect()));
                }
            }
        }
        lp_solve(&first, &b)?
    };
    let mut mu_el = [0.0f64; N_EL];
    for (k, &i) in rows.iter().enumerate() {
        mu_el[i] = sol.mu[k];
    }
    // The liquid's and the solid solutions' columns of the final LP.
    let mut liq_pcs: Vec<StoredPc> = Vec::new();
    let mut ss_pcs: Vec<StoredPc> = Vec::new();
    if with_melt {
        let fk: Vec<Vec<f64>> = (0..NMAX).map(|k| rows.iter().map(|&i| ctx.f[k][i]).collect()).collect();
        let bulk_f: [f64; N_EL] = {
            let mut e = [0.0; N_EL];
            for i in 0..N_EL {
                e[i] = eff[i] as f64;
            }
            e
        };
        let to_p0 = |n0: [f64; NMAX]| -> Option<[f64; NMAX]> {
            let mut p = n0;
            p[ord] = 0.0;
            let s: f64 = p.iter().sum();
            if !(s > 0.0) {
                return None;
            }
            for x in p.iter_mut() {
                *x /= s;
            }
            Some(p)
        };
        let make_pc = |mut p0: [f64; NMAX]| -> StoredPc {
            tidy(&mut p0, &active);
            let ev = ctx.eval_pc(&p0);
            let a: Vec<f64> = (0..rows.len()).map(|r| (0..NMAX).map(|k| p0[k] * fk[k][r]).sum()).collect();
            StoredPc { p0, g: ev.g, a, ss: 0 }
        };
        let mut pool = Pool { pcs: Vec::new(), seen: HashSet::new() };
        let add = |pool: &mut Pool, p0: [f64; NMAX], mu: Option<&[f64]>| -> bool { pool.admit(make_pc(p0), mu, opts.tol_kj, POOL_CAP) };
        let bulk_p0 = ctx.species_of(&bulk_f).and_then(to_p0);
        for p in net_points(&active, bulk_p0, 400) {
            add(&mut pool, p, None);
        }
        // The solid solutions' columns: G and the element moles of one mixing
        // unit at proportions p (end-members the bulk cannot make are 0).
        let fk_ss: Vec<Vec<Vec<f64>>> = sols.iter().map(|sc| (0..sc.ctx.n).map(|i| rows.iter().map(|&e| sc.ctx.f[i][e]).collect()).collect()).collect();
        let add_ss = |pool: &mut Pool, k: usize, mut p: [f64; NE], mu: Option<&[f64]>| -> bool {
            let sc = &sols[k];
            // an end-member below P_TRIM is absent (as in the liquid: a hair of
            // an element makes the LP basis singular to that much)
            let mut moved = false;
            for i in 0..sc.ctx.n {
                if p[i] != 0.0 && p[i].abs() < P_TRIM {
                    p[i] = 0.0;
                    moved = true;
                }
            }
            if moved {
                let s: f64 = p.iter().sum();
                for x in p.iter_mut() {
                    *x /= s;
                }
            }
            let g = sc.ctx.g_of(&p);
            if !g.is_finite() || pool.pcs.len() >= POOL_CAP {
                return false;
            }
            let mut p0 = [0.0; NMAX];
            p0[..NE].copy_from_slice(&p);
            // the same composition to 1e-5 is the same column: two that close make
            // the basis singular
            let tag = k as u8 + 1;
            if pool.pcs.iter().any(|pc| pc.ss == tag && l1(&pc.p0, &p0) < SAME_COLUMN) {
                return false;
            }
            let a: Vec<f64> = (0..rows.len()).map(|r| (0..sc.ctx.n).map(|i| p[i] * fk_ss[k][i][r]).sum()).collect();
            // (no cap on the solid solutions' columns: there never was one)
            pool.admit(StoredPc { p0, g, a, ss: tag }, mu, opts.tol_kj, usize::MAX)
        };
        for k in 0..sols.len() {
            for p in sols[k].ctx.net(&sols[k].act) {
                add_ss(&mut pool, k, p, None);
            }
        }
        // The bulk with some of each mineral (and of each fluid) taken out:
        // where a melt that coexists with that phase is. Each phase's amount is
        // searched along the line (the least Gibbs energy of melt + that phase,
        // a scan and then a ternary search), so the pool starts with the exact
        // two-phase melts, and with a few fixed fractions besides.
        let total_atoms: f64 = bulk_f.iter().sum();
        let g_two = |a: &[i64; N_EL], gj: f64, x: f64| -> Option<(f64, [f64; NMAX])> {
            let mut el = bulk_f;
            for i in 0..N_EL {
                el[i] -= x * a[i] as f64;
            }
            let n0 = ctx.species_of(&el)?;
            let p = to_p0(n0)?;
            let units: f64 = n0.iter().sum::<f64>() - n0[ord];
            let mut pt = p;
            tidy(&mut pt, &active);
            Some((units * ctx.eval_pc(&pt).g + x * gj, p))
        };
        for (_, gj, a) in &base {
            let atoms_per: f64 = a.iter().map(|&x| x as f64).sum();
            // the most of the phase the bulk can give
            let (mut lo, mut hi) = (0.0, total_atoms / atoms_per);
            if g_two(a, *gj, hi).is_some() {
                lo = hi;
            } else {
                for _ in 0..50 {
                    let mid = 0.5 * (lo + hi);
                    if g_two(a, *gj, mid).is_some() {
                        lo = mid;
                    } else {
                        hi = mid;
                    }
                }
            }
            let x_max = lo;
            if !(x_max > 0.0) {
                continue;
            }
            let mut best = (f64::INFINITY, 0usize);
            for k in 0..=24 {
                if let Some((g, p)) = g_two(a, *gj, x_max * k as f64 / 24.0) {
                    add(&mut pool, p, None);
                    if g < best.0 {
                        best = (g, k);
                    }
                }
            }
            let (mut l, mut h) = (x_max * best.1.saturating_sub(1) as f64 / 24.0, x_max * (best.1 + 1).min(24) as f64 / 24.0);
            for _ in 0..40 {
                let (m1, m2) = (l + (h - l) / 3.0, h - (h - l) / 3.0);
                let (g1, g2) = (g_two(a, *gj, m1).map_or(f64::INFINITY, |e| e.0), g_two(a, *gj, m2).map_or(f64::INFINITY, |e| e.0));
                if g1 < g2 {
                    h = m2;
                } else {
                    l = m1;
                }
            }
            let x_star = 0.5 * (l + h);
            for f in [0.98, 0.995, 1.0, 1.005, 1.02] {
                if let Some((_, p)) = g_two(a, *gj, (x_star * f).min(x_max)) {
                    add(&mut pool, p, None);
                }
            }
        }
        // The re-grid. Every pseudocompound ever made stays in the LP (as in
        // Perple_X); each round solves it, and the next grid is made around
        // what the LP chose (and a few of the cheapest it did not): successive
        // substitution down the tangent-plane gradient, and a move of `delta`
        // between every pair of species. delta halves whenever a round did not
        // lower the LP's Gibbs energy; the grid is done when it has reached
        // `delta_min` and a round still does not.
        let tol = opts.tol_kj;
        let mut delta = 0.05;
        let mut iter = 0usize;
        let mut g_prev = f64::INFINITY;
        let mut stalls = 0;
        let mut chosen: Vec<usize>;
        let mut sol_prev: Option<LpOut> = None;
        let mut stab_rounds = 0usize;
        let mut solved_len = 0usize;
        let mut lp_failed = false;
        let mut lp_fails = 0usize;
        loop {
            let mut cc = cols.clone();
            for pc in &pool.pcs {
                cc.push((pc.g, pc.a.clone()));
            }
            let solved = match &sol_prev {
                Some(prev) => lp_solve_from(&cc, &b, Some((&prev.rows, &prev.basis))),
                None => lp_solve(&cc, &b),
            };
            sol = match (solved, &sol_prev) {
                (Ok(s), _) => s,
                (Err(e), None) => return Err(e),
                // A column the last round added made the basis singular: keep the
                // last solve (its duals are valid for the columns it had), drop
                // the new ones and stop, not converged.
                (Err(_), Some(prev)) => {
                    // (11-28) A FAILED ROUND COSTS THE ROUND, NOT THE SOLVE. The round's columns go, and they stay in `seen`, so the grid does not let them
                    // back; the last solve stands and the loop goes on from it as from a round that lowered nothing (the step halves, or the stability
                    // test runs). Only `LP_FAIL_ROUNDS` such rounds end the solve not converged. Before, the first one did, and the state it ended on
                    // was whatever the pool held at that round: a slab at 18.08 kbar and 670 C written at its own 1.2e16 g ended at round 70 with 7.4 %
                    // of melt, 4e-3 kJ/g above the melt-free state the same rock reaches at 1e12 to 1e15 g.
                    pool.pcs.truncate(solved_len);
                    lp_fails += 1;
                    if lp_fails >= LP_FAIL_ROUNDS {
                        pool.seen = pool.pcs.iter().map(|pc| key_of(pc.ss, &pc.p0)).collect();
                        lp_failed = true;
                    }
                    LpOut { x: prev.x.clone(), mu: prev.mu.clone(), resid: prev.resid, basis: prev.basis.clone(), rows: prev.rows.clone() }
                }
            };
            solved_len = pool.pcs.len();
            chosen = (0..pool.pcs.len()).filter(|&i| sol.x[n_base + i] > 1e-12).collect();
            sol_prev = Some(LpOut { x: sol.x.clone(), mu: sol.mu.clone(), resid: sol.resid, basis: sol.basis.clone(), rows: sol.rows.clone() });
            // (`sol.x` is the last solve's, shorter than `cc` by the columns dropped, when the LP failed on them)
            let g_now: f64 = (0..cc.len().min(sol.x.len())).map(|j| sol.x[j] * cc[j].0).sum::<f64>() * scale;
            let units: f64 = chosen.iter().map(|&i| sol.x[n_base + i] * scale).sum();
            let improved = g_prev - g_now > tol * units.max(1.0);
            g_prev = g_now;
            if iter >= opts.max_iter || lp_failed {
                diag.converged = false;
                break;
            }
            if !improved {
                stalls += 1;
                if delta > opts.delta_min {
                    delta *= 0.5;
                } else if stalls >= 2 {
                    // The stability test (module docs): the LP is optimal over
                    // the columns it has, which says nothing of a composition no
                    // pricing started near. Minimise every phase's driving force
                    // G - mu.n over its whole composition space from several
                    // starts; one below minus `tol` is a phase the assemblage
                    // lacks, and its column goes in.
                    let found = if opts.global && stab_rounds < MAX_STAB_ROUNDS {
                        let mut y = [0.0f64; N_EL];
                        for (k, &i) in rows.iter().enumerate() {
                            y[i] = sol.mu[k];
                        }
                        let mut found = 0;
                        for k in 0..sols.len() {
                            // the solution's own columns in the assemblage, and their mean
                            let tag = k as u8 + 1;
                            let mut extra: Vec<[f64; NE]> = Vec::new();
                            let mut mean = [0.0; NE];
                            let mut tot = 0.0;
                            for &i in chosen.iter().filter(|&&i| pool.pcs[i].ss == tag) {
                                let x = sol.x[n_base + i];
                                let mut q = [0.0; NE];
                                q.copy_from_slice(&pool.pcs[i].p0[..NE]);
                                for e in 0..NE {
                                    mean[e] += x * q[e];
                                }
                                tot += x;
                                extra.push(q);
                            }
                            if extra.len() > 1 {
                                for e in 0..NE {
                                    mean[e] /= tot;
                                }
                                extra.push(mean);
                            }
                            for (p, _) in sols[k].ctx.unstable(&sols[k].act, &y, tol, STAB_HALTON, STAB_STARTS, &extra) {
                                if add_ss(&mut pool, k, p, Some(&sol.mu)) {
                                    found += 1;
                                }
                            }
                        }
                        // the liquid: quasi-random compositions the net did not have
                        let act_ix: Vec<usize> = (0..NMAX).filter(|&i| active[i]).collect();
                        for h in 401..401 + STAB_LIQUID {
                            let mut p = [0.0; NMAX];
                            for (d, &i) in act_ix.iter().enumerate() {
                                let u = halton(h, HALTON_BASES[d % NMAX]);
                                p[i] = u * u * u;
                            }
                            tidy(&mut p, &active);
                            let pc = make_pc(p);
                            if pc.g - dot(&sol.mu, &pc.a) < -tol && add(&mut pool, p, Some(&sol.mu)) {
                                found += 1;
                            }
                        }
                        found
                    } else {
                        0
                    };
                    if found == 0 {
                        break;
                    }
                    stab_rounds += 1;
                    stalls = 0;
                }
            } else {
                stalls = 0;
            }
            iter += 1;
            // the element potentials the liquid, the solid solutions and the
            // minerals agree on
            let chosen_liq: Vec<usize> = chosen.iter().copied().filter(|&i| pool.pcs[i].ss == 0).collect();
            let chosen_ss: Vec<(usize, [f64; NMAX], f64)> = chosen.iter().copied().filter(|&i| pool.pcs[i].ss > 0).map(|i| (pool.pcs[i].ss as usize - 1, pool.pcs[i].p0, sol.x[n_base + i])).collect();
            let y_ls = consistent_duals(&ctx, &sol, &chosen_liq.iter().map(|&i| (pool.pcs[i].p0, sol.x[n_base + i])).collect::<Vec<_>>(), &chosen_ss, &sols, &base, &rows, &active, n_base);
            let mut y_lp = [0.0f64; N_EL];
            for (k, &i) in rows.iter().enumerate() {
                y_lp[i] = sol.mu[k];
            }
            // centres: what the LP chose, and the best few distinct others
            let rcost: Vec<f64> = pool.pcs.iter().map(|pc| pc.g - dot(&sol.mu, &pc.a)).collect();
            let mut centres: Vec<usize> = chosen_liq.clone();
            let mut order: Vec<usize> = (0..pool.pcs.len()).filter(|&i| pool.pcs[i].ss == 0).collect();
            order.sort_by(|&a, &b| rcost[a].partial_cmp(&rcost[b]).unwrap_or(std::cmp::Ordering::Equal));
            let want = chosen_liq.len() + 6;
            for &i in &order {
                if centres.len() >= want {
                    break;
                }
                if centres.iter().all(|&c| l1(&pool.pcs[c].p0, &pool.pcs[i].p0) > 1e-3) {
                    centres.push(i);
                }
            }
            for &c in &centres {
                let p0 = pool.pcs[c].p0;
                let grads = [tangent(&ctx, &active, &y_lp, &p0), tangent(&ctx, &active, &y_ls, &p0)];
                for cand in neighbours(&p0, &grads, ctx.rt, &active, delta) {
                    add(&mut pool, cand, None);
                }
            }
            // each solid solution: price the element potentials out of its own
            // Gibbs energy, from what the LP chose of it and its cheapest others
            for k in 0..sols.len() {
                let tag = k as u8 + 1;
                let mut starts: Vec<usize> = chosen.iter().copied().filter(|&i| pool.pcs[i].ss == tag).collect();
                let want = starts.len() + 3;
                let mut mine: Vec<usize> = (0..pool.pcs.len()).filter(|&i| pool.pcs[i].ss == tag).collect();
                mine.sort_by(|&a, &b| rcost[a].partial_cmp(&rcost[b]).unwrap_or(std::cmp::Ordering::Equal));
                for &i in &mine {
                    if starts.len() >= want {
                        break;
                    }
                    if starts.iter().all(|&c| l1(&pool.pcs[c].p0, &pool.pcs[i].p0) > 1e-3) {
                        starts.push(i);
                    }
                }
                for &c in &starts {
                    let mut st = [0.0; NE];
                    st.copy_from_slice(&pool.pcs[c].p0[..NE]);
                    for y in [&y_lp, &y_ls] {
                        if let Some((p, _)) = sols[k].ctx.price(&sols[k].act, y, &st) {
                            add_ss(&mut pool, k, p, None);
                        }
                    }
                }
            }
            // Column management. The pool grows by thousands a round and the LP
            // costs by its columns; a pool full at `POOL_CAP` takes no column, and
            // a state that needs more rounds (a wet basalt at 900 C ends there
            // with amphibole and misses the garnet assemblage 285 kJ lower) was
            // finished by the cap, not by the minimum. Past `PRUNE_AT` the columns
            // of the LP just solved that are furthest above its duals go (the
            // basis, with its degenerate columns, the columns it took and the
            // ones this round made stay), the room goes to the rounds that follow.
            if opts.global && pool.pcs.len() > PRUNE_AT {
                let old_len = solved_len.min(pool.pcs.len());
                let rc: Vec<f64> = (0..old_len).map(|i| pool.pcs[i].g - dot(&sol.mu, &pool.pcs[i].a)).collect();
                let mut keep = vec![false; pool.pcs.len()];
                for i in old_len..pool.pcs.len() {
                    keep[i] = true;
                }
                for &j in &sol.basis {
                    if j >= n_base && j - n_base < old_len {
                        keep[j - n_base] = true;
                    }
                }
                for i in 0..old_len {
                    if sol.x[n_base + i] > 1e-12 {
                        keep[i] = true;
                    }
                }
                let kept = keep.iter().filter(|&&k| k).count();
                let mut rest: Vec<usize> = (0..old_len).filter(|&i| !keep[i]).collect();
                rest.sort_by(|&a, &b| rc[a].partial_cmp(&rc[b]).unwrap_or(std::cmp::Ordering::Equal).then(a.cmp(&b)));
                for &i in rest.iter().take(PRUNE_TO.saturating_sub(kept)) {
                    keep[i] = true;
                }
                let mut new_ix = vec![usize::MAX; pool.pcs.len()];
                let mut next = 0;
                for i in 0..pool.pcs.len() {
                    if keep[i] {
                        new_ix[i] = next;
                        next += 1;
                    }
                }
                let kept_old = (0..old_len).filter(|&i| keep[i]).count();
                let old_pcs = std::mem::take(&mut pool.pcs);
                pool.pcs = old_pcs.into_iter().enumerate().filter(|(i, _)| keep[*i]).map(|(_, pc)| pc).collect();
                pool.seen = pool.pcs.iter().map(|pc| key_of(pc.ss, &pc.p0)).collect();
                if let Some(prev) = sol_prev.as_mut() {
                    prev.basis = prev.basis.iter().map(|&j| if j < n_base { j } else { n_base + new_ix[j - n_base] }).collect();
                    let mut x = prev.x[..n_base].to_vec();
                    x.extend((0..old_len).filter(|&i| keep[i]).map(|i| prev.x[n_base + i]));
                    prev.x = x;
                }
                solved_len = kept_old;
            }
        }
        diag.iterations = iter;
        diag.delta_final = delta;
        diag.n_pc = pool.pcs.len();
        // Optimality over everything evaluated, at the LP's own duals.
        let mut worst = 0.0f64;
        for pc in &pool.pcs {
            worst = worst.max(-(pc.g - dot(&sol.mu, &pc.a)));
        }
        diag.pc_violation = worst;
        // Stationarity of the liquid the LP took: how far the liquid's own
        // chemical potentials are from being element potentials the minerals
        // share (the least-squares residual of `consistent_duals`), kJ.
        let liq_now: Vec<([f64; NMAX], f64)> = chosen.iter().filter(|&&i| pool.pcs[i].ss == 0).map(|&i| (pool.pcs[i].p0, sol.x[n_base + i])).collect();
        let ss_now: Vec<(usize, [f64; NMAX], f64)> = chosen.iter().filter(|&&i| pool.pcs[i].ss > 0).map(|&i| (pool.pcs[i].ss as usize - 1, pool.pcs[i].p0, sol.x[n_base + i])).collect();
        let y = consistent_duals(&ctx, &sol, &liq_now, &ss_now, &sols, &base, &rows, &active, n_base);
        let mut mean = [0.0; NMAX];
        let mut tot = 0.0;
        for (p0, x) in &liq_now {
            tot += x;
            for k in 0..NMAX {
                mean[k] += x * p0[k];
            }
        }
        let mut stat = 0.0f64;
        if tot > 0.0 {
            for x in mean.iter_mut() {
                *x /= tot;
            }
            let ev = ctx.eval_pc(&mean);
            for k in 0..NMAX {
                if active[k] && mean[k] > 1e-6 {
                    stat = stat.max((ev.mu[k] - (0..N_EL).map(|e| y[e] * ctx.f[k][e]).sum::<f64>()).abs());
                }
            }
        }
        diag.stationarity_kj = stat;
        for &i in &chosen {
            let pc = StoredPc { p0: pool.pcs[i].p0, g: pool.pcs[i].g, a: pool.pcs[i].a.clone(), ss: pool.pcs[i].ss };
            if pc.ss == 0 {
                liq_pcs.push(pc);
            } else {
                ss_pcs.push(pc);
            }
        }
        for pc in liq_pcs.iter().chain(ss_pcs.iter()) {
            cols.push((pc.g, pc.a.clone()));
        }
        // The final solve is of the minerals and the columns the pool's LP took:
        // the same vertex. If its phase I fails on them (a basis singular to
        // rounding), the pool's own solution of those columns stands.
        let mut kept_x = sol.x[..n_base].to_vec();
        for &i in chosen.iter().filter(|&&i| pool.pcs[i].ss == 0).chain(chosen.iter().filter(|&&i| pool.pcs[i].ss > 0)) {
            kept_x.push(sol.x[n_base + i]);
        }
        let pool_sol = LpOut { x: kept_x, mu: sol.mu.clone(), resid: sol.resid, basis: Vec::new(), rows: Vec::new() };
        sol = lp_solve(&cols, &b).unwrap_or(pool_sol);
        // the optimality certificate of the minerals is read at the final
        // LP's own element potentials
        for (k, &i) in rows.iter().enumerate() {
            mu_el[i] = sol.mu[k];
        }
    }
    diag.primal_residual = sol.resid;
    // Duality over the minerals and fluids.
    let mut viol = 0.0f64;
    for (_, g, a) in &base {
        let worth: f64 = (0..N_EL).map(|i| mu_el[i] * a[i] as f64).sum();
        viol = viol.max(worth - g);
    }
    diag.dual_violation = viol.max(0.0);
    // The LP's totals.
    let mut g_lp = 0.0;
    for (j, c) in cols.iter().enumerate() {
        g_lp += sol.x[j] * scale * c.0;
    }
    // Whole moles: minerals and fluids floored, the liquid the remainder.
    let mut whole: Vec<(usize, i64)> = Vec::new();
    for j in 0..n_base {
        let x = sol.x[j] * scale;
        if x > 0.0 {
            let k = libm::floor(x + 1e-9 * x.max(1.0)) as i64;
            if k > 0 {
                whole.push((j, k));
            }
        }
    }
    let residual_of = |whole: &[(usize, i64)]| {
        let mut r = eff;
        for &(j, k) in whole {
            for i in 0..N_EL {
                r[i] -= k * base[j].2[i];
            }
        }
        r
    };
    loop {
        let r = residual_of(&whole);
        let Some(i) = (0..N_EL).find(|&i| r[i] < 0) else { break };
        let short = -r[i];
        let (idx, per) = whole
            .iter()
            .enumerate()
            .filter(|(_, e)| e.1 > 0 && base[e.0].2[i] > 0)
            .max_by_key(|(k, e)| (e.1 * base[e.0].2[i], std::cmp::Reverse(*k)))
            .map(|(k, e)| (k, base[e.0].2[i]))
            .expect("an element over-used is held by some phase taken");
        let back = ((short + per - 1) / per).min(whole[idx].1);
        whole[idx].1 -= back;
    }
    whole.retain(|e| e.1 > 0);
    let mut resid = residual_of(&whole);
    // The solid solutions: the pseudocompounds the LP took that are one phase
    // (the same solution, compositions within 0.02 of each other in L1) are
    // merged; each holds the floor of its element moles, and the liquid is
    // the remainder as before.
    struct Ph {
        k: usize,
        x: f64,
        p: [f64; NE],
        el: [f64; N_EL],
    }
    let mut phs: Vec<Ph> = Vec::new();
    for (j, pc) in ss_pcs.iter().enumerate() {
        let x = sol.x[n_base + liq_pcs.len() + j] * scale;
        if !(x > 0.0) {
            continue;
        }
        let k = pc.ss as usize - 1;
        let mut p = [0.0; NE];
        p.copy_from_slice(&pc.p0[..NE]);
        let mut el = [0.0; N_EL];
        for (r, &e) in rows.iter().enumerate() {
            el[e] = x * pc.a[r];
        }
        if let Some(h) = phs.iter_mut().find(|h| h.k == k && (0..NE).map(|i| (h.p[i] - p[i]).abs()).sum::<f64>() < 0.02) {
            for i in 0..NE {
                h.p[i] = (h.x * h.p[i] + x * p[i]) / (h.x + x);
            }
            h.x += x;
            for e in 0..N_EL {
                h.el[e] += el[e];
            }
        } else {
            phs.push(Ph { k, x, p, el });
        }
    }
    let mut ss_el: Vec<[i64; N_EL]> = phs
        .iter()
        .map(|h| {
            let mut v = [0i64; N_EL];
            for e in 0..N_EL {
                if h.el[e] > 0.0 {
                    v[e] = libm::floor(h.el[e] + 1e-9 * h.el[e].max(1.0)) as i64;
                }
            }
            v
        })
        .collect();
    loop {
        let mut r = resid;
        for v in &ss_el {
            for e in 0..N_EL {
                r[e] -= v[e];
            }
        }
        let Some(e) = (0..N_EL).find(|&e| r[e] < 0) else { break };
        let Some((idx, _)) = ss_el.iter().enumerate().filter(|(_, v)| v[e] > 0).max_by_key(|(i, v)| (v[e], std::cmp::Reverse(*i))) else { break };
        ss_el[idx][e] -= (-r[e]).min(ss_el[idx][e]);
    }
    let mut g_exact_ss = 0.0;
    for (h, v) in phs.iter().zip(&ss_el) {
        for e in 0..N_EL {
            resid[e] -= v[e];
        }
        let sc = &sols[h.k];
        let g = sc.ctx.g_of(&h.p);
        g_exact_ss += h.x * g;
        let mass: f64 = (0..N_EL).map(|e| v[e] as f64 * atomic_weight(ELS[e])).sum();
        out.solutions.push(SolidSolution {
            set: opts.ss_set(),
            name: sc.ctx.def.name,
            short: sc.ctx.def.short,
            elements: *v,
            units: h.x,
            proportions: (0..sc.ctx.n).map(|i| (sc.ctx.em_name(i), h.p[i])).collect(),
            g_kj: h.x * g,
            mass_g: mass,
        });
    }
    // The liquid the LP found, in element moles.
    let mut lp_liq = [0.0f64; N_EL];
    let mut lp_units = 0.0;
    for (k, pc) in liq_pcs.iter().enumerate() {
        let x = sol.x[n_base + k] * scale;
        lp_units += x;
        for (r, &el) in rows.iter().enumerate() {
            lp_liq[el] += x * pc.a[r];
        }
    }
    let mut g_exact_minerals = 0.0;
    for &(j, k) in &whole {
        g_exact_minerals += k as f64 * base[j].1;
        match base[j].0 {
            Comp::Solid(p) => out.phases.push((p, k)),
            Comp::Fluid(Fluid::H2O) => out.fluid_h2o = k,
            Comp::Fluid(Fluid::CO2) => out.fluid_co2 = k,
        }
    }
    out.phases.sort_by_key(|e| e.0);
    if with_melt && lp_units >= 1.0 {
        let mut liq_el = resid;
        let set_aside = fit_liquid(&ctx, &mut liq_el);
        if let Some(liq) = make_liquid(&ctx, &liq_el, &mut diag) {
            let mut shift = 0.0f64;
            for i in 0..N_EL {
                shift = shift.max((liq_el[i] as f64 - lp_liq[i]).abs());
            }
            diag.liquid_shift = shift;
            diag.g_exact_kj = g_exact_minerals + g_exact_ss + liq.g_kj;
            out.liquid = Some(liq);
            resid = set_aside;
        }
    }
    if out.liquid.is_none() {
        diag.g_exact_kj = g_exact_minerals + g_exact_ss;
    }
    for i in 0..N_EL {
        out.rounding[i] = resid[i] + unplaced[i];
    }
    if fx_on {
        // the liquid holds the fluxes (the only phase that does); they are the
        // caller's on top of the bulk, so they are not in its elements, and the
        // oxygen their oxides brought comes out of `rounding`
        let Some(l) = out.liquid.as_mut() else { return Err(ThermoError::Infeasible) };
        l.elements[El::F as usize] -= fx.f;
        l.elements[El::B as usize] -= fx.b;
        l.elements[El::Li as usize] -= fx.li;
        l.fluxes = fx;
    } else if let Some(l) = out.liquid.as_mut() {
        l.fluxes = fx;
    }
    out.g_total_kj = g_lp;
    diag.g_lp_kj = g_lp;
    out.diag = diag;
    Ok(out)
}

fn l1(a: &[f64; NMAX], b: &[f64; NMAX]) -> f64 {
    (0..NMAX).map(|k| (a[k] - b[k]).abs()).sum()
}

/// The tangent-plane gradient of a pseudocompound at the element potentials
/// `mu_el`: g_k = mu_k - mu.f_k for each active species (the change of its
/// reduced cost per mole of species k added), and the mean of g over the
/// species it holds (more than 1e-9 of), which is its reduced cost.
fn tangent(ctx: &LiqCtx, active: &[bool; NMAX], mu_el: &[f64; N_EL], p0: &[f64; NMAX]) -> ([f64; NMAX], f64) {
    // the absent species given a hair of themselves, to have a potential
    let mut pf = *p0;
    for k in 0..NMAX {
        if active[k] {
            pf[k] = pf[k].max(P_ABSENT);
        }
    }
    let t: f64 = pf.iter().sum();
    for x in pf.iter_mut() {
        *x /= t;
    }
    let ev = ctx.eval_pc(&pf);
    let mut gk = [0.0; NMAX];
    let (mut num, mut den) = (0.0, 0.0);
    for k in 0..NMAX {
        if active[k] {
            gk[k] = ev.mu[k] - (0..N_EL).map(|e| mu_el[e] * ctx.f[k][e]).sum::<f64>();
            if p0[k] > 1e-6 {
                num += p0[k] * gk[k];
                den += p0[k];
            }
        }
    }
    (gk, if den > 0.0 { num / den } else { 0.0 })
}

/// The element potentials the LP's liquid and its minerals can agree on: the
/// least-squares y with y.a_j = g_j for every mineral or fluid the LP took
/// (weight 1e3) and y.f_k = mu_k for every species the liquid holds (more than
/// 1e-6 of), pulled gently (1e-6) toward the LP's own duals. At the true
/// equilibrium the LP's duals satisfy all of these; when the LP has fewer
/// phases than rows (a partial melt with two minerals, a full melt) its duals
/// are not unique and these are the ones that mean something.
fn consistent_duals(
    ctx: &LiqCtx,
    sol: &LpOut,
    liquids: &[([f64; NMAX], f64)],
    ss_pcs: &[(usize, [f64; NMAX], f64)],
    sols: &[SolCtx],
    base: &[(Comp, f64, [i64; N_EL])],
    rows: &[usize],
    active: &[bool; NMAX],
    n_base: usize,
) -> [f64; N_EL] {
    let r = rows.len();
    let mut ata = vec![vec![0.0; r]; r];
    let mut atb = vec![0.0; r];
    let mut push = |c: &[f64], rhs: f64, w: f64| {
        for i in 0..r {
            for j in 0..r {
                ata[i][j] += w * c[i] * c[j];
            }
            atb[i] += w * c[i] * rhs;
        }
    };
    for (j, (_, g, a)) in base.iter().enumerate().take(n_base) {
        if sol.x[j] > 1e-12 {
            let c: Vec<f64> = rows.iter().map(|&i| a[i] as f64).collect();
            push(&c, *g, 1e3);
        }
    }
    // a solid solution the LP took: it is a phase (its worth equals its G) and
    // each end-member it holds has the chemical potential of its elements
    for &(k, p0, _) in ss_pcs {
        let sc = &sols[k];
        let mut p = [0.0; NE];
        p.copy_from_slice(&p0[..NE]);
        let g = sc.ctx.g_of(&p);
        if !g.is_finite() {
            continue;
        }
        let a = sc.ctx.elements(&p);
        let c: Vec<f64> = rows.iter().map(|&i| a[i]).collect();
        push(&c, g, 1e3);
        let mu = sc.ctx.mu(&p);
        for i in 0..sc.ctx.n {
            if sc.act[i] && p[i].abs() > 1e-6 && mu[i].is_finite() {
                let c: Vec<f64> = rows.iter().map(|&e| sc.ctx.f[i][e]).collect();
                push(&c, mu[i], 1.0);
            }
        }
    }
    let tot: f64 = liquids.iter().map(|e| e.1).sum();
    if tot > 0.0 {
        let mut mean = [0.0; NMAX];
        for (p0, x) in liquids {
            for k in 0..NMAX {
                mean[k] += x * p0[k] / tot;
            }
        }
        let ev = ctx.eval_pc(&mean);
        for k in 0..NMAX {
            if active[k] && mean[k] > 1e-6 {
                let c: Vec<f64> = rows.iter().map(|&i| ctx.f[k][i]).collect();
                push(&c, ev.mu[k], 1.0);
            }
        }
    }
    for i in 0..r {
        ata[i][i] += 1e-6;
        atb[i] += 1e-6 * sol.mu[i];
    }
    let y = solve_dense(ata, atb).unwrap_or_else(|| sol.mu.clone());
    let mut out = [0.0; N_EL];
    for (k, &i) in rows.iter().enumerate() {
        out[i] = y[k];
    }
    out
}
