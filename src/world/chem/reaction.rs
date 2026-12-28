//! The balanced reactions that move matter between phases, water and air.
//!
//! A reaction is whole stoichiometric coefficients over rock phases
//! (`phase::Phase`, fixed formulas), dissolved and gas species (`Aq`, fixed
//! formulas and charges) and, in principle, the variable-composition glass
//! (`Species::Glass`). Negative coefficients are consumed, positive produced.
//! `balance` sums a reaction's elements and charge; the table's tests hold every
//! reaction to exactly zero, so a reaction cannot make or lose an atom or a
//! charge. `apply` runs a reaction a whole number of times: it moves phase moles
//! in or out of a `Layer` and element moles in or out of a solution vector, and
//! refuses (changing nothing) if a phase or a dissolved element would go below
//! zero. A layer's element book plus the solution's therefore does not change.
//! Design: the original design notes, 6a D1.
//!
//! Where the coefficients come from: algebra on the formulas. Every entry was
//! balanced by solving the element and charge equations over its species (the
//! only unknowns are the coefficients), and the tests re-check each entry by
//! summing it, so no coefficient here is a remembered number. The ion charges
//! are the standard oxidation states, which follow from the formulas (the tests
//! derive each `Aq::charge` from them). Which products a reaction makes (which
//! residual phase a mineral weathers to, goethite or hematite, carbonic acid or
//! free H+) is a choice, marked `judgment:`.
//!
//! Glass has no fixed formula, so no table entry holds a glass term; its
//! reactions (melting, crystallising, quenching) are balanced by their callers
//! over the glass's element vector, and `apply` refuses a reaction that has one.

use super::layer::{Layer, LayerError};
use super::phase::{charge_balance, formula as phase_formula, Phase};
use crate::world::matter::{El, ELS, N_EL};

/// A dissolved or gaseous species the reactions need, with a fixed formula and
/// charge.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, PartialOrd, Ord)]
#[repr(u8)]
pub enum Aq {
    /// H+ (the acid of every weathering reaction).
    Hplus,
    /// OH-.
    OHminus,
    /// H2O, liquid.
    H2O,
    /// CO2(aq), the dissolved carbon dioxide that `H2CO3*` stands for.
    // judgment: written as the CO2 molecule, not H2CO3, so the water it
    // hydrates to is a visible `H2O` term in every reaction (CO2 + H2O is
    // H2CO3*, one carbon, two hydrogens, three oxygens).
    CO2aq,
    /// HCO3-.
    HCO3,
    /// CO3--.
    CO3,
    Na,
    K,
    /// Mg++.
    Mg,
    /// Ca++.
    Ca,
    /// Fe++, ferrous iron.
    Fe2,
    /// Fe+++, ferric iron.
    Fe3,
    /// Mn++.
    Mn2,
    /// Al+++, the acid-water form of dissolved aluminium.
    Al3,
    /// Al(OH)4-, aluminate, the alkaline-water form.
    AlOH4,
    /// H4SiO4, silicic acid (uncharged).
    H4SiO4,
    /// SO4--.
    SO4,
    /// HS-, hydrosulphide.
    HS,
    /// Cl-.
    Cl,
    /// H2PO4-.
    H2PO4,
    /// Ti(OH)4 (uncharged).
    TiOH4,
    /// O2 dissolved in water.
    O2aq,
    /// CO2 gas.
    CO2g,
    /// O2 gas.
    O2g,
}

pub const N_AQ: usize = 24;

impl Aq {
    pub const ALL: [Aq; N_AQ] = [
        Aq::Hplus,
        Aq::OHminus,
        Aq::H2O,
        Aq::CO2aq,
        Aq::HCO3,
        Aq::CO3,
        Aq::Na,
        Aq::K,
        Aq::Mg,
        Aq::Ca,
        Aq::Fe2,
        Aq::Fe3,
        Aq::Mn2,
        Aq::Al3,
        Aq::AlOH4,
        Aq::H4SiO4,
        Aq::SO4,
        Aq::HS,
        Aq::Cl,
        Aq::H2PO4,
        Aq::TiOH4,
        Aq::O2aq,
        Aq::CO2g,
        Aq::O2g,
    ];

    /// The species as chemists write it.
    pub const fn name(self) -> &'static str {
        match self {
            Aq::Hplus => "H+",
            Aq::OHminus => "OH-",
            Aq::H2O => "H2O",
            Aq::CO2aq => "CO2(aq)",
            Aq::HCO3 => "HCO3-",
            Aq::CO3 => "CO3--",
            Aq::Na => "Na+",
            Aq::K => "K+",
            Aq::Mg => "Mg++",
            Aq::Ca => "Ca++",
            Aq::Fe2 => "Fe++",
            Aq::Fe3 => "Fe+++",
            Aq::Mn2 => "Mn++",
            Aq::Al3 => "Al+++",
            Aq::AlOH4 => "Al(OH)4-",
            Aq::H4SiO4 => "H4SiO4",
            Aq::SO4 => "SO4--",
            Aq::HS => "HS-",
            Aq::Cl => "Cl-",
            Aq::H2PO4 => "H2PO4-",
            Aq::TiOH4 => "Ti(OH)4",
            Aq::O2aq => "O2(aq)",
            Aq::CO2g => "CO2(g)",
            Aq::O2g => "O2(g)",
        }
    }

    /// Whole element counts in one formula unit, in `El` order (the formula
    /// the name spells: each OH counts its O and its H).
    pub const fn formula(self) -> &'static [(El, u32)] {
        match self {
            Aq::Hplus => &[(El::H, 1)],
            Aq::OHminus => &[(El::H, 1), (El::O, 1)],
            Aq::H2O => &[(El::H, 2), (El::O, 1)],
            Aq::CO2aq | Aq::CO2g => &[(El::C, 1), (El::O, 2)],
            Aq::HCO3 => &[(El::H, 1), (El::C, 1), (El::O, 3)],
            Aq::CO3 => &[(El::C, 1), (El::O, 3)],
            Aq::Na => &[(El::Na, 1)],
            Aq::K => &[(El::K, 1)],
            Aq::Mg => &[(El::Mg, 1)],
            Aq::Ca => &[(El::Ca, 1)],
            Aq::Fe2 | Aq::Fe3 => &[(El::Fe, 1)],
            Aq::Mn2 => &[(El::Mn, 1)],
            Aq::Al3 => &[(El::Al, 1)],
            Aq::AlOH4 => &[(El::H, 4), (El::O, 4), (El::Al, 1)],
            Aq::H4SiO4 => &[(El::H, 4), (El::O, 4), (El::Si, 1)],
            Aq::SO4 => &[(El::O, 4), (El::S, 1)],
            Aq::HS => &[(El::H, 1), (El::S, 1)],
            Aq::Cl => &[(El::Cl, 1)],
            Aq::H2PO4 => &[(El::H, 2), (El::O, 4), (El::P, 1)],
            Aq::TiOH4 => &[(El::H, 4), (El::O, 4), (El::Ti, 1)],
            Aq::O2aq | Aq::O2g => &[(El::O, 2)],
        }
    }

    /// Net charge of one formula unit, in elementary charges (the species'
    /// standard oxidation states summed: H +1, O -2, alkali +1, alkaline earth
    /// +2, Al +3, Si +4, Ti +4, P +5, Cl -1, C +4 in the carbonates, S -2 in
    /// HS- and +6 in SO4--, Fe +2 or +3 by the name).
    pub const fn charge(self) -> i32 {
        match self {
            Aq::Hplus | Aq::Na | Aq::K => 1,
            Aq::Mg | Aq::Ca | Aq::Fe2 | Aq::Mn2 => 2,
            Aq::Fe3 | Aq::Al3 => 3,
            Aq::OHminus | Aq::HCO3 | Aq::AlOH4 | Aq::HS | Aq::Cl | Aq::H2PO4 => -1,
            Aq::CO3 | Aq::SO4 => -2,
            Aq::H2O | Aq::CO2aq | Aq::H4SiO4 | Aq::TiOH4 | Aq::O2aq | Aq::CO2g | Aq::O2g => 0,
        }
    }
}

/// What a reaction term is.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum Species {
    /// A rock phase: moles in the layer.
    Phase(Phase),
    /// A dissolved or gas species: element moles in the solution vector.
    Aq(Aq),
    /// The layer's glass or melt. Its composition varies, so no table entry
    /// holds one, `balance` cannot count it and `apply` refuses it.
    Glass,
}

/// One balanced reaction: whole coefficients, negative for what is consumed
/// and positive for what is produced.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Reaction {
    pub name: &'static str,
    pub terms: &'static [(Species, i64)],
}

/// Net element moles (indexed by `El as usize`) and net charge of one run of
/// the reaction, products minus reactants. Both are zero for a balanced
/// reaction. A `Species::Glass` term is not counted (it has no fixed formula);
/// see `has_glass`. A sum that leaves `i64` saturates, so it can never read as
/// zero.
pub fn balance(r: &Reaction) -> ([i64; N_EL], i64) {
    let mut el = [0i128; N_EL];
    let mut q = 0i128;
    for &(s, c) in r.terms {
        let c = c as i128;
        match s {
            Species::Phase(p) => {
                for &(e, n) in phase_formula(p) {
                    el[e as usize] += c * n as i128;
                }
                q += c * charge_balance(p) as i128;
            }
            Species::Aq(a) => {
                for &(e, n) in a.formula() {
                    el[e as usize] += c * n as i128;
                }
                q += c * a.charge() as i128;
            }
            Species::Glass => {}
        }
    }
    let sat = |x: i128| i64::try_from(x).unwrap_or(if x > 0 { i64::MAX } else { i64::MIN });
    let mut out = [0i64; N_EL];
    for i in 0..N_EL {
        out[i] = sat(el[i]);
    }
    (out, sat(q))
}

/// Whether the reaction has a glass term (which `balance` cannot count and
/// `apply` refuses).
pub fn has_glass(r: &Reaction) -> bool {
    r.terms.iter().any(|&(s, _)| s == Species::Glass)
}

/// What one `apply` did to the water's charge, beyond the element moles.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct Charge {
    /// Net moles of H+ added to the solution (negative: acid consumed). The
    /// solution vector holds H as an element, so H+ and H2O cannot be told
    /// apart in it; this is where the acid budget is kept.
    pub h_plus: i64,
    /// Net charge added to the solution, in elementary charges per mole. The
    /// phases are uncharged, so it is zero for every balanced reaction.
    pub net: i64,
}

/// Why `apply` refused. Nothing is changed when it does.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum ReactionError {
    /// The reaction has a glass term.
    Glass,
    /// The layer does not hold the moles of a phase the reaction consumes.
    ShortPhase { phase: Phase, have: i64, want: i128 },
    /// The solution does not hold the moles of an element the reaction takes.
    ShortSolution { el: El, have: i64, want: i128 },
    /// A mole count would leave an `i64`; the string says which.
    Overflow(&'static str),
    /// The layer fails its own `check`.
    Layer(LayerError),
}

impl std::fmt::Display for ReactionError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match *self {
            ReactionError::Glass => write!(f, "the reaction has a glass term, which apply does not move"),
            ReactionError::ShortPhase { phase, have, want } => {
                write!(f, "the reaction takes {want} mol {phase:?} from a layer holding {have}")
            }
            ReactionError::ShortSolution { el, have, want } => {
                write!(f, "the reaction takes {want} mol {el:?} from a solution holding {have}")
            }
            ReactionError::Overflow(what) => write!(f, "integer overflow in {what}"),
            ReactionError::Layer(e) => write!(f, "invalid layer: {e}"),
        }
    }
}

impl std::error::Error for ReactionError {}

/// Run `r` `extent` times (a whole number; a negative extent runs it
/// backwards). Each phase term changes the layer's moles of that phase by
/// coefficient x extent; each `Aq` term changes the solution's element moles by
/// coefficient x extent x formula. Gas species count in the same solution
/// vector (the caller's reservoir of the water and air the reaction draws on).
///
/// The layer's own `pore_water` and `solutes` are not touched: the solution is
/// whatever vector the caller passes. Returns the H+ and charge it moved.
///
/// Refuses, changing neither the layer nor the solution, if a phase would go
/// below zero, if a solution element would go below zero, if a count would
/// leave an `i64`, if the layer fails `check`, or if the reaction has a glass
/// term. All of it is checked before anything is written, so the writes cannot
/// fail halfway.
pub fn apply(
    r: &Reaction,
    extent: i64,
    layer: &mut Layer,
    solution: &mut [i64; N_EL],
) -> Result<Charge, ReactionError> {
    layer.check().map_err(ReactionError::Layer)?;
    let ext = extent as i128;
    // Net change per phase (a phase listed twice nets out) and per element.
    let mut dphase: Vec<(Phase, i128)> = Vec::new();
    let mut del = [0i128; N_EL];
    let mut h_plus = 0i128;
    let mut net = 0i128;
    let over = || ReactionError::Overflow("reaction moles");
    for &(s, c) in r.terms {
        // |c x extent| <= 2^126, so this cannot overflow an i128.
        let d = c as i128 * ext;
        match s {
            Species::Glass => return Err(ReactionError::Glass),
            Species::Phase(p) => match dphase.iter_mut().find(|e| e.0 == p) {
                Some(e) => e.1 = e.1.checked_add(d).ok_or_else(over)?,
                None => dphase.push((p, d)),
            },
            Species::Aq(a) => {
                for &(e, n) in a.formula() {
                    let t = d.checked_mul(n as i128).ok_or_else(over)?;
                    del[e as usize] = del[e as usize].checked_add(t).ok_or_else(over)?;
                }
                net = net.checked_add(d.checked_mul(a.charge() as i128).ok_or_else(over)?).ok_or_else(over)?;
                if a == Aq::Hplus {
                    h_plus = h_plus.checked_add(d).ok_or_else(over)?;
                }
            }
        }
    }
    for &(p, d) in &dphase {
        let have = layer.mol_of(p);
        let after = (have as i128).checked_add(d).ok_or_else(over)?;
        if after < 0 {
            return Err(ReactionError::ShortPhase { phase: p, have, want: -d });
        }
        if after > i64::MAX as i128 {
            return Err(ReactionError::Overflow("phase moles"));
        }
    }
    let mut after_sol = *solution;
    for i in 0..N_EL {
        if del[i] == 0 {
            continue;
        }
        let after = (solution[i] as i128).checked_add(del[i]).ok_or_else(over)?;
        if after < 0 {
            return Err(ReactionError::ShortSolution { el: ELS[i], have: solution[i], want: -del[i] });
        }
        after_sol[i] = i64::try_from(after).map_err(|_| ReactionError::Overflow("solution moles"))?;
    }
    let out = Charge {
        h_plus: i64::try_from(h_plus).map_err(|_| ReactionError::Overflow("H+ moles"))?,
        net: i64::try_from(net).map_err(|_| ReactionError::Overflow("net charge"))?,
    };
    // Every check has passed: `take` fails only on a shortfall and `add` only
    // on an i64 overflow, and both were ruled out above for each phase.
    for &(p, d) in &dphase {
        if d > 0 {
            layer.add(p, d as i64).map_err(ReactionError::Layer)?;
        } else if d < 0 {
            layer.take(p, (-d) as i64).map_err(ReactionError::Layer)?;
        }
    }
    *solution = after_sol;
    Ok(out)
}

/// The reaction called `name`, if the table has one.
pub fn by_name(name: &str) -> Option<&'static Reaction> {
    REACTIONS.iter().find(|r| r.name == name)
}

/// The whole table.
pub fn reactions() -> &'static [Reaction] {
    REACTIONS
}

use Species::{Aq as A, Phase as P};

// The table. Each entry's comment line is the equation its terms spell; the
// terms list reactants (negative) first, then products. Every set of
// coefficients was solved from the formulas (see the module doc), and the
// tests sum each one to zero in every element and in charge.
//
// Hand check of one, albite to kaolinite (the `apply` test uses it):
//   2 NaAlSi3O8 + 2 H+ + 9 H2O = Al2Si2O5(OH)4 + 2 Na+ + 4 H4SiO4
//   Na: 2 = 2.  Al: 2 = 2.  Si: 2 x 3 = 6 = 2 + 4.
//   H: 2 + 9 x 2 = 20 = 4 (kaolinite) + 4 x 4 (H4SiO4) = 20.
//   O: 2 x 8 + 9 = 25 = 9 (kaolinite) + 4 x 4 (H4SiO4) = 25.
//   charge: +2 (two H+) = +2 (two Na+).
//
// Judgments of choice, once, for the whole table:
// - Every phase has one congruent dissolution into aqueous species, written
//   in its acid form (Al as Al+++, Fe as Fe++ or Fe+++ by `phase::ferric`,
//   carbon as CO2(aq)). Quartz, opal, the salts and gypsum take up no acid, so
//   their entries have no H+. Pyrite has no acid-only dissolution (its sulphur
//   is at -1 and no acid changes that), so its anoxic entry splits the
//   sulphur into sulphide and sulphate; organic matter has none either, so
//   its entry is oxidation by dissolved O2.
// - Weathering goes to kaolinite (feldspars, micas, illite, smectite) and then
//   to gibbsite, with silicic acid and the base cations leaving in solution.
//   K-feldspar also goes to illite. Smectite's ferric iron (45 of its 53,
//   `phase::ferric`) becomes goethite and its ferrous iron stays dissolved.
//   Ferrous iron that weathers (annite, fayalite, Fe++, pyrite) takes
//   dissolved O2 and ends as goethite, the wet product; fayalite, Fe++ and
//   ilmenite also have a hematite entry, the dry product, for the caller to
//   choose by climate (goethite dehydrates to hematite as its own entry).
// - Carbonic-acid forms (CO2 + H2O with HCO3- as the anion) are given for the
//   carbonates and for forsterite, diopside and the feldspars; every other
//   weathering is written with free H+, and `carbonic acid: first
//   dissociation` supplies the H+.
// - Precipitation entries are the dissolutions run backwards, written out so a
//   caller can name the direction (a reaction is also valid with a negative
//   `extent`).
// - Montmor-Ca and Analcime are LLNL's formulas (llnl.dat 13861, 10057) scaled
//   to whole counts by 200 and 25 (`phase.rs`); their reactions are LLNL's
//   own dissolution times that factor, with SiO2 written as H4SiO4 (SiO2 + 2
//   H2O) and Al as Al+++, as `weather.rs` explains. The eight evaporite salts
//   dissolve to their ions and the water of hydration, as pitzer.dat writes
//   them (lines 243, 267, 303, 320, 340, 350, 356, 404).
#[rustfmt::skip]
static REACTIONS: &[Reaction] = &[
    // forsterite + 4 H+ = 2 Mg++ + H4SiO4
    Reaction {
        name: "forsterite: congruent dissolution",
        terms: &[(P(Phase::Forsterite), -1), (A(Aq::Hplus), -4), (A(Aq::Mg), 2), (A(Aq::H4SiO4), 1)],
    },
    // fayalite + 4 H+ = H4SiO4 + 2 Fe++
    Reaction {
        name: "fayalite: congruent dissolution",
        terms: &[(P(Phase::Fayalite), -1), (A(Aq::Hplus), -4), (A(Aq::H4SiO4), 1), (A(Aq::Fe2), 2)],
    },
    // enstatite + 4 H+ + 2 H2O = 2 Mg++ + 2 H4SiO4
    Reaction {
        name: "enstatite: congruent dissolution",
        terms: &[
            (P(Phase::Enstatite), -1), (A(Aq::Hplus), -4), (A(Aq::H2O), -2), (A(Aq::Mg), 2),
            (A(Aq::H4SiO4), 2),
        ],
    },
    // ferrosilite + 4 H+ + 2 H2O = 2 H4SiO4 + 2 Fe++
    Reaction {
        name: "ferrosilite: congruent dissolution",
        terms: &[
            (P(Phase::Ferrosilite), -1), (A(Aq::Hplus), -4), (A(Aq::H2O), -2), (A(Aq::H4SiO4), 2),
            (A(Aq::Fe2), 2),
        ],
    },
    // diopside + 4 H+ + 2 H2O = Mg++ + 2 H4SiO4 + Ca++
    Reaction {
        name: "diopside: congruent dissolution",
        terms: &[
            (P(Phase::Diopside), -1), (A(Aq::Hplus), -4), (A(Aq::H2O), -2), (A(Aq::Mg), 1),
            (A(Aq::H4SiO4), 2), (A(Aq::Ca), 1),
        ],
    },
    // hedenbergite + 4 H+ + 2 H2O = 2 H4SiO4 + Ca++ + Fe++
    Reaction {
        name: "hedenbergite: congruent dissolution",
        terms: &[
            (P(Phase::Hedenbergite), -1), (A(Aq::Hplus), -4), (A(Aq::H2O), -2), (A(Aq::H4SiO4), 2),
            (A(Aq::Ca), 1), (A(Aq::Fe2), 1),
        ],
    },
    // albite + 4 H+ + 4 H2O = Na+ + Al+++ + 3 H4SiO4
    Reaction {
        name: "albite: congruent dissolution",
        terms: &[
            (P(Phase::Albite), -1), (A(Aq::Hplus), -4), (A(Aq::H2O), -4), (A(Aq::Na), 1), (A(Aq::Al3), 1),
            (A(Aq::H4SiO4), 3),
        ],
    },
    // anorthite + 8 H+ = 2 Al+++ + 2 H4SiO4 + Ca++
    Reaction {
        name: "anorthite: congruent dissolution",
        terms: &[
            (P(Phase::Anorthite), -1), (A(Aq::Hplus), -8), (A(Aq::Al3), 2), (A(Aq::H4SiO4), 2),
            (A(Aq::Ca), 1),
        ],
    },
    // K-feldspar + 4 H+ + 4 H2O = Al+++ + 3 H4SiO4 + K+
    Reaction {
        name: "K-feldspar: congruent dissolution",
        terms: &[
            (P(Phase::KFeldspar), -1), (A(Aq::Hplus), -4), (A(Aq::H2O), -4), (A(Aq::Al3), 1),
            (A(Aq::H4SiO4), 3), (A(Aq::K), 1),
        ],
    },
    // quartz + 2 H2O = H4SiO4
    Reaction {
        name: "quartz: congruent dissolution",
        terms: &[(P(Phase::Quartz), -1), (A(Aq::H2O), -2), (A(Aq::H4SiO4), 1)],
    },
    // opal + 2 H2O = H4SiO4
    Reaction {
        name: "opal: congruent dissolution",
        terms: &[(P(Phase::Opal), -1), (A(Aq::H2O), -2), (A(Aq::H4SiO4), 1)],
    },
    // muscovite + 10 H+ = 3 Al+++ + 3 H4SiO4 + K+
    Reaction {
        name: "muscovite: congruent dissolution",
        terms: &[
            (P(Phase::Muscovite), -1), (A(Aq::Hplus), -10), (A(Aq::Al3), 3), (A(Aq::H4SiO4), 3),
            (A(Aq::K), 1),
        ],
    },
    // phlogopite + 10 H+ = 3 Mg++ + Al+++ + 3 H4SiO4 + K+
    Reaction {
        name: "phlogopite: congruent dissolution",
        terms: &[
            (P(Phase::Phlogopite), -1), (A(Aq::Hplus), -10), (A(Aq::Mg), 3), (A(Aq::Al3), 1),
            (A(Aq::H4SiO4), 3), (A(Aq::K), 1),
        ],
    },
    // annite + 10 H+ = Al+++ + 3 H4SiO4 + K+ + 3 Fe++
    Reaction {
        name: "annite: congruent dissolution",
        terms: &[
            (P(Phase::Annite), -1), (A(Aq::Hplus), -10), (A(Aq::Al3), 1), (A(Aq::H4SiO4), 3), (A(Aq::K), 1),
            (A(Aq::Fe2), 3),
        ],
    },
    // tremolite + 14 H+ + 8 H2O = 5 Mg++ + 8 H4SiO4 + 2 Ca++
    Reaction {
        name: "tremolite: congruent dissolution",
        terms: &[
            (P(Phase::Tremolite), -1), (A(Aq::Hplus), -14), (A(Aq::H2O), -8), (A(Aq::Mg), 5),
            (A(Aq::H4SiO4), 8), (A(Aq::Ca), 2),
        ],
    },
    // magnetite + 8 H+ = 4 H2O + Fe++ + 2 Fe+++
    Reaction {
        name: "magnetite: congruent dissolution",
        terms: &[
            (P(Phase::Magnetite), -1), (A(Aq::Hplus), -8), (A(Aq::H2O), 4), (A(Aq::Fe2), 1), (A(Aq::Fe3), 2),
        ],
    },
    // ilmenite + 2 H+ + H2O = Ti(OH)4 + Fe++
    Reaction {
        name: "ilmenite: congruent dissolution",
        terms: &[
            (P(Phase::Ilmenite), -1), (A(Aq::Hplus), -2), (A(Aq::H2O), -1), (A(Aq::TiOH4), 1),
            (A(Aq::Fe2), 1),
        ],
    },
    // hematite + 6 H+ = 3 H2O + 2 Fe+++
    Reaction {
        name: "hematite: congruent dissolution",
        terms: &[(P(Phase::Hematite), -1), (A(Aq::Hplus), -6), (A(Aq::H2O), 3), (A(Aq::Fe3), 2)],
    },
    // goethite + 3 H+ = 2 H2O + Fe+++
    Reaction {
        name: "goethite: congruent dissolution",
        terms: &[(P(Phase::Goethite), -1), (A(Aq::Hplus), -3), (A(Aq::H2O), 2), (A(Aq::Fe3), 1)],
    },
    // gibbsite + 3 H+ = 3 H2O + Al+++
    Reaction {
        name: "gibbsite: congruent dissolution",
        terms: &[(P(Phase::Gibbsite), -1), (A(Aq::Hplus), -3), (A(Aq::H2O), 3), (A(Aq::Al3), 1)],
    },
    // kaolinite + 6 H+ = H2O + 2 Al+++ + 2 H4SiO4
    Reaction {
        name: "kaolinite: congruent dissolution",
        terms: &[
            (P(Phase::Kaolinite), -1), (A(Aq::Hplus), -6), (A(Aq::H2O), 1), (A(Aq::Al3), 2),
            (A(Aq::H4SiO4), 2),
        ],
    },
    // smectite + 1340 H+ + 660 H2O = 70 Mg++ + 315 Al+++ + 765 H4SiO4 + 4 K+ + 50 Ca++ + 8 Fe++ + 45 Fe+++
    Reaction {
        name: "smectite: congruent dissolution",
        terms: &[
            (P(Phase::Smectite), -1), (A(Aq::Hplus), -1340), (A(Aq::H2O), -660), (A(Aq::Mg), 70),
            (A(Aq::Al3), 315), (A(Aq::H4SiO4), 765), (A(Aq::K), 4), (A(Aq::Ca), 50), (A(Aq::Fe2), 8),
            (A(Aq::Fe3), 45),
        ],
    },
    // illite + 172 H+ + 28 H2O = 53 Al+++ + 67 H4SiO4 + 13 K+
    Reaction {
        name: "illite: congruent dissolution",
        terms: &[
            (P(Phase::Illite), -1), (A(Aq::Hplus), -172), (A(Aq::H2O), -28), (A(Aq::Al3), 53),
            (A(Aq::H4SiO4), 67), (A(Aq::K), 13),
        ],
    },
    // calcite + 2 H+ = H2O + CO2(aq) + Ca++
    Reaction {
        name: "calcite: congruent dissolution",
        terms: &[
            (P(Phase::Calcite), -1), (A(Aq::Hplus), -2), (A(Aq::H2O), 1), (A(Aq::CO2aq), 1), (A(Aq::Ca), 1),
        ],
    },
    // aragonite + 2 H+ = H2O + CO2(aq) + Ca++
    Reaction {
        name: "aragonite: congruent dissolution",
        terms: &[
            (P(Phase::Aragonite), -1), (A(Aq::Hplus), -2), (A(Aq::H2O), 1), (A(Aq::CO2aq), 1),
            (A(Aq::Ca), 1),
        ],
    },
    // dolomite + 4 H+ = 2 H2O + 2 CO2(aq) + Mg++ + Ca++
    Reaction {
        name: "dolomite: congruent dissolution",
        terms: &[
            (P(Phase::Dolomite), -1), (A(Aq::Hplus), -4), (A(Aq::H2O), 2), (A(Aq::CO2aq), 2), (A(Aq::Mg), 1),
            (A(Aq::Ca), 1),
        ],
    },
    // gypsum = 2 H2O + SO4-- + Ca++
    Reaction {
        name: "gypsum: congruent dissolution",
        terms: &[(P(Phase::Gypsum), -1), (A(Aq::H2O), 2), (A(Aq::SO4), 1), (A(Aq::Ca), 1)],
    },
    // anhydrite = SO4-- + Ca++
    Reaction {
        name: "anhydrite: congruent dissolution",
        terms: &[(P(Phase::Anhydrite), -1), (A(Aq::SO4), 1), (A(Aq::Ca), 1)],
    },
    // halite = Na+ + Cl-
    Reaction {
        name: "halite: congruent dissolution",
        terms: &[(P(Phase::Halite), -1), (A(Aq::Na), 1), (A(Aq::Cl), 1)],
    },
    // sylvite = Cl- + K+
    Reaction {
        name: "sylvite: congruent dissolution",
        terms: &[(P(Phase::Sylvite), -1), (A(Aq::Cl), 1), (A(Aq::K), 1)],
    },
    // Montmor-Ca + 1200 H+ + 800 H2O = 33 Ca++ + 66 Mg++ + 334 Al+++ + 800 H4SiO4
    // (llnl.dat 13861 x 200: its 6 H+ and 4 H2O + 4 SiO2 become 1200, and 800 SiO2
    // + 1600 H2O = 800 H4SiO4 leaves 800 H2O taken)
    Reaction {
        name: "montmor-ca: congruent dissolution",
        terms: &[
            (P(Phase::MontmorCa), -1), (A(Aq::Hplus), -1200), (A(Aq::H2O), -800), (A(Aq::Mg), 66),
            (A(Aq::Al3), 334), (A(Aq::H4SiO4), 800), (A(Aq::Ca), 33),
        ],
    },
    // analcime + 96 H+ + 29 H2O = 24 Na+ + 24 Al+++ + 51 H4SiO4
    // (llnl.dat 10057 x 25: 3.84 H+ -> 96, 2.92 H2O -> 73 made, 51 SiO2 + 102 H2O
    // = 51 H4SiO4 leaves 29 H2O taken)
    Reaction {
        name: "analcime: congruent dissolution",
        terms: &[
            (P(Phase::Analcime), -1), (A(Aq::Hplus), -96), (A(Aq::H2O), -29), (A(Aq::Na), 24),
            (A(Aq::Al3), 24), (A(Aq::H4SiO4), 51),
        ],
    },
    // glauberite = 2 Na+ + 2 SO4-- + Ca++
    Reaction {
        name: "glauberite: congruent dissolution",
        terms: &[(P(Phase::Glauberite), -1), (A(Aq::Na), 2), (A(Aq::SO4), 2), (A(Aq::Ca), 1)],
    },
    // polyhalite = 2 H2O + Mg++ + 4 SO4-- + 2 K+ + 2 Ca++
    Reaction {
        name: "polyhalite: congruent dissolution",
        terms: &[
            (P(Phase::Polyhalite), -1), (A(Aq::H2O), 2), (A(Aq::Mg), 1), (A(Aq::SO4), 4), (A(Aq::K), 2),
            (A(Aq::Ca), 2),
        ],
    },
    // epsomite = 7 H2O + Mg++ + SO4--
    Reaction {
        name: "epsomite: congruent dissolution",
        terms: &[(P(Phase::Epsomite), -1), (A(Aq::H2O), 7), (A(Aq::Mg), 1), (A(Aq::SO4), 1)],
    },
    // hexahydrite = 6 H2O + Mg++ + SO4--
    Reaction {
        name: "hexahydrite: congruent dissolution",
        terms: &[(P(Phase::Hexahydrite), -1), (A(Aq::H2O), 6), (A(Aq::Mg), 1), (A(Aq::SO4), 1)],
    },
    // kieserite = H2O + Mg++ + SO4--
    Reaction {
        name: "kieserite: congruent dissolution",
        terms: &[(P(Phase::Kieserite), -1), (A(Aq::H2O), 1), (A(Aq::Mg), 1), (A(Aq::SO4), 1)],
    },
    // carnallite = 6 H2O + Mg++ + 3 Cl- + K+
    Reaction {
        name: "carnallite: congruent dissolution",
        terms: &[
            (P(Phase::Carnallite), -1), (A(Aq::H2O), 6), (A(Aq::Mg), 1), (A(Aq::Cl), 3), (A(Aq::K), 1),
        ],
    },
    // bischofite = 6 H2O + Mg++ + 2 Cl-
    Reaction {
        name: "bischofite: congruent dissolution",
        terms: &[(P(Phase::Bischofite), -1), (A(Aq::H2O), 6), (A(Aq::Mg), 1), (A(Aq::Cl), 2)],
    },
    // kainite = 3 H2O + Mg++ + SO4-- + Cl- + K+
    Reaction {
        name: "kainite: congruent dissolution",
        terms: &[
            (P(Phase::Kainite), -1), (A(Aq::H2O), 3), (A(Aq::Mg), 1), (A(Aq::SO4), 1), (A(Aq::Cl), 1),
            (A(Aq::K), 1),
        ],
    },
    // apatite + 7 H+ = H2O + 3 H2PO4- + 5 Ca++
    Reaction {
        name: "apatite: congruent dissolution",
        terms: &[
            (P(Phase::Apatite), -1), (A(Aq::Hplus), -7), (A(Aq::H2O), 1), (A(Aq::H2PO4), 3), (A(Aq::Ca), 5),
        ],
    },
    // 4 pyrite + 4 H2O = 4 Fe++ + 7 HS- + SO4-- + H+
    Reaction {
        name: "pyrite: anoxic dissolution (S-1 splits to sulphide and sulphate)",
        terms: &[
            (P(Phase::Pyrite), -4), (A(Aq::H2O), -4), (A(Aq::Fe2), 4), (A(Aq::HS), 7), (A(Aq::SO4), 1),
            (A(Aq::Hplus), 1),
        ],
    },
    // pyrrhotite + H+ = Fe++ + HS-  (llnl.dat Pyrrhotite, line 15076, as written)
    Reaction {
        name: "pyrrhotite: congruent dissolution",
        terms: &[(P(Phase::Pyrrhotite), -1), (A(Aq::Hplus), -1), (A(Aq::Fe2), 1), (A(Aq::HS), 1)],
    },
    // organic + O2(aq) = CO2(aq) + H2O
    Reaction {
        name: "organic: oxidation by dissolved O2",
        terms: &[(P(Phase::Organic), -1), (A(Aq::O2aq), -1), (A(Aq::CO2aq), 1), (A(Aq::H2O), 1)],
    },
    // organic + O2(g) = CO2(g) + H2O
    Reaction {
        name: "organic: respiration to the air",
        terms: &[(P(Phase::Organic), -1), (A(Aq::O2g), -1), (A(Aq::CO2g), 1), (A(Aq::H2O), 1)],
    },
    // CO2(g) + H2O = organic + O2(g)
    Reaction {
        name: "organic: photosynthesis from the air",
        terms: &[(A(Aq::CO2g), -1), (A(Aq::H2O), -1), (P(Phase::Organic), 1), (A(Aq::O2g), 1)],
    },
    // 2 organic + SO4-- = HS- + HCO3- + CO2(aq) + H2O
    Reaction {
        name: "organic: sulphate reduction",
        terms: &[
            (P(Phase::Organic), -2), (A(Aq::SO4), -1), (A(Aq::HS), 1), (A(Aq::HCO3), 1), (A(Aq::CO2aq), 1),
            (A(Aq::H2O), 1),
        ],
    },
    // gibbsite + H2O = Al(OH)4- + H+
    Reaction {
        name: "gibbsite: dissolution in base",
        terms: &[(P(Phase::Gibbsite), -1), (A(Aq::H2O), -1), (A(Aq::AlOH4), 1), (A(Aq::Hplus), 1)],
    },
    // kaolinite + 7 H2O = 2 Al(OH)4- + 2 H4SiO4 + 2 H+
    Reaction {
        name: "kaolinite: dissolution in base",
        terms: &[
            (P(Phase::Kaolinite), -1), (A(Aq::H2O), -7), (A(Aq::AlOH4), 2), (A(Aq::H4SiO4), 2),
            (A(Aq::Hplus), 2),
        ],
    },
    // albite + 8 H2O = Na+ + Al(OH)4- + 3 H4SiO4
    Reaction {
        name: "albite: dissolution in base",
        terms: &[
            (P(Phase::Albite), -1), (A(Aq::H2O), -8), (A(Aq::Na), 1), (A(Aq::AlOH4), 1), (A(Aq::H4SiO4), 3),
        ],
    },
    // K-feldspar + 8 H2O = K+ + Al(OH)4- + 3 H4SiO4
    Reaction {
        name: "k-feldspar: dissolution in base",
        terms: &[
            (P(Phase::KFeldspar), -1), (A(Aq::H2O), -8), (A(Aq::K), 1), (A(Aq::AlOH4), 1),
            (A(Aq::H4SiO4), 3),
        ],
    },
    // anorthite + 8 H2O = Ca++ + 2 Al(OH)4- + 2 H4SiO4
    Reaction {
        name: "anorthite: dissolution in base",
        terms: &[
            (P(Phase::Anorthite), -1), (A(Aq::H2O), -8), (A(Aq::Ca), 1), (A(Aq::AlOH4), 2),
            (A(Aq::H4SiO4), 2),
        ],
    },
    // 2 albite + 2 H+ + 9 H2O = kaolinite + 2 Na+ + 4 H4SiO4
    Reaction {
        name: "albite to kaolinite: weathering",
        terms: &[
            (P(Phase::Albite), -2), (A(Aq::Hplus), -2), (A(Aq::H2O), -9), (P(Phase::Kaolinite), 1),
            (A(Aq::Na), 2), (A(Aq::H4SiO4), 4),
        ],
    },
    // anorthite + 2 H+ + H2O = kaolinite + Ca++
    Reaction {
        name: "anorthite to kaolinite: weathering",
        terms: &[
            (P(Phase::Anorthite), -1), (A(Aq::Hplus), -2), (A(Aq::H2O), -1), (P(Phase::Kaolinite), 1),
            (A(Aq::Ca), 1),
        ],
    },
    // 2 K-feldspar + 2 H+ + 9 H2O = kaolinite + 2 K+ + 4 H4SiO4
    Reaction {
        name: "k-feldspar to kaolinite: weathering",
        terms: &[
            (P(Phase::KFeldspar), -2), (A(Aq::Hplus), -2), (A(Aq::H2O), -9), (P(Phase::Kaolinite), 1),
            (A(Aq::K), 2), (A(Aq::H4SiO4), 4),
        ],
    },
    // 53 K-feldspar + 40 H+ + 184 H2O = illite + 40 K+ + 92 H4SiO4
    Reaction {
        name: "k-feldspar to illite: weathering",
        terms: &[
            (P(Phase::KFeldspar), -53), (A(Aq::Hplus), -40), (A(Aq::H2O), -184), (P(Phase::Illite), 1),
            (A(Aq::K), 40), (A(Aq::H4SiO4), 92),
        ],
    },
    // 2 muscovite + 2 H+ + 3 H2O = 3 kaolinite + 2 K+
    Reaction {
        name: "muscovite to kaolinite: weathering",
        terms: &[
            (P(Phase::Muscovite), -2), (A(Aq::Hplus), -2), (A(Aq::H2O), -3), (P(Phase::Kaolinite), 3),
            (A(Aq::K), 2),
        ],
    },
    // 2 phlogopite + 14 H+ + H2O = kaolinite + 2 K+ + 6 Mg++ + 4 H4SiO4
    Reaction {
        name: "phlogopite to kaolinite: weathering",
        terms: &[
            (P(Phase::Phlogopite), -2), (A(Aq::Hplus), -14), (A(Aq::H2O), -1), (P(Phase::Kaolinite), 1),
            (A(Aq::K), 2), (A(Aq::Mg), 6), (A(Aq::H4SiO4), 4),
        ],
    },
    // 4 annite + 3 O2(aq) + 4 H+ + 20 H2O = 2 kaolinite + 12 goethite + 4 K+ + 8 H4SiO4
    Reaction {
        name: "annite to kaolinite and goethite: oxidising weathering",
        terms: &[
            (P(Phase::Annite), -4), (A(Aq::O2aq), -3), (A(Aq::Hplus), -4), (A(Aq::H2O), -20),
            (P(Phase::Kaolinite), 2), (P(Phase::Goethite), 12), (A(Aq::K), 4), (A(Aq::H4SiO4), 8),
        ],
    },
    // 2 illite + 26 H+ + 109 H2O = 53 kaolinite + 26 K+ + 28 H4SiO4
    Reaction {
        name: "illite to kaolinite: weathering",
        terms: &[
            (P(Phase::Illite), -2), (A(Aq::Hplus), -26), (A(Aq::H2O), -109), (P(Phase::Kaolinite), 53),
            (A(Aq::K), 26), (A(Aq::H4SiO4), 28),
        ],
    },
    // 2 smectite + 520 H+ + 1815 H2O = 315 kaolinite + 90 goethite + 16 Fe++ + 8 K+ + 100 Ca++ + 140 Mg++ + 900 H4SiO4
    Reaction {
        name: "smectite to kaolinite: weathering (ferric iron to goethite, ferrous iron stays dissolved)",
        terms: &[
            (P(Phase::Smectite), -2), (A(Aq::Hplus), -520), (A(Aq::H2O), -1815), (P(Phase::Kaolinite), 315),
            (P(Phase::Goethite), 90), (A(Aq::Fe2), 16), (A(Aq::K), 8), (A(Aq::Ca), 100), (A(Aq::Mg), 140),
            (A(Aq::H4SiO4), 900),
        ],
    },
    // kaolinite + 5 H2O = 2 gibbsite + 2 H4SiO4
    Reaction {
        name: "kaolinite to gibbsite: desilication",
        terms: &[(P(Phase::Kaolinite), -1), (A(Aq::H2O), -5), (P(Phase::Gibbsite), 2), (A(Aq::H4SiO4), 2)],
    },
    // 2 gibbsite + 2 H4SiO4 = kaolinite + 5 H2O
    Reaction {
        name: "gibbsite and silica to kaolinite: resilication",
        terms: &[(P(Phase::Gibbsite), -2), (A(Aq::H4SiO4), -2), (P(Phase::Kaolinite), 1), (A(Aq::H2O), 5)],
    },
    // forsterite + 4 CO2(aq) + 4 H2O = 2 Mg++ + 4 HCO3- + H4SiO4
    Reaction {
        name: "forsterite: weathering by carbonic acid",
        terms: &[
            (P(Phase::Forsterite), -1), (A(Aq::CO2aq), -4), (A(Aq::H2O), -4), (A(Aq::Mg), 2),
            (A(Aq::HCO3), 4), (A(Aq::H4SiO4), 1),
        ],
    },
    // 2 fayalite + O2(aq) + 6 H2O = 4 goethite + 2 H4SiO4
    Reaction {
        name: "fayalite to goethite: oxidising weathering",
        terms: &[
            (P(Phase::Fayalite), -2), (A(Aq::O2aq), -1), (A(Aq::H2O), -6), (P(Phase::Goethite), 4),
            (A(Aq::H4SiO4), 2),
        ],
    },
    // 2 fayalite + O2(aq) + 4 H2O = 2 hematite + 2 H4SiO4
    Reaction {
        name: "fayalite to hematite: oxidising weathering",
        terms: &[
            (P(Phase::Fayalite), -2), (A(Aq::O2aq), -1), (A(Aq::H2O), -4), (P(Phase::Hematite), 2),
            (A(Aq::H4SiO4), 2),
        ],
    },
    // diopside + 4 CO2(aq) + 6 H2O = Ca++ + Mg++ + 4 HCO3- + 2 H4SiO4
    Reaction {
        name: "diopside: weathering by carbonic acid",
        terms: &[
            (P(Phase::Diopside), -1), (A(Aq::CO2aq), -4), (A(Aq::H2O), -6), (A(Aq::Ca), 1), (A(Aq::Mg), 1),
            (A(Aq::HCO3), 4), (A(Aq::H4SiO4), 2),
        ],
    },
    // 2 albite + 2 CO2(aq) + 11 H2O = kaolinite + 2 Na+ + 2 HCO3- + 4 H4SiO4
    Reaction {
        name: "albite to kaolinite: weathering by carbonic acid",
        terms: &[
            (P(Phase::Albite), -2), (A(Aq::CO2aq), -2), (A(Aq::H2O), -11), (P(Phase::Kaolinite), 1),
            (A(Aq::Na), 2), (A(Aq::HCO3), 2), (A(Aq::H4SiO4), 4),
        ],
    },
    // anorthite + 2 CO2(aq) + 3 H2O = kaolinite + Ca++ + 2 HCO3-
    Reaction {
        name: "anorthite to kaolinite: weathering by carbonic acid",
        terms: &[
            (P(Phase::Anorthite), -1), (A(Aq::CO2aq), -2), (A(Aq::H2O), -3), (P(Phase::Kaolinite), 1),
            (A(Aq::Ca), 1), (A(Aq::HCO3), 2),
        ],
    },
    // 2 K-feldspar + 2 CO2(aq) + 11 H2O = kaolinite + 2 K+ + 2 HCO3- + 4 H4SiO4
    Reaction {
        name: "k-feldspar to kaolinite: weathering by carbonic acid",
        terms: &[
            (P(Phase::KFeldspar), -2), (A(Aq::CO2aq), -2), (A(Aq::H2O), -11), (P(Phase::Kaolinite), 1),
            (A(Aq::K), 2), (A(Aq::HCO3), 2), (A(Aq::H4SiO4), 4),
        ],
    },
    // 2 nepheline + 2 CO2(aq) + 3 H2O = kaolinite + 2 Na+ + 2 HCO3-
    // (the Al and all the Si of the feldspathoid stay as the kaolinite the feldspars leave: NaAlSiO4 has the Si : Al of kaolinite's 1 : 1, so no
    // silicic acid leaves; the same product choice as the feldspars', marked `judgment:` for the whole table above)
    Reaction {
        name: "nepheline to kaolinite: weathering by carbonic acid",
        terms: &[
            (P(Phase::Nepheline), -2), (A(Aq::CO2aq), -2), (A(Aq::H2O), -3), (P(Phase::Kaolinite), 1),
            (A(Aq::Na), 2), (A(Aq::HCO3), 2),
        ],
    },
    // calcite + CO2(aq) + H2O = Ca++ + 2 HCO3-
    Reaction {
        name: "calcite: dissolution by carbonic acid",
        terms: &[
            (P(Phase::Calcite), -1), (A(Aq::CO2aq), -1), (A(Aq::H2O), -1), (A(Aq::Ca), 1), (A(Aq::HCO3), 2),
        ],
    },
    // aragonite + CO2(aq) + H2O = Ca++ + 2 HCO3-
    Reaction {
        name: "aragonite: dissolution by carbonic acid",
        terms: &[
            (P(Phase::Aragonite), -1), (A(Aq::CO2aq), -1), (A(Aq::H2O), -1), (A(Aq::Ca), 1),
            (A(Aq::HCO3), 2),
        ],
    },
    // dolomite + 2 CO2(aq) + 2 H2O = Ca++ + Mg++ + 4 HCO3-
    Reaction {
        name: "dolomite: dissolution by carbonic acid",
        terms: &[
            (P(Phase::Dolomite), -1), (A(Aq::CO2aq), -2), (A(Aq::H2O), -2), (A(Aq::Ca), 1), (A(Aq::Mg), 1),
            (A(Aq::HCO3), 4),
        ],
    },
    // 2 pyrite + 7 O2(aq) + 2 H2O = 2 Fe++ + 4 SO4-- + 4 H+
    Reaction {
        name: "pyrite to ferrous iron: oxidation",
        terms: &[
            (P(Phase::Pyrite), -2), (A(Aq::O2aq), -7), (A(Aq::H2O), -2), (A(Aq::Fe2), 2), (A(Aq::SO4), 4),
            (A(Aq::Hplus), 4),
        ],
    },
    // 4 pyrite + 15 O2(aq) + 2 H2O = 4 Fe+++ + 8 SO4-- + 4 H+
    Reaction {
        name: "pyrite to ferric iron: oxidation",
        terms: &[
            (P(Phase::Pyrite), -4), (A(Aq::O2aq), -15), (A(Aq::H2O), -2), (A(Aq::Fe3), 4), (A(Aq::SO4), 8),
            (A(Aq::Hplus), 4),
        ],
    },
    // 4 pyrite + 15 O2(aq) + 10 H2O = 4 goethite + 8 SO4-- + 16 H+
    Reaction {
        name: "pyrite to goethite: oxidation",
        terms: &[
            (P(Phase::Pyrite), -4), (A(Aq::O2aq), -15), (A(Aq::H2O), -10), (P(Phase::Goethite), 4),
            (A(Aq::SO4), 8), (A(Aq::Hplus), 16),
        ],
    },
    // pyrite + 14 Fe+++ + 8 H2O = 15 Fe++ + 2 SO4-- + 16 H+
    Reaction {
        name: "pyrite: oxidation by ferric iron",
        terms: &[
            (P(Phase::Pyrite), -1), (A(Aq::Fe3), -14), (A(Aq::H2O), -8), (A(Aq::Fe2), 15), (A(Aq::SO4), 2),
            (A(Aq::Hplus), 16),
        ],
    },
    // 4 Fe++ + O2(aq) + 6 H2O = 4 goethite + 8 H+
    Reaction {
        name: "ferrous iron to goethite: oxidation",
        terms: &[
            (A(Aq::Fe2), -4), (A(Aq::O2aq), -1), (A(Aq::H2O), -6), (P(Phase::Goethite), 4),
            (A(Aq::Hplus), 8),
        ],
    },
    // 4 Fe++ + O2(aq) + 4 H2O = 2 hematite + 8 H+
    Reaction {
        name: "ferrous iron to hematite: oxidation",
        terms: &[
            (A(Aq::Fe2), -4), (A(Aq::O2aq), -1), (A(Aq::H2O), -4), (P(Phase::Hematite), 2),
            (A(Aq::Hplus), 8),
        ],
    },
    // 4 magnetite + O2(aq) = 6 hematite
    Reaction {
        name: "magnetite to hematite: oxidation",
        terms: &[(P(Phase::Magnetite), -4), (A(Aq::O2aq), -1), (P(Phase::Hematite), 6)],
    },
    // 2 goethite = hematite + H2O
    Reaction {
        name: "goethite to hematite: dehydration",
        terms: &[(P(Phase::Goethite), -2), (P(Phase::Hematite), 1), (A(Aq::H2O), 1)],
    },
    // 4 ilmenite + O2(aq) + 8 H2O = 2 hematite + 4 Ti(OH)4
    Reaction {
        name: "ilmenite to hematite and titanium hydroxide: oxidising weathering",
        terms: &[
            (P(Phase::Ilmenite), -4), (A(Aq::O2aq), -1), (A(Aq::H2O), -8), (P(Phase::Hematite), 2),
            (A(Aq::TiOH4), 4),
        ],
    },
    // CO2(g) = CO2(aq)
    Reaction {
        name: "CO2 gas dissolves in water",
        terms: &[(A(Aq::CO2g), -1), (A(Aq::CO2aq), 1)],
    },
    // O2(g) = O2(aq)
    Reaction {
        name: "O2 gas dissolves in water",
        terms: &[(A(Aq::O2g), -1), (A(Aq::O2aq), 1)],
    },
    // CO2(aq) + H2O = H+ + HCO3-
    Reaction {
        name: "carbonic acid: first dissociation",
        terms: &[(A(Aq::CO2aq), -1), (A(Aq::H2O), -1), (A(Aq::Hplus), 1), (A(Aq::HCO3), 1)],
    },
    // HCO3- = H+ + CO3--
    Reaction {
        name: "carbonic acid: second dissociation",
        terms: &[(A(Aq::HCO3), -1), (A(Aq::Hplus), 1), (A(Aq::CO3), 1)],
    },
    // H2O = H+ + OH-
    Reaction {
        name: "water: dissociation",
        terms: &[(A(Aq::H2O), -1), (A(Aq::Hplus), 1), (A(Aq::OHminus), 1)],
    },
    // Al+++ + 4 H2O = Al(OH)4- + 4 H+
    Reaction {
        name: "aluminium: hydrolysis to aluminate",
        terms: &[(A(Aq::Al3), -1), (A(Aq::H2O), -4), (A(Aq::AlOH4), 1), (A(Aq::Hplus), 4)],
    },
    // Ca++ + 2 HCO3- = calcite + CO2(aq) + H2O
    Reaction {
        name: "calcite: precipitation from sea ions",
        terms: &[
            (A(Aq::Ca), -1), (A(Aq::HCO3), -2), (P(Phase::Calcite), 1), (A(Aq::CO2aq), 1), (A(Aq::H2O), 1),
        ],
    },
    // Ca++ + 2 HCO3- = aragonite + CO2(aq) + H2O
    Reaction {
        name: "aragonite: precipitation from sea ions",
        terms: &[
            (A(Aq::Ca), -1), (A(Aq::HCO3), -2), (P(Phase::Aragonite), 1), (A(Aq::CO2aq), 1), (A(Aq::H2O), 1),
        ],
    },
    // Ca++ + Mg++ + 4 HCO3- = dolomite + 2 CO2(aq) + 2 H2O
    Reaction {
        name: "dolomite: precipitation from sea ions",
        terms: &[
            (A(Aq::Ca), -1), (A(Aq::Mg), -1), (A(Aq::HCO3), -4), (P(Phase::Dolomite), 1), (A(Aq::CO2aq), 2),
            (A(Aq::H2O), 2),
        ],
    },
    // Ca++ + CO3-- = calcite
    Reaction {
        name: "calcite: precipitation from carbonate ion",
        terms: &[(A(Aq::Ca), -1), (A(Aq::CO3), -1), (P(Phase::Calcite), 1)],
    },
    // Ca++ + CO3-- = aragonite
    Reaction {
        name: "aragonite: precipitation from carbonate ion",
        terms: &[(A(Aq::Ca), -1), (A(Aq::CO3), -1), (P(Phase::Aragonite), 1)],
    },
    // Ca++ + Mg++ + 2 CO3-- = dolomite
    Reaction {
        name: "dolomite: precipitation from carbonate ion",
        terms: &[(A(Aq::Ca), -1), (A(Aq::Mg), -1), (A(Aq::CO3), -2), (P(Phase::Dolomite), 1)],
    },
    // 2 H2O + SO4-- + Ca++ = gypsum
    Reaction {
        name: "gypsum: precipitation from sea ions",
        terms: &[(A(Aq::H2O), -2), (A(Aq::SO4), -1), (A(Aq::Ca), -1), (P(Phase::Gypsum), 1)],
    },
    // SO4-- + Ca++ = anhydrite
    Reaction {
        name: "anhydrite: precipitation from sea ions",
        terms: &[(A(Aq::SO4), -1), (A(Aq::Ca), -1), (P(Phase::Anhydrite), 1)],
    },
    // Na+ + Cl- = halite
    Reaction {
        name: "halite: precipitation from sea ions",
        terms: &[(A(Aq::Na), -1), (A(Aq::Cl), -1), (P(Phase::Halite), 1)],
    },
    // Cl- + K+ = sylvite
    Reaction {
        name: "sylvite: precipitation from sea ions",
        terms: &[(A(Aq::Cl), -1), (A(Aq::K), -1), (P(Phase::Sylvite), 1)],
    },
    // 33 Ca++ + 66 Mg++ + 334 Al+++ + 800 H4SiO4 = Montmor-Ca + 1200 H+ + 800 H2O
    Reaction {
        name: "montmor-ca: precipitation from aqueous ions",
        terms: &[
            (A(Aq::Ca), -33), (A(Aq::Mg), -66), (A(Aq::Al3), -334), (A(Aq::H4SiO4), -800),
            (P(Phase::MontmorCa), 1), (A(Aq::Hplus), 1200), (A(Aq::H2O), 800),
        ],
    },
    // 24 Na+ + 24 Al+++ + 51 H4SiO4 = analcime + 96 H+ + 29 H2O
    Reaction {
        name: "analcime: precipitation from aqueous ions",
        terms: &[
            (A(Aq::Na), -24), (A(Aq::Al3), -24), (A(Aq::H4SiO4), -51), (P(Phase::Analcime), 1),
            (A(Aq::Hplus), 96), (A(Aq::H2O), 29),
        ],
    },
    // 2 Na+ + 2 SO4-- + Ca++ = glauberite
    Reaction {
        name: "glauberite: precipitation from sea ions",
        terms: &[(A(Aq::Na), -2), (A(Aq::SO4), -2), (A(Aq::Ca), -1), (P(Phase::Glauberite), 1)],
    },
    // 2 K+ + Mg++ + 2 Ca++ + 4 SO4-- + 2 H2O = polyhalite
    Reaction {
        name: "polyhalite: precipitation from sea ions",
        terms: &[
            (A(Aq::K), -2), (A(Aq::Mg), -1), (A(Aq::Ca), -2), (A(Aq::SO4), -4), (A(Aq::H2O), -2),
            (P(Phase::Polyhalite), 1),
        ],
    },
    // Mg++ + SO4-- + 7 H2O = epsomite
    Reaction {
        name: "epsomite: precipitation from sea ions",
        terms: &[(A(Aq::Mg), -1), (A(Aq::SO4), -1), (A(Aq::H2O), -7), (P(Phase::Epsomite), 1)],
    },
    // Mg++ + SO4-- + 6 H2O = hexahydrite
    Reaction {
        name: "hexahydrite: precipitation from sea ions",
        terms: &[(A(Aq::Mg), -1), (A(Aq::SO4), -1), (A(Aq::H2O), -6), (P(Phase::Hexahydrite), 1)],
    },
    // Mg++ + SO4-- + H2O = kieserite
    Reaction {
        name: "kieserite: precipitation from sea ions",
        terms: &[(A(Aq::Mg), -1), (A(Aq::SO4), -1), (A(Aq::H2O), -1), (P(Phase::Kieserite), 1)],
    },
    // K+ + Mg++ + 3 Cl- + 6 H2O = carnallite
    Reaction {
        name: "carnallite: precipitation from sea ions",
        terms: &[
            (A(Aq::K), -1), (A(Aq::Mg), -1), (A(Aq::Cl), -3), (A(Aq::H2O), -6), (P(Phase::Carnallite), 1),
        ],
    },
    // Mg++ + 2 Cl- + 6 H2O = bischofite
    Reaction {
        name: "bischofite: precipitation from sea ions",
        terms: &[(A(Aq::Mg), -1), (A(Aq::Cl), -2), (A(Aq::H2O), -6), (P(Phase::Bischofite), 1)],
    },
    // K+ + Mg++ + SO4-- + Cl- + 3 H2O = kainite
    Reaction {
        name: "kainite: precipitation from sea ions",
        terms: &[
            (A(Aq::K), -1), (A(Aq::Mg), -1), (A(Aq::SO4), -1), (A(Aq::Cl), -1), (A(Aq::H2O), -3),
            (P(Phase::Kainite), 1),
        ],
    },
    // Fe++ + HS- = pyrrhotite + H+
    Reaction {
        name: "pyrrhotite: precipitation from ferrous iron and hydrosulphide",
        terms: &[(A(Aq::Fe2), -1), (A(Aq::HS), -1), (P(Phase::Pyrrhotite), 1), (A(Aq::Hplus), 1)],
    },
    // H4SiO4 = quartz + 2 H2O
    Reaction {
        name: "quartz: precipitation from silicic acid",
        terms: &[(A(Aq::H4SiO4), -1), (P(Phase::Quartz), 1), (A(Aq::H2O), 2)],
    },
    // H4SiO4 = opal + 2 H2O
    Reaction {
        name: "opal: precipitation from silicic acid",
        terms: &[(A(Aq::H4SiO4), -1), (P(Phase::Opal), 1), (A(Aq::H2O), 2)],
    },    // The metamorphic end-members of `thermo.rs` (phases 45 onward, ds62
    // formulas): the one congruent dissolution each phase has, in the same
    // acid form as the entries above (Al as Al+++, Fe as Fe++ or Fe+++ by
    // `phase::ferric`, carbon as CO2(aq), Ti as Ti(OH)4, silicon as H4SiO4).
    // The coefficients were solved from the formulas by the same rule: the
    // charge the cations carry is the H+ taken up, the oxygen the water.
    // pyrope + 12 H+ = 3 Mg++ + 2 Al+++ + 3 H4SiO4
    Reaction {
        name: "pyrope: congruent dissolution",
        terms: &[
            (P(Phase::Pyrope), -1), (A(Aq::Hplus), -12), (A(Aq::Mg), 3), (A(Aq::Al3), 2),
            (A(Aq::H4SiO4), 3),
        ],
    },
    // almandine + 12 H+ = 2 Al+++ + 3 H4SiO4 + 3 Fe++
    Reaction {
        name: "almandine: congruent dissolution",
        terms: &[
            (P(Phase::Almandine), -1), (A(Aq::Hplus), -12), (A(Aq::Al3), 2), (A(Aq::H4SiO4), 3),
            (A(Aq::Fe2), 3),
        ],
    },
    // grossular + 12 H+ = 2 Al+++ + 3 H4SiO4 + 3 Ca++
    Reaction {
        name: "grossular: congruent dissolution",
        terms: &[
            (P(Phase::Grossular), -1), (A(Aq::Hplus), -12), (A(Aq::Al3), 2), (A(Aq::H4SiO4), 3),
            (A(Aq::Ca), 3),
        ],
    },
    // andradite + 12 H+ = 3 H4SiO4 + 3 Ca++ + 2 Fe+++
    Reaction {
        name: "andradite: congruent dissolution",
        terms: &[
            (P(Phase::Andradite), -1), (A(Aq::Hplus), -12), (A(Aq::H4SiO4), 3), (A(Aq::Ca), 3),
            (A(Aq::Fe3), 2),
        ],
    },
    // andalusite + 6 H+ = H2O + 2 Al+++ + H4SiO4
    Reaction {
        name: "andalusite: congruent dissolution",
        terms: &[
            (P(Phase::Andalusite), -1), (A(Aq::Hplus), -6), (A(Aq::H2O), 1), (A(Aq::Al3), 2),
            (A(Aq::H4SiO4), 1),
        ],
    },
    // kyanite + 6 H+ = H2O + 2 Al+++ + H4SiO4
    Reaction {
        name: "kyanite: congruent dissolution",
        terms: &[
            (P(Phase::Kyanite), -1), (A(Aq::Hplus), -6), (A(Aq::H2O), 1), (A(Aq::Al3), 2),
            (A(Aq::H4SiO4), 1),
        ],
    },
    // sillimanite + 6 H+ = H2O + 2 Al+++ + H4SiO4
    Reaction {
        name: "sillimanite: congruent dissolution",
        terms: &[
            (P(Phase::Sillimanite), -1), (A(Aq::Hplus), -6), (A(Aq::H2O), 1), (A(Aq::Al3), 2),
            (A(Aq::H4SiO4), 1),
        ],
    },
    // zoisite + 13 H+ = H2O + 3 Al+++ + 3 H4SiO4 + 2 Ca++
    Reaction {
        name: "zoisite: congruent dissolution",
        terms: &[
            (P(Phase::Zoisite), -1), (A(Aq::Hplus), -13), (A(Aq::H2O), 1), (A(Aq::Al3), 3),
            (A(Aq::H4SiO4), 3), (A(Aq::Ca), 2),
        ],
    },
    // clinozoisite + 13 H+ = H2O + 3 Al+++ + 3 H4SiO4 + 2 Ca++
    Reaction {
        name: "clinozoisite: congruent dissolution",
        terms: &[
            (P(Phase::Clinozoisite), -1), (A(Aq::Hplus), -13), (A(Aq::H2O), 1), (A(Aq::Al3), 3),
            (A(Aq::H4SiO4), 3), (A(Aq::Ca), 2),
        ],
    },
    // epidote + 13 H+ = H2O + 2 Al+++ + 3 H4SiO4 + 2 Ca++ + Fe+++
    Reaction {
        name: "epidote: congruent dissolution",
        terms: &[
            (P(Phase::Epidote), -1), (A(Aq::Hplus), -13), (A(Aq::H2O), 1), (A(Aq::Al3), 2),
            (A(Aq::H4SiO4), 3), (A(Aq::Ca), 2), (A(Aq::Fe3), 1),
        ],
    },
    // fe-epidote + 13 H+ = H2O + Al+++ + 3 H4SiO4 + 2 Ca++ + 2 Fe+++
    Reaction {
        name: "fe-epidote: congruent dissolution",
        terms: &[
            (P(Phase::FerricEpidote), -1), (A(Aq::Hplus), -13), (A(Aq::H2O), 1), (A(Aq::Al3), 1),
            (A(Aq::H4SiO4), 3), (A(Aq::Ca), 2), (A(Aq::Fe3), 2),
        ],
    },
    // lawsonite + 8 H+ = 2 H2O + 2 Al+++ + 2 H4SiO4 + Ca++
    Reaction {
        name: "lawsonite: congruent dissolution",
        terms: &[
            (P(Phase::Lawsonite), -1), (A(Aq::Hplus), -8), (A(Aq::H2O), 2), (A(Aq::Al3), 2),
            (A(Aq::H4SiO4), 2), (A(Aq::Ca), 1),
        ],
    },
    // prehnite + 10 H+ = 2 Al+++ + 3 H4SiO4 + 2 Ca++
    Reaction {
        name: "prehnite: congruent dissolution",
        terms: &[
            (P(Phase::Prehnite), -1), (A(Aq::Hplus), -10), (A(Aq::Al3), 2), (A(Aq::H4SiO4), 3),
            (A(Aq::Ca), 2),
        ],
    },
    // fe-prehnite + 10 H+ = Al+++ + 3 H4SiO4 + 2 Ca++ + Fe+++
    Reaction {
        name: "fe-prehnite: congruent dissolution",
        terms: &[
            (P(Phase::FerricPrehnite), -1), (A(Aq::Hplus), -10), (A(Aq::Al3), 1), (A(Aq::H4SiO4), 3),
            (A(Aq::Ca), 2), (A(Aq::Fe3), 1),
        ],
    },
    // pumpellyite + 25 H+ = 4 H2O + Mg++ + 5 Al+++ + 6 H4SiO4 + 4 Ca++
    Reaction {
        name: "pumpellyite: congruent dissolution",
        terms: &[
            (P(Phase::Pumpellyite), -1), (A(Aq::Hplus), -25), (A(Aq::H2O), 4), (A(Aq::Mg), 1),
            (A(Aq::Al3), 5), (A(Aq::H4SiO4), 6), (A(Aq::Ca), 4),
        ],
    },
    // fe-pumpellyite + 25 H+ = 4 H2O + 5 Al+++ + 6 H4SiO4 + 4 Ca++ + Fe++
    Reaction {
        name: "fe-pumpellyite: congruent dissolution",
        terms: &[
            (P(Phase::FePumpellyite), -1), (A(Aq::Hplus), -25), (A(Aq::H2O), 4), (A(Aq::Al3), 5),
            (A(Aq::H4SiO4), 6), (A(Aq::Ca), 4), (A(Aq::Fe2), 1),
        ],
    },
    // jadeite + 4 H+ + 2 H2O = Na+ + Al+++ + 2 H4SiO4
    Reaction {
        name: "jadeite: congruent dissolution",
        terms: &[
            (P(Phase::Jadeite), -1), (A(Aq::Hplus), -4), (A(Aq::H2O), -2), (A(Aq::Na), 1), (A(Aq::Al3), 1),
            (A(Aq::H4SiO4), 2),
        ],
    },
    // acmite + 4 H+ + 2 H2O = Na+ + 2 H4SiO4 + Fe+++
    Reaction {
        name: "acmite: congruent dissolution",
        terms: &[
            (P(Phase::Acmite), -1), (A(Aq::Hplus), -4), (A(Aq::H2O), -2), (A(Aq::Na), 1),
            (A(Aq::H4SiO4), 2), (A(Aq::Fe3), 1),
        ],
    },
    // wollastonite + 2 H+ + H2O = H4SiO4 + Ca++
    Reaction {
        name: "wollastonite: congruent dissolution",
        terms: &[
            (P(Phase::Wollastonite), -1), (A(Aq::Hplus), -2), (A(Aq::H2O), -1), (A(Aq::H4SiO4), 1),
            (A(Aq::Ca), 1),
        ],
    },
    // ca-tschermak + 8 H+ = 2 H2O + 2 Al+++ + H4SiO4 + Ca++
    Reaction {
        name: "ca-tschermak: congruent dissolution",
        terms: &[
            (P(Phase::CaTschermak), -1), (A(Aq::Hplus), -8), (A(Aq::H2O), 2), (A(Aq::Al3), 2),
            (A(Aq::H4SiO4), 1), (A(Aq::Ca), 1),
        ],
    },
    // glaucophane + 14 H+ + 8 H2O = 2 Na+ + 3 Mg++ + 2 Al+++ + 8 H4SiO4
    Reaction {
        name: "glaucophane: congruent dissolution",
        terms: &[
            (P(Phase::Glaucophane), -1), (A(Aq::Hplus), -14), (A(Aq::H2O), -8), (A(Aq::Na), 2),
            (A(Aq::Mg), 3), (A(Aq::Al3), 2), (A(Aq::H4SiO4), 8),
        ],
    },
    // ferro-glaucophane + 14 H+ + 8 H2O = 2 Na+ + 2 Al+++ + 8 H4SiO4 + 3 Fe++
    Reaction {
        name: "ferro-glaucophane: congruent dissolution",
        terms: &[
            (P(Phase::FerroGlaucophane), -1), (A(Aq::Hplus), -14), (A(Aq::H2O), -8), (A(Aq::Na), 2),
            (A(Aq::Al3), 2), (A(Aq::H4SiO4), 8), (A(Aq::Fe2), 3),
        ],
    },
    // pargasite + 22 H+ = Na+ + 4 Mg++ + 3 Al+++ + 6 H4SiO4 + 2 Ca++
    Reaction {
        name: "pargasite: congruent dissolution",
        terms: &[
            (P(Phase::Pargasite), -1), (A(Aq::Hplus), -22), (A(Aq::Na), 1), (A(Aq::Mg), 4),
            (A(Aq::Al3), 3), (A(Aq::H4SiO4), 6), (A(Aq::Ca), 2),
        ],
    },
    // tschermakite + 22 H+ = 3 Mg++ + 4 Al+++ + 6 H4SiO4 + 2 Ca++
    Reaction {
        name: "tschermakite: congruent dissolution",
        terms: &[
            (P(Phase::Tschermakite), -1), (A(Aq::Hplus), -22), (A(Aq::Mg), 3), (A(Aq::Al3), 4),
            (A(Aq::H4SiO4), 6), (A(Aq::Ca), 2),
        ],
    },
    // ferro-actinolite + 14 H+ + 8 H2O = 8 H4SiO4 + 2 Ca++ + 5 Fe++
    Reaction {
        name: "ferro-actinolite: congruent dissolution",
        terms: &[
            (P(Phase::FerroActinolite), -1), (A(Aq::Hplus), -14), (A(Aq::H2O), -8), (A(Aq::H4SiO4), 8),
            (A(Aq::Ca), 2), (A(Aq::Fe2), 5),
        ],
    },
    // riebeckite + 14 H+ + 8 H2O = 2 Na+ + 8 H4SiO4 + 3 Fe++ + 2 Fe+++
    Reaction {
        name: "riebeckite: congruent dissolution",
        terms: &[
            (P(Phase::Riebeckite), -1), (A(Aq::Hplus), -14), (A(Aq::H2O), -8), (A(Aq::Na), 2),
            (A(Aq::H4SiO4), 8), (A(Aq::Fe2), 3), (A(Aq::Fe3), 2),
        ],
    },
    // anthophyllite + 14 H+ + 8 H2O = 7 Mg++ + 8 H4SiO4
    Reaction {
        name: "anthophyllite: congruent dissolution",
        terms: &[
            (P(Phase::Anthophyllite), -1), (A(Aq::Hplus), -14), (A(Aq::H2O), -8), (A(Aq::Mg), 7),
            (A(Aq::H4SiO4), 8),
        ],
    },
    // grunerite + 14 H+ + 8 H2O = 8 H4SiO4 + 7 Fe++
    Reaction {
        name: "grunerite: congruent dissolution",
        terms: &[
            (P(Phase::Grunerite), -1), (A(Aq::Hplus), -14), (A(Aq::H2O), -8), (A(Aq::H4SiO4), 8),
            (A(Aq::Fe2), 7),
        ],
    },
    // paragonite + 10 H+ = Na+ + 3 Al+++ + 3 H4SiO4
    Reaction {
        name: "paragonite: congruent dissolution",
        terms: &[
            (P(Phase::Paragonite), -1), (A(Aq::Hplus), -10), (A(Aq::Na), 1), (A(Aq::Al3), 3),
            (A(Aq::H4SiO4), 3),
        ],
    },
    // margarite + 14 H+ = 4 H2O + 4 Al+++ + 2 H4SiO4 + Ca++
    Reaction {
        name: "margarite: congruent dissolution",
        terms: &[
            (P(Phase::Margarite), -1), (A(Aq::Hplus), -14), (A(Aq::H2O), 4), (A(Aq::Al3), 4),
            (A(Aq::H4SiO4), 2), (A(Aq::Ca), 1),
        ],
    },
    // eastonite + 14 H+ = 4 H2O + 2 Mg++ + 3 Al+++ + 2 H4SiO4 + K+
    Reaction {
        name: "eastonite: congruent dissolution",
        terms: &[
            (P(Phase::Eastonite), -1), (A(Aq::Hplus), -14), (A(Aq::H2O), 4), (A(Aq::Mg), 2),
            (A(Aq::Al3), 3), (A(Aq::H4SiO4), 2), (A(Aq::K), 1),
        ],
    },
    // celadonite + 6 H+ + 4 H2O = Mg++ + Al+++ + 4 H4SiO4 + K+
    Reaction {
        name: "celadonite: congruent dissolution",
        terms: &[
            (P(Phase::Celadonite), -1), (A(Aq::Hplus), -6), (A(Aq::H2O), -4), (A(Aq::Mg), 1),
            (A(Aq::Al3), 1), (A(Aq::H4SiO4), 4), (A(Aq::K), 1),
        ],
    },
    // ferro-celadonite + 6 H+ + 4 H2O = Al+++ + 4 H4SiO4 + K+ + Fe++
    Reaction {
        name: "ferro-celadonite: congruent dissolution",
        terms: &[
            (P(Phase::FerroCeladonite), -1), (A(Aq::Hplus), -6), (A(Aq::H2O), -4), (A(Aq::Al3), 1),
            (A(Aq::H4SiO4), 4), (A(Aq::K), 1), (A(Aq::Fe2), 1),
        ],
    },
    // clinochlore + 16 H+ = 6 H2O + 5 Mg++ + 2 Al+++ + 3 H4SiO4
    Reaction {
        name: "clinochlore: congruent dissolution",
        terms: &[
            (P(Phase::Clinochlore), -1), (A(Aq::Hplus), -16), (A(Aq::H2O), 6), (A(Aq::Mg), 5),
            (A(Aq::Al3), 2), (A(Aq::H4SiO4), 3),
        ],
    },
    // daphnite + 16 H+ = 6 H2O + 2 Al+++ + 3 H4SiO4 + 5 Fe++
    Reaction {
        name: "daphnite: congruent dissolution",
        terms: &[
            (P(Phase::Daphnite), -1), (A(Aq::Hplus), -16), (A(Aq::H2O), 6), (A(Aq::Al3), 2),
            (A(Aq::H4SiO4), 3), (A(Aq::Fe2), 5),
        ],
    },
    // amesite + 20 H+ = 10 H2O + 4 Mg++ + 4 Al+++ + 2 H4SiO4
    Reaction {
        name: "amesite: congruent dissolution",
        terms: &[
            (P(Phase::Amesite), -1), (A(Aq::Hplus), -20), (A(Aq::H2O), 10), (A(Aq::Mg), 4),
            (A(Aq::Al3), 4), (A(Aq::H4SiO4), 2),
        ],
    },
    // sudoite + 16 H+ = 6 H2O + 2 Mg++ + 4 Al+++ + 3 H4SiO4
    Reaction {
        name: "sudoite: congruent dissolution",
        terms: &[
            (P(Phase::Sudoite), -1), (A(Aq::Hplus), -16), (A(Aq::H2O), 6), (A(Aq::Mg), 2), (A(Aq::Al3), 4),
            (A(Aq::H4SiO4), 3),
        ],
    },
    // talc + 6 H+ + 4 H2O = 3 Mg++ + 4 H4SiO4
    Reaction {
        name: "talc: congruent dissolution",
        terms: &[
            (P(Phase::Talc), -1), (A(Aq::Hplus), -6), (A(Aq::H2O), -4), (A(Aq::Mg), 3), (A(Aq::H4SiO4), 4),
        ],
    },
    // fe-talc + 6 H+ + 4 H2O = 4 H4SiO4 + 3 Fe++
    Reaction {
        name: "fe-talc: congruent dissolution",
        terms: &[
            (P(Phase::FeTalc), -1), (A(Aq::Hplus), -6), (A(Aq::H2O), -4), (A(Aq::H4SiO4), 4),
            (A(Aq::Fe2), 3),
        ],
    },
    // greenalite + 6 H+ = H2O + 3 Fe++ + 2 H4SiO4 (llnl.dat `Greenalite`, line 12611, with the waters of its SiO2 written in)
    Reaction {
        name: "greenalite: congruent dissolution",
        terms: &[
            (P(Phase::Greenalite), -1), (A(Aq::Hplus), -6), (A(Aq::H2O), 1), (A(Aq::H4SiO4), 2),
            (A(Aq::Fe2), 3),
        ],
    },
    // pyrophyllite + 6 H+ + 4 H2O = 2 Al+++ + 4 H4SiO4
    Reaction {
        name: "pyrophyllite: congruent dissolution",
        terms: &[
            (P(Phase::Pyrophyllite), -1), (A(Aq::Hplus), -6), (A(Aq::H2O), -4), (A(Aq::Al3), 2),
            (A(Aq::H4SiO4), 4),
        ],
    },
    // chrysotile + 6 H+ = H2O + 3 Mg++ + 2 H4SiO4
    Reaction {
        name: "chrysotile: congruent dissolution",
        terms: &[
            (P(Phase::Chrysotile), -1), (A(Aq::Hplus), -6), (A(Aq::H2O), 1), (A(Aq::Mg), 3),
            (A(Aq::H4SiO4), 2),
        ],
    },
    // lizardite + 6 H+ = H2O + 3 Mg++ + 2 H4SiO4
    Reaction {
        name: "lizardite: congruent dissolution",
        terms: &[
            (P(Phase::Lizardite), -1), (A(Aq::Hplus), -6), (A(Aq::H2O), 1), (A(Aq::Mg), 3),
            (A(Aq::H4SiO4), 2),
        ],
    },
    // antigorite + 96 H+ = 11 H2O + 48 Mg++ + 34 H4SiO4
    Reaction {
        name: "antigorite: congruent dissolution",
        terms: &[
            (P(Phase::Antigorite), -1), (A(Aq::Hplus), -96), (A(Aq::H2O), 11), (A(Aq::Mg), 48),
            (A(Aq::H4SiO4), 34),
        ],
    },
    // brucite + 2 H+ = 2 H2O + Mg++
    Reaction {
        name: "brucite: congruent dissolution",
        terms: &[(P(Phase::Brucite), -1), (A(Aq::Hplus), -2), (A(Aq::H2O), 2), (A(Aq::Mg), 1)],
    },
    // albite-high + 4 H+ + 4 H2O = Na+ + Al+++ + 3 H4SiO4
    Reaction {
        name: "albite-high: congruent dissolution",
        terms: &[
            (P(Phase::AlbiteHigh), -1), (A(Aq::Hplus), -4), (A(Aq::H2O), -4), (A(Aq::Na), 1),
            (A(Aq::Al3), 1), (A(Aq::H4SiO4), 3),
        ],
    },
    // coesite + 2 H2O = H4SiO4
    Reaction {
        name: "coesite: congruent dissolution",
        terms: &[(P(Phase::Coesite), -1), (A(Aq::H2O), -2), (A(Aq::H4SiO4), 1)],
    },
    // laumontite + 8 H+ = 2 Al+++ + 4 H4SiO4 + Ca++
    Reaction {
        name: "laumontite: congruent dissolution",
        terms: &[
            (P(Phase::Laumontite), -1), (A(Aq::Hplus), -8), (A(Aq::Al3), 2), (A(Aq::H4SiO4), 4),
            (A(Aq::Ca), 1),
        ],
    },
    // heulandite + 8 H+ + 4 H2O = 2 Al+++ + 7 H4SiO4 + Ca++
    Reaction {
        name: "heulandite: congruent dissolution",
        terms: &[
            (P(Phase::Heulandite), -1), (A(Aq::Hplus), -8), (A(Aq::H2O), -4), (A(Aq::Al3), 2),
            (A(Aq::H4SiO4), 7), (A(Aq::Ca), 1),
        ],
    },
    // stilbite + 8 H+ + 3 H2O = 2 Al+++ + 7 H4SiO4 + Ca++
    Reaction {
        name: "stilbite: congruent dissolution",
        terms: &[
            (P(Phase::Stilbite), -1), (A(Aq::Hplus), -8), (A(Aq::H2O), -3), (A(Aq::Al3), 2),
            (A(Aq::H4SiO4), 7), (A(Aq::Ca), 1),
        ],
    },
    // wairakite + 8 H+ + 2 H2O = 2 Al+++ + 4 H4SiO4 + Ca++
    Reaction {
        name: "wairakite: congruent dissolution",
        terms: &[
            (P(Phase::Wairakite), -1), (A(Aq::Hplus), -8), (A(Aq::H2O), -2), (A(Aq::Al3), 2),
            (A(Aq::H4SiO4), 4), (A(Aq::Ca), 1),
        ],
    },
    // analcite + 4 H+ + H2O = Na+ + Al+++ + 2 H4SiO4
    Reaction {
        name: "analcite: congruent dissolution",
        terms: &[
            (P(Phase::Analcite), -1), (A(Aq::Hplus), -4), (A(Aq::H2O), -1), (A(Aq::Na), 1),
            (A(Aq::Al3), 1), (A(Aq::H4SiO4), 2),
        ],
    },
    // rutile + 2 H2O = Ti(OH)4
    Reaction {
        name: "rutile: congruent dissolution",
        terms: &[(P(Phase::Rutile), -1), (A(Aq::H2O), -2), (A(Aq::TiOH4), 1)],
    },
    // titanite + 2 H+ + 3 H2O = H4SiO4 + Ca++ + Ti(OH)4
    Reaction {
        name: "titanite: congruent dissolution",
        terms: &[
            (P(Phase::Titanite), -1), (A(Aq::Hplus), -2), (A(Aq::H2O), -3), (A(Aq::H4SiO4), 1),
            (A(Aq::Ca), 1), (A(Aq::TiOH4), 1),
        ],
    },
    // corundum + 6 H+ = 3 H2O + 2 Al+++
    Reaction {
        name: "corundum: congruent dissolution",
        terms: &[(P(Phase::Corundum), -1), (A(Aq::Hplus), -6), (A(Aq::H2O), 3), (A(Aq::Al3), 2)],
    },
    // periclase + 2 H+ = H2O + Mg++
    Reaction {
        name: "periclase: congruent dissolution",
        terms: &[(P(Phase::Periclase), -1), (A(Aq::Hplus), -2), (A(Aq::H2O), 1), (A(Aq::Mg), 1)],
    },
    // spinel + 8 H+ = 4 H2O + Mg++ + 2 Al+++
    Reaction {
        name: "spinel: congruent dissolution",
        terms: &[
            (P(Phase::Spinel), -1), (A(Aq::Hplus), -8), (A(Aq::H2O), 4), (A(Aq::Mg), 1), (A(Aq::Al3), 2),
        ],
    },
    // hercynite + 8 H+ = 4 H2O + 2 Al+++ + Fe++
    Reaction {
        name: "hercynite: congruent dissolution",
        terms: &[
            (P(Phase::Hercynite), -1), (A(Aq::Hplus), -8), (A(Aq::H2O), 4), (A(Aq::Al3), 2),
            (A(Aq::Fe2), 1),
        ],
    },
    // diaspore + 3 H+ = 2 H2O + Al+++
    Reaction {
        name: "diaspore: congruent dissolution",
        terms: &[(P(Phase::Diaspore), -1), (A(Aq::Hplus), -3), (A(Aq::H2O), 2), (A(Aq::Al3), 1)],
    },
    // magnesite + 2 H+ = H2O + CO2(aq) + Mg++
    Reaction {
        name: "magnesite: congruent dissolution",
        terms: &[
            (P(Phase::Magnesite), -1), (A(Aq::Hplus), -2), (A(Aq::H2O), 1), (A(Aq::CO2aq), 1),
            (A(Aq::Mg), 1),
        ],
    },
    // siderite + 2 H+ = H2O + CO2(aq) + Fe++
    Reaction {
        name: "siderite: congruent dissolution",
        terms: &[
            (P(Phase::Siderite), -1), (A(Aq::Hplus), -2), (A(Aq::H2O), 1), (A(Aq::CO2aq), 1),
            (A(Aq::Fe2), 1),
        ],
    },
    // rhodochrosite + 2 H+ = H2O + CO2(aq) + Mn++ (ANOXIC v4; llnl.dat's "MnCO3 + H+ = HCO3- + Mn+2" written as siderite's)
    Reaction {
        name: "rhodochrosite: congruent dissolution",
        terms: &[
            (P(Phase::Rhodochrosite), -1), (A(Aq::Hplus), -2), (A(Aq::H2O), 1), (A(Aq::CO2aq), 1),
            (A(Aq::Mn2), 1),
        ],
    },
    // ankerite + 4 H+ = 2 H2O + 2 CO2(aq) + Ca++ + Fe++
    Reaction {
        name: "ankerite: congruent dissolution",
        terms: &[
            (P(Phase::Ankerite), -1), (A(Aq::Hplus), -4), (A(Aq::H2O), 2), (A(Aq::CO2aq), 2),
            (A(Aq::Ca), 1), (A(Aq::Fe2), 1),
        ],
    },
    // nepheline + 4 H+ = Na+ + Al+++ + H4SiO4
    Reaction {
        name: "nepheline: congruent dissolution",
        terms: &[
            (P(Phase::Nepheline), -1), (A(Aq::Hplus), -4), (A(Aq::Na), 1), (A(Aq::Al3), 1),
            (A(Aq::H4SiO4), 1),
        ],
    },
    // leucite + 4 H+ + 2 H2O = K+ + Al+++ + 2 H4SiO4
    Reaction {
        name: "leucite: congruent dissolution",
        terms: &[
            (P(Phase::Leucite), -1), (A(Aq::Hplus), -4), (A(Aq::H2O), -2), (A(Aq::K), 1),
            (A(Aq::Al3), 1), (A(Aq::H4SiO4), 2),
        ],
    },
];

#[cfg(test)]
#[path = "../../../tests/world/chem/reaction__tests.rs"]
mod tests;
