//! A world's mantle from its cosmos book: the stone over its core, as the
//! oxides a geologist would report, so each world melts its own mantle.
//!
//! The split into core and stone is the cosmos chapter's
//! (`Body::core_parts`). On the default disc it is 85% of the iron of a
//! warm-born body, 95% of the nickel and half the sulphur, a judgment, not
//! a sourced law; on `Disc::Sossi2022` it is the share of each element that
//! Earth's core holds (Fischer & McDonough, Table 7). What stays is the
//! silicate world: crust + mantle. The elements are summed
//! exactly in pico-Earths; the oxide view is f64.

use super::oxide::{Ox, Oxides};
use crate::world::cosmos::Body;
use crate::world::matter::{El, ELS, N_EL, N_MAJOR};

/// The stone's element stock (pico-Earths): the body's rock less what
/// `Body::core_parts` sinks, element by element (the same parts `Body::core`
/// weighs, so the two cannot disagree).
pub fn silicate_stock(b: &Body) -> [i64; N_EL] {
    let mut s = b.rock;
    let core = b.core_parts();
    for k in 0..N_EL {
        s[k] -= core[k];
    }
    s
}

/// The twelve traces in the stone, ppm by weight of the silicate (the
/// rock's weight less the core's, `Body::mantle`; the traces themselves are
/// not in a weight). The oxide view below leaves them out: it is the
/// original twenty-three's, and a trace in its table would renormalise every
/// oxide of every world. (The melting models take them on the oxides' own mass
/// basis: `silicate_trace_source`; `primary`, `ridge` and `arc` carry them into
/// the primary melts by `trace.rs`'s D's.)
pub fn silicate_trace_ppm(b: &Body) -> Vec<(El, f64)> {
    let s = silicate_stock(b);
    ELS[N_MAJOR..].iter().map(|&el| (el, s[el as usize] as f64 / b.mantle().max(1) as f64 * 1.0e6)).collect()
}

/// The stone's oxide masses (pico-Earths; each cation as its usual oxide, iron
/// all FeO, S and Cl as elements, H, C, N and the noble gases left out) and
/// their total: the basis of `silicate_oxides`' wt%, and so of the mass
/// `ridge::parcel` and `arc::arc_parcel` melt.
fn oxide_masses(b: &Body) -> ([f64; super::oxide::N_OX], f64) {
    let s = silicate_stock(b);
    let pairs: [(El, Ox); 14] = [
        (El::Si, Ox::SiO2),
        (El::Ti, Ox::TiO2),
        (El::Al, Ox::Al2O3),
        (El::Cr, Ox::Cr2O3),
        (El::Fe, Ox::FeO),
        (El::Mn, Ox::MnO),
        (El::Mg, Ox::MgO),
        (El::Ni, Ox::NiO),
        (El::Ca, Ox::CaO),
        (El::Na, Ox::Na2O),
        (El::K, Ox::K2O),
        (El::P, Ox::P2O5),
        (El::S, Ox::S),
        (El::Cl, Ox::Cl),
    ];
    let mut w = [0.0f64; super::oxide::N_OX];
    for &(e, o) in pairs.iter() {
        let (cat, _) = o.cations_oxygens();
        // mass of oxide = element mass x (oxide molar mass / (cations x atomic weight))
        let el_mass = s[e as usize] as f64;
        w[o as usize] = el_mass * o.molar_mass() / (cat as f64 * o.cation_weight());
    }
    let t: f64 = w.iter().sum();
    (w, t)
}

/// The stone as oxide wt% (each cation as its usual oxide; iron all FeO;
/// S and Cl as elements; H, C, N and the noble gases left out: the rock
/// stock is the frozen stone, its water is in `Body::ice`).
pub fn silicate_oxides(b: &Body) -> Oxides {
    let (mut w, t) = oxide_masses(b);
    if t > 0.0 {
        for v in w.iter_mut() {
            *v *= 100.0 / t;
        }
    }
    Oxides(w)
}

/// The twelve traces in the stone as the melting models take them: ppm by weight
/// of the mass `silicate_oxides` counts (the oxides' total), because that is the
/// mass of mantle `ridge::parcel`, `arc::arc_parcel` and `primary::melt_parcel`
/// are given in grams (`silicate_trace_ppm` is of `Body::mantle`, the rock's
/// weight, which also holds the oxygen and the volatiles the oxide view leaves
/// out). Cr is not here: it is in the oxides. These are the sources of
/// `primary::melt_parcel_traced`, `ridge::parcel_traced`, `arc::arc_parcel_traced`.
pub fn silicate_trace_source(b: &Body) -> Vec<(El, f64)> {
    let s = silicate_stock(b);
    let (_, t) = oxide_masses(b);
    ELS[N_MAJOR..].iter().map(|&el| (el, if t > 0.0 { s[el as usize] as f64 / t * 1.0e6 } else { 0.0 })).collect()
}

#[cfg(test)]
#[path = "../../../tests/world/chem/mantle__tests.rs"]
mod tests;
