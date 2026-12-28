//! Arc magmatism: the sinking slab heats and dehydrates, its water rises into
//! the hot mantle wedge above, lowers the wedge's solidus, and the wedge
//! melts to a wet arc basalt.
//!
//! Three steps, each from read sources:
//!
//! 1. THE SLAB (`slab_path`, `Slab`, `dehydrate`). Altered ocean crust (Hacker
//!    2008 Table 1 "MORB" bulk with water) is brought along a slab P-T path;
//!    at every node `thermo::metamorphose` finds the stable assemblage of the
//!    ds62 end-members and the free fluid, and the water that is no longer in
//!    minerals is what the slab has released (Hacker's own method, Perple_X on
//!    the same bulk, with this module's thermodynamics: end-members only, no
//!    solid solutions). The path is built from the numbers of slab-water.md:
//!    0.5 GPa and 200 C (the start of Abers, van Keken & Wilson 2020's
//!    Table 1), the plate interface at or below 350-420 C until the
//!    decoupling depth of 80 km (their abstract), then the hot coupled mantle,
//!    reaching the below-arc slab-top temperature of van Keken & Wilson 2023
//!    (762-964 C, mean 841 C) at the arc's slab depth (Grove et al. 2009: 110
//!    +/- 20 km). Hacker's thermal-parameter fits for the 4 GPa temperature
//!    of the slab top, Moho and 20 km depth are `hacker_t4_c`.
//! 2. THE WEDGE (`bulk_water`, `wedge_corner`, `Wedge`). The released water
//!    is mixed into the mantle that passes the slab (`bulk_water`); the
//!    mixture melts by Katz et al. 2003 (`melt.rs`): `wedge_corner` is the
//!    isenthalpic melting of their arc test (Eq. 24), `arc` the wet
//!    decompression of a column (`melt::rise`, batch). Water goes into the
//!    melt by Katz's batch partitioning (`melt::x_melt`, D = 0.01, capped at
//!    saturation).
//! 3. THE MELT (`arc`, `arc_parcel`). The primary melt's oxides come from
//!    `primary::batch_melt` (the melt in equilibrium with the residue at the
//!    top of the column: the last mantle equilibration, the multiple-
//!    saturation point of Schmidt & Jagoutz 2017, the reconstructed melt of
//!    Kelley et al. 2010) or `primary::pooled_melt` (every depth's melt
//!    pooled), the D tables of whatever pressure that is (spinel field below
//!    1.5 GPa, a blend to the garnet field by 3 GPa: `primary::bulk_d`),
//!    carrying its water; `arc_parcel` is the same in whole moles with the
//!    slab's water on the book.
//!
//! Benchmarks (tests, tolerances are the sources' own spreads): Katz et al.
//! 2003 Fig. 12 (0.5 wt% water, 17% cpx, T_P 1350 C, maximum melting 9.3%);
//! Hacker 2008 Table 1 (MORB water at 4 GPa, cold and hot slab); Abers et al.
//! 2020 Table 1 (water flux by depth); Schmidt & Jagoutz 2017 Table 2
//! (primitive arc melts); Kelley et al. 2010 Electronic Appendix 4 (Mariana
//! primary melts with H2O, T and P); Plank et al. 2013 (arc melt water).
//!
//! Judgments (each also at its line; the sources print none of these):
//! - The crust is at the slab-top temperature all through, the upper bound of
//!   what it gives up, and its water is a parameter: Hacker's saturation (5.3
//!   wt%) would carry two to three times Abers' whole-slab flux, so
//!   `Slab::crust_h2o_wt` is set from a measured flux (`h2o_for_flux`;
//!   `nicaragua`: Abers' 80-100 km loss).
//! - The wedge layer the slab water mixes into is 10 km (`H_FLUXED_KM`), which
//!   makes Abers' Nicaragua loss the 0.5 wt% bulk water of Katz's arc test.
//! - The melt's top pressure is Kelley's mean 1.64 GPa (`P_TOP_GPA`).
//! - `altered_crust` rounds the oxygen of its glass UP: the simplex of
//!   `thermo` calls an all-ferrous bulk with a mole of oxygen too few
//!   infeasible (found 11-25: it failed at the scales 1e6, 3e5, 2e6 and 3e6
//!   moles per wt%/molar-mass, at every P-T, and passed at 1e5, 1e7, 5e5...).
//!
//! TRACE ELEMENTS (11-26). `arc_parcel_traced` carries the WEDGE's Li, Be, B, F,
//! Co, Cu, Zn, Zr, Ag, Sn, Au, Pb into the arc melt by the residue's mineral
//! D's (`primary::batch_melt_traces` / `pooled_melt_traces_with`, per the
//! wedge's extraction). The slab fluid adds NONE (`SLAB_FLUID_ADDS_TRACES`):
//! the model has no trace content for the subducting crust and no fluid/rock D
//! (`trace.rs`'s are fluid/melt), so B, Li, Pb, Cu, Cl, F, Au, Sn are lower
//! bounds. A wedge a ridge has already melted holds none of the elements no
//! residue mineral has a D for (F, Zr, Ag, Sn).
//!
//! SULPHIDE (11-26). Given the wedge's S (an `(El::S, ppm)` entry in `arc_parcel_traced`'s
//! `source_ppm`) the melt dissolves it up to the sulphide saturation of its own composition at its
//! own T and P (`primary::scss_ppm`, Smythe, Wood & Kiseeva 2017) while residual sulphide lasts, and
//! Cu, Ag, Au, Pb, Co partition into it by Kiseeva et al.'s D's (`primary::batch_melt_sulphide` /
//! `pooled_melt_sulphide`); the S is in the melt's `El::S` moles, and `crust::differentiate_melt`
//! degasses it. The slab brings no S here, and there is no sulphate (S6+: Jugo 2010 is read only
//! second-hand), so an oxidised arc melt's S is a lower bound; H2O raises SCSS and is not in it.
//!
//! Not in the model, on purpose: what the slab fluid carries besides water (K,
//! Na, the fluid-mobile trace elements: the K2O of an arc melt here is the
//! source's own, below the arcs'); the sediment and mantle water of the slab
//! (only the igneous crust of Hacker's Table 1 is run, so Abers' whole-slab
//! fluxes are compared, not reproduced); melting of the slab itself; an effect
//! of water on the melt's major elements at a given F and P (the D tables are
//! from anhydrous experiments; no source read states the effect).
//!
//! Transcendentals go through `libm` only (host and wasm agree).

use super::layer::{Glass, Layer, Origin};
use super::melt::{self, katz};
use super::oxide::{Ox, Oxides, OXES};
use super::primary::{self, Sets, TraceTable, TraceVec};
use super::thermo::{self, ThermoError};
use crate::world::matter::El;

// ---------------------------------------------------------------------------
// 1. The slab
// ---------------------------------------------------------------------------

/// Hacker 2008 (G-cubed 9, Q03001) Table 1 "MORB" bulk, wt% (p. 2, read from
/// the page image: slab-water.md, morb-mean.md A): SiO2 50.6, TiO2 1.5,
/// Al2O3 15.7, FeO 10.6, MgO 7.6, CaO 11.1, Na2O 2.6, K2O 0.2 (MnO not
/// given; the eight total 99.9).
pub const HACKER_MORB: [(Ox, f64); 8] = [
    (Ox::SiO2, 50.6),
    (Ox::TiO2, 1.5),
    (Ox::Al2O3, 15.7),
    (Ox::FeO, 10.6),
    (Ox::MgO, 7.6),
    (Ox::CaO, 11.1),
    (Ox::Na2O, 2.6),
    (Ox::K2O, 0.2),
];

/// The same row's "H2O content at saturation", wt% (Hacker 2008 Table 1).
pub const HACKER_MORB_H2O_SAT: f64 = 5.3;
/// The same row's H2O left at 4 GPa on his cold and on his hot slab path,
/// wt% (Table 1; the paths are drawn schematically in his Figs. 1-6, with no
/// numeric P-T).
pub const HACKER_MORB_H2O_4GPA_COLD: f64 = 2.5;
pub const HACKER_MORB_H2O_4GPA_HOT: f64 = 0.07;

/// Igneous crust thickness subducted, km: Hacker 2008 paras [25]-[26], the
/// Jarrard model's "0.3 km of upper volcanics, 0.3 km of lower volcanics,
/// 1.4 km of dikes, and 5 km of gabbro".
pub const CRUST_KM: f64 = 0.3 + 0.3 + 1.4 + 5.0;

/// Depth per GPa on the slab, km/GPa: Hacker 2008 para [4], "0.5-4.0 GPa,
/// corresponding to depths of ~15 to 120-135 km" (0.5 GPa = 15 km and 4 GPa =
/// 120 km both give 30 km/GPa). judgment: the lower end of his depth range for
/// 4 GPa, used for the whole path.
pub const KM_PER_GPA: f64 = 30.0;

/// Hacker 2008 para [18]: T (C) at 4 GPa as a function of the slab thermal
/// parameter (km; plate age x descent rate) for a level in the slab, fitted
/// to P. van Keken's thermal models of specific subduction zones.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum SlabLevel {
    /// "894 - 21 ln(thermal parameter) for the top of the slab".
    Top,
    /// "1378 - 114 ln(thermal parameter) for the slab Moho".
    Moho,
    /// "1387 - 108 ln(thermal parameter) for 20 km deep within the slab".
    Deep20,
}

/// `T (C)` at 4 GPa at `level` of a slab of thermal parameter `phi_km`
/// (Hacker 2008 para [18]).
pub fn hacker_t4_c(level: SlabLevel, phi_km: f64) -> f64 {
    let (a, b) = match level {
        SlabLevel::Top => (894.0, 21.0),
        SlabLevel::Moho => (1378.0, 114.0),
        SlabLevel::Deep20 => (1387.0, 108.0),
    };
    a - b * libm::log(phi_km)
}

/// The mean of Hacker's slab-top and Moho temperatures at 4 GPa: the crust's
/// own temperature there ("temperatures for intermediate levels within a slab
/// at 4 GPa were interpolated linearly", para [19]), the crust lying between
/// the two. judgment: the mean of the two ends, not a weighting by his
/// rock-type thicknesses.
pub fn hacker_crust_t4_c(phi_km: f64) -> f64 {
    0.5 * (hacker_t4_c(SlabLevel::Top, phi_km) + hacker_t4_c(SlabLevel::Moho, phi_km))
}

/// Where the plate interface leaves the cold forearc, GPa: the decoupling
/// depth of 80 km (Abers et al. 2020: "a transition to full viscous coupling
/// to the overlying mantle wedge at ~80 km depth"; their `Dc`) at `KM_PER_GPA`.
pub const P_DECOUPLE_GPA: f64 = 80.0 / KM_PER_GPA;

/// The plate interface's highest temperature in the forearc, C: Abers et al.
/// 2020 abstract, "temperatures limited to <=350-420 C along the plate
/// interface below the cold forearc of most subduction zones until the hot
/// coupled mantle is approached" (the top of the range).
pub const T_FOREARC_C: f64 = 420.0;

/// Slab-top temperature below the arc, C: van Keken & Wilson 2023 section
/// 3.1, the model range 762-964 C with an average of 841 C (1 sigma 48 C).
pub const T_BELOW_ARC_C: f64 = 841.0;
pub const T_BELOW_ARC_RANGE_C: (f64, f64) = (762.0, 964.0);

/// Depth of the slab under the arc, km: Grove et al. 2009 (Nature 459), "the
/// depth to the top of the subducting slab beneath volcanic arcs, usually 110
/// +/- 20 km" (arc-basalts.md section 4); Hacker 2008 para [4] takes 120-135
/// km as the deepest "because this approximates the depth of slabs beneath arc
/// volcanoes" (Syracuse & Abers 2006).
pub const ARC_DEPTH_KM: f64 = 110.0;

/// The slab's pressure at the arc, GPa.
pub const P_ARC_GPA: f64 = ARC_DEPTH_KM / KM_PER_GPA;

/// The top of the slab model's pressure range, GPa: Hacker 2008's "0.5-4.0
/// GPa". The temperature at the arc holds from `P_ARC_GPA` to here.
pub const P_END_GPA: f64 = 4.0;

/// The slab path, (P GPa, T C) nodes rising in pressure, linear between:
/// 0.5 GPa and 200 C (where Abers et al. 2020 Table 1 starts its "depth 0":
/// "first stable mineral assemblage with pressure >= 0.5 GPa and temperature
/// >= 200 C"), the forearc interface at `T_FOREARC_C` by the decoupling depth,
/// and `t_arc_c` at the arc (`P_ARC_GPA`), held to `P_END_GPA`.
/// judgment: straight lines between those sourced points (no source
/// gives the shape of the heating between them); `t_arc_c` is the caller's:
/// van Keken & Wilson's 762-964 C for the slab top, or `hacker_t4_c` /
/// `hacker_crust_t4_c` of a slab's thermal parameter.
pub fn slab_path(t_arc_c: f64) -> Vec<(f64, f64)> {
    vec![(0.5, 200.0), (P_DECOUPLE_GPA, T_FOREARC_C.min(t_arc_c)), (P_ARC_GPA, t_arc_c), (P_END_GPA, t_arc_c)]
}

/// T (C) along the path at `p_gpa` (linear between nodes, held outside).
pub fn path_t_c(path: &[(f64, f64)], p_gpa: f64) -> f64 {
    let first = path[0];
    let last = path[path.len() - 1];
    if p_gpa <= first.0 {
        return first.1;
    }
    for w in path.windows(2) {
        if p_gpa <= w[1].0 {
            let t = (p_gpa - w[0].0) / (w[1].0 - w[0].0);
            return w[0].1 * (1.0 - t) + w[1].1 * t;
        }
    }
    last.1
}

fn el_of(o: Ox) -> El {
    match o {
        Ox::SiO2 => El::Si,
        Ox::TiO2 => El::Ti,
        Ox::Al2O3 => El::Al,
        Ox::Fe2O3 | Ox::FeO => El::Fe,
        Ox::MnO => El::Mn,
        Ox::MgO => El::Mg,
        Ox::CaO => El::Ca,
        Ox::Na2O => El::Na,
        Ox::K2O => El::K,
        Ox::P2O5 => El::P,
        Ox::Cr2O3 => El::Cr,
        Ox::NiO => El::Ni,
        Ox::H2O => El::H,
        Ox::CO2 => El::C,
        Ox::S => El::S,
        Ox::Cl => El::Cl,
    }
}

/// Formula units of oxide per (wt% / molar mass): the size of a parcel,
/// large enough that whole-mole rounding is below 1e-6 of any oxide.
pub const MOLES_PER_WT_MOL: f64 = 1.0e6;

/// The altered crust: the bulk of `ox` (volatile-free wt%, iron as given) as
/// a glass (the form `thermo::metamorphose` takes a bulk in) with `h2o_wt` wt%
/// of the whole rock as water (the pore water, free to become minerals).
pub fn altered_crust(ox: &Oxides, h2o_wt: f64) -> Layer {
    let mut g = Glass::default();
    // Oxygen of the oxides, in units of 1/cat of a mole, from the rounded
    // cations (so the cations and oxygen stay in the oxides' own ratios).
    let mut oxygen = 0.0;
    for o in OXES {
        let w = ox.get(o);
        if w <= 0.0 || o == Ox::H2O {
            continue;
        }
        let mol = w / o.molar_mass() * MOLES_PER_WT_MOL;
        let (cat, oxy) = o.cations_oxygens();
        let n = if o == Ox::Fe2O3 {
            let n = libm::round(mol * 2.0) as i64;
            g.fe3 += n;
            n
        } else {
            libm::round(mol * cat as f64) as i64
        };
        g.el[el_of(o) as usize] += n;
        oxygen += n as f64 * oxy as f64 / cat as f64;
    }
    // judgment: oxygen rounded UP. An all-ferrous bulk sits on the edge of
    // what the end-members can make (nothing holds iron with less oxygen than
    // FeO), so a mole of oxygen too few is "infeasible" to the simplex (found
    // 11-25: scale-dependent, not P-T dependent, at 1e6, 3e5, 2e6, 3e6) and
    // a mole too many is one mole of ferric iron in a million.
    g.el[El::O as usize] = libm::ceil(oxygen - 1.0e-9) as i64;
    let mut l = Layer::new(Origin::Altered, 0);
    l.add_glass(&g).expect("a glass of whole moles");
    let dry_g = l.solid_mass_g();
    let water_g = dry_g * h2o_wt / (100.0 - h2o_wt);
    l.pore_water = libm::round(water_g / Ox::H2O.molar_mass()) as i64;
    l
}

/// The altered crust of Hacker's MORB at its saturation water.
pub fn hacker_crust() -> Layer {
    altered_crust(&Oxides::from_pairs(&HACKER_MORB), HACKER_MORB_H2O_SAT)
}

/// Water held in minerals (wt% of the whole wet rock) once `crust` has come
/// to its minimum-Gibbs assemblage at `p_gpa`, `t_c`: the water of the bulk
/// less the free fluid. The layer is left unchanged.
pub fn bound_h2o_wt(crust: &Layer, p_gpa: f64, t_c: f64) -> Result<f64, ThermoError> {
    let mut l = crust.clone();
    let total_mol = l.pore_water;
    let mass = l.mass_g();
    let m = thermo::metamorphose(&mut l, p_gpa * 10.0, t_c + melt::KELVIN)?;
    Ok(100.0 * (total_mol - m.fluid_h2o) as f64 * Ox::H2O.molar_mass() / mass)
}

/// One node of a slab's descent.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct DehydRow {
    pub p_gpa: f64,
    pub depth_km: f64,
    pub t_c: f64,
    /// Water held in minerals, wt% of the crust.
    pub bound_wt: f64,
    /// Water the slab carries past this node, Tg per million years per metre
    /// of trench (the unit of Abers et al. 2020 Table 1).
    pub flux: f64,
    /// Water released between the previous node and this one, per km of slab
    /// descent, Tg/Myr/m/km (0 at the first node).
    pub loss_per_km: f64,
}

/// What a slab's crust does on its way down.
#[derive(Clone, Debug, PartialEq)]
pub struct Dehyd {
    pub rows: Vec<DehydRow>,
    /// The crust's mass flux, Tg per million years per metre of trench:
    /// thickness x density x descent rate.
    pub crust_mass_flux: f64,
}

impl Dehyd {
    /// Water carried past `depth_km` (linear between nodes, held outside).
    pub fn flux_at_km(&self, depth_km: f64) -> f64 {
        let r = &self.rows;
        if depth_km <= r[0].depth_km {
            return r[0].flux;
        }
        for w in r.windows(2) {
            if depth_km <= w[1].depth_km {
                let t = (depth_km - w[0].depth_km) / (w[1].depth_km - w[0].depth_km);
                return w[0].flux * (1.0 - t) + w[1].flux * t;
            }
        }
        r[r.len() - 1].flux
    }

    /// Water released between two depths, Tg/Myr/m: what Abers' "loss" column
    /// reports.
    pub fn loss_between_km(&self, from_km: f64, to_km: f64) -> f64 {
        self.flux_at_km(from_km) - self.flux_at_km(to_km)
    }
}

/// A subducting slab, as far as its crust's water goes.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Slab {
    /// Descent rate, km per million years (= mm/yr).
    pub v_km_myr: f64,
    /// Water in the crust entering the trench, wt% of the wet rock (at most
    /// `HACKER_MORB_H2O_SAT`).
    pub crust_h2o_wt: f64,
    /// Slab temperature at the arc (4 GPa), C.
    pub t_arc_c: f64,
}

/// Nicaragua: descent rate 63 km/Ma and plate age 24 Ma (Hacker 2008 Table 3,
/// text-layer reading, columns not image-verified), the van Keken & Wilson
/// mean slab-top temperature below arcs, and the crust water that releases
/// Abers et al. 2020 Table 1's loss for Nicaragua between 80 and 100 km, 10.1
/// Tg/m.y./m ("steep, fast subduction of a moderate-age plate"), from this
/// crust alone (`h2o_for_flux`).
/// judgment: Abers' slab also carries sediment and mantle water, and keeps 62%
/// of its 27.5 Tg/m.y./m input past 150 km; this crust, all at the slab-top
/// temperature, gives up all it has, so its water is set to the loss, not the
/// input.
pub fn nicaragua() -> Slab {
    let v = 63.0;
    Slab { v_km_myr: v, crust_h2o_wt: h2o_for_flux(NICARAGUA_LOSS_80_100, v), t_arc_c: T_BELOW_ARC_C }
}

/// Abers, van Keken & Wilson 2020 Table 1, Nicaragua, mu' = 0: the loss
/// between 80 and 100 km, Tg/m.y./m (flux 27.4 -> 17.3).
pub const NICARAGUA_LOSS_80_100: f64 = 10.1;

/// Crust density, kg/m3: the layer's own (`heat::bulk_density_kg_m3`, from
/// the molar volumes of its minerals) at the path's first node.
pub fn crust_density(crust: &Layer) -> Result<f64, ThermoError> {
    let mut l = crust.clone();
    thermo::metamorphose(&mut l, 5.0, 200.0 + melt::KELVIN)?;
    Ok(super::heat::bulk_density_kg_m3(&l))
}

/// Crust mass per million years per metre of trench, Tg: `CRUST_KM` x `rho` x
/// `v` (1 km x 1 km/Myr x 1 kg/m3 x 1 m = 1e6 kg = 1e-3 Tg).
fn crust_mass_flux(rho: f64, v_km_myr: f64) -> f64 {
    CRUST_KM * v_km_myr * rho * 1.0e-3
}

/// The water the slab's crust carries past the path's first node (0.5 GPa,
/// 200 C: Abers et al. 2020's "depth 0"), Tg/Myr/m, for `h2o_wt` wt% water in
/// the crust entering the trench: the bound water there (what the pore fluid
/// has not squeezed out) times the crust's mass flux.
fn first_node_flux(h2o_wt: f64, v_km_myr: f64) -> f64 {
    let ox = Oxides::from_pairs(&HACKER_MORB);
    let crust = altered_crust(&ox, h2o_wt);
    let rho = crust_density(&crust).expect("Hacker's MORB has a stable assemblage at 0.5 GPa");
    let b = bound_h2o_wt(&crust, 0.5, 200.0).expect("Hacker's MORB has a stable assemblage at 0.5 GPa");
    b / 100.0 * crust_mass_flux(rho, v_km_myr)
}

/// The crust water (wt%) that makes the water the crust carries past the path's
/// first node `flux` Tg/Myr/m at descent rate `v_km_myr`: a way to set the
/// crust's water from a flux someone measured. Four passes of w <- w x
/// flux / flux(w) (the bound share and the density move a little with w).
pub fn h2o_for_flux(flux: f64, v_km_myr: f64) -> f64 {
    let mut w = 1.0;
    for _ in 0..4 {
        w *= flux / first_node_flux(w, v_km_myr);
    }
    w
}

/// The water a slab carries and releases down its path: `thermo::metamorphose`
/// of the altered crust (Hacker's MORB, `slab.crust_h2o_wt` water) at nodes
/// every `dp_gpa` GPa of the `slab_path` for `slab.t_arc_c`.
/// judgment: the whole crust is at the path's temperature (the slab top). The
/// top of the crust is the hottest and the Moho the coldest, so this is the
/// upper bound of what the crust gives up (Hacker 2008 para [18] has the
/// slab-top-to-Moho spread at 4 GPa: 749 vs 590 C at a thermal parameter of
/// 1000 km).
pub fn dehydrate(slab: &Slab, dp_gpa: f64) -> Result<Dehyd, ThermoError> {
    let ox = Oxides::from_pairs(&HACKER_MORB);
    let crust = altered_crust(&ox, slab.crust_h2o_wt);
    let rho = crust_density(&crust)?;
    let mass = crust_mass_flux(rho, slab.v_km_myr);
    let path = slab_path(slab.t_arc_c);
    let n = libm::ceil((P_END_GPA - path[0].0) / dp_gpa) as usize;
    let mut rows: Vec<DehydRow> = Vec::new();
    for i in 0..=n {
        let p = (path[0].0 + i as f64 * dp_gpa).min(P_END_GPA);
        let t = path_t_c(&path, p);
        let b = bound_h2o_wt(&crust, p, t)?;
        let flux = b / 100.0 * mass;
        let depth = p * KM_PER_GPA;
        let loss_per_km = match rows.last() {
            Some(prev) if depth > prev.depth_km => (prev.flux - flux) / (depth - prev.depth_km),
            _ => 0.0,
        };
        rows.push(DehydRow { p_gpa: p, depth_km: depth, t_c: t, bound_wt: b, flux, loss_per_km });
    }
    Ok(Dehyd { rows, crust_mass_flux: mass })
}

// ---------------------------------------------------------------------------
// 2. The wedge
// ---------------------------------------------------------------------------

/// The wedge mantle's density, kg/m3: Katz et al. 2003 Table 2 (rho_s).
pub const RHO_MANTLE: f64 = katz::RHO_S;

/// Thickness of the wedge mantle the slab's water is mixed into, km.
/// judgment: no source gives it. 10 km makes Abers et al. 2020's loss of
/// 10.1 Tg/m.y./m between 80 and 100 km under Nicaragua (63 km/Ma, Hacker
/// Table 3) 0.49 wt% bulk water, the 0.5 wt% of Katz et al. 2003's arc test.
pub const H_FLUXED_KM: f64 = 10.0;

/// Bulk water of the wedge mantle (mass fraction) from a water flux into it:
/// `flux_tg_myr_m` (Tg per million years per metre of trench) over the mantle
/// that passes the slab in the same time, `v_km_myr` x `h_km` x `RHO_MANTLE`
/// per metre of trench (1 km x 1 km/Myr x 1 kg/m3 x 1 m = 1e-3 Tg).
pub fn bulk_water(flux_tg_myr_m: f64, v_km_myr: f64, h_km: f64) -> f64 {
    flux_tg_myr_m / (v_km_myr * h_km * RHO_MANTLE * 1.0e-3)
}

/// A parcel of fluxed wedge mantle after it has melted at constant enthalpy.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Corner {
    /// Melt fraction (mass).
    pub f: f64,
    /// Temperature after melting, C.
    pub t_c: f64,
    /// Water in the melt, wt% (Katz Eq. 18, capped at saturation).
    pub h2o_wt: f64,
}

/// The wedge-corner melting of Katz et al. 2003 section 6.2: the mantle at
/// `t_i_c` and `p_gpa` with `x_bulk` water (mass fraction) and `m_cpx` modal
/// cpx melts until its temperature, lowered by the heat of fusion, is the
/// temperature the melting law gives for that melt fraction: "Enthalpy is
/// conserved at each grid point": cP Ti = (cP + F dS) Tf (Eq. 24, kelvin;
/// "Tf must be consistent with the final degree of melting, F, according to
/// the melt parameterization"). Bisection on F (64 halvings; the left side
/// rises with F), F = 0 if the mantle is below the (wet) solidus.
pub fn wedge_corner(p_gpa: f64, t_i_c: f64, x_bulk: f64, m_cpx: f64) -> Corner {
    let rhs = (t_i_c + melt::KELVIN) * katz::CP;
    let g = |f: f64| (melt::t_of_f(p_gpa, f, x_bulk, m_cpx) + melt::KELVIN) * (katz::CP + f * katz::DS) - rhs;
    if g(0.0) >= 0.0 {
        return Corner { f: 0.0, t_c: t_i_c, h2o_wt: 100.0 * x_bulk / katz::D_H2O };
    }
    let f = if g(1.0) <= 0.0 {
        1.0
    } else {
        let (mut lo, mut hi) = (0.0f64, 1.0f64);
        for _ in 0..64 {
            let mid = 0.5 * (lo + hi);
            if g(mid) < 0.0 {
                lo = mid;
            } else {
                hi = mid;
            }
        }
        0.5 * (lo + hi)
    };
    Corner { f, t_c: melt::t_of_f(p_gpa, f, x_bulk, m_cpx), h2o_wt: melt::x_melt(p_gpa, f, x_bulk) }
}

/// The initial temperature (C) at which the fluxed mantle at `p_gpa` melts to
/// `f` at constant enthalpy (`wedge_corner` inverted; F rises with T_i, so a
/// bisection over 800-2200 C, 64 halvings).
pub fn corner_t_i_for_f(p_gpa: f64, f: f64, x_bulk: f64, m_cpx: f64) -> f64 {
    let (mut lo, mut hi) = (800.0f64, 2200.0f64);
    for _ in 0..64 {
        let mid = 0.5 * (lo + hi);
        if wedge_corner(p_gpa, mid, x_bulk, m_cpx).f < f {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    0.5 * (lo + hi)
}

/// Which melt the arc reports.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Extraction {
    /// The melt in equilibrium with the residue at the top of the melting
    /// column: `primary::batch_melt` at the top pressure and the column's
    /// melt fraction. Schmidt & Jagoutz 2017 read the last mantle
    /// equilibration (their multiple-saturation P-T) as a point, and Kelley
    /// et al. 2010 reconstruct melt at one P-T and F.
    Batch,
    /// The melts of every depth pooled (`primary::pooled_melt`).
    Pooled,
}

/// The mantle wedge's melting column.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Wedge {
    /// Descent rate of the slab, km/Myr, and thickness of the mantle layer the
    /// slab water is mixed into, km (`bulk_water`).
    pub v_km_myr: f64,
    pub h_km: f64,
    /// Where the fluxed mantle starts to melt, GPa: the slab under the arc.
    pub p_deep_gpa: f64,
    /// Where it stops (the last mantle equilibration), GPa.
    pub p_top_gpa: f64,
    /// Modal cpx of the source, mass fraction.
    pub m_cpx: f64,
    /// Pressure step of the column, GPa.
    pub dp_gpa: f64,
    pub extraction: Extraction,
    /// The D tables `batch_melt` uses.
    pub sets: Sets,
}

/// Last mantle equilibration of arc melts, GPa: 1.64, the mean of the 35
/// Mariana primary melts' modelled pressures of Kelley et al. 2010 Electronic
/// Appendix 4 (arc-basalts.md section 2, 0.98-2.68 GPa), inside Schmidt &
/// Jagoutz 2017's "mostly 1.0-2.5 GPa".
pub const P_TOP_GPA: f64 = 1.64;

impl Default for Wedge {
    /// The Nicaragua wedge: slab descent 63 km/Ma (Hacker 2008 Table 3), the
    /// `H_FLUXED_KM` layer, fluxed mantle entering at the arc's slab pressure
    /// and melting to `P_TOP_GPA`, modal cpx 17% (Katz et al. 2003's arc test),
    /// the batch melt, `Sets::DEFAULT`; the column's pressure step is 0.01 GPa
    /// (judgment: `the_column_step_is_converged` checks it against 0.002).
    fn default() -> Wedge {
        Wedge {
            v_km_myr: 63.0,
            h_km: H_FLUXED_KM,
            p_deep_gpa: P_ARC_GPA,
            p_top_gpa: P_TOP_GPA,
            m_cpx: 0.17,
            dp_gpa: 0.01,
            extraction: Extraction::Batch,
            sets: Sets::DEFAULT,
        }
    }
}

/// Depleted MORB mantle, Hacker 2008 Table 1 "DMM" (Workman & Hart 2005's
/// depleted MORB mantle; wt%, p. 2, slab-water.md; no Cr2O3, MnO or K2O
/// printed, the eight total 99.1): the mantle a wedge is made of when it
/// has already lost the MORB the ridge took.
pub const DMM_HACKER: [(Ox, f64); 7] = [
    (Ox::SiO2, 44.7),
    (Ox::TiO2, 0.1),
    (Ox::Al2O3, 4.0),
    (Ox::FeO, 8.2),
    (Ox::MgO, 38.7),
    (Ox::CaO, 3.2),
    (Ox::Na2O, 0.2),
];

/// Hirschmann et al. 1998 (J. Petrology 39: 1091) Table 2 (p. 1097), the
/// much more depleted peridotite DMM1 of Wasylenki et al. 1996
/// (peridotite-melts.md section 4; wt%, total 99.95; no MnO or K2O reported).
pub const DMM1: [(Ox, f64); 8] = [
    (Ox::SiO2, 44.65),
    (Ox::TiO2, 0.04),
    (Ox::Al2O3, 2.37),
    (Ox::Cr2O3, 0.40),
    (Ox::FeO, 8.15),
    (Ox::MgO, 42.14),
    (Ox::CaO, 2.14),
    (Ox::Na2O, 0.06),
];

/// Modal cpx of DMM1: Katz's cpx-out melt fraction F = M_cpx / (r1 + r2 P)
/// (Eqs. 6-7) at 1 GPa inverted for the experimental cpx-out of 8-10% melting
/// (Wasylenki et al. 1996, via Hirschmann et al. 1998 p. 1098 in
/// peridotite-melts.md section 4), the middle 9%: 0.09 x (0.50 + 0.08).
pub const M_CPX_DMM1: f64 = 0.09 * (katz::R1 + katz::R2);

/// The arc's primary melt.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Arc {
    /// Melt fraction at the top of the column (mass).
    pub f: f64,
    /// The primary melt, oxide wt% summing to 100 with its H2O (the ten
    /// `primary` oxides, iron all FeO, plus H2O).
    pub primary: Oxides,
    /// Temperature at the top of the column, C.
    pub t_melt_c: f64,
    /// Pressure of the melt (the top of the column), GPa.
    pub p_gpa: f64,
    /// Where the mantle first melts, GPa (None if it never does).
    pub p_onset_gpa: Option<f64>,
    /// Bulk water of the fluxed mantle, mass fraction.
    pub x_bulk: f64,
    /// Water in the primary melt, wt%.
    pub h2o_wt: f64,
}

impl Arc {
    /// The melt's TAS name on a volatile-free basis (`name::tas`).
    pub fn tas(&self) -> super::name::Tas {
        super::name::tas(&self.primary)
    }

    /// Whether the mantle melted at all.
    pub fn melts(&self) -> bool {
        self.f > 0.0
    }
}

/// Add `h2o_wt` to a ten-oxide melt of 100 wt% so the whole totals 100.
fn wet(dry: &Oxides, h2o_wt: f64) -> Oxides {
    let mut w = dry.0;
    for v in w.iter_mut() {
        *v *= (100.0 - h2o_wt) / 100.0;
    }
    w[Ox::H2O as usize] = h2o_wt;
    Oxides(w)
}

/// Water in the pooled melt of a column, wt%: each step's melt takes the
/// residue's water by Katz's batch partitioning (Eq. 18, D = 0.01) as
/// `primary::pooled_melt` does for the oxides, capped at saturation at the
/// step's pressure (Section 2.2); the rest stays in the residue.
fn pooled_h2o_wt(x_bulk: f64, path: &[(f64, f64)]) -> f64 {
    let mut res = 100.0 * x_bulk;
    let mut pool = 0.0;
    let mut f_done = 0.0f64;
    for w in path.windows(2) {
        let (p0, f0) = w[0];
        let (p1, f1) = w[1];
        let df = f1 - f0;
        if df <= 0.0 || f_done >= 1.0 {
            continue;
        }
        let x = (df / (1.0 - f_done)).min(1.0);
        let inc = (res / (katz::D_H2O + x * (1.0 - katz::D_H2O))).min(melt::x_sat(0.5 * (p0 + p1)));
        pool += df * inc;
        res = if x < 1.0 { ((res - x * inc) / (1.0 - x)).max(0.0) } else { 0.0 };
        f_done += df;
    }
    if f_done > 0.0 { pool / f_done } else { 0.0 }
}

/// Arc magmatism: a wedge of mantle (`source`, its ten oxides) at potential
/// temperature `t_p_c` is fluxed by `slab_water_flux` (Tg per million years
/// per metre of trench, as `Dehyd` and Abers et al. 2020 report it), rises
/// from `wedge.p_deep_gpa` to `wedge.p_top_gpa` on Katz's wet isentrope
/// (`melt::rise`, batch), and the melt at the top (or all depths pooled,
/// `Extraction`) is the primary arc melt with the water it dissolved.
/// A mantle that does not melt returns `f = 0` and an empty analysis.
pub fn arc(t_p_c: f64, slab_water_flux: f64, source: &Oxides, wedge: &Wedge) -> Arc {
    let x_bulk = bulk_water(slab_water_flux, wedge.v_km_myr, wedge.h_km);
    arc_from_bulk_water(t_p_c, x_bulk, source, wedge)
}

/// `arc` from the wedge's bulk water (mass fraction) itself.
pub fn arc_from_bulk_water(t_p_c: f64, x_bulk: f64, source: &Oxides, wedge: &Wedge) -> Arc {
    let r = melt::rise(t_p_c, x_bulk, wedge.m_cpx, wedge.p_deep_gpa, wedge.p_top_gpa, wedge.dp_gpa);
    let top = r.top();
    if r.p_onset.is_none() || top.f <= 0.0 {
        return Arc { f: 0.0, primary: Oxides::default(), t_melt_c: top.t, p_gpa: top.p, p_onset_gpa: r.p_onset, x_bulk, h2o_wt: 0.0 };
    }
    let (dry, h2o) = match wedge.extraction {
        Extraction::Batch => (primary::batch_melt_with(source, top.p, top.f, wedge.sets), melt::x_melt(top.p, top.f, x_bulk)),
        Extraction::Pooled => {
            let path: Vec<(f64, f64)> = r.path.iter().map(|s| (s.p, s.f)).collect();
            (primary::pooled_melt_with(source, &path, wedge.sets).melt_oxides(), pooled_h2o_wt(x_bulk, &path))
        }
    };
    Arc { f: top.f, primary: wet(&dry, h2o), t_melt_c: top.t, p_gpa: top.p, p_onset_gpa: r.p_onset, x_bulk, h2o_wt: h2o }
}

// ---------------------------------------------------------------------------
// 3. In whole moles
// ---------------------------------------------------------------------------

/// A parcel of wedge mantle that melted, in whole moles, with the slab's
/// water on the book.
#[derive(Clone, Debug, PartialEq)]
pub struct ArcParcel {
    pub arc: Arc,
    /// The mantle, as whole moles of its ten oxides' elements.
    pub source: Glass,
    /// The slab's water that entered it (H and O).
    pub water: Glass,
    /// The melt, water included.
    pub melt: Glass,
    /// What is left: `source + water - melt`, element by element, exactly.
    pub residue: Glass,
    /// The wedge's sulphide in the melting (`Some` when `arc_parcel_traced` was given an S).
    pub sulphide: Option<primary::SulphideRun>,
}

/// H2O as whole moles of `mol` formula units.
fn water_glass(mol: i64) -> Glass {
    let mut g = Glass::default();
    g.el[El::H as usize] = 2 * mol;
    g.el[El::O as usize] = mol;
    g
}

/// Whether the slab's fluid adds trace elements (B, Li, Pb, Cu...) to the wedge's
/// melt in `arc_parcel_traced`: NO. The wedge's traces are the mantle's alone
/// (`primary::pooled_melt_traces` / `batch_melt_traces`). Two things are missing,
/// neither guessed: the slab's own trace content (`altered_crust` is oxides and
/// water: the model has no trace content for the subducting crust) and a
/// fluid/rock D for the dehydrating slab (`trace.rs` holds fluid/MELT D's of
/// granitic and andesitic melts at 600-1100 C, 50-350 MPa; applied to eclogite and
/// its fluid at 2-4 GPa they would be a different partition, not an extrapolation
/// of the same one). The arc's primary melt is therefore a LOWER bound in the
/// fluid-mobile elements (B, Li, Pb, Cu, Cl, F, Au, Sn).
pub const SLAB_FLUID_ADDS_TRACES: bool = false;

/// The traces of the arc melt of `c0` (ppm) for the wedge as `arc_from_bulk_water`
/// melts its oxides (the same rise, the same extraction, the same anchor sets);
/// `None` where the mantle does not melt. With `s_src` (the wedge's S, ppm) the melt also
/// takes the sulphide's S and Cu, Ag, Au, Pb, Co take its D's (`primary::pooled_melt_sulphide`,
/// `batch_melt_sulphide`, at the rise's own temperatures).
fn arc_melt_traces(t_p_c: f64, x_bulk: f64, source: &Oxides, c0: &TraceVec, s_src: Option<f64>, wedge: &Wedge) -> Option<(TraceVec, Option<primary::SulphideRun>)> {
    let r = melt::rise(t_p_c, x_bulk, wedge.m_cpx, wedge.p_deep_gpa, wedge.p_top_gpa, wedge.dp_gpa);
    let top = r.top();
    if r.p_onset.is_none() || top.f <= 0.0 {
        return None;
    }
    let table = TraceTable::new(wedge.sets);
    Some(match (wedge.extraction, s_src) {
        (Extraction::Batch, None) => (primary::batch_melt_traces(&table, c0, top.p, top.f), None),
        (Extraction::Batch, Some(s)) => {
            let (c, run) = primary::batch_melt_sulphide(&table, source, c0, s, top.p, top.t, top.f, wedge.sets);
            (c, Some(run))
        }
        (Extraction::Pooled, None) => {
            let path: Vec<(f64, f64)> = r.path.iter().map(|s| (s.p, s.f)).collect();
            (primary::pooled_melt_traces_with(&table, c0, &path).melt, None)
        }
        (Extraction::Pooled, Some(s)) => {
            let path: Vec<(f64, f64)> = r.path.iter().map(|s| (s.p, s.f)).collect();
            let temps: Vec<f64> = r.path.iter().map(|s| s.t).collect();
            let (_, pt, run) = primary::pooled_melt_sulphide(&table, source, c0, s, &path, &temps, wedge.sets);
            (pt.melt, Some(run))
        }
    })
}

/// `arc` for `mass_g` grams of mantle, in whole moles. The source's ten
/// oxides are rounded to moles (`primary::element_moles`) and the slab's water
/// is `x_bulk x mass_g` grams in whole H2O; the melt is `f x mass_g` grams,
/// its water in whole H2O and its oxides in whole moles, never more of an
/// element than the source and the water hold; the residue is the integer
/// difference, so source + water = melt + residue exactly. The residue keeps
/// the water the melt did not take (Katz's D = 0.01 share and anything above
/// saturation). The ten oxides and the water only: `arc_parcel_traced` adds
/// the traces.
pub fn arc_parcel(t_p_c: f64, slab_water_flux: f64, source: &Oxides, wedge: &Wedge, mass_g: f64) -> ArcParcel {
    arc_parcel_traced(t_p_c, slab_water_flux, source, &[], wedge, mass_g)
}

/// `arc_parcel` with the wedge's trace elements (`source_ppm`: ppm by weight of the
/// twelve, of the WEDGE's mantle: `mantle::silicate_trace_source` for a fresh
/// mantle, `primary::trace_ppm_of` the ridge residue for a depleted one): the
/// melt takes them by the residue's mineral D's (`primary::batch_melt_traces` or
/// `pooled_melt_traces_with`, per the wedge's extraction), in whole moles, the
/// melt's never more than the source's, the residue the integer difference.
/// The slab fluid adds none (`SLAB_FLUID_ADDS_TRACES`). The trace moles are
/// counted on the dry melt's mass, as the oxides are. With `source_ppm` empty it
/// is `arc_parcel`, exactly.
///
/// SULPHIDE (11-26). An `(El::S, ppm)` entry in `source_ppm` (the WEDGE's S: the fresh mantle's, or
/// `primary::s_ppm_of` a ridge's residue; the traces' own reading skips it) holds that S as
/// residual sulphide: the melt dissolves it up to `primary::scss_ppm` at the melt's own T, P and
/// composition until it is exhausted, Cu, Ag, Au, Pb, Co partition into what is left by Kiseeva et
/// al.'s D's, and the S is in the melt's `El::S` moles (whole, never more than the wedge holds),
/// where `crust::differentiate_melt` counts it with the S it adds itself (`ARC_S_PPM`). The slab
/// brings no S here (`SLAB_FLUID_ADDS_TRACES`). `ArcParcel::sulphide` has the F of exhaustion.
/// Without an S the parcel is the one of before, exactly.
pub fn arc_parcel_traced(t_p_c: f64, slab_water_flux: f64, source: &Oxides, source_ppm: &[(El, f64)], wedge: &Wedge, mass_g: f64) -> ArcParcel {
    let a = arc(t_p_c, slab_water_flux, source, wedge);
    let mut src = primary::element_moles(&primary::source_vector(source), mass_g);
    let c0 = if source_ppm.is_empty() { None } else { Some(primary::trace_source(source, source_ppm)) };
    let s_src = primary::source_s_ppm(source_ppm);
    let s_tr = c0.as_ref().map(|c| primary::trace_moles(c, mass_g));
    if let Some(t) = &s_tr {
        for k in 0..src.len() {
            src[k] += t[k];
        }
    }
    if let Some(s) = s_src {
        src[El::S as usize] += primary::s_moles(s, mass_g);
    }
    let mut sulphide = None;
    let water_mol = libm::round(a.x_bulk * mass_g / Ox::H2O.molar_mass()) as i64;
    let water = water_glass(water_mol);
    let mut melt = [0i64; crate::world::matter::N_EL];
    if a.melts() {
        let melt_g = mass_g * a.f;
        let dry = primary::source_vector(&a.primary);
        melt = primary::element_moles(&dry, melt_g * (100.0 - a.h2o_wt) / 100.0);
        let h2o_mol = (libm::round(melt_g * a.h2o_wt / 100.0 / Ox::H2O.molar_mass()) as i64).min(water_mol);
        let w = water_glass(h2o_mol);
        for k in 0..melt.len() {
            melt[k] += w.el[k];
        }
        if let (Some(c), Some(t)) = (&c0, &s_tr) {
            if let Some((cm, run)) = arc_melt_traces(t_p_c, a.x_bulk, source, c, s_src, wedge) {
                let dry_g = melt_g * (100.0 - a.h2o_wt) / 100.0;
                let m_tr = primary::trace_moles(&cm, dry_g);
                for k in 0..melt.len() {
                    melt[k] += m_tr[k].min(t[k]);
                }
                if let Some(run) = run {
                    melt[El::S as usize] += primary::s_moles(run.s_melt_ppm, dry_g);
                    sulphide = Some(run);
                }
            }
        }
    }
    let mut residue = [0i64; crate::world::matter::N_EL];
    for k in 0..melt.len() {
        melt[k] = melt[k].min(src[k] + water.el[k]);
        residue[k] = src[k] + water.el[k] - melt[k];
    }
    ArcParcel {
        arc: a,
        source: Glass { el: src, fe3: 0 },
        water,
        melt: Glass { el: melt, fe3: 0 },
        residue: Glass { el: residue, fe3: 0 },
        sulphide,
    }
}

#[cfg(test)]
#[path = "../../../tests/world/chem/arc__tests.rs"]
mod tests;
