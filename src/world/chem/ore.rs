//! Seafloor hydrothermal ore: hot vent fluid mixing with cold seawater lays
//! down anhydrite and the metal sulphides of a black-smoker chimney, the first
//! stage of a volcanogenic massive sulphide (VMS) deposit.
//!
//! WHAT IS MODELLED. One parcel of end-member vent fluid (the 21 N East
//! Pacific Rise fluid of `deposit.rs`, with the Cu and Zn of the same Von Damm
//! table) is mixed, step by step, with more and more cold seawater: a mixing
//! line from `ratio` 0 (pure vent fluid) to a seawater-dominated mixture. At
//! each step the temperature is the mass-weighted mean (equal heat capacity,
//! no heat of reaction: the task's "T mass-weighted"), the water is
//! speciated, the saturation of anhydrite, pyrrhotite, sphalerite and
//! chalcopyrite is computed, and each mineral that is supersaturated is
//! precipitated in whole moles to saturation (greatest saturation index
//! first, repeatedly). What precipitates at which temperature is the zoning.
//!
//! COPPER AND ZINC STAY IN A SIDE LEDGER (for now). The cosmos's element book
//! (`matter::El`) now has Cu, Zn and Pb (with Li, Be, B, F, Co, Zr, Ag, Sn and
//! Au: twelve traces, carried through the sky, the core and the silicate
//! `mantle::silicate_stock`), but the realm's melts and layers do not carry
//! them: a world's mantle reaches the ridge as oxide wt% (`mantle::
//! silicate_oxides`, which has no Cu or Zn column) and every glass, layer and
//! `Book` a melt makes is built from those oxides, so the rock a vent leaches
//! holds no Cu or Zn to draw from. So this module still keeps them in a
//! separate exact trace ledger: whole moles in the vent fluid (`Pool::cu`,
//! `zn`), in the deposit (`Deposit::chalcopyrite`, `sphalerite`) and in nothing
//! else; `vent_mixing` conserves them exactly and the tests prove it.
//! Chalcopyrite and sphalerite are therefore NOT `phase::Phase`s: they are the
//! module-local `Precip` minerals, each with its Fe and S share in the main book
//! and its Cu or Zn share in the trace ledger. Pyrrhotite (FeS) and anhydrite
//! are ordinary phases (`Phase::Pyrrhotite` is new with this module;
//! `reaction.rs` has its reactions). The deposit's main-book elements plus the
//! water's plus the sea's are the same sum before and after, exactly. Cu and Zn
//! move into the main book when the melts carry them (TODO: a world's
//! silicate holds them, `mantle::silicate_trace_ppm`, but ridge melting needs
//! their partition between melt and residue, which no read source gives, and
//! `Ox` has no CuO or ZnO); until then their source (the rock that the fluid
//! leached them from) is the one flow the book cannot see, and
//! `ore_from_vents` reports it. The atomic weights are the book's now
//! (`oxide::aw::CU`, `aw::ZN`).
//!
//! LEAD is skipped: Pb is an `El` now, but a third ledger would add a mineral
//! (galena, LLNL line 12516) with only Von Damm's Pb in nmol/kg to feed it
//! (Table 2c; 183-359 for the 21 N vents).
//!
//! Sources:
//!  * `hydrothermal.md`: Von Damm 1990 Tables 2a-2c (end-member fluids). Its
//!    Cu and Zn columns, which the extract lists as "image only", are read
//!    here from the page image raw-K/vd1990-12.png (Table 2c, p. 184): 21 N
//!    EPR NGS/OBS/SW/HG Cu < 0.02, 35.00, 9.70, 44.00 and Zn 40, 106, 89, 104
//!    umol/kg. The pH, alkalinity and total CO2 of the 21 N vents are read
//!    from raw-K/vd1990-10.png (Table 2b, p. 182): pH 3.8, 3.4, 3.6, 3.3,
//!    Alk_T -0.19, -0.40, -0.30, -0.50 meq/kg, total CO2 5.72 mmol/kg for the
//!    field; the seawater row (extract's Table 2b) has pH 7.8. Tivey 2007
//!    (Oceanography 20(1): 50) gives the anhydrite onset (>~150 C) and the
//!    chimney description. Both are one reading of a scan.
//!  * `vms.md` (this module's benchmark source): USGS SIR 2010-5070-C (Galley
//!    et al. 2007, Haymon 1983 and Mosier et al. 2009 as it quotes them) and
//!    Tivey 2007's chimney zoning, as read.
//!  * `raw-J/phreeqc3_master_llnl.dat` (LLNL thermo.com V8 R6 as USGS
//!    phreeqc3 ships it): every equilibrium constant below is that file's
//!    `-analytic` expression (log10 K = A1 + A2 T + A3/T + A4 log10 T +
//!    A5/T^2, the five-term form `weather.rs` also evaluates; its own
//!    `analytic` is private, so this module has a copy), each with the line of
//!    its entry; and its `LLNL_AQUEOUS_MODEL_PARAMETERS` block (Debye-Hueckel
//!    A, B and B-dot at 0.01-300 C) with each species' own `-llnl_gamma` ion
//!    size, which is the B-dot activity model the file's constants were
//!    fitted with (the Davies of `weather.rs` is for rain).
//!    `raw-F/ciaaw-abridged.html`: Cu 63.546 and Zn 65.38 (CIAAW abridged
//!    2024; now `oxide::aw::CU` and `aw::ZN`). `raw-F/robie-hemingway.txt` Table 2:
//!    chalcopyrite V 43.92 (line 822), sphalerite 23.83 (938), troilite FeS
//!    18.20 (844) cm3/mol.
//!
//! SPECIATION. Free ions Na+, K+, Ca++, Mg++, Cl-, SO4--, HS-, Fe++, Zn++,
//! Cu+, Mn++, HCO3- and H+, and these LLNL species made of them: OH-, H2S,
//! HSO4-, NaCl, KCl, NaSO4-, CaSO4, MgSO4, CaCl+, CaCl2, MgCl+, FeCl+, FeCl2,
//! MnCl+, ZnCl+, ZnCl2, ZnCl3-, ZnCl4--, CuCl2-, CuCl3--, CO2(aq), CO3--.
//! LLNL defines NO metal bisulphide complex of Fe, Zn or Cu (only Co's, lines
//! 2740 and 2794), so none is included: the metals are held as free ions and
//! chloride complexes. Copper is Cu(I): LLNL's own `CuFeS2 + 2 H+ = Cu++ +
//! Fe++ + 2 HS-` is added to its `Cu++ + 0.5 H2O = Cu+ + H+ + 0.25 O2` (line
//! 960), which dissolves chalcopyrite to Cu+ and needs an oxygen activity
//! (see REDOX).
//!
//! REDOX. LLNL writes sulphide as HS- made from sulphate and O2 (line 720),
//! and pyrite through sulphate (line 15039), so a redox state is needed.
//! judgment: the pyrite-pyrrhotite buffer, from the file's own entries: the
//! pyrite reaction with the HS- entry substituted for sulphate is FeS2 + H2O
//! = Fe++ + 2 HS- + 0.5 O2, and with pyrrhotite's FeS + H+ = Fe++ + HS- both
//! saturated, a(O2)^0.5 = K_py' / (K_po a(H+) a(HS-)); `log_a_o2` evaluates
//! it (about -37 at 300 C, the sulphide-rich fluid's range). Under that buffer
//! pyrite and pyrrhotite are saturated together (their saturation indices are
//! equal by construction), so the iron sulphide that is booked is pyrrhotite,
//! as the task asks; the source's pyrite and marcasite outer rind is the same
//! iron sulphide (the source says the inner wall's pyrrhotite is replaced by
//! pyrite as the chimney grows). Sulphate is not reduced and sulphide is not
//! oxidised (judgment: the exchange is kinetically slow below ~250 C, and the
//! end-member has no sulphate); the two are kept apart in `Pool::s_sulfide`.
//!
//! PH. The mixture's pH is solved from the charge balance of all species plus
//! one extra term, `Pool::charge_mol`, the net charge of what the vector and
//! the table do not hold (Br, F, Sr in seawater, and the measuring error of
//! the end-member, a few mmol/kg of unbalanced cation charge). judgment: it
//! is calibrated once for each pool so that the pool reproduces its measured
//! pH at 25 C (the mean of the four vents' for the fluid, 3.525; 7.8 for
//! seawater) and then travels with the water, conserved, as an extensive
//! quantity.
//!
//! LIMITS, said once. (1) The LLNL fits are valid 0-300 C and are held at 300
//! C above it (the vent is 350-355 C): the top of the mixing line is the 300
//! C chemistry. (2) log K are at saturation pressure; the seafloor is about
//! 250 bar, and no pressure term is applied. (3) Water activity is 1. (4)
//! LLNL has no temperature dependence for the Cu(I) chlorides (`-delta_H 0`,
//! lines 3040 and 3046): their log K are held at their 25 C values, so the
//! temperature dependence of copper's solubility in this model comes from
//! the other terms alone. The tests print the chalcopyrite saturation of each
//! measured 21 N vent at its own temperature and Cu: the three 350-355 C
//! vents (Cu 9.7-44 umol/kg) come out 0.2-0.5 log units under saturation, the
//! 273 C vent (Cu < 0.02) 2.3 log units under, i.e. the model's copper
//! solubility falls less steeply with temperature than the measured one.
//! (5) No solid solution (Fe in sphalerite, the iron-rich sphalerite and
//! wurtzite the source describes), no isocubanite, bornite or marcasite, no
//! dissolution of earlier precipitate (zone refining), no kinetics, no
//! silica, barite or caminite. (6) The mixing line is one parcel; how much of
//! the vent flow passes through the chimney wall and how much leaves in the
//! plume is a flow question the chemistry does not answer (`PLUME_LOSS`
//! carries the source's statement of it). Transcendentals go through `libm`
//! only.

use super::deposit::{end_member, mass_kg, vent_exchange_with, DepositError, VentExchange, EPR_21N};
use super::layer::{Layer, LayerError, Origin};
use super::oxide::aw;
use super::phase::{molar_mass, molar_volume, Phase};
use super::reaction::{apply, by_name, ReactionError};
use crate::world::matter::{El, N_EL};
use libm::{exp10, log10, round, sqrt};

// ---------------------------------------------------------------------------
// Errors
// ---------------------------------------------------------------------------

/// What can go wrong. Whatever it is, nothing has been changed.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum OreError {
    /// An argument out of range; the string says which.
    Input(&'static str),
    /// The speciation did not converge or found no pH.
    NoSpeciation,
    /// The sea holds less water than the mixing path asks of it.
    ShortSea,
    /// A mole count would leave an `i64`, or a precipitate would take more
    /// than the solution holds.
    Overflow,
    Deposit(DepositError),
    Reaction(ReactionError),
    Layer(LayerError),
}

impl std::fmt::Display for OreError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match *self {
            OreError::Input(s) => write!(f, "{s}"),
            OreError::NoSpeciation => write!(f, "the water could not be speciated"),
            OreError::ShortSea => write!(f, "the sea holds less water than the mixing path needs"),
            OreError::Overflow => write!(f, "integer overflow in the ore book"),
            OreError::Deposit(e) => write!(f, "{e}"),
            OreError::Reaction(e) => write!(f, "{e}"),
            OreError::Layer(e) => write!(f, "invalid layer: {e}"),
        }
    }
}

impl std::error::Error for OreError {}

impl From<DepositError> for OreError {
    fn from(e: DepositError) -> Self {
        OreError::Deposit(e)
    }
}
impl From<ReactionError> for OreError {
    fn from(e: ReactionError) -> Self {
        OreError::Reaction(e)
    }
}
impl From<LayerError> for OreError {
    fn from(e: LayerError) -> Self {
        OreError::Layer(e)
    }
}

// ---------------------------------------------------------------------------
// LLNL data
// ---------------------------------------------------------------------------

/// One LLNL entry: the line of `phreeqc3_master_llnl.dat` it starts on, its
/// log10 K at 25 C, and its five-term `-analytic` where the file prints one.
#[derive(Clone, Copy, Debug)]
pub struct Llnl {
    pub line: u32,
    pub log_k: f64,
    pub an: Option<[f64; 5]>,
}

/// LLNL's fits are valid 0-300 C (`-Range: 0-300`).
pub const T_FIT_MAX_K: f64 = 273.15 + 300.0;
/// judgment: the grids and fits start at 0 C; colder water is held there.
pub const T_FIT_MIN_K: f64 = 273.15;

impl Llnl {
    /// log10 K at `t_k`, held inside the fit's range.
    pub fn log_k(&self, t_k: f64) -> f64 {
        let t = t_k.clamp(T_FIT_MIN_K, T_FIT_MAX_K);
        match self.an {
            Some(a) => a[0] + a[1] * t + a[2] / t + a[3] * log10(t) + a[4] / (t * t),
            None => self.log_k,
        }
    }
}

// Minerals and redox couples (reaction as the file writes it, then the line).
/// CaSO4 = Ca+2 + SO4-2 (Anhydrite).
pub const L_ANHYDRITE: Llnl = Llnl { line: 10102, log_k: -4.3064, an: Some([-209.86, -0.078823, 5096.9, 85.642, 79.594]) };
/// FeS + H+ = Fe+2 + HS- (Pyrrhotite).
pub const L_PYRRHOTITE: Llnl = Llnl { line: 15075, log_k: -3.7193, an: Some([-157.85, -0.052258, 3971.1, 63.195, 62.012]) };
/// FeS2 + H2O = 0.25 H+ + 0.25 SO4-2 + Fe+2 + 1.75 HS- (Pyrite).
pub const L_PYRITE: Llnl = Llnl { line: 15039, log_k: -24.6534, an: Some([-241.95, -0.087948, -629.11, 99.248, -9.7454]) };
/// CuFeS2 + 2 H+ = Cu+2 + Fe+2 + 2 HS- (Chalcopyrite).
pub const L_CHALCOPYRITE: Llnl = Llnl { line: 11223, log_k: -32.5638, an: Some([-315.75, -0.098947, 834.0, 125.22, 13.106]) };
/// ZnS + H+ = HS- + Zn+2 (Sphalerite).
pub const L_SPHALERITE: Llnl = Llnl { line: 15747, log_k: -11.44, an: Some([-154.97, -0.048953, 1785.0, 61.472, 27.899]) };
/// Cu+2 + 0.5 H2O = Cu+ + H+ + 0.25 O2.
pub const L_CU_REDOX: Llnl = Llnl { line: 960, log_k: -18.7704, an: Some([37.909, 0.013731, -8150.6, -13.508, -127.19]) };
/// SO4-2 + H+ = HS- + 2 O2 (the entry that defines HS-).
pub const L_HS_REDOX: Llnl = Llnl { line: 720, log_k: -138.3169, an: Some([26.251, 0.039525, -45443.0, -11.107, 318430.0]) };

// Aqueous species, as formed from the master ions (H2O = OH- + H+ and HCO3- =
// CO3-2 + H+ as the file writes them, K for the dissociation).
const L_OH: Llnl = Llnl { line: 6437, log_k: -13.9951, an: Some([-67.506, -0.030619, -1990.1, 28.004, -31.033]) };
const L_H2S: Llnl = Llnl { line: 4335, log_k: 6.9877, an: Some([39.283, 0.028727, 1347.7, -18.331, 21.018]) };
const L_HSO4: Llnl = Llnl { line: 4599, log_k: 1.9791, an: Some([49.619, 0.030368, -1155.8, -21.335, -18.051]) };
const L_NACL: Llnl = Llnl { line: 5733, log_k: -0.777, an: Some([113.98, 0.036386, -3084.7, -46.571, -48.167]) };
const L_KCL: Llnl = Llnl { line: 4909, log_k: -1.4946, an: Some([136.5, 0.038405, -4401.4, -54.421, -68.721]) };
const L_NASO4: Llnl = Llnl { line: 5799, log_k: 0.82, an: None };
const L_CASO4: Llnl = Llnl { line: 2204, log_k: 2.1111, an: Some([286.18, 0.084084, -7688.0, -114.49, -120.05]) };
const L_MGSO4: Llnl = Llnl { line: 5487, log_k: 2.4117, an: Some([179.94, 0.064715, -4731.4, -73.123, -80.408]) };
const L_CACL: Llnl = Llnl { line: 2136, log_k: -0.6956, an: Some([81.498, 0.038387, -1376.3, -35.968, -21.501]) };
const L_CACL2: Llnl = Llnl { line: 2144, log_k: -0.6436, an: Some([181.78, 0.07691, -3108.8, -78.76, -48.563]) };
const L_MGCL: Llnl = Llnl { line: 5437, log_k: -0.1349, an: Some([43.363, 0.032858, 118.78, -21.688, 1.8403]) };
const L_FECL: Llnl = Llnl { line: 3941, log_k: -0.1605, an: Some([82.435, 0.037755, -1476.5, -35.918, -23.064]) };
const L_FECL2: Llnl = Llnl { line: 3957, log_k: -2.4541, an: Some([191.71, 0.07807, -4104.8, -82.292, -64.108]) };
const L_MNCL: Llnl = Llnl { line: 5561, log_k: 0.3013, an: Some([87.072, 0.040361, -2178.6, -36.966, -34.022]) };
const L_ZNCL: Llnl = Llnl { line: 9507, log_k: 0.1986, an: Some([112.35, 0.044461, -4166.2, -45.023, -65.042]) };
const L_ZNCL2: Llnl = Llnl { line: 9515, log_k: 0.2507, an: Some([178.24, 0.075733, -4625.1, -74.77, -72.224]) };
const L_ZNCL3: Llnl = Llnl { line: 9523, log_k: -0.0198, an: Some([138.89, 0.074712, -2152.7, -62.2, -33.633]) };
const L_ZNCL4: Llnl = Llnl { line: 9531, log_k: 0.8605, an: Some([84.294, 0.070021, 391.5, -42.664, 6.0834]) };
/// 2 Cl- + Cu+ = CuCl2-: LLNL prints log_k 4.8212 and `-delta_H 0` (no
/// temperature dependence), line 3040.
const L_CUCL2: Llnl = Llnl { line: 3040, log_k: 4.8212, an: None };
/// 3 Cl- + Cu+ = CuCl3-2: log_k 5.6289, no temperature dependence, line 3046.
const L_CUCL3: Llnl = Llnl { line: 3046, log_k: 5.6289, an: None };
const L_CO2: Llnl = Llnl { line: 2084, log_k: 6.3447, an: Some([-10.534, 0.021746, 2521.6, 0.79125, 39.351]) };
const L_CO3: Llnl = Llnl { line: 2092, log_k: -10.3288, an: Some([-69.958, -0.033526, -70.846, 28.224, -1.0849]) };

/// `LLNL_AQUEOUS_MODEL_PARAMETERS` (file lines 22-37): the temperature grid, C.
const DH_T_C: [f64; 8] = [0.01, 25.0, 60.0, 100.0, 150.0, 200.0, 250.0, 300.0];
/// Debye-Hueckel A (kg^0.5 mol^-0.5).
const DH_A: [f64; 8] = [0.4939, 0.5114, 0.5465, 0.5995, 0.6855, 0.7994, 0.9593, 1.218];
/// Debye-Hueckel B (kg^0.5 mol^-0.5 per Angstrom).
const DH_B: [f64; 8] = [0.3253, 0.3288, 0.3346, 0.3421, 0.3525, 0.3639, 0.3766, 0.3925];
/// B-dot.
const DH_BDOT: [f64; 8] = [0.0374, 0.041, 0.0438, 0.046, 0.047, 0.047, 0.034, 0.0];
/// Drummond (1981) coefficients (C, F, G, E, H) of ln gamma(CO2) = C + F T +
/// G/T x I - (E + H T) I/(I+1), the file's `-co2_coefs`.
const CO2_COEFS: [f64; 5] = [-1.0312, 0.0012806, 255.9, 0.4445, -0.001606];

/// Linear interpolation on the file's grid, as the manual (p. 119) says
/// PHREEQC does.
fn interp_grid(t_k: f64, v: &[f64; 8]) -> f64 {
    let t = (t_k - 273.15).clamp(DH_T_C[0], DH_T_C[7]);
    for i in 0..7 {
        if t <= DH_T_C[i + 1] {
            let f = (t - DH_T_C[i]) / (DH_T_C[i + 1] - DH_T_C[i]);
            return v[i] + f * (v[i + 1] - v[i]);
        }
    }
    v[7]
}

#[derive(Clone, Copy)]
struct Dh {
    a: f64,
    b: f64,
    bdot: f64,
    t_k: f64,
}

fn dh_at(t_k: f64) -> Dh {
    Dh { a: interp_grid(t_k, &DH_A), b: interp_grid(t_k, &DH_B), bdot: interp_grid(t_k, &DH_BDOT), t_k }
}

/// log10 activity coefficient of an ion or neutral of charge `z` and ion size
/// `a0` (Angstrom): the LLNL B-dot expression, log gamma = -A z^2 sqrt(I) /
/// (1 + a0 B sqrt(I)) + B-dot I (PHREEQC manual p. 119); a neutral species
/// takes B-dot I.
fn log_gamma(z: f64, a0: f64, i: f64, d: &Dh) -> f64 {
    let si = sqrt(i);
    -d.a * z * z * si / (1.0 + a0 * d.b * si) + d.bdot * i
}

/// log10 gamma of CO2(aq): the Drummond expression of the file (natural log
/// there).
fn log_gamma_co2(i: f64, d: &Dh) -> f64 {
    let c = CO2_COEFS;
    let ln_g = c[0] + c[1] * d.t_k + c[2] / d.t_k * i - (c[3] + c[4] * d.t_k) * i / (i + 1.0);
    ln_g / std::f64::consts::LN_10
}

// ---------------------------------------------------------------------------
// Aqueous species
// ---------------------------------------------------------------------------

/// Master species, in the order of every `[f64; N_M]`.
pub const N_M: usize = 12;
const NA: usize = 0;
const K: usize = 1;
const CA: usize = 2;
const MG: usize = 3;
const CL: usize = 4;
const SO4: usize = 5;
const HS: usize = 6;
const FE: usize = 7;
const ZN: usize = 8;
const CU: usize = 9;
const MN: usize = 10;
const HCO3: usize = 11;

/// Charges of the masters.
const Z_M: [f64; N_M] = [1.0, 1.0, 2.0, 2.0, -1.0, -2.0, -1.0, 2.0, 2.0, 1.0, 2.0, -1.0];
/// `-llnl_gamma` ion sizes of the masters, Angstrom (file lines 517, 472, 339,
/// 497, 354, 601, 720, 408, 701, 960, 502, 438).
const A0_M: [f64; N_M] = [4.0, 3.0, 6.0, 8.0, 3.0, 4.0, 3.5, 6.0, 6.0, 4.0, 6.0, 4.0];
/// H+: `-llnl_gamma 9` (line 423).
const A0_H: f64 = 9.0;

/// One species made of at most two masters and H+: activity = K x a1^n1 x
/// a2^n2 x aH^nh (nh = -1 for a dissociation that frees H+).
#[derive(Clone, Copy)]
struct Cx {
    name: &'static str,
    z: f64,
    a0: f64,
    m1: usize,
    n1: i8,
    m2: usize,
    n2: i8,
    nh: i8,
    k: Llnl,
}

const fn cx(name: &'static str, z: f64, a0: f64, m1: usize, n1: i8, m2: usize, n2: i8, nh: i8, k: Llnl) -> Cx {
    Cx { name, z, a0, m1, n1, m2, n2, nh, k }
}

/// The species table. Ion sizes are each entry's own `-llnl_gamma`; CO2(aq)
/// takes the Drummond expression instead.
const N_X: usize = 22;
const SPECIES: [Cx; N_X] = [
    cx("OH-", -1.0, 3.5, NA, 0, NA, 0, -1, L_OH),
    cx("H2S", 0.0, 3.0, HS, 1, HS, 0, 1, L_H2S),
    cx("HSO4-", -1.0, 4.0, SO4, 1, SO4, 0, 1, L_HSO4),
    cx("NaCl", 0.0, 3.0, NA, 1, CL, 1, 0, L_NACL),
    cx("KCl", 0.0, 3.0, K, 1, CL, 1, 0, L_KCL),
    cx("NaSO4-", -1.0, 4.0, NA, 1, SO4, 1, 0, L_NASO4),
    cx("CaSO4", 0.0, 3.0, CA, 1, SO4, 1, 0, L_CASO4),
    cx("MgSO4", 0.0, 3.0, MG, 1, SO4, 1, 0, L_MGSO4),
    cx("CaCl+", 1.0, 4.0, CA, 1, CL, 1, 0, L_CACL),
    cx("CaCl2", 0.0, 3.0, CA, 1, CL, 2, 0, L_CACL2),
    cx("MgCl+", 1.0, 4.0, MG, 1, CL, 1, 0, L_MGCL),
    cx("FeCl+", 1.0, 4.0, FE, 1, CL, 1, 0, L_FECL),
    cx("FeCl2", 0.0, 3.0, FE, 1, CL, 2, 0, L_FECL2),
    cx("MnCl+", 1.0, 4.0, MN, 1, CL, 1, 0, L_MNCL),
    cx("ZnCl+", 1.0, 4.0, ZN, 1, CL, 1, 0, L_ZNCL),
    cx("ZnCl2", 0.0, 3.0, ZN, 1, CL, 2, 0, L_ZNCL2),
    cx("ZnCl3-", -1.0, 4.0, ZN, 1, CL, 3, 0, L_ZNCL3),
    cx("ZnCl4--", -2.0, 4.0, ZN, 1, CL, 4, 0, L_ZNCL4),
    cx("CuCl2-", -1.0, 4.0, CU, 1, CL, 2, 0, L_CUCL2),
    cx("CuCl3--", -2.0, 4.0, CU, 1, CL, 3, 0, L_CUCL3),
    cx("CO2(aq)", 0.0, 3.0, HCO3, 1, HCO3, 0, 1, L_CO2),
    cx("CO3--", -2.0, 4.5, HCO3, 1, HCO3, 0, -1, L_CO3),
];

const CO2_INDEX: usize = 20;

/// Integer power by repeated multiplication (exact and the same everywhere).
fn ipow(x: f64, n: i8) -> f64 {
    let mut r = 1.0;
    for _ in 0..n.abs() {
        r *= x;
    }
    if n < 0 {
        1.0 / r
    } else {
        r
    }
}

/// A speciated water.
#[derive(Clone, Copy, Debug)]
pub struct Speciation {
    pub t_k: f64,
    pub ph: f64,
    /// Ionic strength, mol/kg.
    pub ionic: f64,
    /// Free master species, mol/kg.
    pub free: [f64; N_M],
    /// log10 activity coefficients of the masters.
    pub log_gamma: [f64; N_M],
    /// The species of the table, mol/kg.
    pub cx: [f64; N_X],
}

impl Speciation {
    /// log10 activity of master `m`.
    fn log_a(&self, m: usize) -> f64 {
        log10(self.free[m].max(1.0e-300)) + self.log_gamma[m]
    }

    /// The molality of a named species (free ion or complex), mol/kg, for the
    /// benchmark prints; `None` for a name the table lacks.
    pub fn molality(&self, name: &str) -> Option<f64> {
        const MASTERS: [&str; N_M] =
            ["Na+", "K+", "Ca++", "Mg++", "Cl-", "SO4--", "HS-", "Fe++", "Zn++", "Cu+", "Mn++", "HCO3-"];
        if let Some(i) = MASTERS.iter().position(|&n| n == name) {
            return Some(self.free[i]);
        }
        SPECIES.iter().position(|s| s.name == name).map(|i| self.cx[i])
    }
}

/// Species molalities for given free masters, pH and activity coefficients.
fn complexes(ah: f64, free: &[f64; N_M], g: &[f64; N_M], kx: &[f64; N_X], gx: &[f64; N_X]) -> [f64; N_X] {
    let mut out = [0.0; N_X];
    for (i, s) in SPECIES.iter().enumerate() {
        let mut p = kx[i];
        if s.n1 != 0 {
            p *= ipow(free[s.m1] * g[s.m1], s.n1);
        }
        if s.n2 != 0 {
            p *= ipow(free[s.m2] * g[s.m2], s.n2);
        }
        if s.nh != 0 {
            p *= ipow(ah, s.nh);
        }
        out[i] = p / gx[i];
    }
    out
}

/// Solve the free masters at a fixed pH and fixed activity coefficients: the
/// mass balance of every master, by successive substitution on the free
/// amount (each free amount is scaled by the square root of total over
/// computed total, which is stable where a complex holds nearly all of a
/// metal).
fn solve_free(
    ah: f64,
    tot: &[f64; N_M],
    g: &[f64; N_M],
    kx: &[f64; N_X],
    gx: &[f64; N_X],
    free: &mut [f64; N_M],
) -> [f64; N_X] {
    let mut c = complexes(ah, free, g, kx, gx);
    for _ in 0..400 {
        let mut comp = *free;
        for (i, s) in SPECIES.iter().enumerate() {
            if s.n1 != 0 {
                comp[s.m1] += s.n1 as f64 * c[i];
            }
            if s.n2 != 0 {
                comp[s.m2] += s.n2 as f64 * c[i];
            }
        }
        let mut worst = 0.0f64;
        for m in 0..N_M {
            if tot[m] > 0.0 {
                worst = worst.max((comp[m] - tot[m]).abs() / tot[m]);
                free[m] *= sqrt(tot[m] / comp[m]);
            } else {
                free[m] = 0.0;
            }
        }
        c = complexes(ah, free, g, kx, gx);
        if worst < 1.0e-12 {
            break;
        }
    }
    c
}

/// Net charge of the water at one pH, mol/kg: H+, the free masters and the
/// charged species, plus `u`.
fn net_charge(mh: f64, free: &[f64; N_M], c: &[f64; N_X], u: f64) -> f64 {
    let mut q = mh + u;
    for m in 0..N_M {
        q += Z_M[m] * free[m];
    }
    for (i, s) in SPECIES.iter().enumerate() {
        q += s.z * c[i];
    }
    q
}

/// Speciate water of totals `tot` (mol/kg: Na, K, Ca, Mg, Cl, SO4, total
/// sulphide, Fe, Zn, Cu, Mn, DIC) at `t_k`. `u` is the net charge (mol/kg) of
/// what the table does not hold. With `fixed_ph` the pH is given, otherwise it
/// is solved from charge balance. `warm` starts the free ions from an earlier
/// answer.
pub fn speciate(
    t_k: f64,
    tot: &[f64; N_M],
    u: f64,
    fixed_ph: Option<f64>,
    warm: Option<&[f64; N_M]>,
) -> Result<Speciation, OreError> {
    let tk = t_k.clamp(T_FIT_MIN_K, T_FIT_MAX_K);
    let d = dh_at(tk);
    let mut kx = [0.0; N_X];
    for (i, s) in SPECIES.iter().enumerate() {
        kx[i] = exp10(s.k.log_k(tk));
    }
    let mut free = match warm {
        Some(w) => *w,
        None => *tot,
    };
    for m in 0..N_M {
        if tot[m] > 0.0 && !(free[m] > 0.0) {
            free[m] = tot[m];
        }
    }
    let mut ionic = 0.4;
    let mut ph = fixed_ph.unwrap_or(5.0);
    for _outer in 0..80 {
        let mut g = [0.0; N_M];
        for m in 0..N_M {
            g[m] = exp10(log_gamma(Z_M[m], A0_M[m], ionic, &d));
        }
        let gh = exp10(log_gamma(1.0, A0_H, ionic, &d));
        let mut gx = [0.0; N_X];
        for (i, s) in SPECIES.iter().enumerate() {
            gx[i] = if i == CO2_INDEX { exp10(log_gamma_co2(ionic, &d)) } else { exp10(log_gamma(s.z, s.a0, ionic, &d)) };
        }
        if fixed_ph.is_none() {
            // The charge falls as pH rises: bracket 0..14 and use the Illinois
            // form of false position.
            let resid = |p: f64, free: &mut [f64; N_M]| -> f64 {
                let ah = exp10(-p);
                let c = solve_free(ah, tot, &g, &kx, &gx, free);
                net_charge(ah / gh, free, &c, u)
            };
            let (mut lo, mut hi) = (0.0f64, 14.0f64);
            let mut f_lo = resid(lo, &mut free);
            let mut f_hi = resid(hi, &mut free);
            if !(f_lo > 0.0 && f_hi < 0.0) {
                return Err(OreError::NoSpeciation);
            }
            let mut side = 0i8;
            let mut x = 0.5 * (lo + hi);
            for _ in 0..80 {
                x = (lo * f_hi - hi * f_lo) / (f_hi - f_lo);
                if !(x > lo && x < hi) {
                    x = 0.5 * (lo + hi);
                }
                let fx = resid(x, &mut free);
                if fx == 0.0 {
                    break;
                }
                if fx > 0.0 {
                    lo = x;
                    f_lo = fx;
                    if side == 1 {
                        f_hi *= 0.5;
                    }
                    side = 1;
                } else {
                    hi = x;
                    f_hi = fx;
                    if side == -1 {
                        f_lo *= 0.5;
                    }
                    side = -1;
                }
                if (hi - lo) < 1.0e-9 {
                    x = 0.5 * (lo + hi);
                    break;
                }
            }
            ph = x;
        }
        let ah = exp10(-ph);
        let c = solve_free(ah, tot, &g, &kx, &gx, &mut free);
        let mh = ah / gh;
        let mut i2 = mh;
        for m in 0..N_M {
            i2 += Z_M[m] * Z_M[m] * free[m];
        }
        for (i, s) in SPECIES.iter().enumerate() {
            i2 += s.z * s.z * c[i];
        }
        i2 *= 0.5;
        if (i2 - ionic).abs() < 1.0e-10 {
            let mut lg = [0.0; N_M];
            for m in 0..N_M {
                lg[m] = log_gamma(Z_M[m], A0_M[m], i2, &d);
            }
            return Ok(Speciation { t_k: tk, ph, ionic: i2, free, log_gamma: lg, cx: c });
        }
        ionic = 0.5 * (ionic + i2);
    }
    Err(OreError::NoSpeciation)
}

/// Net charge (mol/kg) the table's species leave at a given pH: what `u` must
/// cancel for the water to read that pH.
fn charge_at_ph(t_k: f64, tot: &[f64; N_M], ph: f64) -> Result<f64, OreError> {
    let sp = speciate(t_k, tot, 0.0, Some(ph), None)?;
    let d = dh_at(sp.t_k);
    let gh = exp10(log_gamma(1.0, A0_H, sp.ionic, &d));
    Ok(net_charge(exp10(-ph) / gh, &sp.free, &sp.cx, 0.0))
}

// ---------------------------------------------------------------------------
// Minerals
// ---------------------------------------------------------------------------

/// What the mixing line precipitates. Anhydrite and pyrrhotite are
/// `phase::Phase`s; chalcopyrite and sphalerite carry copper and zinc, which
/// the realm's layers do not hold (module doc), so they are this module's own.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, PartialOrd, Ord)]
#[repr(u8)]
pub enum Precip {
    Anhydrite,
    Pyrrhotite,
    Sphalerite,
    Chalcopyrite,
}

pub const N_PRECIP: usize = 4;
pub const PRECIPS: [Precip; N_PRECIP] = [Precip::Anhydrite, Precip::Pyrrhotite, Precip::Sphalerite, Precip::Chalcopyrite];

/// Atomic weight of copper, g/mol: CIAAW abridged 2024, 63.546 (`aw::CU`).
pub const AW_CU: f64 = aw::CU;
/// Atomic weight of zinc, g/mol: CIAAW abridged 2024, 65.38 (`aw::ZN`).
pub const AW_ZN: f64 = aw::ZN;

impl Precip {
    pub const fn name(self) -> &'static str {
        match self {
            Precip::Anhydrite => "anhydrite",
            Precip::Pyrrhotite => "pyrrhotite",
            Precip::Sphalerite => "sphalerite",
            Precip::Chalcopyrite => "chalcopyrite",
        }
    }

    /// The main-book share of one formula unit: CaSO4, FeS, ZnS (its S) and
    /// CuFeS2 (its Fe and S), in `El` order.
    pub const fn book_formula(self) -> &'static [(El, u32)] {
        match self {
            Precip::Anhydrite => &[(El::O, 4), (El::S, 1), (El::Ca, 1)],
            Precip::Pyrrhotite => &[(El::S, 1), (El::Fe, 1)],
            Precip::Sphalerite => &[(El::S, 1)],
            Precip::Chalcopyrite => &[(El::S, 2), (El::Fe, 1)],
        }
    }

    /// The trace-ledger share of one formula unit: (Cu, Zn).
    pub const fn trace(self) -> (u32, u32) {
        match self {
            Precip::Chalcopyrite => (1, 0),
            Precip::Sphalerite => (0, 1),
            _ => (0, 0),
        }
    }

    /// Molar mass, g/mol (the book elements' CIAAW weights plus `AW_CU` and
    /// `AW_ZN`).
    pub fn molar_mass(self) -> f64 {
        match self {
            Precip::Anhydrite => molar_mass(Phase::Anhydrite),
            Precip::Pyrrhotite => molar_mass(Phase::Pyrrhotite),
            Precip::Sphalerite => AW_ZN + aw::S,
            Precip::Chalcopyrite => AW_CU + aw::FE + 2.0 * aw::S,
        }
    }

    /// Molar volume, cm3/mol (ds62 for anhydrite; Robie & Hemingway 1995
    /// Table 2 for the others, see the module doc and `phase.rs`).
    pub fn molar_volume(self) -> f64 {
        match self {
            Precip::Anhydrite => molar_volume(Phase::Anhydrite).unwrap(),
            Precip::Pyrrhotite => molar_volume(Phase::Pyrrhotite).unwrap(),
            Precip::Sphalerite => 23.83,
            Precip::Chalcopyrite => 43.92,
        }
    }

    /// Masters one formula unit takes from the water.
    const fn takes(self) -> [f64; N_M] {
        let mut v = [0.0; N_M];
        match self {
            Precip::Anhydrite => {
                v[CA] = 1.0;
                v[SO4] = 1.0;
            }
            Precip::Pyrrhotite => {
                v[FE] = 1.0;
                v[HS] = 1.0;
            }
            Precip::Sphalerite => {
                v[ZN] = 1.0;
                v[HS] = 1.0;
            }
            Precip::Chalcopyrite => {
                v[CU] = 1.0;
                v[FE] = 1.0;
                v[HS] = 2.0;
            }
        }
        v
    }
}

/// log10 a(O2) held by the pyrite-pyrrhotite buffer (see REDOX in the module
/// doc), from the water's own pH and a(HS-).
pub fn log_a_o2(sp: &Speciation) -> f64 {
    let t = sp.t_k;
    let k_py = L_PYRITE.log_k(t) + 0.25 * L_HS_REDOX.log_k(t);
    let k_po = L_PYRRHOTITE.log_k(t);
    2.0 * (k_py - k_po + sp.ph - sp.log_a(HS))
}

/// Saturation indices log10(Q/K) of the four minerals, in `PRECIPS` order. A
/// mineral that is positive is supersaturated.
pub fn saturation(sp: &Speciation) -> [f64; N_PRECIP] {
    let t = sp.t_k;
    let log_ah = -sp.ph;
    let anh = sp.log_a(CA) + sp.log_a(SO4) - L_ANHYDRITE.log_k(t);
    let po = sp.log_a(FE) + sp.log_a(HS) - log_ah - L_PYRRHOTITE.log_k(t);
    let sph = sp.log_a(ZN) + sp.log_a(HS) - log_ah - L_SPHALERITE.log_k(t);
    // CuFeS2 + H+ + 0.5 H2O = Cu+ + Fe++ + 2 HS- + 0.25 O2: the file's
    // chalcopyrite entry plus its Cu+ entry.
    let k_cp = L_CHALCOPYRITE.log_k(t) + L_CU_REDOX.log_k(t);
    let cp = sp.log_a(CU) + sp.log_a(FE) + 2.0 * sp.log_a(HS) - log_ah + 0.25 * log_a_o2(sp) - k_cp;
    [anh, po, sph, cp]
}

// ---------------------------------------------------------------------------
// Pools, deposit, mixing
// ---------------------------------------------------------------------------

/// pH of seawater at 25 C, Von Damm 1990 Table 2b's seawater row (the
/// extract): 7.8.
pub const PH25_SEAWATER: f64 = 7.8;

/// A body of water for the mixing line: the main element book, the Cu and Zn
/// trace ledger, which sulphur is sulphide, and the unmeasured charge. Water
/// is H and O in `el`; seawater's sulphate is S with 4 O (as `deposit.rs`
/// holds it); dissolved carbon (DIC) is C.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Pool {
    pub el: [i64; N_EL],
    /// Copper, whole moles (outside `matter.rs`).
    pub cu: i64,
    /// Zinc, whole moles (outside `matter.rs`).
    pub zn: i64,
    /// Moles of the S in `el` that are sulphide (the rest is sulphate).
    pub s_sulfide: i64,
    /// Net charge, mol, of what neither `el` nor the species table holds (see
    /// PH in the module doc). Moves with the water.
    pub charge_mol: f64,
}

impl Pool {
    /// A pool of seawater of the vector `el`: all its S is sulphate, no Cu or
    /// Zn, and its charge calibrated to `PH25_SEAWATER`.
    pub fn seawater(el: [i64; N_EL]) -> Result<Pool, OreError> {
        let mut p = Pool { el, cu: 0, zn: 0, s_sulfide: 0, charge_mol: 0.0 };
        p.calibrate(PH25_SEAWATER)?;
        Ok(p)
    }

    /// Set `charge_mol` so the pool reads `ph25` at 25 C.
    pub fn calibrate(&mut self, ph25: f64) -> Result<(), OreError> {
        let kg = self.kg();
        if !(kg > 0.0) {
            return Err(OreError::Input("the pool holds no mass"));
        }
        let q = charge_at_ph(298.15, &self.totals(), ph25)?;
        self.charge_mol = -q * kg;
        Ok(())
    }

    /// Mass of the water, kg.
    pub fn kg(&self) -> f64 {
        mass_kg(&self.el)
    }

    /// Master totals, mol/kg.
    pub fn totals(&self) -> [f64; N_M] {
        let kg = self.kg();
        let per = |e: El| self.el[e as usize] as f64 / kg;
        let mut t = [0.0; N_M];
        t[NA] = per(El::Na);
        t[K] = per(El::K);
        t[CA] = per(El::Ca);
        t[MG] = per(El::Mg);
        t[CL] = per(El::Cl);
        t[SO4] = (self.el[El::S as usize] - self.s_sulfide) as f64 / kg;
        t[HS] = self.s_sulfide as f64 / kg;
        t[FE] = per(El::Fe);
        t[ZN] = self.zn as f64 / kg;
        t[CU] = self.cu as f64 / kg;
        t[MN] = per(El::Mn);
        t[HCO3] = per(El::C);
        t
    }

    /// Speciation of the pool at `t_k`, pH solved.
    pub fn speciate(&self, t_k: f64) -> Result<Speciation, OreError> {
        speciate(t_k, &self.totals(), self.charge_mol / self.kg(), None, None)
    }
}

/// What one mixing step laid down.
#[derive(Clone, Debug, PartialEq)]
pub struct Zone {
    /// Seawater, kg per kg of vent fluid, at this step.
    pub ratio: f64,
    pub t_k: f64,
    pub ph: f64,
    pub ionic: f64,
    /// Saturation indices at the end of the step, `PRECIPS` order.
    pub si: [f64; N_PRECIP],
    /// Whether the step's water is hot enough that heated seawater alone
    /// would be laying down anhydrite (T at or above `seawater_anhydrite_onset_k`):
    /// the anhydrite chimney wall is there to hold what precipitates in it.
    pub in_matrix: bool,
    /// Whole moles of each mineral laid down in this step.
    pub mol: [i64; N_PRECIP],
}

/// The precipitate of a mixing line: the book phases (anhydrite, pyrrhotite)
/// in a layer, chalcopyrite and sphalerite as whole moles, and the zoning.
#[derive(Clone, Debug, PartialEq)]
pub struct Deposit {
    /// Anhydrite and pyrrhotite.
    pub layer: Layer,
    pub chalcopyrite: i64,
    pub sphalerite: i64,
    pub zones: Vec<Zone>,
}

/// Weight percent of the deposit.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Grade {
    pub cu: f64,
    pub zn: f64,
    pub fe: f64,
    pub s: f64,
    pub ca: f64,
}

impl Deposit {
    pub fn mol(&self, m: Precip) -> i64 {
        match m {
            Precip::Anhydrite => self.layer.mol_of(Phase::Anhydrite),
            Precip::Pyrrhotite => self.layer.mol_of(Phase::Pyrrhotite),
            Precip::Sphalerite => self.sphalerite,
            Precip::Chalcopyrite => self.chalcopyrite,
        }
    }

    /// The deposit's main-book elements: the phases' plus the Fe and S of the
    /// chalcopyrite and sphalerite.
    pub fn elements(&self) -> Result<[i64; N_EL], OreError> {
        let mut el = self.layer.elements()?;
        for m in [Precip::Sphalerite, Precip::Chalcopyrite] {
            for &(e, n) in m.book_formula() {
                let add = self.mol(m).checked_mul(n as i64).ok_or(OreError::Overflow)?;
                el[e as usize] = el[e as usize].checked_add(add).ok_or(OreError::Overflow)?;
            }
        }
        Ok(el)
    }

    /// The deposit's copper, whole moles (trace ledger).
    pub fn cu(&self) -> i64 {
        self.chalcopyrite
    }

    /// The deposit's zinc, whole moles (trace ledger).
    pub fn zn(&self) -> i64 {
        self.sphalerite
    }

    /// Mass of the deposit in grams, Cu and Zn included.
    pub fn mass_g(&self) -> f64 {
        PRECIPS.iter().map(|&m| self.mol(m) as f64 * m.molar_mass()).sum()
    }

    /// Mass of the sulphides alone, g (the anhydrite left out).
    pub fn sulphide_mass_g(&self) -> f64 {
        self.mass_g() - self.mol(Precip::Anhydrite) as f64 * Precip::Anhydrite.molar_mass()
    }

    /// Volume of the solid, cm3.
    pub fn volume_cm3(&self) -> f64 {
        PRECIPS.iter().map(|&m| self.mol(m) as f64 * m.molar_volume()).sum()
    }

    fn grade_of(&self, mass: f64, with_anhydrite: bool) -> Grade {
        let cu = self.chalcopyrite as f64;
        let zn = self.sphalerite as f64;
        let fe = (self.mol(Precip::Pyrrhotite) + self.chalcopyrite) as f64;
        let anh = if with_anhydrite { self.mol(Precip::Anhydrite) as f64 } else { 0.0 };
        let s = (self.mol(Precip::Pyrrhotite) + self.sphalerite + 2 * self.chalcopyrite) as f64 + anh;
        let w = |n: f64, a: f64| if mass > 0.0 { 100.0 * n * a / mass } else { 0.0 };
        Grade { cu: w(cu, AW_CU), zn: w(zn, AW_ZN), fe: w(fe, aw::FE), s: w(s, aw::S), ca: w(anh, aw::CA) }
    }

    /// Grade of the whole precipitate, anhydrite matrix included.
    pub fn grade(&self) -> Grade {
        self.grade_of(self.mass_g(), true)
    }

    /// Grade of the sulphide fraction (the anhydrite taken out, as it
    /// dissolves from a seafloor deposit once the vent cools: the basis ore
    /// grades are quoted on).
    pub fn sulphide_grade(&self) -> Grade {
        self.grade_of(self.sulphide_mass_g(), false)
    }

    fn zones_with(&self, m: Precip) -> impl Iterator<Item = &Zone> {
        self.zones.iter().filter(move |z| z.mol[m as usize] > 0)
    }

    /// Highest temperature at which `m` was laid down, K.
    pub fn onset_t_k(&self, m: Precip) -> Option<f64> {
        self.zones_with(m).map(|z| z.t_k).fold(None, |a, t| Some(a.map_or(t, |a: f64| a.max(t))))
    }

    /// Lowest temperature at which `m` was laid down, K.
    pub fn last_t_k(&self, m: Precip) -> Option<f64> {
        self.zones_with(m).map(|z| z.t_k).fold(None, |a, t| Some(a.map_or(t, |a: f64| a.min(t))))
    }

    /// Mole-weighted mean temperature of `m`'s deposition, K.
    pub fn mean_t_k(&self, m: Precip) -> Option<f64> {
        let (mut num, mut den) = (0.0, 0.0);
        for z in self.zones_with(m) {
            let n = z.mol[m as usize] as f64;
            num += n * z.t_k;
            den += n;
        }
        if den > 0.0 {
            Some(num / den)
        } else {
            None
        }
    }

    /// Fraction of `m` laid down where the water was hot enough for the
    /// chimney's anhydrite wall (`Zone::in_matrix`): the anhydrite at the
    /// heated-seawater interface "provides a matrix for precipitation of
    /// sulfide phases" (USGS SIR 2010-5070-C p. 207, after Haymon 1983), and what
    /// forms in the cooler, more dilute water beyond it is the plume's.
    /// judgment: this is the rule for what the chimney keeps.
    pub fn retained(&self, m: Precip) -> Option<f64> {
        let tot: f64 = self.zones.iter().map(|z| z.mol[m as usize] as f64).sum();
        if !(tot > 0.0) {
            return None;
        }
        let kept: f64 = self.zones.iter().filter(|z| z.in_matrix).map(|z| z.mol[m as usize] as f64).sum();
        Some(kept / tot)
    }
}

/// The source's statement of how much of a black smoker's metal the site
/// loses: "In the case of buoyant hydrothermal plumes (as observed in modern
/// black and white smoker systems), probably >95 percent of the entrained
/// metals are lost from the immediate site of venting. In the case of stagnant
/// hydrothermal fluids, probably >95 percent of the metals are retained at the
/// site of fluid venting." USGS SIR 2010-5070-C, p. 211 (`vms.md`). A caller
/// that sets how much of the vent flow goes through the chimney wall (the
/// `fluid_kg` of `ore_from_vents`) can use it as the share that does not.
pub const PLUME_LOSS: f64 = 0.95;

/// Seawater, kg per kg of vent fluid, from pure vent fluid (0) to a
/// seawater-dominated mixture: 0, then a geometric run of `n` steps from
/// `r_min` to `r_max`.
pub fn ratio_path(r_min: f64, r_max: f64, n: usize) -> Vec<f64> {
    let mut v = vec![0.0];
    if n == 0 {
        return v;
    }
    if n == 1 {
        v.push(r_max);
        return v;
    }
    let f = exp10(log10(r_max / r_min) / (n - 1) as f64);
    let mut r = r_min;
    for _ in 0..n {
        v.push(r);
        r *= f;
    }
    v
}

/// The default path: 0, then 48 steps from 0.005 to 40 (the mixture falls from
/// 347 C to about 11 C).
pub fn default_ratios() -> Vec<f64> {
    ratio_path(0.005, 40.0, 48)
}

/// The largest whole number of formula units `n` of `m` (at most `nmax`) to
/// take from `pool` at `t_k` such that the water, after taking them, is still
/// saturated in `m` (index >= 0); 0 when even one unit takes it below.
fn extent(m: Precip, pool: &Pool, t_k: f64, u_per_kg: f64, nmax: i64, warm: &[f64; N_M]) -> Result<i64, OreError> {
    let kg = pool.kg();
    let tot = pool.totals();
    let take = m.takes();
    let si_after = |n: i64| -> Result<f64, OreError> {
        let mut t = tot;
        for i in 0..N_M {
            if take[i] != 0.0 {
                t[i] = ((tot[i] * kg - take[i] * n as f64) / kg).max(0.0);
            }
        }
        let sp = speciate(t_k, &t, u_per_kg, None, Some(warm))?;
        Ok(saturation(&sp)[m as usize])
    };
    if nmax < 1 || si_after(1)? < 0.0 {
        return Ok(0);
    }
    if si_after(nmax)? >= 0.0 {
        return Ok(nmax);
    }
    // si(lo) >= 0, si(hi) < 0.
    let (mut lo, mut hi) = (1i64, nmax);
    while hi - lo > 1 {
        let mid = lo + (hi - lo) / 2;
        if si_after(mid)? >= 0.0 {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    Ok(lo)
}

/// Whole formula units of `m` that the pool holds the parts of.
fn available(m: Precip, p: &Pool) -> i64 {
    let sulphate = p.el[El::S as usize] - p.s_sulfide;
    match m {
        Precip::Anhydrite => p.el[El::Ca as usize].min(sulphate).min(p.el[El::O as usize] / 4),
        Precip::Pyrrhotite => p.el[El::Fe as usize].min(p.s_sulfide),
        Precip::Sphalerite => p.zn.min(p.s_sulfide),
        Precip::Chalcopyrite => p.cu.min(p.el[El::Fe as usize]).min(p.s_sulfide / 2),
    }
    .max(0)
}

/// Move `n` formula units of `m` from the pool into the deposit.
fn lay_down(
    m: Precip,
    n: i64,
    pool: &mut Pool,
    layer: &mut Layer,
    chalcopyrite: &mut i64,
    sphalerite: &mut i64,
) -> Result<(), OreError> {
    match m {
        Precip::Anhydrite => {
            apply(by_name("anhydrite: precipitation from sea ions").expect("table entry"), n, layer, &mut pool.el)?;
        }
        Precip::Pyrrhotite => {
            apply(
                by_name("pyrrhotite: precipitation from ferrous iron and hydrosulphide").expect("table entry"),
                n,
                layer,
                &mut pool.el,
            )?;
            pool.s_sulfide -= n;
        }
        Precip::Sphalerite => {
            if pool.zn < n || pool.el[El::S as usize] < n {
                return Err(OreError::Overflow);
            }
            pool.zn -= n;
            pool.el[El::S as usize] -= n;
            pool.s_sulfide -= n;
            *sphalerite += n;
        }
        Precip::Chalcopyrite => {
            if pool.cu < n || pool.el[El::Fe as usize] < n || pool.el[El::S as usize] < 2 * n {
                return Err(OreError::Overflow);
            }
            pool.cu -= n;
            pool.el[El::Fe as usize] -= n;
            pool.el[El::S as usize] -= 2 * n;
            pool.s_sulfide -= 2 * n;
            *chalcopyrite += n;
        }
    }
    Ok(())
}

/// Smallest saturation index acted on, log units.
const SI_TOL: f64 = 1.0e-9;

/// The temperature, K, at which seawater `sea` (a pool, not mixed with
/// anything) first saturates anhydrite as it is heated, found by bisection on
/// the saturation index between 0 C and the 300 C of the fit (anhydrite
/// dissolves less as it warms); `None` if it is not saturated even at 300 C.
/// Tivey 2007 p. 54: anhydrite "precipitates from seawater at temperatures in
/// excess of ~150C (Bischoff and Seyfried, 1978)".
pub fn seawater_anhydrite_onset_k(sea: &Pool) -> Result<Option<f64>, OreError> {
    let si = |t: f64| -> Result<f64, OreError> { Ok(saturation(&sea.speciate(t)?)[Precip::Anhydrite as usize]) };
    let (mut lo, mut hi) = (T_FIT_MIN_K, T_FIT_MAX_K);
    if si(hi)? < 0.0 {
        return Ok(None);
    }
    if si(lo)? >= 0.0 {
        return Ok(Some(lo));
    }
    for _ in 0..60 {
        let mid = 0.5 * (lo + hi);
        if si(mid)? >= 0.0 {
            hi = mid;
        } else {
            lo = mid;
        }
    }
    Ok(Some(0.5 * (lo + hi)))
}

/// Heat the seawater pool `sea` to `t_k` and let it lay down the anhydrite
/// that saturates, in whole moles (the whole closed pool, not a mixing line):
/// the anhydrite that comes out of the pool goes into `layer`, which also
/// receives nothing else. Returns the moles laid down. Tivey 2007 p. 54:
/// its precipitation "removes all of the Ca from seawater and about
/// one-third of seawater sulfate".
pub fn heat_seawater(sea: &mut Pool, layer: &mut Layer, t_k: f64) -> Result<i64, OreError> {
    let u = sea.charge_mol / sea.kg();
    let sp = speciate(t_k, &sea.totals(), u, None, None)?;
    if saturation(&sp)[Precip::Anhydrite as usize] <= SI_TOL {
        return Ok(0);
    }
    let n = extent(Precip::Anhydrite, sea, t_k, u, available(Precip::Anhydrite, sea), &sp.free)?;
    if n >= 1 {
        let (mut cp, mut sph) = (0, 0);
        lay_down(Precip::Anhydrite, n, sea, layer, &mut cp, &mut sph)?;
    }
    Ok(n)
}


/// Mix `fluid` (vent fluid at `t_vent_k`) with seawater from `sea` (at
/// `t_sea_k`) along `ratios` (seawater kg per kg of the fluid's initial mass,
/// strictly increasing, the first possibly 0) and precipitate what each step
/// supersaturates, in whole moles, greatest saturation index first and
/// repeatedly until no mineral is supersaturated by a whole mole.
///
/// The water that is added moves from `sea` into `fluid`, so on return `fluid`
/// is the mixture that was left (the plume water), `sea` is what is left of
/// the sea, and the deposit is what precipitated: `fluid` + `sea` + `deposit`
/// hold the same elements as the `fluid` + `sea` that went in, exactly, in the
/// main book and in the Cu and Zn ledger. Nothing is changed on an error.
///
/// Refuses a sea that cannot supply the last ratio, a path that is not
/// increasing, a fluid or sea of no mass or no chlorine, and a temperature
/// that is not above zero.
pub fn vent_mixing(
    fluid: &mut Pool,
    sea: &mut Pool,
    ratios: &[f64],
    t_vent_k: f64,
    t_sea_k: f64,
) -> Result<Deposit, OreError> {
    if !(t_vent_k > 0.0 && t_sea_k > 0.0 && t_vent_k.is_finite() && t_sea_k.is_finite()) {
        return Err(OreError::Input("temperatures must be above zero kelvin"));
    }
    if ratios.is_empty() {
        return Err(OreError::Input("no mixing path"));
    }
    let mut prev = -1.0f64;
    for &r in ratios {
        if !(r >= 0.0 && r.is_finite() && r > prev) {
            return Err(OreError::Input("the mixing ratios must be finite, not negative and strictly increasing"));
        }
        prev = r;
    }
    let kg_f = fluid.kg();
    let kg_s = sea.kg();
    if !(kg_f > 0.0 && kg_s > 0.0) {
        return Err(OreError::Input("the fluid and the sea must hold mass"));
    }
    if fluid.el[El::Cl as usize] <= 0 || sea.el[El::Cl as usize] <= 0 {
        return Err(OreError::Input("fluid and sea must hold chlorine"));
    }
    for p in [&*fluid, &*sea] {
        if p.el.iter().any(|&n| n < 0)
            || p.cu < 0
            || p.zn < 0
            || p.s_sulfide < 0
            || p.s_sulfide > p.el[El::S as usize]
            || !p.charge_mol.is_finite()
        {
            return Err(OreError::Input("a pool holds a negative amount, or more sulphide than sulphur"));
        }
    }
    if *ratios.last().unwrap() * kg_f > kg_s {
        return Err(OreError::ShortSea);
    }
    // The anhydrite wall exists where heated seawater alone would saturate
    // anhydrite (the seawater's own onset, held above the fit if it never
    // does).
    let t_matrix = seawater_anhydrite_onset_k(sea)?.unwrap_or(T_FIT_MAX_K + 1.0);
    let mut f = *fluid;
    let mut s = *sea;
    let sea0 = *sea;
    let mut layer = Layer::new(Origin::Precipitated, 0);
    let (mut chalcopyrite, mut sphalerite) = (0i64, 0i64);
    let mut zones: Vec<Zone> = Vec::with_capacity(ratios.len());
    let mut done = [0i64; N_EL];
    let (mut done_cu, mut done_zn, mut done_sul) = (0i64, 0i64, 0i64);
    let mut done_frac = 0.0f64;
    let mut warm: Option<[f64; N_M]> = None;

    for &r in ratios {
        // Seawater in: the cumulative share of the starting sea, whole moles.
        let frac = r * kg_f / kg_s;
        for e in 0..N_EL {
            let cum = round(sea0.el[e] as f64 * frac) as i64;
            let d = cum - done[e];
            if d < 0 || d > s.el[e] {
                return Err(OreError::Overflow);
            }
            s.el[e] -= d;
            f.el[e] += d;
            done[e] = cum;
        }
        let cum = round(sea0.cu as f64 * frac) as i64;
        f.cu += cum - done_cu;
        s.cu -= cum - done_cu;
        done_cu = cum;
        let cum = round(sea0.zn as f64 * frac) as i64;
        f.zn += cum - done_zn;
        s.zn -= cum - done_zn;
        done_zn = cum;
        let cum = round(sea0.s_sulfide as f64 * frac) as i64;
        f.s_sulfide += cum - done_sul;
        s.s_sulfide -= cum - done_sul;
        done_sul = cum;
        let dq = sea0.charge_mol * (frac - done_frac);
        f.charge_mol += dq;
        s.charge_mol -= dq;
        done_frac = frac;

        let t_k = (t_vent_k + r * t_sea_k) / (1.0 + r);
        let mut mol = [0i64; N_PRECIP];
        for _round in 0..64 {
            let u = f.charge_mol / f.kg();
            let sp = speciate(t_k, &f.totals(), u, None, warm.as_ref())?;
            warm = Some(sp.free);
            let si = saturation(&sp);
            // The supersaturated minerals, most supersaturated first; the
            // first that holds a whole mole's worth is laid down.
            let mut order: Vec<usize> = (0..N_PRECIP).filter(|&i| si[i] > SI_TOL).collect();
            order.sort_by(|&a, &b| si[b].partial_cmp(&si[a]).unwrap());
            let mut laid = false;
            for i in order {
                let m = PRECIPS[i];
                let n = extent(m, &f, t_k, u, available(m, &f), warm.as_ref().unwrap())?;
                if n >= 1 {
                    lay_down(m, n, &mut f, &mut layer, &mut chalcopyrite, &mut sphalerite)?;
                    mol[i] += n;
                    laid = true;
                    break;
                }
            }
            if !laid {
                break;
            }
        }
        let sp = speciate(t_k, &f.totals(), f.charge_mol / f.kg(), None, warm.as_ref())?;
        warm = Some(sp.free);
        zones.push(Zone { ratio: r, t_k, ph: sp.ph, ionic: sp.ionic, si: saturation(&sp), in_matrix: t_k >= t_matrix, mol });
    }
    *fluid = f;
    *sea = s;
    Ok(Deposit { layer, chalcopyrite, sphalerite, zones })
}

// ---------------------------------------------------------------------------
// The vent fluid, and the hook for the island
// ---------------------------------------------------------------------------

/// Copper and zinc of the four 21 N EPR vents of `deposit::EPR_21N` (same
/// order), umol/kg, Von Damm 1990 Table 2c, read from the page image (the
/// extract lists them as "image only"): NGS Cu < 0.02 (taken as 0), Zn 40; OBS
/// 35.00, 106; SW 9.70, 89; HG 44.00, 104.
pub const EPR_21N_CU_ZN_UMOL: [(f64, f64); 4] = [(0.0, 40.0), (35.0, 106.0), (9.7, 89.0), (44.0, 104.0)];

/// pH at 25 C of the four vents, Table 2b: 3.8, 3.4, 3.6, 3.3.
pub const EPR_21N_PH25: [f64; 4] = [3.8, 3.4, 3.6, 3.3];

/// The mean Cu and Zn of `EPR_21N_CU_ZN_UMOL` per unit chlorine, scaled to
/// chlorinity `cl_sea` (mol/kg) as `deposit::end_member` scales the rest (same
/// judgment: chlorine is the tracer the rock does not touch): (Cu, Zn) mol/kg.
pub fn end_member_cu_zn(cl_sea: f64) -> (f64, f64) {
    let n = EPR_21N.len() as f64;
    let (mut cu, mut zn) = (0.0, 0.0);
    for (v, m) in EPR_21N.iter().zip(EPR_21N_CU_ZN_UMOL.iter()) {
        let f = cl_sea / (v.cl * 1.0e-3);
        cu += m.0 * 1.0e-6 * f / n;
        zn += m.1 * 1.0e-6 * f / n;
    }
    (cu, zn)
}

/// pH at 25 C that the fluid pool is calibrated to: the mean of the four
/// vents'.
pub fn end_member_ph25() -> f64 {
    EPR_21N_PH25.iter().sum::<f64>() / EPR_21N_PH25.len() as f64
}

/// Total CO2 of the 21 N field's end-member, mmol/kg: Von Damm 1990 Table 2b
/// (5.72, one value for the field), as read from the page image.
pub const EPR_21N_CO2_MMOL: f64 = 5.72;

/// `fluid_kg` of the 21 N mean end-member (`deposit::end_member` at chlorinity
/// `cl_sea` mol/kg, plus Cu and Zn from `end_member_cu_zn`, plus the field's
/// 5.72 mmol/kg CO2) as a pool: its water, sulphide, silica (as H4SiO4) and
/// CO2 are H and O in the book by mass, no sulphate, no Mg, charge calibrated
/// to the vents' mean pH at 25 C. The standalone fluid for `vent_mixing`; the
/// `ore_from_vents` hook builds its fluid from the sea and the rock instead,
/// with the sea's own carbon (the exchange moves none, and the book allows
/// none from nowhere).
pub fn end_member_fluid(fluid_kg: f64, cl_sea: f64) -> Result<Pool, OreError> {
    if !(fluid_kg > 0.0 && fluid_kg.is_finite() && cl_sea > 0.0) {
        return Err(OreError::Input("fluid mass and chlorinity must be positive"));
    }
    let em = end_member(&EPR_21N, cl_sea);
    let r = |x: f64| round(x * fluid_kg) as i64;
    let mut v = [0i64; N_EL];
    v[El::Na as usize] = r(em.na);
    v[El::K as usize] = r(em.k);
    v[El::Ca as usize] = r(em.ca);
    v[El::Cl as usize] = r(cl_sea);
    v[El::S as usize] = r(em.h2s);
    v[El::Fe as usize] = r(em.fe);
    v[El::Mn as usize] = r(em.mn);
    v[El::Si as usize] = r(em.si);
    v[El::C as usize] = r(EPR_21N_CO2_MMOL * 1.0e-3);
    // H2S has two H; H4SiO4 four H and four O; CO2 two O; water fills the
    // rest of the mass.
    v[El::H as usize] = 2 * v[El::S as usize] + 4 * v[El::Si as usize];
    v[El::O as usize] = 4 * v[El::Si as usize] + 2 * v[El::C as usize];
    let solute_g = mass_kg(&v) * 1000.0;
    let water = (fluid_kg * 1000.0 - solute_g) / (2.0 * aw::H + aw::O);
    if !(water > 0.0) {
        return Err(OreError::Input("the solutes outweigh the fluid"));
    }
    v[El::H as usize] += round(2.0 * water) as i64;
    v[El::O as usize] += round(water) as i64;
    let (cu, zn) = end_member_cu_zn(cl_sea);
    let mut p = Pool { el: v, cu: r(cu), zn: r(zn), s_sulfide: v[El::S as usize], charge_mol: 0.0 };
    p.calibrate(end_member_ph25())?;
    Ok(p)
}

/// The end-member fluid the `ore_from_vents` hook builds, as a pool, from an
/// element vector `parcel` that `vent_exchange_with` has already turned into
/// end-member (all its sulphur is sulphide): Cu and Zn from the Von Damm table
/// at the parcel's own chlorinity, charge calibrated to the vents' mean pH.
pub fn end_member_pool(parcel: [i64; N_EL]) -> Result<Pool, OreError> {
    let kg = mass_kg(&parcel);
    if !(kg > 0.0) || parcel[El::Cl as usize] <= 0 {
        return Err(OreError::Input("the parcel holds no water or no chlorine"));
    }
    let (cu_m, zn_m) = end_member_cu_zn(parcel[El::Cl as usize] as f64 / kg);
    let mut p = Pool {
        el: parcel,
        cu: round(cu_m * kg) as i64,
        zn: round(zn_m * kg) as i64,
        s_sulfide: parcel[El::S as usize],
        charge_mol: 0.0,
    };
    p.calibrate(end_member_ph25())?;
    Ok(p)
}

/// What `ore_from_vents` made.
#[derive(Clone, Debug, PartialEq)]
pub struct OreSite {
    pub deposit: Deposit,
    /// What `vent_exchange_with` did to the rock and the fluid.
    pub exchange: VentExchange,
    /// Cu and Zn the fluid took from the rock, whole moles: the trace
    /// ledger's one source, a flow the element book cannot see (the rock
    /// glass has no Cu or Zn row).
    pub cu_from_rock: i64,
    pub zn_from_rock: i64,
    /// Cu and Zn that left with the plume water, whole moles: `cu_from_rock`
    /// is `plume_cu` plus the deposit's.
    pub plume_cu: i64,
    pub plume_zn: i64,
    /// Seawater the mixing drew, kg.
    pub sea_kg_used: f64,
}

/// The hook for the island: circulate `fluid_kg` of the sea through the rock
/// layer's glass as `vent_exchange_with` does (the 21 N end-member), give the
/// fluid the Cu and Zn of the same Von Damm table, mix it with the sea along
/// `ratios` (`vent_mixing`), and lay the precipitate down as a `Deposit`.
///
/// `sea` is the regional sea vector. Afterwards it holds everything the sea
/// held plus the plume water (the mixture that was left), less what is in the
/// deposit; `rock`'s glass has given what the end-member took (as
/// `vent_exchange_with` does); and the sea + the glass + `deposit.elements()`
/// are the same element sums as the sea + the glass before, exactly. The Cu and
/// Zn have no book: the fluid takes `cu_from_rock` and `zn_from_rock` from the
/// rock, and they end in the deposit or the plume (`plume_cu`, `plume_zn`).
///
/// The fluid is the parcel that goes through the chimney wall; the source's
/// `PLUME_LOSS` says most of a black smoker's flow does not, and the caller
/// sets `fluid_kg` knowing it.
///
/// Below `VENT_MIN_K` (150 C) the fluid does not leave as the end-member: the
/// exchange does nothing and this makes no deposit (an empty one comes back,
/// `exchange.hot` false). Refuses, changing neither `sea` nor `rock`, what
/// `vent_exchange_with` and `vent_mixing` refuse, and a fluid or sea of no
/// mass.
pub fn ore_from_vents(
    sea: &mut [i64; N_EL],
    rock: &mut Layer,
    fluid_kg: f64,
    t_vent_k: f64,
    t_sea_k: f64,
    ratios: &[f64],
) -> Result<OreSite, OreError> {
    if !(fluid_kg > 0.0 && fluid_kg.is_finite()) {
        return Err(OreError::Input("fluid mass must be finite and positive"));
    }
    let kg = mass_kg(sea);
    if !(kg > 0.0) {
        return Err(OreError::Input("the sea holds no mass"));
    }
    if sea[El::Cl as usize] <= 0 {
        return Err(OreError::Input("the sea holds no chlorine: it is not seawater"));
    }
    // Nothing is written to the caller's sea or rock until the end.
    let mut scratch_sea = *sea;
    let mut scratch_rock = rock.clone();
    let ex = vent_exchange_with(&mut scratch_sea, &mut scratch_rock, fluid_kg, t_vent_k, &EPR_21N)?;
    if !ex.hot {
        let empty = Deposit { layer: Layer::new(Origin::Precipitated, 0), chalcopyrite: 0, sphalerite: 0, zones: Vec::new() };
        return Ok(OreSite {
            deposit: empty,
            exchange: ex,
            cu_from_rock: 0,
            zn_from_rock: 0,
            plume_cu: 0,
            plume_zn: 0,
            sea_kg_used: 0.0,
        });
    }
    // The parcel: its share of the sea (the same expression the exchange
    // rounds), then what the exchange made of it.
    let mut parcel = [0i64; N_EL];
    let mut rest = [0i64; N_EL];
    for e in 0..N_EL {
        let share = (round(sea[e] as f64 / kg * fluid_kg) as i64).clamp(0, sea[e]);
        let v = share.checked_add(ex.sea_gain[e]).ok_or(OreError::Overflow)?;
        if v < 0 {
            return Err(OreError::Overflow);
        }
        parcel[e] = v;
        rest[e] = sea[e] - share;
    }
    let mut fluid = end_member_pool(parcel)?;
    let cu = fluid.cu;
    let zn = fluid.zn;
    let mut sea_pool = Pool::seawater(rest)?;
    let deposit = vent_mixing(&mut fluid, &mut sea_pool, ratios, t_vent_k, t_sea_k)?;
    let used = ratios.last().copied().unwrap_or(0.0) * fluid_kg;
    // Everything the water holds goes back to the sea.
    let mut new_sea = [0i64; N_EL];
    for e in 0..N_EL {
        new_sea[e] = sea_pool.el[e].checked_add(fluid.el[e]).ok_or(OreError::Overflow)?;
    }
    *sea = new_sea;
    *rock = scratch_rock;
    Ok(OreSite {
        deposit,
        exchange: ex,
        cu_from_rock: cu,
        zn_from_rock: zn,
        plume_cu: fluid.cu,
        plume_zn: fluid.zn,
        sea_kg_used: used,
    })
}

#[cfg(test)]
#[path = "../../../tests/world/chem/ore__tests.rs"]
mod tests;
