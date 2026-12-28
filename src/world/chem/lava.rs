//! Lava viscosity from composition: the GRD model (Giordano, Russell &
//! Dingwell 2008, "Viscosity of magmatic liquids: A model", Earth and
//! Planetary Science Letters 271:123-134, doi:10.1016/j.epsl.2008.03.038).
//!
//! Extract of the paper, its calculator code and the checks:
//! source notes: grd2008.md. Full texts it was read from:
//! source notes: raw-B/grdPaper.txt (the paper), grdTutorial.txt (the
//! authors' 2-page tutorial) and grd08.js (the authors' own calculator code,
//! (c) 2008 T.M. Gordon, J.K. Russell, based on Kelly Russell's Matlab).
//!
//! The model is the Vogel-Fulcher-Tammann law, log10 eta = A + B / (T - C)
//! (paper Eq. 1, section 3), with a constant A and every compositional effect
//! in B and C (paper Eqs. 2 and 3, Table 1), computed from oxide mol%.
//! Transcendentals go through `libm` only.

use super::oxide::{Ox, Oxides};

/// The VFT parameters of one melt: log10 eta (Pa s) = a + b / (T_K - c).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Vft {
    pub a: f64,
    pub b: f64,
    pub c: f64,
}

impl Vft {
    /// log10 of the viscosity in Pa s at `t_k` kelvin. Only meaningful for
    /// `t_k > c` (the model is invalid at T = C; calculator page, grdViscosity.html).
    pub fn log10_viscosity(&self, t_k: f64) -> f64 {
        self.a + self.b / (t_k - self.c)
    }

    /// The glass transition: the temperature where log10 eta = 12, solved from
    /// the VFT law as C + B / (12 - A). Paper section 5.2 ("This value of Tg
    /// is calculated from Eq. (1) as C + B/(12 - A)", Tg taken at a viscosity
    /// of 10^12 Pa s; Angell 1985); grd08.js grdmodel: `TG = BT/(12-_AT) + CT`.
    pub fn glass_transition_k(&self) -> f64 {
        self.c + self.b / (12.0 - self.a)
    }
}

/// A, the common high-temperature limit of log10 eta (Pa s), the same for
/// every melt. Paper Table 1 title and abstract: A = -4.55 (+-0.21); grd08.js
/// `_AT = -4.55`.
const GRD_A: f64 = -4.55;

/// B coefficients, in the order b1 b2 b3 b4 b5 b6 b7 b11 b12 b13 of paper
/// Table 1 (the authors' calculator names the last three b12 b13 b14).
/// Source: grd08.js grdmodel `bb`, the same ten coefficients as Table 1 given
/// to two decimals where Table 1 prints one (159.6 -> 159.56, -173.3 ->
/// -173.34, 72.1 -> 72.13, 75.7 -> 75.69, -39.0 -> -38.98, -84.1 -> -84.08,
/// 141.5 -> 141.54, 17.6 -> 17.62; b11 -2.43 and b12 -0.91 are as printed).
/// The paper's Table 2 worked terms (b1 = 10018.8 ...) reproduce from these.
const GRD_B_COEF: [f64; 10] = [159.56, -173.34, 72.13, 75.69, -38.98, -84.08, 141.54, -2.43, -0.91, 17.62];

/// C coefficients, in the order c1 c2 c3 c4 c5 c6 c11 of paper Table 1.
/// Source: grd08.js grdmodel `cc` (Table 1 prints 15.7, 8.3, -12.3, -99.5 and
/// 0.30 where the calculator has 15.72, 8.32, -12.29, -99.54 and 0.3).
const GRD_C_COEF: [f64; 7] = [2.75, 15.72, 8.32, 10.2, -12.29, -99.54, 0.3];

/// Index of each component in the 12-component GRD basis (paper section 3
/// and grd08.js `molePct`: SiO2 TiO2 Al2O3 FeO(T) MnO MgO CaO Na2O K2O P2O5
/// H2O F2O-1).
const I_SIO2: usize = 0;
const I_TIO2: usize = 1;
const I_AL2O3: usize = 2;
const I_FEO: usize = 3;
const I_MNO: usize = 4;
const I_MGO: usize = 5;
const I_CAO: usize = 6;
const I_NA2O: usize = 7;
const I_K2O: usize = 8;
const I_P2O5: usize = 9;
const I_H2O: usize = 10;
const I_F2O: usize = 11;
const N_BASIS: usize = 12;

/// The basis oxides in the model's order, F2O-1 excepted (it has no `Ox`).
const BASIS_OX: [Ox; 11] =
    [Ox::SiO2, Ox::TiO2, Ox::Al2O3, Ox::FeO, Ox::MnO, Ox::MgO, Ox::CaO, Ox::Na2O, Ox::K2O, Ox::P2O5, Ox::H2O];

/// The analysis as the calculator reads it, in wt% over the 12-component
/// basis: all iron as FeO(T) (paper section 3, "treat all iron as FeO"),
/// anhydrous oxides rescaled so that anhydrous + H2O = 100 wt% and H2O left as
/// entered (grd08.js `molePct`: `mult = 100 - H2O`, `div = sum of the columns
/// - H2O`, `wtn = input * mult/div`). `None` if there is nothing to scale.
///
/// judgment: Cr2O3, NiO, CO2, S and Cl have no column in the model (paper
/// section 7: only H2O and F are volatiles, iron is one species), so they are
/// dropped before rescaling, and the F2O-1 column is 0 because the world
/// carries no fluorine.
fn basis_wt(ox: &Oxides) -> Option<[f64; N_BASIS]> {
    let mut w = basis_raw(ox);
    let h2o = w[I_H2O];
    let anhydrous: f64 = w.iter().sum::<f64>() - h2o;
    let mult = 100.0 - h2o;
    if !(anhydrous > 0.0 && mult > 0.0) {
        return None;
    }
    let scale = mult / anhydrous;
    for (i, v) in w.iter_mut().enumerate() {
        if i != I_H2O {
            *v *= scale;
        }
    }
    Some(w)
}

/// The 12 columns as entered, in wt%, before rescaling: all iron as FeO(T).
fn basis_raw(ox: &Oxides) -> [f64; N_BASIS] {
    let mut w = [0.0; N_BASIS];
    for (i, o) in BASIS_OX.iter().enumerate() {
        w[i] = ox.get(*o);
    }
    w[I_FEO] = ox.feo_total();
    w
}

/// Oxide mol% over the 12-component basis (sums to 100), from `basis_wt` with
/// the molar masses of `Ox` (grd08.js `molePct`: `mp = wtn/mw`, mol% =
/// 100 mp / sum(mp)). All zeros if there is nothing to convert.
///
/// judgment: the calculator uses its own molar masses (`mw` in grd08.js, e.g.
/// FeO 71.8444, SiO2 60.0843); ours come from the CIAAW 2024 atomic weights,
/// which differ in the 5th significant figure, so mol% can differ from the
/// calculator's in the 4th digit.
fn mol_pct(ox: &Oxides) -> [f64; N_BASIS] {
    let Some(w) = basis_wt(ox) else {
        return [0.0; N_BASIS];
    };
    let mut basis = Oxides::default();
    for (i, o) in BASIS_OX.iter().enumerate() {
        basis.0[*o as usize] = w[i];
    }
    let f = basis.mole_fractions();
    let mut m = [0.0; N_BASIS];
    for (i, o) in BASIS_OX.iter().enumerate() {
        m[i] = 100.0 * f[*o as usize];
    }
    m
}

/// The terms of B (b_i times its oxide combination M_i, paper Eq. 2 and
/// Table 1) and of C (c_i times N_i, Eq. 3), from oxide mol%. The sums are
/// B and C. Combinations: V = H2O + F2O-1, TA = TiO2 + Al2O3,
/// FM = FeO(T) + MnO + MgO, NK = Na2O + K2O (Table 1 footnotes b to e).
/// The H2O versus V asymmetry is the paper's: b12's cross term uses
/// (NK + H2O), c11's uses (NK + V) (Table 1, and grd08.js grdmodel `b13`,
/// `c11`).
fn vft_terms(m: &[f64; N_BASIS]) -> ([f64; 10], [f64; 7]) {
    let v = m[I_H2O] + m[I_F2O];
    let siti = m[I_SIO2] + m[I_TIO2];
    let ta = m[I_TIO2] + m[I_AL2O3];
    let fm = m[I_FEO] + m[I_MNO] + m[I_MGO];
    let nk = m[I_NA2O] + m[I_K2O];
    let b_comb = [
        siti,                                                  // b1: SiO2 + TiO2
        m[I_AL2O3],                                            // b2: Al2O3
        m[I_FEO] + m[I_MNO] + m[I_P2O5],                       // b3: FeO(T) + MnO + P2O5
        m[I_MGO],                                              // b4: MgO
        m[I_CAO],                                              // b5: CaO
        m[I_NA2O] + v,                                         // b6: Na2O + V
        v + libm::log(1.0 + m[I_H2O]),                         // b7: V + ln(1 + H2O)
        siti * fm,                                             // b11: (SiO2 + TiO2) * FM
        (m[I_SIO2] + ta + m[I_P2O5]) * (nk + m[I_H2O]),        // b12: (SiO2 + TA + P2O5) * (NK + H2O)
        m[I_AL2O3] * nk,                                       // b13: Al2O3 * NK
    ];
    let c_comb = [
        m[I_SIO2],                                             // c1: SiO2
        ta,                                                    // c2: TA
        fm,                                                    // c3: FM
        m[I_CAO],                                              // c4: CaO
        nk,                                                    // c5: NK
        libm::log(1.0 + v),                                    // c6: ln(1 + V)
        (m[I_AL2O3] + fm + m[I_CAO] - m[I_P2O5]) * (nk + v),   // c11: (Al2O3 + FM + CaO - P2O5) * (NK + V)
    ];
    let mut bt = [0.0; 10];
    for i in 0..10 {
        bt[i] = GRD_B_COEF[i] * b_comb[i];
    }
    let mut ct = [0.0; 7];
    for i in 0..7 {
        ct[i] = GRD_C_COEF[i] * c_comb[i];
    }
    (bt, ct)
}

/// The melt's VFT parameters: A = -4.55 and B, C from the composition.
/// All iron counts as FeO; H2O is the only volatile (see `basis_wt`). A
/// composition with no anhydrous oxides (or H2O of 100 wt% or more) has no
/// model; it gets B = C = 0, which is finite but meaningless, and
/// `in_grd_range` is false for it.
pub fn grd_vft(ox: &Oxides) -> Vft {
    let (bt, ct) = vft_terms(&mol_pct(ox));
    Vft { a: GRD_A, b: bt.iter().sum(), c: ct.iter().sum() }
}

/// log10 of the viscosity (Pa s) of the melt at `t_k` kelvin. Meaningful for
/// `t_k` above the melt's C and inside `in_grd_range`; at T = C it is
/// infinite.
pub fn grd_log10_viscosity(ox: &Oxides, t_k: f64) -> f64 {
    grd_vft(ox).log10_viscosity(t_k)
}

/// The glass transition temperature in kelvin: where log10 eta = 12 on the
/// melt's VFT curve (paper section 5.2; see `Vft::glass_transition_k`).
pub fn glass_transition_k(ox: &Oxides) -> f64 {
    grd_vft(ox).glass_transition_k()
}

/// Calibration range of each oxide (wt%, min and max) in the order SiO2 TiO2
/// Al2O3 FeO(T) MnO MgO CaO Na2O K2O P2O5 H2O. Paper section 2: "calibrated
/// on melt compositions spanning oxide contents (wt.%) of: SiO2 (41-79),
/// TiO2 (0-3), Al2O3 (0-23), FeOTot (0-12), MnO (0-0.3), MgO (0-32), CaO
/// (0-26), Na2O (0-11), K2O (0.3-9), P2O5 (0-1.2). Dissolved volatile
/// contents vary from about 0 to 8 wt.% H2O and 0 to 4 wt.% F."
const GRD_WT_RANGE: [(f64, f64); 11] = [
    (41.0, 79.0),
    (0.0, 3.0),
    (0.0, 23.0),
    (0.0, 12.0),
    (0.0, 0.3),
    (0.0, 32.0),
    (0.0, 26.0),
    (0.0, 11.0),
    (0.3, 9.0),
    (0.0, 1.2),
    (0.0, 8.0),
];

/// The calculator's accepted wt% total of the 12 columns: "The model is valid
/// for weight percent totals between 97% and 103%." (grdViscosity.html;
/// grd08.js `minTotalWtPct`, `maxTotalWtPct`).
const GRD_TOTAL_WT: (f64, f64) = (97.0, 103.0);

/// The calculator's permissible temperature range, 600 to 1800 degC (grdViscosity.html:
/// "The permissible temperature range is 600 C to 1800 C"; grd08.js
/// `minTempC`, `maxTempC`).
const GRD_T_C: (f64, f64) = (600.0, 1800.0);

/// Celsius to kelvin, as the calculator adds it (grd08.js: `T = tempC + 273.15`).
const C_TO_K: f64 = 273.15;

/// The viscosity span the calibration data cover, log10 Pa s: "viscosities
/// 10^-1 to 10^13.8" for the anhydrous set (paper section 2; the volatile
/// set spans 10^0.1 to 10^13.4, inside it).
const GRD_LOG_ETA: (f64, f64) = (-1.0, 13.8);

/// Whether this composition at `t_k` kelvin lies inside what the model was
/// built on, so its viscosity can be trusted to the paper's accuracy
/// (RMSE 0.40 log units, section 4.1). All must hold:
/// - the 12-column wt% total is 97 to 103 (calculator rule);
/// - every oxide is inside its calibration range (paper section 2), H2O up to
///   8 wt%;
/// - T is 600 to 1800 degC (the authors' permitted range), above C, and the
///   predicted log10 eta is inside the calibrated -1 to 13.8.
///
/// judgment: the oxide ranges are tested on the rescaled basis (anhydrous +
/// H2O = 100, the paper's "wt.%N" column of Table 2), since that is what the
/// model computes from. judgment: the calculator's range, not the wider data
/// span (hydrous data reach down to 245 degC, anhydrous up to 1705 degC), is
/// the temperature limit, the stricter of the two stated. judgment: the
/// calibration lists no CO2, S or Cl (section 7), so those are not tested
/// beyond the total.
pub fn in_grd_range(ox: &Oxides, t_k: f64) -> bool {
    let Some(w) = basis_wt(ox) else {
        return false;
    };
    let total: f64 = basis_raw(ox).iter().sum();
    if !(total >= GRD_TOTAL_WT.0 && total <= GRD_TOTAL_WT.1) {
        return false;
    }
    for (i, (lo, hi)) in GRD_WT_RANGE.iter().enumerate() {
        if !(w[i] >= *lo && w[i] <= *hi) {
            return false;
        }
    }
    if !(t_k >= GRD_T_C.0 + C_TO_K && t_k <= GRD_T_C.1 + C_TO_K) {
        return false;
    }
    let vft = grd_vft(ox);
    if !(t_k > vft.c) {
        return false;
    }
    let log_eta = vft.log10_viscosity(t_k);
    log_eta >= GRD_LOG_ETA.0 && log_eta <= GRD_LOG_ETA.1
}

#[cfg(test)]
#[path = "../../../tests/world/chem/lava__tests.rs"]
mod tests;
