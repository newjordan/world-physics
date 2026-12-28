//! REALM RIFT: the realm's own ground stretches, subsides and keeps its base level.
//!
//! WHAT WAS MISSING. The realm takes ONE height from the globe (the footprint's continental mean, `Spot::foot_cont_m`) and shifts every continental
//! column by it (`Realm::ground_next`, `globe_off_m`), so a rift under the window moves the whole window together and nothing in it subsides on its
//! own: no shelf, no basin, no room for the thick pile an iron formation needs (ANOXIC v4: 0-11 shelf columns, the thickest iron bed 211 m against
//! Hamersley's 2.5 km). The globe knows the parcel was stretched (seed 22: beta 2.13 at -56 Ma, 52.6 -> 23.3 km of crust); it cannot say which
//! columns of the 240 x 176 km window took how much. This module gives the window its own beta(x).
//!
//! THE RULE (`Settings::rift_stretch`, off by default). Where the record says the realm's parcel was stretched (`Spot::beta > 1`, a finite
//! `rift_age_myr`):
//!  * the PROFILE is GLOBE LAND v9's: the crust thins toward the breakup line over `RIFT_ZONE_M`, h(x) = h_e + (top - h_e) x / W, h_e = `RIFT_BREAK_M`
//!    (7 km, Whitmarsh et al. 2001), top = the crust the parcel had before it was stretched (the last unstretched spot's, else the present crust x
//!    beta), W = 300 km. The window's mean position along the profile is the parcel's own mean thickness `top / beta`: x_mean = W (h_mean - h_e) /
//!    (top - h_e). A column at `s` km from the window's centre in the direction away from the line stands at x = x_mean + s (clamped to [0, W]) and
//!    takes `beta_c = top / h(x)`.
//!  * the LINE'S DIRECTION is the bearing of the nearest ridge or rift the record has at the first spot after the stretching (the breakup the
//!    stretching led to; `Spot::near`), fixed to the plate afterwards. judgment: the window's boundary-normal is the globe's bearing at that spot;
//!    the globe's cell is 171 km, so the bearing is as good as its cell. With no ridge or rift in the record's reach the window is left as it was.
//!  * each column's height reference then moves by McKenzie 1978 / T&S eq. 4.232 in the globe's own dry frame (`rift_uplift_m`, the globe's
//!    function): `e(beta, age) = -top (1 - 1/beta) (rho_m - rho_c) / rho_m + rift_uplift_m(beta, age)`: the Airy drop of the thinned crust, then the
//!    lithosphere's heat lifting it and decaying (the thermal subsidence). The realm's own sediment and water are the isostasy's load on top.
//!  * WHAT THE REALM TAKES is the column's departure from the window's mean: `e_c - mean(e)` over the continental columns. The window's mean stays the
//!    globe's (the hold on `foot_cont_m` is unchanged: the globe's cell is the map's size, so it gives the mean, the realm the relief within it),
//!    which also keeps what the globe's own thinning moved out of the window out of the books: THE CRUST IS MOVED, NEVER MADE. No mole enters or
//!    leaves; the offset is a reference height like the thermal term (`th_m`) and ONE GROUND's steering (`steer_m`): `GroundCol::z_ref_m`.
//!
//! NOT HERE (said, not hidden): the globe's slow rift phase (`Land::slow_rift`, off under v10) gives no beta history, only the parcel's two
//! numbers; the profile is one linear taper (the globe's v9 spec), not a hinge zone with a necking domain; the column's thermal term is sampled at the
//! epoch's start (a 20 Myr step of a curve with a 50-110 Myr time constant); a window the line crosses (x < 0) keeps its continental crust at
//! beta = top / h_e (the line's own floor is the map's, not made here); off-axis stretching (a window not normal to the line) is a one-direction taper.

use super::*;
use crate::world::globe::{rift_uplift_m, Bound, Spot, RHO_C, RIFT_BREAK_M, RIFT_ZONE_M};

/// What the record says about the parcel's stretching at one ground: the crust before it, the factor, its age, and the bearing of the line.
#[derive(Clone, Copy, Debug)]
pub struct RiftEvent {
    /// The crust the parcel had before the stretching, m.
    pub top_m: f64,
    /// The parcel's (the window's mean) stretching factor now and the Myr since it was stretched.
    pub beta: f64,
    pub age_myr: f64,
    /// The bearing, degrees clockwise from north, from the window toward the breakup line.
    pub bearing_deg: f64,
    /// The index of the first spot of the stretched run.
    pub first_spot: usize,
}

/// One ground's rift as it was laid on the window: the event, the window's mean place on the taper, and per continental column its x (km), beta,
/// the absolute reference `e` (m) and the offset the realm took (m, zero mean).
#[derive(Clone, Debug, Default)]
pub struct RiftRow {
    pub t: usize,
    pub event_beta: f64,
    pub age_myr: f64,
    pub top_m: f64,
    pub bearing_deg: f64,
    pub x_mean_km: f64,
    pub cols: Vec<RiftCol>,
}

#[derive(Clone, Copy, Debug, Default)]
pub struct RiftCol {
    pub c: usize,
    pub x_km: f64,
    pub beta: f64,
    pub e_m: f64,
    pub offset_m: f64,
}

/// The stretching of the realm's parcel at ground `g` (spot `g` of the record), None if it is not stretched there or the record has no breakup
/// line in reach.
pub fn event_at(spots: &[Spot], g: usize) -> Option<RiftEvent> {
    let s = spots.get(g)?;
    if !s.found || !(s.beta > 1.0 + 1.0e-9) || !s.rift_age_myr.is_finite() {
        return None;
    }
    let mut j = g;
    while j > 0 && spots[j - 1].found && spots[j - 1].beta > 1.0 + 1.0e-9 {
        j -= 1;
    }
    let top_m = if j > 0 && spots[j - 1].found && spots[j - 1].continent && spots[j - 1].crust_m > 0.0 { spots[j - 1].crust_m } else { s.crust_m * s.beta };
    // the line: the nearest ridge or rift at the first spot of the run that has one, then fixed to the plate
    let near = (j..=g).find_map(|k| {
        let n = &spots[k].near;
        [Bound::Ridge, Bound::Rift].iter().filter_map(|&b| n[b as usize]).min_by(|a, b| a.km.total_cmp(&b.km))
    })?;
    Some(RiftEvent { top_m, beta: s.beta, age_myr: s.rift_age_myr, bearing_deg: near.bearing_deg, first_spot: j })
}

/// The window's mean place on the taper, km from the line: x = W (h_mean - h_e) / (top - h_e), h_mean = top / beta.
pub fn x_mean_km(ev: &RiftEvent) -> f64 {
    let h_mean = ev.top_m / ev.beta;
    (RIFT_ZONE_M * (h_mean - RIFT_BREAK_M) / (ev.top_m - RIFT_BREAK_M)).clamp(0.0, RIFT_ZONE_M) * 1.0e-3
}

/// A column's stretching factor at `x_km` from the line: beta = top / h(x), h(x) = h_e + (top - h_e) x / W.
pub fn beta_at(top_m: f64, x_km: f64) -> f64 {
    let x = (x_km * 1.0e3).clamp(0.0, RIFT_ZONE_M);
    let h = RIFT_BREAK_M + (top_m - RIFT_BREAK_M) * x / RIFT_ZONE_M;
    top_m / h
}

/// McKenzie's reference height of a column of stretching `beta`, `age_myr` after it: the thinned crust's Airy drop and the lithosphere's heat lifting
/// it (T&S 4.232, the globe's dry frame, `rift_uplift_m`), m, against the column unstretched. REALM IRON v2: the globe's thermal term IS the book's
/// since GLOBE LAND v13 squared its coefficient (`TS_COEF`; the test `the_globes_thermal_term_is_the_books_own_since_v13` reads the two bit for bit
/// over a grid), so `Settings::rift_ts` (the book's coefficient beside the globe's 2.322) is gone: nothing is left for it to differ in.
pub fn reference_m(top_m: f64, beta: f64, age_myr: f64, rho_m: f64) -> f64 {
    if beta <= 1.0 {
        return 0.0;
    }
    -top_m * (1.0 - 1.0 / beta) * (rho_m - RHO_C) / rho_m + rift_uplift_m(beta, age_myr)
}

/// T&S eq. 4.232's thickness law is `yL^2 = (yL0 / alpha)^2 + (2.32)^2 kappa t` (eq. 4.126: `yL = 2.32 (kappa t)^(1/2)`); the book prints the
/// coefficient as "2.32^2" (`source notes: realm-iron.md`: the book's Figure 4.53 reads hsb(50 Myr) = 8.45 km at alpha 2; 2.32^2 gives 8.50,
/// 2.322 gave 6.74). KEPT AS THE CHECK: an independent reading of the book that does not call the globe, which the tests hold the globe's `rift_uplift_m`
/// against.
pub const TS_COEF: f64 = 2.32 * 2.32;
// The example's constants (T&S 4.25, quoted in `realm-iron.md`): yL0 150 km, alpha_v 3e-5 /K, T1 - T0 1300 K, kappa 1 mm2/s.
const TS_LITH_M: f64 = 150.0e3;
const TS_ALPHA_V: f64 = 3.0e-5;
const TS_DT_K: f64 = 1300.0;
const TS_KAPPA: f64 = 1.0e-6;

/// The thermal term of T&S eq. 4.232 with its coefficient as the book prints it (`TS_COEF`), the globe's dry frame: the heat of the thinned
/// lithosphere lifting the column, m, `age_myr` after the stretching by `beta`; zero once the lithosphere has thickened back to `yL0`.
pub fn rift_uplift_ts_m(beta: f64, age_myr: f64) -> f64 {
    if beta <= 1.0 || !age_myr.is_finite() {
        return 0.0;
    }
    let t = age_myr.max(0.0) * 1.0e6 * crate::world::chem::planet::YEAR_S;
    let c = TS_LITH_M * TS_ALPHA_V * TS_DT_K / (1.16 * std::f64::consts::PI.sqrt());
    (c * (1.0 - (1.0 / (beta * beta) + TS_COEF * TS_KAPPA * t / (TS_LITH_M * TS_LITH_M)).sqrt())).max(0.0)
}

/// The syn-rift drop (age 0) and the thermal subsidence since, m, positive down: the drop `-(e(beta, 0))` and the subsidence `e(beta, 0) - e(beta,
/// age)`. (For the tests that read the curve against McKenzie's and Watts & Steckler's.)
pub fn subsidence_m(top_m: f64, beta: f64, age_myr: f64, rho_m: f64) -> (f64, f64) {
    let e0 = reference_m(top_m, beta, 0.0, rho_m);
    let ea = reference_m(top_m, beta, age_myr, rho_m);
    (-e0, e0 - ea)
}

impl Realm {
    /// REALM RIFT: the continental columns' offsets at ground `t_next` (`Settings::rift_stretch`), m, the window's mean removed: zero everywhere
    /// for an ocean column, off, or a record with no stretching at that ground. Logs the row in `rift_rows`.
    pub(super) fn rift_offsets(&mut self, t_next: usize, rho_m: f64) -> Vec<f64> {
        let n = self.cols.len();
        let mut out = vec![0.0; n];
        if !self.set.rift_stretch {
            return out;
        }
        let Some(drive) = self.world.drive.clone() else { return out };
        // (the probe: the record's ground `shift` epochs on, its age carried past the record's end by the epochs it runs beyond)
        let last = drive.spots.len() - 1;
        let g = (t_next + self.set.rift_shift).min(last);
        let Some(mut ev) = event_at(&drive.spots, g) else { return out };
        ev.age_myr += (t_next + self.set.rift_shift - g) as f64 * self.set.epoch_years * 1.0e-6;
        let cont: Vec<usize> = (0..n).filter(|&c| self.cols[c].crust != Crust::Ocean).collect();
        if cont.is_empty() {
            return out;
        }
        let (mut cx, mut cy) = (0.0, 0.0);
        for &c in &cont {
            cx += f64::from(self.cols[c].at.0);
            cy += f64::from(self.cols[c].at.1);
        }
        let k = cont.len() as f64;
        let (cx, cy) = (cx / k, cy / k);
        // the unit vector (east, north) toward the line; a column's `s` is its distance from the centre away from it
        let b = ev.bearing_deg.to_radians();
        let (de, dn) = (b.sin(), b.cos());
        let xm = x_mean_km(&ev);
        let mut cols: Vec<RiftCol> = Vec::with_capacity(cont.len());
        for &c in &cont {
            let (px, py) = (f64::from(self.cols[c].at.0) - cx, f64::from(self.cols[c].at.1) - cy);
            let s = -(px * de + py * dn);
            let x_km = (xm + s).clamp(0.0, RIFT_ZONE_M * 1.0e-3);
            let beta = beta_at(ev.top_m, x_km);
            cols.push(RiftCol { c, x_km, beta, e_m: reference_m(ev.top_m, beta, ev.age_myr, rho_m), offset_m: 0.0 });
        }
        let mean = cols.iter().map(|r| r.e_m).sum::<f64>() / k;
        for r in &mut cols {
            r.offset_m = r.e_m - mean;
            out[r.c] = r.offset_m;
        }
        self.rift_rows.push(RiftRow { t: t_next, event_beta: ev.beta, age_myr: ev.age_myr, top_m: ev.top_m, bearing_deg: ev.bearing_deg, x_mean_km: xm, cols });
        out
    }
}

/// REALM IRON (12-05), A DIAGNOSTIC (`Realm::iron_trace`, off when None): where the iron the precipitation laid goes. At every path of the
/// epoch (`mark!`) the Fe of every precipitated bed (`Origin::Precipitated`: the iron sea's mud and carbonate, the shelf's carbonate, the pans'
/// salts) is read per column and per BIRTH EPOCH, and what each path changed is kept (exact, i128 mol): the iron sea's `iron_sea` path gives
/// what was laid, the paths after it what each took. Reads only: the realm's state is untouched.
#[derive(Clone, Debug, Default)]
pub struct FeTrace {
    /// Per birth epoch, per column: the Fe (mol) of the precipitated beds at the last mark.
    pub prev: Vec<Vec<i128>>,
    /// The path names, in the order they first moved Fe.
    pub paths: Vec<&'static str>,
    /// (epoch played, path, birth epoch of the beds, column, change in mol): only the changes that are not zero.
    pub moves: Vec<(u16, u16, u16, u32, i128)>,
}

impl FeTrace {
    /// The Fe (mol) the path moved, by birth epoch: (lost, gained), summed over the columns.
    pub fn by_path(&self, path: &str, birth: Option<usize>) -> (i128, i128) {
        let Some(k) = self.paths.iter().position(|&p| p == path) else { return (0, 0) };
        let (mut lost, mut gained) = (0i128, 0i128);
        for &(_, p, b, _, d) in &self.moves {
            if usize::from(p) == k && birth.map_or(true, |x| usize::from(b) == x) {
                if d < 0 {
                    lost += -d;
                } else {
                    gained += d;
                }
            }
        }
        (lost, gained)
    }
    /// The Fe (mol) of the beds born at `birth` now (the sum over the columns of the last mark).
    pub fn now(&self, birth: usize) -> i128 {
        self.prev.get(birth).map_or(0, |v| v.iter().sum())
    }
}

impl Realm {
    /// REALM IRON: read the Fe of the precipitated beds per column and birth epoch and log what `path` changed since the last mark.
    pub(super) fn iron_trace_mark(&mut self, t: usize, path: &'static str) {
        let Some(mut tr) = self.iron_trace.take() else { return };
        let n = self.cols.len();
        let ife = El::Fe as usize;
        let mut now: Vec<Vec<i128>> = vec![vec![0i128; n]; EPOCHS + 1];
        for (c, col) in self.cols.iter().enumerate() {
            for b in &col.beds {
                if b.layer.origin != Origin::Precipitated {
                    continue;
                }
                if let Ok(w) = b.layer.elements_wide() {
                    if w[ife] != 0 {
                        now[b.born.min(EPOCHS)][c] += w[ife];
                    }
                }
            }
        }
        if tr.prev.is_empty() {
            tr.prev = vec![vec![0i128; n]; EPOCHS + 1];
        }
        let k = match tr.paths.iter().position(|&p| p == path) {
            Some(k) => k,
            None => {
                tr.paths.push(path);
                tr.paths.len() - 1
            }
        };
        for b in 0..=EPOCHS {
            for c in 0..n {
                let d = now[b][c] - tr.prev[b][c];
                if d != 0 {
                    tr.moves.push((t as u16, k as u16, b as u16, c as u32, d));
                }
            }
        }
        tr.prev = now;
        self.iron_trace = Some(tr);
    }
}

// ---------------------------------------------------------------------------
// REALM IRON v2: THE PIN AND THE FOOTPRINT'S JUMPS
// ---------------------------------------------------------------------------

/// REALM IRON v2, THE FOOTPRINT AS THE EPOCH'S MEAN (`Settings::foot_epoch_mean`): the continental height the window is held to during the epoch that
/// starts at ground `k`. Off: the record's footprint mean at that ground, as ever (`Spot::foot_cont_m`: 63 points of the globe's 171 km cells over the
/// 240 x 176 km window, one instant). On: the mean of the two grounds that bound the epoch, `(foot[k] + foot[k+1]) / 2`, the trapezoid rule on the
/// parcel's track. The parcel travels 10^2-10^3 km an epoch (several cells) and the record samples its footprint at two instants of it; the footprint of
/// ONE instant is the mean over a handful of cells, so it carries the cell-to-cell scatter of the globe's field (grounds 4-7 of seed 22: 198, 447, 182,
/// 878 m, the cell's own height moving 1175, 1082, 963, 1508), and the epoch's own mean along the track is the quantity the realm's whole-epoch paths
/// (the rain's, the sea's) are driven by. The record's last ground has no epoch after it: its own value. A ground with no finite footprint falls back to
/// its neighbour's; none, NaN. judgment: the trapezoid, not a longer kernel (a longer one would smear the orogeny's genuine rise, +3 km over grounds 6-10).
pub fn foot_at(spots: &[Spot], k: usize, epoch_mean: bool) -> f64 {
    let Some(last) = spots.len().checked_sub(1) else { return f64::NAN };
    let a = spots[k.min(last)].foot_cont_m;
    if !epoch_mean || k >= last {
        return a;
    }
    let b = spots[k + 1].foot_cont_m;
    match (a.is_finite(), b.is_finite()) {
        (true, true) => 0.5 * (a + b),
        (true, false) => a,
        (false, true) => b,
        _ => f64::NAN,
    }
}

/// One ground's hold on the window's mean (`Settings::pin_load`, `Settings::foot_epoch_mean`): the footprint the realm was held to, the sag of its own
/// precipitates allowed on top of it, and the continental mean the ground then stood at (all against the sea, m).
#[derive(Clone, Copy, Debug, Default)]
pub struct PinRow {
    pub t: usize,
    pub foot_m: f64,
    pub sag_m: f64,
    pub mean_m: f64,
    /// The weight (kg/m2) of ALL the window's precipitated beds per continental column (what each would carry if the plate bore every kilogram of it beneath
    /// the continents), and the sag of that over `rho_m`, m: the bound the plate's sag stays under (the plate bears part of it outside the window and
    /// under the sea columns).
    pub load_kg_m2: f64,
    pub airy_m: f64,
    /// The continental columns' mean elastic thickness at the ground, m (the 450 C isotherm of each column's geotherm).
    pub te_m: f64,
}

/// The mean deflection, m (negative = down), of the window's continental columns `over` under `loads_kg_m2` (the weight each column's block carries),
/// by the plate's weights that are NOT renormalised to the window (`plate_weights`): the share of a load the plate bears beneath the window is
/// `sum_i raw[i][j]` (1 for a plate of the whole plane); what a cratonic plate of a large flexural parameter bears outside a window 1.4 of its
/// parameters wide is not here, and the window's mean sags by less than Airy's. The columns' own `te_m` and `rho_infill` are the plate's (the 450 C
/// isotherm, Watts 2016 via Bellas et al. 2022: the realm's own Te).
pub fn window_sag_m(cols: &[GroundCol], loads_kg_m2: &[f64], over: &[usize], set: &GroundSet) -> f64 {
    let n = cols.len();
    if n == 0 || over.is_empty() {
        return 0.0;
    }
    let raw = plate_weights(cols, set);
    let mut s = 0.0;
    for &i in over {
        for j in 0..n {
            s += raw[i * n + j] * loads_kg_m2[j];
        }
    }
    -s / (over.len() as f64 * set.rho_m)
}

impl Realm {
    /// REALM IRON v2, THE SAG THE WINDOW KEEPS (`Settings::pin_load`; 0 when off): ONE HISTORY held the continental mean to the globe's footprint at every
    /// ground, so what the window's own precipitates weigh (the iron sea's mud and carbonate, the shelf's carbonate, the pans' salts: `Origin::Precipitated`,
    /// matter the sea made, not window crust moved) was lifted back out of the mean ground by ground, and only departures from the mean could subside. The
    /// globe's footprint carries none of them (it knows no iron sea). The window's mean now stands at the footprint PLUS the plate's deflection under that
    /// weight (`window_sag_m`: the plate's own Te, so a window narrower than the flexural wavelength keeps only the share of it the plate bears beneath
    /// it); the load goes with its beds (turned over, cut, stripped), so over long times the mean follows the globe. Crust is moved, never made: nothing
    /// enters the books, the sag is a reference height as `th_m` and `steer_m` are. Columns whose floor arrives bare carry none.
    pub(super) fn pin_sag(&self, inputs: &[GroundCol], bare: &[bool], gset: &GroundSet) -> (f64, f64) {
        if !self.set.pin_load {
            return (0.0, 0.0);
        }
        // (returns the sag and the weight of all the precipitates per continental column)
        let area = self.area_m2();
        let n = self.cols.len();
        let loads: Vec<f64> = (0..n)
            .map(|c| {
                if bare[c] {
                    return 0.0;
                }
                self.cols[c].beds.iter().filter(|b| b.layer.origin == Origin::Precipitated).map(|b| b.layer.mass_g() * 1.0e-3 / area).sum::<f64>()
            })
            .collect();
        let cont: Vec<usize> = (0..n).filter(|&c| self.cols[c].crust != Crust::Ocean).collect();
        let sag = window_sag_m(inputs, &loads, &cont, gset);
        let per_cont = if cont.is_empty() { 0.0 } else { loads.iter().sum::<f64>() / cont.len() as f64 };
        (sag, per_cont)
    }
}
