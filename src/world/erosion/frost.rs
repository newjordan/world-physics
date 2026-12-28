//! Frost shattering: bedrock cracked by segregation ice where the rock sits in the frost-cracking window.
//!
//! THE WINDOW. Ice grows and cracks rock at rock temperatures between -8 C and -3 C (Anderson 1998, as quoted by Andersen et al.
//! 2015 and Sharma et al. 2022: `frost.md` 1). The year's temperature at a place is `T(t) = MAT + A sin(2 pi t / year)`
//! (`Cell::warm` and half its `swing`), so the share of the year in the window is exact (`window_share`).
//!
//! THE RATE. No source read prints a law from cracking intensity to m/yr (`frost.md`): Marshall et al. 2015's Oregon Coast Range,
//! 0.2 mm/yr at the glacial maximum and 0.08 mm/yr now; Matsuoka 2006's rock walls, 0.1 mm/yr in pebble falls; Mair et al. 2020's
//! Eiger limestone, 0.5-3.5 mm/yr. judgment: `FROST_MM_YR` 0.5 mm/yr in a window that is occupied all year (an alpine rock that is
//! in it a fifth of the year then loses 0.1 mm/yr, the middle of those), times the share of the year in the window, times a water
//! factor (the dry Antarctic nunataks had the cycles and "little breakage", Matsuoka et al. 1990: `min(1, runoff / 0.1 m/yr)`,
//! judgment), times the bedrock's exposure (cover over 20 cm stops it at positive mean temperature, Andersen et al. 2015:
//! `1 - min(1, h / 0.2 m)`). What breaks is debris of `FROST_PROD` (judgment).

use super::types::*;
use libm::asin;

pub const WINDOW_LO_K: f64 = 273.15 - 8.0;
pub const WINDOW_HI_K: f64 = 273.15 - 3.0;
/// judgment (module doc).
pub const FROST_M_YR: f64 = 0.5e-3;
pub const FROST_WET_M_YR: f64 = 0.1;
pub const FROST_COVER_M: f64 = 0.2;
/// judgment: shattered rock is half gravel, a third sand, the rest fines.
pub const FROST_PROD: [f64; NC] = [0.5, 0.3, 0.2];

/// The share of the year a temperature `mean + amp sin(phase)` spends between `lo` and `hi` (phase uniform in the year).
pub fn window_share(mean: f64, amp: f64, lo: f64, hi: f64) -> f64 {
    let cdf = |x: f64| -> f64 {
        if amp <= 1.0e-9 {
            return if x >= mean { 1.0 } else { 0.0 };
        }
        let u = (x - mean) / amp;
        if u <= -1.0 {
            0.0
        } else if u >= 1.0 {
            1.0
        } else {
            0.5 + asin(u) / std::f64::consts::PI
        }
    };
    (cdf(hi) - cdf(lo)).clamp(0.0, 1.0)
}

/// Frost shatter the bedrock for `dt_yr` years. `temp(k)` gives the mean and half-swing temperature (K) and `runoff_m_yr(k)` the net
/// water. Returns the mass released, kg.
pub fn shatter(p: &mut Patch, dt_yr: f64, temp: &dyn Fn(usize) -> (f64, f64), runoff_m_yr: &dyn Fn(usize) -> f64) -> f64 {
    let mut tot = 0i64;
    for k in 0..p.len() {
        if p.fixed[k] || p.zb[k] <= p.sea_m {
            continue;
        }
        let r = p.rock[k] as usize;
        if r >= p.rocks.len() {
            continue;
        }
        let (m, a) = temp(k);
        let share = window_share(m, a, WINDOW_LO_K, WINDOW_HI_K);
        if share <= 0.0 {
            continue;
        }
        let wet = (runoff_m_yr(k) / FROST_WET_M_YR).clamp(0.0, 1.0);
        let h = p.thickness(k);
        let expo = 1.0 - (h / FROST_COVER_M).min(1.0);
        let dz = FROST_M_YR * share * wet * expo * dt_yr;
        let units = p.units_of_lowering(k, dz);
        if units <= 0 {
            continue;
        }
        let mut parts = [0i64; NC];
        split_units(units, &FROST_PROD, &mut parts);
        p.cut_bedrock(k, units);
        p.books.released[r] += units;
        for c in 0..NC {
            if parts[c] > 0 {
                p.put_below(k, r * NC + c, parts[c]);
            }
        }
        tot += units;
    }
    tot as f64 * UNIT_KG
}
