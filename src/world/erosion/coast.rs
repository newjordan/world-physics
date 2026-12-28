//! The coast: waves from the wind, the sand they drive along the shore, and the cliffs they cut.
//!
//! WAVES. The world has no wave climate of its own beyond `Geology::surf`'s fetch law, so the same one is used: from the mean 10 m
//! wind and the fetch, the Shore Protection Manual 1984's `U_A = 0.71 U10^1.23`, `g Hs / U_A^2 = 0.283 tanh(0.0125 (g F /
//! U_A^2)^0.42)`, `g Ts / U_A = 7.54 tanh(0.077 (g F / U_A^2)^0.25)` (as `geology.rs` has it, via Deo, IIT Bombay), with the
//! world's gravity (the CEM's II-2-36 `g Hm0 / u*^2 = 4.13e-2 (g X / u*^2)^(1/2)` is the same family: `coast-waves.md` 1).
//!
//! BREAKING. Waves shoal and refract to the breaker line by conservation of wave energy flux and Snell's law in shallow water, `C
//! = sqrt(g d)` (CEM II-1-18, II-3-8), breaking where `H_b = gamma_b d_b`, `gamma_b` = 0.78 (McCowan; CEM II-4): `H_b^(5/2) =
//! H0^2 C_g0 cos(a0) sqrt(gamma_b) / (sqrt(g) cos(a_b))` and `sin(a_b) = sqrt(g H_b / gamma_b) sin(a0) / C0` (CEM III-2-14).
//!
//! LONGSHORE TRANSPORT. The CERC formula (CEM III-2-7b): `Q = K rho sqrt(g) H_b^(5/2) sin(2 a_b) / [16 sqrt(gamma_b) (rho_s - rho)
//! (1 - n)]` in m3/s, K = 0.39 for the significant height (the SPM's; Komar & Inman's 0.77 is for rms; the CEM warns the formula
//! overpredicts 2 to 5 times against dredging records and that K itself is uncertain by 1.9). The flux is spread over the surf zone's
//! width (Dean 1991's `x = (d / A)^(3/2)`, `voxel::dean_a`, to the breaker depth `H_b / gamma_b`, and the foreshore over it) and carried along the local shore
//! (normal from the surface's gradient) by whole units of the sand each node holds, to the two nodes downdrift. So spits grow where
//! the shore turns, and a bay's sand is carried out of it, with nothing made or lost.
//!
//! CLIFFS. Rock above the sea at the water's edge retreats by the waves at the field medians of Premaillon et al. 2018 (hard 2.9,
//! medium 10, weak 23 cm/yr; `RockInfo::wave_m_yr`; judgment: not scaled by the waves' height, off under 0.5 m); what falls is debris
//! in the rock's own classes on the sea side.
//!
//! NOT HERE: the cross-shore profile's response to storms (Kriebel & Dean 1993's time scale T_S, the Bruun rule): the profile is the
//! world's Dean profile in `voxel.rs`; tides.

use super::types::*;
use libm::{acos, asin, cos, sin, sqrt, tanh};

/// Breaker index (McCowan; CEM II-4-5): H_b = 0.78 d_b.
pub const GAMMA_B: f64 = 0.78;
/// CERC's K for the significant height (CEM III-2-7b).
pub const K_CERC: f64 = 0.39;

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Waves {
    /// Deep-water significant height and peak period (s), and the direction the waves travel toward (radians from +x toward +y).
    pub hs0: f64,
    pub tp: f64,
    pub dir: f64,
}

/// The waves a wind of `u10` makes over `fetch_m` of open sea, at gravity `g` (`geology.rs`'s SPM law).
pub fn fetch_waves(u10: f64, fetch_m: Option<f64>, g: f64) -> (f64, f64) {
    let ua = 0.71 * u10.max(0.0).powf(1.23);
    if ua <= 0.0 {
        return (0.0, 0.0);
    }
    match fetch_m {
        Some(f) => {
            let n = g * f / (ua * ua);
            (0.283 * tanh(0.0125 * n.powf(0.42)) * ua * ua / g, 7.54 * tanh(0.077 * n.powf(0.25)) * ua / g)
        }
        None => (0.283 * ua * ua / g, 7.54 * ua / g),
    }
}

/// The breaker height (m) and angle (rad) of waves `hs0`, `tp` coming in at `alpha0` to the shore normal, gravity `g`.
pub fn breaker(hs0: f64, tp: f64, alpha0: f64, g: f64) -> (f64, f64) {
    let c0 = g * tp / (2.0 * std::f64::consts::PI);
    let cg0 = 0.5 * c0;
    let mut ab = alpha0;
    let mut hb = hs0;
    for _ in 0..30 {
        hb = (hs0 * hs0 * cg0 * cos(alpha0) * sqrt(GAMMA_B) / (sqrt(g) * cos(ab).max(0.05))).powf(0.4);
        let sb = (sqrt(g * hb / GAMMA_B) / c0 * sin(alpha0)).clamp(-1.0, 1.0);
        ab = asin(sb);
    }
    (hb, ab)
}

/// The longshore sediment transport of waves breaking at `hb` and `ab`, m3/s of sediment (porosity included): the CERC formula.
pub fn cerc_m3_s(hb: f64, ab: f64, g: f64, rho_s: f64, rho_w: f64, porosity: f64) -> f64 {
    K_CERC * rho_w * sqrt(g) * hb.powf(2.5) * sin(2.0 * ab) / (16.0 * sqrt(GAMMA_B) * (rho_s - rho_w) * (1.0 - porosity))
}

#[derive(Clone, Debug)]
pub struct CoastParams {
    pub gravity: f64,
    pub waves: Waves,
    pub rho_w: f64,
    pub rho_s: f64,
    /// The most substeps a step may take.
    pub max_sub: usize,
}

#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct CoastStats {
    pub moved_kg: f64,
    pub cliff_kg: f64,
    pub exported_kg: f64,
    pub substeps: usize,
    /// Fines the breaking waves lifted off the shore and carried seaward (`winnow`), kg, and the share of it that left the patch.
    pub winnowed_kg: f64,
    pub winnow_exported_kg: f64,
}

/// The shore's normal pointing to the sea (the downslope of the surface), from a 3x3 gradient.
fn normal(p: &Patch, i: usize, j: usize) -> Option<(f64, f64)> {
    let (nx, ny) = (p.nx, p.ny);
    if i == 0 || j == 0 || i + 1 >= nx || j + 1 >= ny {
        return None;
    }
    let z = |a: usize, b: usize| p.surface(b * nx + a);
    let gx = (z(i + 1, j - 1) + 2.0 * z(i + 1, j) + z(i + 1, j + 1)) - (z(i - 1, j - 1) + 2.0 * z(i - 1, j) + z(i - 1, j + 1));
    let gy = (z(i - 1, j + 1) + 2.0 * z(i, j + 1) + z(i + 1, j + 1)) - (z(i - 1, j - 1) + 2.0 * z(i, j - 1) + z(i + 1, j - 1));
    let m = sqrt(gx * gx + gy * gy);
    if m < 1.0e-9 {
        return None;
    }
    Some((-gx / m, -gy / m))
}

/// A node's longshore push: where it sends sand (two nodes with weights) and the flux (m3/s of sand, porosity in) it carries.
fn node_flux(p: &Patch, cp: &CoastParams, i: usize, j: usize, dbreak: f64, foreshore: f64, hb_cache: &mut Option<(f64, f64)>) -> Option<(f64, [(usize, f64); 2])> {
    let (nx, ny) = (p.nx as i64, p.ny as i64);
    let (nxn, nyn) = normal(p, i, j)?;
    // the waves travel toward (wx, wy); against the shore normal (landward is -n) they come in at alpha0
    let (wx, wy) = (cos(cp.waves.dir), sin(cp.waves.dir));
    let c = -(wx * nxn + wy * nyn);
    if c <= 0.05 {
        return None;
    }
    let a0 = acos(c.min(1.0));
    // the along-shore tangent and which way the waves' alongshore component goes
    let (tx, ty) = (-nyn, nxn);
    let s = wx * tx + wy * ty;
    if s.abs() < 1.0e-9 {
        return None;
    }
    let sign = if s > 0.0 { 1.0 } else { -1.0 };
    let (hb, ab) = breaker(cp.waves.hs0, cp.waves.tp, a0, cp.gravity);
    *hb_cache = Some((hb, ab));
    let q = cerc_m3_s(hb, ab, cp.gravity, cp.rho_s, cp.rho_w, POROSITY[SAND]).abs();
    // the width the drift is spread over: the surf zone (Dean's profile to the breaker depth) and the swash over it (the foreshore's slope
    // up to as high as the breaker is deep), `voxel.rs`'s own beach, so a node's share is its width over that and a whole cross-section
    // carries CERC's Q
    let xb = (dbreak / crate::world::voxel::dean_a()).powf(1.5) + dbreak / foreshore;
    let flux = q * (p.dx / xb.max(p.dx)).min(1.0);
    // downdrift: the dominant axis one node, the other split
    let (dx_, dy_) = (sign * tx, sign * ty);
    let (si, sj, frac) = if dx_.abs() >= dy_.abs() { (if dx_ > 0.0 { 1i64 } else { -1 }, 0i64, (dy_ / dx_.abs()).abs()) } else { (0i64, if dy_ > 0.0 { 1i64 } else { -1 }, (dx_ / dy_.abs()).abs()) };
    let (i1, j1) = (i as i64 + si, j as i64 + sj);
    let (i2, j2) = if si != 0 { (i1, j1 + if dy_ > 0.0 { 1 } else { -1 }) } else { (i1 + if dx_ > 0.0 { 1 } else { -1 }, j1) };
    let ok = |a: i64, b: i64| a >= 0 && b >= 0 && a < nx && b < ny;
    if !ok(i1, j1) {
        return None;
    }
    let t1 = (j1 * nx + i1) as usize;
    let t2 = if ok(i2, j2) { (j2 * nx + i2) as usize } else { t1 };
    Some((flux, [(t1, 1.0 - frac), (t2, frac)]))
}

/// Metres of sand per unit of mass at a node: the mean over the rocks' sand it holds (the first rock's where none).
fn sand_inv_bulk(p: &Patch, k: usize) -> f64 {
    let (mut num, mut den) = (0.0, 0.0);
    for r in 0..NR {
        let m = p.cov[k * NSP + r * NC + SAND] as f64;
        num += m * p.inv_bulk(r * NC + SAND);
        den += m;
    }
    if den > 0.0 { num / den } else { p.inv_bulk(SAND) }
}

/// Carry the sand along the shore for `dt_yr` years, then cut the cliffs.
///
/// THE SCHEME. The CERC flux is the capacity of the surf zone to carry sand along the shore; a node of the surf zone sends its share of
/// it to the two nodes downdrift (`node_flux`). Three things keep it a transport and not a pump (the first pass emptied a 29 m sand wedge
/// to -29 m and piled 35 m on the node where the chain ended, the substep cap of 100,000 reached every step):
///  * what a node can give is the sand it holds ABOVE the depth the surf stirs (`dbreak` under the sea: below it longshore transport
///    does not reach), never more than that, so the transport is limited by supply where the beach has none;
///  * what a node can take is the sand it can hold under the berm's crest (`BERM_M` over the sea): a full beach does not take more, the
///    sender keeps it (a shore that cannot take sand stops the drift as a groin does); a node deeper than the surf zone takes none;
///  * the substep is half the residence time of the sand the surf zone holds (`0.5 sum(movable) / sum(flux)`): it falls as the transport
///    is faster or the beach is thinner, and a thin node is simply emptied in a substep (positive and exact at any step, so a quarter-year
///    step is simulated whole: no cap is reached, `CoastStats::substeps` says how many).
pub fn step(p: &mut Patch, cp: &CoastParams, dt_yr: f64) -> CoastStats {
    step_with(p, cp, dt_yr, false)
}

/// The berm's height over still water and the foreshore's slope of waves `hs0`, `tp` on sand of `d_m`, gravity `g` (EROSION v4: the
/// measured laws in place of `voxel.rs`'s judged 2 m and 0.1). Takeda & Sunamura 1982 (as Okazaki & Sunamura 1994 p. 102 print it):
/// `B_h = 0.125 (g T^2)^(3/8) H_b^(5/8)`; Sunamura 1984's field relation (Okazaki & Sunamura 1994 p. 105 eq. 9): `tan a = 0.12 (g T^2)^(1/4)
/// D^(1/4) / H_b^(1/2)` (`source notes: coast-waves.md` 5; Bujan et al. 2019's grain-size fit, 0.070 at 0.3 mm, agrees within 15 % on
/// the coast tile: `beach-dune-v4.md` 2). Both are fits to Earth's beaches (Sunamura's at H_b 0.8-1.6 m, T 6-12 s); with g explicit.
pub fn berm_and_foreshore(hs0: f64, tp: f64, d_m: f64, g: f64) -> (f64, f64) {
    let (hb, _) = breaker(hs0, tp, 0.0, g);
    let gt2 = g * tp * tp;
    let berm = 0.125 * gt2.powf(0.375) * hb.powf(0.625);
    let fore = (0.12 * gt2.powf(0.25) * d_m.powf(0.25) / hb.max(1.0e-6).sqrt()).min(1.0);
    (berm, fore)
}

/// `step`, with the berm and the foreshore of the measured laws (`berm_and_foreshore`) when `measured_beach` (EROSION v4, opt-in:
/// `Params::coast_measured_beach`), else `voxel.rs`'s judged 2 m and 0.1.
pub fn step_with(p: &mut Patch, cp: &CoastParams, dt_yr: f64, measured_beach: bool) -> CoastStats {
    let mut st = CoastStats::default();
    if cp.waves.hs0 < 0.05 {
        return st;
    }
    let dt_s = dt_yr * YEAR_S;
    let mut hb_cache = None;
    // the surf zone: from the breaker depth below the sea to the berm
    let (hb0, _) = breaker(cp.waves.hs0, cp.waves.tp, 0.0, cp.gravity);
    let dbreak = hb0 / GAMMA_B;
    let (berm, foreshore) = if measured_beach {
        berm_and_foreshore(cp.waves.hs0, cp.waves.tp, D_CLASS_M[SAND], cp.gravity)
    } else {
        (crate::world::voxel::BERM_M, crate::world::voxel::FORESHORE)
    };
    // the surf zone and the swash over it move sand (from the breaker depth to as high over still water as the breaker is deep: judgment);
    // the berm's crest is what a beach can be built up to
    let (floor, crest, swash_top) = (p.sea_m - dbreak, p.sea_m + berm, p.sea_m + dbreak);
    let (nx, ny) = (p.nx, p.ny);
    // the active nodes and their pushes (they change slowly: found once per step)
    let mut active: Vec<(usize, f64, [(usize, f64); 2])> = Vec::new();
    for j in 1..ny - 1 {
        for i in 1..nx - 1 {
            let k = j * nx + i;
            let z = p.surface(k);
            if p.fixed[k] || z < floor || z > swash_top || p.class_units(k, SAND) == 0 {
                continue;
            }
            if let Some((q, tg)) = node_flux(p, cp, i, j, dbreak, foreshore, &mut hb_cache) {
                active.push((k, q, tg));
            }
        }
    }
    let unit_per_m3 = cp.rho_s * (1.0 - POROSITY[SAND]) / UNIT_KG;
    if !active.is_empty() {
        let mut t = 0.0;
        let aidx: std::collections::HashMap<usize, usize> = active.iter().enumerate().map(|(i, a)| (a.0, i)).collect();
        while t < dt_s && st.substeps < cp.max_sub {
            // the sand each node can give: above the depth the surf stirs
            let movable = |p: &Patch, k: usize| -> i64 {
                let up = ((p.surface(k) - floor).max(0.0) / sand_inv_bulk(p, k)).floor() as i64;
                up.min(p.class_units(k, SAND))
            };
            // the substep: no node that holds a real share of the movable sand gives more than half of it (a thin node is simply emptied)
            let (mut sum_mov, mut n_mov, mut sum_rate) = (0.0f64, 0usize, 0.0f64);
            let movs: Vec<i64> = active.iter().map(|&(k, _, _)| movable(p, k)).collect();
            for (a, &(_, q, _)) in active.iter().enumerate() {
                if movs[a] > 0 {
                    sum_mov += movs[a] as f64;
                    n_mov += 1;
                    sum_rate += q * unit_per_m3;
                }
            }
            if n_mov == 0 || sum_rate <= 0.0 {
                break;
            }
            let m_ref = 0.25 * sum_mov / n_mov as f64;
            let mut dt_sub = dt_s - t;
            for (a, &(_, q, _)) in active.iter().enumerate() {
                if movs[a] as f64 >= m_ref {
                    dt_sub = dt_sub.min(0.5 * movs[a] as f64 / (q * unit_per_m3));
                }
            }
            let dt_sub = dt_sub.max(dt_s / 50_000.0).min(dt_s - t);
            // what each node wants to send this substep, and to which nodes
            let mut wanted: Vec<[i64; 2]> = Vec::with_capacity(active.len());
            for &(_, q, tg) in &active {
                let give = ((q * dt_sub * unit_per_m3).round() as i64).min(movs[wanted.len()]);
                let mut two = [0i64; 2];
                if give > 0 {
                    split_units(give, &[tg[0].1.max(0.0), tg[1].1], &mut two);
                }
                wanted.push(two);
            }
            // as far as the receivers have room. A node takes what it has room for PLUS what it sends on in the same substep (along a
            // uniform shore every node gives what it gets, so the beach stays as it is while the sand goes by); the sends are scaled down
            // where a node is asked for more, and the allowances are found again from the scaled sends (three times: it settles).
            let mut sent = wanted.clone();
            let room_of = |p: &Patch, tn: usize| -> i64 {
                let zt = p.surface(tn);
                if zt < floor { 0 } else { ((crest - zt).max(0.0) / sand_inv_bulk(p, tn)).floor() as i64 }
            };
            for _ in 0..3 {
                let mut demand: std::collections::HashMap<usize, i64> = std::collections::HashMap::new();
                for (a, w) in wanted.iter().enumerate() {
                    for qx in 0..2 {
                        if w[qx] > 0 {
                            *demand.entry(active[a].2[qx].0).or_insert(0) += w[qx];
                        }
                    }
                }
                let mut factor: std::collections::HashMap<usize, f64> = std::collections::HashMap::with_capacity(demand.len());
                for (&tn, &d) in &demand {
                    let f = if p.fixed[tn] {
                        1.0
                    } else {
                        let out_t = aidx.get(&tn).map_or(0, |&i| sent[i][0] + sent[i][1]);
                        ((room_of(p, tn) + out_t) as f64 / d as f64).clamp(0.0, 1.0)
                    };
                    factor.insert(tn, f);
                }
                for (a, w) in wanted.iter().enumerate() {
                    for qx in 0..2 {
                        sent[a][qx] = if w[qx] > 0 { (w[qx] as f64 * factor[&active[a].2[qx].0]).floor() as i64 } else { 0 };
                    }
                }
            }
            let mut moves: Vec<(usize, [i64; 2], [usize; 2])> = Vec::with_capacity(active.len());
            for (a, &(k, _, tg)) in active.iter().enumerate() {
                if sent[a][0] + sent[a][1] > 0 {
                    moves.push((k, sent[a], [tg[0].0, tg[1].0]));
                }
            }
            if moves.is_empty() {
                break;
            }
            for (k, sent, to) in moves {
                let total = sent[0] + sent[1];
                let mut w = [0.0f64; NR];
                let mut parts = [0i64; NR];
                // with a surface active layer (EROSION v5) the surf takes the sand from the top, the layer renewed from below as the beach
                // lowers (`Patch::take_top`): what it cannot take (gravel, fines) stays in the layer
                let got = if p.act_on() { Some(p.take_top(k, &[0, total, 0], (p.surface(k) - floor).max(0.0))) } else { None };
                if let Some(g) = got {
                    for r in 0..NR {
                        parts[r] = g[r * NC + SAND];
                    }
                } else {
                    for r in 0..NR {
                        w[r] = p.cov[k * NSP + r * NC + SAND] as f64;
                    }
                    split_units(total, &w, &mut parts);
                }
                for r in 0..NR {
                    let t_ = if got.is_some() { parts[r] } else { parts[r].min(p.cov[k * NSP + r * NC + SAND]) };
                    if t_ <= 0 {
                        continue;
                    }
                    if got.is_none() {
                        p.put(k, r * NC + SAND, -t_);
                    }
                    let mut two = [0i64; 2];
                    split_units(t_, &[sent[0] as f64, sent[1] as f64], &mut two);
                    for qx in 0..2 {
                        if two[qx] > 0 {
                            let before = p.books.exported[r * NC + SAND];
                            super::slope::deposit(p, to[qx], r * NC + SAND, two[qx]);
                            st.exported_kg += (p.books.exported[r * NC + SAND] - before) as f64 * UNIT_KG;
                        }
                    }
                    st.moved_kg += t_ as f64 * UNIT_KG;
                }
            }
            t += dt_sub;
            st.substeps += 1;
        }
    }
    cliffs(p, cp, dt_yr, &mut st);
    st
}

/// Wave-cut cliffs: rock above the sea beside the sea retreats at its `wave_m_yr`.
fn cliffs(p: &mut Patch, cp: &CoastParams, dt_yr: f64, st: &mut CoastStats) {
    if cp.waves.hs0 < 0.5 {
        return;
    }
    let (nx, ny) = (p.nx, p.ny);
    let a = p.cell_area();
    for j in 1..ny - 1 {
        for i in 1..nx - 1 {
            let k = j * nx + i;
            let hgt = p.surface(k) - p.sea_m;
            if p.fixed[k] || hgt < 1.0 {
                continue;
            }
            let r = p.rock[k] as usize;
            if r >= p.rocks.len() {
                continue;
            }
            // sea-facing neighbours (4)
            let mut sea_nb = [usize::MAX; 4];
            let mut n = 0;
            for (di, dj) in [(1i64, 0i64), (-1, 0), (0, 1), (0, -1)] {
                let m = ((j as i64 + dj) * nx as i64 + i as i64 + di) as usize;
                if p.surface(m) <= p.sea_m {
                    sea_nb[n] = m;
                    n += 1;
                }
            }
            if n == 0 {
                continue;
            }
            let vol = p.rocks[r].wave_m_yr * dt_yr * hgt * p.dx * n as f64;
            // the cover first, then the rock
            let h = p.thickness(k);
            let from_cover = vol.min(h * a);
            let mut debris = [0i64; NSP];
            if from_cover > 0.0 && h > 0.0 {
                let phi = (from_cover / (h * a)).clamp(0.0, 1.0);
                for s in 0..NSP {
                    let cur = p.cov[k * NSP + s];
                    let take = ((cur as f64 * phi).round() as i64).min(cur);
                    if take > 0 {
                        p.put(k, s, -take);
                        debris[s] += take;
                    }
                }
            }
            let rock_m3 = vol - from_cover;
            if rock_m3 > 0.0 {
                let units = p.units_of_lowering(k, rock_m3 / a);
                if units > 0 {
                    let mut parts = [0i64; NC];
                    split_units(units, &p.rocks[r].prod.clone(), &mut parts);
                    p.cut_bedrock(k, units);
                    p.books.released[r] += units;
                    for c in 0..NC {
                        debris[r * NC + c] += parts[c];
                    }
                }
            }
            // the debris goes to the sea neighbours, equally
            for s in 0..NSP {
                if debris[s] == 0 {
                    continue;
                }
                let mut w = [0.0f64; 4];
                for q in 0..n {
                    w[q] = 1.0;
                }
                let mut parts = [0i64; 4];
                split_units(debris[s], &w[..n], &mut parts[..n]);
                for q in 0..n {
                    if parts[q] > 0 {
                        let before = p.books.exported[s];
                        super::slope::deposit(p, sea_nb[q], s, parts[q]);
                        st.exported_kg += (p.books.exported[s] - before) as f64 * UNIT_KG;
                    }
                }
                st.cliff_kg += debris[s] as f64 * UNIT_KG;
            }
        }
    }
}

/// WINNOWING (EROSION v4, opt-in: `Params::coast_winnow`). Where waves break on a shore the silt and clay of its cover do not stay: the
/// turbulence holds them in suspension and the flow carries them seaward, to settle where the bed is out of the waves' reach (sources:
/// `source notes: beach-winnow-v4.md`). The fines class here is 0.02 mm (`D_CLASS_M`): its fall speed is under a millimetre a second
/// (Stokes) against the surf's centimetres a second of friction speed, while the sand (0.3 mm) and the gravel stay on the bed. So on a node of
/// the surf zone and the swash (`step`'s band: from the breaker depth under the sea to as high over it) that the waves reach (they travel
/// toward the shore, as `node_flux` judges it), the fines of the layer the waves stir (the band's own: the cover above the breaker depth,
/// `step`'s `movable` rule) leave in a round, the stirred layer's share of the node's fines (the cover is mixed through its depth), to the
/// lowest of the four neighbours lower than the node: a step down the shoreface a round, until they lie under the breaker depth, where they
/// stay (an outlet exports them). judgment: the whole stirred layer's fines in one round (250 yr): a storm's surf zone is cleared of
/// suspended fines in hours to days, so any rate is complete within a round; judgment: the breaker depth as the stirred depth, as `step`.
/// With a surface active layer (EROSION v5) the stirred layer is the active layer, cleaned to its sand and gravel (`Patch::take_top`), and the
/// fines go down the shoreface within the round to a hollow under the band or the held sea (out of the patch where the walk ends in the band).
/// Nothing is made or lost: the books stay exact. Returns (kg lifted, kg that left the patch).
pub fn winnow(p: &mut Patch, cp: &CoastParams) -> (f64, f64) {
    if cp.waves.hs0 < 0.05 {
        return (0.0, 0.0);
    }
    let (hb0, _) = breaker(cp.waves.hs0, cp.waves.tp, 0.0, cp.gravity);
    let dbreak = hb0 / GAMMA_B;
    let (floor, top) = (p.sea_m - dbreak, p.sea_m + dbreak);
    let (nx, ny) = (p.nx, p.ny);
    let (wx, wy) = (cos(cp.waves.dir), sin(cp.waves.dir));
    // the moves, judged on the ground as it stands (a node's fines laid on a neighbour are not lifted again in the same round)
    let mut moves: Vec<(usize, usize, [i64; NR])> = Vec::new();
    for j in 1..ny - 1 {
        for i in 1..nx - 1 {
            let k = j * nx + i;
            let z = p.surface(k);
            // with an active layer the band's floor itself is stirred: a node cut to the floor (the drift cuts to it) is in the band
            let lo = if p.act_on() { floor - p.act_m } else { floor };
            if p.fixed[k] || z < lo || z > top || p.class_units(k, FINES) == 0 {
                continue;
            }
            let Some((nxn, nyn)) = normal(p, i, j) else { continue };
            if -(wx * nxn + wy * nyn) <= 0.05 {
                continue;
            }
            let h = p.thickness(k);
            if h <= 0.0 {
                continue;
            }
            // with a surface active layer (EROSION v5) the stirred layer IS the active layer: its fines, and those the exchange brings up as
            // the surface lowers by them (`Patch::take_top`, below), until the layer is sand and gravel
            let share = if p.act_on() { 1.0 } else { ((z - floor) / h).clamp(0.0, 1.0) };
            // the lowest lower neighbour of four
            let mut to = usize::MAX;
            let mut zt = z;
            for m in [k - 1, k + 1, k - nx, k + nx] {
                let zm = p.surface(m);
                if zm < zt {
                    zt = zm;
                    to = m;
                }
            }
            if to == usize::MAX {
                if !p.act_on() {
                    continue;
                }
                // a hollow in the surf (EROSION v5): its fines still go with the surf (below)
                to = k;
            }
            let mut take = [0i64; NR];
            let mut any = false;
            for r in 0..NR {
                let c = if p.act_on() { p.act[k * NSP + r * NC + FINES] } else { p.cov[k * NSP + r * NC + FINES] };
                take[r] = ((c as f64 * share).floor() as i64).clamp(0, c);
                any |= take[r] > 0;
            }
            if any {
                moves.push((k, to, take));
            }
        }
    }
    let (mut lifted, mut gone) = (0.0, 0.0);
    for (k, to, mut take) in moves {
        if p.act_on() {
            // the active layer's fines and what the lowering brings up, no deeper than the band's floor
            let all: i64 = p.class_units(k, FINES);
            // the stirred layer is the active layer, stirred at the band's floor too (the floor is where the waves still stir the bed)
            let got = p.take_top(k, &[0, 0, all], (p.surface(k) - floor).max(0.0) + p.act_m);
            // in suspension the fines leave the surf zone within the round (USACE CEM III-1-31: silt "is easily removed from any shore where
            // wave action is moderate or severe") and settle where the water is still: down the shoreface, lowest neighbour by lowest
            // neighbour, to a hollow under the band's floor or to the held sea (an outlet: they leave the patch); a hollow inside the band is
            // still surf, so what reaches one leaves the patch with the surf's return flow (books: exported). Laid at the band's floor they
            // only filled the floor up into the band (the first version, on the coast tile: a mud flat at the breaker depth), and laid in the
            // band's hollows (the second) they dirtied the nodes the winnowing had just lowered. judgment: at most 256 nodes.
            let mut to = to;
            for _ in 0..256 {
                if p.fixed[to] {
                    break;
                }
                let (ti, tj) = (to % nx, to / nx);
                if ti == 0 || tj == 0 || ti + 1 >= nx || tj + 1 >= ny {
                    break;
                }
                let mut nxt = usize::MAX;
                let mut zt = p.surface(to);
                for m in [to - 1, to + 1, to - nx, to + nx] {
                    if p.surface(m) < zt {
                        zt = p.surface(m);
                        nxt = m;
                    }
                }
                if nxt == usize::MAX {
                    break;
                }
                to = nxt;
            }
            let still_surf = !p.fixed[to] && p.surface(to) >= floor - p.act_m;
            for r in 0..NR {
                take[r] = got[r * NC + FINES];
                let sp = r * NC + FINES;
                if take[r] > 0 {
                    // taken already: laid where the walk ended, or gone with the surf
                    let before = p.books.exported[sp];
                    if still_surf {
                        p.books.exported[sp] += take[r];
                    } else {
                        super::slope::deposit(p, to, sp, take[r]);
                    }
                    gone += (p.books.exported[sp] - before) as f64 * UNIT_KG;
                    lifted += take[r] as f64 * UNIT_KG;
                }
            }
            continue;
        }
        for r in 0..NR {
            if take[r] <= 0 {
                continue;
            }
            let sp = r * NC + FINES;
            p.put(k, sp, -take[r]);
            let before = p.books.exported[sp];
            super::slope::deposit(p, to, sp, take[r]);
            gone += (p.books.exported[sp] - before) as f64 * UNIT_KG;
            lifted += take[r] as f64 * UNIT_KG;
        }
    }
    (lifted, gone)
}

/// The nodes the breaking waves reach and stir now, as `winnow` judges them (EROSION v5, a measure): free nodes of the surf and swash band
/// (the active layer's depth under its floor included when there is one) whose shore the waves come onto (`node_flux`'s rule).
pub fn winnow_band(p: &Patch, cp: &CoastParams) -> Vec<usize> {
    let mut out = Vec::new();
    if cp.waves.hs0 < 0.05 {
        return out;
    }
    let (hb0, _) = breaker(cp.waves.hs0, cp.waves.tp, 0.0, cp.gravity);
    let dbreak = hb0 / GAMMA_B;
    let (floor, top) = (p.sea_m - dbreak, p.sea_m + dbreak);
    let lo = if p.act_on() { floor - p.act_m } else { floor };
    let (wx, wy) = (cos(cp.waves.dir), sin(cp.waves.dir));
    for j in 1..p.ny - 1 {
        for i in 1..p.nx - 1 {
            let k = j * p.nx + i;
            let z = p.surface(k);
            if p.fixed[k] || z < lo || z > top {
                continue;
            }
            let Some((nxn, nyn)) = normal(p, i, j) else { continue };
            if -(wx * nxn + wy * nyn) > 0.05 {
                out.push(k);
            }
        }
    }
    out
}
