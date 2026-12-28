//! Wind-blown sand: the saltation flux by wind speed, its relaxation to saturation, the shear the topography puts on it, and
//! the slip face. Dunes, and sand sheets that thin and move, from the laws of `source notes: aeolian.md`.
//!
//! THE WIND. A 10 m wind `U` gives the friction speed through the log law, `u* = kappa U / ln(10 / z0)` (kappa 0.4; z0 about 1 mm
//! "with saltation on Earth", Kok et al. 2012, Lu 2021; judgment: the same bed on every world). A year's winds are not one
//! speed: the climate mode integrates over a Weibull distribution of `U` (`WindBins`; judgment: shape 2, Rayleigh, from the
//! world's mean wind `Cell::wind`; the one sandy-desert table read has shape 2.6-3.3, `aeolian.md` 4).
//!
//! THE THRESHOLD AND THE FLUX. Fluid threshold `u*ft = A_ft sqrt((rho_p - rho_a) g d / rho_a)` and impact threshold with `A_it =
//! 0.082` (Kok et al. 2012 Eq. 2.5, p. 11; Bagnold 1941), and the saltation flux per unit width `Q = C (rho_a / g) u*it (u*^2 -
//! u*it^2)` with `C = 5` (Kok Eq. 2.34; the field fit is 6.1 +/- 0.4, Martin & Kok 2017). `g` is the world's, `rho_a` the world's
//! air, so a heavier pull and a thin air both raise the threshold and lower the flux (`u*t ~ sqrt(g)`, `Q ~ 1/g`).
//!
//! THE RELAXATION. A flux is not saturated at once: `dQ/dx = (Q_sat - Q) / L_sat` with `L_sat = 2 rho_p d / rho_a` (Kok p. 48,
//! Andreotti et al. 2010; measured 0.7-1.7 m for 120-240 um sand). Over a node of `dx` along the wind the flux goes the share
//! `1 - exp(-dx / L_sat)` of the way to saturation: picked up from the node's sand where it is short of it, dropped on the node
//! where the flux is over it (a slowed wind, sand coming off a hard bed, standing water). Mass moves as whole units in the node's
//! rocks' own proportions, pushed to the two nodes downwind (the dominant axis one step, the cross axis split).
//!
//! THE TOPOGRAPHY. A hill speeds the wind over its crest and a dune is built by what that does to the flux. The shear over a bump
//! is the Jackson-Hunt / Weng et al. perturbation as Kroy, Sauermann & Herrmann 2002 Eq. 16a write it, `tau = tau_0 (1 + A H[h_x] +
//! B h_x)` (`H` the Hilbert transform along the wind, A 4, B 0.25), done by a convolution over `hilbert_nodes` nodes each way. In
//! the separation bubble behind a slope steeper than `tan 14 deg` (Kroy Eq. 27-29) the shear is nought: the flux there falls to
//! nothing and the sand is dropped on the lee face. Slopes past the angle of repose 34 deg slip to 33 deg (Parteli et al. 2014
//! Eq. 7; Andreotti et al. 2002's friction angles), `repose`.

use super::types::*;
use libm::{exp, log, pow, sqrt};

/// The coefficients (see the module doc).
#[derive(Clone, Debug)]
pub struct AeolianParams {
    pub gravity: f64,
    /// Air density, kg/m3 (Earth's sea level 1.2; the world's `world.air` thousandths of it).
    pub rho_a: f64,
    /// Grain density, kg/m3, and size, m (the sand class).
    pub rho_p: f64,
    pub d: f64,
    pub kappa: f64,
    /// Roughness of the saltating bed, m (judgment: 1 mm).
    pub z0: f64,
    /// Kok et al. 2012: A_it (impact threshold) 0.082 and the flux constant C 5 (Eq. 2.34).
    pub a_it: f64,
    pub c_flux: f64,
    /// L_sat = `sat_len` x rho_p d / rho_a (Kok p. 48: 2).
    pub sat_len: f64,
    /// The shear perturbation over topography (Kroy et al. 2002 Eq. 16a): A (Hilbert term), B (local), the nodes each way the
    /// convolution reaches. Off with `topo` false.
    pub topo: bool,
    pub a_hilbert: f64,
    pub b_local: f64,
    pub hilbert_nodes: usize,
    /// The steepest lee slope the wind holds on to (tan 14 deg, Kroy Eq. 27-29).
    pub bubble_tan: f64,
    /// Sand slips when steeper than `repose_trigger` (tan 34 deg) to `repose_target` (tan 33 deg).
    pub repose_trigger: f64,
    pub repose_target: f64,
}

impl AeolianParams {
    pub fn earthlike(gravity: f64, rho_a: f64) -> AeolianParams {
        AeolianParams {
            gravity,
            rho_a,
            rho_p: 2650.0,
            d: D_CLASS_M[SAND],
            kappa: 0.4,
            z0: 1.0e-3,
            a_it: 0.082,
            c_flux: 5.0,
            sat_len: 2.0,
            topo: true,
            a_hilbert: 4.0,
            b_local: 0.25,
            hilbert_nodes: 24,
            bubble_tan: 0.249_328,
            repose_trigger: 0.674_509,
            repose_target: 0.649_408,
        }
    }

    /// The impact threshold friction speed, m/s.
    pub fn u_it(&self) -> f64 {
        self.a_it * sqrt((self.rho_p - self.rho_a) * self.gravity * self.d / self.rho_a)
    }

    /// The saturated flux per unit width, kg/m/s, at friction speed `u*` (and a threshold multiple `thr`, e.g. moisture).
    pub fn q_sat(&self, ustar: f64, thr: f64) -> f64 {
        let ut = self.u_it() * thr;
        if ustar <= ut {
            return 0.0;
        }
        self.c_flux * self.rho_a / self.gravity * ut * (ustar * ustar - ut * ut)
    }

    /// The saturation length, m.
    pub fn l_sat(&self) -> f64 {
        self.sat_len * self.rho_p * self.d / self.rho_a
    }

    /// The friction speed of a 10 m wind.
    pub fn ustar_of(&self, u10: f64) -> f64 {
        self.kappa * u10 / log(10.0 / self.z0)
    }
}

/// The winds of a year at a place: speeds and the share of time each blows, from a Weibull distribution of mean `mean` and shape
/// `k` cut at probabilities `edges` (each bin's wind is the speed at its middle probability).
#[derive(Clone, Debug, PartialEq)]
pub struct WindBins {
    pub u10: Vec<f64>,
    pub weight: Vec<f64>,
}

impl WindBins {
    pub fn single(u10: f64) -> WindBins {
        WindBins { u10: vec![u10], weight: vec![1.0] }
    }

    pub fn weibull(mean: f64, k: f64) -> WindBins {
        // scale c from the mean: mean = c Gamma(1 + 1/k)
        let c = mean / exp(libm::lgamma(1.0 + 1.0 / k));
        let edges = [0.0, 0.4, 0.6, 0.8, 0.9, 0.95, 0.98, 0.995, 1.0];
        let mut u10 = Vec::new();
        let mut weight = Vec::new();
        for b in 0..edges.len() - 1 {
            let pm = 0.5 * (edges[b] + edges[b + 1]);
            u10.push(c * pow(-log(1.0 - pm), 1.0 / k));
            weight.push(edges[b + 1] - edges[b]);
        }
        WindBins { u10, weight }
    }

    /// The mean wind of the bins (for a check against the distribution's mean).
    pub fn mean(&self) -> f64 {
        self.u10.iter().zip(&self.weight).map(|(u, w)| u * w).sum()
    }
}

#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct AeolianStats {
    pub picked_kg: f64,
    pub dropped_kg: f64,
    pub exported_kg: f64,
    pub slipped_kg: f64,
    /// Silt and clay the saltating sand blasted out of the active layer, gone as dust (EROSION v5; exported).
    pub dust_kg: f64,
}

/// The shear factor `u*^2 / u*0^2` at every node for a wind toward `dir` (radians from +x toward +y).
pub fn shear_field(p: &Patch, ap: &AeolianParams, dir: f64) -> Vec<f64> {
    let nn = p.len();
    let mut out = vec![1.0f64; nn];
    if !ap.topo {
        return out;
    }
    let (cx, cy) = (dir.cos(), dir.sin());
    let m = ap.hilbert_nodes as i64;
    let nx = p.nx as i64;
    let ny = p.ny as i64;
    let z = p.surfaces();
    // height along the wind line through a node, sampled at multiples of dx, bilinear
    let sample = |x: f64, y: f64| -> f64 {
        let xi = x.clamp(0.0, (nx - 1) as f64);
        let yi = y.clamp(0.0, (ny - 1) as f64);
        let (i0, j0) = (xi.floor() as i64, yi.floor() as i64);
        let (i1, j1) = ((i0 + 1).min(nx - 1), (j0 + 1).min(ny - 1));
        let (tx, ty) = (xi - i0 as f64, yi - j0 as f64);
        let at = |i: i64, j: i64| z[(j * nx + i) as usize];
        at(i0, j0) * (1.0 - tx) * (1.0 - ty) + at(i1, j0) * tx * (1.0 - ty) + at(i0, j1) * (1.0 - tx) * ty + at(i1, j1) * tx * ty
    };
    // the slope along the wind at offsets -m-1..=m+1 from a node, by centred differences of the samples
    for j in 0..ny {
        for i in 0..nx {
            let k = (j * nx + i) as usize;
            let mut hs = [0.0f64; 128];
            let w = (2 * m + 3) as usize;
            if w > 128 {
                continue;
            }
            for t in 0..w {
                let o = t as f64 - (m + 1) as f64;
                hs[t] = sample(i as f64 + o * cx, j as f64 + o * cy);
            }
            // the slope along the wind at offset o (nodes), m/m, from the samples either side
            let slope_at = |o: i64| -> f64 {
                let t = (o + m + 1) as usize;
                (hs[t + 1] - hs[t - 1]) / (2.0 * p.dx)
            };
            let hx = slope_at(0);
            // Hilbert transform of the slope at the node, H[f](0) = (1/pi) PV int f(t) / (0 - t) dt, as the sum over the
            // symmetric pairs: (1/pi) sum_o (f(-o) - f(o)) / o
            let mut acc = 0.0;
            for o in 1..m {
                acc += (slope_at(-o) - slope_at(o)) / o as f64;
            }
            let hil = acc / std::f64::consts::PI;
            let d_tau = ap.a_hilbert * hil + ap.b_local * hx;
            out[k] = (1.0 + d_tau).clamp(0.0, 4.0);
            // the separation bubble: a lee slope steeper than the limit has no shear
            if -hx > ap.bubble_tan {
                out[k] = 0.0;
            }
        }
    }
    out
}

/// One bin of wind blowing `dt_yr * weight` years toward `dir`: the sand's flux relaxed, picked up and dropped.
pub fn transport(p: &mut Patch, ap: &AeolianParams, u10: f64, dir: f64, dt_s: f64, shear: &[f64], thr: &dyn Fn(usize) -> f64, st: &mut AeolianStats) {
    transport_impl(p, ap, u10, dir, dt_s, shear, thr, false, st)
}

/// `transport`; with `active` (EROSION v5, the cover has a surface active layer) the wind sees the active layer: the flux a node can raise is
/// the saturated flux times the sand's share of the active layer's mass (the surface's erodible fraction: the gravel and the fines of the layer
/// are not moved and cover the rest; `source notes: active-layer-v5.md`), and the sand is taken from the top (`Patch::take_top`), so
/// as the surface deflates the layer fills with what the wind cannot move: a lag. The silt and clay of the layer go as dust where sand is
/// picked up (sandblasting), so the lag is the gravel.
#[allow(clippy::too_many_arguments)]
fn transport_impl(p: &mut Patch, ap: &AeolianParams, u10: f64, dir: f64, dt_s: f64, shear: &[f64], thr: &dyn Fn(usize) -> f64, active: bool, st: &mut AeolianStats) {
    let (nx, ny) = (p.nx, p.ny);
    let nn = p.len();
    let u0 = ap.ustar_of(u10);
    let (cx, cy) = (dir.cos(), dir.sin());
    // the dominant axis
    let x_dom = cx.abs() >= cy.abs();
    let (sx, sy) = (if cx >= 0.0 { 1i64 } else { -1 }, if cy >= 0.0 { 1i64 } else { -1 });
    // one node along the dominant axis, the cross step as a fraction
    let (step_i, step_j, frac) = if x_dom { (sx, 0i64, (cy / cx.abs()).abs()) } else { (0i64, sy, (cx / cy.abs()).abs()) };
    let cross_sign = if x_dom { sy } else { sx };
    let path = p.dx * sqrt(1.0 + frac * frac);
    let relax = 1.0 - exp(-path / ap.l_sat());
    let mut fl = vec![0i64; nn * NR];
    let (ni, nj) = (nx as i64, ny as i64);
    // the order along the dominant axis, downwind last
    let (a_len, b_len) = if x_dom { (nx, ny) } else { (ny, nx) };
    for a_ix in 0..a_len {
        let a = if (x_dom && sx > 0) || (!x_dom && sy > 0) { a_ix } else { a_len - 1 - a_ix };
        for b in 0..b_len {
            let (i, j) = if x_dom { (a as i64, b as i64) } else { (b as i64, a as i64) };
            let k = (j * ni + i) as usize;
            let base = k * NR;
            let mut inflow = 0i64;
            for r in 0..NR {
                inflow += fl[base + r];
            }
            if p.fixed[k] {
                for r in 0..NR {
                    if fl[base + r] != 0 {
                        p.books.exported[r * NC + SAND] += fl[base + r];
                        st.exported_kg += fl[base + r] as f64 * UNIT_KG;
                        fl[base + r] = 0;
                    }
                }
                continue;
            }
            let wet = p.surface(k) <= p.sea_m + 0.0;
            let mut q_sat = if wet { 0.0 } else { ap.q_sat(u0 * sqrt(shear[k]), thr(k)) };
            if active && q_sat > 0.0 {
                let tot: i64 = p.act[k * NSP..(k + 1) * NSP].iter().sum();
                q_sat *= if tot > 0 { p.act_class_units(k, SAND) as f64 / tot as f64 } else { 0.0 };
            }
            // the saturated mass through the node in the time (units): flux x the node's width across the wind x time
            let cap = q_sat * p.dx * dt_s / UNIT_KG;
            let sand_here = p.class_units(k, SAND);
            let target = if wet { 0.0 } else { inflow as f64 + relax * (cap - inflow as f64) };
            let out = target.max(0.0);
            if out < inflow as f64 {
                let dep = (inflow as f64 - out).round() as i64;
                let dep = dep.clamp(0, inflow);
                if dep > 0 {
                    let mut w = [0.0f64; NR];
                    let mut parts = [0i64; NR];
                    for r in 0..NR {
                        w[r] = fl[base + r] as f64;
                    }
                    split_units(dep, &w, &mut parts);
                    for r in 0..NR {
                        let d = parts[r].min(fl[base + r]);
                        if d > 0 {
                            p.put(k, r * NC + SAND, d);
                            fl[base + r] -= d;
                            st.dropped_kg += d as f64 * UNIT_KG;
                        }
                    }
                }
            } else if active {
                let want = ((out - inflow as f64).round() as i64).min(sand_here);
                if want > 0 {
                    // DUST (EROSION v5): where the sand saltates, its bombardment blasts the silt and clay out of the surface
                    // ("saltation bombardment ... which causes sandblasting"; direct lifting "substantially less important": Kok et al. 2012
                    // 4.1, `active-layer-v5.md` d1); the dust flux is alpha Q, alpha 1e-5 - 1e-2 per metre (Eq. 4.14): at the least of it and
                    // a saturated flux, ~2 kg/m2/yr against the ~13 kg/m2 of fines in a 22.6 mm layer, a few years: within a round the
                    // layer's fines go wherever sand is picked up, and those the lowering brings up with the sand (judgment: all of them; the
                    // dust leaves the patch, carried far: books exported)
                    let fines = p.class_units(k, FINES);
                    let got = p.take_top(k, &[0, want, fines], f64::INFINITY);
                    for r in 0..NR {
                        let t = got[r * NC + SAND];
                        if t > 0 {
                            fl[base + r] += t;
                            st.picked_kg += t as f64 * UNIT_KG;
                        }
                        let d = got[r * NC + FINES];
                        if d > 0 {
                            p.books.exported[r * NC + FINES] += d;
                            st.dust_kg += d as f64 * UNIT_KG;
                        }
                    }
                }
            } else {
                let take = ((out - inflow as f64).round() as i64).min(sand_here);
                if take > 0 {
                    let mut w = [0.0f64; NR];
                    let mut parts = [0i64; NR];
                    for r in 0..NR {
                        w[r] = p.cov[k * NSP + r * NC + SAND] as f64;
                    }
                    split_units(take, &w, &mut parts);
                    for r in 0..NR {
                        let t = parts[r].min(p.cov[k * NSP + r * NC + SAND]);
                        if t > 0 {
                            p.put(k, r * NC + SAND, -t);
                            fl[base + r] += t;
                            st.picked_kg += t as f64 * UNIT_KG;
                        }
                    }
                }
            }
            // push what is left to the two nodes downwind
            let (ti, tj) = (i + step_i, j + step_j);
            let (ci, cj) = if x_dom { (ti, tj + cross_sign) } else { (ti + cross_sign, tj) };
            for r in 0..NR {
                let v = fl[base + r];
                if v == 0 {
                    continue;
                }
                fl[base + r] = 0;
                let in1 = ti >= 0 && tj >= 0 && ti < ni && tj < nj;
                let in2 = ci >= 0 && cj >= 0 && ci < ni && cj < nj;
                let w1 = 1.0 - frac;
                match (in1, in2) {
                    (true, true) => {
                        let mut parts = [0i64; 2];
                        split_units(v, &[w1.max(0.0), frac], &mut parts);
                        fl[(tj * ni + ti) as usize * NR + r] += parts[0];
                        fl[(cj * ni + ci) as usize * NR + r] += parts[1];
                    }
                    (true, false) => fl[(tj * ni + ti) as usize * NR + r] += v,
                    (false, true) => fl[(cj * ni + ci) as usize * NR + r] += v,
                    (false, false) => {
                        // off the patch: it leaves
                        p.books.exported[r * NC + SAND] += v;
                        st.exported_kg += v as f64 * UNIT_KG;
                    }
                }
            }
        }
    }
}

/// Slip sand (any cover) that stands steeper than `trigger` to `target`: the two nodes share the excess so the surface between them
/// ends at the target slope, cover moved in its own proportions. Sweeps until nothing moves or `max_sweeps`.
pub fn repose(p: &mut Patch, trigger: f64, target: f64, max_sweeps: usize, st: &mut AeolianStats) {
    repose_impl(p, trigger, target, max_sweeps, false, st)
}

/// `repose`; with `active` (EROSION v5) the slip takes the top of the cover (its active layer first: `Patch::take_depth`).
fn repose_impl(p: &mut Patch, trigger: f64, target: f64, max_sweeps: usize, active: bool, st: &mut AeolianStats) {
    let (nx, ny) = (p.nx as i64, p.ny as i64);
    const NBS: [(i64, i64); 8] = [(1, 0), (-1, 0), (0, 1), (0, -1), (1, 1), (-1, 1), (1, -1), (-1, -1)];
    let a = p.cell_area();
    for _ in 0..max_sweeps {
        let mut moved = false;
        for j in 0..ny {
            for i in 0..nx {
                let k = (j * nx + i) as usize;
                if p.fixed[k] || p.surface(k) <= p.sea_m {
                    continue;
                }
                let mut best: Option<(usize, f64, f64)> = None;
                for &(di, dj) in &NBS {
                    let (ii, jj) = (i + di, j + dj);
                    if ii < 0 || jj < 0 || ii >= nx || jj >= ny {
                        continue;
                    }
                    let m = (jj * nx + ii) as usize;
                    let l = if di != 0 && dj != 0 { std::f64::consts::SQRT_2 * p.dx } else { p.dx };
                    let g = (p.surface(k) - p.surface(m)) / l;
                    if g > trigger && best.is_none_or(|b| g > b.1) {
                        best = Some((m, g, l));
                    }
                }
                let Some((m, g, l)) = best else { continue };
                let h = p.thickness(k);
                if h <= 0.0 {
                    continue;
                }
                // the surface between them ends at `target`: each gives / takes half of the excess
                let dz = ((g - target) * l / 2.0).min(h);
                if dz <= 0.0 {
                    continue;
                }
                if active {
                    let got = p.take_depth(k, dz);
                    for s in 0..NSP {
                        if got[s] > 0 {
                            super::slope::deposit(p, m, s, got[s]);
                            st.slipped_kg += got[s] as f64 * UNIT_KG;
                            moved = true;
                        }
                    }
                    continue;
                }
                let phi = (dz / h).clamp(0.0, 1.0);
                for s in 0..NSP {
                    let cur = p.cov[k * NSP + s];
                    let take = ((cur as f64 * phi).round() as i64).min(cur);
                    if take > 0 {
                        p.put(k, s, -take);
                        super::slope::deposit(p, m, s, take);
                        st.slipped_kg += take as f64 * UNIT_KG;
                        moved = true;
                    }
                }
                let _ = a;
            }
        }
        if !moved {
            break;
        }
    }
}

/// One step of the winds: the shear of the topography, each wind of the distribution blowing its share of the time, then the slip.
pub fn step(p: &mut Patch, ap: &AeolianParams, winds: &WindBins, dir: f64, dt_yr: f64, thr: &dyn Fn(usize) -> f64) -> AeolianStats {
    let mut st = AeolianStats::default();
    p.refresh();
    let shear = shear_field(p, ap, dir);
    let active = p.act_on();
    for b in 0..winds.u10.len() {
        let dt_s = dt_yr * YEAR_S * winds.weight[b];
        transport_impl(p, ap, winds.u10[b], dir, dt_s, &shear, thr, active, &mut st);
        p.exchange_all();
    }
    repose_impl(p, ap.repose_trigger, ap.repose_target, 60, active, &mut st);
    st
}
