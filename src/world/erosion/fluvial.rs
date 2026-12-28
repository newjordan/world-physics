//! Rivers: bedrock incision by stream power, and sediment picked up, carried, sorted and dropped.
//!
//! BEDROCK is cut by the world's own law: `E = K A^m S` (Howard et al. 1994; Stock & Montgomery 1999: m 0.4, n 1, K by rock,
//! `chem::river::Set`), scaled by the runoff (`chem::denude::runoff_factor`) and solved implicitly down the flow lines (Braun &
//! Willett 2013: stable at any step, exactly the scheme `fine::make` runs), receivers first. Cover protects the bed from it by
//! the factor `1 - exp(-H/H*)` of Sklar & Dietrich 2004 as SPACE writes it (Shobe, Tucker & Barnhart 2017). What the bedrock
//! sheds is sediment (in the rock's grain classes) fed into the flow at that node.
//!
//! SEDIMENT is the erosion-deposition equation of Davy & Lague 2009 (the SPACE model's `E_s - D_s` of Shobe et al. 2017): per grain
//! class the water picks up at `V_s c_eq` and drops at `V_s c`, where `V_s` is the class's settling velocity (Ferguson &
//! Church 2004), `c` the sediment's concentration in the flow, and `c_eq` the concentration the flow could carry (a transport
//! relation: Wong & Parker 2006's MPM for gravel, Engelund & Hansen 1967 for sand and fines, each gated by Soulsby &
//! Whitehouse 1997's threshold of motion). Over a node of area `A_c` with discharge `Q` and inflow `I`, solved implicitly (so
//! any step is stable and nothing goes negative): `out = (I + a Q c_eq) / (1 + a)`, `a = A_c V_s / Q`. More out than in is
//! picked up from the node's cover (never more than it holds, never below the receiver's surface); less is dropped, in the
//! proportions of what came. Coarse grains have large `V_s` and drop first: rivers sort (fans at the slope break, bars where a
//! flow slows, deltas where it enters still water, and the fines carried on). Under still water (a lake, the sea) the
//! capacity is nil.
//!
//! THE FLOW. Channel hydraulics are the world's (`voxel.rs`: Lamb et al. 2008's South Fork Eel anchor, W ~ Q^0.5, H ~ Q^0.35,
//! Whittaker et al. 2007) at the discharge of each flow class; the stress is `rho g H S` with the world's gravity. A year's flows
//! are not one discharge: the fast-forward integrates over the discharge distribution (`FlowBins`: DiBiase & Whipple 2011's
//! inverse gamma with its shape from the mean runoff), the same law at each discharge; an event runs one.

use super::route::Routing;
use super::types::*;
use libm::{exp, lgamma, log, pow, sqrt};

/// Lamb et al. 2008, South Fork Eel River (rivers-laws.md Table 1), as `voxel.rs` anchors its channels: Q, width, depth.
pub const Q_ANCHOR: f64 = 37.8;
pub const W_ANCHOR: f64 = 18.0;
pub const H_ANCHOR: f64 = 0.95;
/// Whittaker et al. 2007: H ~ Q^0.35 and W ~ Q^0.5.
pub const H_EXP: f64 = 0.35;
pub const W_EXP: f64 = 0.5;
/// Fresh water at 20 C: density kg/m3 and kinematic viscosity m2/s (`settling.md`: nu = 1.0e-6). judgment: for every water.
pub const RHO_W: f64 = 1000.0;
pub const NU: f64 = 1.0e-6;
/// Grain density in the hydraulic relations: quartz, R = 1.65 (`settling.md`). judgment: every grain.
pub const RHO_S: f64 = 2650.0;
/// Ferguson & Church 2004 constants for natural grains (sieve diameters): C1 18, C2 1.0 (`settling.md` 1).
pub const FC_C1: f64 = 18.0;
pub const FC_C2: f64 = 1.0;
/// Wong & Parker 2006's reanalysis of Meyer-Peter & Muller (`erosion-deposition.md`): q* = 3.97 (theta - 0.0495)^1.5.
pub const WP_COEF: f64 = 3.97;
pub const WP_THETA_C: f64 = 0.0495;
pub const WP_EXP: f64 = 1.5;
/// Engelund & Hansen 1967: q_t* = 0.05 theta^2.5 / C_f.
pub const EH_COEF: f64 = 0.05;
/// judgment: no flow carries more than a tenth of its volume as grains (past that it is a debris flow).
pub const C_MAX: f64 = 0.1;

/// The hydraulics of one discharge.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Channel {
    pub w: f64,
    pub h: f64,
    pub u: f64,
}

/// Width, depth and speed at a discharge (m3/s).
pub fn channel(q: f64) -> Channel {
    let r = (q / Q_ANCHOR).max(1.0e-12);
    let w = W_ANCHOR * pow(r, W_EXP);
    let h = H_ANCHOR * pow(r, H_EXP);
    Channel { w, h, u: q / (w * h) }
}

/// One class's hydraulic numbers for a gravity.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct ClassHyd {
    pub d: f64,
    /// Settling velocity, m/s (Ferguson & Church 2004).
    pub ws: f64,
    /// Threshold Shields number (Soulsby & Whitehouse 1997) and the stress, Pa.
    pub theta_c: f64,
    pub tau_c: f64,
    /// The dimensionless grain size D* = D (R g / nu^2)^(1/3).
    pub dstar: f64,
}

pub fn class_hyd(d: f64, g: f64) -> ClassHyd {
    let r = (RHO_S - RHO_W) / RHO_W;
    let ws = r * g * d * d / (FC_C1 * NU + sqrt(0.75 * FC_C2 * r * g * d * d * d));
    let dstar = d * pow(r * g / (NU * NU), 1.0 / 3.0);
    let theta_c = 0.30 / (1.0 + 1.2 * dstar) + 0.055 * (1.0 - exp(-0.02 * dstar));
    ClassHyd { d, ws, theta_c, tau_c: theta_c * (RHO_S - RHO_W) * g * d, dstar }
}

/// The volumetric concentration of grains a flow of depth `h`, speed `u` on gradient `s` can carry, per class (0 under the
/// threshold of motion), at gravity `g`.
pub fn capacity(class: usize, hyd: &ClassHyd, ch: &Channel, s: f64, g: f64) -> f64 {
    if s <= 0.0 {
        return 0.0;
    }
    let tau = RHO_W * g * ch.h * s;
    if tau <= hyd.tau_c {
        return 0.0;
    }
    let r = (RHO_S - RHO_W) / RHO_W;
    let theta = tau / ((RHO_S - RHO_W) * g * hyd.d);
    let scale = sqrt(r * g * hyd.d * hyd.d * hyd.d);
    let qs = if class == GRAVEL {
        // bed load, Wong & Parker 2006
        if theta <= WP_THETA_C {
            return 0.0;
        }
        WP_COEF * pow(theta - WP_THETA_C, WP_EXP) * scale
    } else {
        // total load, Engelund & Hansen 1967: q* = 0.05 theta^2.5 / C_f, C_f = tau / (rho u^2)
        let cf = tau / (RHO_W * ch.u * ch.u);
        EH_COEF * pow(theta, 2.5) / cf * scale
    };
    (qs / (ch.u * ch.h)).clamp(0.0, C_MAX)
}

// ---------------------------------------------------------------------------------------------------------------------
// the discharge distribution
// ---------------------------------------------------------------------------------------------------------------------

/// The regularised upper incomplete gamma Q(a, x) (series for x < a + 1, continued fraction past it; the standard methods).
pub fn gamma_q(a: f64, x: f64) -> f64 {
    if x <= 0.0 {
        return 1.0;
    }
    let gln = lgamma(a);
    if x < a + 1.0 {
        let (mut ap, mut sum, mut del) = (a, 1.0 / a, 1.0 / a);
        for _ in 0..500 {
            ap += 1.0;
            del *= x / ap;
            sum += del;
            if del.abs() < sum.abs() * 1.0e-15 {
                break;
            }
        }
        1.0 - sum * exp(-x + a * log(x) - gln)
    } else {
        let tiny = 1.0e-300;
        let mut b = x + 1.0 - a;
        let mut c = 1.0 / tiny;
        let mut d = 1.0 / b;
        let mut h = d;
        for i in 1..500 {
            let an = -(i as f64) * (i as f64 - a);
            b += 2.0;
            d = an * d + b;
            if d.abs() < tiny {
                d = tiny;
            }
            c = b + an / c;
            if c.abs() < tiny {
                c = tiny;
            }
            d = 1.0 / d;
            let del = d * c;
            h *= del;
            if (del - 1.0).abs() < 1.0e-15 {
                break;
            }
        }
        exp(-x + a * log(x) - gln) * h
    }
}

/// The CDF of DiBiase & Whipple 2011's inverse gamma of Q* = Q / Q_b (their Eq. 11-12): shape `k + 1`, scale `k`, mean 1.
pub fn cdf_inv_gamma(k: f64, shape_shift: f64, q: f64) -> f64 {
    if q <= 0.0 {
        return 0.0;
    }
    gamma_q(k + shape_shift, k / q)
}

/// The quantile of the same distribution.
fn quantile(k: f64, p: f64) -> f64 {
    let (mut lo, mut hi) = (1.0e-6f64, 1.0e6f64);
    for _ in 0..200 {
        let mid = (lo * hi).sqrt();
        if cdf_inv_gamma(k, 1.0, mid) < p { lo = mid } else { hi = mid }
    }
    (lo * hi).sqrt()
}

/// E[Q*^g] of the distribution: `k^g Gamma(k + 1 - g) / Gamma(k + 1)` (finite for g < k + 1).
pub fn moment(k: f64, g: f64) -> f64 {
    if g >= k + 1.0 {
        return f64::INFINITY;
    }
    exp(g * log(k) + lgamma(k + 1.0 - g) - lgamma(k + 1.0))
}

/// The shape of the discharge distribution from the mean runoff, m/yr: DiBiase & Whipple 2011 Eq. 16, `k = (R / B)^C`, B 850
/// mm/yr and C 0.625 "the central tendency" of Molnar et al. 2006's gauges (`erosion-climate.md` 2.1).
pub fn shape_of_runoff(runoff_m_yr: f64) -> f64 {
    pow((runoff_m_yr * 1000.0 / 850.0).max(1.0e-6), 0.625).clamp(0.05, 20.0)
}

/// The discharges a year (or any long time) is made of: each a multiple of the mean discharge, with the share of time.
#[derive(Clone, Debug, PartialEq)]
pub struct FlowBins {
    pub mult: Vec<f64>,
    pub weight: Vec<f64>,
}

impl FlowBins {
    /// One flow, all the time (an event).
    pub fn single(mult: f64) -> FlowBins {
        FlowBins { mult: vec![mult], weight: vec![1.0] }
    }

    /// The distribution cut at probabilities `edges`: each bin's mean discharge (the conditional mean, exact for the
    /// distribution) and its probability.
    pub fn climate(k: f64, edges: &[f64]) -> FlowBins {
        let qs: Vec<f64> = edges.iter().map(|&p| if p <= 0.0 { 0.0 } else if p >= 1.0 { f64::INFINITY } else { quantile(k, p) }).collect();
        let (mut mult, mut weight) = (Vec::new(), Vec::new());
        for b in 0..edges.len() - 1 {
            let (lo, hi) = (qs[b], qs[b + 1]);
            let f = |q: f64, shift: f64| if q.is_infinite() { 1.0 } else { cdf_inv_gamma(k, shift, q) };
            let p = f(hi, 1.0) - f(lo, 1.0);
            // the first moment of the shape-(k+1) law over the bin is the CDF of the shape-k law (mean 1)
            let m1 = f(hi, 0.0) - f(lo, 0.0);
            if p > 0.0 {
                mult.push(m1 / p);
                weight.push(p);
            }
        }
        let s: f64 = weight.iter().sum();
        for w in weight.iter_mut() {
            *w /= s;
        }
        FlowBins { mult, weight }
    }

    /// The default cut: half the time at the low flows, then the 0.5-0.8, 0.8-0.95, 0.95-0.99, 0.99-0.999, top 0.1 %.
    pub fn climate_default(k: f64) -> FlowBins {
        FlowBins::climate(k, &[0.0, 0.5, 0.8, 0.95, 0.99, 0.999, 1.0])
    }

    /// The time-weighted mean multiple (1 for a whole distribution).
    pub fn mean(&self) -> f64 {
        self.mult.iter().zip(&self.weight).map(|(m, w)| m * w).sum()
    }
}

// ---------------------------------------------------------------------------------------------------------------------
// the step
// ---------------------------------------------------------------------------------------------------------------------

#[derive(Clone, Debug)]
pub struct FluvialParams {
    pub gravity: f64,
    /// The area exponent of stream power (`chem::river::Set::m`).
    pub m: f64,
    /// Cover's depth scale protecting the bed, m (`H*` of SPACE; judgment: see the doc).
    pub h_star: f64,
    /// Carry, sort and drop sediment (the erosion-deposition equation). Off: detachment-limited, as `fine::make` runs: what the
    /// bedrock sheds passes through to the outlet.
    pub transport: bool,
    /// Bedrock incision on or off.
    pub incise: bool,
    /// A factor on the bedrock law (an event's, `event_bedrock_factor`; 1 in the climate).
    pub bedrock_factor: f64,
    /// The discharge classes of the step.
    pub bins: FlowBins,
}

/// What a step did.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct FluvialStats {
    /// Bedrock cut (kg), picked up from cover (kg), dropped (kg), left over the outlets (kg).
    pub cut_kg: f64,
    pub picked_kg: f64,
    pub dropped_kg: f64,
    pub exported_kg: f64,
}

/// The factor on the bedrock law's mean-calibrated K for an event of discharge `mult` times the mean's, with the discharge
/// distribution of shape `k`: the law at the event's discharge over its mean over the distribution (`K_inst = K / E[Q*^m]`).
pub fn event_bedrock_factor(mult: f64, k: f64, m: f64) -> f64 {
    pow(mult.max(0.0), m) / moment(k, m)
}

/// One step of the rivers, `dt_yr` years, in three moves: (1) the flow strips, carries and drops the cover that is there, so
/// the bed is bare (or covered) as the flow leaves it; (2) the bedrock is cut by stream power, protected by the cover that
/// is left; (3) the sediment the bedrock shed is carried on by the same law. (A step is far longer than the time cover takes to be
/// moved in a channel that can move it; cutting before stripping would let a bed that the flow keeps bare be protected by the
/// cover the weathering and the creep put on it at the step's start.)
pub fn step(p: &mut Patch, rt: &Routing, fp: &FluvialParams, dt_yr: f64, k_fac: &dyn Fn(usize) -> f64) -> FluvialStats {
    let mut st = FluvialStats::default();
    let shed = strip_and_cut(p, rt, fp, dt_yr, k_fac, &mut st);
    carry(p, rt, fp, dt_yr, &shed, None, &mut st);
    st
}

/// What the bedrock shed in a step, by node and class, and its rock: the second sweep carries it.
#[derive(Clone, Debug, Default)]
pub struct Shed {
    pub supply: Vec<[i64; NC]>,
    pub rock: Vec<u8>,
}

/// The first two moves of `step`: the flow strips, carries and drops the cover that is there, and the bedrock is cut. Returns what the
/// bedrock shed (for `carry`).
pub fn strip_and_cut(p: &mut Patch, rt: &Routing, fp: &FluvialParams, dt_yr: f64, k_fac: &dyn Fn(usize) -> f64, st: &mut FluvialStats) -> Shed {
    let g = fp.gravity;
    let hyd: [ClassHyd; NC] = [class_hyd(D_CLASS_M[0], g), class_hyd(D_CLASS_M[1], g), class_hyd(D_CLASS_M[2], g)];
    p.refresh();
    if fp.transport {
        sweep(p, rt, fp, dt_yr, &hyd, None, None, true, st);
    }
    cut(p, rt, fp, dt_yr, k_fac, st)
}

/// The bedrock cut by stream power under the cover there is now (the engine's step: the cover the last step's carrying left, so a reach
/// the river keeps bare is bare and a reach it is filling is covered). Returns what the bedrock shed.
pub fn cut(p: &mut Patch, rt: &Routing, fp: &FluvialParams, dt_yr: f64, k_fac: &dyn Fn(usize) -> f64, st: &mut FluvialStats) -> Shed {
    let nn = p.len();
    let mut supply: Vec<[i64; NC]> = vec![[0; NC]; nn];
    let mut supply_rock: Vec<u8> = vec![0; nn];
    // the bedrock, receivers first, implicitly (n = 1; Braun & Willett 2013), over every receiver the node's flow is shared among:
    // `E = K A^m sum_i w_i S_i`, so the new bed is `(z + sum f_i z_i) / (1 + sum f_i)` with `f_i = K A^m dt w_i / L_i`, the receivers' beds
    // already new. A receiver whose bed is not lower takes no part (one receiver and w = 1 is the single-direction law exactly).
    if fp.incise {
        for &kk in &rt.order {
            let k = kk as usize;
            if rt.nrec(k) == 0 || p.fixed[k] || rt.still[k] {
                continue;
            }
            let rk = p.rock[k] as usize;
            if rk >= p.rocks.len() {
                continue;
            }
            let h = p.thickness(k);
            let cover = if fp.transport { 1.0 - exp(-h / fp.h_star.max(1.0e-9)) } else { 0.0 };
            let kc = p.rocks[rk].k * k_fac(k) * fp.bedrock_factor * (1.0 - cover);
            let f0 = kc * pow(rt.area[k], fp.m) * dt_yr;
            if f0 <= 0.0 {
                continue;
            }
            let (mut sf, mut sfz) = (0.0f64, 0.0f64);
            for (r, w, l) in rt.receivers(k) {
                if p.zb[r] < p.zb[k] {
                    let f = f0 * w / l;
                    sf += f;
                    sfz += f * p.zb[r];
                }
            }
            if sf <= 0.0 {
                continue;
            }
            // the bed's new height: its fall, never below the receivers' (the implicit weights keep it above their mean)
            let zn = (p.zb[k] + sfz) / (1.0 + sf);
            let dz = p.zb[k] - zn;
            if dz <= 0.0 {
                continue;
            }
            let units = p.units_of_lowering(k, dz);
            if units <= 0 {
                continue;
            }
            p.cut_bedrock(k, units);
            p.books.released[rk] += units;
            let mut parts = [0i64; NC];
            split_units(units, &p.rocks[rk].prod, &mut parts);
            supply[k] = parts;
            supply_rock[k] = rk as u8;
            st.cut_kg += units as f64 * UNIT_KG;
        }
    }
    Shed { supply, rock: supply_rock }
}

/// The third move of `step`: the sediment the bedrock shed, and the debris the slopes' failure handed to the channels (`debris`, from
/// `slope::relax_into`), carried down the flow lines by the same law; what the flow cannot carry it lays down.
pub fn carry(p: &mut Patch, rt: &Routing, fp: &FluvialParams, dt_yr: f64, shed: &Shed, debris: Option<&super::slope::Debris>, st: &mut FluvialStats) {
    carry_with(p, rt, fp, dt_yr, Some(shed), debris, true, st)
}

/// `carry`, with or without the bedrock's sediment, and with or without picking up the cover there (`pick_up` false: the flow carries
/// what it is given and lays down what it cannot, and takes nothing from the ground: the surface only rises).
#[allow(clippy::too_many_arguments)]
pub fn carry_with(p: &mut Patch, rt: &Routing, fp: &FluvialParams, dt_yr: f64, shed: Option<&Shed>, debris: Option<&super::slope::Debris>, pick_up: bool, st: &mut FluvialStats) {
    let nn = p.len();
    let g = fp.gravity;
    if !fp.transport {
        // detachment-limited: what the bedrock shed goes straight to the outlets (nothing is carried or dropped), and so does debris
        if let Some(shed) = shed {
            for k in 0..nn {
                let rk = shed.rock[k] as usize;
                for c in 0..NC {
                    if shed.supply[k][c] > 0 {
                        p.books.exported[rk * NC + c] += shed.supply[k][c];
                        st.exported_kg += shed.supply[k][c] as f64 * UNIT_KG;
                    }
                }
            }
        }
        if let Some(d) = debris {
            for u in &d.units {
                for s in 0..NSP {
                    p.books.exported[s] += u[s];
                    st.exported_kg += u[s] as f64 * UNIT_KG;
                }
            }
        }
        return;
    }
    let hyd: [ClassHyd; NC] = [class_hyd(D_CLASS_M[0], g), class_hyd(D_CLASS_M[1], g), class_hyd(D_CLASS_M[2], g)];
    sweep(p, rt, fp, dt_yr, &hyd, shed.map(|s| (&s.supply, &s.rock)), debris, pick_up, st);
}

/// One carrying of sediment down the flow lines over the discharge classes, donors first. `supply` is what the bedrock shed
/// (by node, class; its rock by node), fed into the flow at its node.
#[allow(clippy::too_many_arguments)]
fn sweep(p: &mut Patch, rt: &Routing, fp: &FluvialParams, dt_yr: f64, hyd: &[ClassHyd; NC], supply: Option<(&Vec<[i64; NC]>, &Vec<u8>)>, debris: Option<&super::slope::Debris>, pick_up: bool, st: &mut FluvialStats) {
    let nn = p.len();
    let a_cell = p.cell_area();
    let g = fp.gravity;
    let nb = fp.bins.mult.len();
    let mut fl = vec![0i64; nn * NSP];
    let mut maxd = vec![f64::INFINITY; nn];
    let mut left_supply: Vec<[i64; NC]> = supply.map(|s| s.0.clone()).unwrap_or_default();
    // the debris is fed in over the bins as the bedrock's sediment is, in the bins' shares of time
    let mut left_debris: Option<super::slope::Debris> = debris.filter(|d| !d.is_empty()).cloned();
    for b in 0..nb {
        let w = fp.bins.weight[b];
        let last = b + 1 == nb;
        let mult = fp.bins.mult[b];
        let dt_b = dt_yr * w * YEAR_S;
        // (`fl` is empty here: every node passes on, lays down or exports all that reaches it, so a bin ends with nothing in flight;
        // clearing it was 108 MB written a bin on a full tile)
        debug_assert!(fl.iter().all(|&x| x == 0));
        maxd.iter_mut().for_each(|x| *x = f64::INFINITY);
        for &kk in rt.order.iter().rev() {
            let k = kk as usize;
            let base = k * NSP;
            // this bin's share of the bedrock's sediment
            if let Some((sup, rocks)) = supply {
                let rk = rocks[k] as usize;
                for c in 0..NC {
                    let tot = sup[k][c];
                    if tot > 0 {
                        let share = if last { left_supply[k][c] } else { ((tot as f64 * w).round() as i64).min(left_supply[k][c]) };
                        left_supply[k][c] -= share;
                        fl[base + rk * NC + c] += share;
                    }
                }
            }
            if let (Some(all), Some(left)) = (debris, left_debris.as_mut()) {
                if let (Some(tot), Some(_)) = (all.at(k), left.at(k)) {
                    let tot = *tot;
                    for s2 in 0..NSP {
                        let have = left.at(k).map_or(0, |l| l[s2]);
                        if have > 0 {
                            let share = if last { have } else { ((tot[s2] as f64 * w).round() as i64).min(have) };
                            if share > 0 {
                                left.add(k, s2, -share);
                                fl[base + s2] += share;
                            }
                        }
                    }
                }
            }
            if p.fixed[k] {
                for s in 0..NSP {
                    if fl[base + s] != 0 {
                        p.books.exported[s] += fl[base + s];
                        st.exported_kg += fl[base + s] as f64 * UNIT_KG;
                        fl[base + s] = 0;
                    }
                }
                continue;
            }
            let zk = p.surface(k);
            let q = rt.q[k] * mult;
            let sink = rt.nrec(k) == 0;
            let still = rt.still[k];
            // above the channel head the ground sheds by creep: whatever arrives stays
            let carry = rt.chan[k] && q > 1.0e-9;
            // nothing arriving and nothing to pick up (a node above the channel head, or a sweep that only lays down): every class below would
            // leave the node as it is, so only the receivers' ceilings are set (the cost: most nodes of a patch, two sweeps a round)
            if fl[base..base + NSP].iter().all(|&v| v == 0) && (!carry || !pick_up || p.cov[base..base + NSP].iter().all(|&v| v == 0)) {
                if !sink {
                    for i in rt.rstart[k] as usize..rt.rstart[k + 1] as usize {
                        let r = rt.rto[i] as usize;
                        maxd[r] = maxd[r].min(zk);
                    }
                }
                continue;
            }
            // a flow picks up no deeper than the lowest of the levels it drains to: a receiver's surface, a lake's water, the sea (a river
            // does not scour below its base level)
            let mut budget_m = if carry && !still && !sink {
                let mut lo = f64::INFINITY;
                for (r, _, _) in rt.receivers(k) {
                    let lvl = if rt.still[r] { if p.surface(r) <= p.sea_m { p.sea_m } else { rt.zf[r] } } else { p.surface(r) };
                    lo = lo.min(lvl);
                }
                (zk - lo).max(0.0)
            } else {
                0.0
            };
            // the hydraulics, made when a class first needs the capacity (two powers a node and bin)
            let mut ch_cell: Option<Channel> = None;
            let s = rt.slope[k];
            // with a surface active layer (EROSION v5) what each class's flow would pick up is gathered and taken from the top at the end
            // (`Patch::take_top`: the layer first, then what the lowering brings up; a layer full of what the flow cannot move armours the bed)
            let active = p.act_on();
            let mut want_top = [0i64; NC];
            for c in 0..NC {
                let mut inflow = 0i64;
                for rr in 0..NR {
                    inflow += fl[base + rr * NC + c];
                }
                let cover_c = p.class_units(k, c);
                if inflow == 0 && cover_c == 0 {
                    continue;
                }
                let cap_c = if still || !carry { 0.0 } else { capacity(c, &hyd[c], ch_cell.get_or_insert_with(|| channel(q)), s, g) };
                // mass the flow could carry through the bin's time (units)
                let cap_units = cap_c * q * RHO_S * dt_b / UNIT_KG;
                let a_c = if carry { a_cell * hyd[c].ws / q } else { f64::INFINITY };
                let out = if a_c.is_infinite() { 0.0 } else { (inflow as f64 + a_c * cap_units) / (1.0 + a_c) };
                if sink || out < inflow as f64 {
                    // deposit
                    let mut dep = if sink || a_c.is_infinite() { inflow } else { ((inflow as f64 - out).round() as i64).clamp(0, inflow) };
                    // not higher than the lowest donor (the bed stays below every node that feeds it), or itself; under still water not higher than the water: a lake fills to its
                    // spill and a delta builds to the sea, and what is more goes on. A node above the channel head is held to the same: it
                    // keeps what arrives only up to its lowest donor, and the rest goes on to its receivers (a channel's shared flow can send
                    // its load to a hillslope node beside it, and with no ceiling a 100 kyr step piled a river's load there, kilometres high)
                    // (the room is above the surface as it stands now: the classes before this one may have filled some of it; and it is
                    // counted in the metres a unit of what arrives takes, the inflow's own rocks: a light rock's grains, coal's, take twice
                    // the room of a heavy one's, and the node's own cover's measure let a node overshoot its donors and each node below
                    // overshoot it in turn)
                    if !sink {
                        let ceil = if still { if zk <= p.sea_m { p.sea_m } else { rt.zf[k] } } else if maxd[k].is_finite() { maxd[k].max(zk) } else { zk };
                        let ib = if inflow > 0 { (0..NR).map(|rr| fl[base + rr * NC + c] as f64 * p.inv_bulk(rr * NC + c)).sum::<f64>() / inflow as f64 } else { mean_inv_bulk(p, k, c) };
                        let room = ((ceil - p.surface(k)).max(0.0) / ib.max(1.0e-30)).max(0.0) as i64;
                        dep = dep.min(room);
                    }
                    if dep > 0 {
                        let mut w_in = [0.0f64; NR];
                        let mut parts = [0i64; NR];
                        for rr in 0..NR {
                            w_in[rr] = fl[base + rr * NC + c] as f64;
                        }
                        split_units(dep, &w_in, &mut parts);
                        for rr in 0..NR {
                            let d = parts[rr].min(fl[base + rr * NC + c]);
                            if d > 0 {
                                p.put(k, rr * NC + c, d);
                                fl[base + rr * NC + c] -= d;
                                st.dropped_kg += d as f64 * UNIT_KG;
                            }
                        }
                    }
                } else {
                    // pick up from the cover, within what is there (the bed under it is the incision's, not the pick-up's)
                    let want = if pick_up { (out - inflow as f64).round() as i64 } else { 0 };
                    let mut take = want.min(cover_c);
                    if active {
                        want_top[c] = take.max(0);
                        continue;
                    }
                    if take > 0 {
                        let ib = mean_inv_bulk(p, k, c).max(1.0e-30);
                        take = take.min((budget_m / ib).floor() as i64).max(0);
                        budget_m = (budget_m - take as f64 * ib).max(0.0);
                    }
                    if take > 0 {
                        let mut w_c = [0.0f64; NR];
                        let mut parts = [0i64; NR];
                        for rr in 0..NR {
                            w_c[rr] = p.cov[base + rr * NC + c] as f64;
                        }
                        split_units(take, &w_c, &mut parts);
                        for rr in 0..NR {
                            let t = parts[rr].min(p.cov[base + rr * NC + c]);
                            if t > 0 {
                                p.put(k, rr * NC + c, -t);
                                fl[base + rr * NC + c] += t;
                                st.picked_kg += t as f64 * UNIT_KG;
                            }
                        }
                    }
                }
            }
            if active {
                if want_top.iter().any(|&w| w > 0) {
                    let got = p.take_top(k, &want_top, budget_m);
                    for s2 in 0..NSP {
                        if got[s2] > 0 {
                            fl[base + s2] += got[s2];
                            st.picked_kg += got[s2] as f64 * UNIT_KG;
                        }
                    }
                }
                p.exchange(k);
            }
            // on to the receivers, each species in the shares of the flow (whole units, exactly)
            if !sink {
                let sk = p.surface(k);
                let (a, b) = (rt.rstart[k] as usize, rt.rstart[k + 1] as usize);
                if b - a == 1 {
                    let r = rt.rto[a] as usize;
                    for s2 in 0..NSP {
                        let v = fl[base + s2];
                        if v != 0 {
                            fl[r * NSP + s2] += v;
                            fl[base + s2] = 0;
                        }
                    }
                } else {
                    let mut parts = [0i64; 8];
                    for s2 in 0..NSP {
                        let v = fl[base + s2];
                        if v != 0 {
                            split_units(v, &rt.rw[a..b], &mut parts[..b - a]);
                            for q2 in 0..b - a {
                                fl[rt.rto[a + q2] as usize * NSP + s2] += parts[q2];
                            }
                            fl[base + s2] = 0;
                        }
                    }
                }
                for i in a..b {
                    let r = rt.rto[i] as usize;
                    maxd[r] = maxd[r].min(sk);
                }
            }
        }
    }
}

/// Metres of cover per unit of the grain class at a node: the mean over the rocks it holds (or the first rock's).
fn mean_inv_bulk(p: &Patch, k: usize, c: usize) -> f64 {
    let mut num = 0.0;
    let mut den = 0.0;
    for r in 0..NR {
        let m = p.cov[k * NSP + r * NC + c] as f64;
        num += m * p.inv_bulk(r * NC + c);
        den += m;
    }
    if den > 0.0 {
        num / den
    } else {
        // nothing there: the first rock's
        p.inv_bulk(c)
    }
}
