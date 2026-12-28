//! Heat in the liquids: lava loses it to the air (through its crust), to the rock it lies on and to water it touches;
//! it crystallises as fast as lava is seen to, giving up its latent heat, and sets when it can no longer flow; water
//! takes the lava's heat and boils where it passes its boiling point at its own pressure, the steam rising through the
//! water above (condensing where that water is cooler) and out into the air.
//!
//! Lava against water is reckoned once per pair of cells and given to both sides alike, and the water's side is
//! scaled so it never takes more than it can hold (its heating to the boil and the boiling of all of it): what the
//! lava loses the water gains, to the joule.

use super::par::{self, Shared};
use super::props::{self, Melt};
use super::{cell_local, gas, Liquids, Set, BRICK_CELLS as BC, FACES};

/// Lava that sets in air holding no more crystals than this is glass: Vetere et al. 2015 define a glass by "<= 2 area%
/// of crystals" (lava-flow-heat.md 5a; their basalt's critical cooling rate 9000 C/h). Lava set against water is
/// hyaloclastite or pillows whatever its crystals (a pillow's skin is glass 1.5-3 cm thick, Moore 1966, 6; its inside
/// crystalline, as the cell's bulk is).
pub const GLASS_PHI: f64 = 0.02;
/// judgment: glass set under less water than this (m) broke as it met the water at its surface (hyaloclastite: a
/// shallow entry's surf and steam); deeper it oozed out as pillows.
pub const FRAG_DEPTH_M: f64 = 10.0;
/// judgment: the lava-water contact's area is the cells' shared face times this where the glass breaks (hyaloclastite
/// shatters the front into clasts "mm to cm across", `chem::quench`), 1 where it oozes (pillows keep their skins).
pub const FRAG_AREA: f64 = 4.0;

/// One boiling: grams of water turned to vapour in a cell, at its boiling point (K).
#[derive(Clone, Copy, Debug)]
struct Boil {
    i: usize,
    j: usize,
    k: usize,
    g: i64,
    t_sat: f64,
}

/// What a brick's pass found.
#[derive(Default)]
struct Out {
    boils: Vec<Boil>,
    sets: Vec<(usize, usize, usize, Set)>,
    air_heat: Vec<([usize; 3], f64)>,
    radiated: f64,
    convected: f64,
    ground: f64,
    to_water: f64,
    latent: f64,
    warmed: bool,
    /// `HeatProbe`: the lava's side of its contacts with water (J), and what its temperature's bounds kept from its enthalpy (J)
    lw_lava: f64,
    clamp: f64,
    /// `HeatProbe`: the lava's side of contacts whose water cell is rock, or in a brick the water's side does not reckon
    lw_solid: f64,
    lw_cold: f64,
}

/// The lava-water power between a lava cell and a water cell (W), the same whichever side reckons it.
fn lw_power(t_l: f64, t_w: f64, area: f64, frag: bool) -> f64 {
    props::lava_water_flux(t_l, t_w) * area * if frag { FRAG_AREA } else { 1.0 }
}

/// Whether a contact breaks its glass (hyaloclastite, `FRAG_AREA`): v2's rule, water shallower than `FRAG_DEPTH_M`; LIVE CYCLE v3
/// (`Liquids::granulate`), the contact's physics: the quenched skin's thermal stress passes the glass's strength (`props::quench_breaks`).
fn frag_of(l: &Liquids, t_l: f64, t_w: f64, d: f64) -> bool {
    if l.granulate { props::quench_breaks(t_l, t_w) } else { d < FRAG_DEPTH_M }
}

pub(super) fn step(l: &mut Liquids, awake: &[usize], dt: f64, inj: &mut gas::Inject) {
    // only bricks with lava in them or beside them have heat to move (water and air elsewhere keep theirs)
    let lava_in: Vec<bool> = (0..l.bat.len()).map(|s| l.bat[s] != super::NONE && l.lava[s * BC..(s + 1) * BC].iter().any(|&g| g > 0)).collect();
    let hot: Vec<usize> = awake
        .iter()
        .copied()
        .filter(|&s| {
            lava_in[s]
                || l.brick_nbrs(l.bat[s] as usize).any(|q| {
                    let qs = l.bmap[q];
                    qs != super::NONE && lava_in[qs as usize]
                })
        })
        .collect();
    if hot.is_empty() {
        return;
    }
    let awake = &hot[..];
    let mut hot_mask = vec![false; if l.heat_probe.is_some() { l.bat.len() } else { 0 }];
    if l.heat_probe.is_some() {
        for &s in awake {
            hot_mask[s] = true;
        }
    }
    let hot_mask = &hot_mask;
    let h = l.region.h;
    let [nx, ny, nz] = l.region.n;
    let melt: Melt = l.melt;
    let rw = l.amb.water_density;
    let cw = l.amb.water_cp;
    let g_acc = l.amb.g;
    // the lava-water pairs: a cell's lava against the water in it and in its six neighbours. (lava field index, water
    // field index, contact area m2, water depth over the lava m)
    let pairs_of = |l: &Liquids, i: usize, j: usize, k: usize, a: usize| -> Vec<(usize, usize, f64, f64)> { lw_pairs(l, &l.water, i, j, k, a) };
    // 1. each water cell's demand and what it can take: its heating to the boil and the boiling of all of it
    // 0. each lava cell gives no more in a step than it holds over the air's temperature (a thin film quenched in a
    // step would otherwise give heat it does not have): its share `ls` of what the water round it would take
    let mut ls_v: Vec<f32> = vec![1.0; l.scale.len()];
    {
        let ls = Shared::new(&mut ls_v);
        let lr = &*l;
        par::run(awake.len(), &|li| {
            let s0 = awake[li];
            let (lo, hi) = lr.live_cells(s0);
            for k in lo[2]..hi[2] {
                for j in lo[1]..hi[1] {
                    for i in lo[0]..hi[0] {
                        let a = s0 * BC + cell_local(i, j, k);
                        if lr.lava[a] <= 0 {
                            continue;
                        }
                        let p: f64 = pairs_of(lr, i, j, k, a).into_iter().map(|(pa, pb, area, d)| lw_power(f64::from(lr.tl[pa]), f64::from(lr.tw[pb]), area, frag_of(lr, f64::from(lr.tl[pa]), f64::from(lr.tw[pb]), d))).sum();
                        if p > 0.0 {
                            let (t0, x0) = (f64::from(lr.tl[a]), f64::from(lr.xl[a]));
                            let cap = f64::from(lr.lava[a]) / 1000.0 * (props::lava_enthalpy(t0, x0) - props::lava_enthalpy(lr.amb.t_k, x0)).max(0.0);
                            if p * dt > 0.9 * cap {
                                unsafe { *ls.at(a) = (0.9 * cap / (p * dt)) as f32 };
                            }
                        }
                    }
                }
            }
        });
    }
    let ls_v = ls_v;
    let ls = &ls_v;
    let mut take_v = std::mem::take(&mut l.scale);
    {
        let take = Shared::new(&mut take_v);
        let lr = &*l;
        par::run(awake.len(), &|li| {
            let s0 = awake[li];
            let (lo, hi) = lr.live_cells(s0);
            for k in lo[2]..hi[2] {
                for j in lo[1]..hi[1] {
                    for i in lo[0]..hi[0] {
                        let a = s0 * BC + cell_local(i, j, k);
                        unsafe { take.at(a)[0] = 1.0 };
                    }
                }
            }
        });
        // demand per water cell, gathered from the lava cells round it (reckoned from the lava's side, as the lava does)
        par::run(awake.len(), &|li| {
            let s0 = awake[li];
            let (lo, hi) = lr.live_cells(s0);
            for k in lo[2]..hi[2] {
                for j in lo[1]..hi[1] {
                    for i in lo[0]..hi[0] {
                        let b = s0 * BC + cell_local(i, j, k);
                        if lr.water[b] <= 0 {
                            continue;
                        }
                        let mut demand = 0.0;
                        // lava in this cell and in its six neighbours, each reckoning its pairs
                        let mut check = |ci: usize, cj: usize, ck: usize| {
                            let Some(a) = lr.awake_at(ci, cj, ck) else { return };
                            for (pa, pb, area, d) in pairs_of(lr, ci, cj, ck, a) {
                                if pb == b {
                                    demand += lw_power(f64::from(lr.tl[pa]), f64::from(lr.tw[pb]), area, frag_of(lr, f64::from(lr.tl[pa]), f64::from(lr.tw[pb]), d)) * dt * f64::from(ls[pa]);
                                }
                            }
                        };
                        check(i, j, k);
                        for (axis, side) in FACES {
                            let mut c = [i as i64, j as i64, k as i64];
                            c[axis] += side;
                            if c[0] < 0 || c[1] < 0 || c[2] < 0 || c[0] >= nx as i64 || c[1] >= ny as i64 || c[2] >= nz as i64 {
                                continue;
                            }
                            check(c[0] as usize, c[1] as usize, c[2] as usize);
                        }
                        if demand > 0.0 {
                            let m = f64::from(lr.water[b]) / 1000.0;
                            let t_sat = props::t_sat(lr.amb.p_pa + water_gauge(lr, b, k));
                            // LIVE CYCLE v2: water whose steam has no way out (sealed under rock that is not the lava's own
                            // porous rock) takes heat only to its boil: its steam would condense back in it, and the
                            // latent heat it gave back left the water past its boil, to boil again and again (the boil-
                            // and-condense runaway). judgment: the steam's own pressure, which would raise the boil, is
                            // not carried; the lava there is insulated by its vapour.
                            let boil = if vents(lr, i, j, k) { m * props::latent(t_sat) } else { 0.0 };
                            let cap = m * cw * (t_sat - f64::from(lr.tw[b])).max(0.0) + boil;
                            if demand > cap {
                                unsafe { take.at(b)[0] = (cap / demand) as f32 };
                            }
                        }
                    }
                }
            }
        });
    }
    l.scale = take_v;
    // 2. the lava cools and crystallises, the water warms and boils (new values to a buffer, applied after)
    #[derive(Clone, Copy, Default)]
    struct N {
        touched: bool,
        water: i32,
        tw: f64,
        tl: f64,
        xl: f32,
        skin: f32,
        wet: f32,
        /// LIVE CYCLE v3: grams the contact quenched and broke this sub-step, and the enthalpy (J/kg) the rest of the cell's lava has
        /// after the pass (before they leave it)
        gran: i32,
        h1: f64,
    }
    let mut outs: Vec<Out> = (0..awake.len()).map(|_| Out::default()).collect();
    let mut nv: Vec<N> = vec![N::default(); awake.len() * BC];
    {
        let oo = Shared::new(&mut outs);
        let nn = Shared::new(&mut nv);
        let lr = &*l;
        let water_old = &lr.water;
        let tw_old = &lr.tw;
        let tl_old = &lr.tl;
        let view = View { l: lr, water: water_old, tw: tw_old, tl: tl_old };
        par::run(awake.len(), &|li| {
            let s0 = awake[li];
            let out = unsafe { oo.at(li) };
            let (lo, hi) = lr.live_cells(s0);
            for k in lo[2]..hi[2] {
                for j in lo[1]..hi[1] {
                    for i in lo[0]..hi[0] {
                        let idx = (k * ny + j) * nx + i;
                        if lr.solid[idx] != 0 {
                            continue;
                        }
                        let a = s0 * BC + cell_local(i, j, k);
                        let nc = unsafe { nn.at(li * BC + cell_local(i, j, k)) };
                        *nc = N { touched: true, water: lr.water[a], tw: lr.tw[a], tl: lr.tl[a], xl: lr.xl[a], skin: lr.skin[a], wet: lr.wet[a], gran: 0, h1: 0.0 };
                        // ── water: what the lava round it gives
                        if water_old[a] > 0 {
                            let mut e_in = 0.0;
                            // LIVE CYCLE v2: the contact's area (as the lava's power reckons it)
                            let mut a_face = 0.0;
                            let mut gather = |ci: usize, cj: usize, ck: usize| {
                                let Some(q) = lr.awake_at(ci, cj, ck) else { return };
                                for (pa, pb, area, d) in view.pairs(ci, cj, ck, q) {
                                    if pb == a {
                                        e_in += lw_power(f64::from(tl_old[pa]), f64::from(tw_old[pb]), area, frag_of(lr, f64::from(tl_old[pa]), f64::from(tw_old[pb]), d)) * dt * f64::from(lr.scale[pb][0]) * f64::from(ls[pa]);
                                        a_face += area * if frag_of(lr, f64::from(tl_old[pa]), f64::from(tw_old[pb]), d) { FRAG_AREA } else { 1.0 };
                                    }
                                }
                            };
                            gather(i, j, k);
                            for (axis, side) in FACES {
                                let mut c = [i as i64, j as i64, k as i64];
                                c[axis] += side;
                                if c[0] < 0 || c[1] < 0 || c[2] < 0 || c[0] >= nx as i64 || c[1] >= ny as i64 || c[2] >= nz as i64 {
                                    continue;
                                }
                                gather(c[0] as usize, c[1] as usize, c[2] as usize);
                            }
                            if e_in > 0.0 {
                                out.warmed = true;
                                out.to_water += e_in;
                                let t0 = f64::from(tw_old[a]);
                                let t_sat = props::t_sat(lr.amb.p_pa + water_gauge(lr, a, k));
                                // LIVE CYCLE v2: what boils at the face (`Liquids::film_boil`): the heat over what the bulk below
                                // its boil carries off the face, where the steam has a way out
                                let lat = props::latent(t_sat);
                                // (whole grams: a fine cell's face makes under a gram in a sub-step, so the gram is rounded up
                                // or down by a draw from the cell and the clock, the same on every run, its expectation the
                                // grams the heat makes; a gram rounded up takes its latent heat from the water's bulk)
                                let g_face = if lr.film_boil && t0 < t_sat && vents(lr, i, j, k) {
                                    let carried = props::h_subcooled(t0, t_sat) * (t_sat - t0) * a_face * dt;
                                    // a gram boiled at the face is first brought from the bulk's temperature to the boil
                                    let x = (e_in - carried).max(0.0) / (lat + cw * (t_sat - t0)) * 1000.0;
                                    let mut g = ((x + unit_draw(a, lr.time)).floor() as i64).clamp(0, i64::from(water_old[a]) - 1);
                                    let m_rest = f64::from(water_old[a]) / 1000.0 - g as f64 / 1000.0;
                                    if g > 0 && e_in - g as f64 / 1000.0 * (lat + cw * (t_sat - t0)) < -(m_rest * cw * (t0 - 274.15).max(0.0)) {
                                        g -= 1;
                                    }
                                    g.max(0)
                                } else {
                                    0
                                };
                                let e_in = e_in - g_face as f64 / 1000.0 * (lat + cw * (t_sat - t0));
                                let w0 = water_old[a] - g_face as i32;
                                let m = f64::from(w0) / 1000.0;
                                // the heat over what brings it to the boil (a water left hotter than its boil by a
                                // gram's latent heat in a step boils that excess too)
                                let to_boil = m * cw * (t_sat - t0);
                                let mut g = g_face;
                                nc.water = w0;
                                if e_in <= to_boil {
                                    nc.tw = t0 + e_in / (m * cw);
                                } else {
                                    let rest = e_in - to_boil;
                                    let gb = ((rest / lat * 1000.0).floor() as i64).min(i64::from(w0));
                                    let left = rest - gb as f64 / 1000.0 * lat;
                                    let m2 = m - gb as f64 / 1000.0;
                                    let t_new = if m2 > 0.0 { t_sat + left / (m2 * cw) } else { t_sat };
                                    nc.water = w0 - gb as i32;
                                    nc.tw = t_new;
                                    g += gb;
                                }
                                if g > 0 {
                                    out.latent += g as f64 / 1000.0 * lat;
                                    out.boils.push(Boil { i, j, k, g, t_sat });
                                }
                            }
                        }
                        // ── lava
                        let gl = lr.lava[a];
                        if gl <= 0 {
                            continue;
                        }
                        let m = f64::from(gl) / 1000.0;
                        let t0 = f64::from(tl_old[a]);
                        let x0 = f64::from(lr.xl[a]);
                        let (hw, hl, _, _, _) = lr.layers(a, idx);
                        let mut q = 0.0f64; // W out of the lava
                        // to the water it touches
                        let mut water_contact = false;
                        let mut over_water = f64::INFINITY;
                        // LIVE CYCLE v3: the power into water through contacts that break their glass (`frag_of`)
                        let mut q_gran = 0.0f64;
                        for (pa, pb, area, d) in view.pairs(i, j, k, a) {
                            let _ = pa;
                            let frag = frag_of(lr, t0, f64::from(tw_old[pb]), d);
                            let p = lw_power(t0, f64::from(tw_old[pb]), area, frag) * f64::from(lr.scale[pb][0]) * f64::from(ls[a]);
                            q += p;
                            if frag {
                                q_gran += p;
                            }
                            if lr.heat_probe.is_some() {
                                let [pi, pj, pk] = lr.coords_of(pb);
                                if lr.solid[lr.cell(pi, pj, pk)] != 0 {
                                    out.lw_solid += p * dt;
                                } else if !hot_mask[pb / BC] {
                                    out.lw_cold += p * dt;
                                }
                            }
                            water_contact = true;
                            over_water = over_water.min(d);
                        }
                        out.lw_lava += q * dt;
                        // to the air: its top where nothing lies on it, its sides where they stand in air
                        let above = if k + 1 < nz { Some((i, j, k + 1)) } else { None };
                        let above_open = above.map(|(ai, aj, ak)| lr.solid[lr.cell(ai, aj, ak)] == 0).unwrap_or(true);
                        let above_empty = above.map(|(ai, aj, ak)| lr.at(ai, aj, ak).map(|b| water_old[b] == 0 && lr.lava[b] == 0).unwrap_or(true)).unwrap_or(true);
                        let full = {
                            let (vw, vl, cap, _) = lr.volumes(a, idx);
                            vw + vl >= cap * (1.0 - 1.0e-6)
                        };
                        let top_open = hw <= 0.0 && above_open && (!full || above_empty);
                        let lava_above = above.map(|(ai, aj, ak)| lr.at(ai, aj, ak).map(|b| lr.lava[b] > 0).unwrap_or(false)).unwrap_or(false) && full;
                        let crust = props::crust_m(f64::from(lr.skin[a]));
                        // LIVE CYCLE v3 (`Liquids::heat_bounds`): the paths to the air and the rock take no more than the lava holds
                        // over the air's temperature, less what the water takes (that is bounded already, `ls`); a film's
                        // radiation and its first touch of cold rock would otherwise take more than it has, and the temperature's
                        // floor (`props::lava_temperature`, 150 K) would keep the difference: heat made from nothing
                        let mut air_p: Option<(f64, f64, f64, Option<usize>)> = None;
                        if lr.air_cooling {
                            let gk = lr.gas.cell_of_liquid(&lr.region, i, j, (k + 1).min(nz - 1));
                            let t_air = gk.map(|g| f64::from(lr.gas.t[g])).unwrap_or(lr.amb.t_k);
                            let (_, rad, conv) = props::crust_balance(t0, t_air, crust, lr.amb.p_pa);
                            let mut area_top = 0.0;
                            if top_open {
                                area_top += h * h;
                            }
                            let mut area_side = 0.0;
                            for (axis, side) in FACES.iter().take(4) {
                                let mut c = [i as i64, j as i64];
                                c[*axis] += side;
                                if c[0] < 0 || c[1] < 0 || c[0] >= nx as i64 || c[1] >= ny as i64 {
                                    continue;
                                }
                                let (ci, cj) = (c[0] as usize, c[1] as usize);
                                if lr.solid[lr.cell(ci, cj, k)] != 0 {
                                    continue;
                                }
                                let empty = lr.at(ci, cj, k).map(|b| water_old[b] == 0 && lr.lava[b] == 0).unwrap_or(true);
                                if empty {
                                    area_side += h * hl;
                                }
                            }
                            let area = area_top + area_side;
                            if area > 0.0 {
                                air_p = Some((rad, conv, area, gk));
                            }
                        }
                        // to the rock it lies on and against
                        let wet_t = f64::from(lr.wet[a]) + dt;
                        let mut ground_p: Option<f64> = None;
                        if lr.ground_conduction {
                            let kg = props::ground_conductivity(lr.amb.ground_t_k);
                            let flux = props::contact_flux(t0 - lr.amb.ground_t_k, wet_t, kg);
                            let mut area = 0.0;
                            for (axis, side) in FACES {
                                let mut c = [i as i64, j as i64, k as i64];
                                c[axis] += side;
                                if c[0] < 0 || c[1] < 0 || c[2] < 0 || c[0] >= nx as i64 || c[1] >= ny as i64 || c[2] >= nz as i64 {
                                    continue;
                                }
                                if lr.solid[lr.cell(c[0] as usize, c[1] as usize, c[2] as usize)] == 0 {
                                    continue;
                                }
                                area += match (axis, side) {
                                    (2, -1) => h * h,
                                    (2, _) => {
                                        if full { h * h } else { 0.0 }
                                    }
                                    _ => h * hl,
                                };
                            }
                            if area > 0.0 && flux > 0.0 {
                                ground_p = Some(flux * area);
                            }
                        }
                        let f = if lr.heat_bounds {
                            let p_dry = air_p.map_or(0.0, |(rad, conv, area, _)| (rad + conv) * area) + ground_p.unwrap_or(0.0);
                            let cap = m * (props::lava_enthalpy(t0, x0) - props::lava_enthalpy(lr.amb.t_k, x0)).max(0.0);
                            let room = (0.9 * cap - q * dt).max(0.0);
                            if p_dry * dt > room { room / (p_dry * dt) } else { 1.0 }
                        } else {
                            1.0
                        };
                        if let Some((rad, conv, area, gk)) = air_p {
                            q += (rad + conv) * area * f;
                            out.radiated += rad * area * f * dt;
                            out.convected += conv * area * f * dt;
                            if let Some(g) = gk {
                                out.air_heat.push(([i, j, (k + 1).min(nz - 1)], conv * area * f * dt));
                                let _ = g;
                            }
                        }
                        if let Some(p) = ground_p {
                            q += p * f;
                            out.ground += p * f * dt;
                        }
                        // the enthalpy, then the crystals, then the temperature they leave
                        let h0 = props::lava_enthalpy(t0, x0);
                        let h1 = h0 - q * dt / m;
                        let t_guess = props::lava_temperature(h1, x0, t0);
                        let xe = props::crystals_eq(t_guess);
                        let x1 = x0 + (xe - x0).clamp(-props::CRYSTAL_RATE * dt, props::CRYSTAL_RATE * dt);
                        let (t1, xs1) = if lr.heat_bounds {
                            props::lava_temperature_stored(h1, x1, t_guess)
                        } else {
                            (props::lava_temperature(h1, x1, t_guess), x1 as f32)
                        };
                        out.clamp += m * (props::lava_enthalpy(t1, f64::from(xs1)) - h1);
                        nc.tl = t1;
                        nc.xl = xs1;
                        // LIVE CYCLE v3 (`Liquids::granulate`): the heat the water takes through a breaking contact quenches the lava at the
                        // face through its glass transition, gram for gram the enthalpy from the lava's temperature to the glass's
                        // (`props::lava_enthalpy` at `Melt::tg_k`); those grams break off as clasts (Kokelaar 1986's cooling-contraction
                        // granulation)
                        if lr.granulate && q_gran > 0.0 && t0 > melt.tg_k {
                            let dh = props::lava_enthalpy(t0, x0) - props::lava_enthalpy(melt.tg_k, x0);
                            if dh > 0.0 {
                                let x = q_gran * dt / dh * 1000.0;
                                nc.gran = ((x + unit_draw(a ^ 0x5a5a_5a5a, lr.time)).floor() as i64).clamp(0, i64::from(gl)) as i32;
                                nc.h1 = h1;
                            }
                        }
                        nc.wet = wet_t as f32;
                        nc.skin = if lava_above { 0.0 } else if top_open || hw > 0.0 { lr.skin[a] + dt as f32 } else { lr.skin[a] };
                        // set: no longer able to flow (past phi_m), or below the melt's glass transition
                        if x1 >= props::PHI_M - 1.0e-9 || t1 <= melt.tg_k {
                            let set = if water_contact {
                                // (LIVE CYCLE v3, `granulate`: what broke has left as clasts; the rest set whole under water)
                                if lr.granulate {
                                    Set::Pillow
                                } else if over_water < FRAG_DEPTH_M {
                                    Set::Hyaloclastite
                                } else {
                                    Set::Pillow
                                }
                            } else if x1 > GLASS_PHI {
                                Set::Crystalline
                            } else {
                                Set::GlassyCrust
                            };
                            out.sets.push((i, j, k, set));
                        }
                    }
                }
            }
        });
    }
    let mut boiled_cells: Vec<usize> = Vec::new();
    let mut grans: Vec<(usize, i32, f64)> = Vec::new();
    for (li, &s0) in awake.iter().enumerate() {
        for c in 0..BC {
            let v = nv[li * BC + c];
            if !v.touched {
                continue;
            }
            let a = s0 * BC + c;
            if v.water < l.water[a] && l.salt[a] > 0 {
                boiled_cells.push(a);
            }
            l.water[a] = v.water;
            l.tw[a] = v.tw;
            l.tl[a] = v.tl;
            l.xl[a] = v.xl;
            l.skin[a] = v.skin;
            l.wet[a] = v.wet;
            if v.gran > 0 {
                grans.push((a, v.gran, v.h1));
            }
        }
    }
    // LIVE CYCLE v3: the clasts the contacts broke off leave the lava for its set floor (`granulate_out`)
    l.hprobe(5);
    for (a, g, h1) in grans {
        granulate_out(l, a, g, h1);
    }
    l.hprobe(6);
    // LIVE CYCLE v2: the salt the boiling left: laid as crust where the water boiled dry or past the salt it can hold
    for a in boiled_cells {
        l.precipitate(a);
    }
    l.hprobe(7);
    // 3. the books, the steam rising, the lava setting, the air warmed
    let _ = (rw, g_acc);
    for (li, o) in outs.into_iter().enumerate() {
        let s0 = awake[li];
        l.ledger.radiated_j += o.radiated;
        l.ledger.convected_j += o.convected;
        l.ledger.ground_j += o.ground;
        l.ledger.lava_to_water_j += o.to_water;
        l.ledger.latent_j += o.latent;
        if let Some(p) = l.heat_probe.as_mut() {
            p.extra[0] += o.lw_lava;
            p.extra[1] += o.to_water;
            p.extra[2] += o.clamp;
            p.extra[4] += o.lw_solid;
            p.extra[5] += o.lw_cold;
        }
        if o.warmed {
            l.quiet[s0] = 0;
        }
        for (c, j) in o.air_heat {
            if let Some(g) = l.gas.cell_of_liquid(&l.region, c[0], c[1], c[2]) {
                inj.heat.push((g, j));
            }
        }
        for b in o.boils {
            // LIVE CYCLE: the caller's log of where water boiled (`Liquids::boil_log`)
            if l.boil_log.is_some() {
                let dry = l.at(b.i, b.j, b.k).is_none_or(|s| l.water[s] == 0);
                if let Some(log) = l.boil_log.as_mut() {
                    log.push(super::Boiled { cell: [b.i, b.j, b.k], g: b.g, dry });
                }
            }
            let w_before = if l.boil_refill { l.at(b.i, b.j, b.k).map_or(0, |s| l.water[s]) } else { 0 };
            rise(l, b, inj);
            // LIVE CYCLE v3: the room the boiling left is the water column's: its surface sinks (`refill_from_surface`)
            if l.boil_refill {
                let back = l.at(b.i, b.j, b.k).map_or(0, |s| l.water[s]) - w_before;
                refill_from_surface(l, b.i, b.j, b.k, b.g - i64::from(back));
            }
        }
        for (i, j, k, set) in o.sets {
            set_lava(l, i, j, k, set);
        }
    }
    l.hprobe(8);
}

/// The view the pairs read during the pass (the fields being written are read from their copies before it).
struct View<'a> {
    l: &'a Liquids,
    water: &'a [i32],
    tw: &'a [f64],
    tl: &'a [f64],
}

impl View<'_> {
    fn pairs(&self, i: usize, j: usize, k: usize, a: usize) -> Vec<(usize, usize, f64, f64)> {
        let _ = (self.tw, self.tl);
        lw_pairs(self.l, self.water, i, j, k, a)
    }
}

/// Water standing over a cell (m): the full cells of water above it up its column to the surface.
/// The lava-water pairs of a lava cell: its lava against the water in it and in its six neighbours, `water` the water field read (the pass's
/// copy). (lava field index, water field index, contact area m2, water depth over the lava m)
///
/// LIVE CYCLE v2: one interface counted once. Pressing a lava cell under water lets a film of water in over its lava and a film of lava up
/// under the water over it, so two cells' layers read lava | water | lava | water where there is one face. A cell's own lava and water pair
/// unless the less of them is a film of its neighbour's body (its water under a cell mostly of water, its lava over a cell mostly of lava);
/// across a cell's top a cell mostly of lava pairs with a cell over it mostly of water, films or not. Before, every film took a whole face, and a
/// finer grid made more of them: the lava's heat into the water of a flat bed (7.2e6 W/m2 by `H_LAVA_WATER` and `FRAG_AREA`) read 3.2e7 at
/// 2 m cells, 4.5e7 at 1 m, 4.8e7 at 0.5 m (`steam_at_the_lavas_face_does_not_hang_on_the_cell_size`). A side face pairs where this cell's
/// lava (from its floor to `hl`) stands against the other's water (over its own lava, from `bl` to `bl + bw`): was `hl.min(bw + bl)`, the
/// other's lava counted as its water.
fn lw_pairs(l: &Liquids, water: &[i32], i: usize, j: usize, k: usize, a: usize) -> Vec<(usize, usize, f64, f64)> {
    let h = l.region.h;
    let [nx, ny, nz] = l.region.n;
    let mut v = Vec::new();
    if l.lava[a] <= 0 {
        return v;
    }
    let (hw, hl, _, _, _) = l.layers(a, l.cell(i, j, k));
    let lava_body = |q: usize, kk: usize| -> bool {
        let (qw, ql, _, _, _) = l.layers(q, l.cell(i, j, kk));
        l.lava[q] > 0 && ql > qw
    };
    let water_body = |q: usize, kk: usize| -> bool {
        let (qw, ql, _, _, _) = l.layers(q, l.cell(i, j, kk));
        water[q] > 0 && qw >= ql
    };
    let mostly_lava = hl > hw;
    if water[a] > 0 {
        // (water in a cell mostly of lava under more lava is a film inside the lava's body: not a face of the sea's)
        let film = if mostly_lava {
            k + 1 < nz && l.awake_at(i, j, k + 1).is_some_and(|q| water_body(q, k + 1) || l.lava[q] > 0)
        } else {
            k > 0 && l.awake_at(i, j, k - 1).is_some_and(|q| lava_body(q, k - 1))
        };
        if !film {
            v.push((a, a, h * h, hw + depth_above_w(l, water, i, j, k)));
        }
    }
    for (axis, side) in FACES {
        let mut c = [i as i64, j as i64, k as i64];
        c[axis] += side;
        if c[0] < 0 || c[1] < 0 || c[2] < 0 || c[0] >= nx as i64 || c[1] >= ny as i64 || c[2] >= nz as i64 {
            continue;
        }
        let (ci, cj, ck) = (c[0] as usize, c[1] as usize, c[2] as usize);
        let Some(b) = l.awake_at(ci, cj, ck) else { continue };
        if water[b] <= 0 {
            continue;
        }
        if axis == 2 && side > 0 && !(mostly_lava && water_body(b, ck)) {
            continue;
        }
        if axis == 2 && side < 0 && l.lava[b] > 0 {
            continue;
        }
        let (bw, bl, _, _, _) = l.layers(b, l.cell(ci, cj, ck));
        let area = if axis == 2 { h * h } else { h * (hl.min(bl + bw) - bl).max(0.0) };
        if area > 0.0 {
            let d = if axis == 2 && side > 0 { bw + depth_above_w(l, water, ci, cj, ck) } else { hw.max(bw) + depth_above_w(l, water, i, j, k) };
            v.push((a, b, area, d));
        }
    }
    v
}

pub(super) fn depth_above_w(l: &Liquids, water: &[i32], i: usize, j: usize, k: usize) -> f64 {
    let h = l.region.h;
    let mut d = 0.0;
    let mut kk = k + 1;
    while kk < l.region.n[2] && d < 50.0 {
        let Some(b) = l.at(i, j, kk) else { break };
        if l.solid[l.cell(i, j, kk)] != 0 || water[b] <= 0 {
            break;
        }
        d += f64::from(water[b]) / (1000.0 * l.amb.water_density * h * h);
        kk += 1;
    }
    d
}

/// The water's gauge pressure at the bottom of its layer in a cell (Pa), from the potentials of this sub-step.
pub(crate) fn water_gauge(l: &Liquids, a: usize, k: usize) -> f64 {
    let h = l.region.h;
    let (_, hl, open, _, _) = l.layers(a, 0);
    let z = k as f64 * h + (h - open) + hl;
    (l.amb.water_density * (f64::from(l.pot[a][0]) - l.amb.g * z)).max(0.0)
}

/// Steam made in a cell rises through the water over it, condensing into any that is cooler than its boil, and what
/// is left goes out into the air above the water. LIVE CYCLE v2: rock the lava made (fresh lava, hyaloclastite, pillows:
/// porous, `makeup::aquifer::set_lava_pores`) lets it through to the first cell over it that is not that rock; under any
/// other rock it is trapped and condenses back in the last water it passed. Every gram is booked by where it went
/// (`Ledger::made_g` = `boiled_g` + `recondensed_g` + `trapped_g`).
fn rise(l: &mut Liquids, b: Boil, inj: &mut gas::Inject) {
    let cw = l.amb.water_cp;
    let nz = l.region.n[2];
    let mut carry = b.g;
    l.ledger.made_g += carry;
    let lat = props::latent(b.t_sat);
    // the last cell holding water the steam rose through, and the next one up
    let mut k = b.k;
    let mut kk = b.k + 1;
    let mut through_rock = false;
    loop {
        while kk < nz && l.solid[l.cell(b.i, b.j, kk)] != 0 && l.made.contains_key(&l.cell(b.i, b.j, kk)) {
            kk += 1;
            through_rock = true;
        }
        let open_above = kk < nz && l.solid[l.cell(b.i, b.j, kk)] == 0;
        let water_above = open_above && l.at(b.i, b.j, kk).map(|s| l.water[s] > 0).unwrap_or(false);
        if !water_above {
            if open_above || kk >= nz {
                // out into the air
                let kz = kk.min(nz - 1);
                if let Some(g) = l.gas.cell_of_liquid(&l.region, b.i, b.j, kz) {
                    inj.vapour.push((g, carry * 1000, b.t_sat));
                    // LIVE CYCLE v3: the sea spray the steam lifts out of the last water it left (`Liquids::spray`); its salt stays in the
                    // water (judgment: the spray's salt is not carried)
                    if l.spray > 0.0 && !through_rock {
                        if let Some(s) = l.at(b.i, b.j, k) {
                            let want = carry as f64 * l.spray + l.spray_owed;
                            let sg = (want.floor() as i64).min(i64::from(l.water[s])).max(0);
                            // what the water had not to give is not owed on (judgment: the spray is the last water's, not a debt)
                            l.spray_owed = if sg as f64 == want.floor() { want - sg as f64 } else { 0.0 };
                            if sg > 0 {
                                l.water[s] -= sg as i32;
                                inj.mist.push((g, sg * 1000, f64::from(l.tw[s])));
                                l.ledger.spray_g += sg;
                            }
                        }
                    }
                    l.ledger.boiled_g += carry;
                    if through_rock {
                        l.ledger.vented_g += carry;
                    }
                    l.ledger.steam_out_j += carry as f64 / 1000.0 * (cw * b.t_sat + lat);
                    return;
                }
            }
            // trapped under rock: it condenses back in the last water it passed
            let s = l.at(b.i, b.j, k).expect("boiled from a kept cell");
            let m = f64::from(l.water[s]) / 1000.0;
            let add = carry as f64 / 1000.0;
            let t = (m * f64::from(l.tw[s]) + add * b.t_sat) / (m + add) + add * lat / ((m + add) * cw);
            l.water[s] += carry as i32;
            l.tw[s] = t;
            l.ledger.latent_j -= add * lat;
            l.ledger.trapped_g += carry;
            return;
        }
        let s = l.at(b.i, b.j, kk).unwrap();
        let m = f64::from(l.water[s]) / 1000.0;
        let tw = f64::from(l.tw[s]);
        // LIVE CYCLE v4 (`Liquids::flash`): the boil at the weight of the water over the cell (the flash's), not the pressed potentials'
        let t_sat_here = if l.flash { hydro_boil(l, s, b.i, b.j, kk) } else { props::t_sat(l.amb.p_pa + water_gauge(l, s, kk)) };
        let room = m * cw * (t_sat_here - tw);
        if room > 0.0 {
            let per_g = (lat + cw * (b.t_sat - t_sat_here).max(0.0)) / 1000.0;
            let take = ((room / per_g).floor() as i64).min(carry).max(0);
            if take > 0 {
                let add = take as f64 / 1000.0;
                let t = (m * tw + add * b.t_sat) / (m + add) + add * lat / ((m + add) * cw);
                l.water[s] += take as i32;
                l.tw[s] = t;
                l.ledger.latent_j -= add * lat;
                l.ledger.recondensed_g += take;
                carry -= take;
                let sl = s / BC;
                l.quiet[sl] = 0;
                if carry == 0 {
                    return;
                }
            }
        }
        k = kk;
        kk = k + 1;
    }
}

/// LIVE CYCLE v3 (`Liquids::boil_refill`): the room `g` grams of water boiled off a cell left is taken by the water standing over it, not by
/// the lava pressed under it. Water does not compress: the steam that leaves the bottom of a column of water lowers the column's surface, and
/// the water over the cell comes down into it. Before, the cell stood part empty until the next step's flow, and the lava under it, pressed
/// by the whole column's weight (`HEAD_STIFF_M`), rose into the room first (the face boiling's growth at half-metre cells,
/// `steam_at_the_lavas_face_does_not_hang_on_the_cell_size`). The grams come from the water over the cell, the cell just above first and on up
/// the column (the surface drops: the room moves up to it a cell at a time as the pressing would carry it), with their heat (mixed by mass)
/// and salt; nothing where no water stands over the cell (it is the surface). Taking them from the surface cell first was tried: 0.5 m then
/// made 1.34x the steam of 1 m (the boiling cell's warmed water is replaced by cold water from the top, raising the face's contact power);
/// taken from just above, 1.09x (`face_boiling_with_the_room_refilled_does_not_hang_on_the_cell_size`).
fn refill_from_surface(l: &mut Liquids, i: usize, j: usize, k: usize, g: i64) {
    let nz = l.region.n[2];
    if g <= 0 || k + 1 >= nz {
        return;
    }
    let Some(sb) = l.at(i, j, k) else { return };
    // a cell its clasts filled in this step (`granulate_out`, `rock_if_full`) is rock: no room is left to fill. (Before, the
    // water went into the rock; the lava beside it gave it heat through their contact that the water's side never took: the
    // 2 h run's heat book lost heat from 520 s on)
    if l.solid[l.cell(i, j, k)] != 0 {
        return;
    }
    // the column of water over the cell, up to its surface (rock or air ends it)
    let mut top = k;
    while top + 1 < nz && l.solid[l.cell(i, j, top + 1)] == 0 && l.at(i, j, top + 1).is_some_and(|s| l.water[s] > 0) {
        top += 1;
    }
    let mut want = g;
    let mut kk = k + 1;
    while want > 0 && kk > k && kk <= top {
        let s = l.at(i, j, kk).expect("kept");
        let have = i64::from(l.water[s]);
        let take = want.min(have);
        if take > 0 {
            let salt = super::salt_with(l.salt[s], have, take);
            let (m0, mt) = (f64::from(l.water[sb]), take as f64);
            l.tw[sb] = (m0 * l.tw[sb] + mt * l.tw[s]) / (m0 + mt);
            l.water[sb] += take as i32;
            l.water[s] -= take as i32;
            l.salt[sb] += salt;
            l.salt[s] -= salt;
            l.quiet[s / BC] = 0;
            want -= take;
        }
        kk += 1;
    }
    l.quiet[sb / BC] = 0;
}

/// LIVE CYCLE v2: a draw in [0, 1) from a cell and the clock (splitmix64): the same on every run and any number of threads.
fn unit_draw(a: usize, t: f64) -> f64 {
    let mut z = (a as u64).wrapping_mul(0x9E37_79B9_7F4A_7C15) ^ t.to_bits();
    z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
    z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
    z ^= z >> 31;
    (z >> 11) as f64 / (1u64 << 53) as f64
}

/// LIVE CYCLE v2: whether steam made in a cell's water can leave it (`rise`'s way up, read before the step's water moves): up
/// through the water over it and the rock the lava made to an open cell with air over the water, or out of the region's top.
pub(crate) fn vents(l: &Liquids, i: usize, j: usize, k: usize) -> bool {
    let nz = l.region.n[2];
    let mut kk = k + 1;
    loop {
        if kk >= nz {
            return true;
        }
        let idx = l.cell(i, j, kk);
        if l.solid[idx] != 0 {
            if l.made.contains_key(&idx) {
                kk += 1;
                continue;
            }
            return false;
        }
        match l.at(i, j, kk) {
            Some(b) if l.water[b] > 0 => kk += 1,
            _ => return l.gas.cell_of_liquid(&l.region, i, j, kk).is_some(),
        }
    }
}

/// WIRE v2: steam the ground's pores give at an open cell (`Liquids::give_vapour`) rises as `rise` lets the liquid's own: into the water of the cell
/// and over it, condensing into any cooler than its boil, and what is left goes into the air over the water (`pending_vapour`, at the next step);
/// trapped under rock with no air, it condenses in the last cell. Books only the condensed part (`ground_steam_condensed_g`, `ground_steam_j`); the
/// caller books the whole as the ground's.
pub(super) fn ground_steam(l: &mut Liquids, i: usize, j: usize, k0: usize, g: i64, t_sat: f64) {
    let cw = l.amb.water_cp;
    let lat = props::latent(t_sat);
    let nz = l.region.n[2];
    let mut carry = g;
    let mut k = k0;
    let condense = |l: &mut Liquids, s: usize, take: i64| {
        let m = f64::from(l.water[s]) / 1000.0;
        let add = take as f64 / 1000.0;
        l.tw[s] = ((m * f64::from(l.tw[s]) + add * t_sat) / (m + add) + add * lat / ((m + add) * cw)) as _;
        l.water[s] += take as i32;
        l.ledger.ground_steam_condensed_g += take;
        l.ledger.ground_steam_j += add * (cw * t_sat + lat);
        l.quiet[s / BC] = 0;
        l.busy[s / BC] = true;
        l.asleep[s / BC] = false;
    };
    loop {
        if let Some(s) = l.at(i, j, k)
            && l.water[s] > 0
        {
            let m = f64::from(l.water[s]) / 1000.0;
            let tw = f64::from(l.tw[s]);
            // LIVE CYCLE v4 (`Liquids::flash`): the boil under the water standing over the cell, as the flash reads it (the stiff water's gauge
            // can stand far over it in a film: the pores' steam condensed into films over the lava left them up to 24 K over their boil at a
            // tick's end at 1 m, after the liquid's step had left none)
            let t_sat_here = if l.flash { hydro_boil(l, s, i, j, k) } else { props::t_sat(l.amb.p_pa + water_gauge(l, s, k)) };
            let room = m * cw * (t_sat_here - tw);
            if room > 0.0 {
                let per_g = (lat + cw * (t_sat - t_sat_here).max(0.0)) / 1000.0;
                let take = ((room / per_g).floor() as i64).min(carry).max(0);
                if take > 0 {
                    condense(l, s, take);
                    carry -= take;
                    if carry == 0 {
                        return;
                    }
                }
            }
        }
        let kk = k + 1;
        let open_above = kk < nz && l.solid[l.cell(i, j, kk)] == 0;
        let water_above = open_above && l.at(i, j, kk).map(|s| l.water[s] > 0).unwrap_or(false);
        if water_above {
            k = kk;
            continue;
        }
        let water_here = l.at(i, j, k).map(|s| l.water[s] > 0).unwrap_or(false);
        // out into the air: over the water (the cell itself where it holds none)
        let kz = if water_here { kk } else { k };
        if (open_above || !water_here)
            && kz < nz
            && let Some(gc) = l.gas.cell_of_liquid(&l.region, i, j, kz)
        {
            l.pending_vapour.push((gc, carry * 1000, t_sat));
            return;
        }
        // trapped under rock in water: it condenses where it is
        let s = l.slot_for(i, j, k);
        condense(l, s, carry);
        return;
    }
}

/// Lava that can no longer flow sets where it lies: its grams join the cell's set floor; a cell wholly set becomes rock of
/// the kind it set as. LIVE CYCLE v2: water the set lava closed round is pushed out first, into the open cell over it, else
/// one beside it, else the one under it (`push_water_out`, booked `Ledger::set_displaced_g`); a full set cell with water
/// and no open cell round it stays open (`set_stuck`). (Before, a full set cell holding water stayed open with no room, and
/// `potentials` read it as exactly full: it took every gram pushed at it and never pushed back.)
fn set_lava(l: &mut Liquids, i: usize, j: usize, k: usize, set: Set) {
    let Some(s) = l.at(i, j, k) else { return };
    let g = l.lava[s];
    if g <= 0 {
        return;
    }
    l.ledger.lava_set_j += f64::from(g) / 1000.0 * props::lava_enthalpy(f64::from(l.tl[s]), f64::from(l.xl[s]));
    l.lava[s] = 0;
    l.frozen[s] += g;
    l.froze_as[s] = set.code();
    l.frozen_any[s / BC] = true;
    l.quiet[s / BC] = 0;
    rock_if_full(l, i, j, k, set);
}

/// A cell its set floor fills becomes rock (`set_lava`): its water pushed out first (else it stays open, `set_stuck`). LIVE CYCLE v3: where
/// clasts the contact broke off (`granulate`) are at least half its set grams, the rock is hyaloclastite; their grams are booked
/// `Ledger::gran_rock_g`.
fn rock_if_full(l: &mut Liquids, i: usize, j: usize, k: usize, set: Set) {
    let Some(s) = l.at(i, j, k) else { return };
    let h = l.region.h;
    let vf = l.floor_m3(s);
    if vf >= h * h * h * (1.0 - 1.0e-3) {
        if l.water[s] > 0 && !push_water_out(l, i, j, k) {
            l.ledger.set_stuck += 1;
            return;
        }
        let s = l.at(i, j, k).expect("kept");
        let idx = l.cell(i, j, k);
        // LIVE CYCLE v3 (`granulate`): a floor of clasts can fill its cell while lava is still liquid in it; that lava sets with them
        // (booked as `set_lava` books it). Before, the cell was made rock round it: the heat pass skips rock, so its lava never
        // cooled, but the water beside it still drew heat from it through their contact (heat from nothing: the 2 h run's residual
        // from 540 s on, 171 kg of liquid lava in rock cells by 720 s)
        if l.granulate && l.lava[s] > 0 {
            l.ledger.lava_set_j += f64::from(l.lava[s]) / 1000.0 * props::lava_enthalpy(l.tl[s], f64::from(l.xl[s]));
            l.frozen[s] += l.lava[s];
            l.lava[s] = 0;
        }
        let set = if l.granulate && 2 * i64::from(l.gran[s]) >= i64::from(l.frozen[s]) { Set::Hyaloclastite } else { set };
        l.solid[idx] = super::voxel::rock_mat(set.rock());
        l.made.insert(idx, set);
        l.ledger.lava_rock_g += i64::from(l.frozen[s]);
        l.ledger.gran_rock_g += i64::from(l.gran[s]);
        l.gran[s] = 0;
        l.frozen[s] = 0;
        l.fw[s] = [0.0; 3];
        l.fl[s] = [0.0; 3];
    }
}

/// LIVE CYCLE v4: `rock_if_full` for the liquid's own callers (a cell its clasts may have filled).
pub(crate) fn rock_if_full_pub(l: &mut Liquids, i: usize, j: usize, k: usize) {
    rock_if_full(l, i, j, k, Set::Hyaloclastite);
}

/// LIVE CYCLE v3: `g` grams the contact broke off a cell's lava (field index `a`) leave it for its set floor as clasts (`gran`), each at
/// the glass's enthalpy (`props::lava_enthalpy` at `Melt::tg_k`, booked `lava_set_j`); the lava left keeps the rest of the cell's enthalpy
/// after the pass (`h1` J/kg over all of it), so the heat book is exact. A cell its floor then fills becomes rock (`rock_if_full`).
fn granulate_out(l: &mut Liquids, a: usize, g: i32, h1: f64) {
    let gl = l.lava[a];
    let g = g.min(gl);
    if g <= 0 {
        return;
    }
    let x = f64::from(l.xl[a]);
    let m = f64::from(gl) / 1000.0;
    let mut g = g;
    let mg = f64::from(g) / 1000.0;
    // LIVE CYCLE v3 (`Liquids::heat_bounds`): a rest of a few grams after a near-whole quench can be left an enthalpy its
    // temperature's bounds (`props::lava_temperature`: 150-4000 K) cannot hold (the clasts' share of the crystals' change over the
    // pass and the paths to the air and the rock are on those few grams); then all of it breaks off, with all it held
    let mut rest_t = None;
    if g < gl {
        let hg = props::lava_enthalpy(l.melt.tg_k, x);
        let h_rest = (m * h1 - mg * hg) / (m - mg);
        let t = if l.heat_bounds { props::lava_temperature_stored(h_rest, x, l.tl[a]).0 } else { props::lava_temperature(h_rest, x, l.tl[a]) };
        let kept = props::lava_enthalpy(t, x) - h_rest;
        if let Some(p) = l.heat_probe.as_mut() {
            p.extra[3] += (m - mg) * kept;
        }
        if l.heat_bounds && kept.abs() > 1.0 {
            g = gl;
        } else {
            rest_t = Some((t, hg));
        }
    }
    match rest_t {
        None => {
            // all of it: what it held goes with it
            l.ledger.lava_set_j += m * h1;
        }
        Some((t, hg)) => {
            l.ledger.lava_set_j += mg * hg;
            l.tl[a] = t;
        }
    }
    l.lava[a] -= g;
    l.ledger.granulated_g += i64::from(g);
    let [i, j, k] = l.coords_of(a);
    // LIVE CYCLE v4 (`Liquids::clast_repose`): the clasts avalanche down the front to where the pile stands at its repose
    let (d, [di, dj, dk]) = match l.clast_repose {
        Some(tr) => {
            let c = route_clasts(l, i, j, k, tr);
            (l.slot_for(c[0], c[1], c[2]), c)
        }
        None => (a, [i, j, k]),
    };
    l.ledger.clast_break_g[l.region.depth_band(k)] += i64::from(g);
    l.ledger.clast_land_g[l.region.depth_band(dk)] += i64::from(g);
    l.ledger.clast_run_gcells += i64::from(g) * ((di as i64 - i as i64).abs() + (dj as i64 - j as i64).abs());
    if l.frozen[d] == 0 {
        l.froze_as[d] = Set::Hyaloclastite.code();
    }
    l.frozen[d] += g;
    l.gran[d] += g;
    l.frozen_any[d / BC] = true;
    l.quiet[d / BC] = 0;
    l.quiet[a / BC] = 0;
    rock_if_full(l, di, dj, dk, Set::Hyaloclastite);
}

/// LIVE CYCLE v8: a share `frac` (0..1) of a cell's set floor falls: its clasts (`gran`) and, with `take_coh`, its coherent grams too (a bench's sheet
/// that failed: the sheet shatters into clasts). The grams leave the cell and come to rest as clasts where the pile's repose puts them (`route_clasts`,
/// as `granulate_out`'s do), and a cell they fill becomes hyaloclastite (`rock_if_full`). No gram leaves the liquid's books (`frozen` and `lava_rock_g`
/// hold them either way); the coherent grams that shattered are clasts now, so they are booked as broken off (`Ledger::granulated_g`, the clasts' book
/// `granulated_now_g`). Returns (grams moved, of them coherent before).
pub(crate) fn floor_fall(l: &mut Liquids, i: usize, j: usize, k: usize, take_coh: bool, frac: f64) -> Option<(i64, i64)> {
    let a = l.at(i, j, k)?;
    let fz = i64::from(l.frozen[a]);
    let gr = i64::from(l.gran[a]);
    if fz <= 0 || frac <= 0.0 {
        return None;
    }
    let frac = frac.min(1.0);
    let g_coh = if take_coh { ((fz - gr) as f64 * frac).round() as i64 } else { 0 };
    let g_gr = (gr as f64 * frac).round() as i64;
    let g = g_coh + g_gr;
    if g <= 0 {
        return None;
    }
    l.frozen[a] -= g as i32;
    l.gran[a] -= g_gr as i32;
    l.ledger.granulated_g += g_coh;
    l.ledger.clast_break_g[l.region.depth_band(k)] += g_coh;
    let (d, [di, dj, dk]) = match l.clast_repose {
        Some(tr) => {
            let c = route_clasts(l, i, j, k, tr);
            (l.slot_for(c[0], c[1], c[2]), c)
        }
        None => (a, [i, j, k]),
    };
    l.ledger.clast_land_g[l.region.depth_band(dk)] += g_coh;
    l.ledger.clast_run_gcells += g * ((di as i64 - i as i64).abs() + (dj as i64 - j as i64).abs());
    if l.frozen[d] == 0 {
        l.froze_as[d] = Set::Hyaloclastite.code();
    }
    l.frozen[d] += g as i32;
    l.gran[d] += g as i32;
    l.frozen_any[d / BC] = true;
    l.quiet[d / BC] = 0;
    l.quiet[a / BC] = 0;
    rock_if_full(l, di, dj, dk, Set::Hyaloclastite);
    Some((g, g_coh))
}

/// LIVE CYCLE v4: where clasts broken in cell (i, j, k) come to rest. Taylor-West, Balmforth & Hogg 2024 (cycle2-littoral.md 3): "the resulting
/// granular material rapidly avalanches to rest down the submarine slope over a timescale that is significantly faster than that of the
/// relatively slow viscous lava flow, producing a platform at a fixed angle of repose". So at once: they settle through the water of their
/// column to its pile (the first cell down with a floor, lava, or rock under it), then step to the neighbouring column whose pile stands
/// lowest under theirs while that drop is more than `h tan(repose)` (`tan_r`), and settle again; they stay where no neighbour is that far down.
/// A pile's top is its cell's floor (`floor_m3`, the clasts at their packing). Ties go to the first face in `FACES` order (the same on any run).
pub(crate) fn route_clasts(l: &Liquids, i: usize, j: usize, k: usize, tan_r: f64) -> [usize; 3] {
    let h = l.region.h;
    let [nx, ny, _] = l.region.n;
    // settle down a column from level k: the cell the clasts lie in, and their pile's top (m over the region's floor)
    let settle = |ci: usize, cj: usize, ck: usize| -> Option<(usize, f64)> {
        if l.solid[l.cell(ci, cj, ck)] != 0 {
            return None;
        }
        let mut kk = ck;
        loop {
            let s = l.at(ci, cj, kk);
            let floor = s.map_or(0.0, |s| l.floor_m3(s));
            let lava = s.is_some_and(|s| l.lava[s] > 0);
            if floor > 0.0 || lava || kk == 0 || l.solid[l.cell(ci, cj, kk - 1)] != 0 {
                return Some((kk, kk as f64 * h + (floor / (h * h)).min(h)));
            }
            kk -= 1;
        }
    };
    let Some((mut kk, mut z)) = settle(i, j, k) else { return [i, j, k] };
    let (mut ci, mut cj) = (i, j);
    for _ in 0..512 {
        let mut best: Option<(usize, usize, usize, f64)> = None;
        for (axis, side) in FACES.iter().take(4) {
            let mut c = [ci as i64, cj as i64];
            c[*axis] += side;
            if c[0] < 0 || c[1] < 0 || c[0] >= nx as i64 || c[1] >= ny as i64 {
                continue;
            }
            let (ni, nj) = (c[0] as usize, c[1] as usize);
            if let Some((nk, nz_)) = settle(ni, nj, kk) {
                let drop = z - nz_;
                if drop > h * tan_r && best.is_none_or(|b| drop > b.3) {
                    best = Some((ni, nj, nk, drop));
                }
            }
        }
        let Some((ni, nj, nk, drop)) = best else { break };
        ci = ni;
        cj = nj;
        kk = nk;
        z -= drop;
    }
    [ci, cj, kk]
}

/// LIVE CYCLE v2: the water (and its salt) of a cell its set lava has filled, moved whole into the first open cell round it:
/// over it, then beside it (+x, -x, +y, -y), then under it; its heat mixed by mass, as `add` mixes it. False where none is
/// open (or none has room in its grams).
pub(crate) fn push_water_out(l: &mut Liquids, i: usize, j: usize, k: usize) -> bool {
    let n = l.region.n;
    for (axis, side) in [(2usize, 1i64), (0, 1), (0, -1), (1, 1), (1, -1), (2, -1)] {
        let mut c = [i as i64, j as i64, k as i64];
        c[axis] += side;
        if c.iter().zip(n.iter()).any(|(&x, &nn)| x < 0 || x >= nn as i64) {
            continue;
        }
        let (ci, cj, ck) = (c[0] as usize, c[1] as usize, c[2] as usize);
        if l.solid[l.cell(ci, cj, ck)] != 0 {
            continue;
        }
        let t = l.slot_for(ci, cj, ck);
        let s = l.at(i, j, k).expect("kept");
        let g = i64::from(l.water[s]);
        if i64::from(l.water[t].max(l.lava[t])) + g > i64::from(i32::MAX) {
            continue;
        }
        let (m0, gf) = (f64::from(l.water[t]), g as f64);
        l.tw[t] = (m0 * l.tw[t] + gf * l.tw[s]) / (m0 + gf);
        let keep = (m0 / (m0 + gf)) as f32;
        l.jet[t] = l.jet[t].map(|v| v * keep);
        l.water[t] += g as i32;
        l.salt[t] += l.salt[s];
        l.water[s] = 0;
        l.salt[s] = 0;
        l.ledger.set_displaced_g += g;
        l.need_tend = true;
        return true;
    }
    false
}

/// LIVE CYCLE v4 (`Liquids::flash`): water hotter than its boil at the weight of the water over it boils (flashes) to its boil, wherever it is
/// and whatever brought it there. Before, water boiled only where the lava's contact heated it in the same sub-step (`step`), at a boil read
/// off the pressed potentials (`water_gauge`: a cell's water pressed past its room by a set floor carries `HEAD_STIFF_M`'s stiffness as
/// pressure, a boil of 190 C in the 2 h run's surface cells); water carried up by the flow or pushed out of a set cell into shallower water, and
/// whole-gram films inside the lava's body (their faces are not the sea's, `lw_pairs`), kept their heat over the boil: 1 g cells at 674 C, 1 kg
/// and more at 121-190 C in every run. Here the boil is IAPWS's at the air's pressure plus the hydrostatic weight of the water standing over the
/// cell (`depth_above_w`) and half its own layer. The grams are whole: the steam is the excess heat over the latent heat, floored; the fraction
/// of a gram's latent heat left is carried in `Liquids::flash_owed_j` (the water at its boil, the fraction owed to the next flash: at most a
/// gram's latent heat, booked as the water's). Only water whose steam has a way out (`vents`) flashes; sealed water stays for the littoral
/// bursts (`Liquids::littoral_bursts`). The steam rises as any boiling's (`rise`), logged and booked by path.
pub(super) fn flash(l: &mut Liquids, awake: &[usize], inj: &mut gas::Inject) {
    let cw = l.amb.water_cp;
    let t_floor = props::t_sat(l.amb.p_pa);
    let mut boils: Vec<(usize, Boil)> = Vec::new();
    for &s0 in awake {
        let (lo, hi) = l.live_cells(s0);
        // top down: a cell's boil is read under the water left over it once the cells over it have flashed
        for k in (lo[2]..hi[2]).rev() {
            for j in lo[1]..hi[1] {
                for i in lo[0]..hi[0] {
                    let a = s0 * BC + cell_local(i, j, k);
                    if l.water[a] <= 0 || l.tw[a] <= t_floor {
                        continue;
                    }
                    if l.solid[l.cell(i, j, k)] != 0 {
                        continue;
                    }
                    let t_sat = hydro_boil(l, a, i, j, k);
                    if l.tw[a] <= t_sat || !vents(l, i, j, k) {
                        continue;
                    }
                    let m = f64::from(l.water[a]) / 1000.0;
                    let lat = props::latent(t_sat);
                    let e = m * cw * (l.tw[a] - t_sat) + l.flash_owed_j;
                    let mut g = ((e / lat * 1000.0).floor() as i64).min(i64::from(l.water[a]));
                    if g >= i64::from(l.water[a]) {
                        // all of it: what is over a whole cell's latent heat stays owed (a cell cannot boil more than it holds)
                        g = i64::from(l.water[a]);
                    }
                    let left = e - g as f64 / 1000.0 * lat;
                    l.flash_owed_j = left.max(0.0);
                    l.ledger.flashed_g += g;
                    l.ledger.latent_j += g as f64 / 1000.0 * lat;
                    l.water[a] -= g as i32;
                    l.tw[a] = t_sat;
                    if g > 0 {
                        boils.push((a, Boil { i, j, k, g, t_sat }));
                    }
                }
            }
        }
    }
    for (a, b) in boils {
        if l.salt[a] > 0 {
            l.precipitate(a);
        }
        if l.boil_log.is_some() {
            let dry = l.water[a] == 0;
            if let Some(log) = l.boil_log.as_mut() {
                log.push(super::Boiled { cell: [b.i, b.j, b.k], g: b.g, dry });
            }
        }
        l.quiet[a / BC] = 0;
        rise(l, b, inj);
    }
}

/// `Liquids::superheat`.
pub(super) fn superheat(l: &Liquids) -> (f64, i64, usize) {
    let [nx, ny, nz] = l.region.n;
    let (mut most, mut g, mut n) = (0.0f64, 0i64, 0usize);
    for k in 0..nz {
        for j in 0..ny {
            for i in 0..nx {
                let Some(a) = l.at(i, j, k) else { continue };
                if l.water[a] <= 0 || l.solid[l.cell(i, j, k)] != 0 {
                    continue;
                }
                let t_sat = hydro_boil(l, a, i, j, k);
                if l.tw[a] > t_sat && vents(l, i, j, k) {
                    most = most.max(l.tw[a] - t_sat);
                    g += i64::from(l.water[a]);
                    n += 1;
                }
            }
        }
    }
    (most, g, n)
}

/// LIVE CYCLE v4: water's boil in cell (i, j, k) (slot `a`) at the air's pressure and the weight of the water standing over it and half its own layer
/// (`flash`'s boil).
pub(super) fn hydro_boil(l: &Liquids, a: usize, i: usize, j: usize, k: usize) -> f64 {
    let (hw, _, _, _, _) = l.layers(a, 0);
    let d = depth_above_w(l, &l.water, i, j, k) + 0.5 * hw.min(l.region.h);
    props::t_sat(l.amb.p_pa + l.amb.water_density * l.amb.g * d)
}

/// LIVE CYCLE v5 (the time skip, `Cycle::skip_set_lava`): every cell's liquid lava sets where it lies, as crystalline rock (`set_lava`: its enthalpy
/// booked `lava_set_j`, its grams moved to the set floor, a full cell made rock). The grams set are returned. Ponded lava left to cool for days sets
/// through (Hon et al. 1994: the crust grows as the square root of time; a flow of up to 4 m was still inflating after 350 h, source notes: cycle3-inflation.md).
pub(crate) fn set_all_lava(l: &mut Liquids) -> i64 {
    let [nx, ny, nz] = l.region.n;
    let mut total = 0i64;
    for k in 0..nz {
        for j in 0..ny {
            for i in 0..nx {
                if let Some(s) = l.at(i, j, k) {
                    total += i64::from(l.lava[s].max(0));
                }
                set_lava(l, i, j, k, Set::Crystalline);
            }
        }
    }
    total
}
