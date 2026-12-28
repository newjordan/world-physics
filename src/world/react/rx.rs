//! The reactions, each on one rock voxel and the water (or air) it touches, each moving whole moles.
//!
//! 1. PALAGONITE: glass under water converts to gel palagonite by `chem::quench::palagonitize_in` (Gislason & Oelkers'
//!    basaltic-glass rate with Aradottir's near-equilibrium factor, Prause's exchange table), the water's pH and its
//!    gibbsite-saturated Al3+ as `quench` takes them. The rate is first order in the fresh glass; play steps are far
//!    shorter than a mole's worth, so the integral of the rate constant is carried (`Carry`) and the law is applied when it
//!    has converted a whole mole of silicon (the same first-order law over the summed time: exact for it).
//! 2. CARBONATE: calcite and aragonite against fresh water by the PWP rate (`chem::rate::pwp_forward`, `pwp_backward`,
//!    `pwp_k4_eq25`: the net rate is nought at saturation), the water's carbonate system from its own DIC and alkalinity
//!    (`chem::speleo::p_co2_of_dic`, `chem::weather::speciate`, Davies activities). Dissolution takes CO2(aq) and water
//!    (`chem::karst::move_calcite`, `reaction.rs`'s aragonite entry); precipitation lays calcite or aragonite by the
//!    water's Mg/Ca (`chem::speleo::aragonite_share`). A step never moves past saturation (the moles that bring the water's
//!    Ca to `speleo::ca_equilibrium` bound it), so a fast-forward step cannot overshoot.
//! 3. DEGASSING: a body's CO2 goes to (or comes from) the air over it at the gas-transfer velocity of still water (Cole &
//!    Caraco 1998, k600 = 2.07 + 0.215 U10^1.7 cm/h), against the air's own CO2 (`air.rs`).
//! 4. EVAPORITES: a body open to unsaturated air dries at the Engineering ToolBox's empirical rate (Theta = 25 + 19 v
//!    kg/m2/h times the humidity-ratio difference; the humidity ratio of this world's nitrogen air at its pressure,
//!    Murphy & Koop's saturation pressure, `atmos::thermo`), and `chem::brine::evaporate_salts_gas` lays the salts the
//!    Pitzer model saturates (calcite, then gypsum, then halite and the bitterns), closed to the gas (its CO2 goes by the
//!    transfer law of 3, not by equilibrium).
//! 5. SERPENTINE: olivine under warm water: forsterite to chrysotile and brucite, fayalite to magnetite and H2
//!    (balanced here: `R1`, `R2`, `R2A`), at the rate of McCollom et al.'s olivine experiments (shrinking core fitted to
//!    their 200 and 230 C runs) and their H2 per gram reacted; only where ds62 says serpentine and brucite are stable
//!    against forsterite and water (`chem::thermo::delta_g`).
//! 6. PYRITE: oxidation by dissolved O2 at Williamson & Rimstidt's rate (dFeS2/dt = 10^-8.19 mDO^0.5 mH+^-0.11
//!    mol/m2/s), the dissolved O2 by Henry's law (NIST) from the air's O2. This world's air holds none (`air.rs`), so the
//!    rate is nought: computed, not ruled out.

use super::book::{m_h2o, WaterBook};
use super::{Body, Ledger, Rock};
use crate::world::atmos::thermo::{e_liq_exact, EPS};
use crate::world::chem::brine::{self, TABLE_SALTS};
use crate::world::chem::karst::move_calcite;
use crate::world::chem::phase::{molar_mass, Phase};
use crate::world::chem::quench::{self, Fluid as GFluid};
use crate::world::chem::rate::{pwp_backward, pwp_forward, pwp_k4_eq25, GlassSolutes};
use crate::world::chem::reaction::{apply, by_name};
use crate::world::chem::speleo::{aragonite_share, ca_equilibrium, p_co2_of_dic, Ions};
use crate::world::chem::thermo;
use crate::world::chem::weather::{dh_a, log_gamma_davies, log_gamma_neutral, log_ksp_aragonite, log_ksp_calcite, pk2, speciate};
use crate::world::matter::{El, N_EL};

fn idx(e: El) -> usize {
    e as usize
}

/// What a body's water is this step: worked out once and shared by every voxel it touches.
#[derive(Clone, Copy, Debug)]
pub struct WaterView {
    pub water_kg: f64,
    pub t_k: f64,
    /// Activity pH.
    pub ph: f64,
    /// A fresh water (chloride under 0.1 mol/kg: Davies activities hold; judgment): the carbonate law runs only in one.
    pub fresh: bool,
    pub ions: Ions,
    pub dic: f64,
    /// Its own CO2 pressure, atm (fresh water: from its DIC and alkalinity).
    pub p_co2_atm: f64,
    pub i: f64,
    pub glass: Option<(GFluid, Option<GlassSolutes>)>,
    /// The glass's log Q/K in this water at its own temperature (`quench::glass_log_q_over_k`), and the PWP net rates of
    /// calcite and aragonite with their saturation Ca (`pwp_net`): worked out once per body and step.
    pub glass_lq: Option<f64>,
    pub pwp: [Option<(f64, f64)>; 2],
}

impl WaterView {
    pub fn of(b: &Body) -> WaterView {
        let t_k = b.t_k;
        let water_mol = b.book.water_mol();
        let water_kg = water_mol as f64 * m_h2o() / 1000.0;
        let m = |e: El| if water_kg > 0.0 { b.book.el[idx(e)] as f64 / water_kg } else { 0.0 };
        let ions = Ions { ca: m(El::Ca), mg: m(El::Mg), na: m(El::Na), k: m(El::K), so4: m(El::S), cl: m(El::Cl), fe: m(El::Fe), mn: 0.0, si: m(El::Si), sr: 0.0, ba: 0.0 };
        let dic = m(El::C);
        let fresh = ions.cl < 0.1;
        let i_ions = 0.5 * (4.0 * (ions.ca + ions.mg + ions.fe + ions.so4) + ions.na + ions.k + ions.cl);
        let (ph, p_co2_atm, i) = if water_kg <= 0.0 {
            (7.0, 0.0, 0.0)
        } else if fresh && dic > 0.0 {
            let p = p_co2_of_dic(t_k, &ions, dic);
            let alk = ions.alk();
            let r0 = speciate(t_k, p, alk, None);
            let i = i_ions + 0.5 * (r0.hco3 + 4.0 * r0.co3 + r0.h + r0.oh);
            let r = speciate(t_k, p, alk, Some(i));
            (r.ph, p, i)
        } else {
            // a salt water: the Pitzer speciation of its own brine (`chem::brine`, 25 C: its judgment)
            let (brine, w, _) = b.book.split();
            let s = brine::speciation(&brine, w);
            (s.ph(), 0.0, s.ionic)
        };
        let glass = if water_kg > 0.0 && (273.15..=573.15).contains(&t_k) {
            let f = GFluid::at_gibbsite_saturation(ph, t_k);
            Some((f, quench::sea_glass_solutes(&b.book.el, ph, t_k)))
        } else {
            None
        };
        let glass_lq = glass.and_then(|(f, s)| s.and_then(|s| quench::glass_log_q_over_k(t_k, &f, &s)));
        WaterView { water_kg, t_k, ph, fresh, ions, dic, p_co2_atm, i, glass, glass_lq, pwp: [None, None] }
    }

    /// The same with its PWP rates worked out (a body that touches calcite or aragonite).
    pub fn with_pwp(mut self) -> WaterView {
        self.pwp = [pwp_net(&self, false), pwp_net(&self, true)];
        self
    }
}

// ───────────────────────── 1. palagonite ─────────────────────────

/// Gel palagonite from a voxel's fresh glass under a body's water. Returns whether the book moved.
pub fn palagonite(rock: &mut Rock, body: &mut Body, v: &WaterView, t_k: f64, dt_s: f64, led: &mut Ledger) -> bool {
    let Some((fluid, solutes)) = v.glass else { return false };
    let Some(glass) = rock.book.layer.glass else { return false };
    let Ok(fresh) = rock.rind.fresh(&rock.book.layer) else { return false };
    let si = fresh.el[idx(El::Si)];
    if si <= 0 || glass.el[idx(El::Si)] <= 0 {
        return false;
    }
    let lq = if (t_k - v.t_k).abs() < 0.5 { v.glass_lq } else { solutes.and_then(|s| quench::glass_log_q_over_k(t_k, &fluid, &s)) };
    let Some(vel) = quench::front_m_per_s_at(&fresh, t_k, &fluid, lq) else { return false };
    let grain_m = libm::exp2(f64::from(rock.book.layer.grain_log2_um)) * 1.0e-6;
    let k = 6.0 * vel / grain_m;
    let kt = rock.carry.glass_kt + k * dt_s;
    // the first-order law over the summed k t: whole moles of Si once one has converted
    if -libm::expm1(-kt) * (si as f64) < 1.0 || k <= 0.0 {
        rock.carry.glass_kt = kt;
        return false;
    }
    let years = kt / k / super::YEAR_S;
    rock.carry.glass_kt = 0.0;
    let mut sea = body.book.el;
    let before = sea;
    let r = quench::palagonitize_in(&mut rock.book.layer, &mut rock.rind, &mut sea, t_k, years, &fluid, solutes.as_ref());
    match r {
        Ok(x) => {
            give_take(body, &before, &sea, led);
            led.glass_si_mol += i128::from(x.converted.el[idx(El::Si)]);
            x.converted.el[idx(El::Si)] > 0
        }
        Err(_) => false,
    }
}

/// A body's book moves from `before` to `after`: a reservoir keeps its own and books the difference in `sea_in`.
fn give_take(body: &mut Body, before: &[i64; N_EL], after: &[i64; N_EL], led: &mut Ledger) {
    if body.reservoir {
        for i in 0..N_EL {
            // what the rock took from the sea (positive: the sea gave)
            led.sea_in[i] += i128::from(before[i] - after[i]);
        }
    } else {
        body.book.el = *after;
    }
}

// ───────────────────────── 2. carbonate ─────────────────────────

/// The PWP net rate (mol/m2/s, positive dissolving) of calcite (`arag` false) or aragonite in a fresh water, and the Ca
/// molality at which the water is saturated with it.
pub fn pwp_net(v: &WaterView, arag: bool) -> Option<(f64, f64)> {
    if !v.fresh || v.water_kg <= 0.0 || v.dic <= 0.0 {
        return None;
    }
    let t = v.t_k;
    let p = v.p_co2_atm;
    let a = dh_a(t);
    let g1 = libm::exp10(log_gamma_davies(1.0, v.i, a));
    let g2 = libm::exp10(log_gamma_davies(2.0, v.i, a));
    let g0 = libm::exp10(log_gamma_neutral(v.i));
    let r = speciate(t, p, v.ions.alk(), Some(v.i));
    let a_h = libm::exp10(-r.ph);
    let a_h2co3 = r.co2_aq * g0;
    // the saturation state at the same CO2 pressure: its H+ (PWP eq. 25's a_H+(s))
    let ca_eq = ca_equilibrium(t, p, &v.ions, arag);
    let mut sat = v.ions;
    sat.ca = ca_eq;
    let rs = speciate(t, p, sat.alk(), Some(v.i));
    let a_h_sat = libm::exp10(-rs.ph);
    let ksp = libm::exp10(if arag { log_ksp_aragonite(t) } else { log_ksp_calcite(t) });
    let k2 = libm::exp10(-pk2(t));
    let k4 = pwp_k4_eq25(t, k2, ksp, a_h_sat, a_h2co3, 1.0);
    let net = pwp_forward(t, a_h, a_h2co3, 1.0) - pwp_backward(k4, v.ions.ca * g2, r.hco3 * g1);
    Some((net, ca_closed_saturation(v, arag)))
}

/// The Ca (mol/kg) at which the water, closed, is saturated after dissolving (or laying) the carbonate that brings it there:
/// each mole adds (or takes) one Ca and one C, so its CO2 pressure falls as it dissolves (`p_co2_of_dic` of the new DIC and
/// alkalinity). Bisection on the moles per kg (Omega rises with them).
pub fn ca_closed_saturation(v: &WaterView, arag: bool) -> f64 {
    let omega = |n: f64| {
        let mut w = v.ions;
        w.ca = v.ions.ca + n;
        let dic = v.dic + n;
        if w.ca <= 0.0 || dic <= 0.0 {
            return 0.0;
        }
        let p = p_co2_of_dic(v.t_k, &w, dic);
        crate::world::chem::speleo::omega_carbonate(v.t_k, p, &w, arag)
    };
    let (mut lo, mut hi) = (-v.ions.ca.min(v.dic), 0.1f64);
    if omega(hi) < 1.0 {
        return v.ions.ca + hi;
    }
    for _ in 0..32 {
        let mid = 0.5 * (lo + hi);
        if omega(mid) < 1.0 {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    v.ions.ca + 0.5 * (lo + hi)
}

/// Calcite and aragonite against a fresh body's water through `area_m2` over `dt_s`.
pub fn carbonate(rock: &mut Rock, body: &mut Body, v: &WaterView, _t_k: f64, area_m2: f64, dt_s: f64, led: &mut Ledger) -> bool {
    if body.reservoir || !v.fresh {
        return false;
    }
    let (cal, ara) = (rock.book.layer.mol_of(Phase::Calcite), rock.book.layer.mol_of(Phase::Aragonite));
    // which mineral the wall offers: dissolving, the one it holds most of; laying, the polymorph the water lays
    let arag_wall = ara > cal;
    let Some((net, ca_eq)) = v.pwp[usize::from(arag_wall)] else { return false };
    let room = (ca_eq - v.ions.ca) * v.water_kg; // moles to saturation (positive: may dissolve)
    let want = net * area_m2 * dt_s + rock.carry.carbonate;
    let want = if want > 0.0 { want.min(room.max(0.0)) } else { want.max(room.min(0.0)) };
    let n = want.trunc() as i64;
    rock.carry.carbonate = want - n as f64;
    if n == 0 {
        return false;
    }
    let mut water = body.book.el;
    let moved = if n > 0 {
        // dissolve from the wall's own carbonate
        let have = if arag_wall { ara } else { cal };
        let n = n.min(have).min(water[idx(El::C)]);
        if n <= 0 {
            rock.carry.carbonate = 0.0;
            return false;
        }
        let ok = if arag_wall { aragonite(&mut rock.book.layer, &mut water, n) } else { move_calcite(&mut rock.book.layer, &mut water, n).is_ok() };
        if ok { n } else { 0 }
    } else {
        // lay: the water's polymorph by its Mg/Ca, at most what its Ca and C carry
        let k = (-n).min(water[idx(El::Ca)]).min(water[idx(El::C)] / 2);
        let share = aragonite_share(if v.ions.ca > 0.0 { v.ions.mg / v.ions.ca } else { 0.0 });
        let na = (k as f64 * share).round() as i64;
        let nc = k - na;
        let mut ok = true;
        if nc > 0 {
            ok &= move_calcite(&mut rock.book.layer, &mut water, -nc).is_ok();
        }
        if na > 0 && ok {
            ok &= aragonite(&mut rock.book.layer, &mut water, -na);
        }
        if ok {
            if nc > 0 {
                rock.laid.push((Phase::Calcite, nc));
            }
            if na > 0 {
                rock.laid.push((Phase::Aragonite, na));
            }
            led.calcite_net_mol -= i128::from(nc);
            led.aragonite_net_mol -= i128::from(na);
            -k
        } else {
            0
        }
    };
    if moved > 0 {
        if arag_wall {
            led.aragonite_net_mol += i128::from(moved);
        } else {
            led.calcite_net_mol += i128::from(moved);
        }
    }
    if moved != 0 {
        body.book.el = water;
        true
    } else {
        false
    }
}

fn aragonite(layer: &mut crate::world::chem::layer::Layer, water: &mut [i64; N_EL], mol: i64) -> bool {
    let r = by_name("aragonite: dissolution by carbonic acid").expect("reaction.rs holds the aragonite dissolution");
    apply(r, mol, layer, water).is_ok()
}

// ───────────────────────── 3, 4. a body and the air ─────────────────────────

/// Cole & Caraco 1998's gas-transfer velocity at a wind of `u10` m/s, m/s (k600 cm/h; judgment: no Schmidt-number
/// correction: k600 is the transfer velocity of a gas of Schmidt number 600, CO2's in fresh water near 20 C, and the
/// world's waters run 10-20 C).
pub fn k600_m_s(u10: f64) -> f64 {
    (2.07 + 0.215 * libm::pow(u10.max(0.0), 1.7)) / 100.0 / 3600.0
}

/// The Engineering ToolBox's evaporation, kg/s, from `area_m2` at `t_water` into air at `t_air`, `rh`, `p_pa`, wind `v`:
/// Theta (25 + 19 v kg/m2/h) times the humidity ratios' difference, x = EPS e / (p - e) of this world's air.
pub fn evaporation_kg_s(area_m2: f64, t_water: f64, t_air: f64, rh: f64, p_pa: f64, v: f64) -> f64 {
    let x = |e: f64| EPS * e / (p_pa - e).max(1.0);
    let xs = x(e_liq_exact(t_water));
    let xa = x(rh.clamp(0.0, 1.0) * e_liq_exact(t_air));
    ((25.0 + 19.0 * v) * area_m2 * (xs - xa) / 3600.0).max(0.0)
}

/// A body's own step: CO2 to or from the air (a fresh water), and drying with its salts laid. Returns the salts laid, in
/// order (phase, moles).
pub fn body_step(b: &mut Body, v: &WaterView, dt_s: f64, led: &mut Ledger) -> Vec<(Phase, i64)> {
    if b.reservoir || b.open_m2 <= 0.0 || v.water_kg <= 0.0 {
        return Vec::new();
    }
    // degassing: F = k (CO2aq - K_H p_air), from its own CO2 pressure: CO2aq = K_H p_water
    if v.fresh && v.dic > 0.0 {
        let kh = libm::exp10(crate::world::chem::weather::log_k_henry(v.t_k)); // mol/kg/atm
        let flux = k600_m_s(b.air.wind_m_s) * kh * 1000.0 * (v.p_co2_atm - b.air.p_co2_atm); // mol/m2/s (1000 kg/m3)
        let want = flux * b.open_m2 * dt_s + b.carry_co2;
        // never past the air's equilibrium: the moles that bring its DIC to the air's CO2 pressure bound it
        let dic_eq = dic_at(v, b.air.p_co2_atm);
        let room = (v.dic - dic_eq) * v.water_kg;
        let want = if want > 0.0 { want.min(room.max(0.0)) } else { want.max(room.min(0.0)) };
        let n = want.trunc() as i64;
        b.carry_co2 = want - n as f64;
        let n = n.min(b.book.el[idx(El::C)]);
        if n != 0 {
            b.book.el[idx(El::C)] -= n;
            b.book.el[idx(El::O)] -= 2 * n;
            led.air[idx(El::C)] += i128::from(n);
            led.air[idx(El::O)] += 2 * i128::from(n);
            led.co2_out_mol += i128::from(n);
        }
    }
    // drying
    let e = evaporation_kg_s(b.open_m2, b.t_k, b.air.t_k, b.air.rh, b.air.p_pa, b.air.wind_m_s) * dt_s;
    if e <= 0.0 {
        return Vec::new();
    }
    let (mut brine, mut water, rest) = b.book.split();
    if water < 2 {
        return Vec::new();
    }
    let frac = (e * 1000.0 / m_h2o() / water as f64).min(0.999);
    let w0 = water;
    // closed to the gas: the CO2 the water trades with the air is the transfer law's above, not an equilibrium
    let ev = brine::evaporate_salts_gas(&mut brine, &mut water, frac, &TABLE_SALTS, false, None);
    let mut laid = Vec::new();
    // the salts' elements leave the water (they go to the floor), the vapour and the CO2 exchange to the air
    let mut out = WaterBook::join(&brine, water, &rest);
    let _ = w0;
    led.vapour_mol += i128::from(ev.water_removed);
    led.air[idx(El::H)] += 2 * i128::from(ev.water_removed);
    led.air[idx(El::O)] += i128::from(ev.water_removed);
    led.air[idx(El::C)] -= i128::from(ev.co2_in);
    led.air[idx(El::O)] -= 2 * i128::from(ev.co2_in);
    for e in &ev.events {
        let _ = e;
    }
    for &(s, n) in &ev.laid {
        if let Some(p) = s.phase() {
            laid.push((p, n));
            *led.salts.entry(p).or_insert(0) += i128::from(n);
        } else {
            // a salt the phase table has no entry for stays dissolved (TABLE_SALTS holds only table salts)
            for &(e, k) in &s.elements() {
                out.el[idx(e)] += k * n;
            }
        }
    }
    // the order the salts were laid in: by the event list's first laying of each
    let mut order: Vec<Phase> = Vec::new();
    for e in &ev.events {
        if let Some(p) = e.salt.phase()
            && e.mol > 0
            && !order.contains(&p)
        {
            order.push(p);
        }
    }
    laid.sort_by_key(|(p, _)| order.iter().position(|q| q == p).unwrap_or(usize::MAX));
    b.book = out;
    laid
}

/// The DIC (mol/kg) a fresh water of `v`'s ions holds open to CO2 at `p_atm`.
fn dic_at(v: &WaterView, p_atm: f64) -> f64 {
    if p_atm <= 0.0 {
        return 0.0;
    }
    let r = speciate(v.t_k, p_atm, v.ions.alk(), Some(v.i));
    r.co2_aq + r.hco3 + r.co3
}

// ───────────────────────── 5. serpentine ─────────────────────────

/// judgment: a voxel's olivine is held in 16 slabs from its wetted face (the skin's profile resolved to 1/16 of a cell).
pub const NSUB_SKIN: usize = 16;

/// McCollom et al. 2020 Table 3 (`source notes: react.md`): the fine olivine runs, (T K, hours, wt % reacted, H2 umol
/// per gram of minerals).
pub const OLIV200: (f64, f64, f64, f64) = (473.15, 9219.0, 0.059, 5.9);
pub const OLIV230: (f64, f64, f64, f64) = (503.15, 4293.0, 0.25, 47.0);
/// judgment: the "<53 um" powders as grains of 26.5 um (the middle of the sieve's range); a grain of `d` reacts at
/// `d_ref / d` the rate (a shrinking core: the time to consume a grain scales with its size).
pub const OLIVINE_REF_M: f64 = 26.5e-6;

/// The shrinking-core constant k (1/s) of one run: 1 - (1 - x)^(1/3) = k t.
pub fn core_k(run: (f64, f64, f64, f64)) -> f64 {
    (1.0 - libm::cbrt(1.0 - run.2)) / (run.1 * 3600.0)
}

/// Its activation energy, J/mol, from the two runs.
pub fn olivine_ea() -> f64 {
    let (k1, k2) = (core_k(OLIV200), core_k(OLIV230));
    super::super::chem::rate::R_GAS * libm::log(k2 / k1) / (1.0 / OLIV200.0 - 1.0 / OLIV230.0)
}

/// REACT v2: below 200 C, olivine's dissolution's temperature dependence (Rimstidt, Brantley & Olsen 2012's review of
/// forsterite dissolution rates, pH > 5.6, 0-150 C: log r = 4.07 - 0.256 pH - 3465 / T; `source notes: react2.md`):
/// d log10 r / d(1/T) = -3465 K, an activation energy of 3465 ln(10) R = 66.3 kJ/mol.
pub const RIMSTIDT_SLOPE_K: f64 = 3465.0;

pub fn olivine_ea_low() -> f64 {
    RIMSTIDT_SLOPE_K * std::f64::consts::LN_10 * super::super::chem::rate::R_GAS
}

/// The shrinking-core constant at `t_k` for grains of `d_m`: from 200 C up the Arrhenius line through McCollom et al.'s two
/// runs (held at its 320 C value above, the top of McCollom et al. 2016's runs, where their H2 rates "dropped off");
/// below 200 C the 200 C constant carried down at the dissolution's 66 kJ/mol (`olivine_ea_low`; judgment: dissolution
/// rate-limiting below 200 C, and 150-200 C bridged between the review's top and the first run).
pub fn olivine_k(t_k: f64, d_m: f64) -> f64 {
    let t = t_k.min(320.0 + 273.15);
    let r = super::super::chem::rate::R_GAS;
    let ea = if t >= OLIV200.0 { olivine_ea() } else { olivine_ea_low() };
    core_k(OLIV200) * libm::exp(-ea / r * (1.0 / t - 1.0 / OLIV200.0)) * OLIVINE_REF_M / d_m.max(1e-9)
}

/// H2 per gram of olivine reacted, mol/g: the two runs' H2 over their extent, straight between them in T, held outside
/// (judgment).
pub fn h2_per_g(t_k: f64) -> f64 {
    debug_assert!(t_k > 0.0);
    let y1 = OLIV200.3 / OLIV200.2 * 1.0e-6;
    let y2 = OLIV230.3 / OLIV230.2 * 1.0e-6;
    let f = ((t_k - OLIV200.0) / (OLIV230.0 - OLIV200.0)).clamp(0.0, 1.0);
    y1 + f * (y2 - y1)
}

/// Whether serpentine and brucite are stable against forsterite and water: ds62 Delta G of 2 Fo + 3 H2O = Ctl + Brc below
/// nought. The fluid's Gibbs energy is tabulated from 200 C and 0.5 kbar (`thermo`, HP98); judgment: below 200 C the
/// reaction is taken to run (the low side of the boundary), and the pressure is taken at no less than 0.5 kbar.
pub fn serpentine_stable(t_k: f64, p_kbar: f64) -> bool {
    if t_k < 473.15 {
        return true;
    }
    use thermo::Comp as C;
    let r = [(C::Solid(Phase::Forsterite), -2), (thermo::H2O, -3), (C::Solid(Phase::Chrysotile), 1), (C::Solid(Phase::Brucite), 1)];
    thermo::delta_g(&r, p_kbar.max(0.5), t_k).is_none_or(|g| g < 0.0)
}

/// R1: 2 Mg2SiO4 + 3 H2O = Mg3Si2O5(OH)4 + Mg(OH)2. R2: 6 Fe2SiO4 + 9 Mg(OH)2 + H2O = 4 Fe3O4 + 3 Mg3Si2O5(OH)4 + 4 H2.
/// R2A: 3 Fe2SiO4 + 8 H2O = 2 Fe3O4 + 3 H4SiO4 + 2 H2 (the silica to the water, where there is no brucite to take it).
/// Each: (phases, water H2O, H4SiO4 to the water, H2 out). The tests sum every element.
pub const R1: (&[(Phase, i64)], i64, i64, i64) = (&[(Phase::Forsterite, -2), (Phase::Chrysotile, 1), (Phase::Brucite, 1)], -3, 0, 0);
pub const R2: (&[(Phase, i64)], i64, i64, i64) = (&[(Phase::Fayalite, -6), (Phase::Brucite, -9), (Phase::Magnetite, 4), (Phase::Chrysotile, 3)], -1, 0, 4);
pub const R2A: (&[(Phase, i64)], i64, i64, i64) = (&[(Phase::Fayalite, -3), (Phase::Magnetite, 2)], -8, 3, 2);

/// Run a serpentine reaction `n` times on a rock and a water book; false (nothing changed) if either is short.
fn run_r(r: (&[(Phase, i64)], i64, i64, i64), n: i64, rock: &mut Rock, water: &mut [i64; N_EL], led: &mut Ledger) -> bool {
    if n <= 0 {
        return true;
    }
    for &(p, c) in r.0 {
        if c < 0 && rock.book.layer.mol_of(p) < -c * n {
            return false;
        }
    }
    // water as H2O taken (or given), silica given, H2 out
    let dh = 2 * r.1 * n + 4 * r.2 * n; // H into the water book
    let do_ = r.1 * n + 4 * r.2 * n;
    if water[idx(El::H)] + dh < 0 || water[idx(El::O)] + do_ < 0 {
        return false;
    }
    for &(p, c) in r.0 {
        if c < 0 {
            rock.book.layer.take(p, -c * n).expect("checked");
        } else {
            rock.book.layer.add(p, c * n).expect("fits");
        }
    }
    water[idx(El::H)] += dh;
    water[idx(El::O)] += do_;
    water[idx(El::Si)] += r.2 * n;
    let h2 = r.3 * n;
    led.air[idx(El::H)] += 2 * i128::from(h2);
    led.h2_mol += i128::from(h2);
    true
}

/// Serpentinise a rock's olivine under a body's water over `dt_s`, at the temperatures `temps` of `NSUB_SKIN` equal slabs
/// of the voxel from its wetted face in (`Heat::skin`; one temperature for the whole voxel: every slab at it).
///
/// REACT v2: each slab keeps its own shrinking core (`Carry::core`), so a wall whose hot skin is a few centimetres reacts
/// there at the skin's heat, not at the cell's mean (on a 1 m grid the mean of a wall beside a 230 C conduit is 150 C, and the
/// 150 kJ/mol law makes that a factor of tens). A slab where serpentine is not stable does not advance. The H2 per gram is
/// each slab's, weighted by what it reacted.
///
/// The shrinking core runs on the olivine the voxel held when water first reached it (`Carry::olivine0`), its progress
/// carried (`core`); the moles it says have reacted since are moved in whole formula units: forsterite by pairs (R1), the
/// fayalite in its share of the olivine. Of the fayalite reacted, the part that becomes magnetite is set by McCollom et
/// al.'s H2 per gram reacted (1.5 fayalite per H2), owed across steps (`mag_fa`) and run by sixes with brucite (R2) where
/// the voxel has it, else by threes (R2A); the rest stays as the fayalite it was (judgment: the Fe of their Fe-brucite and
/// Fe-serpentine, which the phase table has no entry for).
pub fn serpentine(rock: &mut Rock, body: &mut Body, temps: &[f64], dt_s: f64, grain_m: f64, led: &mut Ledger) -> bool {
    let (fo, fa) = (rock.book.layer.mol_of(Phase::Forsterite), rock.book.layer.mol_of(Phase::Fayalite));
    if fo + fa == 0 || body.book.water_mol() <= 0 || temps.is_empty() {
        return false;
    }
    let p_kbar = body.p_pa / 1.0e8;
    let c = &mut rock.carry;
    if c.olivine0 == 0.0 {
        c.olivine0 = (fo + fa) as f64;
        c.fa_share0 = fa as f64 / (fo + fa) as f64;
    }
    // each slab's core, at its own temperature
    let (mut target, mut d_sum, mut h2w) = (0.0, 0.0, 0.0);
    let share = c.olivine0 / NSUB_SKIN as f64;
    // the rate and the stability at each distinct temperature, worked out once (a voxel at one temperature: once)
    let mut memo: Option<(f64, bool, f64)> = None;
    for (i, s) in c.core.iter_mut().enumerate() {
        let t = temps[i * temps.len() / NSUB_SKIN];
        let before = share * (1.0 - (1.0 - *s).powi(3));
        if *s < 1.0 {
            let (ok, k) = match memo {
                Some((tm, ok, k)) if tm == t => (ok, k),
                _ => {
                    let ok = serpentine_stable(t, p_kbar);
                    let k = if ok { olivine_k(t, grain_m) } else { 0.0 };
                    memo = Some((t, ok, k));
                    (ok, k)
                }
            };
            if ok {
                *s = (*s + k * dt_s).min(1.0);
            }
        }
        let after = share * (1.0 - (1.0 - *s).powi(3));
        target += after;
        d_sum += after - before;
        h2w += (after - before) * h2_per_g(t);
    }
    if d_sum > 0.0 {
        c.h2_g = h2w / d_sum;
    }
    let owe = target - c.reacted;
    let fo_r = ((owe * (1.0 - c.fa_share0)) / 2.0).floor().max(0.0) as i64;
    let fo_r = fo_r.min(fo / 2);
    let fa_r = ((owe * c.fa_share0).floor().max(0.0) as i64).min(fa);
    if fo_r == 0 && fa_r == 0 {
        return false;
    }
    c.reacted += (2 * fo_r + fa_r) as f64;
    let g_reacted = (2 * fo_r) as f64 * molar_mass(Phase::Forsterite) + fa_r as f64 * molar_mass(Phase::Fayalite);
    c.mag_fa += 1.5 * c.h2_g * g_reacted;
    let mut water = body.book.el;
    let mut moved = false;
    if run_r(R1, fo_r, rock, &mut water, led) && fo_r > 0 {
        led.chrysotile_mol += i128::from(fo_r);
        led.brucite_mol += i128::from(fo_r);
        moved = true;
    }
    let fa_now = rock.book.layer.mol_of(Phase::Fayalite);
    let owed = (rock.carry.mag_fa.floor() as i64).min(fa_now);
    let six = (owed / 6).min(rock.book.layer.mol_of(Phase::Brucite) / 9);
    if six > 0 && run_r(R2, six, rock, &mut water, led) {
        led.magnetite_mol += i128::from(4 * six);
        led.chrysotile_mol += i128::from(3 * six);
        led.brucite_mol -= i128::from(9 * six);
        rock.carry.mag_fa -= (6 * six) as f64;
        moved = true;
    }
    let three = ((rock.carry.mag_fa.floor() as i64).min(rock.book.layer.mol_of(Phase::Fayalite))) / 3;
    if three > 0 && run_r(R2A, three, rock, &mut water, led) {
        led.magnetite_mol += i128::from(2 * three);
        rock.carry.mag_fa -= (3 * three) as f64;
        moved = true;
    }
    let before = body.book.el;
    give_take(body, &before, &water, led);
    moved
}

// ───────────────────────── 6. pyrite ─────────────────────────

/// NIST WebBook's Henry's constant of O2 (k°H 0.0013 mol/kg/bar at 298.15 K, d ln kH / d(1/T) 1500 K), mol/kg/atm.
pub fn o2_henry_mol_kg_atm(t_k: f64) -> f64 {
    0.0013 * libm::exp(1500.0 * (1.0 / t_k - 1.0 / 298.15)) * 1.01325
}

/// Williamson & Rimstidt 1994's rate of pyrite oxidation by dissolved O2, mol/m2/s, at a dissolved O2 and an H+ molality.
pub fn pyrite_rate(m_do: f64, m_h: f64) -> f64 {
    libm::exp10(-8.19) * libm::sqrt(m_do.max(0.0)) * libm::pow(m_h.max(1e-14), -0.11)
}

/// Pyrite of a voxel in air or water over `area_m2`: the O2 a water holds is Henry's from the air over it (a film in air
/// at the air's), the rate Williamson & Rimstidt's, the move `reaction.rs`'s "pyrite to goethite: oxidation" (4 FeS2 +
/// 15 O2 + 10 H2O = 4 FeOOH + 8 SO4-- + 16 H+), its O2 taken from the air (booked in `Ledger::air`), its water and its
/// sulphate and acid in the body's water (a film in air: they stay in the voxel's pore water). In this world the air holds
/// no O2 (`air.rs`), so the rate is nought and nothing moves: computed from the air, not ruled out.
pub fn pyrite(rock: &mut Rock, air: &super::Air, body: Option<(&mut Body, &WaterView)>, area_m2: f64, dt_s: f64, led: &mut Ledger) -> bool {
    let py = rock.book.layer.mol_of(Phase::Pyrite);
    if py == 0 {
        return false;
    }
    let (t, ph) = body.as_ref().map_or((air.t_k, 7.0), |(_, w)| (w.t_k, w.ph));
    let m_do = o2_henry_mol_kg_atm(t) * air.p_o2_atm;
    let r = pyrite_rate(m_do, libm::exp10(-ph));
    rock.carry.pyrite += r * area_m2 * dt_s;
    // whole runs of the reaction (4 FeS2 each)
    let runs = ((rock.carry.pyrite / 4.0).trunc() as i64).min(py / 4);
    if runs <= 0 {
        return false;
    }
    let react = by_name("pyrite to goethite: oxidation").expect("reaction.rs holds pyrite oxidation");
    // the O2 comes from the air into the solution the reaction draws on
    let mut sol = match &body {
        Some((b, _)) if !b.reservoir => b.book.el,
        _ => rock.book.layer.solutes,
    };
    let mut pore_water = rock.book.layer.pore_water;
    let into_body = matches!(&body, Some((b, _)) if !b.reservoir);
    if !into_body {
        // a film: the voxel's own pore water and solutes (water as H and O in the solution for the reaction)
        sol[idx(El::H)] += 2 * pore_water;
        sol[idx(El::O)] += pore_water;
    }
    sol[idx(El::O)] += 30 * runs;
    if apply(react, runs, &mut rock.book.layer, &mut sol).is_err() {
        return false;
    }
    led.air[idx(El::O)] -= 30 * i128::from(runs);
    led.pyrite_mol += 4 * i128::from(runs);
    rock.carry.pyrite -= 4.0 * runs as f64;
    if into_body {
        if let Some((b, _)) = body {
            b.book.el = sol;
        }
    } else {
        // back to pore water and solutes: the water's H2O as many as its H and O allow
        let w = (sol[idx(El::H)] / 2).min(sol[idx(El::O)]).max(0).min(pore_water + 0);
        pore_water = w;
        sol[idx(El::H)] -= 2 * w;
        sol[idx(El::O)] -= w;
        rock.book.layer.pore_water = pore_water;
        rock.book.layer.solutes = sol;
    }
    true
}
