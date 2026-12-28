use super::*;
use crate::world::chem::river::{Lith, Set as RiverSet};
use crate::world::erosion::fluvial;
use crate::world::erosion::route;
use crate::world::fine;

/// The world's gravity on seed 22 (`mechanics::world_gravity`: 1345 thousandths of ours).
const G22: f64 = 13.19;

fn rock_a() -> RockInfo {
    let set = RiverSet::default();
    let mut r = RockInfo::plain("granite", 2650.0, set.k[Lith::Crystalline as usize], [0.2, 0.5, 0.3]);
    r.weather_diss = 0.08;
    r
}
fn rock_b() -> RockInfo {
    let set = RiverSet::default();
    let mut r = RockInfo::plain("basalt", 2950.0, set.k[Lith::Lava as usize], [0.3, 0.3, 0.4]);
    r.lith = Lith::Lava;
    r
}

fn hash01(i: usize, j: usize, s: u64) -> f64 {
    let mut x = (i as u64).wrapping_mul(0x9e37_79b9_7f4a_7c15) ^ (j as u64).wrapping_mul(0xc2b2_ae3d_27d4_eb4f) ^ s.wrapping_mul(0x1656_67b1_9e37_79f9);
    x ^= x >> 31;
    x = x.wrapping_mul(0xbf58_476d_1ce4_e5b9);
    x ^= x >> 27;
    (x >> 11) as f64 / (1u64 << 53) as f64
}

/// A hill of two rocks with cover.
fn hill(n: usize, dx: f64) -> Patch {
    let mut p = Patch::new(n, n, dx, 0.0, 0.0);
    let ta = p.rock_tag(&rock_a());
    let tb = p.rock_tag(&rock_b());
    let c = n as f64 / 2.0;
    for j in 0..n {
        for i in 0..n {
            let k = j * n + i;
            let r = ((i as f64 - c).powi(2) + (j as f64 - c).powi(2)).sqrt();
            p.zb[k] = 120.0 * (-(r * r) / (2.0 * (n as f64 / 5.0).powi(2))).exp() + 0.3 * hash01(i, j, 3);
            p.rock[k] = if i < n / 2 { ta } else { tb };
        }
    }
    p.sea_m = -1.0e9;
    p.refresh();
    // cover: 0.6 m of the rock's own, on the free nodes
    for k in 0..p.len() {
        if p.fixed[k] {
            continue;
        }
        let r = p.rock[k] as usize;
        let units = (0.6 * p.rocks[r].density * 0.7 * p.cell_area() / UNIT_KG) as i64;
        let mut parts = [0i64; NC];
        split_units(units, &p.rocks[r].prod.clone(), &mut parts);
        for c in 0..NC {
            p.put(k, r * NC + c, parts[c]);
        }
    }
    p
}

#[test]
fn split_units_is_exact() {
    let mut out = [0i64; 5];
    for total in [0i64, 1, 7, 100, 12345, 999_999_937] {
        split_units(total, &[0.1, 0.2, 0.3, 0.25, 0.15], &mut out);
        assert_eq!(out.iter().sum::<i64>(), total);
    }
    split_units(10, &[0.0, 0.0, 0.0, 0.0, 0.0], &mut out);
    assert_eq!(out.iter().sum::<i64>(), 10);
}

/// Every unit removed is somewhere: cover, outlet, solute or released bedrock, per rock, exactly in integers.
#[test]
fn mass_and_composition_are_conserved_exactly() {
    let p = hill(48, 16.0);
    let mut cl = Climate::uniform(p.len(), G22, 0.3, 283.0);
    for u in cl.uplift_m_yr.iter_mut() {
        *u = 2.0e-4;
    }
    let mut e = Erosion::new(p, cl, Params::world(G22));
    let cover0 = e.patch.cover_kg();
    e.run_years(20_000.0, 500.0);
    let b = e.patch.balance();
    println!("[erosion] residual per rock {:?}, cover now {:.4e} kg (was {cover0:.4e}), released {:?}", b.residual, e.patch.cover_kg(), e.patch.books.released);
    assert!(b.exact(), "the cover's books are exact: {:?}", b.residual);
    let rel: i64 = e.patch.books.released.iter().sum();
    assert!(rel > 0, "something was released from bedrock");
    // an event on top
    e.run_event(3600.0 * 6.0, 40.0, 600.0);
    assert!(e.patch.balance().exact());
}

/// A channel of one row: a ramp of bedrock down to the outlet at the east.
fn ramp(nx: usize, slope: f64, k: f64) -> Patch {
    ramp_rows(nx, 3, slope, k)
}

fn ramp_rows(nx: usize, ny: usize, slope: f64, k: f64) -> Patch {
    let mut p = Patch::new(nx, ny, 16.0, 0.0, 0.0);
    for f in p.fixed.iter_mut() {
        *f = false;
    }
    for j in 0..ny {
        p.fixed[j * nx + nx - 1] = true;
    }
    let mut r = rock_a();
    r.k = k;
    let t = p.rock_tag(&r);
    for j in 0..ny {
        for i in 0..nx {
            p.zb[j * nx + i] = slope * 16.0 * (nx - 1 - i) as f64 + 50.0;
            p.rock[j * nx + i] = t;
        }
    }
    p.sea_m = -1.0e9;
    p
}

/// A channel in bare rock lowers at the stream-power rate of the world's law, E = K A^m S (Stock & Montgomery 1999).
#[test]
fn a_channel_incises_at_the_stream_power_rate() {
    let k = 1.0e-3;
    let s = 0.05;
    let p = ramp(40, s, k);
    let mut cl = Climate::uniform(p.len(), G22, denude_ref_runoff(), 283.0);
    cl.uplift_m_yr.iter_mut().for_each(|u| *u = 0.0);
    let mut par = Params::world(G22);
    par.on = Switches { uplift: false, weathering: false, creep: false, failure: false, incision: true, transport: false, frost: false, wind: false, waves: false };
    let mut e = Erosion::new(p, cl, par);
    let z0 = e.patch.zb.clone();
    let dt = 2.0;
    e.step(dt);
    let rt = e.routing.as_ref().unwrap();
    let mut worst = 0.0f64;
    for i in 5..35 {
        let kk = 1 * 40 + i;
        let rate = (z0[kk] - e.patch.zb[kk]) / dt;
        let area = (i + 1) as f64 * 256.0;
        assert!((rt.area[kk] - area).abs() < 1.0, "area of node {i}: {} vs {}", rt.area[kk], area);
        let want = k * area.powf(0.4) * s;
        worst = worst.max(((rate - want) / want).abs());
    }
    println!("[erosion] stream power: worst deviation from K A^m S over 30 nodes {:.3e}", worst);
    assert!(worst < 0.02, "the incision rate follows K A^m S: {worst}");
    assert!(e.patch.balance().exact());
}

fn denude_ref_runoff() -> f64 {
    crate::world::chem::denude::RUNOFF_REF_M_YR
}

/// A catchment: a tilted plane with a metre of noise, bedrock of one rock, the south row the outlet, walls on the other sides.
fn catchment(n: usize, tilt: f64, k: f64) -> Patch {
    let mut p = Patch::new(n, n, 16.0, 0.0, 0.0);
    for f in p.fixed.iter_mut() {
        *f = false;
    }
    for i in 0..n {
        p.fixed[(n - 1) * n + i] = true;
    }
    let mut r = rock_a();
    r.k = k;
    r.weather_diss = 0.0;
    let t = p.rock_tag(&r);
    for j in 0..n {
        for i in 0..n {
            let kk = j * n + i;
            p.zb[kk] = tilt * 16.0 * (n - 1 - j) as f64 + if p.fixed[kk] { 0.0 } else { hash01(i, j, 11) };
            p.rock[kk] = t;
        }
    }
    p.sea_m = -1.0e9;
    p
}

/// The steady state of uplift U against the world's laws: channels at S = U / (K A^m) (n = 1, Stock & Montgomery's K), the
/// ground between them curved by creep at lap z = -U / D (Culling), the fine ground's own steady relations (`fine.rs`).
#[test]
#[ignore = "slow (60 Myr of a 2-D catchment); printed in the doc"]
fn steady_uplift_catchment_2d() {
    let (k, u) = (RiverSet::default().k[Lith::Crystalline as usize], 5.0e-5);
    let n = 48;
    let p = catchment(n, 0.1, k);
    let mut cl = Climate::uniform(p.len(), G22, denude_ref_runoff(), 283.0);
    for (kk, x) in cl.uplift_m_yr.iter_mut().enumerate() {
        *x = if p.fixed[kk] { 0.0 } else { u };
    }
    let mut par = Params::world(G22);
    par.on.failure = true;
    let mut e = Erosion::new(p, cl, par);
    // run to steady: the mean rate of change under 2 % of the uplift (the fine ground's own criterion)
    let (mut years, mut settle) = (0.0, f64::INFINITY);
    let dt = 20_000.0;
    for step in 0..3000 {
        let before: Vec<f64> = e.patch.zb.clone();
        e.step(dt);
        years += dt;
        let rate = (0..e.patch.len()).map(|kk| (e.patch.zb[kk] - before[kk]).abs()).sum::<f64>() / e.patch.len() as f64 / dt;
        settle = rate / u;
        if step > 100 && settle < 0.02 {
            break;
        }
    }
    let rt = e.routing.as_ref().unwrap();
    // channels: area over 1e5 m2, off the walls and the outlet's rows
    let (mut sum, mut cnt, mut worst) = (0.0, 0usize, 0.0f64);
    let mut ratios = Vec::new();
    for j in 4..n - 4 {
        for i in 4..n - 4 {
            let kk = j * n + i;
            if rt.area[kk] > 1.0e5 && rt.area[kk] < 4.0e5 && !rt.still[kk] {
                let s = rt.slope[kk];
                let ratio = s * k * rt.area[kk].powf(0.4) / u;
                ratios.push(ratio);
                sum += ratio;
                cnt += 1;
                worst = worst.max((ratio - 1.0).abs());
            }
        }
    }
    ratios.sort_by(|a, b| a.total_cmp(b));
    let med = ratios[ratios.len() / 2];
    println!("[erosion] steady after {:.2} Myr (settle {:.3}): channel S K A^0.4 / U: median {:.3}, mean {:.3} over {cnt} nodes", years / 1e6, settle, med, sum / cnt as f64);
    assert!(e.patch.balance().exact());
}

/// Uplift against stream power on a ramp: the channel comes to the slope at which it cuts as fast as the rock rises,
/// S = U / (K A^m) (n = 1; Harkins et al. 2007 Eq. 2, rivers.md 6.2), the fine ground's own steady channel, with the cover,
/// the weathering and the sediment all running.
#[test]
fn steady_uplift_gives_the_channel_slope_u_over_k_a_m() {
    let (k, u) = (1.0e-5, 5.0e-5);
    let mut p = ramp_rows(60, 1, 0.05, k);
    // a bed with a cover to carry
    let t = p.rock[0] as usize;
    for kk in 0..p.len() {
        if !p.fixed[kk] {
            p.put(kk, t * NC + SAND, 1_000_000_000);
        }
    }
    let mut cl = Climate::uniform(p.len(), G22, denude_ref_runoff(), 283.0);
    for (kk, x) in cl.uplift_m_yr.iter_mut().enumerate() {
        *x = if p.fixed[kk] { 0.0 } else { u };
    }
    let mut par = Params::world(G22);
    // a 1 km ramp is smaller than a channel head's catchment at these slopes (A_cr = 1790 S^-1.84): the head's area x 0.01
    par.channel_scale = 0.01;
    let mut e = Erosion::new(p, cl, par);
    for _ in 0..400 {
        e.step(20_000.0);
    }
    let rt = e.routing.as_ref().unwrap();
    let mut worst = 0.0f64;
    let mut line = String::new();
    for i in 32..56 {
        let kk = i;
        let ratio = rt.slope[kk] * k * rt.area[kk].powf(0.4) / u;
        worst = worst.max((ratio - 1.0).abs());
        if i % 6 == 0 {
            line += &format!(" i{i}: S {:.3} ratio {:.3};", rt.slope[kk], ratio);
        }
    }
    println!("[erosion] steady channel after {:.1} Myr: worst |S K A^0.4 / U - 1| {worst:.4} over 24 nodes;{line}", e.years / 1e6);
    assert!(worst < 0.03, "the channel is at S = U / (K A^m): {worst}");
    assert!(e.patch.balance().exact());
}

/// The ground between rivers: a ridge between two outlets, creep (the world's lifeless D) against uplift, comes to Culling's
/// parabola z = U (L^2 - x^2) / (2 D) (`hillslope-creep.md` 1.0), supplied by the world's soil production.
#[test]
fn steady_uplift_gives_the_creep_parabola() {
    // (U 5e-6 m/yr: the foot's gradient U L swell / D is then 0.42, under the threshold hillslope's 0.625)
    let (d, u) = (fine::D_LIFELESS, 5.0e-6);
    let (nx, dx) = (21usize, 2.0);
    let ny = 3;
    let mut p = Patch::new(nx, ny, dx, 0.0, 0.0);
    for f in p.fixed.iter_mut() {
        *f = false;
    }
    for j in 0..ny {
        p.fixed[j * nx] = true;
        p.fixed[j * nx + nx - 1] = true;
    }
    let mut r = rock_a();
    r.k = 0.0;
    r.weather_diss = 0.0;
    let t = p.rock_tag(&r);
    let half = (nx - 1) as f64 / 2.0 * dx;
    for j in 0..ny {
        for i in 0..nx {
            p.zb[j * nx + i] = 0.5 * (1.0 - ((i as f64 * dx - half) / half).powi(2)) + 1.0;
            p.rock[j * nx + i] = t;
        }
    }
    p.sea_m = -1.0e9;
    let mut cl = Climate::uniform(p.len(), G22, denude_ref_runoff(), 283.0);
    for (kk, x) in cl.uplift_m_yr.iter_mut().enumerate() {
        *x = if p.fixed[kk] { 0.0 } else { u };
    }
    let mut par = Params::world(G22);
    par.on.incision = false;
    par.on.transport = false;
    let mut e = Erosion::new(p, cl, par);
    // the rows are walls to each other: only the middle row is read
    for _ in 0..600 {
        e.step(10_000.0);
    }
    let l = half;
    // the rock turns to regolith of lower bulk density: the soil's volume per metre of rock lowered is the sum over its
    // grain classes of share / (1 - porosity); creep carries the soil's volume (Heimsath et al. 2005's rho_r / rho_s)
    let swell: f64 = rock_a().prod.iter().zip(POROSITY.iter()).map(|(f, phi)| f / (1.0 - phi)).sum();
    let zmid = |e: &Erosion, i: usize| e.patch.surface(nx + i);
    let z_out = zmid(&e, 0);
    let mut worst = 0.0f64;
    for i in 2..nx - 2 {
        let x = i as f64 * dx - half;
        let want = swell * u * (l * l - x * x) / (2.0 * d);
        let got = zmid(&e, i) - z_out;
        worst = worst.max(((got - want) / want).abs());
    }
    let relief = zmid(&e, nx / 2) - z_out;
    let want_relief = swell * u * l * l / (2.0 * d);
    println!("[erosion] creep parabola after {:.1} Myr: relief {relief:.3} m against swell {swell:.3} x U L^2 / 2D = {want_relief:.3} m ({:.3} without the swell); worst shape error {worst:.3}", e.years / 1e6, u * l * l / (2.0 * d));
    assert!((relief / want_relief - 1.0).abs() < 0.05, "ridge relief {relief} vs {want_relief}");
    assert!(worst < 0.10, "profile shape within 10 %: {worst}");
    assert!(e.patch.balance().exact());
}

// ---------------------------------------------------------------------------------------------------------------------
// the laws' numbers against the sources' own
// ---------------------------------------------------------------------------------------------------------------------

/// Settling velocity (Ferguson & Church 2004) and the threshold of motion (Soulsby & Whitehouse 1997) at Earth's gravity give
/// the values the source file derives (`settling.md`: 0.126 m/s and theta_c 0.0314 for 1 mm; 0.032 m/s for 0.25 mm), and at the
/// world's they move as the laws say.
#[test]
fn settling_and_threshold_are_the_sources_numbers() {
    let h = fluvial::class_hyd(1.0e-3, 9.8);
    println!("[erosion] 1 mm at 9.8: ws {:.4} m/s (source 0.126), D* {:.1} (25.3), theta_c {:.4} (0.0314)", h.ws, h.dstar, h.theta_c);
    assert!((h.ws - 0.126).abs() < 0.003 && (h.dstar - 25.3).abs() < 0.3 && (h.theta_c - 0.0314).abs() < 0.001);
    let q = fluvial::class_hyd(0.25e-3, 9.8);
    assert!((q.ws - 0.032).abs() < 0.002, "0.25 mm settles at {}", q.ws);
    let w = fluvial::class_hyd(1.0e-3, G22);
    assert!(w.ws > h.ws && w.tau_c > h.tau_c, "heavier gravity settles faster and needs more stress");
}

/// The discharge distribution: the bins' mean is 1 (the mean discharge), the moment identity of the inverse gamma holds, and a
/// wetter climate is less variable (DiBiase & Whipple 2011 Eq. 16).
#[test]
fn the_discharge_bins_are_the_distribution() {
    for k in [0.3, 0.5, 1.0, 2.0] {
        let b = fluvial::FlowBins::climate_default(k);
        let wsum: f64 = b.weight.iter().sum();
        assert!((wsum - 1.0).abs() < 1e-9);
        // the mean of the distribution is 1; the bins hold all but the upper 0.1 % tail's conditional mean exactly, so it is 1 whole
        assert!((b.mean() - 1.0).abs() < 2e-3, "k {k}: mean {}", b.mean());
        // E[Q*^g] by the bins against the closed form (a mid-range g, where the top bin's conditional mean is not heavy)
        let g = 0.4;
        let by_bins: f64 = b.mult.iter().zip(&b.weight).map(|(m, w)| m.powf(g) * w).sum();
        let exact = fluvial::moment(k, g);
        println!("[erosion] k {k}: bins mean {:.4}, E[Q^0.4] bins {:.4} exact {:.4}", b.mean(), by_bins, exact);
        assert!((by_bins / exact - 1.0).abs() < 0.12, "k {k}: {by_bins} vs {exact}");
    }
    assert!(fluvial::shape_of_runoff(0.03) < fluvial::shape_of_runoff(0.28) && fluvial::shape_of_runoff(0.28) < fluvial::shape_of_runoff(2.8));
    // DiBiase & Whipple's printed k at 30, 280 and 2800 mm/yr: 0.12, 0.50, 2.1
    assert!((fluvial::shape_of_runoff(0.28) - 0.50).abs() < 0.02);
    assert!((fluvial::shape_of_runoff(2.8) - 2.1).abs() < 0.1);
}

/// The frost window: the share of the year a temperature curve spends between -8 and -3 C.
#[test]
fn the_frost_window_is_counted_exactly() {
    use crate::world::erosion::frost;
    // always at -5.5 C: the whole year
    assert!((frost::window_share(267.65, 0.0, frost::WINDOW_LO_K, frost::WINDOW_HI_K) - 1.0).abs() < 1e-12);
    // 0 C mean, +-10 C: time below -3 is asin(0.3)/pi + 0.5 - ... (analytic): P(T<-3) = 0.5 + asin(-0.3)/pi, P(T<-8) = 0.5 + asin(-0.8)/pi
    let want = (0.5 + (-0.3f64).asin() / std::f64::consts::PI) - (0.5 + (-0.8f64).asin() / std::f64::consts::PI);
    let got = frost::window_share(273.15, 10.0, frost::WINDOW_LO_K, frost::WINDOW_HI_K);
    assert!((got - want).abs() < 1e-12, "{got} vs {want}");
    // a warm place never freezes into it
    assert_eq!(frost::window_share(293.0, 5.0, frost::WINDOW_LO_K, frost::WINDOW_HI_K), 0.0);
    // a cold bare slope lowers; a dry one does not; one under a metre of cover does not
    let mut p = ramp_rows(5, 5, 0.0, 1e-5);
    for f in p.fixed.iter_mut() { *f = false; }
    p.refresh();
    p.start_books();
    let z0 = p.zb[12];
    let rel = |p: &mut Patch, runoff: f64| frost::shatter(p, 1000.0, &|_| (270.15, 4.0), &|_| runoff);
    let wet = rel(&mut p, 0.3);
    assert!(wet > 0.0 && p.zb[12] < z0);
    let lowered = z0 - p.zb[12];
    let dry = rel(&mut p, 0.0);
    assert_eq!(dry, 0.0, "no water, no shattering");
    println!("[erosion] frost: {:.3} mm lowered in 1000 yr (rate {:.3} mm/yr at the window share {:.2})", lowered * 1000.0, lowered, frost::window_share(270.15, 4.0, frost::WINDOW_LO_K, frost::WINDOW_HI_K));
    assert!(p.balance().exact());
}

/// Limestone lowers at the world's dissolution rate, E = runoff x s x ceq(T, pCO2) x V_calcite, its solutes counted and its
/// residue left as fines.
#[test]
fn limestone_lowers_at_the_worlds_dissolution_rate() {
    use crate::world::erosion::solute;
    let (runoff, t_k, co2) = (0.3, 282.6, 2.52e-4); // seed 22's present (realm-22.json: 0.3 m/yr, 282.6 K, 252 ppm)
    let mut p = Patch::new(8, 8, 16.0, 0.0, 0.0);
    let lime = crate::world::erosion::ground::rock_info(crate::world::geology::Rock::Limestone);
    let t = p.rock_tag(&lime);
    for k in 0..p.len() {
        p.zb[k] = 100.0;
        p.rock[k] = t;
    }
    p.sea_m = -1.0e9;
    let mut cl = Climate::uniform(p.len(), G22, runoff, t_k);
    cl.co2_atm = co2;
    let mut par = Params::world(G22);
    par.on = Switches { uplift: false, weathering: true, creep: false, failure: false, incision: false, transport: false, frost: false, wind: false, waves: false };
    let mut e = Erosion::new(p, cl, par);
    let years = 20_000.0;
    e.run_years(years, 1000.0);
    let k = 3 * 8 + 3;
    let lowered = 100.0 - e.patch.zb[k];
    let want = solute::karst_lowering_m_yr(runoff, t_k, co2, solute::S_SURFACE) * years;
    let ceq = solute::ceq_mol_m3(t_k, co2);
    println!("[erosion] limestone: lowered {:.4} m in {years} yr = {:.2} mm/kyr; law {:.4} m (ceq {:.3} mol/m3, s {})", lowered, lowered / years * 1.0e6, want, ceq, solute::S_SURFACE);
    assert!((lowered / want - 1.0).abs() < 2e-3, "{lowered} vs {want}");
    assert!(lowered / years * 1.0e6 > 1.0 && lowered / years * 1.0e6 < 60.0, "within the measured 1-50 mm/ka: {}", lowered / years * 1.0e6);
    // the solutes are counted: dissolved mass = lowering x rho x area x (1 - residue); the residue is cover of fines
    let b = &e.patch.books;
    let diss_kg = b.dissolved[t as usize] as f64 * UNIT_KG;
    let area = 8.0 * 8.0 * 256.0;
    let rock_kg: f64 = (0..e.patch.len()).map(|k| (100.0 - e.patch.zb[k]) * lime.density * 256.0).sum();
    assert!((diss_kg / (rock_kg * (1.0 - lime.residue)) - 1.0).abs() < 1e-3, "{diss_kg} vs {}", rock_kg * (1.0 - lime.residue));
    let fines: i64 = (0..e.patch.len()).map(|k| e.patch.class_units(k, FINES)).sum();
    assert!(fines > 0 && e.patch.balance().exact());
    let moles = solute::calcite_moles(lowered, 256.0);
    println!("[erosion] limestone: {:.0} mol of calcite a node in {years} yr; dissolved {:.1} t over {area} m2", moles, diss_kg / 1000.0);
}

/// The soil production's closed form (`slope::soil_lowering_m`, one pass a step) equals the law integrated by fine substeps: one 250 kyr
/// step on nodes under 0 to 4 m of cover against explicit substeps of 0.1 mm of production (Euler's error there is about
/// `swell x 1e-4 / (2 h0)` = 1.4e-4 of the lowering), to 1e-3 of the lowering; and the books stay exact. The old scheme's 0.1 m substeps
/// are printed against the same reference (what the closed form gained in accuracy as well as cost).
#[test]
fn the_soil_productions_closed_form_equals_fine_substepping() {
    use crate::world::chem::denude;
    use crate::world::erosion::slope;
    let covers = [0.0, 0.2, 0.6, 1.5, 4.0];
    let mut p = Patch::new(covers.len() + 2, 3, 16.0, 0.0, 0.0);
    let t = p.rock_tag(&rock_a());
    for k in 0..p.len() {
        p.zb[k] = 100.0;
        p.rock[k] = t;
    }
    p.sea_m = -1.0e9;
    p.refresh();
    let nx = p.nx;
    for (q, &h) in covers.iter().enumerate() {
        let k = nx + 1 + q;
        let units = (h / (0..NC).map(|c| p.rocks[0].prod[c] * p.inv_bulk(c)).sum::<f64>()).round() as i64;
        let mut parts = [0i64; NC];
        split_units(units, &p.rocks[0].prod.clone(), &mut parts);
        for c in 0..NC {
            p.put(k, c, parts[c]);
        }
    }
    p.start_books();
    let h0: Vec<f64> = (0..covers.len()).map(|q| p.thickness(nx + 1 + q)).collect();
    // the swell, from the rock's numbers directly: (1 - dissolved share) x sum of class share / (1 - porosity)
    let ra = rock_a();
    let swell = (1.0 - ra.weather_diss) * (0..NC).map(|c| ra.prod[c] / (1.0 - POROSITY[c])).sum::<f64>();
    let dt = 250_000.0;
    let euler = |h0: f64, sub_m: f64| -> f64 {
        let n = ((denude::SOIL_P0_M_YR * dt / sub_m).ceil() as usize).max(1);
        let s = dt / n as f64;
        let (mut h, mut z) = (h0, 0.0);
        for _ in 0..n {
            let d = denude::soil_production_m_yr(h) * s;
            z += d;
            h += swell * d;
        }
        z
    };
    slope::weather(&mut p, dt, &|_| false, &|_, _| 0.0);
    let mut worst = 0.0f64;
    for (q, &h) in h0.iter().enumerate() {
        let k = nx + 1 + q;
        let got = 100.0 - p.zb[k];
        let fine = euler(h, 1.0e-4);
        let old = euler(h, 0.1);
        worst = worst.max((got / fine - 1.0).abs());
        println!("[erosion] soil closed form: cover {h:.2} m: lowered {got:.4} m in 250 kyr; 0.1 mm substeps {fine:.4} m; the old 0.1 m substeps {old:.4} m ({:+.2} %)", 100.0 * (old / fine - 1.0));
        assert!((got / fine - 1.0).abs() < 1.0e-3, "cover {h}: closed form {got} vs substeps {fine}");
    }
    println!("[erosion] soil closed form: worst relative difference {worst:.2e} (swell {swell:.3})");
    assert!(p.balance().exact());
    // it stops at the sea: a bed a metre over it is lowered to it and no further
    let mut s = Patch::new(3, 3, 16.0, 0.0, 0.0);
    let t = s.rock_tag(&rock_a());
    s.rock.iter_mut().for_each(|r| *r = t);
    s.zb.iter_mut().for_each(|z| *z = 1.0);
    s.sea_m = 0.0;
    s.refresh();
    slope::weather(&mut s, dt, &|_| false, &|_, _| 0.0);
    assert!(s.zb[4].abs() < 1.0e-6, "the bed at the sea: {}", s.zb[4]);
}

// ---------------------------------------------------------------------------------------------------------------------
// the wind
// ---------------------------------------------------------------------------------------------------------------------

/// A strip of bare rock (non-erodible) with a pile of sand on it, wind along +x.
fn sand_strip(nx: usize, pile_from: usize, pile_len: usize, height_m: f64) -> Patch {
    let mut p = Patch::new(nx, 3, 1.0, 0.0, 0.0);
    for f in p.fixed.iter_mut() {
        *f = false;
    }
    let mut r = RockInfo::plain("bedrock", 2650.0, 0.0, [0.0, 1.0, 0.0]);
    r.weather_diss = 0.0;
    let t = p.rock_tag(&r) as usize;
    for k in 0..p.len() {
        p.rock[k] = t as u8;
        p.zb[k] = 10.0;
    }
    p.sea_m = -1.0e9;
    for j in 0..3 {
        for i in pile_from..pile_from + pile_len {
            let k = j * nx + i;
            let units = (height_m / p.inv_bulk(t * NC + SAND)) as i64;
            p.put(k, t * NC + SAND, units);
        }
    }
    p.refresh();
    p.start_books();
    p
}

fn centre_of_mass_x(p: &Patch) -> (f64, f64) {
    let (mut m, mut mx) = (0.0, 0.0);
    for k in 0..p.len() {
        let u = p.class_units(k, SAND) as f64;
        m += u;
        mx += u * (k % p.nx) as f64 * p.dx;
    }
    (mx / m, m * UNIT_KG)
}

/// The sand flux is the sourced law of the wind: Q = C (rho_a / g) u*it (u*^2 - u*it^2) per unit width (Kok et al. 2012 Eq. 2.34), and
/// it falls as the world's gravity is greater.
#[test]
fn the_saltation_flux_is_koks_law_in_the_worlds_gravity() {
    use crate::world::erosion::aeolian::AeolianParams;
    let earth = AeolianParams::earthlike(9.80665, 1.2);
    let world = AeolianParams::earthlike(G22, 1.2);
    let ust = 0.40;
    let (qe, qw) = (earth.q_sat(ust, 1.0), world.q_sat(ust, 1.0));
    let vol_yr = |q: f64| q / 1600.0 * 365.25 * 86400.0;
    println!("[erosion] u*it {:.3} (Earth) {:.3} (world) m/s; Q at u* 0.4: {:.4} {:.4} kg/m/s = {:.0} / {:.0} m2/yr of loose sand", earth.u_it(), world.u_it(), qe, qw, vol_yr(qe), vol_yr(qw));
    assert!(world.u_it() > earth.u_it() && qw < qe);
    assert!((world.u_it() / earth.u_it() - (G22 / 9.80665f64).sqrt()).abs() < 1e-9, "u*t goes as sqrt(g)");
    // Kok's Earth number: u*it = 0.082 sqrt((rho_p - rho_a) g d / rho_a), d 0.3 mm: 0.208 m/s
    assert!((earth.u_it() - 0.082 * ((2650.0f64 - 1.2) * 9.80665 * 0.3e-3 / 1.2).sqrt()).abs() < 1e-12);
    // the flux of a strong wind lies in the measured range of dune-field fluxes, 60-90 m2/yr (Tengger, Sahara) up to a few hundred
    assert!(vol_yr(qe) > 50.0 && vol_yr(qe) < 1000.0);
}

/// A dune on a deep sand bed under a steady wind moves downwind at the speed the flux sets (Bagnold; Hersen et al. 2004: `c = Q / (H0 +
/// H)` with the volumetric flux Q and H0 1.8-10.9 m of the Peruvian barchans, `aeolian.md` 10, so 15-60 m/yr for a 3 m dune), its
/// crest keeping a gentle windward face and a lee at the angle of repose, no sand made or lost.
#[test]
fn a_dune_migrates_downwind_at_the_sourced_flux() {
    let (nx, dx) = (500usize, 1.0);
    let mut p = Patch::new(nx, 3, dx, 0.0, 0.0);
    for f in p.fixed.iter_mut() {
        *f = false;
    }
    let t = p.rock_tag(&RockInfo::plain("bedrock", 2650.0, 0.0, [0.0, 1.0, 0.0])) as usize;
    for k in 0..p.len() {
        p.rock[k] = t as u8;
        p.zb[k] = 0.0;
    }
    p.sea_m = -1.0e9;
    let (bed, height, sigma, x_dune) = (10.0f64, 3.0f64, 40.0f64, 150.0f64);
    for j in 0..3 {
        for i in 0..nx {
            let x = i as f64 * dx;
            let h = bed + height * (-((x - x_dune) / sigma).powi(2) / 2.0).exp();
            let units = (h / p.inv_bulk(t * NC + SAND)) as i64;
            p.put(j * nx + i, t * NC + SAND, units);
        }
    }
    p.refresh();
    p.start_books();
    let crest = |p: &Patch| -> f64 { (100..400).max_by(|&a, &b| p.surface(nx + a).total_cmp(&p.surface(nx + b))).unwrap() as f64 * dx };
    let ap = crate::world::erosion::aeolian::AeolianParams::earthlike(G22, 1.2);
    let u10 = 0.40 * (10.0f64 / ap.z0).ln() / ap.kappa;
    let mut cl = Climate::uniform(p.len(), G22, 0.0, 283.0);
    cl.wind_dir = 0.0;
    let mut par = Params::world(G22);
    par.on = Switches { uplift: false, weathering: false, creep: false, failure: false, incision: false, transport: false, frost: false, wind: true, waves: false };
    par.aeolian = ap.clone();
    let x0 = crest(&p);
    let m0 = p.cover_kg();
    let mut e = Erosion::new(p, cl, par);
    let years = 0.5;
    e.run_event_with(years * 365.25 * 86400.0, 0.0, Some(u10), 3600.0 * 3.0);
    let x1 = crest(&e.patch);
    let c = (x1 - x0) / years;
    let q = ap.q_sat(0.40, 1.0) / 1600.0 * 365.25 * 86400.0;
    let (lo, hi) = (q / (height + 10.9), q / (height + 1.8));
    let exported = e.patch.books.exported.iter().sum::<i64>() as f64 * UNIT_KG;
    // the lee slope and the windward slope of the dune now
    let hmax = |p: &Patch| (100..400).map(|i| p.surface(nx + i)).fold(0.0f64, f64::max) - p.surface(nx + 400);
    println!("[erosion] dune (3 m, 80 m wide): crest {x0:.0} -> {x1:.0} m in {years} yr = {c:.1} m/yr; flux {q:.0} m2/yr gives Q/(H+H0) between {lo:.1} and {hi:.1} m/yr (Peru 15-60 for 3 m); crest height {:.2} -> {:.2} m; sand {m0:.4e} kg, exported {exported:.3e}", height, hmax(&e.patch));
    assert!(x1 > x0, "the crest goes downwind");
    assert!(c > 0.5 * lo && c < 1.5 * hi, "the speed {c} is the dune law's ({lo} to {hi} m/yr)");
    assert!(hmax(&e.patch) > 0.8 * height, "the dune holds its height");
    assert!(e.patch.balance().exact());
}

// ---------------------------------------------------------------------------------------------------------------------
// the flood, the sorting and the landslide
// ---------------------------------------------------------------------------------------------------------------------

/// A steep gully (the world's channels at slope 0.2) running onto a flat plain, all the cover of three sizes in equal share at the
/// gully's top.
fn gully_plain(n_steep: usize, n_flat: usize) -> Patch {
    let nx = n_steep + n_flat;
    let mut p = Patch::new(nx, 1, 16.0, 0.0, 0.0);
    for f in p.fixed.iter_mut() {
        *f = false;
    }
    p.fixed[nx - 1] = true;
    let mut r = rock_a();
    r.k = 1.0e-7;
    let t = p.rock_tag(&r) as usize;
    let mut z = 0.0;
    for i in (0..nx).rev() {
        p.zb[i] = z;
        p.rock[i] = t as u8;
        z += if i >= n_steep { 0.003 * 16.0 } else { 0.2 * 16.0 };
    }
    p.sea_m = -1.0e9;
    // a heap of equal masses of the three classes on the upper nodes
    for i in 1..8 {
        for c in 0..NC {
            p.put(i, t * NC + c, 600_000_000);
        }
    }
    p.refresh();
    p.start_books();
    p
}

/// Rivers carry, sort and drop: a flood washes mixed cover down a steep reach onto a flat one; the gravel is left first, then the
/// sand, and the fines carried furthest (the settling velocities of Ferguson & Church 2004 set how far). Fans at the slope break.
#[test]
fn a_flood_sorts_what_it_carries() {
    let p = gully_plain(20, 60);
    let t = p.rock[0] as usize;
    let mut cl = Climate::uniform(p.len(), G22, 0.3, 283.0);
    cl.u10.iter_mut().for_each(|u| *u = 0.0);
    let mut par = Params::world(G22);
    par.channel_scale = 1.0e-3;
    par.on = Switches { uplift: false, weathering: false, creep: false, failure: false, incision: false, transport: true, frost: false, wind: false, waves: false };
    let mut e = Erosion::new(p, cl, par);
    let before: Vec<i64> = (0..NC).map(|c| (0..e.patch.len()).map(|k| e.patch.class_units(k, c)).sum()).collect();
    // a 100 mm/h storm over an hour (judgment: a flash flood; the mean runoff 0.3 m/yr scaled)
    let storm = 100.0e-3 / 3600.0;
    let mult = storm / (0.3 / YEAR_S);
    e.run_event(3600.0, mult, 60.0);
    let nx = e.patch.nx;
    let mut cent = [0.0f64; NC];
    let mut mass = [0.0f64; NC];
    for c in 0..NC {
        for i in 20..nx {
            let u = e.patch.class_units(i, c) as f64;
            cent[c] += u * (i - 20) as f64;
            mass[c] += u;
        }
        cent[c] /= mass[c].max(1.0);
    }
    let exported: Vec<f64> = (0..NC).map(|c| e.patch.books.exported[t * NC + c] as f64 / before[c] as f64).collect();
    let on_plain: Vec<f64> = (0..NC).map(|c| mass[c] / before[c] as f64).collect();
    println!("[erosion] flood: share of each class on the plain (gravel, sand, fines) {:.3} {:.3} {:.3}; exported {:.3} {:.3} {:.3}; centroid nodes along the plain {:.1} {:.1} {:.1}", on_plain[0], on_plain[1], on_plain[2], exported[0], exported[1], exported[2], cent[0], cent[1], cent[2]);
    assert!(e.patch.balance().exact());
    // coarser stays nearer, finer goes further and leaves more: the gravel is left at the slope break, the sand mostly carried
    // out over the plain, the fines all
    let left: Vec<f64> = (0..NC).map(|c| (0..e.patch.len()).map(|i| e.patch.class_units(i, c)).sum::<i64>() as f64 / before[c] as f64).collect();
    println!("[erosion] flood: share still lying anywhere {:.3} {:.3} {:.3}", left[0], left[1], left[2]);
    assert!(exported[FINES] >= exported[SAND] && exported[SAND] >= exported[GRAVEL], "the finer leaves more: {exported:?}");
    assert!(left[GRAVEL] > left[SAND] && left[SAND] >= left[FINES], "the coarser is left behind: {left:?}");
    assert!(left[FINES] < 0.01 && left[GRAVEL] > 0.9, "the fines are gone, the gravel is at the break: {left:?}");
    let _ = cent;
}

/// A river's load never stands higher than what feeds it: a heap of a light rock's grains (coal's, 1350 kg/m3) washed onto a flat reach
/// whose cover is a heavy rock's (basalt's, 2950) is dropped no higher than the node above it on any node, whatever the grains' bulk
/// (the room a deposit has was counted in the node's own cover's metres, so the light grains took twice the room they were given, each
/// node overshot the one above it and the next node overshot that: a 100 kyr step piled kilometres on the fine ground).
#[test]
fn a_deposit_stands_no_higher_than_its_donor_whatever_its_grains_weigh() {
    let mut p = gully_plain(10, 40);
    let nx = p.nx;
    let heavy = p.rock[0] as usize;
    // the plain dead flat but for a fall of 1e-5 (a lake's floor, near enough: what arrives is dropped)
    let mut z = 0.0;
    for i in (0..nx).rev() {
        p.zb[i] = z;
        z += if i >= 10 { 1.0e-5 * 16.0 } else { 0.2 * 16.0 };
    }
    let mut coal = rock_a();
    coal.name = "coal".to_string();
    coal.density = 1350.0;
    let light = p.rock_tag(&coal) as usize;
    // the heap is coal; the plain carries a basalt-weight cover already
    for i in 1..8 {
        for c in 0..NC {
            let u = p.class_units(i, c);
            p.put(i, heavy * NC + c, -u);
            p.put(i, light * NC + c, 200 * u);
        }
    }
    for i in 10..nx - 1 {
        for c in 0..NC {
            p.put(i, heavy * NC + c, 2_000_000);
        }
    }
    p.refresh();
    p.start_books();
    let before: Vec<f64> = p.surfaces().to_vec();
    let cl = Climate::uniform(p.len(), G22, 0.3, 283.0);
    let mut par = Params::world(G22);
    par.channel_scale = 1.0e-3;
    par.on = Switches { uplift: false, weathering: false, creep: false, failure: false, incision: false, transport: true, frost: false, wind: false, waves: false };
    let mut e = Erosion::new(p, cl, par);
    e.step(100_000.0);
    let mut worst = f64::NEG_INFINITY;
    let mut dropped = 0.0;
    for i in 1..nx - 1 {
        let (z, up) = (e.patch.surface(i), e.patch.surface(i - 1));
        dropped += (z - before[i]).max(0.0);
        if z > before[i] + 1.0e-6 {
            worst = worst.max(z - up);
        }
    }
    println!("[erosion] light grains on heavy cover: {dropped:.1} m dropped along the reach; the highest a raised node stands over the node above it {worst:.3} m");
    assert!(dropped > 1.0, "something is dropped: {dropped}");
    assert!(worst <= 1.0e-6, "a deposit stands {worst} m over its donor");
    assert!(e.patch.balance().exact());
}

/// A soluble bed dissolves down to its base and no further (`Patch::solute_base`: the rock under it is another, which the caller tags):
/// a salt bed 5 m deep under a rate that would take 1.5 km in the step loses its 5 m, and the books stay exact.
#[test]
fn a_soluble_bed_dissolves_to_its_base_and_no_further() {
    use crate::world::erosion::slope;
    let mut p = Patch::new(3, 3, 16.0, 0.0, 0.0);
    let mut salt = rock_a();
    salt.name = "salt".to_string();
    salt.density = 2160.0;
    salt.solute = Solute::Evaporite { c_sat_kg_m3: 360.0 };
    salt.residue = 0.02;
    let t = p.rock_tag(&salt);
    p.rock.iter_mut().for_each(|r| *r = t);
    p.zb.iter_mut().for_each(|z| *z = 100.0);
    p.sea_m = -1.0e9;
    p.solute_base[4] = 95.0;
    p.refresh();
    p.start_books();
    slope::weather(&mut p, 100_000.0, &|_| false, &|_, _| 0.015);
    println!("[erosion] salt bed: lowered {:.3} m to its base at 95 m", 100.0 - p.zb[4]);
    assert!((p.zb[4] - 95.0).abs() < 1.0e-3, "the bed stops at its base: {}", p.zb[4]);
    assert!(p.balance().exact());
}

/// A cliff steeper than the threshold hillslope fails to it, its debris runs out and lies on the slope's foot, all of it kept;
/// the run-out is inside the energy line of the volume (Lucas, Mangeney & Ampuero 2014: H/L = 1.2 V^-0.089, at most 0.84).
#[test]
fn a_cliff_fails_and_its_debris_runs_out_inside_the_energy_line() {
    let (nx, ny, dx) = (60usize, 5usize, 4.0);
    let mut p = Patch::new(nx, ny, dx, 0.0, 0.0);
    for f in p.fixed.iter_mut() {
        *f = false;
    }
    for j in 0..ny {
        p.fixed[j * nx + nx - 1] = true;
    }
    let t = p.rock_tag(&rock_a()) as usize;
    // a 40 m scarp at slope 2 (63 deg) from x = 20 to 60 m, plain either side
    for j in 0..ny {
        for i in 0..nx {
            let x = i as f64 * dx;
            let h = if x < 40.0 { 40.0 } else if x < 60.0 { 40.0 - (x - 40.0) * 2.0 } else { 0.0 };
            p.zb[j * nx + i] = h;
            p.rock[j * nx + i] = t as u8;
        }
    }
    p.sea_m = -1.0e9;
    p.refresh();
    p.start_books();
    let sp = Params::world(G22).slope;
    let rock_before: f64 = p.zb.iter().sum();
    let st = crate::world::erosion::slope::relax(&mut p, &sp, &|_| 0.0);
    let gmax = crate::world::erosion::slope::max_gradient(&p, &crate::world::erosion::route::route(&p, &vec![0.0; p.len()], 1.0));
    let rock_after: f64 = p.zb.iter().sum();
    println!("[erosion] cliff: {} falls over {} passes, {:.2e} kg moved, longest run-out {:.0} m; steepest bedrock gradient left {:.3}; rock cut {:.0} m3 per row-sum", st.rock_falls, st.passes, st.moved_kg, st.longest_m, gmax, (rock_before - rock_after) * dx * dx);
    assert!(st.rock_falls > 0 && p.balance().exact());
    // the bedrock is at the threshold now, the debris lies beyond the old foot
    let foot_before = 60.0;
    let debris_x = (nx - 1..nx).chain(15..nx).filter(|&i| p.thickness(2 * nx + i) > 0.05).map(|i| i as f64 * dx).fold(0.0f64, f64::max);
    println!("[erosion] cliff: debris lies as far as x = {debris_x} m (the foot was at {foot_before} m)");
    assert!(debris_x >= foot_before - 1.0, "debris reaches the foot");
    let vol_m3: f64 = st.moved_kg / 1900.0;
    let hl = (1.2 * vol_m3.powf(-0.089)).min(0.84);
    // the energy line from the scarp's crest at 40 m: the farthest debris is inside the line from the highest source
    let reach = 40.0 / hl;
    assert!(debris_x - 40.0 <= reach + 2.0 * dx, "run-out {} within the energy line {reach}", debris_x - 40.0);
}

/// The bedrock's rocks are carried into the sediment with their own composition, and where two rocks' rivers meet the deposit
/// holds both: the ledger per rock and the cover by rock agree to the unit.
#[test]
fn eroded_material_keeps_the_composition_of_its_rock() {
    let mut p = hill(40, 16.0);
    let mut cl = Climate::uniform(p.len(), G22, 0.4, 283.0);
    for u in cl.uplift_m_yr.iter_mut() {
        *u = 3.0e-4;
    }
    for k in 0..p.len() {
        if p.fixed[k] {
            cl.uplift_m_yr[k] = 0.0;
        }
    }
    p.refresh();
    let mut par = Params::world(G22);
    par.channel_scale = 0.05;
    let mut e = Erosion::new(p, cl, par);
    e.run_years(60_000.0, 1000.0);
    let b = e.patch.balance();
    assert!(b.exact(), "{:?}", b.residual);
    // the cover by rock: both rocks present, granite (tag 0) in its half and basalt (1) in its half, and some of each carried across
    let cov = e.patch.cover_by_rock_kg();
    println!("[erosion] composition: cover by rock {:?}; released {:?}; dissolved {:?}", cov, e.patch.books.released.iter().map(|&u| u as f64 * UNIT_KG).collect::<Vec<_>>(), e.patch.books.dissolved.iter().map(|&u| u as f64 * UNIT_KG).collect::<Vec<_>>());
    let n = e.patch.nx;
    let (mut g_in_b_half, mut b_in_g_half) = (0i64, 0i64);
    for k in 0..e.patch.len() {
        let i = k % n;
        for c in 0..NC {
            if i >= n / 2 {
                g_in_b_half += e.patch.cov[k * NSP + c];
            } else {
                b_in_g_half += e.patch.cov[k * NSP + NC + c];
            }
        }
    }
    println!("[erosion] composition: granite grains lying on basalt ground {:.3e} kg, basalt grains on granite ground {:.3e} kg", g_in_b_half as f64 * UNIT_KG, b_in_g_half as f64 * UNIT_KG);
    assert!(g_in_b_half > 0 || b_in_g_half > 0, "grains crossed the rocks' boundary and kept their composition");
    // dissolved mass by rock is only the silicates' share (granite 8 %, basalt 0 here)
    assert!(e.patch.books.dissolved[0] > 0 && e.patch.books.dissolved[1] == 0);
}

/// A beach and the waves that come in at an angle: the sand is carried along the shore toward where the waves are going, piles
/// against a groin, and none is made or lost.
#[test]
fn waves_carry_beach_sand_along_the_shore_to_a_groin() {
    use crate::world::erosion::coast::{self, Waves};
    // shore along y: land east (x large), sea west; the beach slopes from the berm down to the sea
    let (nx, ny, dx) = (40usize, 80usize, 8.0);
    let mut p = Patch::new(nx, ny, dx, 0.0, 0.0);
    for f in p.fixed.iter_mut() {
        *f = false;
    }
    let t = p.rock_tag(&RockInfo::plain("shelf", 2650.0, 0.0, [0.0, 1.0, 0.0])) as usize;
    for j in 0..ny {
        for i in 0..nx {
            let k = j * nx + i;
            p.rock[k] = t as u8;
            p.zb[k] = -8.0 + 0.05 * (i as f64 * dx) / 1.0 * 0.5; // a gentle shelf rising to the east
        }
    }
    // the groin: the south end is a wall of fixed nodes
    for i in 0..nx {
        p.fixed[(ny - 1) * nx + i] = true;
    }
    p.sea_m = 0.0;
    // sand over the shoreface in the middle stretch
    for j in 10..40 {
        for i in 0..nx {
            let k = j * nx + i;
            let z = p.zb[k];
            if z > -6.0 && z < 3.0 {
                let units = (1.5 / p.inv_bulk(t * NC + SAND)) as i64;
                p.put(k, t * NC + SAND, units);
            }
        }
    }
    p.refresh();
    p.start_books();
    let (_hs, _tp) = coast::fetch_waves(8.0, Some(100_000.0), G22);
    let waves = Waves { hs0: 1.5, tp: 7.0, dir: 0.0f64 + 0.6 }; // travelling east and a little south: toward the land, oblique
    let cp = coast::CoastParams { gravity: G22, waves, rho_w: 1000.0, rho_s: 2650.0, max_sub: 300_000 };
    let cy0: f64 = (0..p.len()).map(|k| p.class_units(k, SAND) as f64 * (k / nx) as f64).sum::<f64>() / (0..p.len()).map(|k| p.class_units(k, SAND) as f64).sum::<f64>();
    let m0 = p.cover_kg();
    let st = coast::step(&mut p, &cp, 0.5);
    let cy1: f64 = (0..p.len()).map(|k| p.class_units(k, SAND) as f64 * (k / nx) as f64).sum::<f64>() / (0..p.len()).map(|k| p.class_units(k, SAND) as f64).sum::<f64>();
    println!("[erosion] coast: sand moved {:.3e} kg in {} substeps; centroid along the shore {cy0:.2} -> {cy1:.2} nodes; mass {m0:.4e} -> {:.4e} (exported {:.3e} kg)", st.moved_kg, st.substeps, p.cover_kg(), p.books.exported.iter().sum::<i64>() as f64 * UNIT_KG);
    assert!(p.balance().exact());
    assert!(st.moved_kg > 0.0 && cy1 > cy0, "the sand goes the way the waves do along the shore (south): {cy0} -> {cy1}");
    // the CERC number itself: Hb, ab and Q for these waves
    let (hb, ab) = coast::breaker(1.5, 7.0, 0.6, G22);
    let q = coast::cerc_m3_s(hb, ab, G22, 2650.0, 1000.0, POROSITY[SAND]);
    println!("[erosion] coast: breaker {hb:.2} m at {:.1} deg, CERC {q:.4} m3/s = {:.0} m3/yr", ab.to_degrees(), q * YEAR_S);
    assert!(hb > 1.0 && hb < 3.0 && q > 0.0);
}

// ---------------------------------------------------------------------------------------------------------------------
// flow routing: D-infinity against D8 (Tarboton 1997; `source notes: flow-routing.md`)
// ---------------------------------------------------------------------------------------------------------------------

fn tilted_plane_patch(n: usize, deg: f64, g: f64) -> Patch {
    let dx = 16.0;
    let th = deg.to_radians();
    let mut p = Patch::new(n, n, dx, 0.0, 0.0);
    for f in p.fixed.iter_mut() {
        *f = false;
    }
    for j in 0..n {
        p.fixed[j * n + n - 1] = true;
        p.fixed[(n - 1) * n + j] = true;
    }
    let mut r = rock_a();
    r.k = 1.0e-4;
    let t = p.rock_tag(&r);
    for j in 0..n {
        for i in 0..n {
            p.zb[j * n + i] = 50.0 + g * dx * ((n - 1 - i) as f64 * th.cos() + (n - 1 - j) as f64 * th.sin());
            p.rock[j * n + i] = t;
        }
    }
    p.sea_m = -1.0e9;
    p.refresh();
    p
}

/// Where the water from one node goes, as the direction (deg) of the centre of the flow where it leaves the patch (the east and south
/// edges), seen from the source: the flow's mean heading.
fn flow_heading_deg(rt: &route::Routing, p: &Patch, src: usize) -> f64 {
    let nn = p.len();
    let mut f = vec![0.0f64; nn];
    f[src] = 1.0;
    for &k in rt.order.iter().rev() {
        let k = k as usize;
        if f[k] == 0.0 {
            continue;
        }
        for (r, w, _) in rt.receivers(k) {
            f[r] += w * f[k];
        }
    }
    let (sx, sy) = ((src % p.nx) as f64, (src / p.nx) as f64);
    let (mut cx, mut cy, mut m) = (0.0, 0.0, 0.0);
    for k in 0..nn {
        if p.fixed[k] && f[k] > 0.0 {
            cx += f[k] * ((k % p.nx) as f64 - sx);
            cy += f[k] * ((k / p.nx) as f64 - sy);
            m += f[k];
        }
    }
    assert!(m > 0.999, "all of the flow leaves");
    (cy / m).atan2(cx / m).to_degrees()
}

/// On a plane at any bearing the water must go the way the plane falls. D8 sends it along one of eight directions (off by up to 22.5 deg,
/// every path ruler-straight); D-infinity keeps the heading to a few degrees.
#[test]
fn d_infinity_follows_a_plane_at_any_bearing_where_d8_does_not() {
    use crate::world::erosion::route::Scheme;
    let n = 61;
    let src = 4 * n + 4;
    let (mut e8, mut einf, mut emfd) = (0.0f64, 0.0f64, 0.0f64);
    let mut line = String::new();
    for deg in [0.0, 6.0, 11.0, 17.0, 22.5, 28.0, 34.0, 40.0, 45.0] {
        let p = tilted_plane_patch(n, deg, 0.1);
        let z = vec![0.0; p.len()];
        let h = |s: Scheme| flow_heading_deg(&route::route_with(&p, &z, 1.0, s), &p, src);
        let (h8, hi, hm) = (h(Scheme::D8), h(Scheme::DInf), h(Scheme::Mfd { exponent: 1.1 }));
        e8 = e8.max((h8 - deg).abs());
        einf = einf.max((hi - deg).abs());
        emfd = emfd.max((hm - deg).abs());
        line += &format!(" {deg:.1}: D8 {h8:.1} D-inf {hi:.1} MFD1.1 {hm:.1};");
    }
    println!("[erosion] heading of the flow from a point on a plane (true bearing: heading by scheme):{line}");
    println!("[erosion] worst heading error over the bearings: D8 {e8:.1} deg, D-infinity {einf:.1} deg, MFD (Freeman 1.1) {emfd:.1} deg");
    assert!(e8 > 15.0, "D8's grid bias is the octant's width: {e8}");
    // Tarboton's partition is by angle, so the mean heading of a plane's flow is atan(psi / 45 deg), not psi: up to 4 deg off, against D8's 17
    assert!(einf < 5.0 && einf < 0.3 * e8, "D-infinity keeps the heading: {einf} against D8 {e8}");
}

/// A smooth rolling ground (random waves) with a tilt: its drainage has no preferred direction, so a router that has none puts a
/// channel's flow along a grid direction no more often than chance; D8 puts it there always.
fn rolling_ground(n: usize) -> Patch {
    let dx = 16.0;
    let mut p = Patch::new(n, n, dx, 0.0, 0.0);
    for f in p.fixed.iter_mut() {
        *f = false;
    }
    for j in 0..n {
        p.fixed[j * n + n - 1] = true;
        p.fixed[(n - 1) * n + j] = true;
    }
    let mut r = rock_a();
    r.k = 1.0e-4;
    let t = p.rock_tag(&r);
    let waves: Vec<(f64, f64, f64, f64)> = (0..14)
        .map(|m| {
            let a = hash01(m, 1, 5) * std::f64::consts::TAU;
            let lam = 250.0 + 700.0 * hash01(m, 2, 5);
            (a.cos() * std::f64::consts::TAU / lam, a.sin() * std::f64::consts::TAU / lam, 12.0 * (0.4 + hash01(m, 3, 5)), hash01(m, 4, 5) * std::f64::consts::TAU)
        })
        .collect();
    for j in 0..n {
        for i in 0..n {
            let (x, y) = (i as f64 * dx, j as f64 * dx);
            let mut z = 40.0 + 0.05 * ((n - 1 - i) as f64 * dx + (n - 1 - j) as f64 * dx);
            for &(kx, ky, a, ph) in &waves {
                z += a * (kx * x + ky * y + ph).cos();
            }
            p.zb[j * n + i] = z;
            p.rock[j * n + i] = t;
        }
    }
    p.sea_m = -1.0e9;
    p.refresh();
    p
}

#[test]
fn channels_on_a_rolling_ground_are_not_aligned_to_the_grid_under_d_infinity() {
    use crate::world::erosion::route::Scheme;
    let p = rolling_ground(120);
    let z = vec![1.0e-9; p.len()];
    let near_grid = |rt: &route::Routing| -> (f64, usize) {
        let (mut near, mut tot) = (0usize, 0usize);
        for k in 0..p.len() {
            if !rt.chan[k] || rt.nrec(k) == 0 || p.fixed[k] || rt.still[k] {
                continue;
            }
            // the heading of the node's flow: the share-weighted mean of its receivers' directions
            let (mut hx, mut hy) = (0.0, 0.0);
            for (r, w, _) in rt.receivers(k) {
                let (dx, dy) = ((r % p.nx) as f64 - (k % p.nx) as f64, (r / p.nx) as f64 - (k / p.nx) as f64);
                let l = dx.hypot(dy);
                hx += w * dx / l;
                hy += w * dy / l;
            }
            let ang = hy.atan2(hx).to_degrees().rem_euclid(45.0);
            let off = ang.min(45.0 - ang);
            tot += 1;
            if off < 5.0 {
                near += 1;
            }
        }
        (near as f64 / tot.max(1) as f64, tot)
    };
    let (f8, n8) = near_grid(&route::route_with(&p, &z, 0.02, Scheme::D8));
    let (finf, ninf) = near_grid(&route::route_with(&p, &z, 0.02, Scheme::DInf));
    println!("[erosion] channel nodes whose flow lies within 5 deg of a grid direction: D8 {:.0} % of {n8}, D-infinity {:.0} % of {ninf} (chance: 22 %)", 100.0 * f8, 100.0 * finf);
    assert!(f8 > 0.99 && finf < 0.45, "D8 {f8} D-inf {finf}");
}

/// Whatever the scheme, the books stay exact: a flood over the rolling ground, in each, balances to the unit, and what the rivers carry
/// is the same sediment (the share dropped and the share left differ by scheme, the mass does not).
#[test]
fn every_routing_scheme_keeps_the_books_exact() {
    use crate::world::erosion::route::Scheme;
    for scheme in [Scheme::D8, Scheme::DInf, Scheme::Mfd { exponent: 1.1 }, Scheme::Mfd { exponent: 5.0 }] {
        let mut p = rolling_ground(70);
        // cover everywhere, then a hard rain
        for k in 0..p.len() {
            if !p.fixed[k] {
                crate::world::erosion::ground::fill_cover(&mut p, k, 0, 0.5);
            }
        }
        let mut cl = Climate::uniform(p.len(), G22, 0.5, 283.0);
        cl.uplift_m_yr.iter_mut().for_each(|u| *u = 1.0e-4);
        let mut par = Params::world(G22);
        par.routing = scheme;
        par.channel_scale = 0.02;
        let mut e = Erosion::new(p, cl, par);
        e.run_years(4000.0, 500.0);
        e.run_event(3600.0 * 3.0, 300.0, 300.0);
        let b = e.patch.balance();
        println!("[erosion] {scheme:?}: residual {:?}, exported {:.3e} kg, bedrock cut {:.3e} kg", b.residual, e.patch.books.exported.iter().sum::<i64>() as f64 * UNIT_KG, e.patch.books.released.iter().sum::<i64>() as f64 * UNIT_KG);
        assert!(b.exact(), "{scheme:?}: {:?}", b.residual);
    }
}


// ---------------------------------------------------------------------------------------------------------------------
// the coast: longshore transport in full (no substep cap), bounded by the surf zone and the berm
// ---------------------------------------------------------------------------------------------------------------------

/// A straight shore along y, land to the east, in nodes of 8 m, with the world's own beach (`voxel.rs`): Dean's profile under the sea, the
/// foreshore at 0.1 over it, to the berm; the sand `sand_m` thick over a bed that follows it.
fn straight_beach(ny: usize, sand_m: f64) -> (Patch, usize) {
    use crate::world::voxel::{dean_a, BERM_M, FORESHORE};
    let (nx, dx) = (60usize, 8.0);
    let i0 = 40usize;
    let mut p = Patch::new(nx, ny, dx, 0.0, 0.0);
    for f in p.fixed.iter_mut() {
        *f = false;
    }
    let t = p.rock_tag(&RockInfo::plain("shelf", 2650.0, 0.0, [0.0, 1.0, 0.0])) as usize;
    for j in 0..ny {
        for i in 0..nx {
            let k = j * nx + i;
            p.rock[k] = t as u8;
            let x = (i as f64 - i0 as f64) * dx;
            let surface = if x <= 0.0 { -dean_a() * (-x).powf(2.0 / 3.0) } else { (FORESHORE * x).min(BERM_M) };
            p.zb[k] = surface - sand_m;
            let units = (sand_m / p.inv_bulk(t * NC + SAND)) as i64;
            p.put(k, t * NC + SAND, units);
        }
    }
    p.sea_m = 0.0;
    p.refresh();
    p.start_books();
    (p, t)
}

/// The longshore transport is the CERC number: the sand that goes through a line across the shore in a year is Q (here from a beach long
/// enough that supply never fails), at a step of a quarter year, and the scheme takes a handful of substeps, not 100,000.
#[test]
fn longshore_transport_through_a_section_is_the_cerc_flux_at_any_step() {
    use crate::world::erosion::coast::{self, Waves};
    let ny = 400usize;
    let waves = Waves { hs0: 0.9, tp: 5.0, dir: 0.45 };
    let cp = coast::CoastParams { gravity: G22, waves, rho_w: 1000.0, rho_s: 2650.0, max_sub: 1_000_000 };
    let (hb, ab) = coast::breaker(waves.hs0, waves.tp, 0.45, G22);
    let q_m3_s = coast::cerc_m3_s(hb, ab, G22, 2650.0, 1000.0, POROSITY[SAND]);
    let mut results = Vec::new();
    for (steps, dt) in [(1usize, 0.04f64), (4, 0.01)] {
        let (mut p, _) = straight_beach(ny, 3.0);
        let mid = ny / 2;
        // sand that crossed the line j = mid (southward): the flux of a longshore run is the change of the mass south of it
        let south = |p: &Patch| -> f64 { (mid..ny).map(|j| (0..p.nx).map(|i| p.class_units(j * p.nx + i, SAND) as f64).sum::<f64>()).sum::<f64>() * UNIT_KG };
        let s0 = south(&p);
        let mut subs = 0;
        for _ in 0..steps {
            let st = coast::step(&mut p, &cp, dt);
            subs += st.substeps;
        }
        // the supply end at the south (a groin: the last rows are held) and the north (no inflow) take part; count the flow through the middle
        // as the change of the sand south of the line plus what left at the south edge
        let gained = south(&p) - s0 + p.books.exported.iter().sum::<i64>() as f64 * UNIT_KG;
        let per_year = gained / (steps as f64 * dt) / (2650.0 * (1.0 - POROSITY[SAND]));
        println!("[erosion] longshore {steps} steps of {dt} yr: {subs} substeps; through the middle of the beach {per_year:.3e} m3/yr (CERC {:.3e} m3/yr); exact {}", q_m3_s * YEAR_S, p.balance().exact());
        assert!(p.balance().exact());
        results.push(per_year);
    }
    // the same transport at both steps, and the CERC number within the surf zone's share (the active band holds the sand it can carry)
    let (a, b) = (results[0], results[1]);
    assert!((a - b).abs() < 0.15 * a.max(b), "one step or five: {a} against {b}");
    assert!(a > 0.4 * q_m3_s * YEAR_S && a < 1.3 * q_m3_s * YEAR_S, "the flux is CERC's: {a} against {}", q_m3_s * YEAR_S);
}

/// A beach cannot be emptied below the depth the surf stirs, nor piled above the berm: the first pass emptied a 29 m wedge to -29 m and
/// heaped 35 m on the node where the chain ended.
#[test]
fn a_beach_is_bounded_by_the_surf_zone_and_the_berm() {
    use crate::world::erosion::coast::{self, Waves};
    let waves = Waves { hs0: 0.9, tp: 5.0, dir: 0.5 };
    let cp = coast::CoastParams { gravity: G22, waves, rho_w: 1000.0, rho_s: 2650.0, max_sub: 1_000_000 };
    // a thick wedge of sand (29 m) under the shore, a groin of held nodes at the south
    let (mut p, _) = straight_beach(120, 29.0);
    for i in 0..p.nx {
        p.fixed[(p.ny - 1) * p.nx + i] = true;
    }
    let base: Vec<f64> = p.surfaces().to_vec();
    let (hb0, _) = coast::breaker(waves.hs0, waves.tp, 0.0, G22);
    let (floor, crest) = (-hb0 / coast::GAMMA_B, crate::world::voxel::BERM_M);
    for _ in 0..24 {
        coast::step(&mut p, &cp, 0.25);
    }
    let dz: Vec<f64> = (0..p.len()).map(|k| p.surface(k) - base[k]).collect();
    let (mn, mx) = dz.iter().fold((f64::MAX, f64::MIN), |a, &d| (a.0.min(d), a.1.max(d)));
    // nodes that were in the surf zone may lose sand only down to the floor; nodes may gain only up to the crest
    let mut worst_low = 0.0f64;
    let mut worst_high = 0.0f64;
    for k in 0..p.len() {
        if p.fixed[k] {
            continue;
        }
        if base[k] >= floor && p.surface(k) < floor {
            worst_low = worst_low.max(floor - p.surface(k));
        }
        if p.surface(k) > crest && p.surface(k) > base[k] + 1.0e-6 {
            worst_high = worst_high.max(p.surface(k) - crest);
        }
    }
    println!("[erosion] beach of 29 m of sand, 6 yr of waves: change {mn:.2} to {mx:.2} m; lowest below the surf floor {worst_low:.2} m, highest over the crest {worst_high:.2} m; exact {}", p.balance().exact());
    assert!(p.balance().exact());
    assert!(worst_low < 1.0e-6 + 1.0e-3 && worst_high < 0.05, "bounded: {worst_low} {worst_high}");
    assert!(mn > -4.0 && mx < 4.0, "no 27 m hole and no 35 m heap: {mn} {mx}");
}



/// The fine ground's own threshold settle (`fine::settle_threshold`, Godunov's eikonal) is a fixed point of the failure test: ground made
/// by it does not fail. (The steepest of eight neighbour differences cannot say so: a diagonal slope reads 8 % low; the facet gradient reads
/// the fine ground 3.4 % over on seed 22's valley, `realm_slopes`.)
#[test]
fn the_fine_grounds_threshold_settle_is_a_fixed_point_of_the_failure_test() {
    let (n, dx) = (80usize, 16.0);
    let mut z: Vec<f64> = (0..n * n).map(|k| 400.0 * hash01(k % n, k / n, 9) + 30.0 * (((k % n) as f64) * 0.11).sin() * (((k / n) as f64) * 0.07).cos()).collect();
    let mut fixed = vec![false; n * n];
    for i in 0..n {
        for &k in &[i, (n - 1) * n + i, i * n, i * n + n - 1] {
            fixed[k] = true;
            z[k] = 0.0;
        }
    }
    fine::settle_threshold(&mut z, &fixed, n);
    let mut p = Patch::new(n, n, dx, 0.0, 0.0);
    let t = p.rock_tag(&rock_a()) as usize;
    for k in 0..n * n {
        p.zb[k] = z[k];
        p.rock[k] = t as u8;
        p.fixed[k] = fixed[k];
    }
    p.sea_m = -1.0e9;
    p.refresh();
    p.start_books();
    let gmax = crate::world::erosion::slope::max_gradient(&p, &route::route(&p, &vec![0.0; p.len()], 1.0));
    let sp = Params::world(G22).slope;
    let st = crate::world::erosion::slope::relax(&mut p, &sp, &|_| 0.0);
    println!("[erosion] ground settled by the fine ground's own threshold (tan 32 deg = {:.4}): steepest gradient {gmax:.4}; failures: {} slides, {} falls", fine::S_CRIT, st.cover_slides, st.rock_falls);
    // (the eikonal's discrete gradient reads up to a couple of percent over its own threshold where one axis is shallow: 2.1 % here)
    assert!(gmax <= fine::S_CRIT * 1.03, "the settle is at the threshold: {gmax}");
    assert!(st.rock_falls == 0 && st.cover_slides == 0 && p.balance().exact(), "and stands: {st:?}");
    // and a bump of a few metres on it does fail, and the books close
    let k = (n / 2) * n + n / 2;
    p.cut_bedrock(k, -p.units_of_lowering(k, -6.0));
    p.refresh();
    let st2 = crate::world::erosion::slope::relax(&mut p, &sp, &|_| 0.0);
    assert!(st2.rock_falls > 0 && p.balance().exact());
}

/// The memo of the karst chemistry gives the same lowering as the chemistry (the first pass spent 3 s of 3.7 s a step recomputing it).
#[test]
fn the_karst_memo_gives_the_chemistrys_own_lowering() {
    use crate::world::erosion::solute;
    let memo = solute::CeqCache::default();
    let mut worst = 0.0f64;
    for t in (2600..3000).step_by(7) {
        let t_k = f64::from(t) / 10.0 + 0.0037;
        let direct = solute::karst_lowering_m_yr(0.4, t_k, 2.5e-4, solute::S_SURFACE);
        let cached = memo.karst_lowering_m_yr(0.4, t_k, 2.5e-4, solute::S_SURFACE);
        worst = worst.max(((cached - direct) / direct).abs());
        // a second call is the memo
        assert_eq!(cached, memo.karst_lowering_m_yr(0.4, t_k, 2.5e-4, solute::S_SURFACE));
    }
    println!("[erosion] karst memo: worst relative difference from the chemistry over 260-300 K {worst:.2e}");
    assert!(worst < 2.0e-3, "{worst}");
}

// ---------------------------------------------------------------------------------------------------------------------
// the failure cascade: its cost grows with the ground that moves
// ---------------------------------------------------------------------------------------------------------------------

/// Rolling hills steepened past the threshold (every size the same ground in its statistics), with cover on it.
fn steep_hills(n: usize) -> Patch {
    let mut p = rolling_ground(n);
    // lift the relief 3x about the mean tilt so slopes pass tan 32 deg in many places
    let tilt = |i: usize, j: usize| 40.0 + 0.05 * ((n - 1 - i) as f64 * 16.0 + (n - 1 - j) as f64 * 16.0);
    for j in 0..n {
        for i in 0..n {
            let k = j * n + i;
            p.zb[k] = tilt(i, j) + 3.0 * (p.zb[k] - tilt(i, j));
        }
    }
    p.refresh();
    for k in 0..p.len() {
        if !p.fixed[k] {
            crate::world::erosion::ground::fill_cover(&mut p, k, 0, 0.4);
        }
    }
    p.start_books();
    p
}

#[test]
fn the_failure_cascade_costs_the_ground_that_moves_not_the_size_of_the_patch() {
    let sp = Params::world(G22).slope;
    let mut per_node: Vec<f64> = Vec::new();
    for n in [64usize, 128, 256] {
        let mut p = steep_hills(n);
        let t0 = std::time::Instant::now();
        let st = crate::world::erosion::slope::relax(&mut p, &sp, &|_| 0.0);
        let ms = t0.elapsed().as_secs_f64() * 1e3;
        let nodes = (n * n) as f64;
        println!("[erosion] failure cascade on {n}x{n} ({} nodes): {} passes, {} slides, {} falls, {} nodes passed by debris; {:.1} ms = {:.2} us a node; exact {}", n * n, st.passes, st.cover_slides, st.rock_falls, st.pops, ms, ms * 1e3 / nodes, p.balance().exact());
        assert!(p.balance().exact());
        assert!(st.rock_falls > 0, "the hills are over the threshold");
        per_node.push((st.cover_slides + st.rock_falls) as f64 / nodes);
        per_node.push(st.pops as f64 / nodes);
    }
    // the work a node costs (judgements, debris passes) is the same at every size within a factor of two
    let (w_small, w_big) = (per_node[1], per_node[5]);
    let (p_small, p_big) = (per_node[0], per_node[4]);
    assert!(w_big < 2.0 * w_small + 0.5 && p_big < 2.0 * p_small + 0.1, "near linear: pops a node {w_small:.2} -> {w_big:.2}, failures a node {p_small:.2} -> {p_big:.2}");
}


// ---------------------------------------------------------------------------------------------------------------------
// the step: failure a state, the rivers carry its debris in the step (`docs/WORLD-EROSION.md` 2, 11)
// ---------------------------------------------------------------------------------------------------------------------

/// THE FAILURE IS A STATE. One relaxation takes ground past its threshold to it; a second, at no time, moves nothing (judgment: under 1e-3
/// of the first; measured 0): the cascade re-judges every neighbour of a failure at once, so a bank's retreat climbs its slope in the one
/// relaxation and no failure is left for the next step to find.
#[test]
fn a_failure_relaxation_is_a_state_a_second_one_moves_nothing() {
    let sp = Params::world(G22).slope;
    let mut p = steep_hills(96);
    let st1 = crate::world::erosion::slope::relax(&mut p, &sp, &|_| 0.0);
    let st2 = crate::world::erosion::slope::relax(&mut p, &sp, &|_| 0.0);
    println!("[erosion] failure as a state: the first relaxation moved {:.3e} kg (depth {}), the second {:.3e} kg ({} slides, {} falls)", st1.moved_kg, st1.passes, st2.moved_kg, st2.cover_slides, st2.rock_falls);
    assert!(st1.moved_kg > 0.0 && st1.rock_falls > 0);
    assert!(st2.moved_kg <= 1.0e-3 * st1.moved_kg, "the second relaxation moved {} of {}", st2.moved_kg, st1.moved_kg);
    assert!(p.balance().exact());
}

/// A bank that fails into a river feeds the river (Burbank et al. 1996; Larsen & Montgomery 2012): with the channels given, the debris that
/// runs into a channel is handed to the river and none of it is laid in the channel; carried by the sweep, the books close to the unit.
#[test]
fn debris_that_runs_into_a_channel_is_handed_to_the_river() {
    use crate::world::erosion::slope::{self, Debris};
    let (n, dx) = (48usize, 16.0);
    let mut p = Patch::new(n, n, dx, 0.0, 0.0);
    let t = p.rock_tag(&rock_a());
    // a valley along x falling to the outlet at i = n - 1: its floor at row n/2, its sides at gradient 1.0 (45 deg, past tan 32)
    for j in 0..n {
        for i in 0..n {
            let k = j * n + i;
            let side = (j as f64 - (n / 2) as f64).abs() * dx;
            p.zb[k] = 30.0 + 0.02 * (n - 1 - i) as f64 * dx + 1.0 * side.min(12.0 * dx);
            p.rock[k] = t;
        }
    }
    p.sea_m = -1.0e9;
    p.refresh();
    p.start_books();
    let rt = route::route(&p, &vec![0.5 / YEAR_S; n * n], 1.0);
    let floor: Vec<usize> = (1..n - 1).map(|i| (n / 2) * n + i).collect();
    assert!(floor.iter().all(|&k| rt.chan[k]), "the floor is a channel");
    let sp = Params::world(G22).slope;
    let mut d = Debris::new(n * n);
    let st = slope::relax_into(&mut p, &sp, &|_| 0.0, Some(&rt.chan), &mut d);
    let laid_in_channels: i64 = (0..n * n).filter(|&k| rt.chan[k] && !p.fixed[k]).map(|k| p.cover_units(k)).sum();
    println!("[erosion] banks into a river: {:.3e} kg failed, {:.3e} kg handed to the river, {laid_in_channels} units laid in channels", st.moved_kg, d.total_units() as f64 * UNIT_KG);
    assert!(st.rock_falls > 0 && d.total_units() > 0);
    assert_eq!(laid_in_channels, 0, "nothing is laid in a channel");
    let fp = fluvial::FluvialParams { gravity: G22, m: 0.4, h_star: 0.1, transport: true, incise: false, bedrock_factor: 1.0, bins: fluvial::FlowBins::climate_default(fluvial::shape_of_runoff(0.5)) };
    let shed = fluvial::Shed { supply: vec![[0; NC]; n * n], rock: vec![0; n * n] };
    let mut fs = fluvial::FluvialStats::default();
    fluvial::carry(&mut p, &rt, &fp, 1000.0, &shed, Some(&d), &mut fs);
    println!("[erosion] banks into a river: the sweep carried it, {:.3e} kg left over the outlet, {:.3e} kg laid down", fs.exported_kg, fs.dropped_kg);
    assert!(fs.exported_kg > 0.0 && p.balance().exact());
}

/// The ground stands under its failure rule at the end of every step: a relaxation after any step of the engine moves nothing.
#[test]
fn the_ground_stands_under_its_failure_rule_at_the_end_of_every_step() {
    let mut p = steep_hills(64);
    p.refresh();
    let mut cl = Climate::uniform(p.len(), G22, 0.6, 283.0);
    for k in 0..p.len() {
        cl.uplift_m_yr[k] = if p.fixed[k] { 0.0 } else { 2.0e-4 };
    }
    let mut par = Params::world(G22);
    par.on.wind = false;
    par.on.waves = false;
    let mut e = Erosion::new(p, cl, par);
    let mut worst = 0.0f64;
    for (s, dt) in [100_000.0, 500.0, 10_000.0, 2_000.0, 100_000.0].iter().enumerate() {
        e.step(*dt);
        let mut q = e.patch.clone();
        let st = crate::world::erosion::slope::relax(&mut q, &e.params.slope, &|_| 0.0);
        println!("[erosion] after step {s} ({dt} yr): failure {:.3e} kg, joint rounds {}, a relaxation now moves {:.3e} kg", e.last.fail.moved_kg, e.last.joint_rounds, st.moved_kg);
        worst = worst.max(st.moved_kg);
    }
    assert!(worst == 0.0, "the ground stands: {worst} kg failed after a step");
    assert!(e.patch.balance().exact());
}


/// A step is its rounds (EROSION v2, `Erosion::step`): 2 kyr at one 2 kyr step and at eight 250 yr steps leave the same ground, bit for
/// bit, with every law on (the rivers re-routed in each round), and the books exact in both. So the engine's step dependence is gone at
/// any step that is whole rounds; what is left is the round's own length (`docs/WORLD-EROSION.md` 11).
#[test]
fn a_step_is_the_same_as_its_rounds() {
    let mk = || {
        let mut p = steep_hills(48);
        p.refresh();
        let mut cl = Climate::uniform(p.len(), G22, 0.6, 283.0);
        for kk in 0..p.len() {
            cl.uplift_m_yr[kk] = if p.fixed[kk] { 0.0 } else { 2.0e-4 };
        }
        Erosion::new(p, cl, Params::world(G22))
    };
    let (mut a, mut b) = (mk(), mk());
    a.step(2_000.0);
    for _ in 0..8 {
        b.step(250.0);
    }
    let diff = (0..a.patch.len()).map(|kk| (a.patch.surface(kk) - b.patch.surface(kk)).abs()).fold(0.0, f64::max);
    println!("[erosion] 2 kyr as one step ({} rounds) and as eight 250 yr steps: largest difference {diff:e} m; failure {:.3e} and {:.3e} kg", a.last.joint_rounds, a.last.fail.moved_kg, b.last.fail.moved_kg);
    assert_eq!(a.last.joint_rounds, 8);
    assert!(diff == 0.0, "the step and its rounds differ by {diff} m");
    assert!(a.patch.balance().exact() && b.patch.balance().exact());
}

/// The rate audit (EROSION v3, `StepStats::rock`): the bedrock each law took in a step, summed, is the bedrock's own change less what the
/// uplift added, to rounding (every `cut_bedrock` is counted once, under the law that made it), and no law but the uplift adds rock.
#[test]
fn the_rate_audit_splits_the_bedrocks_change_by_law_exactly() {
    let mut p = steep_hills(48);
    p.refresh();
    let mut cl = Climate::uniform(p.len(), G22, 0.6, 268.0);
    for kk in 0..p.len() {
        cl.uplift_m_yr[kk] = if p.fixed[kk] { 0.0 } else { 2.0e-4 };
    }
    let mut e = Erosion::new(p, cl, Params::world(G22));
    let a = e.patch.cell_area();
    let zb0 = e.patch.zb.clone();
    let mut sum = crate::world::erosion::LawRock::default();
    for dt in [250.0, 1_750.0, 10_000.0] {
        e.step(dt);
        let r = e.last.rock;
        for v in [r.incision, r.soil, r.dissolution, r.frost, r.failure, r.waves, r.creep_cover, r.uplift] {
            assert!(v >= 0.0, "a law's volume is not negative: {r:?}");
        }
        sum.uplift += r.uplift;
        sum.incision += r.incision;
        sum.soil += r.soil;
        sum.dissolution += r.dissolution;
        sum.frost += r.frost;
        sum.failure += r.failure;
        sum.waves += r.waves;
    }
    let bed: f64 = (0..e.patch.len()).map(|k| (e.patch.zb[k] - zb0[k]) * a).sum();
    let laws = sum.incision + sum.soil + sum.dissolution + sum.frost + sum.failure + sum.waves;
    let miss = (bed - (sum.uplift - laws)).abs() / laws.max(1.0);
    println!("[erosion] audit over 12 kyr, m3: uplift {:.4e} incision {:.4e} soil {:.4e} dissolution {:.4e} frost {:.4e} failure {:.4e}; bedrock change {:.4e} vs uplift - laws {:.4e} (relative miss {miss:.1e})", sum.uplift, sum.incision, sum.soil, sum.dissolution, sum.frost, sum.failure, bed, sum.uplift - laws);
    assert!(miss < 1.0e-9, "the laws' volumes add up to the bedrock's change: {miss}");
    assert!(sum.dissolution == 0.0 && sum.incision > 0.0 && sum.soil > 0.0 && sum.failure > 0.0 && sum.frost > 0.0);
    assert!(e.patch.balance().exact());
}

/// v9's uplift weights (`fine::v9_weights`, the cubic B-spline): never below zero, summing to one, and the field they lay is continuous with
/// its slope across a cell's border (C2: the weights and their first differences agree from both sides), so no step between cells.
#[test]
fn v9_uplift_weights_are_a_partition_of_unity_and_smooth_across_cell_borders() {
    let mut worst_sum = 0.0f64;
    for q in 0..=1000 {
        let w = fine::v9_weights(q as f64 / 1000.0);
        assert!(w.iter().all(|&x| x >= 0.0), "a weight below zero at {q}");
        worst_sum = worst_sum.max((w.iter().sum::<f64>() - 1.0).abs());
    }
    // at the border (t -> 1 from the left, t = 0 from the right, the cells shifted by one): the weights and their slopes match
    let (h, a, b) = (1.0e-6, fine::v9_weights(1.0 - 1.0e-6), fine::v9_weights(0.0));
    let (a2, b2) = (fine::v9_weights(1.0 - 2.0e-6), fine::v9_weights(1.0e-6));
    let mut jump = 0.0f64;
    let mut slope_jump = 0.0f64;
    for c in 0..3 {
        jump = jump.max((a[c + 1] - b[c]).abs());
        slope_jump = slope_jump.max(((a[c + 1] - a2[c + 1]) / h - (b2[c] - b[c]) / h).abs());
    }
    println!("[erosion] v9 weights: sum off one by {worst_sum:.1e}, jump at a border {jump:.1e}, slope jump {slope_jump:.1e}");
    assert!(worst_sum < 1.0e-12 && jump < 1.0e-5 && slope_jump < 1.0e-3);
    assert!(a[0] < 1.0e-5 && b[3].abs() < 1.0e-12, "the cell leaving and the cell entering weigh nothing at the border");
}


// ---------------------------------------------------------------------------------------------------------------------
// the finished lanes: mechanics, makeup, grain (`erosion/wire.rs`)
// ---------------------------------------------------------------------------------------------------------------------

mod wiring {
    use super::*;
    use crate::world::chem::gems::Gem;
    use crate::world::chem::phase::Phase;
    use crate::world::chem::realm::Kind;
    use crate::world::erosion::wire::{self, GrainSync};
    use crate::world::geology::Rock;
    use crate::world::grain::{Cell, Domain, Grain, Ground};
    use crate::world::makeup::{BedRec, ColRec, CompId, Makeup, Strata};
    use crate::world::matter::{El, N_EL};
    use crate::world::mechanics::Mechanics;
    use crate::world::voxel::{rock_mat, Mat, AIR, REGOLITH};
    use std::sync::Arc;

    /// A small hand-made column (granite, basalt, limestone, mudstone, regolith), as the grain tests' toy world has.
    pub fn toy_strata() -> Strata {
        let bed = |kind: Kind, name: &str, thick: f64, grain: i8, phases: Vec<(Phase, i64)>, glass: [i64; N_EL]| BedRec {
            kind,
            meta: false,
            name: name.into(),
            thick_m: thick,
            porosity_pm: 50,
            grain_log2_um: grain,
            pore_water_mol: 1000,
            phases,
            glass,
            ..BedRec::default()
        };
        let mut glass = [0i64; N_EL];
        glass[El::Si as usize] = 5000;
        glass[El::O as usize] = 10000;
        glass[El::Mg as usize] = 800;
        let mut ore = [0.0; N_EL];
        ore[El::Cu as usize] = 2.0e6;
        let col = ColRec {
            at: (4, 4),
            beds: vec![
                bed(Kind::Intrusive, "granite", 2000.0, 9, vec![(Phase::Quartz, 4_000_000), (Phase::KFeldspar, 1_200_000), (Phase::Albite, 1_000_000), (Phase::Muscovite, 100_000)], [0; N_EL]),
                bed(Kind::Flow, "basalt", 300.0, 8, vec![(Phase::Anorthite, 500_000), (Phase::Diopside, 400_000), (Phase::Forsterite, 200_000)], glass),
                bed(Kind::Carbonate, "limestone", 200.0, 6, vec![(Phase::Calcite, 3_000_000)], [0; N_EL]),
                bed(Kind::Clastic, "mudstone", 100.0, 2, vec![(Phase::Illite, 300_000), (Phase::Quartz, 900_000)], [0; N_EL]),
                bed(Kind::Regolith, "regolith", 2.0, 4, vec![(Phase::Kaolinite, 10_000), (Phase::Quartz, 30_000)], [0; N_EL]),
            ],
            ore,
            salts: vec![],
            gems: vec![(Gem::Zircon, 5_000, 1.5)],
            ..ColRec::default()
        };
        Strata { seed: 22, grid_n: 8, area_m2: 1.0e6, cols: vec![col], ..Strata::default() }
    }

    /// A ground that is a function of position: granite under a 2 m regolith, a hill in the middle.
    pub struct HillGround {
        pub mk: Arc<Makeup>,
        pub granite: (Mat, CompId),
        pub soil: (Mat, CompId),
        pub air: (Mat, CompId),
    }

    pub const SOIL_M: f64 = 2.0;

    pub fn hill_z(x: f64, y: f64) -> f64 {
        let r2 = (x - 256.0).powi(2) + (y - 256.0).powi(2);
        20.0 + 40.0 * (-r2 / (2.0 * 35.0 * 35.0)).exp()
    }

    impl HillGround {
        pub fn new() -> HillGround {
            let mk = Arc::new(Makeup::new(toy_strata()));
            let granite = (rock_mat(Rock::Granite), mk.comp_at(rock_mat(Rock::Granite), 4500.0, 4500.0, -2000.0, 2000.0));
            let soil = (REGOLITH, mk.comp_at(REGOLITH, 4500.0, 4500.0, 0.0, 1.0));
            let air = (AIR, mk.fixed(AIR));
            HillGround { mk, granite, soil, air }
        }
    }

    impl Ground for HillGround {
        fn makeup(&self) -> &Makeup {
            &self.mk
        }
        fn domain(&self) -> Domain {
            Domain::of_metres([0.0, 0.0, -256.0], [512.0, 512.0, 256.0])
        }
        fn top_level(&self) -> i8 {
            9
        }
        fn world_id(&self) -> u64 {
            11
        }
        fn sample(&self, p: [f64; 3]) -> (Mat, CompId) {
            let g = hill_z(p[0], p[1]);
            if p[2] > g {
                self.air
            } else if p[2] > g - SOIL_M {
                self.soil
            } else {
                self.granite
            }
        }
        fn column_pieces(&self, x: f64, y: f64, z0: f64, z1: f64, splits: usize, out: &mut Vec<(f64, f64, Mat, CompId)>) {
            let g = hill_z(x, y);
            let mut cuts = vec![g, g - SOIL_M];
            for i in 1..splits.max(1) {
                cuts.push(z0 + (z1 - z0) * i as f64 / splits as f64);
            }
            cuts.retain(|&c| c > z0 && c < z1);
            cuts.sort_by(|a, b| a.total_cmp(b));
            cuts.push(z1);
            let mut a = z0;
            for b in cuts {
                if b - a < 1.0 / 32.0 {
                    continue;
                }
                let (m, k) = self.sample([x, y, (a + b) / 2.0]);
                out.push((a, b, m, k));
                a = b;
            }
        }
        fn hidden_detail(&self, lo: [f64; 3], hi: [f64; 3]) -> bool {
            let (mut gmin, mut gmax) = (f64::INFINITY, f64::NEG_INFINITY);
            for j in 0..3 {
                for i in 0..3 {
                    let g = hill_z(lo[0] + (hi[0] - lo[0]) * f64::from(i) / 2.0, lo[1] + (hi[1] - lo[1]) * f64::from(j) / 2.0);
                    gmin = gmin.min(g);
                    gmax = gmax.max(g);
                }
            }
            let slack = 0.1 * (hi[0] - lo[0]).max(hi[1] - lo[1]) + 0.5;
            hi[2] > gmin - SOIL_M - slack && lo[2] < gmax + slack
        }
    }

    /// The patch that is this world's ground over a window: granite bed, regolith cover, the loose bulk density the store's regolith has.
    pub fn hill_patch(gr: &HillGround, n: usize, x0: f64) -> (Patch, usize) {
        let mut p = Patch::new(n, n, 16.0, x0, x0);
        for f in p.fixed.iter_mut() {
            *f = false;
        }
        for i in 0..n {
            for &k in &[i, (n - 1) * n + i, i * n, i * n + n - 1] {
                p.fixed[k] = true;
            }
        }
        let mut info = RockInfo::plain("granite", 2650.0, RiverSet::default().k[Lith::Crystalline as usize], [0.2, 0.5, 0.3]);
        info.weather_diss = 0.0;
        let t = p.rock_tag(&info) as usize;
        let rho = gr.mk.comp(gr.soil.1).density;
        for c in 0..NC {
            p.set_bulk_density(t * NC + c, rho);
        }
        for k in 0..p.len() {
            let (x, y) = p.xy(k);
            p.zb[k] = hill_z(x, y) - SOIL_M;
            p.rock[k] = t as u8;
        }
        p.sea_m = -1.0e9;
        p.refresh();
        for k in 0..p.len() {
            crate::world::erosion::ground::fill_cover(&mut p, k, t, SOIL_M);
        }
        p.start_books();
        (p, t)
    }

    #[test]
    fn the_mechanics_lane_sets_the_covers_friction_and_each_rocks_threshold() {
        let g = 13.19;
        let mk = Makeup::new(toy_strata());
        let mech = Mechanics::new(&mk, g);
        let granite = mk.comp_at(rock_mat(Rock::Granite), 4500.0, 4500.0, -2000.0, 2000.0);
        let mud = mk.comps.iter().position(|c| c.name == "mudstone").expect("the toy column's mudstone") as CompId;
        let cs = wire::cover_strength(&mech, &mk, 4500.0, 4500.0, 0.0, granite);
        let deg = |t: f64| t.atan().to_degrees();
        println!("[wire] cover friction from the mechanics lane: gravel (rubble) {:.1} deg, sand {:.1} deg, fines (regolith) {:.1} deg; cohesion {:?} Pa", deg(cs.tan_phi[GRAVEL]), deg(cs.tan_phi[SAND]), deg(cs.tan_phi[FINES]), cs.cohesion_pa);
        assert!((deg(cs.tan_phi[SAND]) - crate::world::mechanics::REPOSE_SAND_DEG).abs() < 1e-9 && (deg(cs.tan_phi[FINES]) - crate::world::mechanics::REPOSE_SOIL_DEG).abs() < 1e-9 && (deg(cs.tan_phi[GRAVEL]) - crate::world::mechanics::REPOSE_RUBBLE_DEG).abs() < 1e-9);
        for (i, c) in mk.comps.iter().enumerate() {
            let pr = mech.props(i as CompId);
            if pr.ucs > 0.0 && c.name.len() < 40 {
                println!("[wire]   {:28} UCS {:6.1} MPa mi {:5.1}: rock mass friction at GSI 30 {:.1} deg, at 20 {:.1} deg", c.name, pr.ucs / 1e6, pr.mi, pr.rock_mass(30.0, 0.0).friction_deg, pr.rock_mass(20.0, 0.0).friction_deg);
            }
        }
        let (sg, sm) = (wire::rock_s_crit(mech.props(granite)), wire::rock_s_crit(mech.props(mud)));
        println!("[wire] threshold slope by the rock mass (GSI {}): the granite's bed {:.1} deg, the mudstone's {:.1} deg (landscape cap {:.1} deg)", wire::GSI_HILLSLOPE, deg(sg), deg(sm), deg(fine::S_CRIT));
        assert!(sg <= fine::S_CRIT + 1e-12 && sm <= sg + 1e-12 && sg > 0.3);
        // wired into a patch: the rock's own thresholds, and the cover's friction in the slope params
        let mut p2 = Patch::new(4, 4, 16.0, 0.0, 0.0);
        let ta = p2.rock_tag(&rock_a());
        let mut rb = rock_b();
        rb.name = "mudrock".to_string();
        let tb = p2.rock_tag(&rb);
        let mut par = Params::world(g);
        let sc = wire::wire_mechanics(&mut par, &mut p2, &[Rock::Granite, Rock::Shale], &mk, &mech, (4500.0, 4500.0), true);
        println!("[wire] wired into a patch: granite tag {} threshold {:.1} deg, shale tag {} {:.1} deg; the slope params' cover friction {:?} deg", ta, deg(p2.rocks[ta as usize].s_crit), tb, deg(p2.rocks[tb as usize].s_crit), par.slope.tan_phi.map(deg));
        assert!((p2.rocks[ta as usize].s_crit - fine::S_CRIT).abs() < 1e-12 && p2.rocks[tb as usize].s_crit < 0.4 && sc.len() == 2);
        assert!((deg(par.slope.tan_phi[SAND]) - 34.0).abs() < 1e-9);
        // and the engine uses them: sand piled at 36 deg stands on the world's single 37.5 deg but slumps at the sand's own 34
        let build = |wired: bool| -> (usize, f64) {
            let (nx, ny, dx) = (30usize, 5usize, 8.0);
            let mut p = Patch::new(nx, ny, dx, 0.0, 0.0);
            for f in p.fixed.iter_mut() {
                *f = false;
            }
            for j in 0..ny {
                p.fixed[j * nx + nx - 1] = true;
            }
            let mut r = rock_a();
            r.s_crit = 10.0; // the bedrock's own threshold is out of the way: the sand's friction is what is tested
            let t = p.rock_tag(&r) as usize;
            for j in 0..ny {
                for i in 0..nx {
                    p.zb[j * nx + i] = if i < 10 { 20.0 } else { 20.0 - (i as f64 - 10.0) * 36f64.to_radians().tan() * dx };
                    p.zb[j * nx + i] = p.zb[j * nx + i].max(-50.0);
                    p.rock[j * nx + i] = t as u8;
                }
            }
            // a 2 m skin of sand over it (the surface slope is the bed's)
            p.sea_m = -1.0e9;
            p.refresh();
            for k in 0..p.len() {
                crate::world::erosion::ground::fill_sand(&mut p, k, t, 2.0);
            }
            p.start_books();
            let mut sp = Params::world(g).slope;
            if wired {
                sp.tan_phi = cs.tan_phi;
            } else {
                sp.tan_phi = [37.5f64.to_radians().tan(); NC];
            }
            let st = crate::world::erosion::slope::relax(&mut p, &sp, &|_| 0.0);
            assert!(p.balance().exact());
            (st.cover_slides, st.moved_kg)
        };
        let (single, wired) = (build(false), build(true));
        println!("[wire] a sand slope at 36 deg: single 37.5 deg friction moves {:.2e} kg in {} slides; the sand's own 34 deg moves {:.2e} kg in {} slides", single.1, single.0, wired.1, wired.0);
        assert!(single.1 < 1.0 && wired.1 > 1.0e4, "36 deg stands on 37.5 and slumps on 34");
    }

    #[test]
    fn mixing_compositions_adds_by_kilogram() {
        let mk = Makeup::new(toy_strata());
        let a = mk.comp(mk.comp_at(rock_mat(Rock::Granite), 4500.0, 4500.0, -2000.0, 2000.0));
        let b = mk.comp(mk.comp_at(rock_mat(Rock::Limestone), 4500.0, 4500.0, -2000.0, 150.0));
        let m = wire::mix_comps(&[(a, 3.0), (b, 1.0)]);
        let sum_el: f64 = m.el.iter().sum();
        let sum_min: f64 = m.minerals.iter().map(|x| x.1).sum();
        println!("[wire] 3 kg granite + 1 kg limestone: elements sum {sum_el:.6}, minerals sum {sum_min:.6}, density {:.0} (granite {:.0}, limestone {:.0}), Si {:.4} (granite {:.4}) Ca {:.4} (limestone {:.4})", m.density, a.density, b.density, m.el[El::Si as usize], a.el[El::Si as usize], m.el[El::Ca as usize], b.el[El::Ca as usize]);
        assert!((sum_el - 1.0).abs() < 1e-9 && (sum_min - 1.0).abs() < 1e-9);
        for e in 0..N_EL {
            assert!((m.el[e] - (0.75 * a.el[e] + 0.25 * b.el[e])).abs() < 1e-12);
        }
        // the density is mass over volume
        assert!((m.density - 4.0 / (3.0 / a.density + 1.0 / b.density)).abs() < 1e-6);
        // the nearest composition of a pure mixture is that composition itself
        let solo = wire::mix_comps(&[(a, 5.0)]);
        let (id, d) = wire::nearest_comp(&mk, &solo, None);
        assert!(d < 1e-12 && (mk.comp(id).el[El::Si as usize] - a.el[El::Si as usize]).abs() < 1e-12, "the nearest of a granite is that granite: distance {d}");
        let (_, dm) = wire::nearest_comp(&mk, &m, None);
        println!("[wire] the closest composition in the makeup to that mixture is {dm:.3} away (0 alike, 2 nothing shared)");
        assert!(dm > 0.01, "a mixture is not any one of the beds");
    }

    /// The patch's changes become grain edits and the books close: what the store mined and placed, plus what is carried, is what the
    /// patch changed, to the quarter unit, over every column; the carry is under half a layer of cells.
    #[test]
    fn erosion_becomes_grain_edits_with_the_mass_kept_exactly() {
        let hg = HillGround::new();
        let n = 14usize;
        let x0 = 256.0 - (n as f64 - 1.0) * 8.0;
        let (p, t) = hill_patch(&hg, n, x0);
        let comp_granite = hg.granite.1;
        let comp_soil = hg.soil.1;
        let mut gr = Grain::with_ground(HillGround::new());
        let mut e = Erosion::new(p, Climate::uniform(n * n, G22, 0.4, 283.0), Params::world(G22));
        // the same cover and bedrock as the world, then the hill wears: rain, creep, slides
        for u in e.climate.uplift_m_yr.iter_mut() {
            *u = 0.0;
        }
        let mut sync = GrainSync::new(&e.patch, -2);
        let cell = Cell::of_point([256.0, 256.0, 0.0], 9);
        let m0 = gr.mix(cell).mass;
        e.run_years(60_000.0, 1000.0);
        assert!(e.patch.balance().exact());
        let el = |tag: usize| if tag == t { hg.mk.comp(comp_granite).el } else { [0.0; N_EL] };
        let rep = sync.apply(&mut gr, &e.patch, &|_, _| (REGOLITH, comp_soil), &el);
        let m1 = gr.mix(cell).mass;
        let layer_kg = hg.mk.comp(comp_soil).density * 256.0 * 0.25;
        println!("[wire] sync of 60 kyr of a hill: {} columns lowered ({} cells mined), {} raised ({} cells placed); store mined {:.4e} kg, placed {:.4e} kg; patch net {} units = {:.4e} kg; owed {:.3e} kg in all, worst column {:.2} kg (a layer of regolith is {:.0} kg)", rep.columns_mined, rep.cells_mined, rep.columns_placed, rep.cells_placed, rep.mined_mass as f64 / MASS_PER_KG_F, rep.placed_mass as f64 / MASS_PER_KG_F, rep.patch_net_units, rep.patch_net_units as f64 * UNIT_KG, rep.owed_quarters as f64 / 4.0 / MASS_PER_KG_F, rep.owed_quarters_worst as f64 / 4.0 / MASS_PER_KG_F, layer_kg);
        assert!(rep.cells_mined > 0 && rep.cells_placed > 0, "the hill wore: ground came off and went on");
        assert_eq!(rep.residual_quarters(), 0, "the books close exactly");
        // the carry is under half a layer in every column (a layer of the top cell's density: bedrock where the soil is gone)
        let worst_kg = rep.owed_quarters_worst as f64 / 4.0 / MASS_PER_KG_F;
        assert!(worst_kg < 0.6 * hg.mk.comp(comp_granite).density * 256.0 * 0.25, "owed under half a layer: {worst_kg} kg");
        // the store's own identity over the region that holds the edits
        assert_eq!(m1 as i128, m0 as i128 + rep.revised - rep.mined_mass as i128 + rep.placed_mass as i128, "the store's mass: after = before + revised - mined + placed");
        // and a second sync with nothing new changes nothing
        let rep2 = sync.apply(&mut gr, &e.patch, &|_, _| (REGOLITH, comp_soil), &el);
        assert!(rep2.cells_mined == 0 && rep2.cells_placed == 0 && rep2.residual_quarters() == 0);
    }

    const MASS_PER_KG_F: f64 = crate::world::grain::MASS_PER_KG;
}

// ---------------------------------------------------------------------------------------------------------------------
// the realm, seed 22 (needs the fine tiles in target/planet-cache/fine-cache; `--ignored`)
// ---------------------------------------------------------------------------------------------------------------------

fn realm22() -> crate::world::voxel::Voxels {
    use crate::world::settings::Settings;
    use crate::world::voxel::{Spec, Voxels};
    Voxels::new(Settings::of(22), Spec::default()).with_fine(Some(std::path::PathBuf::from("target/planet-cache/fine-cache")))
}

fn write_ppm(path: &str, w: usize, h: usize, px: &[[u8; 3]]) {
    use std::io::Write;
    let mut f = std::fs::File::create(path).unwrap();
    write!(f, "P6\n{w} {h}\n255\n").unwrap();
    for p in px {
        f.write_all(p).unwrap();
    }
}

/// Hillshade (sun from the north-west, 45 deg) of a height field, 0..1.
fn hillshade(z: &[f64], nx: usize, ny: usize, dx: f64, exag: f64) -> Vec<f64> {
    let mut out = vec![0.5; nx * ny];
    let (az, alt) = (315.0f64.to_radians(), 45.0f64.to_radians());
    for j in 1..ny - 1 {
        for i in 1..nx - 1 {
            let k = j * nx + i;
            let dzdx = ((z[k + 1 - nx] + 2.0 * z[k + 1] + z[k + 1 + nx]) - (z[k - 1 - nx] + 2.0 * z[k - 1] + z[k - 1 + nx])) / (8.0 * dx) * exag;
            let dzdy = ((z[k + nx - 1] + 2.0 * z[k + nx] + z[k + nx + 1]) - (z[k - nx - 1] + 2.0 * z[k - nx] + z[k - nx + 1])) / (8.0 * dx) * exag;
            let slope = (dzdx * dzdx + dzdy * dzdy).sqrt().atan();
            let aspect = if dzdx == 0.0 && dzdy == 0.0 { 0.0 } else { dzdy.atan2(-dzdx) };
            let s = alt.cos() * slope.cos() + alt.sin() * slope.sin() * (az - aspect).cos();
            out[k] = s.clamp(0.0, 1.0);
        }
    }
    out
}

fn lerp3(a: [f64; 3], b: [f64; 3], t: f64) -> [f64; 3] {
    let t = t.clamp(0.0, 1.0);
    [a[0] + (b[0] - a[0]) * t, a[1] + (b[1] - a[1]) * t, a[2] + (b[2] - a[2]) * t]
}

/// The ground as a picture: height tint, hillshade, the loose cover as warm ochre, the sea blue.
fn ground_picture(p: &Patch, zlo: f64, zhi: f64, cover_full_m: f64) -> Vec<[u8; 3]> {
    let z = p.surfaces();
    let hs = hillshade(z, p.nx, p.ny, p.dx, 2.0);
    (0..p.len())
        .map(|k| {
            let t = (z[k] - zlo) / (zhi - zlo).max(1.0);
            let mut c = if z[k] <= p.sea_m { lerp3([0.10, 0.25, 0.45], [0.25, 0.45, 0.65], (z[k] - p.sea_m + 20.0) / 20.0) } else { lerp3([0.35, 0.42, 0.30], [0.72, 0.68, 0.60], t) };
            if z[k] > p.sea_m {
                let h = p.thickness(k);
                c = lerp3(c, [0.86, 0.66, 0.30], (h / cover_full_m).min(1.0) * 0.7);
            }
            let l = 0.35 + 0.75 * hs[k];
            [(c[0] * l * 255.0).clamp(0.0, 255.0) as u8, (c[1] * l * 255.0).clamp(0.0, 255.0) as u8, (c[2] * l * 255.0).clamp(0.0, 255.0) as u8]
        })
        .collect()
}

/// A diverging picture of what changed: red where the surface fell, blue where it rose, from a reference field.
fn change_picture(p: &Patch, base: &[f64], full_m: f64) -> Vec<[u8; 3]> {
    let hs = hillshade(p.surfaces(), p.nx, p.ny, p.dx, 2.0);
    (0..p.len())
        .map(|k| {
            let d = ((p.surface(k) - base[k]) / full_m).clamp(-1.0, 1.0);
            let c = if d < 0.0 { lerp3([0.92, 0.92, 0.90], [0.80, 0.18, 0.12], -d) } else { lerp3([0.92, 0.92, 0.90], [0.12, 0.35, 0.80], d) };
            let l = 0.55 + 0.45 * hs[k];
            [(c[0] * l * 255.0) as u8, (c[1] * l * 255.0) as u8, (c[2] * l * 255.0) as u8]
        })
        .collect()
}

fn side_by_side(panels: &[Vec<[u8; 3]>], w: usize, h: usize, gap: usize) -> (usize, usize, Vec<[u8; 3]>) {
    let tw = panels.len() * w + (panels.len() - 1) * gap;
    let mut out = vec![[24u8, 24, 28]; tw * h];
    for (pi, pnl) in panels.iter().enumerate() {
        for j in 0..h {
            for i in 0..w {
                out[j * tw + pi * (w + gap) + i] = pnl[j * w + i];
            }
        }
    }
    (tw, h, out)
}

fn cover_picture(p: &Patch, full_m: f64) -> Vec<[u8; 3]> {
    let hs = hillshade(p.surfaces(), p.nx, p.ny, p.dx, 2.0);
    (0..p.len())
        .map(|k| {
            let h = p.thickness(k);
            let base = if p.surface(k) <= p.sea_m { [0.18, 0.30, 0.48] } else { [0.33, 0.33, 0.35] };
            // the sand share warms it, the rest (soil, debris) browns it
            let tot: f64 = (0..NSP).map(|s| p.cov[k * NSP + s] as f64).sum::<f64>().max(1.0);
            let sand: f64 = (0..NR).map(|r| p.cov[k * NSP + r * NC + SAND] as f64).sum::<f64>() / tot;
            let fines: f64 = (0..NR).map(|r| p.cov[k * NSP + r * NC + FINES] as f64).sum::<f64>() / tot;
            let tone = lerp3(lerp3([0.55, 0.40, 0.28], [0.90, 0.78, 0.45], sand), [0.45, 0.33, 0.40], fines * 0.6);
            let c = lerp3(base, tone, (h / full_m).powf(0.6).min(1.0));
            let l = 0.45 + 0.55 * hs[k];
            [(c[0] * l * 255.0) as u8, (c[1] * l * 255.0) as u8, (c[2] * l * 255.0) as u8]
        })
        .collect()
}

#[test]
#[ignore]
fn realm_loads_and_runs() {
    use crate::world::erosion::ground::{GroundSource, RealmSource, Window};
    let t0 = std::time::Instant::now();
    let v = realm22();
    println!("[erosion] realm built in {:.1} s", t0.elapsed().as_secs_f64());
    let src = RealmSource { v: &v, co2_atm: 2.52e-4 };
    let t1 = std::time::Instant::now();
    let win = Window { x0: 83000.0 - 1000.0, y0: 160000.0 - 1000.0, nx: 126, ny: 126, dx: 16.0 };
    let ld = src.load(&win);
    println!("[erosion] loaded {}x{} nodes in {:.2} s; gravity {:.3}; rocks {:?}; mean runoff {:.3} m/yr; mean uplift {:.2e} m/yr; wind {:.1} m/s toward {:.2}; air {:.3} kg/m3", win.nx, win.ny, t1.elapsed().as_secs_f64(), ld.climate.gravity, ld.patch.rocks.iter().map(|r| r.name.clone()).collect::<Vec<_>>(), ld.climate.mean_runoff_m_yr(), ld.climate.uplift_m_yr.iter().sum::<f64>() / ld.patch.len() as f64, ld.climate.u10[0], ld.climate.wind_dir, ld.climate.air_density);
    let (zmin, zmax) = ld.patch.surfaces().iter().fold((f64::MAX, f64::MIN), |a, &z| (a.0.min(z), a.1.max(z)));
    let cover: f64 = (0..ld.patch.len()).map(|k| ld.patch.thickness(k)).sum::<f64>() / ld.patch.len() as f64;
    println!("[erosion] heights {zmin:.1}..{zmax:.1} m, mean cover {cover:.2} m, max slope {:.2}", crate::world::erosion::slope::max_gradient(&ld.patch, &crate::world::erosion::route::route(&ld.patch, &vec![0.0; ld.patch.len()], 1.0)));
    let g = ld.climate.gravity;
    let mut e = Erosion::new(ld.patch, ld.climate, Params::world(g));
    let t2 = std::time::Instant::now();
    e.run_years(2000.0, 250.0);
    println!("[erosion] 2000 yr in {:.2} s ({} nodes); balance exact {}", t2.elapsed().as_secs_f64(), e.patch.len(), e.patch.balance().exact());
}

/// Run a window of the realm for `years` under a routing scheme and render it: frames every `every` steps (ground, change, cover). Returns
/// the patch at the end and the surface at the start.
#[allow(clippy::too_many_arguments)]
fn run_and_render(out: &str, dir: &str, cx: f64, cy: f64, years: f64, dt: f64, every: usize, scheme: crate::world::erosion::route::Scheme, wired: bool, frames: bool) -> (Erosion, Vec<f64>, (f64, f64)) {
    use crate::world::erosion::ground::{GroundSource, RealmSource, Window};
    use crate::world::erosion::wire;
    let v = realm22();
    let src = RealmSource { v: &v, co2_atm: 2.52e-4 };
    let win = Window { x0: cx - 1000.0, y0: cy - 1000.0, nx: 126, ny: 126, dx: 16.0 };
    let (mut ld, mut par);
    if wired {
        use crate::world::makeup::{Bake, Makeup};
        use crate::world::mechanics::Mechanics;
        let mk = Makeup::of_bake(Bake::load_or_bake(22));
        ld = src.load_wired(&win, &mk);
        par = Params::world(ld.climate.gravity);
        let mech = Mechanics::new(&mk, ld.climate.gravity);
        wire::wire_mechanics(&mut par, &mut ld.patch, &ld.rocks, &mk, &mech, (cx, cy), false);
    } else {
        ld = src.load(&win);
        par = Params::world(ld.climate.gravity);
    }
    par.routing = scheme;
    let (nx, ny) = (win.nx, win.ny);
    let mut e = Erosion::new(ld.patch, ld.climate, par);
    let base: Vec<f64> = e.patch.surfaces().to_vec();
    let (zlo, zhi) = base.iter().fold((f64::MAX, f64::MIN), |a, &z| (a.0.min(z), a.1.max(z)));
    if frames {
        std::fs::create_dir_all(format!("{out}/{dir}")).unwrap();
    }
    let frame = |e: &Erosion, n: usize| {
        let panels = [ground_picture(&e.patch, zlo, zhi, 1.5), change_picture(&e.patch, &base, 3.0), cover_picture(&e.patch, 2.0)];
        let (w, h, px) = side_by_side(&panels, nx, ny, 4);
        write_ppm(&format!("{out}/{dir}/f{n:03}.ppm"), w, h, &px);
    };
    if frames {
        frame(&e, 0);
    }
    let steps = (years / dt) as usize;
    let t0 = std::time::Instant::now();
    let mut nfr = 1;
    for s in 0..steps {
        e.step(dt);
        if frames && (s + 1) % every == 0 {
            frame(&e, nfr);
            nfr += 1;
        }
    }
    let dz: Vec<f64> = (0..e.patch.len()).map(|k| e.patch.surface(k) - base[k]).collect();
    let (mn, mx) = dz.iter().fold((f64::MAX, f64::MIN), |a, &d| (a.0.min(d), a.1.max(d)));
    let mean = dz.iter().sum::<f64>() / dz.len() as f64;
    let big = dz.iter().filter(|d| d.abs() > 2.0).count();
    println!("[erosion] {dir} ({cx}, {cy}) {scheme:?}{}: {years} yr in {:.1} s ({} nodes, {steps} steps); cover {:.3e} kg; surface change min {mn:.2} m, max {mx:.2} m, mean {mean:.3} m (uplift {:.3} m); {big} nodes moved over 2 m; exact {}", if wired { " wired" } else { "" }, t0.elapsed().as_secs_f64(), e.patch.len(), e.patch.cover_kg(), e.climate.uplift_m_yr.iter().sum::<f64>() / dz.len() as f64 * years, e.patch.balance().exact());
    assert!(e.patch.balance().exact());
    (e, base, (zlo, zhi))
}

#[test]
#[ignore]
fn realm_render_valley() {
    let out = "target/experiments/erosion";
    let scheme = crate::world::erosion::route::Scheme::DInf;
    // the valley the first film showed, D-infinity, 100 kyr with the world's uplift
    let (mut e, base, (zlo, zhi)) = run_and_render(out, "frames-valley", 83000.0, 160000.0, 100_000.0, 500.0, 10, scheme, true, true);
    let (nx, ny) = (e.patch.nx, e.patch.ny);
    let (w, h, px) = side_by_side(&[ground_picture(&e.patch, zlo, zhi, 1.5), change_picture(&e.patch, &base, 3.0), cover_picture(&e.patch, 2.0)], nx, ny, 4);
    write_ppm(&format!("{out}/valley-after.ppm"), w, h, &px);
    // the flood: 6 hours at 100 mm/h on the ground as it now stands
    std::fs::create_dir_all(format!("{out}/frames-flood")).unwrap();
    let base2: Vec<f64> = e.patch.surfaces().to_vec();
    let before_flood = e.patch.cover_kg();
    let ex0 = e.patch.books.exported.iter().sum::<i64>();
    let mean_r = e.climate.mean_runoff_m_yr();
    let mult = 100.0e-3 / 3600.0 / (mean_r / YEAR_S);
    let fr = |e: &Erosion, n: usize| {
        let panels = [ground_picture(&e.patch, zlo, zhi, 1.5), change_picture(&e.patch, &base2, 2.0), cover_picture(&e.patch, 2.0)];
        let (w, h, px) = side_by_side(&panels, nx, ny, 4);
        write_ppm(&format!("{out}/frames-flood/f{n:03}.ppm"), w, h, &px);
    };
    fr(&e, 0);
    for f in 1..=24 {
        e.run_event(900.0, mult, 30.0);
        fr(&e, f);
    }
    let dzf: Vec<f64> = (0..e.patch.len()).map(|k| e.patch.surface(k) - base2[k]).collect();
    let (mn, mx) = dzf.iter().fold((f64::MAX, f64::MIN), |a, &d| (a.0.min(d), a.1.max(d)));
    println!("[erosion] flood (100 mm/h, 6 h, mult {mult:.0}): surface change min {mn:.3} m max {mx:.3} m; cover {before_flood:.3e} -> {:.3e} kg; exported {:.3e} kg; exact {}", e.patch.cover_kg(), (e.patch.books.exported.iter().sum::<i64>() - ex0) as f64 * UNIT_KG, e.patch.balance().exact());
    let (w, h, px) = side_by_side(&[ground_picture(&e.patch, zlo, zhi, 1.5), change_picture(&e.patch, &base2, 2.0), cover_picture(&e.patch, 2.0)], nx, ny, 4);
    write_ppm(&format!("{out}/flood-end.ppm"), w, h, &px);
}

/// A window of rolling hills that is not itself laid along the grid (seed 22 at (40000, 70000)): the film that shows the channels, and D8 beside
/// D-infinity from the same start.
#[test]
#[ignore]
fn realm_render_hills() {
    use crate::world::erosion::route::Scheme;
    let out = "target/experiments/erosion";
    let (cx, cy) = (40000.0, 70000.0);
    let (e8, base, (zlo, zhi)) = run_and_render(out, "frames-hills-d8", cx, cy, 100_000.0, 500.0, 10, Scheme::D8, false, false);
    let (einf, _, _) = run_and_render(out, "frames-hills", cx, cy, 100_000.0, 500.0, 10, Scheme::DInf, false, true);
    let (nx, ny) = (einf.patch.nx, einf.patch.ny);
    // D8 after | D8's change | D-infinity after | D-infinity's change
    let panels = [ground_picture(&e8.patch, zlo, zhi, 1.5), change_picture(&e8.patch, &base, 3.0), ground_picture(&einf.patch, zlo, zhi, 1.5), change_picture(&einf.patch, &base, 3.0)];
    let (w, h, px) = side_by_side(&panels, nx, ny, 4);
    write_ppm(&format!("{out}/routing-compare.ppm"), w, h, &px);
    // the channels themselves: the drained-area map of each scheme on the ground as it ended
    let area_pic = |e: &Erosion, scheme: Scheme| -> Vec<[u8; 3]> {
        let rt = route::route_with(&e.patch, &e.climate.runoff_m_s, 1.0, scheme);
        (0..e.patch.len())
            .map(|k| {
                let a = (rt.area[k] / 256.0).max(1.0).ln() / (e.patch.len() as f64).ln();
                let c = lerp3([0.05, 0.06, 0.10], [0.95, 0.85, 0.35], (a * 1.6).clamp(0.0, 1.0));
                [(c[0] * 255.0) as u8, (c[1] * 255.0) as u8, (c[2] * 255.0) as u8]
            })
            .collect()
    };
    let panels2 = [area_pic(&e8, Scheme::D8), area_pic(&einf, Scheme::DInf)];
    let (w2, h2, px2) = side_by_side(&panels2, nx, ny, 4);
    write_ppm(&format!("{out}/routing-channels.ppm"), w2, h2, &px2);
}

#[test]
#[ignore]
fn realm_ablation() {
    use crate::world::erosion::ground::{GroundSource, RealmSource, Window};
    let v = realm22();
    let src = RealmSource { v: &v, co2_atm: 2.52e-4 };
    let win = Window { x0: 82000.0, y0: 159000.0, nx: 126, ny: 126, dx: 16.0 };
    let full = Switches::default();
    let cases = [
        ("all", full),
        ("no failure", Switches { failure: false, ..full }),
        ("no rivers", Switches { incision: false, transport: false, ..full }),
        ("no weathering", Switches { weathering: false, ..full }),
        ("no creep", Switches { creep: false, ..full }),
        ("no uplift", Switches { uplift: false, ..full }),
        ("failure only", Switches { uplift: false, weathering: false, creep: false, incision: false, transport: false, ..full }),
        ("rivers only", Switches { uplift: false, weathering: false, creep: false, failure: false, ..full }),
    ];
    for (name, sw) in cases {
        let ld = src.load(&win);
        let mut par = Params::world(ld.climate.gravity);
        par.on = sw;
        let mut e = Erosion::new(ld.patch, ld.climate, par);
        let base: Vec<f64> = e.patch.surfaces().to_vec();
        e.run_years(20_000.0, 500.0);
        let dz: Vec<f64> = (0..e.patch.len()).map(|k| e.patch.surface(k) - base[k]).collect();
        let rms = (dz.iter().map(|d| d * d).sum::<f64>() / dz.len() as f64).sqrt();
        let mean = dz.iter().sum::<f64>() / dz.len() as f64;
        let big = dz.iter().filter(|d| d.abs() > 2.0).count();
        let (mn, mx) = dz.iter().fold((f64::MAX, f64::MIN), |a, &d| (a.0.min(d), a.1.max(d)));
        println!("[erosion] {name:14}: mean {mean:7.3} rms {rms:6.2} min {mn:7.2} max {mx:6.2}, {big:5} nodes over 2 m; cover {:.2e} kg", e.patch.cover_kg());
    }
}

#[test]
#[ignore]
fn realm_slopes() {
    use crate::world::erosion::ground::{GroundSource, RealmSource, Window};
    let v = realm22();
    let src = RealmSource { v: &v, co2_atm: 2.52e-4 };
    for (cx, cy) in [(83000.0, 160000.0), (92900.0, 40200.0)] {
        let win = Window { x0: cx - 1000.0, y0: cy - 1000.0, nx: 126, ny: 126, dx: 16.0 };
        let ld = src.load(&win);
        let p = &ld.patch;
        let mut g: Vec<f64> = Vec::new();
        let n = p.nx;
        for j in 1..p.ny - 1 { for i in 1..n - 1 {
            let k = j * n + i;
            let mut best = 0.0f64;
            for (di, dj) in [(1i64, 0i64), (-1, 0), (0, 1), (0, -1), (1, 1), (-1, -1), (1, -1), (-1, 1)] {
                let m = ((j as i64 + dj) * n as i64 + i as i64 + di) as usize;
                let l = if di != 0 && dj != 0 { 16.0 * 2f64.sqrt() } else { 16.0 };
                best = best.max((p.surface(k) - p.surface(m)) / l);
            }
            g.push(best);
        } }
        // the facet gradient (Tarboton 1997: the surface's true steepest gradient) against the threshold
        let mut gf: Vec<f64> = Vec::new();
        for j in 1..p.ny - 1 {
            for i in 1..p.nx - 1 {
                gf.push(crate::world::erosion::facet::steepest(p.surfaces(), p.nx, p.ny, p.dx, i, j).map_or(0.0, |f| f.s));
            }
        }
        let over = |x: f64| 100.0 * gf.iter().filter(|&&v| v > fine::S_CRIT * x).count() as f64 / gf.len() as f64;
        println!("[erosion] ({cx},{cy}): facet gradient over S_crit x1.000 {:.1} %, x1.02 {:.1} %, x1.05 {:.1} %, x1.10 {:.1} %, x1.25 {:.1} %; max {:.3}", over(1.0), over(1.02), over(1.05), over(1.10), over(1.25), gf.iter().cloned().fold(0.0, f64::max));
        g.sort_by(|a, b| a.total_cmp(b));
        let q = |f: f64| g[(g.len() as f64 * f) as usize];
        println!("[erosion] ({cx},{cy}): steepest gradient per node: median {:.3}, p90 {:.3}, p99 {:.3}, max {:.2}; over S_crit {:.1} %, over 1.0 {:.1} %; bedrock-soil mean {:.2}", q(0.5), q(0.9), q(0.99), g[g.len() - 1], 100.0 * g.iter().filter(|&&x| x > fine::S_CRIT + 1e-3).count() as f64 / g.len() as f64, 100.0 * g.iter().filter(|&&x| x > 1.0).count() as f64 / g.len() as f64, (0..p.len()).map(|k| p.thickness(k)).sum::<f64>() / p.len() as f64);
    }
}

#[test]
#[ignore]
fn realm_render_coast() {
    use crate::world::erosion::coast::{self, Waves};
    use crate::world::erosion::ground::{RealmSource, Window};
    use crate::world::erosion::wire;
    use crate::world::makeup::{Bake, Makeup};
    use crate::world::mechanics::Mechanics;
    let out = "target/experiments/erosion";
    std::fs::create_dir_all(format!("{out}/frames-coast")).unwrap();
    let v = realm22();
    let mk = Makeup::of_bake(Bake::load_or_bake(22));
    let src = RealmSource { v: &v, co2_atm: 2.52e-4 };
    let win = Window { x0: 92900.0 - 2000.0, y0: 40200.0 - 2000.0, nx: 251, ny: 251, dx: 16.0 };
    let mut ld = src.load_wired(&win, &mk);
    let g = ld.climate.gravity;
    let (nx, ny) = (win.nx, win.ny);
    let mut par = Params::world(g);
    let mech = Mechanics::new(&mk, g);
    wire::wire_mechanics(&mut par, &mut ld.patch, &ld.rocks, &mk, &mech, (92900.0, 40200.0), false);
    let mut cl = ld.climate;
    // the waves of the world's wind over 100 km of sea (judgment: the open fetch), travelling with the wind
    let u10 = cl.u10.iter().sum::<f64>() / cl.u10.len() as f64;
    let (hs, tp) = coast::fetch_waves(u10, Some(100_000.0), g);
    println!("[erosion] coast: wind {u10:.1} m/s toward {:.2} rad, fetch 100 km: Hs {hs:.2} m, Tp {tp:.1} s (g {g:.2})", cl.wind_dir);
    cl.waves = Some(Waves { hs0: hs, tp, dir: cl.wind_dir + 0.5 });
    par.on = Switches { uplift: false, weathering: false, creep: false, failure: true, incision: false, transport: true, frost: false, wind: true, waves: true, ..Switches::default() };
    let mut e = Erosion::new(ld.patch, cl, par);
    let base: Vec<f64> = e.patch.surfaces().to_vec();
    let (zlo, zhi) = (-30.0, 180.0);
    let frame = |e: &Erosion, n: usize| {
        let panels = [ground_picture(&e.patch, zlo, zhi, 4.0), change_picture(&e.patch, &base, 1.0), cover_picture(&e.patch, 10.0)];
        let (w, h, px) = side_by_side(&panels, nx, ny, 4);
        write_ppm(&format!("{out}/frames-coast/f{n:03}.ppm"), w, h, &px);
    };
    frame(&e, 0);
    // the shoreline: along each row, the first node from the sea that stands above it
    let shore = |p: &Patch| -> Vec<Option<f64>> {
        (0..p.ny).map(|j| (1..p.nx - 1).find(|&i| p.surface(j * p.nx + i) > p.sea_m && p.surface(j * p.nx + i - 1) <= p.sea_m).map(|i| i as f64 * p.dx)).collect()
    };
    let shore0 = shore(&e.patch);
    let t0 = std::time::Instant::now();
    let mut log = String::new();
    let mut moved_total = 0.0;
    for f in 1..=24 {
        e.step(0.25);
        frame(&e, f);
        let st = e.last;
        moved_total += st.coast.moved_kg;
        log += &format!("  t {:.2} yr: sand moved {:.2e} kg ({} substeps), cliff debris {:.2e} kg, wind {:.2e} kg\n", e.years, st.coast.moved_kg, st.coast.substeps, st.coast.cliff_kg, st.wind.picked_kg);
    }
    println!("[erosion] coast: {} yr in {:.1} s; exact {}\n{log}", e.years, t0.elapsed().as_secs_f64(), e.patch.balance().exact());
    let dz: Vec<f64> = (0..e.patch.len()).map(|k| e.patch.surface(k) - base[k]).collect();
    let (mn, mx) = dz.iter().fold((f64::MAX, f64::MIN), |a, &d| (a.0.min(d), a.1.max(d)));
    println!("[erosion] coast: surface change min {mn:.2} max {mx:.2} m; {} nodes over 2 m", dz.iter().filter(|d| d.abs() > 2.0).count());
    let shore1 = shore(&e.patch);
    // rows where the shoreline is one line before and after (the first crossing from the sea can jump to another body of sand, an island's or a
    // lake's, where a row has several: those rows are left out and counted)
    let all: Vec<f64> = (0..ny).filter_map(|j| match (shore0[j], shore1[j]) { (Some(a), Some(b)) => Some(b - a), _ => None }).collect();
    let mut shifts: Vec<f64> = all.iter().cloned().filter(|s| s.abs() <= 160.0).collect();
    shifts.sort_by(|a, b| a.total_cmp(b));
    let q = |f: f64| shifts[((shifts.len() as f64 - 1.0) * f) as usize];
    let moved = shifts.iter().filter(|s| s.abs() >= 16.0).count();
    println!("[erosion] coast: shoreline over {} rows ({} left out: the first crossing jumped by over 160 m): median shift {:.1} m, 10th to 90th percentile {:.1} to {:.1} m (landward positive); {moved} rows moved a node or more in 6 yr; sand moved along the shore {:.2e} kg in all", shifts.len(), all.len() - shifts.len(), q(0.5), q(0.1), q(0.9), moved_total);
    let (w, h, px) = side_by_side(&[ground_picture(&e.patch, zlo, zhi, 4.0), change_picture(&e.patch, &base, 1.0), cover_picture(&e.patch, 10.0)], nx, ny, 4);
    write_ppm(&format!("{out}/coast-after.ppm"), w, h, &px);
}

/// The realm hookup: a window of seed 22 loaded, run, turned into an overlay that rewrites a chunk of voxels, and the cover's
/// composition read through the makeup (the elements eroded rock took with it, the solutes counted).
#[test]
#[ignore]
fn realm_overlay_and_composition() {
    use crate::world::erosion::ground::{makeup_elements, GroundSource, Overlay, RealmSource, Window};
    use crate::world::makeup::{Bake, Makeup};
    let v = realm22();
    let src = RealmSource { v: &v, co2_atm: 2.52e-4 };
    let win = Window { x0: 82000.0, y0: 159000.0, nx: 126, ny: 126, dx: 16.0 };
    let ld = src.load(&win);
    let rocks = ld.rocks.clone();
    let g = ld.climate.gravity;
    let mut e = Erosion::new(ld.patch, ld.climate, Params::world(g));
    e.run_years(20_000.0, 500.0);
    assert!(e.patch.balance().exact());
    // the overlay against the world: the chunk over the window's middle
    let ov = Overlay::of(&e.patch, &v, 0.5);
    let changed = ov.changed.iter().filter(|&&c| c).count();
    let (mx, my) = (83000.0, 160000.0);
    let vox = v.spec.vox_m;
    let (cx, cy) = ((mx / vox / 32.0).floor() as i32, (my / vox / 32.0).floor() as i32);
    let z = v.ground_m(mx, my);
    let cz = ((z - v.spec.z_floor_m) / vox / 32.0).floor() as i32;
    let mut ch = v.chunk(cx, cy, cz);
    let before = ch.clone();
    let n = ov.apply_chunk(&v, &mut ch);
    println!("[erosion] overlay: {changed} of {} columns changed by more than 0.5 m; chunk ({cx}, {cy}, {cz}): {n} voxels rewritten", ov.changed.len());
    assert!(changed > 0);
    assert!(before != ch || n == 0);
    // the composition: elements of the loose cover and of what dissolved, by the makeup's own rocks
    let mk = Makeup::of_bake(Bake::load_or_bake(22));
    let el = makeup_elements(&mk, &rocks, mx, my, v.ground_m(mx, my) - 2.0);
    let cover = e.patch.elements_kg(&el);
    let diss = e.patch.dissolved_elements_kg(&el);
    let tot_c: f64 = cover.iter().sum();
    let tot_d: f64 = diss.iter().sum();
    let cover_kg = e.patch.cover_kg();
    println!("[erosion] composition: cover {:.3e} kg, by elements {:.3e} (fractions sum {:.4}); dissolved {:.3e} kg", cover_kg, tot_c, tot_c / cover_kg, tot_d);
    assert!((tot_c / cover_kg - 1.0).abs() < 0.02, "the elements add up to the cover's mass");
    let top: Vec<(String, f64)> = {
        let mut v: Vec<(usize, f64)> = cover.iter().cloned().enumerate().collect();
        v.sort_by(|a, b| b.1.total_cmp(&a.1));
        v.iter().take(4).map(|&(i, m)| (format!("{:?}", crate::world::matter::ELS[i]), m / cover_kg)).collect()
    };
    println!("[erosion] composition: the cover is {top:?}");
}

/// What a step costs, for the doc.
#[test]
#[ignore]
fn realm_costs() {
    use crate::world::erosion::ground::{GroundSource, RealmSource, Window};
    let v = realm22();
    let src = RealmSource { v: &v, co2_atm: 2.52e-4 };
    for n in [126usize, 251, 501] {
        let win = Window { x0: 83000.0 - (n as f64 - 1.0) * 8.0, y0: 160000.0 - (n as f64 - 1.0) * 8.0, nx: n, ny: n, dx: 16.0 };
        let t0 = std::time::Instant::now();
        let ld = src.load(&win);
        let load_s = t0.elapsed().as_secs_f64();
        let g = ld.climate.gravity;
        let mut e = Erosion::new(ld.patch, ld.climate, Params::world(g));
        e.step(500.0);
        let t1 = std::time::Instant::now();
        for _ in 0..10 {
            e.step(500.0);
        }
        let climate_ms = t1.elapsed().as_secs_f64() * 100.0;
        let mean_r = e.climate.mean_runoff_m_yr();
        let t2 = std::time::Instant::now();
        e.run_event(300.0, 100.0e-3 / 3600.0 / (mean_r / YEAR_S), 30.0);
        let event_ms = t2.elapsed().as_secs_f64() * 100.0;
        println!("[erosion] cost {n}x{n} = {} nodes ({:.1} km square at 16 m): load {load_s:.2} s; climate step (6 flow bins, all processes) {climate_ms:.0} ms = {:.2} us/node; event step {event_ms:.0} ms = {:.2} us/node; memory {:.0} MB", n * n, n as f64 * 0.016, climate_ms * 1000.0 / (n * n) as f64, event_ms * 1000.0 / (n * n) as f64, (n * n * (NSP * 8 + 8 * 4)) as f64 / 1.0e6);
    }
}

/// (diagnostic) where a climate step's time goes on the 8 km patch.
#[test]
#[ignore]
fn realm_cost_split() {
    use crate::world::erosion::ground::{GroundSource, RealmSource, Window};
    let v = realm22();
    let src = RealmSource { v: &v, co2_atm: 2.52e-4 };
    let n = 501usize;
    let win = Window { x0: 83000.0 - (n as f64 - 1.0) * 8.0, y0: 160000.0 - (n as f64 - 1.0) * 8.0, nx: n, ny: n, dx: 16.0 };
    let none = Switches { uplift: false, weathering: false, creep: false, failure: false, incision: false, transport: false, frost: false, wind: false, waves: false };
    let cases = [
        ("all", Switches::default()),
        ("uplift+weather+frost", Switches { uplift: true, weathering: true, frost: true, ..none }),
        ("creep", Switches { creep: true, ..none }),
        ("failure", Switches { failure: true, ..none }),
        ("rivers", Switches { incision: true, transport: true, ..none }),
        ("wind", Switches { wind: true, ..none }),
    ];
    for (name, sw) in cases {
        let ld = src.load(&win);
        let mut par = Params::world(ld.climate.gravity);
        par.on = sw;
        let mut e = Erosion::new(ld.patch, ld.climate, par);
        // warm: a few steps so the ground is what a run sees
        for _ in 0..3 {
            e.step(500.0);
        }
        let t = std::time::Instant::now();
        for _ in 0..3 {
            e.step(500.0);
        }
        let tm = e.last.times;
        println!("[erosion] 8 km climate step, {name:22}: {:.0} ms (failure passes {}, slides {}, falls {}); last step ms: uplift {:.0} weather {:.0} frost {:.0} creep {:.0} failure {:.0} rivers {:.0} wind {:.0} waves {:.0}", t.elapsed().as_secs_f64() * 1000.0 / 3.0, e.last.fail.passes, e.last.fail.cover_slides, e.last.fail.rock_falls, tm.uplift * 1e3, tm.weather * 1e3, tm.frost * 1e3, tm.creep * 1e3, tm.failure * 1e3, tm.rivers * 1e3, tm.wind * 1e3, tm.waves * 1e3);
    }
}

/// (diagnostic) does the failure cascade settle on the fine ground, and what does it cost by size.
#[test]
#[ignore]
fn realm_failure_settles() {
    use crate::world::erosion::ground::{GroundSource, RealmSource, Window};
    let v = realm22();
    let src = RealmSource { v: &v, co2_atm: 2.52e-4 };
    for n in [126usize, 251, 501] {
        let win = Window { x0: 83000.0 - (n as f64 - 1.0) * 8.0, y0: 160000.0 - (n as f64 - 1.0) * 8.0, nx: n, ny: n, dx: 16.0 };
        let ld = src.load(&win);
        let mut par = Params::world(ld.climate.gravity);
        par.on = Switches { uplift: false, weathering: false, creep: false, failure: true, incision: false, transport: false, frost: false, wind: false, waves: false };
        let mut e = Erosion::new(ld.patch, ld.climate, par);
        let mut line = String::new();
        for s in 0..6 {
            e.step(1.0);
            let f = e.last.fail;
            line += &format!(" [{}: {} passes, {} slides, {} falls, {} pops, {:.0} ms]", s, f.passes, f.cover_slides, f.rock_falls, f.pops, e.last.times.failure * 1e3);
        }
        println!("[erosion] failure on {n}x{n} ({} nodes), steps:{line}; exact {}", n * n, e.patch.balance().exact());
        // where the ground is still over the threshold
        let p = &e.patch;
        let mut blocks = vec![0usize; 64];
        let (mut cnt, mut mx, mut worst) = (0usize, 0.0f64, 0usize);
        for j in 1..p.ny - 1 {
            for i in 1..p.nx - 1 {
                let k = j * p.nx + i;
                let (g, lim) = crate::world::erosion::slope::grad_and_limit(p.surfaces(), p.nx, p.ny, p.dx, i, j, fine::S_CRIT);
                if p.surface(k) - lim > crate::world::erosion::slope::FAIL_TOL_M && !p.fixed[k] {
                    cnt += 1;
                    blocks[(j * 8 / p.ny) * 8 + i * 8 / p.nx] += 1;
                    if g > mx { mx = g; worst = k; }
                }
            }
        }
        let wk = worst;
        println!("[erosion]   still over threshold: {cnt} nodes, steepest {mx:.3} at ({}, {}) z {:.1} cover {:.2} m rock {}; blocks (8x8) {:?}", wk % p.nx, wk / p.nx, p.surface(wk), p.thickness(wk), p.rocks[p.rock[wk] as usize].name, blocks);
    }
}

/// (diagnostic) the schemes against each other on the valley, rivers only.
#[test]
#[ignore]
fn realm_scheme_compare() {
    use crate::world::erosion::ground::{GroundSource, RealmSource, Window};
    use crate::world::erosion::route::Scheme;
    let v = realm22();
    let src = RealmSource { v: &v, co2_atm: 2.52e-4 };
    let win = Window { x0: 82000.0, y0: 159000.0, nx: 126, ny: 126, dx: 16.0 };
    let full = Switches::default();
    for (name, scheme) in [("D8", Scheme::D8), ("D-inf", Scheme::DInf), ("MFD Freeman 1.1", Scheme::Mfd { exponent: 1.1 }), ("MFD Holmgren 5", Scheme::Mfd { exponent: 5.0 })] {
        let ld = src.load(&win);
        let mut par = Params::world(ld.climate.gravity);
        par.on = Switches { uplift: false, weathering: false, creep: false, failure: false, ..full };
        par.routing = scheme;
        let mut e = Erosion::new(ld.patch, ld.climate, par);
        let base: Vec<f64> = e.patch.surfaces().to_vec();
        let mut hist = String::new();
        for s in 0..40 {
            e.step(500.0);
            if s < 4 || s % 8 == 7 {
                hist += &format!(" {:.2e}", e.patch.books.released.iter().sum::<i64>() as f64 * UNIT_KG);
            }
        }
        let dz: Vec<f64> = (0..e.patch.len()).map(|k| e.patch.surface(k) - base[k]).collect();
        let mean = dz.iter().sum::<f64>() / dz.len() as f64;
        println!("[erosion]   cumulative bedrock cut after steps 1-4, 8, 16, 24, 32, 40:{hist}");
        let rt = e.routing.as_ref().unwrap();
        let chan = rt.chan.iter().filter(|&&c| c).count();
        let cut = e.patch.books.released.iter().sum::<i64>() as f64 * UNIT_KG;
        println!("[erosion] {name:16}: mean dz {mean:7.3} m, {chan:5} channel nodes, bedrock cut {cut:.3e} kg, exported {:.3e} kg", e.patch.books.exported.iter().sum::<i64>() as f64 * UNIT_KG);
    }
}

/// (diagnostic) a tilted plane at several bearings: total bedrock cut by scheme against the continuous law.
#[test]
#[ignore]
fn plane_bias_scan() {
    use crate::world::erosion::route::Scheme;
    let n = 64usize;
    let dx = 16.0;
    let g = 0.1;
    let kk = 1.0e-4;
    for deg in [0.0f64, 10.0, 17.0, 22.5, 30.0, 45.0] {
        let th = deg.to_radians();
        let mut row = format!("[erosion] plane at {deg:4.1} deg:");
        for (name, scheme) in [("D8", Scheme::D8), ("D-inf", Scheme::DInf), ("MFD 1.1", Scheme::Mfd { exponent: 1.1 }), ("MFD 5", Scheme::Mfd { exponent: 5.0 })] {
            let mut p = Patch::new(n, n, dx, 0.0, 0.0);
            for f in p.fixed.iter_mut() {
                *f = false;
            }
            for j in 0..n {
                p.fixed[j * n + n - 1] = true;
                p.fixed[(n - 1) * n + j] = true;
            }
            let mut r = rock_a();
            r.k = kk;
            let t = p.rock_tag(&r);
            for j in 0..n {
                for i in 0..n {
                    p.zb[j * n + i] = 50.0 + g * dx * ((n - 1 - i) as f64 * th.cos() + (n - 1 - j) as f64 * th.sin());
                    p.rock[j * n + i] = t;
                }
            }
            p.sea_m = -1.0e9;
            let mut cl = Climate::uniform(p.len(), G22, denude_ref_runoff(), 283.0);
            cl.uplift_m_yr.iter_mut().for_each(|u| *u = 0.0);
            let mut par = Params::world(G22);
            par.on = Switches { uplift: false, weathering: false, creep: false, failure: false, incision: true, transport: false, frost: false, wind: false, waves: false };
            par.routing = scheme;
            let mut e = Erosion::new(p, cl, par);
            let dt = 0.2;
            e.step(dt);
            let cut: f64 = e.patch.books.released.iter().sum::<i64>() as f64 * UNIT_KG;
            // the continuous law: E = K A^m g, A = dx x (distance along the flow from the divide edges), per node, times the node's area and dt
            let mut want = 0.0;
            for j in 0..n - 1 {
                for i in 0..n - 1 {
                    let (x, y) = ((i as f64 + 0.5) * dx, (j as f64 + 0.5) * dx);
                    let l = (x / th.cos().max(1e-9)).min(y / th.sin().max(1e-9));
                    want += kk * (dx * l).powf(0.4) * g * dt * dx * dx * 2650.0;
                }
            }
            row += &format!("  {name} {:.3}", cut / want);
        }
        println!("{row}   (bedrock cut / the continuous law)");
    }
}

/// (diagnostic) the coast window's extremes traced to their process: each process alone for the film's six years.
#[test]
#[ignore]
fn realm_coast_extremes() {
    use crate::world::erosion::coast::{self, Waves};
    use crate::world::erosion::ground::{GroundSource, RealmSource, Window};
    let v = realm22();
    let src = RealmSource { v: &v, co2_atm: 2.52e-4 };
    let win = Window { x0: 92900.0 - 2000.0, y0: 40200.0 - 2000.0, nx: 251, ny: 251, dx: 16.0 };
    let none = Switches { uplift: false, weathering: false, creep: false, failure: false, incision: false, transport: false, frost: false, wind: false, waves: false };
    let cases = [
        ("waves", Switches { waves: true, ..none }),
        ("wind", Switches { wind: true, ..none }),
        ("failure", Switches { failure: true, ..none }),
        ("rivers", Switches { incision: true, transport: true, ..none }),
        ("film (failure, rivers' transport, wind, waves)", Switches { failure: true, transport: true, wind: true, waves: true, ..none }),
    ];
    for (name, sw) in cases {
        let ld = src.load(&win);
        let g = ld.climate.gravity;
        let mut cl = ld.climate;
        let u10 = cl.u10.iter().sum::<f64>() / cl.u10.len() as f64;
        let (hs, tp) = coast::fetch_waves(u10, Some(100_000.0), g);
        cl.waves = Some(Waves { hs0: hs, tp, dir: cl.wind_dir + 0.5 });
        let mut par = Params::world(g);
        par.on = sw;
        let mut e = Erosion::new(ld.patch, cl, par);
        let base: Vec<f64> = e.patch.surfaces().to_vec();
        let cov0: Vec<f64> = (0..e.patch.len()).map(|k| e.patch.thickness(k)).collect();
        let t0 = std::time::Instant::now();
        for _ in 0..24 {
            e.step(0.25);
        }
        let dz: Vec<f64> = (0..e.patch.len()).map(|k| e.patch.surface(k) - base[k]).collect();
        let (mut kmin, mut kmax) = (0, 0);
        for k in 0..dz.len() {
            if dz[k] < dz[kmin] { kmin = k }
            if dz[k] > dz[kmax] { kmax = k }
        }
        let p = &e.patch;
        let at = |k: usize| format!("({}, {}) z0 {:.1} cover0 {:.2} m, now z {:.1} cover {:.2} m", k % p.nx, k / p.nx, base[k], cov0[k], p.surface(k), p.thickness(k));
        let big = dz.iter().filter(|d| d.abs() > 2.0).count();
        println!("[erosion] coast {name}: {:.1} s; min {:.2} at {}; max {:.2} at {}; {big} nodes over 2 m; exact {}", t0.elapsed().as_secs_f64(), dz[kmin], at(kmin), dz[kmax], at(kmax), p.balance().exact());
    }
}

/// (diagnostic) what the mechanics lane gives for each rock of the realm: strength, rock mass friction by GSI, the loose covers' repose.
#[test]
#[ignore]
fn realm_mechanics_rocks() {
    use crate::world::geology::ROCKS;
    use crate::world::makeup::{Bake, Makeup};
    use crate::world::mechanics::Props;
    use crate::world::voxel::{rock_mat, REGOLITH, SAND};
    let mk = Makeup::of_bake(Bake::load_or_bake(22));
    let (mx, my) = (83000.0, 160000.0);
    for &r in ROCKS.iter() {
        let id = mk.comp_at(rock_mat(r), mx, my, 2000.0, 5.0);
        let c = mk.comp(id);
        let pr = Props::of(c);
        let mut l = String::new();
        for gsi in [30.0, 40.0, 50.0, 60.0, 100.0] {
            let rm = pr.rock_mass(gsi, 0.0);
            l += &format!(" GSI{gsi:.0}: phi {:.1} c {:.2} MPa;", rm.friction_deg, rm.cohesion / 1e6);
        }
        println!("[erosion] mech {:10}: rho {:.0} UCS {:.0} MPa mi {:.1}; {l}", r.name(), pr.density, pr.ucs / 1e6, pr.mi);
    }
    for (name, m) in [("sand", SAND), ("regolith", REGOLITH)] {
        let id = mk.comp_at(m, mx, my, 2000.0, 1.0);
        let pr = Props::of(mk.comp(id));
        println!("[erosion] mech {name}: rho {:.0} porosity {:.2} loose {:?}", pr.density, pr.porosity, pr.loose);
    }
}

/// The realm wired: the voxels' own compositions as the patch's rocks, the mechanics lane's strengths, run, and the composition of the cover
/// read back by the makeup (what eroded carries the composition of the beds it came from).
#[test]
#[ignore]
fn realm_wired_loads_and_runs() {
    use crate::world::erosion::ground::{RealmSource, Window};
    use crate::world::erosion::wire;
    use crate::world::makeup::{Bake, Makeup};
    use crate::world::mechanics::Mechanics;
    let v = realm22();
    let mk = Makeup::of_bake(Bake::load_or_bake(22));
    let src = RealmSource { v: &v, co2_atm: 2.52e-4 };
    for (cx, cy) in [(83000.0, 160000.0), (40000.0, 70000.0)] {
        let win = Window { x0: cx - 1000.0, y0: cy - 1000.0, nx: 126, ny: 126, dx: 16.0 };
        let mut ld = src.load_wired(&win, &mk);
        let g = ld.climate.gravity;
        let mech = Mechanics::new(&mk, g);
        let mut par = Params::world(g);
        let sc = wire::wire_mechanics(&mut par, &mut ld.patch, &ld.rocks, &mk, &mech, (cx, cy), false);
        println!("[wire] ({cx}, {cy}): palette {:?} ({} blended); thresholds {:?} deg; cover friction {:?} deg", ld.patch.rocks.iter().map(|r| r.name.clone()).collect::<Vec<_>>(), ld.patch.books.blended, sc.iter().map(|s| (s.atan().to_degrees() * 10.0).round() / 10.0).collect::<Vec<_>>(), par.slope.tan_phi.map(|t| (t.atan().to_degrees() * 10.0).round() / 10.0));
        let comps = ld.comps.clone();
        let el = |t: usize| mk.comp(comps[t]).el;
        let cover0 = ld.patch.elements_kg(&el);
        let mut e = Erosion::new(ld.patch, ld.climate, par);
        let t0 = std::time::Instant::now();
        e.run_years(20_000.0, 500.0);
        let cover1 = e.patch.elements_kg(&el);
        let tot = |a: &[f64; crate::world::matter::N_EL]| a.iter().sum::<f64>();
        let top = |a: &[f64; crate::world::matter::N_EL]| {
            let mut v: Vec<(usize, f64)> = a.iter().cloned().enumerate().collect();
            v.sort_by(|x, y| y.1.total_cmp(&x.1));
            v.iter().take(4).map(|&(i, m)| format!("{:?} {:.1} %", crate::world::matter::ELS[i], 100.0 * m / tot(a))).collect::<Vec<_>>().join(", ")
        };
        println!("[wire]   20 kyr in {:.1} s; exact {}; cover {:.3e} -> {:.3e} kg; elements before: {}; after: {}", t0.elapsed().as_secs_f64(), e.patch.balance().exact(), tot(&cover0), tot(&cover1), top(&cover0), top(&cover1));
        assert!(e.patch.balance().exact());
    }
}

/// (diagnostic, for the doc's re-bake estimate) what `fine::make` costs a tile, and what a climate step of the live engine costs on the
/// same nodes.
#[test]
#[ignore]
fn realm_fine_costs() {
    use crate::world::settings::Settings;
    let s = Settings::of(22);
    let t0 = std::time::Instant::now();
    let tile = fine::make(&s, (10, 16), false, &|_, _, _| crate::world::geology::Rock::Granite);
    println!("[erosion] fine::make of one tile ({0}x{0} nodes at {1} m): {2:.1} s; {3:.1} Myr run, settle {4:.3}", tile.n, fine::DX_M, t0.elapsed().as_secs_f64(), tile.years / 1.0e6, tile.settle);
    let n = tile.n;
    let mut p = Patch::new(n, n, fine::DX_M, 0.0, 0.0);
    let t = p.rock_tag(&rock_a());
    for k in 0..p.len() {
        p.zb[k] = f64::from(tile.z[k]).max(0.1);
        p.rock[k] = t;
    }
    p.sea_m = -1.0e9;
    p.refresh();
    let mut cl = Climate::uniform(p.len(), G22, 0.5, 283.0);
    cl.uplift_m_yr.iter_mut().for_each(|u| *u = 1.0e-5);
    let mut e = Erosion::new(p, cl, Params::world(G22));
    e.step(250_000.0);
    let t1 = std::time::Instant::now();
    for _ in 0..3 {
        e.step(250_000.0);
    }
    let per = t1.elapsed().as_secs_f64() / 3.0;
    let tm = e.last.times;
    println!("[erosion] live engine on the tile's {} nodes: a 250 kyr climate step {per:.2} s (rivers {:.2}, failure {:.2}, creep {:.2}, weathering {:.2}); 60 Myr = 240 steps = {:.0} s", n * n, tm.rivers, tm.failure, tm.creep, tm.weather, per * 240.0);
}

/// (diagnostic) what routing costs by scheme on the 8 km window.
#[test]
#[ignore]
fn realm_route_cost() {
    use crate::world::erosion::ground::{GroundSource, RealmSource, Window};
    use crate::world::erosion::route::Scheme;
    let v = realm22();
    let src = RealmSource { v: &v, co2_atm: 2.52e-4 };
    let n = 501usize;
    let win = Window { x0: 83000.0 - (n as f64 - 1.0) * 8.0, y0: 160000.0 - (n as f64 - 1.0) * 8.0, nx: n, ny: n, dx: 16.0 };
    let ld = src.load(&win);
    for (name, sch) in [("D8", Scheme::D8), ("D-inf", Scheme::DInf), ("MFD 1.1", Scheme::Mfd { exponent: 1.1 })] {
        let t = std::time::Instant::now();
        let rt = route::route_with(&ld.patch, &ld.climate.runoff_m_s, 1.0, sch);
        println!("[erosion] routing 251,001 nodes, {name}: {:.0} ms ({} receivers in all, {} channel nodes, {} still)", t.elapsed().as_secs_f64() * 1e3, rt.rto.len(), rt.chan.iter().filter(|&&c| c).count(), rt.still.iter().filter(|&&c| c).count());
    }
    for (name, sch) in [("D8", Scheme::D8), ("D-inf", Scheme::DInf)] {
        let mut par = Params::world(ld.climate.gravity);
        par.on = Switches { uplift: false, weathering: false, creep: false, failure: false, incision: true, transport: true, frost: false, wind: false, waves: false };
        par.routing = sch;
        let mut e = Erosion::new(ld.patch.clone(), ld.climate.clone(), par);
        e.step(500.0);
        let t = std::time::Instant::now();
        e.step(500.0);
        println!("[erosion] rivers step with {name} (routing {}): {:.0} ms", if e.last.rerouted { "redone" } else { "kept" }, t.elapsed().as_secs_f64() * 1e3);
    }
}

/// The valley's extremes after 100 kyr traced: each process alone, and where the extreme nodes were.
#[test]
#[ignore]
fn realm_valley_extremes() {
    use crate::world::erosion::ground::{GroundSource, RealmSource, Window};
    let v = realm22();
    let src = RealmSource { v: &v, co2_atm: 2.52e-4 };
    let win = Window { x0: 83000.0 - 1000.0, y0: 160000.0 - 1000.0, nx: 126, ny: 126, dx: 16.0 };
    let none = Switches { uplift: false, weathering: false, creep: false, failure: false, incision: false, transport: false, frost: false, wind: false, waves: false };
    let cases = [
        ("all", Switches::default()),
        ("rivers (incision + transport)", Switches { incision: true, transport: true, ..none }),
        ("failure", Switches { failure: true, ..none }),
        ("failure + creep + weathering + uplift", Switches { failure: true, creep: true, weathering: true, uplift: true, ..none }),
        ("no rivers", Switches { incision: false, transport: false, ..Switches::default() }),
    ];
    for (name, sw) in cases {
        let ld = src.load(&win);
        let mut par = Params::world(ld.climate.gravity);
        par.on = sw;
        let mut e = Erosion::new(ld.patch, ld.climate, par);
        let base: Vec<f64> = e.patch.surfaces().to_vec();
        let cov0: Vec<f64> = (0..e.patch.len()).map(|k| e.patch.thickness(k)).collect();
        e.run_years(100_000.0, 500.0);
        let dz: Vec<f64> = (0..e.patch.len()).map(|k| e.patch.surface(k) - base[k]).collect();
        let (mut kmin, mut kmax) = (0, 0);
        for k in 0..dz.len() {
            if dz[k] < dz[kmin] { kmin = k }
            if dz[k] > dz[kmax] { kmax = k }
        }
        let p = &e.patch;
        let at = |k: usize| {
            let (i, j) = (k % p.nx, k / p.nx);
            let g = crate::world::erosion::slope::grad_and_limit(&base, p.nx, p.ny, p.dx, i, j, 1.0).0;
            format!("({}, {}) z0 {:.1} cover0 {:.2} m, gradient0 {:.2}; now z {:.1} cover {:.2} m", i, j, base[k], cov0[k], g, p.surface(k), p.thickness(k))
        };
        let q = |f: f64| { let mut s = dz.clone(); s.sort_by(|a, b| a.total_cmp(b)); s[((s.len() - 1) as f64 * f) as usize] };
        println!("[erosion] valley 100 kyr {name}: min {:.2} at {}; max {:.2} at {}; 1st/99th percentile {:.2}/{:.2}", dz[kmin], at(kmin), dz[kmax], at(kmax), q(0.01), q(0.99));
    }
}

/// (diagnostic) what the valley's two extreme nodes are in the routing.
#[test]
#[ignore]
fn realm_valley_extreme_nodes() {
    use crate::world::erosion::ground::{GroundSource, RealmSource, Window};
    let v = realm22();
    let src = RealmSource { v: &v, co2_atm: 2.52e-4 };
    let win = Window { x0: 83000.0 - 1000.0, y0: 160000.0 - 1000.0, nx: 126, ny: 126, dx: 16.0 };
    let ld = src.load(&win);
    let p = &ld.patch;
    let rt = route::route(p, &ld.climate.runoff_m_s, 1.0);
    for &(i, j) in &[(27usize, 17usize), (37, 19), (14, 62), (11, 83)] {
        let k = j * p.nx + i;
        let r = rt.recv[k] as usize;
        println!("[erosion] node ({i}, {j}): z {:.1}, filled {:.1} (lake depth {:.2} m), still {}, channel {}, area {:.2e} m2, slope {:.3}, drains to ({}, {}) z {:.1}; lake nodes in the window {}", p.surface(k), rt.zf[k], rt.zf[k] - p.surface(k), rt.still[k], rt.chan[k], rt.area[k], rt.slope[k], r % p.nx, r / p.nx, p.surface(r), rt.still.iter().filter(|&&s| s).count());
    }
    // the lake that the first node is in: its extent and the spill level
    let k0 = 17 * p.nx + 27;
    let lake: Vec<usize> = (0..p.len()).filter(|&k| rt.still[k] && (rt.zf[k] - rt.zf[k0]).abs() < 0.05).collect();
    println!("[erosion] the lake at the first node: {} nodes at filled level {:.1} m", lake.len(), rt.zf[k0]);
}


// ---------------------------------------------------------------------------------------------------------------------
// EROSION v4: are the failure patches the law or the grid? (`docs/WORLD-EROSION.md` 13)
// ---------------------------------------------------------------------------------------------------------------------

/// The ground a toe cut lets fail on a bare plane standing at its threshold, by the scheme (`slope::relax`) and by the continuous law
/// (the plane's failure surface is the cone `z_toe + s r` from the lowered toe: the nodes where the plane stands above it fail, a parabola
/// opening up the slope with the toe at its focus). Per bearing: the nodes and the volume each lowers, the overlap, and the bearing of the
/// failed ground's long axis against the slope's.
fn toe_cut_on_a_threshold_plane(deg: f64, drop_m: f64) -> (usize, usize, f64, f64, f64, f64, f64) {
    let (n, dx) = (128usize, 16.0);
    let s = fine::S_CRIT * 0.999;
    let th = deg.to_radians();
    let (ux, uy) = (th.cos(), th.sin()); // downslope
    let mut p = Patch::new(n, n, dx, 0.0, 0.0);
    for f in p.fixed.iter_mut() {
        *f = false;
    }
    let t = p.rock_tag(&rock_a()) as usize;
    let c = (n as f64 - 1.0) / 2.0;
    let plane = |i: usize, j: usize| 2000.0 - s * dx * ((i as f64 - c) * ux + (j as f64 - c) * uy);
    for j in 0..n {
        for i in 0..n {
            p.zb[j * n + i] = plane(i, j);
            p.rock[j * n + i] = t as u8;
        }
    }
    // the toe: 40 nodes down the slope from the middle, lowered and held (what reaches it leaves)
    let (ti, tj) = ((c + 40.0 * ux).round() as usize, (c + 40.0 * uy).round() as usize);
    let tk = tj * n + ti;
    p.cut_bedrock(tk, p.units_of_lowering(tk, drop_m));
    p.fixed[tk] = true;
    p.sea_m = -1.0e9;
    p.refresh();
    p.start_books();
    let z_toe = p.zb[tk];
    let before = p.zb.clone();
    let sp = Params::world(G22).slope;
    let st = crate::world::erosion::slope::relax(&mut p, &sp, &|_| 0.0);
    assert!(p.balance().exact());
    let (mut n_s, mut n_c, mut both, mut v_s, mut v_c) = (0usize, 0usize, 0usize, 0.0f64, 0.0f64);
    // second moments of the failed ground (weighted by the cut) about the toe, for its long axis
    let (mut sw, mut sx, mut sy, mut sxx, mut syy, mut sxy) = (0.0f64, 0.0, 0.0, 0.0, 0.0, 0.0);
    for j in 1..n - 1 {
        for i in 1..n - 1 {
            let k = j * n + i;
            if k == tk {
                continue;
            }
            let (rx, ry) = ((i as f64 - ti as f64) * dx, (j as f64 - tj as f64) * dx);
            let cut_s = before[k] - p.zb[k];
            let cut_c = (plane(i, j) - (z_toe + s * rx.hypot(ry))).max(0.0);
            let (fs, fc) = (cut_s > 0.01, cut_c > 0.01);
            n_s += fs as usize;
            n_c += fc as usize;
            both += (fs && fc) as usize;
            v_s += cut_s.max(0.0);
            v_c += cut_c;
            if fs {
                sw += cut_s;
                sx += cut_s * rx;
                sy += cut_s * ry;
                sxx += cut_s * rx * rx;
                syy += cut_s * ry * ry;
                sxy += cut_s * rx * ry;
            }
        }
    }
    let _ = st;
    let (mx, my) = (sx / sw.max(1e-12), sy / sw.max(1e-12));
    let (cxx, cyy, cxy) = (sxx / sw.max(1e-12) - mx * mx, syy / sw.max(1e-12) - my * my, sxy / sw.max(1e-12) - mx * my);
    let axis = 0.5 * (2.0 * cxy).atan2(cxx - cyy); // the long axis, radians
    // its angle off the slope line (0..90) and the mean cut's bearing from the toe (should point straight up the slope: deg + 180)
    let off = {
        let d = (axis - th).to_degrees().rem_euclid(180.0);
        d.min(180.0 - d)
    };
    let centroid_bearing = my.atan2(mx).to_degrees().rem_euclid(360.0);
    let iou = both as f64 / (n_s + n_c - both).max(1) as f64;
    (n_s, n_c, iou, v_s * dx * dx, v_c * dx * dx, off, centroid_bearing)
}

/// (diagnostic, EROSION v4) The failure patches on the v8 tiles' hillslopes are blocks with edges along the grid's rows and columns
/// (`target/planet-cache/eros3/pics/peak-250-50k.png`). A toe cut on a plane at the threshold, at bearings from along a row to the diagonal: if the
/// patches were the law, the scheme's failed ground would match the continuous law's parabola at every bearing.
#[test]
#[ignore]
fn failure_from_a_toe_cut_on_a_threshold_plane_by_bearing() {
    for drop in [0.5f64, 4.0, 16.0] {
        for deg in [0.0f64, 5.0, 10.0, 15.0, 22.5, 30.0, 35.0, 40.0, 45.0] {
            let (n_s, n_c, iou, v_s, v_c, off, cb) = toe_cut_on_a_threshold_plane(deg, drop);
            println!(
                "[erosion] toe cut {drop:>4.1} m, plane falling toward {deg:>4.1} deg: scheme {n_s:>5} nodes {v_s:>10.0} m3 | law {n_c:>5} nodes {v_c:>10.0} m3 | overlap (IoU) {iou:.3} | long axis {off:>4.1} deg off the slope line, centroid bearing {cb:>5.1} (up the slope: {:.1})",
                (deg + 180.0) % 360.0
            );
        }
    }
}

/// (EROSION v4) The breaking waves lift the silt off a shore and lay it below their reach; the sand and the gravel stay; a shore the waves
/// travel away from keeps its silt; nothing is made or lost (`coast::winnow`, `docs/WORLD-EROSION.md` 13).
#[test]
fn breaking_waves_winnow_the_fines_off_the_shore_and_lay_them_below_their_reach() {
    use crate::world::erosion::coast::{self, Waves};
    // a shoreface along y: the sea west (x small), the land east; a mixed cover (gravel, sand, silt as a regolith has them) over it
    let (nx, ny, dx) = (40usize, 12usize, 4.0);
    let mut p = Patch::new(nx, ny, dx, 0.0, 0.0);
    for f in p.fixed.iter_mut() {
        *f = false;
    }
    for j in 0..ny {
        p.fixed[j * nx] = true; // the open sea's edge
    }
    let t = p.rock_tag(&rock_a()) as usize;
    let mix = [0.25f64, 0.40, 0.35];
    for j in 0..ny {
        for i in 0..nx {
            let k = j * nx + i;
            p.rock[k] = t as u8;
            p.zb[k] = -3.0 + 0.05 * i as f64 * dx - 0.5; // a 1:20 shoreface, the cover's top crossing the sea near x = 60 m
            for c in 0..NC {
                let units = (0.5 * mix[c] / p.inv_bulk(t * NC + c)) as i64;
                p.put(k, t * NC + c, units);
            }
        }
    }
    p.sea_m = 0.0;
    p.refresh();
    p.start_books();
    let base = p.clone();
    let (hb, _) = coast::breaker(0.6, 4.0, 0.0, G22);
    let floor = -hb / coast::GAMMA_B;
    let band = |p: &Patch, k: usize| !p.fixed[k] && p.surface(k) >= floor && p.surface(k) <= -floor;
    let sum_class = |p: &Patch, c: usize, f: &dyn Fn(usize) -> bool| (0..p.len()).filter(|&k| f(k)).map(|k| p.class_units(k, c)).sum::<i64>();
    let in_band: Vec<bool> = (0..p.len()).map(|k| band(&base, k) && (k % nx) > 0 && (k % nx) < nx - 1 && k / nx > 0 && k / nx < ny - 1).collect();
    let deep: Vec<bool> = (0..p.len()).map(|k| !base.fixed[k] && base.surface(k) < floor).collect();
    let f0 = sum_class(&base, FINES, &|k| in_band[k]);
    let s0 = sum_class(&base, SAND, &|k| in_band[k]);
    let g0 = sum_class(&base, GRAVEL, &|k| in_band[k]);
    let d0 = sum_class(&base, FINES, &|k| deep[k]);
    // waves travelling east (onto the shore): fifty rounds
    let cp = coast::CoastParams { gravity: G22, waves: Waves { hs0: 0.6, tp: 4.0, dir: 0.0 }, rho_w: 1000.0, rho_s: 2650.0, max_sub: 1000 };
    let (mut lifted, mut gone) = (0.0, 0.0);
    for _ in 0..50 {
        let (a, b) = coast::winnow(&mut p, &cp);
        lifted += a;
        gone += b;
    }
    let f1 = sum_class(&p, FINES, &|k| in_band[k]);
    let s1 = sum_class(&p, SAND, &|k| in_band[k]);
    let g1 = sum_class(&p, GRAVEL, &|k| in_band[k]);
    let d1 = sum_class(&p, FINES, &|k| deep[k]);
    println!("[erosion] winnow: breaker depth {:.2} m; the surf band's fines {f0} -> {f1} units, sand {s0} -> {s1}, gravel {g0} -> {g1}; fines below the breaker depth {d0} -> {d1}; lifted {lifted:.3e} kg, left the patch {gone:.3e} kg", -floor);
    assert!(p.balance().exact());
    assert!(f1 * 10 < f0, "the surf band loses its fines: {f0} -> {f1}");
    assert_eq!((s1, g1), (s0, g0), "the sand and the gravel stay");
    assert!(d1 > d0, "the fines settle below the waves' reach: {d0} -> {d1}");
    // the same shore with the waves travelling away from it (west, offshore): nothing is lifted
    let mut q = base.clone();
    let cp_off = coast::CoastParams { waves: Waves { hs0: 0.6, tp: 4.0, dir: std::f64::consts::PI }, ..cp };
    let (a, _) = coast::winnow(&mut q, &cp_off);
    assert_eq!(a, 0.0, "a lee shore keeps its fines");
}

/// (EROSION v4) The berm and the foreshore by the measured laws on the coast tile (22, 20)'s waves (`fine::v10_waves`: Hs 0.272 m, Tp 1.80 s)
/// at the world's gravity: Takeda & Sunamura's berm and Sunamura's foreshore as `target/planet-cache/eros4/py/beachcalc.py` works them by hand
/// (0.219 m, 0.0793), and the foreshore within 15 % of Bujan et al. 2019's grain-size fit for 0.3 mm sand (0.0697).
#[test]
fn the_berm_and_the_foreshore_are_the_measured_laws() {
    use crate::world::erosion::coast;
    let (berm, fore) = coast::berm_and_foreshore(0.2723673213083298, 1.798181589723755, D_CLASS_M[SAND], G22);
    let bujan = -0.154 * (0.3f64 - 0.125).powf(-0.145) + 0.268;
    println!("[erosion] measured beach on the coast tile's waves: berm {berm:.3} m (voxel.rs judged 2 m), foreshore {fore:.4} (judged 0.1; Bujan 2019 at 0.3 mm {bujan:.4})");
    assert!((berm - 0.219).abs() < 0.002 && (fore - 0.0793).abs() < 0.0005, "{berm} {fore}");
    assert!((fore / bujan - 1.0).abs() < 0.15);
}

/// (EROSION v5) A toe cut on a bare plane standing at its friction, the plane falling at `deg` to the grid's rows, failed by the discrete
/// slides (`slope::slides_into`, the world's cohesion): the volume the slides took (their log), how many, the largest's long axis off the
/// fall line, and the continuous answer: the same Culmann search (`slope::culmann`) on the plane sampled at a quarter of a node, its wedge's
/// volume.
fn slide_on_a_toe_cut(deg: f64, drop_m: f64) -> (f64, usize, f64, f64, f64) {
    use crate::world::erosion::slope::{self, SlideParams};
    let (n, dx) = (128usize, 16.0);
    let s = fine::S_CRIT * 0.999;
    let th = deg.to_radians();
    let (ux, uy) = (th.cos(), th.sin()); // downslope
    let mut p = Patch::new(n, n, dx, 0.0, 0.0);
    for f in p.fixed.iter_mut() {
        *f = false;
    }
    let t = p.rock_tag(&rock_a()) as usize;
    let c = (n as f64 - 1.0) / 2.0;
    let plane = |x: f64, y: f64| 2000.0 - s * dx * ((x - c) * ux + (y - c) * uy);
    for j in 0..n {
        for i in 0..n {
            p.zb[j * n + i] = plane(i as f64, j as f64);
            p.rock[j * n + i] = t as u8;
        }
    }
    let (ti, tj) = ((c + 40.0 * ux).round() as usize, (c + 40.0 * uy).round() as usize);
    let tk = tj * n + ti;
    p.cut_bedrock(tk, p.units_of_lowering(tk, drop_m));
    p.fixed[tk] = true;
    p.sea_m = -1.0e9;
    p.refresh();
    p.start_books();
    let z_toe = p.zb[tk];
    let sp = Params::world(G22).slope;
    let sl = SlideParams::world();
    let mut log = Vec::new();
    let mut out = slope::Debris::default();
    slope::slides_into(&mut p, &sp, &sl, &|_| 0.0, None, &mut out, &mut log);
    assert!(p.balance().exact());
    let vol: f64 = log.iter().map(|r| r.vol_m3).sum();
    let off = log.iter().max_by(|a, b| a.vol_m3.total_cmp(&b.vol_m3)).map_or(f64::NAN, |r| {
        let d = (r.axis_deg - deg).rem_euclid(180.0);
        d.min(180.0 - d)
    });
    // the continuous wedge: the plane sampled at dx / 4 about the toe on a lattice along its fall line (so it is the same at every
    // bearing), the same search, among wedges of a node's area or more (a slide under a node is under the grid's scale)
    let h = dx / 4.0;
    let rho_g = rock_a().density * G22;
    let drop_c = z_toe - (plane(ti as f64, tj as f64) - drop_m) + drop_m;
    let mut pts: Vec<(u32, f64, f64, f64, [f64; 2])> = Vec::new();
    let m = (sl.r_max_m / h) as i64;
    for b in -m..=m {
        for a in -m..=m {
            if a == 0 && b == 0 {
                continue;
            }
            let (up, across) = (a as f64 * h, b as f64 * h);
            let d = up.hypot(across);
            if d > sl.r_max_m {
                continue;
            }
            let e = drop_c + s * up;
            if e - s * d > slope::FAIL_TOL_M {
                pts.push((0, d, e, rho_g, [up / d, across / d]));
            }
        }
    }
    let (mut px, mut py) = (0.0f64, 0.0f64);
    for q in &pts {
        px += (q.2 - s * q.1) * q.4[0];
        py += (q.2 - s * q.1) * q.4[1];
    }
    pts.retain(|q| q.4[0] * px + q.4[1] * py > 0.0);
    pts.sort_by(|x, y| (y.2 / y.1).total_cmp(&(x.2 / x.1)));
    let min_n = ((dx * dx) / (h * h)).round() as usize;
    let (fs_c, t_c, n_c) = slope::culmann_any(&pts, s, sl.cohesion_pa, h * h, min_n, sl.largest);
    let v_c: f64 = if fs_c < 1.0 { pts[..n_c].iter().map(|q| (q.2 - t_c * q.1).max(0.0) * h * h).sum() } else { 0.0 };
    (vol, log.len(), off, v_c, fs_c)
}

/// (EROSION v5) THE SLIDES DO NOT SEE THE GRID. EROSION v4's toe cut on a threshold plane (`failure_from_a_toe_cut_on_a_threshold_plane_by_bearing`:
/// the threshold trimming failed 2-70 % of the continuous law's volume, varying with the bearing up to 8.5 times) under the discrete slides:
/// at every bearing from along a row to the diagonal the same cut fails the same ground. Bound (judgment): for a wedge of 16 nodes or more,
/// the volume within 10 % of its mean at every bearing and within 10 % of the continuous wedge (the same search on the plane sampled at a
/// quarter node along its fall line), the long axis within 5 deg of the fall line; a cut the cohesion holds at one bearing holds at all; a
/// node-scale wedge fails at every bearing within 2x. Measured: 4 m holds everywhere; 16 m fails about three nodes at every bearing (7,600 to
/// 14,400 m3, 1.9x); 32 m and 64 m vary 1.06x and 1.02x and lie within 7 % and 3 % of the continuous wedge, long axes within 4 deg of the
/// fall line. (EROSION v4's trimming: 2-71 % of its law, varying 8.5x, 7.3x and 1.3x with the bearing at 0.5, 4 and 16 m.)
#[test]
fn a_slide_fails_the_same_volume_at_any_bearing() {
    let mut all = Vec::new();
    for drop in [4.0f64, 16.0, 32.0, 64.0] {
        let mut vols = Vec::new();
        for deg in [0.0f64, 5.0, 10.0, 15.0, 22.5, 30.0, 35.0, 40.0, 45.0] {
            let (v, ns, off, v_c, fs_c) = slide_on_a_toe_cut(deg, drop);
            println!("[erosion] slides: toe cut {drop:>4.1} m, plane falling toward {deg:>4.1} deg: {ns} slides, {v:>10.0} m3 | continuous wedge {v_c:>10.0} m3 (FS {fs_c:.3}) | long axis {off:>4.1} deg off the fall line");
            vols.push((v, v_c, off));
        }
        let mean = vols.iter().map(|x| x.0).sum::<f64>() / vols.len() as f64;
        let (lo, hi) = vols.iter().fold((f64::INFINITY, 0.0f64), |(a, b), x| (a.min(x.0), b.max(x.0)));
        println!("[erosion] slides: toe cut {drop:>4.1} m: volume {lo:.0} to {hi:.0} m3 over the bearings (mean {mean:.0}), max/min {:.3}", hi / lo.max(1e-9));
        all.push((drop, mean, vols));
    }
    for (drop, mean, vols) in all {
        if mean == 0.0 {
            assert!(vols.iter().all(|x| x.0 == 0.0 && x.1 == 0.0), "toe cut {drop}: the cohesion holds it at every bearing, and the continuous wedge stands");
            continue;
        }
        let (lo, hi) = vols.iter().fold((f64::INFINITY, 0.0f64), |(a, b), x| (a.min(x.0), b.max(x.0)));
        let v_c = vols[0].1;
        if v_c < 16.0 * 256.0 * 4.0 {
            // a wedge of a few nodes (the 16 m cut's: about 3 nodes): the grid's scale; it fails at every bearing, within 2x
            assert!(lo > 0.0 && hi / lo < 2.0, "toe cut {drop}: a node-scale slide at every bearing: {lo} to {hi}");
            continue;
        }
        for &(v, v_c, off) in &vols {
            assert!((v / mean - 1.0).abs() < 0.10, "toe cut {drop}: the same cut fails the same volume at any bearing: {v} against a mean {mean}");
            assert!((v / v_c - 1.0).abs() < 0.10, "toe cut {drop}: the scheme's wedge is the continuous one: {v} against {v_c}");
            assert!(off < 5.0, "toe cut {drop}: the scar lies along the fall line: {off} deg off");
        }
    }
}

/// A flat patch under a mixed cover (`mix` by mass of gravel, sand, fines; `h` m deep), its edge held.
fn mixed_plain(nx: usize, ny: usize, dx: f64, h: f64, mix: [f64; NC]) -> Patch {
    let mut p = Patch::new(nx, ny, dx, 0.0, 0.0);
    let t = p.rock_tag(&rock_a()) as usize;
    for k in 0..p.len() {
        p.rock[k] = t as u8;
        p.zb[k] = 10.0;
        let ibm: f64 = (0..NC).map(|c| mix[c] * p.inv_bulk(t * NC + c)).sum();
        let units = h / ibm;
        for c in 0..NC {
            p.put(k, t * NC + c, (units * mix[c]) as i64);
        }
    }
    p.refresh();
    p.start_books();
    p
}

/// (EROSION v5) THE SURFACE ACTIVE LAYER keeps the books and its place: every process on a hill with an active layer for 20 kyr, the books
/// exact to the unit, the layer a part of the cover species by species, `act_m` thick wherever the cover is thicker (within a unit's rounding
/// per species), and the whole cover where it is thinner.
#[test]
fn the_active_layer_keeps_the_books_and_stays_on_top() {
    let mut p = hill(48, 16.0);
    p.start_books();
    let mut cl = Climate::uniform(p.len(), G22, 0.8, 285.0);
    for u in cl.uplift_m_yr.iter_mut() {
        *u = 1.0e-4;
    }
    for w in cl.u10.iter_mut() {
        *w = 8.0;
    }
    let mut par = Params::world(G22);
    par.active_layer_m = crate::world::erosion::engine::ACTIVE_LAYER_M;
    let mut e = Erosion::new(p, cl, par);
    e.run_years(20_000.0, 2_000.0);
    let p = &e.patch;
    assert!(p.balance().exact(), "{:?}", p.balance());
    let (mut worst, mut thin, mut thick) = (0.0f64, 0usize, 0usize);
    for k in 0..p.len() {
        for s in 0..NSP {
            assert!(p.act[k * NSP + s] >= 0 && p.act[k * NSP + s] <= p.cov[k * NSP + s], "the layer is part of the cover");
        }
        let (h, ha) = (p.thickness(k), p.act_thickness(k));
        if h > p.act_m {
            worst = worst.max((ha - p.act_m).abs());
            thick += 1;
        } else {
            assert!((ha - h).abs() < 1.0e-6, "a thin cover is all active layer: {ha} of {h}");
            thin += 1;
        }
    }
    println!("[erosion] active layer {:.4} m after 20 kyr: {thick} nodes thicker (worst miss {worst:.2e} m), {thin} thinner; books exact", p.act_m);
    assert!(worst < 0.01 * p.act_m, "the layer is its thickness: {worst}");
}

/// (EROSION v5) Breaking waves winnow a beach CLEAN through its active layer: the shoreface of `breaking_waves_winnow_the_fines_...` (a
/// regolith's mix, 35 % fines) with an active layer: the surf band's surface ends under 1 % silt and clay (Imperial Beach: 0.11-0.94 %, Warrick et
/// al. 2012) while the substrate under it keeps its mix (within 1 % by mass); the sand and gravel of the band stay; books exact.
#[test]
fn breaking_waves_winnow_a_beach_clean_through_its_active_layer() {
    use crate::world::erosion::coast::{self, Waves};
    let (nx, ny, dx) = (40usize, 12usize, 4.0);
    let mut p = Patch::new(nx, ny, dx, 0.0, 0.0);
    for f in p.fixed.iter_mut() {
        *f = false;
    }
    for j in 0..ny {
        p.fixed[j * nx] = true;
    }
    let t = p.rock_tag(&rock_a()) as usize;
    let mix = [0.25f64, 0.40, 0.35];
    for j in 0..ny {
        for i in 0..nx {
            let k = j * nx + i;
            p.rock[k] = t as u8;
            p.zb[k] = -3.0 + 0.05 * i as f64 * dx - 0.5;
            for c in 0..NC {
                let units = (0.5 * mix[c] / p.inv_bulk(t * NC + c)) as i64;
                p.put(k, t * NC + c, units);
            }
        }
    }
    p.sea_m = 0.0;
    p.refresh();
    p.start_books();
    p.start_active(crate::world::erosion::engine::ACTIVE_LAYER_M);
    let (hb, _) = coast::breaker(0.6, 4.0, 0.0, G22);
    let floor = -hb / coast::GAMMA_B;
    let in_band: Vec<bool> = (0..p.len()).map(|k| !p.fixed[k] && p.surface(k) >= floor && p.surface(k) <= -floor && (k % nx) > 0 && (k % nx) < nx - 1 && k / nx > 0 && k / nx < ny - 1).collect();
    let share = |p: &Patch, act: bool| -> f64 {
        let (mut f, mut all) = (0i64, 0i64);
        for k in 0..p.len() {
            if !in_band[k] {
                continue;
            }
            for s in 0..NSP {
                let v = if act { p.act[k * NSP + s] } else { p.cov[k * NSP + s] - p.act[k * NSP + s] };
                all += v;
                if s % NC == FINES {
                    f += v;
                }
            }
        }
        f as f64 / all.max(1) as f64
    };
    let (a0, s0) = (share(&p, true), share(&p, false));
    let sg0: i64 = (0..p.len()).filter(|&k| in_band[k]).map(|k| p.class_units(k, SAND) + p.class_units(k, GRAVEL)).sum();
    let cp = coast::CoastParams { gravity: G22, waves: Waves { hs0: 0.6, tp: 4.0, dir: 0.0 }, rho_w: 1000.0, rho_s: 2650.0, max_sub: 1000 };
    for _ in 0..50 {
        coast::winnow(&mut p, &cp);
        p.exchange_all();
    }
    let (a1, s1) = (share(&p, true), share(&p, false));
    let sg1: i64 = (0..p.len()).filter(|&k| in_band[k]).map(|k| p.class_units(k, SAND) + p.class_units(k, GRAVEL)).sum();
    println!("[erosion] winnow through the active layer: the surf band's surface silt and clay {a0:.3} -> {a1:.5} by mass; its substrate {s0:.3} -> {s1:.3}; sand and gravel {sg0} -> {sg1}");
    assert!(p.balance().exact());
    assert!(a1 < 0.01, "a winnowed beach's surface is under 1 % mud: {a1}");
    assert!(s0 > 0.2 && (s1 - s0).abs() < 0.01, "the substrate keeps its mix: {s0} -> {s1}");
    assert_eq!(sg0, sg1, "the sand and the gravel stay");
}

/// (EROSION v5) THE WIND DEFLATES A MIXED SOIL TO A LAG: a plain under 2 m of a regolith's mix (gravel 0.25, sand 0.40, fines 0.35 by mass)
/// with an active layer, a 10 m/s wind for 10 years: the wind takes the layer's sand and what the lowering brings up, its bombardment blasts
/// the silt and clay out as dust (Kok et al. 2012), and it stops when the layer is gravel: a deflation lag, a pavement. The lowering is a few
/// active layers, not the 2 m (the first pass without the 0.8 rule blew 1.3 m of a regolith off a hillside). Without the layer the 0.8 rule
/// holds the whole soil (nothing moves).
#[test]
fn the_wind_deflates_a_mixed_soil_to_a_lag() {
    use crate::world::erosion::aeolian::{self, AeolianParams, WindBins};
    let ap = AeolianParams::earthlike(G22, 1.2);
    let mut p = mixed_plain(40, 12, 16.0, 2.0, [0.25, 0.40, 0.35]);
    let z0: Vec<f64> = p.surfaces().to_vec();
    p.start_active(crate::world::erosion::engine::ACTIVE_LAYER_M);
    let inner: Vec<usize> = (0..p.len()).filter(|&k| !p.fixed[k] && (k % 40) > 4 && (k % 40) < 35).collect();
    let sand_share = |p: &Patch| -> f64 {
        let (mut s, mut a) = (0i64, 0i64);
        for &k in &inner {
            s += p.act_class_units(k, SAND);
            a += p.act[k * NSP..(k + 1) * NSP].iter().sum::<i64>();
        }
        s as f64 / a.max(1) as f64
    };
    let f0 = sand_share(&p);
    let st = aeolian::step(&mut p, &ap, &WindBins::single(10.0), 0.0, 10.0, &|_| 1.0);
    let f1 = sand_share(&p);
    let fines1 = {
        let (mut f, mut a) = (0i64, 0i64);
        for &k in &inner {
            f += p.act_class_units(k, FINES);
            a += p.act[k * NSP..(k + 1) * NSP].iter().sum::<i64>();
        }
        f as f64 / a.max(1) as f64
    };
    let low = inner.iter().map(|&k| z0[k] - p.surface(k)).sum::<f64>() / inner.len() as f64;
    let st2 = aeolian::step(&mut p, &ap, &WindBins::single(10.0), 0.0, 10.0, &|_| 1.0);
    println!("[erosion] deflation: the layer's sand share {f0:.3} -> {f1:.4}, its silt and clay -> {fines1:.4}; the plain lowered {low:.4} m (active layer {:.4} m); picked {:.3e} kg and {:.3e} kg of dust, then {:.3e} kg in the next 10 yr", p.act_m, st.picked_kg, st.dust_kg, st2.picked_kg);
    assert!(p.balance().exact());
    assert!(f1 < 0.02, "the layer is a lag: {f1}");
    assert!(fines1 < 0.02, "the lag is the gravel: silt and clay {fines1}");
    assert!(low > 0.0 && low < 10.0 * p.act_m, "the lowering is a few layers: {low}");
    assert!(st2.picked_kg < 0.01 * st.picked_kg, "a lag stops the wind: {} then {}", st.picked_kg, st2.picked_kg);
    // the 0.8 rule without the layer: a soil is bound (threshold x10), nothing is picked
    let mut q = mixed_plain(40, 12, 16.0, 2.0, [0.25, 0.40, 0.35]);
    let sq = aeolian::step(&mut q, &ap, &WindBins::single(10.0), 0.0, 10.0, &|_| 10.0);
    assert_eq!(sq.picked_kg, 0.0);
}

/// (EROSION v5) BOTH SWITCHES ON keep the books: the hill of `the_active_layer_keeps_the_books_and_stays_on_top` with the discrete slides as
/// well, 20 kyr under uplift and wind: books exact, every slide's factor of safety under one on a plane steeper than its friction, its
/// volume its area times its mean depth.
#[test]
fn slides_and_the_active_layer_keep_the_books() {
    let mut p = hill(48, 16.0);
    p.start_books();
    let mut cl = Climate::uniform(p.len(), G22, 0.8, 285.0);
    for u in cl.uplift_m_yr.iter_mut() {
        *u = 1.0e-3;
    }
    for w in cl.u10.iter_mut() {
        *w = 8.0;
    }
    let mut par = Params::world(G22);
    par.active_layer_m = crate::world::erosion::engine::ACTIVE_LAYER_M;
    par.slides = Some(slope::SlideParams::world());
    let mut e = Erosion::new(p, cl, par);
    e.run_years(20_000.0, 2_000.0);
    assert!(e.patch.balance().exact(), "{:?}", e.patch.balance());
    let n = e.slide_log.len();
    for s in &e.slide_log {
        assert!(s.fs < 1.0 && s.tan_theta > s.tan_phi, "a slide goes where the ground cannot stand: {s:?}");
        assert!((s.vol_m3 - s.area_m2 * s.depth_mean_m).abs() <= 1.0e-6 * s.vol_m3.max(1.0), "{s:?}");
    }
    println!("[erosion] both switches, a hill 20 kyr at 1 mm/yr uplift: {n} slides, books exact");
}
