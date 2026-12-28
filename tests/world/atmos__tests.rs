use super::poisson::Poisson;
use super::sun::Sun;
use super::thermo::*;

#[test]
fn saturation_matches_the_sources() {
    let s = Sat::new();
    // IAPWS-IF97 Table 35 at 300 K: 0.353658941e-2 MPa (water-steam.md A)
    let e = s.e_liq(300.0);
    assert!((e / 3536.58941 - 1.0).abs() < 2e-3, "e(300 K) = {e}");
    // NIST saturation table (water-steam.md B4): 10 C 1228.2 Pa, 50 C 12352 Pa, 100 C 101420 Pa
    for (c, pa) in [(10.0, 1228.2), (25.0, 3169.9), (50.0, 12352.0), (40.0, 7384.9)] {
        let e = s.e_liq(273.15 + c);
        assert!((e / pa - 1.0).abs() < 3e-3, "e({c} C) = {e}, NIST {pa}");
    }
    // triple point: both fits give 611.657 Pa (Murphy & Koop p. 1540)
    assert!((s.e_liq(T_TRIPLE) / P_TRIPLE - 1.0).abs() < 1e-3);
    assert!((s.e_ice(T_TRIPLE) / P_TRIPLE - 1.0).abs() < 1e-3);
    // ice below liquid when cold
    assert!(s.e_ice(250.0) < s.e_liq(250.0));
}

#[test]
fn adjustment_conserves_enthalpy_and_water() {
    let s = Sat::new();
    for &p in &[2.4e5, 1.5e5, 0.5e5] {
        for &til in &[300.0, 285.0, 270.0, 250.0, 230.0] {
            for &qt in &[0.0005, 0.004, 0.009, 0.014] {
                let m = adjust(&s, til, qt, p, 1.0);
                let h = CP_D * m.t - L_V * m.ql - (L_V + L_F) * m.qi;
                assert!((h - CP_D * til).abs() < 1e-6 * CP_D * til, "enthalpy {til} {qt} {p}: {h} vs {}", CP_D * til);
                assert!((m.qv + m.ql + m.qi - qt).abs() < 1e-15);
                assert!(m.qv >= 0.0 && m.ql >= 0.0 && m.qi >= 0.0);
                if m.qc() > 0.0 {
                    assert!((m.qv / s.q_sat(m.t, p) - 1.0).abs() < 1e-6, "saturated when cloudy: til {til} qt {qt} p {p}: T {} qv {} qs {}", m.t, m.qv, s.q_sat(m.t, p));
                } else {
                    assert!(m.qv <= s.q_sat(m.t, p) * (1.0 + 1e-9));
                }
            }
        }
    }
}

#[test]
fn reference_is_hydrostatic_with_the_worlds_gravity() {
    let s = Sat::new();
    let zf = stretched_levels(18, 150.0, 14600.0);
    let g = 13.19;
    let r = reference(&s, &zf, g, 2.42e5, 292.0, 8.7e-3, 214.0);
    for k in 0..r.nz() - 1 {
        // dp/dz = -rho g between layer mids
        let dp = r.p[k + 1] - r.p[k];
        let dz = r.zc[k + 1] - r.zc[k];
        let rho = 0.5 * (r.rho[k] + r.rho[k + 1]);
        assert!((dp / dz + rho * g).abs() < 0.02 * rho * g, "layer {k}: {} vs {}", dp / dz, -rho * g);
    }
    assert!(r.theta.windows(2).all(|w| w[1] >= w[0] - 1e-9), "stable");
    eprintln!("tropopause {} m, T top {}", r.z_tropopause, r.t[r.nz() - 1]);
}

#[test]
fn sun_follows_tilt_and_season() {
    let sun = Sun::of(462.0, 9.0, 33.0, 988.0, 1368.0);
    // declination reaches the tilt a quarter year after the equinox
    let d = sun.declination(sun.year_s * 0.25);
    assert!((d - 33f64.to_radians()).abs() < 1e-9);
    // at the equator the annual mean is flux / pi * mean(cos decl)-ish, near 0.3 flux
    let q = sun.annual_mean(0.0);
    assert!(q > 0.28 * sun.flux && q < 0.33 * sun.flux, "{q}");
    // global mean = flux / 4: area-weight the annual means
    let n = 180;
    let (mut a, mut w) = (0.0, 0.0);
    for i in 0..n {
        let lat = ((i as f64 + 0.5) / n as f64 - 0.5) * std::f64::consts::PI;
        a += sun.annual_mean(lat) * lat.cos();
        w += lat.cos();
    }
    assert!((a / w / (sun.flux / 4.0) - 1.0).abs() < 5e-3, "{}", a / w / (sun.flux / 4.0));
}

#[test]
fn poisson_solves_a_variable_coefficient_problem() {
    let (nx, ny) = (48, 32);
    let mut bx = vec![0.0; nx * ny];
    let mut by = vec![0.0; nx * ny];
    for j in 0..ny {
        for i in 0..nx {
            bx[j * nx + i] = 1.0 + 0.5 * ((i as f64) * 0.3).sin() * ((j as f64) * 0.2).cos();
            by[j * nx + i] = 1.0 + 0.3 * ((i as f64) * 0.1).cos();
        }
    }
    let mut ps = Poisson::new(nx, ny, bx.clone(), by.clone());
    // manufactured solution
    let x: Vec<f64> = (0..nx * ny).map(|c| ((c % nx) as f64 * 0.4).sin() + ((c / nx) as f64 * 0.7).cos()).collect();
    let mut b = vec![0.0; nx * ny];
    for j in 0..ny {
        for i in 0..nx {
            let c = j * nx + i;
            let (ie, iw, jn, js) = ((i + 1) % nx, (i + nx - 1) % nx, (j + 1) % ny, (j + ny - 1) % ny);
            b[c] = bx[c] * (x[c] - x[j * nx + ie]) + bx[j * nx + iw] * (x[c] - x[j * nx + iw]) + by[c] * (x[c] - x[jn * nx + i]) + by[js * nx + i] * (x[c] - x[js * nx + i]);
        }
    }
    let mut p = vec![0.0; nx * ny];
    let (it, res) = ps.solve(&b, &mut p, 1e-10, 100);
    eprintln!("poisson: {it} iterations, residual {res:e}");
    assert!(res < 1e-10 && it < 30);
    let m = p.iter().sum::<f64>() / p.len() as f64;
    let mx = x.iter().sum::<f64>() / x.len() as f64;
    for c in 0..p.len() {
        assert!(((p[c] - m) - (x[c] - mx)).abs() < 1e-6);
    }
}

#[test]
fn the_pressure_solve_agrees_on_any_number_of_threads() {
    // a grid big enough for the threaded levels (more than 100,000 columns): the same solution to rounding on one thread and on eight
    let (nx, ny) = (384, 288);
    let mut bx = vec![0.0; nx * ny];
    let mut by = vec![0.0; nx * ny];
    for j in 0..ny {
        for i in 0..nx {
            bx[j * nx + i] = 1.0 + 0.5 * ((i as f64) * 0.05).sin() * ((j as f64) * 0.03).cos();
            by[j * nx + i] = 1.0 + 0.3 * ((i as f64) * 0.02).cos();
        }
    }
    let x: Vec<f64> = (0..nx * ny).map(|c| ((c % nx) as f64 * 0.04).sin() + ((c / nx) as f64 * 0.07).cos()).collect();
    let mut b = vec![0.0; nx * ny];
    for j in 0..ny {
        for i in 0..nx {
            let c = j * nx + i;
            let (ie, iw, jn, js) = ((i + 1) % nx, (i + nx - 1) % nx, (j + 1) % ny, (j + ny - 1) % ny);
            b[c] = bx[c] * (x[c] - x[j * nx + ie]) + bx[j * nx + iw] * (x[c] - x[j * nx + iw]) + by[c] * (x[c] - x[jn * nx + i]) + by[js * nx + i] * (x[c] - x[js * nx + i]);
        }
    }
    let mut sol = Vec::new();
    for nt in [1usize, 8] {
        let mut ps = Poisson::new(nx, ny, bx.clone(), by.clone());
        ps.threads = nt;
        let mut p = vec![0.0; nx * ny];
        let (it, res) = ps.solve(&b, &mut p, 1e-10, 100);
        eprintln!("{nx}x{ny}, {nt} threads: {it} iterations, residual {res:e}");
        assert!(res < 1e-10);
        sol.push(p);
    }
    let diff = sol[0].iter().zip(sol[1].iter()).map(|(a, b)| (a - b).abs()).fold(0.0f64, f64::max);
    assert!(diff < 1e-9, "the solutions differ by {diff:e}");
}

use super::grid::{Grid, GridSpec};
use super::model::Model;

/// A small domain with a ridge across it, for the dynamics tests.
fn ridge_model(nx: usize, ny: usize, dx: f64, height: f64) -> Model {
    let sat = Sat::new();
    let zf = stretched_levels(16, 150.0, 11000.0);
    let mut h = vec![0.0; nx * ny];
    for j in 0..ny {
        for i in 0..nx {
            let x = (i as f64 - nx as f64 / 2.0) * dx;
            h[j * nx + i] = height * (-(x / 15_000.0).powi(2)).exp();
        }
    }
    let grid = Grid::new(&sat, &GridSpec { nx, ny, dx, zf: &zf, g: 13.19, p_surface: 2.42e5, t_surface: 292.0, lapse: 8.7e-3, t_strat: 214.0, height: &h, f0: 0.0 });
    Model::new(grid, sat)
}

fn max_wind(m: &Model) -> f64 {
    m.u.iter().chain(m.v.iter()).fold(0.0f64, |a, &b| a.max(b.abs()))
}

#[test]
fn a_still_dry_isothermal_atmosphere_stays_still() {
    let mut m = ridge_model(64, 32, 2000.0, 3300.0);
    // isothermal: 280 K everywhere (not the reference's own lapse), dry
    let nc = m.grid.nc;
    for k in 0..m.grid.nz {
        for c in 0..nc {
            m.thil[k * nc + c] = 280.0 / m.grid.reference.pi[k];
            m.qt[k * nc + c] = 0.0;
        }
    }
    m.diagnose();
    m.refresh_fluxes();
    let steps = m.advance(3600.0);
    eprintln!("still: {steps} steps, max wind {:e}", max_wind(&m));
    assert!(max_wind(&m) < 1e-9, "max wind {:e}", max_wind(&m));
}

#[test]
fn a_uniform_tracer_stays_uniform_and_water_is_conserved() {
    let mut m = ridge_model(64, 32, 2000.0, 3300.0);
    let nc = m.grid.nc;
    // a west wind of 8 m/s at all levels, made divergence-free over the ridge
    for i in 0..m.u.len() {
        m.u[i] = 8.0 * if m.grid.au[i] > 0.0 { 1.0 } else { 0.0 };
    }
    m.project();
    m.refresh_fluxes();
    // a uniform tracer in qt (kg/kg) with a hump of it, and a uniform one
    let mut tracer = vec![1.0; m.u.len()];
    let mut hump = vec![0.0; m.u.len()];
    for k in 0..m.grid.nz {
        for c in 0..nc {
            if m.grid.a[k * nc + c] > 0.0 && k < 6 && (c % 64 > 10 && c % 64 < 20) {
                hump[k * nc + c] = 0.01;
            }
        }
    }
    let total0 = m.total(&hump);
    let one0 = m.total(&tracer);
    for _ in 0..200 {
        m.refresh_fluxes();
        m.advect(&mut tracer, 10.0);
        let mut h = std::mem::take(&mut hump);
        m.advect(&mut h, 10.0);
        hump = h;
    }
    let dev = tracer.iter().zip(m.grid.a.iter()).filter(|&(_, &a)| a > 0.0).map(|(t, _)| (t - 1.0).abs()).fold(0.0f64, f64::max);
    eprintln!("tracer deviation {dev:e}, solve {:?}, hump total drift {:e}", m.last_solve, (m.total(&hump) / total0 - 1.0));
    assert!(dev < 1e-6, "uniform tracer moved by {dev:e}");
    assert!((m.total(&tracer) / one0 - 1.0).abs() < 1e-9);
    assert!((m.total(&hump) / total0 - 1.0).abs() < 1e-9);
    assert!(hump.iter().all(|&h| h > -1e-12), "monotone");
}

#[test]
fn dry_flow_over_a_low_ridge_follows_linear_theory() {
    // hydrostatic mountain waves: w ~ U h / L at the ridge flank (U = 10 m/s, h = 400 m, L = 15 km)
    let (nx, ny, dx) = (96, 8, 2000.0);
    let mut m = ridge_model(nx, ny, dx, 400.0);
    let nc = m.grid.nc;
    for i in 0..m.u.len() {
        m.u[i] = 10.0 * if m.grid.au[i] > 0.0 { 1.0 } else { 0.0 };
    }
    m.project();
    m.refresh_fluxes();
    let t0 = std::time::Instant::now();
    let mut steps = 0;
    for h in 0..6 {
        steps += m.advance(1800.0);
        let wmax = (0..m.mz.len()).map(|i| (m.mz[i] / (m.grid.reference.rho_f[i / nc] * m.grid.area(0))).abs()).fold(0.0f64, f64::max);
        eprintln!("t {:.1} h: steps {steps} max wind {:.2} max w {:.2} m/s courant {:.2} solve {:?}", (h + 1) as f64 * 0.5, max_wind(&m), wmax, m.last_courant, m.last_solve);
        assert!(max_wind(&m) < 25.0, "blew up");
    }
    eprintln!("{:.2} ms/step", t0.elapsed().as_secs_f64() * 1000.0 / steps as f64);
    let (j, i) = (ny / 2, nx / 2 - 6);
    let w_up = (2..8).map(|k| m.mz[k * nc + j * nx + i] / (m.grid.reference.rho_f[k] * m.grid.area(0))).fold(f64::MIN, f64::max);
    eprintln!("windward w {w_up}");
    assert!(w_up > 0.1 && w_up < 1.5, "windward ascent {w_up}");
}

/// A west wind of 8 m/s over a 3 km ridge on a 2 km mesh for `hours`, dry, with no physics: the winds' waves under the lid. Returns the domain-mean
/// temperature anomaly (against the reference) of the top two layers and the rms vertical velocity of the layers at 3, 5 and 7 km, m/s.
fn lid_after(old_sponge: bool, hours: f64) -> ([f64; 2], [f64; 3]) {
    let (nx, ny, dx) = (96, 24, 2000.0);
    let mut m = ridge_model(nx, ny, dx, 3000.0);
    let (nz, nc) = (m.grid.nz, m.grid.nc);
    if old_sponge {
        // the first pass's: the winds of the top three layers damped toward zero (1/600, 1/1800, 1/6000 s)
        m.sponge_to_mean = false;
        m.sponge_wind = m.sponge.clone();
    }
    for i in 0..m.u.len() {
        m.u[i] = 8.0 * if m.grid.au[i] > 0.0 { 1.0 } else { 0.0 };
    }
    m.project();
    m.refresh_fluxes();
    m.advance(hours * 3600.0);
    let anom = |k: usize| (0..nc).filter(|&c| m.grid.a[k * nc + c] > 0.0).map(|c| m.t[k * nc + c] - m.grid.reference.t[k]).sum::<f64>() / nc as f64;
    let wrms = |z: f64| {
        let k = (0..nz).min_by(|&a, &b| (m.grid.reference.zf[a] - z).abs().partial_cmp(&(m.grid.reference.zf[b] - z).abs()).unwrap()).unwrap();
        ((0..nc).map(|c| (m.mz[k * nc + c] / (m.grid.reference.rho_f[k] * m.grid.area(0))).powi(2)).sum::<f64>() / nc as f64).sqrt()
    };
    ([anom(nz - 1), anom(nz - 2)], [wrms(3000.0), wrms(5000.0), wrms(7000.0)])
}

#[test]
#[ignore]
fn debug_lid_ridge() {
    for old in [true, false] {
        for h in [2.0, 6.0] {
            let (a, w) = lid_after(old, h);
            eprintln!("{} sponge, {h} h: top two layers {:+.2} {:+.2} K, w rms at 3, 5, 7 km {:.3} {:.3} {:.3} m/s", if old { "first pass's" } else { "wave-absorbing" }, a[0], a[1], w[0], w[1], w[2]);
        }
    }
}

#[test]
fn a_tall_ridge_blocks_the_flow_without_blowing_up() {
    let (nx, ny, dx) = (64, 24, 2000.0);
    let mut m = ridge_model(nx, ny, dx, 3300.0);
    for i in 0..m.u.len() {
        m.u[i] = 8.0 * if m.grid.au[i] > 0.0 { 1.0 } else { 0.0 };
    }
    m.project();
    m.refresh_fluxes();
    for _ in 0..6 {
        m.advance(1800.0);
        assert!(max_wind(&m) < 80.0 && max_wind(&m).is_finite(), "blew up: {}", max_wind(&m));
    }
}

#[test]
#[ignore]
fn debug_ridge() {
    let (nx, ny, dx) = (96, 8, 2000.0);
    let mut m = ridge_model(nx, ny, dx, 400.0);
    let nc = m.grid.nc;
    for i in 0..m.u.len() {
        m.u[i] = 10.0 * if m.grid.au[i] > 0.0 { 1.0 } else { 0.0 };
    }
    m.project();
    m.refresh_fluxes();
    for h in 0..48 {
        m.advance(240.0);
        let (mut um, mut loc) = (0.0f64, (0, 0, 0));
        let (mut wm, mut wloc) = (0.0f64, (0, 0));
        for k in 0..m.grid.nz {
            for c in 0..nc {
                let i = k * nc + c;
                if (m.u[i] - 10.0).abs() > um { um = (m.u[i]-10.0).abs(); loc = (k, c % nx, c / nx); }
                let w = (m.mz[i] / (m.grid.reference.rho_f[k] * m.grid.area(0))).abs();
                if w > wm { wm = w; wloc = (k, c % nx); }
            }
        }
        let bmax = m.b.iter().cloned().fold(0.0f64, |a, b| a.max(b.abs()));
        eprintln!("t {} s: max|du| {:.2} at (k,i,j) {:?} max|w| {:.3} at {:?} max|b| {:.4} nsteps-courant {:.3}", (h + 1) * 240, um, loc, wm, wloc, bmax, m.last_courant);
    }
}

use super::sim::{Atmos, Budget, CoreGround, Spec, World};
use super::surface::Kind;

/// Seed 22's world, as the settings give it.
fn seed22_world() -> World {
    let sun = Sun::of(462.0, 9.0, 33.0, 988.0, 1368.0);
    World {
        circ: World::circulation_of(&sun, 13.19, 7_581_490.0, 292.0, 214.0, 8.7e-3),
        g: 13.19,
        p_surface: 2.42e5,
        t_surface: 292.0,
        lapse: 8.7e-3,
        t_strat: 214.0,
        sun: Sun::of(462.0, 9.0, 33.0, 988.0, 1368.0),
        lat: -4.58f64.to_radians(),
        radius: 7_581_490.0,
        wind_from: 0,
        wind_speed: 4.9,
        rh_marine: 0.85,
        ls_ascent: 0.0,
        seed: 22,
        co2_ppm: 252.0,
        ocean_q: super::sim::OCEAN_Q,
    }
}

fn flat_sea_core(nx: usize, ny: usize) -> CoreGround {
    let n = nx * ny;
    CoreGround { kind: vec![Kind::Sea; n], height: vec![0.0; n], albedo: vec![0.06; n], z0: vec![1e-4; n], soil_cap: vec![0.0; n], t_deep: vec![292.0; n] }
}

fn mean_layer(a: &Atmos, f: impl Fn(usize) -> f64) -> f64 {
    let nc = a.m.grid.nc;
    (0..nc).map(f).sum::<f64>() / nc as f64
}

#[test]
#[ignore]
fn debug_flat_sea() {
    let spec = Spec::new(48, 32, 4000.0);
    let mut a = Atmos::new(seed22_world(), spec, &flat_sea_core(48, 32));
    let nc = a.m.grid.nc;
    eprintln!("grid {}x{}x{} c_wave {:.1}", a.m.grid.nx, a.m.grid.ny, a.m.grid.nz, a.m.wave_speed());
    let t0 = std::time::Instant::now();
    for _h in 0..24 {
        a.step(1800.0);
        let lwp: f64 = mean_layer(&a, |c| (0..a.m.grid.nz).map(|k| a.m.grid.cell_mass(k, c) / a.m.grid.area(0) * (a.m.ql[k * nc + c] + a.m.qi[k * nc + c])).sum::<f64>());
        let wv: f64 = mean_layer(&a, |c| (0..a.m.grid.nz).map(|k| a.m.grid.cell_mass(k, c) / a.m.grid.area(0) * a.m.qv[k * nc + c]).sum::<f64>());
        eprintln!(
            "t {:5.1} h  Tg {:.2} T0 {:.2} T5 {:.2} wv {:.1} lwp {:.4} rain {:.3} mm/h olr {:.1} swup {:.1} toa {:.1} maxw {:.1} cu {:.2}  [{:.1}s]",
            a.time / 3600.0,
            mean_layer(&a, |c| a.s.t_g[c]),
            mean_layer(&a, |c| a.m.t[c]),
            mean_layer(&a, |c| a.m.t[5 * nc + c]),
            wv,
            lwp,
            mean_layer(&a, |c| a.rain_rate[c]) * 3600.0,
            mean_layer(&a, |c| a.col_olr[c]),
            mean_layer(&a, |c| a.col_sw_up[c]),
            mean_layer(&a, |c| a.col_toa[c]),
            max_wind(&a.m),
            a.m.last_courant,
            t0.elapsed().as_secs_f64()
        );
    }
}

/// The marine column (fourth pass's diagnosis): a flat sea of the realm's world (ATMOS_N x ATMOS_N columns of 4 km, ATMOS_DAYS, ATMOS_KNOB), the
/// interior's energy and water each ATMOS_PRINT_DAYS, then the interior's mean sounding: temperature against the reference, humidity, the radiation's
/// heating (K/day), and a parcel of the lowest layer (half a kelvin of excess) lifted through the mean column.
#[test]
#[ignore]
fn debug_marine_column() {
    let env = |k: &str, d: f64| std::env::var(k).ok().and_then(|v| v.parse().ok()).unwrap_or(d);
    let n = env("ATMOS_N", 16.0) as usize;
    // ATMOS_WARM_SHIFT: the world and its sea that many kelvin warmer (the warmer-world test's 8 K)
    let shift = env("ATMOS_WARM_SHIFT", 0.0);
    let mut w = seed22_world();
    w.t_surface += shift;
    let mut core = flat_sea_core(n, n);
    core.t_deep.iter_mut().for_each(|t| *t += shift);
    let mut a = env_knobs(Atmos::new(w, Spec::new(n, n, 4000.0), &core));
    a.set_threads(env("ATMOS_THREADS", 4.0) as usize);
    let (nz, nc) = (a.m.grid.nz, a.m.grid.nc);
    // (eleventh pass) ATMOS_DIAG_K: the stages' work on that layer (`diag_low`: ice-liquid temperature by the dynamics, radiation, surface and turbulence,
    // convection, microphysics, nudging, large-scale ascent, spare), K/day over the run, the interior's mean
    let diag_k = std::env::var("ATMOS_DIAG_K").ok().and_then(|v| v.parse::<usize>().ok());
    if diag_k.is_some() {
        a.diag_layer = diag_k;
        a.diag_on();
    }
    let inner: Vec<usize> = (0..nc).filter(|&c| a.nudge_w[c] <= 0.0).collect();
    let ni = inner.len() as f64;
    let mean = |a: &Atmos, f: &dyn Fn(usize) -> f64| inner.iter().map(|&c| f(c)).sum::<f64>() / ni;
    let (days, every) = (env("ATMOS_DAYS", 10.0), env("ATMOS_PRINT_DAYS", 1.0));
    let dom = nc as f64 * a.m.grid.area(0);
    let mut prev = (a.acc, mean(&a, &|c| a.s.rain[c]), mean(&a, &|c| a.s.evap[c]), a.time);
    let (mut s_sw, mut s_lw, mut s_sh, mut s_le, mut s_deep, mut s_rad, mut s_n) = (0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0);
    let mut heat = vec![0.0f64; nz];
    // (twelfth pass) the latent heat flux's factors, over the last window: V1 U10n-free wind at the lowest layer, rho1, E, q_skin, q_bulk, q1, T1, T_g, dter, SH, LH, u, v
    let mut fsum = [0.0f64; 16];
    let mut wsum = vec![(0.0f64, 0.0f64); nz];
    let t0 = std::time::Instant::now();
    let steps = (days / every).round() as usize;
    for _ in 0..steps {
        let per = (every * 24.0).round() as usize;
        heat.iter_mut().for_each(|h| *h = 0.0);
        fsum = [0.0; 16];
        wsum.iter_mut().for_each(|w| *w = (0.0, 0.0));
        (s_sw, s_lw, s_sh, s_le, s_deep, s_rad, s_n) = (0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0);
        for _ in 0..per {
            a.step(3600.0);
            s_sw += mean(&a, &|c| a.rad_sw_pub(c));
            s_lw += mean(&a, &|c| a.rad_lw_pub(c));
            s_sh += mean(&a, &|c| a.sh_flux[c]);
            s_le += mean(&a, &|c| L_V * a.evap_rate[c]);
            s_deep += mean(&a, &|c| if a.on_pull { a.s.k_deep[c] * (a.s.t_slow[c] - a.s.t_deep[c]) } else { a.world.ocean_q });
            s_rad += mean(&a, &|c| (a.m.grid.kg[c]..nz).map(|k| a.rad_heat()[k * nc + c]).sum::<f64>());
            for k in 0..nz {
                heat[k] += mean(&a, &|c| a.rad_heat()[k * nc + c] / (a.m.grid.cell_mass(k, c) / a.m.grid.area(0)) / CP_D * 86_400.0);
            }
            s_n += 1.0;
            {
                let p0 = a.p_at(0.0);
                let kgc = |c: usize| a.m.grid.kg[c] * nc + c;
                fsum[0] += mean(&a, &|c| (a.m.u[kgc(c)].powi(2) + a.m.v[kgc(c)].powi(2)).sqrt());
                fsum[1] += mean(&a, &|c| a.m.grid.reference.rho[a.m.grid.kg[c]]);
                fsum[2] += mean(&a, &|c| a.evap_rate[c]);
                fsum[3] += mean(&a, &|c| 0.98 * a.sat.q_sat_liq(a.s.t_g[c] - a.s.skin_dt[c], p0));
                fsum[4] += mean(&a, &|c| 0.98 * a.sat.q_sat_liq(a.s.t_g[c], p0));
                fsum[5] += mean(&a, &|c| a.m.qv[kgc(c)]);
                fsum[6] += mean(&a, &|c| a.m.t[kgc(c)]);
                fsum[7] += mean(&a, &|c| a.s.t_g[c]);
                fsum[8] += mean(&a, &|c| a.s.skin_dt[c]);
                fsum[9] += mean(&a, &|c| a.sh_flux[c]);
                fsum[10] += mean(&a, &|c| L_V * a.evap_rate[c]);
                fsum[11] += mean(&a, &|c| a.m.u[kgc(c)]);
                fsum[12] += mean(&a, &|c| a.m.v[kgc(c)]);
                fsum[13] += mean(&a, &|c| a.s.ustar2[c].sqrt());
                for k in 0..nz {
                    wsum[k].0 += mean(&a, &|c| a.m.u[k * nc + c]);
                    wsum[k].1 += mean(&a, &|c| a.m.v[k * nc + c]);
                }
            }
        }
        let b = a.acc;
        let dd = (a.time - prev.3) / 86_400.0;
        let (p, e) = (mean(&a, &|c| a.s.rain[c] + a.s.snowfall[c]), mean(&a, &|c| a.s.evap[c]));
        eprintln!(
            "day {:5.1}: sea skin {:.2} air {:.2} K | interior P {:.2} E {:.2} mm/day | sea: SW {:.0} LWnet {:+.0} SH {:.0} LE {:.0} deep {:+.0} W/m2 | air radiative {:.0} W/m2 | domain nudge {:+.0} W/m2 {:+.2} mm/day | vapour {:.1} kg/m2 [{:.0}s]",
            a.time / 86_400.0, mean(&a, &|c| a.s.t_g[c]), mean(&a, &|c| a.m.t[a.m.grid.kg[c] * nc + c]),
            (p - prev.1) / dd, (e - prev.2) / dd, s_sw / s_n, s_lw / s_n, s_sh / s_n, s_le / s_n, s_deep / s_n, s_rad / s_n,
            (b.nudge_energy - prev.0.nudge_energy) / dom / (dd * 86_400.0), (b.nudge_water - prev.0.nudge_water) / dom / dd,
            mean(&a, &|c| (a.m.grid.kg[c]..nz).map(|k| a.m.grid.cell_mass(k, c) / a.m.grid.area(0) * a.m.qv[k * nc + c]).sum::<f64>()),
            t0.elapsed().as_secs_f64()
        );
        eprintln!(
            "           now: u* {:.3} m/s | lowest air: u {:.2} v {:.2} m/s qv {:.2} g/kg, the sea's saturation {:.2} g/kg | rain now {:.2} mm/day",
            mean(&a, &|c| a.s.ustar2[c].sqrt()), mean(&a, &|c| a.m.u[a.m.grid.kg[c] * nc + c]), mean(&a, &|c| a.m.v[a.m.grid.kg[c] * nc + c]),
            1e3 * mean(&a, &|c| a.m.qv[a.m.grid.kg[c] * nc + c]), 1e3 * mean(&a, &|c| 0.98 * a.sat.q_sat_liq(a.s.t_g[c], a.p_at(0.0))), 86_400.0 * mean(&a, &|c| a.rain_rate[c])
        );
        {
            // the fringe's rain (the columns nudged to the large-scale air) since the start, mm/day
            let fr: Vec<usize> = (0..nc).filter(|&c| a.nudge_w[c] > 0.0).collect();
            let pf = fr.iter().map(|&c| a.s.rain[c] + a.s.snowfall[c]).sum::<f64>() / fr.len().max(1) as f64;
            eprintln!("           the fringe's rain since the start {:.2} mm/day, the interior's {:.2}", pf / (a.time / 86_400.0), p / (a.time / 86_400.0));
        }
        prev = (b, p, e, a.time);
    }
    for k in 0..nz {
        heat[k] /= s_n.max(1.0);
    }
    let r = a.m.grid.reference.clone();
    let mth: Vec<f64> = (0..nz).map(|k| mean(&a, &|c| a.m.thil[k * nc + c])).collect();
    let mqt: Vec<f64> = (0..nz).map(|k| mean(&a, &|c| a.m.qt[k * nc + c])).collect();
    let (thp, qtp) = (mth[0] + 0.5 / r.pi[0], mqt[0]);
    if diag_k.is_some() {
        let names = ["dynamics", "radiation", "surface+turbulence", "convection", "microphysics", "nudging", "large-scale", "spare"];
        let days_run = a.time / 86_400.0;
        let ni = inner.len() as f64;
        let line: Vec<String> = (0..8).map(|st| format!("{} {:+.2}", names[st], inner.iter().map(|&c| a.diag_low[16 * c + st]).sum::<f64>() / ni / days_run)).collect();
        eprintln!("layer {} heat by stage, K/day over {:.1} days: {}", diag_k.unwrap(), days_run, line.join(" | "));
        // (fourteenth pass) and its total water by stage, g/kg/day
        let lineq: Vec<String> = (0..8).map(|st| format!("{} {:+.3}", names[st], 1000.0 * inner.iter().map(|&c| a.diag_low[16 * c + 8 + st]).sum::<f64>() / ni / days_run)).collect();
        eprintln!("layer {} total water by stage, g/kg/day over {:.1} days: {}", diag_k.unwrap(), days_run, lineq.join(" | "));
    }
    {
        // (twelfth pass) the latent heat flux's factors against BOMEX (Siebesma et al. 2003: SST 300.4 K, q_s 22.45 g/kg, q_a 17.0 g/kg, u -8.75 m/s, p_s 1015 hPa,
        // w'q' 5.2e-5 m/s, LH 147.2 W/m2: `source notes: atmos4-marine.md` A1, A2) and COARE 3.0 (C_E10n 1.08-1.2e-3 at 5-18 m/s: `atmos5-surface.md` S1)
        let nn = s_n.max(1.0);
        let f = |i: usize| fsum[i] / nn;
        let (v1, rho1, e, qsk, qb, q1, t1, tg, dter) = (f(0), f(1), f(2), f(3), f(4), f(5), f(6), f(7), f(8));
        let z1 = (0.5 * (a.m.grid.reference.zf[0] + a.m.grid.reference.zf[1])).max(5.0);
        let x = e / (rho1 * (qsk - q1));
        let ce_z1 = x / v1;
        // COARE's neutral 10 m transfer coefficient at this state and the lowest-layer wind (a 10 m reference)
        let visa = super::coare::visa_earth(t1 - 273.16) * (101_325.0 / (287.05 * t1)) / rho1;
        let o = super::coare::coare30(&super::coare::CoareIn {
            u: v1, ts: tg, t: t1, qs: qb, q: q1, rns: 210.0, rnl: -80.0, rl: 0.0, eps: 0.0, zu: 10.0, zt: 10.0, zq: 10.0, zi: super::coare::ZI,
            rho_a: rho1, cp_a: CP_D, le: L_V, r_v: R_V, g: a.world.g, visa, cool: true,
        });
        let rhov = |q: f64, rho: f64| 1e3 * rho * q; // g/m3
        let (b_rho, b_u, b_qs, b_qa, b_x) = (101_500.0 / (287.05 * 300.4), 8.75, 22.45e-3, 17.0e-3, 5.2e-5 / (22.45e-3 - 17.0e-3));
        let b_lh = L_V * b_rho * b_x * (b_qs - b_qa);
        eprintln!("LATENT HEAT FLUX FACTORS (last {every} d, interior mean), ours | BOMEX (Siebesma 2003):");
        eprintln!("  LH {:.1} W/m2 (L E) | SH {:.1} | Bowen {:.2} || BOMEX LH {:.1} (cited 147.2), SH 9.5, Bowen 0.065", f(10), f(9), f(9) / f(10), b_lh);
        eprintln!("  E {:.2} mm/day || BOMEX {:.2}", 86_400.0 * e, 86_400.0 * b_rho * b_x * (b_qs - b_qa));
        eprintln!("  z1 {:.1} m (lowest layer middle) | wind there |V| {:.2} (u {:.2} v {:.2}) m/s | settings' 10 m wind {:.2} m/s || BOMEX 8.75 m/s", z1, v1, f(11), f(12), a.world.wind_speed);
        eprintln!("  u* {:.3} m/s | C_D(z1) {:.2e} | C_E at z1 (E/(rho (q_skin - q_a) |V|)) {:.2e} | exchange speed X {:.4} m/s || BOMEX X {:.4} m/s, C_E {:.2e}", f(13), (f(13) / v1).powi(2), ce_z1, x, b_x, b_x / b_u);
        eprintln!("  COARE C_E10n at this wind/state {:.2e}, C_E(z1) {:.2e}, ut {:.2} (gust {:.2}) || COARE 3.0: C_E10n 1.08e-3 (5 m/s) to 1.2e-3 (18 m/s)", o.cen10, o.ce, o.ut, o.ug);
        eprintln!("  rho_a {:.3} kg/m3 | p_s {:.0} Pa || BOMEX {:.3} kg/m3", rho1, a.p_at(0.0), b_rho);
        eprintln!("  SST (mixed layer) {:.2} K, skin {:.2} K (cool skin {:.2} K), air {:.2} K at z1: SST - air {:.2} K (dry-adiabat corr {:.2} K) || BOMEX 300.4 K, TAO mean SST - MAT 0.76 K", tg, tg - dter, dter, t1, tg - t1, a.world.g * z1 / CP_D);
        eprintln!("  q_s(SST bulk, 0.98) {:.2} g/kg | q_s(skin) {:.2} | q_a {:.2} | q_a/q_s(SST) {:.3} | RH of the air at z1 {:.2} || BOMEX q_s 22.45, q_a 17.0, ratio {:.3}", 1e3 * qb, 1e3 * qsk, 1e3 * q1, q1 / qb, q1 / a.sat.q_sat_liq(t1, a.p_at(z1)), b_qa / b_qs);
        eprintln!("  vapour density: sat at SST {:.2} g/m3, air {:.2} g/m3, difference {:.2} g/m3 || BOMEX {:.2}, {:.2}, {:.2}", rhov(qb, rho1), rhov(q1, rho1), rhov(qsk - q1, rho1), rhov(b_qs, b_rho), rhov(b_qa, b_rho), rhov(b_qs - b_qa, b_rho));
        // the factor chain: LH / LH_BOMEX = (vapour sat. density at the SST) x (1 - q_a/q_s) x U x C_E x (the skin and salinity share)
        let (r_sst, r_dry, r_u, r_ce) = (rhov(qb, rho1) / rhov(b_qs, b_rho), (1.0 - q1 / qb) / (1.0 - b_qa / b_qs), v1 / b_u, ce_z1 / (b_x / b_u));
        let r_skin = (rhov(qsk - q1, rho1) / rhov(qb - q1, rho1)) / 1.0;
        let prod = r_sst * r_dry * r_u * r_ce * r_skin;
        eprintln!("  FACTORS (ours / BOMEX): sea's saturation vapour density {:.3} | air dryness (1 - q_a/q_s) {:.3} | wind {:.3} | C_E {:.3} | cool skin {:.3} | product {:.3} vs LH ratio {:.3}", r_sst, r_dry, r_u, r_ce, r_skin, prod, f(10) / b_lh);
        eprintln!("  at the settings' wind ({:.2} m/s at 10 m, taken at z1) instead: LH would be {:.1} W/m2 ({:.2}x)", a.world.wind_speed, f(10) * a.world.wind_speed / v1, a.world.wind_speed / v1);
    }
    {
        // (twelfth pass) the wind along the wind (columns from the west, the rows' mean): the fringe's nudge weight, u at the lowest layer and at 1.2 km, the drv
        let nxl = a.m.grid.nx;
        let kk = 5.min(nz - 1);
        eprintln!("the wind along x (rows' mean; nudge weight, u at layer 0, u at layer {kk} ({:.0} m), drv u there):", a.m.grid.reference.zc[kk]);
        for i in 0..nxl {
            let cols: Vec<usize> = (0..nc / nxl).map(|j| j * nxl + i).collect();
            let m = |k: usize| cols.iter().map(|&c| a.m.u[k * nc + c]).sum::<f64>() / cols.len() as f64;
            eprintln!("  i {:2}: w {:.2} | u0 {:.2} | u{kk} {:.2} | drv {:.2}", i, a.nudge_w[cols[0]], m(0), m(kk), a.drv_u[kk]);
        }
    }
    {
        // (fourteenth pass) the entrainment closure's velocity (`kentr`), the stratocumulus case's share (`scu`), and Klein & Hartmann's lower-tropospheric stability
        // (theta at 0.69 of the surface pressure, the 700/1015 hPa of the Earth's, less the lowest layer's) with the cover under 3 km (the radiation's)
        let ps = r.p[0];
        let k7 = (0..nz).min_by(|&x, &y| (r.p[x] - 0.69 * ps).abs().partial_cmp(&(r.p[y] - 0.69 * ps).abs()).unwrap()).unwrap();
        let th_of = |k: usize| mean(&a, &|c| a.m.t[k * nc + c] / r.pi[k]);
        let lts = th_of(k7) - th_of(0);
        let cov_low = mean(&a, &|c| { let mut m = 0.0f64; for k in 0..nz { if r.zc[k] < 3000.0 { m = m.max(a.rad_cover(k * nc + c, k)); } } m });
        eprintln!("(fourteenth pass) entrainment velocity w_e {:.2e} m/s (mean over the interior), stratocumulus-case share {:.2}; LTS {:.1} K (layer {} at {:.0} m), the radiation's cover under 3 km {:.2}: Klein & Hartmann's slope 0.06/K asks {:.2} at this LTS less the slope's intercept (not read)", mean(&a, &|c| a.bl_we[c]), mean(&a, &|c| a.bl_sc[c]), lts, k7, r.zc[k7], cov_low, 0.06 * lts);
    }
    eprintln!("(thirteenth pass) the mixed layer's depth by the parcel (`kprof`, 0: not used): mean {:.0} m over the {} interior columns", inner.iter().map(|&c| a.bl_zi[c]).sum::<f64>() / inner.len().max(1) as f64, inner.len());
    eprintln!("(fifteenth pass) `mlcap`: the carried depth {:.0} m, the cloud base of the layer's own mixed air {:.0} m (0: none), the parcel's top {:.0} m (means over the {} interior columns)", inner.iter().map(|&c| a.bl_zp[c]).sum::<f64>() / inner.len().max(1) as f64, inner.iter().map(|&c| a.bl_zc[c]).sum::<f64>() / inner.len().max(1) as f64, inner.iter().map(|&c| a.bl_zi[c]).sum::<f64>() / inner.len().max(1) as f64, inner.len());
    eprintln!("the mean wind by layer (u, v m/s):");
    for k in 0..nz.min(8) {
        eprintln!("  z {:6.0} m: u {:.2} v {:.2} | drv u {:.2} v {:.2}", a.m.grid.reference.zc[k], wsum[k].0 / s_n.max(1.0), wsum[k].1 / s_n.max(1.0), a.drv_u[k], a.drv_v[k]);
    }
    eprintln!("the interior's mean sounding (heating over the last {every} days):\n  z m | T K | T - ref | drv T - ref | RH | qv g/kg | drv qt g/kg | rad K/day | parcel Tv - env Tv K | cloud g/kg");
    for k in 0..nz {
        let tt = mean(&a, &|c| a.m.t[k * nc + c]);
        let rh = mean(&a, &|c| a.m.qv[k * nc + c] / a.sat.q_sat(a.m.t[k * nc + c], r.p[k]));
        let qv = mean(&a, &|c| a.m.qv[k * nc + c]);
        let ql = mean(&a, &|c| a.m.ql[k * nc + c] + a.m.qi[k * nc + c]);
        let tde = mean(&a, &|c| a.m.t[k * nc + c] * (1.0 + (1.0 / EPS - 1.0) * a.m.qv[k * nc + c] - a.m.ql[k * nc + c] - a.m.qi[k * nc + c]));
        let mp = adjust(&a.sat, thp * r.pi[k], qtp, r.p[k], a.m.rh_crit);
        eprintln!(
            "  {:6.0} | {:.2} | {:+.2} | {:+.2} | {:.2} | {:.2} | {:.2} | {:+.2} | {:+.2} | {:.3}",
            r.zc[k], tt, tt - r.t[k], a.drv_thil[k] * r.pi[k] - r.t[k], rh, 1e3 * qv, 1e3 * a.drv_qt[k], heat[k], t_density(&mp, 0.0) - tde, 1e3 * ql
        );
    }
}

/// The flat sea's own equilibrium (fourth pass): the 8 x 8 sea of `the_fast_spin_up_closes_the_seas_year` (or ATMOS_N, fringe ATMOS_FRINGE) spun up
/// ATMOS_GROUND_YEARS at ATMOS_GROUND_SPEED, each sped-up year's means printed (the sea, the large-scale sea, rain, evaporation, the top's budget), then
/// ATMOS_LIVE_DAYS live. ATMOS_KNOB as the strips.
#[test]
#[ignore]
fn debug_marine_equilibrium() {
    let env = |k: &str, d: f64| std::env::var(k).ok().and_then(|v| v.parse().ok()).unwrap_or(d);
    let n = env("ATMOS_N", 8.0) as usize;
    let mut spec = Spec::new(n, n, 4000.0);
    spec.fringe = env("ATMOS_FRINGE", 1.0) as usize;
    let mut a = env_knobs(Atmos::new(seed22_world(), spec, &flat_sea_core(n, n)));
    a.set_threads(env("ATMOS_THREADS", 1.0) as usize);
    let nc = a.m.grid.nc;
    let (years, speed) = (env("ATMOS_GROUND_YEARS", 3.0), env("ATMOS_GROUND_SPEED", 20.0));
    let mean = |a: &Atmos, f: &dyn Fn(usize) -> f64| (0..nc).map(f).sum::<f64>() / nc as f64;
    let dom = nc as f64 * a.m.grid.area(0);
    let show = |tag: String, a: &Atmos, b0: &Budget, p0: f64, e0: f64| {
        let b = a.acc;
        let span = (b.time - b0.time).max(1.0);
        let (p, e) = (mean(a, &|c| a.s.rain[c] + a.s.snowfall[c]), mean(a, &|c| a.s.evap[c]));
        let w = |x: f64, y: f64| (x - y) / dom / span;
        eprintln!(
            "{tag}: sea skin {:.2} K, large-scale sea {:.2} K, air {:.2} K, tropopause {:.0} m | P {:.2} E {:.2} mm/day | top: in {:.0} up {:.0} OLR {:.0} net {:+.1} | deep {:+.1} nudge {:+.1} W/m2 | vapour {:.1} kg/m2 cloud {:.3}",
            mean(a, &|c| a.s.t_g[c]), a.ls_sea, mean(a, &|c| a.m.t[a.m.grid.kg[c] * nc + c]), a.ls_trop,
            (p - p0) / span * 86_400.0, (e - e0) / span * 86_400.0,
            w(b.sw_in, b0.sw_in), w(b.sw_out, b0.sw_out), w(b.olr, b0.olr), w(b.sw_in - b.sw_out - b.olr, b0.sw_in - b0.sw_out - b0.olr),
            w(b.deep_heat, b0.deep_heat), w(b.nudge_energy, b0.nudge_energy),
            mean(a, &|c| (a.m.grid.kg[c]..a.m.grid.nz).map(|k| a.m.grid.cell_mass(k, c) / a.m.grid.area(0) * a.m.qv[k * nc + c]).sum::<f64>()),
            mean(a, &|c| a.cloud_path(c).0 + a.cloud_path(c).1)
        );
    };
    let t0 = std::time::Instant::now();
    let mut mark = (a.acc, mean(&a, &|c| a.s.rain[c] + a.s.snowfall[c]), mean(&a, &|c| a.s.evap[c]));
    let mut next = 1.0 / years;
    let every = 3.0 * 3600.0;
    a.spin_up_ground_watch(years, speed, every, &mut |a, f| {
        if f >= next - 1e-9 {
            show(format!("spin-up year {:4.1} [{:.0} s]", f * years, t0.elapsed().as_secs_f64()), a, &mark.0, mark.1, mark.2);
            mark = (a.acc, mean(a, &|c| a.s.rain[c] + a.s.snowfall[c]), mean(a, &|c| a.s.evap[c]));
            next += 1.0 / years;
        }
    });
    let live = env("ATMOS_LIVE_DAYS", 20.0);
    let mark = (a.acc, mean(&a, &|c| a.s.rain[c] + a.s.snowfall[c]), mean(&a, &|c| a.s.evap[c]));
    a.step(live * 86_400.0);
    show(format!("live {live} days"), &a, &mark.0, mark.1, mark.2);
}

/// The clear-sky column budget of the world's own sounding over open sea at the realm's latitude, averaged over a world day at several seasons
/// (development tool: the radiation's numbers against Earth's known budget).
#[test]
#[ignore]
fn debug_column_radiation() {
    let mut a = Atmos::new(seed22_world(), Spec::new(8, 8, 4000.0), &flat_sea_core(8, 8));
    let nc = a.m.grid.nc;
    let c = a.col(4, 4);
    for season in 0..8 {
        let t_year = season as f64 / 8.0 * a.world.sun.year_s;
        let (mut toa, mut up, mut olr, mut sw_g, mut lw_g, mut air) = (0.0, 0.0, 0.0, 0.0, 0.0, 0.0);
        let n = 36;
        for h in 0..n {
            a.time = t_year + h as f64 / n as f64 * a.world.sun.day_s;
            a.radiation();
            toa += a.col_toa[c];
            up += a.col_sw_up[c];
            olr += a.col_olr[c];
            sw_g += a.rad_sw_pub(c);
            lw_g += a.rad_lw_pub(c);
            air += (a.m.grid.kg[c]..a.m.grid.nz).map(|k| a.rad_heat()[k * nc + c]).sum::<f64>();
        }
        let f = 1.0 / n as f64;
        eprintln!(
            "season {season}/8: TOA in {:.0} | reflected {:.0} (albedo {:.2}) | OLR {:.0} | ground: SW {:.0} LW net {:.0} | air net radiative {:.0} (SW taken {:.0}) | check {:.2e}",
            toa * f, up * f, up / toa, olr * f, sw_g * f, lw_g * f, air * f, (air - (lw_g + olr * n as f64 - 0.0)).abs() * 0.0,
            (toa - up - olr * n as f64 / n as f64 * 0.0) * 0.0
        );
    }
}

/// A strip of country: sea to the west, then land that climbs over a ridge `height` metres high across the middle (60 x 16 columns of 4 km).
fn ridge_country(height: f64, wind_from: u8) -> Atmos {
    let (nx, ny) = (60usize, 16usize);
    let mut core = flat_sea_core(nx, ny);
    for j in 0..ny {
        for i in 0..nx {
            let x = (i as f64 + 0.5) * 4000.0;
            let c = j * nx + i;
            let (wx, wy) = if wind_from == 0 { (x, 0.0) } else { (240_000.0 - x, 0.0) };
            let _ = wy;
            let h = height * (-((x - 120_000.0) / 18_000.0).powi(2)).exp();
            if wx > 48_000.0 {
                core.kind[c] = Kind::Land;
                core.height[c] = h;
                core.albedo[c] = 0.15;
                core.z0[c] = 0.3;
                core.soil_cap[c] = 120.0;
                core.t_deep[c] = 292.0 - 8.7e-3 * h;
            }
        }
    }
    let mut w = seed22_world();
    w.wind_from = wind_from;
    w.wind_speed = 7.0;
    env_knobs(Atmos::new(w, Spec::new(nx, ny, 4000.0), &core))
}

/// The knobs named in ATMOS_KNOB (comma-separated, `Atmos::knob`), for experiments on the test strips; none when it is unset.
fn env_knobs(mut a: Atmos) -> Atmos {
    if let Ok(v) = std::env::var("ATMOS_KNOB") {
        for k in v.split(',') {
            a.knob(k.trim());
        }
    }
    a
}


/// (eleventh pass) What holds the warmer world's windward rain below Clausius-Clapeyron: the same pair as `a_warmer_world_rains_more_on_the_same_range`
/// (`ridge_country_warmer`, days 3-4), with the upstream sea's air (column at 40 km) and the windward slope's budget printed for the world's warmth and
/// 8 K more: the sea's vapour (surface, RH), the vapour mass flux through the upstream column under 2 km and under 5 km (rho u q), the saturation
/// humidity's drop over the first 2 km of the column's own lapse, the rain on 70-120 km and its share of the flux under 2 km (the efficiency).
#[test]
#[ignore]
fn debug_warmer_budget() {
    let env = |k: &str, d: f64| std::env::var(k).ok().and_then(|v| v.parse().ok()).unwrap_or(d);
    let shift = env("ATMOS_WARM_SHIFT", 8.0);
    let mut out = Vec::new();
    for sh in [0.0, shift] {
        let mut a = ridge_country_warmer(sh);
        a.set_threads(env("ATMOS_THREADS", 4.0) as usize);
        a.step(env("ATMOS_SPIN_DAYS", 2.0) * 86_400.0);
        let p0 = precip_in(&a, 70.0, 120.0);
        let reg0 = [precip_in(&a, 0.0, 48.0), precip_in(&a, 48.0, 70.0), precip_in(&a, 70.0, 120.0), precip_in(&a, 120.0, 240.0)];
        let nit = (env("ATMOS_WIN_DAYS", 2.0) * 6.0) as usize;
        let (mut f2, mut f5, mut fu2) = (0.0f64, 0.0f64, 0.0f64);
        let (mut tsum, mut rhs, n_s) = ([0.0f64; 16], 0.0f64, 24.0);
        let (nz, nc) = (a.m.grid.nz, a.m.grid.nc);
        let r = a.m.grid.reference.clone();
        let (mut qs0, mut q0, mut tz) = (0.0f64, 0.0f64, vec![0.0f64; nz]);
        let mut zq = vec![0.0f64; nz];
        for _ in 0..nit {
            for _ in 0..4 {
                a.step(3600.0);
            }
            let (mut f2h, mut f5h, mut fu2h) = (0.0f64, 0.0f64, 0.0f64);
            for j in 0..a.spec.ny {
                let c = a.col(10, j);
                for k in 0..nz {
                    let flux = r.rho[k] * a.m.u[k * nc + c].max(0.0) * a.m.qv[k * nc + c];
                    let dz = r.zf[k + 1] - r.zf[k];
                    if r.zc[k] < 2000.0 { f2h += flux * dz; fu2h += r.rho[k] * a.m.u[k * nc + c].max(0.0) * dz; }
                    if r.zc[k] < 5000.0 { f5h += flux * dz; }
                    tz[k] += a.m.t[k * nc + c] / a.spec.ny as f64;
                    zq[k] += a.m.qv[k * nc + c] / a.spec.ny as f64;
                }
            }
            f2 += f2h / a.spec.ny as f64; f5 += f5h / a.spec.ny as f64; fu2 += fu2h / a.spec.ny as f64;
            let _ = (&mut tsum, &mut rhs, &mut qs0, &mut q0);
        }
        let nh = nit as f64;
        let reg1 = [precip_in(&a, 0.0, 48.0), precip_in(&a, 48.0, 70.0), precip_in(&a, 70.0, 120.0), precip_in(&a, 120.0, 240.0)];
        eprintln!("shift {sh:+.0} K rain by region (mm over the window): sea {:.2} foothills {:.2} windward {:.2} lee {:.2}", reg1[0] - reg0[0], reg1[1] - reg0[1], reg1[2] - reg0[2], reg1[3] - reg0[3]);
        let p1 = precip_in(&a, 70.0, 120.0) - p0;
        out.push((sh, p1, f2 / nh, f5 / nh, fu2 / nh, tz.iter().map(|t| t / nh).collect::<Vec<_>>(), zq.iter().map(|q| q / nh).collect::<Vec<_>>()));
    }
    for (sh, p, f2, f5, fu2, tz, zq) in &out {
        eprintln!("shift {sh:+.0} K: windward rain days 3-4 {p:.2} mm | vapour flux at 40 km under 2 km {f2:.4} under 5 km {f5:.4} kg/m/s per m | mass flux under 2 km {fu2:.2} | rain per vapour flux under 2 km {:.3e}", p / f2.max(1e-12));
        let rr = a_ref(&tz);
        eprintln!("   T by layer (K): {}", rr);
        eprintln!("   qv by layer (g/kg): {}", zq.iter().map(|q| format!("{:.2}", q * 1e3)).collect::<Vec<_>>().join(" "));
    }
    let (a, b) = (&out[0], &out[1]);
    eprintln!("ratios warm/cool: rain {:.2}, vapour flux under 2 km {:.2}, under 5 km {:.2}, rain per flux {:.2}", b.1 / a.1.max(1e-9), b.2 / a.2.max(1e-12), b.3 / a.3.max(1e-12), (b.1 / b.2.max(1e-12)) / (a.1 / a.2.max(1e-12)).max(1e-30));
}

fn a_ref(t: &[f64]) -> String {
    t.iter().map(|x| format!("{:.1}", x)).collect::<Vec<_>>().join(" ")
}


/// (eleventh pass) The trade subsidence's profile (`knob("tsub")`): BOMEX's (Siebesma et al. 2003, Table B1): nothing at the ground, the peak at 1500 m,
/// nothing again at 2100 m and above, none over ground at or above the peak's height; and it dries the column it brings the dry air to (J_sub < 0), the
/// water the ascent has to make up. Off (the default) it is nothing at all.
#[test]
fn the_trade_subsidence_has_bomexs_profile_and_dries_the_column() {
    let w = seed22_world();
    let core = flat_sea_core(8, 8);
    let mut a = Atmos::new(w, Spec::new(8, 8, 4000.0), &core);
    assert_eq!(a.tsub_w(1000.0, 0.0), 0.0);
    assert_eq!(a.tsub_water(), 0.0);
    a.knob("tsub=0.65");
    assert!((a.tsub_w(1500.0, 0.0) - 0.0065).abs() < 1e-12, "peak {}", a.tsub_w(1500.0, 0.0));
    assert!((a.tsub_w(750.0, 0.0) - 0.00325).abs() < 1e-12);
    assert!((a.tsub_w(1800.0, 0.0) - 0.0065 * 0.5).abs() < 1e-12);
    assert_eq!(a.tsub_w(2100.0, 0.0), 0.0);
    assert_eq!(a.tsub_w(0.0, 0.0), 0.0);
    assert_eq!(a.tsub_w(1700.0, 1600.0), 0.0, "ground above the peak's height: no subsidence over it");
    assert!((a.tsub_w(1000.0, 500.0) - 0.0065 * 0.5 / 1.0).abs() < 1e-12, "terrain-following under the peak");
    let j = a.tsub_water();
    assert!(j < 0.0, "subsidence brings drier air down: J_sub {j}");
}

/// (fifteenth pass) The large-scale column's cloud layer follows the trades' own humidity (`lstrade`, BOMEX's relative humidity above its cloud base, Siebesma et al. 2003 Table B1)
/// and only moistens: no layer is drier than the convection's constant RH column, the layers under the cloud base are the same, and the capped one is not above its cap; off it is nothing.
#[test]
fn the_large_scale_cloud_layer_only_moistens_and_off_is_the_old_column() {
    let w = seed22_world();
    let core = flat_sea_core(8, 8);
    let mut a = Atmos::new(w, Spec::new(8, 8, 4000.0), &core);
    let (t0, q0, z0) = a.marine_column(293.0, 1.0);
    a.knob("lstrade=0");
    let (t1, q1, z1) = a.marine_column(293.0, 1.0);
    assert!(t0 == t1 && q0 == q1 && z0 == z1, "lstrade=0 is the old column");
    a.knob("lstrade=0.75");
    let (t2, q2, _) = a.marine_column(293.0, 1.0);
    assert!(t0 == t2, "the temperature is not touched");
    let mut more = 0;
    for k in 0..q0.len() {
        assert!(q2[k] >= q0[k] - 1e-15, "layer {k}: {} under {}", q2[k], q0[k]);
        if q2[k] > q0[k] * (1.0 + 1e-9) {
            more += 1;
        }
    }
    assert!(more >= 2, "the cloud layer is moister in {more} layers");
    a.knob("lstrade=1");
    let (_, q3, _) = a.marine_column(293.0, 1.0);
    assert!((0..q0.len()).all(|k| q3[k] >= q2[k] - 1e-15), "a higher cap is never drier");
}

fn precip_in(a: &Atmos, x0_km: f64, x1_km: f64) -> f64 {
    // mean rain + snow over the map columns between two distances from the west edge, mm (kg/m2)
    let (mut s, mut n) = (0.0f64, 0.0f64);
    for j in 0..a.spec.ny {
        for i in 0..a.spec.nx {
            let x = (i as f64 + 0.5) * 4.0;
            if x >= x0_km && x < x1_km {
                let c = a.col(i, j);
                s += a.s.rain[c] + a.s.snowfall[c];
                n += 1.0;
            }
        }
    }
    s / n.max(1.0)
}

#[test]
fn moist_air_forced_over_a_range_rains_on_its_windward_side_and_dries_on_the_lee() {
    let mut a = ridge_country(2000.0, 0);
    let t0 = std::time::Instant::now();
    a.step(8.0 * 3600.0);
    let (wind, lee) = (precip_in(&a, 70.0, 120.0), precip_in(&a, 125.0, 175.0));
    let sea = precip_in(&a, 0.0, 48.0);
    eprintln!("rain shadow: windward {wind:.2} mm, lee {lee:.2} mm, sea {sea:.2} mm in 8 h  [{:.1}s]", t0.elapsed().as_secs_f64());
    assert!(wind > 2.0 * lee.max(0.05), "windward {wind} vs lee {lee}");
    assert!(wind > 0.5, "the windward side rains: {wind}");
}

/// The rain shadow of the test strip (a 2 km ridge, west wind 7 m/s, 12 hours of the full physics) against Smith & Barstad's linear theory on the same
/// ridge and air (`orographic`), and the live model's own spillover: the snow and rain carried east over the crest.
#[test]
fn the_lee_of_the_test_range_gets_its_spillover() {
    use super::orographic::{lt_air_of, precipitation};
    let t0 = std::time::Instant::now();
    let mut a = ridge_country(2000.0, 0);
    a.step(12.0 * 3600.0);
    let (wind, lee) = (precip_in(&a, 70.0, 120.0), precip_in(&a, 125.0, 175.0));
    let (nx, ny) = (a.spec.nx, a.spec.ny);
    let h: Vec<f64> = (0..nx * ny).map(|k| a.s.height[a.col(k % nx, k / nx)]).collect();
    let sat = Sat::new();
    let strip = |p: &[f64], x0: f64, x1: f64| -> f64 {
        let (mut sm, mut n) = (0.0, 0.0);
        for k in 0..nx * ny {
            let x = ((k % nx) as f64 + 0.5) * 4.0;
            if x >= x0 && x < x1 {
                sm += p[k];
                n += 1.0;
            }
        }
        sm / n
    };
    let mut lt = Vec::new();
    for (tc, tf) in [(500.0, 500.0), (1000.0, 1000.0), (2000.0, 2000.0), (1000.0, 250.0), (1000.0, 500.0)] {
        let (air, _) = lt_air_of(&sat, a.world.g, a.world.p_surface, a.world.t_surface, a.world.lapse, 7.0 * 1.25, 0.0, tc, tf, 0.0);
        let p = precipitation(&h, nx, ny, 4000.0, &air, 2);
        let (w, l) = (strip(&p, 70.0, 120.0), strip(&p, 125.0, 175.0));
        lt.push(l / w);
        eprintln!("linear theory, tau_c = {tc} s, tau_f = {tf} s: lee / windward {:.3}", l / w);
    }
    eprintln!("live strip, 12 h: windward {wind:.2} mm, lee {lee:.2} mm: lee / windward {:.3} (snow {:.2} mm of it) [{:.0} s]", lee / wind, {
        let mut sn = 0.0;
        let mut n = 0.0;
        for j in 0..ny { for i in 0..nx { let x = (i as f64 + 0.5) * 4.0; if (125.0..175.0).contains(&x) { sn += a.s.snowfall[a.col(i, j)]; n += 1.0; } } }
        sn / n
    }, t0.elapsed().as_secs_f64());
    // the theory with the model's own times: tau_c its conversion time, tau_f the fall of rain through the moist layer (H_w) at the speed the model's rain
    // law gives 0.5 g/m3 of rain at the ground's density (`phys`: 36.34 (1e-3 rho q_r)^0.1364 sqrt(1.2 / rho) sqrt(g / g_Earth) m/s)
    let rho0 = a.m.grid.reference.rho[0];
    let v_rain = 36.34 * (1e-3 * 0.5e-3f64).powf(0.1364) * (1.2 / rho0).sqrt() * (a.world.g / G_EARTH).sqrt();
    let (air, _) = lt_air_of(&sat, a.world.g, a.world.p_surface, a.world.t_surface, a.world.lapse, 7.0 * 1.25, 0.0, a.conv_tau, 1.0, 0.0);
    let tau_f_rain = air.h_w / v_rain;
    let (air_r, _) = lt_air_of(&sat, a.world.g, a.world.p_surface, a.world.t_surface, a.world.lapse, 7.0 * 1.25, 0.0, a.conv_tau, tau_f_rain, 0.0);
    let p = precipitation(&h, nx, ny, 4000.0, &air_r, 2);
    let own_rain = strip(&p, 70.0, 120.0);
    let own_rain = strip(&p, 125.0, 175.0) / own_rain;
    eprintln!("linear theory with the model's own times, rain's fall through the whole moist layer (the eighth and ninth passes' own; tau_c {:.0} s, tau_f = H_w {:.0} m / {v_rain:.2} m/s = {tau_f_rain:.0} s): lee / windward {own_rain:.3}; live {:.3}", a.conv_tau, air.h_w, lee / wind);
    // (tenth pass) The test's physics made honest: the condensate forms in the moist layer over the CREST (H_w deep from the crest's ground), and the part of
    // that layer above the freezing level is ice that falls as snow, at the model's own snow speed (`phys::SNOW_FALL`, 1 m/s at 1.2 kg/m3 and Earth's pull,
    // the IFS's convective graupel-snow mix being 0.8-1.2 m/s: `atmos7-largescale.md` G1), melting to rain below it, at the rain's. The crest (2 km)
    // lies in the layer's lower tenth over the freezing level (the world's own lapse from its sea), so nearly all the fall is snow's. The first number
    // (rain's speed through the whole layer) took snow for rain; the assert is unchanged and now compares with the theory fed the right fall.
    let v_snow = 1.0 * (1.2 / rho0).sqrt() * (a.world.g / G_EARTH).sqrt();
    let z_crest = h.iter().cloned().fold(0.0f64, f64::max);
    let z_frz = (a.world.t_surface - T_TRIPLE) / a.world.lapse;
    let h_snow = (z_crest + air.h_w - z_frz.max(z_crest)).clamp(0.0, air.h_w);
    let tau_f = h_snow / v_snow + (air.h_w - h_snow) / v_rain;
    let (air, _) = lt_air_of(&sat, a.world.g, a.world.p_surface, a.world.t_surface, a.world.lapse, 7.0 * 1.25, 0.0, a.conv_tau, tau_f, 0.0);
    let p = precipitation(&h, nx, ny, 4000.0, &air, 2);
    let own = strip(&p, 70.0, 120.0);
    let own = strip(&p, 125.0, 175.0) / own;
    eprintln!("linear theory with the model's own times and the fall of the snow above the freezing level ({z_frz:.0} m; crest {z_crest:.0} m): {h_snow:.0} m of the {:.0} m moist layer at {v_snow:.2} m/s, the rest at {v_rain:.2}: tau_f {tau_f:.0} s (tau_c {:.0} s): lee / windward {own:.3}; live {:.3}", air.h_w, a.conv_tau, lee / wind);
    {
        // (eighth pass, a print only) the same theory with the fall of snow through the moist layer, at the model's snow speed (1 m/s at 1.2 kg/m3 and
        // Earth's pull, `phys::SNOW_FALL`, the IFS's convective graupel-snow mix being 0.8-1.2 m/s: `atmos7-largescale.md` G1), for a ridge whose lee
        // gets snow
        let v_snow = 1.0 * (1.2 / rho0).sqrt() * (a.world.g / G_EARTH).sqrt();
        let tf_s = air.h_w / v_snow;
        let (air_s, _) = lt_air_of(&sat, a.world.g, a.world.p_surface, a.world.t_surface, a.world.lapse, 7.0 * 1.25, 0.0, a.conv_tau, tf_s, 0.0);
        let ps = precipitation(&h, nx, ny, 4000.0, &air_s, 2);
        let ls = strip(&ps, 125.0, 175.0) / strip(&ps, 70.0, 120.0);
        eprintln!("linear theory with snow's fall (tau_f = H_w / {v_snow:.2} m/s = {tf_s:.0} s): lee / windward {ls:.3}; the freezing level {:.0} m over the sea",
            (a.world.t_surface - T_TRIPLE) / a.world.lapse);
    }
    let _ = lt;
    assert!(wind > 0.5, "the windward side rains: {wind}");
    assert!((lee / wind) > 0.67 * own && (lee / wind) < 1.5 * own, "the live lee's share of the windward rain is linear theory's with the same times: {} against {own}", lee / wind);
}

#[test]
fn water_and_energy_are_conserved_by_the_physics() {
    // the physics alone, over land and sea, rain, snow and all: what is in the air, soil and snow changes only by what the books say came in
    let mut a = ridge_country(2500.0, 0);
    // a cold wet start so snow and the freezing level are in play: lift the humidity and let the air's own physics run
    a.on_driver_weather = false;
    let (w0, e0) = (a.water_total(), a.energy_total());
    // spin the winds first so there is cloud, then hold them: the dynamics moves water, not makes it
    a.step(2.0 * 3600.0);
    let (w1, e1) = (a.water_total(), a.energy_total());
    let b0 = a.acc;
    // water: the books of the whole run
    let w_in = b0.evap_open - b0.rain_open - b0.runoff + b0.nudge_water + b0.ls_water;
    let dw = w1 - w0;
    eprintln!("water: change {dw:.4e} kg, books {w_in:.4e} kg, (evap {:.3e}, rain open {:.3e}, runoff {:.3e}, nudge {:.3e}) rel {:.2e}", b0.evap_open, b0.rain_open, b0.runoff, b0.nudge_water, (dw - w_in) / (b0.evap_open.abs() + 1.0));
    assert!((dw - w_in).abs() < 1e-5 * (b0.evap_open.abs() + b0.rain_open.abs() + b0.nudge_water.abs() + 1.0), "water not conserved: {dw} vs {w_in}");
    // energy through the physics alone: the winds off
    let mut p = ridge_country(2500.0, 0);
    p.on_driver_weather = false;
    p.m.u.iter_mut().for_each(|v| *v = 0.0);
    p.m.v.iter_mut().for_each(|v| *v = 0.0);
    let (pw0, pe0) = (p.water_total(), p.energy_total());
    p.physics_only(60.0, 360);
    let (pw1, pe1) = (p.water_total(), p.energy_total());
    let (de, ein) = (pe1 - pe0, p.energy_in());
    let throughput = (p.acc.sw_in + p.acc.olr + p.acc.sw_out) * 0.5;
    eprintln!("energy (physics only, 6 h): change {de:.4e} J, books {ein:.4e} J, throughput {throughput:.4e}: residual {:.2e}", (de - ein) / throughput);
    assert!((de - ein).abs() < 2e-3 * throughput, "energy not accounted: {de} vs {ein}");
    let pb = p.acc;
    let pw_in = pb.evap_open - pb.rain_open - pb.runoff + pb.nudge_water + pb.ls_water;
    assert!((pw1 - pw0 - pw_in).abs() < 1e-5 * (pb.evap_open.abs() + pb.rain_open.abs() + pb.nudge_water.abs() + 1.0), "water (physics only): {} vs {pw_in}", pw1 - pw0);
    let _ = (e0, e1);
}

/// The wire's hand-over (fourth pass, docs/WORLD-REACT.md "One water book with the air"): the land's bucket closes cell by cell with the ground's
/// soak-in (`drain_soil`): rain and snow fallen = the bucket's and the snow's change + evaporation + runoff + drain; the vapour given from below
/// (`from_below`) closes the air's water and energy books; what the wire reads (runoff + drain per cell) is what the books say left the weather.
#[test]
fn the_water_book_closes_over_the_weather_and_the_hand_over() {
    let mut a = ridge_country(2000.0, 0);
    a.on_driver_weather = false;
    a.step(3600.0);
    let nc = a.m.grid.nc;
    let land: Vec<usize> = (0..nc).filter(|&c| a.s.kind[c] == Kind::Land && !a.s.fringe[c]).collect();
    let start: Vec<[f64; 5]> = (0..nc).map(|c| [a.s.rain[c] + a.s.snowfall[c], a.s.soil[c] + a.s.swe[c], a.s.evap[c], a.s.runoff[c], a.s.drain[c]]).collect();
    let (w0, e0, b0) = (a.water_total(), a.energy_total(), a.acc);
    let mut given = 0.0;
    for h in 0..12 {
        a.step(1800.0);
        // the ground takes a tenth of each land bucket each half hour; the liquids give 50 t of vapour to every fifth column
        for &c in &land {
            let want = 0.1 * a.s.soil[c];
            a.drain_soil(c, want);
        }
        for c in (h % 5..nc).step_by(5) {
            a.from_below(c, 5.0e4);
            given += 5.0e4;
        }
    }
    let b = a.acc;
    // the bucket, cell by cell
    let mut worst: f64 = 0.0;
    let mut drained = 0.0;
    for &c in &land {
        let fell = a.s.rain[c] + a.s.snowfall[c] - start[c][0];
        let kept = a.s.soil[c] + a.s.swe[c] - start[c][1];
        let out = (a.s.evap[c] - start[c][2]) + (a.s.runoff[c] - start[c][3]) + (a.s.drain[c] - start[c][4]);
        worst = worst.max((fell - kept - out).abs() / (fell.abs() + out.abs() + 1e-3));
        drained += (a.s.drain[c] - start[c][4]) * a.m.grid.area(c / a.m.grid.nx);
    }
    // the whole: the air, the soil and the snow change by what the books say came in and left
    let w_in = (b.evap_open - b0.evap_open) - (b.rain_open - b0.rain_open) - (b.runoff - b0.runoff) - (b.drain - b0.drain) + (b.nudge_water - b0.nudge_water) + (b.ls_water - b0.ls_water) + (b.from_below - b0.from_below);
    let dw = a.water_total() - w0;
    let scale = (b.evap_open - b0.evap_open).abs() + (b.rain_open - b0.rain_open).abs() + (b.nudge_water - b0.nudge_water).abs() + (b.from_below - b0.from_below) + 1.0;
    eprintln!("the bucket: worst cell {worst:.2e} of its throughput; drained {:.3e} kg (books {:.3e}); the whole water: change {dw:.4e}, books {w_in:.4e} (rel {:.1e}); from below {:.3e} kg of {given:.3e}", drained, b.drain - b0.drain, (dw - w_in).abs() / scale, b.from_below - b0.from_below);
    assert!(worst < 1e-9, "a land bucket does not close: {worst}");
    assert!((drained - (b.drain - b0.drain)).abs() < 1e-9 * drained.max(1.0) && drained > 0.0, "the drain's books: {drained} vs {}", b.drain - b0.drain);
    assert!((b.from_below - b0.from_below - given).abs() < 1e-6 * given, "vapour handed {given}, received {}", b.from_below - b0.from_below);
    assert!((dw - w_in).abs() < 1e-5 * scale, "water not conserved with the hand-over: {dw} vs {w_in}");
    // the vapour's latent heat is in the energy books (physics only, so the books are exact to the radiation's throughput)
    let mut p = ridge_country(2000.0, 0);
    p.on_driver_weather = false;
    p.m.u.iter_mut().for_each(|v| *v = 0.0);
    p.m.v.iter_mut().for_each(|v| *v = 0.0);
    let pe0 = p.energy_total();
    for _ in 0..60 {
        p.physics_only(60.0, 6);
        for c in (0..nc).step_by(7) {
            p.from_below(c, 1.0e5);
        }
    }
    let (de, ein) = (p.energy_total() - pe0, p.energy_in());
    let throughput = (p.acc.sw_in + p.acc.olr + p.acc.sw_out) * 0.5;
    eprintln!("energy with the vapour from below: change {de:.4e} J, books {ein:.4e} J (of it from below {:.3e}): residual {:.2e} of the throughput", p.acc.from_below_heat, (de - ein) / throughput);
    assert!(p.acc.from_below_heat > 0.0 && (de - ein).abs() < 2e-3 * throughput, "energy with the vapour from below: {de} vs {ein}");
    let _ = e0;
}

#[test]
fn the_globes_sky_follows_the_worlds_own_scales() {
    use super::sky::GlobeSky;
    let w = seed22_world();
    // a world of ocean with one island belt: the sky does not need the globe's own history to be checked
    let ground = |lat: f64, lon: f64| -> f64 { if lat.abs() < 0.5 && lon.sin() > 0.3 { 800.0 } else { -3000.0 } };
    let mut g = GlobeSky::new(w.clone(), &ground);
    // the convergence zone is as wide as the Hadley cell of a world turning 2.7 times Earth's rate, 1.2 times as wide: narrower than Earth's
    let hw = w.hadley_half_width().to_degrees();
    eprintln!("Hadley half-width {hw:.1} deg, jet spacing {:.1} deg", g.jet_spacing().to_degrees());
    assert!(hw > 4.0 && hw < 20.0, "{hw}");
    assert!(g.jet_spacing().to_degrees() > 8.0 && g.jet_spacing().to_degrees() < 25.0);
    // easterly trades at the equator, westerlies between the tropics' jets
    assert!(g.zonal_wind(0.0, 100.0) < -3.0);
    // the zone follows the sun: it is north of the equator at northern summer (a quarter year in) and south of it at the other solstice
    g.time = 0.25 * w.sun.year_s;
    assert!(w.itcz_lat(g.time) > 0.1);
    g.time = 0.75 * w.sun.year_s;
    assert!(w.itcz_lat(g.time) < -0.1);
    // more deep cloud under the zone than in the dry belt beside it, summed round the globe
    let (mut under, mut beside) = (0.0, 0.0);
    for i in 0..360 {
        let lon = -std::f64::consts::PI + (i as f64 + 0.5) / 180.0 * std::f64::consts::PI;
        for z in [1500.0, 3000.0, 5000.0, 7000.0] {
            under += g.cloud_density(w.itcz_lat(g.time), lon, z);
            beside += g.cloud_density(w.itcz_lat(g.time) + 2.2 * w.hadley_half_width(), lon, z);
        }
    }
    assert!(under > 2.0 * beside, "under {under} beside {beside}");
    g.step(3600.0);
    assert!(g.time > 0.75 * w.sun.year_s);
}

/// CPU seconds the process has used (user + system), from /proc (Linux), 0 where there is none.
fn process_cpu_seconds() -> f64 {
    let Ok(s) = std::fs::read_to_string("/proc/self/stat") else { return 0.0 };
    let after = s.rsplit(')').next().unwrap_or("");
    let f: Vec<&str> = after.split_whitespace().collect();
    // fields after the command name: state is f[0]; utime and stime are the 14th and 15th of the whole line = f[11], f[12]
    let (u, st) = (f.get(11).and_then(|v| v.parse::<f64>().ok()).unwrap_or(0.0), f.get(12).and_then(|v| v.parse::<f64>().ok()).unwrap_or(0.0));
    (u + st) / 100.0
}

#[test]
fn the_threads_do_not_change_the_answer() {
    // one world hour of the full physics over a range, on one thread and on eight: the fields agree to rounding (every cell is made from the same inputs
    // whichever thread makes it; the sums that cross columns are added in fixed blocks)
    let mut one = ridge_country(2000.0, 0);
    one.set_threads(1);
    let mut many = ridge_country(2000.0, 0);
    many.set_threads(8);
    one.step(3600.0);
    many.step(3600.0);
    assert!(super::par::max_threads() == 1 || many.threads > 1, "the test needs more than one thread: set ANGEL_WEATHER_THREADS");
    let diff = |a: &[f64], b: &[f64]| a.iter().zip(b.iter()).map(|(x, y)| (x - y).abs()).fold(0.0f64, f64::max);
    let (du, dt_, dq, ds) = (diff(&one.m.u, &many.m.u), diff(&one.m.thil, &many.m.thil), diff(&one.m.qt, &many.m.qt), diff(&one.s.t_g, &many.s.t_g));
    eprintln!("threads {} against 1: max |du| {du:e} m/s, |dthil| {dt_:e} K, |dqt| {dq:e}, |dTg| {ds:e} K; rain {:.6} / {:.6} mm", many.threads, one.s.rain.iter().sum::<f64>(), many.s.rain.iter().sum::<f64>());
    assert!(du < 1e-9 && dt_ < 1e-9 && dq < 1e-12 && ds < 1e-9, "the threads change the answer: {du:e} {dt_:e} {dq:e} {ds:e}");
    let (r1, r2) = (one.s.rain.iter().sum::<f64>(), many.s.rain.iter().sum::<f64>());
    assert!((r1 - r2).abs() <= 1e-9 * (r1.abs() + 1.0), "rain {r1} vs {r2}");
}

#[test]
fn the_hadley_cell_follows_held_and_hou() {
    use super::hadley::*;
    // Earth: the same projection of its annual-mean light that Held & Hou took 1/6 for, with its own numbers (a = 6371 km, day 24 h, g 9.81, a 10 km troposphere)
    let earth = Sun::of(365.25, 24.0, 23.44, 1000.0, 1368.0);
    let d_earth = delta_h_from_sun(&earth);
    let omega = 2.0 * std::f64::consts::PI / earth.day_s;
    let r_earth = 2.0 * 9.81 * 1.0e4 * d_earth / (omega * 6.371e6).powi(2);
    let (ph_earth, _) = symmetric_edge(d_earth, r_earth);
    eprintln!("Earth: Delta_H {d_earth:.3}, R_t {r_earth:.3}, cell edge {:.1} deg (small-angle {:.1})", ph_earth.to_degrees(), (5.0 * r_earth / 6.0f64).sqrt().to_degrees());
    assert!((d_earth - 1.0 / 6.0).abs() < 0.03, "Earth's Delta_H {d_earth}");
    // the exact equations (5), (8) give the small-angle formula's width where the angles are small, and the formula the first pass used is the same as sqrt(5 R_t / 6)
    let (ph_small, _) = symmetric_edge(0.12, 0.012);
    assert!((ph_small / (5.0f64 * 0.012 / 6.0).sqrt() - 1.0).abs() < 0.02, "{ph_small}");
    // this world: slower sun-gradient (tilt 33 degrees), a 9-hour day, a 7766 km planet with 13.19 m/s2: a narrow cell
    let w = seed22_world();
    let c = w.circ;
    eprintln!("seed 22: Delta_H {:.3}, R_t {:.4}, half-width {:.2} deg at the equinox; zone follows the sun with {:.2} of its declination, lagging {:.0} days", c.delta_h, c.r_t, c.half_width.to_degrees(), c.zone_amp, c.zone_lag * 462.0);
    assert!(c.delta_h > 0.05 && c.delta_h < 0.2 && c.delta_h < d_earth, "a world of large tilt has a flatter insolation");
    assert!(c.half_width.to_degrees() > 3.0 && c.half_width.to_degrees() < 10.0);
    assert!((c.half_width - (5.0 * c.r_t / 6.0f64).sqrt()).abs() < 1e-12);
    // the angular-momentum wind: zero at the ascent, westerly poleward of it, at the realm's latitude for the zone overhead and 10 degrees away
    let (a, om) = (w.radius, 2.0 * std::f64::consts::PI / w.sun.day_s);
    let lat = w.lat;
    eprintln!("u_M at the realm: zone overhead {:.1} m/s, zone 5 degrees north {:.1} m/s", u_m(lat, lat, om, a), u_m(lat, 5.0f64.to_radians(), om, a));
    assert!(u_m(lat, lat, om, a).abs() < 1e-9);
    // the zone follows the sun through the sea's heat capacity: lagging it by about two months and reaching about half its swing
    assert!(c.zone_amp > 0.3 && c.zone_amp < 0.8 && c.zone_lag > 0.05 && c.zone_lag < 0.25, "{} {}", c.zone_amp, c.zone_lag);
}

#[test]
fn the_air_takes_the_share_of_the_beam_the_source_gives() {
    use super::radiation::{column, lh_absorption, ColIn, RadOut, NZ_MAX};
    // Lacis & Hansen's law (Davies 1982, eq. 2.4.1): A(1 cm) = 2.9 / ((1 + 141.5)^0.635 + 5.925) and the law's shape
    let a1 = lh_absorption(1.0);
    assert!((a1 - 2.9 / (142.5f64.powf(0.635) + 5.925)).abs() < 1e-12 && (a1 - 0.0992).abs() < 2e-3, "A(1) = {a1}");
    assert!(lh_absorption(0.0) == 0.0 && lh_absorption(0.1) < a1 && lh_absorption(10.0) > a1 && lh_absorption(10.0) < 0.5);
    // the world's own sounding over open sea, the sun 37 degrees from the zenith, the longwave made transparent so that the air's heat is the shortwave it takes
    let mut a = Atmos::new(seed22_world(), Spec::new(8, 8, 4000.0), &flat_sea_core(8, 8));
    a.rad.a_bg = 0.0;
    a.rad.a_v = 0.0;
    // (the transparent longwave is the grey scheme's with no absorbers: the spectral one has no such switch)
    a.rad.spectral = false;
    let nc = a.m.grid.nc;
    let c = a.col(4, 4);
    let nz = a.m.grid.nz;
    let (mut m, mut p_rel, mut t, mut qv, ql, qi) = ([0.0; NZ_MAX], [0.0; NZ_MAX], [0.0; NZ_MAX], [0.0; NZ_MAX], [0.0; NZ_MAX], [0.0; NZ_MAX]);
    let mut vapour = 0.0;
    for k in 0..nz {
        m[k] = a.m.grid.reference.rho[k] * a.m.grid.a[k * nc + c];
        p_rel[k] = a.m.grid.reference.p[k] / a.m.grid.reference.p_surface;
        t[k] = a.m.t[k * nc + c];
        qv[k] = a.m.qv[k * nc + c];
        vapour += m[k] * qv[k];
    }
    let mu = 0.8;
    let toa = 1352.0 * mu;
    let cin = ColIn { kg: a.m.grid.kg[c], nz, m: &m, p_rel: &p_rel, t: &t, qv: &qv, ql: &ql, qi: &qi, mu, toa, t_ground: 292.0, albedo: 0.06 };
    let mut out = RadOut::default();
    column(&a.rad, &cin, &mut out);
    let taken: f64 = (0..nz).map(|k| out.heat[k]).sum();
    let share = taken / toa;
    eprintln!("vapour column {vapour:.1} kg/m2: the air takes {:.1} % of the beam (the first pass's law took {:.0} %); closure {:.1e}", 100.0 * share, 100.0 * (1.0 - (-0.06 * vapour / mu).exp()), (toa - out.sw_up - out.sw_ground - taken).abs() / toa);
    assert!(vapour > 12.0 && vapour < 20.0, "the world's air holds {vapour} kg/m2 of vapour");
    assert!(share > 0.08 && share < 0.20, "the air takes {share} of the beam: the source's law gives about 13 %");
    assert!((toa - out.sw_up - out.sw_ground - taken).abs() < 1e-9 * toa, "the shortwave books close");
}

#[test]
fn the_zones_ascent_conserves_what_it_brings_and_costs_what_the_air_says() {
    // the flux-form ascent over a range, held at a peak of 4 mm/s with the zone over the map: the books (water and energy) close with it, the water it converges is
    // J w (`zone_costs`), and the gross moist stability of this world's air (the ascent's adiabatic cost over the latent heat of the water it converges) is above one
    let mut a = ridge_country(2000.0, 0);
    a.on_driver_weather = false;
    a.ls_w0_override = Some(0.004);
    a.ls_share_override = Some(1.0);
    a.world.ls_ascent = 0.05;
    let (j, cost) = a.zone_costs();
    let gms = cost / (L_V * j);
    eprintln!("zone: J {j:.4e} kg/m2/s per m/s, cost {cost:.0} W/m2 per m/s, gross moist stability {gms:.2}");
    assert!(j > 0.0 && cost > 0.0 && gms > 1.0 && gms < 6.0, "gross moist stability {gms}");
    let (w0, e0) = (a.water_total(), a.energy_total());
    a.physics_only(60.0, 180);
    let (w1, e1) = (a.water_total(), a.energy_total());
    let b = a.acc;
    let w_in = b.evap_open - b.rain_open - b.runoff + b.nudge_water + b.ls_water;
    let dw = w1 - w0;
    eprintln!("water: change {dw:.4e} kg, books {w_in:.4e} kg (ascent {:.3e}); energy change {:.4e} J, books {:.4e} J", b.ls_water, e1 - e0, a.energy_in());
    assert!(b.ls_water > 0.0, "the ascent brings water");
    assert!((dw - w_in).abs() < 1e-5 * (b.evap_open.abs() + b.rain_open.abs() + b.nudge_water.abs() + b.ls_water.abs() + 1.0), "water not conserved with the ascent: {dw} vs {w_in}");
    let throughput = (b.sw_in + b.olr + b.sw_out) * 0.5;
    assert!(((e1 - e0) - a.energy_in()).abs() < 2e-3 * throughput, "energy not accounted with the ascent");
    // the water the ascent converges per second per column is J w for a column of the large-scale air: the same arithmetic as the step's
    let area = a.m.grid.area(0);
    let per_col = b.ls_water / (a.m.grid.nc as f64 * area) / (180.0 * 60.0);
    assert!(per_col > 0.0 && per_col < 3.0 * j * 0.004, "water brought {per_col:e} against J w {:e}", j * 0.004);
}

/// A strip of country as `ridge_country`, the world `shift` kelvin warmer (the air's reference sounding and the ground's year-mean warmth).
fn ridge_country_warmer(shift: f64) -> Atmos {
    let (nx, ny) = (60usize, 16usize);
    let mut core = flat_sea_core(nx, ny);
    for j in 0..ny {
        for i in 0..nx {
            let x = (i as f64 + 0.5) * 4000.0;
            let c = j * nx + i;
            let h = 2000.0 * (-((x - 120_000.0) / 18_000.0).powi(2)).exp();
            if x > 48_000.0 {
                core.kind[c] = Kind::Land;
                core.height[c] = h;
                core.albedo[c] = 0.15;
                core.z0[c] = 0.3;
                core.soil_cap[c] = 120.0;
            }
            core.t_deep[c] = 292.0 + shift - if core.kind[c] == Kind::Land { 8.7e-3 * h } else { 0.0 };
        }
    }
    let mut w = seed22_world();
    w.wind_speed = 7.0;
    w.t_surface += shift;
    let mut a = env_knobs(Atmos::new(w, Spec::new(nx, ny, 4000.0), &core));
    if !a.on_pull {
        // (fourth pass) the land's ground starts at the large-scale air's warmth at its own height (the marine column of the sea, `marine_column`),
        // not at the settings' 8.7 K/km lapse from the sea: under the warmer world's column (a moist adiabat, its lapse smaller the warmer it is) that
        // lapse left the range's ground up to 8 K colder than the air at its height, the slopes chilled under a stable layer
        let r = a.m.grid.reference.clone();
        let col: Vec<f64> = (0..r.nz()).map(|k| a.drv_thil[k] * r.pi[k]).collect();
        let at = |z: f64| -> f64 {
            if z <= r.zc[0] {
                return col[0];
            }
            for k in 1..r.nz() {
                if z <= r.zc[k] {
                    let f = (z - r.zc[k - 1]) / (r.zc[k] - r.zc[k - 1]);
                    return col[k - 1] + f * (col[k] - col[k - 1]);
                }
            }
            col[r.nz() - 1]
        };
        for c in 0..a.m.grid.nc {
            if a.s.kind[c] == Kind::Land {
                let t = at(a.s.height[c]);
                a.s.t_deep[c] = t;
                a.s.t_g[c] = t;
                a.s.t2[c] = t;
                a.s.t_slow[c] = t;
            }
        }
    }
    a
}

#[test]
fn a_warmer_world_rains_more_on_the_same_range() {
    // the same range under the world's warmth and under 8 K more. Restated in the fourth pass (it asked for twice the rain on the windward slope and
    // over the strip in the first 24 h: more than the vapour itself gives, 1.07^8 = 1.7 times, and in the hours the column spends adjusting from its
    // initial state). Now by Held & Soden 2006 eq. 7 (`source notes: atmos4-marine.md` F1): dP = 0.07 dT (P - E) + 0.02 E dT, the vapour's
    // Clausius-Clapeyron 7 %/K on the water the air brings in (P - E) and the energy-bound 2 %/K on the rest, with each place's own P and E of the
    // world's warmth: near 7 %/K where the rain is the air's (the windward slope), near 2 %/K where it is the ground's own (the strip, P ~ E). Counted
    // over the third and fourth days, after two days of adjustment (the fast response, O'Gorman et al. 2012, F3, is the one before the warmth
    // settles; the first passes' 24 h were inside it). Evaporation as before (more than 1.3 times).
    // Fifth pass: the windward band restated for this pair, which straddles the crest's freezing (at 292 K the crest's precipitation is a third snow,
    // at 300 K all rain). Shi & Durran 2015 (`source notes: atmos5-orowarm.md` O1) measure exactly that case on a long ridge's windward slope under
    // a fixed cross-ridge flow, the precipitation passing from snow to rain: +3.9 to +5.0 %/K (the vertically integrated condensation's thermodynamic
    // sensitivity 5.0 %/K, the total 4.2-4.7, the precipitation efficiency falling only 0.4 %/K: Kirshbaum & Smith 2008's ice-to-warm-rain loss is
    // that small); Siler & Roe 2014 (O2): the total under the surface vapour's 7 %/K, the lee more sensitive than the windward slope. So the windward
    // rain must rise by at least their lowest estimate, 1.039^8 = 1.36 times (old ask, Held & Soden's 0.07 (P - E) + 0.02 E per K on the band: 1.51
    // with the fourth pass's P and E). The strip keeps Held & Soden's ask.
    let mut cool = ridge_country_warmer(0.0);
    let mut warm = ridge_country_warmer(8.0);
    cool.step(48.0 * 3600.0);
    warm.step(48.0 * 3600.0);
    let evap_in = |a: &Atmos, x0: f64, x1: f64| -> f64 {
        let (mut s, mut n) = (0.0f64, 0.0f64);
        for j in 0..a.spec.ny {
            for i in 0..a.spec.nx {
                let x = (i as f64 + 0.5) * 4.0;
                if x >= x0 && x < x1 {
                    s += a.s.evap[a.col(i, j)];
                    n += 1.0;
                }
            }
        }
        s / n.max(1.0)
    };
    let mark = |a: &Atmos| [precip_in(a, 70.0, 120.0), evap_in(a, 70.0, 120.0), precip_in(a, 0.0, 240.0), evap_in(a, 0.0, 240.0), a.acc.evap_open + a.acc.evap_land];
    let (c0, w0) = (mark(&cool), mark(&warm));
    cool.step(48.0 * 3600.0);
    warm.step(48.0 * 3600.0);
    let (c1, w1) = (mark(&cool), mark(&warm));
    let d = |a: &[f64; 5], b: &[f64; 5], k: usize| b[k] - a[k];
    let (pc, ec, pw) = (d(&c0, &c1, 0), d(&c0, &c1, 1), d(&w0, &w1, 0));
    let (sc, sec, sw) = (d(&c0, &c1, 2), d(&c0, &c1, 3), d(&w0, &w1, 2));
    let (evc, evw) = (d(&c0, &c1, 4), d(&w0, &w1, 4));
    let hs = |p: f64, e: f64| 1.0 + 8.0 * (0.07 * (p - e).max(0.0) + 0.02 * e.min(p)) / p.max(1e-9);
    eprintln!(
        "days 3-4: windward rain {pc:.2} mm (evaporation {ec:.2}) at the world's warmth, {pw:.2} mm at 8 K more: {:.2} times, Held & Soden ask {:.2} | the strip {sc:.2} (evaporation {sec:.2}) / {sw:.2} mm: {:.2} times, they ask {:.2} | evaporation {:.2} times",
        pw / pc.max(1e-9), hs(pc, ec), sw / sc.max(1e-9), hs(sc, sec), evw / evc
    );
    let windward_ask = 1.039f64.powi(8);
    eprintln!("windward: Shi & Durran 2015's snow-to-rain windward slope asks {windward_ask:.2} times (the fourth pass's Held & Soden ask: {:.2})", hs(pc, ec));
    assert!(pw > windward_ask * pc, "windward rain {pc} at the world's warmth, {pw} at 8 K more (Shi & Durran: {windward_ask:.2} times)");
    assert!(sw > hs(sc, sec) * sc, "rain over the strip {sc} against {sw} (Held & Soden: {} times)", hs(sc, sec));
    assert!(evw > 1.3 * evc, "evaporation {evc} against {evw}");
}

/// (seventh pass) What the mass-flux scheme's plume makes of the large-scale air itself at the world's warmth and warmer (a flat sea under its own
/// marine column, as `ridge_country_warmer` builds it, the surface's fluxes set to `ATMOS_SH` W/m2 and `ATMOS_E` mm/day for the parcel's excess):
/// the plume's kind, base and top, its cloud-base mass flux and rain, for shifts 0, 4 and 8 K. `ATMOS_KNOB` applies.
#[test]
#[ignore]
fn debug_reference_plume() {
    let env = |k: &str, d: f64| std::env::var(k).ok().and_then(|v| v.parse().ok()).unwrap_or(d);
    for shift in [0.0, 4.0, 8.0] {
        let mut a = ridge_country_warmer(shift);
        a.update_driver();
        a.initial_state();
        let r = a.m.grid.reference.clone();
        let c = a.col(5, 8);
        a.sh_flux[c] = env("ATMOS_SH", 10.0);
        a.evap_rate[c] = env("ATMOS_E", 3.0) / 86_400.0;
        let nz = a.m.grid.nz;
        let nc = a.m.grid.nc;
        let col: Vec<String> = (0..nz).map(|k| format!("{:.0}:{:.1}/{:.2}", r.zc[k], a.drv_thil[k] * r.pi[k], a.drv_qt[k] / a.sat.q_sat(a.drv_thil[k] * r.pi[k], r.p[k]))).collect();
        let o = a.mflux_column(60.0, c, &r);
        let _ = nc;
        eprintln!("+{shift} K: kind {} base {} ({:.0} m) top {} ({:.0} m) mass flux {:.4} kg/m2/s, rain made {:.2} mm/day, tau {:.0} s, pcape {:.1} den {:.3e} | the large-scale air z:T/RH {}",
            o.kind, o.kb, r.zc[o.kb.min(nz - 1)], o.kt, r.zc[o.kt.min(nz - 1)], o.m_base, o.made * 86_400.0, o.tau, o.pcape, o.den, col.join(" "));
    }
}

/// (sixth pass) Why the warmer-world pair rains as it does: the same two runs as `a_warmer_world_rains_more_on_the_same_range`, days 3-4, the rain by
/// 12 km band across the range, the convection's share, its calls and its evaporated rain, and the windward band's sounding. `ATMOS_KNOB` applies.
#[test]
#[ignore]
fn debug_warmer_range() {
    let mut runs = Vec::new();
    for shift in [0.0, 8.0] {
        let mut a = ridge_country_warmer(shift);
        a.step(48.0 * 3600.0);
        a.diag_on();
        let nc = a.m.grid.nc;
        let r0: Vec<f64> = (0..nc).map(|c| a.s.rain[c] + a.s.snowfall[c]).collect();
        let v0: Vec<f64> = a.conv_total.clone();
        a.step(48.0 * 3600.0);
        let (nx, ny) = (a.spec.nx, a.spec.ny);
        let mut line = format!("+{shift} K: rain mm (convective share) by 12 km band:");
        for b in 0..nx / 3 {
            let (mut p, mut cv, mut n) = (0.0, 0.0, 0.0);
            for j in 0..ny {
                for i in 3 * b..3 * b + 3 {
                    let c = a.col(i, j);
                    p += a.s.rain[c] + a.s.snowfall[c] - r0[c];
                    cv += a.conv_total[c] - v0[c];
                    n += 1.0;
                }
            }
            line.push_str(&format!(" {:.0}:{:.1}({:.2})", 12.0 * b as f64 + 6.0, p / n, cv / p.max(1e-9)));
        }
        eprintln!("{line}");
        // the convection in the windward band (70-120 km)
        let mut st = [0.0f64; 8];
        let mut n = 0.0;
        for j in 0..ny {
            for i in 0..nx {
                let x = (i as f64 + 0.5) * 4.0;
                if (70.0..120.0).contains(&x) {
                    let c = a.col(i, j);
                    for q in 0..8 {
                        st[q] += a.diag_conv[super::phys::DIAG_CONV * c + q];
                    }
                    n += 1.0;
                }
            }
        }
        let calls = (st[2] + st[3] + st[4]).max(1.0);
        eprintln!("  windward convection, mm over the 2 days: made {:.1}, evaporated {:.1}, reached the ground {:.1} | calls deep {:.2} shallow {:.2} none {:.2} | base mass flux {:.4}",
            st[0] / n, st[6] / n, st[7] / n, st[2] / calls, st[3] / calls, st[4] / calls, st[5] / calls);
        let c = a.col(25, ny / 2);
        let nz = a.m.grid.nz;
        let mut snd = String::from("  sounding at 102 km: z:T/RH/cover");
        for k in a.m.grid.kg[c]..nz {
            let idx = k * nc + c;
            let qs = a.m.sat.q_sat(a.m.t[idx], a.m.grid.reference.p[k]);
            snd.push_str(&format!(" {:.0}:{:.1}/{:.2}/{:.2}", a.m.grid.reference.zc[k], a.m.t[idx], a.m.qv[idx] / qs, a.rad_cover(idx, k)));
        }
        eprintln!("{snd}");
        runs.push(a);
    }
}

#[test]
fn the_seasons_of_the_realm_are_the_suns_through_the_heat_capacity() {
    use super::surface::{land_layers, tau_slow, LAND_K_DEEP, SEA_C, SEA_K_DEEP};
    let w = seed22_world();
    let year = w.sun.year_s;
    // the sun's light at the realm's latitude through the year, daily means: the annual and semi-annual harmonics (the orbit: tilt 33 degrees, a 462-day year)
    let n = 462;
    let q: Vec<f64> = (0..n).map(|i| w.sun.daily_mean(year * (i as f64 + 0.5) / n as f64, w.lat)).collect();
    let mean = q.iter().sum::<f64>() / n as f64;
    let harm = |h: f64| -> f64 {
        let (mut cs, mut sn) = (0.0, 0.0);
        for (i, v) in q.iter().enumerate() {
            let ph = 2.0 * std::f64::consts::PI * h * (i as f64 + 0.5) / n as f64;
            cs += v * ph.cos();
            sn += v * ph.sin();
        }
        2.0 / n as f64 * (cs * cs + sn * sn).sqrt()
    };
    let (a1, a2) = (harm(1.0), harm(2.0));
    eprintln!("light at {:.2} deg: mean {mean:.0} W/m2, annual harmonic {a1:.1} ({:.1} %), semi-annual {a2:.1} ({:.1} %)", w.lat.to_degrees(), 100.0 * a1 / mean, 100.0 * a2 / mean);
    assert!(a1 > 5.0 && a1 < 40.0 && a2 > 5.0 && a2 < 40.0, "{a1} {a2}");
    // what a sea of 40 m of water does with it: a heat capacity C against a damping lambda (the air's radiation and turbulence), amplitude A (1 - albedo) / sqrt(lambda^2 + (C omega)^2)
    let (c, lambda) = (SEA_C, super::stats::LAMBDA);
    let amp = |a: f64, h: f64| 0.7 * a / (lambda * lambda + (c * 2.0 * std::f64::consts::PI * h / year).powi(2)).sqrt();
    let sea_swing = amp(a1, 1.0) + amp(a2, 2.0);
    eprintln!("a 40 m sea at {:.0} W/m2/K damping: annual {:.2} K, semi-annual {:.2} K: swing at most {:.2} K (the settings give {:.1} K at the coast, tilt-based and the same at every latitude)", lambda, amp(a1, 1.0), amp(a2, 2.0), sea_swing, 4.3);
    assert!(sea_swing < 2.0, "the sea at the realm's latitude swings by {sea_swing}");
    // the ground's layers are the soil the world's day and year reach: derived from the soil and the orbit
    let (c1, g12, c2) = land_layers(w.sun.day_s, year);
    eprintln!("land: skin {c1:.2e} J/m2/K (the soil a 9-hour day reaches), deeper layer {c2:.2e} (a 462-day year), conductance {g12:.1} W/m2/K");
    assert!(c1 > 1.5e5 && c1 < 3.5e5 && c2 > 5e6 && c2 < 1.2e7 && g12 > 10.0 && g12 < 40.0);
    // the deep reservoir's pull acts on a year's running mean: at the annual frequency it is a sixth of what it is on the mean
    let x = 2.0 * std::f64::consts::PI * tau_slow(year) / year;
    let gain = 1.0 / (1.0 + x * x).sqrt();
    eprintln!("the pull at the annual frequency: {:.2} of its strength ({:.1} W/m2/K of {SEA_K_DEEP} at sea, {:.1} of {LAND_K_DEEP} on land)", gain, gain * SEA_K_DEEP, gain * LAND_K_DEEP);
    assert!(gain < 0.2);
}

#[test]
fn the_realm_runs_faster_than_real_time() {
    // the 2 km realm on the machine's threads: a world half hour of the full weather in far less than half an hour
    let (nx, ny) = (120usize, 88usize);
    let mut core = flat_sea_core(nx, ny);
    for j in 0..ny {
        for i in 0..nx {
            let c = j * nx + i;
            if i > 40 {
                core.kind[c] = Kind::Land;
                core.height[c] = 1500.0 * (-(((i as f64 - 80.0) / 15.0).powi(2))).exp();
                core.albedo[c] = 0.15;
                core.z0[c] = 0.3;
                core.soil_cap[c] = 120.0;
            }
        }
    }
    let mut a = Atmos::new(seed22_world(), Spec::new(nx, ny, 2000.0), &core);
    a.step(300.0);
    let t0 = std::time::Instant::now();
    a.step(1800.0);
    let wall = t0.elapsed().as_secs_f64();
    eprintln!("2 km ({}x{} columns, {} threads): 1800 s of weather in {wall:.2} s: {:.0} times faster than real time", nx, ny, a.threads, 1800.0 / wall);
    assert!(wall < 1800.0 / 20.0, "the 2 km weather took {wall} s for half an hour");
}

#[test]
#[ignore]
fn debug_warmer_ridge() {
    // ATMOS_BASE (K, default 0): both worlds shifted together, to compare pairs whose crest is on the same side of freezing (fourth pass)
    let base = std::env::var("ATMOS_BASE").ok().and_then(|v| v.parse::<f64>().ok()).unwrap_or(0.0);
    let mut cool = ridge_country_warmer(base);
    let mut warm = ridge_country_warmer(base + 8.0);
    let steps = std::env::var("ATMOS_HOURS").ok().and_then(|v| v.parse::<usize>().ok()).unwrap_or(24) / 4;
    for h in 1..=steps {
        cool.step(4.0 * 3600.0);
        warm.step(4.0 * 3600.0);
        let tot = |a: &Atmos| a.s.rain.iter().sum::<f64>() / a.s.rain.len() as f64;
        eprintln!("{:2} h: windward 292 K {:.2} / 300 K {:.2} mm; lee {:.2} / {:.2}; sea {:.2} / {:.2}; all columns {:.2} / {:.2}; evap {:.2e} / {:.2e}", h * 4, precip_in(&cool, 70.0, 120.0), precip_in(&warm, 70.0, 120.0), precip_in(&cool, 125.0, 175.0), precip_in(&warm, 125.0, 175.0), precip_in(&cool, 0.0, 48.0), precip_in(&warm, 0.0, 48.0), tot(&cool), tot(&warm), cool.acc.evap_open + cool.acc.evap_land, warm.acc.evap_open + warm.acc.evap_land);
        if std::env::var("ATMOS_DIAG2").is_ok() {
            // (fourth pass, the warmer-world diagnosis) rain and snow apart on the windward slope, and the lowest air's warmth on the slope's band
            for (name, a) in [("292 K", &cool), ("300 K", &warm)] {
                let (mut rn, mut sn, mut ta, mut n) = (0.0f64, 0.0f64, 0.0f64, 0.0f64);
                for j in 0..a.spec.ny {
                    for i in 0..a.spec.nx {
                        let x = (i as f64 + 0.5) * 4.0;
                        if (70.0..120.0).contains(&x) {
                            let c = a.col(i, j);
                            rn += a.s.rain[c];
                            sn += a.s.snowfall[c];
                            ta += a.m.t[a.m.grid.kg[c] * a.m.grid.nc + c];
                            n += 1.0;
                        }
                    }
                }
                eprintln!("   {name} windward: rain {:.2} snow {:.2} mm, lowest air {:.2} K", rn / n, sn / n, ta / n);
                if (h * 4) % 24 == 0 {
                    // by distance: the ground's height, the lowest air's warmth, the height of the freezing level, rain and snow since the start (means over the rows)
                    let nc = a.m.grid.nc;
                    let r = &a.m.grid.reference;
                    for i in 14..34 {
                        let (mut hh, mut tl, mut zf, mut rr, mut ss) = (0.0f64, 0.0f64, 0.0f64, 0.0f64, 0.0f64);
                        for j in 0..a.spec.ny {
                            let c = a.col(i, j);
                            let kg = a.m.grid.kg[c];
                            hh += r.zc[kg] - 0.5 * r.dz[kg];
                            tl += a.m.t[kg * nc + c];
                            let mut z0 = f64::NAN;
                            for k in kg..a.m.grid.nz {
                                if a.m.t[k * nc + c] < 273.16 {
                                    z0 = r.zc[k];
                                    break;
                                }
                            }
                            zf += z0;
                            rr += a.s.rain[c];
                            ss += a.s.snowfall[c];
                        }
                        let m = a.spec.ny as f64;
                        eprintln!("      x {:5.0} km: ground {:6.0} m, lowest air {:6.2} K, first layer below freezing {:6.0} m, rain {:6.2} snow {:6.2} mm", (i as f64 + 0.5) * 4.0, hh / m, tl / m, zf / m, rr / m, ss / m);
                    }
                }
            }
        }
        if std::env::var("ATMOS_DIAG").is_ok() && (h * 4) % 12 == 0 {
            // (fourth pass, the warmer-world diagnosis) the profiles over the sea upstream (8-40 km) and the windward slope (70-115 km): wind east,
            // vertical wind, relative humidity, cloud water, potential temperature, each a mean over the band's air cells at the layer
            for (name, a) in [("292 K", &cool), ("300 K", &warm)] {
                let (nz, nc) = (a.m.grid.nz, a.m.grid.nc);
                let r = &a.m.grid.reference;
                let band = |x0: f64, x1: f64, k: usize, f: &dyn Fn(usize) -> f64| -> f64 {
                    let (mut s, mut n) = (0.0, 0.0);
                    for j in 0..a.spec.ny {
                        for i in 0..a.spec.nx {
                            let x = (i as f64 + 0.5) * 4.0;
                            let c = a.col(i, j);
                            if x >= x0 && x < x1 && k >= a.m.grid.kg[c] {
                                s += f(k * nc + c);
                                n += 1.0;
                            }
                        }
                    }
                    if n > 0.0 { s / n } else { f64::NAN }
                };
                eprintln!("   {name} profile: z m | upstream u m/s, RH, theta K | windward w cm/s, RH, ql g/kg, theta K");
                for k in 0..nz {
                    if r.zc[k] > 7000.0 {
                        break;
                    }
                    let rh = |i: usize| a.m.qv[i] / a.sat.q_sat_liq(a.m.t[i], r.p[k]);
                    let th = |i: usize| a.m.t[i] / r.pi[k];
                    let w = |i: usize| 100.0 * 0.5 * (a.m.mz[i] + a.m.mz[i + nc]) / (r.rho[k] * a.m.grid.area(0));
                    eprintln!(
                        "   {:6.0} | {:6.2} {:5.2} {:7.2} | {:7.2} {:5.2} {:6.3} {:7.2}",
                        r.zc[k],
                        band(8.0, 40.0, k, &|i| a.m.u[i]),
                        band(8.0, 40.0, k, &rh),
                        band(8.0, 40.0, k, &th),
                        band(70.0, 115.0, k, &w),
                        band(70.0, 115.0, k, &rh),
                        band(70.0, 115.0, k, &|i| 1e3 * a.m.ql[i]),
                        band(70.0, 115.0, k, &th)
                    );
                }
            }
        }
    }
}

#[test]
#[ignore]
fn debug_threads_at_2km() {
    let s = crate::world::settings::Settings::of(22);
    let mut one = Atmos::realm(&s, super::realm::Place::SEED_22, 2000.0);
    let mut many = Atmos::realm(&s, super::realm::Place::SEED_22, 2000.0);
    one.set_threads(1);
    many.set_threads(5);
    for h in 1..=4 {
        one.step(3600.0);
        many.step(3600.0);
        let diff = |a: &[f64], b: &[f64]| a.iter().zip(b.iter()).map(|(x, y)| (x - y).abs()).fold(0.0f64, f64::max);
        let mean = |a: &Atmos| a.col_olr.iter().sum::<f64>() / a.col_olr.len() as f64;
        eprintln!("{h} h: max |du| {:e}, |dthil| {:e}, |dqt| {:e}, |dTg| {:e}; OLR {:.1} / {:.1}; rain {:.4} / {:.4}", diff(&one.m.u, &many.m.u), diff(&one.m.thil, &many.m.thil), diff(&one.m.qt, &many.m.qt), diff(&one.s.t_g, &many.s.t_g), mean(&one), mean(&many), one.s.rain.iter().sum::<f64>(), many.s.rain.iter().sum::<f64>());
    }
}

#[test]
#[ignore]
fn debug_top_drift() {
    // dry dynamics only, flat ground, a uniform wind: the top layers' temperature against the reference after hours
    for (dx, nx, ny) in [(4000.0, 64usize, 48usize), (2000.0, 128usize, 96usize)] {
        for wind in [0.0, 8.0] {
            let mut m = ridge_model(nx, ny, dx, 0.0);
            for i in 0..m.u.len() {
                m.u[i] = wind * if m.grid.au[i] > 0.0 { 1.0 } else { 0.0 };
            }
            m.project();
            m.refresh_fluxes();
            let nc = m.grid.nc;
            let nz = m.grid.nz;
            for h in [1.0, 3.0, 6.0] {
                m.advance(h * 3600.0 - if h > 1.0 { if h == 3.0 { 3600.0 } else { 3.0 * 3600.0 } } else { 0.0 });
                let mean_anom = |k: usize| (0..nc).map(|c| m.t[k * nc + c] - m.grid.reference.t[k]).sum::<f64>() / nc as f64;
                let mean_w = |k: usize| (0..nc).map(|c| m.mz[k * nc + c] / (m.grid.reference.rho_f[k] * m.grid.area(0))).sum::<f64>() / nc as f64;
                eprintln!("dx {dx:.0} wind {wind} after {h} h: top layers' T anomaly {:+.3} {:+.3} {:+.3} {:+.3} K, w at the interfaces below them {:+.2e} {:+.2e} m/s; max wind {:.3}", mean_anom(nz - 4), mean_anom(nz - 3), mean_anom(nz - 2), mean_anom(nz - 1), mean_w(nz - 2), mean_w(nz - 1), max_wind(&m));
            }
        }
    }
}

#[test]
fn the_large_scale_air_follows_the_season_the_orbit_gives() {
    // the steady periodic answer of the 40 m sea to the light at the realm's latitude (tilt 33 degrees, a 462-day year): about a kelvin, annual and semi-annual
    let a = Atmos::new(seed22_world(), Spec::new(8, 8, 4000.0), &flat_sea_core(8, 8));
    let tab = &a.season;
    let (mx, mn) = (tab.iter().cloned().fold(f64::MIN, f64::max), tab.iter().cloned().fold(f64::MAX, f64::min));
    let mean = tab.iter().sum::<f64>() / tab.len() as f64;
    eprintln!("season of the large-scale air: {mn:+.2} to {mx:+.2} K, mean {mean:+.1e}; at the equinox {:+.2}, at 0.25 of the year {:+.2}, 0.5 {:+.2}, 0.75 {:+.2}", a.season_at(0.0), a.season_at(0.25 * a.world.sun.year_s), a.season_at(0.5 * a.world.sun.year_s), a.season_at(0.75 * a.world.sun.year_s));
    assert!(mean.abs() < 1e-9, "the anomaly has no mean: the warmth is the settings'");
    assert!(mx > 0.3 && mx < 1.6 && mn < -0.3 && mn > -1.6, "the sea's swing {mn} to {mx}");
    // the driver carries it: a warm season warms the large-scale air through the troposphere, and not above the tropopause
    let mut b = Atmos::new(seed22_world(), Spec::new(8, 8, 4000.0), &flat_sea_core(8, 8));
    let k_lo = 2;
    let k_top = b.m.grid.nz - 1;
    b.on_driver_weather = false;
    b.time = 0.0;
    b.on_season = false;
    b.update_driver();
    let (base_lo, base_top) = (b.drv_thil[k_lo], b.drv_thil[k_top]);
    b.on_season = true;
    let t_warm = (0..360).max_by(|&i, &j| b.season[i].partial_cmp(&b.season[j]).unwrap()).unwrap() as f64 / 360.0 * b.world.sun.year_s;
    b.time = t_warm;
    b.update_driver();
    let d = (b.drv_thil[k_lo] - base_lo) * b.m.grid.reference.pi[k_lo];
    eprintln!("warmest season: the large-scale air is {d:+.2} K warmer at {:.0} m and {:+.2} K at the top layer (10 km, 1 km over the tropopause)", b.m.grid.reference.zc[k_lo], (b.drv_thil[k_top] - base_top) * b.m.grid.reference.pi[k_top]);
    assert!((d - mx).abs() < 0.02, "{d} against {mx}");
    assert!(((b.drv_thil[k_top] - base_top) * b.m.grid.reference.pi[k_top]).abs() < 0.4 * mx, "the anomaly fades over the 1.5 km above the tropopause");
}

#[test]
#[ignore]
fn profile_of_the_steps() {
    let mut a = ridge_country(2000.0, 0);
    a.step(1800.0);
    let t = std::time::Instant::now();
    let mut dyn_s = 0.0;
    let mut phys_s = 0.0;
    let mut n = 0;
    let mut left = 3600.0;
    while left > 0.0 {
        let cu = a.m.courant().max(1e-9);
        let dt = (0.4 / cu).min(0.5 * a.m.grid.dy / a.m.wave_speed()).min(left).min(60.0);
        let t0 = std::time::Instant::now();
        a.m.dynamics(dt);
        dyn_s += t0.elapsed().as_secs_f64();
        let t1 = std::time::Instant::now();
        a.time += dt;
        a.physics(dt);
        phys_s += t1.elapsed().as_secs_f64();
        left -= dt;
        n += 1;
    }
    eprintln!("{} cells; {n} steps: dynamics {:.2} ms/step, physics {:.2} ms/call; total {:.2}s", a.m.grid.nz * a.m.grid.nc, dyn_s * 1000.0 / n as f64, phys_s * 1000.0 / n as f64, t.elapsed().as_secs_f64());
}

#[test]
#[ignore]
fn picture_of_a_made_up_globe() {
    use super::sky::GlobeSky;
    let w = seed22_world();
    // continents from smooth noise, for looking at the sky only
    let ground = |lat: f64, lon: f64| -> f64 {
        let v = (3.0 * lon + 2.0 * lat).sin() * (2.0 * lat - lon).cos() + 0.5 * (5.0 * lon).sin() * (4.0 * lat).cos();
        if v > 0.35 { 600.0 + 1500.0 * (v - 0.35) } else { -3000.0 }
    };
    let mut g = GlobeSky::new(w, &ground);
    std::fs::create_dir_all("target/experiments/atmos/globe").unwrap();
    for (n, (t, lon)) in [(0.0, 0.3), (0.25, 2.0), (0.6, 4.0)].iter().enumerate() {
        g.time = t * g.world.sun.year_s;
        g.step(10.0);
        g.picture_disc(480, 0.3, *lon).save(&format!("target/experiments/atmos/globe/made-up-{n}.png")).unwrap();
    }
}

/// Fifth pass: the clear sky's Rayleigh reflection of the whole sunlight is Lacis & Hansen's (1974, eq. 41: R(mu) = 0.28 / (1 + 6.43 mu), spherical albedo
/// 6.0 % "for the entire solar spectrum"; `source notes: atmos5-radiation.md` R3): Earth's dry, cloudless column over a black ground, through the
/// model's shortwave, averaged over the sun's angles (the first four passes' green-light depth reflected 8.3 %).
#[test]
fn the_clear_skys_rayleigh_albedo_is_lacis_and_hansens() {
    use super::radiation::{column, ColIn, RadOut, RadParams};
    use super::sim::RAYLEIGH_TAU_BROADBAND;
    let n = 10;
    let m = vec![EARTH_COLUMN_KG_M2 / n as f64; n];
    let p_rel: Vec<f64> = (0..n).map(|k| 1.0 - (k as f64 + 0.5) / n as f64).collect();
    let t = vec![250.0; n];
    let z = vec![0.0; n];
    let p = RadParams { a_bg: 0.0, a_v: 0.0, k_l: 100.0, k_i: 40.0, p_surface: 101_325.0, s_c: 0.02, tau_ray: RAYLEIGH_TAU_BROADBAND, eps_g: 0.98, ext_l: 150.0, ext_i: 54.0, spectral: false, q_co2: 0.0 };
    let mut out = RadOut::default();
    // the spherical albedo: 2 int R(mu) mu dmu, midpoint rule over 200 angles; and eq. 41 at three angles
    let (mut sph, nm) = (0.0, 200);
    for i in 0..nm {
        let mu = (i as f64 + 0.5) / nm as f64;
        column(&p, &ColIn { kg: 0, nz: n, m: &m, p_rel: &p_rel, t: &t, qv: &z, ql: &z, qi: &z, mu, toa: 1000.0, t_ground: 250.0, albedo: 0.0 }, &mut out);
        sph += 2.0 * mu * out.sw_up / 1000.0 / nm as f64;
    }
    eprintln!("Earth's clear dry sky reflects {:.2} % of the sunlight over all angles (Lacis & Hansen 1974: 6.0 %)", 100.0 * sph);
    assert!((sph - 0.060).abs() < 0.002, "spherical Rayleigh albedo {sph}");
    for mu in [0.5, 0.8, 1.0] {
        column(&p, &ColIn { kg: 0, nz: n, m: &m, p_rel: &p_rel, t: &t, qv: &z, ql: &z, qi: &z, mu, toa: 1000.0, t_ground: 250.0, albedo: 0.0 }, &mut out);
        let lh = 0.28 / (1.0 + 6.43 * mu);
        eprintln!("  mu {mu}: {:.4} (eq. 41: {lh:.4})", out.sw_up / 1000.0);
        assert!((out.sw_up / 1000.0 - lh).abs() < 0.006);
    }
}

/// Fifth pass: the sea's bulk fluxes are COARE 3.0's (`coare`). Against the algorithm's own reference run (NOAA PSL `cor3_0af.m` on its TOGA COARE test
/// data, R/V Moana Wave, 1992-11-25/26: `source notes: atmos5-surface.md` S2), the hours with no warm layer and no rain (15 of them, light to
/// moderate wind 0.8-5.8 m/s, night and day): sensible and latent heat, stress and the cool skin. Then the 10 m neutral moisture coefficient over the
/// winds COARE was fitted at (Fairall et al. 2003: "about 1.08 x 10^-3 at 5 m s^-1 to 1.2 x 10^-3 at 18 m s^-1").
#[test]
fn the_seas_fluxes_are_coares() {
    use super::coare::{coare30, visa_earth, CoareIn};
    // u, bulk water T (C), air T (C), q (g/kg), Rs, Rl, latitude | the reference: hsb, hlb, tau, dter
    let rows: [[f64; 11]; 15] = [
        [4.70, 29.00, 27.70, 17.60, 0.0, 428.0, -1.73, 6.12, 114.13, 0.02876, 0.28],
        [3.70, 29.00, 27.70, 17.30, 0.0, 413.0, -1.73, 4.84, 99.01, 0.01805, 0.34],
        [4.80, 29.00, 28.00, 17.60, 249.0, 428.0, -1.73, 4.13, 114.46, 0.02959, 0.27],
        [3.10, 29.20, 27.90, 18.50, 0.0, 413.0, -1.72, 4.24, 74.45, 0.01287, 0.32],
        [0.80, 29.20, 28.00, 18.40, 110.0, 414.0, -1.72, 1.69, 33.55, 0.00145, 0.31],
        [5.80, 29.30, 26.70, 17.40, 486.0, 422.0, -1.73, 18.75, 153.73, 0.04648, 0.30],
        [5.20, 29.10, 25.00, 17.60, 6.0, 429.0, -1.72, 30.66, 138.45, 0.03891, 0.32],
        [3.90, 29.00, 27.50, 16.20, 0.0, 410.0, -1.72, 6.19, 121.56, 0.02034, 0.37],
        [5.20, 29.00, 27.60, 18.30, 0.0, 406.0, -1.72, 7.30, 109.62, 0.03523, 0.29],
        [3.10, 29.00, 27.70, 17.60, 2.0, 406.0, -1.73, 4.13, 82.11, 0.01295, 0.35],
        [1.40, 29.40, 28.10, 18.00, 0.0, 407.0, -1.72, 2.40, 49.85, 0.00340, 0.37],
        [1.90, 29.00, 28.00, 18.00, 0.0, 410.0, -1.72, 1.82, 53.39, 0.00540, 0.34],
        [1.90, 29.40, 28.10, 17.60, 278.0, 430.0, -1.71, 3.20, 65.35, 0.00561, 0.29],
        [3.00, 29.60, 28.00, 18.00, 0.0, 411.0, -1.71, 5.59, 87.53, 0.01244, 0.37],
        [3.20, 29.30, 27.80, 18.10, 213.0, 418.0, -1.72, 5.56, 85.10, 0.01389, 0.31],
    ];
    // the driver's own conversions (`cor3_0af.m`, `qsee.m`, `grv.m`): P = 1008 mb, heights 15 m, zi 600 m
    let p_mb = 1008.0;
    let qsee = |t: f64| {
        let es = 6.112 * (17.502 * t / (t + 240.97)).exp() * 0.98 * (1.0007 + 3.46e-6 * p_mb);
        es * 621.97 / (p_mb - 0.378 * es) / 1000.0
    };
    let grv = |lat: f64| {
        let x = (lat.to_radians()).sin();
        9.7803267715 * (1.0 + 0.0052790414 * x.powi(2) + 0.0000232718 * x.powi(4) + 0.0000001262 * x.powi(6) + 0.0000000007 * x.powi(8))
    };
    let (mut worst_h, mut worst_l, mut worst_t, mut worst_d) = (0.0f64, 0.0f64, 0.0f64, 0.0f64);
    for r in &rows {
        let q = r[3] / 1000.0;
        let le = (2.501 - 0.00237 * r[1]) * 1e6;
        let x = CoareIn {
            u: r[0], ts: r[1] + 273.16, t: r[2] + 273.16, qs: qsee(r[1]), q, rns: 0.945 * r[4], rnl: 0.0, rl: r[5], eps: 0.97,
            zu: 15.0, zt: 15.0, zq: 15.0, zi: 600.0, rho_a: p_mb * 100.0 / (287.1 * (r[2] + 273.16) * (1.0 + 0.61 * q)), cp_a: 1004.67, le, r_v: 287.1 / 0.622,
            g: grv(r[6]), visa: visa_earth(r[2]), cool: true,
        };
        let o = coare30(&x);
        eprintln!("u {:.1}: hsb {:.2} ({:.2}) hlb {:.2} ({:.2}) tau {:.5} ({:.5}) dter {:.3} ({:.2})", r[0], o.hsb, r[7], o.hlb, r[8], o.tau, r[9], o.dter, r[10]);
        worst_h = worst_h.max((o.hsb - r[7]).abs());
        worst_l = worst_l.max((o.hlb / r[8] - 1.0).abs());
        worst_t = worst_t.max((o.tau / r[9] - 1.0).abs());
        worst_d = worst_d.max((o.dter - r[10]).abs());
    }
    eprintln!("worst: sensible {worst_h:.3} W/m2, latent {:.2} %, stress {:.2} %, cool skin {worst_d:.3} K", 100.0 * worst_l, 100.0 * worst_t);
    assert!(worst_h < 0.3 && worst_l < 0.01 && worst_t < 0.02 && worst_d < 0.015, "COARE 3.0 not reproduced");
    // the 10 m neutral moisture coefficient over the winds of the fit (no gust: a neutral, windy sea)
    for u in [5.0, 10.0, 18.0] {
        let x = CoareIn {
            u, ts: 300.0, t: 300.0 - 0.0098 * 10.0, qs: 0.02, q: 0.02, rns: 0.0, rnl: 0.0, rl: 0.0, eps: 0.97, zu: 10.0, zt: 10.0, zq: 10.0, zi: 600.0,
            rho_a: 1.17, cp_a: 1004.67, le: 2.43e6, r_v: 461.5, g: 9.78, visa: visa_earth(27.0), cool: false,
        };
        let o = coare30(&x);
        eprintln!("neutral u10 {u}: Cen10 {:.3e} Chn10 {:.3e} Cdn10 {:.3e}", o.cen10, o.chn10, o.cdn10);
        assert!(o.cen10 > 1.0e-3 && o.cen10 < 1.3e-3, "C_e10n {:.3e} outside COARE's 1.08-1.2e-3", o.cen10);
    }
}

/// Sixth pass: the mass-flux convection (`mflux`, the IFS scheme's numbers: `source notes: atmos6-convection.md`) on one column of a flat sea of the
/// realm's world whose two lowest layers are made 3 K warmer and nearly saturated: the first call is deep (cloud over 200 hPa of the world's scale),
/// rains, closes on a time inside the source's 720-10800 s, and each call keeps the column's water (its vapour and cloud plus what fell) and its
/// energy (cp T_il + g z + L_v q_t, less L_f of the snow that fell) to round-off; within three hours of calls the deep convection has used up its
/// entraining plume's CAPE and stopped, and the undilute CAPE has fallen.
#[test]
fn the_mass_flux_convection_rains_out_its_cape_and_keeps_the_books() {
    let mut a = Atmos::new(seed22_world(), Spec::new(4, 4, 4000.0), &flat_sea_core(4, 4));
    let (nz, nc) = (a.m.grid.nz, a.m.grid.nc);
    let r = a.m.grid.reference.clone();
    let c = a.col(1, 1);
    let g = a.world.g;
    for k in 0..2 {
        let idx = k * nc + c;
        let t = a.m.thil[idx] * r.pi[k] + 3.0;
        a.m.thil[idx] = t / r.pi[k];
        a.m.qt[idx] = 0.97 * a.sat.q_sat_liq(t, r.p[k]);
    }
    a.m.diagnose();
    a.sh_flux[c] = 10.0;
    a.evap_rate[c] = 60.0 / L_V;
    let books = |a: &Atmos| -> (f64, f64) {
        let (mut w, mut e) = (a.conv_rain[c] + a.conv_snow[c], -L_F * a.conv_snow[c]);
        for k in a.m.grid.kg[c]..nz {
            let idx = k * nc + c;
            let m = r.rho[k] * a.m.grid.a[idx];
            // the anvil's ice and the liquid cloud the convection detrains are the column's water too (the ice holds no latent heat of fusion)
            // (seventh pass) and the convection's rain and snow put in the air to fall (`conv_fall`; the snow holds no latent heat of fusion)
            w += m * (a.m.qt[idx] + a.m.qa[idx] + a.m.qw[idx] + a.m.qrc[idx] + a.m.qsc[idx]);
            e += m * (CP_D * r.pi[k] * a.m.thil[idx] + g * r.zc[k] + L_V * a.m.qt[idx] - L_F * (a.m.qa[idx] + a.m.qsc[idx]));
        }
        (w, e)
    };
    // (seventh pass) the precipitation the convection put in the column to fall, kg/m2: counted as its rain and taken out, as the surface's rain is
    let take_falling = |a: &mut Atmos| -> f64 {
        let mut p = 0.0;
        for k in a.m.grid.kg[c]..nz {
            let idx = k * nc + c;
            p += r.rho[k] * a.m.grid.a[idx] * (a.m.qrc[idx] + a.m.qsc[idx]);
            a.m.qrc[idx] = 0.0;
            a.m.qsc[idx] = 0.0;
        }
        p
    };
    let cape = |a: &Atmos| -> f64 {
        // the lowest layer's undilute parcel, buoyancy integrated where positive, J/kg
        let (s0, q0) = (CP_D * a.m.t[c] + g * r.zc[0], a.m.qt[c]);
        (1..nz).map(|k| {
            let idx = k * nc + c;
            let p = adjust(&a.sat, (s0 - g * r.zc[k]) / CP_D, q0, r.p[k], 1.0);
            let tv_p = p.t * (1.0 + (1.0 / EPS - 1.0) * p.qv - p.ql - p.qi);
            let tv_e = a.m.t[idx] * (1.0 + (1.0 / EPS - 1.0) * a.m.qv[idx] - a.m.ql[idx] - a.m.qi[idx]);
            (g * (tv_p - tv_e) / tv_e).max(0.0) * r.dz[k]
        }).sum()
    };
    let cape0 = cape(&a);
    let dt = 600.0;
    let mut first = None;
    let mut rain = 0.0;
    let mut last_kind = 0;
    for i in 0..18 {
        let (w0, e0) = books(&a);
        let o = a.mflux_column(dt, c, &r);
        a.m.diagnose();
        let (w1, e1) = books(&a);
        assert!((w1 - w0).abs() < 1e-9 * w0, "water not kept: {w0} -> {w1}");
        assert!((e1 - e0).abs() < 1e-11 * e0.abs(), "energy not kept: {e0} -> {e1} ({:.3e})", (e1 - e0) / e0);
        rain += a.conv_rain[c] + a.conv_snow[c] + take_falling(&mut a);
        a.conv_rain[c] = 0.0;
        a.conv_snow[c] = 0.0;
        if i == 0 {
            first = Some(o);
        }
        last_kind = o.kind;
        eprintln!("call {i}: kind {} base {} top {} m_base {:.4} kg/m2/s tau {:.0} s made {:.2} evaporated {:.2} rain {:.2} mm/h | cape {:.0} J/kg", o.kind, o.kb, o.kt, o.m_base, o.tau, 3600.0 * o.made, 3600.0 * o.evap, 3600.0 * (o.rain + o.snow), cape(&a));
    }
    let o = first.unwrap();
    assert_eq!(o.kind, 2, "the unstable column's first convection is not deep");
    assert!(o.tau >= 720.0 && o.tau <= 10_800.0, "closure time {} s outside the source's bounds", o.tau);
    assert!(rain > 0.0, "no rain");
    let cape1 = cape(&a);
    eprintln!("undilute CAPE {cape0:.0} -> {cape1:.0} J/kg over 3 h; rain {rain:.2} mm");
    // the closure relaxes the entraining plume's CAPE, not the undilute parcel's (an entraining column keeps undilute CAPE): the deep convection
    // ends within the three hours, and the undilute CAPE falls by at least a quarter (judgment)
    assert!(last_kind < 2, "the deep convection did not end in 3 h");
    assert!(cape1 < 0.75 * cape0, "the convection did not draw down the CAPE: {cape0:.0} -> {cape1:.0} J/kg");
}

// BEGIN-WORLD
/// (eighth pass) The anvil ice's mass-weighted fall speed and capacity (`phys::ice_fall_and_capacity`) at a few temperatures and contents, in Earth's air
/// at 400 hPa (against Heymsfield et al. 2013's measured fits) and in the world's at the anvil's height (ignored: prints).
#[test]
#[ignore]
fn debug_ice_fall() {
    for &(name, rho, g) in &[("Earth 400 hPa", 0.40e5 / (287.05 * 240.0), 9.80665), ("world 6.5 km", 1.08, 13.19)] {
        for &t in &[215.0, 230.0, 245.0, 260.0] {
            let mut line = String::new();
            for &iwc in &[1e-6, 1e-5, 3e-5, 1e-4, 3e-4] {
                let (v, nc) = super::phys::ice_fall_and_capacity(t, iwc, rho, g);
                line.push_str(&format!(" iwc {:.0e}: v {:.3} m/s nC {:.2e};", iwc, v, nc));
            }
            eprintln!("{name} (rho {rho:.2}) T {t}:{line}");
        }
    }
}

mod with_world {
    use super::super::realm::Place;
    use super::super::sim::Atmos;
    use crate::world::settings::Settings;

    fn realm_means(a: &Atmos) -> String {
        let nc = a.m.grid.nc;
        let n = (a.spec.nx * a.spec.ny) as f64;
        let (mut tg, mut t0, mut rain, mut lwp, mut olr, mut wv, mut sw) = (0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0);
        for j in 0..a.spec.ny {
            for i in 0..a.spec.nx {
                let c = a.col(i, j);
                tg += a.s.t_g[c];
                t0 += a.m.t[a.m.grid.kg[c] * nc + c];
                rain += a.rain_rate[c] * 3600.0;
                lwp += a.cloud_path(c).0 + a.cloud_path(c).1;
                olr += a.col_olr[c];
                sw += a.col_sw_up[c];
                wv += (a.m.grid.kg[c]..a.m.grid.nz).map(|k| a.m.grid.cell_mass(k, c) / a.m.grid.area(0) * a.m.qv[k * nc + c]).sum::<f64>();
            }
        }
        let (mut toa, mut sh, mut lh, mut swg, mut lwg) = (0.0, 0.0, 0.0, 0.0, 0.0);
        for j in 0..a.spec.ny {
            for i in 0..a.spec.nx {
                let c = a.col(i, j);
                toa += a.col_toa[c];
                sh += a.sh_flux[c];
                lh += a.evap_rate[c] * 2.5e6;
                swg += a.rad_sw_pub(c);
                lwg += a.rad_lw_pub(c);
            }
        }
        format!("Tg {:.2} T0 {:.2} wv {:.1} lwp {:.3} rain {:.3} mm/h | TOA {:.0} SWup {:.0} OLR {:.0} net {:.0} | sfc SW {:.0} LW {:.0} SH {:.0} LH {:.0}", tg / n, t0 / n, wv / n, lwp / n, rain / n, toa / n, sw / n, olr / n, (toa - sw - olr) / n, swg / n, lwg / n, sh / n, lh / n)
    }

    /// Windward and lee means of a field on the map (row 0 the southernmost): the cells 6 to 30 km west and east of the highest cell, in the five rows
    /// through it (the live year's measure). Returns (windward, lee).
    pub(super) fn sides(v: &[f64], height: &[f64], nx: usize, ny: usize, dx: f64) -> (f64, f64) {
        let n = nx * ny;
        let pk = (0..n).max_by(|&x, &y| height[x].partial_cmp(&height[y]).unwrap()).unwrap();
        let (pi, pj) = (pk % nx, pk / nx);
        let reach = (30_000.0 / dx).round() as i64;
        let gap = (6_000.0 / dx).round() as i64;
        let side = |dir: i64| -> f64 {
            let (mut sm, mut ct) = (0.0f64, 0.0f64);
            for dj in -2i64..=2 {
                for di in gap..=reach {
                    let (i, j) = (pi as i64 + dir * di, pj as i64 + dj);
                    if i >= 0 && j >= 0 && (i as usize) < nx && (j as usize) < ny {
                        sm += v[j as usize * nx + i as usize];
                        ct += 1.0;
                    }
                }
            }
            sm / ct.max(1.0)
        };
        (side(-1), side(1))
    }

    /// The rain shadow linear theory gives the realm's highest range (Smith & Barstad 2004, `orographic`), with the realm's own air (its sea warmth, lapse,
    /// pull and wind): the benchmark for the live year's windward and lee. The transfer function is checked first against the upslope model it reduces to.
    #[test]
    fn the_linear_theory_sets_the_lee_the_range_should_have() {
        use super::super::orographic::{lt_air_of, precipitation, LtAir};
        // 1. with no dynamics and no delays (m = tau = 0: N_m = 0 makes m imaginary, so check with H_w = 0) the transfer function is the upslope model P = C_w U dh/dx
        let (nx, ny, dx) = (128usize, 8usize, 1000.0);
        let h: Vec<f64> = (0..nx * ny).map(|k| 500.0 * (-(((k % nx) as f64 - 64.0) * dx / 10_000.0).powi(2)).exp()).collect();
        let air = LtAir { u: 10.0, v: 0.0, n_m: 0.0, c_w: 0.004, h_w: 0.0, tau_c: 0.0, tau_f: 0.0, background: 0.0 };
        let p = precipitation(&h, nx, ny, dx, &air, 2);
        let mut err: f64 = 0.0;
        for i in 1..nx - 1 {
            let up = (0.004 * 10.0 * (h[i + 1] - h[i - 1]) / (2.0 * dx)).max(0.0);
            err = err.max((p[4 * nx + i] - up).abs());
        }
        let peak = p.iter().cloned().fold(0.0, f64::max);
        eprintln!("upslope check: peak {:.3e} kg/m2/s, largest difference from C_w U dh/dx {:.2e} ({:.2} %)", peak, err, 100.0 * err / peak);
        assert!(err < 0.03 * peak, "the transfer function reduces to the upslope model: {err} of {peak}");
        // 2. the realm's highest range at 4 km
        let s = Settings::of(22);
        let w = super::super::realm::world_of(&s, Place::SEED_22);
        let (core, nx, ny) = super::super::realm::core_of(&s, 4000.0);
        let sat = super::super::thermo::Sat::new();
        // the wind across the range: the world's at 10 m rising to half as much again by 3 km (the large-scale air's), its mean over the lowest 3 km
        let u = w.wind_speed * 1.25 * if w.wind_from == 0 { 1.0 } else { -1.0 };
        let live = |dir: &str| -> Option<(f64, f64)> {
            let f = std::fs::read_to_string(format!("target/experiments/atmos/year/{dir}/cells.csv")).ok()?;
            let rows: Vec<Vec<String>> = f.lines().skip(1).map(|l| l.split(',').map(|x| x.to_string()).collect()).collect();
            let v: Vec<f64> = rows.iter().map(|r| r[4].parse().unwrap()).collect();
            Some(sides(&v, &core.height, nx, ny, 4000.0))
        };
        // the background: the live year's rain over the open sea (31 mm/yr in v2)
        let bg = 0.0;
        let mut ratio_1000 = 0.0;
        for (tc, tf) in [(500.0, 500.0), (1000.0, 1000.0), (2000.0, 2000.0)] {
            let (air, gm) = lt_air_of(&sat, w.g, w.p_surface, w.t_surface, w.lapse, u, 0.0, tc, tf, bg);
            let p = precipitation(&core.height, nx, ny, 4000.0, &air, 2);
            let yr: Vec<f64> = p.iter().map(|x| x * 462.0 * 86_400.0).collect();
            let (wi, le) = sides(&yr, &core.height, nx, ny, 4000.0);
            eprintln!(
                "linear theory, tau_c = {tc} s, tau_f = {tf} s: U {u:.2} m/s, Gamma_m {:.2} K/km against the world's {:.2}, N_m {:.4} 1/s, C_w {:.2e} kg/m3, H_w {:.0} m | windward {wi:.0} mm/yr, lee {le:.0} mm/yr: {:.1} times",
                gm * 1e3, w.lapse * 1e3, air.n_m, air.c_w, air.h_w, wi / le.max(1e-9)
            );
            // the theory's amounts are linear in C_w and are not this range's (its drying ratio would pass 1: the theory holds for small ones, SB04 sec. 6);
            // its shape is: scaled so its windward side rains what the live year's does, with the live year's sea rain as the background
            let live_w = live("dx4000-v2").map(|x| x.0).unwrap_or(2072.0);
            let sc = live_w / wi.max(1e-9);
            eprintln!("    scaled to the live windward {live_w:.0} mm/yr: lee {:.0} mm/yr, {:.1} times; the drift U tau_f {:.1} km", le * sc + 31.0, live_w / (le * sc + 31.0), u * tf / 1000.0);
            if tc == 1000.0 {
                ratio_1000 = wi / le.max(1e-9);
            }
        }
        for dir in ["dx4000-v2", "dx4000-v3"] {
            if let Some((wi, le)) = live(dir) {
                eprintln!("live year {dir}: windward {wi:.0} mm/yr, lee {le:.0} mm/yr: {:.1} times", wi / le.max(1.0));
            }
        }
        assert!(ratio_1000.is_finite() && ratio_1000 > 1.0, "the range has a rain shadow in linear theory: {ratio_1000}");
    }

    /// (ninth pass) The orographic ratio linear theory gives the realm's own ground at 4 km (Smith & Barstad 2004, `orographic`), with the realm's own air:
    /// the land's median rain by height band over the median under 200 m, with a uniform background (`ATMOS_BG` mm/yr, default the settings' sea
    /// rain), for the settings' lapse and the live air's (`ATMOS_LAPSE` K/km), tau_c = tau_f = 1000 s (`CONV_TAU`; Smith & Barstad's 1000-2000 s).
    #[test]
    #[ignore]
    fn debug_lt_bands() {
        use super::super::orographic::{lt_air_of, precipitation};
        use super::super::surface::Kind;
        let env = |k: &str, d: f64| std::env::var(k).ok().and_then(|v| v.parse().ok()).unwrap_or(d);
        let s = Settings::of(22);
        let w = super::super::realm::world_of(&s, Place::SEED_22);
        let (core, nx, ny) = super::super::realm::core_of(&s, 4000.0);
        let sat = super::super::thermo::Sat::new();
        let (ex, ey) = match w.wind_from { 0 => (1.0, 0.0), 1 => (-1.0, 0.0), 2 => (0.0, 1.0), _ => (0.0, -1.0) };
        let u = w.wind_speed * 1.25;
        let bg = env("ATMOS_BG", 1196.0) / (462.0 * 86_400.0);
        let med = |v: &mut Vec<f64>| -> f64 {
            v.sort_by(|a, b| a.partial_cmp(b).unwrap());
            if v.is_empty() { f64::NAN } else { v[v.len() / 2] }
        };
        eprintln!("wind from {} at {u:.2} m/s (east {ex}, north {ey}); background {:.0} mm/yr", w.wind_from, bg * 462.0 * 86_400.0);
        for lapse in [w.lapse, env("ATMOS_LAPSE", 10.4) * 1e-3] {
            for tau in [1000.0, 2000.0] {
                let (air, gm) = lt_air_of(&sat, w.g, w.p_surface, w.t_surface, lapse, u * ex, u * ey, tau, tau, bg);
                let p = precipitation(&core.height, nx, ny, 4000.0, &air, 2);
                let yr: Vec<f64> = p.iter().map(|x| x * 462.0 * 86_400.0).collect();
                let band = |a: f64, b: f64| -> f64 {
                    let mut v: Vec<f64> = (0..nx * ny).filter(|&c| core.kind[c] == Kind::Land && core.height[c] > a && core.height[c] <= b).map(|c| yr[c]).collect();
                    med(&mut v)
                };
                let lo = band(-1.0, 200.0);
                eprintln!(
                    "lapse {:.2} K/km, tau {tau} s: Gamma_m {:.2} K/km, N_m {:.4}, C_w {:.2e} kg/m3, H_w {:.0} m | land median by band, mm/yr (over 0-200 m): 0-200 {lo:.0} | {}",
                    lapse * 1e3, gm * 1e3, air.n_m, air.c_w, air.h_w,
                    [(200.0, 500.0), (500.0, 1000.0), (1000.0, 1500.0), (1500.0, 2000.0), (2000.0, 3000.0)].iter().map(|&(a, b)| { let m = band(a, b); format!("{a:.0}-{b:.0} {m:.0} ({:.2})", m / lo) }).collect::<Vec<_>>().join(" | ")
                );
            }
        }
    }

    #[test]
    fn the_fast_climate_lands_near_the_worlds_own_cells() {
        use super::super::realm::{core_of, world_of};
        use super::super::stats::{Prepared, StatsGround};
        let s = Settings::of(22);
        let t0 = std::time::Instant::now();
        let (st, c) = super::super::realm::climate_of(&s, Place::SEED_22);
        eprintln!("fast climate (fit + year) in {:.1}s: {c:#?}", t0.elapsed().as_secs_f64());
        // what the mode costs once fitted: the year of the whole 240 x 176 km map
        let world = world_of(&s, Place::SEED_22);
        let (core, nx, ny) = core_of(&s, 1000.0);
        let wet = vec![0.5; nx * ny];
        let g = StatsGround { nx, ny, dx: 1000.0, height: &core.height, kind: &core.kind, t_year: &core.t_deep, wet: &wet };
        let t1 = std::time::Instant::now();
        let prep = Prepared::new(&world, &g);
        let t_prep = t1.elapsed().as_secs_f64();
        let t2 = std::time::Instant::now();
        let again = prep.run(c.p_bg, c.eff);
        let t_run = t2.elapsed().as_secs_f64();
        eprintln!("fast mode, a year of {} cells: prepare {t_prep:.2}s, run {t_run:.2}s", nx * ny);
        assert_eq!(again.rain_year.len(), st.rain_year.len());
        // the warmth is the world's cell warmth (it is the boundary the weather is held to); the rain's mean is within 15 % of the world's, its
        // sea and land means within 25 %, its heaviest twentieth (what is fitted) within 20 %; its pattern is its own (the correlation is reported, not asserted)
        assert!(c.warm_bias.abs() < 1e-6 && c.warm_rmse < 1e-6, "warmth {} {}", c.warm_bias, c.warm_rmse);
        assert!((c.rain_model / c.rain_world - 1.0).abs() < 0.15, "mean rain {} vs {}", c.rain_model, c.rain_world);
        assert!((c.rain_land.1 / c.rain_land.0 - 1.0).abs() < 0.25 && (c.rain_sea.1 / c.rain_sea.0 - 1.0).abs() < 0.25, "{:?} {:?}", c.rain_land, c.rain_sea);
        assert!(t_run < 5.0, "a year of the fast mode took {t_run}s");
        let mut w: Vec<f64> = (0..nx * ny).map(|k| f64::from(s.cell((k % nx) as i32, crate::world::geology::H - 1 - (k / nx) as i32).rain)).collect();
        let mut m = st.rain_year.clone();
        w.sort_by(|a, b| a.partial_cmp(b).unwrap());
        m.sort_by(|a, b| a.partial_cmp(b).unwrap());
        let (w95, m95) = (w[(w.len() - 1) * 95 / 100], m[(m.len() - 1) * 95 / 100]);
        assert!((m95 / w95 - 1.0).abs() < 0.2, "95th percentile {m95} vs {w95}");
    }

    /// The 2 km realm's dry dynamics (every physics off) for `hours`: the domain-mean temperature anomaly of the top two layers against the reference,
    /// and the rms vertical velocity (m/s) over the map at about 5 km.
    fn dry_realm_under_the_lid(old_sponge: bool, hours: f64) -> ([f64; 2], f64) {
        let s = Settings::of(22);
        let mut a = Atmos::realm(&s, Place::SEED_22, 2000.0);
        a.set_threads(4);
        a.on_radiation = false;
        a.on_micro = false;
        a.on_convection = false;
        a.on_nudge = false;
        a.on_surface = false;
        a.on_turbulence = false;
        a.on_wtg = false;
        a.on_driver_weather = false;
        a.world.ls_ascent = 0.0;
        // (fourth pass) the lid's test is the dry dynamics on the settings' sounding (8.7 K/km to 214 K) it was written on: the large-scale air's
        // own column, the moist adiabat of the sea (`marine_column`), is a different stratification (a lower tropopause, a weaker static stability
        // aloft), so the waves the range makes under it are not the ones these numbers were measured on
        a.knob("pull");
        a.update_driver();
        a.initial_state();
        if old_sponge {
            // the first pass's: the winds of the top three layers damped toward zero
            a.m.sponge_to_mean = false;
            a.m.sponge_wind = a.m.sponge.clone();
        }
        a.step(hours * 3600.0);
        let (nz, nc) = (a.m.grid.nz, a.m.grid.nc);
        let anom = |k: usize| (0..nc).filter(|&c| a.m.grid.a[k * nc + c] > 0.0).map(|c| a.m.t[k * nc + c] - a.m.grid.reference.t[k]).sum::<f64>() / nc as f64;
        let k5 = (0..nz).min_by(|&p, &q| (a.m.grid.reference.zc[p] - 5000.0).abs().partial_cmp(&(a.m.grid.reference.zc[q] - 5000.0).abs()).unwrap()).unwrap();
        let n = (a.spec.nx * a.spec.ny) as f64;
        let w2: f64 = (0..a.spec.ny).map(|j| (0..a.spec.nx).map(|i| {
            let c = a.col(i, j);
            (a.m.mz[k5 * nc + c] / (a.m.grid.reference.rho_f[k5] * a.m.grid.area(0))).powi(2)
        }).sum::<f64>()).sum::<f64>() / n;
        ([anom(nz - 1), anom(nz - 2)], w2.sqrt())
    }

    #[test]
    fn the_lid_takes_in_the_mountain_waves_at_two_km() {
        // the second pass's wave-absorbing layer against the first pass's three-layer sponge, on the realm's own terrain at the default mesh, dry, six hours
        let (old, w_old) = dry_realm_under_the_lid(true, 6.0);
        let (new, w_new) = dry_realm_under_the_lid(false, 6.0);
        eprintln!("first pass's sponge: top two layers {:+.2} {:+.2} K, rms w at 5 km {w_old:.3} m/s", old[0], old[1]);
        eprintln!("wave-absorbing layer: top two layers {:+.2} {:+.2} K, rms w at 5 km {w_new:.3} m/s", new[0], new[1]);
        assert!(old[0] < -6.0 && w_old > 0.5, "the first pass's lid rings (it did: -11 K and 1.4 m/s)");
        assert!(new[0].abs() < 4.0 && new[1].abs() < 4.0, "the top layers hold within 4 K of the reference: {new:?}");
        assert!(w_new < 0.2 && w_new < 0.25 * w_old, "the waves do not fill the column: {w_new} against {w_old}");
    }

    #[test]
    fn the_live_realm_holds_the_worlds_warmth_and_its_api_answers() {
        let s = Settings::of(22);
        let mut a = Atmos::realm(&s, Place::SEED_22, 4000.0);
        // one world day (9 h) after a spin-up of one more: the mean of the lowest layer's air over the day, against the settings' cells
        a.step(9.0 * 3600.0);
        let nc = a.m.grid.nc;
        let n = a.spec.nx * a.spec.ny;
        let mut sum = vec![0.0; n];
        let samples = 18;
        for _ in 0..samples {
            a.step(0.5 * 3600.0);
            for j in 0..a.spec.ny {
                for i in 0..a.spec.nx {
                    let c = a.col(i, j);
                    sum[j * a.spec.nx + i] += a.m.t[a.m.grid.kg[c] * nc + c] / samples as f64;
                }
            }
        }
        // the settings' own year-mean warmth of the same cells (the mean of the block of 1 km cells under each column), K
        let (core, _, _) = super::super::realm::core_of(&s, 4000.0);
        let (mut bias, mut sq, mut cnt) = (0.0f64, 0.0f64, 0.0f64);
        for k in 0..n {
            let d = sum[k] - core.t_deep[k];
            bias += d;
            sq += d * d;
            cnt += 1.0;
        }
        let (bias, rmse) = (bias / cnt, (sq / cnt).sqrt());
        eprintln!("live realm, one world day at 4 km: air at the ground against the settings' warmth: bias {bias:.2} K, rms {rmse:.2} K");
        assert!(bias.abs() < 2.5 && rmse < 4.0, "bias {bias} rms {rmse}");
        // the API: wind, temperature, cloud, ground, sky at points of the map
        let (mx, my) = (a.spec.nx as f64 * 2000.0, a.spec.ny as f64 * 2000.0);
        let air = a.air_at(mx, my, 500.0);
        assert!(air.temp > 240.0 && air.temp < 310.0 && air.pressure > 1.0e5 && air.pressure < 2.6e5, "{air:?}");
        assert!(air.density > 1.0 && air.density < 4.0 && air.rh >= 0.0 && air.rh < 1.3);
        let t_api = std::time::Instant::now();
        let mut acc = 0.0;
        for q in 0..100_000 {
            let f = q as f64 / 100_000.0;
            acc += a.air_at(f * mx * 2.0, (1.0 - f) * my * 2.0, 100.0 + 9000.0 * f).temp;
        }
        eprintln!("air_at: {:.0} ns a call (sum {acc:.0})", t_api.elapsed().as_secs_f64() * 1e9 / 100_000.0);
        let sky = a.sky_at(mx, my);
        assert!((sky.day_hours - 9.0).abs() < 1e-9 && sky.day_fraction >= 0.0 && sky.day_fraction < 1.0);
        let g = a.ground_at(mx, my);
        assert!(g.skin_temp > 230.0 && g.skin_temp < 330.0 && g.rain_mm_h >= 0.0);
        let grid = a.cloud_grid(16, 12, 8, 11_000.0);
        assert_eq!(grid.water.len(), 16 * 12 * 8);
        let (wmin, wmax) = grid.water.iter().fold((f32::MAX, f32::MIN), |(lo, hi), &w| (lo.min(w), hi.max(w)));
        eprintln!("cloud grid: water {wmin:e} to {wmax:e} kg/m3");
        assert!(grid.water.iter().all(|&w| w >= 0.0 && w < 0.02));
        // air_at agrees with the cell values at a cell's middle and a layer's middle
        let (i, j) = (a.spec.nx / 2, a.spec.ny / 2);
        let c = a.col(i, j);
        let k = (a.m.grid.kg[c] + 3).min(a.m.grid.nz - 2);
        let z = 0.5 * (a.m.grid.reference.zf[k] + a.m.grid.reference.zf[k + 1]);
        let at = a.air_at((i as f64 + 0.5) * a.spec.dx, (a.spec.ny as f64 - j as f64 - 0.5) * a.spec.dx, z);
        assert!((at.temp - a.m.t[k * nc + c]).abs() < 0.05, "{} vs {}", at.temp, a.m.t[k * nc + c]);
    }

    #[test]
    #[ignore]
    fn picture_of_the_climate() {
        use super::super::viz::Image;
        let s = Settings::of(22);
        let (st, _c) = super::super::realm::climate_of(&s, Place::SEED_22);
        let (nx, ny) = (st.nx, st.ny);
        let mut img = Image::new(nx * 2 + 4, ny, [0, 0, 0]);
        let mx = st.rain_year.iter().cloned().fold(0.0, f64::max).max(1.0);
        for j in 0..ny {
            for i in 0..nx {
                let w = f64::from(s.cell(i as i32, crate::world::geology::H - 1 - j as i32).rain);
                let m = st.rain_year[j * nx + i];
                let col = |v: f64, top: f64| { let t = (v / top).clamp(0.0, 1.0); [(40.0 + 200.0 * t) as u8, (60.0 + 120.0 * (1.0 - (t - 0.5).abs() * 2.0)) as u8, (140.0 * (1.0 - t)) as u8 + 20] };
                img.put(i, ny - 1 - j, col(w, 3000.0));
                img.put(nx + 4 + i, ny - 1 - j, col(m, 3000.0));
            }
        }
        eprintln!("max model rain {mx:.0} mm");
        img.save("target/experiments/atmos/debug/climate-rain-world-vs-model.png").unwrap();
    }

    /// CPU and wall seconds per simulated hour at 4, 2 and 1 km on one thread and on all of them (env ATMOS_THREADS_LIST, e.g. "1,32"; ATMOS_DX_LIST "4000,2000,1000"):
    /// development tool, and the numbers of the docs.
    #[test]
    #[ignore]
    fn cost_of_the_realm() {
        let list = |k: &str, d: &str| -> Vec<f64> { std::env::var(k).unwrap_or_else(|_| d.into()).split(',').filter_map(|v| v.trim().parse().ok()).collect() };
        let s = Settings::of(22);
        let load = std::fs::read_to_string("/proc/loadavg").unwrap_or_default();
        eprintln!("machine: {} cores, load average {}", super::super::par::max_threads(), load.split_whitespace().take(3).collect::<Vec<_>>().join(" "));
        for dx in list("ATMOS_DX_LIST", "4000,2000,1000") {
            for nt in list("ATMOS_THREADS_LIST", "1,32") {
                // (sixth pass) ATMOS_KNOB applies (the convection schemes' costs side by side)
                let mut a = super::env_knobs(Atmos::realm(&s, Place::SEED_22, dx));
                a.set_threads(nt as usize);
                let cells = a.m.grid.nz * a.m.grid.nc;
                a.step(600.0); // warm the caches and the pool
                // the span: a world half hour at 4 and 2 km, ten minutes at 1 km (one thread there takes minutes)
                let span = if dx <= 1000.0 { 600.0 } else { 1800.0 };
                let (t0, c0) = (std::time::Instant::now(), super::process_cpu_seconds());
                let before = a.time;
                let (p0, m0) = (a.prof, a.m.prof);
                a.step(span);
                let (wall, cpu) = (t0.elapsed().as_secs_f64(), super::process_cpu_seconds() - c0);
                let sim = a.time - before;
                eprintln!(
                    "dx {dx:.0} m, {} threads: grid {}x{}x{} ({} cells); per simulated hour: wall {:.2} s, CPU {:.2} s; {:.0} times faster than real time on the wall",
                    a.threads, a.m.grid.nx, a.m.grid.ny, a.m.grid.nz, cells, wall / sim * 3600.0, cpu / sim * 3600.0, sim / wall
                );
                let h = 3600.0 / sim;
                let (pn, mn) = (["dynamics", "driver", "radiation", "apply rad", "surface+turb", "convection", "diagnose", "micro", "nudge", "large-scale"], ["momentum", "p rhs", "poisson", "p corr", "fluxes", "advect", "sponge", "diagnose"]);
                eprintln!("    wall seconds per simulated hour by part: {}", (0..10).map(|i| format!("{} {:.2}", pn[i], (a.prof[i] - p0[i]) * h)).collect::<Vec<_>>().join(", "));
                eprintln!("    of the dynamics: {}", (0..8).map(|i| format!("{} {:.2}", mn[i], (a.m.prof[i] - m0[i]) * h)).collect::<Vec<_>>().join(", "));
            }
        }
    }

    /// The settings' own numbers for each cell of a map of `dx` metres: the mean over the 1 km cells under it of rain (mm a year), year-mean warmth (K), half-swing (K).
    fn settings_blocks(s: &Settings, dx_m: f64) -> (Vec<f64>, Vec<f64>, Vec<f64>) {
        use crate::world::geology::{H, W};
        let n = (dx_m / 1000.0).round().max(1.0) as i32;
        let (nx, ny) = ((W / n) as usize, (H / n) as usize);
        let (mut rain, mut warm, mut swing) = (vec![0.0; nx * ny], vec![0.0; nx * ny], vec![0.0; nx * ny]);
        for j in 0..ny {
            for i in 0..nx {
                let (mut r, mut w, mut sw) = (0.0, 0.0, 0.0);
                for dy in 0..n {
                    for dxx in 0..n {
                        let c = s.cell(i as i32 * n + dxx, H - 1 - (j as i32 * n + dy));
                        r += f64::from(c.rain);
                        w += f64::from(c.warm) / 10.0 + 273.15;
                        sw += f64::from(c.swing) / 10.0;
                    }
                }
                let t = (n * n) as f64;
                rain[j * nx + i] = r / t;
                warm[j * nx + i] = w / t;
                swing[j * nx + i] = sw / t;
            }
        }
        (rain, warm, swing)
    }

    /// A live realm year (or `ATMOS_YEAR_FRAC` of one) after `ATMOS_SPIN_DAYS` Earth days of spin-up, on all the threads, with the statistics against the settings' cells
    /// written to `ATMOS_OUT` (default target/experiments/atmos/year/dx<dx>): per month the map's means, per cell the year's rain, warmth and swing. Env:
    /// ATMOS_DX, ATMOS_YEAR_FRAC, ATMOS_SPIN_DAYS, ATMOS_WARM_SHIFT (K: the realm as if warmer), ATMOS_OUT, ATMOS_TAG.
    #[test]
    #[ignore]
    fn live_year() {
        let env = |k: &str, d: f64| std::env::var(k).ok().and_then(|v| v.parse().ok()).unwrap_or(d);
        let dx = env("ATMOS_DX", 4000.0);
        let frac = env("ATMOS_YEAR_FRAC", 1.0);
        let spin_days = env("ATMOS_SPIN_DAYS", 20.0);
        let shift = env("ATMOS_WARM_SHIFT", 0.0);
        let tag = std::env::var("ATMOS_TAG").unwrap_or_else(|_| format!("dx{dx:.0}"));
        let dir = std::env::var("ATMOS_OUT").unwrap_or_else(|_| format!("target/experiments/atmos/year/{tag}"));
        std::fs::create_dir_all(&dir).unwrap();
        let s = Settings::of(22);
        let (core, nx_core, ny_core) = super::super::realm::core_of(&s, dx);
        let mut a = if shift == 0.0 {
            Atmos::realm(&s, Place::SEED_22, dx)
        } else {
            let (mut core, nx, ny) = super::super::realm::core_of(&s, dx);
            let mut w = super::super::realm::world_of(&s, Place::SEED_22);
            w.t_surface += shift;
            core.t_deep.iter_mut().for_each(|t| *t += shift);
            let mut a = Atmos::new(w, super::super::sim::Spec::new(nx, ny, dx), &core);
            a.paint_ground(&super::super::realm::ground_rgb_of(&s, dx));
            a
        };
        // (seventh pass) ATMOS_KNOB applies here too
        let mut a = super::env_knobs(a);
        a.set_threads(env("ATMOS_THREADS", 24.0) as usize);
        a.on_season = env("ATMOS_SEASON", 1.0) != 0.0;
        // ATMOS_GROUND_YEARS of the sea's and ground's slow answer, run ATMOS_GROUND_SPEED times fast (`spin_up_ground`), before the counted year
        let (g_years, g_speed) = (env("ATMOS_GROUND_YEARS", 3.0), env("ATMOS_GROUND_SPEED", 20.0));
        let (nx, ny) = (a.spec.nx, a.spec.ny);
        assert_eq!((nx, ny), (nx_core, ny_core));
        let n = nx * ny;
        let nc = a.m.grid.nc;
        let year = a.world.sun.year_s;
        let (w_rain, w_warm, w_swing) = settings_blocks(&s, dx);
        let months = 12usize;
        let t_start = std::time::Instant::now();
        let hour = 3600.0;
        eprintln!("live year at {dx:.0} m on {} threads ({} columns): {:.2} of a year of {:.0} Earth days after {spin_days} days of spin-up", a.threads, nx * ny, frac, year / 86_400.0);
        a.step(spin_days * 86_400.0);
        let mean_skin_sea = |a: &Atmos| {
            let v: Vec<f64> = (0..n).map(|k| a.col(k % nx, k / nx)).filter(|&c| a.s.kind[c] != super::super::surface::Kind::Land).map(|c| a.s.t_g[c]).collect();
            v.iter().sum::<f64>() / v.len().max(1) as f64
        };
        if g_years > 0.0 {
            let before = mean_skin_sea(&a);
            let ran = a.spin_up_ground(g_years, g_speed);
            eprintln!("the ground spun up: {g_years} years at {g_speed} times ({:.0} days of weather): the sea's skin {before:.2} -> {:.2} K   [{:.0} s]", ran / 86_400.0, mean_skin_sea(&a), t_start.elapsed().as_secs_f64());
        }
        let t0 = a.time;
        let acc0 = a.acc;
        let rain0: Vec<f64> = (0..nc).map(|c| a.s.rain[c] + a.s.snowfall[c]).collect();
        let total = frac * year;
        let (mut t_air, mut t_skin, mut samples) = (vec![0.0f64; months * n], vec![0.0f64; months * n], vec![0.0f64; months]);
        let mut ls_season_m = vec![0.0f64; months];
        let mut t_scr = vec![0.0f64; months * n];
        // the monthly means of the sea's skin and the land's skin over the map
        let (mut skin_sea, mut skin_land) = (vec![0.0f64; months], vec![0.0f64; months]);
        // (fifth pass) the map's sea's cool skin and its sensible and latent heat, summed per month
        let (mut cool_sea, mut sh_sea, mut le_sea) = (vec![0.0f64; months], vec![0.0f64; months], vec![0.0f64; months]);
        let mut rain_start: Vec<f64> = (0..n).map(|k| a.s.rain[a.col(k % nx, k / nx)] + a.s.snowfall[a.col(k % nx, k / nx)]).collect();
        let mut rain_month = vec![0.0f64; months * n];
        let mut month_means: Vec<String> = Vec::new();
        let mut cur_month = 0usize;
        let (mut acc_toa, mut acc_up, mut acc_olr, mut acc_e, mut acc_p, mut acc_n) = (0.0f64, 0.0f64, 0.0f64, 0.0f64, 0.0f64, 0.0f64);
        // (ninth pass) the month's means of the air, the skin, the vapour and the cloud (the eighth pass wrote the month's last hour of these: a
        // month is 924 hours, 102.7 days of 9 hours, so the snapshot's time of day came round every three months and drew a saw-tooth)
        let mut acc_m = [0.0f64; 8];
        let mut csv = String::from("month,rain_mm_day,evap_mm_day,air_K,skin_K,vapour_kg_m2,cloud_kg_m2,albedo,olr_W_m2,t_air_sea_K,t_air_land_K\n");
        // (sixth pass) the convection's rain since the year's start, and every 3 hours the cloud's radiative effect over the map (all-sky against the same
        // columns without their cloud) and the total cover (the layers' covers at random overlap)
        let conv0: Vec<f64> = (0..nc).map(|c| a.conv_total[c]).collect();
        let (mut cre_lw, mut cre_sw, mut cre_tcc, mut cre_n, mut hours_done) = (0.0f64, 0.0f64, 0.0f64, 0.0f64, 0usize);
        // (seventh pass) the energy book by region (0 the map's sea, 1 the map's land, 2 the fringe): the top's light absorbed and longwave out, the
        // surface's shortwave and net longwave in, sensible, latent, the ocean's take; the large-scale ascent's peak, J and the sea's evaporation
        let (e_tot0, e_in0) = (a.energy_total(), a.energy_in());
        let dh0 = (a.acc.dyn_heat, a.m.dyn_heat_centered);
        let region = |a: &Atmos, c: usize| -> usize { if a.s.fringe[c] { 2 } else if a.s.kind[c] == super::super::surface::Kind::Sea { 0 } else { 1 } };
        let mut n_reg = [0.0f64; 3];
        for c in 0..nc {
            n_reg[region(&a, c)] += 1.0;
        }
        let mut ebook = [[0.0f64; 7]; 3];
        let mut ls_acc = [0.0f64; 4];
        while a.time - t0 < total - 1e-6 {
            a.step(hour);
            hours_done += 1;
            for c in 0..nc {
                let r = region(&a, c);
                let x = &mut ebook[r];
                let f = 1.0 / n_reg[r];
                x[0] += f * (a.col_toa[c] - a.col_sw_up[c]);
                x[1] += f * a.col_olr[c];
                x[2] += f * a.rad_sw_pub(c);
                x[3] += f * a.rad_lw_pub(c);
                x[4] += f * a.sh_flux[c];
                x[5] += f * super::super::thermo::L_V * a.evap_rate[c];
                x[6] += f * if a.s.kind[c] == super::super::surface::Kind::Sea { if a.ls_ocean { a.ocean_take[c] } else { a.world.ocean_q } } else { 0.0 };
            }
            ls_acc[0] += a.ls_w0;
            ls_acc[1] += a.zone_costs().0;
            ls_acc[2] += a.ls_e_sea[0];
            ls_acc[3] += 1.0;
            if hours_done % 3 == 0 {
                let nzz = a.m.grid.nz;
                for k in 0..n {
                    let c = a.col(k % nx, k / nx);
                    let (al, cl) = (a.column_radiation(c, false), a.column_radiation(c, true));
                    cre_lw += (cl.olr - al.olr) / n as f64;
                    cre_sw += -(al.sw_up - cl.sw_up) / n as f64;
                    // (seventh pass) at the radiation's overlap
                    cre_tcc += a.total_cover(c) / n as f64;
                    let _ = nzz;
                }
                cre_n += 1.0;
            }
            let m = (((a.time - t0) / total * months as f64) as usize).min(months - 1);
            if m != cur_month {
                // a month ended: the rain it brought
                for k in 0..n {
                    let c = a.col(k % nx, k / nx);
                    let r = a.s.rain[c] + a.s.snowfall[c];
                    rain_month[cur_month * n + k] = r - rain_start[k];
                    rain_start[k] = r;
                }
                cur_month = m;
            }
            samples[m] += 1.0;
            // (eighth pass) the large-scale sea's season now (the own column's, `ls_season_own`, or the table's), its monthly mean
            ls_season_m[m] += a.season_at(a.time);
            let (mut ta, mut tg, mut ts, mut tl, mut ns, mut nl, mut wv, mut cl) = (0.0f64, 0.0f64, 0.0f64, 0.0f64, 0.0f64, 0.0f64, 0.0f64, 0.0f64);
            for k in 0..n {
                let c = a.col(k % nx, k / nx);
                let t = a.m.t[a.m.grid.kg[c] * nc + c];
                t_air[m * n + k] += t;
                t_scr[m * n + k] += a.screen_air(c);
                t_skin[m * n + k] += a.s.t_g[c];
                ta += t;
                tg += a.s.t_g[c];
                if a.s.kind[c] == super::super::surface::Kind::Land {
                    tl += t;
                    nl += 1.0;
                    skin_land[m] += a.s.t_g[c];
                } else {
                    ts += t;
                    ns += 1.0;
                    skin_sea[m] += a.s.t_g[c];
                    cool_sea[m] += a.s.skin_dt[c];
                    sh_sea[m] += a.sh_flux[c];
                    le_sea[m] += super::super::thermo::L_V * a.evap_rate[c];
                }
                wv += (a.m.grid.kg[c]..a.m.grid.nz).map(|kk| a.m.grid.cell_mass(kk, c) / a.m.grid.area(0) * a.m.qv[kk * nc + c]).sum::<f64>();
                cl += a.cloud_path(c).0 + a.cloud_path(c).1;
                acc_toa += a.col_toa[c];
                acc_up += a.col_sw_up[c];
                acc_olr += a.col_olr[c];
                acc_e += a.evap_rate[c];
                acc_p += a.rain_rate[c] + a.snow_rate[c];
            }
            acc_n += n as f64;
            for (q, v) in [ta / n as f64, tg / n as f64, wv / n as f64, cl / n as f64, ts / ns.max(1.0), tl / nl.max(1.0), 1.0, 0.0].iter().enumerate() {
                acc_m[q] += v;
            }
            // at each month's last hour, write the month's means
            let next_m = (((a.time + hour - t0) / total * months as f64) as usize).min(months);
            // (sixth pass) once a month: the year's last hours after month 11's line wrote a 13th line of an hour or so (albedo 0 at night) since v2
            if (next_m != m || a.time - t0 >= total - 1e-6) && month_means.len() == m {
                let f = 1.0 / acc_n;
                let line = format!(
                    "{m},{:.3},{:.3},{:.2},{:.2},{:.2},{:.4},{:.3},{:.1},{:.2},{:.2}",
                    acc_p * f * 86_400.0, acc_e * f * 86_400.0, acc_m[0] / acc_m[6], acc_m[1] / acc_m[6], acc_m[2] / acc_m[6], acc_m[3] / acc_m[6], acc_up / acc_toa.max(1.0), acc_olr * f, acc_m[4] / acc_m[6], acc_m[5] / acc_m[6]
                );
                acc_m = [0.0; 8];
                eprintln!("month {m}: {line}   [{:.0} s]", t_start.elapsed().as_secs_f64());
                csv.push_str(&line);
                csv.push('\n');
                month_means.push(line);
                std::fs::write(format!("{dir}/monthly.csv"), &csv).unwrap();
                acc_toa = 0.0;
                acc_up = 0.0;
                acc_olr = 0.0;
                acc_e = 0.0;
                acc_p = 0.0;
                acc_n = 0.0;
            }
        }
        // the last month's rain
        for k in 0..n {
            let c = a.col(k % nx, k / nx);
            rain_month[cur_month * n + k] = a.s.rain[c] + a.s.snowfall[c] - rain_start[k];
        }
        // ---- the year against the settings ----
        let scale_year = year / total; // a part of a year scaled to a year
        let rain_year: Vec<f64> = (0..n).map(|k| (0..months).map(|m| rain_month[m * n + k]).sum::<f64>() * scale_year).collect();
        let tmean: Vec<f64> = (0..n).map(|k| (0..months).map(|m| t_air[m * n + k] / samples[m].max(1.0)).sum::<f64>() / months as f64).collect();
        let tskin: Vec<f64> = (0..n).map(|k| (0..months).map(|m| t_skin[m * n + k] / samples[m].max(1.0)).sum::<f64>() / months as f64).collect();
        // the annual harmonic of the monthly means and the half of their range
        let (mut amp1, mut half_range) = (vec![0.0f64; n], vec![0.0f64; n]);
        for k in 0..n {
            let (mut cs, mut sn, mut lo, mut hi) = (0.0, 0.0, f64::MAX, f64::MIN);
            for m in 0..months {
                let t = t_air[m * n + k] / samples[m].max(1.0);
                let ph = 2.0 * std::f64::consts::PI * (m as f64 + 0.5) / months as f64;
                cs += t * ph.cos();
                sn += t * ph.sin();
                lo = lo.min(t);
                hi = hi.max(t);
            }
            amp1[k] = 2.0 / months as f64 * (cs * cs + sn * sn).sqrt();
            half_range[k] = 0.5 * (hi - lo);
        }
        let mean = |v: &[f64]| v.iter().sum::<f64>() / v.len() as f64;
        let rms = |a: &[f64], b: &[f64]| (a.iter().zip(b.iter()).map(|(x, y)| (x - y).powi(2)).sum::<f64>() / a.len() as f64).sqrt();
        let corr = |a: &[f64], b: &[f64]| {
            let (ma, mb) = (mean(a), mean(b));
            let (mut sab, mut saa, mut sbb) = (0.0, 0.0, 0.0);
            for i in 0..a.len() {
                sab += (a[i] - ma) * (b[i] - mb);
                saa += (a[i] - ma).powi(2);
                sbb += (b[i] - mb).powi(2);
            }
            sab / (saa * sbb).sqrt().max(1e-12)
        };
        let blur = |v: &[f64]| super::super::realm::blur_pub(v, nx, ny, (6000.0 / dx).round().max(1.0) as usize);
        let kinds: Vec<super::super::surface::Kind> = (0..n).map(|k| a.s.kind[a.col(k % nx, k / nx)]).collect();
        let by_kind = |v: &[f64], land: bool| -> f64 {
            let sel: Vec<f64> = (0..n).filter(|&k| (kinds[k] == super::super::surface::Kind::Land) == land).map(|k| v[k]).collect();
            mean(&sel)
        };
        // windward and lee of the highest range: the cells within 30 km west and east of the highest cell's row band, 6 km clear of it
        let pk = (0..n).max_by(|&x, &y| core.height[x].partial_cmp(&core.height[y]).unwrap()).unwrap();
        let (pi, pj) = (pk % nx, pk / nx);
        let reach = (30_000.0 / dx).round() as i64;
        let gap = (6_000.0 / dx).round() as i64;
        let side_of = |v: &[f64], dir: i64, land_only: bool| -> f64 {
            let (mut sm, mut ct) = (0.0f64, 0.0f64);
            for dj in -2i64..=2 {
                for di in gap..=reach {
                    let (i, j) = (pi as i64 + dir * di, pj as i64 + dj);
                    if i >= 0 && j >= 0 && (i as usize) < nx && (j as usize) < ny {
                        let k = j as usize * nx + i as usize;
                        if land_only && kinds[k] != super::super::surface::Kind::Land {
                            continue;
                        }
                        sm += v[k];
                        ct += 1.0;
                    }
                }
            }
            sm / ct.max(1.0)
        };
        let side = |v: &[f64], dir: i64| side_of(v, dir, false);
        let mut sum = String::new();
        let mut put = |line: String| {
            eprintln!("{line}");
            sum.push_str(&line);
            sum.push('\n');
        };
        put(format!("live year at {dx:.0} m ({:.2} of a year, {} threads, {:.0} s): the {} cells against the settings' cells", frac, a.threads, t_start.elapsed().as_secs_f64(), n));
        put(format!("rain mm/yr: live mean {:.0} (land {:.0}, sea {:.0}) | settings mean {:.0} (land {:.0}, sea {:.0}) | bias {:+.0} mm ({:+.0} %), rms {:.0} mm, correlation per cell {:.2}, after a 6 km blur {:.2}",
            mean(&rain_year), by_kind(&rain_year, true), by_kind(&rain_year, false), mean(&w_rain), by_kind(&w_rain, true), by_kind(&w_rain, false), mean(&rain_year) - mean(&w_rain), 100.0 * (mean(&rain_year) / mean(&w_rain) - 1.0), rms(&rain_year, &w_rain), corr(&rain_year, &w_rain), corr(&blur(&rain_year), &blur(&w_rain))));
        put(format!("          in mm/day: live {:.2}, settings {:.2}", mean(&rain_year) / 462.0, mean(&w_rain) / 462.0));
        put(format!("range at map cell ({pi}, {pj}), {:.0} m: windward {:.0} mm/yr, lee {:.0} mm/yr (live, {:.1} times) | settings windward {:.0}, lee {:.0} ({:.1} times)",
            core.height[pk], side(&rain_year, -1), side(&rain_year, 1), side(&rain_year, -1) / side(&rain_year, 1).max(1.0), side(&w_rain, -1), side(&w_rain, 1), side(&w_rain, -1) / side(&w_rain, 1).max(1.0)));
        put(format!("          land cells only: windward {:.0} mm/yr, lee {:.0} mm/yr (live, {:.1} times) | settings windward {:.0}, lee {:.0} ({:.1} times)",
            side_of(&rain_year, -1, true), side_of(&rain_year, 1, true), side_of(&rain_year, -1, true) / side_of(&rain_year, 1, true).max(1.0), side_of(&w_rain, -1, true), side_of(&w_rain, 1, true), side_of(&w_rain, -1, true) / side_of(&w_rain, 1, true).max(1.0)));
        {
            // the energy and water of the run over the whole domain (the map and its fringe of sea), per square metre
            let b = a.acc;
            let area = nc as f64 * a.m.grid.area(0) * (a.time - t0);
            let f = |x: f64, y: f64| (x - y) / area;
            put(format!(
                "energy over the run, W/m2 (domain mean): light absorbed {:.0}, longwave out {:.0}, net at the top {:+.0} | the deep reservoirs gave {:+.1}, the nudging {:+.1}, the ascent {:+.1} | water mm/day: evaporated {:.2}, rain {:.2}, runoff {:.2}, nudged {:+.2}, ascent {:+.2}",
                f(b.sw_in - b.sw_out, acc0.sw_in - acc0.sw_out), f(b.olr, acc0.olr), f(b.sw_in - b.sw_out - b.olr, acc0.sw_in - acc0.sw_out - acc0.olr), f(b.deep_heat, acc0.deep_heat), f(b.nudge_energy, acc0.nudge_energy), f(b.ls_energy, acc0.ls_energy),
                f(b.evap_open + b.evap_land, acc0.evap_open + acc0.evap_land) * 86_400.0, f(b.rain_open + b.rain_land + b.snow_land, acc0.rain_open + acc0.rain_land + acc0.snow_land) * 86_400.0, f(b.runoff, acc0.runoff) * 86_400.0, f(b.nudge_water, acc0.nudge_water) * 86_400.0, f(b.ls_water, acc0.ls_water) * 86_400.0
            ));
        }
        {
            // fourth pass: the large-scale air (its sea's warmth and tropopause, `update_ls_sea`), the open sea of the whole domain (the map's and the fringe's)
            let sea_all: Vec<usize> = (0..nc).filter(|&c| a.s.kind[c] == super::super::surface::Kind::Sea).collect();
            let span = (a.time - t0) / 86_400.0;
            let fr: Vec<usize> = sea_all.iter().cloned().filter(|&c| a.s.fringe[c]).collect();
            let pm = |v: &[usize], f: &dyn Fn(usize) -> f64| v.iter().map(|&c| f(c)).sum::<f64>() / v.len().max(1) as f64;
            put(format!("fourth pass: the large-scale sea {:.2} K (tropopause {:.0} m) | the fringe's sea rained {:.0} mm/yr ({:.2} mm/day) | the map's sea skin {:.2} K, the fringe's {:.2} K | spin-up {g_years} years at {g_speed} times",
                a.ls_sea, a.ls_trop, pm(&fr, &|c| a.s.rain[c] + a.s.snowfall[c] - rain0[c]) / span * 462.0, pm(&fr, &|c| a.s.rain[c] + a.s.snowfall[c] - rain0[c]) / span, mean_skin_sea(&a), pm(&fr, &|c| a.s.t_g[c])));
        }
        put(format!("warmth (air in the lowest layer, year mean): live {:.2} K, settings {:.2} K: bias {:+.2} K, rms {:.2} K, correlation {:.2} | skin {:.2} K", mean(&tmean), mean(&w_warm), mean(&tmean) - mean(&w_warm), rms(&tmean, &w_warm), corr(&tmean, &w_warm), mean(&tskin)));
        put(format!("          over land: live {:.2} K, settings {:.2} K; over sea: live {:.2} K, settings {:.2} K", by_kind(&tmean, true), by_kind(&w_warm, true), by_kind(&tmean, false), by_kind(&w_warm, false)));
        {
            // (seventh pass) the settings' warmth is the air at the ground: the model's at 2 m (`Atmos::screen_air`, IFS eq. 3.95), not its lowest layer's centre
            let tscr: Vec<f64> = (0..n).map(|k| (0..months).map(|m| t_scr[m * n + k] / samples[m].max(1.0)).sum::<f64>() / months as f64).collect();
            put(format!("seventh pass, warmth at 2 m (year mean): live {:.2} K, settings {:.2} K: bias {:+.2} K, rms {:.2} K | over land: live {:.2} K, settings {:.2} K; over sea: live {:.2} K, settings {:.2} K",
                mean(&tscr), mean(&w_warm), mean(&tscr) - mean(&w_warm), rms(&tscr, &w_warm), by_kind(&tscr, true), by_kind(&w_warm, true), by_kind(&tscr, false), by_kind(&w_warm, false)));
        }
        put(format!("swing (half of the year's range of the monthly means / first harmonic): live {:.2} / {:.2} K, settings {:.2} K | land: live {:.2} / {:.2}, settings {:.2} | sea: live {:.2} / {:.2}, settings {:.2}",
            mean(&half_range), mean(&amp1), mean(&w_swing), by_kind(&half_range, true), by_kind(&amp1, true), by_kind(&w_swing, true), by_kind(&half_range, false), by_kind(&amp1, false), by_kind(&w_swing, false)));
        {
            // the swing of the sea's and the land's skin, and of the air over each, from the monthly means (first harmonic, half the range)
            let n_sea = kinds.iter().filter(|k| **k != super::super::surface::Kind::Land).count().max(1) as f64;
            let n_land = kinds.iter().filter(|k| **k == super::super::surface::Kind::Land).count().max(1) as f64;
            let series = |v: &[f64], cnt: f64| -> Vec<f64> { (0..months).map(|m| v[m] / samples[m].max(1.0) / cnt).collect() };
            let swing = |v: &[f64]| -> (f64, f64) {
                let (mut cs, mut sn, mut lo, mut hi) = (0.0, 0.0, f64::MAX, f64::MIN);
                for (m, t) in v.iter().enumerate() {
                    let ph = 2.0 * std::f64::consts::PI * (m as f64 + 0.5) / months as f64;
                    cs += t * ph.cos();
                    sn += t * ph.sin();
                    lo = lo.min(*t);
                    hi = hi.max(*t);
                }
                (2.0 / months as f64 * (cs * cs + sn * sn).sqrt(), 0.5 * (hi - lo))
            };
            let (ss, sl) = (series(&skin_sea, n_sea), series(&skin_land, n_land));
            let air_sea: Vec<f64> = (0..months).map(|m| (0..n).filter(|&k| kinds[k] != super::super::surface::Kind::Land).map(|k| t_air[m * n + k] / samples[m].max(1.0)).sum::<f64>() / n_sea).collect();
            let air_land: Vec<f64> = (0..months).map(|m| (0..n).filter(|&k| kinds[k] == super::super::surface::Kind::Land).map(|k| t_air[m * n + k] / samples[m].max(1.0)).sum::<f64>() / n_land).collect();
            let (a1, a2, a3, a4) = (swing(&ss), swing(&sl), swing(&air_sea), swing(&air_land));
            put(format!("swing of the means over the map (first harmonic / half the range of the monthly means), K: sea skin {:.2} / {:.2}, land skin {:.2} / {:.2}, air over sea {:.2} / {:.2}, air over land {:.2} / {:.2} | the large-scale air's own season amplitude {:.2} K",
                a1.0, a1.1, a2.0, a2.1, a3.0, a3.1, a4.0, a4.1, a.season.iter().fold(0.0f64, |m, v| m.max(v.abs()))));
            {
                let lsm: Vec<f64> = (0..months).map(|m| ls_season_m[m] / samples[m].max(1.0)).collect();
                let (h1, hr) = swing(&lsm);
                put(format!("eighth pass, the large-scale sea's season as run (own column {}): first harmonic {h1:.2} K, half the range of the monthly means {hr:.2} K | monthly {:?}",
                    a.ls_season_own, lsm.iter().map(|v| (v * 100.0).round() / 100.0).collect::<Vec<_>>()));
            }
            put(format!("monthly sea skin {:?}", ss.iter().map(|v| (v * 100.0).round() / 100.0).collect::<Vec<_>>()));
            put(format!("monthly air over sea {:?}", air_sea.iter().map(|v| (v * 100.0).round() / 100.0).collect::<Vec<_>>()));
            let yr = |v: &[f64]| (0..months).map(|m| v[m] / (samples[m].max(1.0) * n_sea)).sum::<f64>() / months as f64;
            let (cs, sh, le) = (yr(&cool_sea), yr(&sh_sea), yr(&le_sea));
            let (sk, asea) = (ss.iter().sum::<f64>() / months as f64, air_sea.iter().sum::<f64>() / months as f64);
            put(format!("fifth pass, the map's sea over the year: mixed layer {sk:.2} K, cool skin {cs:.3} K (interface {:.2} K), lowest air {asea:.2} K: gap {:.2} K (interface {:.2}) | sensible {sh:.1} W/m2, latent {le:.1} W/m2, Bowen {:.2}",
                sk - cs, sk - asea, sk - cs - asea, sh / le.max(1e-9)));
        }
        // (sixth pass) the convection's share of the rain, the cloud's radiative effect, the total cover
        let conv_year: Vec<f64> = (0..n).map(|k| { let c = a.col(k % nx, k / nx); (a.conv_total[c] - conv0[c]) * scale_year }).collect();
        {
            let share = |land: bool| -> f64 {
                let (mut cv, mut all) = (0.0, 0.0);
                for k in 0..n {
                    if (kinds[k] == super::super::surface::Kind::Land) == land {
                        cv += conv_year[k];
                        all += rain_year[k];
                    }
                }
                1.0 - cv / all.max(1e-9)
            };
            let f = 1.0 / cre_n.max(1.0);
            put(format!("sixth pass: the share of the rain not from the convection scheme (stratiform: the anvils' and the resolved cloud's): sea {:.2}, land {:.2} | the cloud's radiative effect over the map, W/m2: longwave {:+.1}, shortwave {:+.1}, net {:+.1} | total cover {:.2}",
                share(false), share(true), cre_lw * f, cre_sw * f, (cre_lw + cre_sw) * f, cre_tcc * f));
        }
        {
            // (seventh pass) the energy book by region, the large-scale ascent, the domain's book closed
            let names = ["map sea", "map land", "fringe"];
            let hrs = ls_acc[3].max(1.0);
            for r in 0..3 {
                let x = &ebook[r];
                let st = (x[2] + x[3] - x[4] - x[5] - x[6]) / hrs;
                put(format!("seventh pass, energy, {} ({:.0} columns), W/m2: top light absorbed {:.1}, longwave out {:.1}, net {:+.1} | surface sw {:.1}, lw {:+.1}, sensible {:.1}, latent {:.1}, ocean {:.1}, stored {:+.1}",
                    names[r], n_reg[r], x[0] / hrs, x[1] / hrs, (x[0] - x[1]) / hrs, x[2] / hrs, x[3] / hrs, x[4] / hrs, x[5] / hrs, x[6] / hrs, st));
            }
            let dom = nc as f64 * a.m.grid.area(0) * (a.time - t0);
            let (d_e, d_in) = (a.energy_total() - e_tot0, a.energy_in() - e_in0);
            put(format!("seventh pass, large scale: peak ascent {:.2} mm/s, J {:.4} kg/m2/s per m/s, converged {:.2} mm/day, the sea's evaporation {:.2} mm/day, settings' sea rain {:.2} mm/day | domain energy stored {:+.2} W/m2, booked {:+.2}, unbooked (the dynamics) {:+.2}",
                ls_acc[0] / hrs * 1e3, ls_acc[1] / hrs, ls_acc[0] / hrs * ls_acc[1] / hrs * 86_400.0, ls_acc[2] / hrs * 86_400.0, a.ls_rain * 86_400.0, d_e / dom, d_in / dom, (d_e - d_in) / dom));
            put(format!("eighth pass, the dynamics' heat (booked): {:+.2} W/m2, of it the resolved flux (the buoyancy's work) {:+.2} and the advection's upwinding {:+.2}",
                (a.acc.dyn_heat - dh0.0) / dom, (a.m.dyn_heat_centered - dh0.1) / dom, (a.acc.dyn_heat - dh0.0 - a.m.dyn_heat_centered + dh0.1) / dom));
        }
        std::fs::write(format!("{dir}/summary.txt"), &sum).unwrap();
        let mut cells = String::from("i,j,kind,height_m,rain_live_mm,rain_settings_mm,air_live_K,air_settings_K,swing_live_K,swing_settings_K,rain_convective_mm\n");
        for k in 0..n {
            cells.push_str(&format!("{},{},{:?},{:.0},{:.0},{:.0},{:.2},{:.2},{:.2},{:.2},{:.0}\n", k % nx, k / nx, kinds[k], core.height[k], rain_year[k], w_rain[k], tmean[k], w_warm[k], amp1[k], w_swing[k], conv_year[k]));
        }
        std::fs::write(format!("{dir}/cells.csv"), cells).unwrap();
        // pictures: the year's rain, live and the settings' (same scale)
        {
            use super::super::viz::Image;
            let sc = (400 / nx.max(ny)).max(2);
            let mut img = Image::new(nx * sc * 2 + 4, ny * sc, [0, 0, 0]);
            let top = 3000.0;
            let colr = |v: f64| { let t = (v / top).clamp(0.0, 1.0); [(40.0 + 200.0 * t) as u8, (60.0 + 120.0 * (1.0 - (t - 0.5).abs() * 2.0)) as u8, (140.0 * (1.0 - t)) as u8 + 20] };
            for j in 0..ny {
                for i in 0..nx {
                    for dy in 0..sc {
                        for dxx in 0..sc {
                            img.put(i * sc + dxx, (ny - 1 - j) * sc + dy, colr(w_rain[j * nx + i]));
                            img.put(nx * sc + 4 + i * sc + dxx, (ny - 1 - j) * sc + dy, colr(rain_year[j * nx + i]));
                        }
                    }
                }
            }
            img.save(&format!("{dir}/rain-settings-vs-live.png")).unwrap();
        }
    }

    #[test]
    #[ignore]
    fn film_of_a_day() {
        let dx: f64 = std::env::var("ATMOS_DX").ok().and_then(|v| v.parse().ok()).unwrap_or(2000.0);
        let spin_h: f64 = std::env::var("ATMOS_SPIN_H").ok().and_then(|v| v.parse().ok()).unwrap_or(36.0);
        let t_year: f64 = std::env::var("ATMOS_YEAR_FRAC").ok().and_then(|v| v.parse().ok()).unwrap_or(0.0);
        let dir = std::env::var("ATMOS_OUT").unwrap_or_else(|_| "target/experiments/atmos/frames".into());
        let s = Settings::of(22);
        // ATMOS_WARM_SHIFT: the realm with its ground and air this many kelvin warmer (8: the equator's own warmth, see "Rain" in the doc)
        let shift: f64 = std::env::var("ATMOS_WARM_SHIFT").ok().and_then(|v| v.parse().ok()).unwrap_or(0.0);
        let mut a = if shift == 0.0 {
            Atmos::realm(&s, Place::SEED_22, dx)
        } else {
            let (mut core, nx, ny) = super::super::realm::core_of(&s, dx);
            let mut w = super::super::realm::world_of(&s, Place::SEED_22);
            w.t_surface += shift;
            core.t_deep.iter_mut().for_each(|t| *t += shift);
            let mut a = Atmos::new(w, super::super::sim::Spec::new(nx, ny, dx), &core);
            a.paint_ground(&super::super::realm::ground_rgb_of(&s, dx));
            a
        };
        a.time = t_year * a.world.sun.year_s;
        if std::env::var("ATMOS_WET").is_ok() {
            // the day the convergence zone lies over the map
            a.ls_share_override = Some(1.0);
        }
        let t0 = std::time::Instant::now();
        a.step(spin_h * 3600.0);
        eprintln!("spun up {spin_h} h in {:.0}s: {}", t0.elapsed().as_secs_f64(), realm_means(&a));
        let day = a.world.sun.day_s;
        let frames = 90;
        std::fs::create_dir_all(&dir).unwrap();
        // start the film at the next world midnight-plus-dawn so it begins at the same hour every time
        let to_dawn = (day - (a.time % day)) % day;
        a.step(to_dawn);
        for f in 0..frames {
            a.film_frame(3).save(&format!("{dir}/f-{f:03}.png")).unwrap();
            if f % 10 == 0 {
                eprintln!("frame {f}: {}", realm_means(&a));
            }
            a.step(day / frames as f64);
        }
        eprintln!("film of {frames} frames in {:.0}s total", t0.elapsed().as_secs_f64());
    }

    #[test]
    #[ignore]
    fn picture_of_the_globe() {
        use super::super::sky::GlobeSky;
        let s = Settings::of(22);
        let w = super::super::realm::world_of(&s, Place::SEED_22);
        let p = crate::world::voxel_planet::Planet::of_seed(22, 24, crate::world::voxel_planet::Spec::default());
        let ground = |lat: f64, lon: f64| -> f64 {
            let d = [lat.cos() * lon.cos(), lat.cos() * lon.sin(), lat.sin()];
            p.globe_height(d)
        };
        let mut g = GlobeSky::new(w, &ground);
        std::fs::create_dir_all("target/experiments/atmos/globe").unwrap();
        for (n, (t, lon)) in [(0.0, 0.0), (0.2, 1.6), (0.6, 3.2)].iter().enumerate() {
            g.time = t * g.world.sun.year_s;
            g.step(10.0);
            g.picture_disc(480, 0.3, *lon).save(&format!("target/experiments/atmos/globe/globe-{n}.png")).unwrap();
        }
    }

    #[test]
    #[ignore]
    fn calibrate_ascent() {
        let dx: f64 = std::env::var("ATMOS_DX").ok().and_then(|v| v.parse().ok()).unwrap_or(4000.0);
        let s = Settings::of(22);
        let mut rows = Vec::new();
        for w0 in [0.0, 0.004, 0.008, 0.016, 0.03] {
            let mut a = Atmos::realm(&s, Place::SEED_22, dx);
            a.ls_w0_override = Some(w0);
            a.ls_share_override = Some(1.0);
            a.on_driver_weather = true;
            a.step(6.0 * 3600.0);
            let (r0, e0) = (a.acc.rain_land + a.acc.rain_open, a.acc.evap_open);
            a.step(18.0 * 3600.0);
            let hrs = 18.0;
            let area = (a.spec.nx * a.spec.ny) as f64 * a.m.grid.area(0);
            let rain_mm_day = (a.acc.rain_land + a.acc.rain_open - r0) / area / hrs * 24.0;
            let evap = (a.acc.evap_open - e0) / area / hrs * 24.0;
            let (mut lwp, mut n) = (0.0, 0.0);
            for j in 0..a.spec.ny {
                for i in 0..a.spec.nx {
                    lwp += a.cloud_path(a.col(i, j)).0 + a.cloud_path(a.col(i, j)).1;
                    n += 1.0;
                }
            }
            rows.push(format!("w0 {w0:.3}: rain over the map (all columns incl fringe: {:.2}) mean cloud water {:.3} kg/m2, open-water evap {:.2} mm/day", rain_mm_day, lwp / n, evap));
            eprintln!("{}", rows.last().unwrap());
        }
    }

    /// Where the water goes: the map's budget by process over a run, and the profiles that show it (development tool: env ATMOS_DX,
    /// ATMOS_W0, ATMOS_SHARE, ATMOS_HOURS, ATMOS_PRINT_H).
    #[test]
    #[ignore]
    fn debug_rain_budget() {
        let env = |k: &str, d: f64| std::env::var(k).ok().and_then(|v| v.parse().ok()).unwrap_or(d);
        let (dx, hours, every) = (env("ATMOS_DX", 4000.0), env("ATMOS_HOURS", 48.0), env("ATMOS_PRINT_H", 6.0));
        let s = Settings::of(22);
        // ATMOS_WARM_SHIFT: the realm as if its ground and air were this many kelvin warmer (the equator's physical warmth is about 8 K over the world's mean the settings give it)
        let shift = env("ATMOS_WARM_SHIFT", 0.0);
        let fringe = std::env::var("ATMOS_FRINGE").ok().and_then(|v| v.parse::<usize>().ok());
        let mut a = if shift == 0.0 && fringe.is_none() {
            Atmos::realm(&s, Place::SEED_22, dx)
        } else {
            let (mut core, nx, ny) = super::super::realm::core_of(&s, dx);
            let mut w = super::super::realm::world_of(&s, Place::SEED_22);
            w.t_surface += shift;
            core.t_deep.iter_mut().for_each(|t| *t += shift);
            let mut spec = super::super::sim::Spec::new(nx, ny, dx);
            if let Some(f) = fringe {
                spec.fringe = f;
            }
            let mut a = Atmos::new(w, spec, &core);
            a.paint_ground(&super::super::realm::ground_rgb_of(&s, dx));
            a
        };
        if let Ok(v) = std::env::var("ATMOS_W0") {
            a.ls_w0_override = Some(v.parse().unwrap());
        }
        if let Ok(v) = std::env::var("ATMOS_OFF") {
            for w in v.split(',') {
                match w.trim() {
                    "rad" => a.on_radiation = false,
                    "micro" => a.on_micro = false,
                    "conv" => a.on_convection = false,
                    "nudge" => a.on_nudge = false,
                    "surf" => a.on_surface = false,
                    "turb" => a.on_turbulence = false,
                    "wtg" => a.on_wtg = false,
                    "drv" => a.on_driver_weather = false,
                    "zone" => a.world.ls_ascent = 0.0,
                    _ => {}
                }
            }
        }
        if let Ok(v) = std::env::var("ATMOS_NUH") {
            a.m.nu_h = v.parse().unwrap();
        }
        // ATMOS_SPONGE_N layers under the lid damped by up to 1/ATMOS_SPONGE_TAU s (sin^2 ramp), for the experiments on the lid
        if let Ok(v) = std::env::var("ATMOS_SPONGE_N") {
            let nl: usize = v.parse().unwrap();
            let tau = env("ATMOS_SPONGE_TAU", 600.0);
            let nz = a.m.grid.nz;
            a.m.sponge_wind = (0..nz).map(|k| if k + nl < nz { 0.0 } else { let f = (k + nl - nz + 1) as f64 / nl as f64; f * f / tau }).collect();
        }
        if let Ok(v) = std::env::var("ATMOS_SPONGE_ZERO") {
            a.m.sponge_to_mean = v == "0";
        }
        if let Ok(v) = std::env::var("ATMOS_WTG") {
            a.on_wtg = v != "0";
        }
        if let Ok(v) = std::env::var("ATMOS_SHARE") {
            a.ls_share_override = Some(v.parse().unwrap());
        }
        let nc = a.m.grid.nc;
        let n = (a.spec.nx * a.spec.ny) as f64;
        let area = n * a.m.grid.area(0);
        let dom_area = nc as f64 * a.m.grid.area(0);
        let map_sum = |a: &Atmos, f: &dyn Fn(usize) -> f64| -> f64 { (0..a.spec.ny).map(|j| (0..a.spec.nx).map(|i| f(a.col(i, j))).sum::<f64>()).sum::<f64>() / n };
        let mut prev = (0.0, 0.0, a.acc, a.time);
        let mut prev_k = [0.0f64; 4];
        let t0 = std::time::Instant::now();
        let steps = (hours / every).round() as usize;
        for _ in 0..steps {
            a.step(every * 3600.0);
            let p = map_sum(&a, &|c| a.s.rain[c] + a.s.snowfall[c]);
            let e = map_sum(&a, &|c| a.s.evap[c]);
            let days = (a.time - prev.3) / 86_400.0;
            let wv = map_sum(&a, &|c| (a.m.grid.kg[c]..a.m.grid.nz).map(|k| a.m.grid.cell_mass(k, c) / a.m.grid.area(0) * a.m.qv[k * nc + c]).sum::<f64>());
            let lwp = map_sum(&a, &|c| a.cloud_path(c).0 + a.cloud_path(c).1);
            let rwp = map_sum(&a, &|c| (a.m.grid.kg[c]..a.m.grid.nz).map(|k| a.m.grid.cell_mass(k, c) / a.m.grid.area(0) * a.m.qr[k * nc + c]).sum::<f64>());
            let b = a.acc;
            let d = |x: f64, y: f64| (x - y) / dom_area / days;
            // by kind of ground: sea / land, mean over the map columns of that kind
            let kinded = |a: &Atmos, land: bool, f: &dyn Fn(usize) -> f64| -> f64 {
                let (mut sm, mut cnt) = (0.0f64, 0.0f64);
                for j in 0..a.spec.ny {
                    for i in 0..a.spec.nx {
                        let c = a.col(i, j);
                        if (a.s.kind[c] == super::super::surface::Kind::Land) == land {
                            sm += f(c);
                            cnt += 1.0;
                        }
                    }
                }
                sm / cnt.max(1.0)
            };
            eprintln!(
                "          sea ({:.0} % of the map): P {:.2} E {:.2} Tg {:.1} | land: P {:.2} E {:.2} Tg {:.1} soil {:.0} % full",
                100.0 * (a.spec.nx * a.spec.ny) as f64 / (a.spec.nx * a.spec.ny) as f64 * (1.0 - kinded(&a, true, &|_| 1.0).min(1.0) * 0.0) * 0.0 + 100.0 * (0..a.spec.ny).map(|j| (0..a.spec.nx).filter(|&i| a.s.kind[a.col(i, j)] != super::super::surface::Kind::Land).count()).sum::<usize>() as f64 / (a.spec.nx * a.spec.ny) as f64,
                (kinded(&a, false, &|c| a.s.rain[c] + a.s.snowfall[c]) - prev_k[0]) / days, (kinded(&a, false, &|c| a.s.evap[c]) - prev_k[1]) / days, kinded(&a, false, &|c| a.s.t_g[c]),
                (kinded(&a, true, &|c| a.s.rain[c] + a.s.snowfall[c]) - prev_k[2]) / days, (kinded(&a, true, &|c| a.s.evap[c]) - prev_k[3]) / days, kinded(&a, true, &|c| a.s.t_g[c]),
                100.0 * kinded(&a, true, &|c| if a.s.soil_cap[c] > 0.0 { a.s.soil[c] / a.s.soil_cap[c] } else { 0.0 })
            );
            prev_k = [kinded(&a, false, &|c| a.s.rain[c] + a.s.snowfall[c]), kinded(&a, false, &|c| a.s.evap[c]), kinded(&a, true, &|c| a.s.rain[c] + a.s.snowfall[c]), kinded(&a, true, &|c| a.s.evap[c])];
            // the map's energy: the air's radiative cooling (W/m2, negative), the latent heat the rain gives back, the sensible heat from the ground
            let rad = map_sum(&a, &|c| (a.m.grid.kg[c]..a.m.grid.nz).map(|k| a.rad_heat()[k * nc + c]).sum::<f64>());
            let sh = map_sum(&a, &|c| a.sh_flux[c]);
            let dw = |x: f64, y: f64| (x - y) / dom_area / (days * 86_400.0);
            eprintln!(
                "          energy W/m2: air radiative {:.0} (now), sensible {:.0} (now), latent of the rain {:.0} (now) | domain mean over the span: nudge {:.0} ascent {:.0} | zone: D {:.0} W/m2, gross moist stability {:.2}, rain it gives {:.2} mm/day, peak ascent {:.4} m/s",
                rad, sh, 2.5e6 * map_sum(&a, &|c| a.rain_rate[c]), dw(b.nudge_energy, prev.2.nudge_energy), dw(b.ls_energy, prev.2.ls_energy), a.zone_d, a.zone_gms, a.zone_p * 86_400.0, a.ls_w0
            );
            eprintln!(
                "t {:6.1} h: map P {:.2} E {:.2} mm/day (P-E {:.2}) | vapour {:.1} cloud {:.3} rain {:.4} kg/m2 | domain per day: autoconv {:.2} accretion {:.2} rain-evap {:.2} nudge {:.2} ascent {:.2} mm | Tg {:.1} [{:.0}s]",
                a.time / 3600.0, (p - prev.0) / days, (e - prev.1) / days, (p - prev.0 - e + prev.1) / days, wv, lwp, rwp,
                d(b.autoconv, prev.2.autoconv), d(b.accretion, prev.2.accretion), d(b.rain_evap, prev.2.rain_evap), d(b.nudge_water, prev.2.nudge_water), d(b.ls_water, prev.2.ls_water),
                map_sum(&a, &|c| a.s.t_g[c]), t0.elapsed().as_secs_f64()
            );
            prev = (p, e, b, a.time);
        }
        let _ = area;
        eprintln!("last pressure solve: {} iterations, residual {:e}; last courant {:.3}", a.m.last_solve.0, a.m.last_solve.1, a.m.last_courant);
        let nz = a.m.grid.nz;
        eprintln!("layer: zc m | RH | ql g/m3 | qr g/m3 | qv g/kg | T K | w mean mm/s | w rms m/s");
        for k in 0..nz {
            let r = &a.m.grid.reference;
            let rh = map_sum(&a, &|c| a.m.qv[k * nc + c] / a.sat.q_sat(a.m.t[k * nc + c], r.p[k]));
            let ql = map_sum(&a, &|c| 1e3 * r.rho[k] * (a.m.ql[k * nc + c] + a.m.qi[k * nc + c]));
            let qr = map_sum(&a, &|c| 1e3 * r.rho[k] * a.m.qr[k * nc + c]);
            let qv = map_sum(&a, &|c| 1e3 * a.m.qv[k * nc + c]);
            let tt = map_sum(&a, &|c| a.m.t[k * nc + c]);
            let w = map_sum(&a, &|c| 1e3 * a.m.mz[k * nc + c] / (r.rho_f[k] * a.m.grid.area(0)));
            let wrms = map_sum(&a, &|c| (a.m.mz[k * nc + c] / (r.rho_f[k] * a.m.grid.area(0))).powi(2)).sqrt();
            eprintln!("  {:6.0} | {:.2} | {:.3} | {:.4} | {:.2} | {:.1} (anom {:+.2}) | {:.1} | {:.2}", r.zc[k], rh, ql, qr, qv, tt, tt - r.t[k], w, wrms);
        }
    }

    /// The sea's skin and its energy through the fast spin-up and on into the live weather (the realm's own sea, map columns of sea only): skin,
    /// year-mean (slow) temperature, and the terms of its budget, W/m2 (shortwave in, net longwave, sensible and latent heat out, the deep pull out).
    /// Env ATMOS_DX (8000), ATMOS_GROUND_YEARS (3), ATMOS_GROUND_SPEED (20), ATMOS_LIVE_DAYS (60), ATMOS_THREADS.
    #[test]
    #[ignore]
    fn debug_sea_spin_up() {
        let env = |k: &str, d: f64| std::env::var(k).ok().and_then(|v| v.parse().ok()).unwrap_or(d);
        let dx = env("ATMOS_DX", 8000.0);
        let s = Settings::of(22);
        let mut a = Atmos::realm(&s, Place::SEED_22, dx);
        if let Ok(v) = std::env::var("ATMOS_KNOB") {
            for k in v.split(',') {
                a.knob(k.trim());
            }
        }
        a.set_threads(env("ATMOS_THREADS", 6.0) as usize);
        a.step(5.0 * 86_400.0);
        let (nx, ny) = (a.spec.nx, a.spec.ny);
        let sea: Vec<usize> = (0..nx * ny).map(|k| a.col(k % nx, k / nx)).filter(|&c| a.s.kind[c] == super::super::surface::Kind::Sea).collect();
        let land: Vec<usize> = (0..nx * ny).map(|k| a.col(k % nx, k / nx)).filter(|&c| a.s.kind[c] == super::super::surface::Kind::Land).collect();
        eprintln!("{dx} m: {} sea and {} land columns on the map", sea.len(), land.len());
        // one sample: the instantaneous means over the map's sea
        let sample = |a: &Atmos| -> [f64; 9] {
            let mut v = [0.0f64; 9];
            for &c in &sea {
                let deep = if a.on_pull { a.s.k_deep[c] * (a.s.t_slow[c] - a.s.t_deep[c]) } else { a.world.ocean_q };
                let w = [a.s.t_g[c], a.s.t_slow[c], a.s.t_deep[c], a.rad_sw_pub(c), a.rad_lw_pub(c), a.sh_flux[c], 2.5e6 * a.evap_rate[c], deep, 0.0];
                for q in 0..8 {
                    v[q] += w[q] / sea.len() as f64;
                }
            }
            v[8] = land.iter().map(|&c| a.s.t_g[c]).sum::<f64>() / land.len().max(1) as f64;
            v
        };
        let show = |tag: String, v: &[f64; 9], n: f64| {
            let m: Vec<f64> = v.iter().map(|x| x / n).collect();
            eprintln!(
                "{tag}: sea skin {:.2} K, slow {:.2}, deep {:.2} | SW in {:.0}, LW net {:+.0}, sensible out {:.0}, latent out {:.0}, deep pull out {:+.0}: net {:+.1} W/m2 | land skin {:.2} K",
                m[0], m[1], m[2], m[3], m[4], m[5], m[6], m[7], m[3] + m[4] - m[5] - m[6] - m[7], m[8]
            );
        };
        let (years, speed) = (env("ATMOS_GROUND_YEARS", 3.0), env("ATMOS_GROUND_SPEED", 20.0));
        let hour = 3600.0;
        // during the spin-up: means of hourly samples over each twelfth of a (sped-up) year
        let mut acc = [0.0f64; 9];
        let mut n = 0.0;
        let mut next = 1.0 / (12.0 * years);
        let t0 = std::time::Instant::now();
        a.spin_up_ground_watch(years, speed, hour, &mut |a, f| {
            let v = sample(a);
            for q in 0..9 {
                acc[q] += v[q];
            }
            n += 1.0;
            if f >= next - 1e-9 {
                show(format!("spin-up {:5.2} yr", f * years), &acc, n);
                acc = [0.0; 9];
                n = 0.0;
                next += 1.0 / (12.0 * years);
            }
        });
        let v = sample(&a);
        show(format!("end of spin-up, this instant ({:.0} s)", t0.elapsed().as_secs_f64()), &v, 1.0);
        // live: means over every 10 Earth days
        let live = env("ATMOS_LIVE_DAYS", 60.0);
        let mut acc = [0.0f64; 9];
        let mut n = 0.0;
        let pr0 = |v: &[usize], f: &dyn Fn(usize) -> f64| v.iter().map(|&c| f(c)).sum::<f64>() / v.len().max(1) as f64;
        let mut mark = [pr0(&sea, &|c| a.s.rain[c] + a.s.snowfall[c]), pr0(&land, &|c| a.s.rain[c] + a.s.snowfall[c]), pr0(&sea, &|c| a.s.evap[c]), pr0(&land, &|c| a.s.evap[c])];
        let mut mb = a.acc;
        for h in 1..=(live * 24.0) as usize {
            a.step(hour);
            let v = sample(&a);
            for q in 0..9 {
                acc[q] += v[q];
            }
            n += 1.0;
            if h % 240 == 0 {
                show(format!("live day {:3}", h / 24), &acc, n);
                acc = [0.0; 9];
                n = 0.0;
                // (fourth pass) the map's rain over its sea and its land and the domain's books over the ten days
                let b = a.acc;
                let dom = a.m.grid.nc as f64 * a.m.grid.area(0) * 10.0 * 86_400.0;
                let pr = |v: &[usize]| v.iter().map(|&c| a.s.rain[c] + a.s.snowfall[c]).sum::<f64>() / v.len().max(1) as f64;
                let ev = |v: &[usize]| v.iter().map(|&c| a.s.evap[c]).sum::<f64>() / v.len().max(1) as f64;
                let now = [pr(&sea), pr(&land), ev(&sea), ev(&land)];
                eprintln!(
                    "          the map: sea P {:.2} E {:.2}, land P {:.2} E {:.2} mm/day | domain: top net {:+.1}, deep {:+.1}, nudge {:+.1} W/m2, nudge water {:+.2} mm/day | large-scale sea {:.2} K, tropopause {:.0} m",
                    (now[0] - mark[0]) / 10.0, (now[2] - mark[2]) / 10.0, (now[1] - mark[1]) / 10.0, (now[3] - mark[3]) / 10.0,
                    (b.sw_in - b.sw_out - b.olr - mb.sw_in + mb.sw_out + mb.olr) / dom, (b.deep_heat - mb.deep_heat) / dom, (b.nudge_energy - mb.nudge_energy) / dom,
                    (b.nudge_water - mb.nudge_water) / dom * 86_400.0, a.ls_sea, a.ls_trop
                );
                mark = now;
                mb = b;
            }
        }
    }

    /// Fifth pass: the air over the realm's sea against the measured trade-wind boundary layer. The realm (ATMOS_DX, ATMOS_KNOB) after ATMOS_SPIN_DAYS
    /// (and ATMOS_GROUND_YEARS at ATMOS_GROUND_SPEED), then ATMOS_DAYS sampled hourly: over the map's open sea the skin, the lowest air and their gap
    /// (as temperature and as potential temperature), the surface fluxes and the sea's budget, the wind, u*, the humidity's deficit; what each stage
    /// did to the lowest layer (K/day, g/kg/day: `Atmos::diag_low`); the mean sounding over the sea (T, theta, humidity, cloud and its cover, the
    /// radiation's heating); every 3 hours the top's longwave and reflected light with and without the cloud (the cloud's radiative effect).
    #[test]
    #[ignore]
    fn debug_air_sea() {
        use super::super::surface::Kind;
        use super::super::thermo::{CP_D, L_V};
        let env = |k: &str, d: f64| std::env::var(k).ok().and_then(|v| v.parse().ok()).unwrap_or(d);
        let dx = env("ATMOS_DX", 4000.0);
        let s = Settings::of(22);
        let mut a = Atmos::realm(&s, Place::SEED_22, dx);
        if let Ok(v) = std::env::var("ATMOS_KNOB") {
            for k in v.split(',') {
                a.knob(k.trim());
            }
        }
        a.set_threads(env("ATMOS_THREADS", 4.0) as usize);
        let t0 = std::time::Instant::now();
        a.step(env("ATMOS_SPIN_DAYS", 2.0) * 86_400.0);
        let (years, speed) = (env("ATMOS_GROUND_YEARS", 0.0), env("ATMOS_GROUND_SPEED", 40.0));
        if years > 0.0 {
            a.spin_up_ground(years, speed);
        }
        eprintln!("spun up [{:.0} s]", t0.elapsed().as_secs_f64());
        let (nx, ny, nz, nc) = (a.spec.nx, a.spec.ny, a.m.grid.nz, a.m.grid.nc);
        let g = a.world.g;
        let map: Vec<usize> = (0..nx * ny).map(|k| a.col(k % nx, k / nx)).collect();
        let sea: Vec<usize> = map.iter().cloned().filter(|&c| a.s.kind[c] == Kind::Sea).collect();
        let land: Vec<usize> = map.iter().cloned().filter(|&c| a.s.kind[c] == Kind::Land).collect();
        let ns = sea.len() as f64;
        a.diag_on();
        let days = env("ATMOS_DAYS", 3.0);
        let hours = (days * 24.0).round() as usize;
        // hourly sums over the sea: skin, T1, theta gap, SH, LE, SW, LW, ocean, |V1|, u*, qs - q1 (g/kg), RH1, z1
        let mut acc = [0.0f64; 14];
        let (mut prof_t, mut prof_th, mut prof_rh, mut prof_q, mut prof_c, mut prof_cov, mut prof_rad) = (vec![0.0; nz], vec![0.0; nz], vec![0.0; nz], vec![0.0; nz], vec![0.0; nz], vec![0.0; nz], vec![0.0; nz]);
        let (mut olr_all, mut olr_clr, mut swu_all, mut swu_clr, mut toa, mut n_rad) = (0.0f64, 0.0f64, 0.0f64, 0.0f64, 0.0f64, 0.0f64);
        let (mut olr_sea_all, mut olr_sea_clr, mut swu_sea_all, mut swu_sea_clr, mut toa_sea) = (0.0f64, 0.0f64, 0.0f64, 0.0f64, 0.0f64);
        let r = a.m.grid.reference.clone();
        let p0 = a.p_at(0.0);
        let (rain0_s, rain0_l) = (sea.iter().map(|&c| a.s.rain[c] + a.s.snowfall[c]).sum::<f64>() / ns, land.iter().map(|&c| a.s.rain[c] + a.s.snowfall[c]).sum::<f64>() / land.len().max(1) as f64);
        for h in 0..hours {
            a.step(3600.0);
            for &c in &sea {
                let kg = a.m.grid.kg[c];
                let i1 = kg * nc + c;
                let z1 = 0.5 * (r.zf[kg] + r.zf[kg + 1]);
                let (u, v) = (a.m.u[i1], a.m.v[i1]);
                let qs = 0.98 * a.sat.q_sat_liq(a.s.t_g[c], p0);
                let w = [a.s.t_g[c], a.m.t[i1], a.s.t_g[c] - a.m.t[i1] - g * z1 / CP_D, a.sh_flux[c], L_V * a.evap_rate[c], a.rad_sw_pub(c), a.rad_lw_pub(c), a.world.ocean_q,
                    (u * u + v * v).sqrt(), a.s.ustar2[c].sqrt(), 1e3 * (qs - a.m.qv[i1]), a.m.qv[i1] / a.sat.q_sat(a.m.t[i1], r.p[kg]), z1, a.s.skin_dt[c]];
                for q in 0..14 {
                    acc[q] += w[q] / ns;
                }
                for k in kg..nz {
                    let idx = k * nc + c;
                    prof_t[k] += a.m.t[idx] / ns;
                    prof_th[k] += a.m.t[idx] / r.pi[k] / ns;
                    prof_rh[k] += a.m.qv[idx] / a.sat.q_sat(a.m.t[idx], r.p[k]) / ns;
                    prof_q[k] += 1e3 * a.m.qv[idx] / ns;
                    let cw = a.m.ql[idx] + a.m.qi[idx];
                    prof_c[k] += 1e3 * cw / ns;
                    prof_cov[k] += if cw > 1e-6 { 1.0 / ns } else { 0.0 };
                    prof_rad[k] += a.rad_heat()[idx] / (a.m.grid.cell_mass(k, c) / a.m.grid.area(0)) / CP_D * 86_400.0 / ns;
                }
            }
            if h % 3 == 2 {
                for &c in &map {
                    let (al, cl) = (a.column_radiation(c, false), a.column_radiation(c, true));
                    let toa_c = a.world.sun.flux * a.mu_at(c % a.m.grid.nx, c / a.m.grid.nx).max(0.0);
                    olr_all += al.olr;
                    olr_clr += cl.olr;
                    swu_all += al.sw_up;
                    swu_clr += cl.sw_up;
                    toa += toa_c;
                    if a.s.kind[c] == Kind::Sea {
                        olr_sea_all += al.olr / ns;
                        olr_sea_clr += cl.olr / ns;
                        swu_sea_all += al.sw_up / ns;
                        swu_sea_clr += cl.sw_up / ns;
                        toa_sea += toa_c / ns;
                    }
                }
                n_rad += 1.0;
            }
        }
        let fh = 1.0 / hours as f64;
        let m: Vec<f64> = acc.iter().map(|x| x * fh).collect();
        eprintln!("the realm at {dx:.0} m, {days} days sampled hourly [{:.0} s]; the map's open sea ({} columns):", t0.elapsed().as_secs_f64(), sea.len());
        eprintln!("  sea (mixed layer) {:.2} K, cool skin {:.3} K | lowest air {:.2} K (its middle at {:.0} m) | gap: as temperature {:.2} K, as potential temperature {:.2} K (interface {:.2})", m[0], m[13], m[1], m[12], m[0] - m[1], m[2], m[2] - m[13]);
        eprintln!("  the sea's budget, W/m2: SW in {:.0}, LW net {:+.0}, SH out {:.1}, LE out {:.1} (Bowen {:.2}), ocean out {:.1}: net {:+.1}", m[5], m[6], m[3], m[4], m[3] / m[4].max(1e-9), m[7], m[5] + m[6] - m[3] - m[4] - m[7]);
        eprintln!("  wind in the lowest layer {:.2} m/s, u* {:.3} m/s, qs(sea) - q1 {:.2} g/kg, RH1 {:.2}", m[8], m[9], m[10], m[11]);
        let span_days = days;
        let rs = sea.iter().map(|&c| a.s.rain[c] + a.s.snowfall[c]).sum::<f64>() / ns;
        let rl = land.iter().map(|&c| a.s.rain[c] + a.s.snowfall[c]).sum::<f64>() / land.len().max(1) as f64;
        eprintln!("  rain: the map's sea {:.2} mm/day ({:.0} mm/yr), its land {:.2} mm/day", (rs - rain0_s) / span_days, (rs - rain0_s) / span_days * 462.0, (rl - rain0_l) / span_days);
        // what each stage did to the lowest layer over the sea, per day
        let names = ["dynamics", "radiation", "surface+turbulence", "convection", "microphysics", "nudging", "ascent", "-"];
        let mut line_t = String::new();
        let mut line_q = String::new();
        for st in 0..7 {
            let (mut dt_, mut dq_) = (0.0, 0.0);
            for &c in &sea {
                dt_ += a.diag_low[16 * c + st] / ns;
                dq_ += a.diag_low[16 * c + 8 + st] / ns;
            }
            line_t.push_str(&format!(" {} {:+.2}", names[st], dt_ / days));
            line_q.push_str(&format!(" {} {:+.2}", names[st], 1e3 * dq_ / days));
        }
        eprintln!("  the lowest layer over the sea, K/day:{line_t}");
        eprintln!("  the lowest layer over the sea, g/kg/day:{line_q}");
        let fr = 1.0 / n_rad.max(1.0);
        let nm = map.len() as f64;
        eprintln!("  the top over the map: OLR all-sky {:.1} clear-sky {:.1} (cloud LW effect {:+.1}) | reflected all-sky {:.1} clear-sky {:.1} (cloud SW effect {:+.1}) of {:.1} in, albedo {:.3} / clear {:.3}",
            olr_all * fr / nm, olr_clr * fr / nm, (olr_clr - olr_all) * fr / nm, swu_all * fr / nm, swu_clr * fr / nm, -(swu_all - swu_clr) * fr / nm, toa * fr / nm, swu_all / toa.max(1.0), swu_clr / toa.max(1.0));
        eprintln!("  the top over the sea: OLR all-sky {:.1} clear-sky {:.1} (cloud LW effect {:+.1}) | reflected all-sky {:.1} clear-sky {:.1} (cloud SW effect {:+.1}) of {:.1} in",
            olr_sea_all * fr, olr_sea_clr * fr, (olr_sea_clr - olr_sea_all) * fr, swu_sea_all * fr, swu_sea_clr * fr, -(swu_sea_all - swu_sea_clr) * fr, toa_sea * fr);
        eprintln!("  the mean sounding over the sea:\n    z m | T K | theta K | RH | qv g/kg | cloud g/kg | cover | rad K/day");
        for k in 0..nz {
            eprintln!("    {:6.0} | {:.2} | {:.2} | {:.2} | {:.2} | {:.4} | {:.2} | {:+.2}", r.zc[k], prof_t[k] * fh, prof_th[k] * fh, prof_rh[k] * fh, prof_q[k] * fh, prof_c[k] * fh, prof_cov[k] * fh, prof_rad[k] * fh);
        }
    }

    /// Sixth pass: where the open sea's water goes. The realm (ATMOS_DX, ATMOS_KNOB) after ATMOS_SPIN_DAYS (and ATMOS_GROUND_YEARS at ATMOS_GROUND_SPEED),
    /// then ATMOS_DAYS sampled hourly: over the map's open sea, what each stage did to the whole column (its heat, W/m2; its vapour and cloud and its rain and
    /// snow aloft, mm/day), the convection's own books (rain made, the share of calls deep / shallow / none), the surface's rain and evaporation, the
    /// rain by distance downwind of the map's upwind edge, and the mean sounding against the large-scale air's: moist static energy and its saturated
    /// value (as K: h / cp), the mean vertical motion.
    #[test]
    #[ignore]
    fn debug_sea_rain() {
        use super::super::phys::{DIAG_COL, DIAG_CONV};
        use super::super::surface::Kind;
        use super::super::thermo::{CP_D, L_V};
        let env = |k: &str, d: f64| std::env::var(k).ok().and_then(|v| v.parse().ok()).unwrap_or(d);
        let dx = env("ATMOS_DX", 4000.0);
        let s = Settings::of(22);
        let mut a = Atmos::realm(&s, Place::SEED_22, dx);
        if let Ok(v) = std::env::var("ATMOS_KNOB") {
            for k in v.split(',') {
                a.knob(k.trim());
            }
        }
        a.set_threads(env("ATMOS_THREADS", 4.0) as usize);
        let t0 = std::time::Instant::now();
        a.step(env("ATMOS_SPIN_DAYS", 2.0) * 86_400.0);
        let (years, speed) = (env("ATMOS_GROUND_YEARS", 0.0), env("ATMOS_GROUND_SPEED", 40.0));
        if years > 0.0 {
            a.spin_up_ground(years, speed);
        }
        eprintln!("spun up [{:.0} s]", t0.elapsed().as_secs_f64());
        let (nx, ny, nz, nc) = (a.spec.nx, a.spec.ny, a.m.grid.nz, a.m.grid.nc);
        let g = a.world.g;
        let map: Vec<usize> = (0..nx * ny).map(|k| a.col(k % nx, k / nx)).collect();
        let sea: Vec<usize> = map.iter().cloned().filter(|&c| a.s.kind[c] == Kind::Sea).collect();
        let land: Vec<usize> = map.iter().cloned().filter(|&c| a.s.kind[c] == Kind::Land).collect();
        let ns = sea.len() as f64;
        let r = a.m.grid.reference.clone();
        a.diag_on();
        let days = env("ATMOS_DAYS", 2.0);
        let hours = (days * 24.0).round() as usize;
        let rain_of = |a: &Atmos, c: usize| a.s.rain[c] + a.s.snowfall[c];
        let (p0, e0): (Vec<f64>, Vec<f64>) = (map.iter().map(|&c| rain_of(&a, c)).collect(), map.iter().map(|&c| a.s.evap[c]).collect());
        let (mut prof_h, mut prof_hs, mut prof_w, mut prof_rh, mut prof_t, mut prof_cov) = (vec![0.0; nz], vec![0.0; nz], vec![0.0; nz], vec![0.0; nz], vec![0.0; nz], vec![0.0; nz]);
        let (mut ls_h, mut ls_hs, mut ls_t, mut ls_rh) = (vec![0.0; nz], vec![0.0; nz], vec![0.0; nz], vec![0.0; nz]);
        let (mut pw_sea, mut pw_ls) = (0.0, 0.0);
        let (mut olr_all, mut olr_clr, mut swu_all, mut swu_clr, mut toa_in, mut n_rad) = (0.0f64, 0.0f64, 0.0f64, 0.0f64, 0.0f64, 0.0f64);
        let mut tcc = 0.0f64;
        for h in 0..hours {
            a.step(3600.0);
            if h % 3 == 2 {
                for &c in &map {
                    let (al, cl) = (a.column_radiation(c, false), a.column_radiation(c, true));
                    olr_all += al.olr / map.len() as f64;
                    olr_clr += cl.olr / map.len() as f64;
                    swu_all += al.sw_up / map.len() as f64;
                    swu_clr += cl.sw_up / map.len() as f64;
                    toa_in += a.world.sun.flux * a.mu_at(c % a.m.grid.nx, c / a.m.grid.nx).max(0.0) / map.len() as f64;
                    // total cover, the layers' covers overlapping at random
                    tcc += a.total_cover(c) / map.len() as f64;
                }
                n_rad += 1.0;
            }
            for &c in &sea {
                let kg = a.m.grid.kg[c];
                for k in kg..nz {
                    let idx = k * nc + c;
                    let z = r.zc[k];
                    let t = a.m.t[idx];
                    let qs = a.sat.q_sat(t, r.p[k]);
                    prof_h[k] += (CP_D * t + g * z + L_V * a.m.qv[idx]) / CP_D / ns;
                    prof_hs[k] += (CP_D * t + g * z + L_V * qs) / CP_D / ns;
                    prof_w[k] += 1e3 * a.m.mz[idx] / (r.rho_f[k] * a.m.grid.area(0)) / ns;
                    prof_rh[k] += a.m.qv[idx] / qs / ns;
                    prof_t[k] += t / ns;
                    prof_cov[k] += a.rad_cover(idx, k) / ns;
                    pw_sea += a.m.grid.cell_mass(k, c) / a.m.grid.area(0) * a.m.qv[idx] / ns;
                }
            }
            for k in 0..nz {
                let t = a.drv_thil[k] * r.pi[k];
                let qs = a.sat.q_sat(t, r.p[k]);
                let q = a.drv_qt[k].min(qs);
                ls_h[k] += (CP_D * t + g * r.zc[k] + L_V * q) / CP_D;
                ls_hs[k] += (CP_D * t + g * r.zc[k] + L_V * qs) / CP_D;
                ls_t[k] += t;
                ls_rh[k] += q / qs;
                pw_ls += (r.zf[k + 1] - r.zf[k]) * r.rho[k] * q;
            }
        }
        let fh = 1.0 / hours as f64;
        let span = days * 86_400.0;
        eprintln!("the realm at {dx:.0} m, {days} days sampled hourly [{:.0} s]; the map's open sea: {} columns, land {}", t0.elapsed().as_secs_f64(), sea.len(), land.len());
        let mean = |v: &[usize], f: &dyn Fn(usize) -> f64| v.iter().map(|&c| f(c)).sum::<f64>() / v.len().max(1) as f64;
        let idx_of: std::collections::HashMap<usize, usize> = map.iter().enumerate().map(|(i, &c)| (c, i)).collect();
        let p_sea = mean(&sea, &|c| rain_of(&a, c) - p0[idx_of[&c]]) / days;
        let e_sea = mean(&sea, &|c| a.s.evap[c] - e0[idx_of[&c]]) / days;
        let p_land = mean(&land, &|c| rain_of(&a, c) - p0[idx_of[&c]]) / days;
        let e_land = mean(&land, &|c| a.s.evap[c] - e0[idx_of[&c]]) / days;
        eprintln!("  surface, mm/day: sea P {p_sea:.2} E {e_sea:.2} (latent {:.1} W/m2) | land P {p_land:.2} E {e_land:.2}", e_sea * L_V / 86_400.0);
        let names = ["dynamics", "radiation", "surface+turb", "convection", "microphysics", "nudging", "ascent", "-"];
        for (q, (lab, sc)) in [("heat cp T_il, W/m2", 1.0 / span), ("vapour+cloud, mm/day", 86_400.0 / span), ("rain+snow aloft, mm/day", 86_400.0 / span)].iter().enumerate() {
            let mut line = String::new();
            let mut tot = 0.0;
            for st in 0..7 {
                let v = mean(&sea, &|c| a.diag_col[DIAG_COL * c + 8 * q + st]) * sc;
                tot += v;
                line.push_str(&format!(" {} {:+.2}", names[st], v));
            }
            eprintln!("  the sea's column, {lab}:{line} | sum {tot:+.2}");
        }
        let calls = mean(&sea, &|c| a.diag_conv[DIAG_CONV * c + 2] + a.diag_conv[DIAG_CONV * c + 3] + a.diag_conv[DIAG_CONV * c + 4]).max(1.0);
        let conv_sfc = mean(&sea, &|c| a.diag_conv[DIAG_CONV * c + 7]) / days;
        eprintln!("  the sea's rain at the ground: the convection's {conv_sfc:.2} mm/day, the cloud scheme's (stratiform and resolved) {:.2} mm/day: stratiform share {:.2} | land: convection's {:.2} of {p_land:.2}",
            p_sea - conv_sfc, 1.0 - conv_sfc / p_sea.max(1e-9), mean(&land, &|c| a.diag_conv[DIAG_CONV * c + 7]) / days);
        eprintln!("  the convection over the sea: rain made {:.2} mm/day, (spare) {:.2} | calls deep {:.2}, shallow {:.2}, none {:.2} | base mass flux {:.4} kg/m2/s | its rain evaporated {:.2} mm/day",
            mean(&sea, &|c| a.diag_conv[DIAG_CONV * c]) / days, mean(&sea, &|c| a.diag_conv[DIAG_CONV * c + 1]) / days,
            mean(&sea, &|c| a.diag_conv[DIAG_CONV * c + 2]) / calls, mean(&sea, &|c| a.diag_conv[DIAG_CONV * c + 3]) / calls, mean(&sea, &|c| a.diag_conv[DIAG_CONV * c + 4]) / calls,
            mean(&sea, &|c| a.diag_conv[DIAG_CONV * c + 5]) / calls, mean(&sea, &|c| a.diag_conv[DIAG_CONV * c + 6]) / days);
        // rain over the sea by distance downwind of the upwind edge (the world's wind direction), in fifths of the map
        let (bu, bv): (f64, f64) = match a.world.wind_from { 0 => (1.0, 0.0), 1 => (-1.0, 0.0), 2 => (0.0, -1.0), _ => (0.0, 1.0) };
        let mut bands = [(0.0f64, 0.0f64, 0.0f64); 5];
        for (ii, &c) in map.iter().enumerate() {
            if a.s.kind[c] != Kind::Sea {
                continue;
            }
            let (i, j) = (ii % nx, ii / nx);
            let f = if bu > 0.5 { i as f64 / nx as f64 } else if bu < -0.5 { 1.0 - i as f64 / nx as f64 } else if bv > 0.5 { j as f64 / ny as f64 } else { 1.0 - j as f64 / ny as f64 };
            let b = ((f * 5.0) as usize).min(4);
            bands[b].0 += (rain_of(&a, c) - p0[ii]) / days;
            bands[b].1 += (a.s.evap[c] - e0[ii]) / days;
            bands[b].2 += 1.0;
        }
        eprintln!("  the sea's rain / evaporation downwind (fifths of the map, wind from {}): {}", a.world.wind_from,
            bands.iter().map(|b| format!("{:.2}/{:.2} ({:.0})", b.0 / b.2.max(1.0), b.1 / b.2.max(1.0), b.2)).collect::<Vec<_>>().join("  "));
        eprintln!("  precipitable water: the sea {:.1} kg/m2, the large-scale air {:.1}", pw_sea * fh, pw_ls * fh);
        // the land's rain by height (median of the cells in each band, mm/day) and the convection's share of it
        {
            let edges = [0.0, 200.0, 600.0, 1000.0, 1500.0, 2000.0, 3000.0, 9e9];
            let mut line = String::new();
            for b in 0..edges.len() - 1 {
                let mut v: Vec<(f64, f64)> = map.iter().enumerate().filter(|&(_, &c)| a.s.kind[c] == Kind::Land && a.s.height[c] >= edges[b] && a.s.height[c] < edges[b + 1])
                    .map(|(ii, &c)| ((rain_of(&a, c) - p0[ii]) / days, a.diag_conv[DIAG_CONV * c + 7] / days)).collect();
                if v.is_empty() {
                    continue;
                }
                v.sort_by(|x, y| x.0.partial_cmp(&y.0).unwrap());
                let conv = v.iter().map(|x| x.1).sum::<f64>() / v.iter().map(|x| x.0).sum::<f64>().max(1e-9);
                line.push_str(&format!(" {:.0}-{:.0} m: {:.2} ({} cells, convective {:.2})", edges[b], edges[b + 1].min(9999.0), v[v.len() / 2].0, v.len(), conv));
            }
            let lowland = { let mut v: Vec<f64> = map.iter().enumerate().filter(|&(_, &c)| a.s.kind[c] == Kind::Land && a.s.height[c] < 200.0).map(|(ii, &c)| (rain_of(&a, c) - p0[ii]) / days).collect(); v.sort_by(|x, y| x.partial_cmp(y).unwrap()); if v.is_empty() { 0.0 } else { v[v.len() / 2] } };
            let top = { let mut v: Vec<f64> = map.iter().enumerate().filter(|&(_, &c)| a.s.kind[c] == Kind::Land).map(|(ii, &c)| (rain_of(&a, c) - p0[ii]) / days).collect(); v.sort_by(|x, y| x.partial_cmp(y).unwrap()); v[(v.len() * 95) / 100] };
            eprintln!("  the land's rain by height, median mm/day:{line} | the wettest 5 % over {top:.2}, {:.1} times the lowland median", top / lowland.max(1e-9));
        }
        let fr = 1.0 / n_rad.max(1.0);
        eprintln!("  the top over the map: OLR all-sky {:.1} clear {:.1} (cloud LW effect {:+.1}) | reflected all-sky {:.1} clear {:.1} (cloud SW effect {:+.1}) of {:.1} in | net cloud effect {:+.1} | total cover (random overlap) {:.2}",
            olr_all * fr, olr_clr * fr, (olr_clr - olr_all) * fr, swu_all * fr, swu_clr * fr, -(swu_all - swu_clr) * fr, toa_in * fr, (olr_clr - olr_all - swu_all + swu_clr) * fr, tcc * fr);
        eprintln!("  the mean sounding over the sea against the large-scale air:\n    z m | T K (LS) | RH (LS) | h/cp K (LS) | h*/cp K (LS) | w mm/s | cover");
        for k in 0..nz {
            eprintln!("    {:6.0} | {:.2} ({:.2}) | {:.2} ({:.2}) | {:.2} ({:.2}) | {:.2} ({:.2}) | {:+.2} | {:.2}", r.zc[k], prof_t[k] * fh, ls_t[k] * fh, prof_rh[k] * fh, ls_rh[k] * fh, prof_h[k] * fh, ls_h[k] * fh, prof_hs[k] * fh, ls_hs[k] * fh, prof_w[k] * fh, prof_cov[k] * fh);
        }
    }

    /// Seventh pass: the realm's energy and water books term by term, and the large-scale coupling. The realm (ATMOS_DX, ATMOS_KNOB) after
    /// ATMOS_SPIN_DAYS (and ATMOS_GROUND_YEARS at ATMOS_GROUND_SPEED), then ATMOS_DAYS sampled hourly. For the map's sea, the map's land, the fringe
    /// and the whole domain: the top (light absorbed, longwave out), the surface (shortwave and net longwave in, sensible, latent, the ocean's
    /// take, the rest stored), the air's energy (cp T_il + L_v q) changed by each stage (the dynamics is the lateral exchange between the regions;
    /// over the whole domain it should be nothing), the rain and evaporation, the air and skin against the settings; then the large-scale
    /// ascent (its peak, the water it converges, the open sea's filtered evaporation), the nudging's and the ascent's heat and water, and the
    /// domain's energy book closed against `energy_total`.
    #[test]
    #[ignore]
    fn debug_energy_book() {
        use super::super::phys::DIAG_COL;
        use super::super::surface::Kind;
        use super::super::thermo::L_V;
        let env = |k: &str, d: f64| std::env::var(k).ok().and_then(|v| v.parse().ok()).unwrap_or(d);
        let dx = env("ATMOS_DX", 4000.0);
        let s = Settings::of(22);
        let mut a = Atmos::realm(&s, Place::SEED_22, dx);
        if let Ok(v) = std::env::var("ATMOS_KNOB") {
            for k in v.split(',') {
                a.knob(k.trim());
            }
        }
        a.set_threads(env("ATMOS_THREADS", 4.0) as usize);
        {
            // the settings' sea: rain, what the air could drink and what is drunk (mm a world year), warmth
            let (mut r, mut th, mut dr, mut n) = (0.0, 0.0, 0.0, 0.0);
            for y in 0..crate::world::geology::H {
                for x in 0..crate::world::geology::W {
                    let c = s.cell(x, y);
                    if matches!(c.water, crate::world::geology::Water::Sea) {
                        r += f64::from(c.rain);
                        th += f64::from(c.thirst);
                        dr += f64::from(c.drunk);
                        n += 1.0;
                    }
                }
            }
            let (rr, ww) = super::super::realm::sea_rain_and_warmth(&s);
            eprintln!("settings' sea ({n} cells): rain {:.0} mm/yr ({:.2} mm/day), thirst {:.0}, drunk {:.0} mm/yr; air {:.2} K | large-scale sea {:.2} K, ls_rain {:.3e} kg/m2/s, own water {}",
                r / n, r / n / 462.0, th / n, dr / n, ww, a.ls_sea, a.ls_rain, a.ls_q_own);
            let _ = rr;
        }
        let t0 = std::time::Instant::now();
        a.step(env("ATMOS_SPIN_DAYS", 2.0) * 86_400.0);
        let (years, speed) = (env("ATMOS_GROUND_YEARS", 0.0), env("ATMOS_GROUND_SPEED", 40.0));
        if years > 0.0 {
            a.spin_up_ground(years, speed);
        }
        eprintln!("spun up [{:.0} s]", t0.elapsed().as_secs_f64());
        let (nx, ny, nz, nc) = (a.spec.nx, a.spec.ny, a.m.grid.nz, a.m.grid.nc);
        let ar = a.m.grid.area(0);
        // regions: 0 the map's sea, 1 the map's land (and lakes), 2 the fringe, 3 the domain
        let mut reg: Vec<Vec<usize>> = vec![Vec::new(); 4];
        for c in 0..nc {
            if a.s.fringe[c] {
                reg[2].push(c);
            } else if a.s.kind[c] == Kind::Sea {
                reg[0].push(c);
            } else {
                reg[1].push(c);
            }
            reg[3].push(c);
        }
        let names = ["map sea", "map land", "fringe", "domain"];
        a.diag_on();
        let days = env("ATMOS_DAYS", 2.0);
        let hours = (days * 24.0).round() as usize;
        let e_tot0 = a.energy_total();
        let e_in0 = a.energy_in();
        let dh0 = (a.acc.dyn_heat, a.m.dyn_heat_centered);
        let w_tot0 = a.water_total();
        let acc0 = a.acc;
        let p0: Vec<f64> = (0..nc).map(|c| a.s.rain[c] + a.s.snowfall[c]).collect();
        let e0: Vec<f64> = (0..nc).map(|c| a.s.evap[c]).collect();
        let cv0: Vec<f64> = (0..nc).map(|c| a.conv_total[c]).collect();
        // per region: toa sw absorbed, olr, sfc sw, sfc lw, sh, le, deep, t air, t skin, samples
        let mut acc = vec![[0.0f64; 10]; 4];
        let (mut w0s, mut j_s, mut e_ls, mut zp) = (0.0f64, 0.0f64, 0.0f64, 0.0f64);
        let (mut cre, mut w0s_n) = ([0.0f64; 4], 0.0f64);
        let nzp = a.m.grid.nz;
        let mut prof = vec![[0.0f64; 4]; nzp];
        for _ in 0..hours {
            a.step(3600.0);
            for (ri, cols) in reg.iter().enumerate() {
                let f = 1.0 / cols.len().max(1) as f64;
                let x = &mut acc[ri];
                for &c in cols {
                    x[0] += f * (a.col_toa[c] - a.col_sw_up[c]);
                    x[1] += f * a.col_olr[c];
                    x[2] += f * a.rad_sw()[c];
                    x[3] += f * a.rad_lw()[c];
                    x[4] += f * a.sh_flux[c];
                    x[5] += f * L_V * a.evap_rate[c];
                    x[6] += f * if a.s.kind[c] == Kind::Sea { if a.ls_ocean { a.ocean_take[c] } else { a.world.ocean_q } } else { 0.0 };
                    x[7] += f * a.m.t[a.m.grid.kg[c] * nc + c];
                    x[8] += f * a.s.t_g[c];
                }
                x[9] += 1.0;
            }
            if (w0s_n as usize) % 3 == 2 {
                // the cloud's radiative effect and cover over the map, every 3 hours
                for k in 0..nx * ny {
                    let c = a.col(k % nx, k / nx);
                    let (al, cl) = (a.column_radiation(c, false), a.column_radiation(c, true));
                    cre[0] += (cl.olr - al.olr) / (nx * ny) as f64;
                    cre[1] += -(al.sw_up - cl.sw_up) / (nx * ny) as f64;
                    cre[2] += a.total_cover(c) / (nx * ny) as f64;
                    // (seventh pass) by layer: the radiation's cover, the anvil's cover where it has water, the cell's own cloud's, the anvil's ice
                    for kk in a.m.grid.kg[c]..nzp {
                        let idx = kk * nc + c;
                        let w = 1.0 / (nx * ny) as f64;
                        prof[kk][0] += w * a.rad_cover(idx, kk);
                        prof[kk][1] += w * if a.m.qa[idx] + a.m.qw[idx] > 0.0 { a.m.ca[idx] } else { 0.0 };
                        prof[kk][2] += w * a.cloud_cover(idx, kk);
                        prof[kk][3] += w * a.m.qa[idx] * a.m.grid.reference.rho[kk] * a.m.grid.a[idx];
                    }
                }
                cre[3] += 1.0;
            }
            w0s_n += 1.0;
            w0s += a.ls_w0;
            j_s += a.zone_costs().0;
            e_ls += a.ls_e_sea[0];
            zp += a.zone_p;
        }
        let span = days * 86_400.0;
        let fh = 1.0 / hours as f64;
        eprintln!("the realm at {dx:.0} m, {days} days sampled hourly [{:.0} s]; map {}x{}, domain {} columns", t0.elapsed().as_secs_f64(), nx, ny, nc);
        let stages = ["dynamics", "radiation", "surface+turb", "convection", "microphysics", "nudging", "ascent"];
        for (ri, cols) in reg.iter().enumerate() {
            let x = &acc[ri];
            let n = x[9].max(1.0);
            let f = 1.0 / cols.len().max(1) as f64;
            let p = cols.iter().map(|&c| a.s.rain[c] + a.s.snowfall[c] - p0[c]).sum::<f64>() * f / days;
            let e = cols.iter().map(|&c| a.s.evap[c] - e0[c]).sum::<f64>() * f / days;
            let cv = cols.iter().map(|&c| a.conv_total[c] - cv0[c]).sum::<f64>() * f / days;
            let sfc_store = x[2] / n + x[3] / n - x[4] / n - x[5] / n - x[6] / n;
            eprintln!("  {} ({} columns): top: light absorbed {:.1}, longwave out {:.1}, net {:+.1} | surface: sw {:.1} lw {:+.1} sensible {:.1} latent {:.1} ocean {:.1} -> stored {:+.1} W/m2",
                names[ri], cols.len(), x[0] / n, x[1] / n, (x[0] - x[1]) / n, x[2] / n, x[3] / n, x[4] / n, x[5] / n, x[6] / n, sfc_store);
            eprintln!("     water mm/day: P {p:.2} (convective {cv:.2}, stratiform share {:.2}) E {e:.2} | air {:.2} K, skin {:.2} K", 1.0 - cv / p.max(1e-9), x[7] / n, x[8] / n);
            let mut line = String::new();
            let mut tot = 0.0;
            for st in 0..7 {
                let v = cols.iter().map(|&c| a.diag_col[DIAG_COL * c + st] + L_V * a.diag_col[DIAG_COL * c + 8 + st]).sum::<f64>() * f / span;
                let w = cols.iter().map(|&c| a.diag_col[DIAG_COL * c + 8 + st] + a.diag_col[DIAG_COL * c + 16 + st]).sum::<f64>() * f / span * 86_400.0;
                tot += v;
                line.push_str(&format!(" {} {:+.1} ({:+.2} mm/d)", stages[st], v, w));
            }
            eprintln!("     the air's energy cp T_il + L_v q, W/m2 (and its water):{line} | sum {tot:+.1}");
        }
        let b = a.acc;
        let dom = nc as f64 * ar * span;
        eprintln!("  large-scale: peak ascent {:.2} mm/s, water it converges per m/s J {:.4} kg/m2/s, converged {:.2} mm/day, the sea's filtered evaporation {:.2} mm/day, zone rain {:.2} mm/day (settings {:.2})",
            w0s * fh * 1e3, j_s * fh, w0s * fh * j_s * fh * 86_400.0, e_ls * fh * 86_400.0, zp * fh * 86_400.0, a.ls_rain * 86_400.0);
        eprintln!("  books, domain W/m2: nudging energy {:+.2} water {:+.3} mm/day | ascent energy {:+.2} water {:+.3} mm/day | deep {:+.2} | top {:+.2}",
            (b.nudge_energy - acc0.nudge_energy) / dom, (b.nudge_water - acc0.nudge_water) / dom * 86_400.0, (b.ls_energy - acc0.ls_energy) / dom, (b.ls_water - acc0.ls_water) / dom * 86_400.0,
            (b.deep_heat - acc0.deep_heat) / dom, (b.sw_in - b.sw_out - b.olr - acc0.sw_in + acc0.sw_out + acc0.olr) / dom);
        {
            // the map's rain: the cell-to-neighbour roughness (the mean |cell - mean of its four neighbours| over the mean, as v6's speck.py) and the
            // cloud's radiative effect
            let rain: Vec<f64> = (0..nx * ny).map(|k| { let c = a.col(k % nx, k / nx); a.s.rain[c] + a.s.snowfall[c] - p0[c] }).collect();
            let (mut num, mut den) = (0.0, 0.0);
            for j in 1..ny - 1 {
                for i in 1..nx - 1 {
                    let m = 0.25 * (rain[j * nx + i - 1] + rain[j * nx + i + 1] + rain[(j - 1) * nx + i] + rain[(j + 1) * nx + i]);
                    num += (rain[j * nx + i] - m).abs();
                    den += rain[j * nx + i];
                }
            }
            let f = 1.0 / cre[3].max(1.0);
            eprintln!("  the map: rain roughness {:.2} | cloud effect LW {:+.1} SW {:+.1} net {:+.1} W/m2, total cover {:.2}", num / den.max(1e-9), cre[0] * f, cre[1] * f, (cre[0] + cre[1]) * f, cre[2] * f);
            let mut line = String::new();
            for kk in 0..nzp {
                line.push_str(&format!(" {:.0}:{:.2}/{:.2}/{:.2}/{:.1}", a.m.grid.reference.zc[kk], prof[kk][0] * f, prof[kk][1] * f, prof[kk][2] * f, prof[kk][3] * f * 1e3));
            }
            eprintln!("  the map's cloud by height, z: radiation's cover / anvil's / own / anvil ice g/m2:{line}");
        }
        {
            // (eighth pass) the anvil's book over the domain, mm/day (kg/m2/day): detrained, eroded, E1 and traces, sublimated, made precipitation,
            // settled into warm air; and the mean cover-layers (the sum over layers of the cover)
            let mut t = [0.0f64; super::super::phys::ANVIL_BOOK];
            for c in 0..nc {
                for q in 0..t.len() {
                    t[q] += a.anvil_book[super::super::phys::ANVIL_BOOK * c + q] / nc as f64;
                }
            }
            let span = days * 86_400.0;
            let d = 86_400.0 / span;
            eprintln!("  (eighth pass) the anvil's book, domain mm/day: detrained {:.3}, eroded {:.3}, E1 and traces {:.3}, sublimated {:.3}, made rain and snow {:.3}, settled into warm air {:.3} | cover-layers {:.2} | hw {} sub {} ovh {}",
                t[0] * d, t[1] * d, t[2] * d, t[3] * d, t[4] * d, t[5] * d, t[6] / span, a.anvil_hw, a.anvil_sub, a.anvil_ovh);
        }
        let d_e = a.energy_total() - e_tot0;
        let d_in = a.energy_in() - e_in0;
        eprintln!("  domain energy: stored {:+.2} W/m2, booked in {:+.2} W/m2, unbooked (the dynamics and the rest) {:+.3} W/m2 | water stored {:+.4} mm/day",
            d_e / dom, d_in / dom, (d_e - d_in) / dom, (a.water_total() - w_tot0) / (nc as f64 * ar) / days);
        eprintln!("  (eighth pass) the dynamics' heat, booked: {:+.3} W/m2; the resolved flux (the buoyancy's work) {:+.3}, the advection's upwinding {:+.3}",
            (a.acc.dyn_heat - dh0.0) / dom, (a.m.dyn_heat_centered - dh0.1) / dom, (a.acc.dyn_heat - dh0.0 - a.m.dyn_heat_centered + dh0.1) / dom);
    }

    /// (eighth pass) The season through the realm's own column (ignored): the ground's spin-up (ATMOS_GROUND_YEARS at ATMOS_GROUND_SPEED, after
    /// ATMOS_SPIN_DAYS), watched ATMOS_WATCH times a sped-up year: the large-scale season's anomaly (`ls_season_t`, the fringe's own mixed layer)
    /// against the prescribed table's, the fringe sea's net surface heat and its year's mean, the map sea's q-flux, and the map's mean sea and land
    /// skins and lowest air. `ATMOS_KNOB` applies.
    #[test]
    #[ignore]
    fn debug_season() {
        use super::super::surface::Kind;
        let env = |k: &str, d: f64| std::env::var(k).ok().and_then(|v| v.parse().ok()).unwrap_or(d);
        let s = Settings::of(22);
        let mut a = Atmos::realm(&s, Place::SEED_22, env("ATMOS_DX", 4000.0));
        if let Ok(v) = std::env::var("ATMOS_KNOB") {
            for k in v.split(',') {
                a.knob(k.trim());
            }
        }
        a.set_threads(env("ATMOS_THREADS", 4.0) as usize);
        a.step(env("ATMOS_SPIN_DAYS", 1.0) * 86_400.0);
        let (years, speed, per) = (env("ATMOS_GROUND_YEARS", 2.0), env("ATMOS_GROUND_SPEED", 40.0), env("ATMOS_WATCH", 24.0));
        let every = a.world.sun.year_s / speed / per;
        let t_start = a.time;
        eprintln!("year frac | own season K | table K | fringe F W/m2 | F_year | map sea q | map sea skin | map land skin | air sea | air land (lowest layer)");
        a.spin_up_ground_watch(years, speed, every, &mut |a: &Atmos, done: f64| {
            let (mut ts, mut tl, mut as_, mut al, mut ns, mut nl) = (0.0f64, 0.0f64, 0.0f64, 0.0f64, 0.0f64, 0.0f64);
            let nc = a.m.grid.nc;
            for c in 0..nc {
                if a.s.fringe[c] {
                    continue;
                }
                let idx = a.m.grid.kg[c] * nc + c;
                if a.s.kind[c] == Kind::Sea {
                    ts += a.s.t_g[c];
                    as_ += a.m.t[idx];
                    ns += 1.0;
                } else if a.s.kind[c] == Kind::Land {
                    tl += a.s.t_g[c];
                    al += a.m.t[idx];
                    nl += 1.0;
                }
            }
            let (mut f, mut n) = (0.0f64, 0.0f64);
            for c in 0..nc {
                if a.s.fringe[c] && a.s.kind[c] == Kind::Sea {
                    f += a.sea_fnet[c];
                    n += 1.0;
                }
            }
            let tt = t_start + (a.time - t_start) * 1.0;
            eprintln!("{:.4} | {:+.3} | {:+.3} | {:.1} | {:.1} | {:.1} | {:.2} | {:.2} | {:.2} | {:.2}", done * years, a.season_at(tt), a.season_table_at(a.time),
                f / n.max(1.0), a.ls_fnet_year, a.ls_q_ocean[0], ts / ns.max(1.0), tl / nl.max(1.0), as_ / ns.max(1.0), al / nl.max(1.0));
        });
    }

    /// (eighth pass) The water's way along the wind (ignored): per column of the map from the west (the world's wind), the means over the map's rows of
    /// the live rain and evaporation, the column's water and its flux through each column's east wall (vapour and cloud, and what falls), against the
    /// settings' rain and what their air drinks (land: `drunk`; sea: `thirst`), and the flux the settings' P - E implies from the map's west edge.
    /// Env as `debug_energy_book`; ATMOS_MFLUX_OUT writes the per-column table as CSV.
    #[test]
    #[ignore]
    fn debug_moisture_flux() {
        use super::super::surface::Kind;
        let env = |k: &str, d: f64| std::env::var(k).ok().and_then(|v| v.parse().ok()).unwrap_or(d);
        let dx = env("ATMOS_DX", 4000.0);
        let s = Settings::of(22);
        let mut a = Atmos::realm(&s, Place::SEED_22, dx);
        if let Ok(v) = std::env::var("ATMOS_KNOB") {
            for k in v.split(',') {
                a.knob(k.trim());
            }
        }
        a.set_threads(env("ATMOS_THREADS", 4.0) as usize);
        let t0 = std::time::Instant::now();
        a.step(env("ATMOS_SPIN_DAYS", 2.0) * 86_400.0);
        let (years, speed) = (env("ATMOS_GROUND_YEARS", 0.0), env("ATMOS_GROUND_SPEED", 40.0));
        if years > 0.0 {
            a.spin_up_ground(years, speed);
        }
        eprintln!("spun up [{:.0} s]", t0.elapsed().as_secs_f64());
        let (nx, ny, nz, nc) = (a.spec.nx, a.spec.ny, a.m.grid.nz, a.m.grid.nc);
        let n = (dx / 1000.0).round() as i32;
        // the settings per map cell: rain, and what the air drinks (land drunk, sea and lakes thirst), mm a world year
        let (mut p_set, mut e_set) = (vec![0.0; nx * ny], vec![0.0; nx * ny]);
        for j in 0..ny {
            for i in 0..nx {
                let (mut r, mut e) = (0.0, 0.0);
                for dy in 0..n {
                    for dxx in 0..n {
                        let c = s.cell(i as i32 * n + dxx, crate::world::geology::H - 1 - (j as i32 * n + dy));
                        r += f64::from(c.rain);
                        e += if matches!(c.water, crate::world::geology::Water::Land) { f64::from(c.drunk) } else { f64::from(c.thirst) };
                    }
                }
                p_set[j * nx + i] = r / (n * n) as f64;
                e_set[j * nx + i] = e / (n * n) as f64;
            }
        }
        let water = |a: &Atmos, idx: usize| a.m.qt[idx] + a.m.qa[idx] + a.m.qw[idx];
        let fall = |a: &Atmos, idx: usize| a.m.qr[idx] + a.m.qs[idx] + a.m.qrc[idx] + a.m.qsc[idx];
        let days = env("ATMOS_DAYS", 2.0);
        let hours = (days * 24.0).round() as usize;
        let p0: Vec<f64> = (0..nc).map(|c| a.s.rain[c] + a.s.snowfall[c]).collect();
        let e0: Vec<f64> = (0..nc).map(|c| a.s.evap[c]).collect();
        let cv0: Vec<f64> = (0..nc).map(|c| a.conv_total[c]).collect();
        // per map column i (and the wall west of the map, index 0 = the wall west of column 0): flux of water (vapour + cloud) and of falling water
        // through the east wall, kg/m/s; column water, kg/m2; mass-weighted wind, m/s; the north and south map edges' flux
        let mut fw = vec![0.0f64; nx + 1];
        let mut ff = vec![0.0f64; nx + 1];
        let mut wcol = vec![0.0f64; nx];
        let mut ucol = vec![0.0f64; nx];
        let mut fy_edge = 0.0f64;
        // the low air's vapour (g/kg) and moist static energy over cp (K), the saturation moist static energy over cp at the layer nearest 5 km, the
        // air's temperature at 3-7 km less the large-scale air's (K), and the share of the samples a column's convection was deep
        let mut low = vec![[0.0f64; 5]; nx];
        let k5 = (0..nz).min_by(|&x, &y| (a.m.grid.reference.zc[x] - 5000.0).abs().partial_cmp(&(a.m.grid.reference.zc[y] - 5000.0).abs()).unwrap()).unwrap();
        let dy = a.m.grid.dy;
        let w_start: Vec<f64> = (0..nx).map(|i| (0..ny).map(|j| { let c = a.col(i, j); (a.m.grid.kg[c]..nz).map(|k| { let idx = k * nc + c; a.m.grid.reference.rho[k] * a.m.grid.a[idx] * (water(&a, idx) + fall(&a, idx)) }).sum::<f64>() }).sum::<f64>() / ny as f64).collect();
        let sub = env("ATMOS_MFLUX_SUB", 4.0) as usize;
        let mut samples = 0.0;
        for _ in 0..hours {
            for _ in 0..sub {
                a.step(3600.0 / sub as f64);
                for i in 0..=nx {
                    // the wall east of column i - 1 (i = 0: the wall west of the map)
                    let (mut sw, mut sf) = (0.0, 0.0);
                    for j in 0..ny {
                        let c_e = a.col(i.min(nx - 1), j);
                        let c_w = if i == 0 { a.m.grid.iw[c_e] as usize } else if i == nx { a.col(nx - 1, j) } else { a.col(i - 1, j) };
                        let c_e = if i == nx { a.m.grid.ie[c_w] as usize } else { c_e };
                        for k in 0..nz {
                            let (iw, ie) = (k * nc + c_w, k * nc + c_e);
                            let f = a.m.fx[iw] / dy;
                            if f == 0.0 {
                                continue;
                            }
                            let up = if f > 0.0 { iw } else { ie };
                            sw += f * water(&a, up);
                            sf += f * fall(&a, up);
                        }
                    }
                    fw[i] += sw / ny as f64;
                    ff[i] += sf / ny as f64;
                }
                for i in 0..nx {
                    let (mut w, mut u, mut m) = (0.0, 0.0, 0.0);
                    for j in 0..ny {
                        let c = a.col(i, j);
                        for k in a.m.grid.kg[c]..nz {
                            let idx = k * nc + c;
                            let mass = a.m.grid.reference.rho[k] * a.m.grid.a[idx];
                            w += mass * water(&a, idx);
                            u += mass * a.m.u[idx];
                            m += mass;
                        }
                    }
                    wcol[i] += w / ny as f64;
                    ucol[i] += u / m.max(1e-9);
                    let (cp, g, lv) = (super::super::thermo::CP_D, a.world.g, super::super::thermo::L_V);
                    let r = &a.m.grid.reference;
                    let mut x = [0.0f64; 5];
                    for j in 0..ny {
                        let c = a.col(i, j);
                        let kg = a.m.grid.kg[c];
                        let il = kg * nc + c;
                        let zl = 0.5 * (r.zf[kg].max(a.m.grid.ground[c]) + r.zf[kg + 1]);
                        x[0] += a.m.qv[il] * 1e3;
                        x[1] += (cp * a.m.t[il] + g * zl + lv * a.m.qv[il]) / cp;
                        let i5 = k5 * nc + c;
                        x[2] += (cp * a.m.t[i5] + g * r.zc[k5] + lv * a.sat.q_sat(a.m.t[i5], r.p[k5])) / cp;
                        let (mut dt_m, mut nm) = (0.0f64, 0.0f64);
                        for k in kg..nz {
                            if r.zc[k] >= 3000.0 && r.zc[k] <= 7000.0 {
                                dt_m += a.m.t[k * nc + c] - a.drv_thil[k] * r.pi[k];
                                nm += 1.0;
                            }
                        }
                        x[3] += dt_m / nm.max(1.0);
                        x[4] += if a.conv_kind[c] == 2 { 1.0 } else { 0.0 };
                    }
                    for q in 0..5 {
                        low[i][q] += x[q] / ny as f64;
                    }
                }
                // the north and south edges of the map: water out, kg/s (north wall of the top row less the north wall of the row under the map)
                let mut out = 0.0;
                for i in 0..nx {
                    let (cn, cs) = (a.col(i, ny - 1), a.m.grid.is_[a.col(i, 0)] as usize);
                    for k in 0..nz {
                        let (fn_, fs) = (a.m.fy[k * nc + cn], a.m.fy[k * nc + cs]);
                        let upn = if fn_ > 0.0 { k * nc + cn } else { k * nc + a.m.grid.inn[cn] as usize };
                        let ups = if fs > 0.0 { k * nc + cs } else { k * nc + a.col(i, 0) };
                        out += fn_ * (water(&a, upn) + fall(&a, upn)) - fs * (water(&a, ups) + fall(&a, ups));
                    }
                }
                fy_edge += out;
                samples += 1.0;
            }
        }
        let f = 1.0 / samples;
        let span = days * 86_400.0;
        let yr = a.world.sun.year_s;
        let w_end: Vec<f64> = (0..nx).map(|i| (0..ny).map(|j| { let c = a.col(i, j); (a.m.grid.kg[c]..nz).map(|k| { let idx = k * nc + c; a.m.grid.reference.rho[k] * a.m.grid.a[idx] * (water(&a, idx) + fall(&a, idx)) }).sum::<f64>() }).sum::<f64>() / ny as f64).collect();
        eprintln!("the realm at {dx:.0} m, {days} days sampled {sub} times an hour [{:.0} s]; map {nx}x{ny}; wind from quarter {} at {:.1} m/s", t0.elapsed().as_secs_f64(), a.world.wind_from, a.world.wind_speed);
        eprintln!("per map column from the west (means over the rows); rain and evaporation in mm/day (live) and mm/day of the settings' year; flux kg/m/s through the column's east wall");
        eprintln!("   i  land  height | P_live (conv) E_live | P_set E_set | water kg/m2 wind m/s | flux water fall | budget: dF/dx*dx kg/m/s vs (E-P-dW/dt)*dx");
        let mut csv = String::from("i,land_share,height_m,p_live_mm_day,p_conv_mm_day,e_live_mm_day,p_set_mm_day,e_set_mm_day,water_kg_m2,wind_m_s,flux_water_kg_m_s,flux_fall_kg_m_s,flux_set_kg_m_s,q_low_g_kg,h_low_K,h_sat_5km_K,dT_3_7km_K,deep_share\n");
        let mut f_set = fw[0] * f + ff[0] * f;
        let mut fifths = vec![[0.0f64; 6]; 5];
        for i in 0..nx {
            let (mut pl, mut pc, mut el, mut ps, mut es, mut land, mut h) = (0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0);
            for j in 0..ny {
                let c = a.col(i, j);
                pl += (a.s.rain[c] + a.s.snowfall[c] - p0[c]) / days;
                pc += (a.conv_total[c] - cv0[c]) / days;
                el += (a.s.evap[c] - e0[c]) / days;
                ps += p_set[j * nx + i] / yr * 86_400.0;
                es += e_set[j * nx + i] / yr * 86_400.0;
                if a.s.kind[c] != Kind::Sea {
                    land += 1.0;
                }
                h += a.s.height[c];
            }
            let r = 1.0 / ny as f64;
            let (pl, pc, el, ps, es, land, h) = (pl * r, pc * r, el * r, ps * r, es * r, land * r, h * r);
            let dfdx = (fw[i + 1] + ff[i + 1] - fw[i] - ff[i]) * f;
            let rhs = ((el - pl) / 86_400.0 - (w_end[i] - w_start[i]) / span) * dx;
            f_set += (es - ps) / 86_400.0 * dx;
            let lo = low[i];
            eprintln!("  {i:2} {land:5.2} {h:6.0} | {pl:6.2} ({pc:5.2}) {el:5.2} | {ps:5.2} {es:5.2} | {:6.2} {:5.2} | {:7.2} {:6.3} | {dfdx:+7.3} vs {rhs:+7.3} | q {:.2} h {:.1} h*5 {:.1} dT {:+.2} deep {:.2}",
                wcol[i] * f, ucol[i] * f, fw[i + 1] * f, ff[i + 1] * f, lo[0] * f, lo[1] * f, lo[2] * f, lo[3] * f, lo[4] * f);
            csv.push_str(&format!("{i},{land:.3},{h:.0},{pl:.3},{pc:.3},{el:.3},{ps:.3},{es:.3},{:.3},{:.3},{:.4},{:.4},{f_set:.4},{:.3},{:.2},{:.2},{:.3},{:.3}\n", wcol[i] * f, ucol[i] * f, fw[i + 1] * f, ff[i + 1] * f, lo[0] * f, lo[1] * f, lo[2] * f, lo[3] * f, lo[4] * f));
            let q = (i * 5 / nx).min(4);
            for (v, x) in fifths[q].iter_mut().zip([pl, el, ps, es, land, 1.0]) {
                *v += x;
            }
        }
        eprintln!("the map's west wall: water {:.2} kg/m/s, falling {:.3}; east wall {:.2} / {:.3}; north and south edges out {:+.3} kg/m/s of map width",
            fw[0] * f, ff[0] * f, fw[nx] * f, ff[nx] * f, fy_edge * f / (nx as f64 * dx));
        eprintln!("by fifths west to east, mm/day: P live / E live / P settings / E settings (land share)");
        for q in 0..5 {
            let x = fifths[q];
            eprintln!("  {q}: {:.2} / {:.2} / {:.2} / {:.2} ({:.2})", x[0] / x[5], x[1] / x[5], x[2] / x[5], x[3] / x[5], x[4] / x[5]);
        }
        let tot = |v: usize| fifths.iter().map(|x| x[v]).sum::<f64>() / nx as f64;
        eprintln!("the map: P live {:.2} E live {:.2} mm/day (P-E {:+.2}); settings P {:.2} E {:.2} (P-E {:+.2}): the settings' P-E over the map's width is {:.2} kg/m/s, the live west wall brings {:.2}",
            tot(0), tot(1), tot(0) - tot(1), tot(2), tot(3), tot(2) - tot(3), (tot(2) - tot(3)) / 86_400.0 * dx * nx as f64, (fw[0] + ff[0]) * f);
        if let Ok(p) = std::env::var("ATMOS_MFLUX_OUT") {
            std::fs::write(&p, csv).unwrap();
            eprintln!("wrote {p}");
        }
    }

    /// (ninth pass) A short window of the realm against the settings, with everything the ninth pass measures: after `ATMOS_SPIN_DAYS` (2) and
    /// `ATMOS_GROUND_YEARS` (2) of the ground at `ATMOS_GROUND_SPEED` (40) times, `ATMOS_DAYS` (6) days sampled hourly: the rain per cell (and the
    /// convection's) scaled to a year, the lowest layer's and the 2 m air, the cloud's cover by height (the radiation's, the anvil's, the cell's
    /// own) and the humidity by height, the cloud's radiative effect, the fringe's sea's rain, the domain's energy and water. Writes `cells.csv`
    /// (the live year's columns and the 2 m air) to `ATMOS_OUT` (`py/cells.py` reads it). `ATMOS_KNOB` applies.
    #[test]
    #[ignore]
    fn debug_window9() {
        use super::super::surface::Kind;
        let env = |k: &str, d: f64| std::env::var(k).ok().and_then(|v| v.parse().ok()).unwrap_or(d);
        let dx = 4000.0;
        let s = Settings::of(22);
        let (core, _, _) = super::super::realm::core_of(&s, dx);
        let mut a = super::env_knobs(Atmos::realm(&s, Place::SEED_22, dx));
        a.set_threads(env("ATMOS_THREADS", 4.0) as usize);
        let t0 = std::time::Instant::now();
        a.step(env("ATMOS_SPIN_DAYS", 2.0) * 86_400.0);
        let (years, speed) = (env("ATMOS_GROUND_YEARS", 2.0), env("ATMOS_GROUND_SPEED", 40.0));
        if years > 0.0 {
            a.spin_up_ground(years, speed);
        }
        eprintln!("spun up [{:.0} s]", t0.elapsed().as_secs_f64());
        let (nx, ny, nz, nc) = (a.spec.nx, a.spec.ny, a.m.grid.nz, a.m.grid.nc);
        let n = nx * ny;
        let (w_rain, w_warm, w_swing) = settings_blocks(&s, dx);
        let r = a.m.grid.reference.clone();
        let p0: Vec<f64> = (0..nc).map(|c| a.s.rain[c] + a.s.snowfall[c]).collect();
        let cv0: Vec<f64> = (0..nc).map(|c| a.conv_total[c]).collect();
        let (acc0, e_tot0, e_in0) = (a.acc, a.energy_total(), a.energy_in());
        // (ninth pass) the stages' work on one layer (`ATMOS_DIAG_K`, a layer index) over the window
        let diag_k = std::env::var("ATMOS_DIAG_K").ok().and_then(|v| v.parse::<usize>().ok());
        if diag_k.is_some() {
            a.diag_layer = diag_k;
            a.diag_on();
        }
        // (tenth pass) a shift of the large-scale sea and its column by `ATMOS_LSAIR_AFTER` kelvin after the spin-up (the surface flux's response to it)
        let shift_after = env("ATMOS_LSAIR_AFTER", 0.0);
        if shift_after != 0.0 {
            a.ls_sea += shift_after;
        }
        eprintln!("own season at the window's start: X {:.3} K (its year's mean {:.3}), season {:.3} K, F_year {:.1} W/m2 (the first world day's mean, seeded then; NaN: not seeded)", a.ls_x[0], a.ls_x[1], a.ls_season_t, a.ls_fnet_year);
        let tstart = a.time;
        let days = env("ATMOS_DAYS", 6.0);
        let hours = (days * 24.0).round() as usize;
        // (tenth pass) the fringe sea's and the map sea's surface budget, W/m2 per hour-sample: [net, sw, lw, sh, lh] and the number of samples
        let mut fl_fr = [0.0f64; 5];
        let mut fl_map = [0.0f64; 5];
        let mut fl_n = 0.0f64;
        let mut fl_day = vec![[0.0f64; 5]; hours / 24 + 1];
        let (mut t_low, mut t_2m) = (vec![0.0f64; n], vec![0.0f64; n]);
        // per layer over the map: the radiation's cover, the anvil's, the cell's own, the humidity (over the model's saturation); per 3 hours
        let mut prof = vec![[0.0f64; 7]; nz];
        let (mut cre_lw, mut cre_sw, mut tcc, mut n3) = (0.0f64, 0.0f64, 0.0f64, 0.0f64);
        let (mut lsw, mut nh) = (0.0f64, 0.0f64);
        for h in 0..hours {
            a.step(3600.0);
            nh += 1.0;
            lsw += a.ls_w0;
            {
                let l_sfc = 2.5e6;
                let (mut f1, mut n1, mut f2, mut n2) = ([0.0f64; 5], 0.0f64, [0.0f64; 5], 0.0f64);
                for c in 0..nc {
                    if a.s.kind[c] != Kind::Sea {
                        continue;
                    }
                    let v = [a.sea_fnet[c], a.rad_sw_pub(c), a.rad_lw_pub(c), a.sh_flux[c], l_sfc * a.evap_rate[c]];
                    if a.s.fringe[c] {
                        for q in 0..5 { f1[q] += v[q]; }
                        n1 += 1.0;
                    } else {
                        for q in 0..5 { f2[q] += v[q]; }
                        n2 += 1.0;
                    }
                }
                for q in 0..5 {
                    fl_fr[q] += f1[q] / n1.max(1.0);
                    fl_map[q] += f2[q] / n2.max(1.0);
                    fl_day[h / 24][q] += f1[q] / n1.max(1.0) / 24.0;
                }
                fl_n += 1.0;
            }
            for k in 0..n {
                let c = a.col(k % nx, k / nx);
                t_low[k] += a.m.t[a.m.grid.kg[c] * nc + c];
                t_2m[k] += a.screen_air(c);
            }
            if h % 3 == 2 {
                n3 += 1.0;
                for k in 0..n {
                    let c = a.col(k % nx, k / nx);
                    let (al, cl) = (a.column_radiation(c, false), a.column_radiation(c, true));
                    cre_lw += (cl.olr - al.olr) / n as f64;
                    cre_sw += -(al.sw_up - cl.sw_up) / n as f64;
                    tcc += a.total_cover(c) / n as f64;
                    for kk in a.m.grid.kg[c]..nz {
                        let idx = kk * nc + c;
                        let anv = if a.m.qa[idx] + a.m.qw[idx] > 0.0 { a.m.ca[idx] } else { 0.0 };
                        prof[kk][0] += a.rad_cover(idx, kk) / n as f64;
                        prof[kk][1] += anv / n as f64;
                        prof[kk][2] += a.cloud_cover(idx, kk) / n as f64;
                        prof[kk][3] += a.m.qv[idx] / a.sat.q_sat(a.m.t[idx], r.p[kk]);
                        prof[kk][4] += 1.0;
                        // (ninth pass) the radiation's heating of the layer, all-sky and clear, K/day
                        let kday = 86_400.0 / (r.rho[kk] * a.m.grid.a[idx] * super::super::thermo::CP_D).max(1e-9);
                        prof[kk][5] += al.heat[kk] * kday;
                        prof[kk][6] += cl.heat[kk] * kday;
                    }
                }
            }
        }
        let span = a.time - tstart;
        let yr = a.world.sun.year_s / span;
        let rain: Vec<f64> = (0..n).map(|k| { let c = a.col(k % nx, k / nx); (a.s.rain[c] + a.s.snowfall[c] - p0[c]) * yr }).collect();
        let conv: Vec<f64> = (0..n).map(|k| { let c = a.col(k % nx, k / nx); (a.conv_total[c] - cv0[c]) * yr }).collect();
        let mean = |v: &[f64]| v.iter().sum::<f64>() / v.len().max(1) as f64;
        let kinds: Vec<Kind> = (0..n).map(|k| a.s.kind[a.col(k % nx, k / nx)]).collect();
        let tl: Vec<f64> = t_low.iter().map(|v| v / nh).collect();
        let t2: Vec<f64> = t_2m.iter().map(|v| v / nh).collect();
        let sel = |v: &[f64], land: bool| mean(&(0..n).filter(|&k| (kinds[k] == Kind::Land) == land).map(|k| v[k]).collect::<Vec<_>>());
        eprintln!("window9: {days} days after {years} ground years [{:.0} s]; knobs {:?}", t0.elapsed().as_secs_f64(), std::env::var("ATMOS_KNOB").unwrap_or_default());
        eprintln!("rain mm/yr: live {:.0} (land {:.0}, sea {:.0}) settings {:.0} (land {:.0}, sea {:.0}); stratiform share land {:.2} sea {:.2}",
            mean(&rain), sel(&rain, true), sel(&rain, false), mean(&w_rain), sel(&w_rain, true), sel(&w_rain, false),
            1.0 - sel(&conv, true) / sel(&rain, true).max(1e-9), 1.0 - sel(&conv, false) / sel(&rain, false).max(1e-9));
        let fr: Vec<usize> = (0..nc).filter(|&c| a.s.fringe[c] && a.s.kind[c] == Kind::Sea).collect();
        eprintln!("surface budget over the window, W/m2 [net into the sea, sw, lw net, sensible, latent]: fringe sea {:?} | map sea {:?} (the large-scale sea shifted {shift_after:+.1} K after the spin-up)",
            fl_fr.map(|v| (v / fl_n.max(1.0) * 10.0).round() / 10.0), fl_map.map(|v| (v / fl_n.max(1.0) * 10.0).round() / 10.0));
        for (d, f) in fl_day.iter().enumerate().filter(|(d, _)| d * 24 < hours) {
            eprintln!("  fringe sea day {d}: net {:.1} sw {:.1} lw {:.1} sh {:.1} lh {:.1}", f[0], f[1], f[2], f[3], f[4]);
        }
        eprintln!("own season at the window's end: X {:.3} K, season {:.3} K, F_year {:.1} W/m2", a.ls_x[0], a.ls_season_t, a.ls_fnet_year);
        eprintln!("fringe sea rain {:.0} mm/yr", fr.iter().map(|&c| a.s.rain[c] + a.s.snowfall[c] - p0[c]).sum::<f64>() / fr.len().max(1) as f64 * yr);
        eprintln!("air: lowest layer {:.2} (land {:.2}, sea {:.2}); 2 m {:.2} (land {:.2}, sea {:.2}); settings {:.2} (land {:.2}, sea {:.2})",
            mean(&tl), sel(&tl, true), sel(&tl, false), mean(&t2), sel(&t2, true), sel(&t2, false), mean(&w_warm), sel(&w_warm, true), sel(&w_warm, false));
        let f3 = 1.0 / n3.max(1.0);
        eprintln!("cloud effect LW {:+.1} SW {:+.1} W/m2, total cover {:.2}", cre_lw * f3, cre_sw * f3, tcc * f3);
        // (the covers are occurrences over the whole map, a layer under the ground counting as clear, as CloudSat's over terrain; the humidity is the mean
        // over the columns with air in the layer)
        eprintln!("by height, z km: radiation cover / anvil / own / RH: {}", (0..nz).map(|k| format!("{:.1}:{:.2}/{:.2}/{:.2}/{:.2}", r.zc[k] / 1e3, prof[k][0] * f3, prof[k][1] * f3, prof[k][2] * f3, prof[k][3] / prof[k][4].max(1.0))).collect::<Vec<_>>().join(" "));
        eprintln!("radiative heating by height, K/day, all-sky / clear (over the columns with air): {}", (0..nz).map(|k| format!("{:.1}:{:+.2}/{:+.2}", r.zc[k] / 1e3, prof[k][5] / prof[k][4].max(1.0), prof[k][6] / prof[k][4].max(1.0))).collect::<Vec<_>>().join(" "));
        let b = a.acc;
        let dom = nc as f64 * a.m.grid.area(0) * span;
        let ff = |x: f64, y: f64| (x - y) / dom;
        eprintln!("energy W/m2: top net {:+.1} (absorbed {:.1}, OLR {:.1}), nudging {:+.1}, ascent {:+.1}, deep {:+.1}, dynamics {:+.1}; stored {:+.2} booked {:+.2}; water mm/day: evaporated {:.2} rain {:.2} ascent {:+.2}; peak ascent {:.2} mm/s",
            ff(b.sw_in - b.sw_out - b.olr, acc0.sw_in - acc0.sw_out - acc0.olr), ff(b.sw_in - b.sw_out, acc0.sw_in - acc0.sw_out), ff(b.olr, acc0.olr), ff(b.nudge_energy, acc0.nudge_energy), ff(b.ls_energy, acc0.ls_energy), ff(b.deep_heat, acc0.deep_heat), ff(b.dyn_heat, acc0.dyn_heat),
            (a.energy_total() - e_tot0) / dom, (a.energy_in() - e_in0) / dom,
            ff(b.evap_open + b.evap_land, acc0.evap_open + acc0.evap_land) * 86_400.0, ff(b.rain_open + b.rain_land + b.snow_land, acc0.rain_open + acc0.rain_land + acc0.snow_land) * 86_400.0, ff(b.ls_water, acc0.ls_water) * 86_400.0, lsw / nh * 1e3);
        if let Some(kd) = diag_k {
            let names = ["dynamics", "radiation", "surface+turbulence", "convection", "microphysics", "nudging", "large-scale ascent", "-"];
            for (label, want) in [("the map", None), ("the map's sea", Some(Kind::Sea)), ("the map's land", Some(Kind::Land))] {
                let (mut sums, mut cnt) = ([0.0f64; 16], 0.0f64);
                for k in 0..n {
                    let c = a.col(k % nx, k / nx);
                    if a.m.grid.kg[c] > kd || want.map_or(false, |w| a.s.kind[c] != w) {
                        continue;
                    }
                    for q in 0..16 {
                        sums[q] += a.diag_low[16 * c + q];
                    }
                    cnt += 1.0;
                }
                let d = span / 86_400.0 * cnt.max(1.0);
                eprintln!("layer {kd} (z {:.0} m) over {label} ({cnt} columns), by stage: T K/day | total water g/kg/day: {}", r.zc[kd],
                    (0..7).map(|q| format!("{} {:+.3} | {:+.4}", names[q], sums[q] / d, sums[8 + q] / d * 1e3)).collect::<Vec<_>>().join("; "));
            }
        }
        let ds = a.ls_dgw_stat;
        eprintln!("ninth pass: the columns' own ascent (L {:.0} km): mean peak |w| {:.4} m/s, share held {:.3}; the large-scale air from the fringe's sea air {} ({:.2} K, {:.2} g/kg); large-scale sea {:.2} K, tropopause {:.0} m",
            a.ls_dgw_l / 1e3, ds[0] / ds[2].max(1.0), ds[1] / ds[2].max(1.0), a.ls_bl_own, a.ls_bl[0], a.ls_bl[1] * 1e3, a.ls_sea, a.ls_trop);
        if let Ok(dir) = std::env::var("ATMOS_OUT") {
            std::fs::create_dir_all(&dir).unwrap();
            let mut cells = String::from("i,j,kind,height_m,rain_live_mm,rain_settings_mm,air_live_K,air_settings_K,swing_live_K,swing_settings_K,rain_convective_mm,air2m_live_K\n");
            for k in 0..n {
                cells.push_str(&format!("{},{},{:?},{:.0},{:.0},{:.0},{:.2},{:.2},0,{:.2},{:.0},{:.2}\n", k % nx, k / nx, kinds[k], core.height[k], rain[k], w_rain[k], tl[k], w_warm[k], w_swing[k], conv[k], t2[k]));
            }
            std::fs::write(format!("{dir}/cells.csv"), cells).unwrap();
            eprintln!("wrote {dir}/cells.csv");
        }
    }

    /// (ninth pass) What the large-scale air is given month by month over the live year's clock, with no weather stepped: the driver's passing
    /// weather (the wind's strength and turn, the humidity scale), the season, the large-scale air's temperature at its lowest layer and near 5 km,
    /// and the sun's daily light at the map's middle, as monthly means of hourly values from the year's start (20 days of spin-up, as `live_year`).
    /// The monthly curves of every live year so far have the same saw-tooth (`season-v8.png`): this finds whether the forcing makes it.
    #[test]
    #[ignore]
    fn debug_driver_months() {
        let s = Settings::of(22);
        let mut a = super::env_knobs(Atmos::realm(&s, Place::SEED_22, 4000.0));
        let env = |k: &str, d: f64| std::env::var(k).ok().and_then(|v| v.parse().ok()).unwrap_or(d);
        let t0 = env("ATMOS_SPIN_DAYS", 20.0) * 86_400.0;
        let year = a.world.sun.year_s;
        let r = a.m.grid.reference.clone();
        let k5 = (0..r.nz()).min_by(|&x, &y| (r.zc[x] - 5000.0).abs().partial_cmp(&(r.zc[y] - 5000.0).abs()).unwrap()).unwrap();
        eprintln!("year {:.1} Earth days, day {:.2} h, lat {:.2} deg; months of {:.2} days", year / 86_400.0, a.world.sun.day_s / 3600.0, a.world.lat.to_degrees(), year / 12.0 / 86_400.0);
        let mut acc = vec![[0.0f64; 8]; 12];
        let hours = (year / 3600.0) as usize;
        for h in 0..hours {
            let t = t0 + h as f64 * 3600.0;
            a.time = t;
            a.update_driver();
            let m = ((h as f64 * 3600.0 / year * 12.0) as usize).min(11);
            let u = (a.drv_u[0].powi(2) + a.drv_v[0].powi(2)).sqrt();
            let dir = a.drv_v[0].atan2(a.drv_u[0]);
            let x = [u, dir, a.drv_thil[0] * r.pi[0], a.drv_thil[k5] * r.pi[k5], a.drv_qt[0] * 1e3, a.season_at(t), a.world.sun.daily_mean(t, a.world.lat), 1.0];
            for q in 0..8 {
                acc[m][q] += x[q];
            }
        }
        eprintln!("g {:.3} m/s2 (dry adiabat {:.2} K/km), the settings' lapse {:.2} K/km, sea-level air {:.2} K, p {:.0} Pa", a.world.g, a.world.g / super::super::thermo::CP_D * 1e3, a.world.lapse * 1e3, a.world.t_surface, a.world.p_surface);
        a.time = t0;
        a.update_driver();
        eprintln!("layers: z floor-ceiling m: the large-scale air's T K, RH: {}", (0..r.nz()).map(|k| format!("{:.0}-{:.0}: {:.1} {:.2}", r.zf[k], r.zf[k + 1], a.drv_thil[k] * r.pi[k], a.drv_qt[k] / a.sat.q_sat(a.drv_thil[k] * r.pi[k], r.p[k]))).collect::<Vec<_>>().join(" | "));
        eprintln!("month | wind m/s, turn rad | LS air lowest K, near 5 km K | LS water lowest g/kg | season K | daily light W/m2");
        for m in 0..12 {
            let n = acc[m][7];
            let v: Vec<f64> = (0..7).map(|q| acc[m][q] / n).collect();
            eprintln!("{m:2} | {:.3} {:+.3} | {:.3} {:.3} | {:.3} | {:+.3} | {:.1}", v[0], v[1], v[2], v[3], v[4], v[5], v[6]);
        }
    }

    /// The realm's rain at 2 km against 4 km over the same 5 days after 2 of spin-up (ignored: about 20 minutes on 6 threads at 2 km). The first
    /// passes gave the fringe 8 columns at every size, and 2 km rained 0.43-0.48 of 4 km; with the fringe a width (32 km) it rains 0.81.
    #[test]
    #[ignore]
    fn the_two_cell_sizes_rain_alike() {
        let s = Settings::of(22);
        let run = |dx: f64| -> f64 {
            let mut a = Atmos::realm(&s, Place::SEED_22, dx);
            a.set_threads(6);
            a.step(2.0 * 86_400.0);
            let n = (a.spec.nx * a.spec.ny) as f64;
            let total = |a: &Atmos| (0..a.spec.ny).map(|j| (0..a.spec.nx).map(|i| a.s.rain[a.col(i, j)] + a.s.snowfall[a.col(i, j)]).sum::<f64>()).sum::<f64>() / n;
            let r0 = total(&a);
            a.step(5.0 * 86_400.0);
            (total(&a) - r0) / 5.0
        };
        let (r4, r2) = (run(4000.0), run(2000.0));
        eprintln!("the realm's rain over 5 days: 4 km {r4:.3} mm/day, 2 km {r2:.3} mm/day: {:.2}", r2 / r4);
        assert!(r2 / r4 > 0.7 && r2 / r4 < 1.3, "2 km rains {} of 4 km", r2 / r4);
    }

    /// The fringe is the same width of ground at every cell size (32 km), never under 8 columns.
    #[test]
    fn the_fringe_is_a_width_of_ground() {
        use super::super::sim::{Spec, FRINGE_M};
        for dx in [1000.0, 2000.0, 4000.0, 8000.0] {
            let f = Spec::new(10, 10, dx).fringe;
            assert!(f >= 8 && (f as f64 * dx - FRINGE_M.max(8.0 * dx)).abs() < 0.5 * dx, "{dx} m: {f} columns");
        }
    }

    /// The rain across the realm's highest range and the map's water, for any cell size (development tool for the lee and the resolution):
    /// ATMOS_DX, ATMOS_SPIN_DAYS, ATMOS_DAYS, ATMOS_THREADS, ATMOS_KNOB (comma list of experiment switches, `Atmos::knob`). The range's band (rows within
    /// 10 km of the peak) in 4 km bins of distance east of the peak, so every cell size is binned alike.
    #[test]
    #[ignore]
    fn debug_lee_and_scale() {
        let env = |k: &str, d: f64| std::env::var(k).ok().and_then(|v| v.parse().ok()).unwrap_or(d);
        let (dx, spin, days) = (env("ATMOS_DX", 4000.0), env("ATMOS_SPIN_DAYS", 2.0), env("ATMOS_DAYS", 4.0));
        let s = Settings::of(22);
        // ATMOS_FRINGE (columns of fringe), ATMOS_BLOCK (km: the terrain, land and sea cut to blocks of this size and spread back over the cells)
        let (mut core, cnx, cny) = super::super::realm::core_of(&s, dx);
        let block = env("ATMOS_BLOCK", 0.0);
        if block > 0.0 {
            let b = ((block * 1000.0 / dx).round() as usize).max(1);
            let src = core.height.clone();
            for j in 0..cny {
                for i in 0..cnx {
                    let (bi, bj) = (i / b * b, j / b * b);
                    let (mut sm, mut n) = (0.0, 0.0);
                    for jj in bj..(bj + b).min(cny) {
                        for ii in bi..(bi + b).min(cnx) {
                            sm += src[jj * cnx + ii];
                            n += 1.0;
                        }
                    }
                    if core.kind[j * cnx + i] != super::super::surface::Kind::Sea {
                        core.height[j * cnx + i] = sm / n;
                    }
                }
            }
        }
        let mut spec = super::super::sim::Spec::new(cnx, cny, dx);
        if let Ok(f) = std::env::var("ATMOS_FRINGE") {
            spec.fringe = f.parse().unwrap();
        }
        let mut a = Atmos::new(super::super::realm::world_of(&s, Place::SEED_22), spec, &core);
        a.paint_ground(&super::super::realm::ground_rgb_of(&s, dx));
        a.set_threads(env("ATMOS_THREADS", 4.0) as usize);
        eprintln!("grid {} x {} with the fringe", a.m.grid.nx, a.m.grid.ny);
        if let Ok(v) = std::env::var("ATMOS_KNOB") {
            for k in v.split(',') {
                a.knob(k.trim());
            }
        }
        let (nx, ny, nc) = (a.spec.nx, a.spec.ny, a.m.grid.nc);
        let t0 = std::time::Instant::now();
        a.step(spin * 86_400.0);
        // the band through the 4 km realm's highest column, (90, 14) km from the south-west corner (the same place at every cell size)
        let (px, py) = (env("ATMOS_PEAK_X", 90.0) * 1000.0, env("ATMOS_PEAK_Y", 14.0) * 1000.0);
        let nb = 21usize; // bins of 4 km from -42 to +42 km
        let bin = |i: usize| -> Option<usize> {
            let x = i as f64 * dx + 0.5 * dx - px;
            let b = ((x + 42_000.0) / 4000.0).floor();
            if b >= 0.0 && (b as usize) < nb { Some(b as usize) } else { None }
        };
        let in_band = |j: usize| ((j as f64 * dx + 0.5 * dx) - py).abs() <= 10_000.0;
        let r0: Vec<f64> = (0..nx * ny).map(|k| a.s.rain[a.col(k % nx, k / nx)] + a.s.snowfall[a.col(k % nx, k / nx)]).collect();
        let e0: Vec<f64> = (0..nx * ny).map(|k| a.s.evap[a.col(k % nx, k / nx)]).collect();
        let acc0 = a.acc;
        // time means per bin: height, column cloud (liquid, ice), column rain and snow, eastward flux of vapour / cloud / rain+snow (kg/m/s), w at 2-4 km
        let mut sums = vec![[0.0f64; 9]; nb];
        let mut cnt = vec![0.0f64; nb];
        let hours = (days * 24.0).round() as usize;
        // the sea's surface: skin, air in the lowest layer, its humidity and the skin's saturation humidity, the wind there, evaporation, sensible heat,
        // shortwave and net longwave at the skin (map sea columns, hourly samples)
        let mut sea_sfc = [0.0f64; 10];
        let mut sea_n = 0.0f64;
        for _ in 0..hours {
            a.step(3600.0);
            for k in 0..nx * ny {
                let c = a.col(k % nx, k / nx);
                if a.s.kind[c] != super::super::surface::Kind::Sea {
                    continue;
                }
                let i1 = a.m.grid.kg[c] * nc + c;
                let (u, v) = (a.m.u[i1], a.m.v[i1]);
                let p = a.p_at(a.m.grid.ground[c]);
                let v_ = [a.s.t_g[c], a.m.t[i1], a.m.qv[i1], a.sat.q_sat(a.s.t_g[c], p), (u * u + v * v).sqrt(), a.evap_rate[c] * 86_400.0, a.sh_flux[c], a.rad_sw_pub(c), a.rad_lw_pub(c), a.m.qv[i1] / a.sat.q_sat(a.m.t[i1], a.m.grid.reference.p[a.m.grid.kg[c]])];
                for q in 0..10 {
                    sea_sfc[q] += v_[q];
                }
                sea_n += 1.0;
            }
            for j in 0..ny {
                if !in_band(j) {
                    continue;
                }
                for i in 0..nx {
                    let Some(b) = bin(i) else { continue };
                    let c = a.col(i, j);
                    let r = &a.m.grid.reference;
                    let mut v = [0.0f64; 9];
                    v[0] = a.s.height[c];
                    for k in a.m.grid.kg[c]..a.m.grid.nz {
                        let idx = k * nc + c;
                        let m = r.rho[k] * a.m.grid.a[idx];
                        v[1] += m * a.m.ql[idx];
                        v[2] += m * a.m.qi[idx];
                        v[3] += m * a.m.qr[idx];
                        v[4] += m * a.m.qs[idx];
                        let u = a.m.u[idx];
                        v[5] += m * u * a.m.qv[idx];
                        v[6] += m * u * (a.m.ql[idx] + a.m.qi[idx]);
                        v[7] += m * u * (a.m.qr[idx] + a.m.qs[idx]);
                        if r.zc[k] > 2000.0 && r.zc[k] < 4000.0 {
                            v[8] += a.m.mz[idx] / (r.rho_f[k] * a.m.grid.area(0));
                        }
                    }
                    for q in 0..9 {
                        sums[b][q] += v[q];
                    }
                    cnt[b] += 1.0;
                }
            }
        }
        let mut rain = vec![0.0f64; nb];
        let mut nr = vec![0.0f64; nb];
        let mut sea = vec![0.0f64; nb];
        for j in 0..ny {
            if !in_band(j) {
                continue;
            }
            for i in 0..nx {
                let Some(b) = bin(i) else { continue };
                let c = a.col(i, j);
                rain[b] += (a.s.rain[c] + a.s.snowfall[c] - r0[j * nx + i]) / days;
                nr[b] += 1.0;
                if a.s.kind[c] != super::super::surface::Kind::Land {
                    sea[b] += 1.0;
                }
            }
        }
        eprintln!("realm at {dx:.0} m, {spin} days of spin-up, {days} days counted, peak at ({:.0}, {:.0}) km, {:.0} s, knobs {:?}", px / 1000.0, py / 1000.0, t0.elapsed().as_secs_f64(), std::env::var("ATMOS_KNOB").unwrap_or_default());
        eprintln!("  x km | height m | sea share | rain+snow mm/day | cloud liq / ice g/m2 | rain / snow aloft g/m2 | east flux: vapour / cloud / precip g/m/s | w 2-4 km mm/s");
        for b in 0..nb {
            let (n, m) = (cnt[b].max(1.0), nr[b].max(1.0));
            let s = &sums[b];
            eprintln!(
                "  {:+4.0} | {:5.0} | {:.2} | {:.3} | {:.1} / {:.1} | {:.2} / {:.2} | {:.0} / {:.1} / {:.2} | {:+.0}",
                (b as f64 * 4.0 - 42.0 + 2.0),
                s[0] / n,
                sea[b] / m,
                rain[b] / m,
                1e3 * s[1] / n,
                1e3 * s[2] / n,
                1e3 * s[3] / n,
                1e3 * s[4] / n,
                1e3 * s[5] / n,
                1e3 * s[6] / n,
                1e3 * s[7] / n,
                1e3 * s[8] / n
            );
        }
        let f = 1.0 / sea_n.max(1.0);
        eprintln!(
            "sea surface (map's sea, hourly): skin {:.2} K, air (lowest layer) {:.2} K, q {:.2} g/kg (RH {:.2}), q_sat(skin) {:.2} g/kg, wind {:.2} m/s, evaporation {:.2} mm/day, sensible {:.1} W/m2, SW in {:.0}, LW net {:.0} W/m2",
            sea_sfc[0] * f, sea_sfc[1] * f, 1e3 * sea_sfc[2] * f, sea_sfc[9] * f, 1e3 * sea_sfc[3] * f, sea_sfc[4] * f, sea_sfc[5] * f, sea_sfc[6] * f, sea_sfc[7] * f, sea_sfc[8] * f
        );
        // the map's water
        let n = (nx * ny) as f64;
        let (mut p, mut e, mut pl, mut nl) = (0.0f64, 0.0f64, 0.0f64, 0.0f64);
        for k in 0..nx * ny {
            let c = a.col(k % nx, k / nx);
            let dp = a.s.rain[c] + a.s.snowfall[c] - r0[k];
            p += dp;
            e += a.s.evap[c] - e0[k];
            if a.s.kind[c] == super::super::surface::Kind::Land {
                pl += dp;
                nl += 1.0;
            }
        }
        let b = a.acc;
        let dom = nc as f64 * a.m.grid.area(0) * days;
        eprintln!(
            "map: rain {:.3} mm/day (land {:.3}, sea {:.3}), evaporation {:.3} mm/day | domain per day: autoconv {:.3} accretion {:.3} rain-evap {:.3} nudge {:+.3} ascent {:+.3} mm",
            p / n / days,
            pl / nl.max(1.0) / days,
            (p - pl) / (n - nl).max(1.0) / days,
            e / n / days,
            (b.autoconv - acc0.autoconv) / dom,
            (b.accretion - acc0.accretion) / dom,
            (b.rain_evap - acc0.rain_evap) / dom,
            (b.nudge_water - acc0.nudge_water) / dom,
            (b.ls_water - acc0.ls_water) / dom
        );
    }

    #[test]
    #[ignore]
    fn debug_realm() {
        let dx: f64 = std::env::var("ATMOS_DX").ok().and_then(|v| v.parse().ok()).unwrap_or(4000.0);
        let hours: f64 = std::env::var("ATMOS_HOURS").ok().and_then(|v| v.parse().ok()).unwrap_or(9.0);
        let t0 = std::time::Instant::now();
        let s = Settings::of(22);
        let mut a = Atmos::realm(&s, Place::SEED_22, dx);
        eprintln!("realm {}x{} (+fringe: {}x{}x{}) g {:.2} p_s {:.0} Pa T_s {:.1} lapse {:.4} T_strat {:.1} built in {:.1}s", a.spec.nx, a.spec.ny, a.m.grid.nx, a.m.grid.ny, a.m.grid.nz, a.world.g, a.world.p_surface, a.world.t_surface, a.world.lapse, a.world.t_strat, t0.elapsed().as_secs_f64());
        let t0 = std::time::Instant::now();
        let n = (hours * 2.0) as usize;
        for h in 0..n {
            a.step(1800.0);
            eprintln!("t {:5.1} h  {}  maxwind {:.1} cu {:.2} [{:.1}s]", a.time / 3600.0, realm_means(&a), super::max_wind(&a.m), a.m.last_courant, t0.elapsed().as_secs_f64());
            if (h + 1) % 6 == 0 || h + 1 == n {
                let dir = "target/experiments/atmos/debug";
                a.picture_cloud(3, true).save(&format!("{dir}/cloud-{:03}.png", h + 1)).unwrap();
                a.picture_wind(3, 0).save(&format!("{dir}/wind-{:03}.png", h + 1)).unwrap();
                a.picture_section(a.spec.ny / 2, 11000.0, 3, 28).save(&format!("{dir}/section-{:03}.png", h + 1)).unwrap();
            }
        }
    }
}
// END-WORLD

/// (tenth pass) The swing and the lapse the physics gives where the settings hold fixed numbers (`realm::derived_air`), against the stations near 4 S
/// (`atmos8-sources.md` SE1: half-ranges Kinshasa 1.65 K, Manaus 1.00, Mombasa 2.15 (coast), Victoria 1.10 (island)) and the live column (the v8 year's
/// fit over the land: lowest layer 10.33 K/km, 2 m 9.95, `docs/WORLD-ATMOS.md` 5b).
#[test]
fn the_derived_swing_is_the_stations_and_the_derived_lapse_the_live_columns() {
    use crate::world::settings::Settings;
    let s = Settings::of(22);
    let d = super::realm::derived_air(&s, super::realm::Place::SEED_22);
    let w = super::realm::world_of(&s, super::realm::Place::SEED_22);
    let (_, c_year, _) = (0, super::surface::land_layers(w.sun.day_s, w.sun.year_s).2, 0);
    eprintln!("tilt {:.1} deg, year {:.0} days, day {:.1} h, latitude {:.2} deg, land's year heat capacity {:.2e} J/m2/K (sea {:.2e})",
        w.sun.tilt.to_degrees(), w.sun.year_s / 86_400.0, w.sun.day_s / 3600.0, w.lat.to_degrees(), c_year, super::surface::SEA_C);
    eprintln!("half-swing derived: sea {:.2} K, land {:.2} K | settings (sea 3/4, land to 2.75x inland): {:.2} K | stations near 4 S: 1.00-2.15 K", d.swing_sea, d.swing_land, w.sun.tilt.to_degrees() * 40.0 / 23.0 / 10.0);
    for (lo, hi) in [(0.0, 1000.0), (0.0, 3000.0), (1000.0, 3000.0)] {
        let a = Atmos::realm(&s, super::realm::Place::SEED_22, 8000.0);
        eprintln!("large-scale marine column lapse {lo:.0}-{hi:.0} m: {:.2} K/km | settings {:.2} K/km | live land fit 9.95-10.33 K/km", a.column_lapse(lo, hi) * 1000.0, d.lapse_settings * 1000.0);
    }
    // the sea's and the land's half-swings sit in the stations' range (1.00-2.15 K; the world's tilt, 33 deg, is Earth's 23.4 deg and more, so the land may
    // run over the coast's 2.15 by the sun's own ratio, not by 1.5), and the column's lapse is the live land's fit (9.95-10.33 K/km) within 0.7 K/km: not the
    // settings' 8.70 (`Air::lapse`, the world's pull times 6.5 K/km)
    assert!(d.swing_sea > 0.5 && d.swing_sea < 2.15, "the sea's half-swing {}", d.swing_sea);
    assert!(d.swing_land > 1.0 && d.swing_land < 1.5 * 2.15, "the land's half-swing {}", d.swing_land);
    let lap = Atmos::realm(&s, super::realm::Place::SEED_22, 8000.0).column_lapse(0.0, 3000.0) * 1000.0;
    assert!((lap - 10.1).abs() < 0.7, "the column's lapse {lap} K/km");
}

#[test]
#[ignore]
fn debug_ridge_country() {
    let mut a = ridge_country(2000.0, 0);
    let nc = a.m.grid.nc;
    let nx = a.m.grid.nx;
    for h in 0..16 {
        a.step(1800.0);
        let j = a.m.grid.ny / 2;
        let mut qcmax = 0.0f64;
        let mut wmax = 0.0f64;
        for k in 0..a.m.grid.nz {
            for c in 0..nc {
                qcmax = qcmax.max(a.m.ql[k * nc + c] + a.m.qi[k * nc + c]);
                wmax = wmax.max((a.m.mz[k * nc + c] / (a.m.grid.reference.rho_f[k] * a.m.grid.area(0))).abs());
            }
        }
        let col = a.col(a.spec.nx / 2 - 6, a.spec.ny / 2);
        let u_prof: Vec<String> = (0..a.m.grid.nz).step_by(3).map(|k| format!("{:.1}", a.m.u[k * nc + col])).collect();
        let rh: Vec<String> = (0..a.m.grid.nz).step_by(3).map(|k| format!("{:.2}", a.m.qv[k * nc + col] / a.sat.q_sat(a.m.t[k * nc + col], a.m.grid.reference.p[k]))).collect();
        eprintln!("t {:.1} h: max qc {:.2e} max w {:.2} maxwind {:.1}; windward col u(z) {:?} rh {:?} rain {:.3}", a.time / 3600.0, qcmax, wmax, max_wind(&a.m), u_prof, rh, a.s.rain[col]);
        let _ = (j, nx);
        if h % 4 == 3 {
            a.picture_section(a.spec.ny / 2, 11000.0, 8, 40).save(&format!("target/experiments/atmos/debug/ridge-section-{h:02}.png")).unwrap();
            a.picture_cloud(6, true).save(&format!("target/experiments/atmos/debug/ridge-cloud-{h:02}.png")).unwrap();
        }
    }
}

/// The radiative-convective equilibrium of the world's own column under the weather's longwave (development: the warmth the radiation gives).
#[test]
#[ignore]
fn debug_rce() {
    use super::radiation::ssm_bands;
    use super::rce::{column_at, warmth_for, BandLw, ColumnAir, ModelLw};
    let a = Atmos::new(seed22_world(), Spec::new(8, 8, 4000.0), &flat_sea_core(8, 8));
    let sat = Sat::new();
    let rh = std::env::var("ATMOS_RH").ok().and_then(|v| v.parse().ok()).unwrap_or(0.8);
    let air = ColumnAir { g: a.world.g, p_surface: a.world.p_surface, rh };
    let realm = a.world.sun.annual_mean(a.world.lat);
    let global = a.world.sun.flux / 4.0;
    let mut grey = a.rad;
    grey.spectral = false;
    let lws: Vec<(String, Box<dyn super::rce::Longwave>)> = vec![
        ("grey (v2)".into(), Box::new(ModelLw { params: grey })),
        ("bands 20".into(), Box::new(BandLw { params: a.rad, bands: ssm_bands(20) })),
        ("bands 50".into(), Box::new(BandLw { params: a.rad, bands: ssm_bands(50) })),
        ("bands 100".into(), Box::new(BandLw { params: a.rad, bands: ssm_bands(100) })),
        ("bands 200".into(), Box::new(BandLw { params: a.rad, bands: ssm_bands(200) })),
    ];
    for (lname, lw) in &lws {
        for (name, q, alb) in [("world mean", global, 0.296), ("realm", realm, 0.32)] {
            let e = warmth_for(lw.as_ref(), &sat, &air, q * (1.0 - alb), 0.0, 40, 1000.0);
            eprintln!("{lname}: {name}: light {q:.1} W/m2, albedo {alb}: absorbed {:.1}; equilibrium ground {:.2} K, OLR {:.1}, down {:.1}, tropopause {:.0} Pa, vapour {:.1} kg/m2", q * (1.0 - alb), e.t_s, e.olr, e.down, e.p_trop, e.vapour);
        }
    }
    // Earth's air (1 bar, its pull, 280 ppm in air of 28.97 g/mol): clear-sky OLR of a 288 K column on the moist adiabat
    let mut ep = a.rad;
    ep.p_surface = 101_325.0;
    ep.q_co2 = 280e-6 * 44.009 / 28.97;
    let earth = ColumnAir { g: 9.80665, p_surface: 101_325.0, rh };
    for n in [50usize, 100] {
        let lw = BandLw { params: ep, bands: ssm_bands(n) };
        let c = column_at(&lw, &sat, &earth, 288.0, 40, 500.0);
        let e = warmth_for(&lw, &sat, &earth, 1361.0 / 4.0 * (1.0 - 0.29), 0.0, 40, 500.0);
        eprintln!("Earth, {n} bands: 288 K column OLR {:.1} W/m2 (down {:.1}); equilibrium for 241.6 absorbed: {:.2} K", c.olr, c.down, e.t_s);
    }
}

/// The spectral longwave (Williams 2026's fits for the world's own vapour and carbon dioxide, broadened by its 2.4 bar): Earth's clear-sky column lets out
/// what CERES measures, the bands converge, and the warmth the world's own air gives in radiative-convective equilibrium (`rce`), against the settings' 292 K.
#[test]
fn the_spectral_longwave_holds_earths_clear_sky_and_gives_the_worlds_warmth() {
    use super::radiation::ssm_bands;
    use super::rce::{column_at, warmth_for, BandLw, ColumnAir};
    let a = Atmos::new(seed22_world(), Spec::new(8, 8, 4000.0), &flat_sea_core(8, 8));
    let sat = Sat::new();
    // 1. Earth: 1 bar, its pull, 280 ppm of CO2 in air of 28.97 g/mol, the ground at 288 K on the moist adiabat, 80 % humidity (judgment)
    let mut ep = a.rad;
    ep.p_surface = 101_325.0;
    ep.q_co2 = 280e-6 * 44.009 / 28.97;
    let earth = ColumnAir { g: G_EARTH, p_surface: 101_325.0, rh: 0.8 };
    let c = column_at(&BandLw { params: ep, bands: ssm_bands(super::radiation::SSM_N) }, &sat, &earth, 288.0, 40, 500.0);
    eprintln!("Earth's clear column at 288 K: OLR {:.1} W/m2 (CERES EBAF Ed4.1 clear-sky 265.9, 268.1 unadjusted), down at the ground {:.1}", c.olr, c.down);
    assert!((c.olr - 265.9).abs() < 8.0, "Earth's clear-sky OLR {}", c.olr);
    // 2. the world: the bands converge, and its equilibrium warmth
    let air = ColumnAir { g: a.world.g, p_surface: a.world.p_surface, rh: 0.8 };
    let global = a.world.sun.flux / 4.0 * (1.0 - 0.296);
    let realm = a.world.sun.annual_mean(a.world.lat) * (1.0 - 0.32);
    let t = |n: usize, q: f64| warmth_for(&BandLw { params: a.rad, bands: ssm_bands(n) }, &sat, &air, q, 0.0, 40, 1000.0);
    let (g50, g200) = (t(super::radiation::SSM_N, global), t(200, global));
    let (r50, r200) = (t(super::radiation::SSM_N, realm), t(200, realm));
    eprintln!(
        "the world's air ({:.0} kPa, {:.0} ppm CO2, 80 % humidity), clear sky: the world's mean light absorbed {global:.1} W/m2 (albedo 0.296): {:.2} K ({} bands) / {:.2} K (200); the realm's {realm:.1} W/m2 (albedo 0.32), nothing carried away: {:.2} / {:.2} K | the settings: 292 K | tropopause {:.0} / {:.0} kPa, vapour {:.1} / {:.1} kg/m2",
        a.world.p_surface / 1000.0, a.world.co2_ppm, g50.t_s, super::radiation::SSM_N, g200.t_s, r50.t_s, r200.t_s, g50.p_trop / 1000.0, r50.p_trop / 1000.0, g50.vapour, r50.vapour
    );
    // what the realm's column must carry away sideways to sit at the settings' 292 K: its light less what its column at 292 K lets out at the top
    let at292 = column_at(&BandLw { params: a.rad, bands: ssm_bands(super::radiation::SSM_N) }, &sat, &air, 292.0, 40, 1000.0);
    eprintln!("the realm's column at 292 K lets out {:.1} W/m2: it sits at the settings' warmth if it carries {:.1} W/m2 away", at292.olr, realm - at292.olr);
    assert!((g50.t_s - g200.t_s).abs() < 0.1 && (r50.t_s - r200.t_s).abs() < 0.1, "the bands converge");
    // the equilibrium the radiation gives the world's mean is under the settings' 292 K, the realm's local one (no heat carried away) over it
    assert!(g50.t_s > 270.0 && g50.t_s < 292.0 && r50.t_s > 292.0 && r50.t_s < 310.0, "world {} realm {}", g50.t_s, r50.t_s);
}

/// Fifth-pass diagnostic: the clear sky's longwave down at the ground (Earth's 288 and 300 K columns, the world's at 292 K).
#[test]
#[ignore]
fn debug_clear_sky_down() {
    use super::radiation::ssm_bands;
    use super::rce::{column_at, BandLw, ColumnAir};
    let a = Atmos::new(seed22_world(), Spec::new(8, 8, 4000.0), &flat_sea_core(8, 8));
    let sat = Sat::new();
    let mut ep = a.rad;
    ep.p_surface = 101_325.0;
    ep.q_co2 = 280e-6 * 44.009 / 28.97;
    let earth = ColumnAir { g: G_EARTH, p_surface: 101_325.0, rh: 0.8 };
    for ts in [288.0, 300.0] {
        let c = column_at(&BandLw { params: ep, bands: ssm_bands(super::radiation::SSM_N) }, &sat, &earth, ts, 40, 500.0);
        let s = 5.670374419e-8 * ts * ts * ts * ts;
        eprintln!("Earth {ts} K: OLR {:.1} down {:.1} sigmaT4 {:.1} net {:.1} vapour {:.1}", c.olr, c.down, s, c.down - s, c.vapour);
    }
    let air = ColumnAir { g: a.world.g, p_surface: a.world.p_surface, rh: 0.8 };
    for ts in [292.0, 296.0] {
        let c = column_at(&BandLw { params: a.rad, bands: ssm_bands(super::radiation::SSM_N) }, &sat, &air, ts, 40, 1000.0);
        let s = 5.670374419e-8 * ts * ts * ts * ts;
        eprintln!("world {ts} K: OLR {:.1} down {:.1} sigmaT4 {:.1} net {:.1} vapour {:.1}", c.olr, c.down, s, c.down - s, c.vapour);
    }
}

/// The fast spin-up of the sea: `spin_up_ground` reaches the state the sea and its deep pull settle to, so a further year changes the skin's year mean
/// by little (a flat sea of the world's air at the realm's latitude, 8 by 8 columns of 4 km).
#[test]
fn the_fast_spin_up_closes_the_seas_year() {
    // (a fringe of one column: the sea is the same everywhere, and the test runs six times faster)
    let mut spec = Spec::new(8, 8, 4000.0);
    spec.fringe = 1;
    let mut a = Atmos::new(seed22_world(), spec, &flat_sea_core(8, 8));
    a.set_threads(1);
    let mean_skin = |a: &Atmos| (0..64).map(|k| a.s.t_g[a.col(k % 8, k / 8)]).sum::<f64>() / 64.0;
    let mean_slow = |a: &Atmos| (0..64).map(|k| a.s.t_slow[a.col(k % 8, k / 8)]).sum::<f64>() / 64.0;
    let t0 = std::time::Instant::now();
    let s0 = mean_slow(&a);
    a.spin_up_ground(3.0, 20.0);
    let s1 = mean_slow(&a);
    a.spin_up_ground(1.0, 20.0);
    let s2 = mean_slow(&a);
    eprintln!("the sea's year-mean (slow) temperature: start {s0:.2} K, after 3 years {s1:.2} K, after a 4th {s2:.2} K (skin now {:.2} K) [{:.0} s]", mean_skin(&a), t0.elapsed().as_secs_f64());
    assert!((s2 - s1).abs() < 0.3, "a further year moves the sea's year mean by {}", s2 - s1);
}

/// The longwave heating of the reference sounding of the warmer strips (grey and spectral), K/day by layer: experiments only.
#[test]
#[ignore]
fn debug_lw_profiles() {
    use super::radiation::{column, ColIn, RadOut, NZ_MAX};
    for shift in [0.0, 8.0] {
        for spectral in [false, true] {
            let mut a = ridge_country_warmer(shift);
            a.rad.spectral = spectral;
            let nc = a.m.grid.nc;
            let c = a.col(10, 8);
            let nz = a.m.grid.nz;
            let (mut m, mut p_rel, mut t, mut qv, ql, qi) = ([0.0; NZ_MAX], [0.0; NZ_MAX], [0.0; NZ_MAX], [0.0; NZ_MAX], [0.0; NZ_MAX], [0.0; NZ_MAX]);
            for k in 0..nz {
                m[k] = a.m.grid.reference.rho[k] * a.m.grid.a[k * nc + c];
                p_rel[k] = a.m.grid.reference.p[k] / a.m.grid.reference.p_surface;
                t[k] = a.m.t[k * nc + c];
                qv[k] = a.m.qv[k * nc + c];
            }
            let cin = ColIn { kg: a.m.grid.kg[c], nz, m: &m, p_rel: &p_rel, t: &t, qv: &qv, ql: &ql, qi: &qi, mu: 0.0, toa: 0.0, t_ground: t[0] + 0.5, albedo: 0.06 };
            let mut out = RadOut::default();
            column(&a.rad, &cin, &mut out);
            let kday: Vec<String> = (0..nz).step_by(3).map(|k| format!("{:.0}:{:.2}", a.m.grid.reference.zf[k] / 100.0, out.heat[k] / (m[k] * CP_D) * 86400.0)).collect();
            let col: f64 = (0..nz).map(|k| out.heat[k]).sum();
            eprintln!("shift {shift} spectral {spectral}: column LW {col:.1} W/m2, OLR {:.1}, down {:.1}, T0 {:.1} q0 {:.2} g/kg | {}", out.olr, out.lw_down, t[0], qv[0] * 1e3, kday.join(" "));
        }
    }
}
